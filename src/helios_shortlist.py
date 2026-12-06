"""helios-shortlist-1: of ten compounds, which three most change one gene's RNA in one cell line?

Question. A researcher has ten candidate compounds and material to test three. All ten are at one concentration
and one exposure time. Which three does Helios predict will most reduce (or raise) the RNA of gene G in cell
line L, relative to the matched vehicle wells, and by how much?

Data. Tahoe-100M at the revision pinned in src/tahoe_release.py: 50 cancer cell lines pooled in each well,
379 compounds at 0.05, 0.5 and 5 uM for 24 hours, two DMSO vehicle wells per plate. Tahoe has been used in
earlier QHL development, so every result of this experiment is a DEVELOPMENT benchmark, not an independent
confirmation. The reserved studies stay sealed and are not read.

Commands, in the order they are run. Each refuses to run before the one above it is committed where noted.

    python src/helios_shortlist.py freeze     # plan, splits and ten-candidate panels, from metadata only
    python src/helios_shortlist.py stream     # counts per well, cell line and gene (resumable; no effects)
    python src/helios_shortlist.py assemble   # one array from the stream; cell counts checked against release QC
    python src/helios_shortlist.py build      # training-block effects, assay resolution, the benchmark gene list
    python src/helios_shortlist.py train      # the three approaches, fitted on the training block only
    python src/helios_shortlist.py predict    # predictions for every panel; outcome labels are not opened
    python src/helios_shortlist.py lock       # hashes of the candidate sets, model and predictions
    python src/helios_shortlist.py score      # refuses unless the lock is committed and pushed; run once
    python src/helios_shortlist.py rank --cell-line A549 --gene FOS --direction decrease --dose 5 ...

Research use only. No treatment recommendation.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import threading
import time
from collections import OrderedDict, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

EXPERIMENT = "helios-shortlist-1"
EXP_DIR = ROOT / "experiments" / EXPERIMENT
LOCAL = ROOT / ".data-cache" / EXPERIMENT
PARTS = LOCAL / "parts"
CYCLE_SPLITS = ROOT / "experiments" / "cycle-response-1" / "splits.json"
CYCLE_FEATURES = ROOT / ".data-cache" / "cycle-response-1" / "features.json"
DEPMAP = ROOT / ".data-cache" / "depmap-24q4"

EXPOSURE_H = 24
VEHICLE = "DMSO_TF"
SCALE = "log2(1 + counts per 10,000), counts pooled over the cell line's cells in the well"
EFFECT_UNIT = "difference in log2(1 + counts per 10,000): treated well minus the mean of the plate's two vehicle wells"


def utc_now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=1, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def rank_key(kind: str, key: str) -> str:
    return sha256_bytes(f"{EXPERIMENT}|{kind}|{key}".encode())


# --------------------------------------------------------------------------- the registered plan

MIN_CELLS = 100            # QC-passing cells of the line in the treated well and in each vehicle well
MIN_VEHICLE_COUNTS = 100   # pooled counts of the gene, for the line, in each of the plate's two vehicle wells
PANEL_SIZE = 10
PICKS = 3
BENCHMARK_GENES = 1000
NAMED_GENE = "FOS"
TIE_Z = 1.96
BOOT_DRAWS = 2000
CATEGORIES = OrderedDict([
    ("familiar_compound_unseen_line", "compounds whose scaffold is in training, in a cell line absent from training"),
    ("unseen_scaffold_familiar_line", "compounds whose scaffold is absent from training, in a training cell line"),
    ("unseen_scaffold_unseen_line", "compounds whose scaffold is absent from training, in a cell line absent from training"),
])
CODE = {"familiar_compound_unseen_line": "A", "unseen_scaffold_familiar_line": "B", "unseen_scaffold_unseen_line": "C",
        "development": "D"}


def plan_document():
    import tahoe_release as tr
    return OrderedDict([
        ("format", "qhl-helios-shortlist-plan/1"),
        ("experiment_id", EXPERIMENT),
        ("status", "DEVELOPMENT benchmark. Tahoe-100M was used in earlier QHL work (tahoe-cell-state-1, "
                   "cycle-response-1, blind-comparison-1), so nothing scored here is an independent confirmation. "
                   "Independent confirmation needs a separate compatible study or a blinded partner panel."),
        ("question", "Of ten compounds at one concentration and exposure time, which three most reduce the RNA of "
                     "gene G in cell line L relative to matched vehicle, and by how much? The same question is "
                     "scored for the opposite direction (raise)."),
        ("written_before", "any treated-versus-vehicle gene effect was computed in QHL. The stream step stores "
                           "counts per well, cell line and gene and computes no effect."),
        ("data", OrderedDict([
            ("study", "Tahoe-100M"), ("revision", tr.REVISION), ("url", tr.PINNED_URL), ("license", tr.LICENSE),
            ("exposure_hours", EXPOSURE_H), ("doses_uM", [0.05, 0.5, 5.0]), ("reference_control", f"{VEHICLE} vehicle wells, two per plate"),
            ("design_note", "Fifty cell lines are pooled in every well. The cells of one line in one well are "
                            "subsamples of one experiment and are pooled into one value; they are never treated as "
                            "replicates."),
        ])),
        ("measurement", OrderedDict([
            ("scale", SCALE), ("effect", EFFECT_UNIT),
            ("direction", "Primary: decrease (the most negative effect is best). Secondary: increase. Desirability "
                          "s is minus the effect for decrease and the effect for increase."),
            ("identifiers_kept", ["plate", "well (sample)", "vehicle wells of the plate", "replicate wells of a "
                                  "compound and dose", "cell line (Cellosaurus)", "donor group (DepMap PatientID)",
                                  "compound (name, PubChem CID)", "scaffold group"]),
        ])),
        ("splits", OrderedDict([
            ("source", "experiments/cycle-response-1/splits.json, unchanged: the same reserved scaffold groups (25%) "
                       "and reserved donor groups (30%). No QHL model has been fitted to a reserved scaffold or a "
                       "reserved cell line. Their cycling-fraction outcome was scored once in cycle-response-1; "
                       "their gene-level effects have never been computed."),
            ("training_block", "development scaffolds x development cell lines"),
            ("evaluation_categories", CATEGORIES),
            ("leakage_rules", [
                "Every well of a compound, at every dose and on every plate, falls on one side of the scaffold split.",
                "Every well-by-line value of a cell line, and every line of the same donor, falls on one side of the line split.",
                "A panel is drawn from one plate, so its ten candidates share the same two vehicle wells and the "
                "shared vehicle noise cancels in every within-panel comparison. No model receives the plate or the "
                "vehicle values as an input.",
                "In familiar_compound_unseen_line, the held-out line's value comes from the same physical well as "
                "the training lines' values for that compound. That is how a pooled screen is built and it favours "
                "every method that uses the compound's training effect. The separate-plate analysis below removes it.",
            ]),
        ])),
        ("panels", OrderedDict([
            ("rule", "For each plate, each dose on it with at least ten candidates, each eligible cell line and each "
                     "category: the eligible treated wells, one per compound (the lowest well id if a compound "
                     "repeats on the plate), sorted by sha256('helios-shortlist-1|panel|<plate>|<dose>|<line>|<compound>'), "
                     "cut into consecutive groups of ten. A remainder of fewer than ten is dropped."),
            ("eligible_well", f"at least {MIN_CELLS} QC-passing cells of the line in the treated well and in each of "
                              f"the plate's two vehicle wells (release QC table, no expression); compound with an "
                              f"eligible structure; line with a DepMap 24Q4 pretreatment profile and donor"),
            ("made_from", "metadata only"),
        ])),
        ("genes", OrderedDict([
            ("counted", "the pretreatment-profile gene panel of cycle-response-1 that Tahoe names exactly once"),
            ("benchmark_list", f"{NAMED_GENE}, named in advance, plus the {BENCHMARK_GENES} genes with the largest "
                               f"signal-to-resolution ratio in the TRAINING BLOCK ONLY: variance of training effects "
                               f"at 5 uM divided by the squared assay resolution of the gene, among genes whose "
                               f"median vehicle count over training lines and plates is at least {MIN_VEHICLE_COUNTS}. "
                               f"The list is frozen with its hash before any held-out effect is computed."),
            ("eligible_for_a_panel", f"the gene has at least {MIN_VEHICLE_COUNTS} pooled counts for the line in each "
                                     f"of the plate's two vehicle wells. Vehicle wells are the reference control; "
                                     f"this rule reads no treated value."),
        ])),
        ("assay_resolution", OrderedDict([
            ("definition", "For a cell line and gene: the root mean square, over the plates, of the difference in "
                           "log2(1 + counts per 10,000) between the plate's two vehicle wells. It is the spread of "
                           "a difference between two wells that received the same thing."),
            ("ties", f"Two measured effects closer than {TIE_Z} x resolution are not resolved. Measured-best set: "
                     f"candidates within that tolerance of the best. Measured top-three set: candidates within "
                     f"that tolerance of the third best. Strict versions (tolerance zero) are reported beside them."),
            ("limit", "Treated wells with few cells are noisier than vehicle wells, so the tolerance is a lower bound there."),
        ])),
        ("approaches", OrderedDict([
            ("zero_change", "Effect-size reference: predicts no change for every candidate. It cannot rank, so its "
                            "ranking metrics are the exact expectation of three picks drawn at random."),
            ("cross_cell_mean", "Baseline. The compound's mean effect on the gene at the same dose over the training "
                                "cell lines and all its wells. For a compound absent from training: the same mean "
                                "for the most similar training compound that has that dose (Tanimoto on Morgan "
                                "radius-2 2048-bit fingerprints of the parent structure)."),
            ("candidate_only", "Kernel ridge regression over treatments (compound, dose) on the cross-cell mean "
                               "effects: kernel = (identity weight x same compound + Tanimoto) x Gaussian in log10 "
                               "dose. Uses compound identity, structure and dose; no cell information."),
            ("cell_aware", "Helios. candidate_only plus a drug-by-cell interaction fitted to the training residuals: "
                           "(i) own-gene term, the compound's mean effect scaled by the line's pretreatment level "
                           "of the same gene; (ii) Kronecker kernel ridge, treatment kernel x cell kernel, where "
                           "the cell kernel is linear on the line's DepMap 24Q4 expression components. The "
                           "pretreatment profile comes from DepMap, never from a Tahoe well."),
            ("shuffled_profile_control", "cell_aware refitted with the pretreatment profiles reassigned at random "
                                         "among cell lines (five seeded shuffles). If it scores like cell_aware, "
                                         "the profile content is not what helps."),
            ("replicate_ceiling", "Reference, not a prediction: on plates 6 and 14, which repeat the same 93 "
                                  "compounds at 5 uM, rank by the measured effect in the same line on the other plate."),
            ("tuning", "Every setting is chosen inside the training block by cross-validation over its five line "
                       "folds (familiar compounds) or five scaffold folds (unseen scaffolds), on mean recovered "
                       "top-three, then squared error. Grids: ridge 0.1, 1, 10, 100 x largest kernel eigenvalue "
                       "/ 1000; identity weight 0, 1, 4; dose length 0.5, 1.0 log10 units or none (doses kept "
                       "apart); cell components 8, 16, 32; own-gene ridge 1, 10, 100."),
        ])),
        ("prediction_time", "A prediction uses the compound's structure and identity, the dose, the exposure time, "
                            "the training block, and the line's DepMap pretreatment profile. Predict reads no Tahoe "
                            "value of a held-out line or a held-out compound, vehicle wells included."),
        ("withholding", OrderedDict([
            ("rule", f"Helios withholds a ranking for a panel and gene when its ten predictions span less than "
                     f"{TIE_Z} x the gene's resolution (median over training lines): it predicts no difference the "
                     f"assay could resolve. A candidate with no usable structure also withholds the panel."),
            ("reporting", "Accuracy is reported on every eligible panel with the forced ranking, and on answered "
                          "panels with the answered share beside it."),
            ("predicted_ties", "Predictions equal to within 1e-9 are tied and broken by the candidate's panel order; "
                               "the share of panels whose third and fourth predictions are closer than the "
                               "resolution is reported."),
        ])),
        ("scoring", OrderedDict([
            ("unit", "one panel and one eligible benchmark gene"),
            ("metrics", [
                "best_in_top3: the measured best candidate (or one unresolved from it) is among the three picks",
                "recovered: how many of the three picks are in the measured top-three set, 0 to 3",
                "regret: measured desirability of the measured best minus that of the first pick, in effect units",
                "absolute error of the predicted effect, in effect units",
                "changed: cell_aware and candidate_only pick different sets of three; then whether recovered rose, fell or stayed",
                "answered, withheld and tied shares",
            ]),
            ("primary", "recovered, decrease direction, all eligible panels, cell_aware minus the better of "
                        "cross_cell_mean and candidate_only, in familiar_compound_unseen_line"),
            ("uncertainty", f"Percentile intervals from {BOOT_DRAWS} bootstrap draws that resample independent "
                            f"groups: donor groups of the held-out lines (categories A and C), scaffold groups of "
                            f"the held-out compounds (B and C; both at once in C). Differences are paired on the "
                            f"same panels and genes."),
            ("separate_plate", "Refit without plate 14 and score category A and C panels on plate 14; refit without "
                               "plate 6 and score plate 6. Training wells and evaluation wells are then different "
                               "experiments."),
            ("interval_check", "Each prediction carries a 95% interval from training cross-validation error for the "
                               "gene. Its coverage on held-out values is reported; until then it is uncalibrated."),
            ("once", "score refuses to run unless the lock file is committed and pushed, and refuses to run twice."),
        ])),
        ("worked_example", OrderedDict([
            ("named", "FOS RNA in A549 (CVCL_0023), decrease, 24 hours. A549 is a reserved line, so this is a "
                      "familiar_compound_unseen_line case."),
            ("panel_rule", "the first panel in hash order on the lowest-numbered 5 uM plate where FOS is eligible for A549"),
            ("fallback", "if FOS is not eligible for A549 on any plate: the eligible benchmark gene first in "
                         "alphabetical order, same line and rule"),
        ])),
        ("sealed", "sci-Plex 3 and CTRPv2 are not read. No GPU is used."),
    ])


def design():
    """Wells, lines, compounds and panels, from metadata only."""
    import cycle_response as cr
    import tahoe_release as tr
    tr.fetch_metadata()
    samples = tr.sample_table()
    qc = tr.qc_counts()["by_sample_cell_line"]
    splits = read_json(CYCLE_SPLITS)
    feature_lines = set(read_json(CYCLE_FEATURES)["lines"])
    drugs = cr.drug_table()
    lines = {c: v for c, v in splits["cell_lines"].items() if v["split"] != "excluded" and c in feature_lines}
    vehicle = defaultdict(list)
    for name, r in samples.items():
        if r["vehicle"]:
            vehicle[tr.plate_number(r["plate"])].append(name)
    panels, counts = [], defaultdict(int)
    by_plate = defaultdict(list)
    for name, r in samples.items():
        if not r["vehicle"]:
            by_plate[(tr.plate_number(r["plate"]), r["dose_uM"])].append(name)
    for (plate, dose), wells in sorted(by_plate.items()):
        veh = sorted(vehicle[plate])
        first = {}
        for w in sorted(wells):
            first.setdefault(samples[w]["drug"], w)
        for line, lv in sorted(lines.items()):
            if len(veh) != 2 or any(qc.get(v, {}).get(line, 0) < MIN_CELLS for v in veh):
                continue
            pools = defaultdict(list)
            for drug, w in first.items():
                d = splits["drugs"].get(drug)
                if d is None or d["split"] == "excluded" or not drugs.get(drug, {}).get("eligible"):
                    continue
                if qc.get(w, {}).get(line, 0) < MIN_CELLS:
                    continue
                held_drug, held_line = d["split"] == "reserved", lv["split"] == "reserved"
                category = ("unseen_scaffold_unseen_line" if held_drug and held_line else
                            "unseen_scaffold_familiar_line" if held_drug else
                            "familiar_compound_unseen_line" if held_line else "development")
                pools[category].append(drug)
            for category, pool in pools.items():
                pool.sort(key=lambda d: rank_key("panel", f"{plate}|{dose}|{line}|{d}"))
                for i in range(len(pool) // PANEL_SIZE):
                    chosen = pool[i * PANEL_SIZE:(i + 1) * PANEL_SIZE]
                    panels.append(OrderedDict([
                        ("panel", f"{CODE[category]}-p{plate:02d}-{dose:g}uM-{line}-{i + 1:02d}"),
                        ("category", category), ("plate", plate), ("dose_uM", dose), ("cell_line", line),
                        ("vehicle_wells", veh), ("compounds", chosen), ("wells", [first[d] for d in chosen]),
                    ]))
                    counts[category] += 1
    return samples, splits, drugs, lines, panels, dict(counts)


def command_freeze(args):
    samples, splits, drugs, lines, panels, counts = design()
    plan = plan_document()
    held = [p for p in panels if p["category"] != "development"]
    doc = OrderedDict([
        ("format", "qhl-helios-shortlist-panels/1"), ("experiment_id", EXPERIMENT),
        ("made_from", "Tahoe-100M metadata at the pinned revision (sample, drug, cell-line and per-cell QC tables), "
                      "DepMap 24Q4 Model.csv and experiments/cycle-response-1/splits.json. No expression value was read."),
        ("splits_sha256", sha256_file(CYCLE_SPLITS)),
        ("cell_lines", OrderedDict((c, OrderedDict(name=v["name"], donor_group=v["donor_group"],
                                                   depmap_model=v["depmap_model"],
                                                   held_out=v["split"] == "reserved", fold=v["split"]))
                                   for c, v in sorted(lines.items()))),
        ("compounds", OrderedDict((d, OrderedDict(scaffold_group=v["scaffold_group"], pubchem_cid=v["pubchem_cid"],
                                                  held_out=v["split"] == "reserved", fold=v["split"]))
                                  for d, v in sorted(splits["drugs"].items()) if v["split"] != "excluded")),
        ("counts", OrderedDict([
            ("cell_lines", len(lines)), ("held_out_cell_lines", sum(v["split"] == "reserved" for v in lines.values())),
            ("held_out_donor_groups", len({v["donor_group"] for v in lines.values() if v["split"] == "reserved"})),
            ("compounds", sum(v["split"] != "excluded" for v in splits["drugs"].values())),
            ("held_out_compounds", sum(v["split"] == "reserved" for v in splits["drugs"].values())),
            ("panels", OrderedDict((c, counts.get(c, 0)) for c in CATEGORIES)),
            ("development_panels_not_listed", counts.get("development", 0)),
        ])),
        ("panels", held),
    ])
    plan["expected_from_metadata"] = doc["counts"]
    write_json(EXP_DIR / "plan.json", plan)
    write_json(EXP_DIR / "panels.json", doc)
    print(json.dumps(doc["counts"], indent=1))
    print("plan sha256", sha256_file(EXP_DIR / "plan.json"), "panels sha256", sha256_file(EXP_DIR / "panels.json"))
    return 0


# --------------------------------------------------------------------------- genes

def gene_panel():
    """Genes counted from the stream: the pretreatment-profile panel of cycle-response-1 that Tahoe also names once.

    Returns (symbols, ensembl ids, lookup) where lookup[token] is the gene's column or -1."""
    import pyarrow.parquet as pq
    import tahoe_release as tr
    wanted = read_json(CYCLE_FEATURES)["panel_genes"]
    table = pq.read_table(tr.META_DIR / "gene_metadata.parquet").to_pylist()
    by_symbol = defaultdict(list)
    for r in table:
        by_symbol[r["gene_symbol"]].append(r)
    symbols, ensembl, tokens = [], [], []
    for g in wanted:
        hits = by_symbol.get(g, [])
        if len(hits) == 1:                                   # a symbol Tahoe names twice is left out
            symbols.append(g); ensembl.append(hits[0]["ensembl_id"]); tokens.append(int(hits[0]["token_id"]))
    lookup = np.full(max(r["token_id"] for r in table) + 2, -1, dtype=np.int64)
    lookup[np.asarray(tokens)] = np.arange(len(tokens))
    return symbols, ensembl, lookup


# --------------------------------------------------------------------------- stream

def _rss_gb():
    try:
        return int(Path("/proc/self/statm").read_text().split()[1]) * os.sysconf("SC_PAGE_SIZE") / 1e9
    except (OSError, ValueError):
        return float("nan")


def reduce_table(table, lookup, n_genes):
    """Counts per (well, cell line) and gene for one decoded batch of cells. Nothing per cell is kept."""
    import pyarrow.compute as pc
    import cell_state as cs
    n, row, tokens, counts, _ = cs.Scorer.flatten(table.column("genes").combine_chunks(),
                                                  table.column("expressions").combine_chunks())

    def codes(column):
        d = pc.dictionary_encode(pc.cast(table.column(column), "string")).combine_chunks()
        return d.indices.to_numpy(zero_copy_only=False).astype(np.int64), d.dictionary.to_pylist()
    s_code, s_names = codes("sample")
    l_code, l_names = codes("cell_line_id")
    key = s_code * len(l_names) + l_code
    present, key = np.unique(key, return_inverse=True)
    k = len(present)
    total = np.bincount(key, weights=np.bincount(row, weights=counts, minlength=n), minlength=k)
    cells = np.bincount(key, minlength=k)
    g = lookup[tokens]
    m = g >= 0
    sums = np.bincount(key[row[m]] * n_genes + g[m], weights=counts[m], minlength=k * n_genes).reshape(k, n_genes)
    names = [(s_names[q // len(l_names)], l_names[q % len(l_names)]) for q in present.tolist()]
    return names, sums, total, cells


PLATE_ORDER = (3, 6, 9, 12, 14, 2, 5, 8, 11, 13, 1, 4, 7, 10)      # 5 uM plates first, then 0.5, mixed, 0.05


def plate_file(plate):
    return LOCAL / "plates" / f"plate{plate}.npz"


def command_stream(args):
    """Counts per well, cell line and gene, one file per plate. No effect is computed here."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import tahoe_release as tr
    tr.fetch_metadata()
    samples = tr.sample_table()
    symbols, _, lookup = gene_panel()
    n_genes = len(symbols)
    footers = tr.read_footers(tr.list_shards(), log=print)
    (LOCAL / "plates").mkdir(parents=True, exist_ok=True)
    http = tr.Http()
    t_all = time.time()
    plates = [int(x) for x in args.plates.split(",")] if args.plates else list(PLATE_ORDER)
    for plate in plates:
        if plate_file(plate).exists():
            continue
        wells = sorted(s for s, r in samples.items() if tr.plate_number(r["plate"]) == plate)
        reads = tr.plan_reads(footers, set(wells))
        todo = sorted(reads)[:args.limit] if args.limit else sorted(reads)
        well_i = {w: i for i, w in enumerate(wells)}
        lines, line_i = [], {}
        acc = np.zeros((len(wells), 64, n_genes), dtype=np.uint32)
        total = np.zeros((len(wells), 64))
        cells = np.zeros((len(wells), 64), dtype=np.int64)
        wanted_arr = pa.array(wells)
        lock = threading.Lock()
        progress = {"files": 0, "rows": 0, "t0": time.time()}
        print(f"plate {plate}: wells {len(wells)}; genes {n_genes}; files {len(todo)}", flush=True)

        def one(path):
            rows = 0
            groups = reads[path]
            for i in range(0, len(groups), 2):
                table = tr.read_groups(http, path, footers[path], groups[i:i + 2])
                table = table.filter(pc.is_in(table.column("sample"), value_set=wanted_arr))
                if not table.num_rows:
                    continue
                rows += table.num_rows
                names, sums, tot, n = reduce_table(table, lookup, n_genes)
                del table
                sums = sums.astype(np.uint32)
                with lock:
                    for j, (sample, line) in enumerate(names):
                        if line not in line_i:
                            line_i[line] = len(lines); lines.append(line)
                        a, b = well_i[sample], line_i[line]
                        acc[a, b] += sums[j]; total[a, b] += tot[j]; cells[a, b] += n[j]
            with lock:
                progress["files"] += 1
                progress["rows"] += rows
                if progress["files"] % 50 == 0 or progress["files"] == len(todo):
                    el = time.time() - progress["t0"]
                    print(f"  plate {plate}: {progress['files']}/{len(todo)} files, {progress['rows']:,} rows, "
                          f"{http.bytes / 1e9:.1f} GB, {el / 60:.1f} min, rss {_rss_gb():.1f} GB", flush=True)

        pool = ThreadPoolExecutor(args.workers)
        try:
            for f in as_completed([pool.submit(one, q) for q in todo]):
                if f.exception() is not None:
                    raise f.exception()
        finally:
            pool.shutdown(wait=True, cancel_futures=True)
        if args.limit:
            print("limited run: nothing saved", progress, len(lines)); return 0
        n_lines = len(lines)
        tmp = plate_file(plate).with_suffix(".tmp.npz")
        np.savez_compressed(tmp, wells=np.array(wells), cell_lines=np.array(lines), counts=acc[:, :n_lines],
                            total=total[:, :n_lines], cells=cells[:, :n_lines], files=np.array(todo),
                            rows=np.array(progress["rows"]))
        tmp.replace(plate_file(plate))
        del acc
        print(f"plate {plate} saved: {progress['rows']:,} rows, {n_lines} cell lines; "
              f"{(time.time() - t_all) / 60:.1f} min since start", flush=True)
    print(f"stream finished in {(time.time() - t_all) / 60:.1f} min", flush=True)
    return 0


# --------------------------------------------------------------------------- assemble and build

def normalized_plate(d):
    """log2(1 + counts per 10,000) per (well, line, gene), with the pooled total as denominator."""
    counts = d["counts"].astype(np.float64)
    total = d["total"].astype(np.float64)
    with np.errstate(invalid="ignore", divide="ignore"):
        value = np.log2(1.0 + 1e4 * counts / total[:, :, None])
    return np.where(total[:, :, None] == 0, np.nan, value)


def plate_vehicle(d, value, samples):
    """(vehicle mean, |difference between the two vehicle wells|) per (line, gene); NaN where a well lacks cells."""
    import tahoe_release as tr
    wells = list(d["wells"])
    veh = [i for i, w in enumerate(wells) if samples[w]["vehicle"]]
    if len(veh) != 2:
        raise ValueError(f"plate has {len(veh)} vehicle wells")
    a, b = value[veh[0]], value[veh[1]]
    enough = (d["cells"][veh[0]] >= MIN_CELLS)[:, None] & (d["cells"][veh[1]] >= MIN_CELLS)[:, None]
    mean = np.where(enough, 0.5 * (a + b), np.nan)
    diff = np.where(enough, np.abs(a - b), np.nan)
    return mean, diff, veh


def command_assemble(args):
    """Pass 1: vehicle statistics per (plate, line, gene), and the benchmark gene list from the training block only."""
    import tahoe_release as tr
    panels = read_json(EXP_DIR / "panels.json")
    plan = read_json(EXP_DIR / "plan.json")
    samples = tr.sample_table()
    symbols, ensembl, _ = gene_panel()
    n_genes = len(symbols)
    lines_meta = panels["cell_lines"]
    line_order = sorted(lines_meta)
    li = {c: i for i, c in enumerate(line_order)}
    held_line = {c: lines_meta[c]["held_out"] for c in line_order}
    compounds = panels["compounds"]
    plate_files = sorted((LOCAL / "plates").glob("plate*.npz"), key=lambda q: int(q.stem[5:]))
    if len(plate_files) != 14:
        raise SystemExit(f"need all 14 plate files; have {len(plate_files)}. Run: python src/helios_shortlist.py stream")
    veh_mean = np.full((14, len(line_order), n_genes), np.nan, dtype=np.float32)
    veh_diff = np.full((14, len(line_order), n_genes), np.nan, dtype=np.float32)
    veh_counts = np.zeros((14, len(line_order), n_genes), dtype=np.float64)   # min pooled counts over the 2 vehicle wells
    # training accumulators per gene, at 5 uM, development block only
    tsum = np.zeros(n_genes); tsq = np.zeros(n_genes); tn = np.zeros(n_genes)
    for pf in plate_files:
        d = dict(np.load(pf, allow_pickle=True))
        plate = int(pf.stem[5:])
        value = normalized_plate(d)
        mean, diff, veh = plate_vehicle(d, value, samples)
        plate_lines = list(d["cell_lines"])
        counts = d["counts"]
        vmincount = np.minimum(counts[veh[0]], counts[veh[1]]).astype(np.float64)   # (plate_line, gene)
        for row_i, c in enumerate(plate_lines):
            if c not in li:
                continue
            veh_mean[plate - 1, li[c]] = mean[row_i]
            veh_diff[plate - 1, li[c]] = diff[row_i]
            veh_counts[plate - 1, li[c]] = vmincount[row_i]
        # training 5 uM effects
        wells = list(d["wells"])
        first = {}
        for wi, w in enumerate(wells):
            r = samples[w]
            if r["vehicle"] or r["dose_uM"] != 5.0:
                continue
            first.setdefault(r["drug"], wi)
        for drug, wi in first.items():
            cm = compounds.get(drug)
            if cm is None or cm["held_out"]:
                continue
            for row_i, c in enumerate(plate_lines):
                if c not in li or held_line[c]:
                    continue
                if d["cells"][wi, row_i] < MIN_CELLS:
                    continue
                vm = veh_mean[plate - 1, li[c]]
                vc = veh_counts[plate - 1, li[c]]
                ok = np.isfinite(vm) & (vc >= MIN_VEHICLE_COUNTS) & (counts[wi, row_i] >= 0)
                eff = value[wi, row_i] - vm                   # treated minus vehicle mean
                good = ok & np.isfinite(eff)
                tsum[good] += eff[good]; tsq[good] += eff[good] ** 2; tn[good] += 1
        del d, value
        print(f"  assembled plate {plate}", flush=True)
    # assay resolution per line, gene: RMS over plates of the vehicle-well difference
    with np.errstate(invalid="ignore"):
        resolution = np.sqrt(np.nanmean(veh_diff.astype(np.float64) ** 2, axis=0))   # (line, gene)
    # benchmark genes from training only
    with np.errstate(invalid="ignore", divide="ignore"):
        var = tsq / np.maximum(tn, 1) - (tsum / np.maximum(tn, 1)) ** 2
    median_res = np.nanmedian(resolution, axis=0)              # per gene
    median_veh = np.nanmedian(veh_counts.reshape(-1, n_genes), axis=0)
    eligible = (tn >= 50) & (median_veh >= MIN_VEHICLE_COUNTS) & np.isfinite(median_res) & (median_res > 0)
    ratio = np.where(eligible, var / np.maximum(median_res ** 2, 1e-12), -np.inf)
    order = [i for i in np.argsort(-ratio) if eligible[i]]
    picked = order[:BENCHMARK_GENES]
    named_i = symbols.index(NAMED_GENE) if NAMED_GENE in symbols else None
    if named_i is not None and named_i not in picked:
        picked = [named_i] + picked
    picked = sorted(set(picked), key=lambda i: symbols[i])
    np.savez_compressed(LOCAL / "vehicle.npz", veh_mean=veh_mean, veh_diff=veh_diff, veh_counts=veh_counts.astype(np.float32),
                        resolution=resolution.astype(np.float32), line_order=np.array(line_order),
                        symbols=np.array(symbols), ensembl=np.array(ensembl))
    genes_doc = OrderedDict([
        ("format", "qhl-helios-shortlist-genes/1"), ("experiment_id", EXPERIMENT),
        ("made_from", "training-block 5 uM effects and vehicle-well resolution only; no held-out value was read"),
        ("named_gene", NAMED_GENE), ("benchmark_gene_count", len(picked)),
        ("selection", f"{NAMED_GENE} plus up to {BENCHMARK_GENES} genes by training variance / resolution^2, "
                      f"median vehicle counts >= {MIN_VEHICLE_COUNTS} over training lines and plates, >= 50 training effects"),
        ("genes", [OrderedDict(symbol=symbols[i], ensembl=ensembl[i], column=int(i),
                               training_effects=int(tn[i]), training_variance=float(var[i]),
                               median_resolution=float(median_res[i])) for i in picked]),
    ])
    write_json(EXP_DIR / "genes.json", genes_doc)
    print(json.dumps({"benchmark_genes": len(picked), "named_gene_in_list": (named_i in picked) if named_i is not None else False,
                      "FOS_training_effects": int(tn[named_i]) if named_i is not None else None,
                      "median_resolution_FOS": float(median_res[named_i]) if named_i is not None else None,
                      "genes_sha256": sha256_file(EXP_DIR / "genes.json")}, indent=1))
    return 0


def command_build(args):
    """Pass 2: effects for the benchmark genes, for every panel candidate and every training row. No fitting."""
    import tahoe_release as tr
    panels = read_json(EXP_DIR / "panels.json")
    genes = read_json(EXP_DIR / "genes.json")
    samples = tr.sample_table()
    symbols, _, _ = gene_panel()
    cols = np.array([g["column"] for g in genes["genes"]])
    bench = [g["symbol"] for g in genes["genes"]]
    veh = dict(np.load(LOCAL / "vehicle.npz", allow_pickle=True))
    line_order = list(veh["line_order"]); li = {c: i for i, c in enumerate(line_order)}
    veh_mean = veh["veh_mean"][:, :, cols].astype(np.float64)       # (plate, line, bench)
    veh_counts = veh["veh_counts"][:, :, cols].astype(np.float64)
    resolution = veh["resolution"][:, cols].astype(np.float64)      # (line, bench)
    lines_meta = panels["cell_lines"]; compounds = panels["compounds"]
    by_plate_panels = defaultdict(list)
    for pan in panels["panels"]:
        by_plate_panels[pan["plate"]].append(pan)
    panel_rows, train_rows = [], []
    plate_files = sorted((LOCAL / "plates").glob("plate*.npz"), key=lambda q: int(q.stem[5:]))
    for pf in plate_files:
        d = dict(np.load(pf, allow_pickle=True))
        plate = int(pf.stem[5:])
        value = normalized_plate(d)[:, :, cols]                     # (well, plate_line, bench)
        plate_lines = list(d["cell_lines"]); pli = {c: i for i, c in enumerate(plate_lines)}
        wells = list(d["wells"]); wi = {w: i for i, w in enumerate(wells)}
        cells = d["cells"]
        vm_p = veh_mean[plate - 1]; vc_p = veh_counts[plate - 1]

        def effect(well, line):
            a, b = wi[well], pli[line]
            lg = li[line]
            eff = value[a, b] - vm_p[lg]
            ok = (cells[a, b] >= MIN_CELLS) & (vc_p[lg] >= MIN_VEHICLE_COUNTS) & np.isfinite(eff)
            return np.where(ok, eff, np.nan).astype(np.float32), ok
        # panels on this plate
        for pan in by_plate_panels[plate]:
            line = pan["cell_line"]
            if line not in pli:
                continue
            for drug, well in zip(pan["compounds"], pan["wells"]):
                eff, ok = effect(well, line)
                panel_rows.append((pan["panel"], pan["category"], pan["dose_uM"], line, drug, eff, ok.astype(np.uint8)))
        # training rows: development compound x development line, all doses present
        first = {}
        for w in wells:
            r = samples[w]
            if not r["vehicle"]:
                first.setdefault((r["drug"], r["dose_uM"]), w)
        for (drug, dose), well in first.items():
            cm = compounds.get(drug)
            if cm is None or cm["held_out"]:
                continue
            for line in plate_lines:
                if line not in li or lines_meta.get(line, {}).get("held_out", True):
                    continue
                if cells[wi[well], pli[line]] < MIN_CELLS:
                    continue
                eff, ok = effect(well, line)
                if ok.any():
                    train_rows.append((drug, dose, line, plate, eff, ok.astype(np.uint8)))
        del d, value
        print(f"  built plate {plate}: {len(panel_rows)} panel rows, {len(train_rows)} train rows", flush=True)
    np.savez_compressed(
        LOCAL / "rows.npz",
        bench_symbols=np.array(bench), bench_columns=cols, line_order=np.array(line_order),
        resolution=resolution.astype(np.float32),
        p_panel=np.array([r[0] for r in panel_rows]), p_category=np.array([r[1] for r in panel_rows]),
        p_dose=np.array([r[2] for r in panel_rows], dtype=np.float64), p_line=np.array([r[3] for r in panel_rows]),
        p_drug=np.array([r[4] for r in panel_rows]),
        p_effect=np.stack([r[5] for r in panel_rows]) if panel_rows else np.zeros((0, len(cols)), np.float32),
        p_ok=np.stack([r[6] for r in panel_rows]) if panel_rows else np.zeros((0, len(cols)), np.uint8),
        t_drug=np.array([r[0] for r in train_rows]), t_dose=np.array([r[1] for r in train_rows], dtype=np.float64),
        t_line=np.array([r[2] for r in train_rows]), t_plate=np.array([r[3] for r in train_rows], dtype=np.int64),
        t_effect=np.stack([r[4] for r in train_rows]) if train_rows else np.zeros((0, len(cols)), np.float32),
        t_ok=np.stack([r[5] for r in train_rows]) if train_rows else np.zeros((0, len(cols)), np.uint8))
    audit = OrderedDict([
        ("panel_rows", len(panel_rows)), ("train_rows", len(train_rows)), ("benchmark_genes", len(cols)),
        ("panels_with_all_ten", int(sum(1 for _, g in _group_panels(panel_rows) if len(g) == PANEL_SIZE))),
        ("training_treatments", len({(r[0], r[1]) for r in train_rows})),
        ("training_lines", len({r[2] for r in train_rows})),
    ])
    write_json(EXP_DIR / "build-audit.json", audit)
    print(json.dumps(audit, indent=1))
    return 0


def _group_panels(panel_rows):
    g = defaultdict(list)
    for r in panel_rows:
        g[r[0]].append(r)
    return g.items()


# ============================================================ models

N_CELL_PCS = 16
RIDGE_GRID = (0.1, 1.0, 10.0, 100.0)
OWNGENE_RIDGE = (1.0, 10.0, 100.0)
ID_WEIGHTS = (0.0, 1.0, 4.0)


def load_rows():
    r = dict(np.load(LOCAL / "rows.npz", allow_pickle=True))
    return r


def line_features(line_order):
    """Per-line pretreatment features for the benchmark genes, from DepMap 24Q4 (never a Tahoe well).

    Returns (pc[line, k], zpre[line, bench_gene]) standardized on non-Tahoe reference models."""
    import cycle_response as cr
    splits = read_json(CYCLE_SPLITS)
    genes_doc = read_json(EXP_DIR / "genes.json")
    bench = [g["symbol"] for g in genes_doc["genes"]]
    ids = read_json(DEPMAP / "expression_ids.json")
    dep_genes = [g.split(" (")[0] for g in read_json(DEPMAP / "expression_genes.json")]
    x = np.load(DEPMAP / "expression.npy", mmap_mode="r")
    row_of = {m: i for i, m in enumerate(ids)}
    col_of = {g: i for i, g in enumerate(dep_genes)}
    tahoe_models = {c["depmap_model"] for c in splits["cell_lines"].values() if c.get("depmap_model")}
    ref = np.array([i for i, m in enumerate(ids) if m not in tahoe_models])
    bcol = np.array([col_of.get(g, -1) for g in bench])
    have = bcol >= 0
    ref_x = np.asarray(x[ref][:, bcol[have]], dtype=np.float64)
    mean, sd = ref_x.mean(0), ref_x.std(0) + 1e-9
    models = {c: v["depmap_model"] for c, v in splits["cell_lines"].items()}
    zpre = np.zeros((len(line_order), len(bench)))
    for i, c in enumerate(line_order):
        row = row_of.get(models.get(c))
        if row is None:
            continue
        v = np.asarray(x[row][bcol[have]], dtype=np.float64)
        zpre[i, have] = (v - mean) / sd
    # global PCs across all genes (reuse the reference SVD on the shared panel)
    keep = np.array([col_of[g] for g in dep_genes if g in col_of])   # all; use full expression PCs
    allref = np.asarray(x[ref], dtype=np.float64)
    gmean, gsd = allref.mean(0), allref.std(0) + 1e-9
    zref = (allref - gmean) / gsd
    _, _, vt = np.linalg.svd(zref, full_matrices=False)
    comps = vt[:N_CELL_PCS]
    pcsd = np.std(zref @ comps.T, axis=0) + 1e-9
    pc = np.zeros((len(line_order), N_CELL_PCS))
    for i, c in enumerate(line_order):
        row = row_of.get(models.get(c))
        if row is None:
            continue
        z = (np.asarray(x[row], dtype=np.float64) - gmean) / gsd
        pc[i] = (z @ comps.T) / pcsd
    return pc, zpre, np.array(bench)


def drug_fingerprints():
    """Morgan radius-2 2048-bit fingerprints per Tahoe drug, reused from cycle-response-1 features."""
    import cycle_response as cr
    arr = dict(np.load(CYCLE_FEATURES.with_suffix(".npz"), allow_pickle=True))
    meta = read_json(CYCLE_FEATURES)
    return {d: arr["fingerprints"][i] for i, d in enumerate(meta["drugs"])}


def tanimoto(a, B):
    """Tanimoto of one fingerprint a against each row of B (uint8 0/1)."""
    inter = B @ a
    union = a.sum() + B.sum(1) - inter
    return np.where(union > 0, inter / np.maximum(union, 1), 0.0)


def cross_cell_mean_table(rows):
    """Training mean effect per (compound, dose, gene) over training lines; NaN where no training value."""
    drug = rows["t_drug"]; dose = rows["t_dose"]; eff = rows["t_effect"].astype(np.float64)
    ok = rows["t_ok"].astype(bool)
    keys, inv = np.unique(np.char.add(np.char.add(drug.astype(str), "|"), dose.astype(str)), return_inverse=True)
    n_g = eff.shape[1]
    s = np.zeros((len(keys), n_g)); c = np.zeros((len(keys), n_g))
    np.add.at(s, (inv, slice(None)), np.where(ok, eff, 0.0))
    np.add.at(c, (inv, slice(None)), ok.astype(np.float64))
    with np.errstate(invalid="ignore"):
        mean = np.where(c > 0, s / c, np.nan)
    meta = []
    for k in keys:
        d, do = k.rsplit("|", 1)
        meta.append((d, float(do)))
    return mean, meta, c


def fit_candidate_only(mean, meta, fp_of, id_weight, lam_scale):
    """Kernel ridge over training compounds per dose; returns a predictor cand(drug, dose) -> effect vector."""
    doses = sorted({d for _, d in meta})
    by_dose = {}
    for dose in doses:
        idx = [i for i, (d, do) in enumerate(meta) if do == dose and np.isfinite(mean[i]).any()]
        if not idx:
            continue
        drugs = [meta[i][0] for i in idx]
        fp = np.array([fp_of[d] for d in drugs], dtype=np.float64)
        Y = np.nan_to_num(mean[idx])
        present = np.isfinite(mean[idx]).astype(np.float64)
        K = fp @ fp.T
        union = fp.sum(1)[:, None] + fp.sum(1)[None, :] - K
        T = np.where(union > 0, K / np.maximum(union, 1), 0.0)
        G = id_weight * np.eye(len(idx)) + T
        lam = lam_scale * np.trace(G) / len(idx)
        alpha = np.linalg.solve(G + lam * np.eye(len(idx)), Y)
        by_dose[dose] = {"drugs": drugs, "fp": fp, "alpha": alpha, "id_weight": id_weight,
                         "present_mean": np.where(present.sum(0) > 0, (Y * present).sum(0) / np.maximum(present.sum(0), 1), 0.0)}
    bar = {dose: by_dose[dose]["present_mean"] for dose in by_dose}
    return by_dose, bar


def cand_predict(by_dose, drug, dose, fp_of):
    m = by_dose.get(dose)
    if m is None:
        return None
    a = fp_of[drug].astype(np.float64)
    inter = m["fp"] @ a
    union = m["fp"].sum(1) + a.sum() - inter
    t = np.where(union > 0, inter / np.maximum(union, 1), 0.0)
    same = np.array([1.0 if d == drug else 0.0 for d in m["drugs"]])
    k = m["id_weight"] * same + t
    return k @ m["alpha"]


def ccm_predict(mean, meta, drug, dose, fp_of):
    """cross_cell_mean with nearest-training-compound fallback for a held-out compound at that dose."""
    at = {d: i for i, (d, do) in enumerate(meta) if do == dose}
    if drug in at and np.isfinite(mean[at[drug]]).any():
        return mean[at[drug]], "own training mean"
    pool = [d for d in at if np.isfinite(mean[at[d]]).any()]
    if not pool:
        return None, "no training compound at this dose"
    B = np.array([fp_of[d] for d in pool], dtype=np.float64)
    t = tanimoto(fp_of[drug].astype(np.float64), B)
    j = int(np.argmax(t))
    return mean[at[pool[j]]], f"nearest training compound {pool[j]} (Tanimoto {t[j]:.2f})"



# ============================================================ train and predict

def _ccm_from_idx(eff, ok, drug, dose, keep):
    """cross_cell_mean table computed over a subset of training rows (for cross-validation)."""
    key = np.char.add(np.char.add(drug.astype(str), "|"), dose.astype(str))
    sub = np.where(keep)[0]
    keys, inv = np.unique(key[sub], return_inverse=True)
    n_g = eff.shape[1]
    s = np.zeros((len(keys), n_g)); c = np.zeros((len(keys), n_g))
    np.add.at(s, (inv, slice(None)), np.where(ok[sub], eff[sub], 0.0))
    np.add.at(c, (inv, slice(None)), ok[sub].astype(np.float64))
    with np.errstate(invalid="ignore"):
        mean = np.where(c > 0, s / c, np.nan)
    meta = [(k.rsplit("|", 1)[0], float(k.rsplit("|", 1)[1])) for k in keys]
    return mean, meta


def fit_interaction(cand_row, train_eff, train_ok, pc_row, zpre_row, lam_b, lam_a):
    """Cell main effect B (per gene over PCs) then own-gene interaction a_g, on training residuals."""
    res1 = np.where(train_ok, train_eff - cand_row, np.nan)
    w = train_ok.astype(np.float64)
    P = pc_row                                  # (n_rows, K)
    R = np.nan_to_num(res1) * w
    PtP = P.T @ (P * w.sum(1, keepdims=True) / np.maximum(w.sum(1, keepdims=True), 1))  # weight rows equally
    PtP = P.T @ P
    B = np.linalg.solve(PtP + lam_b * np.eye(P.shape[1]), P.T @ R)       # (K, n_gene)
    cell_main = P @ B                           # (n_rows, n_gene)
    res2 = np.where(train_ok, res1 - cell_main, np.nan)
    f = (cand_row - cand_bar_rowwise(cand_row)) * zpre_row              # (n_rows, n_gene)
    fm = np.where(train_ok, f, 0.0); rm = np.nan_to_num(res2) * w
    a = (fm * rm).sum(0) / (np.maximum((fm * fm).sum(0), 0) + lam_a)
    return B, a


def cand_bar_rowwise(cand_row):
    """Mean candidate_only prediction over the rows that share a (line) context is not available here;
    use the global per-gene mean of the candidate predictions as the centring constant."""
    return cand_row.mean(0, keepdims=True)


def _assemble_training_matrices(rows, by_dose, bar, fp_of, line_i, pc, zpre):
    """For every training row: the candidate_only prediction, pretreatment PC and own-gene z, aligned to genes."""
    drug = rows["t_drug"]; dose = rows["t_dose"]; line = rows["t_line"]
    eff = rows["t_effect"].astype(np.float64); ok = rows["t_ok"].astype(bool)
    n_g = eff.shape[1]
    cand = np.full((len(drug), n_g), np.nan)
    cache = {}
    for i in range(len(drug)):
        k = (drug[i], float(dose[i]))
        if k not in cache:
            cache[k] = cand_predict(by_dose, drug[i], float(dose[i]), fp_of)
        if cache[k] is not None:
            cand[i] = cache[k]
    pc_row = np.array([pc[line_i[c]] for c in line])
    z_row = np.array([zpre[line_i[c]] for c in line])
    good = np.isfinite(cand).all(1)
    return cand, pc_row, z_row, eff, ok, good


def command_train(args):
    import tahoe_release as tr
    _t0 = time.time()
    def _tick(msg):
        print(f"  [{(time.time() - _t0) / 60:5.1f} min] {msg}", flush=True)
    rows = load_rows()
    panels = read_json(EXP_DIR / "panels.json")
    splits = read_json(CYCLE_SPLITS)
    fp_of = drug_fingerprints()
    _tick("rows, panels, splits, fingerprints loaded")
    pc, zpre, bench = line_features(list(rows["line_order"]))
    _tick(f"line features (PC + own-gene z) ready: {pc.shape[0]} lines, {len(bench)} genes")
    line_order = list(rows["line_order"]); line_i = {c: i for i, c in enumerate(line_order)}
    mean, meta, _ = cross_cell_mean_table(rows)
    # tune candidate_only id_weight and lam by 5-fold line CV on a gene subsample
    gsub = np.arange(0, len(bench), max(1, len(bench) // 200))
    fold_of = {c: splits["cell_lines"][c]["split"] for c in line_order}
    folds = sorted({fold_of[c] for c in line_order if fold_of[c] != "reserved"})
    drug_t = rows["t_drug"]; dose_t = rows["t_dose"]; line_t = rows["t_line"]
    eff_t = rows["t_effect"].astype(np.float64); ok_t = rows["t_ok"].astype(bool)

    def cv_candidate(id_weight, lam_scale):
        se, n = 0.0, 0
        for f in folds:
            held = np.array([fold_of[c] == f for c in line_t])
            m_sub, meta_sub = _ccm_from_idx(eff_t[:, gsub], ok_t[:, gsub], drug_t, dose_t, ~held)
            by_dose, _ = fit_candidate_only(m_sub, meta_sub, fp_of, id_weight, lam_scale)
            for i in np.where(held)[0]:
                p = cand_predict(by_dose, drug_t[i], float(dose_t[i]), fp_of)
                if p is None:
                    continue
                m = ok_t[i, gsub]
                se += float(np.sum((p[m] - eff_t[i, gsub][m]) ** 2)); n += int(m.sum())
        return se / max(n, 1)

    _tick("cross-cell-mean table built; tuning candidate_only (9-point grid x folds)")
    cand_grid = [(iw, ls) for iw in ID_WEIGHTS for ls in (0.001, 0.01, 0.1)]
    cand_scores = {}
    for gi, g in enumerate(cand_grid):
        cand_scores[g] = cv_candidate(*g)
        _tick(f"  candidate CV {gi + 1}/{len(cand_grid)} id_weight={g[0]} lam_scale={g[1]} mse={cand_scores[g]:.4f}")
    best_cand = min(cand_scores, key=cand_scores.get)
    by_dose_full, bar = fit_candidate_only(mean, meta, fp_of, *best_cand)
    cand, pc_row, z_row, teff, tok, good = _assemble_training_matrices(rows, by_dose_full, bar, fp_of, line_i, pc, zpre)
    _tick(f"candidate_only fit (best {best_cand}); tuning interaction (9-point grid x folds)")

    cand_gsub_mean = cand[:, gsub].mean(0)   # centring constant; independent of the held row (hoisted out of the loop)
    def cv_interaction(lam_b, lam_a):
        se, n = 0.0, 0
        for f in folds:
            held = np.array([fold_of[c] == f for c in line_t])
            tr_m = good & ~held
            B, a = fit_interaction(cand[tr_m][:, gsub], teff[tr_m][:, gsub], tok[tr_m][:, gsub],
                                   pc_row[tr_m], z_row[tr_m][:, gsub], lam_b, lam_a)
            for i in np.where(good & held)[0]:
                pred = cand[i, gsub] + pc_row[i] @ B + a * (cand[i, gsub] - cand_gsub_mean) * z_row[i, gsub]
                m = tok[i, gsub]
                se += float(np.sum((pred[m] - teff[i, gsub][m]) ** 2)); n += int(m.sum())
        return se / max(n, 1)

    int_grid = [(lb, la) for lb in (1.0, 10.0, 100.0) for la in OWNGENE_RIDGE]
    int_scores = {}
    for gi, g in enumerate(int_grid):
        int_scores[g] = cv_interaction(*g)
        _tick(f"  interaction CV {gi + 1}/{len(int_grid)} lam_cell={g[0]} lam_own={g[1]} mse={int_scores[g]:.4f}")
    best_int = min(int_scores, key=int_scores.get)
    B, a = fit_interaction(cand[good][:, :], teff[good], tok[good], pc_row[good], z_row[good], *best_int)
    _tick(f"interaction fit (best {best_int}); writing model")
    cand_global_mean = cand[good].mean(0)
    np.savez_compressed(LOCAL / "model.npz", B=B, a=a, cand_global_mean=cand_global_mean, bench=bench,
                        line_order=np.array(line_order), pc=pc, zpre=zpre,
                        **{f"alpha_{d:g}": by_dose_full[d]["alpha"] for d in by_dose_full},
                        **{f"drugs_{d:g}": np.array(by_dose_full[d]["drugs"]) for d in by_dose_full},
                        **{f"fp_{d:g}": by_dose_full[d]["fp"].astype(np.uint8) for d in by_dose_full},
                        **{f"idw_{d:g}": np.array(by_dose_full[d]["id_weight"]) for d in by_dose_full},
                        ccm_mean=mean, ccm_drug=np.array([m[0] for m in meta]),
                        ccm_dose=np.array([m[1] for m in meta], dtype=np.float64))
    model = OrderedDict([
        ("format", "qhl-helios-shortlist-model/1"), ("experiment_id", EXPERIMENT), ("made_utc", utc_now()),
        ("version", "helios-shortlist-0.1.0"),
        ("inputs", OrderedDict(rows_sha256=sha256_file(LOCAL / "rows.npz"),
                               genes_sha256=sha256_file(EXP_DIR / "genes.json"),
                               panels_sha256=sha256_file(EXP_DIR / "panels.json"),
                               splits_sha256=sha256_file(CYCLE_SPLITS))),
        ("candidate_only", OrderedDict(id_weight=best_cand[0], lam_scale=best_cand[1],
                                       cv_mse=cand_scores[best_cand])),
        ("cell_aware", OrderedDict(cell_pcs=N_CELL_PCS, lam_cell_main=best_int[0], lam_own_gene=best_int[1],
                                   cv_mse=int_scores[best_int], own_gene_coef_mean=float(np.nanmean(a)))),
        ("training_rows", int(good.sum())), ("benchmark_genes", len(bench)),
        ("note", "Fitted on the development block only (development scaffolds x development cell lines). "
                 "Pretreatment features are DepMap 24Q4, standardized on non-Tahoe reference models."),
    ])
    write_json(EXP_DIR / "model.json", model)
    print(json.dumps({"candidate_only": model["candidate_only"], "cell_aware": model["cell_aware"],
                      "training_rows": int(good.sum())}, indent=1))
    return 0



# ============================================================ predict (labels held out)

def load_model():
    m = dict(np.load(LOCAL / "model.npz", allow_pickle=True))
    doses = sorted({float(k.split("_", 1)[1]) for k in m if k.startswith("alpha_")})
    by_dose = {}
    for d in doses:
        key = f"{d:g}"
        by_dose[d] = {"drugs": list(m[f"drugs_{key}"]), "fp": m[f"fp_{key}"].astype(np.float64),
                      "alpha": m[f"alpha_{key}"], "id_weight": float(m[f"idw_{key}"])}
    ccm_meta = list(zip([x for x in m["ccm_drug"]], [float(x) for x in m["ccm_dose"]]))
    return m, by_dose, ccm_meta


def command_predict(args):
    panels = read_json(EXP_DIR / "panels.json")
    genes = read_json(EXP_DIR / "genes.json")
    fp_of = drug_fingerprints()
    m, by_dose, ccm_meta = load_model()
    bench = list(m["bench"]); nb = len(bench)
    line_order = list(m["line_order"]); li = {c: i for i, c in enumerate(line_order)}
    B = m["B"]; a = m["a"]; pc = m["pc"]; zpre = m["zpre"]; cgm = m["cand_global_mean"]; ccm_mean = m["ccm_mean"]
    veh = dict(np.load(LOCAL / "vehicle.npz", allow_pickle=True))
    cols = np.array([g["column"] for g in genes["genes"]])
    veh_counts = veh["veh_counts"][:, :, cols].astype(np.float64)       # (plate, line, bench)
    resolution = veh["resolution"][:, cols].astype(np.float64)          # (line_full, bench)
    vline = list(veh["line_order"]); vli = {c: i for i, c in enumerate(vline)}
    plist = panels["panels"]
    npanel = len(plist)
    pred = {k: np.full((npanel, nb, PANEL_SIZE), np.nan, dtype=np.float32) for k in ("ccm", "candidate_only", "cell_aware")}
    elig = np.zeros((npanel, nb), dtype=bool)
    withhold = np.zeros((npanel, nb), dtype=bool)
    cand_cache = {}
    ccm_cache = {}
    for pi, pan in enumerate(plist):
        line, dose, plate = pan["cell_line"], float(pan["dose_uM"]), pan["plate"]
        drugs = pan["compounds"]
        vc = veh_counts[plate - 1, vli[line]]                          # (bench,)
        res_line = resolution[vli[line]]
        gene_ok = (vc >= MIN_VEHICLE_COUNTS) & np.isfinite(res_line) & (res_line > 0)
        elig[pi] = gene_ok
        cand_c = np.zeros((PANEL_SIZE, nb)); ccm_c = np.zeros((PANEL_SIZE, nb))
        for j, dr in enumerate(drugs):
            ck = (dr, dose)
            if ck not in cand_cache:
                cand_cache[ck] = cand_predict(by_dose, dr, dose, fp_of)
                ccm_cache[ck] = ccm_predict(ccm_mean, ccm_meta, dr, dose, fp_of)[0]
            cand_c[j] = np.nan_to_num(cand_cache[ck]) if cand_cache[ck] is not None else 0.0
            ccm_c[j] = np.nan_to_num(ccm_cache[ck]) if ccm_cache[ck] is not None else 0.0
        cell_c = cand_c + (pc[li[line]] @ B)[None, :] + a[None, :] * (cand_c - cgm[None, :]) * zpre[li[line]][None, :]
        pred["ccm"][pi] = ccm_c.T.astype(np.float32)
        pred["candidate_only"][pi] = cand_c.T.astype(np.float32)
        pred["cell_aware"][pi] = cell_c.T.astype(np.float32)
        span = cell_c.max(0) - cell_c.min(0)
        withhold[pi] = span < (TIE_Z * res_line)
    np.savez_compressed(
        LOCAL / "predictions.npz",
        panel=np.array([p["panel"] for p in plist]), category=np.array([p["category"] for p in plist]),
        dose=np.array([p["dose_uM"] for p in plist], dtype=np.float64),
        line=np.array([p["cell_line"] for p in plist]),
        compounds=np.array([p["compounds"] for p in plist]), bench=np.array(bench),
        elig=elig, withhold=withhold, resolution=resolution, vline=np.array(vline),
        pred_ccm=pred["ccm"], pred_candidate_only=pred["candidate_only"], pred_cell_aware=pred["cell_aware"])
    audit = OrderedDict([
        ("panels", npanel), ("benchmark_genes", nb),
        ("panel_gene_pairs_eligible", int(elig.sum())),
        ("eligible_pairs_withheld_by_cell_aware", int((withhold & elig).sum())),
        ("model_version", read_json(EXP_DIR / "model.json")["version"]),
        ("labels_read", "none: predict uses pretreatment inputs, training effects and vehicle-well resolution only"),
        ("predictions_sha256_after_lock", "computed by lock"),
    ])
    write_json(EXP_DIR / "predict-audit.json", audit)
    print(json.dumps(audit, indent=1))
    return 0



# ============================================================ lock

LOCK_INPUTS = ("rows.npz", "model.npz", "predictions.npz")
LOCK_EXP = ("plan.json", "panels.json", "genes.json", "model.json", "predict-audit.json")


def command_lock(args):
    doc = OrderedDict([
        ("format", "qhl-helios-shortlist-lock/1"), ("experiment_id", EXPERIMENT), ("made_utc", utc_now()),
        ("model_version", read_json(EXP_DIR / "model.json")["version"]),
        ("statement", "Predictions, panels, the model and the gene list are fixed here. The measured held-out "
                      "effects have not been read into any prediction; score reveals them. Tahoe-100M is a "
                      "DEVELOPMENT benchmark for QHL."),
        ("local_inputs_sha256", OrderedDict((n, sha256_file(LOCAL / n)) for n in LOCK_INPUTS)),
        ("committed_sha256", OrderedDict((n, sha256_file(EXP_DIR / n)) for n in LOCK_EXP)),
    ])
    write_json(EXP_DIR / "lock.json", doc)
    print(json.dumps({"lock_sha256": sha256_file(EXP_DIR / "lock.json"),
                      "predictions_sha256": doc["local_inputs_sha256"]["predictions.npz"]}, indent=1))
    return 0


def _committed_and_pushed(path):
    rel = str(Path(path).resolve().relative_to(ROOT))
    try:
        head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
        in_head = subprocess.run(["git", "cat-file", "-e", f"HEAD:{rel}"], cwd=ROOT, capture_output=True).returncode == 0
        branches = subprocess.run(["git", "branch", "-r", "--contains", head], cwd=ROOT, capture_output=True, text=True).stdout
        return in_head and "origin/" in branches
    except Exception:
        return False


# ============================================================ score

def _desirability(eff, direction):
    return -eff if direction == "decrease" else eff


def _panel_measured(rows, bench_n):
    """(panel, drug) -> (effect over bench genes, ok mask)."""
    out = {}
    pe = rows["p_effect"].astype(np.float64); po = rows["p_ok"].astype(bool)
    pp = rows["p_panel"]; pd = rows["p_drug"]
    for i in range(len(pp)):
        out[(str(pp[i]), str(pd[i]))] = (pe[i], po[i])
    return out


def _score_pairs(P, measured, direction, models):
    """For each (panel, eligible gene) with all ten measured, the per-model picks and metrics."""
    bench = list(P["bench"]); nb = len(bench)
    panels = list(P["panel"]); comps = P["compounds"]; lines = list(P["line"]); cats = list(P["category"])
    res = P["resolution"]; vline = {c: i for i, c in enumerate(P["vline"])}
    elig = P["elig"]; withhold = P["withhold"]
    recs = []
    for pi, pan in enumerate(panels):
        drugs = list(comps[pi]); line = lines[pi]; rl = res[vline[line]]
        meas = np.full((PANEL_SIZE, nb), np.nan); mok = np.zeros((PANEL_SIZE, nb), bool)
        for j, dr in enumerate(drugs):
            e, o = measured.get((str(pan), str(dr)), (None, None))
            if e is not None:
                meas[j] = e; mok[j] = o
        full = mok.all(0) & elig[pi]
        for g in np.where(full)[0]:
            tol = TIE_Z * rl[g]
            s_meas = _desirability(meas[:, g], direction)
            order = np.argsort(-s_meas, kind="stable")
            best = s_meas[order[0]]; third = s_meas[order[2]]
            best_set = s_meas >= best - tol - 1e-12
            top3_set = s_meas >= third - tol - 1e-12
            row = {"panel": str(pan), "category": cats[pi], "gene": bench[g], "line": line,
                   "resolution": float(rl[g]), "measured": s_meas.copy(), "meas_rank": _ranks(s_meas),
                   "best_set": best_set, "top3_set": top3_set, "withheld_cell": bool(withhold[pi, g])}
            for name, arr in models.items():
                sp = _desirability(arr[pi, g, :], direction)
                picks = np.argsort(-sp, kind="stable")[:PICKS]
                row[name] = {
                    "picks": picks.tolist(),
                    "best_in_top3": bool(best_set[picks].any()),
                    "recovered": int(top3_set[picks].sum()),
                    "regret": float(best - s_meas[picks[0]]),
                    "abs_error": float(np.nanmean(np.abs(arr[pi, g, :] - meas[:, g]))),
                    "pred_span": float(sp.max() - sp.min()),
                    "pred_tie_34": bool(abs(np.sort(sp)[::-1][2] - np.sort(sp)[::-1][3]) < tol),
                }
            recs.append(row)
    return recs


def _ranks(s):
    order = np.argsort(-s, kind="stable")
    r = np.empty(len(s), int); r[order] = np.arange(1, len(s) + 1)
    return r.tolist()


def _agg(recs, models, key):
    out = {}
    for name in models:
        vals = [r[name][key] for r in recs]
        out[name] = float(np.mean(vals)) if vals else None
    return out


def _cluster_boot(recs, models, group_of, metric, draws=BOOT_DRAWS, seed=0):
    """Percentile interval and paired cell_aware-minus-baseline, resampling independent groups.

    Resampling whole groups, a draw's mean over its (repeated) members equals the group-weighted
    ratio sum(group metric sums) / sum(group member counts); precompute those per group and keep the
    exact per-draw rng.choice so the result matches the member-by-member computation."""
    rng = np.random.default_rng(seed)
    base = "candidate_only"
    groups = defaultdict(list)
    for i, r in enumerate(recs):
        groups[group_of(r)].append(i)
    keys = list(groups)
    nk = len(keys)
    gcell = np.array([sum(recs[i]["cell_aware"][metric] for i in groups[k]) for k in keys], dtype=np.float64)
    gbase = np.array([sum(recs[i][base][metric] for i in groups[k]) for k in keys], dtype=np.float64)
    gn = np.array([len(groups[k]) for k in keys], dtype=np.float64)
    cell = np.empty(draws); basel = np.empty(draws); diffs = np.empty(draws)
    for t in range(draws):
        pick = rng.choice(nk, nk, replace=True)
        cnt = np.bincount(pick, minlength=nk).astype(np.float64)
        denom = cnt @ gn
        c = (cnt @ gcell) / denom; b = (cnt @ gbase) / denom
        cell[t] = c; basel[t] = b; diffs[t] = c - b
    q = lambda x: [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))]
    return {"cell_aware_ci": q(cell), "candidate_only_ci": q(basel),
            "paired_diff": float(np.mean(diffs)), "paired_diff_ci": q(diffs),
            "prob_cell_aware_better": float(np.mean(diffs > 0))}



def _zero_reference(recs):
    """Exact expectation of the metrics for three picks drawn at random (the zero-change reference)."""
    from math import comb
    bi, rec, reg = [], [], []
    for r in recs:
        n = PANEL_SIZE; k = PICKS
        nb_best = int(r["best_set"].sum()); nt = int(r["top3_set"].sum())
        bi.append(1 - comb(n - nb_best, k) / comb(n, k) if n - nb_best >= k else 1.0)
        rec.append(k * nt / n)
        best = r["measured"].max()
        reg.append(float(best - r["measured"].mean()))
    return {"best_in_top3": float(np.mean(bi)) if bi else None,
            "recovered": float(np.mean(rec)) if rec else None,
            "regret": float(np.mean(reg)) if reg else None}


def _by_category(recs, models, direction):
    out = OrderedDict()
    cats = ["familiar_compound_unseen_line", "unseen_scaffold_familiar_line", "unseen_scaffold_unseen_line"]
    for cat in cats:
        sub = [r for r in recs if r["category"] == cat]
        if not sub:
            continue
        ans = [r for r in sub if not r["withheld_cell"]]
        changed = [r for r in sub if r["cell_aware"]["picks"] != r["candidate_only"]["picks"]]
        helped = sum(r["cell_aware"]["recovered"] > r["candidate_only"]["recovered"] for r in changed)
        hurt = sum(r["cell_aware"]["recovered"] < r["candidate_only"]["recovered"] for r in changed)
        out[cat] = OrderedDict([
            ("panel_gene_pairs", len(sub)),
            ("answered_share", round(len(ans) / len(sub), 4)),
            ("withheld_share", round(1 - len(ans) / len(sub), 4)),
            ("best_in_top3", _agg(sub, models, "best_in_top3")),
            ("recovered", _agg(sub, models, "recovered")),
            ("regret", _agg(sub, models, "regret")),
            ("abs_error", _agg(sub, models, "abs_error")),
            ("zero_change_reference", _zero_reference(sub)),
            ("cell_profile_changed_top3", OrderedDict([
                ("share", round(len(changed) / len(sub), 4)),
                ("helped", helped), ("hurt", hurt), ("neutral", len(changed) - helped - hurt),
                ("net_recovered_gain", round(_agg(changed, {"cell_aware": None}, "recovered")["cell_aware"]
                                             - _agg(changed, {"candidate_only": None}, "recovered")["candidate_only"], 4)
                 if changed else 0.0)])),
            ("predicted_tie_34_share", round(np.mean([r["cell_aware"]["pred_tie_34"] for r in sub]), 4)),
        ])
    return out


def _group_for(r):
    return r["line"] if r["category"] == "unseen_scaffold_familiar_line" else r["line"]   # clustered by cell line


def _worked_example(P, measured, direction="decrease"):
    panels = list(P["panel"]); bench = list(P["bench"])
    gfos = bench.index(NAMED_GENE) if NAMED_GENE in bench else None
    # The documented example: FOS in A549 (CVCL_0023) at 5 uM, category A. Match the dose with its
    # delimiters ("-5uM-"), never the bare "5uM" that also occurs inside "0.05uM", and require FOS eligible.
    def _match(p, i):
        return (p.startswith("A-") and "CVCL_0023" in p and "-5uM-" in p
                and gfos is not None and bool(P["elig"][i, gfos]))
    want = next((p for i, p in enumerate(panels) if p.endswith("-01") and _match(p, i)), None)
    if want is None:
        want = next((p for i, p in enumerate(panels) if _match(p, i)), None)
    if want is None:
        return None
    pi = panels.index(want); comps = list(P["compounds"][pi])
    g = gfos if (gfos is not None and P["elig"][pi, gfos]) else None
    if g is None:
        g = next((i for i in range(len(bench)) if P["elig"][pi, i]), None)
    meas = np.array([measured.get((want, d), (np.full(len(bench), np.nan), None))[0][g] for d in comps])
    if not np.isfinite(meas).all():
        return None
    rl = P["resolution"][list(P["vline"]).index(P["line"][pi])][g]; tol = TIE_Z * rl
    cell = P["pred_cell_aware"][pi, g]; base = P["pred_ccm"][pi, g]
    s_m = _desirability(meas, direction); s_c = _desirability(cell, direction); s_b = _desirability(base, direction)
    def ranks(x): r = np.empty(len(x), int); r[np.argsort(-x, kind="stable")] = np.arange(1, len(x) + 1); return r
    rm, rc, rb = ranks(s_m), ranks(s_c), ranks(s_b)
    rows = []
    for j, d in enumerate(comps):
        rows.append(OrderedDict([
            ("candidate", d), ("predicted_effect", round(float(cell[j]), 4)), ("predicted_rank", int(rc[j])),
            ("measured_effect", round(float(meas[j]), 4)), ("measured_rank", int(rm[j])),
            ("baseline_rank", int(rb[j])),
            ("unresolved_from_neighbour", bool(np.sum(np.abs(s_m - s_m[j]) < tol) > 1))]))
    rows.sort(key=lambda r: r["predicted_rank"])
    return OrderedDict([("panel", want), ("gene", bench[g]), ("cell_line", P["line"][pi]),
                        ("direction", direction), ("unit", EFFECT_UNIT), ("resolution", round(float(rl), 4)),
                        ("tie_tolerance", round(float(tol), 4)), ("rows", rows)])


def command_score(args):
    if not (EXP_DIR / "lock.json").exists():
        raise SystemExit("no lock.json; run: python src/helios_shortlist.py lock, then commit and push it")
    if not args.allow_unpushed and not _committed_and_pushed(EXP_DIR / "lock.json"):
        raise SystemExit("lock.json is not committed and pushed. Commit and push it before scoring.")
    if (EXP_DIR / "result.json").exists() and not args.again:
        raise SystemExit("result.json exists; the held-out test is scored once. Use --again only to reproduce bit-for-bit.")
    lock = read_json(EXP_DIR / "lock.json")
    for n, h in lock["local_inputs_sha256"].items():
        if sha256_file(LOCAL / n) != h:
            raise SystemExit(f"{n} changed since the lock. Scoring the locked predictions only.")
    P = dict(np.load(LOCAL / "predictions.npz", allow_pickle=True))
    rows = load_rows()
    measured = _panel_measured(rows, len(P["bench"]))
    models = {"ccm": P["pred_ccm"], "candidate_only": P["pred_candidate_only"], "cell_aware": P["pred_cell_aware"]}
    result = OrderedDict([
        ("format", "qhl-helios-shortlist-result/1"), ("experiment_id", EXPERIMENT), ("scored_utc", utc_now()),
        ("status", "DEVELOPMENT benchmark on Tahoe-100M (used in earlier QHL work). Not an independent confirmation."),
        ("model_version", read_json(EXP_DIR / "model.json")["version"]),
        ("lock_sha256", sha256_file(EXP_DIR / "lock.json")),
        ("effect_unit", EFFECT_UNIT), ("tie_rule", f"two effects within {TIE_Z} x assay resolution are unresolved"),
        ("directions", OrderedDict()),
    ])
    _t0 = time.time()
    for direction in ("decrease", "increase"):
        recs = _score_pairs(P, measured, direction, models)
        print(f"  [{(time.time()-_t0)/60:5.1f} min] {direction}: scored {len(recs)} panel-gene pairs", flush=True)
        by_cat = _by_category(recs, models, direction)
        prim = [r for r in recs if r["category"] == "familiar_compound_unseen_line"]
        boot = _cluster_boot(prim, models, _group_for, "recovered") if prim else None
        print(f"  [{(time.time()-_t0)/60:5.1f} min] {direction}: category aggregates + bootstrap done", flush=True)
        result["directions"][direction] = OrderedDict([
            ("scored_panel_gene_pairs", len(recs)),
            ("by_category", by_cat),
            ("primary", OrderedDict([
                ("question", "recovered of three, familiar_compound_unseen_line, cell_aware vs candidate_only"),
                ("cell_aware_recovered", by_cat.get("familiar_compound_unseen_line", {}).get("recovered", {}).get("cell_aware")),
                ("candidate_only_recovered", by_cat.get("familiar_compound_unseen_line", {}).get("recovered", {}).get("candidate_only")),
                ("bootstrap_cluster", "cell line (independent group)"),
                ("paired", boot)])),
        ])
    result["worked_example"] = _worked_example(P, measured, "decrease")
    write_json(EXP_DIR / "result.json", result)
    # the worked-example ten-row table as CSV for the workspace
    we = result["worked_example"]
    if we:
        lines = ["candidate,predicted_effect,predicted_rank,measured_effect,measured_rank,baseline_rank,unresolved_from_neighbour"]
        for r in we["rows"]:
            lines.append(",".join(str(r[k]) for k in ("candidate", "predicted_effect", "predicted_rank",
                         "measured_effect", "measured_rank", "baseline_rank", "unresolved_from_neighbour")))
        (EXP_DIR / "worked-example.csv").write_text("\n".join(lines) + "\n")
    print(json.dumps({"primary_decrease": result["directions"]["decrease"]["primary"],
                      "worked_example_panel": we["panel"] if we else None,
                      "result_sha256": sha256_file(EXP_DIR / "result.json")}, indent=1))
    return 0



# ============================================================ rank (one case, from the trained model)

def command_rank(args):
    panels = read_json(EXP_DIR / "panels.json")
    genes = read_json(EXP_DIR / "genes.json")
    fp_of = drug_fingerprints()
    m, by_dose, ccm_meta = load_model()
    bench = list(m["bench"]); li = {c: i for i, c in enumerate(list(m["line_order"]))}
    name_to_cvcl = {v["name"]: c for c, v in panels["cell_lines"].items()}
    line = args.cell_line if args.cell_line in li else name_to_cvcl.get(args.cell_line)
    if line is None or line not in li:
        raise SystemExit(f"cell line '{args.cell_line}' is not an eligible held-out or training line in this benchmark")
    gene = args.gene
    if gene not in bench:
        raise SystemExit(f"gene '{gene}' is not in the benchmark gene list (genes.json)")
    g = bench.index(gene)
    dose = float(args.dose)
    candidates = [c.strip() for c in args.candidates.split(",") if c.strip()] if args.candidates else None
    if candidates is None:
        pan = next((p for p in panels["panels"] if p["cell_line"] == line and p["dose_uM"] == dose), None)
        if pan is None:
            raise SystemExit("no frozen panel for this line and dose; pass --candidates")
        candidates = pan["compounds"]
    missing = [c for c in candidates if c not in fp_of]
    if missing:
        raise SystemExit(f"no usable structure for: {', '.join(missing)}")
    B, a, pc, zpre, cgm, ccm_mean = m["B"], m["a"], m["pc"], m["zpre"], m["cand_global_mean"], m["ccm_mean"]
    res = dict(np.load(LOCAL / "vehicle.npz", allow_pickle=True)) if (LOCAL / "vehicle.npz").exists() else None
    out_rows = []
    for c in candidates:
        cand = cand_predict(by_dose, c, dose, fp_of)
        ccm, note = ccm_predict(ccm_mean, ccm_meta, c, dose, fp_of)
        cell = cand[g] + pc[li[line]] @ B[:, g] + a[g] * (cand[g] - cgm[g]) * zpre[li[line], g]
        n_train = int(np.sum((m["ccm_drug"] == c) & (m["ccm_dose"] == dose)))
        out_rows.append({"candidate": c, "predicted_effect": float(cell), "baseline_effect": float(ccm[g]),
                         "candidate_only_effect": float(cand[g]),
                         "in_training": n_train > 0, "coverage_note": note})
    s_of = lambda e: -e if args.direction == "decrease" else e
    order = sorted(range(len(out_rows)), key=lambda i: -s_of(out_rows[i]["predicted_effect"]))
    for rank, i in enumerate(order, 1):
        out_rows[i]["predicted_rank"] = rank
        out_rows[i]["picked"] = rank <= PICKS
    span = max(s_of(r["predicted_effect"]) for r in out_rows) - min(s_of(r["predicted_effect"]) for r in out_rows)
    rl = float(res["resolution"][list(res["line_order"]).index(line), genes["genes"][g]["column"]]) if res else None
    withheld = rl is not None and span < TIE_Z * rl
    doc = OrderedDict([
        ("experiment", EXPERIMENT), ("status", "DEVELOPMENT model on Tahoe-100M; research use only; no treatment recommendation"),
        ("selection", OrderedDict(cell_line=line, cell_line_name=panels["cell_lines"][line]["name"], gene=gene,
                                  gene_ensembl=genes["genes"][g]["ensembl"], direction=args.direction, dose_uM=dose,
                                  exposure_hours=EXPOSURE_H, reference_control=f"{VEHICLE} vehicle wells", unit=EFFECT_UNIT)),
        ("cell_line_held_out", panels["cell_lines"][line]["held_out"]),
        ("assay_resolution", rl), ("withheld", withheld),
        ("withheld_reason", "the ten predictions span less than the assay could resolve" if withheld else None),
        ("top_three", [out_rows[i]["candidate"] for i in order[:PICKS]]),
        ("candidates", sorted(out_rows, key=lambda r: r["predicted_rank"])),
        ("uncertainty", "no calibrated per-prediction interval; see experiments/helios-shortlist-1/result.json for held-out accuracy by category"),
    ])
    print(json.dumps(doc, indent=1))
    return 0



# ============================================================ separate-plate robustness (post-lock)

def _refit(rows, keep_rows, best_cand, best_int, fp_of, pc, zpre, line_i, gsub=None):
    """Refit cross_cell_mean, candidate_only and the interaction on a subset of training rows."""
    drug = rows["t_drug"][keep_rows]; dose = rows["t_dose"][keep_rows]; line = rows["t_line"][keep_rows]
    eff = rows["t_effect"][keep_rows].astype(np.float64); ok = rows["t_ok"][keep_rows].astype(bool)
    mean, meta = _ccm_from_idx(rows["t_effect"].astype(np.float64), rows["t_ok"].astype(bool),
                               rows["t_drug"], rows["t_dose"], keep_rows)
    by_dose, bar = fit_candidate_only(mean, meta, fp_of, best_cand[0], best_cand[1])
    cand = np.full((len(drug), eff.shape[1]), np.nan)
    cache = {}
    for i in range(len(drug)):
        k = (drug[i], float(dose[i]))
        if k not in cache:
            cache[k] = cand_predict(by_dose, drug[i], float(dose[i]), fp_of)
        if cache[k] is not None:
            cand[i] = cache[k]
    good = np.isfinite(cand).all(1)
    pc_row = np.array([pc[line_i[c]] for c in line]); z_row = np.array([zpre[line_i[c]] for c in line])
    B, a = fit_interaction(cand[good], eff[good], ok[good], pc_row[good], z_row[good], best_int[0], best_int[1])
    return by_dose, mean, meta, B, a, cand[good].mean(0)


def command_separate_plate(args):
    rows = load_rows()
    panels = read_json(EXP_DIR / "panels.json"); genes = read_json(EXP_DIR / "genes.json")
    model = read_json(EXP_DIR / "model.json")
    best_cand = (model["candidate_only"]["id_weight"], model["candidate_only"]["lam_scale"])
    best_int = (model["cell_aware"]["lam_cell_main"], model["cell_aware"]["lam_own_gene"])
    fp_of = drug_fingerprints()
    pc, zpre, bench = line_features(list(rows["line_order"])); bench = list(bench)
    line_order = list(rows["line_order"]); li = {c: i for i, c in enumerate(line_order)}
    veh = dict(np.load(LOCAL / "vehicle.npz", allow_pickle=True))
    cols = np.array([g["column"] for g in genes["genes"]])
    veh_counts = veh["veh_counts"][:, :, cols].astype(np.float64); resolution = veh["resolution"][:, cols].astype(np.float64)
    vli = {c: i for i, c in enumerate(list(veh["line_order"]))}
    measured = _panel_measured(rows, len(bench))
    out = OrderedDict([("format", "qhl-helios-shortlist-separate-plate/1"), ("made_utc", utc_now()),
                       ("statement", "Training rows on the held plate are removed; held-out panels on that plate are "
                        "scored. Training wells and evaluation wells are then different experiments. Categories A and C only."),
                       ("plates", OrderedDict())])
    for hold in (6, 14):
        keep = rows["t_plate"] != hold
        by_dose, mean, meta, B, a, cgm = _refit(rows, keep, best_cand, best_int, fp_of, pc, zpre, li)
        recs = []
        for pan in panels["panels"]:
            if pan["plate"] != hold or pan["category"] not in ("familiar_compound_unseen_line", "unseen_scaffold_unseen_line"):
                continue
            line, dose = pan["cell_line"], float(pan["dose_uM"]); drugs = pan["compounds"]
            vc = veh_counts[hold - 1, vli[line]]; rl = resolution[vli[line]]
            gene_ok = (vc >= MIN_VEHICLE_COUNTS) & np.isfinite(rl) & (rl > 0)
            cand_c = np.zeros((PANEL_SIZE, len(bench))); ccm_c = np.zeros((PANEL_SIZE, len(bench)))
            for j, dr in enumerate(drugs):
                cp = cand_predict(by_dose, dr, dose, fp_of); cand_c[j] = np.nan_to_num(cp) if cp is not None else 0
                ccm_c[j] = np.nan_to_num(ccm_predict(mean, meta, dr, dose, fp_of)[0])
            cell_c = cand_c + (pc[li[line]] @ B)[None, :] + a[None, :] * (cand_c - cgm[None, :]) * zpre[li[line]][None, :]
            P1 = {"panel": np.array([pan["panel"]]), "category": np.array([pan["category"]]),
                  "compounds": np.array([drugs]), "line": np.array([line]), "bench": np.array(bench),
                  "elig": gene_ok[None, :], "withhold": np.zeros((1, len(bench)), bool),
                  "resolution": rl[None, :], "vline": np.array([line]),
                  "pred_ccm": ccm_c.T[None], "pred_candidate_only": cand_c.T[None], "pred_cell_aware": cell_c.T[None]}
            models = {"ccm": P1["pred_ccm"], "candidate_only": P1["pred_candidate_only"], "cell_aware": P1["pred_cell_aware"]}
            recs += _score_pairs(P1, measured, "decrease", models)
        models = {"ccm": None, "candidate_only": None, "cell_aware": None}
        boot = _cluster_boot(recs, models, _group_for, "recovered", draws=1000, seed=hold) if recs else None
        out["plates"][f"plate{hold}"] = OrderedDict([
            ("scored_panel_gene_pairs", len(recs)),
            ("recovered", _agg(recs, {k: None for k in ("ccm", "candidate_only", "cell_aware")}, "recovered")),
            ("best_in_top3", _agg(recs, {k: None for k in ("ccm", "candidate_only", "cell_aware")}, "best_in_top3")),
            ("regret", _agg(recs, {k: None for k in ("ccm", "candidate_only", "cell_aware")}, "regret")),
            ("paired_cell_aware_minus_candidate_only", boot)])
    write_json(EXP_DIR / "separate-plate.json", out)
    print(json.dumps(out["plates"], indent=1))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("stream")
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--limit", type=int, default=0)
    p.add_argument("--plates", default="")
    sub.add_parser("freeze")
    sub.add_parser("assemble")
    sub.add_parser("build")
    sub.add_parser("train")
    sub.add_parser("predict")
    sub.add_parser("lock")
    sc = sub.add_parser("score")
    sc.add_argument("--allow-unpushed", action="store_true", help="development only")
    sc.add_argument("--again", action="store_true")
    rk = sub.add_parser("rank")
    rk.add_argument("--cell-line", required=True)
    rk.add_argument("--gene", default=NAMED_GENE)
    rk.add_argument("--direction", choices=("decrease", "increase"), default="decrease")
    rk.add_argument("--dose", default="5.0")
    rk.add_argument("--candidates", default="")
    sub.add_parser("separate-plate")
    args = parser.parse_args(argv)
    return {"stream": command_stream, "freeze": command_freeze, "assemble": command_assemble,
            "build": command_build, "train": command_train, "predict": command_predict, "lock": command_lock, "score": command_score, "rank": command_rank, "separate-plate": command_separate_plate}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
