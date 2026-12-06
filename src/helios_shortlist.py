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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("stream")
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--limit", type=int, default=0)
    p.add_argument("--plates", default="")
    sub.add_parser("freeze")
    args = parser.parse_args(argv)
    return {"stream": command_stream, "freeze": command_freeze}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
