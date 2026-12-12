"""blind-comparison-1: frozen QHL against CellGemma on a study neither side was fitted or selected on here.

    python src/blind_compare.py panel              # metadata only: eligible cases and the prior-exposure audit
    python src/blind_compare.py conversion-stream  # Tahoe development wells -> pseudobulk and cycling counts
    python src/blind_compare.py conversion-fit     # the expression-to-cycling conversion: pass or fail, frozen
    python src/blind_compare.py qhl                # frozen QHL checkpoint -> one prediction or abstention per case
    python src/blind_compare.py cellgemma-inputs   # prompts, pinned files and the reference-only control
    python src/blind_compare.py cellgemma-import FILE   # generations made on a GPU -> converted predictions
    python src/blind_compare.py lock               # hash the case list, predictions, scoring rule and versions
    python src/blind_compare.py score              # refuses until the lock is complete and pushed

The question, for the same drug, dose and 24-hour exposure: how close is each model to the measured change in
RNA-defined cycling fraction (percentage points against the same-experiment vehicle), and can it order two cell
lines that respond differently? The plan (experiments/blind-comparison-1/plan.json) is committed before any
response is read. Outcomes are read by ``score`` only, and ``score`` runs once.

Nothing here fits or changes QHL's response model. The only fitted quantity is the two-number conversion from an
expression change to a cycling-fraction change, fitted on Tahoe-100M development wells and frozen before the lock.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import blind_mixseq as mx  # noqa: E402

EXPERIMENT = "blind-comparison-1"
EXP_DIR = ROOT / "experiments" / EXPERIMENT
LOCAL = ROOT / ".data-cache" / EXPERIMENT
MIXSEQ = LOCAL / "mixseq"
PLAN_PATH = EXP_DIR / "plan.json"
PANEL_PATH = EXP_DIR / "panel.json"
LOCK_PATH = EXP_DIR / "lock.json"

EXPOSURE_H = 24
MIN_CELLS = 50                 # QC-passing singlets of a line in the treated arm and in the vehicle arm
MIN_LINES_PER_DRUG = 2
TOLERANCE_PP = 10.0
DEPMAP = ROOT / ".data-cache" / "depmap-24q4"

# Doses: Supplementary Table 3 of the MIX-Seq paper (uM). Names as in that table.
DOSES_UM = {"Idasanutlin": 2.5, "Bortezomib": 2.5, "Navitoclax": 5.0, "BRD-3379": 10.0, "Dabrafenib": 0.1,
            "Everolimus": 10.0, "Afatinib": 0.5, "Prexasertib": 1.0, "Taselisib": 1.0, "AZD5991": 2.0,
            "JQ1": 2.5, "Gemcitabine": 0.1, "Trametinib": 0.1}
PUBCHEM_URL = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/"
               "SMILES,InChIKey,Title/JSON")
EMERALDBAY = {"repo": "tahoebio/EmeraldBay", "revision": "752eb8f0d68765fe554194b6c003dfb782ad661d",
              "files": ("metadata/drug_metadata.parquet", "metadata/cell_line_metadata.parquet")}
SCIPLEX_LINES_PER_CARD = {"A549": "ACH-000681", "K562": "ACH-000551", "MCF7": "ACH-000019"}
CELLGEMMA = {"model_id": "google/cellgemma-e4b", "revision": "6212145e0131d3744171739ea5232afc6aaa7c76",
             "decoder": "tahoe"}


def utc_now():
    from datetime import datetime, timezone
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical(obj) -> bytes:
    return json.dumps(obj, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode()


def write_json(path: Path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def read_json(path: Path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


# --------------------------------------------------------------------------- structures

def pubchem_structure(name, cache: Path):
    """Public structure of a named compound (PubChem PUG REST), cached. None when PubChem has no such name."""
    import urllib.error
    import urllib.parse
    import urllib.request
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / (name.replace("/", "_") + ".json")
    if not path.exists():
        url = PUBCHEM_URL.format(name=urllib.parse.quote(name, safe=""))
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "structure-lookup"}),
                                        timeout=60) as r:
                path.write_bytes(r.read())
        except urllib.error.HTTPError as error:
            if error.code != 404:
                raise
            path.write_text(json.dumps({"not_found": True}))
    rec = read_json(path)
    if rec.get("not_found"):
        return None
    p = rec["PropertyTable"]["Properties"][0]
    return {"pubchem_cid": int(p["CID"]), "smiles": p["SMILES"], "inchikey": p["InChIKey"]}


def drug_records(log=print):
    """Each MIX-Seq small molecule: structure, QHL status and CellGemma status. Public identifiers only."""
    import pyarrow.parquet as pq
    import cycle_response as cr
    import tahoe_release as tr
    tahoe = cr.drug_table()
    tahoe_smiles = {r["drug"].strip(): r["canonical_smiles"]
                    for r in pq.read_table(tr.META_DIR / "drug_metadata.parquet").to_pylist()}
    splits = cr.read_json(cr.SPLITS_PATH)
    P = cr.Predictor(cr.CHECKPOINT_DIR / cr.CHECKPOINT_FILE)
    trained = sorted({t[0] for t in P.meta["train_treatments"]})
    trained_parent = {tahoe[d]["parent_smiles"]: d for d in trained}
    trained_scaffold = {tahoe[d]["scaffold_group"] for d in trained}
    reserved_scaffold = {g for g, s in splits["scaffold_groups"].items() if s == "reserved"}
    emerald = emeraldbay_lists()
    out = OrderedDict()
    for name in sorted(DOSES_UM):
        rec = OrderedDict(drug=name, dose_uM=DOSES_UM[name])
        if name in tahoe_smiles:
            rec.update(smiles=tahoe_smiles[name], smiles_source="Tahoe-100M drug_metadata (the form CellGemma's "
                       "Tahoe prompts use)", pubchem_cid=tahoe[name]["pubchem_cid"])
        else:
            found = pubchem_structure(name, LOCAL / "pubchem")
            if found is None:
                rec.update(eligible=False, reason="no public structure: PubChem has no compound of this name")
                out[name] = rec
                continue
            rec.update(smiles=found["smiles"], smiles_source="PubChem PUG REST, property SMILES",
                       pubchem_cid=found["pubchem_cid"], inchikey=found["inchikey"])
        s = cr.structure_record(rec["smiles"])
        if not s["eligible"]:
            rec.update(eligible=False, reason="structure: " + s["reason"])
            out[name] = rec
            continue
        rec.update(eligible=True, parent_smiles=s["parent_smiles"], scaffold_group=s["scaffold_group"])
        if s["parent_smiles"] in trained_parent:
            q = "trained"
            note = f"the drug is among QHL's {len(trained)} training drugs ({trained_parent[s['parent_smiles']]})"
        elif s["scaffold_group"] in trained_scaffold:
            q, note = "scaffold_trained", "another drug of this scaffold group is in QHL's training set"
        else:
            q = "new_scaffold"
            note = "no training drug shares this scaffold group"
            if s["scaffold_group"] in reserved_scaffold:
                note += ("; the scaffold was in QHL's reserved Tahoe test, which was scored once and never fitted "
                         "on")
        rec.update(qhl_status=q, qhl_note=note)
        listed = []
        if name in tahoe_smiles:
            listed.append("Tahoe-100M")
        if name.lower() in emerald["drugs"]:
            listed.append("EmeraldBay")
        rec.update(cellgemma_status="listed" if listed else "unknown", cellgemma_listed_in=listed)
        out[name] = rec
    return out


def emeraldbay_lists():
    """Drug names and DepMap ids of the EmeraldBay release (metadata tables at a pinned revision)."""
    import pyarrow.parquet as pq
    import requests
    dest = LOCAL / "emeraldbay"
    for f in EMERALDBAY["files"]:
        path = dest / f
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            r = requests.get(f"https://huggingface.co/datasets/{EMERALDBAY['repo']}/resolve/"
                             f"{EMERALDBAY['revision']}/{f}", timeout=120)
            r.raise_for_status()
            path.write_bytes(r.content)
    drugs = {str(r["drug"]).strip().lower() for r in pq.read_table(dest / EMERALDBAY["files"][0]).to_pylist()}
    lines = {r["Cell_ID_DepMap"] for r in pq.read_table(dest / EMERALDBAY["files"][1]).to_pylist()
             if r["Cell_ID_DepMap"]}
    return {"drugs": drugs, "lines": lines,
            "sha256": {f: sha256_file(dest / f) for f in EMERALDBAY["files"]}}


# --------------------------------------------------------------------------- cell lines

def line_records(depmap_ids):
    """Each MIX-Seq cell line (by DepMap id): pretreatment profile, donor, QHL status and CellGemma status."""
    import cycle_response as cr
    models = cr.depmap_models()
    with_rna = set(cr.read_json(DEPMAP / "expression_ids.json"))
    splits = cr.read_json(cr.SPLITS_PATH)
    P = cr.Predictor(cr.CHECKPOINT_DIR / cr.CHECKPOINT_FILE)
    tahoe = {v["depmap_model"]: (k, v) for k, v in splits["cell_lines"].items()}
    train_ach = {splits["cell_lines"][c]["depmap_model"] for c in P.meta["train_lines"]}
    train_donor = {splits["cell_lines"][c]["donor_group"] for c in P.meta["train_lines"]}
    tahoe_all = {r["depmap_model"] for r in cr.line_table().values()}
    emerald = emeraldbay_lists()
    out = OrderedDict()
    for ach in sorted(depmap_ids):
        model = models.get(ach)
        rec = OrderedDict(depmap_model=ach)
        if model is None:
            rec.update(eligible=False, reason="no DepMap 24Q4 model record")
        elif ach not in with_rna:
            rec.update(eligible=False, reason="no DepMap 24Q4 expression profile (the pretreatment input)")
        elif not model["PatientID"]:
            rec.update(eligible=False, reason="no donor identifier")
        if model is not None:
            rec.update(name=model["StrippedCellLineName"], ccle_name=model["CCLEName"],
                       lineage=model["OncotreeLineage"])
        if rec.get("eligible") is False:
            out[ach] = rec
            continue
        donor = model["PatientID"]
        rec.update(eligible=True, donor_group=donor)
        if ach in train_ach:
            q, note = "trained", "the line is among QHL's 29 training lines"
        elif donor in train_donor:
            q, note = "donor_trained", "another line of this donor is in QHL's training set"
        else:
            q, note = "new_donor", "no training line comes from this donor"
            if ach in tahoe and tahoe[ach][1]["split"] == "reserved":
                note += "; the line was in QHL's reserved Tahoe test, which was scored once and never fitted on"
        rec.update(qhl_status=q, qhl_note=note)
        listed = []
        if ach in tahoe_all:
            listed.append("Tahoe-100M")
        if ach in emerald["lines"]:
            listed.append("EmeraldBay")
        if ach in SCIPLEX_LINES_PER_CARD.values():
            listed.append("SciPlex 3 (per the model card; the study itself was not opened)")
        rec.update(cellgemma_status="listed" if listed else "unknown", cellgemma_listed_in=listed)
        out[ach] = rec
    return out


def qhl_stratum(drug, line):
    if drug["qhl_status"] == "trained" and line["qhl_status"] == "trained":
        return "new_pairing_of_familiar_components"
    if drug["qhl_status"] == "new_scaffold" and line["qhl_status"] == "new_donor":
        return "new_scaffold_and_new_donor"
    return "mixed"


def cellgemma_stratum(drug, line):
    if drug["cellgemma_status"] == "listed" and line["cellgemma_status"] == "listed":
        return "familiar_components"
    return "unknown"


# --------------------------------------------------------------------------- the panel

def build_panel(log=print):
    manifest = mx.fetch_metadata(MIXSEQ, log=log)
    drugs = drug_records(log)
    counts = {}                                   # (experiment, drug) -> {ach: (n treated, n vehicle)}
    seen_lines, ccle = set(), {}
    for experiment, drug, treated, vehicle in mx.ARMS:
        t = Counter(c[2] for c in mx.arm_cells(MIXSEQ, experiment, treated, True))
        v = Counter(c[2] for c in mx.arm_cells(MIXSEQ, experiment, vehicle, False))
        for _, name, ach in mx.arm_cells(MIXSEQ, experiment, treated, True):
            ccle[ach] = name
        counts[(experiment, drug)] = {a: (t[a], v[a]) for a in sorted(set(t) | set(v)) if a and a != "NA"}
        seen_lines |= set(counts[(experiment, drug)])
    lines = line_records(seen_lines)
    rows, excluded = [], Counter()
    for (experiment, drug), by_line in counts.items():
        d = drugs[drug]
        for ach, (nt, nv) in by_line.items():
            if not d["eligible"]:
                excluded[f"drug {drug}: {d['reason']}"] += 1
                continue
            if not lines[ach]["eligible"]:
                excluded["cell line: " + lines[ach]["reason"]] += 1
                continue
            if nt < MIN_CELLS or nv < MIN_CELLS:
                excluded[f"fewer than {MIN_CELLS} QC-passing cells in the treated or the vehicle arm"] += 1
                continue
            rows.append(OrderedDict(experiment=experiment, drug=drug, depmap_model=ach, n_treated=nt, n_vehicle=nv))
    by_case = defaultdict(list)
    for r in rows:
        by_case[(r["drug"], r["depmap_model"])].append(r)
    per_drug = Counter(d for d, _ in by_case)
    cases = []
    for (drug, ach), rs in sorted(by_case.items()):
        if per_drug[drug] < MIN_LINES_PER_DRUG:
            excluded[f"drug {drug}: fewer than {MIN_LINES_PER_DRUG} eligible cell lines"] += len(rs)
            continue
        d, line = drugs[drug], lines[ach]
        cases.append(OrderedDict(
            case_id=f"{drug}|{DOSES_UM[drug]:g}uM|{ach}", drug=drug, dose_uM=DOSES_UM[drug], exposure_h=EXPOSURE_H,
            depmap_model=ach, cell_line=line["name"], ccle_name=ccle.get(ach, line.get("ccle_name")),
            experiments=sorted((r["experiment"] for r in rs), key=int),
            cells={r["experiment"]: {"treated": r["n_treated"], "vehicle": r["n_vehicle"]} for r in rs},
            worst_case_counting_sd_pp=round(100 * math.sqrt(sum(0.25 / r["n_treated"] + 0.25 / r["n_vehicle"]
                                                                 for r in rs)) / len(rs), 2),
            qhl_stratum=qhl_stratum(d, line), cellgemma_stratum=cellgemma_stratum(d, line),
            qhl_drug=d["qhl_status"], qhl_line=line["qhl_status"],
            cellgemma_drug=d["cellgemma_status"], cellgemma_line=line["cellgemma_status"],
            at_least_100_cells=all(r["n_treated"] >= 100 and r["n_vehicle"] >= 100 for r in rs)))
    used_lines = sorted({c["depmap_model"] for c in cases})
    pairs = 0
    by_arm = defaultdict(set)
    for c in cases:
        for e in c["experiments"]:
            by_arm[(c["drug"], e)].add(c["depmap_model"])
    seen_pairs = set()
    for (drug, _), members in by_arm.items():
        m = sorted(members)
        for i in range(len(m)):
            for j in range(i + 1, len(m)):
                seen_pairs.add((drug, m[i], m[j]))
    pairs = len(seen_pairs)
    panel = OrderedDict(
        format="qhl-blind-panel/1", experiment_id=EXPERIMENT, made_utc=utc_now(),
        made_from="MIX-Seq figshare record (version 3): README, Supplementary Tables 1 to 3 and, from each archive, "
                  "classifications.csv and genes.tsv read by byte range. No expression matrix was fetched and no "
                  "response was read.",
        source=manifest,
        rule=OrderedDict(
            arms="every small-molecule arm sampled 24 h after treatment that has a DMSO arm sampled at 24 h in the "
                 "same experiment (experiments 1, 3, 5 and 10)",
            drug="a public structure that passes QHL's structure check (an organic parent of at least six heavy "
                 "atoms); the dose is the one in Supplementary Table 3",
            cell_line="a DepMap id in classifications.csv with a DepMap 24Q4 expression profile and a donor identifier",
            cells=f"in an experiment, at least {MIN_CELLS} cells flagged 'normal' (QC-passing singlets) of the line "
                  f"in the treated arm and at least {MIN_CELLS} in the vehicle arm",
            case="one drug, dose and cell line; its measured change is the unweighted mean over its qualifying "
                 "experiments",
            drug_kept=f"a drug is kept when at least {MIN_LINES_PER_DRUG} of its cell lines qualify",
            selection="every case that meets the rule is in the panel; nothing else selects a case"),
        counts=OrderedDict(
            cases=len(cases), drugs=len({c["drug"] for c in cases}), cell_lines=len(used_lines),
            donors=len({lines[a]["donor_group"] for a in used_lines}),
            experiment_rows=sum(len(c["experiments"]) for c in cases),
            cases_measured_in_more_than_one_experiment=sum(len(c["experiments"]) > 1 for c in cases),
            cases_with_at_least_100_cells_in_every_arm=sum(c["at_least_100_cells"] for c in cases),
            same_drug_same_experiment_cell_line_pairs=pairs,
            by_drug={d: n for d, n in sorted(Counter(c["drug"] for c in cases).items())},
            by_qhl_stratum=dict(Counter(c["qhl_stratum"] for c in cases)),
            by_cellgemma_stratum=dict(Counter(c["cellgemma_stratum"] for c in cases)),
            by_both=dict(Counter(f"QHL {c['qhl_stratum']} / CellGemma {c['cellgemma_stratum']}" for c in cases)),
            excluded_experiment_rows=dict(sorted(excluded.items()))),
        drugs=drugs,
        cell_lines=OrderedDict((a, lines[a]) for a in used_lines),
        cases=cases)
    panel["cases_sha256"] = sha256_bytes(canonical(cases))
    return panel


def command_panel(args):
    if LOCK_PATH.exists():
        raise SystemExit("the panel is locked; it is not rebuilt")
    panel = build_panel()
    write_json(PANEL_PATH, panel)
    print(json.dumps(panel["counts"], indent=1))
    print("cases sha256", panel["cases_sha256"])
    return 0


# --------------------------------------------------------------------------- CellGemma files

CG_DIR = LOCAL / "cellgemma"
CG_SMALL_FILES = ("README.md", "config.json", "generation_config.json", "tokenizer_config.json", "tokenizer.json",
                  "controls_sample.json", "decoders/tahoe/config.json", "decoders/tahoe/mean_delta_global.json",
                  "decoders/tahoe/model.safetensors")
LIBRARY_TOTAL = 1543.0         # the total of expm1(expression) of every profile in controls_sample.json
TOP_GENES = 1000


def cellgemma_files():
    """The pinned small files of the release (no model weights), fetched once."""
    import requests
    for f in CG_SMALL_FILES:
        path = CG_DIR / f
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            r = requests.get(f"https://huggingface.co/{CELLGEMMA['model_id']}/resolve/{CELLGEMMA['revision']}/{f}",
                             timeout=600)
            r.raise_for_status()
            path.write_bytes(r.content)
    return CG_DIR


def decoder_genes():
    """Gene symbols (upper case) of the tahoe decoder, in the release's order, and its mean shift per gene."""
    cellgemma_files()
    controls = read_json(CG_DIR / "controls_sample.json")["tahoe"]
    genes = [g.upper() for g in controls["genes"]]
    shift = {k.upper(): float(v) for k, v in read_json(CG_DIR / "decoders/tahoe/mean_delta_global.json").items()}
    return genes, np.array([shift[g] for g in genes], dtype=np.float32)


def signature_sets(genes):
    """Index sets into ``genes`` (upper-case symbols): S and G2/M signature genes and their frozen controls."""
    plan = read_json(ROOT / "experiments" / "tahoe-cell-state-1" / "plan.json")
    rec = read_json(ROOT / "experiments" / "tahoe-cell-state-1" / "control-genes.json")
    where = {g: i for i, g in enumerate(genes)}
    sig = plan["state"]["signature"]

    def idx(symbols):
        return np.array(sorted({where[s.upper()] for s in symbols if s.upper() in where}), dtype=np.int64)

    sets = {"S": idx(sig["s_genes"]), "G2M": idx(sig["g2m_genes"]),
            "S_control": idx(rec["control_symbols"]["S"]), "G2M_control": idx(rec["control_symbols"]["G2M"])}
    sets["cycle"] = np.union1d(sets["S"], sets["G2M"])
    sets["control"] = np.setdiff1d(np.union1d(sets["S_control"], sets["G2M_control"]), sets["cycle"])
    sets["coverage"] = {"S": [int(len(sets["S"])), len(sig["s_genes"])],
                        "G2M": [int(len(sets["G2M"])), len(sig["g2m_genes"])],
                        "S_control": [int(len(sets["S_control"])), len(rec["control_symbols"]["S"])],
                        "G2M_control": [int(len(sets["G2M_control"])), len(rec["control_symbols"]["G2M"])]}
    return sets


def log_profile(values):
    """Non-negative abundances over the decoder's genes -> the decoder's input form (total 1,543, log1p)."""
    v = np.asarray(values, dtype=np.float64)
    return np.log1p(LIBRARY_TOTAL * v / v.sum(axis=-1, keepdims=True))


def features(x_treated, x_vehicle, sets):
    """The two candidate conversion features from log profiles (rows x decoder genes)."""
    def score(x):
        return x[..., sets["cycle"]].mean(-1) - x[..., sets["control"]].mean(-1)

    def level(x):
        return np.expm1(x[..., sets["cycle"]]).sum(-1)

    return {"log_score": score(x_treated) - score(x_vehicle),
            "relative": level(x_treated) / np.maximum(level(x_vehicle), 1e-12) - 1.0}


# --------------------------------------------------------------------------- conversion: development data

CONV_DIR = LOCAL / "conversion"
CONVERSION_PATH = EXP_DIR / "conversion.json"
CONV_WELLS_PER_PLATE = 6
CONV_MIN_CELLS = 100


def conversion_wells():
    """The fixed development wells of the conversion check (see plan.json, conversion.development_data)."""
    import cycle_response as cr
    import tahoe_release as tr
    splits = cr.read_json(cr.SPLITS_PATH)
    samples = tr.sample_table()
    by_plate = defaultdict(list)
    vehicle = []
    for name, s in samples.items():
        if s["vehicle"]:
            vehicle.append(name)
        elif splits["drugs"].get(s["drug"], {}).get("split", "").startswith("dev"):
            by_plate[s["plate"]].append(name)
    treated = []
    for plate in sorted(by_plate):
        order = sorted(by_plate[plate], key=lambda n: sha256_bytes(f"{EXPERIMENT}|conversion|{n}".encode()))
        treated += order[:CONV_WELLS_PER_PLATE]
    return sorted(treated), sorted(vehicle), samples, splits


def command_conversion_stream(args):
    """Pseudobulk counts over the decoder's cycle and control genes, and cycling counts, per (well, line)."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    import cell_state as cs
    import tahoe_release as tr
    treated, vehicle, samples, _ = conversion_wells()
    wanted = set(treated) | set(vehicle)
    genes, _ = decoder_genes()
    sets = signature_sets(genes)
    by_symbol, _ = cs.gene_tokens()
    upper = defaultdict(list)
    for sym, toks in by_symbol.items():
        upper[sym.upper()] += toks
    token_gene = np.full(70000, -1, dtype=np.int64)       # token -> decoder gene index (one-to-one symbols only)
    for i, g in enumerate(genes):
        if len(upper.get(g, ())) == 1:
            token_gene[upper[g][0]] = i
    keep = np.union1d(sets["cycle"], sets["control"])
    slot = np.full(len(genes), -1, dtype=np.int64)
    slot[keep] = np.arange(len(keep))
    scorer, _ = cs.load_scorer()
    shards = tr.list_shards()
    footers = tr.read_footers(shards)
    reads = tr.plan_reads(footers, wanted)
    CONV_DIR.mkdir(parents=True, exist_ok=True)
    write_json(CONV_DIR / "wells.json", {"treated": treated, "vehicle": vehicle, "kept_genes": keep.tolist(),
                                         "mapped_decoder_genes": int((token_gene >= 0).sum())})
    print(f"wells {len(treated)} treated + {len(vehicle)} vehicle; files {len(reads)}; "
          f"row groups {sum(map(len, reads.values()))}; decoder genes mapped {int((token_gene >= 0).sum())}")

    def reduce(table):
        g_col = table.column("genes").combine_chunks()
        e_col = table.column("expressions").combine_chunks()
        n, row, tokens, counts, _ = cs.Scorer.flatten(g_col, e_col)
        phase = scorer.score(g_col, e_col)["phase"]
        key = pc.binary_join_element_wise(pc.cast(table.column("sample").combine_chunks(), pa.string()),
                                          pc.cast(table.column("cell_line_id").combine_chunks(), pa.string()), "|")
        codes = key.dictionary_encode()
        group = codes.indices.to_numpy(zero_copy_only=False).astype(np.int64)
        labels = [dict(zip("sc", x.split("|"))) for x in codes.dictionary.to_pylist()]
        k = len(labels)
        gi = token_gene[tokens]
        ok = gi >= 0
        total = np.bincount(group[row[ok]], weights=counts[ok], minlength=k)
        si = slot[gi[ok]]
        sel = si >= 0
        mat = np.zeros((k, len(keep)))
        np.add.at(mat, (group[row[ok]][sel], si[sel]), counts[ok][sel])
        cells = np.bincount(group, minlength=k)
        cycling = np.bincount(group, weights=((phase == 1) | (phase == 2)).astype(np.float64), minlength=k)
        return pa.table({"sample": [x["s"] for x in labels], "cell_line": [x["c"] for x in labels],
                         "cells": cells, "cycling": cycling.astype(np.int64), "total": total,
                         "counts": pa.array(list(mat), type=pa.list_(pa.float64()))})

    def handle(path, table):
        target = CONV_DIR / "parts" / (Path(path).stem + ".parquet")
        target.parent.mkdir(parents=True, exist_ok=True)
        if table is None:
            target.with_suffix(".empty").write_text("")
            return
        tmp = target.with_suffix(".tmp")
        pq.write_table(table, tmp, compression="zstd")
        tmp.replace(target)

    def done(p):
        stem = CONV_DIR / "parts" / Path(p).stem
        return stem.with_suffix(".parquet").exists() or stem.with_suffix(".empty").exists()

    cs.stream_files(reads, footers, wanted, handle, workers=args.workers, done=done, per_batch=reduce, batch_size=2)
    return 0


def conversion_rows():
    """Development rows of the conversion check: features and the measured change from the same cells."""
    import pyarrow.parquet as pq
    treated, vehicle, samples, splits = conversion_wells()
    wells = read_json(CONV_DIR / "wells.json")
    genes, _ = decoder_genes()
    sets = signature_sets(genes)
    keep = np.array(wells["kept_genes"])
    pos = {g: i for i, g in enumerate(keep.tolist())}
    cyc = np.array([pos[g] for g in sets["cycle"]])
    ctl = np.array([pos[g] for g in sets["control"]])
    parts = {k: (np.array([pos[g] for g in sets[k]]), np.array([pos[g] for g in sets[k + "_control"]]))
             for k in ("S", "G2M")}
    agg = {}
    for f in sorted((CONV_DIR / "parts").glob("*.parquet")):
        t = pq.read_table(f)
        counts = t.column("counts").combine_chunks().flatten().to_numpy(zero_copy_only=False).reshape(-1, len(keep))
        cols = [t.column(k).to_pylist() for k in ("sample", "cell_line", "cells", "cycling", "total")]
        for i, (sample, line, cells, cycling, total) in enumerate(zip(*cols)):
            a = agg.setdefault((sample, line), [0, 0, 0.0, np.zeros(len(keep))])
            a[0] += cells
            a[1] += cycling
            a[2] += total
            a[3] += counts[i]
    veh = {}
    vehicle_set, treated_set = set(vehicle), set(treated)
    for (s, c), a in agg.items():
        if s in vehicle_set:
            v = veh.setdefault((samples[s]["plate"], c), [0, 0, 0.0, np.zeros(len(keep))])
            for i in range(3):
                v[i] += a[i]
            v[3] += a[3]
    dev_lines = {c for c, v in splits["cell_lines"].items() if v["split"].startswith("dev")}

    def x_of(a):
        return np.log1p(LIBRARY_TOTAL * a[3] / a[2])

    rows = []
    for (s, c), a in sorted(agg.items()):
        if s not in treated_set or c not in dev_lines:
            continue
        v = veh.get((samples[s]["plate"], c))
        if v is None or a[0] < CONV_MIN_CELLS or v[0] < CONV_MIN_CELLS:
            continue
        xt, xv = x_of(a), x_of(v)
        score_t = xt[cyc].mean() - xt[ctl].mean()
        score_v = xv[cyc].mean() - xv[ctl].mean()
        pt, pv_ = a[1] / a[0], v[1] / v[0]
        part = {k: float((xt[i].mean() - xt[j].mean()) - (xv[i].mean() - xv[j].mean())) for k, (i, j) in parts.items()}
        rows.append({"sample": s, "cell_line": c, "plate": samples[s]["plate"], "drug": samples[s]["drug"],
                     "fold": splits["drugs"][samples[s]["drug"]]["split"], "cells": a[0], "vehicle_cells": v[0],
                     "delta_pp": 100.0 * (pt - pv_),
                     "counting_sd_pp": 100.0 * math.sqrt(pt * (1 - pt) / a[0] + pv_ * (1 - pv_) / v[0]),
                     "log_score": float(score_t - score_v),
                     "relative": float(np.expm1(xt[cyc]).sum() / np.expm1(xv[cyc]).sum() - 1.0),
                     "log_score_s": part["S"], "log_score_g2m": part["G2M"]})
    return rows


def fit_conversion(rows):
    y = np.array([r["delta_pp"] for r in rows])
    fold = np.array([r["fold"] for r in rows])
    zero_mae = float(np.abs(y).mean())
    out = {}
    for name in ("log_score", "relative"):
        f = np.array([r[name] for r in rows])
        oof = np.zeros(len(y))
        for k in sorted(set(fold)):
            tr_, te = fold != k, fold == k
            b, a = np.polyfit(f[tr_], y[tr_], 1)
            oof[te] = a + b * f[te]
        b, a = np.polyfit(f, y, 1)
        out[name] = {"out_of_fold_mae_pp": float(np.abs(oof - y).mean()),
                     "out_of_fold_pearson": float(np.corrcoef(oof, y)[0, 1]),
                     "intercept_pp": float(a), "slope_pp_per_unit": float(b)}
    chosen = min(out, key=lambda k: out[k]["out_of_fold_mae_pp"])
    c = out[chosen]
    passed = c["out_of_fold_pearson"] >= 0.8 and c["out_of_fold_mae_pp"] <= 0.5 * zero_mae
    return out, chosen, zero_mae, bool(passed)


def command_conversion_fit(args):
    if CONVERSION_PATH.exists():
        raise SystemExit("conversion.json exists; the conversion is fitted once")
    rows = conversion_rows()
    cands, chosen, zero_mae, passed = fit_conversion(rows)
    genes, _ = decoder_genes()
    sets = signature_sets(genes)
    rec = OrderedDict(
        format="qhl-blind-conversion/1", experiment_id=EXPERIMENT, made_utc=utc_now(),
        plan_sha256=sha256_file(PLAN_PATH),
        development=OrderedDict(
            study="Tahoe-100M development wells of cycle-response-1", rows=len(rows),
            wells=len({r["sample"] for r in rows}), plates=len({r["plate"] for r in rows}),
            drugs=len({r["drug"] for r in rows}), cell_lines=len({r["cell_line"] for r in rows}),
            profiles=int(sum(r["cells"] for r in rows)),
            measured_change_pp={"mean_abs": zero_mae, "sd": float(np.std([r["delta_pp"] for r in rows])),
                                "p5_p95": [float(q) for q in np.percentile([r["delta_pp"] for r in rows], [5, 95])]}),
        gene_coverage_in_decoder=sets["coverage"],
        genes_used={"cycle": int(len(sets["cycle"])), "control": int(len(sets["control"]))},
        candidates=cands, chosen=chosen, zero_change_mae_pp=zero_mae,
        criteria={"min_out_of_fold_pearson": 0.8, "max_out_of_fold_mae_share_of_zero_change": 0.5},
        passed=passed,
        conversion=(OrderedDict(feature=chosen, intercept_pp=cands[chosen]["intercept_pp"],
                                slope_pp_per_unit=cands[chosen]["slope_pp_per_unit"]) if passed else None))
    write_json(CONVERSION_PATH, rec)
    print(json.dumps({k: rec[k] for k in ("development", "candidates", "chosen", "zero_change_mae_pp", "passed",
                                          "conversion")}, indent=1))
    return 0


DIAGNOSTICS_PATH = EXP_DIR / "conversion-diagnostics.json"


def command_conversion_diagnose(args):
    """Post hoc, development data only: why the check came out as it did. Changes nothing that is used."""
    rows = conversion_rows()
    y = np.array([r["delta_pp"] for r in rows])
    sd = np.array([r["counting_sd_pp"] for r in rows])
    fold = np.array([r["fold"] for r in rows])

    def out_of_fold(columns):
        f = np.array([[r[c] for c in columns] for r in rows])
        pred = np.zeros(len(y))
        for k in sorted(set(fold)):
            tr_, te = fold != k, fold == k
            beta, *_ = np.linalg.lstsq(np.c_[np.ones(tr_.sum()), f[tr_]], y[tr_], rcond=None)
            pred[te] = np.c_[np.ones(te.sum()), f[te]] @ beta
        return pred

    def describe(pred):
        err = np.abs(pred - y)
        out = OrderedDict(out_of_fold_mae_pp=round(float(err.mean()), 3),
                          share_of_zero_change_mae=round(float(err.mean() / np.abs(y).mean()), 3),
                          out_of_fold_pearson=round(float(np.corrcoef(pred, y)[0, 1]), 3),
                          share_within_5_pp=round(float((err <= 5).mean()), 4),
                          share_within_10_pp=round(float((err <= 10).mean()), 4),
                          p90_abs_error_pp=round(float(np.percentile(err, 90)), 2),
                          max_abs_error_pp=round(float(err.max()), 2))
        for t in (5, 10):
            m = np.abs(y) >= t
            out[f"rows_changing_at_least_{t}_pp"] = OrderedDict(
                rows=int(m.sum()), mae_pp=round(float(err[m].mean()), 3),
                zero_change_mae_pp=round(float(np.abs(y[m]).mean()), 3),
                share_of_zero_change_mae=round(float(err[m].mean() / np.abs(y[m]).mean()), 3))
        m = np.abs(y) >= 2 * sd
        out["direction_right_where_change_is_at_least_2_counting_sd"] = OrderedDict(
            rows=int(m.sum()), share=round(float((np.sign(pred[m]) == np.sign(y[m])).mean()), 4))
        return out

    conv = read_json(CONVERSION_PATH)
    cells = np.array([r["cells"] for r in rows])
    rec = OrderedDict(
        format="qhl-blind-conversion-diagnostics/1", experiment_id=EXPERIMENT, made_utc=utc_now(),
        status="POST HOC. Computed after the pre-registered check failed, on the same Tahoe-100M development rows. "
               "Nothing here is used for a prediction, and no MIX-Seq value was read.",
        conversion_sha256=sha256_file(CONVERSION_PATH), rows=len(rows),
        cells_per_row={"p10": int(np.percentile(cells, 10)), "median": int(np.median(cells)), "min": int(cells.min())},
        zero_change_mae_pp=round(float(np.abs(y).mean()), 3),
        counting_floor_mae_pp=round(float(np.mean(math.sqrt(2 / math.pi) * sd)), 3),
        counting_floor_note="the expected error of a perfect conversion from finite cells alone",
        allowed_mae_pp=round(conv["criteria"]["max_out_of_fold_mae_share_of_zero_change"] * conv["zero_change_mae_pp"], 3),
        pre_registered_chosen=OrderedDict(feature=conv["chosen"], **describe(out_of_fold([conv["chosen"]]))),
        post_hoc_variant=OrderedDict(
            what="separate slopes for the S score and the G2/M score (three numbers instead of two); not "
                 "pre-registered, looked at after the failure, on the rows it would be judged on",
            **describe(out_of_fold(["log_score_s", "log_score_g2m"]))))
    write_json(DIAGNOSTICS_PATH, rec)
    print(json.dumps(rec, indent=1))
    return 0


def convert(x_treated, x_vehicle, sets=None, conversion=None):
    """Predicted change in cycling fraction (pp) from log profiles in the decoder's form."""
    conversion = conversion or read_json(CONVERSION_PATH)["conversion"]
    if conversion is None:
        raise SystemExit("no conversion passed the development check")
    if sets is None:
        sets = signature_sets(decoder_genes()[0])
    f = features(np.asarray(x_treated, dtype=np.float64), np.asarray(x_vehicle, dtype=np.float64), sets)
    return conversion["intercept_pp"] + conversion["slope_pp_per_unit"] * f[conversion["feature"]]


# --------------------------------------------------------------------------- predictions

QHL_PRED = EXP_DIR / "predictions-qhl.json"
ZERO_PRED = EXP_DIR / "predictions-zero-change.json"
REF_PRED = EXP_DIR / "predictions-cellgemma-reference-only.json"
CG_PRED = EXP_DIR / "predictions-cellgemma.json"
PROMPTS = LOCAL / "cellgemma-prompts.jsonl"
PROMPTS_RECORD = EXP_DIR / "cellgemma-inputs.json"
SEED = 20261205
SAMPLES = 3
PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)


def load_panel():
    panel = read_json(PANEL_PATH)
    if sha256_bytes(canonical(panel["cases"])) != panel["cases_sha256"]:
        raise SystemExit("panel.json: the case list does not match its recorded sha256")
    return panel


def depmap_profiles(depmap_ids):
    """{DepMap id: {gene symbol: log2(TPM+1)}} from the DepMap 24Q4 cache: the pretreatment input of both models."""
    genes = [g.split(" (")[0].upper() for g in read_json(DEPMAP / "expression_genes.json")]
    ids = read_json(DEPMAP / "expression_ids.json")
    x = np.load(DEPMAP / "expression.npy", mmap_mode="r")
    where = {a: i for i, a in enumerate(ids)}
    return {a: dict(zip(genes, np.asarray(x[where[a]], dtype=np.float64).tolist())) for a in depmap_ids}


def prediction_file(model, version, rows, extra=None):
    out = OrderedDict(format="qhl-blind-predictions/1", experiment_id=EXPERIMENT, model=model, made_utc=utc_now(),
                      unit="change in cycling fraction, percentage points, treated minus same-experiment vehicle, "
                           "24 h",
                      model_version=version, cases_sha256=load_panel()["cases_sha256"])
    out.update(extra or {})
    out["answered"] = sum(r["prediction_pp"] is not None for r in rows)
    out["abstained"] = sum(r["prediction_pp"] is None for r in rows)
    out["predictions"] = rows
    return out


def command_qhl(args):
    import cycle_response as cr
    if LOCK_PATH.exists() and QHL_PRED.exists():
        raise SystemExit("QHL's predictions are locked")
    panel = load_panel()
    record = cr.read_json(cr.CHECKPOINT_RECORD)
    path = cr.CHECKPOINT_DIR / cr.CHECKPOINT_FILE
    digest = sha256_file(path)
    if digest != record["sha256"]:
        raise SystemExit(f"checkpoint digest {digest} is not the frozen {record['sha256']}")
    P = cr.Predictor(path)
    profiles = depmap_profiles(sorted({c["depmap_model"] for c in panel["cases"]}))
    rows = []
    for c in panel["cases"]:
        out = cr.predict_one(panel["drugs"][c["drug"]]["smiles"], c["dose_uM"], c["exposure_h"],
                             profiles[c["depmap_model"]], checkpoint=P)
        value = None if out["withheld"] else out["prediction"]["change_pp"]
        rows.append(OrderedDict(case_id=c["case_id"], prediction_pp=value, abstained=out["withheld"],
                                reasons=out["withheld_reasons"],
                                nearest_training_drug_similarity=out.get("nearest_training_drug_similarity"),
                                cell_distance_to_training=out.get("cell_distance_to_training")))
    version = OrderedDict(checkpoint_sha256=digest, checkpoint_frozen_utc=record.get("frozen_utc") or P.meta["made_utc"],
                          selected_model=P.meta["selected"], called="cycle_response.predict_one, unchanged")
    write_json(QHL_PRED, prediction_file("qhl", version, rows))
    write_json(ZERO_PRED, prediction_file("zero_change", {"rule": "0 for every case"}, [
        OrderedDict(case_id=c["case_id"], prediction_pp=0.0, abstained=False, reasons=[]) for c in panel["cases"]]))
    reasons = Counter(r["reasons"][0].split(":")[0] if r["reasons"] else "answered" for r in rows)
    print(json.dumps({"checkpoint_sha256": digest, "answered": sum(not r["abstained"] for r in rows),
                      "abstained": sum(r["abstained"] for r in rows), "first_reason": dict(reasons),
                      "distinct_predictions": sorted({r["prediction_pp"] for r in rows if not r["abstained"]})},
                     indent=1))
    return 0


def cellgemma_baseline(profile, genes, shift):
    """Control profile and reference (mean-shift) profile in the decoder's form, from a log2(TPM+1) profile."""
    tpm = np.array([max(0.0, 2.0 ** profile.get(g, 0.0) - 1.0) for g in genes])
    ctrl = log_profile(tpm).astype(np.float32)
    return ctrl, np.maximum(0.0, ctrl + shift)


def top_genes(v, genes, k=TOP_GENES):
    """The card's top_genes: the k genes above zero, highest first (stable for ties: the decoder's gene order)."""
    order = np.argsort(-np.asarray(v), kind="stable")
    return " ".join([genes[i] for i in order if v[i] > 0][:k])


def perturbation_text(drug_name, smiles, dose):
    return f"Drug name: {drug_name}\nDrug SMILES: {smiles}\nConcentration: {dose:g} uM"


def build_prompt(text, genes, ctrl, baseline):
    return (f"{PREAMBLE}\n\n{text}\n\nSource: {top_genes(ctrl, genes)}\n\n"
            f"Mean Global prediction: {top_genes(baseline, genes)}\nTarget: ")


def cellgemma_pins():
    """Revision and per-file sha256 of the release, from the Hub's API (weights by their LFS digest)."""
    import requests
    path = CG_DIR / "api.json"
    if not path.exists():
        r = requests.get(f"https://huggingface.co/api/models/{CELLGEMMA['model_id']}/revision/"
                         f"{CELLGEMMA['revision']}?blobs=true", timeout=60)
        r.raise_for_status()
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(r.content)
    api = read_json(path)
    if api["sha"] != CELLGEMMA["revision"]:
        raise SystemExit("the Hub returned a different revision")
    lfs = {s["rfilename"]: s["lfs"]["sha256"] for s in api["siblings"] if s.get("lfs")}
    weights = {k: v for k, v in lfs.items() if k.startswith("model-") or k == "tokenizer.json"}
    local = {f: sha256_file(CG_DIR / f) for f in CG_SMALL_FILES}
    for f, digest in local.items():
        if f in lfs and lfs[f] != digest:
            raise SystemExit(f"{f}: local sha256 differs from the Hub's")
    return OrderedDict(model_id=CELLGEMMA["model_id"], revision=CELLGEMMA["revision"], decoder=CELLGEMMA["decoder"],
                       weights_sha256=weights, files_sha256=local,
                       transformers_version_in_config=read_json(CG_DIR / "config.json")["transformers_version"])


def command_cellgemma_inputs(args):
    """Prompts (local file, hashed), pinned files, and the reference-only control's predictions."""
    if LOCK_PATH.exists() and REF_PRED.exists():
        raise SystemExit("CellGemma's inputs are locked")
    panel = load_panel()
    conv = read_json(CONVERSION_PATH)
    pins = cellgemma_pins()
    genes, shift = decoder_genes()
    sets = signature_sets(genes)
    lines = sorted({c["depmap_model"] for c in panel["cases"]})
    profiles = depmap_profiles(lines)
    base, coverage = {}, {}
    for a in lines:
        base[a] = cellgemma_baseline(profiles[a], genes, shift)
        coverage[a] = sum(g in profiles[a] for g in genes) / len(genes)
    PROMPTS.parent.mkdir(parents=True, exist_ok=True)
    ref_rows = []
    with PROMPTS.open("w", encoding="utf-8") as out:
        for i, c in enumerate(panel["cases"]):
            d = panel["drugs"][c["drug"]]
            ctrl, ref = base[c["depmap_model"]]
            prompt = build_prompt(perturbation_text(c["drug"], d["smiles"], c["dose_uM"]), genes, ctrl, ref)
            out.write(json.dumps({"case_id": c["case_id"], "index": i, "seed": SEED + i, "prompt": prompt},
                                 ensure_ascii=False) + "\n")
            value = float(convert(ref, ctrl, sets, conv["conversion"])) if conv["passed"] else None
            ref_rows.append(OrderedDict(case_id=c["case_id"], prediction_pp=None if value is None else round(value, 4),
                                        abstained=value is None,
                                        reasons=[] if value is not None else ["no conversion passed the check"]))
    record = OrderedDict(
        format="qhl-blind-cellgemma-inputs/1", experiment_id=EXPERIMENT, made_utc=utc_now(), pins=pins,
        prompts=OrderedDict(file="cellgemma-prompts.jsonl (local; rebuilt by this command)", cases=len(panel["cases"]),
                            sha256=sha256_file(PROMPTS), bytes=PROMPTS.stat().st_size),
        baseline=OrderedDict(source="DepMap 24Q4 log2(TPM+1), the same profile QHL receives",
                             library_total=LIBRARY_TOTAL, top_genes=TOP_GENES,
                             decoder_genes=len(genes),
                             decoder_genes_present_in_depmap={"min": round(min(coverage.values()), 4),
                                                              "max": round(max(coverage.values()), 4)}),
        generation=OrderedDict(samples_per_case=SAMPLES, seed_rule=f"torch.manual_seed({SEED} + case index)",
                               do_sample=True, temperature=0.7, max_new_tokens=8192, dtype="bfloat16",
                               other_sampling_settings="the release's generation_config.json (top_k 64, top_p 0.95), "
                                                       "as the card's own call leaves them"))
    try:
        from tokenizers import Tokenizer
        tok = Tokenizer.from_file(str(CG_DIR / "tokenizer.json"))
        n = [len(tok.encode(f"<bos><|turn>user\n{json.loads(line)['prompt']}<turn|>\n<|turn>model\n",
                            add_special_tokens=False).ids) for line in PROMPTS.read_text(encoding="utf-8").splitlines()]
        record["prompts"]["tokens"] = {"min": min(n), "median": int(np.median(n)), "max": max(n), "total": sum(n)}
    except ImportError:
        record["prompts"]["tokens"] = None
    record["reference_only_control"] = ("made" if conv["passed"] else
                                        "not made: no conversion passed the development check")
    write_json(PROMPTS_RECORD, record)
    if conv["passed"]:
        write_json(REF_PRED, prediction_file("cellgemma_reference_only", pins, ref_rows, {
            "rule": "the conversion applied to max(0, baseline + mean_delta_global) against the baseline; no generation"}))
    values = [r["prediction_pp"] for r in ref_rows if r["prediction_pp"] is not None]
    print(json.dumps({"prompts": record["prompts"], "reference_only_pp": {
        "min": min(values) if values else None, "max": max(values) if values else None,
        "mean": float(np.mean(values)) if values else None}}, indent=1))
    return 0


def read_safetensors(path):
    """{name: array} of a safetensors file (an 8-byte header length, a JSON header, then raw little-endian data)."""
    data = Path(path).read_bytes()
    n = int.from_bytes(data[:8], "little")
    header = json.loads(data[8:8 + n])
    kinds = {"F32": np.float32, "F64": np.float64, "I64": np.int64, "I32": np.int32}
    out = {}
    for name, spec in header.items():
        if name == "__metadata__":
            continue
        lo, hi = spec["data_offsets"]
        out[name] = np.frombuffer(data[8 + n + lo:8 + n + hi], dtype=kinds[spec["dtype"]]).reshape(spec["shape"])
    return out


class ExpressionDecoder:
    """The card's ExpressionDecoder (BatchNorm + MLP + ELU-like output), evaluated with numpy from the safetensors."""

    def __init__(self, path, config):
        self.w = read_safetensors(path)
        self.hidden = len(config["hidden_dims"])
        self.max_exp_arg = 88.0

    def __call__(self, features, control):
        w = self.w
        ctrl = np.asarray(control, dtype=np.float32).reshape(-1, 1)
        x = np.concatenate([np.asarray(features, dtype=np.float32), ctrl], axis=1)
        x = (x - w["bn0.running_mean"]) / np.sqrt(w["bn0.running_var"] + 1e-5) * w["bn0.weight"] + w["bn0.bias"]
        for k in range(self.hidden):
            x = np.maximum(0.0, x @ w[f"mlp.{1 + 2 * k}.weight"].T + w[f"mlp.{1 + 2 * k}.bias"])
        x = x @ w[f"mlp.{1 + 2 * self.hidden}.weight"].T + w[f"mlp.{1 + 2 * self.hidden}.bias"]
        eps = 1e-6
        ctrl_safe = ctrl - np.where(x >= 0, eps, -eps)
        exp_term = np.minimum(x / ctrl_safe, self.max_exp_arg)
        neg = ctrl_safe * (np.exp(exp_term) - 1.0)
        return (np.where(x > 0, x, neg) + eps).ravel()


def reconstruct(text, genes, baseline, decoder):
    """The card's reconstruct(): predicted expression from the generated '+GENE -GENE' list."""
    where = {g: i for i, g in enumerate(genes)}
    tokens = text.split()
    up = [t[1:].upper() for t in tokens if t.startswith("+")]
    down = [t[1:].upper() for t in tokens if t.startswith("-")]
    up = [g for g in up if g in where]
    down = [g for g in down if g in where]
    residual = np.zeros_like(baseline)
    if up or down:
        task = [0.0] * 7 + [1.0]
        feats, ctrl, idx = [], [], []
        for is_up, group in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(group):
                feats.append([is_up, float(rank), float(len(up)), float(len(down))] + task)
                ctrl.append(baseline[where[g]])
                idx.append(where[g])
        residual[idx] = decoder(np.array(feats), np.array(ctrl))
    return baseline + residual, len(up), len(down)


def command_cellgemma_import(args):
    """Generations from the GPU runner -> one converted prediction or abstention per case."""
    if CG_PRED.exists():
        raise SystemExit("CellGemma's predictions exist; they are imported once")
    panel = load_panel()
    record = read_json(PROMPTS_RECORD)
    conv = read_json(CONVERSION_PATH)
    if not conv["passed"]:
        raise SystemExit("no conversion passed the development check")
    genes, shift = decoder_genes()
    sets = signature_sets(genes)
    decoder = ExpressionDecoder(CG_DIR / "decoders/tahoe/model.safetensors", read_json(CG_DIR / "decoders/tahoe/config.json"))
    profiles = depmap_profiles(sorted({c["depmap_model"] for c in panel["cases"]}))
    gens = {}
    run = None
    for line in Path(args.file).read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r.get("kind") == "run":
            run = r
            continue
        gens[r["case_id"]] = r
    if run is None or run["prompts_sha256"] != record["prompts"]["sha256"]:
        raise SystemExit("the generations were not made from the locked prompts")
    if run["revision"] != CELLGEMMA["revision"] or run["weights_sha256"] != record["pins"]["weights_sha256"]:
        raise SystemExit("the generations were not made with the pinned weights")
    rows = []
    for c in panel["cases"]:
        g = gens.get(c["case_id"])
        if g is None:
            rows.append(OrderedDict(case_id=c["case_id"], prediction_pp=None, abstained=True,
                                    reasons=["generation: the case was not run"], samples=[]))
            continue
        ctrl, ref = cellgemma_baseline(profiles[c["depmap_model"]], genes, shift)
        samples = []
        for s in g["samples"]:
            if not s["finished"]:
                samples.append({"valid": False, "new_tokens": s["new_tokens"]})
                continue
            pred, n_up, n_down = reconstruct(s["text"], genes, ref, decoder)
            samples.append({"valid": True, "new_tokens": s["new_tokens"], "genes_up": n_up, "genes_down": n_down,
                            "prediction_pp": round(float(convert(pred, ctrl, sets, conv["conversion"])), 4)})
        valid = [s["prediction_pp"] for s in samples if s["valid"]]
        if len(valid) >= 2:
            rows.append(OrderedDict(case_id=c["case_id"], prediction_pp=round(float(np.mean(valid)), 4),
                                    abstained=False, reasons=[], samples=samples))
        else:
            rows.append(OrderedDict(case_id=c["case_id"], prediction_pp=None, abstained=True,
                                    reasons=[f"generation: {len(valid)} of {len(samples)} samples ended within "
                                             f"max_new_tokens; two are needed"], samples=samples))
    version = OrderedDict(record["pins"], generations_sha256=sha256_file(args.file), run=run,
                          conversion_sha256=sha256_file(CONVERSION_PATH))
    write_json(CG_PRED, prediction_file("cellgemma", version, rows))
    print(json.dumps({"answered": sum(not r["abstained"] for r in rows),
                      "abstained": sum(r["abstained"] for r in rows)}, indent=1))
    return 0


# --------------------------------------------------------------------------- lock

SCORER_FILES = ("src/blind_compare.py", "src/blind_mixseq.py", "src/cell_state.py", "src/cycle_response.py",
                "experiments/tahoe-cell-state-1/control-genes.json", "experiments/tahoe-cell-state-1/plan.json")
PREDICTION_FILES = OrderedDict(qhl=QHL_PRED, zero_change=ZERO_PRED, cellgemma_reference_only=REF_PRED,
                               cellgemma=CG_PRED)


def command_lock(args):
    """Write or extend lock.json. Entries already locked may not change; outcomes stay sealed until complete."""
    import cycle_response as cr
    panel = load_panel()
    old = read_json(LOCK_PATH) if LOCK_PATH.exists() else None
    if old and old.get("complete"):
        raise SystemExit("the lock is complete")
    entries = OrderedDict()
    entries["cases_sha256"] = panel["cases_sha256"]
    entries["panel_sha256"] = sha256_file(PANEL_PATH)
    entries["plan_sha256"] = sha256_file(PLAN_PATH)
    conv = read_json(CONVERSION_PATH)
    entries["conversion_sha256"] = sha256_file(CONVERSION_PATH) if conv["passed"] else None
    entries["conversion_check"] = OrderedDict(passed=conv["passed"], record_sha256=sha256_file(CONVERSION_PATH))
    entries["scoring_rule_sha256"] = OrderedDict((f, sha256_file(ROOT / f)) for f in SCORER_FILES)
    entries["qhl_checkpoint_sha256"] = cr.read_json(cr.CHECKPOINT_RECORD)["sha256"]
    entries["cellgemma"] = read_json(PROMPTS_RECORD)["pins"]
    entries["cellgemma_prompts_sha256"] = read_json(PROMPTS_RECORD)["prompts"]["sha256"]
    entries["tolerance_pp"] = TOLERANCE_PP
    preds = OrderedDict()
    for name, path in PREDICTION_FILES.items():
        if path.exists():
            rec = read_json(path)
            if rec["cases_sha256"] != panel["cases_sha256"] or len(rec["predictions"]) != len(panel["cases"]):
                raise SystemExit(f"{path.name} was not made for this case list")
            preds[name] = OrderedDict(file=path.name, sha256=sha256_file(path), answered=rec["answered"],
                                      abstained=rec["abstained"])
    if old:
        for key, value in old["entries"].items():
            if key in ("scoring_rule_sha256", "conversion_check") or value is None:
                continue                         # recorded in the history; a conversion is frozen once it has passed
            if entries[key] != value:
                raise SystemExit(f"{key} changed after it was locked")
        for name, value in old["predictions"].items():
            if preds.get(name, {}).get("sha256") != value["sha256"]:
                raise SystemExit(f"predictions of {name} changed after they were locked")
    history = (old or {}).get("history", [])
    history.append(OrderedDict(utc=utc_now(), predictions=sorted(preds), conversion_check=entries["conversion_check"],
                               scoring_rule_sha256=entries["scoring_rule_sha256"]))
    complete = all(name in preds for name in PREDICTION_FILES)
    lock = OrderedDict(
        format="qhl-blind-lock/1", experiment_id=EXPERIMENT, first_locked_utc=(old or {}).get("first_locked_utc", utc_now()),
        updated_utc=utc_now(), complete=complete,
        missing=[name for name in PREDICTION_FILES if name not in preds],
        outcomes="sealed: no MIX-Seq expression matrix has been fetched or read" if not (old or {}).get("scored_utc")
        else "read",
        entries=entries, predictions=preds, history=history)
    write_json(LOCK_PATH, lock)
    print(json.dumps({"complete": complete, "missing": lock["missing"], "predictions": preds}, indent=1))
    return 0


# --------------------------------------------------------------------------- measured outcomes (sealed)

RESULT_PATH = EXP_DIR / "result.json"
TABLE_PATH = EXP_DIR / "result-table.csv"
BOOT_DRAWS = 2000
TIE_PP = 0.01


def mixseq_sets(symbols):
    """Signature and frozen-control index sets in a MIX-Seq gene list (symbols as in genes.tsv)."""
    plan = read_json(ROOT / "experiments" / "tahoe-cell-state-1" / "plan.json")
    rec = read_json(ROOT / "experiments" / "tahoe-cell-state-1" / "control-genes.json")
    sig = plan["state"]["signature"]
    old_name = {new: old for old, new in sig["renamed_from_2016"].items()}
    where = defaultdict(list)
    for i, s in enumerate(symbols):
        where[s.upper()].append(i)

    def idx(names, aliases=False):
        out = []
        for n in names:
            hit = where.get(n.upper()) or (where.get(old_name.get(n, "").upper()) if aliases else None)
            if hit and len(hit) == 1:
                out.append(hit[0])
        return np.array(sorted(set(out)), dtype=np.int64)

    sets = {"S": idx(sig["s_genes"], True), "G2M": idx(sig["g2m_genes"], True),
            "S_control": idx(rec["control_symbols"]["S"]), "G2M_control": idx(rec["control_symbols"]["G2M"])}
    coverage = {"S": [int(len(sets["S"])), len(sig["s_genes"])], "G2M": [int(len(sets["G2M"])), len(sig["g2m_genes"])],
                "S_control": [int(len(sets["S_control"])), len(rec["control_symbols"]["S"])],
                "G2M_control": [int(len(sets["G2M_control"])), len(rec["control_symbols"]["G2M"])]}
    return sets, coverage


def parse_matrix(data: bytes):
    """A 10x MatrixMarket file -> (gene index, cell index, count), zero-based."""
    import pyarrow as pa
    import pyarrow.csv as pv
    pos = 0
    while data[pos:pos + 1] == b"%":
        pos = data.index(b"\n", pos) + 1
    end = data.index(b"\n", pos)
    n_genes, n_cells, nnz = (int(v) for v in data[pos:end].split())
    table = pv.read_csv(pa.BufferReader(data[end + 1:]),
                        read_options=pv.ReadOptions(column_names=["g", "c", "v"]),
                        parse_options=pv.ParseOptions(delimiter=" "),
                        convert_options=pv.ConvertOptions(column_types={"g": pa.int32(), "c": pa.int32(),
                                                                        "v": pa.float64()}))
    if table.num_rows != nnz:
        raise SystemExit("matrix.mtx: the number of entries differs from its header")
    return (table.column("g").to_numpy() - 1, table.column("c").to_numpy() - 1, table.column("v").to_numpy(),
            n_genes, n_cells)


def cell_phases(g, c, v, n_cells, sets):
    """The frozen rule on raw counts: per-cell S and G2/M scores and phase (0 G1, 1 S, 2 G2/M, 3 undecided)."""
    total = np.bincount(c, weights=v, minlength=n_cells)
    x = np.log1p(1e4 * v / total[c])
    n_genes = int(g.max()) + 1 if len(g) else 0
    means = {}
    for name, members in sets.items():
        look = np.zeros(max(n_genes, int(members.max()) + 1 if len(members) else 1), dtype=bool)
        look[members] = True
        m = look[g]
        means[name] = np.bincount(c[m], weights=x[m], minlength=n_cells) / max(1, len(members))
    s = means["S"] - means["S_control"]
    g2m = means["G2M"] - means["G2M_control"]
    return np.where((s < 0) & (g2m < 0), 0, np.where(s > g2m, 1, np.where(g2m > s, 2, 3))).astype(np.int8), total


def measure_arm(barcodes, symbols, data, cells, decoder_index=None, n_decoder=0):
    """Per cell line of one arm: cells, cycling cells and (for the conversion ceiling) pseudobulk counts.

    ``cells``: [(barcode, DepMap id)] of the arm's QC-passing singlets."""
    g, c, v, n_genes, n_cells = parse_matrix(data)
    if n_cells != len(barcodes) or n_genes != len(symbols):
        raise SystemExit("matrix.mtx does not match barcodes.tsv or genes.tsv")
    sets, coverage = mixseq_sets(symbols)
    phase, _ = cell_phases(g, c, v, n_cells, sets)
    where = {b: i for i, b in enumerate(barcodes)}
    missing = [b for b, _ in cells if b not in where]
    if missing:
        raise SystemExit(f"{len(missing)} classified barcodes are not in barcodes.tsv")
    out = {}
    line_of = np.full(n_cells, -1, dtype=np.int64)
    names = sorted({a for _, a in cells})
    code = {a: i for i, a in enumerate(names)}
    for b, a in cells:
        line_of[where[b]] = code[a]
    cyc = (phase == 1) | (phase == 2)
    n = np.bincount(line_of[line_of >= 0], minlength=len(names))
    k = np.bincount(line_of[line_of >= 0], weights=cyc[line_of >= 0].astype(float), minlength=len(names))
    bulk = None
    if decoder_index is not None:
        gi = decoder_index[g]
        ok = (gi >= 0) & (line_of[c] >= 0)
        bulk = np.zeros((len(names), n_decoder))
        np.add.at(bulk, (line_of[c][ok], gi[ok]), v[ok])
    for a in names:
        out[a] = {"cells": int(n[code[a]]), "cycling": int(k[code[a]]),
                  "bulk": None if bulk is None else bulk[code[a]]}
    return out, coverage


def measure_panel(panel, log=print):
    """Every case's measured change. Reads expression; callable only when the lock is complete."""
    genes, _ = decoder_genes()
    where = {g: i for i, g in enumerate(genes)}
    arms = {}
    coverage = None

    def arm(experiment, archive, treated):
        key = (experiment, archive, treated)
        if key not in arms:
            barcodes, gene_rows, data = mx.open_matrix(MIXSEQ, archive, LOCK_PATH)
            symbols = [r[1] for r in gene_rows]
            counts = Counter(s.upper() for s in symbols)
            index = np.array([where.get(s.upper(), -1) if counts[s.upper()] == 1 else -1 for s in symbols],
                             dtype=np.int64)
            cells = [(b, a) for b, _, a in mx.arm_cells(MIXSEQ, experiment, archive, treated)]
            out, cov = measure_arm(barcodes, symbols, data, cells, decoder_index=index, n_decoder=len(genes))
            arms[key] = out
            nonlocal coverage
            coverage = cov
            log(f"measured {archive} ({'treated' if treated else 'vehicle'}): {len(cells):,} cells")
        return arms[key]

    archive_of = {(e, d): (t, v) for e, d, t, v in mx.ARMS}
    measured = {}
    for c in panel["cases"]:
        rows = []
        for e in c["experiments"]:
            t_arch, v_arch = archive_of[(e, c["drug"])]
            t = arm(e, t_arch, True)[c["depmap_model"]]
            v = arm(e, v_arch, False)[c["depmap_model"]]
            pt, pv_ = t["cycling"] / t["cells"], v["cycling"] / v["cells"]
            rows.append({"experiment": e, "n_treated": t["cells"], "n_vehicle": v["cells"],
                         "treated_cycling_pct": 100 * pt, "vehicle_cycling_pct": 100 * pv_,
                         "delta_pp": 100 * (pt - pv_),
                         "var_pp2": 1e4 * (pt * (1 - pt) / t["cells"] + pv_ * (1 - pv_) / v["cells"]),
                         "bulk_treated": t["bulk"], "bulk_vehicle": v["bulk"]})
        measured[c["case_id"]] = rows
    return measured, coverage


# --------------------------------------------------------------------------- scoring

def boot_weights(drugs, lines, draws=BOOT_DRAWS, seed=SEED):
    """Two-way cluster bootstrap weights: one row per draw, one column per case."""
    rng = np.random.default_rng(seed)
    du, di = np.unique(drugs, return_inverse=True)
    lu, li = np.unique(lines, return_inverse=True)
    out = np.empty((draws, len(drugs)))
    for b in range(draws):
        wd = np.bincount(rng.integers(0, len(du), len(du)), minlength=len(du))
        wl = np.bincount(rng.integers(0, len(lu), len(lu)), minlength=len(lu))
        out[b] = wd[di] * wl[li]
    return out


def interval(values, weights):
    """Weighted mean and its 95% percentile interval over bootstrap weight rows."""
    values = np.asarray(values, dtype=np.float64)
    if not len(values):
        return None
    tot = weights.sum(1)
    ok = tot > 0
    draws = (weights[ok] @ values) / tot[ok]
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return {"mean": round(float(values.mean()), 4), "ci95": [round(float(lo), 4), round(float(hi), 4)]}


def macro(values, drugs):
    by = defaultdict(list)
    for v, d in zip(values, drugs):
        by[d].append(v)
    return round(float(np.mean([np.mean(v) for v in by.values()])), 4) if by else None


def summarize(cases, y, preds, names=("qhl", "cellgemma", "zero_change", "cellgemma_reference_only")):
    """Error summary on one set of cases. ``preds``: {model: array with nan for abstentions}."""
    n = len(cases)
    if n == 0:
        return {"cases": 0}
    drugs = np.array([c["drug"] for c in cases])
    lines = np.array([c["depmap_model"] for c in cases])
    out = OrderedDict(cases=n, drugs=len(set(drugs)), cell_lines=len(set(lines)))
    out["answered_share"] = {m: round(float(np.isfinite(preds[m]).mean()), 4) for m in names}
    out["own_answered"] = {}
    for m in names:
        a = np.isfinite(preds[m])
        if a.any():
            err = np.abs(preds[m][a] - y[a])
            out["own_answered"][m] = {"cases": int(a.sum()), "mae_pp": round(float(err.mean()), 4),
                                      "within_tolerance_share": round(float((err <= TOLERANCE_PP).mean()), 4)}
    both = np.isfinite(preds["qhl"]) & np.isfinite(preds["cellgemma"])
    out["answered_by_both"] = int(both.sum())
    if both.sum() >= 2:
        w = boot_weights(drugs[both], lines[both])
        err = {m: np.abs(preds[m][both] - y[both]) for m in names if np.isfinite(preds[m][both]).all()}
        out["same_cases"] = OrderedDict()
        for m, e in err.items():
            out["same_cases"][m] = OrderedDict(mae_pp=interval(e, w), drug_macro_mae_pp=macro(e, drugs[both]),
                                               within_tolerance_share=round(float((e <= TOLERANCE_PP).mean()), 4))
        out["paired_difference_in_mae_pp"] = OrderedDict()
        for a, b in (("qhl", "cellgemma"), ("qhl", "zero_change"), ("cellgemma", "zero_change"),
                     ("cellgemma", "cellgemma_reference_only")):
            if a in err and b in err:
                out["paired_difference_in_mae_pp"][f"{a}_minus_{b}"] = interval(err[a] - err[b], w)
    return out


def pair_table(cases, measured, preds, names=("qhl", "cellgemma", "zero_change", "cellgemma_reference_only")):
    """Same-drug, same-experiment cell-line pairs: which respond differently, and how each model orders them."""
    index = {c["case_id"]: i for i, c in enumerate(cases)}
    by_arm = defaultdict(list)
    for c in cases:
        for r in measured[c["case_id"]]:
            by_arm[(c["drug"], r["experiment"])].append((c["case_id"], r))
    pairs = defaultdict(list)
    for (drug, _), members in by_arm.items():
        members.sort(key=lambda m: m[0])
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                (a, ra), (b, rb) = members[i], members[j]
                pairs[(a, b)].append((ra["delta_pp"] - rb["delta_pp"], ra["var_pp2"] + rb["var_pp2"]))
    counts = {m: Counter() for m in names}
    total = different = 0
    by_drug = defaultdict(lambda: {m: Counter() for m in names})
    for (a, b), obs in pairs.items():
        total += 1
        diff = float(np.mean([o[0] for o in obs]))
        se = math.sqrt(sum(o[1] for o in obs)) / len(obs)
        if abs(diff) < 2 * se or diff == 0:
            continue
        different += 1
        drug = cases[index[a]]["drug"]
        for m in names:
            pa_, pb_ = preds[m][index[a]], preds[m][index[b]]
            if not (np.isfinite(pa_) and np.isfinite(pb_)):
                kind = "not_answered"
            elif abs(pa_ - pb_) < TIE_PP:
                kind = "tied"
            else:
                kind = "correct" if (pa_ - pb_) * diff > 0 else "wrong"
            counts[m][kind] += 1
            by_drug[drug][m][kind] += 1

    def rate(c):
        scored = c["correct"] + c["wrong"] + c["tied"]
        return OrderedDict(correct=c["correct"], wrong=c["wrong"], tied=c["tied"], not_answered=c["not_answered"],
                           accuracy=round(c["correct"] / scored, 4) if scored else None,
                           accuracy_excluding_ties=round(c["correct"] / (c["correct"] + c["wrong"]), 4)
                           if c["correct"] + c["wrong"] else None)

    return OrderedDict(pairs=total, responding_differently=different,
                       rule="absolute measured difference at least twice its counting standard error",
                       by_model={m: rate(counts[m]) for m in names},
                       by_drug={d: {m: rate(v[m]) for m in names} for d, v in sorted(by_drug.items())})


def score(panel, measured, pred_files, conversion=None, sets=None):
    """The whole result from measured outcomes and locked predictions. Pure: no file is read here."""
    cases = panel["cases"]
    y = np.array([np.mean([r["delta_pp"] for r in measured[c["case_id"]]]) for c in cases])
    sd = np.array([math.sqrt(sum(r["var_pp2"] for r in measured[c["case_id"]])) / len(measured[c["case_id"]])
                   for c in cases])
    preds = {}
    reasons = {}
    for m, rec in pred_files.items():
        by = {r["case_id"]: r for r in rec["predictions"]}
        preds[m] = np.array([np.nan if by[c["case_id"]]["prediction_pp"] is None else by[c["case_id"]]["prediction_pp"]
                             for c in cases], dtype=np.float64)
        reasons[m] = {c["case_id"]: by[c["case_id"]]["reasons"] for c in cases}
    result = OrderedDict(format="qhl-blind-result/1", experiment_id=EXPERIMENT, scored_utc=utc_now(),
                         unit="percentage points", tolerance_pp=TOLERANCE_PP)
    result["measured"] = OrderedDict(
        mean_abs_change_pp=round(float(np.abs(y).mean()), 4), sd_pp=round(float(y.std()), 4),
        counting_floor_pp=round(float(np.mean(math.sqrt(2 / math.pi) * sd)), 4),
        p5_p50_p95=[round(float(q), 2) for q in np.percentile(y, [5, 50, 95])])
    rep = [(c["case_id"], [r["delta_pp"] for r in measured[c["case_id"]]]) for c in cases
           if len(measured[c["case_id"]]) > 1]
    result["replicates"] = OrderedDict(
        cases=len(rep), mean_abs_difference_between_experiments_pp=round(float(np.mean(
            [abs(a - b) for _, v in rep for i, a in enumerate(v) for b in v[i + 1:]])), 4) if rep else None)
    result["all_cases"] = summarize(cases, y, preds)
    subsets = OrderedDict()
    keys = sorted({(c["qhl_stratum"], c["cellgemma_stratum"]) for c in cases})
    for q, g in keys:
        sel = [i for i, c in enumerate(cases) if (c["qhl_stratum"], c["cellgemma_stratum"]) == (q, g)]
        subsets[f"QHL {q} / CellGemma {g}"] = summarize([cases[i] for i in sel], y[sel], {m: p[sel] for m, p in preds.items()})
    for q in sorted({c["qhl_stratum"] for c in cases}):
        sel = [i for i, c in enumerate(cases) if c["qhl_stratum"] == q]
        subsets[f"QHL {q}"] = summarize([cases[i] for i in sel], y[sel], {m: p[sel] for m, p in preds.items()})
    sel = [i for i, c in enumerate(cases) if c["at_least_100_cells"]]
    subsets["at least 100 cells in every arm"] = summarize([cases[i] for i in sel], y[sel],
                                                            {m: p[sel] for m, p in preds.items()})
    result["subsets"] = subsets
    result["by_drug"] = OrderedDict()
    for d in sorted({c["drug"] for c in cases}):
        sel = [i for i, c in enumerate(cases) if c["drug"] == d]
        row = OrderedDict(cases=len(sel), dose_uM=cases[sel[0]]["dose_uM"],
                          measured_mean_pp=round(float(y[sel].mean()), 2), measured_sd_pp=round(float(y[sel].std()), 2))
        for m, p in preds.items():
            a = np.isfinite(p[sel])
            row[m] = {"answered": int(a.sum()),
                      "mae_pp": round(float(np.abs(p[sel][a] - y[sel][a]).mean()), 2) if a.any() else None}
        result["by_drug"][d] = row
    result["pairs"] = pair_table(cases, measured, preds)
    if conversion is not None and all(r["bulk_treated"] is not None for rows in measured.values() for r in rows):
        ceil = np.array([np.mean([float(convert(log_profile(r["bulk_treated"]), log_profile(r["bulk_vehicle"]),
                                                sets, conversion)) for r in measured[c["case_id"]]]) for c in cases])
        err = np.abs(ceil - y)
        result["conversion_ceiling"] = OrderedDict(
            what="the conversion applied to the measured MIX-Seq pseudobulk change; uses post-treatment data, not a "
                 "prediction",
            mae_pp=round(float(err.mean()), 4), pearson=round(float(np.corrcoef(ceil, y)[0, 1]), 4),
            within_tolerance_share=round(float((err <= TOLERANCE_PP).mean()), 4))
    table = []
    for i, c in enumerate(cases):
        row = OrderedDict(drug=c["drug"], dose_uM=c["dose_uM"], cell_line=c["cell_line"], depmap_model=c["depmap_model"],
                          experiments="+".join(c["experiments"]),
                          cells_treated=sum(r["n_treated"] for r in measured[c["case_id"]]),
                          cells_vehicle=sum(r["n_vehicle"] for r in measured[c["case_id"]]),
                          qhl_stratum=c["qhl_stratum"], cellgemma_stratum=c["cellgemma_stratum"],
                          measured_change_pp=round(float(y[i]), 2), counting_sd_pp=round(float(sd[i]), 2))
        for m, label in (("qhl", "qhl"), ("cellgemma", "cellgemma"), ("cellgemma_reference_only", "reference_only")):
            if m in preds:
                ok = np.isfinite(preds[m][i])
                row[f"{label}_prediction_pp"] = round(float(preds[m][i]), 2) if ok else ""
                row[f"{label}_abs_error_pp"] = round(float(abs(preds[m][i] - y[i])), 2) if ok else ""
                row[f"{label}_abstained_because"] = "" if ok else "; ".join(reasons[m][c["case_id"]])
        row["zero_change_abs_error_pp"] = round(float(abs(y[i])), 2)
        table.append(row)
    return result, table


def command_score(args):
    if RESULT_PATH.exists():
        raise SystemExit("result.json exists; the blind test is scored once")
    lock = read_json(LOCK_PATH) if LOCK_PATH.exists() else {}
    if not lock.get("complete"):
        raise SystemExit("outcomes are sealed: the lock is not complete (missing: "
                         + ", ".join(lock.get("missing", ["lock.json"])) + ")")
    panel = load_panel()
    if panel["cases_sha256"] != lock["entries"]["cases_sha256"] or sha256_file(PLAN_PATH) != lock["entries"]["plan_sha256"]:
        raise SystemExit("the case list or the plan changed after the lock")
    files = {}
    for name, path in PREDICTION_FILES.items():
        if sha256_file(path) != lock["predictions"][name]["sha256"]:
            raise SystemExit(f"{path.name} changed after the lock")
        files[name] = read_json(path)
    changed = [f for f, d in lock["entries"]["scoring_rule_sha256"].items() if sha256_file(ROOT / f) != d]
    if changed and not args.allow_changed_scorer:
        raise SystemExit("the scorer changed after the lock: " + ", ".join(changed))
    conv = read_json(CONVERSION_PATH)
    sets = signature_sets(decoder_genes()[0])
    measured, coverage = measure_panel(panel)
    result, table = score(panel, measured, files, conv["conversion"], sets)
    result["lock"] = OrderedDict(first_locked_utc=lock["first_locked_utc"], completed_utc=lock["updated_utc"],
                                 lock_sha256=sha256_file(LOCK_PATH), scorer_changed_after_lock=changed)
    result["signature_gene_coverage_in_mixseq"] = coverage
    write_json(RESULT_PATH, result)
    with TABLE_PATH.open("w", encoding="utf-8", newline="") as fh:
        import csv
        w = csv.DictWriter(fh, fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)
    lock["scored_utc"] = result["scored_utc"]
    lock["outcomes"] = "read once by the scorer"
    write_json(LOCK_PATH, lock)
    print(json.dumps({k: result[k] for k in ("measured", "all_cases", "pairs")}, indent=1)[:6000])
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("panel", help="metadata only: eligible cases and the prior-exposure audit")
    p = sub.add_parser("conversion-stream", help="Tahoe development wells -> pseudobulk and cycling counts")
    p.add_argument("--workers", type=int, default=4)
    sub.add_parser("conversion-fit", help="fit, check and freeze the expression-to-cycling conversion")
    sub.add_parser("conversion-diagnose", help="post hoc, development only: describe the conversion check's outcome")
    sub.add_parser("qhl", help="frozen QHL checkpoint -> one prediction or abstention per case")
    sub.add_parser("cellgemma-inputs", help="prompts, pinned files and the reference-only control")
    p = sub.add_parser("cellgemma-import", help="generations made on a GPU -> converted predictions")
    p.add_argument("file")
    sub.add_parser("lock", help="hash the case list, predictions, scoring rule and versions")
    p = sub.add_parser("score", help="read the outcomes and score; refuses until the lock is complete")
    p.add_argument("--allow-changed-scorer", action="store_true",
                   help="score although a scorer file changed after the lock (the change is recorded)")
    args = parser.parse_args(argv)
    return {"panel": command_panel, "conversion-stream": command_conversion_stream,
            "conversion-fit": command_conversion_fit, "conversion-diagnose": command_conversion_diagnose,
            "qhl": command_qhl,
            "cellgemma-inputs": command_cellgemma_inputs, "cellgemma-import": command_cellgemma_import,
            "lock": command_lock, "score": command_score}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
