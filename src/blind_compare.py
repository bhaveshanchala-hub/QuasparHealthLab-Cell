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
import csv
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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("panel", help="metadata only: eligible cases and the prior-exposure audit")
    args = parser.parse_args(argv)
    return {"panel": command_panel}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
