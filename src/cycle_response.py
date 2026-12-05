"""cycle-response-1: predict the change in RNA-defined cycling fraction for an unfamiliar drug and cell line.

Question. Given a drug's structure, its dose and exposure, and a cancer cell line's untreated RNA profile,
predict the change (percentage points) in the share of cells in S or G2/M when both the drug's scaffold and
the cell line's donor are absent from training.

What may be used as input: the structure, the dose, the exposure and an untreated (pre-treatment) expression
profile. Tahoe-100M's same-time vehicle wells define the outcome (the subtraction) and are never an input.

    python src/cycle_response.py freeze        # splits and qualifying counts, from metadata only
    python src/cycle_response.py stream        # per-cell scores for the wells not yet scored (resumable)
    python src/cycle_response.py build         # rows, features and the count audit
    python src/cycle_response.py develop       # every comparison, on development folds only
    python src/cycle_response.py finalize      # freeze the checkpoint, then the one reserved test
    python src/cycle_response.py predict ...   # one prediction from a structure and an expression file

The plan (experiments/cycle-response-1/plan.json) and the splits were committed before any model was fitted.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import tahoe_release as tr  # noqa: E402

EXPERIMENT = "cycle-response-1"
EXP_DIR = ROOT / "experiments" / EXPERIMENT
PLAN_PATH = EXP_DIR / "plan.json"
SPLITS_PATH = EXP_DIR / "splits.json"
LOCAL = ROOT / ".data-cache" / EXPERIMENT
INHERITED_CELLS = ROOT / ".data-cache" / "tahoe-cell-state-1" / "cells"
EXTRA_CELLS = LOCAL / "cells-extra"
DEPMAP = ROOT / ".data-cache" / "depmap-24q4"
HALLMARK = ROOT / ".data-cache" / "msigdb" / "h.all.v2024.1.Hs.symbols.gmt"
HALLMARK_URL = "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/h.all.v2024.1.Hs.symbols.gmt"
HALLMARK_SHA256 = "ee2463540042078bfa3f67828e1e223bb354446d9fbb4d22845866835ba5c772"

SEED_TEXT = EXPERIMENT
RESERVED_SCAFFOLD_SHARE = 0.25
RESERVED_DONOR_SHARE = 0.30
DEV_FOLDS = 5
MIN_CELLS = 100
EXPOSURE_H = 24
DOSES = (0.05, 0.5, 5.0)


def utc_now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def rank_key(kind: str, key: str) -> str:
    """The fixed pseudo-random order of groups: nothing about outcomes can enter it."""
    return sha256_bytes(f"{SEED_TEXT}|{kind}|{key}".encode("utf-8"))


def write_json(path: Path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def read_json(path: Path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


# --------------------------------------------------------------------------- structures

def largest_fragment(mol):
    from rdkit import Chem
    frags = Chem.GetMolFrags(mol, asMols=True)
    return max(frags, key=lambda m: m.GetNumHeavyAtoms())


def structure_record(smiles):
    """Parent structure, Bemis-Murcko scaffold group and eligibility of one structure string."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem.Scaffolds import MurckoScaffold
    RDLogger.DisableLog("rdApp.*")
    if not smiles or not isinstance(smiles, str):
        return {"eligible": False, "reason": "no structure in the release"}
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"eligible": False, "reason": "structure does not parse"}
    parent = largest_fragment(mol)
    if not any(a.GetSymbol() == "C" for a in parent.GetAtoms()) or parent.GetNumHeavyAtoms() < 6:
        return {"eligible": False, "reason": "no organic parent of at least six heavy atoms"}
    parent_smiles = Chem.MolToSmiles(parent)
    scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=parent)
    group = scaffold if scaffold else "acyclic:" + parent_smiles
    return {"eligible": True, "parent_smiles": parent_smiles, "scaffold": scaffold, "scaffold_group": group}


def drug_table():
    """Every Tahoe drug with its structure record (the vehicle is not a drug)."""
    import pyarrow.parquet as pq
    out = {}
    for r in pq.read_table(tr.META_DIR / "drug_metadata.parquet").to_pylist():
        name = r["drug"].strip()
        if name == tr.VEHICLE:
            continue
        rec = structure_record(r["canonical_smiles"])
        rec.update({"drug": name, "pubchem_cid": None if r["pubchem_cid"] is None else int(r["pubchem_cid"]),
                    "moa_broad": r["moa-broad"], "moa_fine": r["moa-fine"], "targets": r["targets"]})
        out[name] = rec
    return out


# --------------------------------------------------------------------------- cell lines and donors

def depmap_models():
    with open(DEPMAP / "model" / "Model.csv", encoding="utf-8", newline="") as handle:
        return {r["ModelID"]: r for r in csv.DictReader(handle)}


def line_table():
    """Each Tahoe cell line with its DepMap model, donor group and whether pretreatment RNA exists."""
    import pyarrow.parquet as pq
    models = depmap_models()
    with_rna = set(read_json(DEPMAP / "expression_ids.json"))
    seen = {}
    for r in pq.read_table(tr.META_DIR / "cell_line_metadata.parquet").to_pylist():
        seen.setdefault(r["Cell_ID_Cellosaur"], r)
    out = {}
    for cvcl, r in sorted(seen.items()):
        ach = r["Cell_ID_DepMap"]
        model = models.get(ach)
        rec = {"cell_line": cvcl, "name": r["cell_name"], "depmap_model": ach, "organ": r["Organ"]}
        if model is None:
            rec.update({"eligible": False, "reason": "no DepMap 24Q4 model record"})
        elif ach not in with_rna:
            rec.update({"eligible": False, "reason": "no DepMap 24Q4 expression profile"})
        elif not model["PatientID"]:
            rec.update({"eligible": False, "reason": "no donor identifier"})
        else:
            rec.update({"eligible": True, "donor_group": model["PatientID"],
                        "lineage": model["OncotreeLineage"]})
        out[cvcl] = rec
    return out


# --------------------------------------------------------------------------- splits

def assign(groups, kind, reserved_share, folds=DEV_FOLDS):
    """Reserved groups first in the fixed order, then development folds by position."""
    order = sorted(groups, key=lambda g: rank_key(kind, g))
    n_reserved = math.ceil(reserved_share * len(order))
    out = {}
    for i, g in enumerate(order):
        out[g] = "reserved" if i < n_reserved else f"dev{(i - n_reserved) % folds}"
    return out


def design_rows(samples, qc, drugs, lines, min_cells=MIN_CELLS):
    """Every (well, cell line) that can qualify, from metadata alone: profile counts but no outcome."""
    by = qc["by_sample_cell_line"]
    vehicle = defaultdict(int)
    for name, s in samples.items():
        if s["vehicle"]:
            for line, n in by.get(name, {}).items():
                vehicle[(s["plate"], line)] += n
    rows = []
    for name, s in samples.items():
        if s["vehicle"]:
            continue
        for line, n in by.get(name, {}).items():
            rows.append({"sample": name, "plate": s["plate"], "drug": s["drug"], "dose_uM": s["dose_uM"],
                         "cell_line": line, "n": n, "vehicle_n": vehicle.get((s["plate"], line), 0)})
    for r in rows:
        d, c = drugs.get(r["drug"]), lines.get(r["cell_line"])
        r["qualifies"] = bool(r["n"] >= min_cells and r["vehicle_n"] >= min_cells
                              and d is not None and d["eligible"] and c is not None and c["eligible"])
    return rows, dict(vehicle)


def block_of(drug_split, line_split):
    if drug_split == "reserved" and line_split == "reserved":
        return "reserved_test"
    if drug_split == "reserved":
        return "seen_line_unseen_scaffold"
    if line_split == "reserved":
        return "unseen_line_seen_scaffold"
    return "development"


def block_counts(rows, drugs, lines, drug_split, line_split, inspected):
    out = {}
    for block in ("development", "reserved_test", "seen_line_unseen_scaffold", "unseen_line_seen_scaffold"):
        sel = [r for r in rows if r["qualifies"]
               and block_of(drug_split[r["drug"]], line_split[r["cell_line"]]) == block]
        out[block] = {
            "well_by_line_rows": len(sel),
            "conditions_drug_dose_line": len({(r["drug"], r["dose_uM"], r["cell_line"]) for r in sel}),
            "treatments_drug_dose": len({(r["drug"], r["dose_uM"]) for r in sel}),
            "drugs": len({r["drug"] for r in sel}),
            "scaffold_groups": len({drugs[r["drug"]]["scaffold_group"] for r in sel}),
            "cell_lines": len({r["cell_line"] for r in sel}),
            "donor_groups": len({lines[r["cell_line"]]["donor_group"] for r in sel}),
            "wells": len({r["sample"] for r in sel}),
            "plates": len({r["plate"] for r in sel}),
            "treated_profiles": int(sum(r["n"] for r in sel)),
            "rows_in_wells_scored_before_the_freeze": sum(r["sample"] in inspected for r in sel),
            "rows_in_wells_first_scored_after_the_freeze": sum(r["sample"] not in inspected for r in sel),
        }
    return out


def command_freeze(args):
    """Splits and qualifying counts from release metadata only. Refuses to overwrite a frozen split."""
    if SPLITS_PATH.exists() and not args.check:
        raise SystemExit(f"{SPLITS_PATH} exists: the splits are frozen. Use --check to verify them.")
    sys.path.insert(0, str(ROOT / "src"))
    import cell_state as cs
    samples = tr.sample_table()
    qc = tr.qc_counts()
    drugs, lines = drug_table(), line_table()
    scaffold_split = assign(sorted({d["scaffold_group"] for d in drugs.values() if d["eligible"]}),
                            "scaffold", RESERVED_SCAFFOLD_SHARE)
    donor_split = assign(sorted({c["donor_group"] for c in lines.values() if c["eligible"]}),
                         "donor", RESERVED_DONOR_SHARE)
    drug_split = {n: scaffold_split[d["scaffold_group"]] if d["eligible"] else "excluded"
                  for n, d in drugs.items()}
    line_split = {n: donor_split[c["donor_group"]] if c["eligible"] else "excluded" for n, c in lines.items()}
    rows, vehicle = design_rows(samples, qc, drugs, lines)
    inspected = set(cs.select_wells(samples))
    treated_wells = [n for n, s in samples.items() if not s["vehicle"]]
    record = {
        "format": "qhl-cycle-response-splits/1",
        "experiment_id": EXPERIMENT,
        "made_from": "Tahoe-100M metadata at the pinned revision (sample, drug, cell-line and per-cell QC "
                     "tables) and DepMap 24Q4 Model.csv. No expression value and no cell-state outcome was read.",
        "tahoe_revision": tr.REVISION,
        "rule": {
            "order": "groups sorted by sha256('cycle-response-1|<kind>|<group>')",
            "reserved_scaffold_share": RESERVED_SCAFFOLD_SHARE, "reserved_donor_share": RESERVED_DONOR_SHARE,
            "development_folds": DEV_FOLDS,
            "scaffold_group": "Bemis-Murcko scaffold of the largest fragment (RDKit); an acyclic parent is "
                              "its own group",
            "donor_group": "DepMap PatientID of the cell line's model",
            "minimum_cells": MIN_CELLS,
        },
        "design": {
            "plates": len({s["plate"] for s in samples.values()}),
            "wells": len(samples), "treated_wells": len(treated_wells),
            "vehicle_wells": len(samples) - len(treated_wells),
            "drugs_in_release": len(drugs),
            "drugs_with_an_eligible_structure": sum(d["eligible"] for d in drugs.values()),
            "scaffold_groups": len(scaffold_split),
            "cell_lines_in_release": len(lines),
            "cell_lines_with_pretreatment_rna_and_donor": sum(c["eligible"] for c in lines.values()),
            "donor_groups": len(donor_split),
            "profiles_in_obs": qc["profiles_in_obs"], "qc_passing_profiles": qc["qc_passing"],
            "treated_well_by_line_rows": len(rows),
            "qualifying_rows": sum(r["qualifies"] for r in rows),
            "wells_scored_before_the_freeze": len(inspected),
        },
        "blocks": block_counts(rows, drugs, lines, drug_split, line_split, inspected),
        "excluded_drugs": {n: d["reason"] for n, d in sorted(drugs.items()) if not d["eligible"]},
        "excluded_cell_lines": {n: c["reason"] for n, c in sorted(lines.items()) if not c["eligible"]},
        "scaffold_groups": {g: s for g, s in sorted(scaffold_split.items())},
        "donor_groups": {g: s for g, s in sorted(donor_split.items())},
        "drugs": {n: {"scaffold_group": d.get("scaffold_group"), "split": drug_split[n],
                      "pubchem_cid": d["pubchem_cid"]} for n, d in sorted(drugs.items())},
        "cell_lines": {n: {"name": c["name"], "depmap_model": c["depmap_model"],
                           "donor_group": c.get("donor_group"), "split": line_split[n]}
                       for n, c in sorted(lines.items())},
    }
    body = json.dumps(record, sort_keys=True, ensure_ascii=False).encode("utf-8")
    if args.check:
        frozen = read_json(SPLITS_PATH)
        same = json.dumps({k: v for k, v in frozen.items() if k != "sha256"}, sort_keys=True,
                          ensure_ascii=False).encode("utf-8") == body
        print("splits reproduce from metadata:", same, frozen.get("sha256"))
        return 0 if same else 1
    record["sha256"] = sha256_bytes(body)
    write_json(SPLITS_PATH, record)
    print(json.dumps({"design": record["design"], "blocks": record["blocks"]}, indent=1))
    print("splits sha256", record["sha256"])
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("freeze", help="splits and qualifying counts from metadata only")
    p.add_argument("--check", action="store_true", help="verify the frozen splits reproduce")
    p.set_defaults(func=command_freeze)
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
