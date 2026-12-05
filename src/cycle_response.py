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
from collections import defaultdict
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


# --------------------------------------------------------------------------- scoring the remaining wells

def remaining_wells():
    import cell_state as cs
    samples = tr.sample_table()
    return sorted(set(samples) - set(cs.select_wells(samples)))


def command_stream(args):
    """Per-cell phase scores for the wells tahoe-cell-state-1 did not score, with its frozen scorer.

    Resumable: a file already written is skipped. Expression is decoded two row groups at a time and
    reduced to scores at once, so nothing but the scores is kept."""
    import cell_state as cs
    wanted = remaining_wells()
    t0 = time.time()
    code = cs.command_stream(argparse.Namespace(workers=args.workers), wanted=wanted, out_dir=EXTRA_CELLS)
    done = len(list(EXTRA_CELLS.glob("*.parquet"))) + len(list(EXTRA_CELLS.glob("*.empty")))
    print(f"stream pass finished in {(time.time() - t0) / 60:.1f} min; files done {done}; "
          f"peak rss {peak_rss_gb():.2f} GB")
    return code


def peak_rss_gb():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


# --------------------------------------------------------------------------- rows and counts

ROWS_DEV = LOCAL / "rows-development.json.gz"
ROWS_SEALED = LOCAL / "rows-sealed.json.gz"
FEATURES = LOCAL / "features.npz"
FEATURES_META = LOCAL / "features.json"
COUNTS_PATH = EXP_DIR / "counts.json"
INHERITED_CONDITIONS = ROOT / ".data-cache" / "tahoe-cell-state-1" / "conditions.json.gz"
N_PCS, N_SHUFFLES, FP_BITS = 32, 20, 2048


def aggregate_cells(cells_dir, samples, log=print):
    """Phase counts per (well, cell line) from per-cell score files, one file in memory at a time."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    counts = defaultdict(lambda: [0, 0, 0, 0])
    codes = []
    parts = sorted(Path(cells_dir).glob("*.parquet"))
    for k, part in enumerate(parts):
        t = pq.read_table(part, columns=["cell", "sample", "cell_line", "phase"])
        codes.append(t.column("cell").to_numpy())
        g = t.group_by(["sample", "cell_line", "phase"]).aggregate([("cell", "count")])
        for s, c, ph, n in zip(g.column("sample").to_pylist(), g.column("cell_line").cast(pa.string()).to_pylist(),
                               g.column("phase").to_pylist(), g.column("cell_count").to_pylist()):
            counts[(s, c)][ph] += n
        if (k + 1) % 500 == 0:
            log(f"  aggregated {k + 1}/{len(parts)} files")
    codes = np.concatenate(codes) if codes else np.zeros(0, dtype=np.int64)
    rows = []
    for (smp, line), c in sorted(counts.items()):
        meta = samples[smp]
        rows.append({"sample": smp, "plate": meta["plate"], "drug": meta["drug"], "dose_uM": meta["dose_uM"],
                     "vehicle": meta["vehicle"], "cell_line": line, "n": int(sum(c)),
                     "G1": c[0], "S": c[1], "G2M": c[2], "Undecided": c[3]})
    return rows, codes, len(parts)


def all_rows(log=print, inherited_only=False):
    """Rows of the 381 wells scored earlier plus the wells scored for this experiment, deduplicated."""
    import pyarrow.parquet as pq
    samples = tr.sample_table()
    with gzip.open(INHERITED_CONDITIONS, "rt", encoding="utf-8") as handle:
        inherited = json.load(handle)
    old = [{k: r[k] for k in ("sample", "plate", "drug", "dose_uM", "vehicle", "cell_line", "n",
                              "G1", "S", "G2M", "Undecided")} for r in inherited["rows"]]
    new, new_codes, new_files = ([], np.zeros(0, dtype=np.int64), 0) if inherited_only else \
        aggregate_cells(EXTRA_CELLS, samples, log)
    old_samples = {r["sample"] for r in old}
    overlap = old_samples & {r["sample"] for r in new}
    if overlap:
        raise ValueError(f"{len(overlap)} wells are in both score sets")
    old_codes = np.concatenate([pq.read_table(p, columns=["cell"]).column("cell").to_numpy()
                                for p in sorted(INHERITED_CELLS.glob("*.parquet"))])
    every = np.concatenate([old_codes, new_codes])
    unique = int(len(np.unique(every)))
    del every
    meta = {"profiles_scored_earlier": int(inherited["meta"]["unique_profiles"]),
            "profiles_scored_here": int(len(new_codes)),
            "score_files_here": new_files,
            "cell_identifiers_read": int(len(old_codes) + len(new_codes)),
            "unique_cell_identifiers": unique,
            "duplicates": int(len(old_codes) + len(new_codes) - unique),
            "wells_with_scores": len(old_samples) + len({r["sample"] for r in new})}
    if meta["duplicates"]:
        raise ValueError(f"{meta['duplicates']} duplicated cell identifiers: deduplicate before counting")
    return old + new, meta, samples


def expression_features(lines, splits):
    """Pretreatment features of each eligible line; scaling and components come from non-Tahoe DepMap models."""
    ids = read_json(DEPMAP / "expression_ids.json")
    genes = [g.split(" (")[0] for g in read_json(DEPMAP / "expression_genes.json")]
    x = np.load(DEPMAP / "expression.npy", mmap_mode="r")
    tahoe_models = {c["depmap_model"] for c in splits["cell_lines"].values() if c["depmap_model"]}
    ref = np.array([i for i, m in enumerate(ids) if m not in tahoe_models])
    ref_x = np.asarray(x[ref], dtype=np.float64)
    mean, sd = ref_x.mean(0), ref_x.std(0)
    keep = (mean >= 1.0) & (sd > 0)
    panel = [g for g, k in zip(genes, keep) if k]
    mean, sd = mean[keep], sd[keep]
    z_ref = (ref_x[:, keep] - mean) / sd
    _, sing, vt = np.linalg.svd(z_ref, full_matrices=False)
    comps = vt[:N_PCS]
    pc_sd = sing[:N_PCS] / np.sqrt(len(ref) - 1)
    if sha256_bytes(HALLMARK.read_bytes()) != HALLMARK_SHA256:
        raise ValueError("the Hallmark gene-set file does not match the pinned checksum")
    pos = {g: i for i, g in enumerate(panel)}
    sets = {}
    for row in HALLMARK.read_text(encoding="utf-8").splitlines():
        name, _, *members = row.split("\t")
        sets[name] = sorted({pos[g] for g in members if g in pos})
    names = sorted(sets)
    union = np.array(sorted({i for s in sets.values() for i in s}))

    def activity(z, assign):
        return np.stack([z[:, assign[n]].mean(1) for n in names], 1)
    act_ref = activity(z_ref, sets)
    a_mean, a_sd = act_ref.mean(0), act_ref.std(0)
    hz = (act_ref - a_mean) / a_sd
    _, _, hvt = np.linalg.svd(hz, full_matrices=False)
    rng = np.random.default_rng(int(rank_key("shuffle", "hallmark")[:8], 16))
    shuffled = []
    for _ in range(N_SHUFFLES):
        perm = dict(zip(union.tolist(), rng.permutation(union).tolist()))
        shuffled.append({n: [perm[i] for i in sets[n]] for n in names})
    row_of = {m: i for i, m in enumerate(ids)}
    order = [c for c in lines]
    z = (np.asarray(x[[row_of[splits["cell_lines"][c]["depmap_model"]] for c in order]], dtype=np.float64)[:, keep]
         - mean) / sd
    act = (activity(z, sets) - a_mean) / a_sd
    act_shuffled = []
    for assign in shuffled:
        r = activity(z_ref, assign)
        act_shuffled.append((activity(z, assign) - r.mean(0)) / r.std(0))
    arrays = {"gene_mean": mean, "gene_sd": sd, "components": comps, "pc_sd": pc_sd,
              "pcs": (z @ comps.T) / pc_sd, "activity": act, "activity_mean": a_mean, "activity_sd": a_sd,
              "activity_pcs": act @ hvt[:4].T, "activity_components": hvt[:4],
              "activity_shuffled": np.stack(act_shuffled)}
    meta = {"lines": order, "panel_genes": panel, "pathways": names,
            "pathway_members": {n: sets[n] for n in names},
            "reference_models": int(len(ref)), "panel_size": len(panel),
            "hallmark_sha256": HALLMARK_SHA256, "hallmark_url": HALLMARK_URL,
            "hallmark_genes_in_panel": int(len(union))}
    return arrays, meta


def fingerprints(drugs):
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=FP_BITS)
    out = np.zeros((len(drugs), FP_BITS), dtype=np.uint8)
    for i, d in enumerate(drugs):
        out[i] = gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(d))
    return out


def count_block(rows, drugs, lines):
    return {"aggregated_rows_well_by_line": len(rows),
            "conditions_drug_dose_line": len({(r["drug"], r["dose_uM"], r["cell_line"]) for r in rows}),
            "treatments_drug_dose": len({(r["drug"], r["dose_uM"]) for r in rows}),
            "drugs": len({r["drug"] for r in rows}),
            "scaffold_groups": len({drugs[r["drug"]]["scaffold_group"] for r in rows}),
            "cell_lines": len({r["cell_line"] for r in rows}),
            "donor_groups": len({lines[r["cell_line"]]["donor_group"] for r in rows}),
            "wells": len({r["sample"] for r in rows}),
            "plates": len({r["plate"] for r in rows}),
            "studies": 1,
            "treated_profiles": int(sum(r["n"] for r in rows))}


def block_rows(rows, splits):
    """Qualifying treated rows by block, each with its outcome. Returns (by_block, Conditions)."""
    import cell_state as cs
    cond = cs.Conditions(rows, min_cells=MIN_CELLS)
    drugs, lines = splits["drugs"], splits["cell_lines"]
    by_block = defaultdict(list)
    for r, delta, vn, vk in zip(cond.rows, cond.delta, cond.vn, cond.vk):
        d, c = drugs.get(r["drug"]), lines.get(r["cell_line"])
        if d is None or c is None or d["split"] == "excluded" or c["split"] == "excluded":
            continue
        block = block_of(d["split"], c["split"])
        by_block[block].append({
            "sample": r["sample"], "plate": r["plate"], "drug": r["drug"], "dose_uM": r["dose_uM"],
            "cell_line": r["cell_line"], "n": r["n"], "cycling": r["S"] + r["G2M"],
            "vehicle_n": int(vn), "vehicle_cycling": int(vk), "delta_pp": float(delta), "block": block,
            "scaffold_fold": d["split"], "donor_fold": c["split"]})
    return by_block, cond


def command_build(args):
    """Development rows, features, and the count audit.

    Only development outcomes are written. Rows of the three sealed blocks are counted here (wells, drugs,
    lines, profiles) but their outcomes are written by ``test``, after the checkpoint digest is checked.
    """
    splits = read_json(SPLITS_PATH)
    work = Path(args.work)
    rows, meta, samples = all_rows(inherited_only=args.inherited_only)
    by_block, cond = block_rows(rows, splits)
    qc = tr.qc_counts()
    drugs, lines = splits["drugs"], splits["cell_lines"]
    work.mkdir(parents=True, exist_ok=True)
    with gzip.open(work / ROWS_DEV.name, "wt", encoding="utf-8") as handle:
        json.dump(by_block["development"], handle)
    eligible_lines = sorted(n for n, c in lines.items() if c["split"] != "excluded"
                            and n in {r["cell_line"] for r in rows})
    arrays, fmeta = expression_features(eligible_lines, splits)
    table = drug_table()
    eligible_drugs = sorted(n for n, d in drugs.items() if d["split"] != "excluded")
    arrays["fingerprints"] = fingerprints([table[n]["parent_smiles"] for n in eligible_drugs])
    fmeta["drugs"] = eligible_drugs
    np.savez_compressed(work / FEATURES.name, **arrays)
    write_json(work / FEATURES_META.name, fmeta)
    vehicle_profiles = defaultdict(int)
    for r in rows:
        if r["vehicle"]:
            vehicle_profiles[(r["plate"], r["cell_line"])] += r["n"]
    dev = by_block["development"]
    dev_vehicle = int(sum(vehicle_profiles[k] for k in {(r["plate"], r["cell_line"]) for r in dev}))
    scored = int(sum(r["n"] for r in rows))
    counts = {
        "format": "qhl-cycle-response-counts/1", "experiment_id": EXPERIMENT, "made_utc": utc_now(),
        "modality": "single-cell RNA profiles (no imaging data is used or counted here)",
        "release": {"study": "Tahoe-100M", "revision": tr.REVISION,
                    "profiles_available": qc["profiles_in_obs"],
                    "profiles_passing_release_qc": qc["qc_passing"]},
        "scoring": dict(meta, profiles_in_scored_rows=scored,
                        equals_release_qc_count=bool(scored == qc["qc_passing"])),
        "eligibility": {"rows_well_by_line": len(rows),
                        "treated_rows": cond.treated_conditions,
                        "rows_with_enough_treated_and_vehicle_cells": len(cond.rows),
                        "rows_also_with_eligible_drug_and_line": sum(map(len, by_block.values()))},
        "blocks": {b: count_block(v, drugs, lines) for b, v in sorted(by_block.items())},
        "response_model_training": dict(
            count_block(dev, drugs, lines),
            unique_treated_profiles=int(sum(r["n"] for r in dev)),
            unique_vehicle_profiles_in_matched_denominators=dev_vehicle,
            unique_profiles_used=int(sum(r["n"] for r in dev)) + dev_vehicle,
            note="Each profile is counted once however many folds or refits used its row. A profile enters "
                 "the response model only through its well-by-line phase counts."),
        "inherited": {"tahoe-cell-state-1": {
            "what_is_reused": "the phase rule, its frozen control genes and the per-cell scores of 381 wells",
            "profiles_scored_there": int(meta["profiles_scored_earlier"]),
            "weights_reused_by_the_response_model": "none"}},
        "features": {"reference_depmap_models": fmeta["reference_models"], "panel_genes": fmeta["panel_size"],
                     "hallmark_sets": len(fmeta["pathways"]), "eligible_drugs": len(eligible_drugs),
                     "eligible_lines_with_rows": len(eligible_lines)},
    }
    write_json(work / "counts.json", counts)
    if not args.inherited_only and work == LOCAL:
        write_json(COUNTS_PATH, counts)
    print(json.dumps({k: counts[k] for k in ("scoring", "eligibility", "response_model_training")}, indent=1))
    return 0

# --------------------------------------------------------------------------- development data

LAMBDAS = (0.03, 0.1, 0.3, 1.0, 3.0, 10.0)
KRON_GRID = tuple((lam, w) for lam in (0.1, 1.0, 10.0) for w in (0.25, 1.0))
GBM_GRID = tuple({"max_leaf_nodes": leaves, "l2_regularization": l2}
                 for leaves in (7, 15, 31) for l2 in (0.0, 10.0))
GBM_FIXED = {"max_iter": 100, "learning_rate": 0.1, "min_samples_leaf": 20, "early_stopping": False,
             "random_state": 0}
COMPACT_LRS, COMPACT_SEEDS, COMPACT_EPOCHS = (0.02, 0.05), (0, 1, 2), 300
QUICK = bool(os.environ.get("QHL_CYCLE_QUICK"))          # a code check with tiny budgets; never a result
if QUICK:
    COMPACT_SEEDS, COMPACT_EPOCHS = (0,), 15
BASELINES = ("no_change", "dose_mean", "structure_dose", "structure_expression", "gbm_structure_expression")
ORDER = BASELINES + ("plus_pathway", "plus_dose_by_pathway", "baseline_encoder", "morphology_pretraining",
                     "classical_compact", "quantum_compact")


def load_features(work=None):
    work = work or LOCAL
    arrays = dict(np.load(work / "features.npz"))
    meta = read_json(work / "features.json")
    return arrays, meta


class Matrix:
    """Rows of one or two blocks as a treatment x cell-line matrix of mean changes, with kernels."""

    def __init__(self, rows, arrays, meta, splits):
        self.rows = rows
        self.treatments = sorted({(r["drug"], r["dose_uM"]) for r in rows})
        self.lines = sorted({r["cell_line"] for r in rows})
        ti = {t: i for i, t in enumerate(self.treatments)}
        ci = {c: i for i, c in enumerate(self.lines)}
        self.rt = np.array([ti[(r["drug"], r["dose_uM"])] for r in rows])
        self.rc = np.array([ci[r["cell_line"]] for r in rows])
        self.delta = np.array([r["delta_pp"] for r in rows])
        self.plate = np.array([r["plate"] for r in rows])
        self.row_n = np.array([r["n"] for r in rows], dtype=np.float64)
        self.row_k = np.array([r["cycling"] for r in rows], dtype=np.float64)
        self.row_vn = np.array([r["vehicle_n"] for r in rows], dtype=np.float64)
        self.row_vk = np.array([r["vehicle_cycling"] for r in rows], dtype=np.float64)
        self.set_outcome(self.delta)
        drugs, lines = splits["drugs"], splits["cell_lines"]
        self.drug = np.array([t[0] for t in self.treatments])
        self.dose = np.array([t[1] for t in self.treatments])
        self.scaffold = np.array([drugs[d]["scaffold_group"] for d in self.drug])
        self.donor = np.array([lines[c]["donor_group"] for c in self.lines])
        self.sf = np.array([int(drugs[d]["split"][3:]) if drugs[d]["split"].startswith("dev") else -1
                            for d in self.drug])
        self.df = np.array([int(lines[c]["split"][3:]) if lines[c]["split"].startswith("dev") else -1
                            for c in self.lines])
        di = {d: i for i, d in enumerate(meta["drugs"])}
        li = {c: i for i, c in enumerate(meta["lines"])}
        self.fp = arrays["fingerprints"][[di[d] for d in self.drug]]
        lsel = [li[c] for c in self.lines]
        self.pcs = arrays["pcs"][lsel]
        self.act = arrays["activity"][lsel]
        self.act_pcs = arrays["activity_pcs"][lsel]
        self.act_shuffled = arrays["activity_shuffled"][:, lsel]
        self.pathways = meta["pathways"]

    def set_outcome(self, delta):
        T, C = len(self.treatments), len(self.lines)
        s = np.zeros((T, C))
        n = np.zeros((T, C))
        np.add.at(s, (self.rt, self.rc), delta)
        np.add.at(n, (self.rt, self.rc), 1.0)
        self.M = n > 0
        with np.errstate(invalid="ignore", divide="ignore"):
            self.Y = np.where(self.M, s / n, 0.0)

    def row_treatment(self):
        return self.rt

    def row_scaffold(self):
        return self.scaffold[self.rt]

    def row_donor(self):
        return self.donor[self.rc]


def kernels(train, new=None):
    """Kernels between ``new`` (default: train) and ``train`` matrices: treatment, dose-only and cell kernels."""
    import cycle_models as cm
    new = new or train
    kt = cm.tanimoto(new.fp, train.fp) * cm.dose_kernel(new.dose, train.dose)
    return {"T": kt, "D": cm.dose_kernel(new.dose, train.dose),
            "E": cm.cosine_kernel(train.pcs, new.pcs), "P": cm.cosine_kernel(train.act, new.act)}


def dose_means(Y, M, dose, tt, tc):
    """Training mean change at each dose level; returns a value for every treatment."""
    out = np.zeros(len(dose))
    sub_y, sub_m = Y[np.ix_(tt, tc)], M[np.ix_(tt, tc)]
    overall = sub_y[sub_m].mean() if sub_m.any() else 0.0
    for level in np.unique(dose):
        sel = dose[tt] == level
        m = sub_m[sel]
        out[dose == level] = sub_y[sel][m].mean() if m.any() else overall
    return out


def kron_terms(family, w, K, tt, tc, st, sc, kc_override=None):
    """(train terms, cross terms) of a kernel family. Cell kernels are stored train x new."""
    def kt(name, rows, cols):
        return np.ones((int(rows.sum()), int(cols.sum()))) if name == "1" else K[name][np.ix_(rows, cols)]

    def kc(name, rows, cols):
        if name == "1":
            return np.ones((int(rows.sum()), int(cols.sum())))
        if name == "EP":
            return 0.5 * (K["E"][np.ix_(rows, cols)] + K["P"][np.ix_(rows, cols)])
        return K[name][np.ix_(rows, cols)]
    cell = {"structure_expression": "E", "plus_pathway": "EP", "plus_dose_by_pathway": "EP",
            "baseline_encoder": "Z", "structure_dose": None}[family]
    spec = [(1.0, "T", "1")]
    if cell:
        spec += [(w, "1", cell), (w, "T", cell)]
    if family == "plus_dose_by_pathway":
        spec.append((w, "D", "P"))
    train = [(wt, kt(a, tt, tt), kc(b, tc, tc)) for wt, a, b in spec]
    cross = [(wt, kt(a, st, tt), kc(b, tc, sc)) for wt, a, b in spec]
    return train, cross


def fit_predict_kron(X, K, family, lam, w, tt, tc, st, sc):
    import cycle_models as cm
    base = dose_means(X.Y, X.M, X.dose, tt, tc)
    r = X.Y[np.ix_(tt, tc)] - base[tt][:, None]
    train, cross = kron_terms(family, w, K, tt, tc, st, sc)
    model = cm.KronRidge(lam).fit(train, r, X.M[np.ix_(tt, tc)])
    return model.predict(cross) + base[st][:, None], model


def fit_predict_structure(X, K, lam, tt, tc, st, n_cells, activity=None, a_new=None, kernel="T"):
    """structure_dose (activity None) or the one-pathway model, exact. ``kernel`` names the treatment kernel."""
    import cycle_models as cm
    base = dose_means(X.Y, X.M, X.dose, tt, tc)
    r = X.Y[np.ix_(tt, tc)] - base[tt][:, None]
    model = cm.TreatmentRidge(lam).fit(K[kernel][np.ix_(tt, tt)], r, X.M[np.ix_(tt, tc)], activity)
    return model.predict(K[kernel][np.ix_(st, tt)], a_new, cells=n_cells) + base[st][:, None]


def gbm_features(X, t_idx, c_idx):
    t, c = np.meshgrid(t_idx, c_idx, indexing="ij")
    t, c = t.ravel(), c.ravel()
    return np.hstack([X.fp[t].astype(np.float32), np.log10(X.dose[t])[:, None].astype(np.float32),
                      X.pcs[c].astype(np.float32)]), t, c


def fit_predict_gbm(X, params, tt, tc, st, sc, extra=None):
    from sklearn.ensemble import HistGradientBoostingRegressor
    ti, ci = np.flatnonzero(tt), np.flatnonzero(tc)
    f, t, c = gbm_features(X, ti, ci)
    obs = X.M[t, c]
    varying = f[obs].std(0) > 0
    model = HistGradientBoostingRegressor(**GBM_FIXED, **params)
    model.fit(f[obs][:, varying], X.Y[t, c][obs])
    g, _, _ = gbm_features(X, np.flatnonzero(st), np.flatnonzero(sc))
    return model.predict(g[:, varying]).reshape(int(st.sum()), int(sc.sum()))


def cells_of_folds(X):
    for i in range(DEV_FOLDS):
        for j in range(DEV_FOLDS):
            tt, tc, st, sc = X.sf != i, X.df != j, X.sf == i, X.df == j
            if st.any() and sc.any():
                yield i, j, tt, tc, st, sc


def oof(X, fit_predict):
    """Out-of-fold predictions for every development entry: its scaffold fold and donor fold both unseen."""
    P = np.full(X.Y.shape, np.nan)
    for i, j, tt, tc, st, sc in cells_of_folds(X):
        P[np.ix_(st, sc)] = fit_predict(tt, tc, st, sc)
    return P


def row_abs_error(X, P):
    return np.abs(X.delta - P[X.rt, X.rc])


def macro(X, err, sel=None):
    import cycle_models as cm
    sel = np.ones(len(err), dtype=bool) if sel is None else sel
    return cm.macro_mae(err[sel], X.rt[sel])


# --------------------------------------------------------------------------- development stages

def dev_dir(work):
    d = work / "dev"
    d.mkdir(parents=True, exist_ok=True)
    return d


def load_dev(work):
    splits = read_json(SPLITS_PATH)
    arrays, meta = load_features(work)
    with gzip.open(work / "rows-development.json.gz", "rt", encoding="utf-8") as handle:
        rows = json.load(handle)
    if any(r["block"] != "development" for r in rows):
        raise ValueError("a sealed row is in the development file")
    return Matrix(rows, arrays, meta, splits), arrays, meta, splits


def save_pred(work, name, P, info):
    np.save(dev_dir(work) / f"{name}.npy", P)
    write_json(dev_dir(work) / f"{name}.json", info)


def stage_families(X, K, work, log):
    """no_change, dose_mean, structure_dose and the three Kronecker families, each over its grid."""
    t0 = time.time()
    save_pred(work, "no_change", np.zeros(X.Y.shape), {"family": "no_change", "setting": None})
    P = oof(X, lambda tt, tc, st, sc: np.repeat(dose_means(X.Y, X.M, X.dose, tt, tc)[st][:, None],
                                                int(sc.sum()), 1))
    save_pred(work, "dose_mean", P, {"family": "dose_mean", "setting": None})
    for lam in LAMBDAS:
        P = oof(X, lambda tt, tc, st, sc: fit_predict_structure(X, K, lam, tt, tc, st, int(sc.sum())))
        save_pred(work, f"structure_dose__{lam}", P, {"family": "structure_dose", "setting": {"lambda": lam}})
        log(f"structure_dose lambda {lam}: {macro(X, row_abs_error(X, P)):.4f} pp ({time.time() - t0:.0f} s)")
    for family in ("structure_expression", "plus_pathway", "plus_dose_by_pathway"):
        for lam, w in KRON_GRID:
            its = []

            def fp(tt, tc, st, sc):
                pred, model = fit_predict_kron(X, K, family, lam, w, tt, tc, st, sc)
                its.append(model.iterations)
                return pred
            P = oof(X, fp)
            save_pred(work, f"{family}__{lam}_{w}", P,
                      {"family": family, "setting": {"lambda": lam, "cell_weight": w},
                       "cg_iterations_max": int(max(its))})
            log(f"{family} lambda {lam} w {w}: {macro(X, row_abs_error(X, P)):.4f} pp, "
                f"cg<= {max(its)} ({time.time() - t0:.0f} s)")


def stage_morphology(X, K, work, log):
    """structure_dose with a treatment kernel that mixes Tanimoto with predicted-morphology similarity."""
    import cycle_models as cm
    path = work / "morphology-embedding.npz"
    if not path.exists():
        log("morphology arm not run: no morphology embedding on this machine (python src/cycle_morphology.py build)")
        return
    z = np.load(path, allow_pickle=False)
    row = {d: i for i, d in enumerate(z["drugs"].tolist())}
    emb = z["embedding"][[row[d] for d in X.drug]]
    km = cm.cosine_kernel(emb, emb)
    K["TM"] = (0.5 * cm.tanimoto(X.fp, X.fp) + 0.5 * km) * cm.dose_kernel(X.dose, X.dose)
    t0 = time.time()
    for lam in LAMBDAS:
        P = oof(X, lambda tt, tc, st, sc: fit_predict_structure(X, K, lam, tt, tc, st, int(sc.sum()), kernel="TM"))
        save_pred(work, f"morphology_pretraining__{lam}", P,
                  {"family": "morphology_pretraining", "setting": {"lambda": lam, "morphology_weight": 0.5}})
        log(f"morphology_pretraining lambda {lam}: {macro(X, row_abs_error(X, P)):.4f} pp ({time.time() - t0:.0f} s)")


def stage_encoder(X, K, work, log):
    """structure_expression with the cell kernel from the single-cell baseline encoder's embedding."""
    import cycle_models as cm
    path = work / "encoder-embedding.npz"
    if not path.exists():
        log("baseline_encoder arm not run: no encoder embedding on this machine (python src/cycle_pretrain.py embed)")
        return
    z = np.load(path, allow_pickle=False)
    row = {c: i for i, c in enumerate(z["lines"].tolist())}
    emb = z["embedding"][[row[c] for c in X.lines]]
    emb = (emb - emb.mean(0)) / np.where(emb.std(0) > 0, emb.std(0), 1.0)
    K["Z"] = cm.cosine_kernel(emb, emb)
    t0 = time.time()
    for lam, w in KRON_GRID:
        P = oof(X, lambda tt, tc, st, sc: fit_predict_kron(X, K, "baseline_encoder", lam, w, tt, tc, st, sc)[0])
        save_pred(work, f"baseline_encoder__{lam}_{w}", P,
                  {"family": "baseline_encoder", "setting": {"lambda": lam, "cell_weight": w},
                   "encoder_unique_profiles": int(z["unique_profiles"])})
        log(f"baseline_encoder lambda {lam} w {w}: {macro(X, row_abs_error(X, P)):.4f} pp ({time.time() - t0:.0f} s)")


def stage_gbm(X, K, work, log):
    t0 = time.time()
    for k, params in enumerate(GBM_GRID):
        P = oof(X, lambda tt, tc, st, sc: fit_predict_gbm(X, params, tt, tc, st, sc))
        save_pred(work, f"gbm_structure_expression__{k}", P,
                  {"family": "gbm_structure_expression", "setting": params,
                   "fixed": {k: v for k, v in GBM_FIXED.items() if k != "random_state"}})
        log(f"gbm {params}: {macro(X, row_abs_error(X, P)):.4f} pp ({time.time() - t0:.0f} s)")


def best_setting(X, work, family):
    """The family's setting with the lowest development MAE (its tuning budget is the listed grid)."""
    best = None
    for path in sorted(dev_dir(work).glob(f"{family}__*.json")) + sorted(dev_dir(work).glob(f"{family}.json")):
        info = read_json(path)
        if info["family"] != family:
            continue
        P = np.load(path.with_suffix(".npy"))
        score = macro(X, row_abs_error(X, P))
        if best is None or score < best[0]:
            best = (score, path.stem, info, P)
    return best


_SCAN = {}


def _scan_cell(job):
    """One fold cell of the scan (run in a forked worker): real and shuffled activities for every pathway."""
    from threadpoolctl import threadpool_limits
    i, j, lam, shuffles = job
    X, K = _SCAN["X"], _SCAN["K"]
    tt, tc, st, sc = X.sf != i, X.df != j, X.sf == i, X.df == j
    n_p = len(X.pathways)
    real = np.zeros((n_p, int(st.sum()), int(sc.sum())))
    shuf = np.zeros((shuffles, n_p, int(st.sum()), int(sc.sum())), dtype=np.float32)
    with threadpool_limits(1):
        for p in range(n_p):
            a = X.act[:, p]
            real[p] = fit_predict_structure(X, K, lam, tt, tc, st, None, a[tc], a[sc])
            for s in range(shuffles):
                b = X.act_shuffled[s][:, p]
                shuf[s, p] = fit_predict_structure(X, K, lam, tt, tc, st, None, b[tc], b[sc])
    return i, j, real, shuf


def stage_scan(X, K, work, log, shuffles=None, workers=4):
    """One pathway at a time on top of structure_dose, for the real sets and for every shuffle."""
    import multiprocessing as mp
    t0 = time.time()
    shuffles = shuffles or (2 if QUICK else N_SHUFFLES)
    lam = best_setting(X, work, "structure_dose")[2]["setting"]["lambda"]
    P_real = np.full((len(X.pathways),) + X.Y.shape, np.nan)
    P_shuf = np.full((shuffles, len(X.pathways)) + X.Y.shape, np.nan, dtype=np.float32)
    _SCAN.update(X=X, K=K)
    jobs = [(i, j, lam, shuffles) for i, j, *_ in cells_of_folds(X)]
    with mp.get_context("fork").Pool(workers) as pool:
        for i, j, real, shuf in pool.imap_unordered(_scan_cell, jobs):
            st, sc = X.sf == i, X.df == j
            for p in range(len(X.pathways)):
                P_real[p][np.ix_(st, sc)] = real[p]
                for s in range(shuffles):
                    P_shuf[s, p][np.ix_(st, sc)] = shuf[s, p]
            log(f"scan fold cell ({i},{j}) done ({time.time() - t0:.0f} s)")
    np.save(dev_dir(work) / "scan_real.npy", P_real)
    np.save(dev_dir(work) / "scan_shuffled.npy", P_shuf)
    write_json(dev_dir(work) / "scan.json", {"lambda": lam, "shuffles": shuffles, "pathways": X.pathways})


def stage_shuffled_families(X, K, work, log, shuffles=None):
    """plus_pathway and plus_dose_by_pathway at their selected settings, with shuffled gene sets."""
    import cycle_models as cm
    t0 = time.time()
    shuffles = shuffles or (2 if QUICK else N_SHUFFLES)
    out = {}
    for family in ("plus_pathway", "plus_dose_by_pathway"):
        setting = best_setting(X, work, family)[2]["setting"]
        scores = []
        for s in range(shuffles):
            Ks = dict(K, P=cm.cosine_kernel(X.act_shuffled[s], X.act_shuffled[s]))
            P = oof(X, lambda tt, tc, st, sc: fit_predict_kron(X, Ks, family, setting["lambda"],
                                                               setting["cell_weight"], tt, tc, st, sc)[0])
            np.save(dev_dir(work) / f"shuffled_{family}__{s}.npy", P.astype(np.float32))
            scores.append(macro(X, row_abs_error(X, P)))
            log(f"shuffled {family} {s}: {scores[-1]:.4f} pp ({time.time() - t0:.0f} s)")
        out[family] = {"setting": setting, "macro_mae_by_shuffle": scores}
    write_json(dev_dir(work) / "shuffled_families.json", out)


def compact_inputs(X, K, lam, tt, tc, st, sc):
    """Six inputs per (treatment, line): out-of-fold structure prediction, log dose, four activity PCs."""
    folds = sorted(set(X.sf[tt].tolist()))
    f_hat = np.zeros(len(X.treatments))
    for k in folds:                                   # inner out-of-fold by scaffold fold
        inner_t = tt & (X.sf != k)
        hold = tt & (X.sf == k)
        f_hat[hold] = fit_predict_structure(X, K, lam, inner_t, tc, hold, 1)[:, 0]
    f_hat[st] = fit_predict_structure(X, K, lam, tt, tc, st, 1)[:, 0]

    def build(t_mask, c_mask):
        t, c = np.meshgrid(np.flatnonzero(t_mask), np.flatnonzero(c_mask), indexing="ij")
        t, c = t.ravel(), c.ravel()
        return np.column_stack([f_hat[t], np.log10(X.dose[t]), X.act_pcs[c]]), t, c
    return build(tt, tc), build(st, sc)


def _compact_cell(job):
    """One fold cell of the compact comparison (run in a forked worker, one thread)."""
    import torch
    import cycle_models as cm
    torch.set_num_threads(1)
    i, j, lam = job
    X, K = _SCAN["X"], _SCAN["K"]
    tt, tc, st, sc = X.sf != i, X.df != j, X.sf == i, X.df == j
    (xa, ta, ca), (xb, tb, cb) = compact_inputs(X, K, lam, tt, tc, st, sc)
    obs = X.M[ta, ca]
    out, params = {}, {}
    for kind in ("quantum", "classical"):
        for lr in COMPACT_LRS:
            runs = []
            for seed in COMPACT_SEEDS:
                pred, n_par, _ = cm.fit_compact(kind, xa[obs], X.Y[ta, ca][obs], xb, lr, seed, epochs=COMPACT_EPOCHS)
                runs.append(pred)
                params[kind] = n_par
            out[(kind, lr)] = np.mean(runs, 0).reshape(int(st.sum()), int(sc.sum()))
    return i, j, out, params


def stage_compact(X, K, work, log, workers=4):
    """The simulated circuit and the matched network: same six inputs, rows, seeds, epochs and learning rates."""
    import multiprocessing as mp
    t0 = time.time()
    lam = best_setting(X, work, "structure_dose")[2]["setting"]["lambda"]
    preds = {(kind, lr): np.full(X.Y.shape, np.nan) for kind in ("quantum", "classical") for lr in COMPACT_LRS}
    params = {}
    _SCAN.update(X=X, K=K)
    jobs = [(i, j, lam) for i, j, *_ in cells_of_folds(X)]
    with mp.get_context("fork").Pool(workers) as pool:
        for i, j, out, n_par in pool.imap_unordered(_compact_cell, jobs):
            params.update(n_par)
            for key, block in out.items():
                preds[key][np.ix_(X.sf == i, X.df == j)] = block
            log(f"compact fold cell ({i},{j}) done ({time.time() - t0:.0f} s)")
    for (kind, lr), P in preds.items():
        save_pred(work, f"{kind}_compact__{lr}", P,
                  {"family": f"{kind}_compact", "parameters": params[kind],
                   "setting": {"learning_rate": lr, "seeds": list(COMPACT_SEEDS), "epochs": COMPACT_EPOCHS,
                               "training_sample": 2048, "structure_lambda": lam}})
        log(f"{kind}_compact lr {lr}: {macro(X, row_abs_error(X, P)):.4f} pp")


def stage_diagnostics(X, K, work, log):
    """Descriptive numbers added after the first development comparisons (post hoc; not used for selection).

    How much of the outcome repeats between replicate wells, how large counting noise is, and how well the
    outcome is predicted when one side is familiar: the same treatment in other lines, or the same line
    under other scaffolds.
    """
    cond = defaultdict(list)
    for i, key in enumerate(zip(X.rt.tolist(), X.rc.tolist())):
        cond[key].append(i)
    same, other = [], []
    for idx in cond.values():
        for a in range(len(idx)):
            for b in range(a + 1, len(idx)):
                d = abs(X.delta[idx[a]] - X.delta[idx[b]])
                (same if X.plate[idx[a]] == X.plate[idx[b]] else other).append(d)
    p, q = X.row_k / X.row_n, X.row_vk / X.row_vn
    se = 100 * np.sqrt(p * (1 - p) / X.row_n + q * (1 - q) / X.row_vn)
    counting = se * math.sqrt(2 / math.pi)                    # expected |error| from counting cells alone
    T, C = X.Y.shape
    n_obs = X.M.sum(1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        other_lines = np.where(n_obs > 1, ((X.Y * X.M).sum(1, keepdims=True) - X.Y * X.M) / (n_obs - X.M), np.nan)
    other_scaffolds = np.full((T, C), np.nan)
    for t in range(T):
        use = (X.scaffold != X.scaffold[t]) & (X.dose == X.dose[t])
        m = X.M[use]
        with np.errstate(invalid="ignore", divide="ignore"):
            other_scaffolds[t] = (X.Y[use] * m).sum(0) / m.sum(0)
    dose_level = np.array([X.Y[X.dose == d][X.M[X.dose == d]].mean() for d in X.dose])[:, None]
    additive = other_lines + other_scaffolds - dose_level
    out = {"label": "post hoc and descriptive: computed after the first development comparisons, on development "
                    "rows only, and not used to choose a model",
           "replicate_wells": {
               "conditions_with_two_or_more_wells": int(sum(len(v) > 1 for v in cond.values())),
               "pairs_on_the_same_plate": len(same), "pairs_on_different_plates": len(other),
               "mean_abs_difference_same_plate_pp": _r(np.mean(same)) if same else None,
               "mean_abs_difference_different_plates_pp": _r(np.mean(other)) if other else None},
           "counting_noise": {"what": "expected absolute error of one row from binomial counting of treated and "
                                      "vehicle cells alone", "macro_mean_pp": _r(macro(X, counting)),
                              "median_row_pp": _r(np.median(counting))},
           "one_side_familiar_macro_mae_pp": {}}
    for name, P, what in (
            ("same_treatment_in_other_lines", other_lines, "the treatment's mean change in the other development lines"),
            ("same_line_under_other_scaffolds", other_scaffolds,
             "the line's mean change under drugs of other scaffold groups at the same dose"),
            ("both", additive, "the sum of the two, minus the dose mean")):
        ok = np.isfinite(P[X.rt, X.rc])
        e = np.abs(X.delta - np.where(np.isfinite(P), P, 0.0)[X.rt, X.rc])
        out["one_side_familiar_macro_mae_pp"][name] = {
            "what": what, "rows": int(ok.sum()), "macro_mae_pp": _r(macro(X, e, ok)),
            "no_change_on_the_same_rows_pp": _r(macro(X, np.abs(X.delta), ok))}
        log(f"diagnostic {name}: {out['one_side_familiar_macro_mae_pp'][name]}")
    log(f"diagnostic replicates: {out['replicate_wells']}; counting noise {out['counting_noise']['macro_mean_pp']}")
    write_json(dev_dir(work) / "diagnostics.json", out)


# --------------------------------------------------------------------------- report on development folds

DEVELOPMENT_PATH = EXP_DIR / "development.json"
BOOT_DRAWS = 2000


def _r(x, d=4):
    return None if x is None or (isinstance(x, float) and not np.isfinite(x)) else round(float(x), d)


def _ci(s, d=4):
    return {"estimate": _r(s["estimate"], d), "ci95": [_r(s["ci95"][0], d), _r(s["ci95"][1], d)]}


def leave_one_out_gain(X, gain, key):
    """The treatment-macro gain after removing each drug (or plate) in turn; the smallest is reported."""
    import cycle_models as cm
    labels = X.drug[X.rt] if key == "drug" else X.plate
    worst = None
    for name in np.unique(labels):
        keep = labels != name
        g = cm.macro_mae(gain[keep], X.rt[keep])
        if worst is None or g < worst[1]:
            worst = (str(name), g)
    return {"removed": worst[0], "gain_pp": _r(worst[1])}


def fold_gains(X, gain):
    import cycle_models as cm
    by_s = [cm.macro_mae(gain[X.sf[X.rt] == i], X.rt[X.sf[X.rt] == i]) for i in range(DEV_FOLDS)]
    by_d = [cm.macro_mae(gain[X.df[X.rc] == j], X.rt[X.df[X.rc] == j]) for j in range(DEV_FOLDS)]
    return by_s, by_d


def family_table(X, work):
    out = {}
    for family in ORDER:
        tried = []
        for path in sorted(dev_dir(work).glob(f"{family}__*.json")) + sorted(dev_dir(work).glob(f"{family}.json")):
            info = read_json(path)
            if info["family"] != family:
                continue
            P = np.load(path.with_suffix(".npy"))
            tried.append({"setting": info["setting"], "macro_mae_pp": _r(macro(X, row_abs_error(X, P))),
                          "name": path.stem, **({"parameters": info["parameters"]} if "parameters" in info else {})})
        if tried:
            best = min(tried, key=lambda t: t["macro_mae_pp"])
            out[family] = {"selected_setting": best["setting"], "name": best["name"],
                           "settings_tried": tried, "P": np.load(dev_dir(work) / f"{best['name']}.npy")}
    return out


def stage_report(X, K, work, log):
    import cycle_models as cm
    fams = family_table(X, work)
    boot = cm.TwoWayBootstrap(X.rt, X.row_scaffold(), X.row_donor(), draws=BOOT_DRAWS, seed=20261205)
    err = {f: row_abs_error(X, v["P"]) for f, v in fams.items()}
    if any(not np.isfinite(e).all() for e in err.values()):
        raise ValueError("a development row has no prediction from some family")
    strongest = min((f for f in BASELINES if f in err), key=lambda f: macro(X, err[f]))
    table = {}
    for f in fams:
        table[f] = {
            "selected_setting": fams[f]["selected_setting"],
            "settings_tried": [{k: v for k, v in t.items() if k != "name"} for t in fams[f]["settings_tried"]],
            "macro_mae_pp": _ci(boot.summary(err[f])),
            "row_mae_pp": _r(err[f].mean()),
            "by_dose_macro_mae_pp": {str(d): _r(macro(X, err[f], X.dose[X.rt] == d)) for d in np.unique(X.dose)},
            "minus_no_change_pp": _ci(boot.summary(err[f] - err["no_change"])),
            "minus_strongest_baseline_pp": _ci(boot.summary(err[f] - err[strongest])),
        }
    # ---- one pathway at a time
    pattern = None
    scan_path = dev_dir(work) / "scan_real.npy"
    if scan_path.exists() and (dev_dir(work) / "scan_shuffled.npy").exists():
        info = read_json(dev_dir(work) / "scan.json")
        sd_name = f"structure_dose__{info['lambda']}"
        e_sd = row_abs_error(X, np.load(dev_dir(work) / f"{sd_name}.npy"))
        real = np.load(scan_path)
        shuf = np.load(dev_dir(work) / "scan_shuffled.npy")
        base = macro(X, e_sd)
        shuffled_best = [max(base - macro(X, row_abs_error(X, shuf[s, p])) for p in range(shuf.shape[1]))
                         for s in range(shuf.shape[0])]
        threshold = float(np.percentile(shuffled_best, 95))
        rows = []
        for p, name in enumerate(X.pathways):
            gain = e_sd - row_abs_error(X, real[p])
            g = cm.macro_mae(gain, X.rt)
            by_s, by_d = fold_gains(X, gain)
            rec = {"pathway": name, "gain_pp": _ci(boot.summary(gain)),
                   "gain_by_scaffold_fold_pp": [_r(v) for v in by_s],
                   "gain_by_donor_fold_pp": [_r(v) for v in by_d],
                   "scaffold_folds_positive": int(sum(v > 0 for v in by_s)),
                   "donor_folds_positive": int(sum(v > 0 for v in by_d)),
                   "exceeds_shuffled_95th": bool(g > threshold)}
            rec["recurs_across_folds"] = rec["scaffold_folds_positive"] >= 4 and rec["donor_folds_positive"] >= 4
            if rec["recurs_across_folds"] and rec["exceeds_shuffled_95th"]:
                rec["without_top_drug"] = leave_one_out_gain(X, gain, "drug")
                rec["without_top_plate"] = leave_one_out_gain(X, gain, "plate")
                rec["brought_forward"] = bool(rec["without_top_drug"]["gain_pp"] > 0
                                              and rec["without_top_plate"]["gain_pp"] > 0)
            else:
                rec["brought_forward"] = False
            rows.append(rec)
        rows.sort(key=lambda r: -r["gain_pp"]["estimate"])
        pattern = {"base": "structure_dose", "lambda": info["lambda"],
                   "shuffled_best_gain_pp": {"values": [_r(v) for v in sorted(shuffled_best)],
                                             "p95": _r(threshold), "shuffles": len(shuffled_best)},
                   "pathways_with_positive_gain": int(sum(r["gain_pp"]["estimate"] > 0 for r in rows)),
                   "brought_forward": [r["pathway"] for r in rows if r["brought_forward"]],
                   "pathways": rows}
        for r in rows:
            if r["brought_forward"]:
                p = X.pathways.index(r["pathway"])
                name = f"single_pathway:{r['pathway']}"
                err[name] = row_abs_error(X, real[p])
                fams[name] = {"selected_setting": {"lambda": info["lambda"], "pathway": r["pathway"]}, "P": real[p]}
                table[name] = {"selected_setting": fams[name]["selected_setting"],
                               "macro_mae_pp": _ci(boot.summary(err[name])), "row_mae_pp": _r(err[name].mean()),
                               "minus_no_change_pp": _ci(boot.summary(err[name] - err["no_change"])),
                               "minus_strongest_baseline_pp": _ci(boot.summary(err[name] - err[strongest]))}
    # ---- shuffled pathway control for the two pathway families
    shuffled = None
    sf_path = dev_dir(work) / "shuffled_families.json"
    if sf_path.exists():
        shuffled = {}
        for family, rec in read_json(sf_path).items():
            real_mae = macro(X, err[family])
            vals = rec["macro_mae_by_shuffle"]
            shuffled[family] = {"real_macro_mae_pp": _r(real_mae),
                                "shuffled_macro_mae_pp": {"min": _r(min(vals)), "median": _r(float(np.median(vals))),
                                                          "max": _r(max(vals)), "shuffles": len(vals)},
                                "shuffles_at_least_as_good_as_real": int(sum(v <= real_mae for v in vals)),
                                "real_minus_expression_only_pp":
                                    _ci(boot.summary(err[family] - err["structure_expression"]))}
    # ---- quantum against its matched classical model
    compact = None
    if "quantum_compact" in err and "classical_compact" in err:
        compact = {"quantum_minus_classical_pp": _ci(boot.summary(err["quantum_compact"] - err["classical_compact"])),
                   "quantum_parameters": fams["quantum_compact"]["settings_tried"][0].get("parameters"),
                   "classical_parameters": fams["classical_compact"]["settings_tried"][0].get("parameters"),
                   "note": "exact statevector simulation on a classical computer; no quantum hardware, shots or noise"}
    # ---- selection, by the rule in the plan
    order = [f for f in ORDER if f in err] + [f for f in err if f.startswith("single_pathway:")]
    candidate = min(order, key=lambda f: macro(X, err[f]))
    selected, why = candidate, "lowest development error"
    for f in order[:order.index(candidate)]:
        lo, hi = boot.summary(err[candidate] - err[f])["ci95"]
        if hi >= 0:
            selected = f
            why = (f"{candidate} has the lowest development error, but its difference to the simpler {f} "
                   f"has a 95% interval that contains 0, so {f} is selected")
            break
    gain_sel = err[strongest] - err[selected]
    record = {
        "format": "qhl-cycle-response-development/1", "experiment_id": EXPERIMENT, "made_utc": utc_now(),
        "evidence": "development: every number here comes from development folds of Tahoe-100M; 7,698 of the "
                    "rows are in wells analysed in earlier work",
        "rows": len(X.rows), "treatments": len(X.treatments), "drugs": len(set(X.drug.tolist())),
        "scaffold_groups": len(set(X.scaffold.tolist())), "cell_lines": len(X.lines),
        "donor_groups": len(set(X.donor.tolist())), "plates": len(set(X.plate.tolist())),
        "fold_cells": DEV_FOLDS * DEV_FOLDS,
        "metric": "treatment-macro MAE in percentage points; intervals from a two-way cluster bootstrap over "
                  f"scaffold groups and donor groups, {BOOT_DRAWS} draws",
        "families": table, "strongest_baseline": strongest,
        "not_run": {f: "no saved predictions for this family" for f in ORDER if f not in err},
        "single_pathway_scan": pattern, "shuffled_pathway_control": shuffled, "quantum_vs_classical": compact,
        "selection": {"candidate": candidate, "selected": selected, "why": why,
                      "selected_minus_strongest_baseline_pp": _ci(boot.summary(-gain_sel)),
                      "gain_without_top_drug": leave_one_out_gain(X, gain_sel, "drug") if selected != strongest else None,
                      "gain_without_top_plate": leave_one_out_gain(X, gain_sel, "plate") if selected != strongest else None},
    }
    curves = dev_dir(work) / "curves.json"
    if curves.exists():
        record["scaling_curves"] = read_json(curves)
    diagnostics = dev_dir(work) / "diagnostics.json"
    if diagnostics.exists():
        record["post_hoc_diagnostics"] = read_json(diagnostics)
    write_json(work / "development.json", record)
    if work == LOCAL:
        write_json(DEVELOPMENT_PATH, record)
    for f in order:
        log(f"{f:38s} {table[f]['macro_mae_pp']['estimate']:.4f}  vs baseline "
            f"{table[f]['minus_strongest_baseline_pp']['estimate']:+.4f} "
            f"{table[f]['minus_strongest_baseline_pp']['ci95']}")
    log(f"strongest baseline {strongest}; selected {selected} ({why})")
    if pattern:
        log(f"pathways brought forward: {pattern['brought_forward']}; shuffled p95 {pattern['shuffled_best_gain_pp']['p95']}")


# --------------------------------------------------------------------------- scaling curves

CELL_LEVELS = (25, 50, 100, 200, 400, None)
DRUG_LEVELS = (16, 32, 64, 128, 200, None)
LINE_LEVELS = (6, 12, 18, None)
PLATE_LEVELS = (2, 4, 8, None)
CURVE_SEEDS = 3


def family_predictor(X, K, family, setting):
    """fit_predict(tt, tc, st, sc) for a family at one setting (used by the curves and the final fit)."""
    if family == "no_change":
        return lambda tt, tc, st, sc: np.zeros((int(st.sum()), int(sc.sum())))
    if family == "dose_mean":
        return lambda tt, tc, st, sc: np.repeat(dose_means(X.Y, X.M, X.dose, tt, tc)[st][:, None], int(sc.sum()), 1)
    if family == "structure_dose":
        return lambda tt, tc, st, sc: fit_predict_structure(X, K, setting["lambda"], tt, tc, st, int(sc.sum()))
    if family.startswith("single_pathway:"):
        a = X.act[:, X.pathways.index(setting["pathway"])]
        return lambda tt, tc, st, sc: fit_predict_structure(X, K, setting["lambda"], tt, tc, st, None, a[tc], a[sc])
    if family == "gbm_structure_expression":
        return lambda tt, tc, st, sc: fit_predict_gbm(X, setting, tt, tc, st, sc)
    if family in ("structure_expression", "plus_pathway", "plus_dose_by_pathway", "baseline_encoder"):
        return lambda tt, tc, st, sc: fit_predict_kron(X, K, family, setting["lambda"], setting["cell_weight"],
                                                       tt, tc, st, sc)[0]
    raise ValueError(f"no curve for {family}")


def stage_curves(X, K, work, log):
    """Development error against cells per well, and against independent drugs, lines and plates."""
    import cycle_models as cm
    dev = read_json(work / "development.json")
    models = {}
    for f in dict.fromkeys(["dose_mean", "structure_dose", dev["strongest_baseline"], dev["selection"]["selected"]]):
        if f in ("quantum_compact", "classical_compact"):
            continue
        models[f] = dev["families"][f]["selected_setting"]
    full_delta = X.delta.copy()
    diag = [(i, X.sf != i, X.df != i, X.sf == i, X.df == i) for i in range(DEV_FOLDS)]
    test_rows = X.sf[X.rt] == X.df[X.rc]

    def run(delta, row_keep, t_keep, c_keep):
        """Diagonal-fold error of each model when training outcomes are (delta, row_keep) on kept drugs/lines."""
        s = np.zeros(X.Y.shape)
        n = np.zeros(X.Y.shape)
        np.add.at(s, (X.rt[row_keep], X.rc[row_keep]), delta[row_keep])
        np.add.at(n, (X.rt[row_keep], X.rc[row_keep]), 1.0)
        X.M = n > 0
        X.Y = np.where(X.M, s / np.where(n > 0, n, 1.0), 0.0)
        out = {}
        for f, setting in models.items():
            fp = family_predictor(X, K, f, setting)
            P = np.full(X.Y.shape, np.nan)
            for i, tt, tc, st, sc in diag:
                tt2, tc2 = tt & t_keep & X.M.any(1), tc & c_keep & X.M.any(0)
                P[np.ix_(st, sc)] = fp(tt2, tc2, st, sc)
            e = np.abs(full_delta - P[X.rt, X.rc])
            out[f] = cm.macro_mae(e[test_rows], X.rt[test_rows])
        return out
    all_rows_, all_t, all_c = np.ones(len(X.rows), bool), np.ones(len(X.treatments), bool), np.ones(len(X.lines), bool)
    curves = {"models": models, "evaluated_on": "the five diagonal fold cells, full-depth outcomes",
              "seeds": CURVE_SEEDS, "cells_per_well": [], "training_drugs": [], "training_lines": [],
              "training_plates": []}
    plate_key = np.array([f"{p}|{c}" for p, c in zip(X.plate, X.rc)])
    veh_groups, veh_idx = np.unique(plate_key, return_inverse=True)
    veh_n = np.zeros(len(veh_groups))
    veh_k = np.zeros(len(veh_groups))
    veh_n[veh_idx], veh_k[veh_idx] = X.row_vn, X.row_vk
    drugs = np.unique(X.drug)
    plates = np.unique(X.plate)
    for level in CELL_LEVELS:
        res = []
        for seed in range(CURVE_SEEDS if level else 1):
            rng = np.random.default_rng(1000 + seed)
            if level is None:
                delta, used = full_delta, float(X.row_n.sum() + veh_n.sum())
            else:
                n2 = np.minimum(X.row_n, level).astype(np.int64)
                k2 = rng.hypergeometric(X.row_k.astype(np.int64), (X.row_n - X.row_k).astype(np.int64), n2)
                vn2 = np.minimum(veh_n, 2 * level).astype(np.int64)
                vk2 = rng.hypergeometric(veh_k.astype(np.int64), (veh_n - veh_k).astype(np.int64), vn2)
                delta = 100 * (k2 / n2 - (vk2 / vn2)[veh_idx])
                used = float(n2.sum() + vn2.sum())
            res.append((run(delta, all_rows_, all_t, all_c), used))
        curves["cells_per_well"].append({"cells_per_well_cap": level, "profiles_used": int(np.mean([u for _, u in res])),
                                         "macro_mae_pp": {f: _r(np.mean([r[f] for r, _ in res])) for f in models}})
        log(f"curve cells/well {level}: {curves['cells_per_well'][-1]['macro_mae_pp']}")
    for label, levels, pool in (("training_drugs", DRUG_LEVELS, drugs), ("training_lines", LINE_LEVELS, None),
                                ("training_plates", PLATE_LEVELS, plates)):
        for level in levels:
            res = []
            for seed in range(CURVE_SEEDS if level else 1):
                rng = np.random.default_rng(2000 + seed)
                t_keep, c_keep, row_keep = all_t, all_c, all_rows_
                if level is not None and label == "training_drugs":
                    # the same number of training drugs in every fold: sample within each scaffold fold
                    chosen = set()
                    for i in range(DEV_FOLDS):
                        inside = np.unique(X.drug[X.sf == i])
                        chosen |= set(rng.choice(inside, min(len(inside), max(1, level // (DEV_FOLDS - 1))),
                                                 replace=False).tolist())
                    t_keep = np.array([d in chosen for d in X.drug])
                elif level is not None and label == "training_lines":
                    chosen = set()
                    for j in range(DEV_FOLDS):
                        inside = np.flatnonzero(X.df == j)
                        chosen |= set(rng.choice(inside, min(len(inside), max(1, round(level / (DEV_FOLDS - 1)))),
                                                 replace=False).tolist())
                    c_keep = np.array([c in chosen for c in range(len(X.lines))])
                elif level is not None:
                    chosen = set(rng.choice(pool, level, replace=False).tolist())
                    row_keep = np.array([p in chosen for p in X.plate])
                res.append(run(full_delta, row_keep, t_keep, c_keep))
            curves[label].append({"level": level, "macro_mae_pp": {f: _r(np.mean([r[f] for r in res])) for f in models}})
            log(f"curve {label} {level}: {curves[label][-1]['macro_mae_pp']}")
    X.set_outcome(full_delta)
    write_json(dev_dir(work) / "curves.json", curves)


STAGES = {"families": stage_families, "gbm": stage_gbm, "scan": stage_scan,
          "shuffled": stage_shuffled_families, "compact": stage_compact, "report": stage_report,
          "curves": stage_curves, "morphology": stage_morphology, "encoder": stage_encoder,
          "diagnostics": stage_diagnostics}


def command_develop(args):
    """Development comparisons. Only development rows are read; every stage saves its predictions."""
    work = Path(args.work)
    X, arrays, meta, splits = load_dev(work)
    K = kernels(X)
    log_path = dev_dir(work) / "log.txt"

    def log(text):
        line = f"{utc_now()} {text}"
        print(line, flush=True)
        with open(log_path, "a", encoding="utf-8") as handle:
            handle.write(line + "\n")
    log(f"development: {len(X.rows)} rows, {len(X.treatments)} treatments, {len(X.lines)} lines, "
        f"observed {int(X.M.sum())}/{X.M.size}")
    for name in args.stage:
        t0 = time.time()
        STAGES[name](X, K, work, log)
        log(f"stage {name} finished in {(time.time() - t0) / 60:.1f} min, peak rss {peak_rss_gb():.2f} GB")
    return 0


# --------------------------------------------------------------------------- checkpoint

CHECKPOINT_DIR = LOCAL / "checkpoint"
CHECKPOINT_FILE = "cycle-response-1.npz"
CHECKPOINT_RECORD = EXP_DIR / "checkpoint.json"
RESULT_PATH = EXP_DIR / "result.json"
CHECKPOINT_FORMAT = "qhl-cycle-response-checkpoint/1"
KERNEL_FAMILIES = ("structure_expression", "plus_pathway", "plus_dose_by_pathway")


def fit_final(X, K, family, setting):
    """Fit one family on every development entry; returns the arrays a Predictor needs."""
    import cycle_models as cm
    tt, tc = np.ones(len(X.treatments), bool), np.ones(len(X.lines), bool)
    levels = np.unique(X.dose)
    base = dose_means(X.Y, X.M, X.dose, tt, tc)
    out = {"dose_levels": levels, "dose_mean": np.array([base[X.dose == d][0] for d in levels])}
    r = X.Y - base[:, None]
    if family in ("no_change", "dose_mean"):
        return out
    if family == "structure_dose" or family.startswith("single_pathway:"):
        a = X.act[:, X.pathways.index(setting["pathway"])] if "pathway" in setting else None
        m = cm.TreatmentRidge(setting["lambda"]).fit(K["T"], r, X.M, a)
        out["u"] = m.u
        if a is not None:
            out["gamma"], out["v"] = np.array([m.gamma]), m.v
        return out
    if family in KERNEL_FAMILIES:
        train, _ = kron_terms(family, setting["cell_weight"], K, tt, tc, tt, tc)
        m = cm.KronRidge(setting["lambda"]).fit(train, r, X.M)
        out["alpha"] = m.alpha
        return out
    if family == "gbm_structure_expression":
        # the fitted trees are stored as a pickle inside the checkpoint; reading them needs scikit-learn
        import pickle
        from sklearn.ensemble import HistGradientBoostingRegressor
        f, t, c = gbm_features(X, np.arange(len(X.treatments)), np.arange(len(X.lines)))
        obs = X.M[t, c]
        varying = f[obs].std(0) > 0
        model = HistGradientBoostingRegressor(**GBM_FIXED, **{k: setting[k] for k in GBM_GRID[0]})
        model.fit(f[obs][:, varying], X.Y[t, c][obs])
        out["varying"] = varying
        out["pickle"] = np.frombuffer(pickle.dumps(model, protocol=4), dtype=np.uint8)
        return out
    raise ValueError(f"{family} cannot be frozen in this checkpoint format")


class Predictor:
    """A frozen model: predictions for any structures, doses and untreated profiles, from the checkpoint alone."""

    def __init__(self, path):
        self.path = Path(path)
        z = np.load(self.path, allow_pickle=False)
        self.z = {k: z[k] for k in z.files}
        self.meta = json.loads(str(self.z.pop("meta")))
        if self.meta["format"] != CHECKPOINT_FORMAT:
            raise ValueError("not a cycle-response checkpoint")
        self.models = self.meta["models"]
        self._trees = {}

    def cell_features(self, values_by_gene):
        """Standardised panel values -> (expression components, pathway activities, coverage)."""
        panel = self.meta["panel_genes"]
        x = np.array([values_by_gene.get(g, np.nan) for g in panel], dtype=np.float64)
        have = np.isfinite(x)
        z = np.where(have, (x - self.z["gene_mean"]) / self.z["gene_sd"], 0.0)
        return self.features_from_z(z[None, :]) + (float(have.mean()),)

    def features_from_z(self, z):
        pcs = (z @ self.z["components"].T) / self.z["pc_sd"]
        act = np.stack([z[:, self.meta["pathway_members"][n]].mean(1) for n in self.meta["pathways"]], 1)
        return pcs, (act - self.z["activity_mean"]) / self.z["activity_sd"]

    def base(self, dose):
        return np.interp(np.log10(dose), np.log10(self.z["dose_levels"]), self.z[self.key + "dose_mean"])

    def predict(self, name, fp, dose, pcs, act):
        """(n treatments) x (m cells) predicted changes, percentage points, for the model ``name``."""
        import cycle_models as cm
        spec = self.models[name]
        family, setting = spec["family"], spec["setting"]
        self.key = f"{name}/"
        dose = np.asarray(dose, dtype=np.float64)
        n, m = len(dose), len(pcs)
        if family == "no_change":
            return np.zeros((n, m))
        base = self.base(np.asarray(dose, dtype=np.float64))[:, None]
        if family == "dose_mean":
            return np.repeat(base, m, 1)
        if family == "gbm_structure_expression":
            import pickle
            if name not in self._trees:
                self._trees[name] = pickle.loads(self.z[self.key + "pickle"].tobytes())
            t, c = (a.ravel() for a in np.meshgrid(np.arange(n), np.arange(m), indexing="ij"))
            f = np.hstack([np.asarray(fp)[t].astype(np.float32), np.log10(dose[t])[:, None].astype(np.float32),
                           np.asarray(pcs)[c].astype(np.float32)])
            return self._trees[name].predict(f[:, self.z[self.key + "varying"]]).reshape(n, m)
        kt = cm.tanimoto(fp, self.z["train_fp"]) * cm.dose_kernel(dose, self.z["train_dose"])
        if family == "structure_dose" or family.startswith("single_pathway:"):
            g0 = kt @ self.z[self.key + "u"]
            if "pathway" not in setting:
                return np.repeat(g0[:, None], m, 1) + base
            a = act[:, self.meta["pathways"].index(setting["pathway"])]
            return g0[:, None] + (float(self.z[self.key + "gamma"][0]) + kt @ self.z[self.key + "v"])[:, None] * a[None, :] + base
        K = {"T": kt, "D": cm.dose_kernel(dose, self.z["train_dose"]),
             "E": cm.cosine_kernel(self.z["train_pcs"], pcs), "P": cm.cosine_kernel(self.z["train_act"], act)}
        K["EP"] = 0.5 * (K["E"] + K["P"])
        w = setting["cell_weight"]
        cell = "E" if family == "structure_expression" else "EP"
        alpha = self.z[self.key + "alpha"]
        ones_t, ones_c = np.ones((n, alpha.shape[0])), np.ones((alpha.shape[1], m))
        out = kt @ alpha @ ones_c + w * (ones_t @ alpha @ K[cell]) + w * (kt @ alpha @ K[cell])
        if family == "plus_dose_by_pathway":
            out = out + w * (K["D"] @ alpha @ K["P"])
        return out + base

    def nearest_drug_similarity(self, fp):
        import cycle_models as cm
        return cm.tanimoto(fp, self.z["train_drug_fp"]).max(1)

    def cell_distance(self, pcs):
        import cycle_models as cm
        return 1.0 - cm.cosine_kernel(pcs, self.z["train_pcs"]).max(1)


def withholding_thresholds(X):
    """From development folds: nearest-training-drug similarity (10th pct) and cell distance (90th pct)."""
    import cycle_models as cm
    drugs = np.unique(X.drug)
    first = np.array([np.flatnonzero(X.drug == d)[0] for d in drugs])
    fold = X.sf[first]
    sim = cm.tanimoto(X.fp[first], X.fp[first])
    nearest = np.array([sim[i][fold != fold[i]].max() for i in range(len(drugs))])
    ksim = cm.cosine_kernel(X.pcs, X.pcs)
    dist = np.array([1.0 - ksim[j][X.df != X.df[j]].max() for j in range(len(X.lines))])
    return {"min_nearest_training_drug_tanimoto": float(np.percentile(nearest, 10)),
            "max_cell_distance": float(np.percentile(dist, 90)),
            "development_nearest_drug_tanimoto": {"p10": float(np.percentile(nearest, 10)),
                                                  "median": float(np.median(nearest))},
            "development_cell_distance": {"median": float(np.median(dist)), "p90": float(np.percentile(dist, 90))}}


def build_checkpoint(path, X, K, arrays, meta, splits, selected, strongest, settings, selected_error, counts,
                     synthetic=False):
    """Fit the named models on every entry of X and write one reloadable file. Returns (info, sha256)."""
    import cycle_models as cm
    names = list(dict.fromkeys(["no_change", "dose_mean", strongest, selected]))
    payload = {"train_fp": X.fp, "train_dose": X.dose, "train_pcs": X.pcs, "train_act": X.act,
               "train_y": X.Y, "train_mask": X.M,
               "train_drug_fp": X.fp[[np.flatnonzero(X.drug == d)[0] for d in np.unique(X.drug)]],
               "gene_mean": arrays["gene_mean"], "gene_sd": arrays["gene_sd"],
               "components": arrays["components"], "pc_sd": arrays["pc_sd"],
               "activity_mean": arrays["activity_mean"], "activity_sd": arrays["activity_sd"]}
    models = {}
    for name in names:
        fitted = fit_final(X, K, name, settings[name])
        models[name] = {"family": name, "setting": settings[name]}
        for k, v in fitted.items():
            payload[f"{name}/{k}"] = np.asarray(v)
            if k == "dose_levels":
                payload["dose_levels"] = np.asarray(v)
    conformal = {}
    for d in np.unique(X.dose):
        e = selected_error[X.dose[X.rt] == d]
        conformal[str(d)] = {"n": int(len(e)), "half_width_80_pp": cm.conformal_quantile(e, 0.80),
                             "half_width_95_pp": cm.conformal_quantile(e, 0.95)}
    info = {
        "format": CHECKPOINT_FORMAT, "experiment_id": EXPERIMENT, "made_utc": utc_now(), "synthetic": bool(synthetic),
        "selected": selected, "strongest_baseline": strongest, "models": models,
        "supported": {"exposure_h": EXPOSURE_H, "dose_uM": [float(X.dose.min()), float(X.dose.max())],
                      "expression": "log2(TPM+1), human gene symbols", "min_gene_coverage": 0.8},
        "conformal_by_dose": conformal, "withholding": withholding_thresholds(X),
        "panel_genes": meta["panel_genes"], "pathways": meta["pathways"],
        "pathway_members": meta["pathway_members"],
        "train_treatments": [[d, float(x)] for d, x in X.treatments], "train_lines": X.lines,
        "train_line_names": [splits["cell_lines"][c]["name"] for c in X.lines],
        "training_counts": counts,
        "plan_sha256": sha256_bytes(PLAN_PATH.read_bytes()), "splits_sha256": splits.get("sha256"),
        "tahoe_revision": tr.REVISION, "hallmark_sha256": HALLMARK_SHA256,
    }
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, meta=np.array(json.dumps(info, ensure_ascii=False)), **payload)
    return info, tr.sha256_file(path)


def command_freeze_model(args):
    """Fit the selected model and the baselines on the whole development block and write the checkpoint."""
    work = Path(args.work)
    if (work == LOCAL and CHECKPOINT_RECORD.exists()) and not args.force:
        raise SystemExit("checkpoint.json exists: the model is frozen")
    X, arrays, meta, splits = load_dev(work)
    K = kernels(X)
    dev = read_json(work / "development.json")
    selected, strongest = dev["selection"]["selected"], dev["strongest_baseline"]
    settings = {n: dev["families"][n]["selected_setting"] for n in ("no_change", "dose_mean", strongest, selected)}
    if selected.startswith("single_pathway:"):
        P_sel = np.load(dev_dir(work) / "scan_real.npy")[X.pathways.index(selected.split(":", 1)[1])]
    else:
        P_sel = best_setting(X, work, selected)[3]
    counts = read_json(work / "counts.json")["response_model_training"]
    path = work / "checkpoint" / CHECKPOINT_FILE
    info, digest = build_checkpoint(path, X, K, arrays, meta, splits, selected, strongest, settings,
                                    row_abs_error(X, P_sel), counts)
    # reload from disk: the file alone must reproduce the fit
    P = Predictor(path).predict(selected, X.fp, X.dose, X.pcs, X.act)
    record = {"format": "qhl-cycle-response-checkpoint-record/1", "experiment_id": EXPERIMENT,
              "frozen_utc": info["made_utc"], "file": CHECKPOINT_FILE, "bytes": path.stat().st_size,
              "sha256": digest, "selected": selected, "strongest_baseline": strongest,
              "models": info["models"], "conformal_by_dose": info["conformal_by_dose"],
              "withholding": info["withholding"], "training_counts": info["training_counts"],
              "reload_check": {"development_fit_macro_mae_pp": _r(macro(X, row_abs_error(X, P))),
                               "predictions_finite": bool(np.isfinite(P).all())},
              "reserved_test_opened": False,
              "where": "The checkpoint stays on the machine that made it (.data-cache/cycle-response-1/checkpoint/). "
                       "It holds aggregated Tahoe-100M outcomes and model arrays, no cell-level data."}
    write_json(work / "checkpoint.json", record)
    if work == LOCAL:
        write_json(CHECKPOINT_RECORD, record)
    print(json.dumps({k: record[k] for k in ("sha256", "bytes", "selected", "strongest_baseline",
                                              "conformal_by_dose", "withholding", "reload_check")}, indent=1))
    return 0


# --------------------------------------------------------------------------- a synthetic model for tests

SYNTHETIC_RINGS = ("c1ccccc1", "c1ccncc1", "c1ccoc1", "c1ccsc1", "C1CCCCC1", "C1CCNCC1", "c1ccc2ccccc2c1",
                   "c1ccc2[nH]ccc2c1", "C1CCOCC1", "c1cnccn1")
SYNTHETIC_TAILS = ("C", "CC", "CO", "CN", "C(=O)O", "C(=O)N", "CCl", "CF", "CCO", "CCN")


def synthetic_world(seed=7, genes=240, lines=14):
    """Made-up drugs, cell lines, expression and outcomes with a planted pathway effect. Not data."""
    rng = np.random.default_rng(seed)
    drugs = {}
    for r, ring in enumerate(SYNTHETIC_RINGS):
        for t in (0, 3, 6):
            tail = SYNTHETIC_TAILS[(r + t) % len(SYNTHETIC_TAILS)]
            rec = structure_record(f"{tail}{ring}" if ring[0] in "cC" and not tail.endswith(")") else f"{ring}{tail}")
            if rec["eligible"]:
                drugs[f"SYN-DRUG-{r:02d}-{t}"] = rec
    panel = [f"SYNGENE{i:03d}" for i in range(genes)]
    pathways = [f"SYNTHETIC_PATHWAY_{i + 1}" for i in range(6)]
    members = {n: list(range(i * 30, i * 30 + 40)) for i, n in enumerate(pathways)}
    ref = rng.normal(5.0, 1.5, size=(60, genes))
    mean, sd = ref.mean(0), ref.std(0)
    z_ref = (ref - mean) / sd
    _, sing, vt = np.linalg.svd(z_ref, full_matrices=False)
    comps, pc_sd = vt[:8], sing[:8] / np.sqrt(len(ref) - 1)
    act_ref = np.stack([z_ref[:, members[n]].mean(1) for n in pathways], 1)
    names = [f"SYN-LINE-{i:02d}" for i in range(lines)]
    x = rng.normal(5.0, 1.5, size=(lines, genes))
    z = (x - mean) / sd
    act = (np.stack([z[:, members[n]].mean(1) for n in pathways], 1) - act_ref.mean(0)) / act_ref.std(0)
    arrays = {"gene_mean": mean, "gene_sd": sd, "components": comps, "pc_sd": pc_sd, "pcs": (z @ comps.T) / pc_sd,
              "activity": act, "activity_mean": act_ref.mean(0), "activity_sd": act_ref.std(0),
              "activity_pcs": act[:, :4], "activity_shuffled": act[None, :, ::-1].copy(),
              "fingerprints": fingerprints([d["parent_smiles"] for d in drugs.values()])}
    meta = {"lines": names, "panel_genes": panel, "pathways": pathways, "pathway_members": members,
            "drugs": list(drugs)}
    scaffold_fold = assign(sorted({d["scaffold_group"] for d in drugs.values()}), "scaffold", 0.0)
    splits = {"sha256": None,
              "drugs": {n: {"scaffold_group": d["scaffold_group"], "split": scaffold_fold[d["scaffold_group"]]}
                        for n, d in drugs.items()},
              "cell_lines": {n: {"name": n, "depmap_model": None, "donor_group": f"SYN-DONOR-{i:02d}",
                                 "split": f"dev{i % DEV_FOLDS}"} for i, n in enumerate(names)}}
    strength = {n: rng.normal(-6.0, 4.0) for n in drugs}
    rows = []
    for n in drugs:
        for dose in DOSES:
            for c, line in enumerate(names):
                effect = strength[n] * (0.4 + 0.3 * math.log10(dose / 0.05)) * (1.0 + 0.5 * act[c, 0])
                delta = effect + rng.normal(0, 1.0)
                rows.append({"sample": f"SYN-{n}-{dose}", "plate": f"plate{1 + c % 3}", "drug": n, "dose_uM": dose,
                             "cell_line": line, "n": 500, "cycling": 200, "vehicle_n": 1000, "vehicle_cycling": 400,
                             "delta_pp": float(delta), "block": "development",
                             "scaffold_fold": splits["drugs"][n]["split"], "donor_fold": splits["cell_lines"][line]["split"]})
    return rows, arrays, meta, splits, x


def synthetic_checkpoint(path, seed=7):
    """A small checkpoint fitted to made-up data, flagged synthetic, for tests and the interface check."""
    rows, arrays, meta, splits, x = synthetic_world(seed)
    X = Matrix(rows, arrays, meta, splits)
    K = kernels(X)
    settings = {"no_change": None, "dose_mean": None, "structure_dose": {"lambda": 1.0},
                "plus_pathway": {"lambda": 1.0, "cell_weight": 1.0}}
    P = oof(X, lambda tt, tc, st, sc: fit_predict_kron(X, K, "plus_pathway", 1.0, 1.0, tt, tc, st, sc)[0])
    counts = {"note": "synthetic: no profiles", "unique_profiles_used": 0}
    info, digest = build_checkpoint(path, X, K, arrays, meta, splits, "plus_pathway", "structure_dose", settings,
                                    row_abs_error(X, P), counts, synthetic=True)
    expression = {g: float(v) for g, v in zip(meta["panel_genes"], x[0])}
    return info, digest, expression


def command_synthetic(args):
    out = Path(args.out)
    info, digest, expression = synthetic_checkpoint(out / CHECKPOINT_FILE)
    table = "gene\tlog2_tpm_plus_1\n" + "".join(f"{g}\t{v:.4f}\n" for g, v in expression.items())
    (out / "synthetic-untreated-expression.tsv").write_text(table, encoding="utf-8")
    print(f"synthetic checkpoint {digest[:16]} in {out} (made-up data; not a result)")
    return 0


# --------------------------------------------------------------------------- the reserved test

def score_block(P, name, rows, arrays, meta, splits, draws=BOOT_DRAWS):
    import cycle_models as cm
    X = Matrix(rows, arrays, meta, splits)
    pred = {m: P.predict(m, X.fp, X.dose, X.pcs, X.act) for m in P.models}
    err = {m: row_abs_error(X, v) for m, v in pred.items()}
    boot = cm.TwoWayBootstrap(X.rt, X.row_scaffold(), X.row_donor(), draws=draws, seed=20261206)
    sel, base = P.meta["selected"], P.meta["strongest_baseline"]
    out = {"rows": len(rows), "conditions": len({(r["drug"], r["dose_uM"], r["cell_line"]) for r in rows}),
           "drugs": len(set(X.drug.tolist())), "scaffold_groups": len(set(X.scaffold.tolist())),
           "cell_lines": len(X.lines), "donor_groups": len(set(X.donor.tolist())),
           "plates": len(set(X.plate.tolist())), "wells": len({r["sample"] for r in rows}),
           "treated_profiles": int(X.row_n.sum()),
           "macro_mae_pp": {m: _ci(boot.summary(e)) for m, e in err.items()},
           "row_mae_pp": {m: _r(e.mean()) for m, e in err.items()},
           "selected_minus_strongest_baseline_pp": _ci(boot.summary(err[sel] - err[base])),
           "selected_minus_no_change_pp": _ci(boot.summary(err[sel] - err["no_change"])),
           "strongest_baseline_minus_no_change_pp": _ci(boot.summary(err[base] - err["no_change"])),
           "by_dose_macro_mae_pp": {str(d): {m: _r(macro(X, e, X.dose[X.rt] == d)) for m, e in err.items()}
                                    for d in np.unique(X.dose)}}
    return X, pred, err, out


def command_test(args):
    """The one reserved test. Reloads the frozen checkpoint, checks its digest, then opens the sealed rows."""
    import cell_state as cs
    work = Path(args.work)
    record = read_json(work / "checkpoint.json")
    result_path = work / "result.json"
    if result_path.exists() and not args.rescore_frozen:
        raise SystemExit("result.json exists: the reserved test has been scored once")
    path = work / "checkpoint" / record["file"]
    if tr.sha256_file(path) != record["sha256"]:
        raise SystemExit("the checkpoint on disk is not the frozen one")
    P = Predictor(path)
    splits = read_json(SPLITS_PATH)
    arrays, meta = load_features(work)
    sealed_path = work / ROWS_SEALED.name
    if work == LOCAL:
        # the reserved outcomes are assembled here, after the digest check, and nowhere earlier
        by_block, _ = block_rows(all_rows()[0], splits)
        sealed = [r for b, v in sorted(by_block.items()) if b != "development" for r in v]
        with gzip.open(sealed_path, "wt", encoding="utf-8") as handle:
            json.dump(sealed, handle)
    else:                                                   # a code check on a prepared file, never a result
        with gzip.open(sealed_path, "rt", encoding="utf-8") as handle:
            sealed = json.load(handle)
    inspected = set(cs.select_wells(tr.sample_table()))
    blocks = {}
    for block in ("reserved_test", "seen_line_unseen_scaffold", "unseen_line_seen_scaffold"):
        rows = [r for r in sealed if r["block"] == block]
        X, pred, err, out = score_block(P, block, rows, arrays, meta, splits)
        if block == "reserved_test":
            sel, base = P.meta["selected"], P.meta["strongest_baseline"]
            e = err[sel]
            dose = X.dose[X.rt]
            conf = P.meta["conformal_by_dose"]
            h80 = np.array([conf[str(d)]["half_width_80_pp"] for d in dose])
            h95 = np.array([conf[str(d)]["half_width_95_pp"] for d in dose])
            out["interval_coverage"] = {"nominal_80": _r(float((e <= h80).mean())),
                                        "nominal_95": _r(float((e <= h95).mean())),
                                        "half_width_80_pp_by_dose": {d: _r(v["half_width_80_pp"]) for d, v in conf.items()},
                                        "half_width_95_pp_by_dose": {d: _r(v["half_width_95_pp"]) for d, v in conf.items()}}
            w = P.meta["withholding"]
            drug_sim = P.nearest_drug_similarity(X.fp)[X.rt]
            cell_dist = P.cell_distance(X.pcs)[X.rc]
            held = (drug_sim < w["min_nearest_training_drug_tanimoto"]) | (cell_dist > w["max_cell_distance"])
            out["withholding"] = {
                "rule": "nearest training drug below the frozen similarity threshold, or cell profile beyond the "
                        "frozen distance threshold (dose and exposure are supported for every reserved row)",
                "withheld_rows": int(held.sum()), "withheld_share": _r(float(held.mean())),
                "withheld_for_drug": int((drug_sim < w["min_nearest_training_drug_tanimoto"]).sum()),
                "withheld_for_cell": int((cell_dist > w["max_cell_distance"]).sum()),
                "macro_mae_answered_pp": {m: _r(macro(X, err[m], ~held)) for m in err} if (~held).any() else None,
                "macro_mae_withheld_pp": {m: _r(macro(X, err[m], held)) for m in err} if held.any() else None}
            gain = err[base] - err[sel]
            out["robustness"] = None if sel == base else {
                "gain_pp": _r(macro(X, gain)), "without_top_drug": leave_one_out_gain(X, gain, "drug"),
                "without_top_plate": leave_one_out_gain(X, gain, "plate")}
            before = np.array([r["sample"] in inspected for r in rows])
            out["by_inspection"] = {
                "wells_scored_before_the_freeze": {"rows": int(before.sum()),
                                                   "macro_mae_pp": {m: _r(macro(X, err[m], before)) for m in err}},
                "wells_first_scored_after_the_freeze": {"rows": int((~before).sum()),
                                                        "macro_mae_pp": {m: _r(macro(X, err[m], ~before)) for m in err}}}
            dev_path = work / "development.json"
            if dev_path.exists():
                scan = read_json(dev_path).get("single_pathway_scan") or {}
                out["patterns_brought_forward"] = scan.get("brought_forward", [])
        blocks[block] = out
    result = {"format": "qhl-cycle-response-result/1", "experiment_id": EXPERIMENT, "scored_utc": utc_now(),
              "checkpoint_sha256": record["sha256"], "selected": P.meta["selected"],
              "strongest_baseline": P.meta["strongest_baseline"],
              "evidence": "A within-study test: reserved scaffolds and donors of Tahoe-100M, same laboratory and "
                          "assay as training. Rows in wells analysed before the freeze are development evidence "
                          "and are reported separately. No independent study was opened.",
              "metric": "treatment-macro MAE, percentage points; 95% intervals from a two-way cluster bootstrap "
                        "over scaffold groups and donor groups",
              "blocks": blocks}
    write_json(result_path, result)
    record["reserved_test_opened"] = True
    write_json(work / "checkpoint.json", record)
    if work == LOCAL:
        write_json(RESULT_PATH, result)
        write_json(CHECKPOINT_RECORD, record)
    rt = blocks["reserved_test"]
    print(json.dumps({k: rt[k] for k in ("rows", "conditions", "drugs", "cell_lines", "macro_mae_pp",
                                          "selected_minus_strongest_baseline_pp", "interval_coverage",
                                          "withholding")}, indent=1))
    return 0


# --------------------------------------------------------------------------- one prediction

PROFILE_SIZE_FACTOR = 1.5          # input check of predict_one, added after the reserved test; see docs


def read_expression(path, units="log2tpm1"):
    """A two-column table (gene symbol, value): TSV or CSV, optional header. Returns {symbol: log2(TPM+1)}."""
    return parse_expression(Path(path).read_text(encoding="utf-8-sig"), units)


def parse_expression(text, units="log2tpm1"):
    out = {}
    for k, line in enumerate(text.splitlines()):
        parts = [p.strip().strip('"') for p in (line.split("\t") if "\t" in line else line.split(","))]
        if len(parts) < 2 or not parts[0]:
            continue
        try:
            v = float(parts[1])
        except ValueError:
            if k == 0:
                continue                      # header
            raise ValueError(f"line {k + 1}: '{parts[1]}' is not a number")
        if not np.isfinite(v) or v < 0:
            raise ValueError(f"line {k + 1}: expression must be a finite, non-negative number")
        out[parts[0].split(" (")[0].upper()] = float(np.log2(v + 1.0)) if units == "tpm" else v
    return out


def predict_one(smiles, dose_uM, exposure_h, expression, checkpoint=None, nearest=5):
    """The prediction shown in Compare. ``expression`` is {gene symbol: log2(TPM+1)} of untreated cells.

    Returns the predicted change, its interval, the closest measured experiments and pathway contributions,
    or the reasons it is withheld. Nothing is fitted here."""
    import cycle_models as cm
    P = checkpoint if isinstance(checkpoint, Predictor) else Predictor(
        checkpoint or CHECKPOINT_DIR / CHECKPOINT_FILE)
    meta = P.meta
    reasons = []
    rec = structure_record(smiles)
    if not rec["eligible"]:
        reasons.append(f"structure: {rec['reason']}")
    if exposure_h is None or abs(float(exposure_h) - meta["supported"]["exposure_h"]) > 1e-9:
        reasons.append(f"exposure: the model was trained at {meta['supported']['exposure_h']} h only")
    lo, hi = meta["supported"]["dose_uM"]
    if dose_uM is None or not (lo <= float(dose_uM) <= hi):
        reasons.append(f"dose: outside the trained range {lo} to {hi} µM")
    pcs, act, coverage = P.cell_features({k.upper(): v for k, v in expression.items()})
    if coverage < meta["supported"]["min_gene_coverage"]:
        reasons.append(f"expression: {coverage:.0%} of the model's {len(meta['panel_genes'])} genes are present; "
                       f"{meta['supported']['min_gene_coverage']:.0%} are needed")
    out = {"experiment_id": EXPERIMENT, "synthetic": bool(meta.get("synthetic")), "selected_model": meta["selected"],
           "strongest_baseline": meta["strongest_baseline"], "gene_coverage": round(coverage, 4),
           "endpoint": "change in RNA-defined cycling fraction (S or G2/M), percentage points, against "
                       "same-plate vehicle, 24 h", "research_use_only": True}
    w = meta["withholding"]
    if rec["eligible"]:
        fp = fingerprints([rec["parent_smiles"]])
        sim_all = cm.tanimoto(fp, P.z["train_drug_fp"])[0]
        out["scaffold"] = rec["scaffold"]
        out["nearest_training_drug_similarity"] = round(float(sim_all.max()), 4)
        if sim_all.max() < w["min_nearest_training_drug_tanimoto"]:
            reasons.append(f"drug: nearest training drug has Tanimoto {sim_all.max():.2f}, below the frozen "
                           f"threshold {w['min_nearest_training_drug_tanimoto']:.2f}")
    if coverage >= meta["supported"]["min_gene_coverage"]:
        dist = float(P.cell_distance(pcs)[0])
        out["cell_distance_to_training"] = round(dist, 4)
        if dist > w["max_cell_distance"]:
            reasons.append(f"cells: the profile is farther from every training line ({dist:.2f}) than the frozen "
                           f"threshold {w['max_cell_distance']:.2f}")
        # An input check, not part of the frozen rule: the distance above compares directions only, so a file
        # that is not a cell's log2(TPM+1) profile (raw TPM, counts, a constant column) could pass it.
        size, limit = float(np.linalg.norm(pcs)), PROFILE_SIZE_FACTOR * float(np.linalg.norm(P.z["train_pcs"], axis=1).max())
        out["profile_size"] = round(size, 2)
        if size > limit:
            reasons.append(f"cells: the profile deviates from the reference by {size:.1f}, beyond {limit:.1f} "
                           f"({PROFILE_SIZE_FACTOR:g} times the most unusual training line); check that the file holds "
                           f"log2(TPM+1) of one sample and that the units box matches")
    out["withheld"] = bool(reasons)
    out["withheld_reasons"] = reasons
    blocking = [r for r in reasons if r.split(":")[0] in ("structure", "exposure", "dose", "expression")]
    if blocking:
        return out
    dose = np.array([float(dose_uM)])
    value, unavailable = {}, {}
    for m in P.models:
        try:
            value[m] = float(P.predict(m, fp, dose, pcs, act)[0, 0])
        except ImportError:                                  # a comparison model that needs scikit-learn
            if m == meta["selected"]:
                raise
            unavailable[m] = "needs scikit-learn, which is not installed here"
    level = min(meta["conformal_by_dose"], key=lambda d: abs(math.log10(float(d)) - math.log10(dose[0])))
    conf = meta["conformal_by_dose"][level]
    sel = meta["selected"]
    out["prediction"] = {
        "shown": not reasons,
        "change_pp": round(value[sel], 2),
        "interval_80_pp": [round(value[sel] - conf["half_width_80_pp"], 2), round(value[sel] + conf["half_width_80_pp"], 2)],
        "interval_95_pp": [round(value[sel] - conf["half_width_95_pp"], 2), round(value[sel] + conf["half_width_95_pp"], 2)],
        "interval_source": f"split conformal from development folds at {level} µM (n = {conf['n']})",
        "by_model_pp": {m: round(v, 2) for m, v in value.items()}, "models_not_computed": unavailable}
    # closest measured experiments: nearest training drugs at the nearest dose, in the nearest training lines
    t_drug = np.array([t[0] for t in meta["train_treatments"]])
    t_dose = np.array([t[1] for t in meta["train_treatments"]])
    sim_t = cm.tanimoto(fp, P.z["train_fp"])[0]
    line_sim = cm.cosine_kernel(pcs, P.z["train_pcs"])[0]
    lines = np.argsort(-line_sim)[:3]
    near = []
    near_dose = t_dose[np.argmin(np.abs(np.log10(t_dose) - math.log10(dose[0])))]
    for t in np.argsort(-sim_t):
        if t_dose[t] != near_dose or t_drug[t] in {n["drug"] for n in near}:
            continue
        cells = [{"cell_line": meta["train_lines"][c], "name": meta["train_line_names"][c],
                  "similarity": round(float(line_sim[c]), 3),
                  "measured_change_pp": round(float(P.z["train_y"][t, c]), 2)}
                 for c in lines if P.z["train_mask"][t, c]]
        m = P.z["train_mask"][t]
        near.append({"drug": str(t_drug[t]), "dose_uM": float(t_dose[t]), "structure_similarity": round(float(sim_t[t]), 3),
                     "mean_measured_change_pp_across_training_lines": round(float(P.z["train_y"][t][m].mean()), 2),
                     "in_most_similar_training_lines": cells})
        if len(near) == nearest:
            break
    out["closest_measured_experiments"] = near
    # pathway contributions: the change in the prediction when one pathway's activity is set to the reference mean
    spec = meta["models"][sel]
    uses = spec["family"] in ("plus_pathway", "plus_dose_by_pathway") or "pathway" in (spec["setting"] or {})
    contrib = []
    if uses:
        for p, name in enumerate(meta["pathways"]):
            if "pathway" in (spec["setting"] or {}) and name != spec["setting"]["pathway"]:
                continue
            a2 = act.copy()
            a2[0, p] = 0.0
            delta = value[sel] - float(P.predict(sel, fp, dose, pcs, a2)[0, 0])
            contrib.append({"pathway": name, "activity_z": round(float(act[0, p]), 2), "contribution_pp": round(delta, 3)})
        contrib.sort(key=lambda c: -abs(c["contribution_pp"]))
    out["pathways"] = {
        "used_by_selected_model": bool(uses),
        "contributions": contrib[:8],
        "activity_highest": [{"pathway": meta["pathways"][p], "activity_z": round(float(act[0, p]), 2)}
                             for p in np.argsort(-np.abs(act[0]))[:5]],
        "how_to_read": "Contribution: the change in the prediction when that pathway's pre-treatment activity is "
                       "set to the reference average. It describes the model, not a mechanism: treat any "
                       "biological reading as a hypothesis to test." if uses else
                       "The selected model does not use pathway activity, so no pathway contributed to this "
                       "prediction. Activities are shown for context only."}
    return out


def command_predict(args):
    expr = read_expression(args.expression, args.units)
    out = predict_one(args.smiles, args.dose_um, args.exposure_h, expr,
                      checkpoint=Path(args.checkpoint) if args.checkpoint else None)
    print(json.dumps(out, indent=1, ensure_ascii=False))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("build", help="rows by block, features and the count audit")
    p.add_argument("--work", default=str(LOCAL))
    p.add_argument("--inherited-only", action="store_true",
                   help="a dry run on the wells scored earlier (for checking the code)")
    p.set_defaults(func=command_build)
    p = sub.add_parser("develop", help="development comparisons (development rows only)")
    p.add_argument("--work", default=str(LOCAL))
    p.add_argument("--stage", nargs="+", choices=sorted(STAGES), default=["families", "gbm"])
    p.set_defaults(func=command_develop)
    p = sub.add_parser("freeze-model", help="fit on the development block and write the checkpoint")
    p.add_argument("--work", default=str(LOCAL))
    p.add_argument("--force", action="store_true")
    p.set_defaults(func=command_freeze_model)
    p = sub.add_parser("test", help="the one reserved test, from the frozen checkpoint")
    p.add_argument("--work", default=str(LOCAL))
    p.add_argument("--rescore-frozen", action="store_true", help=argparse.SUPPRESS)
    p.set_defaults(func=command_test)
    p = sub.add_parser("predict", help="one prediction from a structure and an untreated expression file")
    p.add_argument("--smiles", required=True)
    p.add_argument("--dose-um", type=float, required=True)
    p.add_argument("--exposure-h", type=float, required=True)
    p.add_argument("--expression", required=True, help="two columns: gene symbol, value")
    p.add_argument("--units", choices=("log2tpm1", "tpm"), default="log2tpm1")
    p.add_argument("--checkpoint")
    p.set_defaults(func=command_predict)
    p = sub.add_parser("synthetic-checkpoint", help="a checkpoint fitted to made-up data, for tests")
    p.add_argument("--out", required=True)
    p.set_defaults(func=command_synthetic)
    p = sub.add_parser("stream", help="score the wells not yet scored (resumable)")
    p.add_argument("--workers", type=int, default=6)
    p.set_defaults(func=command_stream)
    p = sub.add_parser("freeze", help="splits and qualifying counts from metadata only")
    p.add_argument("--check", action="store_true", help="verify the frozen splits reproduce")
    p.set_defaults(func=command_freeze)
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
