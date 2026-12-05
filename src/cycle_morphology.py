"""Morphology pretraining for cycle-response-1: learn structure -> cell appearance from JUMP Cell Painting.

    python src/cycle_morphology.py build

JUMP cpg0016 (CC0) imaged U2OS cells treated with about 116 thousand compounds. This module uses its
batch-corrected, well-level CellProfiler profiles of the compound plates (one 2.8 GB file; no images and no
single-cell tables), averages wells per compound, and fits a ridge map from the same Morgan fingerprint the
response model uses to the leading components of the morphology profile. The map's prediction for a Tahoe
drug is its "morphology embedding": structure seen through what similar structures did to cell appearance.

Kept apart from the RNA side:
- JUMP compounds whose scaffold group occurs among Tahoe drugs (development or reserved) are left out of the
  fit, so the embedding of every Tahoe drug is a prediction for a scaffold the map never saw;
- nothing from Tahoe-100M (no outcome, no expression) enters this module;
- imaging counts are reported as wells and compounds. The file has no per-well cell count, so imaged cells
  are not counted here and are never added to RNA profile counts.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import cycle_response as cr  # noqa: E402

JUMP = ROOT / ".data-cache" / "jump-cpg0016"
PROFILES = JUMP / "profiles" / "compound_v1.0a_featselect_harmony.parquet"
PROFILES_URL = ("https://cellpainting-gallery.s3.amazonaws.com/cpg0016-jump/source_all/workspace/"
                "profiles_assembled/COMPOUND/v1.0a/profiles_var_mad_int_featselect_harmony.parquet")
COMPOUNDS = JUMP / "metadata" / "compound.csv.gz"
COMPOUNDS_URL = "https://raw.githubusercontent.com/jump-cellpainting/datasets/main/metadata/compound.csv.gz"
OUT = cr.LOCAL / "morphology-embedding.npz"
RECORD = cr.EXP_DIR / "morphology.json"
COMPONENTS = 64
ALPHAS = (10.0, 100.0, 1000.0, 10000.0, 100000.0)


def compound_means(log=print):
    """Mean profile per compound over its wells, reading the file one row group at a time."""
    import pyarrow.parquet as pq
    f = pq.ParquetFile(PROFILES)
    names = f.schema_arrow.names
    meta = [n for n in names if n.startswith("Metadata_")]
    feats = [n for n in names if not n.startswith("Metadata_")]
    index, sums, counts = {}, [], []
    wells, plates, sources = 0, set(), set()
    for g in range(f.num_row_groups):
        t = f.read_row_group(g)
        ids = t.column("Metadata_JCP2022").to_pylist()
        x = np.column_stack([t.column(n).to_numpy(zero_copy_only=False) for n in feats]).astype(np.float64)
        ok = np.isfinite(x).all(1)
        plates.update(t.column("Metadata_Plate").to_pylist())
        sources.update(t.column("Metadata_Source").to_pylist())
        for i, name in enumerate(ids):
            if not ok[i] or name is None:
                continue
            k = index.get(name)
            if k is None:
                k = index[name] = len(sums)
                sums.append(np.zeros(len(feats)))
                counts.append(0)
            sums[k] += x[i]
            counts[k] += 1
            wells += 1
        if (g + 1) % 20 == 0:
            log(f"  row group {g + 1}/{f.num_row_groups}, wells {wells:,}, compounds {len(index):,}")
    names_out = list(index)
    mean = np.stack(sums) / np.array(counts)[:, None]
    return names_out, mean, np.array(counts), {"wells": wells, "plates": len(plates), "sources": len(sources),
                                               "features": len(feats), "rows_in_file": f.metadata.num_rows,
                                               "metadata_columns": meta}


def compound_structures(wanted):
    out = {}
    with gzip.open(COMPOUNDS, "rt", encoding="utf-8", newline="") as handle:
        for r in csv.DictReader(handle):
            if r["Metadata_JCP2022"] in wanted and r["Metadata_SMILES"]:
                out[r["Metadata_JCP2022"]] = r["Metadata_SMILES"]
    return out


def ridge(x, y, alpha):
    a = x.T @ x
    a[np.diag_indices_from(a)] += alpha
    return np.linalg.solve(a, x.T @ y)


def command_build(args):
    import tahoe_release as tr
    t0 = time.time()
    splits = cr.read_json(cr.SPLITS_PATH)
    tahoe_groups = {d["scaffold_group"] for d in splits["drugs"].values() if d["scaffold_group"]}
    names, mean, wells_per, info = compound_means()
    smiles = compound_structures(set(names))
    keep, groups, parents = [], [], []
    for i, n in enumerate(names):
        rec = cr.structure_record(smiles.get(n))
        if rec["eligible"]:
            keep.append(i)
            groups.append(rec["scaffold_group"])
            parents.append(rec["parent_smiles"])
    keep = np.array(keep)
    groups = np.array(groups)
    in_tahoe = np.array([g in tahoe_groups for g in groups])
    print(f"compounds with a profile {len(names):,}; with an eligible structure {len(keep):,}; "
          f"left out for sharing a scaffold group with a Tahoe drug {int(in_tahoe.sum()):,}", flush=True)
    fit = ~in_tahoe
    fp = cr.fingerprints([parents[i] for i in np.flatnonzero(fit)]).astype(np.float32)
    y = mean[keep][fit]
    mu, sd = y.mean(0), y.std(0)
    sd[sd == 0] = 1.0
    z = (y - mu) / sd
    _, sing, vt = np.linalg.svd(z, full_matrices=False)
    comps = vt[:COMPONENTS]
    scores = z @ comps.T
    explained = float((sing[:COMPONENTS] ** 2).sum() / (sing ** 2).sum())
    # choose the ridge strength on JUMP scaffold groups held out of the fit (no Tahoe information)
    order = np.array([int(cr.rank_key("jump-scaffold", g)[:8], 16) % 10 for g in groups[fit]])
    hold = order == 0
    x = np.hstack([fp, np.ones((len(fp), 1), dtype=np.float32)]).astype(np.float64)
    tried = []
    for alpha in ALPHAS:
        w = ridge(x[~hold], scores[~hold], alpha)
        pred = x[hold] @ w
        ss_res = ((scores[hold] - pred) ** 2).sum(0)
        ss_tot = ((scores[hold] - scores[~hold].mean(0)) ** 2).sum(0)
        tried.append({"alpha": alpha, "held_out_r2_all_components": float(1 - ss_res.sum() / ss_tot.sum()),
                      "held_out_r2_first_8": float(1 - ss_res[:8].sum() / ss_tot[:8].sum())})
        print(f"  ridge alpha {alpha}: held-out R2 {tried[-1]['held_out_r2_all_components']:.4f} "
              f"(first 8 components {tried[-1]['held_out_r2_first_8']:.4f})", flush=True)
    best = max(tried, key=lambda t: t["held_out_r2_all_components"])
    w = ridge(x, scores, best["alpha"])
    table = cr.drug_table()
    drugs = sorted(n for n, d in splits["drugs"].items() if d["split"] != "excluded")
    tfp = cr.fingerprints([table[n]["parent_smiles"] for n in drugs]).astype(np.float64)
    emb = np.hstack([tfp, np.ones((len(drugs), 1))]) @ w
    emb = emb / scores.std(0)
    cr.LOCAL.mkdir(parents=True, exist_ok=True)
    np.savez(OUT, embedding=emb, drugs=np.array(drugs))
    record = {
        "format": "qhl-cycle-response-morphology/1", "experiment_id": cr.EXPERIMENT, "made_utc": cr.utc_now(),
        "modality": "imaging (Cell Painting, U2OS); counted separately from RNA profiles",
        "source": {"dataset": "JUMP Cell Painting cpg0016, compound plates", "license": "CC0 1.0",
                   "profiles_url": PROFILES_URL, "profiles_bytes": PROFILES.stat().st_size,
                   "profiles_sha256": tr.sha256_file(PROFILES),
                   "compound_table_url": COMPOUNDS_URL, "compound_table_sha256": tr.sha256_file(COMPOUNDS),
                   "what": "well-level CellProfiler profiles, feature-selected and batch-corrected by the "
                           "consortium; no images and no single-cell tables were downloaded"},
        "counts": {"well_profiles_in_file": info["rows_in_file"], "well_profiles_used": info["wells"],
                   "plates": info["plates"], "sources": info["sources"], "features": info["features"],
                   "compounds_with_a_profile": len(names), "compounds_with_an_eligible_structure": int(len(keep)),
                   "compounds_left_out_scaffold_shared_with_a_tahoe_drug": int(in_tahoe.sum()),
                   "compounds_in_the_fit": int(fit.sum()),
                   "scaffold_groups_in_the_fit": int(len(set(groups[fit].tolist()))),
                   "median_wells_per_compound": float(np.median(wells_per)),
                   "imaged_cells": "not counted: this file carries no per-well cell count. The consortium "
                                   "states about 1.53 billion single-cell profiles for the whole compound screen; "
                                   "that figure was not recomputed and is not a QHL training count."},
        "model": {"input": "Morgan fingerprint, radius 2, 2048 bits (the response model's)",
                  "target": f"first {COMPONENTS} principal components of the standardised compound profile",
                  "variance_explained_by_components": explained, "ridge_settings_tried": tried,
                  "selected_alpha": best["alpha"],
                  "held_out": "one tenth of JUMP scaffold groups, by a fixed hash; no Tahoe information",
                  "tahoe_drugs_embedded": len(drugs)},
        "seconds": round(time.time() - t0, 1),
    }
    cr.write_json(RECORD, record)
    print(json.dumps(record["counts"], indent=1))
    print(json.dumps(record["model"], indent=1))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("build", help="fit structure -> morphology on JUMP and embed the Tahoe drugs")
    p.set_defaults(func=command_build)
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
