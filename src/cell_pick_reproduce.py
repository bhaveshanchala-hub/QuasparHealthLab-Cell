#!/usr/bin/env python3
"""Reproduce the cell-pick run's predictions and three picks from the frozen
bundle, in a process that imports no training code and reads no outcome.

Its only project import is ``cell_pick_predict`` (pure numpy + stdlib). It reads
the exported bundle, the held-out profiles saved beside it, and the run's SAVED
predictions and panels (never the measured responses), re-derives every
(cell, compound) prediction from the bundle by running each profile through the
portable encoder, and reports the largest numerical difference from the run and
the number of panels whose three picks disagree. Run it with ``python -I`` to
prove it stands alone.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cell_pick_predict as cpp  # noqa: E402  (pure numpy/stdlib; no training code)


def reproduce(bundle_dir, run_dir, dose_code):
    bundle_dir = Path(bundle_dir)
    run_dir = Path(run_dir)
    bundle = cpp.load_bundle(bundle_dir)
    gene_ids = bundle["gene_ids"]

    with np.load(bundle_dir / "profiles.npz", allow_pickle=True) as prof:
        prof_cells = prof["cells"].astype(np.int64)
        matrix = np.asarray(prof["matrix"], dtype=np.float64)
    row_of_cell = {int(c): i for i, c in enumerate(prof_cells)}

    compounds = json.loads((bundle_dir / "compounds.json").read_text(encoding="utf-8"))
    broad_of_pos = {int(r["position"]): r["broad_id"] for r in compounds}

    with np.load(run_dir / "verify_predictions.npz") as vp:
        vcells = vp["cells"].astype(np.int64)
        vcomps = vp["comps"].astype(np.int64)
        run_expr = vp["expr_pred"].astype(np.float64)
        run_dose = vp["dose_pred"].astype(np.float64)

    enc_cache = {}

    def encode(cell):
        if cell not in enc_cache:
            e = bundle["encoder"].encode(gene_ids, matrix[row_of_cell[cell]].tolist())
            enc_cache[cell] = (e["values"], e["present"])
        return enc_cache[cell]

    bundle_expr, bundle_dose = {}, {}
    max_expr_diff = max_dose_diff = 0.0
    n_compared = n_unsupported = 0
    for cell, pos, re_, rd_ in zip(vcells, vcomps, run_expr, run_dose):
        cell, pos = int(cell), int(pos)
        model = bundle["compounds"].get(broad_of_pos.get(pos))
        if model is None:
            continue
        values, present = encode(cell)
        expr, dose, supported = cpp._predict_one(model, values, present, dose_code)
        bundle_expr[(cell, pos)] = expr
        bundle_dose[(cell, pos)] = dose
        if not supported:
            n_unsupported += 1
            continue
        if np.isfinite(re_):
            max_expr_diff = max(max_expr_diff, abs(expr - float(re_)))
        if np.isfinite(rd_):
            max_dose_diff = max(max_dose_diff, abs(dose - float(rd_)))
        n_compared += 1

    run_expr_map = {(int(a), int(b)): float(x) for a, b, x in zip(vcells, vcomps, run_expr)}
    run_dose_map = {(int(a), int(b)): float(x) for a, b, x in zip(vcells, vcomps, run_dose)}
    panels = json.loads((run_dir / "panels.json").read_text(encoding="utf-8"))

    def picks(predmap, cell, panel):
        pv = np.array([predmap.get((cell, c), np.inf) for c in panel], dtype=np.float64)
        pv = np.where(np.isfinite(pv), pv, np.inf)
        order = np.argsort(np.round(pv, cpp.SELECT_DECIMALS), kind="mergesort")[:cpp.PICKS]
        return frozenset(panel[i] for i in order)

    def near_tie(predmap, cell, panel):
        pv = np.sort(np.array([predmap.get((cell, c), np.inf) for c in panel], dtype=np.float64))
        pv = pv[np.isfinite(pv)]
        return pv.size > cpp.PICKS and abs(pv[cpp.PICKS] - pv[cpp.PICKS - 1]) < 10.0 ** (-cpp.SELECT_DECIMALS)

    expr_mismatch = dose_mismatch = total_panels = near_tie_panels = 0
    for scell, plist in panels.items():
        cell = int(scell)
        for panel in plist:
            total_panels += 1
            if picks(bundle_expr, cell, panel) != picks(run_expr_map, cell, panel):
                expr_mismatch += 1
            if picks(bundle_dose, cell, panel) != picks(run_dose_map, cell, panel):
                dose_mismatch += 1
            if near_tie(bundle_expr, cell, panel):
                near_tie_panels += 1

    return {
        "what": "fresh-process reproduction of the run's predictions and 3 picks from the bundle",
        "bundle_format": bundle["manifest"]["bundle_format"],
        "bundle_arrays_sha256": bundle["manifest"]["arrays_sha256"],
        "dose_code": int(dose_code),
        "n_pairs_compared": n_compared,
        "n_pairs_unsupported_at_dose": n_unsupported,
        "max_abs_expression_prediction_diff": float(max_expr_diff),
        "max_abs_drug_and_dose_prediction_diff": float(max_dose_diff),
        "n_panels": total_panels,
        "n_panels_expression_shortlist_mismatch": expr_mismatch,
        "n_panels_drug_and_dose_shortlist_mismatch": dose_mismatch,
        "n_panels_3rd_vs_4th_near_tie_below_1e-9": near_tie_panels,
        "near_tie_note": ("panels where the 3rd and 4th strongest expression "
                          "predictions differ by less than 1e-9 (a tie far below "
                          "any measurable response); the deterministic pick grid "
                          "resolves these by panel position identically everywhere"),
        "reproduced": bool(max_expr_diff < 1e-6 and max_dose_diff < 1e-6
                           and expr_mismatch == 0 and dose_mismatch == 0),
        "imports": sorted(set(m for m in sys.modules
                              if m in ("cell_pick", "equation_benchmark", "response_model",
                                       "donor_signal_diagnostic", "interaction_network", "torch",
                                       "duckdb", "rdkit"))),
        "research_use_only": "cell-line drug-response model; not a treatment recommendation",
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description="fresh-process reproduction of cell-pick predictions")
    parser.add_argument("--bundle", required=True)
    parser.add_argument("--run-dir", required=True, help="the dose run directory with verify_predictions.npz")
    parser.add_argument("--dose-code", type=int, required=True)
    args = parser.parse_args(argv)
    print(json.dumps(reproduce(args.bundle, args.run_dir, args.dose_code), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
