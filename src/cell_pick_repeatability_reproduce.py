#!/usr/bin/env python3
"""Reproduce the cell-pick-3 challenger's three picks in a fresh process that
imports no training code and reads no measured outcome.

Its only project import is ``cell_pick_predict`` (pure numpy + stdlib). It reads
the frozen bundle, the held-out profiles saved beside it, the committed
per-compound reliability table (lambda-table-dose{N}.json), the frozen panels,
and the saved challenger picks (challenger-picks-dose{N}.json). It re-derives
each compound's expression and drug-and-dose predictions from the bundle, forms
the challenger prediction dose + lambda[compound]*(expr - dose), picks the three
strongest per panel, and reports how many panels disagree with the saved picks.
Run with ``python -I`` to prove it stands alone. No outcome table is read."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cell_pick_predict as cpp  # noqa: E402  (pure numpy/stdlib; no training code)


def reproduce(bundle_dir, run_dir, lambda_table, picks_file, dose_code):
    bundle_dir, run_dir = Path(bundle_dir), Path(run_dir)
    bundle = cpp.load_bundle(bundle_dir)
    gene_ids = bundle["gene_ids"]

    with np.load(bundle_dir / "profiles.npz", allow_pickle=True) as prof:
        prof_cells = prof["cells"].astype(np.int64)
        matrix = np.asarray(prof["matrix"], dtype=np.float64)
    row_of_cell = {int(c): i for i, c in enumerate(prof_cells)}

    compounds = json.loads((bundle_dir / "compounds.json").read_text(encoding="utf-8"))
    broad_of_pos = {int(r["position"]): r["broad_id"] for r in compounds}

    lam = json.loads(Path(lambda_table).read_text(encoding="utf-8"))["lambda_by_broad_id"]
    saved = json.loads(Path(picks_file).read_text(encoding="utf-8"))
    panels = json.loads((run_dir / "panels.json").read_text(encoding="utf-8"))

    enc_cache = {}

    def encode(cell):
        if cell not in enc_cache:
            e = bundle["encoder"].encode(gene_ids, matrix[row_of_cell[cell]].tolist())
            enc_cache[cell] = (e["values"], e["present"])
        return enc_cache[cell]

    def challenger_pred(cell, pos):
        model = bundle["compounds"].get(broad_of_pos.get(pos))
        if model is None:
            return np.inf
        values, present = encode(cell)
        expr, dose, supported = cpp._predict_one(model, values, present, dose_code)
        if not supported:
            return np.inf
        lam_c = float(lam.get(broad_of_pos[pos], 0.0))
        return dose + lam_c * (expr - dose)

    n_panels = mismatch = 0
    for scell, plist in panels.items():
        cell = int(scell)
        if str(cell) not in saved:
            continue
        for panel, saved_pick in zip(plist, saved[str(cell)]):
            n_panels += 1
            pv = np.array([challenger_pred(cell, int(c)) for c in panel], dtype=np.float64)
            got = {panel[i] for i in cpp.pick_indices(pv)}
            if got != set(int(x) for x in saved_pick):
                mismatch += 1

    return {
        "what": "fresh-process reproduction of the cell-pick-3 challenger's 3 picks",
        "bundle_format": bundle["manifest"]["bundle_format"],
        "bundle_arrays_sha256": bundle["manifest"]["arrays_sha256"],
        "dose_code": int(dose_code),
        "n_panels": n_panels,
        "n_panels_challenger_shortlist_mismatch": mismatch,
        "reproduced": bool(mismatch == 0 and n_panels > 0),
        "imports": sorted(set(m for m in sys.modules
                              if m in ("cell_pick", "equation_benchmark", "response_model",
                                       "donor_signal_diagnostic", "interaction_network", "torch",
                                       "duckdb", "rdkit"))),
        "research_use_only": "cell-line drug-response model; not a treatment recommendation",
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description="fresh-process reproduction of the cell-pick-3 challenger picks")
    ap.add_argument("--bundle", required=True)
    ap.add_argument("--run-dir", required=True, help="the dose run directory with panels.json")
    ap.add_argument("--lambda-table", required=True)
    ap.add_argument("--picks", required=True, help="challenger-picks-dose{N}.json")
    ap.add_argument("--dose-code", type=int, required=True)
    args = ap.parse_args(argv)
    print(json.dumps(reproduce(args.bundle, args.run_dir, args.lambda_table, args.picks, args.dose_code), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
