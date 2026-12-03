#!/usr/bin/env python3
"""Post hoc checks of equation search 1. Not part of its plan.

Written after the search's result was read, to answer two questions the
result raised. Nothing here selects or refits an equation for use, and the
search itself is not rerun.

``leak-check``
    Refit outer fold 0 with that fold's outcomes replaced by random numbers.
    If no held-out outcome reaches a choice or a weight, the selection, the
    inner-fold errors and the selected formula's weights are unchanged.

``lineage-split``
    Score the search procedure, the refitted scaled E2 and E0 separately on
    blood (lymphoid and myeloid) and on solid-tumour cell models, each
    centred within its own subset, from the saved weights. It asks how much
    of the gain is the difference between blood and solid lines.

Both need the saved labels and the finalists' weights (local, not in Git) and
write aggregates only.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import equation_search as es  # noqa: E402

LEAK_PATH = es.EXP_DIR / "posthoc-leak-check.json"
SPLIT_PATH = es.EXP_DIR / "posthoc-lineage-split.json"
BLOOD = ("Lymphoid", "Myeloid")
MODELS = ("search_procedure", "E2_scaled_refit", "E0_dose_median", "E1_tissue", "E2_expression")
COMPARISONS = (("search_procedure", "E2_scaled_refit"), ("search_procedure", "E0_dose_median"),
               ("E2_scaled_refit", "E0_dose_median"))
STATUS = "post hoc, written after the result was read; descriptive; not part of the plan and not used by its verdict"


def cell_effect_mae(obs, pred, group, compound, keep, weight=None):
    """Compound-macro cell-effect MAE over the groups in ``keep``; ``weight`` is a row multiplicity for resampling."""
    import numpy as np

    weight = np.ones(obs.size) if weight is None else weight
    n_groups = keep.size
    n = np.bincount(group, weights=weight, minlength=n_groups)
    safe = np.maximum(n, 1e-12)
    centred_obs = obs - (np.bincount(group, weights=weight * obs, minlength=n_groups) / safe)[group]
    centred_pred = pred - (np.bincount(group, weights=weight * pred, minlength=n_groups) / safe)[group]
    per_group = np.bincount(group, weights=weight * np.abs(centred_obs - centred_pred), minlength=n_groups) / safe
    use = keep & (n > 0)
    if not use.any():
        return float("nan")
    group_compound = np.zeros(n_groups, dtype=np.int64)
    group_compound[group] = compound
    total = np.bincount(group_compound[use], weights=per_group[use])
    count = np.bincount(group_compound[use])
    return float(np.mean(total[count > 0] / count[count > 0]))


def eligible_groups(group, cell, n_groups, minimum=es.MIN_GROUP):
    """Groups with at least ``minimum`` different cell models among the rows given."""
    import numpy as np

    pairs = np.unique(np.column_stack([group, cell]), axis=0)
    return np.bincount(pairs[:, 0], minlength=n_groups) >= minimum


def saved_weights(formula):
    import hashlib

    path = es.WEIGHTS_DIR / (hashlib.sha256(formula.encode()).hexdigest()[:16] + ".json")
    if not path.exists():
        raise SystemExit(f"{path.relative_to(ROOT)} is not on this machine")
    return json.loads(path.read_text(encoding="utf-8"))["weights_by_outer_fold"]


def largest_difference(a, b):
    """Largest absolute difference between two nested structures of numbers; inf when their shapes differ."""
    import numpy as np

    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return float("inf")
        return max((largest_difference(a[k], b[k]) for k in a), default=0.0)
    if isinstance(a, str) or isinstance(b, str):
        return 0.0 if a == b else float("inf")
    x, y = np.asarray(a), np.asarray(b)
    if x.dtype == object or y.dtype == object:
        if len(a) != len(b):
            return float("inf")
        return max((largest_difference(p, q) for p, q in zip(a, b)), default=0.0)
    if x.shape != y.shape:
        return float("inf")
    if x.size == 0:
        return 0.0
    if x.dtype.kind in "US" or y.dtype.kind in "US":
        return 0.0 if (x == y).all() else float("inf")
    return float(np.max(np.abs(x.astype(np.float64) - y.astype(np.float64))))


def command_leak_check(args):
    import numpy as np

    result = json.loads(es.RESULT_PATH.read_text(encoding="utf-8"))
    design = es.load_design()
    y = es.load_real_outcomes(design)
    fold = args.fold
    held = design.row_fold == fold
    scrambled = y.copy()
    scrambled[held] = np.random.default_rng(args.seed).normal(0.0, 1.0, int(held.sum()))
    formulas = es.build_registry()
    record = es.search_fold(es.Dataset(design, scrambled), fold, formulas, n_boot=10, detail=True)
    committed = next(f for f in result["folds"] if f["fold"] == fold)
    with gzip.open(es.ATTEMPTS_CSV, "rt", encoding="utf-8", newline="") as handle:
        attempts = [r for r in csv.DictReader(handle) if int(r["outer_fold"]) == fold]
    worst_inner, compared = 0.0, 0
    for row in attempts:
        mine = record["inner_errors"][row["formula"]][int(row["setting_index"])]
        if row["inner_cv_error"]:
            worst_inner = max(worst_inner, abs(mine - float(row["inner_cv_error"])))
            compared += 1
    selected = committed["selected"]
    weights = None
    if selected is not None and record["selected"] == selected:
        weights = largest_difference(es._plain(record["fitted"][selected]), saved_weights(selected)[str(fold)])
    out = {
        "format": "qhl-equation-search-posthoc-leak-check/1", "experiment_id": es.EXPERIMENT_ID, "status": STATUS,
        "what": f"outer fold {fold} refitted with the {int(held.sum())} outcomes of its held-out donors replaced by "
                f"random numbers (seed {args.seed}); training outcomes unchanged",
        "outer_fold": fold, "held_out_outcomes_replaced": int(held.sum()),
        "selected_in_the_search": selected, "selected_with_scrambled_held_out_outcomes": record["selected"],
        "best_inner_formula_unchanged": record["best_inner_formula"] == committed["best_inner_formula"],
        "comparator_lambda_difference": abs(record["comparator_lambda"] - committed["comparator_lambda"]),
        "inner_errors_compared": compared,
        "largest_difference_in_an_inner_error": worst_inner,
        "inner_error_note": "the committed attempts are rounded to six decimals, so differences up to 5e-7 are rounding",
        "largest_difference_in_a_weight_of_the_selected_formula": weights,
        "held_out_error_with_scrambled_outcomes": record["cell_effect_mae"],
        "code_sha256": es.sha256_file(Path(es.__file__)), "result_sha256": es.sha256_file(es.RESULT_PATH),
    }
    out["passed"] = bool(record["selected"] == selected and out["best_inner_formula_unchanged"]
                         and out["comparator_lambda_difference"] < 1e-12 and worst_inner < 1e-6
                         and (weights is None or weights < 1e-12))
    LEAK_PATH.write_text(json.dumps(es._plain(out), indent=1) + "\n", encoding="utf-8")
    print(json.dumps(es._plain(out), indent=2))
    return 0 if out["passed"] else 1


def command_lineage_split(args):
    import numpy as np

    import equation_benchmark as eb

    result = json.loads(es.RESULT_PATH.read_text(encoding="utf-8"))
    design = es.load_design()
    y = es.load_real_outcomes(design)
    ds = es.Dataset(design, y)
    d = design
    lineage_of_cell = np.array([d.labels["lineages"][i] for i in d.cell_lineage])
    blood_cell = np.isin(lineage_of_cell, BLOOD)
    subsets = {"all": np.ones(d.n_cells, dtype=bool), "blood": blood_cell, "solid": ~blood_cell}
    folds = sorted(result["folds"], key=lambda r: r["fold"])
    cache, per = {}, {name: [] for name in subsets}
    draws = {name: {c: [] for c in COMPARISONS} for name in subsets}
    self_check = 0.0
    for record in folds:
        k = record["fold"]
        rows = np.flatnonzero(d.row_fold == k)
        held = es.Rows(ds, rows)
        chosen = record["selected"]
        raw = {"E2_scaled_refit": record["comparator_lambda"] * ds.feature("e2")[rows],
               "E0_dose_median": np.zeros(rows.size), "E1_tissue": ds.feature("e1")[rows],
               "E2_expression": ds.feature("e2")[rows]}
        if chosen is None:
            raw["search_procedure"] = raw["E2_scaled_refit"]
        else:
            raw["search_procedure"] = es.predict(cache.setdefault(chosen, saved_weights(chosen))[str(k)], held)
        group, compound, cell = d.row_group[rows], d.row_compound[rows], d.row_cell[rows]
        for name, members in subsets.items():
            inside = members[cell]
            g, c, obs, cells = group[inside], compound[inside], y[rows][inside], cell[inside]
            keep = eligible_groups(g, cells, d.n_groups)
            scored = keep[g]
            entry = {"fold": k, "cell_models": int(np.unique(cells[scored]).size), "rows": int(scored.sum()),
                     "groups": int(keep.sum()), "compounds": int(np.unique(c[scored]).size),
                     "cell_effect_mae": {m: cell_effect_mae(obs, raw[m][inside], g, c, keep) for m in MODELS}}
            per[name].append(entry)
            if name == "all":
                for m in MODELS:
                    self_check = max(self_check, abs(entry["cell_effect_mae"][m] - record["cell_effect_mae"][m]))
            # paired bootstrap of donors (one cell model each) inside the subset and fold
            rng = np.random.default_rng(args.seed + k)
            unique_cells, local = np.unique(cells, return_inverse=True)
            fold_draws = {pair: np.empty(args.n_boot) for pair in COMPARISONS}
            for b in range(args.n_boot):
                multiplicity = np.bincount(rng.integers(0, unique_cells.size, unique_cells.size),
                                           minlength=unique_cells.size).astype(np.float64)[local]
                value = {m: cell_effect_mae(obs, raw[m][inside], g, c, keep, multiplicity)
                         for m in ("search_procedure", "E2_scaled_refit", "E0_dose_median")}
                for first, second in COMPARISONS:
                    fold_draws[(first, second)][b] = value[first] - value[second]
            for pair in COMPARISONS:
                draws[name][pair].append(fold_draws[pair])
    out_subsets = {}
    for name in subsets:
        mae = {m: float(np.mean([e["cell_effect_mae"][m] for e in per[name]])) for m in MODELS}
        comparisons = {}
        for first, second in COMPARISONS:
            diffs = [e["cell_effect_mae"][first] - e["cell_effect_mae"][second] for e in per[name]]
            pooled = np.nanmean(np.vstack(draws[name][(first, second)]), axis=0)
            comparisons[f"{first}_minus_{second}"] = {
                "difference": float(np.mean(diffs)), "interval_95": eb.percentile_interval(pooled, 95.0),
                "folds_below_zero": int(sum(x < 0 for x in diffs)), "per_fold": [float(x) for x in diffs]}
        out_subsets[name] = {
            "cell_models_in_cohort": int(subsets[name].sum()),
            "cell_models_scored": int(sum(e["cell_models"] for e in per[name])),
            "rows_scored": int(sum(e["rows"] for e in per[name])),
            "groups_scored_per_fold": [e["groups"] for e in per[name]],
            "compounds_scored_per_fold": [e["compounds"] for e in per[name]],
            "cell_effect_mae": mae, "comparisons": comparisons}
    out = {
        "format": "qhl-equation-search-posthoc-lineage-split/1", "experiment_id": es.EXPERIMENT_ID, "status": STATUS,
        "what": "held-out cell-effect MAE of the search procedure (each fold's selected formula, from its saved "
                "weights), the refitted scaled E2 and E0, scored separately on blood and on solid-tumour cell models. "
                "Within a subset a cell is compared with the mean of the subset's own cells at that drug and dose, so "
                "the difference between blood and solid lines is removed. No weight is refitted.",
        "blood_lineages": list(BLOOD),
        "lineages_in_cohort": {l: int((lineage_of_cell == l).sum()) for l in sorted(set(lineage_of_cell))},
        "group_minimum": es.MIN_GROUP,
        "bootstrap": {"draws": args.n_boot, "seed": args.seed, "unit": "donors within the subset and fold",
                      "note": "groups scored are those eligible in the unresampled subset"},
        "self_check": {"what": "largest difference between the 'all' subset and the committed fold values",
                       "largest_difference": self_check},
        "subsets": out_subsets,
        "code_sha256": es.sha256_file(Path(es.__file__)), "result_sha256": es.sha256_file(es.RESULT_PATH),
    }
    SPLIT_PATH.write_text(json.dumps(es._plain(out), indent=1) + "\n", encoding="utf-8")
    brief = {name: {"cell_effect_mae": {m: round(v, 5) for m, v in s["cell_effect_mae"].items()},
                    **{k: [round(v["difference"], 5), [round(x, 5) for x in v["interval_95"]], v["folds_below_zero"]]
                       for k, v in s["comparisons"].items()}} for name, s in out_subsets.items()}
    print(json.dumps({"self_check": self_check, "subsets": brief}, indent=2))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("leak-check", help="refit one outer fold with its held-out outcomes scrambled")
    p.add_argument("--fold", type=int, default=0)
    p.add_argument("--seed", type=int, default=20261205)
    p = sub.add_parser("lineage-split", help="score blood and solid-tumour cell models separately")
    p.add_argument("--n-boot", type=int, default=1000)
    p.add_argument("--seed", type=int, default=es.SEED)
    args = parser.parse_args(argv)
    return {"leak-check": command_leak_check, "lineage-split": command_lineage_split}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
