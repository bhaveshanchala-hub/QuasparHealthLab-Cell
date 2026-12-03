#!/usr/bin/env python3
"""QHL development experiment: one global multiplier on E2's predicted cell effect (GDSC2 8.5).

Hypothesis: E2 predicts useful variation between cells but exaggerates its
magnitude. One number, lambda in [0, 1], scales E2's predicted deviation from
the mean of its drug-dose group:

    prediction = m + lambda * (E2 - m),   m = group mean of the E2 predictions

lambda = 0 predicts no cell difference (the cell effect of E0); lambda = 1 is
E2. A positive lambda keeps E2's ordering of cells within a group.

GDSC2 8.5 was opened once for external test 1 and is development data now.
This module reads the labels that run saved locally. It never reads the raw
file and has no path to the one-time scoring command. Everything it reports is
a development finding on a study QHL has already inspected.

Steps:

  folds          donor-grouped folds and their coverage, from metadata only
  verify-labels  hashes and checks of the saved labels (fits nothing)
  run            the experiment: needs the committed plan, fits lambda
  check          compare the committed result with the plan (label-free)
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import equation_benchmark as eb  # noqa: E402
import external_test as xt  # noqa: E402
import study_import as si  # noqa: E402

EXPERIMENT_ID = "qhl-gdsc2-e2-scale-dev-1"
EXP_DIR = ROOT / "experiments" / "gdsc2-e2-scale-dev-1"
PLAN_PATH = EXP_DIR / "plan.json"
FOLDS_CSV = EXP_DIR / "folds.csv"
RESULT_PATH = EXP_DIR / "result.json"
TABLE_PATH = EXP_DIR / "comparison-table.md"
CANDIDATE_PATH = EXP_DIR / "candidate.json"
LABELS_PATH = xt.LOCAL_DIR / "labels.csv.gz"
CODE_FILE = "src/e2_scale_experiment.py"

PLAN_FORMAT = "qhl-e2-scale-plan/1"
RESULT_FORMAT = "qhl-e2-scale-result/1"
CANDIDATE_FORMAT = "qhl-e2-scale-candidate/1"

SCALED = "E2_scaled"
MODELS = (SCALED, "E2_expression", "E1_tissue", "E0_dose_median")
COMPARISONS = ((SCALED, "E0_dose_median"), (SCALED, "E2_expression"), (SCALED, "E1_tissue"),
               ("E2_expression", "E0_dose_median"), ("E1_tissue", "E0_dose_median"))
PRIMARY = f"{SCALED}_minus_E0_dose_median"
AGAINST_E2 = f"{SCALED}_minus_E2_expression"

N_FOLDS = 5
FOLD_SALT = EXPERIMENT_ID
LAMBDA_LOWER, LAMBDA_UPPER = 0.0, 1.0
N_BOOT = 1000
SEED = 1904
PRIMARY_FLOOR = -10
SENSITIVITY_FLOOR = -5
PROFILE_STEP = 0.05

VERDICT_GAIN = "reproducible gain over zero cell difference"
VERDICT_ZERO = "zero cell difference still performs best"
VERDICT_UNSTABLE = "gain not reproducible across folds"


# ---------------------------------------------------------------------------
# Folds (metadata only)
# ---------------------------------------------------------------------------

def assign_folds(donor_groups, n_folds=N_FOLDS, salt=FOLD_SALT):
    """One fold per donor group, fixed by a hash of its identifier. No random number, no outcome."""
    order = sorted(set(donor_groups), key=lambda d: (hashlib.sha256(f"{salt}|{d}".encode("utf-8")).hexdigest(), d))
    return {donor: position % n_folds for position, donor in enumerate(order)}


def write_folds(folds, path=FOLDS_CSV):
    rows = [{"donor_group": d, "fold": folds[d]} for d in sorted(folds)]
    return xt.write_table(rows, ["donor_group", "fold"], path)


def read_folds(path=FOLDS_CSV):
    return {r["donor_group"]: int(r["fold"]) for r in xt.read_table(path)}


def _kept(rows, cells, donors):
    """Rows of the groups that meet the registered minimum, counted on these rows alone."""
    groups = {}
    for r in rows:
        groups.setdefault(xt.group_key(r), []).append(r)
    keep = {k for k, members in groups.items()
            if len({m["sanger_model_id"] for m in members}) >= cells
            and len({m["donor_group"] for m in members}) >= donors}
    return [r for r in rows if xt.group_key(r) in keep]


def _counts(rows):
    return {"rows": len(rows), "groups": len({xt.group_key(r) for r in rows}),
            "compounds": len({r["prism_broad_id"] for r in rows}),
            "donor_groups": len({r["donor_group"] for r in rows})}


def fold_coverage(cohort, folds, cells, donors):
    """What each fold can score and fit on, from the cohort table alone."""
    out = []
    for k in sorted(set(folds.values())):
        held = [r for r in cohort if folds[r["donor_group"]] == k]
        train = [r for r in cohort if folds[r["donor_group"]] != k]
        out.append({"fold": k, "held_out_donor_groups": len({r["donor_group"] for r in held}),
                    "held_out_rows": len(held), "held_out_scored": _counts(_kept(held, cells, donors)),
                    "training": _counts(_kept(train, cells, donors))})
    scored = sum(f["held_out_scored"]["rows"] for f in out)
    return {"folds": out, "cohort_rows": len(cohort), "held_out_rows_scored": scored,
            "fraction_of_cohort_rows_scored": scored / len(cohort) if cohort else 0.0,
            "fewest_compounds_in_a_fold": min(f["held_out_scored"]["compounds"] for f in out),
            "fewest_groups_in_a_fold": min(f["held_out_scored"]["groups"] for f in out)}


# ---------------------------------------------------------------------------
# The multiplier
# ---------------------------------------------------------------------------

def cell_effect_terms(y, e2, group, compound, row_weight=None):
    """``a``, ``b`` and row weights ``w`` with sum(w * |a - lam * b|) equal to the registered
    compound-macro cell-effect MAE of the lam-scaled E2 on these rows.

    ``a`` is the observed deviation from the group mean and ``b`` the E2
    deviation from the group mean of E2, both means taken over these rows
    only. ``row_weight`` is a donor multiplicity (bootstrap); a group counts
    when its weights sum to at least 1.5, as in the registered scorer.
    """
    import numpy as np

    y, e2 = np.asarray(y, dtype=np.float64), np.asarray(e2, dtype=np.float64)
    group, compound = np.asarray(group, dtype=np.int64), np.asarray(compound, dtype=np.int64)
    weight = np.ones(y.size) if row_weight is None else np.asarray(row_weight, dtype=np.float64)
    n_groups, n_compounds = int(group.max()) + 1, int(compound.max()) + 1
    total = np.bincount(group, weights=weight, minlength=n_groups)
    keep = total >= 1.5
    safe = np.where(total > 0, total, 1.0)
    a = y - (np.bincount(group, weights=weight * y, minlength=n_groups) / safe)[group]
    b = e2 - (np.bincount(group, weights=weight * e2, minlength=n_groups) / safe)[group]
    compound_of_group = np.zeros(n_groups, dtype=np.int64)
    compound_of_group[group] = compound
    groups_per_compound = np.bincount(compound_of_group[keep], minlength=n_compounds)
    n_valid = int((groups_per_compound > 0).sum())
    if n_valid == 0:
        return a, b, np.zeros(y.size)
    w = np.where(keep[group], weight / safe[group] / np.maximum(groups_per_compound[compound], 1) / n_valid, 0.0)
    return a, b, w


def scaled_error(lam, a, b, w):
    import numpy as np

    return float(np.sum(w * np.abs(a - lam * b)))


def fit_multiplier(a, b, w, lower=LAMBDA_LOWER, upper=LAMBDA_UPPER):
    """The smallest minimizer of sum(w * |a - lam * b|) on [lower, upper].

    The error is convex and piecewise linear in lam, so its minimizer is a
    weighted median of the ratios a / b (weights w * |b|), clipped to the
    interval. Rows with b = 0 do not depend on lam.
    """
    import numpy as np

    use = (w > 0) & (b != 0)
    if not use.any():
        return float(lower)
    ratio, mass = a[use] / b[use], w[use] * np.abs(b[use])
    order = np.argsort(ratio, kind="stable")
    ratio, cumulative = ratio[order], np.cumsum(mass[order])
    position = int(np.searchsorted(cumulative, 0.5 * cumulative[-1], side="left"))
    return float(min(max(ratio[min(position, ratio.size - 1)], lower), upper))


def scale_predictions(e2, group, lam):
    """m + lam * (E2 - m), with m the group mean of E2 over the given rows. Uses no outcome."""
    import numpy as np

    e2, group = np.asarray(e2, dtype=np.float64), np.asarray(group, dtype=np.int64)
    n_groups = int(group.max()) + 1
    mean = np.bincount(group, weights=e2, minlength=n_groups) / np.maximum(np.bincount(group, minlength=n_groups), 1)
    return mean[group] + lam * (e2 - mean[group])


def _e2(scored):
    return scored.preds[xt.EQUATIONS.index("E2_expression")]


def fit_on(scored):
    """lambda fitted on a ``Scored`` set, with its training error at 0, lambda and 1."""
    a, b, w = cell_effect_terms(scored.y, _e2(scored), scored.group, scored.compound)
    lam = fit_multiplier(a, b, w)
    return lam, {"at_0": scaled_error(0.0, a, b, w), "at_lambda": scaled_error(lam, a, b, w),
                 "at_1": scaled_error(1.0, a, b, w)}


def model_predictions(scored, lam):
    """The four prediction vectors on a ``Scored`` set, in ``MODELS`` order."""
    by_name = dict(zip(xt.EQUATIONS, scored.preds))
    return [scale_predictions(_e2(scored), scored.group, lam)] + [by_name[name] for name in MODELS[1:]]


# ---------------------------------------------------------------------------
# Ranks
# ---------------------------------------------------------------------------

def rank_check(scored, preds):
    """Within-group ranks of the scaled prediction against E2's, and compound-macro Spearman.

    A positive multiplier must leave every group's rank vector unchanged, so
    the scaled model has E2's rank correlation exactly.
    """
    import numpy as np

    scaled, e2 = preds[0], preds[MODELS.index("E2_expression")]
    order = np.argsort(scored.group, kind="stable")
    starts = np.flatnonzero(np.r_[True, np.diff(scored.group[order]) != 0])
    ends = np.r_[starts[1:], order.size]
    identical, checked = 0, 0
    per_model = [dict() for _ in MODELS]
    for start, end in zip(starts, ends):
        members = order[start:end]
        checked += 1
        identical += int(np.array_equal(xt._average_ranks(scaled[members]), xt._average_ranks(e2[members])))
        compound = int(scored.compound[members[0]])
        for k, pred in enumerate(preds):
            value = xt._spearman(scored.y[members], pred[members])
            if value is not None:
                per_model[k].setdefault(compound, []).append(value)

    def macro(by_compound):
        return float(np.mean([np.mean(v) for v in by_compound.values()])) if by_compound else None

    values = [macro(m) for m in per_model]
    both = values[0] is not None and values[1] is not None
    return {"groups_checked": checked, "groups_with_rank_vector_identical_to_E2": identical,
            "within_group_spearman": dict(zip(MODELS, values)),
            "groups_with_a_defined_value": {name: sum(len(v) for v in m.values())
                                            for name, m in zip(MODELS, per_model)},
            "abs_spearman_difference_scaled_vs_E2": abs(values[0] - values[1]) if both else None}


# ---------------------------------------------------------------------------
# Cross-validation
# ---------------------------------------------------------------------------

def _label(pair):
    return f"{pair[0]}_minus_{pair[1]}"


def cross_validate(cohort, predictions, labels, folds, cells, donors, n_boot=N_BOOT, seed=SEED):
    """Fit lambda on the training donors of each fold and score its held-out donors.

    Held-out outcomes enter nothing that is fitted: the training set of a fold
    holds no row of a held-out donor, and its group means are taken over
    training rows only. Each held-out set is scored on its own rows, the same
    rows for all four models, with the registered metric and group minimum.
    """
    import numpy as np

    labelled = {_label(pair): pair for pair in COMPARISONS}
    out, draws = [], {label: [] for label in labelled}
    for k in sorted(set(folds.values())):
        train_rows = [r for r in cohort if folds[r["donor_group"]] != k]
        held_rows = [r for r in cohort if folds[r["donor_group"]] == k]
        train = xt.Scored(train_rows, predictions, labels, cells, donors)
        held = xt.Scored(held_rows, predictions, labels, cells, donors)
        if set(train.donors) & set(held.donors):
            raise RuntimeError(f"fold {k}: a donor group is on both sides")
        if not train.n or not held.n:
            raise RuntimeError(f"fold {k}: nothing to fit or to score")
        lam, training_error = fit_on(train)
        preds = model_predictions(held, lam)
        _per, macro = held.scorer.cell_effect([held.scorer.aggregate(p) for p in preds])
        fold_draws, _ = eb.paired_bootstrap(held.scorer, preds, MODELS, labelled, n_boot=n_boot, seed=seed + k,
                                            per_drug=False)
        comparisons = {}
        for label, (first, second) in labelled.items():
            values = np.asarray(fold_draws[label]["cell_effect"], dtype=np.float64)
            draws[label].append(values)
            comparisons[label] = {"difference": float(macro[MODELS.index(first)] - macro[MODELS.index(second)]),
                                  "interval_95": eb.percentile_interval(values, 95.0)}
        out.append({
            "fold": k, "lambda": lam,
            "training": {"donor_groups": len(train.donors), "rows": train.n, "groups": len(train.group_keys),
                         "compounds": len(train.compounds), "cell_effect_mae_of_scaled_E2": training_error},
            "held_out": {"donor_groups_in_fold": len({r["donor_group"] for r in held_rows}),
                         "rows_in_fold": len(held_rows), "rows": held.n, "groups": len(held.group_keys),
                         "compounds": len(held.compounds), "donor_groups": len(held.donors)},
            "cell_effect_mae": {name: float(macro[i]) for i, name in enumerate(MODELS)},
            "comparisons": comparisons,
            "ranks": rank_check(held, preds) if lam > 0 else {"skipped": "lambda is 0: no predicted cell difference"},
        })
    pooled = {"cell_effect_mae": {name: float(np.mean([f["cell_effect_mae"][name] for f in out])) for name in MODELS},
              "comparisons": {}}
    for label in labelled:
        mean_draws = np.mean(np.vstack(draws[label]), axis=0)
        differences = [f["comparisons"][label]["difference"] for f in out]
        pooled["comparisons"][label] = {"difference": float(np.mean(differences)),
                                        "interval_95": eb.percentile_interval(mean_draws, 95.0),
                                        "folds_below_zero": sum(d < 0 for d in differences),
                                        "folds_above_zero": sum(d > 0 for d in differences)}
    lambdas = [f["lambda"] for f in out]
    pooled["lambda"] = {"per_fold": lambdas, "min": min(lambdas), "max": max(lambdas),
                        "mean": float(np.mean(lambdas)), "median": float(np.median(lambdas))}
    scored_rows = sum(f["held_out"]["rows"] for f in out)
    pooled["coverage"] = {"cohort_rows": len(cohort), "held_out_rows_scored": scored_rows,
                          "fraction_of_cohort_rows_scored": scored_rows / len(cohort),
                          "donor_groups_scored": sum(f["held_out"]["donor_groups"] for f in out),
                          "fewest_groups_in_a_fold": min(f["held_out"]["groups"] for f in out),
                          "fewest_compounds_in_a_fold": min(f["held_out"]["compounds"] for f in out)}
    return {"folds": out, "pooled": pooled}


def decide(cv):
    """The plan's decision rule, applied to the cross-validated comparison with E0."""
    lambdas = [f["lambda"] for f in cv["folds"]]
    per_fold = [f["comparisons"][PRIMARY]["difference"] for f in cv["folds"]]
    pooled = cv["pooled"]["comparisons"][PRIMARY]
    interval = pooled["interval_95"]
    criteria = {"lambda_above_zero_in_every_fold": all(v > 0 for v in lambdas),
                "scaled_E2_below_E0_in_every_fold": all(d < 0 for d in per_fold),
                "pooled_interval_below_zero": bool(interval and interval[1] < 0),
                "pooled_difference_below_zero": pooled["difference"] < 0}
    if not any(v > 0 for v in lambdas) or not criteria["pooled_difference_below_zero"]:
        verdict = VERDICT_ZERO
    elif all(criteria.values()):
        verdict = VERDICT_GAIN
    else:
        verdict = VERDICT_UNSTABLE
    against_e2 = cv["pooled"]["comparisons"][AGAINST_E2]
    exaggerated = {"lambda_below_one_in_every_fold": all(v < 1 for v in lambdas),
                   "scaled_E2_below_E2_in_every_fold": against_e2["folds_below_zero"] == len(lambdas),
                   "pooled_interval_below_zero": bool(against_e2["interval_95"] and against_e2["interval_95"][1] < 0)}
    return {"verdict": verdict, "criteria": criteria,
            "magnitude_exaggerated": {"supported": all(exaggerated.values()), "criteria": exaggerated}}


def all_donor_fit(cohort, predictions, labels, cells, donors, n_boot=N_BOOT, seed=SEED):
    """lambda fitted on every donor (in-sample), its donor-bootstrap interval and the error profile."""
    import numpy as np

    scored = xt.Scored(cohort, predictions, labels, cells, donors)
    lam, _error = fit_on(scored)
    preds = model_predictions(scored, lam)
    _per, macro = scored.scorer.cell_effect([scored.scorer.aggregate(p) for p in preds])
    a, b, w = cell_effect_terms(scored.y, _e2(scored), scored.group, scored.compound)
    steps = int(round((LAMBDA_UPPER - LAMBDA_LOWER) / PROFILE_STEP))
    profile = [{"lambda": round(LAMBDA_LOWER + i * PROFILE_STEP, 10),
                "cell_effect_mae": scaled_error(LAMBDA_LOWER + i * PROFILE_STEP, a, b, w)} for i in range(steps + 1)]
    rng = np.random.default_rng(seed)
    n_donors, row_donor = len(scored.scorer.donors), scored.scorer.row_donor
    fitted = []
    for _ in range(int(n_boot)):
        counts = np.bincount(rng.integers(0, n_donors, size=n_donors), minlength=n_donors)
        fitted.append(fit_multiplier(*cell_effect_terms(scored.y, _e2(scored), scored.group, scored.compound,
                                                        row_weight=counts[row_donor])))
    return {"lambda": lam, "lambda_interval_95": eb.percentile_interval(fitted, 95.0),
            "bootstrap_draws_at_0": sum(v <= LAMBDA_LOWER for v in fitted),
            "bootstrap_draws_at_1": sum(v >= LAMBDA_UPPER for v in fitted),
            "rows": scored.n, "groups": len(scored.group_keys), "compounds": len(scored.compounds),
            "donor_groups": len(scored.donors),
            "in_sample_cell_effect_mae": {name: float(macro[i]) for i, name in enumerate(MODELS)},
            "in_sample_error_profile": profile}


# ---------------------------------------------------------------------------
# Plan, labels, registry
# ---------------------------------------------------------------------------

def load_plan(path=PLAN_PATH):
    """The committed plan and its SHA-256. Refuses a plan this code does not implement."""
    path = Path(path)
    plan = json.loads(path.read_text(encoding="utf-8"))
    checks = [
        (plan.get("format"), PLAN_FORMAT, "format"),
        (plan.get("experiment_id"), EXPERIMENT_ID, "experiment_id"),
        (plan["model"]["lambda"]["lower"], LAMBDA_LOWER, "lambda lower bound"),
        (plan["model"]["lambda"]["upper"], LAMBDA_UPPER, "lambda upper bound"),
        (plan["cross_validation"]["folds"], N_FOLDS, "folds"),
        (plan["cross_validation"]["salt"], FOLD_SALT, "fold salt"),
        (plan["scoring"]["models"], list(MODELS), "models"),
        (plan["scoring"]["primary_comparison"], [SCALED, "E0_dose_median"], "primary comparison"),
        (plan["scoring"]["group_minimum"], {"cell_models": xt.MIN_GROUP_CELLS, "donor_groups": xt.MIN_GROUP_DONORS},
         "group minimum"),
        (plan["uncertainty"]["draws"], N_BOOT, "bootstrap draws"),
        (plan["uncertainty"]["seed"], SEED, "bootstrap seed"),
        (plan["inputs"]["labels"]["floor_log2"], PRIMARY_FLOOR, "label floor"),
        (plan["sensitivity"]["floor_log2"], SENSITIVITY_FLOOR, "sensitivity floor"),
        (plan["decision"]["verdicts"], [VERDICT_GAIN, VERDICT_ZERO, VERDICT_UNSTABLE], "verdicts"),
    ]
    for found, expected, name in checks:
        if found != expected:
            raise ValueError(f"The plan's {name} is {found!r}; this code implements {expected!r}")
    return plan, xt.sha256_file(path)


def verify_labels(plan, labels_path=LABELS_PATH, cohort_path=xt.COHORT_CSV, predictions_path=xt.PREDICTIONS_CSV,
                  result_path=xt.RESULT_PATH):
    """Check the saved labels against the plan, the frozen cohort and the committed result.

    Returns ``(labels_by_floor, record, problems)``. Nothing is fitted here:
    the only numbers computed are the committed result's own point estimates.
    """
    labels_path = Path(labels_path)
    report_path = xt.label_report_path(labels_path)
    problems = []
    if not labels_path.exists() or not report_path.exists():
        return None, {}, [f"the saved labels or their report are not at {labels_path}"]
    expected = plan["inputs"]["labels"]
    record = {"labels_sha256": xt.sha256_file(labels_path), "qc_report_sha256": xt.sha256_file(report_path)}
    if record["labels_sha256"] != expected["sha256"]:
        problems.append("the labels differ from the plan's SHA-256")
    if record["qc_report_sha256"] != expected["qc_report_sha256"]:
        problems.append("the QC report differs from the plan's SHA-256")
    labels, report = xt.load_labels(labels_path)
    cohort, predictions = xt.read_table(cohort_path), xt.read_table(predictions_path)
    result = json.loads(Path(result_path).read_text(encoding="utf-8"))
    cohort_ids = {r["row_id"] for r in cohort}
    record["rows"] = len(labels.get(PRIMARY_FLOOR, {}))
    record["floors"] = sorted(labels)
    for floor in (PRIMARY_FLOOR, SENSITIVITY_FLOOR):
        values = labels.get(floor)
        if values is None:
            problems.append(f"no labels for floor {floor}")
            continue
        if set(values) != cohort_ids:
            problems.append(f"floor {floor}: the row ids are not the cohort's row ids")
        if not all(math.isfinite(v) for v in values.values()):
            problems.append(f"floor {floor}: a label is not finite")
    record["row_ids_equal_cohort"] = not any("row ids" in p for p in problems)
    record["qc_report_equals_committed_result"] = report == result["labels"]
    if not record["qc_report_equals_committed_result"]:
        problems.append("the QC report is not the one in the committed result")
    record["rows_equal_committed_result"] = record["rows"] == result["primary"]["rows"] == len(cohort)
    if not record["rows_equal_committed_result"]:
        problems.append("the number of labelled rows is not the committed result's")
    if not problems:
        for floor, committed in ((PRIMARY_FLOOR, result["primary"]["cell_effect_mae"]),
                                 (SENSITIVITY_FLOOR,
                                  result["sensitivity"][f"floor_log2_{SENSITIVITY_FLOOR}"]["cell_effect_mae"])):
            scored = xt.Scored(cohort, predictions, labels[floor], xt.MIN_GROUP_CELLS, xt.MIN_GROUP_DONORS)
            _per, macro = scored.scorer.cell_effect([scored.scorer.aggregate(p) for p in scored.preds])
            if {eq: float(macro[i]) for i, eq in enumerate(xt.EQUATIONS)} != committed:
                problems.append(f"floor {floor}: the labels do not reproduce the committed cell-effect MAE")
        record["reproduce_committed_cell_effect_mae"] = not any("reproduce" in p for p in problems)
    return labels, record, problems


def record_development_use(registry_paths, when=None):
    """Record that GDSC2 8.5 outcomes are now used for fitting. Returns the event's time.

    Allowed only after the one confirmation: fitting on a reserved release is
    refused. The confirmation event is kept; the role becomes ``development``.
    Recording twice adds nothing.
    """
    stamp = None
    for path in registry_paths:
        registry = si.load_registry(path)
        entry = registry["releases"].get("GDSC2@8.5")
        if entry is None:
            raise SystemExit(f"Refused: GDSC2 8.5 is not registered in {path}")
        if len([e for e in entry["events"] if e["event"] == "confirmation"]) != 1:
            raise SystemExit(f"Refused: {path} has no single confirmation event for GDSC2 8.5 (role {entry['role']}). "
                             "Its outcomes are reserved until the one-time confirmation has been run.")
        fitting = [e for e in entry["events"] if e["event"] == "fitting"]
        if not fitting:
            stamp = stamp or when or xt.now_utc()
            si.record_use(registry, "GDSC2", "8.5", "fitting", when=stamp)
            si.save_registry(registry, path)
        else:
            stamp = stamp or fitting[0]["utc"]
    return stamp


def frozen_inputs():
    """SHA-256 of the committed files this experiment reads or must leave unchanged."""
    receipt = json.loads(xt.RECEIPT_PATH.read_text(encoding="utf-8"))
    return {"cohort_sha256": xt.sha256_file(xt.COHORT_CSV), "predictions_sha256": xt.sha256_file(xt.PREDICTIONS_CSV),
            "external_result_sha256": xt.sha256_file(xt.RESULT_PATH),
            "analysis_plan_sha256": xt.sha256_file(xt.PLAN_PATH), "receipt_sha256": receipt["receipt_sha256"],
            "folds_sha256": xt.sha256_file(FOLDS_CSV)}


def _git(*args):
    try:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def plan_commit():
    """The commit that holds the plan, the folds and this code unchanged, or a reason there is none."""
    paths = [str(p.relative_to(ROOT)) for p in (PLAN_PATH, FOLDS_CSV)] + [CODE_FILE]
    if _git("status", "--porcelain", "--", *paths) != "":
        return None, "the plan, the folds or the code differ from the last commit"
    commit = _git("log", "-1", "--format=%H", "--", str(PLAN_PATH.relative_to(ROOT)))
    return (commit, None) if commit else (None, "the plan has not been committed")


# ---------------------------------------------------------------------------
# The experiment
# ---------------------------------------------------------------------------

def build_candidate(result):
    """The frozen development candidate. Written only for a reproducible gain."""
    body = {"format": CANDIDATE_FORMAT, "candidate_id": "E2_scaled-gdsc2-dev-1", "experiment_id": EXPERIMENT_ID,
            "status": "development candidate chosen on GDSC2 8.5, a study QHL has inspected; not confirmed",
            "formula": "m + lambda * (E2 - m), m = mean E2 prediction of the drug-dose group",
            "lambda": result["all_donors_fit"]["lambda"],
            "lambda_fitted_on": {k: result["all_donors_fit"][k] for k in ("rows", "groups", "compounds",
                                                                         "donor_groups")},
            "base_model": "qhl-hts002-equation-candidate-0.3.0-E2_expression (unchanged)",
            "plan_sha256": result["plan_sha256"], "inputs": result["inputs"],
            "cross_validated_lambda": result["cross_validation"]["pooled"]["lambda"]["per_fold"],
            "frozen_utc": result["run_utc"]}
    body["candidate_sha256"] = xt.canonical_sha256(body)
    return body


def run_experiment(cohort, predictions, labels_by_floor, folds, plan, n_boot=None, seed=None):
    """Every analysis of the plan on the given labels. Pure: reads and writes no file."""
    minimum = plan["scoring"]["group_minimum"]
    cells, donors = minimum["cell_models"], minimum["donor_groups"]
    n_boot = plan["uncertainty"]["draws"] if n_boot is None else n_boot
    seed = plan["uncertainty"]["seed"] if seed is None else seed
    labels = labels_by_floor[plan["inputs"]["labels"]["floor_log2"]]
    cv = cross_validate(cohort, predictions, labels, folds, cells, donors, n_boot=n_boot, seed=seed)
    out = {"cohort": _counts(cohort), "cross_validation": cv, "decision": decide(cv),
           "all_donors_fit": all_donor_fit(cohort, predictions, labels, cells, donors, n_boot=n_boot, seed=seed),
           "sensitivity": {}}
    floor = plan["sensitivity"]["floor_log2"]
    if floor in labels_by_floor:
        other = cross_validate(cohort, predictions, labels_by_floor[floor], folds, cells, donors, n_boot=n_boot,
                               seed=seed)
        out["sensitivity"][f"floor_log2_{floor}"] = {"lambda_per_fold": other["pooled"]["lambda"]["per_fold"],
                                                     "cell_effect_mae": other["pooled"]["cell_effect_mae"],
                                                     "comparisons": other["pooled"]["comparisons"],
                                                     "verdict": decide(other)["verdict"]}
    return out


def render_table(result):
    """The aggregate comparison table as Markdown, from the result alone."""
    cv = result["cross_validation"]

    def signed(v):
        return f"{v:+.5f}"

    def interval(c):
        return f"{signed(c['interval_95'][0])} to {signed(c['interval_95'][1])}"

    lines = [f"# {EXPERIMENT_ID}: aggregate comparison", "",
             "Development result on GDSC2 8.5, a study QHL has already inspected. Not a confirmation.", "",
             f"Verdict: **{result['decision']['verdict']}**.", "",
             "## Held-out donors, by fold", "",
             "Compound-macro cell-effect MAE on the held-out donors of each fold. lambda is fitted on the other "
             "folds' donors.", "",
             "| Fold | lambda | Donors | Rows | Groups | Compounds | Scaled E2 | E2 | E1 | E0 | Scaled E2 − E0 "
             "(95% interval) | Scaled E2 − E2 |",
             "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for f in cv["folds"]:
        m, c, h = f["cell_effect_mae"], f["comparisons"], f["held_out"]
        lines.append(f"| {f['fold']} | {f['lambda']:.4f} | {h['donor_groups']} | {h['rows']:,} | {h['groups']} | "
                     f"{h['compounds']} | {m[SCALED]:.5f} | {m['E2_expression']:.5f} | {m['E1_tissue']:.5f} | "
                     f"{m['E0_dose_median']:.5f} | {signed(c[PRIMARY]['difference'])} ({interval(c[PRIMARY])}) | "
                     f"{signed(c[AGAINST_E2]['difference'])} |")
    p = cv["pooled"]
    m = p["cell_effect_mae"]
    lines += ["", "## Mean over the five folds", "",
              "| Model | Cell-effect MAE |", "| --- | --- |"]
    lines += [f"| {name} | {m[name]:.5f} |" for name in MODELS]
    lines += ["", "| Comparison | Difference | 95% interval | Folds below zero |", "| --- | --- | --- | --- |"]
    for pair in COMPARISONS:
        c = p["comparisons"][_label(pair)]
        lines.append(f"| {pair[0]} − {pair[1]} | {signed(c['difference'])} | {interval(c)} | "
                     f"{c['folds_below_zero']} of {len(cv['folds'])} |")
    cover = p["coverage"]
    lines += ["", f"Coverage: {cover['held_out_rows_scored']:,} of {cover['cohort_rows']:,} cohort rows scored "
              f"({cover['fraction_of_cohort_rows_scored']:.1%}), {cover['donor_groups_scored']} donors, at least "
              f"{cover['fewest_groups_in_a_fold']} groups and {cover['fewest_compounds_in_a_fold']} compounds in "
              "every fold.", ""]
    fit = result["all_donors_fit"]
    lines += ["## All donors (in-sample, descriptive)", "",
              f"lambda fitted on all {fit['donor_groups']} donors: {fit['lambda']:.4f} (95% donor-bootstrap interval "
              f"{fit['lambda_interval_95'][0]:.4f} to {fit['lambda_interval_95'][1]:.4f}).", ""]
    return "\n".join(lines) + "\n"


def run(n_boot=None, require_committed_plan=True, log=print):
    """Run the experiment on the saved labels and write the aggregate result."""
    plan, plan_sha = load_plan()
    commit, why = plan_commit()
    if require_committed_plan and commit is None:
        raise SystemExit(f"Refused: {why}. Commit the plan, the folds and the code before fitting.")
    if RESULT_PATH.exists():
        raise SystemExit(f"Refused: a result already exists at {RESULT_PATH}")
    inputs = frozen_inputs()
    for key, value in inputs.items():
        if plan["inputs"].get(key, plan["cross_validation"].get(key)) != value:
            raise SystemExit(f"Refused: {key} differs from the plan")
    cohort, predictions = xt.read_table(xt.COHORT_CSV), xt.read_table(xt.PREDICTIONS_CSV)
    folds = read_folds()
    if folds != assign_folds(r["donor_group"] for r in cohort):
        raise SystemExit("Refused: the folds file is not the plan's assignment of the cohort's donors")
    labels, label_record, problems = verify_labels(plan)
    if problems:
        raise SystemExit("Refused: " + "; ".join(problems))
    local = [si.REGISTRY_PATH] if Path(si.REGISTRY_PATH).exists() else []
    fitting_utc = record_development_use([xt.REGISTRY_COMMITTED] + local)
    log("GDSC2 8.5 recorded as development data; fitting on the saved labels")
    body = run_experiment(cohort, predictions, labels, folds, plan, n_boot=n_boot)
    result = {"format": RESULT_FORMAT, "experiment_id": EXPERIMENT_ID,
              "status": "development result on GDSC2 8.5, a study QHL has already inspected; not a confirmation",
              "run_utc": xt.now_utc(), "plan_sha256": plan_sha, "plan_commit": commit,
              "git_head_at_run": xt.git_head(), "code_sha256": xt.sha256_file(ROOT / CODE_FILE),
              "inputs": {**inputs, "labels_sha256": label_record["labels_sha256"],
                         "qc_report_sha256": label_record["qc_report_sha256"]},
              "label_checks": label_record,
              "registry": {"gdsc2_8.5_fitting_event_utc": fitting_utc, "gdsc2_8.5_role": "development"},
              **body}
    result["candidate"] = build_candidate(result) if result["decision"]["verdict"] == VERDICT_GAIN else None
    result = xt._json_safe(result)
    RESULT_PATH.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    TABLE_PATH.write_text(render_table(result), encoding="utf-8")
    if result["candidate"]:
        CANDIDATE_PATH.write_text(json.dumps(result["candidate"], indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return result


def check():
    """Compare the committed plan, folds and result with each other and with the frozen inputs. Label-free."""
    plan, plan_sha = load_plan()
    problems = []
    inputs = frozen_inputs()
    for key, value in inputs.items():
        if plan["inputs"].get(key, plan["cross_validation"].get(key)) != value:
            problems.append(f"{key} differs from the plan")
    cohort = xt.read_table(xt.COHORT_CSV)
    if read_folds() != assign_folds(r["donor_group"] for r in cohort):
        problems.append("the folds file is not the plan's assignment")
    status = "no result yet"
    if RESULT_PATH.exists():
        result = json.loads(RESULT_PATH.read_text(encoding="utf-8"))
        status = result["decision"]["verdict"]
        if result["plan_sha256"] != plan_sha:
            problems.append("the result was made with another plan")
        if decide(result["cross_validation"]) != result["decision"]:
            problems.append("the decision is not the plan's rule applied to the result")
        if not TABLE_PATH.exists() or TABLE_PATH.read_text(encoding="utf-8") != render_table(result):
            problems.append("the comparison table is not the result's")
        if (result["candidate"] is not None) != (status == VERDICT_GAIN) or \
                CANDIDATE_PATH.exists() != (status == VERDICT_GAIN):
            problems.append("a candidate is frozen exactly when the gain is reproducible")
    return {"plan_sha256": plan_sha, "result": status, "problems": problems, "matches": not problems}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("folds", help="write the donor folds and print their coverage (metadata only)")
    sub.add_parser("verify-labels", help="hash and check the saved labels; fits nothing")
    sub.add_parser("run", help="the experiment; needs the committed plan and the saved labels")
    sub.add_parser("check", help="compare the committed result with the plan (label-free)")
    args = parser.parse_args(argv)
    if args.command == "folds":
        cohort = xt.read_table(xt.COHORT_CSV)
        write_folds(assign_folds(r["donor_group"] for r in cohort))
        result = {"folds_sha256": xt.sha256_file(FOLDS_CSV),
                  "coverage": fold_coverage(cohort, read_folds(), xt.MIN_GROUP_CELLS, xt.MIN_GROUP_DONORS)}
    elif args.command == "verify-labels":
        _labels, record, problems = verify_labels(load_plan()[0])
        result = {**record, "problems": problems, "matches": not problems}
    elif args.command == "run":
        outcome = run()
        result = {"verdict": outcome["decision"]["verdict"], "criteria": outcome["decision"]["criteria"],
                  "lambda_per_fold": outcome["cross_validation"]["pooled"]["lambda"]["per_fold"],
                  "pooled": outcome["cross_validation"]["pooled"]["comparisons"]}
    else:
        result = check()
    print(json.dumps(result, indent=2, sort_keys=True, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
