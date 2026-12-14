#!/usr/bin/env python3
"""Model diagnostics for the Zhao recognition-ranking model (Part 5): are the weights actually learning?

Everything here uses ONLY the development patients (the pre-registered Zhao evaluation set stays closed; no
tuning, refitting or scoring here ever touches the held-out patients used for the primary result). The
diagnostics report:

  * the actual learned weights and which features received (near-)zero weight,
  * the training cohort and sample size, with feature definitions and units,
  * weight stability across development folds (leave-one-dev-fold-out refits),
  * missing-data sensitivity (refit with each feature made constant / "missing"),
  * development train-vs-validation performance (the overfitting gap),
  * performance vs the binding-only and uniform-random baselines,
  * model-version provenance (format + fingerprint; separately versioned from the TESLA and Sahin models),
  * a LEARNING test: changing the training observations changes the fitted model, and
  * an IMMUTABILITY test: changing held-out outcomes cannot change the frozen predictions.

The learned weights are a runtime artifact and are never committed. CPU-only.

    python src/zhao_diag.py report        # the full diagnostics JSON
    python src/zhao_diag.py learning      # just the learning + immutability integrity tests
"""
import argparse
import json
import math
import sys
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import zhao2026 as z            # noqa: E402
import zhao_eval as ze          # noqa: E402


def _dev_held(path=z.CANONICAL_XLSX, targets=None):
    """Return (dev_targets, held_targets, dev_pats, held_pats) using the pre-registered split."""
    if targets is None:
        targets = z.read_targets(path)
    targets = [t for t in targets if t["patient"] and t["patient"] not in ze.EXCLUDE_PATIENTS_FROM_PRIMARY
               and t["responder"] is not None]
    patients = sorted({t["patient"] for t in targets}, key=lambda s: (len(s), s))
    dev_pats, held_pats = ze.assign_split(patients)
    dev_set, held_set = set(dev_pats), set(held_pats)
    dev_targets = [t for t in targets if t["patient"] in dev_set]
    held_targets = [t for t in targets if t["patient"] in held_set]
    return dev_targets, held_targets, dev_pats, held_pats


def _dev_folds(dev_targets):
    """The same development-internal patient folds used for L2 tuning."""
    dev_by_pat = ze._by_patient([t for t in dev_targets if ze._eligible(t)])
    pats = sorted(dev_by_pat, key=lambda s: ze._patient_hash_bucket(s + "cv"))
    return [pats[i::ze.DEV_CV_FOLDS] for i in range(ze.DEV_CV_FOLDS)], dev_by_pat


def _cov_at_3(primary_by_pat, score_fn):
    """Mean coverage@3 over patients with >3 eligible targets, using score_fn(eligible)->{row:score}."""
    prim = OrderedDict((p, ts) for p, ts in primary_by_pat.items() if len(ts) > ze.BUDGET)
    if not prim:
        return None, 0
    hits = ze._coverage(prim, score_fn)
    return sum(hits.values()) / len(hits), len(hits)


# --------------------------------------------------------------------------- feature definitions
def feature_definitions():
    """Feature name -> definition + unit + direction, drawn from the published predictor table."""
    defs = OrderedDict()
    for col, meta in z.PREDICTORS.items():
        feat = meta.get("feature")
        if not feat:
            continue
        name = feat.split("=")[0].strip()
        defs[name] = OrderedDict([
            ("source_column", col), ("source_name", meta["name"]), ("unit", meta["unit"]),
            ("direction", meta["direction"]), ("transform", feat),
        ])
    return defs


# --------------------------------------------------------------------------- weight stability across folds
def weight_stability(dev_targets, l2):
    """Refit the model leaving out each development fold in turn; report per-feature weight spread. A feature
    whose sign/magnitude is stable across folds is more trustworthy than one that swings fold to fold."""
    folds, _ = _dev_folds(dev_targets)
    per_feature = OrderedDict((f, []) for f in z.MODEL_FEATURES)
    refits = 0
    for held_fold in folds:
        val = set(held_fold)
        tr = [t for t in dev_targets if t["patient"] not in val]
        if not tr:
            continue
        m = z.fit_endpoint_model(tr, l2=l2)
        refits += 1
        for f in z.MODEL_FEATURES:
            per_feature[f].append(m["weights"][f])
    out = OrderedDict()
    for f, ws in per_feature.items():
        if not ws:
            out[f] = OrderedDict([("n", 0)])
            continue
        mean = sum(ws) / len(ws)
        sd = math.sqrt(sum((x - mean) ** 2 for x in ws) / len(ws))
        out[f] = OrderedDict([
            ("mean", round(mean, 4)), ("sd", round(sd, 4)),
            ("min", round(min(ws), 4)), ("max", round(max(ws), 4)),
            ("coef_of_variation", round(sd / mean, 3) if mean > 1e-9 else None),
            ("always_zero", all(abs(x) < 1e-9 for x in ws)),
        ])
    return OrderedDict([("n_refits", refits), ("per_feature", out)])


# --------------------------------------------------------------------------- missing-data sensitivity
def _targets_with_feature_constant(dev_targets, feature):
    """Return a shallow view where one oriented feature is forced constant for every target (as if that input
    were missing and mean-imputed). Done by overriding encode at score time is complex; instead we refit on a
    copy whose predictor for that feature is neutralized. We neutralize by setting the source column(s) to a
    sentinel that encodes to the dev mean, approximated by removing the feature from the model."""
    # Simplest faithful "feature is unavailable" test: drop the feature from the model entirely and refit.
    return feature


def missing_data_sensitivity(dev_targets, l2):
    """For each model feature, refit WITHOUT it (as if that input were unavailable) and measure the change in
    development-internal CV coverage@3. A feature the model genuinely uses should cost coverage when removed;
    a feature it ignores should not."""
    import numpy as np
    folds, dev_by_pat = _dev_folds(dev_targets)
    base_feats = list(z.MODEL_FEATURES)

    def cv_coverage(feature_subset):
        covs = []
        for held_fold in folds:
            val = set(held_fold)
            tr = [t for t in dev_targets if t["patient"] not in val]
            va = OrderedDict((p, ts) for p, ts in dev_by_pat.items() if p in val and len(ts) > ze.BUDGET)
            if not tr or not va:
                continue
            m = _fit_on_subset(tr, feature_subset, l2)
            sc = lambda elig, _m=m, _fs=feature_subset: _apply_subset(_m, elig, _fs)
            c, _ = _cov_at_3(va, sc)
            if c is not None:
                covs.append(c)
        return sum(covs) / len(covs) if covs else None

    base = cv_coverage(base_feats)
    out = OrderedDict()
    for f in base_feats:
        subset = [x for x in base_feats if x != f]
        without = cv_coverage(subset)
        out[f] = OrderedDict([
            ("dev_cv_coverage_without_feature", round(without, 4) if without is not None else None),
            ("delta_vs_full", round((without - base), 4) if (without is not None and base is not None) else None),
        ])
    return OrderedDict([("dev_cv_coverage_full_model", round(base, 4) if base is not None else None),
                        ("per_feature_when_removed", out)])


def _fit_on_subset(dev_targets, feature_subset, l2):
    """Fit the same non-negative logistic but on a subset of oriented features (used for ablation)."""
    import numpy as np
    import vaccine_benchmark as vb
    labelled = [t for t in dev_targets if t["responder"] is not None]
    X = np.array([[z.encode_row_features(t["predictors"])[f] for f in feature_subset] for t in labelled],
                 dtype=float)
    y = np.array([1.0 if t["responder"] else 0.0 for t in labelled], dtype=float)
    mu, sd = vb._standardize_fit(X)
    Xz = vb._apply_standardize(X, mu, sd)
    w, b = vb._fit_nonneg_logistic(Xz, y, l2=float(l2), seed=20261207)
    return OrderedDict([("features", list(feature_subset)), ("weights", list(w)), ("bias", float(b)),
                        ("mu", list(mu)), ("sd", list(sd))])


def _apply_subset(model, targets, feature_subset):
    import numpy as np
    X = np.array([[z.encode_row_features(t["predictors"])[f] for f in feature_subset] for t in targets],
                 dtype=float)
    mu = np.array(model["mu"]); sd = np.array(model["sd"]); w = np.array(model["weights"])
    Xz = (X - mu) / sd
    scores = 1.0 / (1.0 + np.exp(-(Xz.dot(w) + model["bias"])))
    return {t["source_row"]: float(s) for t, s in zip(targets, scores)}


# --------------------------------------------------------------------------- train vs validation
def train_vs_validation(dev_targets, l2):
    """Development-internal CV: for each fold, coverage@3 on the TRAINING patients (fit) vs the VALIDATION
    patients (held-in-dev). The gap is the overfitting signal. The held-out Zhao set is NOT touched."""
    folds, dev_by_pat = _dev_folds(dev_targets)
    tr_covs, va_covs = [], []
    for held_fold in folds:
        val = set(held_fold)
        tr = [t for t in dev_targets if t["patient"] not in val]
        tr_by_pat = OrderedDict((p, ts) for p, ts in dev_by_pat.items() if p not in val and len(ts) > ze.BUDGET)
        va_by_pat = OrderedDict((p, ts) for p, ts in dev_by_pat.items() if p in val and len(ts) > ze.BUDGET)
        if not tr:
            continue
        m = z.fit_endpoint_model(tr, l2=l2)
        sc = lambda elig, _m=m: z.apply_endpoint_model(_m, elig)
        tc, _ = _cov_at_3(tr_by_pat, sc)
        vc, _ = _cov_at_3(va_by_pat, sc)
        if tc is not None:
            tr_covs.append(tc)
        if vc is not None:
            va_covs.append(vc)
    mean_tr = sum(tr_covs) / len(tr_covs) if tr_covs else None
    mean_va = sum(va_covs) / len(va_covs) if va_covs else None
    return OrderedDict([
        ("dev_train_coverage_at_3", round(mean_tr, 4) if mean_tr is not None else None),
        ("dev_validation_coverage_at_3", round(mean_va, 4) if mean_va is not None else None),
        ("overfitting_gap", round(mean_tr - mean_va, 4) if (mean_tr is not None and mean_va is not None) else None),
        ("note", "Development-internal only; the pre-registered held-out set is never used here."),
    ])


# --------------------------------------------------------------------------- baselines
def baselines(dev_targets, l2, held_result):
    """Compare the learned ranker to the binding-only and uniform-random baselines. Held-out numbers are READ
    from the immutable primary result (never recomputed). Development-internal baselines are computed here."""
    folds, dev_by_pat = _dev_folds(dev_targets)
    # dev-internal uniform-random expected coverage@3 (closed form, averaged over dev primary patients)
    from math import comb
    exp_rand = []
    for p, ts in dev_by_pat.items():
        if len(ts) <= ze.BUDGET:
            continue
        nE = len(ts); nR = sum(1 for t in ts if t["responder"]); nN = nE - nR
        exp_rand.append(1.0 - (comb(nN, ze.BUDGET) / comb(nE, ze.BUDGET)) if nN >= ze.BUDGET else 1.0)
    dev_random = sum(exp_rand) / len(exp_rand) if exp_rand else None
    pr = held_result["primary_result"]
    return OrderedDict([
        ("held_out_learned_coverage_at_3", pr["coverage_at_3_learned"]),
        ("held_out_binding_coverage_at_3", pr["coverage_at_3_binding"]),
        ("held_out_difference_pct_points", pr["difference_pct_points"]),
        ("held_out_paired_95pct_ci_pct_points", pr["paired_95pct_ci_pct_points"]),
        ("held_out_source", "immutable primary result (read, not recomputed)"),
        ("dev_uniform_random_expected_coverage_at_3", round(dev_random, 4) if dev_random is not None else None),
    ])


# --------------------------------------------------------------------------- version provenance
def version_provenance(model):
    return OrderedDict([
        ("model_format", model["format"]),
        ("model_fingerprint", model["fingerprint"]),
        ("separately_versioned_from", [
            "qhl-vaccine-benchmark-model/* (TESLA recognition model)",
            "the Sahin 2026 paired-response case",
        ]),
        ("prior_version_of_this_endpoint_model", None),
        ("version_diff_mechanism", "A new version would differ in format tag, feature set, learned weights, "
                                   "preprocessing, or training manifest; the fingerprint (sha256 over the model "
                                   "content) changes iff any of these change. There is currently one version."),
    ])


# --------------------------------------------------------------------------- learning + immutability tests
def learning_test(dev_targets, l2):
    """Changing the training observations MUST change the fitted model. We refit on (a) the real labels, (b)
    seed-permuted labels, and (c) a disjoint half of the development patients, and show the weight vectors
    differ. A model whose weights never move is not learning."""
    import numpy as np
    import random
    base = z.fit_endpoint_model(dev_targets, l2=l2)
    bw = np.array([base["weights"][f] for f in z.MODEL_FEATURES])

    # (b) permuted labels
    rng = random.Random(20261207)
    perm = [OrderedDict(t) for t in dev_targets]
    labels = [t["responder"] for t in perm]
    rng.shuffle(labels)
    for t, lab in zip(perm, labels):
        t["responder"] = lab
    pm = z.fit_endpoint_model(perm, l2=l2)
    pw = np.array([pm["weights"][f] for f in z.MODEL_FEATURES])

    # (c) disjoint dev half (by patient)
    pats = sorted({t["patient"] for t in dev_targets})
    half = set(pats[::2])
    sub = [t for t in dev_targets if t["patient"] in half]
    sm = z.fit_endpoint_model(sub, l2=l2)
    sw = np.array([sm["weights"][f] for f in z.MODEL_FEATURES])

    def l2dist(a, b):
        return float(np.sqrt(((a - b) ** 2).sum()))
    return OrderedDict([
        ("weights_change_under_permuted_labels", l2dist(bw, pw) > 1e-6),
        ("l2_distance_real_vs_permuted", round(l2dist(bw, pw), 4)),
        ("weights_change_on_disjoint_training_half", l2dist(bw, sw) > 1e-6),
        ("l2_distance_full_vs_half", round(l2dist(bw, sw), 4)),
        ("verdict", "the fitted weights respond to the training data (the model is learning, not constant)"
                    if l2dist(bw, pw) > 1e-6 and l2dist(bw, sw) > 1e-6 else
                    "WARNING: weights did not change — the model is not learning from the data"),
    ])


def immutability_test(path=z.CANONICAL_XLSX, targets=None):
    """Changing the held-out OUTCOMES must NOT change the frozen predictions. We compute each held-out
    patient's frozen learned top-3 from prediction-time features, then flip EVERY held-out responder label and
    recompute: the selections must be identical, because the ranker never reads the outcome."""
    dev_targets, held_targets, _, _ = _dev_held(path, targets)
    chosen_l2, _ = ze._tune_l2(dev_targets)
    model = z.fit_endpoint_model(dev_targets, l2=chosen_l2)
    held_by_pat = ze._by_patient([t for t in held_targets if ze._eligible(t)])
    primary = OrderedDict((p, ts) for p, ts in held_by_pat.items() if len(ts) > ze.BUDGET)

    def frozen_learned(elig):
        sc = z.apply_endpoint_model(model, elig)
        rows = {t["source_row"] for t in elig}
        return [t["source_row"] for t in ze._rank_top(elig, {r: sc[r] for r in rows})]

    before = OrderedDict((p, frozen_learned(ts)) for p, ts in primary.items())
    # flip every held-out responder label (outcome tampering)
    flipped_by_pat = OrderedDict()
    for p, ts in primary.items():
        flip = []
        for t in ts:
            t2 = OrderedDict(t)
            t2["responder"] = (not t["responder"]) if t["responder"] is not None else None
            flip.append(t2)
        flipped_by_pat[p] = flip
    after = OrderedDict((p, frozen_learned(ts)) for p, ts in flipped_by_pat.items())
    identical = all(before[p] == after[p] for p in before)
    changed = [p for p in before if before[p] != after[p]]
    return OrderedDict([
        ("patients_checked", len(before)),
        ("frozen_predictions_unchanged_after_flipping_all_outcomes", identical),
        ("patients_whose_selections_changed", changed),
        ("verdict", "frozen predictions are independent of held-out outcomes (as required)"
                    if identical else "ERROR: predictions depend on outcomes — ranking is leaking labels"),
    ])


# --------------------------------------------------------------------------- top-level report
def diagnostics(path=z.CANONICAL_XLSX, targets=None):
    dev_targets, held_targets, dev_pats, held_pats = _dev_held(path, targets)
    chosen_l2, l2_cv = ze._tune_l2(dev_targets)
    model = z.fit_endpoint_model(dev_targets, l2=chosen_l2,
                                 extra_manifest=OrderedDict([("l2_selected", chosen_l2)]))
    held_result = ze.run_evaluation(path=path) if targets is None else ze.run_evaluation(targets=targets)
    weights = model["weights"]
    zero_feats = [f for f, w in weights.items() if abs(w) < 1e-6]
    return OrderedDict([
        ("model_format", model["format"]),
        ("endpoint", model["endpoint"]),
        ("response_threshold", model["response_threshold"]),
        ("training_cohort", OrderedDict([
            ("source", z.SOURCE["authors"] + f" {z.SOURCE['year']}, {z.SOURCE['journal']} (DOI {z.SOURCE['doi']})"),
            ("n_train_patients", model["n_train_patients"]),
            ("n_train_targets", model["n_train_targets"]),
            ("development_patients", dev_pats),
            ("held_out_patients_closed_to_tuning", held_pats),
        ])),
        ("l2_selected", chosen_l2),
        ("l2_cv_coverage_grid", l2_cv),
        ("learned_weights", weights),
        ("bias", model["bias"]),
        ("zero_weight_features", zero_feats),
        ("feature_definitions", feature_definitions()),
        ("weight_stability_across_dev_folds", weight_stability(dev_targets, chosen_l2)),
        ("missing_data_sensitivity", missing_data_sensitivity(dev_targets, chosen_l2)),
        ("train_vs_validation", train_vs_validation(dev_targets, chosen_l2)),
        ("baselines", baselines(dev_targets, chosen_l2, held_result)),
        ("version_provenance", version_provenance(model)),
        ("learning_test", learning_test(dev_targets, chosen_l2)),
        ("immutability_test", immutability_test(path=path, targets=targets)),
        ("research_use_only", True),
        ("note", "Weights are a runtime artifact (never committed). All refitting here uses development "
                 "patients only; the pre-registered held-out evaluation set is closed to further tuning."),
    ])


# --------------------------------------------------------------------------- cached diagnostics record
DIAG_DIR = ROOT / ".data-cache" / "vaccine-zhao-1"
DIAG_PATH = DIAG_DIR / "model-diagnostics.json"


def load_or_build_diag(path=z.CANONICAL_XLSX, rebuild=False):
    """Build the (slow) diagnostics once and cache them to .data-cache/ (git-ignored). Later calls read the
    cache, keyed by the workbook sha256, so the page loads fast and never recomputes unless inputs change."""
    import hashlib
    try:
        sha = z._sha256_file(path)
    except (FileNotFoundError, OSError):
        return None
    if DIAG_PATH.exists() and not rebuild:
        try:
            cached = json.loads(DIAG_PATH.read_text())
            if cached.get("workbook_sha256") == sha:
                return cached
        except (ValueError, OSError):
            pass
    rep = diagnostics(path=path)
    rep["workbook_sha256"] = sha
    DIAG_DIR.mkdir(parents=True, exist_ok=True)
    tmp = DIAG_PATH.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(rep, ensure_ascii=False))
    tmp.replace(DIAG_PATH)
    return rep


def page_diagnostics(path=z.CANONICAL_XLSX):
    """UI-friendly diagnostics for the researcher page, read from the cache (built once). Degrades gracefully
    when the workbook is absent."""
    rep = load_or_build_diag(path)
    if rep is None:
        return OrderedDict([("available", False),
                            ("reason", "the licensed Zhao workbook is not present; model diagnostics need it")])
    weights = rep["learned_weights"]
    stab = rep["weight_stability_across_dev_folds"]["per_feature"]
    msd = rep["missing_data_sensitivity"]["per_feature_when_removed"]
    defs = rep["feature_definitions"]
    feature_rows = []
    for f in weights:
        feature_rows.append(OrderedDict([
            ("feature", f),
            ("weight", round(weights[f], 4)),
            ("zero_weight", f in rep["zero_weight_features"]),
            ("fold_mean", stab.get(f, {}).get("mean")),
            ("fold_sd", stab.get(f, {}).get("sd")),
            ("always_zero_across_folds", stab.get(f, {}).get("always_zero")),
            ("dev_cv_delta_when_removed", msd.get(f, {}).get("delta_vs_full")),
            ("unit", defs.get(f, {}).get("unit")),
            ("source_column", defs.get(f, {}).get("source_column")),
        ]))
    return OrderedDict([
        ("available", True),
        ("model_format", rep["model_format"]),
        ("endpoint", rep["endpoint"]),
        ("training_cohort", OrderedDict([
            ("n_train_patients", rep["training_cohort"]["n_train_patients"]),
            ("n_train_targets", rep["training_cohort"]["n_train_targets"]),
            ("source", rep["training_cohort"]["source"]),
        ])),
        ("l2_selected", rep["l2_selected"]),
        ("feature_table", feature_rows),
        ("zero_weight_features", rep["zero_weight_features"]),
        ("train_vs_validation", rep["train_vs_validation"]),
        ("baselines", rep["baselines"]),
        ("learning_test", rep["learning_test"]),
        ("immutability_test", rep["immutability_test"]),
        ("version_provenance", rep["version_provenance"]),
        ("note", rep["note"]),
    ])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="command", required=True)
    for name in ("report", "learning", "weights"):
        sp = sub.add_parser(name)
        sp.add_argument("--xlsx", default=str(z.CANONICAL_XLSX))
    args = ap.parse_args(argv)
    st = z.workbook_status(args.xlsx) if hasattr(z, "workbook_status") else None
    try:
        if args.command == "report":
            print(json.dumps(diagnostics(path=args.xlsx), indent=2, ensure_ascii=False))
        elif args.command == "learning":
            dev, _, _, _ = _dev_held(args.xlsx)
            l2, _ = ze._tune_l2(dev)
            print(json.dumps(OrderedDict([("learning_test", learning_test(dev, l2)),
                                          ("immutability_test", immutability_test(path=args.xlsx))]),
                             indent=2, ensure_ascii=False))
        elif args.command == "weights":
            dev, _, _, _ = _dev_held(args.xlsx)
            l2, _ = ze._tune_l2(dev)
            m = z.fit_endpoint_model(dev, l2=l2)
            print(json.dumps(OrderedDict([("weights", m["weights"]), ("bias", m["bias"]),
                                          ("zero_weight_features",
                                           [f for f, w in m["weights"].items() if abs(w) < 1e-6])]),
                             indent=2, ensure_ascii=False))
    except (z.WorkbookUnavailable if hasattr(z, "WorkbookUnavailable") else FileNotFoundError) as exc:
        print(json.dumps({"available": False, "reason": str(exc)}, indent=2))
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
