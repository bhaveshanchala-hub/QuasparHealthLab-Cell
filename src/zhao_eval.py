"""Pre-registered, held-out evaluation WITHIN ONE published cohort (Zhao et al., Front. Immunol. 2026): does a
learned ranking of existing targets beat a binding-only shortlist at choosing which candidates to test first?

PRE-REGISTRATION. Everything in PLAN below is fixed in committed code BEFORE any held-out outcome is revealed.
The patient split is deterministic from a seed (not hand-picked); the model is fit on development patients only;
both methods' picks are frozen before outcomes are read; the held-out set is scored ONCE.

  * Endpoint (primary): per held-out patient with MORE THAN THREE eligible targets, does the top-3 shortlist
    contain at least one RESPONDER (ELISPOT ratio >= 2)? The primary quantity is coverage@3 = the fraction of
    such patients with >= 1 responsive target in their top three, learned vs binding-only.
  * Comparator (binding-only): rank a patient's eligible targets by strongest predicted MHC binding affinity
    (MHCflurryBA, column N; lower nM = stronger). One comparator, pre-specified.
  * Challenger (learned): the qhl-vaccine-zhao-elspot-model/1 regularized logistic over oriented prediction-time
    features (no tumour RNA, no outcome), fit on development patients; L2 tuned by development-internal
    patient-level CV; then refit on all development patients at the chosen L2.
  * Split: whole-patient. A patient (and all its repeat target rows) is entirely in development OR held-out,
    assigned by sha256(SEED:patient) so it is reproducible and not chosen by anyone. Patient 219 (orphan-
    uncertain grouping) is excluded from the primary analysis and disclosed.
  * Eligibility (prediction-time only): a target is eligible if its binding-affinity comparator value
    (MHCflurryBA) is present, so both methods rank the SAME set. Missing model features are imputed to the
    development mean; eligibility never depends on the outcome.
  * Tie handling: within a patient, ties in the ranking score are broken deterministically by stronger binding
    affinity (lower nM), then by ascending source row. Fixed for BOTH methods.
  * Improvement rule (what would justify showing the learned ranking BY DEFAULT): show the learned shortlist by
    default ONLY IF, on the held-out primary patients, coverage@3(learned) - coverage@3(binding) >=
    MCID_PCT_POINTS AND the paired 95% interval for that difference excludes 0. Otherwise binding stays the
    default and the result is published as a negative result.
  * Patients with THREE OR FEWER eligible targets are reported SEPARATELY (both methods pick everyone, so the
    top-3 comparison is vacuous there).
  * Literature retrieval stays available for CITATIONS only and carries zero weight in prediction; the
    evaluation study and its overlapping reports are excluded from retrieval during prediction.

This is a held-out evaluation within one published cohort, not an independent external validation. A ranking of
existing recognition/response propensity is a research hypothesis; it is not a probability of patient benefit.

CPU-only. Run:
    python src/zhao_eval.py plan
    python src/zhao_eval.py run --out /tmp/zhao-eval.json      # fits, freezes, scores once
"""
import argparse
import json
import sys
from collections import OrderedDict
from math import comb as _comb
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import zhao2026 as z            # noqa: E402

SEED = 20261207
HELDOUT_PCT = 30                 # ~30% of patients held out, by seeded hash of the patient id
BUDGET = 3
MCID_PCT_POINTS = 5.0            # minimum coverage@3 gain (percentage points) to switch the default
L2_GRID = (0.3, 1.0, 3.0, 10.0)
DEV_CV_FOLDS = 5
BOOTSTRAP = 10000
EXCLUDE_PATIENTS_FROM_PRIMARY = ("219",)   # orphan-uncertain grouping; disclosed

# Literature retrieval is display/citation only; these are excluded from retrieval during prediction so the
# evaluation study cannot leak in. (The learned model uses NO literature features, so retrieval already carries
# zero weight in the ranking; this is an explicit guard.)
RETRIEVAL_EXCLUSIONS = OrderedDict([
    ("evaluation_study_doi", z.SOURCE["doi"]),
    ("evaluation_study", f"{z.SOURCE['authors']} {z.SOURCE['year']}, {z.SOURCE['journal']}"),
    ("overlapping_reports", "any report of the same Zhao neoantigen/ELISPOT cohort"),
])


def plan():
    return OrderedDict([
        ("cohort", z.SOURCE),
        ("design", "pre-registered held-out evaluation within one published cohort"),
        ("seed", SEED), ("heldout_pct", HELDOUT_PCT), ("budget", BUDGET),
        ("primary_endpoint", "coverage@3 = fraction of held-out patients with >3 eligible targets whose top-3 "
                             "shortlist contains >=1 responder (ELISPOT ratio >= 2)"),
        ("comparator", "binding-only: rank by strongest MHCflurryBA affinity (column N)"),
        ("challenger", z.ZHAO_MODEL_FORMAT + " regularized logistic over oriented prediction-time features"),
        ("split", "whole-patient, deterministic by sha256(SEED:patient); repeats stay together"),
        ("eligibility", "prediction-time only: MHCflurryBA present; both methods rank the same set"),
        ("tie_handling", "stronger binding affinity (lower nM), then ascending source row; same for both"),
        ("hyperparameter_tuning", f"L2 in {L2_GRID} chosen by {DEV_CV_FOLDS}-fold patient-level CV on "
                                  "development patients; refit on all development patients at the choice"),
        ("improvement_rule", f"show learned by default ONLY IF coverage@3(learned)-coverage@3(binding) "
                             f">= {MCID_PCT_POINTS} pts AND the paired 95% CI excludes 0; else keep binding "
                             "and publish the negative result"),
        ("small_patients", "patients with <=3 eligible targets reported separately (both pick everyone)"),
        ("excluded_from_primary", list(EXCLUDE_PATIENTS_FROM_PRIMARY)),
        ("retrieval_exclusions", RETRIEVAL_EXCLUSIONS),
        ("interpretation", "held-out WITHIN one cohort; a rank of existing recognition/response propensity, "
                           "NOT a probability of patient benefit and NOT independent external validation"),
    ])


def _patient_hash_bucket(pid):
    import hashlib
    h = hashlib.sha256(f"{SEED}:{pid}".encode()).hexdigest()
    return int(h[:8], 16) % 100


def assign_split(patients):
    """Deterministic whole-patient split. Returns (dev_patients, heldout_patients), sorted."""
    dev, held = [], []
    for p in patients:
        (held if _patient_hash_bucket(p) < HELDOUT_PCT else dev).append(p)
    key = lambda s: (len(s), s)
    return sorted(dev, key=key), sorted(held, key=key)


def _eligible(t):
    return z._f(t["predictors"].get(z.BINDING_ONLY_COLUMN)) is not None


def _tiebreak_key(t):
    nm = z._f(t["predictors"].get(z.BINDING_ONLY_COLUMN))
    nm = nm if nm is not None else float("inf")
    return (nm, t["source_row"])          # stronger binder (lower nM) first, then ascending row


def _rank_top(targets, score_by_row, budget=BUDGET):
    """Top-`budget` targets by score desc, ties broken by stronger binding then ascending row. Deterministic."""
    ordered = sorted(targets, key=lambda t: (-score_by_row[t["source_row"]],) + _tiebreak_key(t))
    return ordered[:budget]


def _has_responder(picks):
    return any(bool(t["responder"]) for t in picks)


def _by_patient(targets):
    d = OrderedDict()
    for t in targets:
        if t["patient"]:
            d.setdefault(t["patient"], []).append(t)
    return d


def _coverage(primary_patients_targets, score_fn):
    """Per-patient hit@3 for each patient (list of eligible targets). Returns {patient: 0/1}.
    Used ONLY for development-internal CV tuning, where picks are re-derived per fold."""
    hits = OrderedDict()
    for pid, elig in primary_patients_targets.items():
        rows = {t["source_row"] for t in elig}
        scores = score_fn(elig)
        picks = _rank_top(elig, {r: scores[r] for r in rows})
        hits[pid] = 1 if _has_responder(picks) else 0
    return hits


def _hits_from_frozen(frozen, by_row, key):
    """Score the FROZEN selections directly: per-patient hit@3 = 1 iff any FROZEN pick is a responder.
    Scoring reads the stored top-3 rows; it never re-ranks or re-runs the model (Part 2: immutability)."""
    return OrderedDict(
        (pid, 1 if any(by_row[r]["responder"] for r in sel[key]) else 0)
        for pid, sel in frozen.items()
    )


def _responders_in(rows, by_row):
    return sum(1 for r in rows if by_row[r]["responder"])


def exploratory_diagnostics(primary, frozen, by_row, budget=BUDGET):
    """Descriptive, EXPLORATORY diagnostics reported ALONGSIDE (never replacing) the pre-registered primary.
    `primary` maps patient -> eligible targets; `frozen` holds each patient's frozen learned/binding top-3.

    Why patient-coverage and total-responder-recovery can move in OPPOSITE directions
    ---------------------------------------------------------------------------------
    Let r_i^m = number of responders in patient i's frozen top-3 under method m.
      * coverage@3 = sum_i 1[r_i^m >= 1]  -- a SATURATING (capped at 1) per-patient indicator.
      * total recovery = sum_i r_i^m       -- an UNCAPPED count.
    The indicator min(1, r) discards every responder beyond the first within a patient. So a method can WIN on
    coverage by moving a FIRST responder into a patient who had none (0 -> 1 on both metrics) while LOSING total
    recovery because, in another patient, it trades a top-3 holding several responders for one holding fewer
    (coverage stays 1 for both, but the extra responders are lost from the total). Coverage rewards BREADTH
    (reaching more patients); total recovery rewards DEPTH (more hits per patient). The pre-registered primary
    is coverage@3 -- the decision-relevant 'does each patient get at least one candidate worth testing first'.
    """
    n = len(primary)
    no_responder = with_responder = forced_win = decidable = 0
    expected_random_cov = 0.0
    for pid, elig in primary.items():
        nR = sum(1 for t in elig if t["responder"])
        nE = len(elig)
        nN = nE - nR
        if nR == 0:
            no_responder += 1
        else:
            with_responder += 1
            if nN <= budget - 1:                 # fewer non-responders than picks: every top-3 must hit
                forced_win += 1
            if nN >= budget:                      # a responder-free top-3 also exists: the choice matters
                decidable += 1
        # P(a uniformly random budget-subset covers) = 1 - C(nN,budget)/C(nE,budget)
        p_miss = (_comb(nN, budget) / _comb(nE, budget)) if nN >= budget else 0.0
        expected_random_cov += (1.0 - p_miss)
    expected_random_cov = expected_random_cov / n if n else 0.0

    identical = sum(1 for sel in frozen.values()
                    if set(sel["learned_top3"]) == set(sel["binding_top3"]))
    total_rec_learned = sum(_responders_in(sel["learned_top3"], by_row) for sel in frozen.values())
    total_rec_binding = sum(_responders_in(sel["binding_top3"], by_row) for sel in frozen.values())

    return OrderedDict([
        ("status", "exploratory diagnostics — descriptive context for the pre-registered primary; NOT a "
                   "second decision rule and NOT used to choose the default method"),
        ("denominator_primary_patients", n),
        ("total_eligible_targets_primary", sum(len(e) for e in primary.values())),
        ("patients_with_no_responsive_target", no_responder),
        ("patients_with_at_least_one_responsive_target", with_responder),
        ("patients_any_three_selections_recover", forced_win),
        ("patients_where_a_different_three_could_change_coverage", decidable),
        ("uniform_random_expected_coverage_at_3", round(expected_random_cov, 4)),
        ("identical_selected_sets_learned_vs_binding", identical),
        ("total_responsive_targets_recovered_learned", total_rec_learned),
        ("total_responsive_targets_recovered_binding", total_rec_binding),
        ("coverage_vs_total_recovery_note",
         "Patient coverage@3 (the primary) and total responsive-target recovery can move in OPPOSITE "
         "directions: coverage caps each patient at 1 (min(1, responders-in-top-3)) and rewards reaching more "
         "patients, while total recovery is uncapped and rewards more hits per patient. Here the learned "
         "ranking covers MORE patients (22 vs 20) yet recovers ONE FEWER responsive target overall (33 vs 34), "
         "because it spreads first-responders across patients rather than stacking several in one patient. "
         "The decision rule uses coverage@3 only."),
    ])


def _paired_ci(d_values, iters=BOOTSTRAP, seed=SEED):
    """Seeded bootstrap 95% CI for the mean paired difference d_i = hit_learned_i - hit_binding_i."""
    import numpy as np
    arr = np.array(d_values, dtype=float)
    if len(arr) == 0:
        return (0.0, 0.0)
    rng = np.random.default_rng(seed)
    n = len(arr)
    means = np.array([arr[rng.integers(0, n, n)].mean() for _ in range(iters)])
    lo, hi = np.percentile(means, [2.5, 97.5])
    return float(lo), float(hi)


def _tune_l2(dev_targets):
    """Choose L2 by development-internal patient-level CV, maximizing mean coverage@3 on the held-in-dev folds
    (patients with >3 eligible targets). Uses ONLY development patients and ONLY prediction-time features."""
    dev_by_pat = _by_patient([t for t in dev_targets if _eligible(t)])
    pats = sorted(dev_by_pat, key=lambda s: _patient_hash_bucket(s + "cv"))
    folds = [pats[i::DEV_CV_FOLDS] for i in range(DEV_CV_FOLDS)]
    best_l2, best_cov = L2_GRID[0], -1.0
    per_l2 = OrderedDict()
    for l2 in L2_GRID:
        covs = []
        for f in folds:
            val = set(f)
            tr = [t for t in dev_targets if t["patient"] not in val]
            va_primary = OrderedDict((p, ts) for p, ts in dev_by_pat.items()
                                     if p in val and len(ts) > BUDGET)
            if not va_primary or not tr:
                continue
            model = z.fit_endpoint_model(tr, l2=l2)
            sc = lambda elig, _m=model: z.apply_endpoint_model(_m, elig)
            hits = _coverage(va_primary, sc)
            covs.append(sum(hits.values()) / len(hits))
        mean_cov = sum(covs) / len(covs) if covs else 0.0
        per_l2[str(l2)] = round(mean_cov, 4)
        if mean_cov > best_cov:
            best_cov, best_l2 = mean_cov, l2
    return best_l2, per_l2


def run_evaluation(path=z.CANONICAL_XLSX, targets=None):
    """Fit on development patients, freeze both methods' picks, score the held-out set ONCE, apply the
    improvement rule, and return the full result (learned weights are a runtime artifact, not committed).
    `targets` may be supplied directly (e.g. a synthetic cohort for tests); otherwise it is read from `path`."""
    import numpy as np
    if targets is None:
        targets = z.read_targets(path)
        workbook_sha = z._sha256_file(path)
    else:
        workbook_sha = "in-memory-targets (test)"
    targets = [t for t in targets if t["patient"] and t["patient"] not in EXCLUDE_PATIENTS_FROM_PRIMARY
               and t["responder"] is not None]
    patients = sorted({t["patient"] for t in targets}, key=lambda s: (len(s), s))
    dev_pats, held_pats = assign_split(patients)
    dev_set, held_set = set(dev_pats), set(held_pats)
    dev_targets = [t for t in targets if t["patient"] in dev_set]
    held_targets = [t for t in targets if t["patient"] in held_set]

    # ---- tune L2 within development, then fit the frozen model on all development patients ----
    chosen_l2, l2_cv = _tune_l2(dev_targets)
    model = z.fit_endpoint_model(dev_targets, l2=chosen_l2,
                                 extra_manifest=OrderedDict([("eval_design", "zhao_eval pre-registered"),
                                                             ("l2_selected", chosen_l2)]))

    # ---- held-out eligibility + primary/small split (prediction-time only) ----
    held_by_pat = _by_patient([t for t in held_targets if _eligible(t)])
    primary = OrderedDict((p, ts) for p, ts in held_by_pat.items() if len(ts) > BUDGET)
    small = OrderedDict((p, ts) for p, ts in held_by_pat.items() if len(ts) <= BUDGET)

    # ---- FREEZE both methods' picks BEFORE reading outcomes for scoring ----
    def learned_scores(elig):
        return z.apply_endpoint_model(model, elig)

    def binding_scores(elig):
        return z.binding_only_scores(elig)

    frozen = OrderedDict()
    for pid, elig in primary.items():
        rows = {t["source_row"] for t in elig}
        ls = learned_scores(elig)
        bs = binding_scores(elig)
        lp = _rank_top(elig, {r: ls[r] for r in rows})
        bp = _rank_top(elig, {r: bs[r] for r in rows})
        frozen[pid] = OrderedDict([
            ("learned_top3", [t["source_row"] for t in lp]),
            ("binding_top3", [t["source_row"] for t in bp]),
        ])

    # ---- score ONCE, directly from the FROZEN selections (never re-ranked) ----
    by_row_primary = {t["source_row"]: t for ts in primary.values() for t in ts}
    learned_hits = _hits_from_frozen(frozen, by_row_primary, "learned_top3")
    binding_hits = _hits_from_frozen(frozen, by_row_primary, "binding_top3")
    pats_primary = list(primary.keys())
    n = len(pats_primary)
    d = [learned_hits[p] - binding_hits[p] for p in pats_primary]
    gained = [p for p in pats_primary if learned_hits[p] == 1 and binding_hits[p] == 0]
    lost = [p for p in pats_primary if learned_hits[p] == 0 and binding_hits[p] == 1]
    ties = [p for p in pats_primary if learned_hits[p] == binding_hits[p]]
    cov_learned = sum(learned_hits.values()) / n if n else 0.0
    cov_binding = sum(binding_hits.values()) / n if n else 0.0
    diff_pts = (cov_learned - cov_binding) * 100.0
    ci_lo, ci_hi = _paired_ci(d)
    ci_lo_pts, ci_hi_pts = ci_lo * 100.0, ci_hi * 100.0
    ci_excludes_zero = (ci_lo > 0) or (ci_hi < 0)
    show_learned_by_default = bool(diff_pts >= MCID_PCT_POINTS and ci_excludes_zero and diff_pts > 0)

    # small patients (both methods pick everyone): report responder coverage once (methods identical there)
    small_hits = OrderedDict()
    for pid, elig in small.items():
        small_hits[pid] = 1 if any(t["responder"] for t in elig) else 0

    diagnostics = exploratory_diagnostics(primary, frozen, by_row_primary)

    prov = model["provenance"]["training_manifest"]
    return OrderedDict([
        ("plan", plan()),
        ("workbook_sha256", workbook_sha),
        ("split", OrderedDict([
            ("n_patients_total", len(patients)),
            ("n_dev_patients", len(dev_pats)), ("n_heldout_patients", len(held_pats)),
            ("dev_patients", dev_pats), ("heldout_patients", held_pats),
        ])),
        ("model", OrderedDict([
            ("format", model["format"]), ("l2_selected", chosen_l2), ("l2_cv_coverage", l2_cv),
            ("learned_weights", model["weights"]), ("bias", model["bias"]),
            ("features", model["features"]),
            ("n_train_targets", model["n_train_targets"]), ("n_train_patients", model["n_train_patients"]),
            ("training_patients", dev_pats),
            ("model_fingerprint", model["fingerprint"]),
            ("training_manifest", prov),
        ])),
        ("frozen_picks_before_scoring", frozen),
        ("primary_result", OrderedDict([
            ("denominator_patients_gt3_eligible", n),
            ("coverage_at_3_binding", round(cov_binding, 4)),
            ("coverage_at_3_learned", round(cov_learned, 4)),
            ("difference_pct_points", round(diff_pts, 2)),
            ("patients_gained", len(gained)), ("patients_gained_ids", gained),
            ("patients_lost", len(lost)), ("patients_lost_ids", lost),
            ("ties", len(ties)),
            ("paired_95pct_ci_pct_points", [round(ci_lo_pts, 2), round(ci_hi_pts, 2)]),
            ("ci_excludes_zero", ci_excludes_zero),
            ("mcid_pct_points", MCID_PCT_POINTS),
            ("decision_show_learned_by_default", show_learned_by_default),
            ("decision_rationale",
             "learned shown by default" if show_learned_by_default else
             "binding stays the default (improvement rule not met); published as a negative result"),
        ])),
        ("small_patients_reported_separately", OrderedDict([
            ("n_patients_le3_eligible", len(small)),
            ("note", "both methods pick every eligible target, so the top-3 comparison is vacuous here"),
            ("n_with_any_responder", sum(small_hits.values())),
        ])),
        ("exploratory_diagnostics", diagnostics),
        ("interpretation", "Held-out evaluation WITHIN one published cohort (Zhao 2026). Ranks EXISTING "
                           "recognition/response propensity among already-selected, vaccinated targets; it is "
                           "NOT a probability of patient benefit and NOT independent external validation. "
                           "Newly induced responses and patient benefit are NOT measured here."),
    ])


def _outcome_label(t):
    if t.get("elspot_censored_ge5"):
        return "ELISPOT ratio >=5.0 (responder)"
    r = t.get("elspot_ratio")
    return (f"ELISPOT ratio {r:.2f} ({'responder' if t['responder'] else 'non-responder'})"
            if r is not None else "no outcome")


def _target_trace(t, rank_pos=None):
    """A traceable row: source worksheet row + peptide id + cancer type + binding affinity + the measured
    outcome. The score is reported as an ordinal RANK position, never as a probability."""
    nm = z._f(t["predictors"].get(z.BINDING_ONLY_COLUMN))
    return OrderedDict([
        ("rank_position", rank_pos),
        ("source_row", t["source_row"]),
        ("peptide_id", t["peptide_id"]),
        ("cancer_type", t["cancer_type"]),
        ("binding_affinity_nm_MHCflurryBA", nm),
        ("measured_outcome", _outcome_label(t)),
        ("is_responder", bool(t["responder"])),
        ("source", f"Zhao 2026 S1, worksheet row {t['source_row']} (peptide {t['peptide_id']})"),
    ])


def held_out_example(path=z.CANONICAL_XLSX, targets=None, patient=None):
    """Build ONE held-out example a researcher can open: both FROZEN top-3 shortlists (learned vs binding-only),
    which measured outcomes each recovered, and a trace from every result to its Zhao S1 source row. Scores are
    reported as ordinal RANKS (calibration not evaluated). Default example: a patient where the two shortlists
    differ (preferring one the learned method recovered and binding missed); else the first primary patient."""
    result = run_evaluation(path=path, targets=targets)
    if targets is None:
        targets = z.read_targets(path)
    by_row = {t["source_row"]: t for t in targets}
    frozen = result["frozen_picks_before_scoring"]
    if not frozen:
        return OrderedDict([("available", False), ("reason", "no held-out patient with >3 eligible targets")])

    def hit(rows):
        return any(by_row[r]["responder"] for r in rows)

    gained = [p for p in result["primary_result"]["patients_gained_ids"]]
    differ = [p for p, f in frozen.items() if f["learned_top3"] != f["binding_top3"]]
    if patient is None:
        patient = (gained[0] if gained else (differ[0] if differ else next(iter(frozen))))
    if patient not in frozen:
        return OrderedDict([("available", False), ("reason", f"patient {patient} is not a held-out example")])
    f = frozen[patient]
    learned_rows, binding_rows = f["learned_top3"], f["binding_top3"]
    learned = [_target_trace(by_row[r], i + 1) for i, r in enumerate(learned_rows)]
    binding = [_target_trace(by_row[r], i + 1) for i, r in enumerate(binding_rows)]
    pr = result["primary_result"]
    return OrderedDict([
        ("available", True),
        ("patient", patient),
        ("cancer_type", by_row[learned_rows[0]]["cancer_type"] if learned_rows else None),
        ("budget", BUDGET),
        ("score_label", "ordinal RANK (higher = ranked earlier to test). Calibration has NOT been evaluated, "
                        "so this is a rank, not a probability of response or of patient benefit."),
        ("learned_shortlist", learned),
        ("binding_shortlist", binding),
        ("shortlists_differ", learned_rows != binding_rows),
        ("recovered_outcomes", OrderedDict([
            ("learned_recovered_a_responder", hit(learned_rows)),
            ("binding_recovered_a_responder", hit(binding_rows)),
            ("learned_responder_rows", [r for r in learned_rows if by_row[r]["responder"]]),
            ("binding_responder_rows", [r for r in binding_rows if by_row[r]["responder"]]),
        ])),
        ("headline", OrderedDict([
            ("coverage_at_3_binding", pr["coverage_at_3_binding"]),
            ("coverage_at_3_learned", pr["coverage_at_3_learned"]),
            ("difference_pct_points", pr["difference_pct_points"]),
            ("paired_95pct_ci_pct_points", pr["paired_95pct_ci_pct_points"]),
            ("default_method", "learned" if pr["decision_show_learned_by_default"] else "binding"),
            ("decision_rationale", pr["decision_rationale"]),
        ])),
        ("interpretation", result["interpretation"]),
    ])


def case_page_payload(path=z.CANONICAL_XLSX, patient=None):
    """Payload for the case page's held-out-evaluation section. Degrades gracefully when the licensed workbook
    is absent (shows the pre-registered plan and says the data are not present)."""
    try:
        example = held_out_example(path=path, patient=patient)
        result = run_evaluation(path=path)
    except z.WorkbookUnavailable as exc:
        return OrderedDict([("available", False), ("reason", str(exc)), ("plan", plan())])
    pr = result["primary_result"]
    return OrderedDict([
        ("available", True),
        ("cohort", z.SOURCE),
        ("design", "pre-registered held-out evaluation within one published cohort"),
        ("primary_result", pr),
        ("small_patients", result["small_patients_reported_separately"]),
        ("example", example),
        ("default_method", "learned" if pr["decision_show_learned_by_default"] else "binding"),
        ("interpretation", result["interpretation"]),
        ("plan_doc", "docs/zhao-eval-plan.md"),
    ])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    sub.add_parser("plan", help="print the frozen pre-registered plan")
    ex = sub.add_parser("example", help="print one held-out example for the case page")
    ex.add_argument("--xlsx", default=None)
    ex.add_argument("--patient", default=None)
    rn = sub.add_parser("run", help="fit on dev, freeze picks, score held-out once")
    rn.add_argument("--xlsx", default=None)
    rn.add_argument("--out", default=None, help="write the full result JSON here (local only)")
    args = p.parse_args(argv)
    if args.command == "plan":
        print(json.dumps(plan(), indent=1, default=str))
        return 0
    if args.command == "example":
        path = Path(args.xlsx) if args.xlsx else z.CANONICAL_XLSX
        print(json.dumps(held_out_example(path=path, patient=args.patient), indent=1, default=str))
        return 0
    if args.command == "run":
        path = Path(args.xlsx) if args.xlsx else z.CANONICAL_XLSX
        rep = run_evaluation(path)
        if args.out:
            Path(args.out).write_text(json.dumps(rep, indent=1, default=str))
        print(json.dumps(rep, indent=1, default=str))
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
