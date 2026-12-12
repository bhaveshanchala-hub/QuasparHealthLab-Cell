# Pre-registered held-out evaluation — Zhao 2026 ELISPOT endpoint

This plan is committed **before** any held-out outcome is revealed. The authoritative, machine-readable copy is
`src/zhao_eval.py` (`plan()` / `python src/zhao_eval.py plan`); this file is the human-readable statement. The
split is deterministic from a seed and the decision rule is fixed in code, so neither can be chosen after seeing
results.

**Question.** Within one published cohort (Zhao et al., Front. Immunol. 2026, DOI 10.3389/fimmu.2026.1829509.s001,
sheet S1), does a learned ranking of existing targets choose which candidates to test first better than a
binding-only shortlist?

**Primary endpoint.** For each held-out patient with **more than three** eligible targets, does the top-3
shortlist contain **at least one responder** (ELISPOT ratio ≥ 2)? The primary quantity is **coverage@3** — the
fraction of such patients with ≥ 1 responsive target in their top three — compared learned vs binding-only.

**Comparator (binding-only).** Rank a patient's eligible targets by strongest predicted MHC binding affinity
(MHCflurryBA, column N; lower nM = stronger). One comparator, pre-specified.

**Challenger (learned).** `qhl-vaccine-zhao-elspot-model/1`: a simple regularized (non-negative-weight) logistic
over oriented, prediction-time features only (no tumour RNA, no outcome). Preprocessing (standardization) and
the L2 strength are fit **within development patients**: L2 ∈ {0.3, 1, 3, 10} chosen by 5-fold patient-level CV
on development patients, then refit on all development patients at the choice.

**Split.** Whole-patient. Each patient (and all its repeat target rows) is entirely in development or held-out,
assigned by `sha256(SEED:patient) % 100 < 30` (SEED = 20261207). Patient **219** (orphan-uncertain grouping, see
the importer) is excluded from the primary analysis and disclosed.

**Eligibility (prediction-time only).** A target is eligible if its binding-affinity comparator value
(MHCflurryBA) is present, so both methods rank the same set. Missing model features are imputed to the
development mean. Eligibility never depends on the outcome.

**Tie handling.** Within a patient, ties in the ranking score are broken by stronger binding affinity (lower
nM), then by ascending source row. Identical for both methods.

**Improvement rule (what would justify showing the learned ranking by default).** Show the learned shortlist by
default **only if** coverage@3(learned) − coverage@3(binding) ≥ **5 percentage points** **and** the paired 95%
bootstrap interval for that difference excludes 0. Otherwise binding remains the default and the result is
published as a negative result. A negative result completes the experiment.

**Reporting.** Give the denominator (held-out patients with > 3 eligible targets), coverage@3 for each method,
the difference, patients gained, patients lost, ties, and the paired 95% interval. Patients with **three or
fewer** eligible targets are reported separately (both methods pick everyone, so the top-3 comparison is
vacuous).

**Freezing.** The model and both methods' top-3 picks per held-out patient are frozen before any outcome is read
for scoring; the held-out set is scored once.

**Literature retrieval.** Available for citations only; it carries zero weight in prediction. The evaluation
study and any overlapping report of the same cohort are excluded from retrieval during prediction.

**Interpretation.** This is a held-out evaluation **within one published cohort**, not independent external
validation. The score ranks **existing** recognition/response propensity among already-selected, vaccinated
targets; it is **not** a calibrated probability of patient benefit. Newly induced responses and patient benefit
are not measured here.
