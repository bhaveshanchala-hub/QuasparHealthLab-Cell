# Helios recognition benchmark (vaccine-benchmark-1)

**Research use only. Not a treatment recommendation.**

Does Helios, given an existing candidate list for one coded patient and a budget
of **three** tests, find at least one candidate the patient's own T cells
**already recognize** more often than the established binding-prediction method
at the same budget? Several candidates may be useful; there is no unique winner
to recover.

This benchmark scores **existing T-cell recognition** (pMHC multimer / tetramer)
and never **vaccine-induced** responses. The two are kept apart cohort by cohort
in the evidence audit.

## Files

| File | What it is |
|---|---|
| `experiments/vaccine-benchmark-1/plan.md` | Pre-registration (endpoint, pool, budget, missing-label rule, four methods, confirmed challenger/comparator, MCID, freeze procedure) — committed before any label was read. |
| `experiments/vaccine-benchmark-1/evidence-audit.md` / `.json` | Part 1: accession-linked table, one row per cohort (TESLA, IMPROVE + Kristensen/Holm/Moss, Ott, Rojas, Sahin, Keskin, Hu), existing-recognition vs vaccine-induced. |
| `experiments/vaccine-benchmark-1/evidence-audit-reproduction.md` | Independent second pass re-deriving the load-bearing counts from primary sources. |
| `experiments/vaccine-benchmark-1/picks-lock.json` | The three picks per patient per method, frozen by content hash, before reveal. |
| `experiments/vaccine-benchmark-1/evidence-weights.json` | LOPO-fitted weights for the transparent evidence model. |
| `experiments/vaccine-benchmark-1/reveal.json` | Aggregate + coded per-patient result; re-checks the frozen hash. |
| `experiments/vaccine-benchmark-1/report.md` | Full technical report + the director's answer. |
| `experiments/vaccine-benchmark-1/research-summary.md` | Plain-language public summary (favorable / null / unfavorable). |
| `experiments/vaccine-benchmark-1/blinded-request.md` | Registered two-phase blinded-cohort request for independent validation. |
| `experiments/vaccine-benchmark-1/improve-audit.md` | Part B: blinded audit of the IMPROVE cohort (70 patients) as an independent recognition benchmark — verdict **0 of 70 usable on open data**. |
| `experiments/vaccine-benchmark-1/dr-qiang-request.md` | Part C: the exact missing fields and smallest non-identifying data request (Kristensen melanoma 26) to make an independent blind run possible. |
| `src/vaccine_benchmark.py` | Engine: four methods, LOPO fit, freeze-before-reveal, paired contrast, power. |
| `src/helios_neo.py` + Neoantigens tab in `src/workspace.py` / `workspace.html` | In-app per-case explanation (Part 5). |
| `tests/test_vaccine_benchmark.py`, `tests/test_helios_neo.py` | Dependency-free tests (the licensed-data reveal test self-skips when TESLA is absent). |

## Methods

- `binding_baseline` — established comparator: top-3 by NetMHCpan binding affinity.
- `evidence_model` — transparent sign-constrained logistic on documented
  features (binding, measured affinity, tumor abundance, stability), fit
  leave-one-patient-out.
- `shortlist_selection` — **pre-registered challenger**: uncertainty-shrunk,
  redundancy-penalized greedy shortlist.
- `wrong_patient_control` — evidence model with tumor abundances swapped to a
  different patient (tests whether matching the right patient matters).

## Rules enforced in code

- A candidate never individually assayed is **UNKNOWN** — never a negative,
  never a hit.
- A pooled response is **never** attributed to an individual candidate.
- Patients kept whole; fitted models trained leave-one-patient-out.
- Picks frozen by hash before labels are revealed; the reveal re-checks the hash.

## Blind scorer (lock → verify → reveal)

`lock` is the only step that reads recognition labels: it **fits** the evidence
model on development data, **saves** the fitted model (`.data-cache/.../model.json`),
and generates each method's picks by applying that saved model to a **label-free**
candidate view (outcomes stripped), so pick generation cannot peek at a scored
patient's own outcome. It then freezes, into the committed `picks-lock.json`, the
hashes of the **picks**, the **model** and the **scoring code**, plus the coded
**patient list** and the **comparator/challenger** names.

`reveal` verifies the frozen patient list, model, comparator, picks and scoring
code against the committed lock **before reading any outcome**. A missing lock,
missing saved model/picks, or any hash mismatch **stops the command without
writing a score**. Only after every check passes does it read the held outcomes,
match them by **(patient id, candidate id)**, and score the **saved picks
directly** (not regenerated) with the three registered outcomes:

- **hit** — the shortlist contains ≥1 individually confirmed positive;
- **miss** — all picks are individually confirmed negatives;
- **indeterminate** — no confirmed positive and ≥1 pick was untested.

(`abstained` is a fourth label for an empty pick list — no confident binder.)
Regression tests in `tests/test_vaccine_benchmark.py` cover each outcome, the
(patient, candidate) matching, the model save/verify, and the missing/mismatched
-lock aborts.

## External prediction vs development labels (separated)

The development reveal (`lock`/`reveal`) reads TESLA's outcome column, but only **after** the lock verifies:
it verifies on a **feature-only** view (`load_features_only`, which never reads the `VALIDATED` column) and
reads outcomes strictly after the gate passes.

For an **independent** cohort there is a separate path that never fits and never reads a development label:

- `predict-external --features F.tsv --model model2.json` — loads a **feature-only** candidate table and an
  **already-fitted shared model** (`qhl-vaccine-benchmark-model/2`), generates each method's picks, and freezes
  them. No outcome is read anywhere.
- `reveal-external --features F.tsv --outcomes O.tsv --lock-dir DIR` — the **evaluator** step. It verifies the
  committed external lock (picks, model, scoring code, coded patient list, comparator/challenger) on the
  feature-only view; a missing or mismatched lock stops the command **without opening the outcomes file** and
  without writing a score. Only after every check passes is the **separate** outcomes file opened and the
  frozen picks scored, matched by (patient id, candidate id).

Two quantities are kept distinct in code: **affinity in nM** (TESLA; binder floor 500 nM) and **percentile
%Rank** (IMPROVE; binder floor %Rank ≤ 2). `_is_binder` routes on whichever is present, so a value of 450 is a
binder as nM but not as %Rank. The shared model (`model/2`) therefore uses a **unit-free within-patient
binding percentile** as its binding feature, and drops the two inputs absent from external cohorts
(`measured_affinity`, a methods-agreement count). A regression test confirms a bad lock aborts
`reveal-external` **before** the outcomes file is opened, and that the six-patient TESLA result is preserved.

## Running it

```bash
# licensed TESLA Table S4 goes under .data-cache/ (git-ignored, never committed)
python src/vaccine_benchmark.py lock      # freeze picks + fit LOPO weights
python src/vaccine_benchmark.py reveal    # score frozen picks against held labels
python src/vaccine_benchmark.py power     # patients needed for the registered MCID
python -m unittest tests.test_vaccine_benchmark tests.test_helios_neo

# in-app view (no licensed data; ships a synthetic coded case, accepts a pasted one)
python src/workspace.py --work-dir /tmp/ws serve --port 8765   # "Neoantigens" tab
```

## Headline result (development, TESLA, 6 patients, budget 3)

| Method | ≥1-hit rate |
|---|---|
| binding_baseline (established) | 4/6 (0.667) |
| evidence_model (transparent) | 4/6 (0.667), different patients |
| shortlist_selection (challenger) | 3/6 (0.500) |

Pre-registered challenger vs comparator: net **−1 patient** (gained 1, lost 2),
95% CI [−0.667, +0.333] spans zero, +10pp MCID not met. ~391 patients would be
needed to settle it; TESLA has 6 and is development-only. **No claim of benefit**
is made — see `blinded-request.md`.
