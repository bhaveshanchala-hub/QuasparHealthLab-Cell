# Helios — model and weight verification

Seven questions about the learned components, each answered with the evidence that answers it.

The headline result this report protects: **on 80 held-out Zhao patients the learned model scored
coverage@3 0.275 against binding-only 0.250 — a gain of 2.5 points with a paired 95% CI of
\[−2.5, +7.5\], below the pre-registered +5-point bar.** Binding alone therefore remains the default
ordering everywhere in the product. Nothing in this milestone changed that record, the threshold, or
the decision.

---

## 1. Does training actually change the learned weights?

**Yes, and it is tested.** `tests/test_vaccine_weights_proof.py` and `src/zhao_diag.py` show the
weights move when the labels move: permuting the training labels produces different weights, so the fit
is reading the labels rather than returning a constant.

The diagnostics also show how little signal there is. Of the Zhao model's 8 oriented features, **5 have
a weight of exactly zero** — non-negative fitting drove them out because the data did not support the
published direction. A model with three non-zero weights is what "learning" amounts to here.

Verified this milestone: `tests/test_vaccine_weights_proof.py` 3 tests pass,
`tests/test_zhao_diag.py` 8 pass.

## 2. Can held-out outcomes influence the weights?

**No, and the mechanism is verifiable rather than promised.**

| Safeguard | Where | Verified |
|---|---|---|
| Outcomes stripped from the view that generates picks | `vaccine_benchmark.blind_view`, `EXT_SEALED_COLUMNS`, `zhao2026.encode_row_features` | `test_zhao2026.py`, `test_vaccine_benchmark.py` — pass |
| Picks, model **and scoring-code source** hashed into a committed lock before any outcome is read | `vaccine_benchmark.freeze_picks` / `verify_lock`; `experiments/vaccine-benchmark-1/picks-lock.json` | the committed `scoring_code_sha256` still matches the current source |
| Reveal refuses to score if any hash fails | `command_reveal` returns 3 and writes nothing | `test_vaccine_benchmark.py` — pass |
| Immutability under flipped outcomes | flipping all 80 held-out patients' outcomes changes zero selections | `test_zhao_eval.py` — pass |
| Record tamper and staleness detection | `zhao_record.record_fingerprint`, `verify_against_inputs` | `test_zhao_record.py` — pass |
| Placeholder models rejected even at the canonical path | `vaccine_case.verify_genuine_model` | `test_vaccine_case.py` — pass |

**A defect found and fixed in this milestone.** `freeze_picks()` wrote to the real frozen directory
whenever it was called without an output directory, and two callers did exactly that: the synthetic
demo command (`command_demo`) and one unit test. Running the demo — or the test suite — on a machine
holding the genuine TESLA cache silently replaced the frozen `picks-manifest.json` and `model.json`
with synthetic-fixture content. The committed lock still detected the mismatch, so no wrong result
could ever be scored, but the freeze itself was destroyed.

Reproduced as failing tests first (`FrozenArtifactsStayFrozen` in `tests/test_vaccine_benchmark.py`),
then fixed three ways: `freeze_picks` takes an explicit `out_dir`, refuses to overwrite a freeze whose
hashes are already committed unless `allow_overwrite=True`, and the demo now freezes into
`.data-cache/vaccine-benchmark-1/demo/`. The suite no longer touches the frozen artifacts — verified by
tracing every write during a full run.

Consequence to state plainly: in **this** container the local TESLA freeze was already overwritten
before the fix, and the licensed TESLA workbook is not present, so it cannot be refit here. The
committed lock, `reveal.json` and `reveal-rag.json` preserve the result; the local artifacts do not.
Anyone re-verifying the TESLA freeze needs the licensed table and a fresh `lock` run.

## 3. Are the weights reproducible?

**Yes, to numerical noise, where the data are present.** Two independent Zhao runs agreed to 2.8e-17 on
every weight and exactly on the split, the picks and the chosen L2. The fit is a deterministic
projected-gradient solve with a fixed iteration count and no random initialisation, and the L2 is
chosen by 5-fold patient-grouped cross-validation inside the development split only.

What is **not** reproducible from a clean clone: any of it. Every genuine weight derives from licensed
patient-level data that is not redistributable, so a clean clone reproduces the code, the plans, the
locks and the reveals — not the weights.

## 4. Does the product actually use the artifact it claims to?

**Now yes, and visibly.** Three findings:

1. **Before this milestone, Studio ordered targets by a client-side sort of the supplied binding value**
   while the server was already computing the learned shortlist and sending it in the same response,
   unread. The table and the engine could disagree, and nothing on screen said which method had
   produced the order. Reproduced in `tests/test_studio_ranking.py` (16 tests, all failing first), then
   fixed: `qhl_studio.ordering()` calls `vaccine_benchmark.binding_scores`, `_is_binder` and
   `ranked_pick` directly, so the table cannot drift from the engine. Verified over 8 input shapes by
   `src/studio_eval.py` — 8/8 match.
2. **The learned model is now shown, not hidden.** Studio states in plain words which method produced
   the order, what the binder threshold is, that no learned model contributed to it, and — where a
   verified artifact exists — a side-by-side of binding-only versus model top-3, with the negative
   held-out result quoted next to it.
3. **Provenance is checked before use.** `real_model_diagnosis()` returns `verified`, `absent` or
   `rejected: …`, and Studio prints whichever applies. A synthetic case never offers the real model; a
   coded case never offers the synthetic demonstration model. Both are pinned by tests.

One gap remains: `qhl-vaccine-benchmark-model/2`, the artifact the product compares against, has **no
committed freeze of its own**. Its weights exist only inside `reveal-rag.json.product_model` and the
git-ignored `shared-model.json`. A reader can see what it was, but there is no standalone lock for it.

## 5. How did each model perform against its baseline?

| Model | Baseline | Result | Verdict |
|---|---|---|---|
| Zhao ELISPOT model | binding only | 0.275 vs 0.250, +2.5 pts, CI \[−2.5, +7.5\] | **below the pre-registered bar; binding stays default** |
| TESLA `shortlist_selection` (pre-registered challenger) | binding only | 0.5 vs 0.667, CI \[−0.667, +0.333\] | **lost** |
| TESLA `shared_model` (not the registered challenger) | binding only | 0.833 vs 0.667 on 6 patients | exploratory; 391 patients needed for power |
| Retrieval as a ranking feature | shared model | 0 of 6 shortlists changed, Δ 0.0 CI \[0, 0\] | no effect |
| Evidence library 1 ranker | keyword | 41/63 vs 40/63 | no meaningful gain |
| Vaccine KB ranker | keyword | 1.000 vs 1.000 on 8 test questions | tied, and too small to separate |

Context that keeps the Zhao number honest: 53 of those 80 patients had **no** responsive target at all,
and uniform-random selection would score 0.2479. Both methods are therefore sitting at chance. The
right reading is not "the model is slightly better" but "neither method distinguishes responders in
this cohort".

**A reporting inconsistency, corrected.** `docs/vaccine-case.md` and `docs/decision-metric.md` headline
"5/6 vs 4/6" for TESLA. That is the `shared_model` figure, not the pre-registered challenger, which
lost. `docs/capability-matrix.md` reports the registered result. The registered result is the one that
counts, and §5 above now states both.

## 6. Was calibration evaluated?

**No. Nowhere, for any learned component in this repository.** No Brier score, no expected calibration
error, no reliability curve, no isotonic or Platt scaling exists in the code. A search across `src`,
`docs`, `experiments` and `tests` finds the words only inside third-party claim text in the evidence
library.

That is defensible only because the scores are used as **ordinal ranks**, never as probabilities, and
the code says so at the point of use (`zhao_eval.py`, `vaccine_case.py`). Helios shows no probability
to a researcher anywhere.

The nearest thing that does exist is an **order-reliability** table for helios-shortlist-2 (a
drug-response model, not a vaccine one): the share of pairs measured in the predicted order was
0.725 / 0.924 / 0.970 / 0.986 at separation z below 0.5, 0.5–1, 1–2 and 2 or more. That is ordering
reliability, not probability calibration, and it belongs to another track.

If any Helios model is ever to express confidence as a number, calibration has to be evaluated first.
It has not been, and no number in the product implies otherwise.

## 7. What independent validation is still necessary?

Everything that matters.

1. **A prospective or independent cohort for the vaccine ranking.** The Zhao evaluation is
   retrospective on one licensed supplement; TESLA has 6 patients where ~391 are needed for power. No
   qualifying independent cohort has been found.
2. **Human-verified literature accuracy.** Every accuracy figure for the claim libraries is the
   repository's own automated re-read. No domain expert has checked a single claim against its source
   paper. The 40-question expert pilot is designed and unrun, and the key policy requires human keys
   that do not exist.
3. **A scored benchmark for evidence library 2** — the library Studio actually searches. It has never
   been scored as a whole; the quoted 95.2% hit@1 comes from library 1's 63-question held-out set, a
   smaller and different corpus.
4. **Researcher evaluation of the product.** No researcher has used this build. Time to review a case,
   accuracy achieved, and any improvement over a manual workflow are unmeasured.
5. **A standalone freeze for `model/2`** so the artifact the product compares against can be verified
   on its own.

---

## Integrity rules that held through this milestone

- The Zhao numbers, the +5-point bar and the decision to keep binding as the default are unchanged.
- `BINDER_FLOOR_NM = 500.0` and `BINDER_FLOOR_RANK = 2.0` are unchanged; the mixed-scale guard added
  this milestone refuses to compare the two quantities rather than adjusting either threshold.
- No sealed evaluation data was read, and no metric was tuned against one.
- No probability was invented. No researcher result was invented.
- Every new measurement in `experiments/studio-usability-1/result.json` is a property of the software,
  reproducible with `python src/studio_eval.py run`.
