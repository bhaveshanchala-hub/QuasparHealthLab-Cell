# blind-reveal-1: two evaluations on MIX-Seq, locked before one reveal

This study is registered separately from
[blind-comparison-1](blind-comparison.md). That study's conversion from
expression to cycling fraction failed twice, and the result is recorded as
final (`experiments/blind-comparison-1/conversion-final.json`). Nothing here
changes its records. Research use only. Nothing here is a treatment
recommendation.

**State.** Locked, opened and revealed once, for evaluation 1 only. The
shared gene-score endpoint **failed its registered feasibility check** (one of
four criteria; see "Development result and feasibility"), so evaluation 2 was
dropped as the plan requires and CellGemma was not run. No GPU was rented.

## Result of the reveal (evaluation 1, cycling fraction)

Lock sha256 `4f98e810…` (commit `028157c`), opening receipt sha256
`6b85c368…` (commit `e06885c`), one start, no interruption. Records:
`result-cycling.json`, `result-cycling-table.csv`, `reveal-attempts.jsonl`.

**QHL did not beat zero change.** Errors are in percentage points (pp); lower
is better.

| Cases | Answered | QHL error | Zero-change error | QHL − zero (95% interval) | QHL within 10 pp | Zero within 10 pp |
| --- | --- | --- | --- | --- | --- | --- |
| All 318 | 246 (77.4%) | 18.97 | 18.86 | +0.11 (−0.22 to +0.29) | 50.0% (123) | 50.0% (123) |
| New scaffold and new donor, 216 | 164 (75.9%) | 21.54 | 21.46 | +0.09 (−0.31 to +0.31) | 43.9% (72) | 43.9% (72) |
| Mixed, 99 | 79 (79.8%) | 13.50 | 13.36 | +0.14 (−0.42 to +0.35) | 62.0% (49) | 62.0% (49) |
| Familiar components, 3 | 3 | 21.92 | 21.80 | +0.12 (−0.53 to +0.44) | 2 of 3 | 2 of 3 |

Both errors are on the cases QHL answered. The intervals for each error alone
are wide (QHL 9.70 to 28.78, zero change 9.65 to 28.63 on the 246), because
drugs differ a great deal. Per-drug means give the same picture (18.75 against
18.76). QHL's answers are one small constant per dose (−1.02 to +0.60 pp),
while the measured changes had a median of −6.6 pp and a mean absolute size of
16.8 pp. QHL was closer than zero on 86 cases and farther on 160. Two cases
crossed the 10 pp tolerance, one in each direction.

**The 72 abstentions**, scored with zero change only:

| Reason | Cases | Drugs | Mean measured change | Zero-change error | Within 10 pp |
| --- | --- | --- | --- | --- | --- |
| Drug unlike any training drug | 32 | AZD5991 | +0.98 | 2.76 | 31 |
| Cell profile unlike any training line | 31 | 9 drugs | −13.52 | 14.73 | 20 |
| Dose outside the trained range | 9 | Everolimus, 10 µM | −17.02 | 17.02 | 3 |
| All abstained | 72 | | | 9.70 | 54 (75.0%) |

Zero change on all 318 cases: 16.79 pp, 55.7% within 10 pp. Of the 216 cases
with a new scaffold and a new donor, 52 were abstained: 32 for the drug and 20
for the cells.

**Ordering two cell lines.** 5,503 pairs share a drug, dose and experiment;
2,074 respond differently. QHL ordered none of them: it gives one value per
dose, so every pair it answered is a tie.

| | Correct | Wrong | Tied | Not answered |
| --- | --- | --- | --- | --- |
| QHL, pairs that respond differently (2,074) | 0 | 0 | 1,717 | 357 |
| QHL, all pairs (5,503) | 0 | 0 | 4,063 | 1,440 |
| Zero change, pairs that respond differently | 0 | 0 | 2,074 | 0 |

**Post hoc, not registered: the scale of the measurement**
(`posthoc-1.json`, `python src/blind_reveal_posthoc.py`). The frozen cycling
rule calls a median of 90% of MIX-Seq vehicle cells cycling (middle half 77%
to 96%; 12 of 118 vehicle arms at exactly 100%). In the Tahoe-100M lines it
was built on, the median is 34% and the highest is 76%. The platforms and
protocols differ, and the rule's thresholds were set on Tahoe-100M. An arm
near 100% can only go down: 19% of measured changes are increases. So the
size of the MIX-Seq changes is not on the scale the model was trained on.
This does not change the registered comparison. It means the result shows
that the locked predictions do not transfer to this measurement, and it
cannot separate a model failure from a mismatch in the measurement rule.

## Implementation changes before the lock (addendum 1)

The cases, QHL's carried-forward predictions and abstentions, the zero-change
comparison, the outcome, the metrics, the 10 pp tolerance, the strata, the
bootstrap and the ordering rule are exactly as registered. What changed is
how the reveal runs. The changes were written to
`experiments/blind-reveal-1/addendum-1.json` before the lock:

- **Cycling only.** With evaluation 2 dropped, the reveal computes no gene
  score: no universe mapping, pseudobulk or per-cell bootstrap is made, and
  only `result-cycling.json` and `result-cycling-table.csv` are written.
- **Opening receipt.** `python src/blind_reveal.py open` writes
  `opening.json` once (exclusive create, flushed to disk). It holds the
  sha256 of the pushed lock, the commit that holds it, the evaluation opened
  and the one dropped. It is committed and pushed. `reveal` reads nothing
  unless the lock and the receipt are both pushed and the receipt names the
  current lock.
- **Recovery.** If a run stops after the receipt and before a result exists,
  `reveal` can be started again. The receipt is never rewritten. Every start
  and the completion are appended to `reveal-attempts.jsonl`, and the result
  records the receipt's sha256, its original time and the number of
  interrupted starts. Once a result exists, `reveal` refuses.
- **Atomic results, untouched lock.** Each table and result is written to a
  temporary file and renamed, the result last. `lock.json` is not edited
  after the reveal, so its sha256 stays the one the receipt and result name.
- **Lock contents.** The lock lists the evaluation it covers, and the sha256
  of the addendum, the feasibility record and the dropped evaluation's
  development and checkpoint records.

## Development result and feasibility

The Tahoe-100M development stream read all 3,388 files (331.5 GB). The
resulting 28,302 rows are the rows of cycle-response-1: the cycling change
recomputed from this stream matches the frozen one exactly (largest
difference 0.0 pp). Records: `gene-score/feasibility.json`,
`gene-score/development.json`, `gene-score/checkpoint.json`.

**Feasibility: not feasible under the registered criteria.**

| Criterion | Bar | Value | Passes |
| --- | --- | --- | --- |
| Signature genes in U | ≥ 90% each | S 95.3%, G2/M 98.1% | yes |
| Control genes in U | ≥ 80% each | S 82.4%, G2/M 86.2% | yes |
| Split-half reliability on Tahoe development rows | ≥ 0.80 | 0.871 (half correlation 0.772) | yes |
| Projected MIX-Seq counting SD ÷ Tahoe signal SD | ≤ 0.50 | 1.42 (1.98 ÷ 1.39 points) | **no** |

The score is reliable in Tahoe, where a row has hundreds of treated cells and
about a thousand vehicle cells: the mean counting SD is 0.49 points against a
signal SD of 1.39 points. MIX-Seq cases have a median of 103 treated and 82
vehicle cells. At those counts the projected counting SD is 1.98 points at
the median (0.92 at best), larger than the signal the score showed in Tahoe.
No case meets the bar, and 15 of 318 have projected noise at or below the
signal. About 720 cells per arm would be needed. The projection uses Tahoe's
per-cell variance. MIX-Seq may be less noisy per cell; that is not verified
and cannot be without reading MIX-Seq.

**QHL development result (`qhl-cycle-score-1`), out of fold, score points.**
Each prediction has its scaffold fold and its donor fold unseen. Lower is
better.

| Candidate | Treatment-macro error | Row error (95% interval) |
| --- | --- | --- |
| Zero change | 1.056 | 1.042 (0.927 to 1.160) |
| **Dose mean (selected)** | **1.037** | 1.026 (0.909 to 1.151) |
| Structure + dose | 1.041 | 1.030 (0.915 to 1.152) |
| Structure + expression | 1.089 | 1.080 (0.965 to 1.207) |
| Gradient boosting | 1.129 | 1.131 (1.011 to 1.261) |

The selected model is the average change at each dose, as it was for cycling
fraction. It beats zero change by 0.016 points (95% interval 0.001 to 0.032),
about 1.5%. The counting floor on these rows is 0.39 points, so most of the
error is real variation that no candidate predicted for an unseen scaffold
and donor. The models that use drug structure or the cell profile did not
beat the dose mean. The score change tracks the cycling change (Pearson 0.82
across rows). The frozen checkpoint (sha256 `ad9cb7cd…`) stays local.

## The cases

The same 318 MIX-Seq cases as blind-comparison-1: 11 drugs, 99 cell lines from
98 donors, 24-hour exposure, one dose per drug. The case list's sha256 is in
the plan. Each system gets only what exists before treatment: the drug name and
structure, the dose, the 24-hour exposure, and the line's untreated DepMap 24Q4
profile.

## Evaluation 1: the QHL model we already have, on cycling fraction

- **Model.** cycle-response-1, unchanged. Its locked predictions and
  abstentions are copied byte for byte into
  `experiments/blind-reveal-1/cycling/` (sha256 `0cd22a48…`). There are 246
  answers and 72 abstentions: 32 for the drug, 31 for the cells and 9 for the
  dose.
- **Outcome.** 100 × (treated cycling fraction − same-experiment DMSO cycling
  fraction), in percentage points (pp), by the frozen tahoe-cell-state-1 rule
  on MIX-Seq counts. A case measured in more than one experiment takes the
  mean of its experiments.
- **Compared with** zero change.
- **Reported.** Average absolute error on the cases QHL answered, for QHL and
  for zero change on the same cases, with their paired difference. Each error
  is a case mean and a mean of per-drug means, with a 95% interval from a
  two-way cluster bootstrap over drugs and cell lines (2,000 draws). Also the
  share within the already specified 10 pp tolerance, the fraction of the 318
  cases answered, zero change on all 318, and each QHL stratum, with
  **new_scaffold_and_new_donor (216 cases)** shown separately.

## Evaluation 2: one gene-expression question for both systems

**Endpoint.** The 24-hour treated-minus-vehicle change in one fixed cell-cycle
score. It is frozen in `experiments/blind-reveal-1/gene-score.json` from gene
lists alone:

| | |
| --- | --- |
| Universe U | 17,613 genes: the CellGemma tahoe decoder genes with exactly one Tahoe-100M token and exactly one MIX-Seq row. A signature gene renamed since 2016 may match its old symbol. |
| Cycle genes | 94 (S 41 of 43, G2/M 53 of 54) |
| Control genes | 2,950 of the frozen tahoe-cell-state-1 controls (S 1,414 of 1,717, G2/M 1,767 of 2,049), minus cycle genes |
| Normalization | x = log1p(1,543 × v / Σ_U v): the decoder's own scale |
| Score | mean x over the cycle genes − mean x over the control genes |
| Change | (score of treated − score of vehicle) × 100, in **score points** |

A measured arm is the pseudobulk of a cell line's QC-passing cells. For
CellGemma, the decoded prediction and the DepMap-based baseline are both
mapped to U (expm1, restrict, renormalize) and scored the same way.

The coverage thresholds below were set knowing the approximate gene-list
coverage from blind-comparison-1's metadata. No expression value was known
when they were set.

**Predictors.**

| Name | What it is |
| --- | --- |
| `qhl-cycle-score-1` | A separately named QHL predictor of the score change. It is trained on the same 28,302 Tahoe-100M development rows that trained cycle-response-1 (1,000 wells, 290 drugs, 29 cell lines); only the endpoint differs. Five candidates (zero change, dose mean, structure + dose, structure + expression, gradient boosting) run out of fold over the 5 × 5 scaffold and donor folds. The lowest out-of-fold treatment-macro error is selected and refitted on every row. Abstention follows cycle-response's rule with its own thresholds. |
| CellGemma | `google/cellgemma-e4b`, pinned, tahoe decoder. Uses the same locked prompts (sha256 `bf94587d…`), three samples per case, and answers when at least two finish. Training overlap with MIX-Seq is **unknown** for 295 cases (23 have familiar components). |
| Reference only | The score change of the decoder's mean shift alone (no generation), on CPU |
| Zero change | 0 everywhere |

**Feasibility, decided before any prediction is locked.** Signature genes ≥ 90%
and control genes ≥ 80% present in U. The split-half reliability of the
Tahoe-100M development score change must be ≥ 0.80. The projected MIX-Seq
counting noise, at each case's cell counts, must be at most half the Tahoe
signal SD. If any criterion fails, evaluation 2 is dropped, CellGemma is not
run, and evaluation 1 is revealed alone.

**Reported.** Average absolute error in score points on each model's own
answered cases and on the cases both QHL and CellGemma answered, with paired
differences and bootstrap intervals. Also the fraction answered and each
stratum. No tolerance is set: none was specified for this unit.

## Ordering two cell lines

Pairs are cell lines given the same drug at the same dose in the same MIX-Seq
experiment. A pair "responds differently" when its measured difference is at
least twice its standard error. For cycling, that is the counting standard
error. For the gene score, it comes from a per-cell bootstrap of each arm's
pseudobulk (200 draws). Each model gets correct, wrong, tied and not answered
counts. Ties are predictions within 0.01 pp or 0.001 points. QHL's locked
cycling predictions are one value per dose, so all of its cycling pairs are
ties, and that is reported as it is.

## Order of work

| Step | Command | Reads |
| --- | --- | --- |
| Register | `python src/blind_reveal.py register` | gene lists, the locked blind-comparison-1 files |
| Stream | `python src/blind_reveal.py stream` | Tahoe-100M development wells (refuses unless the plan is pushed) |
| Develop | `python src/blind_reveal.py develop` | the streamed development parts |
| Predict | `python src/blind_reveal.py predict` | the frozen checkpoint, DepMap profiles, the decoder files |
| CellGemma | `src/cellgemma_run.py` on a rented GPU, **only after approval** | the locked prompts and pinned weights |
| Import | `python src/blind_reveal.py cellgemma-import generations.jsonl` | the generated text |
| Lock | `python src/blind_reveal.py lock` | every prediction file |
| Open | `python src/blind_reveal.py open` | the pushed lock; writes the receipt once |
| Reveal, once | `python src/blind_reveal.py reveal` | **MIX-Seq expression, for the first time** |

`reveal` opens matrices only through `blind_mixseq.open_matrix` with this
study's lock, which refuses until the lock is complete. It also refuses unless
the lock and the opening receipt are pushed and unchanged, and it refuses
once a result exists. The cycling result goes to `result-cycling.json` and
`result-cycling-table.csv`: one row per case with drug, dose, cell line, the
prediction or the abstention reason, the measured value and the absolute
error. Had evaluation 2 run, its result would have gone to separate files.

## Tests

`python tests/test_blind_reveal.py` runs on synthetic data only. It covers the
gene universe with aliases and duplicates, the score's invariance to library
size, the Tahoe reducer against a direct pseudobulk, halves and vehicle pools,
the feasibility criteria, both evaluations with ties and abstentions, the
MIX-Seq arm measurement and its bootstrap, the cycling-only path, the
write-once receipt, an interrupted run and its recovery, the sealing, and the
consistency of the committed records.
