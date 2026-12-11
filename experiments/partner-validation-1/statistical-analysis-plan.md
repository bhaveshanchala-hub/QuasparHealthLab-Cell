# Statistical analysis plan: partner validation 1

**Status:** draft for the partner to review. The plan becomes binding when the SHA-256 of `sap.json` is written
into the prediction lock record. After that, `src/partner_study.py score` refuses to run if `sap.json` has
changed. This page explains `sap.json`; if the two ever differ, `sap.json` governs.

## 1. Question

Take tumour models from donors that Helios has never seen. Does choosing 3 of a laboratory's 10 planned
compounds from each model's untreated RNA give a stronger measured response at about 0.625 µM than choosing
from compound and dose alone?

**Why this question.** It is the one lead from Helios's development work that is worth testing blind. In
cell-pick-1, at PRISM dose code 2 (~0.625 µM), RNA-guided picks beat drug-and-dose picks by
−0.0070 log2FC [−0.0126, −0.0012] across 66 development donor groups. That result has three weaknesses:

- It was a registered *sensitivity* analysis, not the primary one.
- At the registered primary dose (~10 µM) the difference was −0.0027 [−0.0107, +0.0057].
- Five methods were compared at that dose.

The partner study tests the single frozen expression model, unchanged. See `docs/capability-matrix.md` §4.

## 2. Frozen model

- Bundle `qhl-cell-pick-model/1`.
- `arrays.npz` SHA-256 `35f95bdb…a182`; gene list SHA-256 `30129d78…3ca0`.
- Fit on 263 PRISM 19Q4 / DepMap 24Q4 training donor groups.
- `predict` refuses any other bundle. Nothing is refit on partner data.
- Absent genes are filled with the training median, exactly as the fit did. Profiles must therefore cover at
  least 90% of the model's 19,193 genes.

## 3. Population and unit of analysis

**Eligible models** must meet all of the following:

- A donor not in DepMap/PRISM (`overlaps_training_donors = no`; contradictory statements within a donor
  group exclude the group).
- An untreated bulk RNA profile.
- At least 10 compounds that the model supports at 0.625 µM ± 10%, each with at least 2 replicate wells.

If a model has more than 10 such compounds, the 10 are fixed by hash before any outcome exists.

**Unit of analysis:** the donor group. All models from one donor are averaged first.

## 4. Methods compared

All four methods pick 3 compounds from the same 10:

| Method | What it uses | Role |
|---|---|---|
| RNA | frozen model, the model's own profile | the method under test |
| Drug-and-dose | compound-and-dose training median, no cell information | comparator |
| Constant profile | frozen model, one shared average profile for every model | falsification control: is it the *cell* or just the model? |
| Wrong donor | frozen model, another donor's profile (fixed derangement) | falsification control: is it *this* donor's profile? |

## 5. Outcome

`tumour_response.csv` gives `log2_fold_change`: log2(treated / vehicle) for the same model on the same plate,
taken as the median over replicate wells.

- QC (`qc_pass`) is decided by the laboratory before release, never after seeing predictions.
- A model is scored only if all 10 of its compounds have a QC-passing outcome. That way every method is scored
  on the same compounds. Excluded models are counted and reported.

## 6. Primary analysis

For each donor group: mean log2FC of the RNA picks minus mean log2FC of the drug-and-dose picks. Report the
mean over donor groups with a two-sided 95% t interval, and also the 90% interval for equivalence.

Decision, applied in this order:

1. Fewer than 20 scored donor groups: **pilot only**. Estimates are reported; there is no conclusion.
2. 95% upper bound < 0, and both falsification contrasts also have upper bound < 0: **RNA-guided picking is
   better**.
   - If the point estimate is above −0.05, the result is labelled "statistically better but smaller than the
     minimum difference a laboratory would act on".
3. 95% upper bound < 0, but a control does not exclude 0: **picks differ, but the benefit is not shown to come
   from the donor's own profile**.
4. 90% interval inside (−0.05, +0.05): **no practically meaningful benefit**.
5. 95% lower bound > 0: **RNA-guided picking is worse**.
6. Otherwise: **inconclusive**. The result also states the smallest benefit detectable at the observed SD.

## 7. Secondary analyses

Secondary results are labelled secondary and reported with unadjusted intervals.

**Scored by `partner_study.py` today:**

- Both falsification contrasts.
- Share of donor groups with at least one active pick (log2FC ≤ −1), per method.
- Regret against the measured best 3, per method.
- Counts of negative, positive and identical donor differences, for a sign test.
- Smallest benefit detectable at the observed SD.

**Pre-specified but not yet implemented.** Each must be implemented and committed before any outcome is
released:

- The same analysis at 10 µM if the panel includes it. This needs a second, separately locked prediction.
- A sensitivity analysis excluding exposures more than 24 h from 120 h.
- Descriptive results by lineage and by model type.

## 8. Outcome domains kept apart

| Domain | Treatment in this study |
|---|---|
| Tumour-cell response | this plan |
| Immune recognition (`immune_recognition.csv`) | an optional, separate sub-study that needs its own plan before release; never pooled with tumour-cell response |
| Retrospective observations | analysed only as a labelled retrospective replay; never counted as evidence for §6 |
| Clinical outcomes | not requested; the checker refuses them in every file |

## 9. What this study cannot show

- It cannot show patient benefit. The outcomes are in vitro responses of tumour models.
- It cannot confirm the retrospective effect size of 0.007, which would need hundreds of donor groups. It
  tests whether the benefit is large enough to matter.
- It does not cover blood cancers or other compounds, doses or exposures without a new plan.
