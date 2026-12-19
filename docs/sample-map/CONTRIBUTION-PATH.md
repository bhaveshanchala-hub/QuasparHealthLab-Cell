# A future contribution path for multi-specimen records

**Status: not built. Nothing in the Sample Map contributes to any model.** The view stores comparisons in
a local folder, sends nothing anywhere and trains nothing. No learned weights, benchmark records or
evaluation results were touched when it was added.

This document describes what would have to be true before records of the kind the Sample Map displays
could inform a Helios model. It is a set of conditions, not a plan with dates. Each condition is a gate:
if it is not met, the path stops there.

## What is never evidence

A researcher's selections, baselines, drafts, saved comparisons, exports, clicks, searches, time spent
and anything else they do in the view are **not** evidence that a target worked, was a good choice or was
a bad one. They describe what a person looked at. They are never used as labels, as weights, as a ranking
signal or as a proxy outcome, and the view does not record them beyond the comparisons a researcher
chooses to save locally.

The same holds for map contents that are not measurements: a target being present in a file, being
selected often, or having a row in many specimens says nothing about its biology.

## Conditions

### 1. Explicit permission, per record set

- Contribution is a separate, deliberate act by someone entitled to give it. It is never a default, never
  bundled with using the view, and never inferred from an upload.
- Permission names the records, the purpose (evaluation only, or training), the retention period and how
  to withdraw. Withdrawal removes the records from future use and is recorded.
- The existing Helios contribution workflow, with its restricted store and operator review, is the only
  route. The Sample Map gains no route of its own.
- Records are coded before they leave the contributor. No raw sequence files, clinical notes or
  identifiers.

### 2. Outcomes that were measured independently

- A label has to be a measured outcome from an assay that was run without knowledge of any Helios output
  for that patient, with its protocol, threshold and time point documented.
- The outcome has to be specific to what it is used to label: a specimen-level outcome for a
  specimen-level question, a patient-level outcome for a patient-level one. A patient-level result is
  never copied onto specimens to make more rows.
- Records in which the outcome could have been influenced by the selection it would be used to judge are
  excluded.

### 3. Negative and unknown stay distinct

- The ten states of the view are carried through unchanged. Pooled, conflicting, withheld, not tested,
  failed quality control, source not stated, unreported and missing are never collapsed into "negative",
  never imputed and never dropped silently.
- Any analysis reports how many records were in each state and what was done with them. A model that
  needs binary labels uses explicit positives and explicit negatives only, and reports the remainder as
  unused.
- A withheld record stays withheld from training exactly as it is from display.

### 4. Whole-patient evaluation splits

- All specimens, time points and targets of one patient fall on the same side of every split. Specimens of
  one patient are strongly related, and splitting them would let a model score well by recognising the
  patient.
- Patient identity for this purpose comes from a reviewed crosswalk, not from matching code strings.
- The split is fixed and committed before any fitting.

### 5. Site-level holdout where feasible

- Where records come from more than one contributing site, at least one whole site is held out, so that
  the estimate reflects a site the model has not seen.
- Where there is only one site, this is stated in the result, and the result is described as
  within-site.

### 6. A frozen comparison to the existing baseline

- The analysis plan, the metric, the smallest difference that would matter, the decision rule and the
  baseline are committed before outcomes are read.
- The comparison is against the existing frozen baseline, scored on the same held-out patients, with an
  interval. The baseline and all current learned weights stay as they are.
- The historical benchmark is not re-scored, re-split or extended with these records. New records form a
  new, separately named evaluation.
- A negative or inconclusive result is reported as such and kept. Earlier results, including negative
  ones, remain in the record unchanged.

### 7. Human review before any promotion

- No model is promoted automatically. A candidate that meets the pre-registered rule goes to named human
  reviewers, who see the plan, the state counts, the split, the result with its interval, and the failure
  cases.
- Promotion is a recorded decision by those reviewers. So is a decision not to promote.
- A promoted model is a new, versioned artifact. The previous one is kept and can be restored.

## What would have to be built first

None of this exists today:

- T-cell source recorded in a Studio case, so that specimen-level T-cell results are admissible at all;
- reviewed crosswalks for real records, with the reviewer identified by more than a typed code;
- a multi-specimen record type in the contribution workflow, with the state vocabulary preserved;
- a pre-registered evaluation plan for whatever specimen-level question is being asked.

Until then the Sample Map is a way to look at reported calls. Passing its tests shows that it counts
correctly on fictional records. It is not, and must not be described as, a measure of predictive
performance.
