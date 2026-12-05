# Partner-held blind test: files and order of work

This folder is the format for running blind-comparison-1 on a dataset a partner holds. It is a template: no
partner data has been received, and the scorer in `src/blind_compare.py` is wired to MIX-Seq only. The
scoring function itself (`score`) takes the three structures below and is tested on synthetic data.

All example rows are synthetic and use coded identifiers.

## Order of work

1. **Partner sends the case list, without outcomes** (`case-list-template.csv`). One row per drug, dose,
   cell line and experiment. It holds only what exists before treatment, plus the number of cells measured
   in each arm. No cycling fraction, viability or expression value of a treated or vehicle sample.
2. **QHL applies the written rule** of `../plan.json` to that list (24 h, matched same-experiment vehicle,
   public structure, DepMap profile and donor, at least 50 cells in each arm, at least two lines per drug)
   and returns the list of eligible cases with its sha256, and the prior-exposure audit for both models.
3. **QHL makes and hashes the predictions.** One file per model in the format of `../predictions-qhl.json`:
   one number in percentage points, or an abstention with its reason, per case. The lock record holds the
   sha256 of the case list, every prediction file, the scoring rule and the model versions, with a UTC time.
4. **Partner acknowledges the prediction files** by filling `acknowledgement-template.json` with the
   sha256 values received and returning it, signed and dated, before releasing anything.
5. **Partner releases the outcomes** (`outcomes-template.csv`): cell counts and cycling-cell counts per arm,
   or the raw count matrices from which the frozen rule computes them.
6. **QHL scores once** with the locked rule and returns the table and the summary.

## What the partner needs to provide for a fair test

- The same dose for a drug across at least two cell lines, 24-hour exposure.
- A vehicle arm in the same experiment, sampled at the same time.
- Independent repeats where they exist (a second experiment of the same drug, dose and line), marked in
  the `experiment` column. They are averaged per case and their disagreement is reported.
- Either single-cell RNA counts (so the frozen cycling rule can be applied unchanged) or a cycling
  fraction measured another way (EdU, DNA content). A different assay is scored as given and labelled as
  a different outcome definition.
- For the exposure audit: whether any of these samples has been deposited publicly or shared with a
  model developer. Unknown is recorded as unknown.

## Not included

No patient data, no treatment recommendation. Row-level partner data stays on the workspace machine and
is not committed; only aggregates and public identifier crosswalks are.
