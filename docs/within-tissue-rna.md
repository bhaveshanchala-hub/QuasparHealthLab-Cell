# Within-tissue RNA: does RNA help tell two lines of one tissue apart?

**Question.** Two cell lines from the same tissue receive the same known drug
at the same dose. Does knowing each line's baseline RNA help predict which one
responds more?

**Short answer, in this public data: yes, but weakly.** QHL's RNA model (E2)
picks the more responsive line of a same-tissue pair 53.2% of the time. A
model that knows only the drug, the dose and the tissue (E1) cannot separate
two lines of one tissue, so it scores 50%. The gain of 3.2 points has a 95%
interval of 2.4 to 4.0 points, so by the rule fixed in advance RNA helps.
Repeated measurements of the same pairs agree only 68% of the time, so even a
perfect ordering would reach about 80% against one measurement. E2 covers
about 15% of the distance from a coin toss to that ceiling. For a single pair
its call is unreliable: on the published example (NCI-H1105 and NCI-H146,
talazoparib 10 nM) it is wrong.

This is a development analysis and stays separate from the published
walkthrough. Plan, committed before any comparison was computed:
[`experiments/within-tissue-rna-1/plan.json`](../experiments/within-tissue-rna-1/plan.json).
Result: [`result.json`](../experiments/within-tissue-rna-1/result.json),
[`result.md`](../experiments/within-tissue-rna-1/result.md).

## How it was tested

- **Data.** GDSC2 release 8.5: 49,836 measurements (59 known drugs, 466 cell
  lines from 466 donors, CellTiter-Glo plates). Labels were read from external
  test 1's saved file; its one-time scoring command was not run again.
  Predictions are the frozen ones, made before any GDSC2 outcome was opened.
  Nothing was fitted.
- **Pairs.** Every two lines of one OncoTree lineage tested with the same drug
  at the same concentration: 3,280 drug-dose-tissue groups and 931,426
  scored pairs. Lines from one donor are never paired; 7 pairs with equal
  measurements are not scored.
- **Score.** 1 when a model's order matches the measured order, 0 when it is
  reversed, 0.5 for a predicted tie. Pairs are averaged within each drug, then
  over the 59 drugs, so each drug counts once.
- **Uncertainty.** 2,000 bootstrap draws over donors, with the same draws for
  every model.
- **Decision rule (fixed in advance).** RNA helps if the 95% interval of E2
  minus E1 lies entirely above 0, provided at least 30 drugs and 200 donor
  groups contribute.

## Results

| Model | Uses | Same-tissue pairs ordered correctly |
|---|---|---|
| E0 | drug and dose | 50.0% (ties every pair) |
| E1 | drug, dose and tissue | 50.0% (ties every pair) |
| **E2** | **plus each line's baseline RNA** | **53.2% (52.4 to 54.0)** |
| E3a | E2's inputs without dose-expression terms | 53.1% (52.3 to 53.9) |

Scaled E2 multiplies E2's differences by a positive λ, so it orders every pair
as E2 does.

**Larger measured differences are ordered better** (descriptive):

| Measured difference between the two lines | Pairs | E2 correct |
|---|---:|---|
| below 0.25 log2 (under about 1.2-fold) | 484,823 | 51.0% (50.5 to 51.5) |
| 0.25 to 1 log2 | 294,845 | 53.7% (52.5 to 54.9) |
| 1 log2 or more (twofold or more) | 151,758 | 58.2% (55.1 to 61.4) |

**Where** (descriptive; lineages with at least 10 donor groups):

- At PRISM's highest dose (nominally 10 µM): 55.5% (53.9 to 56.8); other
  doses 52.2%.
- Breast 56.4%, CNS/brain 55.5%, skin 55.3%, lung 54.4%, bowel 53.4%. For
  lymphoid (51.3%), myeloid (51.2%), pancreas, cervix, bone, ovary and
  peripheral nervous system the interval includes 50%.
- Pairs that also share the primary disease (for example two small cell lung
  cancer lines): 53.4%; pairs that do not: 53.1%.
- Donors in the PRISM frozen holdout: 52.8%; donors outside PRISM: 52.8%.
- Per drug, E2 is above 50% for 47 of 59 drugs. The interval is above 50% for
  25 drugs and below 50% for 1 (unadjusted).

**How good could it be? (replicate ceiling).** 9,969 measurements come from
two or more plates. Their plates were split into two halves, and each half
ordered the same 108,129 pairs:

| | Value |
|---|---|
| The two halves give the same order | 68.4% (64.9 to 71.7) |
| A perfect ordering against one half (ceiling) | 80.3% (77.3 to 83.0) |
| E2 against one half, same pairs | 54.6% (51.9 to 57.3) |
| E2 against the full measurement, same pairs | 55.2% (52.2 to 58.0) |

The ceiling assumes the two halves err independently and equally. The
per-plate values were rebuilt from Sanger's raw archive by external test 1's
rule and reproduce all 49,836 saved labels exactly.

**Controls.** E2's predictions shuffled within each group score 50.0% (20
shuffles, range 49.5 to 50.5). Planted labels that follow E2 score 74.9%.
E1 ties every pair, as designed.

## What this shows and what it does not

- It shows that baseline RNA, as read by E2, carries a small,
  reproducible-across-drugs signal for ordering two lines of one tissue at one
  known drug and dose. That signal is far below what the measurements
  themselves allow.
- It does not show that a new RNA measurement made in a lab would do the same.
  E2 reads DepMap 24Q4 bulk RNA for up to 200 genes per drug, fitted on
  PRISM's five-day pooled assay. GDSC2 plates record four days from treatment
  to readout, and Sanger's general protocol states 72 hours after dosing.
- These GDSC2 labels were already read for external test 1, the E2 scale
  experiment and equation search 1. The within-tissue comparison is new, but
  this is a development result, not a confirmation. An independent study is
  needed for that.
- OncoTree lineage is coarse, but restricting to the same primary disease
  gives the same answer.
- Cell-line assay response only. Nothing here concerns patients.

## Reproduce

```bash
python src/within_tissue_rna.py plates
```

```bash
python src/within_tissue_rna.py run
```

```bash
python tests/test_within_tissue_rna.py
```

```bash
python src/within_tissue_rna.py rehearse
```

`plates` needs the GDSC2 8.5 raw archive in
`.data-cache/studies/gdsc/downloads/GDSC_release8.5/`, and `run` needs external
test 1's saved labels in `.data-cache/external-test-1/`. Both write row-level
files only to `.data-cache/within-tissue-rna-1/`. The tests and the rehearsal
use synthetic data and need neither.
