# Equation search 1: 134 interpretable equations against scaled E2 (GDSC2 8.5, development)

**Question.** Is there an interpretable equation for the difference between
cells that predicts held-out GDSC2 donors better than E2 scaled by one
multiplier?

**Status.** Development result. GDSC2 8.5 was opened once for
[external test 1](external-test-1.md), and the
[E2 scale experiment](e2-scale-experiment.md) has already fitted a number on
it. The families searched here were chosen with those results in view. Nothing
here is a confirmation.

**Answer.** Pending. The search is running once under its declared CPU budget;
this line and the result section are written when it ends.

## Fixed before any fit

The plan is [plan.json](../experiments/equation-search-1/plan.json), committed
in `cbd42c8` with the formula registry, the biomarker panel, the code and its
tests, before any equation of this search met a measured response.

| | |
| --- | --- |
| Equations | **134 formulas, 550 settings**, in seven families. A formula is a distinct structure; its settings (shrinkage strength, number of genes, loss) are counted separately. Registry: [formula-registry.json](../experiments/equation-search-1/formula-registry.json). |
| Folds | Outer: the five donor folds of the E2 scale experiment, unchanged. Inner: four folds of each training set, dealt by a hash of the donor code. No outcome and no random number is used. |
| Seeds | Bootstrap 1904 (+ fold); shuffles 20261203; planted effects 20261204. |
| Compute budget | 5 CPU-hours, measured as process CPU time of the fold jobs. No dataset is started once the budget is reached. The search runs once and is not extended, repeated or resumed, whatever it shows. |
| Primary metric | Compound-macro cell-effect MAE, in log2 units of viability, groups of at least 10 cell models from 10 donors. |
| Minimum worthwhile improvement | 0.004 log2 units: about 1% of the error and about half of what scaling E2 gained over E0. |
| Selection rule | For each formula, the setting with the lowest inner-fold error. Among formulas, the lowest inner-fold error; within 0.001 the one with fewer weights wins. The chosen formula is used only if it is at least 0.004 below the refitted scaled E2 in the inner folds. Otherwise the procedure predicts with scaled E2. |
| Decision rule | *A new equation improves on scaled E2* only if all five hold: a new equation was selected in at least one fold; the pooled gain over scaled E2 is at least 0.004; its 95% interval lies below zero; the procedure is below scaled E2 in at least 4 of 5 folds; and the same procedure shows an apparent gain over E0 in at most 5% of shuffled datasets. Otherwise *no new equation improves on scaled E2*. |

### The seven families

Every equation predicts a **cell effect**: how far a cell's log2 viability
lies from the mean of the cells compared at the same drug and dose. `dE2`,
`dE1` and `dE3a` are the cell-specific terms of the frozen PRISM-fitted
checkpoints, used unchanged.

| Family | Formulas | Settings | What changes |
| --- | --- | --- | --- |
| S | 53 | 125 | One frozen term with a multiplier of varying form: one number; linear or quadratic in dose; linear in PRISM's activity at the dose; per dose level with neighbouring levels pulled together; per drug, shrunk to the shared value; per drug and dose; rescaled to the observed spread; per lineage; linear in PRISM's support for the drug's model. |
| P | 15 | 33 | Parts of one checkpoint with separate multipliers, for example E2's dose-independent and dose-dependent expression terms. |
| B | 12 | 26 | Blends of E2's expression term and E1's tissue term. |
| T | 18 | 72 | Lineage offsets fitted on GDSC2 training donors, per drug or shared, alone or on top of a rescaled E2 term; shrunk toward zero. |
| G | 18 | 216 | Small gene signatures fitted on GDSC2 training donors: 1 to 30 genes screened inside the training fold, ridge weights shrunk toward zero. |
| C | 12 | 30 | A proliferation index of 11 cell-cycle genes, with a weight per drug or one shared weight. |
| TG | 6 | 48 | Lineage offsets, then a gene signature on what the offsets leave. |

The three ideas named in the brief are all in the registry:

- **Similar doses share information:** per-dose-level multipliers with
  neighbouring levels pulled together, multipliers linear or quadratic in dose,
  and per-drug-and-dose multipliers shrunk toward the drug's value.
- **A drug-specific expression effect that varies smoothly with dose:**
  per-drug multipliers linear in log concentration, and separate multipliers
  for E2's dose-independent and dose-dependent expression terms.
- **Shrinking poorly supported effects toward zero:** ridge on every indexed
  weight, lineage offsets only for lineages with at least three training cells,
  and multipliers that depend on how strongly PRISM supported the drug's model.

## How the test is kept fair

- **A donor stays together.** Each of the 466 donors has one cell model here;
  every row of a donor (repeat, well, dose) is in one outer fold and, inside a
  training set, in one inner fold.
- **Everything is chosen inside training donors:** the formula, its setting,
  the gene universe, the gene screen, standardization, lineage offsets,
  amplitude tables and every weight. Group means used for centring never cross
  a split.
- **The whole procedure is scored, not its best formula.** The outer fold's
  donors take no part in any step. The held-out error of single formulas is in
  the table for description only.
- **The comparator gets the same treatment.** The published multiplier 0.434
  saw all 466 donors, so it is not used. Scaled E2's multiplier is refitted on
  each training set, inner and outer. Nothing fitted on a donor predicts that
  donor. The frozen PRISM checkpoints saw none of the 466.
- **Identical rows.** The procedure, scaled E2, E2, E1 and E0 are scored on
  the same held-out rows with the registered scorer.
- **Outcomes.** The labels are those external test 1 saved (local, SHA-256
  `f6f2d087…7c40db`). The raw file was not read and the one-time scoring
  command was not run.

## Result

Pending: the run has not finished. Nothing below this line has been written
yet, and no result of this search has been read.
