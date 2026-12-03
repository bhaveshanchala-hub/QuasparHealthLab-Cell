# Equation search 1: 134 interpretable equations against scaled E2 (GDSC2 8.5, development)

**Question.** Is there an interpretable equation for the difference between
cells that predicts held-out GDSC2 donors better than E2 scaled by one
multiplier?

**Status.** Development result. GDSC2 8.5 was opened once for
[external test 1](external-test-1.md), and the
[E2 scale experiment](e2-scale-experiment.md) has already fitted a number on
it. The families searched here were chosen with those results in view. Nothing
here is a confirmation.

**Answer.** Yes, by the rule fixed in the plan, with an important qualifier.
The whole selection procedure, scored on donors it never saw, has cell-effect
error 0.356 against 0.396 for scaled E2: 10% lower, in all five folds, and it
found nothing in 100 shuffled datasets. But the equations that won do not make
better use of the PRISM-trained model. They add a gene signature for each
drug, learned from GDSC2 itself. A check made after the result shows that most
of the gain is the difference between blood-cancer and solid-tumour lines,
which the PRISM models never saw; among solid-tumour lines alone the gain is
0.006. It is a within-study finding and needs an untouched study before it
counts as more.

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

Three ideas the search set out to explore are all in the registry:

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

**Verdict by the plan's rule: a new equation improves on scaled E2.**

The run used 3.09 of the 5 declared CPU-hours and was not stopped early: the
real outcomes, 24 planted datasets and 100 shuffled datasets all completed.
All 134 formulas were fitted in every fold; none failed.

| Criterion | Needed | Found |
| --- | --- | --- |
| A new equation selected in an outer fold | at least 1 fold | 5 of 5 |
| Pooled procedure − scaled E2 | at most −0.00400 | −0.03999 |
| Its 95% interval | below zero | −0.04811 to −0.03089 |
| Folds where the procedure is below scaled E2 | at least 4 of 5 | 5 of 5 |
| Shuffled datasets with an apparent gain over E0 | at most 5% | 0 of 100 |

### The procedure and the comparators, on identical held-out rows

Compound-macro cell-effect MAE, mean of the five outer folds. Uncertainty is
the paired donor bootstrap of the plan.

| Model | Cell-effect MAE | Within-group Spearman | Procedure − model | 95% interval | Folds lower |
| --- | --- | --- | --- | --- | --- |
| Search procedure (the whole selection) | 0.35589 | 0.234 | | | |
| Scaled E2, multiplier refitted in each training set | 0.39589 | 0.152 | −0.03999 | −0.04811 to −0.03089 | 5 of 5 |
| E0 (no cell difference) | 0.40462 | – | −0.04873 | −0.05708 to −0.03899 | 5 of 5 |
| E1 tissue | 0.40566 | 0.041 | −0.04977 | −0.05800 to −0.03986 | 5 of 5 |
| E2 expression | 0.40506 | 0.152 | −0.04916 | −0.05638 to −0.04139 | 5 of 5 |

The gain over scaled E2 is 10.1% of scaled E2's error. The refitted comparator
and the three baselines equal the E2 scale experiment's published fold values
to 2×10⁻¹⁵.

| Fold | New equation selected | Margin in the inner folds | Refitted λ | Procedure | Scaled E2 | E0 | Procedure − scaled E2 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | `TG.tissue_genes.spread@e2:global` | +0.03756 | 0.4403 | 0.33564 | 0.36511 | 0.37293 | −0.02947 |
| 1 | `G.genes.spread@e2:global` | +0.03671 | 0.3670 | 0.36677 | 0.41789 | 0.42902 | −0.05111 |
| 2 | `G.genes.spread@e2:global` | +0.03815 | 0.4352 | 0.36771 | 0.41385 | 0.41973 | −0.04614 |
| 3 | `TG.tissue_genes.spread@e2:global` | +0.03657 | 0.4395 | 0.36838 | 0.40199 | 0.41101 | −0.03361 |
| 4 | `G.genes.spread@e2:global` | +0.03747 | 0.4859 | 0.34096 | 0.38059 | 0.39041 | −0.03963 |

The margin is scaled E2's inner-fold error minus the chosen formula's; a new
equation needed +0.00400.

**Coverage.** 47,920 of the 49,836 cohort rows are scored (96.2%), from all
466 donors. Every fold scores all 59 compounds and 130 to 151 of the 214
drug-dose groups.

**Ranks.** The procedure's within-group Spearman correlation is 0.222 to 0.256
by fold, against 0.132 to 0.169 for scaled E2 (which has E2's ranks).

### The two equations selected

```
G.genes.spread@e2:global            (folds 1, 2, 4)
cell effect = l·dE2 + A[drug, dose]·sum_g b[drug, g]·x[g]

TG.tissue_genes.spread@e2:global    (folds 0, 3)
cell effect = l·dE2 + A[drug, dose]·(u[drug, lineage] + sum_g b[drug, g]·x[g])
```

| Symbol | Meaning | Unit |
| --- | --- | --- |
| cell effect | a cell's log2 viability minus the mean of the cells compared at the same drug and dose | log2 units |
| `dE2` | E2's expression term from the frozen PRISM checkpoint, unchanged | log2 units |
| `l` | one multiplier, fitted on GDSC2 training donors (it is scaled E2's λ) | dimensionless |
| `x[g]` | pretreatment expression of gene g, log2(TPM+1), standardized over the training cells | SD |
| `b[drug, g]` | weight of gene g for the drug: up to 30 genes, screened and fitted inside the training fold, shrunk toward zero | log2 units per SD |
| `u[drug, lineage]` | offset of a lineage for the drug, for lineages with at least 3 training cells, shrunk toward zero | log2 units |
| `A[drug, dose]` | how much the cells differ at that dose among training donors, relative to the drug's average dose | dimensionless |

[finalists.md](../experiments/equation-search-1/finalists.md) gives all seven
finalists: the equation, every term with its definition and unit, and a
worked example for one held-out cell (camptothecin at 0.0098 µM in a lung
line) with each term's value, weight and product. `python
src/equation_search.py example` recomputes each example from the saved weights;
all seven match exactly.

### What the table of 134 formulas shows

The full table is
[equation-results.md](../experiments/equation-search-1/equation-results.md);
every attempt is in `attempts.csv.gz`. Held-out error of a single formula is
descriptive: it took no part in the selection or the verdict.

| Family | Formulas | Below scaled E2 | At least 0.004 below | Best formula | Its held-out error − scaled E2 |
| --- | --- | --- | --- | --- | --- |
| S: one frozen term, rescaled | 53 | 10 | 3 | `S.e2:per_drug_dose_linear` | −0.00598 |
| P: parts of one checkpoint | 15 | 4 | 1 | `P.e2x:per_drug+e2xz:per_drug` | −0.00568 |
| B: blend of E2 and E1 | 12 | 6 | 1 | `B.e2:per_drug+e1:per_drug` | −0.00424 |
| T: lineage offsets fitted on GDSC2 | 18 | 17 | 13 | `T.tissue.activity@e2:per_drug` | −0.03179 |
| G: gene signature fitted on GDSC2 | 18 | 17 | 16 | `G.genes.spread@e2:global` | −0.04003 |
| C: proliferation index | 12 | 6 | 0 | `C.prolif.flat@e2:global` | −0.00039 |
| TG: lineage offsets, then genes | 6 | 6 | 5 | `TG.tissue_genes.spread@e2:global` | −0.03883 |
| All | 134 | 66 | 39 | | |

Four things stand out.

1. **Reshaping the PRISM-fitted terms gains little.** Of the 80 formulas that
   only rescale or recombine frozen terms, the best gains 0.006. Letting
   similar doses share a multiplier does nothing (`S.e2:dose_step` +0.00007,
   `S.e2:dose_linear` +0.00035). A multiplier that depends on how well PRISM
   supported the drug's model does nothing (`S.e2:support` +0.00076). A
   multiplier per drug gains 0.0039 (`S.e2:per_drug`), just under the minimum,
   and a per-drug multiplier that varies smoothly with dose gains 0.0060
   (`S.e2:per_drug_dose_linear`), each in 5 of 5 folds.
2. **Terms learned on GDSC2 itself gain a lot.** Per-drug lineage offsets gain
   0.032 and per-drug gene signatures 0.040.
3. **The new term must scale with dose.** The same gene signature gains 0.011
   when it is the same size at every dose and 0.040 when it is scaled by how
   much cells differ at that dose (`G.genes.flat@e2:global` against
   `G.genes.spread@e2:global`). Scaling by PRISM's activity at the dose, which
   uses no GDSC2 outcome, does as well (0.040).
4. **The PRISM term adds almost nothing to the winner.** The gene signature
   without `dE2` has held-out error 0.35672; with it, 0.35586. The difference
   is 0.0009.

### Which drugs got worse

Per compound, mean of the folds, with a donor-bootstrap interval. The full
tables are in
[equation-results.md](../experiments/equation-search-1/equation-results.md).

- **Against scaled E2:** 48 of 59 compounds better, 11 worse. The interval lies
  below zero for 33 and above zero for 2: **dabrafenib** (+0.045, +0.024 to
  +0.061) and **nilotinib** (+0.025, +0.0005 to +0.049). Also worse, with
  intervals that include zero: venetoclax, AZD4547, mitoxantrone, erlotinib,
  pictilisib, GW441756, sapitinib, dacarbazine and fulvestrant.
- **Against E0:** 49 better, 10 worse. The interval lies above zero for 4:
  dabrafenib (+0.043), mitoxantrone (+0.022), MK-8776 (+0.004) and dacarbazine
  (+0.004).
- **Largest gains:** entinostat (−0.180), BI-2536 (−0.178), AZD5438 (−0.159),
  ABT737 (−0.145), paclitaxel (−0.144) and pevonedistat (−0.132).

The compounds that got worse are mostly targeted agents whose response is
known to depend on a mutation or a fusion (BRAF for dabrafenib, BCR-ABL for
nilotinib), which a 30-gene expression signature does not carry. The largest
gains are broadly cytotoxic compounds.

## Controls

[controls.md](../experiments/equation-search-1/controls.md) has every number.

**Shuffled data.** Each cell was given another cell's lineage, expression and
checkpoint terms, and the whole procedure was rerun, comparator included.

| Question | Shuffled datasets (of 100) |
| --- | --- |
| Apparent gain: pooled procedure − E0 at most −0.004 | 0 |
| Any gain over E0 with an interval below zero | 0 |
| A new equation selected in any fold | 0 |
| The full rule against scaled E2 passes | 0 |
| Without nesting: the best single formula, picked by its held-out error, gains 0.004 over E0 | 0 |

**The search found an apparent gain in noise in 0 of 100 shuffled datasets.**
Pooled procedure − E0 ranged from −0.00008 to +0.00028. Even the best single
formula picked by its held-out error never gained more than 0.0008.

**Planted effects.** A known cell effect was added to shuffled data.

| Planted truth | Size | Datasets | New equation selected | Rule passes | Mean procedure − scaled E2 | What was selected |
| --- | --- | --- | --- | --- | --- | --- |
| Only scaled E2's own formula | full | 4 | 0 | 0 | 0.00000 | scaled E2 in 20 of 20 folds |
| Only scaled E2's own formula | half | 4 | 0 | 0 | 0.00000 | scaled E2 in 20 of 20 folds |
| Lineage offsets per drug | full | 4 | 4 | 4 | −0.06440 | the planted formula in 20 of 20 folds |
| Lineage offsets per drug | half | 4 | 4 | 4 | −0.01488 | the planted formula, with or without `dE2`, in 20 of 20 folds |
| A multiplier that grows with PRISM's activity | full | 4 | 4 | 0 | −0.00228 | the planted formula in 13 of 20 folds |
| A multiplier that grows with PRISM's activity | half | 4 | 0 | 0 | 0.00000 | scaled E2 in 20 of 20 folds |

- When there was nothing new to find, nothing new was selected.
- A planted lineage effect was found every time, with the right formula.
- The planted activity multiplier did not behave as the plan expected. At
  full size the right formula was selected, but its true worth was 0.002,
  below the 0.004 minimum, so the rule did not pass. The search cannot confirm
  refinements of the multiplier that small, by design.

## Biological plausibility

[biomarker-check.md](../experiments/equation-search-1/biomarker-check.md) has
every entry with its source, expected direction, cell context and endpoint.

The panel of 23 published drug–biomarker associations was committed before any
fit. Twelve are scored. Eleven are context only: the checked text gives no
numerical viability measurement with units, or the number is a different
measurement (for gemcitabine and RRM1 it is RNA). Everything scored is
viability; nothing here measures RNA change or morphology.

Two things are reported side by side and never merged: whether the association
is visible in the measured GDSC2 viability, and whether a model's prediction
carries it for cells its weights never saw.

| | Agreement | Contradiction | Inconclusive |
| --- | --- | --- | --- |
| Measured viability in GDSC2 | 8 | 0 | 4 |
| E1 tissue (PRISM) | 2 | 1 | 9 |
| E2 expression (PRISM); scaled E2 has the same ranks | 8 | 0 | 4 |
| `G.genes.spread@e2:global` (selected in 3 folds) | 8 | 0 | 4 |
| `TG.tissue_genes.spread@e2:global` (selected in 2 folds) | 9 | 0 | 3 |

- **Agreements in both the data and the selected equations:** tanespimycin
  and NQO1; camptothecin, irinotecan, talazoparib and olaparib with SLFN11;
  venetoclax and BCL2 in blood lines; ABT737 and MCL1.
- **Where the PRISM-fitted E2 misses and the GDSC2-fitted equations agree:**
  venetoclax and BCL2 (measured ρ = −0.41; E2 −0.05; selected equations
  −0.33), and ABT737 and MCL1 (measured +0.27; E2 +0.02; selected equations
  +0.10 to +0.15).
- **A measured association no model carries:** AZD4547 and FGFR2 in
  esophagus and stomach lines (measured ρ = −0.49 in 25 cells; every model
  inconclusive, with the opposite sign).
- **Contradictions:** E1 contradicts mitoxantrone and ABCG2. One finalist
  that was never selected (`G.genes.activity@e2:global`) contradicts tamoxifen
  and ESR1 in 32 breast lines, where the measured association is itself
  inconclusive.
- **Inconclusive in the measured data:** lapatinib and ERBB2 (32 breast
  lines), mitoxantrone and ABCG2, AZD4547 and FGFR1 (62 lung lines), tamoxifen
  and ESR1. A model that "agrees" with the literature there is not validated
  by this screen.
- **Flags.** No scored entry's source reuses PRISM, the screen E2 was trained
  on. Two scored entries have a source that used another screen's response
  data: olaparib and SLFN11 (GDSC, the programme these outcomes come from) and
  venetoclax and BCL2 (CTRP). Two context-only entries (docetaxel and
  paclitaxel with ABCB1) cite the PRISM paper itself. Ten of the 22
  sources were checked from abstracts only, because publisher hosts are not
  reachable here.

Agreement with a published direction shows the equations are not at odds with
known pharmacology. It does not show that they found those genes: the
signatures were screened from 5,000 genes for correlation with response.

## Checks made after the result was read

These are **post hoc**: written after the verdict was known, not part of the
plan and not used by it. They were added because a 10% gain needed scrutiny.

**1. Independent recomputation.** Separate code, sharing no prediction or
metric code with the search, applied the saved weights of each fold's selected
formula and recomputed the metric from scratch. Every fold value of the
procedure, scaled E2 and E0 matched the committed one; the largest difference
was 2×10⁻¹⁶.

**2. Leak check on the real data**
([posthoc-leak-check.json](../experiments/equation-search-1/posthoc-leak-check.json)).
Outer fold 0 was refitted with the 10,300 outcomes of its held-out donors
replaced by random numbers. The same formula was selected, all 550 inner-fold
errors were unchanged, and every weight of the selected formula was identical
(difference 0). No held-out outcome reaches a choice or a weight.

**3. Blood and solid-tumour lines scored separately**
([posthoc-lineage-split.json](../experiments/equation-search-1/posthoc-lineage-split.json)).
The worked example's gene weights for camptothecin are largely lymphoid
markers with negative weights, which suggested the signature separates blood
from solid lines. The 466 cell models include 118 lymphoid or myeloid lines
(25%). PRISM's training lines had none. Here each subset is centred on its own
cells, which removes the blood-against-solid difference. No weight was
refitted.

| Subset | Cell models | Procedure | Scaled E2 | E0 | Procedure − scaled E2 (95% interval) | Scaled E2 − E0 (95% interval) |
| --- | --- | --- | --- | --- | --- | --- |
| All, as registered | 466 | 0.35589 | 0.39589 | 0.40462 | −0.03999 (−0.04753 to −0.03064) | −0.00873 (−0.01056 to −0.00671) |
| Solid-tumour lines only | 348 | 0.29311 | 0.29887 | 0.30508 | −0.00575 (−0.00783 to −0.00353) | −0.00621 (−0.00788 to −0.00379) |
| Blood lines only | 118 | 0.51854 | 0.53562 | 0.53585 | −0.01708 (−0.02247 to −0.00876) | −0.00023 (−0.00183 to +0.00198) |

Intervals here come from a simpler donor bootstrap than the registered one, so
the first row's interval differs slightly from the registered −0.04811 to
−0.03089. Every difference in the fourth column is below zero in 5 of 5 folds.

- **Most of the 0.040 is the contrast between blood and solid lines.** Once
  each kind is compared only with its own, the gain over scaled E2 is 0.006
  among solid lines and 0.017 among blood lines.
- **Among solid lines, where the PRISM models were trained, the new equations
  add 0.006** to scaled E2's own 0.006 over E0. That is above the 0.004
  minimum, but it is a post hoc number.
- **Among blood lines scaled E2 gains nothing over E0** (−0.0002, interval
  through zero). The PRISM-fitted models have no evidence for them.

## What it means

In plain terms:

1. **Yes, the search found better equations, and the result is not noise.**
   The whole selection procedure, scored on donors it never saw, lowered the
   error by 10% against scaled E2, in every fold. The same procedure found
   nothing in 100 shuffled datasets.
2. **What won is learning from GDSC2 itself, not a better use of the PRISM
   model.** Every form of rescaling the PRISM-fitted terms gained 0.006 at
   most. The winning term is a per-drug gene signature, or lineage offsets
   plus genes, whose weights are fitted on GDSC2 donors. The PRISM term adds
   0.0009 to it.
3. **Most of the gain is one fact the PRISM models could not know:** in
   GDSC2, blood-cancer lines respond differently from solid-tumour lines, and
   PRISM's training set had no blood-cancer lines. Among solid-tumour lines
   alone the gain is 0.006.
4. **It is a within-study result.** The weights were learned and tested in
   one laboratory's assay. Whether they hold in another assay is untested.
   External test 1 showed that weights learned in PRISM did not carry over to
   GDSC2 unchanged.

## What was not done, and what comes next

- **No new candidate was frozen.** The procedure selected two different
  formulas across folds, their weights are fitted on the study that would then
  have been fully used, and most of the gain is a lineage contrast that a
  much simpler equation may capture. The finalists' weights stay local; their
  SHA-256 hashes are in `finalists.json`.
- **Scaled E2 stays the frozen candidate** for an independent test, unchanged.
  The split above bears on that test: it should use solid-tumour lineages the
  PRISM models saw, or report blood lines separately.
- **A fair next question** is whether a gene signature beats lineage alone
  when both are learned in the same study. This search suggests so
  descriptively (0.040 against 0.032), but it was not designed to test it. It
  needs its own plan, with in-study lineage offsets as the comparator.
- **Confirmation needs an untouched study** or a blinded experiment, as
  before. GDSC2 8.5 cannot provide it.

## Limits

- GDSC2 8.5 has been inspected, and the families were chosen after reading its
  earlier results. This is a development finding.
- The outer folds are the folds on which scaled E2 was already evaluated.
- One laboratory, one assay, cell lines only. Nothing here speaks to primary
  cells, tumours or patients.
- The new equations and the comparators did not have the same information:
  scaled E2, E2, E1 and E0 carry weights fitted on PRISM, with only one
  multiplier refitted on GDSC2, while the new terms were fitted on GDSC2
  directly. The comparison shows the value of learning in the study as much as
  the value of an equation's form.
- The lineage split, the leak check and the independent recomputation were
  made after the result was read.
- The search is finite: 134 formulas of seven families.
- Gene signatures were screened from 5,000 genes inside each training fold.
  The genes differ between folds, and a gene's presence in a signature is not
  evidence of mechanism.

## Commands

Checks that need no data:

```bash
python src/equation_search.py check
```

```bash
python src/equation_search_report.py check
```

```bash
python tests/test_equation_search.py
```

```bash
python tests/test_equation_search_report.py
```

```bash
python tests/test_equation_search_posthoc.py
```

With the saved labels and weights on the machine (`.data-cache`, not in Git):

```bash
python src/equation_search.py example
```

```bash
python src/equation_search.py biomarkers
```

```bash
python src/equation_search_posthoc.py leak-check
```

```bash
python src/equation_search_posthoc.py lineage-split
```

The search itself was run once, on 2026-12-03, with the command below. It
refuses to run while a result exists.

```bash
OPENBLAS_NUM_THREADS=1 python src/equation_search.py run --workers 3
```
