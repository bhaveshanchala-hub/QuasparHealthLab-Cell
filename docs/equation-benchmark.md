# Equation benchmark 0.3.0: does measuring the cell help?

**Question.** For a known drug at a matched concentration, does the
pretreatment state of a cell line predict its response more accurately than
the drug, dose and tissue alone? The target is the difference between cell
lines at the same drug and dose (the *cell effect*), not the drug's average
potency.

**Status.** Development result. The unseen-donor slice used here was inspected
by earlier experiments, so nothing below is confirmation. The plan
([experiments/equation-benchmark-0.3.0.json](../experiments/equation-benchmark-0.3.0.json),
SHA-256 `c05ac44e…5290`) was committed before any fit (d1cd594). The code that
produced the numbers is committed unchanged in 8954ceb (file SHA-256
`81957682…a8d8`). Summary statistics are in
[experiments/results/equation-benchmark-0.3.0-results.json](../experiments/results/equation-benchmark-0.3.0-results.json).
Per-drug predictions, weights and checkpoints stay in `.data-cache/`.

**Not this question.** Unseen molecules. Every equation has one coefficient set
per known drug, so none of them can predict a molecule it was not trained on.

## Data and partitions

| Item | Value |
| --- | --- |
| Response | PRISM Repurposing 19Q4 secondary screen HTS002, replicate-collapsed log2 fold change vs DMSO |
| Pretreatment state | DepMap 24Q4 log2(TPM+1), 19,193 protein-coding genes, untreated cells |
| Tissue | OncoTree lineage from the catalog |
| Dose | dose code (10/4^k µM) and centered log10 concentration *z*, standardized on each drug's training rows |
| Split | locked split `5cbb8602…dd78`; fit on `train` (263 donor groups), score on `val_donor` (66 unseen donor groups, 67 cells); the frozen holdout is neither read nor scored |
| Eligible | 688 drugs (≥30 training cells, ≥10 training donor groups, ≥10 evaluation cells; 1 drug excluded by the dose-alignment audit) |
| Rows | 335,998 evaluation rows, identical for every equation |

## Equations

| | Formula | Status |
| --- | --- | --- |
| E0 | y = m[drug, dose] | existing (dose median) |
| E1 | E0 + T a + (T·z) b | existing (drug-specific tissue) |
| E2 | E0 + X w + (X·z) v | existing (bounded expression, 50 or 200 screened genes) |
| E3 | E0 + T a + (T·z) b + X w + (X·z) v | new; tissue block has its own penalty α·λt, λt ∈ {1, 0.1, 0.01} |
| E3a | E3 without (X·z) v | nested control |
| E3s | E3 with each cell's expression swapped for another cell of the same lineage | negative control |
| G | E0 + one cell offset from 256 variance-selected genes shared by all drugs | existing global ridge |

Ridge on standardized, centered columns, α ∈ {10^5 … 1}. Gene screening, scaling
and penalty selection are refit inside five donor-grouped inner folds per drug.
Ties go to stronger shrinkage, fewer genes and the larger tissue penalty.
Weights are predictive associations, not mechanisms.

## Result

Primary metric: compound-macro cell-effect MAE (each cell's deviation from its
drug-dose group mean; each drug gets one vote). Uncertainty: paired cluster
bootstrap over the 66 evaluation donor groups, 1,000 draws, seed 1904. Decision
intervals are Bonferroni-adjusted for eight comparisons (99.375%).

| Equation | Fit | Scored on | Donor groups | Drugs | Cell-effect MAE | Difference vs E1 (99.375% interval) | Within-dose Spearman |
| --- | --- | --- | --- | --- | --- | --- | --- |
| E0 dose median | train | val_donor | 66 | 688 | 0.42410 | +0.00179 (E1 − E0: −0.00337 to −0.00027, D1) | undefined |
| E1 tissue | train | val_donor | 66 | 688 | 0.42232 | reference | 0.052 |
| E2 expression | train | val_donor | 66 | 688 | 0.41874 | −0.00358 (−0.00653 to −0.00079, D2) | 0.081 |
| E3 full | train | val_donor | 66 | 688 | 0.41861 | −0.00370 (−0.00628 to −0.00119, D3) | 0.083 |
| E3a full without X·z | train | val_donor | 66 | 688 | 0.42096 | −0.00136 (−0.00249 to −0.00026, D4) | 0.079 |
| E3s shuffled expression | train | val_donor | 66 | 688 | 0.42276 | +0.00045 (95%: +0.00007 to +0.00078, descriptive) | 0.041 |
| G global ridge 256 | train | val_donor | 66 | 688 | 0.42404 | +0.00173 (+0.00027 to +0.00330, D5) | 0.046 |

The other decisions: D6 E3 − E3s −0.00415 (−0.00656 to −0.00154, passed);
D7 E3 − E3a −0.00235 (−0.00422 to −0.00088, improves); D8 E3 − E2 −0.00012
(−0.00079 to +0.00052, no improvement). Row MAE moves the same way (E1 0.42450,
E2 0.42106). The weighted scorer equals the existing metric code to 7×10⁻¹⁶.

**Registered winner: E3a.** The plan's rule picks E3 only if D7 and D8 both
improve, and otherwise falls to E3a. D7 improved and D8 did not, so the rule
chose E3a.

**Amendment 1 (post hoc): E2.** That rule chose the one equation that drops
the term the data say matters: E3 beats E3a (D7), and E2 also beats E3a
(−0.00222, 99.375% interval −0.00408 to −0.00039, a post-hoc comparison). The
amendment ([experiments/equation-benchmark-0.3.0-amendment-1.json](../experiments/equation-benchmark-0.3.0-amendment-1.json))
starts from E3 and removes each block whose removal does not hurt. It keeps
dose-dependent expression (D7) and drops tissue (D8), which gives E2. It was
written after seeing the results. Recomputed from the saved predictions with
the same draws, the run's decisions reproduce exactly. Both candidates are
checkpointed; E2 is the recommended one.

**Per drug (descriptive, 95%, no adjustment).** E2 has lower error than E1 for
455 of 688 drugs. Its interval lies below zero for 76 drugs and above zero
for 9. For the shuffled control (D6), the intervals lie below zero for 89
drugs and above zero for 8.

**Stability.** Screened gene sets overlap little across inner folds (median
Jaccard 0.20 for E2). A median 60% of each drug's ten largest weights keep
their sign in at least four of five folds. The dose-dependent block carries
about 30% of the predicted deviation in E2. The strongest penalty (α = 10⁵,
the edge of the grid) was chosen for 595 of 688 drugs, so the signal is weak
and heavily shrunk; the next version should extend the grid.

**Frozen seven-drug bundle.** Re-derived from the locked split, its recorded
training cells, donor groups and rows match for all seven drugs. None of the
66 `val_donor` groups or the 141 frozen-holdout donor groups is in any bundle
model's training rows. The bundle (content SHA-256 `1429a972…4d02ec`) is
unchanged and stays the incumbent for the partner study.

## Candidate checkpoints

`retrain` refits the chosen equation on `train` + `val_donor` (329 development
donor groups) for the 688 drugs, reselecting settings by inner CV. It writes
`arrays.npz` (dose medians, standardization, lineage levels, screened genes,
weights), reference predictions and a manifest. The manifest records the data
hashes, the split, the study manifests, the equation, the features and the
preprocessing. Each checkpoint is written once; a registry lists the incumbent
bundle and the candidates.

| Checkpoint | Selection | Fresh-process check (1,698,335 rows, tolerance 10⁻¹², no training module imported) |
| --- | --- | --- |
| `…0.3.0-E2_expression` | amendment 1 (recommended) | max difference 4.0×10⁻¹⁵ |
| `…0.3.0-E3a_full_without_dose_expression` | registered rule | max difference 2.2×10⁻¹⁵ |
| `…0.3.0-E1_tissue` | comparator for external test 1 | max difference 8.9×10⁻¹⁶ |
| `…0.3.0-E0_dose_median` | reference for external test 1 | all bit-identical |

E0 and E1 were added for [external test 1](external-test-1.md), fitted on the
same 329 donor groups with the same fitting code. The check now runs through
the request-based inference path (`qhl-equation-inference/2`): the dose code
is derived from the compound, concentration, unit and the 1.10-fold tolerance,
and expression is aligned by gene identifier. Under the earlier positional
path E2 was bit-identical; the differences above are floating-point order,
far inside the tolerance.

## Study import and coverage

[`src/study_import.py`](../src/study_import.py) writes a versioned manifest
per study release (checksums, assay, endpoints, identifiers, counts, role) and
a registry. A study used to choose an equation becomes development data for
good. Confirmation is allowed once, on a reserved release, for a checkpoint
frozen beforehand. Endpoint kinds (viability, morphology, RNA, IC50, AUC) stay
distinct, only numbers become labels, and only pretreatment measurements can be
predictors. Manifests are in [experiments/data-manifests/](../experiments/data-manifests/).

| Release | Role | What was read |
| --- | --- | --- |
| PRISM 19Q4 HTS002 | development | everything (used by all earlier experiments) |
| DepMap 24Q4 expression | predictor source | pretreatment RNA only |
| GDSC2 8.5 | reserved for confirmation | metadata only: 15,069,449 raw well lines with `INTENSITY` cut off before parsing; fitted-curve ids without `LN_IC50`, `AUC`, `RMSE`, `Z_SCORE` |
| GDSC2 8.4 | superseded duplicate | fitted-curve ids only |

GDSC2 8.4 and 8.5 carry the same 242,033 (model, drug) experiments (3 differ).
Curve ids were renumbered, and 8.5 changed the maximum concentration of 14,106
curves; 8.5 matches its own raw wells for all 242,036 curves. These experiments
count once, under 8.5.

**Correction (manifest version 2).** Exposure: HTS002 records none per row
(its plate names carry no duration token), but the published protocol is a
five-day incubation (120 h). GDSC2 `DURATION` is in days by the release's
raw-data dictionary, so 4 means 96 h. An earlier version of this page said the
GDSC2 unit was unstated. The assays therefore differ in exposure by a day, and
a test across them is a cross-assay transfer test. The manifest also reported
no NC-1 control wells per plate; every plate has 110 to 194.

| Coverage (PRISM HTS002 × GDSC2 8.5) | Count |
| --- | --- |
| PRISM HTS002 compounds / GDSC2 compounds | 1,396 / 621 |
| PRISM compounds with a GDSC2 name or synonym match (structures unverified) | 192 |
| Benchmark drugs with a match / and a dose within 10% of the PRISM grid | 106 / 68 |
| GDSC2 models mapped to DepMap / with 24Q4 expression | 961 of 969 / 712 |
| GDSC2 donor groups with expression: PRISM train / val_donor / frozen holdout / outside the split | 193 / 48 / 100 / 371 |
| Never-seen donor groups per dose-matched drug (frozen holdout + outside the split) | median 463 (97 to 470) |
| Shared PRISM doses per dose-matched drug | median 2 (most often 10 µM and 0.0098 µM) |

Of the seven bundle drugs, only docetaxel and paclitaxel have GDSC2 matches
(two GDSC drug ids each, one shared dose).

These counts are estimates from names and the nominal dose grid. The cohort
verified by structure, tested concentration and donor identity is smaller: 59
compounds and 466 donor groups. See [external-test-1.md](external-test-1.md).

## Commands

```bash
OPENBLAS_NUM_THREADS=1 python src/equation_benchmark.py run --n-boot 1000 --workers 4   # 8 min 3 s on 4 CPUs
python src/equation_benchmark.py bundle-donors
python src/equation_benchmark.py amendment
OPENBLAS_NUM_THREADS=1 python src/equation_benchmark.py retrain --equation E2_expression --selection "amendment 1" --workers 4
python src/equation_benchmark.py verify-checkpoint --checkpoint .data-cache/checkpoints/qhl-hts002-equation-candidate-0.3.0-E2_expression
python src/study_import.py prism
python src/study_import.py gdsc2
python src/study_import.py coverage
python tests/test_equation_benchmark.py
python tests/test_study_import.py
python tests/test_external_test.py
```

## Limits

The effect is small: expression lowers the cell-effect error by 0.0036 log2
units (0.85%) relative to tissue, and the within-dose rank correlation rises
from 0.05 to 0.08. The scored slice was inspected before, and the choice of E2
over E3a is post hoc. Weights are unstable at the gene level. Results describe
cell-line assay response, not patient response.
