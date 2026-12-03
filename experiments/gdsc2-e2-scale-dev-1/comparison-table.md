# qhl-gdsc2-e2-scale-dev-1: aggregate comparison

Development result on GDSC2 8.5, a study QHL has already inspected. Not a confirmation.

Verdict: **reproducible gain over zero cell difference**.

## Held-out donors, by fold

Compound-macro cell-effect MAE on the held-out donors of each fold. lambda is fitted on the other folds' donors.

| Fold | lambda | Donors | Rows | Groups | Compounds | Scaled E2 | E2 | E1 | E0 | Scaled E2 − E0 (95% interval) | Scaled E2 − E2 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.4403 | 94 | 9,868 | 151 | 59 | 0.36511 | 0.37786 | 0.37446 | 0.37293 | -0.00782 (-0.01220 to -0.00284) | -0.01274 |
| 1 | 0.3670 | 93 | 9,253 | 130 | 59 | 0.41789 | 0.42227 | 0.42819 | 0.42902 | -0.01114 (-0.01394 to -0.00753) | -0.00438 |
| 2 | 0.4352 | 93 | 9,608 | 151 | 59 | 0.41385 | 0.42419 | 0.42396 | 0.41973 | -0.00588 (-0.01044 to -0.00152) | -0.01034 |
| 3 | 0.4395 | 93 | 9,511 | 151 | 59 | 0.40199 | 0.40968 | 0.41130 | 0.41101 | -0.00901 (-0.01272 to -0.00517) | -0.00769 |
| 4 | 0.4859 | 93 | 9,680 | 151 | 59 | 0.38059 | 0.39128 | 0.39042 | 0.39041 | -0.00982 (-0.01424 to -0.00512) | -0.01069 |

## Mean over the five folds

| Model | Cell-effect MAE |
| --- | --- |
| E2_scaled | 0.39589 |
| E2_expression | 0.40506 |
| E1_tissue | 0.40566 |
| E0_dose_median | 0.40462 |

| Comparison | Difference | 95% interval | Folds below zero |
| --- | --- | --- | --- |
| E2_scaled − E0_dose_median | -0.00873 | -0.01024 to -0.00672 | 5 of 5 |
| E2_scaled − E2_expression | -0.00917 | -0.01212 to -0.00662 | 5 of 5 |
| E2_scaled − E1_tissue | -0.00978 | -0.01162 to -0.00762 | 5 of 5 |
| E2_expression − E0_dose_median | +0.00044 | -0.00346 to +0.00523 | 2 of 5 |
| E1_tissue − E0_dose_median | +0.00104 | -0.00016 to +0.00247 | 1 of 5 |

Coverage: 47,920 of 49,836 cohort rows scored (96.2%), 466 donors, at least 130 groups and 59 compounds in every fold.

## All donors (in-sample, descriptive)

lambda fitted on all 466 donors: 0.4342 (95% donor-bootstrap interval 0.3405 to 0.5111).

