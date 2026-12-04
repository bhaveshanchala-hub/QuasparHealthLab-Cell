# Within-tissue RNA experiment: result

Question: For two cell lines from the same tissue that receive the same known drug at the same dose, does a model that reads the lines' baseline RNA order their measured responses better than a model that knows only the drug, the dose and the tissue?

**Decision (pre-registered rule): RNA helps order same-tissue pairs.** 95% interval +0.0241 to +0.0401 lies above 0.

Rows 49,836; strata (drug, dose, lineage) 3,280; pairs scored 931,426 (0 same-donor pairs not formed, 7 with equal labels not scored); 59 compounds; 462 donor groups. Intervals: 2000 donor-bootstrap draws, 95% percentile.

## Primary: within-tissue pair concordance

| Model | Concordance (0.5 = tie or chance) |
|---|---|
| E0_dose_median | 0.500 (0.500 to 0.500) |
| E1_tissue | 0.500 (0.500 to 0.500) |
| E2_expression | 0.532 (0.524 to 0.540) |
| E3a_full_without_dose_expression | 0.531 (0.523 to 0.539) |

E2 minus E1: **+0.0322 (+0.0241 to +0.0401)**. E3a minus E1: +0.0309 (+0.0228 to +0.0386). E1 pairs not tied: 0.

## Secondary (descriptive)

| Subset | Pairs | Compounds | Donor groups | E2 | E2 − E1 |
|---|---:|---:|---:|---|---|
| size:0-0.25 | 484,823 | 59 | 462 | 0.510 (0.505 to 0.515) | +0.010 (+0.005 to +0.015) |
| size:0.25-1 | 294,845 | 59 | 462 | 0.537 (0.525 to 0.549) | +0.037 (+0.025 to +0.049) |
| size:1-inf | 151,758 | 57 | 462 | 0.582 (0.551 to 0.614) | +0.082 (+0.051 to +0.114) |
| dose:code 0 | 314,607 | 43 | 462 | 0.555 (0.539 to 0.568) | +0.055 (+0.039 to +0.068) |
| dose:other codes | 616,819 | 58 | 462 | 0.522 (0.515 to 0.529) | +0.022 (+0.015 to +0.029) |
| lineage:Bone | 5,900 | 57 | 11 | 0.535 (0.487 to 0.575) | +0.035 (-0.013 to +0.075) |
| lineage:Bowel | 48,157 | 59 | 29 | 0.534 (0.515 to 0.554) | +0.034 (+0.015 to +0.054) |
| lineage:Breast | 79,288 | 59 | 33 | 0.564 (0.543 to 0.582) | +0.064 (+0.043 to +0.082) |
| lineage:CNS/Brain | 9,973 | 59 | 16 | 0.555 (0.527 to 0.576) | +0.055 (+0.027 to +0.076) |
| lineage:Cervix | 5,891 | 57 | 11 | 0.523 (0.492 to 0.550) | +0.023 (-0.008 to +0.050) |
| lineage:Esophagus/Stomach | 33,724 | 57 | 27 | 0.525 (0.504 to 0.546) | +0.025 (+0.004 to +0.046) |
| lineage:Head and Neck | 15,247 | 59 | 19 | 0.546 (0.510 to 0.575) | +0.046 (+0.010 to +0.075) |
| lineage:Lung | 310,019 | 59 | 87 | 0.544 (0.534 to 0.555) | +0.044 (+0.034 to +0.055) |
| lineage:Lymphoid | 329,795 | 59 | 86 | 0.513 (0.498 to 0.528) | +0.013 (-0.002 to +0.028) |
| lineage:Myeloid | 40,540 | 59 | 32 | 0.512 (0.489 to 0.534) | +0.012 (-0.011 to +0.034) |
| lineage:Ovary/Fallopian Tube | 11,104 | 59 | 17 | 0.537 (0.495 to 0.578) | +0.037 (-0.005 to +0.078) |
| lineage:Pancreas | 6,926 | 57 | 11 | 0.509 (0.466 to 0.551) | +0.009 (-0.034 to +0.051) |
| lineage:Peripheral Nervous System | 9,325 | 59 | 16 | 0.522 (0.486 to 0.556) | +0.022 (-0.014 to +0.056) |
| lineage:Skin | 13,617 | 59 | 19 | 0.553 (0.524 to 0.583) | +0.053 (+0.024 to +0.083) |
| same primary disease | 486,373 | 59 | 446 | 0.534 (0.526 to 0.541) | +0.034 (+0.026 to +0.041) |
| different primary disease | 445,053 | 59 | 396 | 0.531 (0.519 to 0.542) | +0.031 (+0.019 to +0.042) |
| donors:frozen_holdout | 46,673 | 59 | 96 | 0.528 (0.509 to 0.548) | +0.028 (+0.009 to +0.048) |
| donors:not_in_prism_split | 660,346 | 59 | 364 | 0.528 (0.519 to 0.538) | +0.028 (+0.019 to +0.038) |
| floor -5 | 930,950 | 59 | 462 | 0.532 (0.524 to 0.540) | +0.032 (+0.024 to +0.040) |

Per compound (E2 − E1): point above 0 in 47, below 0 in 12; interval above 0 in 25, below 0 in 1 (unadjusted).

## Replicate ceiling

Rows with two or more plates: 9,969; pairs where both rows have two or more plates: 108,129 (59 compounds, 460 donor groups).

| | Value |
|---|---|
| Half A and half B give the same order (r) | 0.684 (0.649 to 0.717) |
| Ceiling for a perfect ordering against one half | 0.803 (0.773 to 0.830) |
| E2 against one half (same pairs) | 0.546 (0.519 to 0.573) |
| E2 against the full label (same pairs) | 0.552 (0.522 to 0.580) |

Per-plate rebuild check: {"-10": {"rows_compared": 49836, "rows_missing": 0, "largest_difference": 0.0}, "-5": {"rows_compared": 49836, "rows_missing": 0, "largest_difference": 0.0}}.

## Controls

- Shuffled E2 within each stratum (20 shuffles): mean 0.5002 (range 0.4947 to 0.5049).
- Planted signal (E2 standardized plus noise of SD 1): 0.749 (0.744 to 0.755).

## The published pair

NCI-H1105 and NCI-H146, talazoparib 0.0100052698506632 µM: pair score E0_dose_median 0.5, E1_tissue 0.5, E2_expression 0, E3a_full_without_dose_expression 0 (1 right, 0 wrong, 0.5 tie).

## Reading

Development data: these labels were read for external test 1, the E2 scale experiment and equation search 1. The within-tissue comparison itself is new, and E2's predictions were frozen before any GDSC2 outcome.
