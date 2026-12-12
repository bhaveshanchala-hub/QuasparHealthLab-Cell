# Literature evidence for cell-state changes (development result)

Development result. Literature features come from a corpus frozen at 2025-02-19 and never from a Tahoe outcome; weights are fitted on training folds only. Not an independent test.

**Decision (L1 minus L0 on the covered conditions): not demonstrated**, -0.016 (-0.033 to +0.001) pp.

## Held-out comparison (treatment-macro MAE, pp; 95% two-way cluster bootstrap)

| Population | Conditions | M0 no change | M1 drug and dose | L0 no literature | L1 literature | L1 swapped evidence | L1 − L0 | L1 − M0 |
|---|---:|---|---|---|---|---|---|---|
| covered (primary) | 13,883 | 4.01 | 4.40 | 4.03 | 4.01 | 4.04 | -0.016 (-0.033 to +0.001) | +0.008 (-0.071 to +0.089) |
| all eligible | 16,035 | 4.04 | 4.33 | 4.05 | 4.00 | 4.04 | -0.044 (-0.071 to -0.018) | -0.034 (-0.098 to +0.030) |
| covered, directly relevant evidence (E_A present) | 1,207 | 4.66 | 6.06 | 4.83 | 4.85 | 4.88 | +0.026 (-0.082 to +0.165) | +0.193 (-0.112 to +0.585) |
| covered, published measurement in the same cell line | 14 | 2.75 | 4.05 | 2.89 | 3.18 | 2.92 | +0.290 (-0.859 to +0.968) | +0.430 (-1.404 to +1.628) |
| covered, studied drug (any type A record) | 2,006 | 4.14 | 5.15 | 4.26 | 4.26 | 4.30 | +0.003 (-0.064 to +0.088) | +0.122 (-0.071 to +0.360) |
| covered, drug with no direct studies | 11,877 | 3.98 | 4.27 | 3.99 | 3.97 | 3.99 | -0.020 (-0.035 to -0.004) | -0.011 (-0.094 to +0.073) |
| uncovered (no Tahoe training data for the drug and dose) | 2,152 | 4.13 | 4.13 | 4.09 | 3.96 | 4.07 | -0.129 (-0.223 to -0.054) | -0.164 (-0.263 to -0.082) |
| all eligible, directly relevant evidence | 1,395 | 4.43 | 5.48 | 4.55 | 4.54 | 4.59 | -0.002 (-0.093 to +0.107) | +0.114 (-0.124 to +0.422) |

Repeatability ceiling (post hoc): on 6,458 conditions measured twice, no change scores 3.97 pp and perfect knowledge of the reproducible effect 3.16 pp, so at most 0.81 pp can be gained.

## Learned weights (median over folds, range)

| Model | intercept | weights |
|---|---|---|
| L0 | -0.390 | w_m 0.180 (0.000–0.346, non-zero in 569) |
| L1 | -0.392 | w_m 0.152 (0.000–0.306, non-zero in 569); w_EA 0.011 (0.000–0.042, non-zero in 570); w_EB 0.000 (0.000–0.209, non-zero in 72); w_EC 1.276 (0.258–1.660, non-zero in 665) |
| L1_swap | -0.386 | w_m 0.172 (0.000–0.342, non-zero in 569); w_EA_swap 0.000 (0.000–0.008, non-zero in 324); w_EB_swap 0.000 (0.000–0.000, non-zero in 0); w_EC_swap 0.704 (0.289–1.749, non-zero in 665) |
| L1_A_only | -0.389 | w_m 0.179 (0.000–0.346, non-zero in 569); w_EA 0.005 (0.000–0.039, non-zero in 563) |
| L1_B_only | -0.344 | w_m 0.176 (0.000–0.330, non-zero in 569); w_EB 0.540 (0.000–0.685, non-zero in 569) |
| L1_C_only | -0.394 | w_m 0.154 (0.000–0.306, non-zero in 569); w_EC 1.264 (0.351–1.660, non-zero in 665) |
| planted | -0.098 | w_m 0.039 (0.000–0.053, non-zero in 573); w_planted 0.876 (0.846–0.886, non-zero in 665) |
| noise | -0.391 | w_m 0.180 (0.000–0.346, non-zero in 569); w_noise 0.002 (0.000–0.096, non-zero in 363) |

## Evidence coverage

- Conditions with a directly compatible published measurement (E_A): 1,395 of 16,035 (15 in the same cell line).
- With other-context direction (E_B): 11,023; with a mapped mechanism (E_C): 5,356.
- Compounds with type A records: 13; with B: 83; with mapped mechanism: 32; with potency: 57.

## Controls

- Planted feature (measured change + noise) minus L0: -2.528 (-3.017 to -2.077) pp.
- Pure-noise feature minus L0: -0.000 (-0.002 to +0.002) pp.

## Example: worked

Abemaciclib 0.05 µM in CVCL_0023 (plate13): measured -3.08 pp. L1 -0.33 (error 2.74), L0 -0.13 (error 2.94), no change error 3.08.

Arithmetic: -0.204 + +0.000 + -0.000 + -0.011 + -0.116 = -0.330 pp.

- m: no drug-and-dose value (fewer than 5 training conditions): 0, the no-change fallback
- E_A: median of 9 directly compatible measurement(s) in other cell lines within 10-fold of the dose
- E_B: 20 source(s) with a direction; mean direction -0.77 x a(dose) 0.08
- E_C: mechanism direction -1.00 x a(dose) 0.08
- a_dose: a(dose) = 0.05 / (0.05 + 0.582) from the median IC50/GI50 of 56 records

## Example: helped or misled

Topotecan (hydrochloride) 0.5 µM in CVCL_0179 (plate8): measured -1.29 pp. L1 +1.00 (error 2.28), L0 -0.79 (error 0.49), no change error 1.29.

Arithmetic: -0.402 + -0.333 + +0.939 + +0.009 + +0.786 = +0.998 pp.

Verdict: literature misled (+1.79 pp).

- m: drug-and-dose value from training plates
- E_A: median of 4 directly compatible measurement(s) in other cell lines within 10-fold of the dose
- E_B: 33 source(s) with a direction; mean direction +0.70 x a(dose) 0.56
- E_C: mechanism direction +1.00 x a(dose) 0.56
- a_dose: a(dose) = 0.5 / (0.5 + 0.4) from the median IC50/GI50 of 320 records

