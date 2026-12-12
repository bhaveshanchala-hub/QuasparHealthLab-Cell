# Plate repeatability of the cell-state changes (post hoc)

Status: post hoc and descriptive: computed after the cell-state task 1 benchmark had been read; it explains that result and bounds later models, and changes nothing registered.

## Vehicle against vehicle

Two DMSO wells of the same plate and cell line (650 pairs on 14 plates) differ by 2.18 pp on average (SD 2.86 pp). Cell sampling alone explains an SD of 2.09 pp; the well-to-well remainder is 1.96 pp.

## Same condition on two plates

| Set | Conditions | Treatments | r | Mean abs. replicate difference (pp) | No change MAE (pp) | Ceiling MAE (pp) | Room (pp) |
|---|---:|---:|---|---:|---:|---:|---|
| plates 6 and 14 (designed replicate pair, 5 uM) | 4,303 | 93 | 0.61 (0.49 to 0.72) | 4.03 | 4.20 | 2.85 | 1.35 (1.00 to 1.77) |
| plate 13 against a partner plate (multi-dose set) | 2,201 | 48 | -0.07 (-0.17 to 0.01) | 5.37 | 3.56 | 3.80 | -0.23 (-0.43 to -0.02) |
| every condition measured twice (first two plates) | 6,458 | 140 | 0.43 (0.28 to 0.55) | 4.47 | 3.97 | 3.16 | 0.81 (0.54 to 1.13) |

ceiling MAE = mean |Δ1 − Δ2| / √2 over conditions measured on two plates: the error left to a predictor that knew each condition's reproducible change exactly; room = no-change MAE − ceiling MAE. Intervals resample treatments.

## Offsets shared within a plate and cell line

Intraclass correlation 0.34 over 280 (plate, line) groups with at least 10 treatments: an SD of 3.26 pp is common to every treatment of a plate and line, against 4.56 pp within it.

After removing that offset (descriptive only), plates 6 and 14 agree at r = 0.53 (0.61 before): part of their agreement is a shift of a cell line shared by many treatments on both plates.

Median change by plate (pp): plate1 +0.03, plate2 +0.37, plate3 -2.90, plate4 -0.14, plate5 -0.48, plate6 -1.22, plate7 +0.15, plate8 +1.43, plate9 -1.81, plate10 +3.73, plate11 +0.67, plate12 -0.74, plate13 -1.77, plate14 -0.08
