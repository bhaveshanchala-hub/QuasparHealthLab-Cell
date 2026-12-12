# Tahoe-100M cell-state task 1: result (development)

Question: When a known drug is given at a known dose, can the change in the fraction of cycling cells in each cell line be predicted from information available before treatment, and does adding more profiled cells or more independent conditions make that prediction better?

**Decision (pre-registered rule): not demonstrated.** 95% interval -0.251 to +0.134 pp includes 0.

Release: [tahoebio/Tahoe-100M at 349e2a5](https://huggingface.co/datasets/tahoebio/Tahoe-100M/tree/349e2a55f5538a3e73b32a06c6bdd8e9e87011e8) (CC0). State: RNA-derived cycling fraction (S or G2/M; Tirosh et al. 2016 signature, Seurat rule). Change: treated minus matched vehicle, in percentage points (pp).

## Profiles

QC-passing profiles in the selection 28,423,994; streamed 28,423,994; duplicates removed 0; **analyzed 28,377,741** (26,173,864 treated, 2,203,877 vehicle) from 343 treated wells and 28 vehicle wells on 14 plates; 140 treatments were repeated on two or more plates.

## Profile reconciliation

| Stage | Profiles | Treated / vehicle profiles | Treated / vehicle wells | Plates | Cell lines | Compounds | Drug-dose treatments | Conditions (well x line) |
|---|---:|---|---|---:|---:|---:|---:|---:|
| selected | 28,423,994 | — | 353 / 28 | 14 | 50 | 131 | 186 | — |
| streamed | 28,423,994 | — | — | — | — | — | — | — |
| unique processed | 28,423,994 | 26,218,208 / 2,205,786 | — | — | — | — | — | — |
| analyzed | 28,377,741 | 26,173,864 / 2,203,877 | 343 / 28 | 14 | 48 | 131 | 186 | 16,035 |
| used for training | 24,273,170 | 22,068,339 / 2,204,831 | 297 / 28 | 14 | 48 | 109 | 140 | 13,883 |
| held out | 24,272,216 | 22,068,339 / 2,203,877 | 297 / 28 | 14 | 48 | 109 | 140 | 13,883 |

Leave one plate out: a condition is held out in its own plate's fold and can train the other folds, so 'used for training' and 'held out' overlap across folds; within a fold they never do.
Excluded from analysis: 46,253 profiles (in (well, cell line) groups or vehicle pools with fewer than 100 profiles).

## Primary: held-out plates

Eligible conditions 16,035; covered 13,883 (coverage 86.6%); 140 treatments; 48 cell lines. Mean absolute error in pp (treatment-macro; 95% two-way bootstrap interval):

| Model | MAE (pp) | minus no change (M0) | minus drug and dose (M1) |
|---|---|---|---|
| M0_no_change | 4.01 (3.50 to 4.55) | — | — |
| M1_drug_dose | 4.40 (3.96 to 4.83) | 0.390 (0.131 to 0.648) | — |
| M2_drug_dose_composition | 4.34 (3.85 to 4.85) | 0.336 (0.052 to 0.613) | -0.054 (-0.251 to 0.134) |
| M2b_slope | 4.42 (3.97 to 4.88) | 0.413 (0.121 to 0.705) | 0.023 (-0.114 to 0.176) |

Same 13,883 held-out conditions for every model. Strongest baseline: M0_no_change. **M2 does not beat the strongest baseline (it is worse).**

M2 minus M1: **-0.054 (-0.251 to 0.134)**. M1 minus M0: 0.390 (0.131 to 0.648) (drug and dose hurt). M2b minus M1: 0.023 (-0.114 to 0.176).

References: the same condition measured on another plate 4.45 (3.93 to 5.04) pp on 13,705 conditions (models there: M0 3.99, M1 4.38, M2 4.33, M2b 4.40); sampling floor 1.35 pp; mean absolute measured change 4.01 pp.

## Inputs at prediction time

- M0 no change: nothing
- M1 drug dose: the drug and the dose (one of the checkpoint's treatments)
- M2 drug dose composition: the drug and the dose, and the target cell line's cycling fraction in parallel vehicle controls: DMSO wells of the same line profiled by single-cell RNA at the same 24 h endpoint as treated wells (at least 100 cells), scored with the same signature, rule and control genes. In the benchmark these come from the other plates, never the held-out one.
- M2b slope: the same as M2
- outcome reference: the change is measured against the parallel vehicle controls of the target's own plate and line; they define the outcome and are never a predictor of it
- not an input: no post-treatment expression of the target; no measurement of the target line under the target treatment; no measurement from the held-out plate
- timing: The vehicle controls are untreated parallel cultures measured at the 24 h endpoint, not a time-zero measurement taken before dosing. They are available without treating the target line.

Training behind one held-out prediction (median, min to max): conditions 46 (39 to 697); wells 1 (1 to 15); plates 1 (1 to 13); cell lines 46 (39 to 47); treated profiles 70,034 (10,155 to 1,253,463).

## Do the same control wells supply a predictor and the subtracted reference?

- Held-out targets: no. the target's baseline pools vehicle wells of the other plates; its reference is its own plate's vehicle wells, and a well belongs to one plate (13,883 predictions checked).
- Training conditions: yes. in fitting M2 (and M2b), each training condition's baseline pools the vehicle wells of every plate except the held-out one, including its own plate's vehicle wells, which are also the reference subtracted from its change. The two then share sampling noise. The registered primary keeps this design; the disjoint-control sensitivity analysis removes it. 1,127,516 of 1,127,516 training uses; the shared wells are 7.2% of a baseline's vehicle profiles on average (1.1% to 21.8%).

**sensitivity analysis: disjoint vehicle wells for predictor and reference (not the registered primary)**

| Predictor wells | Covered | M0 | M1 | M2 | M2b | M2 - M1 | M2 - M0 |
|---|---:|---|---|---|---|---|---|
| first half of each plate's vehicle wells (sorted by id) | 13,752 | 4.47 | 4.76 | 4.65 | 4.73 | -0.114 (-0.332 to 0.116) | 0.176 (-0.197 to 0.533) |
| second half of each plate's vehicle wells (sorted by id) | 13,842 | 4.01 | 4.59 | 4.58 | 4.65 | -0.013 (-0.202 to 0.170) | 0.574 (0.310 to 0.837) |

Wells in both roles: 0, 0.

## Across experiments (held-out plates)

| Plate | Conditions | M0 | M1 | M2 |
|---|---:|---|---|---|
| plate1 | 189 | 2.74 | 3.73 | 3.56 |
| plate2 | 143 | 2.36 | 2.55 | 2.47 |
| plate3 | 135 | 6.86 | 6.54 | 6.41 |
| plate4 | 48 | 1.99 | 1.99 | 2.03 |
| plate5 | 286 | 3.25 | 3.98 | 3.76 |
| plate6 | 4,348 | 4.95 | 4.86 | 4.83 |
| plate7 | 639 | 3.04 | 3.51 | 3.52 |
| plate8 | 618 | 3.37 | 3.88 | 4.00 |
| plate9 | 598 | 4.99 | 5.74 | 5.57 |
| plate10 | 139 | 4.37 | 4.47 | 4.66 |
| plate11 | 47 | 1.90 | 1.96 | 1.97 |
| plate12 | 47 | 1.60 | 1.58 | 1.54 |
| plate13 | 2,280 | 3.15 | 4.13 | 3.92 |
| plate14 | 4,366 | 3.54 | 3.99 | 3.99 |

## Scale

Cells per training condition (same held-out conditions; mean of 5 seeds; wells, plates and lines unchanged):

| Cells per condition | Treated profiles behind a prediction | M0 | M1 | M2 |
|---|---:|---|---|---|
| 10 | 460 | 4.01 | 5.27 | 5.26 |
| 25 | 1150 | 4.01 | 4.62 | 4.55 |
| 50 | 2300 | 4.01 | 4.54 | 4.48 |
| 100 | 4600 | 4.01 | 4.45 | 4.40 |
| 200 | 9117 | 4.01 | 4.42 | 4.36 |
| 400 | 17796 | 4.01 | 4.45 | 4.40 |
| all | 75086 | 4.01 | 4.40 | 4.34 |

Independent training conditions (cell lines per treatment, all their cells):

| Training lines | Treated profiles | Wells | Plates | Lines | M0 | M1 | M2 |
|---|---:|---:|---:|---:|---|---|---|
| 2 | 2927 | 1 | 1 | 2 | 4.01 | 5.05 | 5.24 |
| 4 | 5995 | 1 | 1 | 4 | 4.01 | 4.72 | 4.78 |
| 8 | 12106 | 1 | 1 | 8 | 4.01 | 4.56 | 4.55 |
| 16 | 24324 | 1 | 1 | 16 | 4.01 | 4.46 | 4.42 |
| 32 | 48740 | 1 | 1 | 32 | 4.01 | 4.41 | 4.36 |
| all | 70034 | 1 | 1 | 46 | 4.01 | 4.40 | 4.34 |

Full training set per held-out plate: 20,284,797 to 28,166,398 profiles.

## Secondary (descriptive)

| Subset | Conditions | M1 | M2 | M2 - M1 |
|---|---:|---|---|---|
| group:replicate plate pair (6, 14) | 8,714 | 4.42 | 4.41 | -0.012 (-0.230 to 0.201) |
| group:multi-dose set (13 and partners) | 5,169 | 4.35 | 4.22 | -0.134 (-0.327 to 0.040) |
| dose:0.05 uM | 2,280 | 3.78 | 3.70 | -0.080 (-0.281 to 0.086) |
| dose:0.5 uM | 1,744 | 4.06 | 4.02 | -0.036 (-0.234 to 0.146) |
| dose:5 uM | 9,859 | 4.55 | 4.50 | -0.053 (-0.277 to 0.159) |
| state:S | 13,883 | 2.73 | 2.66 | -0.068 (-0.202 to 0.080) |
| state:G2M | 13,883 | 3.02 | 2.98 | -0.041 (-0.130 to 0.028) |

## Controls

- Baselines permuted among lines (20): M2 minus M1 -0.070 pp (range -0.119 to -0.046).
- Planted composition effect: M1 1.39, M2 1.11; M2 minus M1 -0.277 (-0.410 to -0.175) pp.
- Phase agreement with the provider's labels: 84.7% same phase, 88.6% same cycling call (28,423,994 profiles).

## Example (chosen before outcomes)

Abemaciclib at 0.05 uM in A549 (CVCL_0023); [pinned release](https://huggingface.co/datasets/tahoebio/Tahoe-100M/tree/349e2a55f5538a3e73b32a06c6bdd8e9e87011e8).

| Plate | Treated well | Treated cells | Vehicle wells | Vehicle cells | Measured (pp) | M1 (pp) | M2 (pp) | abs. error M0 / M1 / M2 (pp) | Training behind it |
|---|---|---:|---|---:|---|---|---|---|---|
| plate1 | smp_1499 | 1 | smp_1589, smp_1590 | 4,862 | n/a | n/a | n/a | n/a / n/a / n/a | 0 conditions, — wells, — plate(s), — lines |
| plate13 | smp_2647 | 2,451 | smp_2669, smp_2670 | 2,627 | -3.08 | n/a | n/a | n/a / n/a / n/a | 0 conditions, 0 wells, 0 plate(s), 0 lines |

Training status of the held-out predictions:

- compound and dose: not in training
- cell line: not in training conditions for this treatment (left out); its baseline comes from parallel vehicle controls on the other plates
- condition: not in training (its own plate and its own cell line were left out)
- frozen checkpoint: the frozen checkpoint was refitted on every selected plate, so the compound, the cell line and this condition are all in its training

## Reading

Development result on one study. Frozen checkpoint: `experiments/tahoe-cell-state-1/frozen-checkpoint.json` (sha256 44bc25433e6e…), reserved for the independent test named in the plan.
