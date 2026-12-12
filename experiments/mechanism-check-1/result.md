# Mechanism check: does verified mechanism add to dose and potency?

_Development evidence (post hoc follow-up to PR 16). Conditions, folds and metric are cell-state task 1's; mechanism and potency are restricted to what ChEMBL 35 (prepared 2024-12-01) documented. Not an independent test._

**Decision: does not justify an independent test now.** Failed: 1_gain_at_least_0.10_pp_and_interval_below_0, 4_no_single_compound_class_or_plate_supplies_over_half.

## Verification against ChEMBL 35 (prepared 2024-12-01)

ChEMBL 37 mechanism rows for the 123 task compounds: 154. Verified 149, changed 3, verified by a dated source 0, unverified 2; ChEMBL 35 rows dropped later: 0.

Rows with a non-zero mapped direction: verified 51, changed 1, verified_by_dated_source 0, unverified 1.

Potency: 2613 IC50/GI50 records; verified 2413, activity absent from ChEMBL 35 200. Compounds with potency 57 -> 55.

## The 2,152 conditions without drug-and-dose training support

Treatment-macro MAE in pp; intervals resample compounds and cell lines (primary).

| Population | Conditions | Compounds | Classes | Plates | M0 | DP | DPM | DPM - DP | DPM - DP (treatment x line) |
|---|---|---|---|---|---|---|---|---|---|
| uncovered (all 2,152) | 2,152 | 22 | 5 | 2 | 4.126 | 4.288 | 4.225 | -0.064 (-0.297 to +0.094) | -0.064 (-0.204 to +0.052) |
| uncovered, compound has a non-zero verified direction | 562 | 6 | 5 | 1 | 4.651 | 4.800 | 4.286 | -0.514 (-1.124 to +0.054) | -0.514 (-0.937 to -0.140) |
| uncovered, compound has no verified direction | 1,590 | 16 | 0 | 2 | 3.941 | 4.108 | 4.203 | +0.095 (+0.049 to +0.142) | +0.095 (+0.050 to +0.142) |
| uncovered, compound held out entirely | 1,874 | 20 | 4 | 2 | 3.979 | 4.159 | 4.194 | +0.035 (-0.072 to +0.117) | +0.035 (-0.040 to +0.105) |
| uncovered, known compound: untested dose | 184 | 2 | 1 | 1 | 5.338 | 5.550 | 4.832 | -0.718 (-1.611 to +0.131) | -0.718 (-1.625 to +0.118) |
| uncovered, known compound: same dose under another Tahoe name | 94 | 2 | 1 | 1 | 4.656 | 4.353 | 3.621 | -0.732 (-1.743 to +0.004) | -0.732 (-1.712 to +0.004) |

Shuffled mechanism labels (500 permutations): DPM - DP -0.064 observed vs +0.006 mean shuffled (95% range -0.045 to +0.093); one-sided p = 0.014.

Shuffled labels within each population (same permutations; descriptive, amendment 1):

| Population | Observed DPM - DP | Shuffled mean | Shuffled 95% range | p |
|---|---|---|---|---|
| uncovered (all 2,152) | -0.064 | +0.006 | -0.045 to +0.093 | 0.014 |
| uncovered, compound has a non-zero verified direction | -0.514 | +0.011 | -0.123 to +0.196 | 0.002 |
| uncovered, compound has no verified direction | +0.095 | +0.005 | -0.044 to +0.078 | 0.984 |
| uncovered, compound held out entirely | +0.035 | +0.006 | -0.035 to +0.078 | 0.916 |
| uncovered, known compound: untested dose | -0.718 | +0.012 | -0.261 to +0.420 | 0.004 |
| uncovered, known compound: same dose under another Tahoe name | -0.732 | +0.012 | -0.242 to +0.386 | 0.002 |

## Unknown drugs: the conditions whose parent compound was absent from training

1,874 conditions, 20 held-out parent compounds, 2 plate(s), 48 cell lines. Of the held-out parents, **5** carry a non-zero verified mechanism direction: Abemaciclib (CDK4/6, direction -1, 47 conditions); Glasdegib (smoothened, direction -1, 141 conditions); Methylprednisolone succinate (glucocorticoid, direction -1, 47 conditions); olaparib (PARP, direction +1, 47 conditions); Ribociclib (CDK4/6, direction -1, 141 conditions).

- M0 3.979; DP 4.159; DPM 4.194 pp
- DPM - DP +0.035 (-0.072 to +0.117) (compounds x lines); +0.035 (-0.040 to +0.105) (treatments x lines)
- DPM - M0 +0.215 (+0.064 to +0.379); DP - M0 +0.180 (+0.079 to +0.298)
- shuffled labels: p = 0.916

Known parent compounds are reported apart: 'known compound: untested dose' (known parent, new dose) and 'known compound: same dose under another Tahoe name' (known parent, same dose) in the table above.

## One row per plate

| Plate | Conditions | Compounds | With verified direction | DP MAE | DPM MAE | DPM - DP (pp) | Share of total gain (unrounded) |
|---|---|---|---|---|---|---|---|
| plate13 | 2,104 | 21 | 6 | 4.297 | 4.232 | -0.065 (-0.306 to +0.095) | 1.0003145625261152 |
| plate6 | 48 | 1 | 0 | 3.889 | 3.890 | +0.001 (-0.000 to +0.002) | -0.00031456252611586946 |

With two plates the shares of the total gain sum to 1, so the larger share is at least one half whenever both plates gain; criterion 4's 'no plate supplies more than half' can then pass only on an exact 50/50 split, and if one plate worsens the other supplies more than all of the gain. Whether both plates improved is reported separately from whether criterion 4 passed.

- Both plates improved separately: **no**
- Criterion 4 (no compound, class or plate over half of the gain): **fail**

## Where the gain comes from

**by compound**

| Group | Conditions | Share of gain | DPM - DP without it |
|---|---|---|---|
| Larotrectinib | 139 | 155% | +0.037 |
| Glasdegib | 141 | 51% | -0.034 |
| Methylprednisolone succinate | 47 | 20% | -0.052 |
| Daptomycin | 140 | 8% | -0.063 |
| c-Kit-IN-1 | 47 | 1% | -0.064 |
| L-Thyroxine (sodium salt pentahydrate) | 48 | -0% | -0.065 |
| Abemaciclib | 47 | -2% | -0.067 |
| Ribociclib | 141 | -3% | -0.070 |

**by mechanism class**

| Group | Conditions | Share of gain | DPM - DP without it |
|---|---|---|---|
| TRK | 139 | 155% | +0.037 |
| smoothened | 141 | 51% | -0.034 |
| glucocorticoid | 47 | 20% | -0.052 |
| CDK4/6 | 188 | -5% | -0.073 |
| PARP | 47 | -9% | -0.071 |
| none | 1,590 | -111% | -0.514 |

**by plate**

| Group | Conditions | Share of gain | DPM - DP without it |
|---|---|---|---|
| plate13 | 2,104 | 100% | +0.001 |
| plate6 | 48 | -0% | -0.065 |

## Training variants

- compound held out (278 targets refitted): DPM - DP -0.080 (-0.345 to +0.094) on all 2,152; -0.577 (-1.299 to +0.054) where the compound has a verified direction
- class held out (562 targets refitted): DPM - DP -0.080 (-0.344 to +0.094) on all 2,152; -0.576 (-1.299 to +0.054) where the compound has a verified direction
- verified rows only: -0.064 (-0.297 to +0.094)
- PR 16's ChEMBL 37 directions (unverified): -0.077 (-0.340 to +0.098)

## Decision criteria (plan.json)

- FAIL: 1 gain at least 0.10 pp and interval below 0
- pass: 2 beats shuffled labels p below 0.05
- pass: 3 at least 3 mechanism classes
- FAIL: 4 no single compound class or plate supplies over half
- pass: 5 gain survives class held out training

