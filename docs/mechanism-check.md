# Mechanism check: does a verified mechanism add to dose and potency? (development)

**Decision (registered rule): does not justify an independent test now.** Two of the five criteria fail:

- **Criterion 1 (size of the gain).** Adding the verified mechanism to dose and potency changes error by −0.064 pp. The 95% interval is −0.297 to +0.094, which is short of the 0.10 pp gain required and includes 0.
- **Criterion 4 (concentration).** One compound, Larotrectinib, supplies 155% of the net gain. Plate13 supplies 100.03%.

Mechanism labels do beat shuffled labels (p = 0.014), five mechanism classes contribute, and the gain survives class-held-out training. For QHL's unknown-drug goal, the 1,874 conditions whose parent compound was absent from training show no gain: +0.035 pp (−0.072 to +0.117).

This is development evidence. It is a post hoc follow-up to [PR 16](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/pull/16) on Tahoe-100M conditions that PR 16 already used. It is not an independent test. sci-Plex 3 was not downloaded, CTRPv2 outcomes stay unopened, and PR 16's registered files are unchanged.

Files:
- `experiments/mechanism-check-1/plan.json`: committed before any verification or comparison.
- `amendment-1.json`: reporting rows only, committed before the comparison.
- `mechanism_verification.json`, `potency_verification.json`.
- `result.json`, `result.md`.
- `posthoc-held-out-split.json`: post-run, descriptive.

Code: `src/mechanism_check.py`; tests: `tests/test_mechanism_check.py`.

## 1. Were the mechanism annotations public before 2025-02-19?

PR 16 read mechanisms and potencies from ChEMBL 37, released after the cutoff. Every row was rechecked against **ChEMBL 35**:
- release notes: "prepared on 01/12/2024";
- version table: `ChEMBL_35 2024-12-01`;
- files dated 2024-12-11 on the EBI FTP server;
- dump inside the archive timestamped 2024-12-03.

The MySQL archive (`chembl_35_mysql.tar.gz`) was accepted only after its sha256 matched the release's `checksums.txt`. The 17 GB dump was streamed, and only the rows needed were kept locally.

**Mechanism rows** (all 154 ChEMBL 37 `drug_mechanism` rows for the 123 compounds in the task):

| Status | Rows | Rows with a non-zero mapped direction |
|---|---|---|
| Verified: same molecule family, mechanism, action and target in ChEMBL 35 | 149 | 51 |
| Changed in ChEMBL 35 | 3 | 1 |
| Verified by a dated PubMed source | 0 | 0 |
| Unverified: absent from ChEMBL 35, no qualifying PubMed reference | 2 | 1 |
| ChEMBL 35 rows dropped later | 0 | — |

What changed:

- **Topotecan, mec 1742.** ChEMBL 37 says "DNA topoisomerase I inhibitor" (target CHEMBL1781, direction +1). Before the cutoff, ChEMBL 35's row named the mitochondrial isoform: "DNA topoisomerase I, mitochondrial inhibitor" (CHEMBL2362989). The frozen map gives that 0. Under the registered rule Topotecan's verified direction is therefore 0. This is conservative: topotecan's TOP1 mechanism was on its drug label long before 2025. Topotecan is a training compound, not one of the 2,152.
- **Regorafenib, mec 8645 and 8646.** Only the wording changed ("… inhibitor" was added). Both map to 0 either way.
- **Docetaxel, mec 9960, "Tubulin stabiliser".** Added after ChEMBL 35, so it is unverified. Docetaxel keeps +1 through its verified mec 1103, "Tubulin inhibitor".
- **Lenalidomide, mec 10034.** Unverified; it maps to 0.

Thirty-one compounds keep a non-zero verified direction (32 in ChEMBL 37). Every one of the six compounds among the 2,152 conditions that carries a direction is verified unchanged:

| Compound | Direction | Class |
|---|---|---|
| Abemaciclib | −1 | CDK4/6 |
| Ribociclib | −1 | CDK4/6 |
| Glasdegib | −1 | smoothened |
| Larotrectinib | −1 | TRK |
| Methylprednisolone succinate | −1 | glucocorticoid |
| olaparib | +1 | PARP |

**Potency.** 2,413 of PR 16's 2,613 IC50/GI50 records are in ChEMBL 35 with the same value, type, units and document. The other 200 were added later and are dropped. Compounds with potency go from 57 to 55. Among the 2,152, only two medians move: Larotrectinib (0.0345 → 0.0085 µM) and Abemaciclib (0.582 → 0.624 µM).

## 2. The comparison

**Conditions.** The 2,152 conditions with no drug-and-dose value under cell-state task 1's rule: 46 treatments, 22 compounds, 48 cell lines, plates 13 and 6.

**Folds.** Cell-state task 1's: train on every condition on another plate and in another cell line (95 folds).

**Metric.** Treatment-macro mean absolute error, in pp.

**Models.** Both are fitted by exact weighted least absolute deviations (HiGHS, solved through the dual):
- **DP** = b + b_a·a(dose) + b_d·log10(dose/0.5 µM) + b_n·[no potency], with slopes of either sign.
- **DPM** = DP + w_C·E_C, where E_C = a(dose) × the verified direction and w_C ≥ 0.

**Controls.**
- **M0** predicts zero change.
- **Shuffled labels**: the 123 compounds' directions permuted, 500 times.

**Uncertainty.** The primary interval resamples compounds and cell lines, because doses of one compound share its mechanism. The secondary interval uses task 1's treatments × cell lines.

| Population | Conditions | Compounds | Classes | M0 | DP | DPM | DPM − DP (compounds × lines) | Shuffled p |
|---|---|---|---|---|---|---|---|---|
| All 2,152 | 2,152 | 22 | 5 | 4.126 | 4.288 | 4.225 | −0.064 (−0.297 to +0.094) | 0.014 |
| Compound has a verified direction | 562 | 6 | 5 | 4.651 | 4.800 | 4.286 | −0.514 (−1.124 to +0.054) | 0.002 |
| Compound has no verified direction | 1,590 | 16 | 0 | 3.941 | 4.108 | 4.203 | +0.095 (+0.049 to +0.142) | 0.984 |
| **Parent compound held out entirely** | **1,874** | **20** | **4** | 3.979 | 4.159 | 4.194 | **+0.035 (−0.072 to +0.117)** | 0.916 |
| Known parent, new dose | 184 | 2 | 1 | 5.338 | 5.550 | 4.832 | −0.718 (−1.611 to +0.131) | 0.004 |
| Known parent, same dose under another Tahoe name | 94 | 2 | 1 | 4.656 | 4.353 | 3.621 | −0.732 (−1.743 to +0.004) | 0.002 |

The shuffled p for a subgroup is descriptive (amendment 1). Only the all-2,152 value enters the decision.

Neither model beats zero change on the 2,152:
- DP − M0 is +0.162 pp (+0.072 to +0.264).
- DPM − M0 is +0.098 pp (−0.165 to +0.322).

Dose and potency alone move predictions away from zero for compounds that mostly do little.

Fitted mechanism weight: median w_C = 2.16 pp per unit of a(dose) × direction (range 1.96–2.25 over 95 folds, non-zero in every fold).

### Unknown drugs: parent compound absent from training

This is QHL's unknown-drug case: 1,874 conditions, 20 held-out parent compounds, both plates, 48 cell lines. **Five of the 20 held-out parents carry a verified mechanism direction:**

| Compound | Direction | Class | Conditions |
|---|---|---|---|
| Abemaciclib | −1 | CDK4/6 | 47 |
| Glasdegib | −1 | smoothened | 141 |
| Methylprednisolone succinate | −1 | glucocorticoid | 47 |
| olaparib | +1 | PARP | 47 |
| Ribociclib | −1 | CDK4/6 | 141 |

Across the 1,874 conditions, DPM − DP is +0.035 pp (−0.072 to +0.117; treatments × lines −0.040 to +0.105) and shuffled p is 0.916. The mechanism gives no gain where it matters most.

A post-run descriptive split shows why. It is computed from the registered run's predictions (`python src/mechanism_check.py held-out-split`) and does not enter the decision.

| Held-out parent | Conditions | Compounds | DPM − DP |
|---|---|---|---|
| With a verified direction | 423 | 5 | −0.182 (−0.507 to +0.140) |
| Without a verified direction | 1,451 | 15 | +0.098 (+0.048 to +0.148) |

Adding E_C shifts the fitted intercept and dose slopes, which costs the many compounds without a mechanism. Among the five with one:
- Glasdegib and methylprednisolone improve.
- Abemaciclib and Ribociclib barely move (+0.066 and +0.030 pp). Abemaciclib was tested only at 0.05 µM, where a(dose) is 0.07. Ribociclib's measured changes are small (mean −1.0 pp), leaving little to gain.
- Olaparib gets worse. Its PARP map direction is +1, but Tahoe measured a fall of 5.4 pp in its cycling fraction.

### Known parent compounds

These 278 conditions are Larotrectinib and Rimonabant under salt names that differ from their training entries:
- 184 are at doses the parent never had in training (known parent, new dose).
- 94 are at 5 µM, a dose the parent did have under its other Tahoe name (known parent, same dose).

Both show large gains, but only one compound in them carries a direction: Larotrectinib (TRK). Its measured mean change is −7.6 pp, and DPM cuts its error by 1.5 pp.

Removing the parent from training (the compound-held-out variant) leaves the overall difference at −0.080 (−0.345 to +0.094). So the gain does not come from training on Larotrectinib itself; the direction map applied to one strongly responding compound produces it.

### One row per plate

| Plate | Conditions | Compounds | With verified direction | DP MAE | DPM MAE | DPM − DP (pp) | Share of total gain (unrounded) |
|---|---|---|---|---|---|---|---|
| plate13 | 2,104 | 21 | 6 | 4.297 | 4.232 | −0.065 (−0.306 to +0.095) | 1.0003145625261152 |
| plate6 | 48 | 1 | 0 | 3.889 | 3.890 | +0.001 (−0.000 to +0.002) | −0.00031456252611586946 |

With two plates, the shares of the total gain sum to 1. Whenever both plates gain, the larger share is therefore at least one half. Criterion 4's "no plate supplies more than half" can then pass only on an exact 50/50 split. If one plate worsens, the other supplies more than all of the gain.

Here plate6 holds a single compound with no mechanism (L-Thyroxine). It worsened by 0.001 pp, so plate13 supplies 100.03% of the gain.

- **Both plates improved separately: no.** Plate6 did not improve.
- **Criterion 4: fail.** It fails on compound and class as well: Larotrectinib/TRK supply 155%, and removing Larotrectinib turns the difference to +0.037 pp.

### Where the gain comes from

| Compound | Conditions | Share of net gain | DPM − DP without it |
|---|---|---|---|
| Larotrectinib | 139 | 155% | +0.037 |
| Glasdegib | 141 | 51% | −0.034 |
| Methylprednisolone succinate | 47 | 20% | −0.052 |
| Daptomycin | 140 | 8% | −0.063 |
| Abemaciclib | 47 | −2% | −0.067 |
| Ribociclib | 141 | −3% | −0.070 |
| olaparib | 47 | −9% | −0.071 |
| The 15 other compounds | — | −118% combined | — |

### Training variants and sensitivity

| Variant | DPM − DP, all 2,152 | Compound has a verified direction |
|---|---|---|
| Standard | −0.064 (−0.297 to +0.094) | −0.514 (−1.124 to +0.054) |
| Target's parent compound removed from training | −0.080 (−0.345 to +0.094) | −0.577 (−1.299 to +0.054) |
| Target's mechanism class removed from training | −0.080 (−0.344 to +0.094) | −0.576 (−1.299 to +0.054) |
| Verified rows only (changed rows not used) | −0.064 (−0.297 to +0.094) | — |
| PR 16's ChEMBL 37 directions, unverified | −0.077 (−0.340 to +0.098) | — |

The class-held-out variant is the most informative. With every same-class training compound removed, the gain does not shrink. The weight is learned across classes through the direction map, not from close neighbours.

## 3. Decision criteria (plan.json, unchanged)

| # | Criterion | Result |
|---|---|---|
| 1 | DPM − DP ≤ −0.10 pp with the upper end of the primary interval below 0 | **fail**: −0.064 (−0.297 to +0.094) |
| 2 | Shuffled labels p < 0.05 | pass: p = 0.014 |
| 3 | At least 3 mechanism classes contribute | pass: 5 |
| 4 | No compound, class or plate supplies more than half, and removing the largest leaves DPM − DP < 0 | **fail**: Larotrectinib/TRK 155% (+0.037 without it); plate13 100.03% |
| 5 | DPM − DP < 0 with the class held out of training | pass: −0.080 |

**Verdict: does not justify an independent test now.**

Mechanism labels carry real signal: they beat shuffled labels, and the gain persists across classes. But the net gain over dose and potency is small and uncertain, and one compound supplies all of it. For drugs whose parent was never measured, there is no gain at all. A future attempt would need more held-out compounds with a mechanism than the five here, and a way to add the mechanism term without shifting predictions for compounds that have none.

## Reproduce

Data stays local. The ChEMBL 35 extract and the row-level predictions are in `.data-cache/`, which is git-ignored.

```bash
python src/mechanism_check.py extract
```

```bash
python src/mechanism_check.py verify
```

```bash
python src/mechanism_check.py run --workers 4
```

```bash
python src/mechanism_check.py held-out-split
```

```bash
python tests/test_mechanism_check.py
```

`extract` expects `chembl_35_mysql.tar.gz`, from the ChEMBL 35 release directory on the EBI FTP server, in `.data-cache/chembl-35/`, and checks its sha256. ChEMBL is CC BY-SA 3.0 (EMBL-EBI).
