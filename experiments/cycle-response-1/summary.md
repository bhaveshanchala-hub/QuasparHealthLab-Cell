# cycle-response-1: summary of the records

Written by `python src/cycle_summary.py` from the JSON files in this folder. Percentage points (pp) are of RNA-defined cycling fraction; errors are treatment-macro MAE.

## Three answers

1. **How much did QHL train on?** The response model was fitted on 28,302 well-by-line rows aggregated from 48,650,595 unique RNA profiles (47,201,247 treated, 1,449,348 vehicle): 290 drugs, 226 scaffold groups, 29 cell lines from 29 donors, 1,000 wells, 14 plates, 1 study. Separately, the profile-level encoder took optimiser steps on 47,760,451 unique profiles, each counted once. The two counts overlap and are not added. Imaging, counted apart: 803,853 JUMP well profiles of 112,117 compounds; imaged cells were not counted.
2. **Which pattern replicated?** None. No pathway passed the pre-registered gate. The largest development gain was HALLMARK_HYPOXIA: +0.037 (-0.023 to +0.095) pp over structure and dose, positive in 5 of 5 scaffold folds and 5 of 5 donor folds, but below the 0.055 pp that the best of 50 shuffled gene sets reaches in 1 of 20 shuffles.
3. **How much did it improve prediction for an unfamiliar drug and cell line over the strongest baseline?** It did not. Nothing beat the strongest baseline in development, so the baseline (dose mean (drug-blind, cell-blind)) is the frozen model. On the reserved test (3,811 conditions, 84 drugs, 16 cell lines, all unseen) its error is 4.19 (3.59 to 4.84) pp against 4.21 (3.62 to 4.85) pp for predicting no change: a difference of -0.023 (-0.083 to +0.032) pp.

The reserved test is within-study: same laboratory, plates and assay as training. No independent study was opened.

## Scale, counted once

| Count | RNA profiles |
| --- | ---: |
| Profiles in the release (Tahoe-100M) | 100,648,790 |
| Passing the release's quality filter | 95,624,334 |
| Scored for cell-cycle phase here and earlier, unique identifiers | 95,624,334 |
| Duplicated identifiers across the two scoring runs | 0 |
| Of those, scored by the earlier experiment (inherited scores, no inherited weights) | 28,423,994 |
| Unique profiles behind the response model's training rows | 48,650,595 |
| Unique profiles the profile-level encoder took an optimiser step on | 47,760,451 |

| Block | Rows | Conditions | Drugs | Scaffold groups | Cell lines | Donors | Wells | Plates | Treated profiles |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| development | 28,302 | 24,567 | 290 | 226 | 29 | 29 | 1,000 | 14 | 47,201,247 |
| reserved test | 4,340 | 3,811 | 84 | 76 | 16 | 16 | 287 | 14 | 6,062,570 |
| seen line unseen scaffold | 8,091 | 7,109 | 84 | 76 | 29 | 29 | 287 | 14 | 13,495,155 |
| unseen line seen scaffold | 15,140 | 13,141 | 290 | 226 | 16 | 16 | 1,000 | 14 | 21,209,201 |

### Profile-level stage (CPU, this container)

| Segment | Unique profiles | Wall | Waiting for data | Optimiser | Profiles per hour | Peak RAM |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 926,600 | 4.3 min | 2.6 min | 1.6 min | 13,043,688 | 1.38 GB |
| 2 (resumed) | 2,696,842 | 18.5 min | 9.9 min | 8.6 min | 8,732,236 | 1.48 GB |
| 3 (resumed) | 13,574,506 | 75.0 min | 42.1 min | 32.8 min | 10,852,879 | 1.57 GB |
| 4 (resumed) | 24,975,141 | 114.2 min | 70.4 min | 43.5 min | 13,125,146 | 1.59 GB |
| 5 (resumed) | 5,587,362 | 25.6 min | 16.0 min | 9.5 min | 13,073,784 | 1.59 GB |

Total: 3388 files, 95,624,334 rows read, 47,760,451 unique profiles trained, 974,803 held out, 49,996 optimiser steps, 3.96 h wall. Held-out masked loss 0.3664 after the first file, 0.25259 at the end (predicting zero: 0.45445). Checkpoint sha256 `836b32e0baa61844bf364cd72e02bef10d543e2f751212f8a0d2b91aebc1f9a3`.

Segment 1 ran alone and is the clean CPU rate. Segments 2 and 3 shared the 4 CPUs with the development comparisons, and segment 3 ran at low priority, so their rates are lower bounds. Segments 4 and 5 ran at low priority with nothing else running. The run covers every expression file of the pinned release. The single-cell encoder arm of the comparison used the checkpoint after 256 files (3,623,442 unique profiles, sha256 e8ddd5159b6dec16e103c6994345cb2ff6ae27d6b5c6a2a4ded3b75679a48131), saved before any model was selected; training beyond it was not used by the response model, and segments 4 and 5 ran after the reserved test was scored. The full-release checkpoint has not been evaluated in any comparison.

## Development comparisons (identical rows, both sides held out)

28,302 rows, 867 treatments, 290 drugs, 29 cell lines; each row is predicted by models that saw neither its scaffold fold nor its donor fold. Strongest baseline: **Dose mean (drug-blind, cell-blind)**. Development evidence only.

| Model | MAE, pp (95% interval) | Minus strongest baseline, pp | Settings tried |
| --- | ---: | ---: | ---: |
| No change | 4.232 (3.739 to 4.764) | +0.028 (+0.002 to +0.058) | 1 |
| Dose mean (drug-blind, cell-blind) | 4.205 (3.714 to 4.737) | +0.000 (+0.000 to +0.000) | 1 |
| Structure and dose | 4.261 (3.768 to 4.771) | +0.056 (-0.004 to +0.111) | 6 |
| Structure and expression (kernel) | 4.444 (3.957 to 4.952) | +0.239 (+0.079 to +0.401) | 6 |
| Structure and expression (boosted trees) | 4.722 (4.118 to 5.374) | +0.518 (+0.213 to +0.903) | 6 |
| plus pathway activity | 4.380 (3.900 to 4.888) | +0.175 (+0.018 to +0.336) | 6 |
| plus dose by pathway | 4.396 (3.917 to 4.903) | +0.191 (+0.023 to +0.358) | 6 |
| Single-cell encoder for the cell | 4.300 (3.833 to 4.793) | +0.095 (-0.018 to +0.212) | 6 |
| Morphology pretraining (JUMP) | 4.411 (3.921 to 4.935) | +0.206 (+0.120 to +0.291) | 6 |
| Compact classical network (41 parameters) | 4.659 (4.139 to 5.232) | +0.455 (+0.231 to +0.759) | 2 |
| Simulated 6-qubit circuit (43 parameters) | 4.396 (3.868 to 4.960) | +0.191 (+0.053 to +0.379) | 2 |

Selected by the plan's rule: **Dose mean (drug-blind, cell-blind)** (lowest development error).

### Shuffled pathway control

| Family | Real pathways, pp | Shuffled: min / median / max, pp | Shuffles at least as good as real |
| --- | ---: | ---: | ---: |
| plus pathway activity | 4.380 | 4.245 / 4.316 / 4.373 | 20 of 20 |
| plus dose by pathway | 4.396 | 4.237 / 4.321 / 4.382 | 20 of 20 |

### Quantum idea against its matched classical model

Same six inputs, rows, optimiser, epochs, learning rates and seeds. Simulated circuit minus classical network: -0.264 (-0.561 to -0.021) pp (43 against 41 parameters). Exact statevector simulation on a classical computer; no quantum hardware, shots or noise.

### One pathway at a time (gain over structure and dose)

Gate: positive in at least 4 of 5 scaffold folds and 4 of 5 donor folds, above the 95th percentile of the best shuffled gain (0.055 pp over 20 shuffles), and still positive without the top drug and without the top plate. 26 of 50 pathways have a positive gain; brought forward: none.

| Pathway | Gain, pp (95% interval) | Scaffold folds positive | Donor folds positive | Above shuffled 95th |
| --- | ---: | ---: | ---: | --- |
| hypoxia | +0.037 (-0.023 to +0.095) | 5 of 5 | 5 of 5 | no |
| epithelial mesenchymal transition | +0.031 (-0.036 to +0.105) | 5 of 5 | 4 of 5 | no |
| apical junction | +0.026 (-0.051 to +0.095) | 5 of 5 | 3 of 5 | no |
| myogenesis | +0.026 (-0.043 to +0.093) | 5 of 5 | 4 of 5 | no |
| tnfa signaling via nfkb | +0.024 (-0.039 to +0.081) | 5 of 5 | 4 of 5 | no |
| il6 jak stat3 signaling | +0.022 (-0.042 to +0.080) | 5 of 5 | 4 of 5 | no |
| glycolysis | +0.017 (-0.031 to +0.062) | 4 of 5 | 4 of 5 | no |
| allograft rejection | +0.017 (-0.050 to +0.076) | 5 of 5 | 2 of 5 | no |

Where each fails: the fold-by-fold gains of all 50 pathways are in `development.json`.

### Why the ceiling is low (post hoc, descriptive)

- Two wells of the same drug, dose and cell line differ by 4.28 pp on average across plates (6,556 pairs) and 4.60 pp on the same plate (224 pairs).
- Counting noise alone (finite cells per well) accounts for 1.35 pp.
- Knowing the same treatment in other cell lines: 3.35 pp. Knowing the same line under other scaffolds: 3.99 pp. Both: 3.04 pp. No change on those rows: 4.21 pp.

### Depth against breadth

![Development error against cells per well and against independent drugs, cell lines and plates](../../docs/images/cycle-response-scaling.svg)

| Training data | Dose mean (drug-blind, cell-blind) | Structure and dose |
| --- | ---: | ---: |
| cells per well ≤ 25 (727,850 profiles) | 4.193 | 4.271 |
| cells per well ≤ 50 (1,455,700 profiles) | 4.176 | 4.253 |
| cells per well ≤ 100 (2,911,156 profiles) | 4.147 | 4.216 |
| cells per well ≤ 200 (5,777,579 profiles) | 4.147 | 4.215 |
| cells per well ≤ 400 (11,293,774 profiles) | 4.145 | 4.213 |
| cells per well ≤ all (48,650,595 profiles) | 4.143 | 4.207 |
| training drugs 16 | 4.372 | 4.412 |
| training drugs 32 | 4.224 | 4.317 |
| training drugs 64 | 4.163 | 4.214 |
| training drugs 128 | 4.141 | 4.213 |
| training drugs 200 | 4.139 | 4.212 |
| training drugs all | 4.143 | 4.207 |
| training lines 6 | 4.197 | 4.217 |
| training lines 12 | 4.157 | 4.203 |
| training lines 18 | 4.151 | 4.201 |
| training lines all | 4.143 | 4.207 |
| training plates 2 | 4.308 | 4.320 |
| training plates 4 | 4.336 | 4.356 |
| training plates 8 | 4.246 | 4.275 |
| training plates all | 4.143 | 4.207 |

## Frozen checkpoint

`cycle-response-1.npz`, 3,586,456 bytes, sha256 `80a22cd6d4e887e94e3924947cd4d4ec561d0404b1db055db64a424fdb997cb4`, frozen 2026-12-05T07:29:55Z. Selected: Dose mean (drug-blind, cell-blind); strongest baseline: Dose mean (drug-blind, cell-blind). Reloaded from disk and checked before the reserved rows were assembled.

## The reserved test (scored once)

Scored 2026-12-05T07:31:14Z with checkpoint `80a22cd6d4e887e9…`. A within-study test: reserved scaffolds and donors of Tahoe-100M, same laboratory and assay as training. Rows in wells analysed before the freeze are development evidence and are reported separately. No independent study was opened.

| Block | Rows | Conditions | Drugs | Cell lines | No change | Dose mean (drug-blind, cell-blind) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Unseen scaffold and unseen donor** | 4,340 | 3,811 | 84 | 16 | 4.21 (3.62 to 4.85) | 4.19 (3.59 to 4.84) |
| Unseen scaffold, seen line | 8,091 | 7,109 | 84 | 29 | 3.95 (3.50 to 4.48) | 3.90 (3.43 to 4.43) |
| Seen scaffold, unseen donor | 15,140 | 13,141 | 290 | 16 | 4.45 (3.84 to 5.10) | 4.44 (3.84 to 5.08) |

- Selected minus strongest baseline: +0.000 (+0.000 to +0.000) pp; selected minus no change: -0.023 (-0.083 to +0.032) pp.
- Intervals: the nominal 80% interval covered 78.8% of reserved rows and the nominal 95% interval 94.8% (half-widths at 0.05 / 0.5 / 5 µM: 5.80 / 5.61 / 6.76 pp at 80%, 10.03 / 11.03 / 14.68 pp at 95%).
- Withheld: 486 of 4,340 reserved rows (11.2%): 214 for an unfamiliar structure, 286 for an unfamiliar cell profile.
- Error where a prediction is given: 4.24 pp; where it is withheld: 3.87 pp.
- Wells whose counts existed before the freeze (1,081 rows, development evidence): 3.88 pp; wells first scored after it (3,259 rows): 4.24 pp.

## Against CellGemma's scale

CellGemma's model card states no training cell count; the 564 million figure was found only in secondary summaries and is unverified here. QHL's RNA count for this experiment is the 48,650,595 profiles above, all from one study. The public human RNA pool audited by index (CELLxGENE, Human Cell Atlas, scBaseCount, Tahoe-100M) is at most 559,623,833 profiles after removing the overlaps the indexes flag; none of it beyond Tahoe-100M was downloaded or trained on. Weights comparison: not run. The card lists Tahoe-100M, the study this experiment's outcomes come from, in the model's fine-tuning data, and it does not say which wells or drugs were held out, so the overlap with QHL's reserved scaffolds and donors cannot be removed. It also lists the sealed sci-Plex 3 study.
