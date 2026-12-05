# cycle-response-1: predicting a change in cycling fraction for an unfamiliar drug and cell line

**Question.** Given a drug's chemical structure, its dose, a 24 h exposure and a
cancer cell line's untreated RNA profile, can QHL predict the change in the
percentage of cells that are cycling, when both the drug's scaffold and the
cell line's donor are absent from training?

This page is the record of that experiment: what was fixed before fitting,
what was trained and on how much, every comparison, the one reserved test, and
how to reproduce it. The plan is `experiments/cycle-response-1/plan.json`,
committed before any model was fitted. Research use only; nothing here is a
treatment recommendation.

**Result.** No model beat predicting the average change at each dose, so that
baseline is the frozen model. On the reserved test (3,811 conditions, 84 drugs
on unseen scaffolds, 16 cell lines from unseen donors) it scored 4.19 pp
(95% interval 3.59 to 4.84) against 4.21 pp (3.62 to 4.85) for predicting no
change: a difference of −0.023 pp (−0.083 to +0.032). No pathway pattern
passed the pre-registered gate. Every number on this page is generated into
[`experiments/cycle-response-1/summary.md`](../experiments/cycle-response-1/summary.md)
from the committed records.

## What is predicted

| | |
| --- | --- |
| Outcome | 100 × (cycling fraction in the treated well − cycling fraction of the same cell line in the same plate's vehicle wells), in percentage points (pp) |
| Cycling | cells whose RNA scores as S or G2/M under the frozen rule of `tahoe-cell-state-1`; an RNA-derived estimate, not a direct cell-cycle measurement and not viability |
| Study | Tahoe-100M, 24 h exposure, doses 0.05, 0.5 and 5 µM, 14 plates |
| Unit of analysis | one treated well × cell line with at least 100 treated cells and 100 matched vehicle cells |

## What the model may see

Only inputs a researcher has before treating anything:

- the drug's structure: Morgan fingerprint (radius 2, 2,048 bits) of the
  largest fragment;
- the dose (log10 µM) and the exposure (24 h only);
- the cell line's untreated expression: DepMap 24Q4 log2(TPM+1), reduced to 32
  principal components and 50 MSigDB Hallmark pathway activities. Scaling and
  components come from DepMap models that are not Tahoe lines.

Tahoe's vehicle wells are harvested at the same time as the treated wells.
They are the comparison the outcome is defined against. They are never a model
input and are not called pretreatment expression.

## Splits, fixed before fitting

Drugs are grouped by Bemis–Murcko scaffold and cell lines by donor (DepMap
patient). Groups are ordered by a hash of the experiment name and the group,
so no outcome could influence the split. A quarter of scaffold groups and
three tenths of donor groups are reserved; the rest are in five development
folds each. `experiments/cycle-response-1/splits.json` lists every drug and
line; `python src/cycle_response.py freeze --check` reproduces it.

| Block | Scaffold | Donor | Rows (well × line) | Conditions | Drugs | Scaffold groups | Cell lines = donors | Wells | Plates |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| development | seen | seen | 28,302 | 24,567 | 290 | 226 | 29 | 1,000 | 14 |
| **reserved test** | **unseen** | **unseen** | 4,340 | 3,811 | 84 | 76 | 16 | 287 | 14 |
| unseen scaffold only | unseen | seen | 8,091 | 7,109 | 84 | 76 | 29 | 287 | 14 |
| unseen donor only | seen | unseen | 15,140 | 13,141 | 290 | 226 | 16 | 1,000 | 14 |

A well holds one drug at one dose, so a well and all its replicates fall in
one scaffold group. Plates cannot be reserved as well: every plate carries
both development and reserved drugs, and its vehicle wells serve both. The
reserved test is therefore a **within-study** test (same laboratory, plates
and assay), and the page says so wherever its number appears.

Of the 4,340 reserved rows, 1,081 lie in wells whose cycling counts an earlier
QHL experiment (`tahoe-cell-state-1`) had already computed; 3,259 were scored
for the first time here. The result is reported for both parts.

## Kept sealed

sci-Plex 3 and CTRPv2 are not downloaded, opened or read by this experiment.
No independent study was opened. MIX-Seq is named in the plan as a candidate
by its metadata only; it would be opened after this checkpoint is frozen and
only for drug and cell pairs outside training.

## How much was trained on

| Count | Value |
| --- | ---: |
| RNA profiles in the release | 100,648,790 |
| Passing the release's quality filter, each scored once (0 duplicate identifiers) | 95,624,334 |
| Unique profiles behind the response model's training rows | 48,650,595 (47,201,247 treated, 1,449,348 vehicle) |
| Aggregated training rows (well × line) | 28,302 |
| Drugs / scaffold groups | 290 / 226 |
| Cell lines = donors | 29 |
| Wells / plates / studies | 1,000 / 14 / 1 |
| Profile-level encoder: unique profiles that took an optimiser step | 47,760,451 (all 3,388 files, 95,624,334 rows read, 3.96 h on 4 CPUs) |
| Inherited weights | none; 28,423,994 profiles reuse cell-cycle scores from `tahoe-cell-state-1` |
| Imaging, counted apart | 803,853 JUMP well profiles of 112,117 compounds; imaged cells not counted |

The response model sees one number per well and line, so its 48.7 million
profiles reach it as 28,302 rows. The encoder's profiles are a subset of the
same release and are not added to that count. A profile is counted once
however many passes or epochs touch it. The audit of other public sources
(CELLxGENE, Human Cell Atlas, scBaseCount; at most 559,623,833 eligible human
RNA profiles after removing indexed overlaps, none of them downloaded here) is
in `experiments/cycle-response-1/sources.json`.

## What was compared (development evidence)

All models were scored on the same 28,302 development rows, each row
predicted by a fit that saw neither its scaffold fold nor its donor fold.
Tahoe-100M had been inspected by earlier QHL experiments, so these are
development results, not a test.

| Model | Error, pp | Minus dose mean, pp (95% interval) |
| --- | ---: | ---: |
| No change | 4.232 | +0.028 (+0.002 to +0.058) |
| **Dose mean** (no drug or cell information) | **4.205** | |
| Structure and dose | 4.261 | +0.056 (−0.004 to +0.111) |
| Single-cell encoder for the cell | 4.300 | +0.095 (−0.018 to +0.212) |
| Structure, dose and pathway activity | 4.380 | +0.175 (+0.018 to +0.336) |
| Structure, dose and dose-by-pathway | 4.396 | +0.191 (+0.023 to +0.358) |
| Simulated 6-qubit circuit, 43 parameters | 4.396 | +0.191 (+0.053 to +0.379) |
| Morphology pretraining (JUMP) | 4.411 | +0.206 (+0.120 to +0.291) |
| Structure and expression, kernel | 4.444 | +0.239 (+0.079 to +0.401) |
| Compact classical network, 41 parameters | 4.659 | +0.455 (+0.231 to +0.759) |
| Structure and expression, boosted trees | 4.722 | +0.518 (+0.213 to +0.903) |

- **Pathways.** Shuffling which genes belong to which pathway gave a lower
  error than the real assignments in 20 of 20 shuffles, for both pathway
  models. One pathway at a time, the largest gain over structure and dose was
  hypoxia, +0.037 pp (−0.023 to +0.095), positive in all five scaffold folds
  and all five donor folds, but below the 0.055 pp that the best of 50
  shuffled gene sets reaches by chance. None was brought forward.
- **Quantum idea.** On the same six inputs, rows, seeds and learning rates, the
  simulated circuit was 0.264 pp better than the matched classical network
  (−0.561 to −0.021). Both were worse than predicting no change, so this is a
  difference between two models that do not work here, not evidence for the
  circuit. It is an exact simulation on a classical computer.
- **Morphology.** Structure → JUMP morphology was learned on 112,117
  compounds after removing every scaffold shared with a Tahoe drug (held-out
  R² 0.04). Adding it made RNA predictions in the Tahoe lines worse.

### Why nothing beat the dose mean (post hoc, descriptive)

Two wells of the same drug, dose and cell line differ by 4.28 pp on average
across plates (6,556 pairs) and 4.60 pp on the same plate (224 pairs), about
as much as the no-change error itself. Finite cell counts explain only
1.35 pp of that. Most of the measured change in a single well is therefore
well-to-well variation that no pretreatment input can predict. When the same
treatment has been measured in other lines the error falls to 3.35 pp; the
same line under other scaffolds gives 3.99 pp.

### More cells, or more independent experiments?

![Development error against cells per well and against independent drugs, cell lines and plates](images/cycle-response-scaling.svg)

Going from 25 cells per well to all of them moves the error by 0.05 pp, and
nothing changes after 100 cells. Going from 16 to 64 training drugs moves it
by 0.21 pp, and from 2 to 14 plates by 0.17 pp. From 6 training lines to all
of them it moves by 0.05 pp. Independent drugs and plates matter most; deeper
wells matter least. These curves use five of the 25 fold cells, so their
"all" point (4.14 pp) is not the table's 4.205 pp.

## The reserved test (scored once, within-study)

The checkpoint (sha256
`80a22cd6d4e887e94e3924947cd4d4ec561d0404b1db055db64a424fdb997cb4`) was
committed and pushed before the reserved rows were assembled.

| Block | Conditions | No change, pp | Dose mean, pp |
| --- | ---: | ---: | ---: |
| **Unseen scaffold and unseen donor** | 3,811 | 4.21 (3.62 to 4.85) | 4.19 (3.59 to 4.84) |
| Unseen scaffold, seen line | 7,109 | 3.95 (3.50 to 4.48) | 3.90 (3.43 to 4.43) |
| Seen scaffold, unseen donor | 13,141 | 4.45 (3.84 to 5.10) | 4.44 (3.84 to 5.08) |

- The nominal 80% interval covered 78.8% of reserved rows; the 95% interval
  94.8%.
- The model withheld 486 of 4,340 reserved rows (11.2%): 214 for an
  unfamiliar structure, 286 for an unfamiliar cell profile. Its error was
  not higher on the withheld rows (3.87 pp) than on the answered ones
  (4.24 pp), so the withholding rule marks unfamiliar inputs; it did not find
  the hard ones.
- In the 1,081 rows whose wells had been scored before the freeze the error
  was 3.88 pp; in the 3,259 first scored afterwards, 4.24 pp.

## CellGemma

CellGemma's model card states no training cell count; the 564 million figure
appears only in secondary summaries and is unverified here. The card lists
Tahoe-100M and sci-Plex 3 in its fine-tuning data. Tahoe-100M is the study
this experiment's outcomes come from, so its released weights could not be a
clean comparison on these rows, and the comparison was not run.

## Using the frozen model

In the workspace, **Compare** step 6 takes a SMILES, a dose, the exposure and
an expression file of untreated cells (gene symbol and value, log2(TPM+1) or
TPM). It shows the predicted change with 80% and 95% intervals, the closest
measured experiments in training, the cells' pathway activity (labelled a
hypothesis; the selected model does not use it) and the model's record on the
reserved test. Because the selected model is the dose mean, the number
depends on the dose only and the page says so. A prediction is withheld, with
the reason and no number, for an unreadable structure, an exposure other than
24 h, a dose outside 0.05 to 5 µM, fewer than 80% of the panel genes, or a
structure or cell profile beyond the thresholds frozen with the checkpoint.

One input check was added after the reserved test: a file whose values are
not a cell's log2(TPM+1) profile (raw TPM entered as log values, a constant
column) is withheld when it lies more than 1.5 times as far from the
reference as the most unusual training line. No training or reserved line
comes near that limit (largest 6.4 against a limit of 9.1), so no reported
number depends on it.

```bash
python src/cycle_response.py predict --smiles "CC(=O)Nc1ccc(O)cc1" --dose-um 0.5 --exposure-h 24 --expression untreated.tsv
```

The checkpoint is 3.6 MB and is kept out of the repository; the commands
below rebuild it.

## Reproduce

Needs `requirements.txt`, about 250 GB of streamed downloads (only
per-cell phase scores are kept; 86 minutes here) and about five hours on four
CPUs in all, after the earlier experiment's own run (`cell_state.py run`),
whose per-cell scores are reused.

```bash
python src/cycle_response.py freeze --check
```

```bash
python src/cell_state.py run
```

```bash
python src/cycle_response.py stream
```

```bash
python src/cycle_response.py build
```

```bash
python src/cycle_pretrain.py train --shards 256 --out .data-cache/cycle-response-1/runs/pilot
```

```bash
python src/cycle_pretrain.py embed --out .data-cache/cycle-response-1/runs/pilot --features .data-cache/cycle-response-1/features.npz
```

```bash
python src/cycle_morphology.py build
```

```bash
python src/cycle_response.py develop --stage families morphology encoder scan shuffled gbm compact report curves diagnostics report
```

```bash
python src/cycle_response.py freeze-model
```

```bash
python src/cycle_response.py test
```

```bash
python src/cycle_summary.py
```

```bash
python tests/test_cycle_response.py
```

`report` runs twice because the curves are drawn for the models the first
report selects. `freeze-model` writes the digest of the checkpoint it builds
to `checkpoint.json`, and `test` refuses to run unless the file on disk
matches it. A rebuilt checkpoint has its own digest (the archive stores the
time it was written); compare the numbers, not the digest. The GPU benchmark of the profile-level trainer is described in
[gpu-benchmark.md](gpu-benchmark.md).

## Limits

- One study, one laboratory, one exposure time, three doses. The reserved
  test is within-study; no independent study was opened.
- Cycling is an RNA-derived state estimate, not a measured cell-cycle
  distribution and not viability.
- Cell-line expression is DepMap bulk RNA of the untreated line, not the
  same culture that was treated.
- Scaffold and donor grouping do not remove every similarity: related
  chemotypes and lines of the same tissue remain on both sides.
- The encoder arm of the comparison used the profile-level encoder's
  3.6-million-profile checkpoint. The encoder later finished the whole
  release (47.8 million profiles), after the reserved test was scored; that
  checkpoint has not been evaluated in any comparison.

## What this suggests next

The limit here is the outcome, not the model or the number of cells: one
well's cycling fraction moves by about 4 pp between replicates. The next
experiment should predict a replicate-averaged outcome (conditions with at
least two wells: 3,253 in the development block) or a larger effect such as
viability, and should add independent drugs, lines and studies rather than
depth per well.
