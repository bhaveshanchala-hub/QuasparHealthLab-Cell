# Cell-state task 1: predicting the change in cycling cells after a known drug

**Question.** When a known drug is given at a known dose, can the change in
the fraction of cycling cells in each cell line be predicted from information
available before treatment? And does more data help: more profiled cells per
condition, or more independent conditions?

**State.** An *RNA-derived state estimate*: a cell counts as cycling when its
single-cell RNA puts it in S or G2/M phase by the Tirosh et al. 2016 signature
(43 S-phase and 54 G2/M genes) and Seurat's cell-cycle scoring rule. It is not
a DNA-content or EdU measurement.

**Short answer (development result, one study): no.** On held-out plates,
predicting *no change* was the most accurate model. Its mean absolute error
was 4.01 pp. The drug-and-dose model had 4.40 pp, and adding the cell line's
baseline cycling fraction gave 4.34 pp. **The larger dataset did not beat the
strongest baseline.** More cells per condition and more independent
conditions both lowered the models' error, but never below no change. The
registered decision is "not demonstrated": baseline state minus drug and dose
is −0.054 pp, with a 95% interval of −0.251 to +0.134.

Files:

- Plan, committed before any state or change was computed:
  [`plan.json`](../experiments/tahoe-cell-state-1/plan.json).
- Addendum, committed before any outcome:
  [`addendum-1.json`](../experiments/tahoe-cell-state-1/addendum-1.json).
- Result: [`result.json`](../experiments/tahoe-cell-state-1/result.json) and
  [`result.md`](../experiments/tahoe-cell-state-1/result.md).
- Frozen checkpoint:
  [`frozen-checkpoint.json`](../experiments/tahoe-cell-state-1/frozen-checkpoint.json),
  sha256 `44bc25433e6e321e28be61d61121fd614f0c154f4c40d4a3a18ab49384f6d353`.

## Data and selection

### Release

- Tahoe-100M (Tahoe Therapeutics; Zhang et al., bioRxiv 2025,
  doi:10.1101/2025.02.20.639398), CC0.
- Read at one pinned revision:
  [`349e2a5`](https://huggingface.co/datasets/tahoebio/Tahoe-100M/tree/349e2a55f5538a3e73b32a06c6bdd8e9e87011e8).
- Design: fourteen 96-well plates. Each well pools up to 50 cancer cell
  lines. 379 drugs at 0.05, 0.5 and 5 µM. Two DMSO vehicle wells per plate.
  24 h exposure.
- The expression files hold the 95,624,334 profiles that pass the release's
  QC (`pass_filter == full`).

### Selection: complete experimental groups, not the first rows

The selection was chosen from sample metadata before any expression was read.
It takes:

- every well of plates 6 and 14 (a replicate pair: 93 drugs at 5 µM on both);
- every well of plate 13;
- every well on another plate whose drug and dose is also on plate 13;
- every vehicle well of each contributing plate.

That gives:

- 381 wells: 353 treated and 28 vehicle;
- 14 plates;
- 131 unique compounds and 186 drug-dose treatments, of which 150 were given
  on two or more plates;
- 28,423,994 QC-passing profiles.

### Streaming

- Only the parquet row groups that can hold a selected well are fetched, by
  HTTP range requests at the pinned revision.
- Each row group is decoded in memory and reduced to two scores and a phase
  per cell. Expression is never stored.
- Cell identifiers (`BARCODE_SUB_LIB_ID`) are deduplicated.
- Every (well, cell line) count is checked against the release's cell table:
  18,891 checked, 0 mismatched.

### When a profile counts as analyzed

A profile counts as analyzed only when its state entered an eligible
condition's treated or vehicle fraction, and so a computed change.

## Profiles: selected, processed, analyzed, trained on, held out

| Stage | Profiles | Treated / vehicle profiles | Treated / vehicle wells | Plates | Cell lines | Unique compounds | Drug-dose treatments | Conditions (well × line) |
|---|---:|---|---|---:|---:|---:|---:|---:|
| selected | 28,423,994 | — | 353 / 28 | 14 | 50 | 131 | 186 | — |
| streamed | 28,423,994 | — | — | — | — | — | — | — |
| unique processed | 28,423,994 | 26,218,208 / 2,205,786 | — | — | — | — | — | — |
| analyzed | 28,377,741 | 26,173,864 / 2,203,877 | 343 / 28 | 14 | 48 | 131 | 186 | 16,035 |
| used for training | 24,273,170 | 22,068,339 / 2,204,831 | 297 / 28 | 14 | 48 | 109 | 140 | 13,883 |
| held out | 24,272,216 | 22,068,339 / 2,203,877 | 297 / 28 | 14 | 48 | 109 | 140 | 13,883 |

Notes on the table:

- Streaming found no duplicate cell identifiers.
- 46,253 profiles were not analyzed. They sit in (well, cell line) groups or
  vehicle pools with fewer than 100 profiles.
- 10 selected treated wells have no eligible condition:
  - nine partner wells on plate 1, which the release holds only sparsely
    (`smp_1499` has 55 QC-passing profiles across 23 lines);
  - `smp_2765` on plate 14.
- Hold-out is by plate, so a condition is held out in its own plate's fold and
  can train the other folds. "Used for training" and "held out" therefore
  overlap across folds; within a fold they never do.
- Used for training counts:
  - conditions that trained at least one covered held-out prediction;
  - their reference vehicle pools;
  - the vehicle pools that supplied baselines. 954 vehicle profiles entered
    only these baselines.
- Behind one held-out prediction (median, with range):
  - 46 training conditions (39 to 697);
  - 1 well (1 to 15);
  - 1 plate (1 to 13);
  - 46 cell lines;
  - 70,034 treated profiles (10,155 to 1,253,463).
- The full training set behind each held-out plate is 20,284,797 to
  28,166,398 profiles.

## State, rule and change

1. Per cell: `x = ln(1 + 10,000 × count / total)`.
2. S and G2/M scores: the mean `x` over the signature genes minus the mean `x`
   over control genes of matched expression.
   - This is Seurat `AddModuleScore`: 24 bins, 43 controls per gene, seed
     20261204.
   - The control genes were drawn from the mean expression of the 2,205,786
     vehicle profiles:
     [`control-genes.json`](../experiments/tahoe-cell-state-1/control-genes.json).
3. Phase (Seurat `CellCycleScoring`):
   - G1 when both scores are below 0;
   - otherwise the phase of the larger score.

   Cycling means S or G2/M.
4. Change for a treated well and cell line: 100 × (treated cycling fraction −
   vehicle cycling fraction), in percentage points (pp). The vehicle is the
   **parallel vehicle controls**: the DMSO wells of the same plate and cell
   line, profiled at the same 24 h endpoint.
5. Eligible: at least 100 treated and 100 vehicle profiles.

The phase calls agree with the provider's labels for 84.7% of profiles, and
the cycling calls for 88.6%.

## What a scientist must have at prediction time

| Model | Inputs |
|---|---|
| M0 no change | nothing |
| M1 drug and dose | the drug and the dose (one of the checkpoint's 186 treatments) |
| M2 drug, dose and baseline state | the drug and the dose, and the cell line's cycling fraction in **parallel vehicle controls**: at least 100 DMSO-treated cells of that line, profiled by single-cell RNA at the same 24 h endpoint and scored with the same signature, rule and control genes |
| M2b slope | the same as M2 |

These vehicle controls are untreated parallel cultures measured at the
endpoint. They are not a time-zero measurement taken before dosing, but they
are available without treating the target line.

In the benchmark:

- The baseline comes from vehicle wells of the *other* plates.
- The reference subtracted from the outcome is the target's own plate's
  vehicle wells.
- Never an input:
  - any post-treatment expression of the target;
  - any measurement of the target line under the target treatment;
  - any measurement from the held-out plate.

## Models and hold-out

| Model | Prediction |
|---|---|
| M0 no change | 0 pp |
| M1 drug and dose | mean change of the same treatment in the training conditions |
| M2 drug, dose and baseline state (primary) | `r × b`, where `b` is the line's baseline cycling fraction and `r` is fitted per treatment by least squares through 0 |
| M2b slope (secondary) | mean change + slope × (`b` − mean `b`) |

- **Hold-out unit: the plate.** A plate is one experiment, with shared vehicle
  wells, seeding and processing.
  - Leave one plate out, and also remove the target's own cell line from
    training.
  - The technical repeats and sublibraries of a well stay together.
- **Covered** when at least five training conditions of the same treatment
  remain. Every model is scored on the same covered conditions.
- **Primary metric:** mean absolute error in pp, averaged within each
  treatment, then over treatments.
- **Uncertainty:** paired two-way bootstrap over treatments and cell lines,
  2,000 draws.
- **Decision rule, fixed in advance:** baseline state helps if the 95%
  interval of M2 − M1 lies below 0.

## Results

### Held-out benchmark

16,035 eligible conditions; 13,883 covered (86.6%), over 140 treatments and
48 cell lines. Every model is scored on the same 13,883 conditions. MAE in pp,
with 95% intervals:

| Model | MAE (pp) | minus no change (M0) | minus drug and dose (M1) |
|---|---|---|---|
| M0 no change | **4.01** (3.50 to 4.55) | — | — |
| M1 drug and dose | 4.40 (3.96 to 4.83) | +0.390 (+0.131 to +0.648) | — |
| M2 drug, dose and baseline state | 4.34 (3.85 to 4.85) | +0.336 (+0.052 to +0.613) | −0.054 (−0.251 to +0.134) |
| M2b slope | 4.42 (3.97 to 4.88) | +0.413 (+0.121 to +0.705) | +0.023 (−0.114 to +0.176) |

- **The strongest baseline is no change.** M2 is worse than it by 0.34 pp,
  and the interval excludes 0.
- Knowing the drug and dose hurts on held-out plates.
- The same condition measured on another plate predicts it with 4.45 pp error
  (3.93 to 5.04), on 13,705 conditions. On those conditions no change scores
  3.99 pp. The treatment effects reproduce across plates less well than the
  noise in a single measurement.
- Other reference points:
  - the sampling floor is 1.35 pp;
  - the mean absolute measured change is 4.01 pp.

### Do the same control wells supply a predictor and the subtracted reference?

**Held-out targets: no.**

- A target's baseline pools the vehicle wells of the other plates.
- Its reference is its own plate's vehicle wells.
- A well belongs to one plate. All 13,883 predictions were checked.

**Training conditions: yes, in the registered primary.**

- When M2 and M2b are fitted, each training condition's baseline pools the
  vehicle wells of every plate except the held-out one. That includes its own
  plate's wells, which are also the reference subtracted from its change.
- This holds in 1,127,516 of 1,127,516 training uses.
- The shared wells make up 7.2% of a baseline's vehicle profiles on average
  (1.1% to 21.8%).

**Disjoint-control sensitivity analysis (separately labelled; not the
registered primary).**

- Each plate's two vehicle wells are split by sorted sample ID. One well
  supplies baselines and the other is the reference.
- The analysis is run both ways round. No well serves both roles.

| Predictor wells | Covered | M0 | M1 | M2 | M2b | M2 − M1 | M2 − M0 |
|---|---:|---|---|---|---|---|---|
| first well of each plate | 13,752 | 4.47 | 4.76 | 4.65 | 4.73 | −0.114 (−0.332 to +0.116) | +0.176 (−0.197 to +0.533) |
| second well of each plate | 13,842 | 4.01 | 4.59 | 4.58 | 4.65 | −0.013 (−0.202 to +0.170) | +0.574 (+0.310 to +0.837) |

Removing the overlap does not change the reading. No change is still the
best model, and baseline state still does not beat drug and dose.

### Scale: more cells per condition, or more independent conditions?

Both experiments use the same held-out conditions, with a mean of 5 seeds. M0
is 4.01 pp at every point.

**More cells per training condition.** Wells, plates and lines are unchanged.

| Cells per condition | Treated profiles behind a prediction | M1 | M2 |
|---|---:|---|---|
| 10 | 460 | 5.27 | 5.26 |
| 25 | 1,150 | 4.62 | 4.55 |
| 50 | 2,300 | 4.54 | 4.48 |
| 100 | 4,600 | 4.45 | 4.40 |
| 200 | 9,117 | 4.42 | 4.36 |
| 400 | 17,796 | 4.45 | 4.40 |
| all | 75,086 | 4.40 | 4.34 |

**More independent conditions.** These are the cell lines per treatment, with
all their cells. The median is 1 well and 1 plate throughout.

| Training lines | Treated profiles | M1 | M2 |
|---|---:|---|---|
| 2 | 2,927 | 5.05 | 5.24 |
| 4 | 5,995 | 4.72 | 4.78 |
| 8 | 12,106 | 4.56 | 4.55 |
| 16 | 24,324 | 4.46 | 4.42 |
| 32 | 48,740 | 4.41 | 4.36 |
| all (46) | 70,034 | 4.40 | 4.34 |

- Error stops falling after about 100 cells per condition.
- Adding independent conditions keeps helping up to the full set.
- Neither reaches no change.

### Across experiments (each plate held out)

No change has the lowest error on 10 of the 14 plates, and ties with drug and
dose on plate 4. M2 is lower than no change on three plates:

- plate 3: M0 6.86, M1 6.54, M2 6.41 pp;
- plate 6: M0 4.95, M2 4.83 pp;
- plate 12: M0 1.60, M2 1.54 pp.

On plate 14, the other half of the replicate pair, M0 is 3.54 pp and M2 is
3.99 pp. Per-plate values are in `result.md`.

### Secondary analyses (descriptive)

| Subset | Conditions | M1 | M2 | M2 − M1 |
|---|---:|---|---|---|
| replicate plate pair (6, 14) | 8,714 | 4.42 | 4.41 | −0.012 (−0.230 to +0.201) |
| multi-dose set (plate 13 and partners) | 5,169 | 4.35 | 4.22 | −0.134 (−0.327 to +0.040) |
| 0.05 µM | 2,280 | 3.78 | 3.70 | −0.080 (−0.281 to +0.086) |
| 0.5 µM | 1,744 | 4.06 | 4.02 | −0.036 (−0.234 to +0.146) |
| 5 µM | 9,859 | 4.55 | 4.50 | −0.053 (−0.277 to +0.159) |

### Controls

- **Baselines permuted among lines (20 permutations):** M2 − M1 is −0.070 pp
  (range −0.119 to −0.046). That is as good as or better than the real
  baselines. M2's small edge over M1 is shrinkage toward zero, not
  information in the baseline composition.
- **Planted composition effect:** M2 − M1 is −0.277 pp (−0.410 to −0.175).
  The method finds a real dependence on baseline state when one exists.

## Example (chosen before any outcome): Abemaciclib 0.05 µM in A549

Abemaciclib is a CDK4/6 inhibitor. A549 (CVCL_0023) is a lung adenocarcinoma
line with RB1 intact. This was the only CDK4/6-inhibitor dose tested on two
plates. It is shown whatever its result.

| Plate | Treated well | Treated A549 cells | Vehicle wells | Vehicle A549 cells | Cycling, vehicle | Cycling, treated | Measured change | Status |
|---|---|---:|---|---:|---:|---:|---:|---|
| 13 | `smp_2647` | 2,451 | `smp_2669`, `smp_2670` | 2,627 | 33.3% | 30.2% | **−3.08 pp** | eligible |
| 1 | `smp_1499` | 1 | `smp_1589`, `smp_1590` | 4,862 | — | — | — | not eligible: 1 A549 cell; the release holds 55 QC-passing profiles in this well across 23 lines |

### Measurement

- The measurement rests on **one independently treated well** (`smp_2647`,
  plate 13) and **two parallel vehicle wells** on the same plate.
- In total, 2,451 treated and 2,627 vehicle A549 cells.

### Prediction for the plate-13 well

With plate 13 and A549 held out, **0 training conditions remain**: no other
plate has an eligible Abemaciclib 0.05 µM condition. So:

| Model | Predicted change | Absolute error | Status |
|---|---:|---:|---|
| M0 no change | 0 pp | 3.08 pp | needs no training; shown for reference, outside the benchmark (the condition is not covered) |
| M1 drug and dose | — | — | withheld: 0 training conditions (at least 5 needed) |
| M2 drug, dose and baseline state | — | — | withheld: 0 training conditions |
| M2b slope | — | — | withheld: 0 training conditions |

### Training status

- **Compound and dose:** not in training. No eligible condition of
  Abemaciclib 0.05 µM exists on another plate.
- **Cell line:** A549 was not in the training conditions. Its baseline (a
  26.8% cycling fraction) comes from parallel vehicle controls on the other
  plates.
- **This condition:** not in training.
- **Frozen checkpoint:** refitted on every selected plate. It contains this
  treatment (47 conditions, all on plate 13), so a value from it would be
  in-sample and is not reported as a prediction.

This condition is one of the 2,104 plate-13 conditions without a held-out
prediction: plate 13 has 4,384 eligible conditions and 2,280 covered. That is
the main source of the 13.4% non-coverage.

### Verification

- **CLI.** `python src/cell_state.py example` streamed the example's six wells
  again (379,529 profiles, 0 duplicates). Its measured numbers match the
  committed [`example.json`](../experiments/tahoe-cell-state-1/example.json):
  `measured_sha256` `ba87d802…`.
- **Command-line view.**
  `python src/cell_state_view.py --drug Abemaciclib --dose 0.05 --line CVCL_0023`
  prints the same JSON as the workspace tab.
- **Browser.** In the browser tab (Chromium, `127.0.0.1`), the tab shows:
  - the same counts, −3.08 pp, the no-change error and the withheld models;
  - the plate-1 well, listed as not eligible with its reason.

  There were no page errors and no outside requests.

## In the workspace

```bash
python src/workspace.py serve
```

1. Open the printed `127.0.0.1` address.
2. Go to **5 · Cell state**.
3. Pick a compound, dose and cell line. Untick "Only conditions with a
   held-out prediction" to see every eligible condition.

For each plate the page shows:

- the treated well and its parallel vehicle wells, with cell counts;
- phase composition, vehicle and treated;
- S and G2/M score distributions;
- the measured change and each model's held-out prediction and absolute error,
  labelled measured or predicted;
- the training behind each prediction (conditions, wells, plates, lines and
  cells), and whether the target line was in it;
- treated wells of the same drug, dose and line that were not eligible, with
  the reason.

A fresh clone shows the committed example; after the import below it lists
every eligible condition. Nothing is fitted, and no request leaves the
machine.

## Reproduce

```bash
python src/cell_state.py select
```

```bash
python src/cell_state.py reference --workers 6
```

```bash
python src/cell_state.py stream --workers 6
```

```bash
python src/cell_state.py run
```

```bash
python src/cell_state.py example
```

```bash
python src/cell_state_view.py --drug Abemaciclib --dose 0.05 --line CVCL_0023
```

```bash
python tests/test_cell_state.py
```

What each step does:

- `select` downloads the metadata at the pinned revision (sha256-checked) and
  confirms the selection matches the plan.
- `reference` draws the control genes from the vehicle wells.
- `stream` reads about 115 GB from the release. That took about 40 minutes
  with 6 workers here. It resumes from its part files if interrupted. It keeps
  per-cell scores (about 0.6 GB) in `.data-cache/tahoe-cell-state-1/`.
- `run` checks every count against the release, computes the result and
  freezes the checkpoint.
- `example` streams only the example's six wells and checks that its measured
  numbers match the committed example.

Row-level files stay local. Only aggregates, the control genes, the checkpoint
and the example are committed.

## Frozen test (reserved)

The checkpoint is frozen and its sha256 is recorded in `result.json`. It holds
the M1 means, the M2 coefficients and the line baselines, refitted on every
selected plate.

It will be applied once to sci-Plex 3 (Srivatsan et al., Science 2020; GEO
GSE139944), which has not been downloaded:

- A549, K562 and MCF7, 188 compounds, from an independent laboratory and
  platform;
- drugs matched by InChIKey connectivity, doses within twofold, in A549;
- the same signature, rule and metric.

A partner cohort with matched vehicle wells can replace sci-Plex 3 under the
same rule. CTRP v2 stays sealed. The frozen viability checkpoints are neither
read nor changed.

## Limits

- The cycling fraction is an RNA-derived estimate.
- Tahoe-100M assigns pooled cells to lines by genotype, so misassigned cells
  add noise.
- There is one exposure time (24 h).
- Most selected treatments ran on one or two plates, so the
  independent-condition count per prediction is small (median one well).
- This is a development result on one study. Generalization needs the frozen
  test.
