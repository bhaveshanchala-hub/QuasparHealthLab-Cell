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

**Status at this commit:** the plan and splits are frozen and the code is in place; the full scoring
run, the comparisons and the reserved test have not been recorded yet. Results are added below when they exist.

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
