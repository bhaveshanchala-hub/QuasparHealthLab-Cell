# Helios drug-response pick benchmark (cell-pick-1)

**Research use only. Cell-line viability assay; not a treatment recommendation.**

Does a previously unseen cancer cell line's **pretreatment RNA** let Helios pick
**three of ten** known compounds (at a fixed dose) that produce a **stronger
measured response** than picking from the **compounds and dose alone**? Finding a
good set of three is the goal; there is no single "correct" drug.

This benchmark scores **cell-line viability** (PRISM HTS002 log2 fold change vs
DMSO). It is a different endpoint from the personalized-vaccine track; the two
are kept apart (see `experiments/cell-pick-1/vaccine-track-pretreatment-features.md`).

## Files

| File | What it is |
|---|---|
| `experiments/cell-pick-1/plan.json` | Pre-registration (decision, dose, endpoint, outcome-blind panels, splits, methods, controls, success rule) — committed before any fit. |
| `experiments/cell-pick-1/report.md` | Technical report + the three plain-English answers. |
| `experiments/cell-pick-1/research-summary.md` | Plain-language public summary. |
| `experiments/cell-pick-1/vaccine-track-pretreatment-features.md` | What pretreatment tumor features are paired with individually-measured recognition outcomes (vaccine track). |
| `experiments/cell-pick-1/workspace-comparison.json` | Committed synthetic coded example that drives the My-case "Drug-response picks (experimental)" panel. |
| `src/cell_pick.py` | Engine: encoder, representations, falsification controls, panels, scoring, checkpoint. |
| `tests/test_cell_pick.py` | Dependency-light regression tests (encoder, donor-leakage, retrieval fallback, panels, checkpoint). |

## Design (as pre-registered)

- **Fit on the 263 training donor groups only.** Score the 66 held-out
  `val_donor` groups. The frozen 0.3.0 checkpoints are **not** reused (they were
  refit on train+val_donor and would leak the scored cells).
- **Dose code 0 (~10 µM)** is the registered primary; lower codes are a
  sensitivity analysis.
- **Outcome-blind panels:** 20 seeded panels of 10 eligible compounds per cell;
  every method scores the same panels. Pick the 3 strongest predicted; score =
  mean measured log2 fold change of those 3 (lower = stronger).
- **Primary metric:** donor-macro mean-of-3; paired cluster bootstrap over the 66
  donor groups (1,000 draws, seed 1904), 95% percentile intervals.

## Methods

- **dose_median** — compound-and-dose median, cell-blind ("drug and dose alone").
- **tissue** — + OncoTree lineage (a cell descriptor, not the cell's own RNA).
- **expression** — screened-gene ridge with a gene×dose term (the primary
  cell-profile method).
- **factors** — PCA factors fit on training cells.
- **pathways** — MSigDB Hallmark (pinned) activity, with a **shuffled gene-set**
  control.
- **retrieval** — nearest training lines in factor space; support-weighted
  neighbour residuals; **fallback** to dose_median when support is weak.

## Falsification controls (on the expression model, swapped in at predict time)

- **constant profile** — every cell set to the training-cell mean (the X term
  collapses; prediction reverts toward cell-blind).
- **wrong-donor profile** — each cell given another same-lineage line's RNA.

The cell profile "helps" only if the real profile beats dose_median **and** beats
both controls (paired intervals below zero); pathways must also beat their
shuffled control.

## The encoder (`qhl-cell-encoder/1`)

A coded pretreatment profile becomes stable gene ids, aligned numeric expression
(log2(TPM+1), DepMap 24Q4), and an explicit **present** mask — so an **absent
gene** (present=False, NaN) and a **measured zero** (present=True, 0.0) survive
upload as different things. Normalization and PCA are fit on training donors only.

## Running it

```bash
# PRISM warehouse + DepMap expression live under .data-cache (git-ignored)
python src/cell_pick.py run --workers 4 --checkpoint   # fit on train, score val_donor, freeze + verify
python src/cell_pick.py run --dose-code 2              # a sensitivity dose
python src/cell_pick.py verify                         # reload the frozen decision in a fresh process
python src/cell_pick.py encoder-example               # one real profile encoded (absent vs measured-zero)
python tests/test_cell_pick.py                        # regression tests (no licensed data needed)

# the My-case experimental comparison in the app
python src/workspace.py --work-dir /tmp/ws serve --port 8765   # "My case" -> Drug-response picks (experimental)
```

## Headline (development, dose code 0, 66 donor groups, 684 compounds, 1,340 panels)

| Method | mean measured log2FC of 3 picks | vs drug-and-dose (95% CI) |
|---|---|---|
| oracle | −4.99 | — |
| drug & dose alone | −4.75 | — |
| expression (cell RNA) | −4.76 | −0.003 [−0.011, +0.006] |
| random pick | −2.38 | — |

At the registered primary dose the cell's RNA did **not** beat drug-and-dose, and
did not beat the constant- or wrong-donor-profile controls — at ~10 µM the
decision saturates (99.9% of three-pick sets already contain an active compound).

**The answer is dose-dependent.** The registered sensitivity doses reveal a
window: at a **non-saturating dose (code 2, ~0.625 µM)** the line's own RNA *does*
help — expression vs drug-and-dose −0.0070 [−0.0126, −0.0012], beating **both**
falsification controls, with pathways beating their shuffled control; at the
lowest dose (code 4, ~0.039 µM) the benefit disappears (too little is killable).
The code-2 gain is small (~4% of the drug-and-dose→oracle gap) and on development
data — a **lead to confirm** on an independent cohort, not a demonstrated benefit.
The cell-profile ranking ships only as a clearly labelled experimental view. See
`report.md` (Dose sensitivity).
