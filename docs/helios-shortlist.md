# Helios shortlist: a ten-to-three gene-response benchmark

_Research use only. Nothing here is a treatment recommendation._

## The question

Of ten compounds at one concentration and exposure time, which three most reduce the RNA of a gene *G* in a
cell line *L* relative to matched vehicle, and by how much? The scientist can change the cell line, the gene
and the direction. The worked example is **FOS RNA in A549 (CVCL_0023), decrease, 24 h**.

The point of the benchmark is one decision: **if a lab can afford three tests, does knowing which cell we are
treating help Helios choose better candidates than a simpler method that ignores the cell?**

## Data

[Tahoe-100M](https://huggingface.co/datasets/tahoebio/Tahoe-100M), pinned revision
`349e2a55f5538a3e73b32a06c6bdd8e9e87011e8`, CC0. Fifty cancer cell lines are pooled in every well; 379
compounds at 0.05 / 0.5 / 5 µM for 24 h; two DMSO_TF vehicle wells per plate; 14 plates. The cells of one
cell line in one well are subsamples of one experiment and are pooled into one value — they are never treated
as independent replicates.

**This is a development benchmark, not an independent test.** Tahoe-100M was already used in earlier QHL work,
so nothing scored here is held out from the project as a whole. It is labelled that way throughout.

## Measurement

- **Scale:** log2(1 + counts per 10,000), counts pooled over the cell line's cells in the well.
- **Effect (unit):** difference in log2(1 + counts per 10,000) — the treated well minus the mean of the
  plate's two vehicle wells.
- **Direction:** primary is *decrease* (most negative effect is best); *increase* is secondary. Desirability
  is −effect for decrease, +effect for increase.
- **Assay resolution** for a (line, gene): the RMS, over plates, of the difference between the plate's two
  vehicle wells. Two measured effects closer than 1.96 × resolution are **not resolved**; the measured-best
  and measured-top-three sets carry those ties so no method is rewarded for splitting noise.

## Candidate panel, gene and measurement eligibility

- A **panel** is, for a plate × dose (≥10 candidates) × eligible line × category: one treated well per
  compound (lowest eligible dose rank), drawn from one plate so the panel shares one pair of vehicle wells.
  Panels are built **from metadata only**, before any effect is computed.
- An **eligible well** has ≥100 QC-passing cells of the line in the treated well and in each vehicle well.
- The **benchmark genes** are FOS (named in advance) plus the 1000 genes with the largest
  variance-over-resolution² ratio **in the training block only**. A gene is eligible for a panel when it has
  ≥100 pooled counts for the line in each of the plate's two vehicle wells (reads no treated well).

## Splits and leakage control

Splits are reused unchanged from `experiments/cycle-response-1/splits.json`: reserved scaffold groups (25%)
and reserved donor groups (30%). Rules:

- Every well of a compound, at every dose and plate, is on one side of the scaffold split.
- Every well-by-line value of a cell line — and its donor group — is on one side of the line split.
- A panel's candidates share the plate's two vehicle wells, so control/replicate information never leaks
  across the train/test boundary.
- A **separate-plate** refit (plates 6 and 14 repeat 93 compounds at 5 µM) scores held-out panels on a plate
  whose wells were removed from training, so training wells and evaluation wells are different experiments.

Three held-out categories are reported: `familiar_compound_unseen_line`, `unseen_scaffold_familiar_line`,
`unseen_scaffold_unseen_line`.

## Approaches compared

| name | what it is |
|---|---|
| `zero_change` | effect-size reference: predicts no change; ranking metrics are the exact expectation of three random picks |
| `cross_cell_mean` | baseline: the compound's mean effect on the gene at that dose over training cell lines (nearest-Tanimoto for unseen compounds) |
| `candidate_only` | kernel ridge over (compound, dose) on cross-cell-mean effects; drug identity + Tanimoto structure, **no cell** |
| `cell_aware` (**Helios**) | `candidate_only` plus a drug-by-cell interaction fitted to training residuals (own-gene term scaled by the line's pretreatment profile) |
| `shuffled_profile_control` | `cell_aware` refitted with pretreatment profiles reassigned at random among lines (five seeds); isolates whether profile *content* helps |
| `replicate_ceiling` | reference, not a prediction: rank by the measured effect in the same line on the repeated plate |

Within a panel the cell-main term is constant and does not reorder candidates; **only the own-gene
interaction reorders `cell_aware` against `candidate_only`** — that is the honest mechanism for "does the cell
profile help." Pretreatment profiles come from DepMap 24Q4, never from a Tahoe well. Every setting is tuned
inside the training block by cross-validation over its five folds.

## Registration discipline

`plan.json` and `panels.json` were committed **before any treated-versus-vehicle effect was computed** (the
stream step stores only counts). `score` refuses to run unless the lock file is committed and pushed, and
refuses to run twice. sci-Plex 3 and CTRPv2 are sealed and not read. No GPU is used.

## Reproduce

```bash
python src/helios_shortlist.py stream      # counts per well, cell line, gene (one file per plate); no effect
python src/helios_shortlist.py assemble     # vehicle means, resolution, training-only benchmark gene list
python src/helios_shortlist.py build        # panels + training effects for the benchmark genes
python src/helios_shortlist.py train        # tune + fit the models inside the training block
python src/helios_shortlist.py predict       # label-free predictions for the held-out panels
python src/helios_shortlist.py lock          # hash plan, panels, model, predictions  (commit + push this)
python src/helios_shortlist.py score         # the one-time reveal (gated: lock committed + pushed, run once)
python src/helios_shortlist.py separate-plate # robustness: train and evaluate on different plates
```

Row-level counts stay under `.data-cache/` (git-ignored); only aggregates (`plan.json`, `panels.json`,
`genes.json`, `model.json`, `result.json`, `worked-example.csv`, `build-audit.json`) are committed.

## Metrics (reported by `score`)

- **best_in_top3** — the measured-best candidate (or one unresolved from it) is among the three picks.
- **recovered** — how many of the three picks are in the measured top-three set (0–3).
- **regret** — measured effect lost by the first pick versus the measured best, in the original effect unit.
- **cell_profile_changed_top3** — how often `cell_aware`'s top three differs from `candidate_only`'s, and
  whether the change helped.
- **answered / tied / withheld** denominators, with the forced-ranking accuracy and the answered-share.
- **uncertainty** — 2000-draw bootstrap resampling independent groups (held-out donor groups for A and C,
  scaffold groups for B), and the paired `cell_aware` − (better of `cross_cell_mean`, `candidate_only`).
- One complete held-out **ten-row table** (candidate, predicted effect, predicted rank, measured effect,
  measured rank, baseline rank), ties preserved.

## Results

> **Pending the one-time reveal.** This section is filled by `score` after the lock is committed and pushed.
> The Helios Lab workspace **Results** view renders the same numbers and the ten-row table once
> `experiments/helios-shortlist-1/result.json` and `worked-example.csv` exist.
