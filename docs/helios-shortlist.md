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
interaction could reorder `cell_aware` against `candidate_only`** — that is the honest mechanism for "does the
cell profile help." Pretreatment profiles come from DepMap 24Q4, never from a Tahoe well. Every setting is
tuned inside the training block by cross-validation over its five folds.

`score` computes `zero_change`, `cross_cell_mean`, `candidate_only` and `cell_aware`. The reveal showed the
fitted own-gene interaction is an **order-preserving** per-gene rescale (slope `1 + aᵍ·zᵍ ∈ [0.10, 1.96] > 0`
for every line and gene), so `cell_aware` never reordered a shortlist. The `shuffled_profile_control` enters
only through that same order-preserving term, so it too cannot change a shortlist and would restate the null
by construction; it was therefore not run as a separate scored model. `replicate_ceiling` requires a second
measured well per candidate in the same line, which the panels do not carry, so it is not reported here — the
`separate-plate` refit is the robustness check actually run. The decisive `cell_aware`-vs-`candidate_only`
comparison is reported in full (see Results).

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
- **uncertainty** — 2000-draw bootstrap resampling independent groups (cell line, the clustering unit), and
  the paired `cell_aware` − `candidate_only` (the cell-blind model) on the primary category.
- One complete held-out **ten-row table** (candidate, predicted effect, predicted rank, measured effect,
  measured rank, baseline rank), ties preserved.

## Results

Scored once, after the lock was committed and pushed (lock `ee6e207…`, commit `6cad9f6`); reveal in
`result.json`, scored over **1,782,715** held-out panel-gene pairs. Full write-up:
[docs/helios-decision.md](helios-decision.md).

**Recovered of three** (0–3), by category and model, against the zero-change reference (three random picks):

| category | pairs | answered | cell_aware | candidate_only | cross_cell_mean | zero-change |
|---|--:|--:|--:|--:|--:|--:|
| A familiar compound, unseen line | 1,124,742 | 78% | 2.905 | 2.905 | 2.905 | 2.497 |
| B unseen scaffold, familiar line | 428,358 | 4% | 2.525 | 2.525 | 2.508 | 2.495 |
| C unseen scaffold, unseen line | 229,615 | 4% | 2.512 | 2.512 | 2.491 | 2.477 |

**best-in-top-3 / regret** (log2 units), models vs zero-change reference:

| category | best-in-top-3 (models / ref) | regret (models / ref) |
|---|--:|--:|
| A | 0.982 / 0.794 | 0.058 / 0.224 |
| B | 0.836 / 0.820 | 0.193 / 0.204 |
| C | 0.827 / 0.812 | 0.197 / 0.208 |

**The central comparison.** `cell_aware`'s top three differed from `candidate_only`'s in **0 of 1,782,715**
pairs (`cell_profile_changed_top3.share = 0.0`, every category); paired recovered difference (category A,
2000-draw cell-line cluster bootstrap) = **0.00, 95% CI [0.00, 0.00]**. This is structural: the cell-main
term is constant within a panel and the own-gene interaction is an order-preserving per-gene rescale
(slope `1 + aᵍ·zᵍ ∈ [0.10, 1.96] > 0`), so the cell profile cannot reorder a shortlist. The compound ranker
does beat chance on the top pick in category A (best-in-top-3 0.982 vs 0.794; regret 0.058 vs 0.224 log2);
on unseen scaffolds it withholds ~96% of panels. A `separate-plate` refit (training and evaluation wells
from different experiments, plates 6 and 14) reproduces both findings. See the decision write-up for the full
reading and the worked ten-row table (`worked-example.csv`, FOS in A549 at 5 µM).

> The Helios Lab workspace **Results** view renders the same numbers and the ten-row table from
> `experiments/helios-shortlist-1/result.json` and `worked-example.csv`.
