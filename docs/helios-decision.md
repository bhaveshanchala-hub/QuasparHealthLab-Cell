# Helios shortlist: the decision

_Research use only. Nothing here is a treatment recommendation. Tahoe-100M is a **development** benchmark
already used in earlier QHL work, so this is an internal check, not an independent confirmation._

## The question you asked

> If a lab can afford three tests, did using this cell's profile help Helios choose better candidates than
> the strongest simpler method? Give me the numbers, show me a case where the choice mattered, and tell me
> what evidence would justify trusting it with a scarce sample.

The benchmark: of ten compounds at one concentration and 24 h, which three most **reduce** the RNA of a gene
in a cell line, relative to matched vehicle? Predictions, panels, the model and the gene list were committed
and pushed **before** any measured held-out effect was read (lock `ee6e207…`, commit `6cad9f6`). The reveal
scored **1,782,715** held-out panel-gene pairs across three categories. Effect unit throughout: difference in
log2(1 + counts per 10,000), treated well minus the plate's two-vehicle-well mean.

## 1. The numbers

Three models are compared against a **zero-change reference** (the exact expectation of three random picks).
`cross_cell_mean` is the compound's mean effect over training lines; `candidate_only` is kernel ridge on drug
identity + structure, **no cell**; `cell_aware` (Helios) adds the pretreatment-profile terms.

**Recovered of three** (how many of the three picks are in the measured top-three set, 0–3), **best-in-top-3**
(the measured-best candidate, or one tied with it, is among the three picks), **regret** (effect the first
pick loses versus the measured best, log2 units):

| category | pairs | answered | cell_aware | candidate_only | cross_cell_mean | zero-change ref |
|---|--:|--:|--:|--:|--:|--:|
| **A** familiar compound, unseen line | 1,124,742 | 78% | **2.905** | 2.905 | 2.905 | 2.497 |
| **B** unseen scaffold, familiar line | 428,358 | 4% | 2.525 | 2.525 | 2.508 | 2.495 |
| **C** unseen scaffold, unseen line | 229,615 | 4% | 2.512 | 2.512 | 2.491 | 2.477 |

Both tables score a forced ranking for **every eligible panel–gene pair**, including those for which Helios
withheld its ranking. “Answered” reports coverage separately. Helios withheld when the span between the
largest and smallest of the ten predicted effects fell below 1.96 times the assay resolution.

| category | best-in-top-3 (compound-only / random) | first-pick regret, log2 (compound-only / random) |
|---|--:|--:|
| **A** | **0.982** / 0.794 | **0.058** / 0.224 |
| **B** | 0.836 / 0.820 | 0.193 / 0.204 |
| **C** | 0.827 / 0.812 | 0.197 / 0.208 |

- For familiar compounds, at least one of the three picks matched the best measured RNA decrease or fell
  within its tie tolerance in **98.2%** of pairs. Three random picks reached **79.4%** under the same rule.
  Ranking by each compound’s mean effect across training cell lines also reached **98.2%**. Both that
  baseline and the compound-only ranker had average first-pick regret of **0.058** log2, versus **0.224**
  for random selection.
- For unseen scaffolds, Helios answered about 4% of pairs. The forced-ranking results above include the other
  96%. They cannot tell a researcher how often a displayed shortlist succeeded.
- The assay can leave several candidates tied with the best or third-best measured effect. This makes both
  best-in-top-3 and recovered-of-three easier to satisfy. First-pick regret measures the observed gap in
  effect size directly.

## 2. The case where the cell choice mattered — there isn't one

The central comparison is `cell_aware` vs `candidate_only`: **does knowing the cell change the three picks?**

- `cell_aware`'s top-three differed from `candidate_only`'s in **0 of 1,782,715** panel-gene pairs
  (`cell_profile_changed_top3.share = 0.0` in **every** category).
- Paired, resampling whole cell lines (2000-draw cluster bootstrap, primary category A):
  **paired recovered difference = 0.00, 95% CI [0.00, 0.00]**, probability cell_aware better = **0.00**.

I looked for a single held-out case where using the cell profile changed the shortlist. **There is none.**
That is not sampling noise — it is **structural**, and I verified the mechanism directly:

> Within one panel the cell-main term `pc·B` is the same for all ten candidates, so it cannot reorder them.
> The own-gene interaction enters as `predicted = candidate·(1 + aᵍ·zᵍ) + constant`, an **order-preserving
> rescale** per gene: the slope `1 + aᵍ·zᵍ` ranges over **[0.10, 1.96]** across all (line, gene) pairs and is
> **never ≤ 0**, so the candidate order — and therefore the three picks — is identical to `candidate_only`.

So with this model the cell profile *cannot* change which three compounds you test. The shortlist is carried
entirely by compound structure. The worked example (FOS in A549, 5 µM, `A-p06-5uM-CVCL_0023-01`) shows it:
`cell_aware`'s rank equals the cell-blind baseline rank for all ten candidates
(`experiments/helios-shortlist-1/worked-example.csv`).

## 3. What evidence would justify trusting Helios with a scarce sample

Split by what the numbers actually support:

- **For familiar compounds, use the cross-cell mean as the practical comparator.** It achieves the same
  top-three hit rate and mean first-pick regret to the precision shown. To establish a benefit for a new
  screen, compare the two methods on independent outcomes and report the results among displayed shortlists
  alongside the fraction of pairs answered.
- **Do not yet trust the cell profile to personalize the shortlist.** It earned no advantage here because the
  model has no lever to express one. The concrete evidence that would change this: a cell-aware model whose
  cell term *can* reorder a panel — a genuine compound×cell interaction, not a per-gene monotone rescale —
  that then beats `candidate_only` on this same paired, cell-line-clustered held-out comparison with a 95% CI
  that **excludes 0**. Until a model clears that bar, "cell-aware" and "cell-blind" are the same shortlist and
  the simpler one should be used.

## Robustness: training and evaluation on different experiments

Plates 6 and 14 repeat 93 compounds at 5 µM. A `separate-plate` refit removes each plate's wells from
training, then scores its held-out A/C panels — so the training wells and the evaluation wells are different
experiments, not the same wells split. The picture is unchanged:

| held-out plate | pairs | best-in-top-3 (cell-aware / cell-blind) | regret log2 | paired diff |
|---|--:|--:|--:|--:|
| plate 6 | 109,115 | 0.941 / 0.941 | 0.108 | 0.00 [0.00, 0.00] |
| plate 14 | 92,907 | 0.962 / 0.962 | 0.089 | 0.00 [0.00, 0.00] |

On both held-out plates the cell-aware and compound-only models recovered the same number of top-three
candidates on average. The separate-plate output does not report a random-selection comparison.

## Reproduce

```bash
python src/helios_shortlist.py assemble && python src/helios_shortlist.py build
python src/helios_shortlist.py train   && python src/helios_shortlist.py predict
python src/helios_shortlist.py lock        # commit + push lock.json
python src/helios_shortlist.py score        # one-time reveal (gated, run once)
python src/helios_shortlist.py separate-plate
```

Committed aggregates: `plan.json`, `panels.json`, `genes.json`, `model.json`, `predict-audit.json`,
`lock.json`, `result.json`, `worked-example.csv`, `separate-plate.json`. Row-level counts stay under
`.data-cache/` (git-ignored). sci-Plex 3 and CTRPv2 stayed sealed; no GPU was used.
