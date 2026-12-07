# Helios shortlist 2: a cell term that can reorder the ten

_Research use only. Nothing here is a treatment recommendation. Tahoe-100M is a **development** benchmark,
and these held-out panels were already scored once in helios-shortlist-1, so this is a **second look** — an
internal check, not an independent confirmation._

## Why a second experiment

[helios-shortlist-1](helios-shortlist.md) asked whether knowing the cell being treated helps Helios choose
better candidates than a cell-blind model. The answer there was an exact structural null: the cell-aware
model picked the **same three** candidates as the cell-blind model in **every** held-out panel, because its
cell term was either constant within a panel or an order-preserving rescale. That experiment could not answer
the question — it had no lever to express a cell effect on the *order*.

This experiment registers a cell term that **can** change the order — a compound-specific sensitivity to the
line's pretreatment profile — and scores it against the same baselines on the same 2,186 panels and
1,782,715 panel-gene pairs. The plan, the cancer-type/sample-source map, the model and the label-free
predictions were committed and pushed **before** the reveal (lock `84513ab…`). The vectorized scorer
reproduces helios-shortlist-1's committed category-A numbers exactly (a regression check that aborts scoring
on any mismatch).

## The model

`cell_interaction` = helios-shortlist-1's `cell_aware` **plus**, for each training treatment (compound, dose),
a ridge slope on the first *K* pretreatment principal components of the line and on the line's own
standardized baseline level of the gene, fitted to that treatment's residuals and then shared across similar
compounds by the same Tanimoto kernel. Because the slope differs between compounds, the added term differs
between candidates within a panel — so the ten can be reordered. Chosen inside the training block: **K=4**,
component ridge 10, own-gene ridge 30; the tuning criterion (within-context squared error, the part that can
reorder candidates) fell to **0.986** of `cell_aware` on average across the line and compound CV regimes.

## The result

The cell term now **does** reorder: in the primary category its top three differs from the cell-blind model's
in **30.4%** of pairs (it changes the *first* pick in 14.7%) — versus **0%** in helios-shortlist-1. But the
reordering is close to a wash, and it does **not** clear the registered bar in the primary category.

Primary comparison — **best-in-top-3**, `familiar_compound_unseen_line`, `cell_interaction − candidate_only`,
paired and resampling whole cell lines (2000 draws, 16 held-out lines):

| category | changed top-3 | best-in-top-3 (cell_interaction / candidate_only) | paired difference, 95% CI |
|---|--:|--:|--:|
| **A** familiar compound, unseen line | 30.4% | 0.9828 / 0.9820 | **+0.0008 [−0.00006, +0.0018]** |
| **B** unseen scaffold, familiar line | 29.0% | 0.8376 / 0.8361 | +0.0015 **[+0.0005, +0.0028]** |
| **C** unseen scaffold, unseen line | 29.0% | 0.8273 / 0.8268 | +0.0005 [−0.0004, +0.0014] |

Reading it:

- **In the primary category (A) the interval just includes 0** (lower bound −6×10⁻⁵; 96.5% of bootstrap draws
  were above 0). Under the pre-registered rule (serve the cell model only if the paired interval **excludes**
  0), the simpler **`candidate_only` model is served**, and the `cell_interaction` order is shown beside it as
  a labelled comparison.
- **The one regime where the cell term clears the bar is B** — unseen compound, *familiar* cell line:
  +0.0015, CI [+0.0005, +0.0028]. That is the sensible place for a cell effect to show up (the compound is
  novel, so compound structure alone carries less of the answer), but it is not the registered primary and
  the effect is small.
- Among the ~342,000 category-A pairs where the pick actually changed, best-in-top-3 **helped 5,015 and hurt
  4,114** — a near-even split. The cell profile moves the shortlist, but not reliably toward a better one.

So the honest verdict is sharper than v1's: the cell profile can now change which three you test, and the
change is very slightly positive on average, but **not** with the confidence we required to adopt it over the
simpler model. The compound-structure ranker remains the thing doing the real work.

## By cancer type, and transfer to an unseen type

Every cancer type with a held-out line clears the zero-change reference on best-in-top-3 (served model,
category A): Bowel 0.980, CNS/Brain 0.990, Liver 0.990, Lung 0.981, Pancreas 0.986, Skin 0.979, Uterus 0.984
(reference ≈ 0.79). **Liver has no training line at all** and still clears it.

Transfer test — remove **every** training line of one cancer type, refit, and score that type's held-out
lines:

| held-out cancer type | best-in-top-3 (type in training / type removed) | removed vs zero-change, 95% CI |
|---|--:|--:|
| Bowel (5 lines) | 0.9797 / 0.9777 | +0.176 [0.156, 0.192] |
| Lung (5) | 0.9805 / 0.9784 | +0.186 [0.167, 0.199] |
| Pancreas (2) | 0.9861 / 0.9852 | +0.195 [0.189, 0.200] |
| **pooled Bowel+Lung+Pancreas** | 0.9795 | **+0.183 [0.172, 0.193]** |

Removing a whole cancer type barely dents the ranker, and the pooled interval excludes 0, so **transfer to an
excluded cancer type is supported** for the served (compound-structure) model. Single-line types (CNS/Brain,
Skin, Uterus) move the same way but carry no interval (one line).

## Sample source

Every Tahoe benchmark line is an **established cell line**; all 1,782,715 pairs are that source.
**Patient-derived tumor populations and blood cancers have no rows in Tahoe-100M** and are reported with zero
coverage — no result here establishes that scope. The prediction command imports such a profile, shows it,
and answers *"Insufficient evidence to rank,"* naming the missing comparison (held-out patients with a
pretreatment profile and a measured RNA change in patient-derived tumor cells).

## Checked order reliability

For two candidates in a panel, `z = |Δprediction| / (√2 · within-context error)`. Among candidate pairs the
assay can resolve, the share measured in the predicted order rises monotonically with `z` — this is the
calibration the prediction command reports instead of an unchecked probability:

| separation z | pairs the assay resolves | measured in the predicted order |
|---|--:|--:|
| under 0.5 | 3.44 M | 0.725 |
| 0.5 to 1 | 3.44 M | 0.924 |
| 1 to 2 | 4.11 M | 0.970 |
| 2 or more | 2.83 M | 0.986 |

A pair predicted less than 0.5 σ apart is barely better than a coin flip (0.73) and is flagged
*not distinguished from the leader*; a pair 2 σ apart is in the predicted order 98.6% of the time.

## Demonstration cases

One per cancer type with a held-out line, chosen by a metadata-only rule (lowest-accession held-out line,
FOS/decrease/5 µM, lowest eligible plate, first panel). Full ten-row tables in
`experiments/helios-shortlist-2/demonstration-cases.csv`.

| cancer type | line | gene | predicted top-3 recovered of measured top-3 | measured best in predicted top-3 |
|---|---|---|--:|:--:|
| Lung | A549 | FOS | 3 / 3 | yes |
| Skin | LOX-IMVI | FOS | 3 / 3 | yes |
| Bowel | HCT15 | FOS | 2 / 3 | yes |
| Liver | SNU-423 | FOS | 2 / 3 | yes |
| Uterus | HEC-1-A | FOS | 2 / 3 | yes |
| Pancreas | CFPAC-1 | FOS | 1 / 3 | no |
| CNS/Brain | SW 1088 | ACTG1 | 0 / 3 | no |

Clean hits and honest misses are both shown. CNS/Brain had no eligible FOS 5 µM panel for its held-out line,
so the registered fallback picked the first eligible gene (ACTG1); it is the hardest case and the model missed
it.

## The research prediction command

```bash
python src/helios_shortlist2.py rank \
  --cell-line A549 --gene FOS --direction decrease --dose 5 \
  --candidates "Docetaxel,Rapamycin,Tofacitinib,Vinblastine (sulfate),Abemaciclib"
```

Accepts a benchmark cell line **or** `--profile FILE` (a coded `{gene: log2(TPM+1)}` profile, projected with
the stored DepMap reference), a gene, readout, direction, dose, exposure, and 2–10 candidates as Tahoe names
**or** SMILES. For each candidate it returns the signed effect and unit by the served model, the
`cell_interaction` effect as a comparison, the rank, a *not-distinguished-from-leader* flag, the checked
reliability against the leader, and whether the candidate, its scaffold and the line were in training. The
validation gate restricts ranking to the validated endpoint (RNA, a benchmark gene, 24 h, a Tahoe dose, an
established cell line, a validated or transfer-supported cancer type); anything else is displayed but answered
*"Insufficient evidence to rank"* with the missing comparison named. Biological ranking is the command's
output; the resource-constrained shortlist is a separate step (`src/helios_plan.py`).

## Reproduce

```bash
python src/helios_shortlist2.py plan      # contexts + plan from metadata (commit before fitting)
python src/helios_shortlist2.py train      # tune + fit cell_interaction inside the training block
python src/helios_shortlist2.py predict     # label-free predictions + cancer-type-excluded transfer refits
python src/helios_shortlist2.py lock         # hash model + predictions (commit + push this)
python src/helios_shortlist2.py score        # one-time reveal (gated: lock pushed; regression check vs v1)
```

Committed aggregates: `plan.json`, `contexts.json`, `model.json`, `predict-audit.json`, `lock.json`,
`result.json`, `demonstration-cases.csv`. Row-level counts and the fitted model stay under `.data-cache/`
(git-ignored). sci-Plex 3 and CTRPv2 stayed sealed; no GPU was used.
