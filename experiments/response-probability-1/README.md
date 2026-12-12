# Compound response estimates

Start the researcher workspace with `python src/workspace.py serve`. Open **Cases → Response estimates**. Add up to ten published Broad compounds at one nominal dose, then select **Estimate response**. The download includes the exact tested concentrations, model fingerprint, donor counts, estimates and study reference. The minimal workspace install includes everything needed for this view.

## What the number estimates

QHL estimates the frequency with which a donor group's median PRISM cell-line viability signal falls to **half of DMSO control or lower** (log₂ fold change ≤ −1) for a known compound at a tested concentration. This is an internal, retrospective estimate for the represented cell-line population. An individual tumour’s RNA, time to response and clinical benefit require different data. The PRISM publication describes the screen protocol, and the release supplies no per-row exposure times. [PRISM Repurposing 19Q4](https://doi.org/10.6084/m9.figshare.9393293.v4)

For a full Broad ID and tested dose, let `n` be the number of training donor groups with a measurement, `h` the number meeting the threshold, and `r` the fraction meeting it across supported training donor–conditions at that nominal dose. The estimate is `(h + 10 × r) / (n + 10)`. Ten is a fixed weight. Each donor contributes once to a condition, using the median if the donor has multiple cell lines. The screen must supply at least 20 measured training donors for a condition to qualify. The formula uses recorded screening responses. Selecting papers in the evidence brief changes the reading list only.

For example, at 0.625 µM the dose-wide training frequency was 15.78%. Paclitaxel had 253 responses among 256 training donors, giving a weighted estimate of 95.71%. In the separate evaluation group, 61 of 62 responded. For erlotinib the corresponding figures were 48 of 255, 18.71%, and 9 of 65. The displayed median log₂ fold change describes the training observations.

## How it performed

The original QHL split supplies 263 training donor groups and 66 separate evaluation donor groups within the PRISM development cohort. Only training scaffolds and the two prespecified nominal doses were used. The 682 supported full compound IDs represent 1,364 conditions. Evaluation donors have appeared in earlier QHL development work. This checks transfer to other donors in the same assay.

| Method | Brier score on 82,254 observed donor–conditions |
|---|---:|
| Dose-wide frequency | 0.179863 |
| Raw compound-and-dose frequency | 0.065815 |
| Weighted compound-and-dose frequency | 0.065976 |

Brier score is the average squared difference between the estimated probability and the observed binary outcome. Lower is better. The compound-specific frequencies improved on the dose-wide frequency. For weighting versus raw frequency, the paired difference was +0.000161 (donor-bootstrap 95% interval −0.000031 to +0.000335). The workspace includes observed response frequency by prediction band.

### Picking three of ten

At each dose, a fixed ordering of compound IDs determined 68 disjoint ten-compound panels before looking at their outcomes. Two compounds were left over. We counted how many of the top three met the response threshold for a held-out donor. The random column is the exact expected count for sampling three uniformly. All methods were compared on the same complete donor–panels.

| Nominal dose | Complete / possible donor–panels | Weighted picks | Raw-rate picks | Random picks |
|---|---:|---:|---:|---:|
| 0.625 µM | 2,378 / 4,488 | 1.41 | 1.41 | 0.46 |
| 10 µM | 2,559 / 4,488 | 2.95 | 2.95 | 1.96 |

These are mean hits out of three on constructed panels of familiar compounds. Each dose had 64 donors with a complete panel. Missing outcomes excluded about 47% and 43% of donor–panels, respectively. The results do not establish the value of personalising picks with RNA or the number of experiments a lab would save.

## Reproduce

Use Python 3.12 and the workspace requirements. Obtain `secondary-screen-replicate-collapsed-treatment-info.csv` and `secondary-screen-replicate-collapsed-logfold-change.csv` from the pinned release. Run the following commands at the repository root, replacing `SOURCE_DIR` with their folder.

```sh
python src/fit_response_probability.py --source-dir SOURCE_DIR --out /tmp/qhl-response-rebuild
python tests/test_response_probability.py
```

The builder verifies both input digests and reconstructs the locked donor/scaffold split before scoring. The fit and evaluation files contain aggregate observations. The workspace verifies the fit fingerprint before serving results. The separate literature-weighted worked examples use an RNA-defined cycling-fraction endpoint at 24 hours, with their own weights, held-out predictions and benchmarks.

Public assay data and model metadata are attributed to Broad DepMap, Corsello, Kocak and Golub (PRISM Repurposing 19Q4) and Broad DepMap 24Q4, CC BY 4.0. [PRISM data](https://doi.org/10.6084/m9.figshare.9393293.v4) · [DepMap 24Q4](https://doi.org/10.25452/figshare.plus.27993248.v1)
