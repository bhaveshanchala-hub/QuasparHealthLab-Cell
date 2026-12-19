# Data a partner lab could supply: blinded test of scaled E2

**Claim to test.** For known drugs, pretreatment RNA predicts which cell
models respond more: *E2 scaled by λ = 0.434 has lower error in differences
between cells than predicting no difference (E0)*. The claim is a development
finding on GDSC2 ([e2-scale-experiment.md](e2-scale-experiment.md)). No public
study could be verified as an independent test
([ctrpv2-feasibility.md](ctrpv2-feasibility.md)). This is a new protocol
beside the seven-drug partner study; that study's frozen bundle is unchanged.

## What to measure

| Item | Requirement |
| --- | --- |
| Cell models | Cancer cell lines from **90 or more donors**, none among the 329 PRISM or 466 GDSC2 donors (list sent privately). Random partner codes only; models of one donor share a donor code. |
| Compounds | As many of the 59 as practical, **at least 20**. The 59 and their doses are in [cohort-donors-per-drug-and-dose.csv](../experiments/gdsc2-external-test-1/cohort-donors-per-drug-and-dose.csv); InChIKeys are in [compound-identity.csv](../experiments/gdsc2-external-test-1/compound-identity.csv). Matched by structure, never by name. |
| Doses | Final well concentration within 1.10-fold of a dose PRISM tested for that compound (column `prism_tested_conc_uM`); two or more doses per compound if possible. |
| Coverage | Every compound and dose on **at least 10 cell models from 10 donors**. Smaller groups are not scored. |
| Assay | Viability (for example ATP luminescence), one fixed exposure, 72 to 120 hours, stated. Vehicle and blank wells on every plate; two or more replicate wells. |
| Pretreatment RNA | Bulk RNA-seq of untreated cells, log2(TPM + 1), protein-coding genes, headers `SYMBOL (Entrez ID)`. No z-scoring or batch correction. A model's missing gene withholds that prediction; nothing is imputed. |

## Files (the formats the [workspace](workspace.md) reads)

| File | Columns | Sent |
| --- | --- | --- |
| `samples.csv` | `sample_code, sample_type, tissue, donor_code, expression_normalization` | step 1 |
| `expression.csv` | `sample_code`, one column per gene | step 1 |
| `plate-map.csv` | `plate, well, sample, compound, concentration, unit, exposure, control, replicate` | step 1 |
| `outcomes.csv` | `plate, well, value, readout, unit` | step 3 only |

## Order of exchange

1. **Inputs.** The partner sends the three input files. Helios reports which rows
   are supported and why any are not.
2. **Predictions and receipt.** Helios sends predictions of scaled E2, E2, E1 and
   E0 with their SHA-256. The partner acknowledges the digest somewhere with an
   independent timestamp before releasing any outcome.
3. **Outcomes and score.** The partner sends `outcomes.csv`, or scores locally.
   Nothing is refitted: λ and every checkpoint stay as frozen.

## Frozen before the study

| | |
| --- | --- |
| Scaled E2 | `E2_scaled-gdsc2-dev-1`, λ = 0.4341666301573871, SHA-256 `fca92c43…bdc4002` |
| E2 checkpoint | `qhl-hts002-equation-candidate-0.3.0-E2_expression`, manifest `cbdfbba2…9f2cea` |
| E0 checkpoint | `qhl-hts002-equation-candidate-0.3.0-E0_dose_median`, manifest `4d05e168…739e46` |
| Metric | compound-macro cell-effect MAE, on identical rows for every model |
| Rule | **Confirmed** when the 95% paired donor-bootstrap interval of scaled E2 − E0 lies below zero. Otherwise **not confirmed**. Scaled E2 against E1 and E2 is secondary. |

The group mean that scaled E2 needs comes from the predictions of the
partner's own cell models at that drug and dose, never from outcomes.

## Why these sizes

Expected 95% half-width of scaled E2 − E0, from donors resampled out of the
GDSC2 development cohort. The development effect is −0.0087 log2 units.

| | 30 donors | 90 donors | 250 donors |
| --- | --- | --- | --- |
| 59 compounds | 0.0055 | 0.0042 | 0.0035 |
| 20 compounds | 0.0079 | 0.0060 | 0.0060 |
| 7 compounds | 0.0119 | 0.0096 | 0.0088 |

Seven compounds are too few at any size. With 20, more than 90 donors adds
little. These figures assume noise like GDSC2's and an effect that carries
over to the partner's assay; the second is what the study tests.

## Limits and handling

- Cell lines only. The models have no evidence for primary cells, tumor
  samples or organoids; such samples can be measured and shown, not scored.
- Solid-tumour lineages are where the claim applies. PRISM's training lines
  had no lymphoid or myeloid lines, and in GDSC2 scaled E2 gained nothing over
  E0 among blood-cancer lines (a split made after the fact:
  [equation-search.md](equation-search.md)). Blood-cancer lines, if supplied,
  are best reported separately; that choice must be fixed before outcomes are
  released.
- A different assay may need a different multiplier. A result of *not
  confirmed* would not show that E2's ranking is useless.
- Partner files, predictions and weights stay on the analysis machines and out
  of version control. Results describe assay response in laboratory samples
  and give no treatment recommendation.
