# Partner data specification: blinded known-drug evaluation

**Question.** For the seven drugs below, does a cell model's untreated expression predict which models are more sensitive better than two baselines: the training median per drug and concentration, and a drug-specific lineage model? Seven drug-specific models fit on PRISM 19Q4 HTS002 predict the log2 fold change in viability relative to vehicle. Two expression models (one biomarker gene; 50–200 screened genes) are compared with both baselines. Predictions are recorded before any response is released. No patient data or cell-model names are needed.

## What to measure and record

| Item | Requirement |
| --- | --- |
| Compound identity | Full InChIKey of the tested structure, or a Broad ID, from the table below. Names are not used for matching. A key that matches only the first block (for example, another stereoisomer) is refused. |
| Concentration and units | Final well concentration in `M`, `mM`, `uM`, `nM` or `pM`, within 10% of a tested concentration: 10, 2.5, 0.625, 0.15625, 0.0390625, 0.00976562, 0.0024414 or 0.00061034 µM. No interpolation. |
| Exposure time | Hours from compound addition to readout. `24` and `24.0` are the same exposure. Write `unknown` if it was not recorded; unknown stays its own group. Any other text excludes the row. The models do not use exposure; PRISM did not record it. |
| Assay readout and control | log2(treated ÷ vehicle) for the same cell model on the same plate, vehicle (e.g. DMSO) at the matched percentage, median over replicate wells. State readout, replicate count, plate format and any positive control. PRISM used pooled barcodes (Luminex MFI), so row-level error is secondary. |
| Tissue | Top-level OncoTree lineage as used by DepMap. Lineages with training data: Biliary Tract, Bladder/Urinary Tract, Bone, Bowel, Breast, CNS/Brain, Esophagus/Stomach, Fibroblast, Head and Neck, Kidney, Liver, Lung, Ovary/Fallopian Tube, Pancreas, Peripheral Nervous System, Pleura, Prostate, Skin, Soft Tissue, Thyroid, Uterus. Others get the drug-and-concentration median. |
| Expression normalization | Bulk RNA-seq of untreated cells, protein-coding genes, log2(TPM + 1), as in DepMap 24Q4. No z-scoring, ranking or batch correction. Headers `SYMBOL (Entrez ID)` or a bare Entrez ID. The models read 942 genes; a missing or non-finite gene withholds that model for that cell. Nothing is imputed. |
| Cell models and donors | Random partner codes; no names, RRIDs, STR profiles or patient data. Models from one donor share a `donor_group_id`. `overlaps_training_donors` must say `yes` or `no` for every model (the training list is sent privately on request). A donor is scored only if every one of its models says `no`. Blank or `unknown` is excluded and reported. Models of one donor that disagree exclude that whole donor, reported as contradictory. |

| Compound | Broad prefix | InChIKey |
| --- | --- | --- |
| tepoxalin | BRD-K89714990 | XYKWNRUXCOIMFZ-UHFFFAOYSA-N |
| docetaxel | BRD-K30577245 | ZDZOTLJHXYCWBA-VCVYQWHSSA-N |
| paclitaxel | BRD-K62008436 | RCINICONZNJXQF-MZXODVADSA-N |
| vincristine | BRD-K12251893 | OGWKCGZFUXNPDA-CFWMRBGOSA-N |
| carfilzomib | BRD-K15179879 | BLMPQMFVWMYDKT-NZTKNTHTSA-N |
| anagrelide | BRD-K62200014 | OTBXOEAOVRKTNQ-UHFFFAOYSA-N |
| tanaproget | BRD-K99604664 | PYVFWTPEBMRKSR-UHFFFAOYSA-N |

**Files.** `requests.csv`: `request_id, cell_model_id, compound_name, compound_id, concentration, concentration_unit, exposure_time_h`, optional `assay_batch`; other columns are refused. `cells.csv`: `cell_model_id, donor_group_id, oncotree_lineage, overlaps_training_donors`. `expression.csv`: `cell_model_id` and one column per gene. `labels.csv`: `request_id, log2_fold_change`, one row per request; sent only in step 4.

## The handoff (`src/known_drug_bundle.py`, NumPy only)

1. **Metadata.** Share `requests.csv`, `cells.csv` and the gene header line. `check` flags unknown compounds, unsupported doses, unseen lineages, missing genes, unstated donor overlap and exposure times, and counts independent donor groups per drug.
2. **Predictions.** Share `expression.csv`. `predict` writes `predictions.csv` and `prediction_record.json`: UTC time, SHA-256 of the bundle, the inputs and the predictions, the scoring protocol, and the record's own SHA-256.
3. **Receipt.** Before releasing any label, the partner runs `receipt --record prediction_record.json --labels labels.csv --out receipt.json`, keeps the receipt in its own system, and sends its digest somewhere with an independent timestamp (for example, an email to both labs). The receipt names the scoring protocol (`qhl-known-drug-scoring/3`).
4. **Labels and score.** The partner releases `labels.csv` (or scores locally). `score --bundle BUNDLE --receipt receipt.json --labels-released-utc …` runs only if all checks pass. It writes `score.json` and a `reconciliation.csv` with one line per request (with Broad ID and batch): eligible, or the first of withheld prediction, missing or non-finite label, contradictory donor statements, donor overlap yes or unknown, no donor group, or invalid exposure. Each drug's comparison count equals its lines marked `in_primary_comparison = yes`.

**Analysis.** The metric is error in each cell model's deviation from the mean of its group (drug, concentration, exposure, batch), on identical rows for all four models. A drug is compared only with at least 10 independent donor groups in groups of two or more models. Uncertainty comes from 1,000 donor-group resamples. An expression model beats a baseline only if its Bonferroni-adjusted 98.75% interval lies below zero. The answer is "expression helps" if one expression model beats both baselines, else "not demonstrated". With too little information it is "insufficient evidence", never a negative result.

| The software verifies | The partner is responsible for |
| --- | --- |
| The record matches its own SHA-256 and the receipt's digest; the predictions, cells file, bundle and scoring protocol match the record; the bundle passes its own SHA-256 checks, and only the registered frozen bundle (`1429a972…`) on a non-synthetic cohort yields a partner-study verdict; the labels match the receipt, if committed; one label per request, none unexpected; record time ≤ acknowledgement < label release ≤ scoring time | Keeping the receipt independently and timestamping it outside this software; reporting true acknowledgement and release times (only their order is checked); sharing no response before acknowledging; stating donor overlap, anonymization, units and normalization correctly |

**Rehearsal.** `synthetic-cohort --out DIR` writes SYNTHETIC partner files for practicing every step. Its scores are labelled "rehearsal only" and are not evidence. Records made under protocol 2 are still scored under protocol 2.

**Handling.** Partner files, predictions, receipts and model weights stay on the analysis machines and out of version control, and are deleted on request. Results describe cell-line assay response, not patient response.
