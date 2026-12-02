# Partner data specification: blinded known-drug evaluation

**Purpose.** This specification describes a blinded test of seven drug-specific models fit on PRISM 19Q4 HTS002. Each model predicts the log2 fold change in viability of a cell model, relative to its vehicle control, at a tested concentration. Its inputs are the cell model's untreated expression and lineage. Two expression models (one biomarker gene; 50–200 screened genes) are compared with two baselines: the training median per drug and concentration, and a drug-specific lineage model. Predictions are made and recorded before the partner releases any response. The evaluation needs no patient data and no cell-model names.

## What to measure and record

| Item | Requirement |
| --- | --- |
| Compound identity | Full InChIKey of the tested structure, or a Broad ID, for one of the compounds below. Names are recorded but not used for matching. A key that matches only the first block (for example, another stereoisomer) is refused. |
| Concentration and units | Final well concentration in `M`, `mM`, `uM`, `nM` or `pM`. It must lie within 10% of a tested concentration: 10, 2.5, 0.625, 0.15625, 0.0390625, 0.00976562, 0.0024414 or 0.00061034 µM. No interpolation or extrapolation. |
| Exposure time | Hours from compound addition to readout, per row. The PRISM files used for training do not record exposure time, and the models do not use it. Scoring compares cells only within one compound, concentration, exposure time and assay batch (if given). |
| Assay readout and control | Report log2(treated ÷ vehicle control) for the same cell model on the same plate, with the vehicle (e.g. DMSO) at the matched final percentage. Take the median over replicate wells. State the readout (e.g. ATP luminescence or barcode abundance), the replicate count, the plate format and any positive control. PRISM measured pooled barcoded lines (Luminex MFI) relative to DMSO wells on the same detection plate, then applied ComBat and a median collapse. Readouts differ, so row-level error is secondary. |
| Tissue | Top-level OncoTree lineage as used by DepMap. Lineages with training data: Biliary Tract, Bladder/Urinary Tract, Bone, Bowel, Breast, CNS/Brain, Esophagus/Stomach, Fibroblast, Head and Neck, Kidney, Liver, Lung, Ovary/Fallopian Tube, Pancreas, Peripheral Nervous System, Pleura, Prostate, Skin, Soft Tissue, Thyroid, Uterus. For any other lineage, the lineage model returns the drug-and-concentration median. |
| Expression normalization | Bulk RNA-seq of untreated cells, protein-coding genes, log2(TPM + 1), as in DepMap 24Q4 `OmicsExpressionProteinCodingGenesTPMLogp1`. Do not z-score, rank or batch-correct. Gene headers are `SYMBOL (Entrez ID)` or a bare Entrez ID. The models read 942 genes. If a gene is missing or a value is not finite, that expression model is withheld for that cell; nothing is imputed. |
| Cell-model identifiers | Partner-assigned random codes with no names, RRIDs, STR profiles, donor or patient information. Models from one donor (parental and derived lines, isogenic pairs, repeat passages) share one `donor_group_id`. Mark `overlaps_training_cell_lines` = yes for any model in the training list, which is sent privately on request. Flagged models are not scored. |

| Compound | Broad compound prefix | InChIKey |
| --- | --- | --- |
| tepoxalin | BRD-K89714990 | XYKWNRUXCOIMFZ-UHFFFAOYSA-N |
| docetaxel | BRD-K30577245 | ZDZOTLJHXYCWBA-VCVYQWHSSA-N |
| paclitaxel | BRD-K62008436 | RCINICONZNJXQF-MZXODVADSA-N |
| vincristine | BRD-K12251893 | OGWKCGZFUXNPDA-CFWMRBGOSA-N |
| carfilzomib | BRD-K15179879 | BLMPQMFVWMYDKT-NZTKNTHTSA-N |
| anagrelide | BRD-K62200014 | OTBXOEAOVRKTNQ-UHFFFAOYSA-N |
| tanaproget | BRD-K99604664 | PYVFWTPEBMRKSR-UHFFFAOYSA-N |

## Files

- `requests.csv`: `request_id, cell_model_id, compound_name, compound_id, concentration, concentration_unit, exposure_time_h`, with optional `assay_batch`. Any other column is refused, so responses cannot travel with requests.
- `cells.csv`: `cell_model_id, donor_group_id, oncotree_lineage`, with optional `overlaps_training_cell_lines`.
- `expression.csv`: `cell_model_id` followed by one column per gene.
- `labels.csv`: `request_id, log2_fold_change`. Send this only in step 3.

## Sharing in three steps

1. **Metadata first.** Share `requests.csv`, `cells.csv` and the gene header line only: no expression values and no responses. A compatibility report flags each row as unknown compound, unsupported dose, unseen lineage or missing genes. Fix or exclude rows by agreement. The analysis plan is fixed in the model bundle before any prediction is made.
2. **Expression, then timestamped predictions.** Share `expression.csv`. The predictions file comes with a record that holds the UTC time, the SHA-256 of the model bundle, every input file and the predictions, and the record's own SHA-256. The record, or its hash, goes to the partner before any label is released, and the partner acknowledges it in writing with a time. Responses stay blinded throughout. The partner may keep them and run the scoring command (`src/known_drug_bundle.py score`, NumPy only) locally.
3. **Unblinding and comparison.** After the record, the partner releases `labels.csv` or scores locally. Scoring refuses labels dated before the record, and predictions or cell files that differ from the recorded hashes. It compares each expression model with both baselines on identical rows. The primary metric is error in each cell's deviation from the mean over cells at the same compound, concentration, exposure time and batch. Uncertainty comes from resampling donor groups (1,000 draws). An expression model is said to beat a baseline only if the Bonferroni-adjusted (four comparisons) 98.75% interval lies below zero. Within-group Spearman correlation and row error are reported as secondary results.

**Handling.** Partner files, predictions and model weights stay on the analysis machine and outside version control. They are deleted on request. Results describe cell-line assay response, not patient response.
