# Coded data dictionary: partner validation 1

Human-readable copy of `data-dictionary.json`. The JSON governs, and `src/partner_feasibility.py` enforces it.

## Principles

- Every person, specimen and model is identified only by a random partner code. No names, dates of birth, medical record numbers, cell-line names, RRIDs, Cellosaurus ids or STR profiles.
- Four outcome domains are kept in separate files and analysed separately: retrospective observations, tumour-cell response, immune recognition, clinical outcomes. Clinical outcomes are not requested and are refused.
- Feasibility uses metadata only (files marked step 1). No expression values and no outcomes are shared before predictions are locked.
- Outcome files (step 4) are released only after the prediction lock and its independent timestamp.

## Steps

1. feasibility: coded metadata only (models.csv, panel.csv, profile_header.txt; optional immune_candidates_meta.csv, retrospective_manifest.csv)
2. pretreatment profiles (profiles.csv) shared; Helios makes and locks its picks
3. the partner keeps a receipt of the lock with an independent timestamp, then runs the experiment; results measured before the lock are retrospective observations, not validation
4. outcome files released (tumour_response.csv; optionally immune_recognition.csv) and scored once under the statistical analysis plan

## Data domains (outcome domains kept separate)

- **specimen metadata**: Coded description of each model and its donor group.
- **planned experiment**: The compounds, concentrations and assay the laboratory plans to run anyway.
- **pretreatment profile**: Untreated bulk RNA of each model. Header only at feasibility; values at step 2.
- **tumour cell response**: Measured viability response of each model to each compound. Primary outcome. Step 4 only.
- **immune recognition**: Measured T-cell recognition of candidate antigens. A separate, optional secondary study. Step 4 only.
- **retrospective observations**: Results the laboratory measured before this study. Used only for a labelled retrospective replay, never as validation.
- **clinical outcomes**: Patient response, survival, progression. Not requested; refused in every file.

## `models.csv` (step 1, required; domain: specimen metadata)

| Column | Type | Required | Allowed values / meaning |
|---|---|---|---|
| `model_code` | code | yes | pattern `^M[0-9]{3,6}$`. random partner code of the tumour model |
| `donor_group_code` | code | yes | pattern `^D[0-9]{3,6}$`. random code shared by all models from one donor; the unit of analysis |
| `model_type` | enum | yes | cell_line, organoid, pdx_derived_culture, primary_culture |
| `oncotree_lineage` | enum | yes | Biliary Tract, Bladder/Urinary Tract, Bone, Bowel, Breast, CNS/Brain, Esophagus/Stomach, Fibroblast, Head and Neck, Kidney, Liver, Lung, Ovary/Fallopian Tube, Pancreas, Peripheral Nervous System, Pleura, Prostate, Skin, Soft Tissue, Thyroid, Uterus, Myeloid, Lymphoid, other. top-level OncoTree lineage as used by DepMap |
| `site_band` | enum | yes | primary, metastasis, unknown |
| `donor_treatment_band` | enum | yes | treatment_naive, pretreated, unknown |
| `passage_band` | enum | yes | <=5, 6-15, >15, unknown |
| `overlaps_training_donors` | enum | yes | yes, no, unknown. whether the donor is in DepMap/PRISM training data (list sent privately on request); only 'no' is eligible |
| `profile_planned` | enum | yes | yes, no. untreated bulk RNA-seq will be available before outcomes are released |

## `panel.csv` (step 1, required; domain: planned experiment)

| Column | Type | Required | Allowed values / meaning |
|---|---|---|---|
| `model_code` | code | yes | pattern `^M[0-9]{3,6}$` |
| `compound_id` | text | yes | pattern `^(BRD-[A-Z][0-9]{8}/[A-Z]{14}-[A-Z]{10}-[A-Z])`. Broad id prefix or full InChIKey; names are not used for matching |
| `concentration_um` | number | yes | minimum 0. final well concentration in micromolar |
| `exposure_h` | number_or_unknown | yes | minimum 1 |
| `readout` | enum | yes | viability_atp, viability_resazurin, imaging_count, other |
| `replicate_wells` | integer | yes | minimum 1 |
| `vehicle` | enum | yes | DMSO, water, other |

## `profile_header.txt` (step 1, required; domain: pretreatment profile)

the header line only: model_code followed by gene columns written 'SYMBOL (Entrez)' or a bare Entrez id; no values


## `immune_candidates_meta.csv` (step 1, optional; domain: immune recognition)

| Column | Type | Required | Allowed values / meaning |
|---|---|---|---|
| `donor_group_code` | code | yes | pattern `^D[0-9]{3,6}$` |
| `n_candidates` | integer | yes | minimum 1 |
| `hla_typing_available` | enum | yes | yes, no |
| `assay_planned` | enum | yes | elispot, multimer, intracellular_cytokine, killing_assay, other |
| `effector_source` | enum | yes | autologous_til, autologous_pbmc, healthy_donor, engineered, other |

## `retrospective_manifest.csv` (step 1, optional; domain: retrospective observations)

| Column | Type | Required | Allowed values / meaning |
|---|---|---|---|
| `dataset_code` | code | yes | pattern `^R[0-9]{2,4}$` |
| `outcome_domain` | enum | yes | tumour_cell_response, immune_recognition |
| `n_donor_groups` | integer | yes | minimum 1 |
| `measured_before_study` | enum | yes | yes. retrospective by definition; analysed only as a labelled replay |

## `profiles.csv` (step 2, required; domain: pretreatment profile)

untreated bulk RNA of each model, one row per model: model_code then the same gene columns as profile_header.txt; values log2(TPM+1), blank = not measured. Shared only after feasibility is agreed and before any outcome exists or is released.

| Column | Type | Required | Allowed values / meaning |
|---|---|---|---|
| `model_code` | code | yes | pattern `^M[0-9]{3,6}$` |

Gene columns: as profile_header.txt; units log2(TPM+1) (the frozen model's DepMap 24Q4 units).

## `tumour_response.csv` (step 4, optional; domain: tumour cell response)

| Column | Type | Required | Allowed values / meaning |
|---|---|---|---|
| `model_code` | code | yes | pattern `^M[0-9]{3,6}$` |
| `compound_id` | text | yes |  |
| `concentration_um` | number | yes |  |
| `exposure_h` | number_or_unknown | yes |  |
| `log2_fold_change` | number | yes | log2(treated / vehicle), same model, same plate, median over replicate wells |
| `n_replicates` | integer | yes | minimum 1 |
| `qc_pass` | enum | yes | yes, no. laboratory QC decided before release (e.g. Z' and vehicle CV), never after seeing predictions |

## `immune_recognition.csv` (step 4, optional; domain: immune recognition)

| Column | Type | Required | Allowed values / meaning |
|---|---|---|---|
| `candidate_code` | code | yes | pattern `^C[0-9]{3,6}$` |
| `donor_group_code` | code | yes | pattern `^D[0-9]{3,6}$` |
| `recognised` | enum | yes | yes, no, indeterminate. by the assay's own pre-specified positivity rule |
| `assay` | enum | yes | elispot, multimer, intracellular_cytokine, killing_assay, other |
| `effector_source` | enum | yes | autologous_til, autologous_pbmc, healthy_donor, engineered, other |

## Refused in every file

A column whose name matches any of these words is refused. A value that looks like a date or an e-mail address is flagged as a possible identifier.

- **identifiers**: name, patient, surname, initials, dob, date_of_birth, birth, mrn, medical_record, hospital_number, nhs, ssn, address, postcode, zip, email, phone, rrid, cellosaurus, cvcl, str_profile, cell_line_name
- **clinical outcomes**: survival, overall_survival, os_months, pfs, progression, recist, clinical_response, best_response, death, relapse, recurrence, toxicity
- **outcomes at feasibility**: log2_fold_change, viability, auc, ic50, ec50, gi50, response, recognised, recognition, spot_count, killing, lysis, outcome
