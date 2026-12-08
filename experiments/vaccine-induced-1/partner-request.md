# Partner-lab data request — vaccine-induced response benchmark

_Research use only. This is the exact, minimal data a partner lab must provide for Helios to run the registered comparison (`plan.json`). Provide it under the data's own terms; it will live under `.data-cache/` (git-ignored) and never be committed. Only cohort-level aggregates are published._

The public record cannot answer the question today (see `feasibility.md`): no cohort offers an off-the-shelf, machine-readable table of per-candidate pretreatment **inputs** paired with the per-candidate vaccine-induced **outcome**, and the candidate cohorts are small and heterogeneous. The gap is specific.

## One table, one row per individually tested candidate per patient
Include **tested-negative candidates**, not only the responders. A candidate that was in the vaccine/assay but not individually deconvoluted is marked `UNKNOWN`, never a negative.

| Column | What it is | Why it is needed |
|---|---|---|
| `patient_id` | de-identified; all of a patient's rows kept together | patients are the resampling unit and never straddle a split |
| `candidate_id` | stable id for the immunizing candidate (peptide / neo-epitope) | the unit of selection |
| `predicted_binding` | predicted MHC binding: IC50 (nM) **or** %rank, **with predictor + version and class I/II stated** | this IS the standard-ranking comparator (method A) and a feature for B/C |
| `tumor_expression` | pretreatment RNA expression of the mutated allele/transcript (TPM) | pretreatment feature for B/C |
| `mutation_class` | neoORF / anchor sSNV / non-anchor sSNV / indel; plus an oncogene flag | pretreatment feature for B/C |
| `prevax_immune_measure` | pre-vaccination assay readout for this candidate (e.g. ex vivo ELISPOT SFC) | defines "new vs increased" |
| `postvax_response_raw` | post-vaccination readout for this candidate (same assay/units) | the paired half of the outcome |
| `postvax_response_call` | binary vaccine-induced response by the trial's pre-specified positivity rule (new **or** increased vs pre-vax) | the OUTCOME label |
| `assay` | assay + cell subset: ex vivo vs after pre-stimulation; CD4 vs CD8; ELISPOT/ICS/tetramer | so like is compared with like; the two subsets are scored separately |

## Per-patient / per-cohort metadata
- Cohort / trial id; **vaccine platform** (long peptide / RNA / dendritic cell) and **adjuvant**.
- **Cancer type**; **HLA genotype** per patient (for binding re-prediction and class matching).
- Whether any **concurrent therapy** could itself induce responses (e.g. checkpoint blockade). Such cohorts are excluded from the vaccine-induced-only endpoint or analysed separately (this is why Ott 2020 / NEO-PV-01 cannot be pooled naively).
- A **declaration of which other publications re-report the same patients** (so a held-out patient's paper and its follow-ups are excluded from training and from retrieval — e.g. Hu 2021 for NeoVax patients).

## Scale needed
- **For a within-cohort development look:** one cohort's full per-candidate table (e.g. the Ott 2017 CD8 arm: 91 candidates × 6 patients). This yields **development-only** LOPO evidence and adopts no method.
- **For a powered held-out test:** enough **whole** patients, from a compatible platform/assay/cancer, to form a development set and a disjoint held-out set — on the order of **tens of patients per split**. A ≥10-percentage-point coverage@3 difference with a discordant-pair rate ~0.3 needs roughly **80–120 patients**. Existing public vaccine-induced cohorts (Ott 6, Sahin 13, Carreno 3) are far below this.

## What NOT to send
- No prompts, no identifiable patient data, no licensed supplementary text for redistribution. Aggregates and the per-candidate table (under `.data-cache/`) are enough; Helios publishes only cohort-level numbers.

## How Helios consumes it
Place the table as JSON rows under `.data-cache/vaccine-induced-1/` and run:

```bash
python src/vaccine_induced.py score .data-cache/vaccine-induced-1/<your-table>.json
```

The command refuses any path outside `.data-cache/`. It locks all picks before revealing outcomes, scores coverage@3 for methods A/B/C, and reports gained/lost patients with a patient-clustered bootstrap. A single-cohort run is labelled development-only and adopts no method.
