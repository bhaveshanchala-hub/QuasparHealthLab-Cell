# Smallest data request — independent recognition benchmark

**For: Dr. Qiang.** Research use only; no treatment recommendation. This is the
minimal, non-identifying addition that would let the registered Helios benchmark
(`plan.md`) run **once, blind,** on an independent existing-recognition cohort.
Everything larger than this list is unnecessary.

## Why a request is needed (one paragraph)

The IMPROVE cohorts (70 patients, DNA-barcoded pMHC multimers, pre-existing
recognition tested per individual candidate) are exactly the right *kind* of data
— see `improve-audit.md`. But the openly released table
(`In_house_neoepitope_for_CV.tsv`) carries only three columns — `Mut_peptide`,
`HLA_allele`, `response` — with **no patient identifier and none of the 27
selection-time features**. Without a patient id we cannot form per-patient pools
or apply a "three tests per patient" budget; without the features we cannot
generate the binding-baseline or evidence-model picks. The feature values and the
raw per-patient sequencing are not deposited. So **0 of 70** patients are usable
today.

## The smallest request

For **one cohort — the melanoma TIL-ACT cohort (Kristensen, 26 patients)**, which
matches TESLA's cancer type most closely, please share the per-candidate feature
table **you already computed**, with a coded patient id added, and **keep the
recognition outcomes yourself** (you act as the blind evaluator). One row per
neoepitope candidate, with these columns:

| Field | Why it's needed | Already computed by IMPROVE? |
|---|---|---|
| `coded_patient_id` | to form per-patient pools and the 3-test budget; a coded label (P1…P26) is fine — **no name, MRN or date** | yes (MM ids; just coded) |
| `candidate_id` | to match picks to outcomes by (patient, candidate) | yes |
| `HLA_allele`, `peptide` | pool definition / redundancy check | yes (already public) |
| `RankBA`, `RankEL` | predicted MHC binding → Helios `net_affinity` + the binder floor | yes (NetMHCpan 4.0) |
| `Stability` | → `binding_stability` | yes (NetMHCstabpan 1.0) |
| `Expression` | → `tumor_abundance` | yes |
| `Foreigness`, `PrioScore`, `DAI`, `SelfSim`, `HydroCore` | the remaining oriented evidence features | yes |

**Held back by you (the evaluator), never sent to us before the reveal:** the
per-candidate recognition outcome (`response`) — positive / negative / untested.
We freeze and hash our three picks per patient from the features above, send you
the frozen picks, and you score them.

### Two fields IMPROVE does not have (optional)
- `measured_affinity` (wet-lab binding): IMPROVE used predicted binding only. If
  it does not exist, we will **drop `measured_affinity` from the evidence model
  for this cohort and disclose it** — no need to generate it.
- a `number_predicting` / method-agreement count: IMPROVE has no consensus
  feature. If absent, we substitute a constant uncertainty and disclose it.

Neither is required; the benchmark runs on the six shared features.

## Exactly what is missing today (the gap, field by field)

1. **Patient identifier** on the per-candidate table (coded is fine). — *blocking*
2. **The selection-time feature columns** listed above, joined to that table. — *blocking*
3. **Reuse terms**: confirmation we may use this coded table for a one-time
   benchmark, and an explicit license on the released data. — *needed before use*
4. (Optional) measured binding affinity; a method-agreement count. — *not blocking*

## How the blind run would work (so nothing needs renegotiating later)

1. You send the feature table + coded patient ids **with `response` withheld**.
2. We fit nothing new on your data; we apply the TESLA-developed model and the
   established binding baseline, freeze three picks per patient, and hash them
   (`vaccine_benchmark.py lock` → `picks-lock.json`, `model.json`).
3. We send you the frozen picks and the scoring code hash.
4. **You** run the reveal (or verify our hashes first), matching by
   (patient id, candidate id), and report, per patient: hit (≥1 confirmed
   positive in 3), miss (3 confirmed negatives), or indeterminate (an untested
   pick, none positive).
5. We report patients gained, lost, missed-by-both, and indeterminate, with the
   paired 95% interval and cohort-level counts — the same endpoints as the
   development report.

This keeps your outcomes blind to us until the picks are frozen, reuses only the
features IMPROVE already computed, and asks for nothing identifying.
