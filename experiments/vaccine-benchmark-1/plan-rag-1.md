# Pre-registration — does retrieving prior human cancer research help? (rag-1)

**Research use only. Not a treatment recommendation.** This plan is registered **before** the comparison is
run. It extends `plan.md` (the budget-3 recognition benchmark) with a retrieval-augmented challenger. The
development comparison uses only existing-recognition development cohorts; IMPROVE's 70 patients are a **sealed
external test** (outcomes held by a separate evaluator; see `improve-audit.md`, Part 2 external path).

## The question

At a budget of **three** confirmatory T-cell assays per patient, does adding **retrieved prior human cancer
research** to a simple shared-input model help a lab find **≥1 candidate the patient's own T cells already
recognize** for MORE patients than (a) the established binding ranking and (b) the same model without
retrieval? Several candidates can be useful; there is no unique winner to recover.

## Endpoint and metrics (frozen)

- Primary: fraction of eligible patients with **≥1 confirmed recognized candidate in ≤3 picks** (the `plan.md`
  endpoint, three-way scored: hit / miss / indeterminate, abstained for an empty pick list).
- Retrieval-specific: **how often retrieval changed a pick** (picks differing between the model with vs without
  retrieval), patients **gained a hit**, **lost a hit**, remained **indeterminate**, and **missed by both**.
- Uncertainty: patient-clustered paired bootstrap 95% interval on the challenger−comparator rate difference;
  MCID = **+10 pp** (as in `plan.md`). Show one case where retrieval helped and one where it hurt, if both exist.

## Endpoints kept separate (never pooled)

Three endpoints are recorded and **never mixed**: (1) existing T-cell **recognition** (multimer/tetramer/
ELISpot/co-culture of a pre-existing response), (2) **vaccine-induced** response, (3) **tumor killing /
cytotoxicity**. Only **recognition** observations enter training, the evidence index, and scoring.

## Development set (existing-recognition only; finalized from the Part-3 audit)

Candidate sources, each individually-assayed, endpoint = recognition, independent of the sealed IMPROVE 70:
- **TESLA** (Wells et al., Cell 2020) — 6 patients, already in hand (licensed, `.data-cache/`).
- **Müller / NCI-HiTIDE** harmonized recognition set (Gfeller lab) — pending the audit for exact counts,
  per-source assay type, license, and per-row source citations.
- **CEDAR** (Cancer Epitope Database and Analysis Resource, LJI) — human cancer neoepitope recognition assays
  with per-assay source PMIDs — pending the audit for export mechanism, negatives coverage, and license.

The concrete included-source list, counts, and license notes are finalized in `dev-set-and-index.md` after the
audit (which reads availability/overlap only, never a sealed outcome).

## The evidence index (retrieval corpus)

A table of prior **individually-assayed recognition** observations, one row per observation:
`{peptide, hla_allele, gene/mutation, recognized(bool), source_pmid, source_study, patient_or_donor_id}`.
**Every retrieved observation carries a source citation (PMID/DOI).** Retrieval for a query candidate returns
matching prior observations by (exact peptide), (gene+HLA), and (close peptide) similarity, producing
retrieved-evidence features (e.g. count of prior OTHER-patient recognized matches). These augment the shared
model; they are not a ranking on their own.

## Leakage exclusions (enforced in code, not just prose)

From **both** training and the evidence index we exclude:
1. **The sealed IMPROVE 70 patients** and their three source studies (Kristensen melanoma TIL-ACT, Holm mUC,
   RH basket) — IMPROVE is the external test.
2. **The patient/study currently being scored** — when scoring patient P from study S, the index contains no
   observation from P and no observation from S (whole-patient, and where feasible whole-study, hold-out).
3. **Any database/paper entry that republishes a held-out cohort's outcomes** — CEDAR/Müller rows whose source
   PMID is a held-out study are dropped (matched by source PMID).
A source citation is retained for every surviving observation so exclusions are auditable.

## Methods compared (same patients, pools, budget-3 for all)

| Method | What it is |
|---|---|
| `binding_baseline` | established comparator: rank by predicted binding (nM for TESLA, %Rank externally — never mixed). |
| `shared_model` | simple global non-negative logistic on the six **shared pretreatment inputs** (`model/2`). |
| `shared_model_plus_retrieval` | `shared_model` + retrieved-evidence features (the RAG challenger). |
| `retrieval_shuffled_control` | identical to the challenger but retrieved evidence is **permuted across cases**, breaking the case↔evidence correspondence — isolates whether genuine retrieval (not just an extra feature) helps. |

## Design

- Train on **CPU** first (sorts + a small logistic + index lookups; no GPU; paid compute on hold).
- Hold out **whole patients** (grouped CV); hold out **whole studies** where feasible.
- Same candidate pool and same three-test budget for every method and patient.
- Pre-register → generate label-free picks → freeze (hash picks + models + evidence-index digest + scoring
  code + coded patient list) → score. The reveal verifies all hashes before reading any outcome.

## Decision rule (Part 5)

Run the eligible development comparisons and report the actual numbers. **If** the retrieval challenger beats
both the binding baseline and the no-retrieval model by the MCID with an interval excluding zero, freeze one
model + its evidence index + comparator + picks and request a **separate evaluator** to open IMPROVE outcomes
(never before the freeze). **If** retrieval improves only explanations (not the ranking), ship retrieval as an
**evidence/display feature** and retain the stronger ranking method. If neither, report no benefit.

## Constants (frozen here)

    PICKS = 3
    BINDER_FLOOR_NM = 500.0        # TESLA (nM)
    BINDER_FLOOR_RANK = 2.0        # external (%Rank); nM and %Rank never interchanged
    SHARED_FEATURES = ("binding_strength","tumor_abundance","binding_stability",
                       "frac_hydrophobic","agretopicity","foreignness")  # binding_strength = within-patient percentile
    RETRIEVAL_MATCH = ("exact_peptide","gene_plus_hla","peptide_kmer>=7")
    MCID_ABS_RATE_GAIN = 0.10
    BOOTSTRAP = 2000
    SEED = 20261207

## What is committed

Only aggregates, this plan, the finalized source/exclusion notes, the frozen hashes (picks, models, evidence-
index digest, scoring code), and the write-ups. Per-candidate inputs, peptide sequences, HLA genotypes,
per-patient positive counts, the evidence index itself, and the sealed IMPROVE outcomes stay under
`.data-cache/` (git-ignored) or with the evaluator. Prompts stay out of Git; paid compute on hold.
