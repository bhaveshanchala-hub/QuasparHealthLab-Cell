# Analysis plan: does a learned ordering recover more measured positives than binding alone?

**Plan id `helios-candidate-ranking/1`.** Committed before any model is fitted and before any
outcome column is read. This is a repository plan, not an external preregistration: it is a public,
timestamped commitment inside this project, and it carries none of the independence of a registry
entry. Anything this plan does not specify, and that is decided later, must be reported as a
decision made after seeing data.

The question is narrow and it is the one the product raises: *for a researcher who can test three
targets, does a learned ordering put a measured positive in those three more often than ordering by
predicted binding?*

## What has already been inspected

Recorded here because a plan written after looking is worth less, and pretending otherwise is worse.

**Read, from the IMPROVE release** (`src/improve_dataset.py`, findings in `docs/improve-dataset.md`):
every non-outcome column of the four cached files; row, patient, peptide, target and gene counts;
missing-value counts; the binding-rank distribution of screened versus unscreened peptides; the
peptide overlap with the bundled CEDAR table; the one-to-one join between the screened table and the
feature table; the published paper in full, including its selection rule and its reported totals.

**Not read:** `response`, `identity`, `validation` — in any file, at any time, by anyone on this
project. The adapter drops them and records any deliberate read in `seal-opened.log` beside the
data; that file does not exist. No positive count, no per-patient hit, no recognition rate from
these 70 patients has entered this repository.

**Previously revealed elsewhere:** this project has twice scored outcomes on TESLA's 6 patients
(`experiments/vaccine-benchmark-1/reveal.json`, `reveal-rag.json`) and once on the Zhao cohort
(20/80 binding, 22/80 learned). Those are different patients and different studies. The Zhao result
stands unchanged and is not reused as fresh evidence here.

**Decided before the split was computed:** everything in this document. The patient split below was
computed from patient codes and cohort labels alone and its digest recorded, so the split cannot be
retrofitted to a result.

## Definitions

### Assay unit

**One target = one mutation in one patient**, keyed `(Patient, Genomic_Position)`.

One mutation appears on as many as 138 rows of the published table — several peptide registers,
several alleles — and every one of those rows measures the same mutation. Counting rows as targets
would let a method fill a three-target shortlist with three readings of one mutation. There are
6,104 targets across 17,520 assay rows.

**A target's representative row** is its lowest-`RankEL` row, ties broken by the tie rule below.
Every method scores that one row, so no method may choose a different peptide for the same mutation
and no method is rewarded for the number of registers a mutation happens to have. That mirrors what
a researcher does: a mutation is worth testing on its best-looking peptide.

*(Clarified before any model was fitted, and before any outcome was read. Version 1 of this file
said "the most favourable score among its rows", which is the same thing for an ordering by binding
rank but ambiguous for a probability — taking a maximum over a variable number of rows would favour
mutations with many registers. The representative row is the stricter reading and is what the code
implements.)*

**A target's outcome**, once the seal is opened:

- **positive** — at least one of its screened rows is recorded as recognized;
- **negative** — all of its screened rows were screened and none is recorded as recognized.

Every target in the screened table is one or the other, because every row in that table was
screened. A negative is *negative as screened*: other registers or alleles of the same mutation may
never have been tested, and that limitation is reported with the result. **No peptide from
`01_Not_validated_neoepitopes_extra.txt` is ever an outcome.** Untested is not negative, and the
adapter provides no way to make it one.

### Patient groups

All 70 patients: melanoma 26, bladder 24, basket 20. Whole patients are held together everywhere —
in the development folds and in the development/holdout split. No patient contributes rows to both
sides of any boundary.

The three cohorts are different trials with different material (PBMC in bladder; PBMC and
tumour-infiltrating lymphocytes in melanoma and basket). Results are reported per cohort as well as
pooled.

#### The split

Computed from patient codes and cohort labels only, before any fitting:

- within each cohort, patients are ordered by `sha256(patient_code)` ascending;
- the first `ceil(0.3 × n)` of each cohort are **sealed**; the rest are **development**.

That gives **48 development patients** (4,435 targets) and **22 sealed patients** (1,669 targets):
8 of 26 melanoma, 8 of 24 bladder, 6 of 20 basket.

The ordered assignment `cohort\tpatient\tarm`, sorted, has
sha256 `61a0d20448430ea78719a80843b22cdd06239d6ed81c1044e88fa2190b2c5a3b`. The code that performs
the split must reproduce that digest, and a test asserts it. The assignment itself is not committed,
because the reuse terms for these records are unsettled.

### Eligible pool

The 17,520 screened rows, and only those. A target is eligible for a patient if at least one of its
rows is in that table. All 70 patients have more than three distinct targets (minimum 5), so no
patient is excluded for pool size.

**The pool is already filtered.** The study screened peptides selected by a per-patient binding-rank
threshold (`RankEL < 2`, tightened to `< 0.5` for patients with many candidates) and restricted to
transcribed regions (TPM > 0.1). 52.7 % of screened rows are `RankEL ≤ 0.5` against 11.9 % of the
unscreened remainder. So the binding comparator is being judged inside a band it helped select,
where its remaining room to discriminate is reduced, and the learned method is being judged on a
pool it did not select. This cuts in both directions and cannot be corrected for here. Every result
from this plan is a result *within the screened band* and will be stated that way.

### Endpoint

**Primary: the fraction of patients with at least one positive target among their top three
distinct targets.** Counted per patient, over the same patients and the same eligible targets for
both methods. Patients with no positive target anywhere in their eligible pool are included in the
denominator — they cannot be rescued by any ordering, and dropping them would inflate both methods.

**Secondary, reported but not decisive:** positives recovered per three tested (the count, not the
rate); the number of patients where each method wins, loses and ties; coverage; and the same
numbers per cohort.

**Not endpoints, and not claimed:** vaccine-induced response, clinical benefit, or any probability
that a target will work in a person. These are T-cell recognition assays on material whose timing
relative to treatment the paper does not state.

### Timing

Unknown. The paper names the material but not when it was drawn relative to therapy for any cohort.
A positive here may be a pre-existing response or one present under treatment. This is the largest
unresolved question about the records and it is question 2 of the request in
`docs/improve-dataset.md`. Until it is answered, no result from this plan may be described as
baseline recognition, as a treatment effect, or as a vaccine response.

### Budget

**Three distinct targets per patient.** Fixed in advance; the product's shortlist is three, and the
build specification sets three.

### Tie policy

Deterministic, declared now, applied identically to every method:

1. better score first (lower for a rank, higher for a probability);
2. then lower `RankEL`;
3. then the lexicographically smaller mutant peptide;
4. then the lexicographically smaller `Genomic_Position`.

No random tie-breaking, no seed-dependent ordering, and nothing that consults an outcome. Ties are
counted and reported: if a method's third slot is a tie that the rule resolved, that is recorded.

### Abstentions

The challenger abstains on a target whose required features are missing. Abstention rules:

- an abstained target keeps its place in the eligible pool, is ranked last by the challenger, and is
  never silently dropped;
- a patient for whom the challenger can score fewer than three targets is an **abstaining patient**;
- abstaining patients are reported in the headline denominator with whatever the challenger actually
  returned (so an abstention can cost the challenger a hit), **and** separately as a count, **and**
  the comparison is reported a second time restricted to patients both methods scored in full.

Reporting it only one way would let an abstention be either a free pass or a penalty depending on
which number flattered the challenger. Both are reported, and the restricted comparison is labelled
as a subset analysis.

### Comparator

**Primary comparator: the Studio binding order** — targets ascending by `RankEL`, the NetMHCpan 4.0
eluted-ligand percentile rank of the mutant peptide, which is what this project's default ordering
uses when a case carries a binding rank. The eluted-ligand percentile rank, a binding-affinity
percentile rank, a predicted IC50 in nM and a presentation percentile are **different quantities**.
This comparison uses `RankEL` on both sides and substitutes none of them for another. The historical
Zhao comparison used that cohort's own predicted values and is not merged with this one.

**Reference baselines, reported alongside:** gene expression descending (`Expression`), and a
constant ordering (the pool's own order) as a floor. A challenger that does not beat expression
alone has not earned attention.

**Challenger:** one small regularized logistic regression (L2, no interactions, no per-cohort terms),
fitted on target-level rows, with these eight prediction-time features and no others:

| Feature | What it is |
|---|---|
| `RankEL` (log) | mutant peptide, NetMHCpan 4.0 eluted-ligand %Rank |
| `RankEL_wt` (log) | the wild-type counterpart's %Rank, giving differential agretopicity without a composite |
| `Expression` (log1p) | gene-level TPM |
| `rna_af` | variant allele fraction in tumour RNA |
| `rna_total` (log1p) | RNA read depth at the variant |
| `VarAlFreq` | DNA variant allele frequency |
| `CelPrev` | cellular prevalence (clonality) |
| `SelfSim` | similarity of the mutant peptide to the self proteome |

Excluded, each for a stated reason:

- `PrioScore`, `pMHC`, `NetMHCExp`, `norm_pMHC`, `ValMutRNACoef`, `Foreigness` — composite scores
  whose fitting provenance we have not established. If any was fitted against these outcomes, using
  it is leakage.
- `Prime` — PRIME is itself trained on immunogenicity data that may overlap these assays.
- `Partition` — the authors' own cross-validation folds.
- every feature that is constant within a patient (immune deconvolution, `CYT`, `HLA_num`, sample
  columns) — the metric is a *within-patient* ordering, so a per-patient constant cannot change any
  shortlist. Excluding them costs nothing and removes a class of patient-identifying features.
- outcomes, identifiers, row order, selection decisions and anything measured after the test.

Missing numeric values are not imputed to zero: zero TPM and unmeasured TPM are different states, as
they are everywhere else in Helios. A missing required feature triggers the abstention rule above.

*(Clarified before fitting, after measuring coverage and before reading any outcome. All eight
features are present on all 17,520 rows of the feature table, so no target abstains on these
records. But `rna_af` is only defined where `rna_total > 0`: 998 rows (5.7 %) have **zero read depth
at the variant**, and all 998 carry `rna_af = 0`, while 6,940 rows carry a genuinely measured
`rna_af = 0` at non-zero depth. Those are different states and must not collapse. They do not
collapse here, because depth is itself a feature: the pair (fraction 0, depth 0) is distinguishable
from (fraction 0, depth 500). Nothing is imputed and no row is dropped. Where the product reports
this evidence to a researcher, "no coverage" and "covered, variant not seen" remain separately
labelled, as they already are.)*

**Required ablation:** the same model, same folds, same seeds, with `rna_af` and `rna_total`
dropped. If removing the RNA evidence does not hurt, Helios does not get to claim that its RNA
evidence helps the ordering.

### Fitting discipline

- Five grouped folds over the 48 development patients, whole patients held together, seed `20261221`
  recorded in code.
- Every transform (log, centring, scaling) and every hyperparameter (the L2 strength, from a fixed
  small grid) is fitted **inside** each training fold. Nothing is fitted on the fold being scored.
- Development comparisons use out-of-fold predictions only.
- Reported at the patient level with a patient bootstrap (10,000 resamples of patients, seed
  recorded) for the paired difference.

### Minimum useful effect

**+5 percentage points** on the primary endpoint, with the paired 95 % bootstrap lower bound above
zero. This is the threshold already registered for a default change in this project, and it is not
being loosened for a dataset that happens to be available: the historical Zhao comparison was
+2.5 points (95 % interval −2.5 to +7.5) and did not clear it.

### Decision rule

Written now so that neither outcome can be renegotiated later.

1. **Development.** Fit and compare out-of-fold on the 48 development patients.
   - If the challenger's gain over the binding order is **< +5 points**, the seal stays shut. The
     development result is reported as it is, the challenger stays in the evaluation workspace, the
     Studio default does not change, and no sealed-patient outcome is read. A negative result is the
     result.
   - If the gain is **≥ +5 points**, proceed to step 2.
2. **Freeze.** Features, transforms, weights, the L2 value, the split, the tie rule, the abstention
   rule, the aggregation rule and the per-patient candidate lists are written to a file and hashed.
   The frozen artifact is what scores the holdout; nothing is refitted after the hash.
3. **Evaluate once.** Read the outcomes of the 22 sealed patients, with a reason recorded in
   `seal-opened.log`, and score both methods. **Once.** No second look, no variant, no "and if we
   also tried", no re-split. If the holdout result disappoints, that is the finding, and the next
   experiment needs new patients, not another pass over these.
4. **Promotion is not automatic and is not granted by this plan.** A change of Studio's default
   ordering requires: a fresh compatible evaluation, ≥ +5 points with a paired 95 % lower bound above
   zero, adequate coverage, settled reuse terms for the evidence, and a separate human review. Until
   all of that holds, binding order remains the default and the learned model remains unavailable in
   the product for incompatible cases.

## What a result from this plan cannot support

- Any statement about vaccine-induced response, because the endpoint is recognition and the timing
  is unknown.
- Any statement about clinical outcome.
- Any statement about performance on an unfiltered candidate pool, because the pool is
  binding-filtered and expression-filtered by the study's own design.
- Any reusable published artifact derived from these records until the authors confirm terms.
- Any claim about non-overlap with the external predictors whose scores are features, because
  patient-level overlap across studies cannot be checked from these files.

## Reproducing it

```bash
python -I src/improve_dataset.py audit .data-cache/vaccine-benchmark-1/improve
python -I tests/test_improve_dataset.py
```

The fitting and evaluation commands are added with the code that implements this plan, in the same
form: a command, a seed, and a recorded artifact hash. The plan is versioned; a change to any
definition above opens `helios-candidate-ranking/2` with the reason for the change recorded, rather
than editing this file.
