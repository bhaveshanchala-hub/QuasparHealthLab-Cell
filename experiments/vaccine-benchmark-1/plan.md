# vaccine-benchmark-1 — does Helios help find a recognized neoantigen within a small test budget?

_Research use only. Nothing here is a treatment recommendation. This plan is registered and committed **before**
any new-method result is computed on recognition labels; the reveal follows in a separate commit. TESLA was
already opened in `vaccine-feasibility-1`, so every number produced here is **development** evidence, not an
independent confirmation — the independent test is a blinded partner cohort (§8), never these reused patients._

## The one question, fixed before computing

A researcher has an **existing list of candidate neoantigens** for one coded patient and can afford **three**
confirmatory T-cell assays. **At that budget of three, does a Helios method put at least one candidate that the
patient's own T cells recognize into the picks more often than the strongest established method does?**

- Several candidates can be useful; there is **no** requirement to recover a unique winner. The endpoint is
  "**≥1 confirmed hit in up to three picks**", per patient.
- The recognition endpoint here is **existing T-cell recognition** (the first thing a personalized vaccine must
  get right), kept distinct from **vaccine-induced** responses. The development benchmark (TESLA) measures
  existing recognition; vaccine-induced cohorts (Ott, Rojas) are audited in §1 and are candidates for the
  blinded test, not mixed into the development score.

## Data (development)

TESLA (Tumor nEoantigen SeLection Alliance; Wells et al., Cell 2020). Local copy of Table S4 under
`.data-cache/vaccine-benchmark-1/` (or reused from `vaccine-feasibility-1/`), **git-ignored, never committed**.
Public marginals only are committed: **6 patients, 608 synthesized candidate peptides, 37 validated as
recognized by autologous T cells.** Per-candidate rows carry both the methods' **inputs** and the recognition
**outcome** (`VALIDATED`), keyed by `PATIENT_ID` × `PMHC`.

- Candidate **pool** per patient = the candidates the consortium actually synthesized and tested for that
  patient (the "lab's existing list"). No pool is reconstructed from metadata here because the real tested list
  exists; if a future run lacks it, the pool-reconstruction rule and its disclosure live in the code and the
  report, never silently.
- **Inputs available at selection time** (used by the methods; never the label): `NETMHC_PAN_BINDING_AFFINITY`,
  `MEASURED_BINDING_AFFINITY`, `TUMOR_ABUNDANCE`, `BINDING_STABILITY`, `FRAC_HYDROPHOBIC`, `AGRETOPICITY`,
  `FOREIGNNESS`, `MUTATION_POSITION`, `PEP_LEN`, `NUMBER_PREDICTING`, `MHC` (patient HLA allele).
- **Outcome** (used only to score, after freeze): `VALIDATED` (binary recognition by the patient's own T cells).

## The budget, endpoint and references (registered)

- **Budget:** `PICKS = 3` tests per patient.
- **Primary endpoint:** the **fraction of eligible patients with ≥1 confirmed hit** among their ≤3 picks.
  "Eligible" = a patient whose pool contains at least one recognized candidate (otherwise no method can score a
  hit and the patient measures nothing about method skill). The eligible set and the full cohort are both
  reported; for TESLA all 6 patients have ≥1 positive, so eligible = 6.
- **Secondary, per patient:** hits per patient (count recovered), complete misses (a positive existed, none
  recovered), abstentions (no confident pick — not a forced spend), unknown outcomes (a picked candidate with no
  recorded assay result; never scored as a hit or a miss), and the **gain/loss vs the baseline** (did this
  patient flip from "no hit" to "hit" or the reverse, relative to the established comparator).
- **References:** closed-form **random-pick** expectation (budget × positives / pool) and the **ceiling**
  (did any recognized candidate exist to be found) for the ≥1-hit endpoint.

### Missing-label and no-pooling rules (registered, non-negotiable)

- A candidate that was **not individually tested** is **UNKNOWN**. It is never counted as a negative and never
  counted as a hit. A patient whose three picks are all UNKNOWN is an **abstention-equivalent on the outcome**,
  reported as "outcome unknown", not as a miss.
- A **pooled** response (e.g. a positive reported for a peptide mixture) is **never** attributed to an
  individual candidate. The development benchmark uses only individually-tested candidate labels.

## The methods compared (same pool, same budget, patients kept whole)

1. **`binding_baseline` (established).** Rank the pool by predicted MHC-I binding (`NETMHC_PAN_BINDING_AFFINITY`,
   strongest binder first); abstain if no candidate binds at or below the **500 nM** floor. This is the
   strongest simple established method and the pre-registered comparator.
2. **`evidence_model` (transparent).** A small, inspectable additive model over the **documented** peptide- and
   tumor-level features above (z-scored per fold; signs fixed to the published immunogenicity direction:
   stronger binding, higher stability, higher foreignness, higher tumor abundance, more hydrophobic TCR-contact
   residues, lower agretopicity → higher score). Weights are fit by **leave-one-patient-out** logistic
   regression on the other patients' individually-tested labels and reported in full. Abstains on the same
   500 nM confident-binder floor. No per-patient tuning.
3. **`shortlist_selection` (challenger).** Starts from the `evidence_model` score but selects the three as a
   **shortlist, not a top-3 ranking**: it (a) **penalizes redundancy** — once a candidate is picked, other
   candidates that share its HLA allele or its source mutation are down-weighted, so the budget is not spent on
   near-duplicates of one bet; and (b) is **uncertainty-aware** — a candidate with thin supporting evidence
   (few predictors agreeing, `NUMBER_PREDICTING` low, or a missing feature) is shrunk toward the pool mean.
   Greedy, deterministic, fit LOPO like `evidence_model`. This is the Helios method under test.
4. **`wrong_patient_control`.** The `evidence_model`, but each patient's **tumor-specific** input
   (`TUMOR_ABUNDANCE`) is replaced by a different patient's (a fixed cyclic shift of patient ids,
   seed-averaged over the shifts). Peptide-intrinsic features are left intact. This isolates **whether correctly
   matching the patient's own tumor information to the candidate adds value** over the peptide-intrinsic signal.
   If matching carries the signal, the correctly-matched methods beat this control; if not, they collapse toward
   it. The closed-form random-pick expectation is the additional floor.

**Overlap with pretrained models (disclosed, not hidden).** `NETMHC_PAN_BINDING_AFFINITY` is itself the output
of NetMHCpan, a model trained on external IEDB binding data; its training may overlap the HLA alleles (not the
recognition labels) in TESLA. The `evidence_model` and `shortlist_selection` are fit **only** on TESLA features
with LOPO, so no recognition label leaks across patients. This overlap is reported beside every result.

## Fitting and split discipline

- **Keep each patient whole.** A patient's candidates never straddle a fit/score split. All fitting is
  **leave-one-patient-out**; HLA genotype and TCR repertoire are patient-level confounders.
- **Leave-one-study-out (LOSO)** is reported where feasible. TESLA is a single study, so within-TESLA the LOPO
  result is the within-study estimate; a true LOSO needs a second labeled study and is deferred to the blinded
  cohort (§8). This limitation is stated, not worked around.
- The existing **drug-response** ten-to-three workflow (`helios_shortlist2.py`, `helios_personalization.py`)
  stays a **separate** research tool; this benchmark does not touch it.

## Pre-registered confirmatory contrast (§ part 4)

- **Challenger:** `shortlist_selection`. **Comparator:** `binding_baseline` (the strongest eligible established
  method).
- **Endpoint:** fraction of eligible patients with ≥1 confirmed hit at budget 3.
- **Analysis:** **paired, patient-level.** Per patient, record whether each method got ≥1 hit; the contrast is
  the difference in the ≥1-hit rate, tested with a **patient-clustered bootstrap** (resampling unit = patient)
  and reported with its 95% interval and the **discordant pairs** (patients where exactly one method got a hit),
  i.e. a McNemar-style paired view. Every patient is reported; no single collapsed win/lose number replaces the
  per-patient table.
- **Exclusions:** a patient with no recognized candidate in its pool (not applicable to TESLA); a patient whose
  three picks are all UNKNOWN (outcome-unknown, excluded from the hit/miss numerator and counted separately).
- **Minimum improvement worth a partner changing its workflow (MCID):** **+1 additional patient with a hit per
  10 patients at the same budget** — a +10 percentage-point absolute gain in the ≥1-hit rate, sustained. Below
  that, the extra method complexity is not worth adopting over the binding baseline.
- **Power:** reported in the result as the number of independent, adequately-labeled patients needed to resolve
  the MCID at the observed discordant-pair rate (paired binary / McNemar power). The TESLA development N (6) is
  stated against that number so the shortfall is explicit.

## Freeze procedure

Before scoring against `VALIDATED`: (1) this plan is committed; (2) the code that produces each method's picks
is committed; (3) each method's **per-patient picks** (candidate ids only, no labels) are written to a frozen
manifest and **hashed**, and the hash is committed, so the picks cannot be edited after the labels are read.
The reveal (hits, misses, the paired contrast) is a **separate** later commit that references the frozen hash.

## Independent validation (§ part 4 continued)

TESLA is reused development data and **cannot** be relabeled as independent confirmation. If the §1 audit finds
no genuinely independent, adequately individually-labeled cohort that is accessible, the deliverable is the
development result **plus** a precise **blinded data request** (what a partner sends before vs after our picks
lock), extending the two-phase pattern already used in `helios-cohort-1`. Vaccine-induced cohorts (Ott, Rojas)
are a different endpoint and are only used as blinded-test targets if their individual-level labels qualify.

## Constants (frozen here)

    PICKS = 3
    BINDER_FLOOR_NM = 500.0
    EVIDENCE_FEATURES = ("net_affinity","measured_affinity","tumor_abundance","binding_stability",
                         "frac_hydrophobic","agretopicity","foreignness")
    # pep_len is available at selection time but is EXCLUDED from the sign-constrained evidence model: it has
    # no agreed immunogenicity direction, so it gets no sign prior. Documented here so plan and code agree.
    REDUNDANCY_KEYS = ("mhc_allele","source_mutation")   # source_mutation proxied by peptide stem where needed
    UNCERTAINTY_INPUT = "number_predicting"
    CONTROL_SHIFTS = (1, 2, 3, 4, 5)   # cyclic patient-id shifts, seed-averaged
    MCID_ABS_RATE_GAIN = 0.10
    BOOTSTRAP = 2000
    SEED = 20261207

## What is committed

Only aggregates, this plan, the registered constants, the frozen pick-hash, and the write-ups. Per-candidate
inputs, labels, peptide sequences, HLA genotypes, per-patient positive counts, and the pick manifests stay
under `.data-cache/` (git-ignored). No GPU is used; the methods are sorts, a small logistic fit, and counts over
a 608-row table — instant on CPU. sci-Plex 3 and CTRPv2 stay sealed.
