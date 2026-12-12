# Blinded data request — an independent cohort to test the Helios neoantigen shortlist

_Research use only. Nothing here is a treatment recommendation. This is a request specification to hand to a
partner lab or biobank. No private data, recognition labels, peptide sequences or HLA genotypes are involved in
sending it._

## Why this request exists

On the development benchmark (TESLA, reused from `vaccine-feasibility-1`), at a budget of three confirmatory
assays per patient, the Helios shortlist did **not** beat the established binding baseline on the "≥1 recognized
candidate recovered" endpoint, and the transparent evidence model only **tied** the baseline's patient count
while helping a *different* pair of patients. With six development patients the paired interval spans more than
the entire plausible range, and the registered minimum improvement worth a partner changing its workflow
(**+10 percentage points** in the ≥1-hit rate) would take on the order of **~400 independent patients** to
resolve at the observed discordant-pair rate. TESLA cannot carry that weight and, being already opened in prior
Helios work, **cannot be relabeled as independent confirmation.** This request is what an independent test needs.

## What the method does, in one line

Given a patient's **existing list of candidate neoantigens** and a budget of **three** confirmatory T-cell
assays, it picks three candidates to test, aiming to include **at least one** the patient's own T cells
recognize. Several picks can be useful; there is no requirement to recover a unique winner.

## The endpoint, kept honest and kept distinct

- **Primary endpoint: existing T-cell recognition** — does the patient's own (pre-existing / ex-vivo-expanded)
  T-cell repertoire recognize the candidate, by a multimer or activation assay. This is TESLA's endpoint and the
  first thing a personalized vaccine must get right.
- **Vaccine-induced responses** (de-novo responses that appear only after vaccination, as in Ott 2017 /
  Rojas 2023) are a **different** endpoint. If your cohort is a vaccine trial, report induced responses as a
  **separate stratum**, never merged with pre-existing recognition.
- **Individually-tested only.** Every recognition call must be for a **single candidate**. A response measured
  against a **pool** of peptides is **not** attributed to any one candidate and is excluded from the endpoint.

## The two-phase blinded hand-off (so the test stays independent)

The model predicts recognition from candidate- and tumor-level features, so receiving the recognition labels (or
anything that reconstructs them) before our picks are frozen would make the test circular.

### Phase 1 — send now, before we lock (no outcomes)
Per patient, for each candidate on the **existing candidate list** (the list the lab would actually have chosen
from — send it as-is; if there is no pre-existing list, send the enumerated candidates and the exact rule used to
enumerate them, so the pool reconstruction is disclosed, not silent):
- candidate identifier (an opaque per-candidate code is fine), the restricting **HLA allele**, peptide length;
- the selection-time **features**: predicted MHC-I binding (and the predictor + version used), measured binding
  if available, **tumor abundance / expression of the source gene**, binding stability, agretopicity,
  foreignness, hydrophobicity — whatever of these you have, named; missing ones named as missing;
- the candidate's **source gene** (for the explainability view), kept distinct from any gene whose expression
  was measured;
- patient-level design metadata: cancer type, sample source, HLA genotype (4-digit), assay to be used, timing
  (pre-existing vs which post-vaccination day), vehicle/controls, replicate count.

**No recognition labels, no "positive/negative" calls, no immunogenic-peptide list, no post-assay quantitation
are sent in Phase 1.** That is enough for us to freeze (hash) the three picks per patient.

### Phase 2 — you run and retain until our picks lock
- The individually-tested **recognition assay** for every candidate on the list (multimer/tetramer or an
  activation/IFN-γ readout comparable to TESLA's), with **≥1 replicate** and the positivity rule stated.
- You **retain** all recognition labels and quantitation until we send you our frozen, hashed picks. Only then
  do you release them, and we score: the ≥1-hit-in-three rate, hits per patient, complete misses, abstentions,
  outcome-unknowns, and the paired per-patient gain/loss vs the binding baseline — the exact, pre-registered
  analysis in `plan.md`.

## Cohort design (what makes it adequate and independent)

- **N ≈ 300–400 patients** to resolve the +10pp MCID at ~80% power on the paired endpoint (Connor McNemar; the
  exact N scales with the discordant-pair rate — the `power` output gives the curve). A smaller N is still worth
  running as a **staged** cohort reported with its honest (wide) interval, not as a verdict.
- **Both solid and blood cancers**; patient-derived, not immortalized lines that overlap public training sets.
- **One fixed assay and positivity rule** across all patients, so recognition calls are comparable.
- **Keep whole patients together**; a patient's candidates never split across any analysis fold.
- **Overlap disclosed:** if candidates were pre-filtered by a binding predictor (e.g. NetMHCpan), name it — its
  training set (IEDB) may overlap the alleles (not your recognition labels); we keep the fitted Helios model to
  features only and report the overlap beside the result.

## What changes a partner's workflow

If, on an independent cohort of this shape, the Helios shortlist gives **≥1 additional patient with a confirmed
hit per 10** at the same three-test budget (a sustained +10pp absolute gain in the ≥1-hit rate, paired), it is
worth adopting over ranking by predicted binding alone. Below that, the extra complexity is not justified, and
the honest recommendation stays: **use the binding baseline, and report the per-patient picture.** No method here
is promoted on the six development patients.
