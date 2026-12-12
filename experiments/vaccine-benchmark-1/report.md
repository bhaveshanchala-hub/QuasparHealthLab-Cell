# Helios recognition benchmark (vaccine-benchmark-1) — result report

**Research use only. Not a treatment recommendation.** All patient-level
numbers below are development evidence on a cohort Helios had already opened
(TESLA), kept on coded IDs, reported only in aggregate.

## The product question

A researcher hands Helios an existing list of neoantigen candidates for one
coded patient and can afford **three** individual T-cell tests. The question
is not "which single candidate wins" — several candidates can be useful and
there is no unique winner to recover. It is:

> At a fixed budget of three tests per patient, does Helios find **at least one
> candidate that this patient's own T cells already recognize** more often than
> the strongest established method does at the same budget?

"Already recognize" is deliberate. This benchmark scores **existing T-cell
recognition** (pMHC multimer / tetramer), never **vaccine-induced** responses.
The audit (`evidence-audit.md`) keeps those two apart cohort by cohort, because
conflating them would let a vaccine trial's post-vaccination responses stand in
for pre-existing recognition, which they are not.

## Data and its audit (Part 1)

`evidence-audit.md` / `.json` is the accession-linked table; `evidence-audit-
reproduction.md` is an independent second pass that re-derived the load-bearing
counts from primary-source abstracts with no discrepancy.

The only cohort with per-candidate, individually-tested recognition labels that
is **openly accessible and purpose-built as a benchmark** is **TESLA** (Wells
et al., Cell 2020; 608 peptides individually assayed in 6 patients; Synapse
syn21048999 open). IMPROVE and its three sub-cohorts (Kristensen 26, Holm 24,
Moss 20 = 70) also measure existing recognition but ship processed data/code,
not an open per-candidate label table. Ott, Rojas, Sahin, Keskin and Hu measure
**vaccine-induced** responses and are therefore ineligible as a recognition
benchmark — they appear in the audit only to mark that boundary.

So TESLA is the development cohort. **It is development evidence, not an
independent confirmation: Helios opened TESLA in the earlier feasibility work.**
That is why Part 4 ends in a registered blinded-cohort request, not a victory.

### What is and isn't committed
TESLA Table S4 is licensed and is **not** redistributed. Committed here are
only: aggregate rates, coded per-patient rows (P1…P6), the fitted LOPO weights,
the frozen pick-hash, and the pre-registration. The raw label table stays local.

## Methods compared (Parts 2–3)

Four genuinely different approaches, all given the **same** candidate pool per
patient and the **same** budget of three picks:

| Method | What it is | Information it uses |
|---|---|---|
| `binding_baseline` | **The established comparator.** Rank by predicted MHC binding affinity (NetMHCpan), pick the top 3 binders. | Binding prediction only. |
| `evidence_model` | A **transparent** sign-constrained logistic on documented patient/tumor features, fit leave-one-patient-out. | Binding + measured affinity + tumor abundance + stability (see weights). |
| `shortlist_selection` | **The pre-registered challenger.** Shrinks each candidate's score toward the mean by its uncertainty, then greedily fills 3 picks while penalizing redundancy (same HLA or overlapping peptide). | Same features as evidence_model, plus a diversity/uncertainty layer. |
| `wrong_patient_control` | Control: run the evidence model but with tumor abundances **swapped to a different patient**. | Deliberately mismatched — tests whether matching the right patient matters. |

Plus two reference lines: `random_pick` (pick 3 at random, averaged) and
`ceiling` (did the pool contain *any* recognized candidate at all).

Discipline: patients are kept whole; the two fitted models are trained
**leave-one-patient-out** so no patient scores on its own data; binding
prediction (NetMHCpan) may overlap TESLA HLA alleles but not the recognition
labels; the drug-response workflow is a **separate** tool and is not reused here.

## Pre-registration and freeze (Part 4)

`plan.md` registered — before any label was read — the endpoint, the pool
definition, the missing-label rule, the four methods, the confirmed challenger
(`shortlist_selection`) vs comparator (`binding_baseline`), the exclusions, the
minimum worthwhile improvement (**+10 percentage points**, i.e. +1 patient per
10), and the freeze procedure. The picks were then frozen by content hash
(`picks-lock.json`, sha256 `45471345…`) **before** any label was revealed, and
the reveal re-computes that hash and checks it matches
(`picks_hash_matches_committed_lock: true`).

**Missing-label rule, enforced in code and tested:** a candidate that was never
individually assayed is **UNKNOWN** — never counted as a negative, never as a
hit. A pooled/aggregate response is **never** attributed to an individual
candidate. (`tests/test_vaccine_benchmark.py::MissingLabelRule`.)

## Development result

Six eligible patients, budget three, fraction with ≥1 confirmed hit:

| Method | ≥1-hit rate | Patients |
|---|---|---|
| `ceiling` (any recognized candidate in pool) | 1.00 | 6/6 |
| **`binding_baseline`** (established) | **0.667** | **4/6** |
| `evidence_model` (transparent) | 0.667 | 4/6 |
| **`shortlist_selection`** (pre-registered challenger) | **0.500** | **3/6** |
| `wrong_patient_control` | 0.533 | — |
| `random_pick` | 0.175 | — |

Per patient (coded IDs; `hit` = ≥1 of the 3 picks was individually confirmed
recognized; pool = candidates supplied for that patient):

| Patient | Pool | Binding baseline | Evidence model | Shortlist (challenger) | Challenger vs baseline |
|---|---|---|---|---|---|
| P4 | 97 | hit | hit | hit (2 hits) | both hit |
| P6 | 73 | hit | hit | hit | both hit |
| P2 | 108 | **miss** | hit | **hit** | **gained** |
| P5 | 89 | miss | hit | miss | neither |
| P3 | 97 | **hit** | miss | **miss** | **lost** |
| P1 | 144 | **hit** | miss | **miss** | **lost** |

### Paired contrast — the registered challenger vs the established comparator
`shortlist_selection` vs `binding_baseline`, paired by patient (n = 6):

- Challenger 3/6 (0.500) vs comparator 4/6 (0.667); **rate difference −0.167**.
- Discordant pairs: challenger-only **1** (P2 gained), comparator-only **2**
  (P1, P3 lost). **Net −1 patient.**
- 95% CI on the rate difference: **[−0.667, +0.333]** — spans zero (and spans
  both the +10pp MCID and its negative).
- **MCID (+10pp) not met.** The point estimate is in the wrong direction.

So the pre-registered challenger did **not** beat the established baseline on
development data. It helped one patient the baseline missed and cost two the
baseline would have caught.

### The transparent model is the more interesting finding
`evidence_model` **ties** the baseline count (4/6) but on a **different** set of
patients: it gains P2 and P5 (binding misses, tumor evidence catches), and loses
P1 and P3 (strong binders the tumor-evidence down-ranked). Knowing the tumor
changed *which* patients were helped, not *how many*. That is a real,
reportable, null-on-count result — not a win dressed up.

### What the fit itself revealed (transparency)
The LOPO weights (`evidence-weights.json`, echoed in the reveal) put all mass on
binding, measured affinity, tumor abundance and stability. **Hydrophobicity,
agretopicity and foreignness fit to exactly zero** — on TESLA, those published
"rules" added nothing beyond binding + abundance + stability. A zero weight is
the model saying the data did not support that direction, and we report it.

### The control worked
`wrong_patient_control` (0.533) sits far below the real methods and barely above
some patients' pool density — matching the *right* patient's tumor to the
candidates does carry signal; the methods are not just exploiting pool structure.

## Worked case where the methods disagree

- **P2 (favorable to Helios).** Pool of 108. The established binding ranking's
  top-3 were all unrecognized (`miss`). Both tumor-aware methods re-ranked a
  candidate with high tumor abundance into the top 3 and **caught a confirmed
  hit the baseline missed.** This is the case the product is built for.
- **P1 (unfavorable to Helios).** Pool of 144 — the largest. Here the baseline's
  top binder **was** recognized (`hit`), but both tumor-aware methods demoted it
  for lower-abundance alternatives and **lost the hit.** This is the cost: on a
  big pool, down-weighting a strong binder for tumor evidence can trade a sure
  thing for a miss.

P1 vs P2 is the whole story in two patients: the tumor-evidence re-ranking is a
genuine lever that moves hits **both ways**, and on six patients the moves do
not net out in Helios's favor.

## Independent validation (Part 4, continued)

There is **no independent, adequately-labeled, existing-recognition cohort**
open to us beyond TESLA (which is already spent as development). Therefore, per
the plan, we do **not** claim confirmation and we do **not** relabel any reused
patient as independent. Instead `blinded-request.md` registers a two-phase
blinded-data request for ~300–400 individually-tested patients, keeping existing
recognition strictly separate from vaccine-induced responses.

**Power:** to resolve the registered +10pp MCID at the observed discordant-pair
rate, with α 0.05 and power 0.80, needs ≈ **196 discordant pairs ≈ 391 patients**
(Connor 1987 McNemar normal approximation). TESLA has 6. The benchmark is
therefore **descriptive only**; it cannot certify or refute a 10-point effect.

## IMPROVE audit — the nearest independent cohort (Part B)

`improve-audit.md` audits the IMPROVE dataset (Borch/Hadrup, *Front Immunol*
2024, PMID 38633261) as a candidate independent existing-recognition cohort,
with the per-candidate recognition labels kept **unread** so the cohort stays
usable as a blind test. IMPROVE is the right *kind* of data — 70 patients,
DNA-barcoded pMHC multimers, pre-existing recognition resolved **per individual
candidate** — across three sub-cohorts (Kristensen melanoma 26, Holm urothelial
24, Moss basket 20).

**It does not qualify on the openly released data: 0 of 70 patients usable
today.** Two gates fail. (1) The only openly committed per-candidate table,
`In_house_neoepitope_for_CV.tsv`, carries just `Mut_peptide / HLA_allele /
response` — **no patient identifier**, so per-patient pools and a three-test
budget cannot be formed. (2) **None of the 27 selection-time features** are in
the repository, and the raw per-patient sequencing to regenerate them is not
deposited — so neither the binding baseline nor the evidence model can even
produce picks. Two Helios inputs (`measured_affinity`, a methods-agreement
count) do not exist in IMPROVE at all, and IMPROVE is in any case its own
random forest's cross-validation training data. Measured binding, stability and
prior-teams predictions were each checked explicitly (audit §"Which Helios
inputs were genuinely available").

Because no cohort qualifies, **Part C's frozen challenger-vs-comparator run was
not executed on IMPROVE** — it cannot be, without patient IDs and features.
Instead `dr-qiang-request.md` states the exact missing fields and the smallest
non-identifying request: for the **melanoma TIL-ACT cohort (Kristensen, 26
patients)** — the closest match to TESLA's cancer type — the per-candidate
feature table IMPROVE already computed, with a **coded** patient-ID column
added and the `response` outcomes **withheld by a separate evaluator**. That one
addition would let the already-registered lock→verify→reveal flow run once,
blind, on an independent cohort.

## Reproducible commands

```bash
# 1. (local, licensed) place TESLA Table S4 at the cached path the plan names
#    .data-cache/vaccine-feasibility-1/tesla-s4.xlsx   -- never committed

# 2. re-freeze the picks and the LOPO weights (writes picks-lock.json, evidence-weights.json)
python src/vaccine_benchmark.py lock

# 3. reveal: score the frozen picks against the held labels (writes reveal.json)
python src/vaccine_benchmark.py reveal

# 4. power for the registered contrast
python src/vaccine_benchmark.py power

# 5. the dependency-free tests (no licensed data needed)
python -m unittest tests.test_vaccine_benchmark tests.test_helios_neo
```

The in-app view (Part 5) runs with no licensed data — it ships a synthetic
coded case and accepts a pasted one:

```bash
python src/workspace.py --work-dir /tmp/ws serve --port 8765   # open the "Neoantigens" tab
```

## The answer a lab director would ask for

> **At the same testing budget, how many additional patients got at least one
> confirmed hit with Helios, how many lost one, and how sure are we?**

On the six TESLA development patients, at three tests each, the pre-registered
Helios challenger gave **+1 patient** a confirmed hit the established binding
method missed (P2) and **−2 patients** that the binding method would have caught
(P1, P3) — a **net of −1 patient (3/6 vs 4/6)**. The transparent evidence model
broke even on count (4/6) while helping a different two patients.

**How sure are we: not at all.** The 95% interval runs from about −4 to +2
patients in six and includes both no difference and the +10-point bar we set in
advance. At this effect size it would take on the order of **391 patients** to
settle a 10-point difference, and we have six — all from a cohort already used
in development. The honest reading on today's evidence is **no demonstrated
advantage** for the challenger, an even trade on count for the transparent
model, and **no claim possible** until the blinded cohort in `blinded-request.md`
is run.
