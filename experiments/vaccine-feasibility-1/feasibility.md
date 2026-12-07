# Vaccine benchmark feasibility: can TESLA retrospectively rank neoantigen candidates?
_Research use only. Nothing here is a treatment recommendation. Status: feasibility audit + planner + a clearly-synthetic demonstration, now with a ten-to-three panel view scored against the locked MHC-I-binding comparator on a local copy of TESLA Table S4. No TESLA data is committed — only cohort-level aggregates, the registered rule, and this write-up._
## The question, kept distinct from the gene-expression study
Helios Lab already contains a vaccine study — `helios-response-1` (`src/helios_study.py`) — that asks **which genes changed** in a patient's tumor cells after an idiotype DNA vaccine (public study GSE243545). That is a *response* question answered after treatment.
This audit is a different, earlier question: **Given a patient's candidate neoantigens, can a method rank the ones recognized by the patient's own T cells into a small test budget?** The endpoint here is recognition of a candidate by the patient's own T cells — the first thing a personalized vaccine has to get right — not a downstream expression change. The two are deliberately not mixed.
## The benchmark and its public shape
- **Source:** TESLA (Tumor neoantigen SELection Alliance), Wells et al., Cell 2020.
- **Public marginals used here:** 6 patients, 608 synthesized candidate peptides, 37 validated immunogenic (recognized by autologous T cells).
- **Truth label:** candidate recognized by autologous T cells in the consortium's assay (binary).
## What is and is not committed (license and access)
- **Table S4:** Elsevier / NIH-PMC supplementary; not redistributed.
- **Synapse:** syn21048999, controlled access under a data-use agreement; not downloaded here.
- **Local only:** any obtained data lives under .data-cache/ (git-ignored); never committed.
The planner (`src/vaccine_feasibility.py`) runs on a per-patient table the user places under `.data-cache/vaccine-feasibility-1/` themselves; `score` refuses a path outside `.data-cache/`. Expected per-candidate fields: patient, candidate, recognized, scores.<method> per candidate.
## Design (registered before any ranking is scored)
- **Split discipline:** Keep each patient whole. A patient's candidates never straddle a train/test split, because HLA genotype and TCR repertoire are patient-level confounders. Evaluation is per patient (and leave-one-patient-out for any fitted ranker).
- **Budget:** 3 tests per patient. **Metric:** recognized candidates recovered within the top-BUDGET by score. **Ties:** resolved by expectation at the budget boundary, so no method is flattered by an arbitrary tie-break. **Reference:** closed-form random-pick expectation and the per-patient recognized-candidate ceiling.
- **Comparison:** paired, patient-clustered bootstrap of method-minus-baseline recovery; report every one of the 6 patients, not only the aggregate.
## Feasibility verdict
> Retrospectively illustrative, not powered to certify a ranker. TESLA can show, per patient, whether a method's top-3 would have recovered the recognized candidates, and that picture is worth showing. But with 6 patients the paired comparison cannot establish that one method beats a strong baseline with any useful confidence. Treat it as a case series, report every patient, and do not collapse it to a single win/lose number.
**Why (power):**
- The resampling unit is the patient, so the paired method-minus-baseline comparison has 6 units. A 95% interval from 6 clustered values is wide; a one- or two-patient swing moves it substantially.
- The base recognition rate is 37/608 = 0.061. At a budget of 3 per patient, blind random picking is expected to recover about 1.1 recognized candidates across the whole cohort if positives were spread evenly; they are not spread evenly, so per-patient ceilings differ and some patients cap the budget.
- Positives are concentrated in a subset of patients (public reporting), so cohort-level means are driven by those patients and a leave-one-patient-out view can swing hard.
**What would strengthen it:**
- More patients (the limiting axis), not more candidates per patient.
- A pre-registered single baseline (e.g. best predicted MHC-I binding rank) so the comparison is one paired contrast, not a search over baselines.
- Per-patient reporting with the recognized-candidate ceiling shown next to each method.
- An explicit abstention option: a patient with no candidate above a registered score floor is reported as 'no confident pick', not forced to spend the budget.
## Worked shape on a synthetic fixture (NOT TESLA data)
The fixture reproduces only the three public marginals; every per-patient split, score and method behaviour is invented to exercise the planner. It exists to show the exact table the real run would produce, patient by patient.

| Patient | Candidates | Recognized | Ceiling@3 | Random@3 | composite | binding_baseline | shuffled |
|---|--:|--:|--:|--:|--:|--:|--:|
| SYNTH-01 | 128 | 12 | 3 | 0.28 | 3.00 | 1.00 | 0.00 |
| SYNTH-02 | 121 | 9 | 3 | 0.22 | 3.00 | 0.00 | 1.00 |
| SYNTH-03 | 110 | 7 | 3 | 0.19 | 0.00 | 0.00 | 0.00 |
| SYNTH-04 | 98 | 5 | 3 | 0.15 | 0.00 | 0.00 | 0.00 |
| SYNTH-05 | 84 | 3 | 3 | 0.11 | 2.00 | 1.00 | 1.00 |
| SYNTH-06 | 67 | 1 | 1 | 0.04 | 0.00 | 0.00 | 0.00 |

**Totals across 6 synthetic patients (budget 3):** composite 8.0, binding_baseline 2.0, shuffled 2.0, random-pick 1.0, ceiling 16.

**Paired (composite − binding_baseline), patient-clustered:** mean 1.00 per patient; per-patient diffs [2.0, 3.0, 0.0, 0.0, 1.0, 0.0]; 95% interval [0.1667, 2.0] from 6 patients. The interval is wide because the unit is the patient and there are six of them — exactly the limitation this audit is about.
## Can the obtainable table separate inputs from outcomes? Yes.
The retrospective question needs the method's **inputs** and the recognition **outcome** at candidate level, kept separate. TESLA **Table S4** (`master-bindings-selected`, used locally under `.data-cache/`, never committed) has both, keyed by `PATIENT_ID` and `PMHC`:
- **Inputs** present per candidate: `NETMHC_PAN_BINDING_AFFINITY`, `MEASURED_BINDING_AFFINITY`, `TUMOR_ABUNDANCE`, `BINDING_STABILITY`, `FRAC_HYDROPHOBIC`, `AGRETOPICITY`, `FOREIGNNESS`, `MUTATION_POSITION`, `PEP_LEN`, `NUMBER_PREDICTING`.
- **Outcome** present: `VALIDATED` (binary T-cell recognition). The local table reproduces the public marginals exactly (6 patients, 608 candidates, 37 validated).

So a **retrospective** ranking check is feasible from the public supplementary alone — no controlled Synapse join is needed, and **no partner inputs are missing** for it. Partner inputs are missing only for a **prospective** deployment: a new patient's 4-digit HLA genotype, a fresh autologous T-cell assay to generate truth for new candidates, and raw candidate enumeration from tumor/normal sequencing (controlled Synapse `syn21048999`) to rank candidates the consortium never synthesized.

## Ten-to-three on reconstructed panels (registered, then revealed)
To make the vaccine data comparable to Helios's ten-to-three gene-response benchmark, candidates are cut into **reconstructed ten-candidate panels by an outcome-blind rule** (consecutive non-overlapping panels, ordered by `PMHC` id, partial remainder dropped; the rule never reads `VALIDATED`, so it cannot stack positives). The rule and the single established comparator — **predicted MHC-I binding** (`NETMHC_PAN_BINDING_AFFINITY`, strongest binder first), **budget 3**, **500 nM binder floor** with explicit abstention — were hashed and committed **before** the reveal (`panels-lock.json`, sha `894cb124…`). Any candidate the comparator does not pick is **UNKNOWN**, never scored as a confirmed negative.

Revealed aggregate (cohort-level; per-panel detail stays local under `.data-cache/`):

| quantity | value |
|---|--:|
| reconstructed panels (full tens) | 57 |
| candidates in panels | 570 |
| panels with ≥1 recognized candidate | 23 |
| recognized candidates in panels | 34 |
| **hits in three** (recovered by the comparator) | **19** |
| known positives missed (in a scored panel, not in the top three) | 15 |
| complete misses (panel had a positive, comparator recovered none) | 9 |
| abstentions (no confident binder in the panel) | 0 |
| random-pick reference (expected hits) | 10.2 |
| ceiling (best possible at budget 3) | 32 |
| dropped into partial panels (candidates / positives) | 38 / 3 |

**Reading it.** The locked binding comparator recovers **19 of 34** in-panel recognized candidates within three of ten — clearly above the random-pick expectation (10.2) and below the ceiling (32). It **never abstains** here, because TESLA synthesized predicted binders, so every panel contains a candidate under the 500 nM floor; the abstention path matters for a prospective panel that may contain only weak binders, not for this pre-filtered cohort. Nine panels are complete misses. This is a **case series**, not a certification: with 6 patients and positives concentrated in a few of them, the cohort number cannot establish that any ranker beats this binding baseline with useful confidence — the per-patient picture (kept local) is the honest unit.

## Shadow-mode adoption
A new ranker is adopted **in shadow** before it touches a real selection: for each new patient it produces a sealed top-three but does **not** change what is synthesized or tested; once the recognition assay reads out, its sealed picks are compared to the outcome and to the locked binding comparator on the same candidates, per patient (hits-in-three, positives missed, abstentions honoured as 'no confident pick'). It **graduates** only after a pre-registered number of shadow patients and only if it is not worse than the locked comparator on recovered positives (paired, patient-clustered). A run of near-misses — where it ranked a tested positive below the budget — halts graduation. A graduated ranker still reports per patient, never a single collapsed score.

## Compute (no GPU rented)
This benchmark needs **no GPU**: the comparator is a sort of a 608-row table and the panel metrics are counts — instant on CPU. A learned sequence/structure ranker evaluated by leave-one-patient-out over more patients than TESLA provides would be the only reason to consider one, and that would be a **separate, capped proposal** (a named comparison, the CPU result to beat, and a spending cap approved first). Nothing is rented here.

## Bottom line
TESLA is worth wiring in as a **retrospective case series** for the recognition endpoint, reported one patient at a time with the recognized-candidate ceiling beside each method and an explicit 'no confident pick' option. The obtainable Table S4 already separates inputs from the outcome, so the ten-to-three panel check runs today: the locked binding comparator recovers about **half** of the in-panel positives within three of ten, above random and below ceiling. It is **not** a dataset that can certify one ranker over a strong baseline — six patients cannot carry that weight — so the honest deliverable is the per-patient picture, the wide interval, and a shadow-mode path before any ranker influences a real selection.
