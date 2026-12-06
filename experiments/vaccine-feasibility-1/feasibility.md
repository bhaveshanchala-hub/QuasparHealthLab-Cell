# Vaccine benchmark feasibility: can TESLA retrospectively rank neoantigen candidates?
_Research use only. Nothing here is a treatment recommendation. Status: feasibility audit + planner + a clearly-synthetic demonstration. No TESLA data is committed._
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
## Bottom line
TESLA is worth wiring in as a **retrospective case series** for the recognition endpoint, reported one patient at a time with the recognized-candidate ceiling beside each method and an explicit 'no confident pick' option. It is **not** a dataset that can certify one ranker over a strong baseline: six patients cannot carry that weight. The honest deliverable is the per-patient picture plus a clearly labelled wide interval, not a single headline win.
