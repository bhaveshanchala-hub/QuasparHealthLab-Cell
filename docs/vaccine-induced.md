# vaccine-induced-1: predicting a newly detected or increased T-cell response after vaccination

Helios's first benchmark for the **vaccine-induced** response endpoint — a per-candidate T-cell
response that is **newly detected OR increased after vaccination** vs a pre-vaccination baseline.
This is deliberately distinct from the other Helios studies:

| Study | Endpoint | Module |
|---|---|---|
| `vaccine-feasibility-1` (TESLA) | **pre-existing** recognition of a candidate | `src/vaccine_feasibility.py` |
| `helios-response-1` (GSE243545) | post-treatment tumor **gene-expression** change | `src/helios_study.py` |
| **`vaccine-induced-1`** (this) | **newly detected / increased** response after vaccination | `src/vaccine_induced.py` |

## The question
Given a vaccinated patient's individually tested candidate neoantigens and a budget of **3 tests**,
does a ranker using the patient's **pretreatment evidence** (B), or that plus **published evidence**
(C), put ≥1 vaccine-induced responder among its 3 picks for more patients than the standard
**MHC-binding** ranking (A) — at the same budget?

## Status (research use only; not a treatment recommendation)
A source-linked feasibility audit + a pre-registered design + a CPU harness + a clearly-synthetic
demonstration + the exact partner-lab fields. **On the public record the comparison cannot run**
(no cohort offers an off-the-shelf machine-readable per-candidate table of pretreatment inputs paired
with the vaccine-induced outcome; cohorts are small and heterogeneous; the CD4 arm is saturated at a
3-pick budget). No real result is fabricated; no licensed data or prompt is committed; paid compute
is on hold.

## Anchor and cohorts
Anchor: **Ott et al. 2017, Nature (NeoVax)**, DOI 10.1038/nature22991 — 6 vaccinated melanoma
patients; 97 CD4 IMP / 91 CD8 IMP; 58 (60%) / 15 (16%) responders; paired pre/post. Independent-cohort
audit, counts, source links, and the overlap map are in `experiments/vaccine-induced-1/cohorts.json`
and `feasibility.md`. Key overlap: Ott 2017's six patients are a subset of Hu 2021 (same trial
NCT01970358, a follow-up) — excluded from training/retrieval when NeoVax patients are held out.

## Commands
```bash
python src/vaccine_induced.py table           # source-linked feasibility table
python src/vaccine_induced.py demo --arm cd8    # labelled-synthetic harness demo (lock -> reveal)
python src/vaccine_induced.py missing-fields    # exact partner-lab fields
python src/vaccine_induced.py score PATH        # run A/B/C on a local .data-cache table (not committed)
```
`score` refuses any path outside `.data-cache/`. Picks are locked (hashed) before outcomes are
revealed; scoring is coverage@3 with a patient-clustered paired bootstrap, an abstention option,
gained/lost patients, and a changed-pick (helped/hurt/no-effect) classifier.

## Files
- `experiments/vaccine-induced-1/plan.json` — pre-registration (committed before fitting), with the feasibility gate and held-out/retrieval exclusions.
- `experiments/vaccine-induced-1/ott2017-audit.json` — the anchor audit (source-quoted).
- `experiments/vaccine-induced-1/cohorts.json` — source-linked cohort audit + overlap map.
- `experiments/vaccine-induced-1/feasibility.md` — the source-linked table and the verdict.
- `experiments/vaccine-induced-1/report.md` — the lab-director answer.
- `experiments/vaccine-induced-1/partner-request.md` — exact missing fields.
- `experiments/vaccine-induced-1/demo-synthetic-{cd8,cd4}.json` — harness demo output (not evidence).
- `tests/test_vaccine_induced.py` — 15 regression tests (marginals, lock-verify, abstention, changed-pick helped/hurt, bootstrap, `.data-cache` gate).

Bibliographic facts retrieved via PubMed; confirm any per-candidate numeric value against the primary publication's supplements.
