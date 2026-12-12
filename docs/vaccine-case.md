# Tumour-vaccine cases (vaccine-case-1)

**Research use only. Not a treatment recommendation.** QHL does not design a vaccine, choose a therapy, or
estimate patient benefit. It lays out the evidence for a candidate list and ranks *existing recognition*.

For one patient's tumour, QHL answers: **which of the candidates are best supported, why did they rise to the
top, what is still unknown, and how often did this approach help on other patients?** It shows each candidate
against four immune questions with the patient, specimen, time point, assay and source behind every answer,
and — where per-candidate pretreatment inputs exist — compares a QHL recognition shortlist with the standard
binding-only shortlist at a budget of three.

## Launch

From a clean checkout, with the project's Python environment:

```bash
python src/workspace.py --work-dir ~/qhl-work serve
```

Then open **http://127.0.0.1:8765/vaccine-cases** (the page runs on this machine only; private case files
stay under `--work-dir`, outside Git). The CLI mirror of the same engine:

```bash
python src/vaccine_case.py benchmark          # the synthetic coverage@3 comparison (A / B / C)
python src/vaccine_case.py write-examples     # (re)write the coded SYNTHETIC example import files
```

## Shortest click path through a real case

1. Open **/vaccine-cases**. Under **Published examples (real)**, click **12T** (Kalaora et al. melanoma).
2. Read the four-question matrix. Each candidate row shows **Expressed? · Displayed? · Recognized before? ·
   Induced after?** For these published cases the **Induced after** column is *unknown* ("Not individually
   assayed after vaccination") because they carry no paired pre/post assay — the honest answer, not a blank.
   Hover/read a cell to see the assay, specimen, time point and the citation behind it.
3. The numerical shortlist is **withheld** here ("not shown") because a published case carries no per-candidate
   pretreatment-input table — the evidence is still fully shown, only the ranking is withheld.
4. Click **Synthetic demo** in the sidebar. This clearly-synthetic case has pretreatment inputs, so the
   **shortlist comparison** renders: the binding-only top 3, the QHL recognition top 3, and which candidate
   **moved into / out of** the top three, with the factors behind the order and a calibration note (it is a
   ranking, not a probability of benefit).
5. Click **Freeze the shortlist picks** to lock the picks by content hash (write-once).
6. Click **Download the case record** to export the matrix, shortlist and lock as JSON.
7. Restart the server with the same `--work-dir` and reopen the case — the lock and matrix persist.

## What cannot silently create a conclusion

- A post-vaccination record for **another patient** is refused (`patient_mismatch`) and shown under *Refused
  records*; it is used nowhere.
- A record on a **specimen not declared** for the case is refused (`specimen_not_in_case`).
- A candidate **never individually assayed** stays *unknown* — never a negative and never a hit.
- A post-vaccination number with **no paired pre-vaccination baseline** cannot become an induction claim.
- A **pooled** positive stays pool-level until the individual candidate is resolved.
- A successful **upload does not mean analysis succeeded**: each cell shows what was actually interpretable.

## The two immune endpoints are kept apart

- **Existing recognition** (questions 1–3) — what the fitted ranker predicts.
- **Vaccine-induced response** (question 4) — newly detected or increased *after* vaccination vs a paired
  baseline. QHL does **not** predict this endpoint; see the gap below.

## Measured result and reproducibility

See `experiments/vaccine-case-1/decision-metric.md` for the full numbers.

- **Measured (real, TESLA development cohort, 6 patients, budget 3):** the recognition-aware model found a
  recognized candidate for **5 of 6** patients vs **4 of 6** for binding alone; adding retrieved evidence
  changed **none** of the shortlists. A development result on 6 patients — it establishes neither
  vaccine-induced response nor patient benefit.
- **Software demonstration (synthetic, clean-install reproducible):** coverage@3 — binding 11/16, QHL 13/16,
  QHL+retrieval 13/16 (retrieval changed no shortlist). Every value is invented.

## Weights earn their place (invariants, tested)

- Changing the **training** labels can change a fitted weight (`test_invariant_training_changes_weight`).
- Changing **evaluation** outcomes cannot change a **frozen** prediction — picks are locked by hash before any
  outcome is read (`test_invariant_eval_cannot_change_locked_prediction`).
- A learned weight of **zero** is acceptable (the demo model has one).

## The vaccine-induced gap — what a partner lab must provide

QHL cannot answer the vaccine-induced question from the public record: the pre-registered feasibility gate
**fails** (`experiments/vaccine-induced-1/feasibility.md`). The exact, minimal missing-data request — one row
per individually tested candidate per patient, including tested-negative candidates, with pretreatment inputs
and the paired pre/post outcome — is in **`experiments/vaccine-induced-1/partner-request.md`**.

## One page: what a lab needs to try QHL

- **Data it can use today (coded, local):** per patient — tumour RNA (expression per candidate transcript),
  immunopeptidomics (surface display), a pre-vaccination T-cell assay, and, for the numerical shortlist, a
  per-candidate pretreatment table (predicted MHC binding at least, plus tumour expression / mutation class /
  stability / hydrophobicity / agretopicity / foreignness where available). Formats: coded JSON as in
  `experiments/vaccine-case-1/examples/`. No names, no outcomes needed for the ranking.
- **What QHL returns:** the four-question evidence matrix with provenance, and a frozen three-candidate
  shortlist (QHL recognition ranking vs binding-only) where pretreatment inputs exist — a ranking of *existing
  recognition*, not a calibrated probability.
- **Collaborators needed:** an immunology/immunopeptidomics lab to supply the assays; a data steward to keep
  private files local (they never enter Git).
- **Independent validation still needed:** a prospective, paired pre/post vaccine-induced cohort on the order
  of 80–120 patients (see the partner request) to test whether QHL improves candidate selection for the
  endpoint a vaccine lab ultimately cares about. The measured recognition result (5/6 vs 4/6, n=6) is a
  development signal, not validation.

## A real post-vaccination case (Sahin et al., Nature 2026)

`src/sahin2026.py` turns the published post-vaccination T-cell table into an openable case, reproducibly and
without inventing data.

- **Source.** Sahin et al., Nature 2026, DOI `10.1038/s41586-025-10004-2`, Supplementary Data 1, sheet
  `n=251 targets`. That workbook is licensed/publisher-hosted and is **not** bundled here, nor reachable from
  the CI network — a fresh clone has no Sahin data.
- **Reproducible import.** The import records the workbook SHA-256, reads the named sheet (`xlsx` or a `TSV`
  export) with no third-party dependency, and tags every row with its exact 1-based source row. It **refuses**
  to emit a case unless the *ex vivo* totals reconcile to the published figures: **14 patients, 251 targets,
  41 newly detected, 2 amplified, 208 no response**. The **post-IVS** assay is counted and kept separate,
  never folded into the ex-vivo induced call.
- **What a researcher sees.** Open one published patient and each vaccinated target is a row whose
  *induced-after* cell carries the authors' category (newly detected / amplified / no response) with the
  citation, sheet location, and the exact source row — so every result traces back to the publication. The
  three display/recognition questions stay **unknown** (there is no tumour-RNA, immunopeptidomics or
  pre-vaccination assay in this table), never silently filled.
- **No licensed data? The pipeline still runs.** `python src/sahin2026.py fixture --work-dir <wd>` builds a
  clearly-SYNTHETIC case with the exact published totals so CI exercises import + reconciliation + case-open
  with no licensed data, and `reconcile --fixture` is run in CI.

**If the real workbook is unavailable, this is the smallest data request** (`python src/sahin2026.py
data-request`): Supplementary Data 1, sheet `n=251 targets` (xlsx or TSV), placed at
`.data-cache/vaccine-induced-1/sahin2026-suppl-data-1.xlsx`, with columns — **patient id; vaccinated target
id; assay (ex vivo vs post-IVS); response category (newly detected / amplified / no response)**; optional for
display: gene, HLA allele, peptide. Header names can be overridden with a `--colmap` JSON file. Then:
`python src/sahin2026.py import --xlsx <that file> --work-dir <wd>`. Until then the screen reads
**"ranking comparison unavailable / published case pending"** and names exactly these missing columns.

## One honest retrospective test of the vaccine question

`src/sahin2026_retro.py` asks: using only **pretreatment** inputs (what a lab could know before
vaccination), would QHL's recognition ranker put a responding target in a patient's top three more often than
the standard binding-only ranker, scored against the study's **held** post-vaccination outcomes?

It is pre-registered **before any outcome is joined** (`experiments/vaccine-case-1/sahin2026-retro-plan.json`):
eligible pool (ex vivo vaccinated targets, grouped by patient; post-IVS excluded; no imputation), endpoint (a
responding target = newly detected **or** amplified — the vaccine-induced endpoint, **not** clinical
benefit), mapping rule (candidate id == target id within the same patient/specimen), budget **3**, baseline
(binding-only), missing-data policy (withhold, never impute), a single locked scoring pass, and the
**retrieval exclusion** — the Sahin study and its follow-ups are kept out of any evidence index used to score
it (a coded case loads no index; retrieval carries zero ranking weight).

**Verdict on the data reachable here: ranking comparison unavailable (infeasible).** The audit
(`python src/sahin2026_retro.py audit …`, which runs the real `candidate_feature_rows` product path) finds
the published table has the **outcome** side (per-target response category) but **none** of the per-target
**prediction** inputs both rankers need — predicted MHC binding to the patient's HLA, tumour RNA abundance,
binding stability, agretopicity, foreignness — and those cannot be reconstructed without per-patient
peptide/HLA/RNA that are not in the sheet and must not be fabricated. So no outcome is ever joined to a
prediction, nothing is scored, and the app reports **"ranking comparison unavailable"** while still showing
the verified four-question evidence. A *positive-control* case (candidates that do carry the pretreatment
inputs) flips the same audit to feasible, so the verdict is data-driven, not hard-wired.
`python src/sahin2026_retro.py data-request` prints the smallest request for the missing prediction inputs;
the response category stays outcome-side.

## Files

| File | What it is |
|---|---|
| `experiments/vaccine-case-1/plan.json` | Pre-registration (four questions, evidence states, shortlist-comparison design, weight discipline + invariants, coverage@3, demonstration-model policy, guards), committed before the demo weights were fit. |
| `experiments/vaccine-case-1/decision-metric.md` | The decision metric, the measured TESLA result, the synthetic demonstration, and the vaccine-induced gap. |
| `experiments/vaccine-case-1/demo-model.json` | The frozen synthetic demonstration ranker (`qhl-vaccine-case-demo-model/1`, synthetic). |
| `experiments/vaccine-case-1/evidence-index.json` | The synthetic retrieval index for the demonstration. |
| `experiments/vaccine-case-1/examples/*.json` | Coded SYNTHETIC example import files (rna, display, tcell, prepost, candidates). |
| `src/vaccine_case.py` | The case engine (store, matrix, shortlist, lock, export) and its CLI. |
| `src/sahin2026.py` | Reproducible importer for the Sahin et al., Nature 2026 post-vaccination table (workbook hash, named-sheet read, ex-vivo reconciliation, per-row provenance, post-IVS kept separate; `reconcile`/`import`/`fixture`/`data-request`). |
| `tests/test_sahin2026.py` | 9 regression tests (named-sheet reader, reconciliation, provenance, ex-vivo/post-IVS split, open-patient trace-to-source-row, refusal + data request). |
| `src/sahin2026_retro.py` | The honest retrospective-test module: pre-registration, join-feasibility audit (real product path), retrieval exclusion, smallest data request. |
| `experiments/vaccine-case-1/sahin2026-retro-plan.json` | The retrospective pre-registration (eligible pool, endpoint, mapping, budget 3, baseline, missing-data policy, retrieval exclusion, single locked scoring pass), committed before any outcome join. |
| `tests/test_sahin2026_retro.py` | 6 regression tests (pre-registration complete, retrieval exclusion, Sahin fixture infeasible + exact missing columns, positive control feasible, data request). |
| `src/vaccine_cases.html` | The `/vaccine-cases` page. |
| `tests/test_vaccine_case.py` | 27 regression tests (matrix, guards, invariants, decision metric, export, defensible response labels, real-vs-synthetic model selection, provenance-before-join, case↔CLI parity). |
| `tests/browser_vaccine_case.cjs` | Optional Playwright walkthrough (clean install → published → demo → lock → export → guard → restart). |
