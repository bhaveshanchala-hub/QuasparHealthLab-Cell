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

## Files

| File | What it is |
|---|---|
| `experiments/vaccine-case-1/plan.json` | Pre-registration (four questions, evidence states, shortlist-comparison design, weight discipline + invariants, coverage@3, demonstration-model policy, guards), committed before the demo weights were fit. |
| `experiments/vaccine-case-1/decision-metric.md` | The decision metric, the measured TESLA result, the synthetic demonstration, and the vaccine-induced gap. |
| `experiments/vaccine-case-1/demo-model.json` | The frozen synthetic demonstration ranker (`qhl-vaccine-case-demo-model/1`, synthetic). |
| `experiments/vaccine-case-1/evidence-index.json` | The synthetic retrieval index for the demonstration. |
| `experiments/vaccine-case-1/examples/*.json` | Coded SYNTHETIC example import files (rna, display, tcell, prepost, candidates). |
| `src/vaccine_case.py` | The case engine (store, matrix, shortlist, lock, export) and its CLI. |
| `src/vaccine_cases.html` | The `/vaccine-cases` page. |
| `tests/test_vaccine_case.py` | 19 regression tests (matrix, guards, invariants, decision metric, export). |
| `tests/browser_vaccine_case.cjs` | Optional Playwright walkthrough (clean install → published → demo → lock → export → guard → restart). |
