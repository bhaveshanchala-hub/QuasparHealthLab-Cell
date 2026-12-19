# Tumour-vaccine cases (vaccine-case-1)

**Research use only. Not a treatment recommendation.** Helios does not design a vaccine, choose a therapy, or
estimate patient benefit. It lays out the evidence for a candidate list and ranks *existing recognition*.

For one patient's tumour, Helios answers: **which of the candidates are best supported, why did they rise to the
top, what is still unknown, and how often did this approach help on other patients?** It shows each candidate
against four immune questions with the patient, specimen, time point, assay and source behind every answer,
and — where per-candidate pretreatment inputs exist — compares a Helios recognition shortlist with the standard
binding-only shortlist at a budget of three.

## Launch

From a clean checkout, with the project's Python environment:

```bash
python src/workspace.py --work-dir ~/qhl-work serve
```

Then open **http://127.0.0.1:8765/vaccine-cases?advanced=1** (the page runs on this machine only; private case files
stay under `--work-dir`, outside Git). Without `?advanced=1` the same address shows Helios Studio, the simplified
everyday interface described in [helios-studio.md](helios-studio.md); its **Advanced tools** link opens this page. The CLI mirror of the same engine:

```bash
python src/vaccine_case.py benchmark          # the synthetic coverage@3 comparison (A / B / C)
python src/vaccine_case.py write-examples     # (re)write the coded SYNTHETIC example import files
```

## Shortest click path through a real case

1. Open **/vaccine-cases?advanced=1**. Under **Published examples (real)**, click **12T** (Kalaora et al. melanoma).
2. Read the four-question matrix. Each candidate row shows **Expressed? · Displayed? · Recognized before? ·
   Induced after?** For these published cases the **Induced after** column is *unknown* ("Not individually
   assayed after vaccination") because they carry no paired pre/post assay — the honest answer, not a blank.
   Hover/read a cell to see the assay, specimen, time point and the citation behind it.
3. The numerical shortlist is **withheld** here ("not shown") because a published case carries no per-candidate
   pretreatment-input table — the evidence is still fully shown, only the ranking is withheld.
3b. Under **Authentic post-vaccination (real)**, click **Sahin et al., Nature 2026 — patient P5** (shown with
   a *workbook verified* badge when the licensed workbook is in place). It opens **20 vaccinated targets** with
   their authentic observed outcomes (2 newly detected, 1 amplified, 17 no response); row **78** is
   `SAHIN2026-P5-SP100-H317Q` (no response). The coverage line reads **0 of 20 comparable** — the published
   table has outcomes but no per-target pretreatment inputs — so the ranking comparison stays unavailable with
   the exact missing-data request one click away. On a clean install without the workbook, the same click
   shows the documented **pending** steps instead of inventing anything.
4. Click **Synthetic demo** in the sidebar. This clearly-synthetic case has pretreatment inputs, so the
   **shortlist comparison** renders: the binding-only top 3, the Helios recognition top 3, and which candidate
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
  baseline. Helios does **not** predict this endpoint; see the gap below.

## Measured result and reproducibility

See `experiments/vaccine-case-1/decision-metric.md` for the full numbers.

- **Measured (real, TESLA development cohort, 6 patients, budget 3):** two different numbers are often
  quoted here, so both belong in one place. The **pre-registered challenger** (`shortlist_selection`)
  **lost**: it found a recognized candidate for 3 of 6 patients (0.5) against 4 of 6 (0.667) for binding
  alone, CI [−0.667, +0.333] (`experiments/vaccine-benchmark-1/reveal.json`). A later, *not*
  pre-registered variant (`shared_model`) found one for **5 of 6** against 4 of 6
  (`reveal-rag.json`); adding retrieved evidence changed **none** of the shortlists. The registered
  result is the one that counts. Either way this is a development result on 6 patients where roughly 391
  are needed for power, and it establishes neither vaccine-induced response nor patient benefit.
- **Software demonstration (synthetic, clean-install reproducible):** coverage@3 — binding 11/16, Helios 13/16,
  Helios+retrieval 13/16 (retrieval changed no shortlist). Every value is invented.

## Weights earn their place (invariants, tested)

- Changing the **training** labels can change a fitted weight (`test_invariant_training_changes_weight`).
- Changing **evaluation** outcomes cannot change a **frozen** prediction — picks are locked by hash before any
  outcome is read (`test_invariant_eval_cannot_change_locked_prediction`).
- A learned weight of **zero** is acceptable (the demo model has one).

## The vaccine-induced gap — what a partner lab must provide

Helios cannot answer the vaccine-induced question from the public record: the pre-registered feasibility gate
**fails** (`experiments/vaccine-induced-1/feasibility.md`). The exact, minimal missing-data request — one row
per individually tested candidate per patient, including tested-negative candidates, with pretreatment inputs
and the paired pre/post outcome — is in **`experiments/vaccine-induced-1/partner-request.md`**.

## One page: what a lab needs to try Helios

- **Data it can use today (coded, local):** per patient — tumour RNA (expression per candidate transcript),
  immunopeptidomics (surface display), a pre-vaccination T-cell assay, and, for the numerical shortlist, a
  per-candidate pretreatment table (predicted MHC binding at least, plus tumour expression / mutation class /
  stability / hydrophobicity / agretopicity / foreignness where available). Formats: coded JSON as in
  `experiments/vaccine-case-1/examples/`. No names, no outcomes needed for the ranking.
- **What Helios returns:** the four-question evidence matrix with provenance, and a frozen three-candidate
  shortlist (Helios recognition ranking vs binding-only) where pretreatment inputs exist — a ranking of *existing
  recognition*, not a calibrated probability.
- **Collaborators needed:** an immunology/immunopeptidomics lab to supply the assays; a data steward to keep
  private files local (they never enter Git).
- **Independent validation still needed:** a prospective, paired pre/post vaccine-induced cohort on the order
  of 80–120 patients (see the partner request) to test whether Helios improves candidate selection for the
  endpoint a vaccine lab ultimately cares about. The measured recognition result (5/6 vs 4/6, n=6) is a
  development signal, not validation.

## A real post-vaccination case (Sahin et al., Nature 2026)

`src/sahin2026.py` turns the published post-vaccination T-cell table into an openable case, reproducibly and
without inventing data.

- **Source.** Sahin et al., Nature 2026, DOI `10.1038/s41586-025-10004-2`, Supplementary Data 1, sheet
  `n=251 targets` (workbook SHA-256 `87af2b42…4eea15d2`). That workbook is licensed/publisher-hosted and is
  **not** bundled here, nor reachable from the CI network — a fresh clone has no Sahin data.
- **Real layout (confirmed against the workbook).** One row per vaccinated target (patient × gene ×
  substitution). The **ex vivo** response category is a column (`Ex-vivo response`: `de novo response` /
  `amplified response` / `no response`); the **post-IVS** readouts are *separate* columns (CD4 / CD8 / best)
  and are never folded into the ex-vivo call. Patient id is `Patient ID in paper`.
- **Reproducible import.** The import records the workbook SHA-256, reads the named sheet (`xlsx` or a `TSV`
  export) with no third-party dependency, and tags every row with its exact **physical** worksheet row. It
  **refuses** to emit a case unless the ex-vivo totals reconcile to the published figures: **14 patients,
  251 targets, 41 newly detected (de novo), 2 amplified, 208 no response**.
- **Open the authentic patient through the normal page.** On a clean install with the workbook in place, the
  `/vaccine-cases` sidebar lists **"Authentic post-vaccination (real)"** with a *workbook verified* / *workbook
  needed* badge. One click opens **patient P5** — **20 targets, 2 newly detected, 1 amplified, 17 no
  response** — with no developer-specific path. Each vaccinated target is a row whose *induced-after* cell
  carries the authors' category with the citation, sheet location and the exact source row; e.g. **physical
  worksheet row 78 → `SAHIN2026-P5-SP100-H317Q`, no response**. The three display/recognition questions stay
  **unknown** (there is no tumour-RNA, immunopeptidomics or pre-vaccination assay in this table), never
  silently filled. CLI equivalent: `python src/sahin2026.py import --authentic --work-dir <wd>`.
- **Clean install, no workbook.** The example still lists; clicking it returns the documented **pending**
  state (available:false) with the steps to supply the workbook and the smallest data request — the four
  questions are not shown because nothing was imported, and nothing is invented.
- **No licensed data? The pipeline still runs.** `python src/sahin2026.py fixture --work-dir <wd>` builds a
  clearly-SYNTHETIC case (patient ids `BC01…BC14`, never `P1…P14`) with the exact published totals so CI
  exercises import + reconciliation + case-open with no licensed data, and `reconcile --fixture` is run in CI.

**If the real workbook is unavailable, this is the smallest data request** (`python src/sahin2026.py
data-request`): Supplementary Data 1, sheet `n=251 targets` (xlsx or TSV), placed at
`.data-cache/vaccine-induced-1/sahin2026-suppl-data-1.xlsx` (SHA-256 `87af2b42…4eea15d2`), with columns —
**patient id (`Patient ID in paper`); gene; amino-acid substitution; ex vivo response category
(`de novo response` / `amplified response` / `no response`)**; optional for display: `Type of Cells`,
`Mean Spot Count`, HLA restriction, minimal epitope; the post-IVS columns are kept as a separate assay.
Header names can be overridden with a `--colmap` JSON file. Then: `python src/sahin2026.py import --authentic
--work-dir <wd>`. Until then the screen reads **"authentic published case pending"** and names exactly these
columns.

### Which weights the researcher actually gets (deliverable: prove it)

`src/vaccine_weights_proof.py` proves that the shortlist a researcher sees is produced by **one** versioned
artifact — the TESLA-trained recognition ranker (`qhl-vaccine-benchmark-model/2`) — on the page, on the CLI,
and in the exported lock, and that no held-out outcome can move it. `python src/vaccine_weights_proof.py prove
--work-dir <wd>` reports the model **provenance** (training cohort = the TESLA development cohort, Wells et
al., Cell 2020; endpoint = existing per-candidate recognition, *not* patient benefit; the feature definitions;
the learned weights; and the artifact content hash), runs **one** eligible coded case through all three
surfaces, and checks that **every candidate score and the final top three agree** across them and that
**flipping the held-out outcomes leaves the saved weights, the scores and the picks unchanged**. The learned
weights are a frozen research artifact under `.data-cache/` (git-ignored) and are reported only at runtime —
never committed. On a clean install with no licensed TESLA artifact, the proof installs **no** placeholder at the canonical
model path. It writes a deterministic placeholder to an *isolated fixture* instead and demonstrates that such
a placeholder is rejected everywhere, including when planted at the model path, so a coded case can never load
placeholder weights as real (`src/vaccine_weights_proof.py`). It then shows the ranking withheld on all three
surfaces and marks real-model verification **pending**, naming the missing dependency
(`.data-cache/vaccine-feasibility-1/tesla-s4.xlsx`, then `vaccine_benchmark.py shared-model --tesla …`).

### Can we compare this patient? (coverage / eligibility)

The case page, the coverage report and the retrospective eligibility check all use the **same**
provenance-enforced patient/specimen feature join (`candidates_with_pretreatment_checked`), so a feature
record for another patient — or on a specimen not declared for the case — is **rejected**, never borrowed on a
candidate-id match. The page's shortlist panel answers *"can we compare this patient?"*: how many targets can
be placed in the numerical ranking (they carry the required pretreatment binding input), how many have an
observed outcome, how many are both, and — for the rest — *why* (missing pretreatment input). Observed
response categories and post-vaccination readouts are read **only to score** a comparison; they are never a
prediction input, so a target with an outcome but no pretreatment input is **not comparable**. For Sahin P5
this reads **0 of 20 comparable** (the published table has outcomes but no per-target pretreatment inputs), so
the authentic observed outcomes are shown now while the ranking comparison stays unavailable, with the
smallest missing-data request (the exact join fields) one click away.

## One honest retrospective test of the vaccine question

`src/sahin2026_retro.py` asks: using only **pretreatment** inputs (what a lab could know before
vaccination), would Helios's recognition ranker put a responding target in a patient's top three more often than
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

## Held-out evaluation inside one published cohort (Zhao et al. 2026)

The Sahin retrospective test is **infeasible** because that table carries outcomes but no per-target
prediction inputs. The Zhao et al. 2026 cohort (Frontiers in Immunology, DOI
10.3389/fimmu.2026.1829509.s001, Supplementary Table 1, sheet S1) is the one published, licensed table that
carries **both**: 2,317 CD8+ neoantigen peptides across 352 patients, each with its post-vaccination ELISPOT
response (the outcome) **and** the per-peptide prediction-time predictors (MHCflurry/BigMHC/MixMHCpred
presentation, NetMHCstabpan stability, NetChop/NetCTLpan processing, TAP). It is a **separately versioned
endpoint** — `qhl-vaccine-zhao-elspot-model/1`, kept distinct from the TESLA existing-recognition model and
the Sahin paired-response case — because it predicts a *different* quantity: the authors' post-vaccination
assay response among already-selected, vaccinated targets.

**This is a held-out evaluation WITHIN one published cohort, not independent external validation and not a
claim of patient benefit.** It ranks existing recognition/response propensity among targets that were already
chosen and vaccinated; it says nothing about newly *induced* responses or clinical outcome.

The experiment is **pre-registered before any weight is fit** (`docs/zhao-eval-plan.md`, mirrored in
`src/zhao_eval.py::plan()`, committed in a prior commit): a 30% held-out split **by whole patient** (seeded,
repeat records from a patient kept together), one primary endpoint (ELISPOT response), a binding-only
comparator (MHCflurryBA affinity, lower nM = stronger), budget **3**, eligibility (a prediction-time binding
value must be present), deterministic tie handling (stronger binder, then lower source row), the retrieval
exclusion (the Zhao study and overlapping reports are kept out of prediction), and the **improvement rule
that would justify showing the learned ranking by default**: at least **+5 coverage points** *and* a paired
95% bootstrap interval that excludes 0. Eight orphan worksheet rows (1614–1621) with no patient ID and no
ID-cell merge are attributed to the preceding patient, and that one patient (**219**) is **excluded from the
primary analysis and disclosed**. The response ratio is used **only** on the outcome side; every predictor's
unit and direction is documented in `src/zhao2026.py::PREDICTORS`. Tumour RNA abundance is **unavailable** in
this cohort, so that predictor is absent by construction.

A simple non-negative ridge-logistic model is fit on the **development** patients using only prediction-time
variables (preprocessing fit and the single L2 chosen by 5-fold patient-grouped CV **within** development);
the learned coefficients, training patients, feature definitions and model hash are recorded at runtime only
(weights are never committed). Both methods' picks are **frozen before** the held-out outcomes are revealed,
then scored **once**.

**Result (held-out, scored once): a negative result.** Among the **80** held-out patients with more than
three eligible targets, binding-only put a responsive target in the top three for **0.250** of patients and
the learned ranking for **0.275** — a difference of **+2.5 points** (3 gained, 1 lost, 76 ties), paired 95%
interval **[−2.5, +7.5]**, which includes 0 and is below the pre-registered +5-point bar. **So binding-only
stays the default method and the negative result is published, not hidden.** The 11 held-out patients with
≤3 eligible targets are reported separately (both methods pick every eligible target there, so the top-three
comparison does not apply). The real run reproduces exactly (same split, frozen picks, coefficients and model
hash on a second run).

**In the app** (`/vaccine-cases` → **Learned vs binding (Zhao 2026)**), a researcher opens **one held-out
example** and sees both frozen top-three shortlists side by side, which measured ELISPOT outcomes each
recovered, and a trace from every result to its Zhao S1 **source worksheet row and peptide id**. The score is
labelled an **ordinal RANK**, not a probability, because calibration has not been evaluated. The default
example is a *gained* patient (soft-tissue sarcoma, patient 3): the learned ranking's third pick is a weak
binder (222.66 nM) that **is** a measured responder (ELISPOT ratio 2.55), which the binding-only top three —
the three strongest binders — misses. The headline tiles and the decision line make the negative verdict and
the binding default explicit. When the licensed workbook is absent, the section shows the pre-registered plan
and states the data are not present on this machine.

```bash
python src/zhao_eval.py plan                     # the frozen pre-registration (no workbook needed)
python src/zhao2026.py reconcile                 # 2,317 targets · 352 patients · 313 responders (workbook)
python src/zhao_eval.py example                  # one held-out example for the case page (workbook)
python src/zhao_eval.py run --out eval/result.json  # fit on dev, freeze picks, score held-out once (workbook)
```

## Files

| File | What it is |
|---|---|
| `experiments/vaccine-case-1/plan.json` | Pre-registration (four questions, evidence states, shortlist-comparison design, weight discipline + invariants, coverage@3, demonstration-model policy, guards), committed before the demo weights were fit. |
| `experiments/vaccine-case-1/decision-metric.md` | The decision metric, the measured TESLA result, the synthetic demonstration, and the vaccine-induced gap. |
| `experiments/vaccine-case-1/demo-model.json` | The frozen synthetic demonstration ranker (`qhl-vaccine-case-demo-model/1`, synthetic). |
| `experiments/vaccine-case-1/evidence-index.json` | The synthetic retrieval index for the demonstration. |
| `experiments/vaccine-case-1/examples/*.json` | Coded SYNTHETIC example import files (rna, display, tcell, prepost, candidates). |
| `src/vaccine_case.py` | The case engine (store, matrix, shortlist, lock, export) and its CLI. |
| `src/sahin2026.py` | Reproducible importer for the Sahin et al., Nature 2026 post-vaccination table in its real **columnar** schema (workbook hash, named-sheet read, ex-vivo reconciliation, physical-row provenance, post-IVS kept separate, openable authentic P5; `reconcile`/`import --authentic`/`fixture`/`data-request`/`status`). |
| `tests/test_sahin2026.py` | 11 regression tests (named-sheet reader + physical source rows, reconciliation, provenance, ex-vivo/post-IVS split, open-patient trace-to-source-row, refusal + data request, and a workbook-gated full+P5 reconcile and row-78 check that is skipped when the licensed workbook is absent). |
| `src/vaccine_weights_proof.py` | Deliverable-2 proof: model provenance (cohort, endpoint, features, learned weights, artifact hash — runtime only), page/CLI/export-lock parity on one eligible coded case, held-out-outcome invariance; CI-safe deterministic model/2 when the licensed artifact is absent. |
| `tests/test_vaccine_weights_proof.py` | 1 regression test (all three surfaces agree; held-out outcomes cannot move the weights, scores or picks). |
| `src/sahin2026_retro.py` | The honest retrospective-test module: pre-registration, join-feasibility audit (the **same** provenance-enforced product join the page uses), retrieval exclusion, smallest data request. |
| `experiments/vaccine-case-1/sahin2026-retro-plan.json` | The retrospective pre-registration (eligible pool, endpoint, mapping, budget 3, baseline, missing-data policy, retrieval exclusion, single locked scoring pass), committed before any outcome join. |
| `tests/test_sahin2026_retro.py` | 6 regression tests (pre-registration complete, retrieval exclusion, Sahin fixture infeasible + exact missing columns, positive control feasible, data request). |
| `tests/test_vaccine_part3.py` | 4 regression tests (wrong-patient feature upload rejected on page + in retro audit; correctly-scoped feature joins; partially-labelled patient withholds ranking and coverage explains; outcome-without-input is not comparable). |
| `src/zhao2026.py` | Reproducible importer for Zhao et al. 2026 Supplementary Table 1 (sheet S1): workbook-hash guard, merge-aware patient/cancer-type forward-fill, exact reconciliation (2,317 targets · 352 patients · 313 responders, with the 55 "≥5.0" sentinels meeting threshold), orphan rows 1614–1621 attributed to the preceding patient with patient 219 disclosed/excluded, every predictor's unit and direction, and the separately versioned `qhl-vaccine-zhao-elspot-model/1` endpoint. |
| `tests/test_zhao2026.py` | 10 regression tests (CI-safe model fit/verify/cross-model-rejection on synthetic targets; workbook-gated reconciliation that is skipped when the licensed workbook is absent). |
| `docs/zhao-eval-plan.md` | The human-readable pre-registration of the held-out evaluation (split, endpoint, comparator, eligibility, tie handling, improvement rule, exclusions), committed before any weight was fit. |
| `src/zhao_eval.py` | The held-out evaluation: `plan()` (frozen pre-registration), whole-patient split, dev-only fit with patient-grouped CV, frozen picks, single scoring pass, paired bootstrap interval, the decision rule, and the case-page payload (`held_out_example`, `case_page_payload`) with source-row traces and RANK labelling. |
| `tests/test_zhao_eval.py` | 11 regression tests (plan fields, deterministic whole-patient split, prediction-time eligibility, tie handling, synthetic run wiring + reproducibility, Part 4 example traceability / rank label / recovered-outcome accounting / binding-default / workbook-absent degradation, and a workbook-gated real-run check that the published negative result reproduces). |
| `src/vaccine_cases.html` | The `/vaccine-cases` page (published + authentic examples, coverage line, pending state, and the **Learned vs binding (Zhao 2026)** held-out-evaluation section). |
| `tests/test_vaccine_case.py` | 27 regression tests (matrix, guards, invariants, decision metric, export, defensible response labels, real-vs-synthetic model selection, provenance-before-join, case↔CLI parity). |
| `tests/browser_vaccine_case.cjs` | Optional Playwright walkthrough (clean install → published → demo → lock → export → guard → restart). |
