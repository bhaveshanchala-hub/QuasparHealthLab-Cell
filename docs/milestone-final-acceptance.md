# QHL milestone — final acceptance report

**Scope.** This is the Part 9 acceptance for the vaccine-case milestone (branch
`claude/qhl-vaccine-case`, draft PR #30). It records a clean-install test, the
four coded-case checks, the full test run, the browser walk, and direct answers
to the seven acceptance questions. It is written to be read by a researcher who
has not seen the code before.

**Research use only.** Everything below ranks *existing* recognition or
response propensity among already-selected targets, or retrieves *sourced
literature*. Nothing here is a probability of patient benefit, a clinical
recommendation, or independent external validation. Negative results are stated
as negative results.

Commit under test: `ece7282` (M-P8). Full unit suite green at this commit.

---

## 1. Clean-install test

A fresh `git clone` of the branch was made to a scratch directory and a brand-new
virtual environment was created with **numpy only** (no project install, no
developer caches). The clone was confirmed to contain **no `.data-cache/`** and
**no `experiments/evidence-library-2/model.json`** — i.e. none of the private or
gated artifacts.

What works from that pristine checkout:

| Check | Result |
|---|---|
| `.data-cache/` present? | **No** (confirmed absent) |
| `experiments/evidence-library-2/model.json` present? | **No** (confirmed absent) |
| Evidence-library-2 overview (`overview()`) | 1,582 verified claims, 9 specimens, version 2.0.0 |
| `retrieval_available` | **True** (model-free) |
| `interpret_available` | **False** — correctly reports the trained-model path is unavailable, rather than fabricating a verdict |
| `MODEL_PATH.exists()` | **False** |
| `retrieve` CLI (model-free) | returns 4 applicable + 4 other-context cards, each with the full science fields (`cancer_type`, `study_population`, `n_patients`, `endpoint_or_assay`, `quantitative_finding`, `limitations`, `response_phenomena`); literature is kept out of the numerical ranking |
| Milestone test files (10) run directly on the numpy-only venv | **10/10 pass** |

The ten milestone tests run from the clone: `test_vaccine_case`,
`test_helios_evidence2`, `test_evidence2_defects`,
`test_helios_evidence2_integrity`, `test_zhao_eval`, `test_zhao2026`,
`test_vaccine_weights_proof`, `test_sahin2026`, `test_vaccine_part3`,
`test_helios_context`.

**Conclusion.** A collaborator who clones the branch and installs numpy can open
cases, read sourced evidence, and run the model-free retrieval and all the case
machinery. The one thing they cannot do is run the gated evidence-library-2
*verdict* model — and the product says so explicitly instead of inventing an
answer.

> **Correction (vaccine-pilot milestone).** The clean-install test above exercised
> module import, the model-free `retrieve` CLI and the test files on a NumPy-only
> venv — but it did **not** launch the HTTP server. On that basis "a collaborator
> who installs numpy can … open cases … and all the case machinery" overstated
> what had been verified: `python src/workspace.py serve` itself did **not** start
> on a NumPy-only install, because `main()` eagerly loaded the drug-response models,
> whose compound-structure identity imports RDKit (`ModuleNotFoundError: No module
> named 'rdkit'`). The documented researcher launch would therefore have failed on a
> true minimal install.
>
> This is now fixed: `load_models` degrades gracefully when RDKit is absent (it
> reports the drug-response models unavailable and the server still starts), because
> the `/vaccine-cases` workflow needs no drug-response model. The **accurate minimum
> for the vaccine-case pilot is NumPy only on Python 3.12** — see
> `docs/pilot/installation-guide.md` for the one documented install path on Windows,
> macOS and Linux. The full workspace requirements (`duckdb`, `rdkit`, in
> `requirements-workspace.txt`) are needed only for the drug-response **Compare** tab,
> not for the vaccine pilot. A new CI job, `.github/workflows/vaccine-pilot-install.yml`,
> now **actually launches the server on a NumPy-only install and completes the coded
> `/vaccine-cases` workflow in a real browser on all three operating systems**, so this
> claim is from now on verified by what it says, not asserted.

## 2. Full test run

The complete CI unit suite (the ~67 test files listed in
`.github/workflows/unit-tests.yml`) was run on the project venv:

```
PASS=67  FAIL=0   ALL GREEN
```

## 3. Browser walk — the four coded cases

A fresh workspace (empty work-dir, no persisted state) was driven with Playwright
against a locally served instance. All five entry points rendered with **0
console errors**:

| Case | What was verified |
|---|---|
| **Zhao 2026** (held-out evaluation) | Headline opens with the negative result (see §5 Q4). Decision line: *"binding stays the default (improvement rule not met); published as a negative result."* |
| **TG4050** | Authentic paired pre/post data; Figure-3 reconciliation shown. |
| **Sahin 2026** (post-vaccination) | Opens as "Sahin et al., Nature 2026 — patient P5." |
| **Published 12T** (Kalaora) | Case overview renders the full 8-step strip. |
| **New coded case** | Case overview renders the 8-step strip from an empty start. |

Screenshots captured (held locally, not committed):
`zhao-headline.png` (the required **unsuccessful** model comparison),
`zhao-full.png`, `tg4050.png`, `sahin.png`, `published-12T.png`, `new-coded.png`.

The browser acceptance script (`tests/browser_vaccine_case.cjs`) passes all 22
checks, including the 6 new Case-overview checks (step-strip count, candidate
denominator, model-versioned shortlist line, both cross-links, and the no-
percentage / no-placeholder guard).

---

## 4. The seven acceptance questions

### Q1 — What can a researcher independently accomplish today?

From a clean checkout with numpy, a researcher can, **without any private data or
trained model**:

- Open a coded case and see a single coherent **Case overview**: an 8-step strip
  (candidates imported → evidence read → shortlist → ranking recorded → frozen
  before outcomes → outcomes imported → recorded vs measured → exportable report),
  a key-figures table where every number names its denominator and source, a
  model-version line, and cross-links to validation and diagnostics.
- Record their own candidate ranking, **freeze it before outcomes are revealed**,
  then compare recorded-vs-measured — the freeze is enforced, not advisory.
- Ask a **research question** and get back structured, **sourced** literature:
  supporting/contradictory publications with cancer type, study population,
  n-patients (parsed or honestly `null`, never fabricated), endpoint/assay,
  verbatim quantitative finding, limitations, DOI/PMID, response-phenomenon tags
  (pre-existing recognition / post-vaccination reactivity / newly detected /
  amplified / clinical outcome), and overlapping-cohort warnings.
- Export a report of the case.

They **cannot** independently obtain a model *verdict* on evidence (that path is
gated behind a trained model that is not in the checkout), and they cannot
personalise predictions without supplying their own measurements.

### Q2 — What measured advantage does QHL provide?

The measured, reproducible advantages are **process** advantages, not a predictive
edge:

- **Literature is retrieved with its measurement context attached and kept out of
  the numerical ranking** until an incremental predictive contribution is
  demonstrated on independent data. This is enforced in code
  (`ranking_separation.literature_in_ranking == False`) and tested.
- **Freeze-before-outcome** and immutable evaluation records make a held-out
  comparison auditable.
- **n-patients is parsed or reported as null** — a real parse bug that previously
  turned "150,000 patient samples" into `0` was fixed and is covered by a test.

On the one place QHL was tested for a *predictive* advantage against a simpler
baseline (Zhao held-out), the advantage was **not** demonstrated — see Q4.

### Q3 — Are the learned weights stable and reproducible?

**Reproducible: yes. Stable/strong: no.**

The Zhao ELISpot model (`qhl-vaccine-zhao-elspot-model/1`) is frozen with a
content fingerprint (`47a7ca6b…`) and `test_vaccine_weights_proof` reproduces it
from the saved manifest. So the artifact is byte-reproducible.

But the weights are weak and partly degenerate, and the report says so:

- Of 8 features, **5 have weight exactly 0.0** (`affinity_strength`,
  `presentation_bigmhc`, `tap_transport`, `cleavage`, `processing`). Only
  stability (0.096), MixMHC presentation (0.150) and MHCflurry presentation
  (0.090) carry any weight.
- The L2 cross-validation coverage is **flat at 0.3231 for L2 ∈ {0.3, 1.0, 3.0}**
  — the regularisation path is in a regime where the penalty washes the signal
  out. This is a sign of little learnable structure at this sample size, not of a
  confidently fitted model.

### Q4 — Does any method outperform simpler baselines with convincing statistical evidence?

**No. This is the headline negative result and it is reported as one.**

Pre-registered held-out evaluation within the Zhao 2026 cohort (seed 20261207,
30% held out, budget 3, primary endpoint coverage@3):

| | Binding-only baseline | Learned challenger |
|---|---|---|
| Denominator (patients with >3 eligible targets) | 80 | 80 |
| coverage@3 | **0.250** | **0.275** |

- Difference: **+2.5 percentage points** (learned over binding).
- Paired per-patient: **3 gained** (patients 3, 84, 106), **1 lost** (patient 255),
  **76 ties**.
- Paired **95% CI: [−2.5, +7.5] pts — includes 0**.
- Decision rule (pre-registered): show learned by default only if the gain is
  **≥ +5 pts** (MCID) **and** the CI excludes 0. Neither condition is met.
- **Decision: binding-affinity ranking stays the default. Published as a negative
  result.**

A 2.5-pt difference driven by a net of 2 patients, with a CI that spans zero, is
not convincing evidence that the learned method beats ranking by binding affinity.

### Q5 — Which scientific questions remain unanswered?

- **Does the method generalise outside a single published cohort?** The only
  head-to-head evaluation is *within* Zhao 2026. There is no independent external
  validation.
- **Does retrieved literature add incremental predictive value?** Deliberately
  not claimed; retrieval is kept out of the ranking precisely because this has not
  been shown on independent data.
- **Does any ranking predict *newly induced* responses or patient benefit?** No.
  Everything measured is a rank of *existing* recognition/response propensity
  among already-selected, vaccinated targets.
- **Is calibration meaningful?** Scores are explicitly ordinal **ranks**, not
  probabilities; calibration has not been evaluated.
- **Would weights strengthen with more patients?** Unknown — the flat L2 path
  suggests the current cohort is too small to tell.

### Q6 — What exact data would a collaborating lab need to provide?

To run a genuine independent (external) test rather than a within-cohort split, a
collaborating lab would need, per patient, as a structured table:

1. **Candidate targets** that were actually selected/vaccinated (coded peptide
   IDs — no raw sequences required), one row per target.
2. **Prediction-time features only**, matching the model's input schema:
   MHCflurryBA affinity (required; both methods rank on the same eligible set),
   and where available the presentation/stability features
   (MixMHC, MHCflurry presentation, NetChop-style stability).
3. **A measured immune outcome** per target with its assay and threshold stated
   (e.g. ELISPOT ratio with the responder cut-off used), collected **after** the
   ranking would have been frozen.
4. **Patient/cohort identifiers** sufficient to detect overlap with the existing
   development cohorts, so reuse can be excluded.
5. **Provenance**: source, release/version, and a fingerprint of the file.

No per-patient identities, raw sequences, or frozen weights leave the lab; the
blinded-handoff workflow is already in the repo.

### Q7 — Is QHL ready for a supervised external research pilot?

**Yes for the evidence/workflow features; not yet for a predictive claim.**

- Ready now (supervised pilot): the sourced-literature retrieval, the case
  overview, freeze-before-outcome, immutable records, and the blinded within-
  cohort evaluation harness. These are reproducible from a clean checkout and are
  honest about their limits.
- **Not** ready: shipping the learned ranker as "better than binding affinity."
  The one test of that claim is a negative result (Q4), and the weights are weak
  (Q3). A pilot should run the frozen challenger in **shadow mode** against an
  external cohort (Q6 data) and only promote it if the pre-registered rule
  (≥ +5 pts, CI excludes 0) is met.

---

## 5. Data-handling note

No private or licensed research artifact is committed by this milestone. The
evidence-library-2 verdict model, per-patient labels, raw peptide sequences,
frozen weights, and the Zhao/Sahin/TG4050 source workbooks remain outside Git
(under `.data-cache/`, which is git-ignored). The clean-install test in §1
confirms the checkout contains none of them. Screenshots are held locally and are
not committed. PR #30 remains a **draft**; nothing was merged or deployed.
