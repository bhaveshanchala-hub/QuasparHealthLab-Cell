# Display vs recognition — a published case (`display-recognition-1`)

For one tumor case this feature answers a single question and shows the evidence behind every cell:
**for this patient's tumor, which altered genes were _expressed_, which corresponding peptides were actually
_displayed_ on HLA, and did the patient's own T cells _recognize_ (and kill) the tumor?** Display and
recognition can disagree — a peptide can sit on HLA and still draw no detectable T-cell response — so the
two are shown in separate columns and never collapsed into one another.

It is a **retrospective reconstruction of published measurements**, not a treatment recommendation and not a
patient-level prediction. The bundled case is **12T** from Kalaora et al. 2018, *Combined Analysis of Antigen
Presentation and T-cell Recognition Reveals Restricted Immune Responses in Melanoma*, Cancer Discovery
8(11):1366–1375 — [DOI 10.1158/2159-8290.CD-17-1418](https://doi.org/10.1158/2159-8290.CD-17-1418)
(PMID 30209080, PMC6453138), with earlier-publication RNA evidence from Kalaora et al. 2016, *Use of HLA
peptidomics and whole exome sequencing to identify human immunogenic neo-antigens*, Oncotarget
7(5):5110–5117 — [DOI 10.18632/oncotarget.6960](https://doi.org/10.18632/oncotarget.6960) (PMID 26819371,
PMC4868674). `12T` is a published cell-line code; the gene names, amino-acid changes and assay results are
the papers' own public values, attributed to **PubMed**. No patient is re-identified.

The acceptance question this feature is built to answer:

> **Can a researcher trace every displayed conclusion to the right patient, specimen, and assay, including
> when the honest answer is "we don't know"?**

- **Code:** `src/helios_display_recognition.py` — loader, per-measurement `(patient, specimen, source)`
  binder, conflict/foreign-group detection, seven cell builders, matrix, reference verification, five
  ablations, upload assembly, product payload, CLI. Pure stdlib.
- **Artifacts (in Git):** `experiments/display-recognition-1/examples/{rna,display,tcell}.json` (the three
  separable inputs for 12T), `experiments/display-recognition-1/reference-table.json` (the hand-made ground
  truth), and `experiments/display-recognition-1/fixtures/*.json` (six synthetic upload fixtures — the
  adversarial journey and the UP-1 deliverable).
- **Workspace:** the **Biology** tab in `src/workspace.py` / `src/workspace.html`, under *Display vs
  recognition — a published case*. `GET /api/helios/display-recognition` serves the bundled 12T matrix;
  `POST /api/helios/display-recognition/import` assembles an uploaded case.
- **Tests:** `tests/test_display_recognition.py` (18 tests) and
  `tests/test_display_recognition_defects.py` (15 regression tests for the six defects in §8b, written and
  committed failing before the fix), plus five live-server API tests in `tests/test_workspace.py`; all wired
  into `.github/workflows/unit-tests.yml` alongside `verify`, `ablate`, and a CLI `import` of the UP-1
  fixture.

> Restricted/licensed source files (e.g. the publisher's Supplementary Tables with exact peptide sequences
> and per-gene RNA values) are **kept local and never committed.** The committed example files carry only the
> coded gene/change identifiers and the boolean/scalar assay outcomes needed to reconstruct the matrix. CPU
> is sufficient throughout.

---

## 1. Binding: every measurement is traced to a patient, specimen and source

The core trust property. Each record and each group result is bound to a coded **(patient, specimen,
source)**, and each cell shows **which specimen supplied it**.

- **Matching is by `(patient, specimen)`, never by candidate id alone.** A shared candidate identifier does
  not transfer evidence between patients: a display record carrying a different patient's code is **rejected,
  not merged**, and reported in `rejected_records[]` with reason `patient_mismatch`.
- **A documented biopsy↔cell-line relationship is honored.** Each upload may declare `specimen_relationships`
  (e.g. a patient-derived cell line is the `derived_cell_line` of a biopsy). Records on either declared
  specimen are accepted and **tagged with their own specimen**; a record on an **undeclared** specimen is
  rejected (`specimen_not_in_case`). 12T is a patient-derived cell line, not a fresh biopsy, and is labelled
  as such.
- **Each upload keeps its own case id and source.** Nothing from a published case carries into an uploaded
  case. Where a case came from (`origin`) is set by the code path that loaded it — `bundled_published_case`,
  `upload` or `local_import` — never by its id or by anything the file says about itself. Only a bundled
  published case is compared to a reference table; an upload whose id happens to be `12T` is still an
  unverified upload (and says so). An upload that declares no source is shown as **"no source declared"** —
  there is no default publication.
- **Conflicts are reported, not silently resolved.** Two records for the same `(candidate, column)` with
  different material values become a **conflict** cell and appear in `conflicts[]`; identical duplicates
  deduplicate.
- **Foreign killing groups are reported.** A killing group whose specimen is not the case specimen is
  rejected (`foreign_group`); a group member that is not a case candidate is dropped (`foreign_members`).
  Both are listed in `foreign_groups[]`.

---

## 2. Interpretation: a number is not a conclusion

- **RNA — detect vs quantify.** RNA-seq reports **whole-gene expression**. Detecting an **altered (mutant)
  transcript** (cDNA/Sanger sequencing of the mutation region) is a separate claim, and **quantifying
  altered-copy abundance** is a third claim that neither paper makes. For 12T, whole-gene expression comes
  from the 2018 Supplementary Table S15; altered-transcript detection for **MED15** and **TPD52L2** comes
  from the earlier **2016** study (Supplementary Figure 2 / Supplementary Table 2); **NCAPH2's** altered
  transcript is **not separately confirmed** (it is not in the 2016 paper), so its RNA cell says so.
- **Missing is not negative, and a string is not a Boolean.** `gene_expressed`, `displayed` and
  `altered_transcript_detected` are tri-state: `true`, `false`, or absent/`null`. Absent and `null` render
  **unknown**; only an explicit `false` renders **tested — not detected**. A wrongly typed value (the string
  `"false"`, the number `1`, a numeric reading sent as text, a misspelt vocabulary word) is **rejected** with
  the candidate, field, value and expected type listed — it is never coerced.
- **Recognition requires a documented interpretation.** A fluorescence reading (e.g. a 4-1BB MFI) **does not
  establish activation — with or without a comparator.** A reading of zero, equal to, below or above a
  reference is shown as **measured (uninterpreted)**: both numbers are displayed, recognition is **not**
  called. Recognition is `detected` (or `tested — not detected`) only when the record carries an explicit
  `call` **and** says where that call comes from (`basis`, `source_figure` or `interpretation_source`). For
  MED15 the authors' call ("activated") is recorded with its basis (4-1BB MFI 8824 vs the tetramer-negative
  bulk 12TILs at 5086). A documented positive call whose own numbers contradict it (reading not above its
  reference) is shown as a **conflict**, not as recognition.
- **Abundance is not a killing share.** Killing was measured for a **mixed (neoantigen-enriched) TIL group**,
  not per candidate. The group result is shown once; each member cell says the **individual share of killing
  was not measured**. NCAPH2 is labelled the group's **most abundant** reactive member (65.5% tetramer+) —
  an abundance/recognition statement, explicitly **not** a measured individual killing share.

The seven cell states: **detected**, **tested — not detected**, **unknown**, **predicted**,
**group-level**, **measured (uninterpreted)**, **conflict**.

---

## 3. Run it

CPU-only, stdlib, no network. From a clean checkout:

```bash
python src/helios_display_recognition.py cases              # the bundled published cases
python src/helios_display_recognition.py show [--case KEY]  # one published case (default 12T)
python src/helios_display_recognition.py verify [--case KEY]# every published case vs its reference table
python src/helios_display_recognition.py ablate             # five ablations each withdraw one unsupported claim
python tests/test_display_recognition.py                    # 18 regression tests
python tests/test_display_recognition_defects.py            # 15 regression tests for the six defects (§8b)
```

**Local import** — the three 12T inputs are accepted **separately**, so an RNA-only upload still produces a
useful partial report. The input files are treated as untrusted data, so run the importer with `-I`:

```bash
# full 12T case (all three inputs), matched to coded patient 12 / specimen 12T:
python -I src/helios_display_recognition.py import \
  --rna     experiments/display-recognition-1/examples/rna.json \
  --display experiments/display-recognition-1/examples/display.json \
  --tcell   experiments/display-recognition-1/examples/tcell.json \
  --patient 12 --specimen 12T

# RNA-only -> partial report: RNA detected, every other column "unknown" (nothing invented):
python -I src/helios_display_recognition.py import \
  --rna experiments/display-recognition-1/examples/rna.json --patient 12 --specimen 12T

# a self-describing uploaded bundle (its own case id / patient / specimen / source):
python -I src/helios_display_recognition.py import \
  --bundle experiments/display-recognition-1/fixtures/upload_incomplete.json
```

---

## 4. The matrix for 12T

| candidate | RNA | HLA display | peptide T-cell | recognition of own tumor | killing |
|---|---|---|---|---|---|
| **MED15 P>S** | detected (whole-gene 2018; altered transcript 2016) | **detected** | **detected** (2.5% tetramer+) | detected (4-1BB MFI 8824 vs 5086) | group-level |
| **NCAPH2 S>Y** | detected (whole-gene 2018; altered transcript **not separately confirmed**) | **detected** | **detected** (65.5% tetramer+) | detected (4-1BB MFI 9782 vs 5086) | group-level (**most abundant** member; share not measured) |
| **TPD52L2 S>L** | detected (whole-gene 2018; altered transcript 2016) | **detected** | **tested — not detected** | unknown | unknown |

**TPD52L2 S>L is the teaching case:** it was *displayed* on HLA, yet the mutant peptide drew **no detectable
IFN-γ response**, so recognition and killing of the patient's own tumor are left **unknown** — the feature
never upgrades "displayed" into "recognized."

---

## 5. Verification and ablations

`verify` compares the assembled matrix to a hand-made reference table on **five kinds of fact**, not only
the categorical state: the **state** of each cell, the **measurements** behind it (every number and flag),
the **source** it is attributed to (DOI + figure/table location), the **specimen** that supplied it (and the
case's patient / specimen / specimen type), and the **attribution** of group-level killing (members, most
abundant member, whether an individual share was measured). The candidate set is compared in both
directions, plus two headlines. For 12T that is 94 comparisons — specimen 19, source 16, state 15,
measurement 36, attribution 8 — all agreeing. Changing one number (MFI 8824 → 8825), one DOI, one figure
reference, the specimen, or the most-abundant member makes `verify` fail and name the kind of disagreement.

**Five ablations** (`ablate` → `all_ok: true`), each withdrawing *exactly* the unsupported claim:

1. **Remove the HLA-display input** → every display cell becomes **unknown**; RNA and T-cell columns
   unaffected.
2. **Peptide-only for the tumor assay** (drop the autologous 4-1BB readout) → "Recognition of own tumor"
   falls back to **unknown**; peptide reactivity itself is unchanged.
3. **MFI with no interpretation** → recognition becomes **measured (uninterpreted)**, never `detected`.
4. **Mismatched patient id on the display input** → the display records are **rejected** (not merged) and
   display becomes **unknown**; correctly-matched evidence stays intact.
5. **Foreign killing group** → a group from another specimen is rejected and no candidate gains a killing
   claim from it.

**Two earlier logic fixes, still verified by the suite:**

- **Two binary positives are not an "increase."** In `helios_biology.py`, a response positive both before and
  after vaccination is `pre_existing` unless a magnitude rise was actually measured (`increase_measured`, or
  numeric post > pre), in which case it is `pre_existing_then_increase`.
- **A negative peptide test is never described as reactive.** `peptide_response_state` maps every negative
  result to **tested — not detected**; only an explicit positive maps to reactive — which is what keeps
  TPD52L2 honest.

---

## 6. The upload journey — six adversarial fixtures

Each synthetic fixture (format `qhl-display-recognition-upload/1`, coded ids only) exercises one trust rule.
Run any of them with `import --bundle`:

| fixture | case | what it proves |
|---|---|---|
| `two_patients_shared_id.json` | CASE-ALPHA | a display record from a **different patient** sharing the candidate id is **rejected** (`patient_mismatch`); the shared-id candidate's display stays **unknown** — evidence does not transfer. |
| `two_specimens_one_patient.json` | CASE-BETA | a **documented** biopsy→cell-line relationship: RNA@biopsy and display@cell-line are both accepted and **tagged with their specimen**; an **undeclared** specimen is rejected. |
| `foreign_killing_group.json` | CASE-GAMMA | a killing group on another specimen is rejected (`foreign_group`); a ghost member is dropped (`foreign_members`); no candidate gains an unearned killing claim. |
| `duplicate_conflict.json` | CASE-DELTA | two display records that **disagree** become a **conflict** (reported in `conflicts[]`); two identical ones **deduplicate**. |
| `missing_and_zero.json` | CASE-EPSILON | a raw MFI of **0** with no interpretation is **measured (uninterpreted)**; a missing peptide result stays **unknown**; a **documented** zero (non-activation vs control) is **tested — not detected**. |
| `upload_incomplete.json` | **UP-1** | the deliverable second case (tumor biopsy): one fully-detected candidate, one whose recognition is only a raw number (**measured (uninterpreted)**), one mostly **unknown**; no killing group. Keeps its own case id and source — **no 12T value or citation carries over.** |

---

## 7. Browser walkthrough

```bash
python src/workspace.py           # serves the research workspace on http://127.0.0.1:8124
```

1. Click the **Biology** tab and scroll to **"Display vs recognition — a published case"**. The intro names
   the seven-state legend and the binding rule.
2. Click **"Load published case (12T — Kalaora 2018)."** The page calls
   `GET /api/helios/display-recognition`; the server supplies the matrix including the DOI links (no external
   URL is hard-coded in the page, which the locality test enforces). A green banner reads **"Verified against
   the hand-made reference table."** Each cell carries its **specimen tag** (`SPECIMEN 12T`); MED15's RNA cell
   shows both the 2018 whole-gene and 2016 altered-transcript sources; the group-killing card names the
   neoantigen-enriched TIL group and NCAPH2 as its most abundant member, with the individual share marked not
   measured.
3. **Upload a second case:** choose a JSON file (e.g. `fixtures/upload_incomplete.json`) and click **"Load
   uploaded case."** The page POSTs to `/api/helios/display-recognition/import`. A banner confirms
   **"Loaded uploaded case UP-1 — nothing from the published 12T case carries over,"** the header reads
   **"Uploaded case (not a published reference),"** GENEB's recognition is **measured (uninterpreted)**, and
   GENEC is mostly unknown. Any rejected rows, conflicts and foreign groups render as their own banners.
4. **Switch back:** click **"Load published case"** again — 12T returns in full, with none of the uploaded
   case's values present.

![Display-vs-recognition matrix for case 12T](images/display-recognition-12t.png)

![Uploaded second case UP-1 with incomplete evidence](images/display-recognition-upload.png)

---

## 8. Before / after — the four reproduced defects

Each defect is a conclusion the earlier version would display that the honest answer cannot support. "Before"
is the behaviour without the fix; "after" is the current behaviour, with the exact answer.

| defect | before (unsupported) | after (honest) |
|---|---|---|
| **Shared candidate id transfers evidence** | a display record coded for the *same gene* but a *different patient* merged in, so the shared-id candidate showed **HLA display = detected**. | the foreign record is **rejected** (`patient_mismatch`, reported); the candidate's display stays **unknown**. Evidence binds to `(patient, specimen)`, never the id alone. *(fixture `two_patients_shared_id` → `GENE1_m` display = unknown, 1 rejection.)* |
| **A raw MFI alone establishes recognition** | any non-zero 4-1BB MFI rendered **recognition = detected**. | a raw reading with no documented call or comparison is **measured (uninterpreted)** — the value is shown, recognition is **not** claimed. Recognition is `detected` only with a documented interpretation. *(fixture `missing_and_zero` → `GENEE_m` recognition = measured (uninterpreted); bundled MED15 = detected because MFI 8824 is compared to the tetramer-negative 5086.)* |
| **Abundance counted as a killing share** | NCAPH2 was labelled the **dominant killer**, reading a group-level result as an individual killing share. | killing is **group-level**; each member says the **individual share was not measured**; NCAPH2 is the **most abundant** reactive member — explicitly not a killing share. The word "dominant" no longer appears in any killing cell. *(bundled 12T.)* |
| **12T values carry into a second case** | switching to a new upload in the same session left 12T citations/values on screen. | an uploaded case keeps its **own case id and source**; it is **not** verified against the 12T reference; the serialized payload contains no `12T` / `Kalaora` / DOI string. The browser confirms zero carryover on case-switch. *(fixture `upload_incomplete` → case UP-1, `verified_against_reference = null`, 0 leaks.)* |

---

## 8b. Before / after — six further defects (regression tests written first)

The tests in `tests/test_display_recognition_defects.py` were committed **failing** (15 of 15) before any
fix, then made to pass. Each was also driven through the live API (`tests/test_workspace.py`) and the real
browser (Playwright) with the same fixtures in `experiments/display-recognition-1/fixtures/defects/`.

| # | defect | before | after |
|---|---|---|---|
| 1 | **Missing / null treated as a result** | a record with no `gene_expressed` or `displayed` (or `null`) rendered **tested — not detected** ("not expressed", "not identified"). | absent and `null` are **unknown**; explicit `false` is **tested — not detected**; `true` is **detected**. *(fixture `null_and_missing_fields`.)* |
| 2 | **Wrongly typed Booleans accepted** | the string `"false"` is truthy, so `displayed: "false"` rendered **detected**. | the record is **rejected** and listed with candidate, field, value and expected type; numbers-as-Booleans, numeric readings sent as text and misspelt vocabulary are rejected the same way. *(fixture `string_boolean` → 4 rejected records.)* |
| 3 | **Any reading with a comparator became "activated"** | MFI 0, equal to, or below the reference rendered **detected** whenever `reference_mfi` was present. | no explicit documented call → **measured (uninterpreted)** with both numbers shown; documented call → detected / not detected; documented positive call contradicted by its own numbers → **conflict**. *(fixture `mfi_vs_reference`.)* |
| 4 | **Uploads inherited the Kalaora publication** | an upload with no `source` displayed the Kalaora 2018 citation, DOI and assay wording. | `source: null`, "No source declared for this case"; no Kalaora / DOI / PMID / 12TIL / NetMHCpan string anywhere in the payload; assay descriptions come from the upload or read "method not declared in the upload". *(fixture `no_source`.)* |
| 5 | **An upload named 12T was shown as verified** | verification keyed on `case_id == "12T"`, so a look-alike upload received the green "verified" banner. | `origin` is set by the code path; an upload is never verified, whatever its id, and carries a note that its id collides with a bundled case. *(fixture `uploaded_12T_lookalike`.)* |
| 6 | **Verification checked states only** | altering a measurement, a DOI, a figure reference, the specimen or the killing attribution left `verify` green. | `verify` compares five kinds of fact (§5); each of those alterations now fails with the kind named. |

---

## 9. Test and check results

```
$ python tests/test_display_recognition.py
All 18 display_recognition tests passed.

$ python src/helios_display_recognition.py verify
12T: agrees with the hand-made reference table on every state, measurement, source, specimen and
attribution (94 comparisons) and on both headlines.

$ python src/helios_display_recognition.py ablate
{ "all_ok": true, ... remove_display, peptide_only_for_tumor, mfi_only_no_interpretation,
                      mismatched_patient, foreign_killing_group }
```

The 18 tests cover: matrix-vs-reference (15 cells + 2 headlines); every bundled cell tagged with its
specimen; the TPD52L2 teaching case; recognition-requires-interpretation; killing group-level /
abundance≠share; RNA two-source (altered transcript 2016 for MED15/TPD52L2, whole-gene only for NCAPH2);
shared-id non-transfer; documented two-specimen accept + undeclared reject; foreign group/member rejection;
conflict vs dedup; missing/zero readings; upload identity + no-12T-carryover; RNA-only partial report;
import refused without patient/case id; all five ablations; the two earlier logic fixes; and payload shape.

```
$ python tests/test_display_recognition_defects.py      # before the fix: 15 of 15 FAILED; after:
All 15 defect regression tests passed.
```

The workspace suite (`tests/test_workspace.py`, 62 tests including five live-server tests for these defects)
and the biology suite (`tests/test_helios_biology.py`, 8 tests) remain green. CI runs both display-recognition
test files plus `verify`, `ablate`, and a CLI `import` of the UP-1 fixture. Browser walkthroughs (Playwright):
12T → upload UP-1 → switch back to 12T, and the five defect fixtures uploaded in turn after loading the
verified 12T case — **0 console errors, 0 carryover leaks**, and a refused upload clears the previous case
from the screen.

## 10. Three further published cases, checked by an independent reader

Three more coded cases from different studies and cancer types are rendered with the same framework. Each
bundle (`experiments/display-recognition-1/published/<key>/bundle.json`) was built from the open-access full
text. No peptide sequence and no quotation from the papers is stored.

| Case | Cancer type | Publication | Candidates |
|---|---|---|---|
| 4095 | metastatic colorectal cancer | Tran et al. 2016, N Engl J Med — [doi:10.1056/NEJMoa1609279](https://doi.org/10.1056/NEJMoa1609279) | 1 |
| 4136 | metastatic breast cancer | Zacharakis et al. 2018, Nat Med — [doi:10.1038/s41591-018-0040-8](https://doi.org/10.1038/s41591-018-0040-8) | 6 |
| Mel15 | metastatic melanoma | Bassani-Sternberg et al. 2016, Nat Commun — [doi:10.1038/ncomms13404](https://doi.org/10.1038/ncomms13404) | 7 |

**How the check was kept independent.** A separate reader was given only the publication and the definition
of the five columns, never the bundle, and produced a reference table per case
(`independent-reference.json`). `compare-independent` then compares the rendered matrix with that table cell
by cell and lists every difference. The first comparison was saved before anything was ruled on or changed.

```
python src/helios_display_recognition.py compare-independent          # the comparison as it stands
python src/helios_display_recognition.py compare-independent --write  # rewrite the committed report
python tests/test_published_cases.py                                  # 11 checks
```

**First pass (before any ruling): 50 of 55 compared cells agreed; 10 differences.**

| Case | Cells agreeing | Differences | What they were |
|---|---|---|---|
| 4095 | 5 / 5 | 0 | — |
| 4136 | 20 / 20 | 2 | Helios lists two named tested-negative peptides (TMEM53, ZC3H3) that the reader left out. The figure legend names both; Helios is supported. |
| Mel15 | 25 / 30 | 8 | **Five were Helios errors**: recognition of the patient's own tumour was entered as "tested — not detected" for five candidates on the strength of an experiment that used peptide-pulsed target cells, not the patient's tumour. The paper reports no such test, so the correct state is unknown. The other three all come from one gene-symbol spelling (the article prints MAPK3K9; the approved symbol is MAP3K9); that row had the same error and was not compared in the first pass. |

**After the first correction: 59 of 60 cells agreed; 5 differences remained.** Two of them were one finding:
for Mel15 NCAPG2, blood-derived T cells responded to the peptide (Fig. 5d,e,g) while expanded
tumour-infiltrating T cells did not (Fig. 6g). The matrix had no field for where the T cells came from, so it
showed a **conflict** where the reader recorded a response.

**After separating the T-cell sources: 60 of 60 cells agree; 3 differences remain**, each with a ruling in
`published/<key>/adjudication.json` and in `published/independent-comparison.json`:

1. 4136 — TMEM53 listed by Helios only (supported by the paper).
2. 4136 — ZC3H3 listed by Helios only (supported by the paper).
3. Mel15 — MAP3K9 vs MAPK3K9 (spelling only).

The NCAPG2 cell now holds two observations, each with its own figure and specimen: **detected with
blood-derived T cells** (specimen `PBMC_serial`) and **tested, not detected with tumour-derived T cells**
(specimen `resection_day792_796`). The peptide-reactive headline lists NCAPG2 and SYTL4, and the comparison
also reports the headline per T-cell source (tumour-derived: SYTL4 only). This agreement was reached by
changing the representation after the difference had been seen. It is a correction, not an independent
confirmation; the 25/30 and 34/35 figures of the earlier passes are kept in the record
(`representation_changes` in `adjudication.json`).

### Where the T cells came from

A T-cell record may state `t_cell_source` (`peripheral_blood`, `tumor_infiltrating`, `lymph_node`,
`engineered_or_expanded`, `healthy_donor` or `not_stated`); an autologous-recognition record may state it too.
The rules:

* results obtained with T cells from different stated sources are **separate observations**; the cell lists
  each with its figure, specimen and source and says when they differ;
* a disagreement between records whose source is not stated, or within one source, is still a **conflict**;
* a response seen only with a healthy donor's T cells is never counted as the patient's own response;
* a source word outside the list is rejected, not guessed;
* the regression lock stores the per-source observations, so swapping or dropping one fails `verify`.

**What this does and does not show.** Six cells were wrong in the first bundle and were found only because a
second reader worked from the paper alone. The `reference-table.json` files of these three cases are
regression locks written from the corrected matrix; they catch silent changes and are not an independent
check. The reader and the adjudication were automated, not expert review. Sixteen things the papers report
do not fit the five columns (for example clinical response, T-cell subset, killing measured on cells that are
not the patient's tumour) and are listed per case under "not represented" rather than forced into a cell.
None of this is predictive validation: every result was already published.

---

## Answer for a researcher

| Question | 12T (Kalaora et al. 2016 & 2018) |
|---|---|
| **What did 12T display?** | Three mutant neoantigens were identified on HLA-I by peptidomics: **MED15 P>S, NCAPH2 S>Y, TPD52L2 S>L.** Their genes were expressed at the whole-gene level (2018 Supp Table S15). The **altered (mutant) transcript** was separately detected for **MED15 and TPD52L2** in the earlier 2016 study; for **NCAPH2** it is **not separately confirmed**. Altered-copy abundance was not quantified for any of them. |
| **Which peptides elicited a detectable T-cell response?** | **Two of the three — MED15 and NCAPH2** — gave a mutant-specific IFN-γ response (tetramer+ 2.5% and 65.5%). **TPD52L2 S>L, though displayed, produced no detectable response:** display and recognition disagreed. |
| **What did the study establish about recognition/killing of the patient's own tumor, and at what level?** | T cells for MED15 and NCAPH2 were **activated** (4-1BB) on coculture with the patient's own 12T cells — a documented comparison against the tetramer-negative bulk (e.g. MFI 8824 vs 5086), not a bare number. A neoantigen-enriched TIL population killed autologous 12T better than controls. Killing was measured for the **mixed TIL group**, not per peptide; **NCAPH2 is the most abundant reactive member, which is an abundance statement, not a measured individual killing share.** All of this was on the 12T patient-derived cell line, not a fresh biopsy. |
| **Can every conclusion be traced — including "we don't know"?** | Yes. Every cell shows its **patient, specimen and source**; a shared candidate id never transfers evidence; rejected rows, conflicts and foreign groups are reported for reconciliation; a raw number is shown but not called recognition; and a missing measurement stays **unknown**. An uploaded second case (UP-1) demonstrates the honest, incomplete answer with no 12T carryover. |

*Retrospective reconstruction of published measurements. Research use only; not a treatment recommendation.
Kept separate from patient-level prediction accuracy.*
