# Display vs recognition — a published case (`display-recognition-1`)

For one published tumor case this feature answers a single question and shows the evidence behind every
cell: **for this patient's tumor, which altered genes were _expressed_, which corresponding peptides were
actually _displayed_ on HLA, and did the patient's own T cells _recognize_ (and kill) the tumor?**
Display and recognition can disagree — a peptide can sit on HLA and still draw no detectable T-cell
response — so the two are shown in separate columns and never collapsed into one another.

It is a **retrospective reconstruction of published measurements**, not a treatment recommendation and not
a patient-level prediction. The bundled case is **12T** from Kalaora et al. 2018, *Combined Analysis of
Antigen Presentation and T-cell Recognition Reveals Restricted Immune Responses in Melanoma*, Cancer
Discovery 8(11):1366–1375 — [DOI 10.1158/2159-8290.CD-17-1418](https://doi.org/10.1158/2159-8290.CD-17-1418)
(PMID 30209080, PMC6453138). `12T` is a published cell-line code; the gene names, amino-acid changes and
assay results are the paper's own public values, attributed to **PubMed**. No patient is re-identified.

- **Code:** `src/helios_display_recognition.py` (loader + `(patient, candidate_id)` matcher, five cell
  builders, matrix, reference verification, three ablations, product payload, CLI). Pure stdlib.
- **Artifacts (in Git):** `experiments/display-recognition-1/examples/{rna,display,tcell}.json` (the three
  separable inputs) and `experiments/display-recognition-1/reference-table.json` (the hand-made ground
  truth).
- **Workspace:** the **Biology** tab in `src/workspace.py` / `src/workspace.html`
  (`GET /api/helios/display-recognition`), under the heading *Display vs recognition — a published case*.
- **Tests:** `tests/test_display_recognition.py` (12 tests), wired into `.github/workflows/unit-tests.yml`.

> Restricted/licensed source files (e.g. the publisher's Supplementary Tables with exact peptide sequences
> and per-gene RNA values) are **kept local and never committed.** The committed example files carry only
> the coded gene/change identifiers and the boolean/scalar assay outcomes needed to reconstruct the matrix.

---

## 1. Run it

CPU-only, stdlib, no network. From a clean checkout:

```bash
python src/helios_display_recognition.py show      # bundled 12T matrix (CLI table)
python src/helios_display_recognition.py verify    # matrix vs the hand-made reference table
python src/helios_display_recognition.py ablate    # three ablations each withdraw one unsupported claim
python tests/test_display_recognition.py           # 12 regression tests
```

**Local import** — the three inputs are accepted **separately**, so an RNA-only upload still produces a
useful partial report. Run the importer with `-I` (the input files are treated as untrusted data):

```bash
# full case (all three inputs), matched to coded patient 12 / specimen 12T:
python -I src/helios_display_recognition.py import \
  --rna     experiments/display-recognition-1/examples/rna.json \
  --display experiments/display-recognition-1/examples/display.json \
  --tcell   experiments/display-recognition-1/examples/tcell.json \
  --patient 12 --specimen 12T

# RNA-only -> partial report: RNA detected, every other column "unknown" (nothing invented):
python -I src/helios_display_recognition.py import \
  --rna experiments/display-recognition-1/examples/rna.json --patient 12 --specimen 12T
```

Records are joined by **coded patient + the authors' candidate identifier** (gene + amino-acid change), and
the specimen is tracked. A record whose patient or specimen does not match is **dropped, not merged** —
that is how a mismatched id withdraws the claims that depended on it. An original biopsy and a
patient-derived cell line are kept distinct (12T is a patient-derived cell line, established in 2006, not a
fresh biopsy).

---

## 2. The matrix: one row per candidate, five evidence columns

Each row is one published neoantigen candidate; each cell shows the **result**, **what was tested**, and the
**exact figure / table row / accession**, plus a three-state marker:

- **detected** — measured and positive;
- **tested — not detected** — the assay was run and was negative (distinct from "unknown");
- **unknown** — not tested, or not provided;
- plus **predicted** (a binding prediction, explicitly labelled, never a measurement) and **group-level**
  (a killing result measured for a mixed T-cell population, shown once at group level).

| column | what it reports | source for 12T |
|---|---|---|
| **RNA evidence** | whole-gene expression (altered-copy expression is **not** claimed) | Supp Table S15 / Fig S12 |
| **Measured HLA display** | peptide identified in the tumor's HLA peptidome by LC-MS/MS | HLA peptidomics |
| **Peptide-specific T-cell response** | IFN-γ to the mutant peptide (mutant vs WT), with tetramer where available | Fig 3A / S11, Fig 3D |
| **Recognition of own tumor** | 4-1BB activation on coculture with the patient's own tumor cells | Fig 3E |
| **Tumor-cell killing** | fluorescence-based killing of autologous tumor (a **group-level** readout) | Fig 3C |

For 12T the reconstruction reproduces the paper's finding exactly:

| candidate | RNA | HLA display | peptide T-cell | recognition of own tumor | killing |
|---|---|---|---|---|---|
| **MED15 P>S** | detected (whole-gene) | **detected** | **detected** (2.5% tetramer+) | detected (4-1BB MFI 8824) | group-level |
| **NCAPH2 S>Y** | detected (whole-gene) | **detected** | **detected** (65.5% tetramer+) | detected (4-1BB MFI 9782) | group-level (**dominant**) |
| **TPD52L2 S>L** | detected (whole-gene) | **detected** | **tested — not detected** | unknown | unknown |

**TPD52L2 S>L is the teaching case:** it was *displayed* on HLA, yet the mutant peptide drew **no detectable
IFN-γ response**, so recognition and killing of the patient's own tumor are left **unknown** — the feature
never upgrades "displayed" into "recognized."

**Group-level killing** is shown once, in a card beneath the table: the neoantigen-enriched TIL population
killed autologous 12T better than bulk or neoantigen-negative TILs (Fig 3C); the abstract reports that two
neoantigen-specific clonotypes killed ~90% of autologous cells, with NCAPH2 the dominant contributor. It is
attributed to an individual candidate (NCAPH2, as dominant member) only because the study supports that;
TPD52L2, outside the enriched group, gets no individual killing claim.

---

## 3. Verification against a hand-made reference table

`reference-table.json` was built by hand from the publication for **all three** 12T candidates, including
the displayed-but-unreactive one. `verify` compares the assembled matrix to it cell by cell and on two
headlines (which candidates were displayed; which elicited a peptide response):

```
$ python src/helios_display_recognition.py verify
  ... 15/15 cells agree ...
  ok headline:displayed          ref=['MED15_P>S','NCAPH2_S>Y','TPD52L2_S>L'] matrix=[...]
  ok headline:peptide_reactive   ref=['MED15_P>S','NCAPH2_S>Y']               matrix=[...]
  Matrix agrees with the hand-made reference table on every cell and headline.
```

**Ablations** — each removes one kind of evidence and checks that *exactly* the unsupported claim is
withdrawn, nothing more (`python src/helios_display_recognition.py ablate` → `all_ok: true`):

1. **Remove the HLA-display input** → every "Measured HLA display" cell becomes **unknown**; RNA and
   T-cell columns are unaffected.
2. **Substitute a peptide-only assay for the tumor assay** (drop the autologous 4-1BB readout) →
   "Recognition of own tumor" falls back to **unknown** (peptide reactivity alone does not establish
   autologous-tumor recognition), while peptide reactivity itself is unchanged.
3. **Mismatched patient id on the display input** → all three display records are **dropped** (not merged),
   display becomes **unknown**, and the correctly-matched RNA/T-cell evidence stays intact.

**Two logic fixes verified by the test suite:**

- **Two binary positives are not an "increase."** In the biology classifier (`helios_biology.py`), a
  response positive both before and after vaccination is now `pre_existing` unless a **magnitude rise was
  actually measured** (`increase_measured`, or numeric pre/post levels with post > pre), in which case it is
  `pre_existing_then_increase`. Two bare positives no longer fabricate an increase.
- **A negative peptide test is never described as reactive.** `peptide_response_state` maps every negative
  result (`tested_negative` / `negative` / `not_detected`) to **tested — not detected**; only an explicit
  positive maps to reactive. This is what keeps TPD52L2 from being mislabelled.

---

## 4. Browser walkthrough

Start the workspace and open the **Biology** tab:

```bash
python src/workspace.py           # serves the research workspace on http://127.0.0.1:8124
```

1. Click the **Biology** tab. Scroll to the heading **"Display vs recognition — a published case"**
   (marked *retrospective reconstruction*). The intro names the three-state legend.
2. Click **"Load published case (12T — Kalaora 2018)."** The page calls
   `GET /api/helios/display-recognition` (the server supplies the matrix, including the DOI link — no
   external URL is hard-coded in the page, which the locality test enforces).
3. A green banner reads **"Verified against the hand-made reference table"** and links the citation to
   [doi.org/10.1158/2159-8290.CD-17-1418](https://doi.org/10.1158/2159-8290.CD-17-1418).
4. The five-column table renders one row per candidate. Each cell shows the result, what was tested, and
   the exact figure/table/accession. **MED15** and **NCAPH2** are detected across the board; **TPD52L2** is
   green for RNA and HLA display, red for the peptide test, and grey (unknown) for recognition and killing.
5. Below the table, the **group-level killing** card names the neoantigen-enriched TIL population and its
   dominant member (NCAPH2); a notes list restates the whole-gene vs altered-copy, specimen, group-killing,
   and display-vs-recognition caveats.

![Display-vs-recognition matrix for case 12T](images/display-recognition-12t.png)

---

## 5. Test results

```
$ python tests/test_display_recognition.py
- test_matrix_agrees_with_reference_table ....... ok (15/15 cells + 2 headlines)
- test_teaching_case_displayed_but_not_recognized ok (TPD52L2 displayed, recognition/killing unknown)
- test_rna_reports_whole_gene_not_altered_copy .. ok
- test_killing_is_group_level_not_invented ...... ok (dominant=NCAPH2; non-member unattributed)
- test_ablation_remove_display .................. ok
- test_ablation_peptide_only_for_tumor .......... ok
- test_ablation_mismatched_patient .............. ok (3 display records dropped)
- test_run_ablations_all_ok ..................... ok
- test_rna_only_partial_report .................. ok (RNA detected, all else unknown)
- test_negative_peptide_is_never_reactive ....... ok
- test_two_binary_positives_are_not_an_increase . ok
- test_product_payload_shape .................... ok
All 12 display_recognition tests passed.
```

The workspace locality suite (`tests/test_workspace.py`, 57 tests) and the biology suite
(`tests/test_helios_biology.py`, 8 tests) remain green. CI runs the test file plus `verify` and `ablate`.

---

## Answer for a researcher

| Question | 12T (Kalaora et al. 2018) |
|---|---|
| **What did 12T display?** | Three mutant neoantigens were identified on HLA-I by peptidomics: **MED15 P>S, NCAPH2 S>Y, and TPD52L2 S>L.** Their genes were expressed at the whole-gene level (altered-copy expression was not separately measured). |
| **Which peptides elicited a detectable T-cell response?** | **Two of the three — MED15 and NCAPH2** — gave a mutant-specific IFN-γ response (tetramer+ 2.5% and 65.5%). **TPD52L2 S>L, though displayed, produced no detectable response:** display and recognition disagreed. |
| **What did the study establish about recognition/killing of the patient's own tumor, and at what level?** | T cells for MED15 and NCAPH2 were activated (4-1BB) on coculture with the patient's own 12T cells, and a neoantigen-enriched TIL population killed autologous 12T better than controls. Killing was measured for the **mixed TIL group**, not per peptide; the paper attributes the dominant contribution to **NCAPH2**. All of this was on the 12T patient-derived cell line, not a fresh biopsy. |

*Retrospective reconstruction of published measurements. Research use only; not a treatment recommendation.
Kept separate from patient-level prediction accuracy.*
