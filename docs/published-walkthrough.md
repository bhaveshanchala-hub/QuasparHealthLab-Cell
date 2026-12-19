# Published experiment: talazoparib in two small cell lung cancer lines

The workspace's **Load published experiment** button opens a development study
Helios has already used (GDSC2 release 8.5) and walks a scientist through four
questions on the Results tab, with the two-cell comparison:

1. What was tested?
2. What happened?
3. What did Helios predict?
4. What might explain the difference?

Helios does not store or redistribute the measurements. A fresh clone shows the
study, its sources and an import button. Each user downloads Sanger's official
raw-data archive and selects it on the page. Helios checks the file's size and
SHA-256, extracts the 775 wells this experiment uses, and keeps them only in
that machine's workspace folder. Questions 2 to 4 appear after the import.

The reserved confirmation study (CTRP v2) is not opened. New uploads still
start in blinded mode. The published experiment is the only one that shows
outcomes and predictions together without unblinding, because its outcomes
were public before any prediction shown here was made.

## Data source and credit

Measurements: Genomics of Drug Sensitivity in Cancer (GDSC2), release 8.5,
Wellcome Sanger Institute. Credit: **Genome Research Limited**. Use is
governed by [Sanger's data usage policy](https://depmap.sanger.ac.uk/documentation/data-usage-policy/)
(Creative Commons Attribution-NonCommercial-NoDerivatives 4.0: content is
attributed to Genome Research Limited with a link to the source website, and
access is provided as is). Iorio et al., Cell 2016; Yang et al., Nucleic Acids
Res 2013. The page shows this credit and links the policy.

## Open it

```bash
python src/workspace.py serve
```

1. Open `http://127.0.0.1:8765/` and press **Load published experiment**.
   Question 1, the source links and the import box appear.
2. Download
   [`GDSC2_public_raw_data_27Oct23.csv.zip`](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_public_raw_data_27Oct23.csv.zip)
   from Sanger (122,676,850 bytes).
3. Choose that file in the import box. The page shows the SHA-256 it expects:
   `7bc484eb0e859d58bfca30f72121cd353b26d35b28d18549464d496f3fc1bfc6`.
   The file is sent only to the local server (127.0.0.1), checked, read once
   (about 7 seconds) and deleted from the work folder. Any other file is
   refused and nothing is kept.
4. The import writes two files to
   `.data-cache/workspace/published/qhl-published-example-1/`:
   `outcomes.csv` (the 775 readings) and `import.json` (a receipt). The
   extract must hash to the digest in the committed record, so the numbers on
   the page are the registered ones. Later loads use the local extract.

The same import from the command line:

```bash
python src/published_example.py import --archive PATH/TO/GDSC2_public_raw_data_27Oct23.csv.zip
```

**Load synthetic example** is a separate button. Its made-up values are never
mixed with this experiment.

A spoken three-minute script for showing it:
[published-walkthrough-script.md](published-walkthrough-script.md).

![The published experiment before import](images/published-walkthrough.png)

*A fresh clone: the study, its sources, the credit and the import box. No
reading is shown until the archive is imported on this machine.*

## How the example was chosen

The choice was made by a written rule and committed
([`experiments/published-example-1/selection.json`](../experiments/published-example-1/selection.json))
before any outcome, prediction or model error of the chosen pair was read. The
one thing already known was the aggregate biomarker check of equation search 1
(all lineages, all doses), which is listed in the file.

1. **Association.** From Helios's biomarker panel, keep associations with a
   numerical correlation between baseline mRNA and viability across a cell-line
   panel in the checked text, not flagged, with a compound active as supplied.
   Two pass: camptothecin–SLFN11 (B02) and talazoparib–SLFN11 (B05).
2. **Completeness.** Take the association with the most usable lines at one
   dose and lineage (outside PRISM, in a lineage the models know, on two or
   more plates). Talazoparib, lung, 10 nM: 85 lines, 12 usable (camptothecin:
   4).
3. **Dose.** The model-supported GDSC2 dose inside the range the source
   tested: 10 nM (Helios dose code 5).
4. **Cells.** Small cell lung cancer lines named in the source's cell-line
   table, outside PRISM, two or more plates at that dose, every gene of the E2
   model present: 7 lines.
5. **Pair.** Same plate layout, SLFN11 differing by at least 2.0 log2(TPM+1);
   most plates, then the largest contrast: **NCI-H1105** (SLFN11 6.36) and
   **NCI-H146** (0.29), five plates in all.

## The four answers

### 1. What was tested?

| | |
|---|---|
| Compound | talazoparib (BMN-673), PARP1/PARP2 inhibitor; structure from PRISM, InChIKey `HWGQMRYQVZSGDQ-HZPDHXFCSA-N`, [PubChem 135565082](https://pubchem.ncbi.nlm.nih.gov/compound/135565082) |
| Cell models | A = NCI-H1105 ([SIDM00652](https://cellmodelpassports.sanger.ac.uk/passports/SIDM00652), [CVCL_1455](https://www.cellosaurus.org/CVCL_1455)); B = NCI-H146 ([SIDM00698](https://cellmodelpassports.sanger.ac.uk/passports/SIDM00698), [CVCL_1473](https://www.cellosaurus.org/CVCL_1473)) |
| Tissue | lung, small cell lung cancer (both lines) |
| Concentration | 0.0100052698506632 µM as released (10 nM), the lowest of 7 doses (tag `L108-D7-S`) |
| Assay | CellTiter-Glo (ATP luminescence), 1536-well plates |
| Exposure | These plates record four days from treatment to readout. Sanger’s general GDSC2 protocol specifies 72 hours after dosing. The exact exposure for these plates is unresolved. Sources: the release's [data dictionary](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC_Raw_Data_Description.pdf) (`DURATION`: "Duration of the assay in days from cell line drug treatment to end point measurement", 4 on these plates) and Sanger's [GDSC2 protocol](https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/#GDSC2) ("cell viability is determined after 72 hours"). |
| Source | GDSC2 release 8.5, [raw data file](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_public_raw_data_27Oct23.csv.zip) and [data dictionary](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC_Raw_Data_Description.pdf); credit Genome Research Limited, [data usage policy](https://depmap.sanger.ac.uk/documentation/data-usage-policy/) |

The release also dates each plate twice: `DATE_CREATED` (seeded) and
`SCAN_DATE` (read), 4 days apart on all five plates. It does not give the
dosing date. External test 1 registered 96 h from the `DURATION` column; its
plan and results are unchanged.

Every well in the committed plate map names its source `BARCODE` and
`POSITION` (`notes` column), so a reader can find it in the release file. The
GDSC website (cancerrxgene.org) now answers *410 Gone* and points to Cell
Model Passports and the Sanger DepMap; the release file itself still
downloads.

### 2. What happened?

At 10 nM talazoparib, NCI-H146 wells gave 74% of the CellTiter-Glo signal of
their own plates' DMSO wells and NCI-H1105 wells gave 93%: the signal was 18.8
percentage points lower for NCI-H146.

CellTiter-Glo measures ATP by luminescence. A signal below that of the DMSO
wells is read as fewer metabolically active cells; it does not distinguish
slower growth from cell death.

The registered results (unchanged; equal to Helios's saved external-test labels):

| | % of DMSO signal | log2(signal / DMSO) |
|---|---:|---:|
| A NCI-H1105 (median of 3 plates) | 92.8 | −0.107 |
| B NCI-H146 (median of 2 plates) | 74.1 | −0.433 |
| **A − B** | **+18.8 points** | **+0.326** |

- **Controls.** Each plate holds one line. Its 126 DMSO wells (`NC-1`) set
  100% and its 28 media-only blanks (`B`) set 0%. Untreated wells (`NC-0`) are
  not used. This is Helios's registered GDSC2 rule from external test 1.
- **Replicates.** One talazoparib well per plate at this dose: three
  same-day plates for NCI-H1105, two plates from separate runs for NCI-H146.
  Median within a plate, then across plates.
- **Not collapsed.** The release gives every well's raw reading; GDSC's fitted
  IC50 and AUC are not used.
- **Raw readings are not compared across lines**: the lines were seeded at
  5,000 and 1,250 cells per well.
- **The plates overlap.** NCI-H1105 ranged 76–98% and NCI-H146 69–80%; 5 of 6
  plate pairs put NCI-H146 lower. After the import, the page lists each
  plate's reading, its DMSO and blank means and its normalized value.

### 3. What did Helios predict?

With the frozen research checkpoints (log2 fold change against vehicle, on
the scale of the PRISM five-day pooled assay they were fitted on):

| Model | Checkpoint | A NCI-H1105 | B NCI-H146 | A − B | Order |
|---|---|---:|---:|---:|---|
| E0 drug and dose | `qhl-hts002-equation-candidate-0.3.0-E0_dose_median` | −0.614 | −0.614 | 0 | same value: drug and dose only |
| E1 tissue | `…-0.3.0-E1_tissue` | −0.642 | −0.642 | 0 | same value: both lines are lung |
| E2 expression | `…-0.3.0-E2_expression` | −1.043 | −0.981 | −0.062 | **wrong**: predicted NCI-H1105 lower |
| Scaled E2 | `E2_scaled-gdsc2-dev-1` (λ 0.434) | −1.026 | −0.999 | −0.027 | **wrong**: predicted NCI-H1105 lower |
| Measured | | −0.107 | −0.433 | +0.326 | NCI-H146 lower |

- **E2.** E2 predicted the opposite order: a lower value for NCI-H1105
  (−1.043) than for NCI-H146 (−0.981). The measured signal was lower for
  NCI-H146, so E2's ordering of this pair is wrong. Scaled E2 multiplies the
  E2 difference by λ, so it is wrong as well.
- **E1.** E1 gives both lines −0.642 because they share the same tissue
  (lung): E1 uses only the drug, the dose and the tissue, so it cannot order
  two lines from one tissue.
- **E0** gives both lines −0.614 because it uses only the drug and the dose.
- **Reference group for scaled E2:** the two lines themselves (2 cell models,
  2 donors). That is usable but outside the evaluated domain (10 cell models
  from 10 donors), and the page says so.
- **Training:** talazoparib was in the PRISM training data of E0, E1 and E2.
  Neither line nor its donor was in PRISM training or holdout. Scaled E2's λ
  was fitted on all 466 GDSC2 development donors, these two included, and
  equation search 1 also used these measurements, so this is a development
  example, not a test.
- **Without the research weights** (a fresh clone): every row reads
  *unavailable*, the imported measurements stay, and the synthetic model is
  not used.

### 4. What might explain the difference?

The page reuses Helios's biomarker evidence panel (entry B05).

- **Published association:** higher SLFN11 mRNA, more sensitive to
  talazoparib. NCI-60: r = 0.62; 36 small cell lung cancer lines: r = 0.438
  (IC50 by CellTiter-Glo, 5 or 7 days). Murai et al., Oncotarget 2016
  ([PubMed 27708213](https://pubmed.ncbi.nlm.nih.gov/27708213/),
  [PMC5340226](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5340226/)).
- **The same paper, this pair (supplementary Table S3):** NCI-H1105 IC50
  6.54 nM, SLFN11 8.92 (Affymetrix log2); NCI-H146 IC50 12.07 nM, SLFN11 4.43.
  The source orders the pair as the association predicts.
- **This pair in GDSC2:** NCI-H1105 has higher SLFN11 (6.36 against 0.29
  log2(TPM+1), DepMap 24Q4), but NCI-H146 gave the lower signal. **The
  association does not explain this pair at this dose and exposure.** These
  plates record four days from treatment to readout. Sanger’s general GDSC2
  protocol specifies 72 hours after dosing. The exact exposure for these
  plates is unresolved. The paper used 5 or 7 days, and the plates overlap;
  nothing here tests why the results differ.
- **A feature the model used is not the same thing:** SLFN11 is not one of the
  200 genes in E2 for talazoparib. E2's predicted difference (−0.062) is a sum
  of small per-gene terms; the largest are ZIC3 +0.013, CCDC8 −0.008 and DUSP26
  +0.006.
- **Across all lineages** (459 lines at 10 µM), the measured correlation with
  SLFN11 is ρ = −0.49 and E2's is ρ = −0.24 (equation search 1 check): the
  association holds in aggregate even though it fails for this pair.

## Verification

```bash
python src/published_example.py check
```

| Step | Compares | Needs |
|---|---|---|
| 1 | The repository holds no reading (no extract, no reading column, no reading in the record); a fresh session shows the study, its links, the credit and the import step, and no outcome | repository only |
| 2 | Imports the archive (size and SHA-256), then reads it again independently (a full `csv.DictReader` pass) and compares all 775 wells: source = local extract = page. Recomputes both lines and the signed difference A − B from the source values and compares them with the page and the registered values | the archive in `.data-cache/studies/gdsc/downloads/GDSC_release8.5/` (or `--archive FILE`) |
| 3 | The registered per-cell values against Helios's saved external-test labels | `.data-cache/external-test-1` |
| 4 | Page predictions = `python src/workspace.py published` = committed external-test predictions; gene terms add to the E2 difference | frozen checkpoints and step 2 |

On a fresh clone steps 2–4 report *not run*; step 1 still passes.

`node tests/published_walkthrough.mjs` checks the page in Chromium before the
import: the study, the 12 source links, the exposure statement with its two
sources, the credit and policy link, the expected SHA-256, the plate layout
without readings, and that a wrong file is refused. Add `--archive FILE` to
import the archive through the page's file picker and compare every number on
screen with the registered values and the command line, and `--models frozen`
to include predictions.

`python tests/test_published_example.py` runs the same import path on a small
synthetic archive in the GDSC2 raw format, written by the test itself: every
refusal (size, checksum, tag, cell line, dose, missing plate, missing or
edited reading), the extract, the page numbers against an independent
recompute, and the wording of each statement.

## What is in the repository

[`examples/published/gdsc2-talazoparib-sclc-1/`](../examples/published/gdsc2-talazoparib-sclc-1):

- `experiment.json`: source links, the archive's size and SHA-256, the credit
  and policy, plate metadata (barcode, scan, dates, seeding density), the
  registered rule and per-cell results, and the SHA-256 of the extract. No
  reading.
- `talazoparib.smi`, `samples.csv` (coded donor IDs, public identifiers, no
  expression) and `plate-map.csv` (the talazoparib well and every DMSO and
  blank well of the five plates, each with its source `POSITION` and `TAG`; no
  reading).

Pretreatment expression is read from the local DepMap cache when present and
is not committed. Before this change, commit `58cc955` of this branch also
held the 775 readings (`outcomes.csv`) and a table of them in this page; the
current tree does not.

## Limits

- One pair, one dose, one exposure. It shows how to read a comparison; it
  says nothing about how often Helios orders pairs correctly.
- The measured difference is small next to plate-to-plate spread.
- Predictions are on the PRISM five-day scale; the measurements are GDSC2
  CellTiter-Glo with the exposure stated above. Compare orderings, not
  magnitudes.
- Research use only. No treatment recommendations.
