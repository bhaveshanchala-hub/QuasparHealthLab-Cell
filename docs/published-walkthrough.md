# Published experiment: talazoparib in two small cell lung cancer lines

The workspace's **Load published experiment** button opens real, public
measurements from a development study QHL has already used (GDSC2 release
8.5) and walks a scientist through four questions on the Results tab, with the
two-cell comparison:

1. What was tested?
2. What happened?
3. What did QHL predict?
4. What might explain the difference?

The reserved confirmation study (CTRP v2) is not opened. New uploads still
start in blinded mode; the published experiment is the only one that shows
outcomes and predictions together without unblinding, because its outcomes
were public before any prediction shown here was made.

```bash
python src/workspace.py serve
```

Open `http://127.0.0.1:8765/` and press **Load published experiment**.
**Load synthetic example** is a separate button; its made-up values are never
mixed with this experiment.

A spoken three-minute script for showing it:
[published-walkthrough-script.md](published-walkthrough-script.md).

![The published experiment on the Results tab](images/published-walkthrough.png)

*The four questions with the frozen research checkpoints installed. On a
fresh clone question 3 reads "unavailable" and everything else is the same.*

## How the example was chosen

The choice was made by a written rule and committed
([`experiments/published-example-1/selection.json`](../experiments/published-example-1/selection.json))
before any outcome, prediction or model error of the chosen pair was read. The
one thing already known was the aggregate biomarker check of equation search 1
(all lineages, all doses), which is listed in the file.

1. **Association.** From QHL's biomarker panel, keep associations with a
   numerical correlation between baseline mRNA and viability across a cell-line
   panel in the checked text, not flagged, with a compound active as supplied.
   Two pass: camptothecin–SLFN11 (B02) and talazoparib–SLFN11 (B05).
2. **Completeness.** Take the association with the most usable lines at one
   dose and lineage (outside PRISM, in a lineage the models know, on two or
   more plates). Talazoparib, lung, 10 nM: 85 lines, 12 usable (camptothecin:
   4).
3. **Dose.** The model-supported GDSC2 dose inside the range the source
   tested: 10 nM (QHL dose code 5).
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
| Tissue | lung, small cell lung cancer |
| Concentration | 0.0100052698506632 µM as released (10 nM), the lowest of 7 doses (tag `L108-D7-S`) |
| Assay | CellTiter-Glo (ATP luminescence), 1536-well plates |
| Exposure | 4 days (the release's `DURATION` column) |
| Source | GDSC2 release 8.5, [raw data file](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_public_raw_data_27Oct23.csv.zip) and [data dictionary](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC_Raw_Data_Description.pdf); Iorio et al., Cell 2016; Yang et al., Nucleic Acids Res 2013 |

Every committed well names its source `BARCODE` and `POSITION` (plate map
`notes` column), so a reader can find it in the release file. The GDSC website
(cancerrxgene.org) now answers *410 Gone* and points to Cell Model Passports
and the Sanger DepMap; the release file itself still downloads.

### 2. What happened?

At 10 nM talazoparib for 4 days, NCI-H146 kept 74% of its DMSO-control signal
and NCI-H1105 kept 93%, so NCI-H146 was inhibited more, by 18.8 percentage
points.

| Cell | Plate | Talazoparib well (raw) | DMSO mean (126 wells) | Blank mean (28 wells) | % of DMSO | log2 |
|---|---|---:|---:|---:|---:|---:|
| A NCI-H1105 | 54357 | 40,329 | 52,530.3 | 1,877.6 | 75.9 | −0.398 |
| A NCI-H1105 | 54358 | 52,470 | 56,384.0 | 1,653.8 | 92.8 | −0.107 |
| A NCI-H1105 | 54359 | 59,640 | 60,915.7 | 1,780.6 | 97.8 | −0.031 |
| B NCI-H146 | 44226 | 20,258 | 25,166.6 | 569.7 | 80.0 | −0.321 |
| B NCI-H146 | 45340 | 16,531 | 23,853.6 | 550.2 | 68.6 | −0.544 |

| | % of DMSO | log2(viability / DMSO) |
|---|---:|---:|
| A NCI-H1105 (median of 3 plates) | 92.8 | −0.107 |
| B NCI-H146 (median of 2 plates) | 74.1 | −0.433 |
| **A − B** | **+18.8 points** | **+0.326** |

- **Controls.** Each plate holds one line. Its 126 DMSO wells (`NC-1`) set
  100% and its 28 media-only blanks (`B`) set 0%. Untreated wells (`NC-0`) are
  not used. This is QHL's registered GDSC2 rule from external test 1.
- **Replicates.** One talazoparib well per plate at this dose: three
  same-day plates for NCI-H1105, two plates from separate runs for NCI-H146.
  Median within a plate, then across plates.
- **Not collapsed.** The release gives every well's raw reading; GDSC's fitted
  IC50 and AUC are not used.
- **Raw readings are not compared across lines**: the lines were seeded at
  5,000 and 1,250 cells per well.
- **The plates overlap.** NCI-H1105 ranged 76–98% and NCI-H146 69–80%; 5 of 6
  plate pairs put NCI-H146 lower.

### 3. What did QHL predict?

With the frozen research checkpoints (log2 fold change against vehicle, on
the scale of the PRISM five-day pooled assay they were fitted on):

| Model | Checkpoint | A NCI-H1105 | B NCI-H146 | A − B | Order |
|---|---|---:|---:|---:|---|
| E0 drug and dose | `qhl-hts002-equation-candidate-0.3.0-E0_dose_median` | −0.614 | −0.614 | 0 | no cell term |
| E1 tissue | `…-0.3.0-E1_tissue` | −0.642 | −0.642 | 0 | no cell term |
| E2 expression | `…-0.3.0-E2_expression` | −1.043 | −0.981 | −0.062 | **wrong** |
| Scaled E2 | `E2_scaled-gdsc2-dev-1` (λ 0.434) | −1.026 | −0.999 | −0.027 | **wrong** |
| Measured | | −0.107 | −0.433 | +0.326 | |

- **Reference group for scaled E2:** the two lines themselves (2 cell models,
  2 donors). That is usable but outside the evaluated domain (10 cell models
  from 10 donors), and the page says so.
- **Training:** talazoparib was in the PRISM training data of E0, E1 and E2.
  Neither line nor its donor was in PRISM training or holdout. Scaled E2's λ
  was fitted on all 466 GDSC2 development donors, these two included, and
  equation search 1 also used these measurements, so this is a development
  example, not a test.
- **Without the research weights** (a fresh clone): every row reads
  *unavailable*, the measurements stay, and the synthetic model is not used.

### 4. What might explain the difference?

The page reuses QHL's biomarker evidence panel (entry B05).

- **Published association:** higher SLFN11 mRNA, more sensitive to
  talazoparib. NCI-60: r = 0.62; 36 small cell lung cancer lines: r = 0.438
  (IC50 by CellTiter-Glo, 5 or 7 days). Murai et al., Oncotarget 2016
  ([PubMed 27708213](https://pubmed.ncbi.nlm.nih.gov/27708213/),
  [PMC5340226](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5340226/)).
- **The same paper, this pair (supplementary Table S3):** NCI-H1105 IC50
  6.54 nM, SLFN11 8.92 (Affymetrix log2); NCI-H146 IC50 12.07 nM, SLFN11 4.43.
  The source orders the pair as the association predicts.
- **This pair in GDSC2:** NCI-H1105 has higher SLFN11 (6.36 against 0.29
  log2(TPM+1), DepMap 24Q4) but NCI-H146 was inhibited more. **The association
  does not explain this pair at this dose and exposure.** Exposure differs (4
  days against 5 or 7), and the plates overlap; nothing here tests why.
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
| 1 | Committed readings → the numbers above, two ways (independent arithmetic and the workspace with no weights) | repository only |
| 2 | Committed wells against the GDSC2 8.5 release file (SHA-256 and all 775 wells) | the release file in `.data-cache` |
| 3 | The pair's labels against QHL's saved external-test labels | `.data-cache/external-test-1` |
| 4 | Page predictions = `python src/workspace.py published` = committed external-test predictions; gene terms add to the E2 difference | frozen checkpoints |

On a machine without the data cache, steps 2–4 report *not run*; step 1
still passes. `node tests/published_walkthrough.mjs` reads every number off
the page in Chromium and compares it with `experiment.json` and the command
line; add `--models frozen` to include predictions.

## What is in the repository

[`examples/published/gdsc2-talazoparib-sclc-1/`](../examples/published/gdsc2-talazoparib-sclc-1):
`experiment.json` (source links, checksums, expected values, published
measurements), `talazoparib.smi`, `samples.csv` (coded donor IDs, no
expression), `plate-map.csv` and `outcomes.csv`: 775 wells (the 5 talazoparib
wells and every DMSO and blank well of the same five plates). Pretreatment
expression is read from the local DepMap cache when present and is not
committed.

These are public GDSC2 values, redistributed in small part so the
measurements are visible on a fresh install. The GDSC terms page could not be
opened from the environment that wrote this file; check the current terms
before reusing the values outside QHL.

## Limits

- One pair, one dose, one exposure. It shows how to read a comparison; it
  says nothing about how often QHL orders pairs correctly.
- The measured difference is small next to plate-to-plate spread.
- Predictions are on the PRISM five-day scale; measurements are GDSC2 four-day
  CellTiter-Glo. Compare orderings, not magnitudes.
- Research use only. No treatment recommendations.
