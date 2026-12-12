# Gene response: which genes changed in which tumor cells after an intervention

The first Helios Lab view in the experiment workspace, and the study behind
its public example (`helios-response-1`). Research use only. Nothing here is a
treatment recommendation.

**Question.** For this patient, which genes changed in which tumor cells after
vaccination, and could the change have been anticipated from baseline?

**Answer so far.**

- The screen shows measured values only: one patient's baseline and follow-up
  value for a gene in a cell population, or the same for every patient.
- On the public study, 6 patients give a usable pair in mature B tumor cells
  and 7 in all tumor-clone cells, out of 8 with both time points.
- The published IGF1 rise in plasma-like tumor cells did not reproduce with
  the cell groups that can be rebuilt from the public files.
- A personal predictor using baseline RNA lost to predicting zero change, so
  the screen makes no prediction.

The one-page results table is
[`experiments/helios-response-1/results.md`](../experiments/helios-response-1/results.md).

## The screen

Start the workspace and open the **6 · Gene response** tab.

```bash
python src/workspace.py serve
```

**Load public example** fills the tab with the GSE243545 aggregates described
below. To use your own data, upload three files. They are read on this machine,
stored in the session's upload folder, and never sent anywhere. Uploading fits
nothing.

| File | Rows | Columns |
| --- | --- | --- |
| Sample manifest | one per patient, time point and cell population | `measurement_id`, `patient_id`, `intervention`, `time_point`, `baseline` (yes or no), `cell_population`, `cells`, `unit`; optional `sample_id`, `sample_cells`, `source` |
| Gene expression | one per gene | the gene, then one column per `measurement_id` |
| Candidates (optional) | up to ten, one per candidate the lab is considering or has given | `candidate_id`, `intervention`, `source_gene_or_alteration`; optional `patient_id`, `status`, `administration_source`, `recognition_assay`, `recognition_result`, `recognition_source` |

The files in `examples/gene-response/gse243545/` show the format.

### Candidate status

Each candidate has one of three statuses, read from the `status` column.

| Status | Meaning | `administration_source` |
| --- | --- | --- |
| `proposed` | the lab is considering the candidate; the file does not document that it was given | must be empty |
| `documented as administered` | a named record documents that the candidate was given | required; shown on the page as the source |
| `unknown` | the file does not say whether the candidate was given | must be empty |

- A file with no `status` column, or an empty status cell, loads as
  `unknown`. Files written before statuses existed still load.
- Any other status word is refused, and so is a documented administration
  without a source.
- Helios never infers administration from how many rows a file has. One row
  is not "the candidate that was delivered", and several rows are not "given
  together".
- List each candidate under the manifest intervention it is proposed for or
  was administered with. Leave `patient_id` empty for a candidate that
  applies to every patient.

Upload rules:

- Identifiers must be coded (letters, digits, `.`, `_`, `-`). A column that is
  not in the table above is refused, so names, dates and record numbers cannot
  ride along. A time point that looks like a calendar date is refused; use a
  relative label such as `week 12`.
- One unit per upload, named in the manifest. The screen subtracts values; it
  does not convert them.
- A refused file is not kept.

Then choose a patient, intervention, follow-up time point, cell population and
gene, and switch between **This patient** and **All patients**.

What the screen shows:

- **Paired dots.** Baseline (open) and follow-up (filled) on one axis in the
  upload's unit, with the signed change (follow-up minus baseline) at the end
  of the row. The table under the chart holds the same values, the cell count
  behind each, and the sample and source of each.
- **Missing follow-up.** A patient with a baseline row and no follow-up row
  still shows the measured baseline. The follow-up is labelled "follow-up
  unavailable" and no change is given.
- **Few cells.** A value pooled from fewer than 25 cells is shown and flagged.
  A population with no cells shows no value.
- **Composition, apart from RNA.** A second table gives the population's share
  of the sample's cells at each time point. It is counted from `cells` and
  `sample_cells`, never from RNA. A gene can look changed across a mixed group
  of cells only because the mix changed.
- **All patients.** One row per patient and a count of how many went up and
  down. No test is run.
- **Candidates.** Each candidate's source gene or tumor alteration, its
  status, the source of a documented administration, and any
  immune-recognition result the lab supplied. What the RNA observation is
  attached to follows from the recorded statuses alone:

  | Recorded for the patient and intervention | RNA observation attached to |
  | --- | --- |
  | only proposed or unknown candidates | the intervention; no candidate |
  | one documented as administered, none unknown | that one candidate |
  | one documented as administered, others unknown | the intervention; Helios cannot tell whether it was given alone |
  | several documented as administered | the regimen as a whole; no single candidate |
  | any, with no follow-up measurement | nothing yet |
  | the view covers all patients | the intervention as a whole |

- **Observed gene change, by documented administration.** One row per
  patient with a documented administration: the candidate or the regimen,
  the source of each administration record, and the baseline value,
  follow-up value and signed change of the chosen gene. Candidates
  documented as administered together are one row, the regimen as a whole.
  Choosing another gene shows its change for the same regimen.
- **No prediction.** The view says so and reports the held-out test below.

The same view from the command line (with no files, the public example):

```bash
python src/gene_response.py view --patient LPL-001 --population "tumor mature B" --gene FOS
```

```bash
python src/gene_response.py view MANIFEST.csv EXPRESSION.csv --candidates CANDIDATES.csv --patient P01 --gene GENE1 --scope all
```

## The public example: GSE243545

Szymura et al., Nat Commun 2024;15:6874 (PMID 39128904, trial NCT01209871):
nine patients with lymphoplasmacytic lymphoma, bone marrow single-cell RNA and
receptor sequencing before and after an idiotype DNA vaccine. Each patient
received one candidate, their own tumor idiotype. The example's candidate
file records all nine as documented as administered, with the paper's
abstract as the source ("nine asymptomatic patients treated"); the paper
reports this for the cohort, not per patient.

### Labels, checked against GEO and the paper

- **Patient and time point.** 16 expression files. The GEO record's patient
  and treatment fields match the file name for all 16.
- **Pairs at the sample level: 8 of 9 patients.** Seven have separate files
  for each time point. LPL-006 has baseline only.
- **LPL-008** has both time points in one file. The authors' hashtag labels
  (Hashtag_1 before, Hashtag_2 after) separate 805 baseline and 866 follow-up
  cells; 61 carry both tags and 353 neither, and are left out.
- **Malignant cells.** The authors' evidence is the B-cell receptor of the
  tumor idiotype. Their idiotype sequences are not public, so the tumor clone
  here is each patient's most frequent productive heavy chain. It is the same
  heavy chain before and after in all seven patients sequenced separately at
  both time points.
- **Cell populations.** The authors' cluster labels are not public. Plasma-like
  and mature B are set by marker-gene scores fixed before any before/after
  comparison. They are not the authors' clusters.

Disagreements and gaps:

- **LPL-002.** The heavy chain printed as the vaccine target in Supplementary
  Fig. S2E is carried by 26 baseline and 73 follow-up receptor cells. The most
  frequent clone in GEO is a different one (400 and 322 receptor cells). The analysis
  uses the most frequent clone; using the printed one gives the same IGF1
  verdict.
- **LPL-008.** Only 8 baseline and 10 follow-up cells carry the tumor clone,
  so this patient gives no usable tumor pair.
- **Receptor capture.** In some samples many B-like cells have no receptor
  sequence (1,098 in the LPL-002 follow-up, 1,105 in the LPL-007 follow-up), so
  tumor-cell counts and shares depend on receptor capture.
- **GEO.** GSM8337942 is titled LPL6_Post_BCR; its files are named Pre6.
- 39,132 cells pass the quality filter with a time point; the paper reports
  36,777.

**Pairs reconstructed** (at least 25 cells in each baseline half and at
follow-up):

| Tumor population | Pairs | Patients |
| --- | --- | --- |
| Mature B | 6 | LPL-001, 002, 003, 005, 007, 009 |
| All tumor-clone cells | 7 | the same and LPL-004 |
| Plasma-like | 1 | LPL-003 |

### IGF1: a reproduction of a published result

This result was known beforehand, so it is a reproduction, not a test. The
paper reports IGF1 increased after vaccine in plasma cell-like tumor clusters
5 and 10 (cluster 10 P = 0.018) and not in B-cell clusters 0, 1 and 2. It
publishes a dot plot and no numeric value.

| Tumor population | Before | After | Rank-sum p |
| --- | --- | --- | --- |
| Plasma-like | 37.6% expressing (70 of 186 cells) | 31.2% (139 of 445) | 0.38 |
| Mature B | 1.6% (30 of 1,849) | 2.9% (39 of 1,326) | 0.011 |
| All tumor-clone cells | 5.2% (129 of 2,484) | 8.3% (222 of 2,680) | < 0.0001 |

- **Verdict by the rule set beforehand:** `not_reproduced_mature_b_differs`.
- **Agrees:** IGF1 is expressed mostly in plasma-like tumor cells and hardly
  in mature B tumor cells.
- **Disagrees:** no rise inside plasma-like cells. Per patient, the share
  expressing fell in LPL-003 (47.0% to 30.5%) and LPL-005 (63.9% to 50.6%) and
  rose in LPL-007 (3.6% to 6.3%).
- **Composition.** Plasma-like cells are 7.5% of tumor-clone cells before and
  16.6% after. With each population's baseline share expressing IGF1 and the
  follow-up mix, 9.2% of tumor-clone cells would express IGF1; 8.3% do. The
  rise across all tumor-clone cells is accounted for by the change in mix. A
  cluster of plasma-like cells that gained members would show the same thing.
  That is a possible reading of the published figure, not something these data
  can settle.
- **Other label settings.** A looser margin, requiring heavy and light chain,
  and the printed LPL-002 clone give the same verdict. A stricter margin gives
  `not_reproduced_in_plasma_like` (mature B 1.1% to 1.6%, p = 0.27).

### Held-out test: can baseline RNA predict a patient's change?

Exploratory: at most eight pairs from one cohort, one vaccine, no control arm.

Recorded before any follow-up value was compared with baseline
(`plan.json`, `labels.json`, `rehearsal.json`, `freeze.json`, commit
`2ba19b1`):

- **Normalization.** log2(1 + counts per 10,000), counts pooled over the
  population's cells.
- **Eligible genes.** At least 10 UMIs in the baseline of every evaluable
  patient; mitochondrial and population-marker genes excluded.
- **Minimum evidence.** 25 cells in each of two random halves of the baseline
  and at follow-up; at least 4 patients.
- **Split.** Leave one whole patient out. The held-out patient's follow-up is
  used for nothing but scoring. The predictor sees one half of the baseline;
  the measured change is follow-up minus the other half.
- **Predictors, on identical rows.** Zero change; the other patients' mean
  change for the gene; a personal predictor (that mean plus one slope times
  the patient's baseline deviation, the slope fitted on the other patients).
- **Scoring.** Mean absolute error per patient, every patient counted once.
  Direction accuracy on genes whose change exceeds the patient's noise
  threshold (the larger of 0.5 log2 and the 95th percentile of the difference
  between baseline halves). Coverage is the share of those genes for which a
  predictor calls a direction.
- **Rehearsal.** The whole test on baseline cells only, where nothing changed,
  found zero change best, as it should.

Result (`prediction-result.json`, `prediction-patients.csv`):

| Test | Zero change | Other patients' mean | Personal | Personal minus zero (95% interval) |
| --- | --- | --- | --- | --- |
| Mature B tumor cells, 6 patients, 1,740 genes | 0.183 | 0.211 | 0.218 | +0.035 (0.019 to 0.047) |
| All tumor-clone cells, 7 patients, 2,359 genes | 0.203 | 0.223 | 0.234 | +0.032 (0.017 to 0.047) |

Mean absolute error in log2 units; lower is better.

- **Predicting zero change won both tests.** The personal predictor had the
  lower error in 1 of 6 patients (LPL-001) and 0 of 7.
- **Against the other patients' mean** the personal predictor was no better:
  +0.008 (−0.003 to 0.017) and +0.011 (0.001 to 0.021).
- **Direction.** On genes above the noise threshold the personal predictor
  was right for 57.6% (coverage 66.4%) in mature B cells and 63.2% (69.1%) in
  all tumor-clone cells. The other patients' mean was right for 47.0% (56.2%)
  and 61.4% (69.0%). Zero change calls no direction.
- **Coverage of patients.** 6 and 7 of the 8 with both time points.
- Few genes clear the noise threshold in most patients (5 of 1,740 in LPL-002;
  456 in LPL-001), so most of what was scored is measurement noise around no
  change.

### One row traced to its source

LPL-001, FOS, mature B tumor cells (`trace.json`):

| | GEO sample | Cells | FOS UMIs | All UMIs | Value |
| --- | --- | --- | --- | --- | --- |
| Before | GSM7790714 (`GSM7790714_LPL1_Pre_matrix.mtx.gz`), clone from GSM8337933 | 706 | 3,186 | 2,646,694 | 3.7046 |
| After | GSM7790713 (`GSM7790713_LPL1_Post_matrix.mtx.gz`), clone from GSM8337932 | 460 | 320 | 1,277,233 | 1.8096 |

Signed change: −1.895 log2 units. The screen shows the same three numbers for
this choice, and the browser test compares them.

## Candidates

The example's candidate table lists the nine idiotypes, one per patient, with
the paper's T-cell result as reported in its text. The paper gives no
per-patient value, and no clear response for LPL-007. Each idiotype has the
status `documented as administered`, and the page shows the source of that
record. One candidate is documented for each patient, so a single patient's
RNA observation is attached to that documented administration. It still
cannot be called the candidate's effect: there is no control arm, and time,
sampling and handling change RNA too. Across patients nothing is linked to a
candidate, because each documented administration is of a different one.

## Limits

- One cohort, one vaccine, eight pairs at most, follow-up marrows taken 1 to
  13 months after vaccine, no control arm.
- The populations are marker-score groups. The authors' clusters and idiotype
  sequences would be needed for an exact reproduction.
- The screen subtracts two uploaded numbers. It does not normalise, test or
  model, and it cannot tell whether a difference is larger than the assay's
  noise.

## Reproduce

Per-cell data stay under `.data-cache/` and are not committed. The run is
frozen and refuses to run twice; `verify` recomputes the held-out test from
the committed aggregates.

```bash
python src/helios_study.py fetch
```

```bash
python src/helios_study.py labels
```

```bash
python src/helios_study.py verify
```

```bash
python src/helios_report.py
```

```bash
python tests/test_helios_study.py
```

```bash
python tests/test_gene_response.py
```

```bash
node tests/gene_response.mjs
```

The browser test starts the workspace on a loopback port, loads the public
example, compares every value on the page with the command line and one row
with the source trace, uploads synthetic coded files, and fails on any request
to another host. It uploads four synthetic candidate files and checks the
exact wording the page shows for each: one proposed candidate, ten proposed
candidates, a legacy file with no status, and a documented combination shown
as a regimen. `tests/test_gene_response.py` checks the same four cases
against the module.
