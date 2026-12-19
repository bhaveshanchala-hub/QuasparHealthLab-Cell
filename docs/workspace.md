# Experiment workspace: import an experiment and inspect it locally

A page that runs on your own machine. You give it a drug, your samples and a
plate map; it shows what you uploaded, what was measured, and what the saved
Helios models predict where they have evidence. It is a research prototype. It
describes assay response in laboratory samples and gives no treatment
recommendation for any patient.

![The Results tab with the synthetic example](images/workspace-example.png)

*Synthetic example on the SYNTHETIC demonstration model. The numbers are not
predictions.*

## Start it

```bash
python src/workspace.py serve
```

Then open `http://127.0.0.1:8765/`. The first tab, **Compare**, holds the
research beta's one path. Choose a drug, then two cell models at one dose.
Read the measured response beside each eligible prediction, then the source,
then the literature. See [research-beta.md](research-beta.md) and the section
[Compare](#compare-two-cell-models-at-one-dose) below. Or press
**Load published experiment**
(a public GDSC2 study, walked through as four questions once you import
Sanger's official archive on this machine; see
[published-walkthrough.md](published-walkthrough.md)) or **Load synthetic
example** (made-up values that show every feature, run in blinded order).

It needs Python 3.12 with `numpy`, `rdkit` and `duckdb`, pinned in
`requirements-workspace.txt` (`python -m pip install -r
requirements-workspace.txt`). The install commands for each platform are in
[research-beta.md](research-beta.md#install-and-launch). Options: `--port N`, `--open-mode` (start with blinded mode off),
and before the command `--models auto|frozen|synthetic-demo` and
`--work-dir DIR`.

## Which models it uses

| | |
| --- | --- |
| Frozen checkpoints present | E0, E1 and E2 from `.data-cache/checkpoints/qhl-hts002-equation-candidate-0.3.0-*` (fitted on PRISM HTS002; local, not in Git), and scaled E2 with the multiplier in `experiments/gdsc2-e2-scale-dev-1/candidate.json` (a development candidate, not confirmed). |
| Fresh clone, CI | A tiny **SYNTHETIC demonstration checkpoint**: random weights from a fixed seed, fitted to no data. The page says so in a banner. It exists to show how the workspace behaves. |
| Frozen checkpoints, no PRISM 19Q4 treatment table | The checkpoints cannot be matched to structures. Each prediction is withheld with that reason and the command that fetches the table (`python src/prism_loader.py load`), and the synthetic example is refused with the same reason. No identity is cached until the table is there. |
| Published experiment | The frozen checkpoints when present. Otherwise **no model**: every prediction reads *unavailable* and the real measurements stay on screen. The synthetic checkpoint is never used for real data. |

An upload never fits, refits or tunes anything. The workspace only calls
`equation_benchmark.predict_requests` on the saved checkpoints.

Predicted values are log2 fold change in viability against vehicle, as in the
PRISM five-day pooled assay. Your assay may differ, so compare differences
between cells rather than absolute values.

## The tabs

### Compare: two cell models at one dose

The first tab is six steps on one page. The first five compare two cell models
for a drug that is already in a dataset; the sixth predicts for a drug and cells
of your own.

1. **Drug.** The list holds this session's drugs (viability) and the Tahoe-100M
   drugs on this machine (RNA-defined cycling fraction). The drug's structure,
   its match to a Helios model, the local ChEMBL 37 evidence (if that index is
   built) and any literature records are shown.
2. **Two cell models at one dose.** Choose the endpoint (if the drug has
   both), the dose, and cell models A and B. A requested cell model that is
   not there is refused, never replaced.
3. **Measured and predicted.** An endpoint box names the endpoint, its unit,
   the assay and the exposure. One table holds the measured value of each
   cell, A − B, and each model of that endpoint with its status or the
   reason it is withheld. Below the table come the per-plate rows and what
   each cell model is (sample type, tissue, domain, RNA, wells). Cautions are
   added for:
   - plates that disagree by more than three times the vehicle-to-vehicle
     difference;
   - lines pooled in one well;
   - samples of different types.
4. **Source.** The dataset, its links, the archive check, every well behind
   the numbers, attribution, and buttons to the Plate or Cell state tab.
5. **Literature.** For the published pair: the published association, its
   source values and this measurement. For a Tahoe drug: the frozen corpus's
   records by direction and cell model, with potency kept apart and the
   ChEMBL mechanism check.
6. **Predict for your own drug and untreated cells.** Enter a SMILES, a dose
   in µM and the exposure, and choose an expression file for the untreated
   cells: two columns, gene symbol and value, as log2(TPM+1) or TPM (tab or
   comma separated; a header line is allowed; at most 8 MB). The
   frozen `cycle-response-1` model returns the predicted change in
   RNA-defined cycling fraction after 24 h in percentage points, an 80% and a
   95% interval, the closest measured experiments in its training data, and
   the pathways that moved the prediction, each labelled a hypothesis. The
   model's record on its reserved test is shown next to every prediction.
   The prediction is withheld, with the reasons and no number, when the
   structure cannot be read, the exposure is not 24 h, the dose is outside
   0.05 to 5 µM, fewer than 80% of the panel genes are in the file, or the
   structure or the cells are further from the training data than the
   thresholds fixed at the freeze. A file that does not look like one
   sample's log2(TPM+1) profile (raw TPM with the wrong units box, a constant
   column) is withheld too. With the current checkpoint the selected model is
   the dose mean, so the number depends on the dose only and the page says
   so. The file is parsed in memory and is not
   written to disk; nothing is retrained. The checkpoint is not in the
   repository: without it the step says so and lists the commands that
   rebuild it. Details: [cycle-response.md](cycle-response.md).

Viability models are never shown on a cycling measurement, and cell-state
models never on a viability measurement. A synthetic session is flagged on the
tab, on every measured cell and on every prediction row.

From the command line: `python src/workspace.py compare [--load none|synthetic|published] [--archive FILE] [--options] [--drug D] [--endpoint viability|cycling] [--dose X] [--a A] [--b B]`
prints the same JSON as the page.


### 1. Drug

- A **SMILES file** (`.smi`): one line, the SMILES, then optionally your code
  for the compound. Lines that start with `#` are comments.
- A **single-compound SDF or MOL file**. The title line is used as the code.
- A **catalog identifier**: a Broad ID, an exact compound name, or a GDSC drug
  id that external test 1 verified by structure.

The page draws the 2D structure and shows the parent InChIKey. A compound has
a model only when its parent InChIKey equals that of a compound in the loaded
checkpoint. Salt forms match their parent. Nothing is looked up outside your
machine. For a match, the page lists each model, its checkpoint and the doses
it was trained at.

An unfamiliar structure still opens, with its drawing and a note that no model
exists for it. So does a file that cannot be read as a molecule, as text. An
SDF with several compounds is drawn but not matched.

![The Drug tab](images/workspace-drug.png)

### 2. Samples

**Sample metadata** (CSV or TSV). Use coded identifiers only.

| Column | Meaning |
| --- | --- |
| `sample_code` | your code for the sample; must be unique |
| `sample_type` | `cell line`, `primary human cells`, `tumor-derived` or `organoid` |
| `tissue` | tissue of origin; the names the tissue model knows are listed at the foot of the page, under *Session log, checkpoint and what stays local* |
| `donor_code` | your code for the donor |
| `expression_normalization` | optional; `log2(TPM+1)` is what the models need |
| `notes` | optional |

Other columns are refused, so names or outcomes cannot travel with the
metadata.

**Pretreatment expression** (CSV or TSV), genes in columns or in rows. The
page reports the layout, the gene-ID format, the declared and the detected
normalization, and for each drug how many of the genes its model needs were
found.

- Genes are matched by Entrez id: headers like `TP53 (7157)` or `7157`.
- Gene symbols are matched only when you press the button for it, and then
  only exact symbols against the checkpoint's own gene table.
- Ensembl ids are not matched. No outside identifier table is consulted.
- Values are never transformed. Counts, unlogged TPM and centred values are
  reported as such and the expression model is withheld.

All four sample types are imported and shown. The models were fitted on cancer
cell lines, so predictions are withheld for the other three; their metadata,
expression facts and measurements are still shown.

A **DNA-only file** (VCF, MAF or a mutation table) is kept and listed. The page
explains that the expression model needs measured pretreatment RNA and that
nothing is inferred from DNA variants.

### 3. Plate

**Plate map** (CSV or TSV), one line per well:

| Column | Meaning |
| --- | --- |
| `plate` | plate name |
| `well` | `A1` to `H12` (96-well), to `P24` (384-well) or to `AF48` (1536-well: rows A–Z, then AA–AF) |
| `sample` | a `sample_code` |
| `compound` | the code of an uploaded drug, or a catalog identifier |
| `concentration`, `unit` | for example `2.5`, `uM` (also `nM`, `pM`, `mM`, `M`) |
| `exposure` | hours, for example `120`; `72 h` and `5 d` are also read |
| `control` | blank for a treated well; `vehicle`, `blank` or `positive` |
| `replicate` | replicate label |
| `notes` | optional free text, for example where the well is in a source file |

A plate with a well beyond row H or column 12 is drawn as 384 wells, and one
beyond row P or column 24 as 1536 wells. Click a
well to see its sample, compound, dose and any measurement. A plate map with
other columns is refused: outcomes go in their own file.

![The Plate tab with a clicked well](images/workspace-plate.png)

**Measured outcomes** (optional, separate CSV): `plate, well, value, readout,
unit`.

- `readout` `viability` (also `CTG`, `ATP`, …) is the only readout compared
  with a prediction. `RNA change`, `morphology` and others are listed on their
  own.
- Raw units (`RLU`, `RFU`, …) are put on the log2 scale as
  `log2((value − blank) / (vehicle − blank))`, using the same sample's vehicle
  wells and the blank wells of the same plate. `percent_of_vehicle`,
  `fraction_of_vehicle` and `log2_fold_change` are also read.

**Blinded mode** is on by default. Outcomes are refused until you press *Seal
predictions*. The seal is a prediction record with its SHA-256, the time and
the checkpoints used, written to the session folder. If an input changes, seal
again. Once outcomes are loaded, the inputs are locked and no new seal can be
made. With blinded mode off, outcomes load at any time and the session is
marked as not blinded.

### 4. Results

One table per drug and dose: each sample's measured value and the four model
outputs, labelled *measured* or *predicted*, each with its unit and source.
Pick two cells to see the measured difference next to each model's predicted
difference.

**Scaled E2** is `m_ref + λ·(E2 − m_ref)`. The page lists exactly which
samples define `m_ref`: those with an E2 prediction at that drug and dose.

- With E2 predictions from fewer than two donors, no scaled value is shown. A
  sample centred on itself would get a cell effect of zero by construction,
  and that zero is not a prediction.
- With fewer than 10 cell models from 10 donors the value is shown with a
  caution: the multiplier was evaluated only on larger groups.
- A sample of another type has no compatible reference among cell lines.

### 5. Cell state (Tahoe-100M, read-only)

This tab is separate from the uploads: it shows published single-cell data
and the cell-state models' held-out predictions.

1. Choose a compound, dose and cell line from the eligible conditions. Untick
   *Only conditions with a held-out prediction* to see every condition.
2. For each plate the tab shows:
   - the treated well and its parallel vehicle wells (DMSO, same plate and
     line, same 24 h endpoint);
   - the treated and vehicle cell counts;
   - phase composition and S and G2/M score distributions;
   - the measured change in cycling fraction;
   - each model's held-out prediction and absolute error;
   - the training behind each prediction (conditions, wells, plates, lines
     and cells).
3. Treated wells of the same drug, dose and line that are not eligible are
   listed with the reason.

Without a held-out prediction:

- The drug-and-dose and baseline-state models are withheld, with the count of
  training conditions.
- The no-change reference (0 pp) is shown with its error, outside the
  benchmark.

`python src/cell_state_view.py --drug … --dose … --line …` prints the same
JSON. The method and the held-out benchmark are in
[cell-state.md](cell-state.md).

### 6. Gene response (measured RNA before and after an intervention)

This tab has its own three uploads and does not change the comparison
session: a coded sample manifest, a gene-expression table and an optional
table of up to ten candidates, each proposed, documented as administered or
unknown.

1. Upload the manifest, then the expression file, or press *Load public
   example* (GSE243545 aggregates, real public data).
2. Choose a patient, intervention, follow-up time point, cell population and
   gene. Switch between *This patient* and *All patients*.
3. The tab shows:
   - paired baseline and follow-up dots, the values and their unit, the signed
     change, the cell count and the source of each value;
   - "follow-up unavailable" for a patient with a baseline and no follow-up;
   - the population's share of the sample's cells in a separate table, apart
     from RNA inside the population;
   - each candidate's source gene or alteration, its status, the source of a
     documented administration and any lab-supplied immune-recognition
     result, with what the RNA observation is attached to;
   - for candidates documented as administered together, the observed gene
     change for the regimen as a whole.

A candidate file with no status loads as unknown. Administration is never
inferred from the number of rows.

It shows measured values only and makes no prediction. *New session* clears
its uploads. `python src/gene_response.py view …` prints the same JSON. The
file formats, the public example and the held-out test are in
[gene-response.md](gene-response.md).

## When a prediction is withheld

Every withheld value shows the checkpoint, the supported domain and the
reason.

| Reason | Applies to |
| --- | --- |
| No model for this structure, or the compound name has no structure | all models |
| The structure matches several catalog entries; the file holds several compounds | all models |
| The sample is not a cell line, or is missing from the metadata | all models |
| The dose is not within 1.10-fold of a trained dose; the unit is not accepted | all models |
| No tissue for the sample | E1 |
| DNA-only upload; no expression row; expression not log2(TPM+1) | E2, scaled E2 |
| Genes the drug's model needs are missing (count and names shown) | E2, scaled E2 |
| The expression term is more than 6 log2 units, beyond anything the model produced for cell lines | E2, scaled E2 |
| E2 predictions from fewer than two donors at that drug and dose | scaled E2 |

Cautions that do not withhold a value: a tissue the model has not seen (E1
then equals E0), normalization not declared, symbol matching, and an exposure
other than 120 hours.

## What stays local

- The server binds to `127.0.0.1` and refuses any other address. It answers
  only requests whose `Host` is this machine.
- The page loads nothing from the internet and the server makes no outbound
  request. Structures are compared with the local catalog only.
- Uploads, seals and session files are written under
  `.data-cache/workspace/sessions/`, which Git ignores. Delete that folder to
  remove them.

## From the command line

The page and this command run the same code and give the same numbers. This
line runs the committed example on the demonstration model:

```bash
python src/workspace.py --models synthetic-demo predict --drug examples/workspace/supported-drug.smi --drug examples/workspace/unfamiliar-compound.sdf --samples examples/workspace/samples.csv --expression examples/workspace/expression.csv --plate examples/workspace/plate-map.csv --outcomes examples/workspace/outcomes.csv --out .data-cache/workspace/cli-example
```

It writes `predictions.csv` (one line per sample, drug, dose and model, with
the reason where a value is withheld) and `state.json` (what the page shows).

```bash
python src/workspace.py published --out .data-cache/workspace/cli-published --archive PATH/TO/GDSC2_public_raw_data_27Oct23.csv.zip
```

The published experiment as the page shows it: `state.json`,
`walkthrough.json` (the four questions) and `predictions.csv`. `--archive`
imports the official archive first (checked by size and SHA-256); without it,
and without an earlier import, the files hold the study and the import step
only.

```bash
python src/workspace.py models
```

```bash
python src/workspace.py example --out DIR
```

## Example files

[`examples/published/gdsc2-talazoparib-sclc-1/`](../examples/published/gdsc2-talazoparib-sclc-1)
holds the published experiment's record, drug, cell lines and plate layout
(talazoparib in two small cell lung cancer lines, with every DMSO and blank
well of their five plates and the source position of each well). It holds no
reading: the 775 readings come from Sanger's GDSC2 release 8.5 archive, which
each user imports; they are kept in the local work folder only. Credit:
Genome Research Limited, under
[Sanger's data usage policy](https://depmap.sanger.ac.uk/documentation/data-usage-policy/).
See [published-walkthrough.md](published-walkthrough.md).

[`examples/workspace/`](../examples/workspace) holds the synthetic example
for the demonstration model: 12 coded cell lines, one tumor-derived sample, a
supported compound, an unfamiliar compound, two 96-well plates and synthetic
luminescence. With the frozen checkpoints the page builds a matching example
for a real catalog compound in the local work folder; it is not committed
because it lists that model's genes.

## Checks

```bash
python tests/test_workspace.py
```

Synthetic unit checks; no network and no frozen checkpoint.

```bash
node tests/workspace_walkthrough.mjs
```

A Chromium walkthrough (Node with Playwright). It loads the example, checks a
supported cell-line prediction, the unfamiliar compound, the tumor-derived
sample with measured plate results, an expression file that lacks required
genes, a DNA-only file and the blinded order, and compares every prediction
on screen with the command line. Add `--models frozen` to run it on the frozen
checkpoints, and `--docs` to refresh the pictures above (synthetic model
only).

```bash
python tests/test_published_example.py
python src/published_example.py check
node tests/published_walkthrough.mjs --archive PATH/TO/GDSC2_public_raw_data_27Oct23.csv.zip
```

The published experiment: unit checks on a synthetic archive in the GDSC2 raw
format, the number check (all 775 wells and the signed difference against the
archive, the saved labels and the command line, where they are on the
machine) and a Chromium walkthrough before and after the import. See
[published-walkthrough.md](published-walkthrough.md).

## Limits

- Predictions exist only for cancer cell lines, compounds in the checkpoint
  and doses it was trained at. There is no model for a new molecule.
- On external test 1 the expression model did not improve on tissue alone, and
  scaled E2 is a development finding. See
  [external-test-1.md](external-test-1.md) and
  [e2-scale-experiment.md](e2-scale-experiment.md).
- The detected normalization is a range check. It cannot tell log2(TPM+1)
  from another log transform.
- The blinded seal records order within one session on one machine. It is not
  a substitute for the receipt exchange in the
  [partner data specification](partner-data-specification.md).
- One user, one session at a time. The server has no accounts and is not meant
  to be exposed to a network.
