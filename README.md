# Helios Lab

Helios Lab builds research software for personalized cancer vaccine discovery: computational modeling,
machine learning and evidence-backed comparison of tumor-specific targets. Its product is **Helios Studio**.

| | |
|---|---|
| Helios Studio, on your own computer | [docs/helios-studio.md](docs/helios-studio.md) |
| Helios Studio, hosted lab workspace | [hosted/](hosted/) · [hosted/deploy/README.md](hosted/deploy/README.md) |
| Public website (helioslab.bio) | [website/](website/) |
| What is measured and what is not | [docs/beta/ACCURACY.md](docs/beta/ACCURACY.md) · [docs/beta/PERFORMANCE.md](docs/beta/PERFORMANCE.md) |
| Release state and launch blockers | [docs/beta/RELEASE.md](docs/beta/RELEASE.md) |
| Independence from Quaspar: names, infrastructure, repository move | [docs/independence/](docs/independence/) |

Helios Studio is research software. It does not give a probability of response, a treatment
recommendation, a tumor simulation or a statement of vaccine efficacy.

This repository began as QuasparHealthLab-Cell. Helios Lab is now independent of Quaspar. Identifiers
that scientific records depend on keep their recorded form (`qhl-…` model and format names, record
fingerprints, the licence's copyright line, everything under `experiments/`); the reasons and the full list
are in [docs/independence/BRAND.md](docs/independence/BRAND.md). The repository keeps its present name and
address until its owner authorizes the move described in
[docs/independence/REPOSITORY-MIGRATION.md](docs/independence/REPOSITORY-MIGRATION.md).

The sections below document the earlier research work in this repository, in the order it was done.

## Virtual cell viewer

Explore how two cholesterol-related genes responded when researchers exposed primary human liver cells to activated simvastatin. Open **[index.html](index.html)** in a browser after downloading the repository. The interactive viewer runs offline. It needs no account, model API or GPU.

Select either published concentration and compare RNA differences for HMGCR and LDLR. Each dot pairs a treated sample with the same donor's untreated control. Open the study details to inspect the original sample records. The adjacent illustration shows where the encoded proteins usually function. The experiment measured bulk RNA at 24 hours. Cell movement, protein activity and clinical response would each need their own supporting observations. [GEO GSE191092](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191092)

## Evidence and scope

The statin study includes 11 samples across four donors. Four donors have a control and a 500 nM measurement. Three have a control and a 2,000 nM measurement. Values are differences in the authors' variance-stabilized expression units. A positive HMGCR RNA difference can coexist with inhibition of its encoded enzyme. The study uses nominal extracellular concentrations. The fetcher reads each donor's treated and control sample IDs by column name. Only those anonymous sample accessions and two selected readouts appear in the viewer.

The accompanying inventory covers a separate human hepatocyte study, E-MTAB-798. It contains 2,004 assays, including 572 controls and 1,432 treated assays, across 119 noncontrol compound labels and three sampling times (2, 8 and 24 hours). Multiple assays can belong to one drug. [ArrayExpress study](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-798) · [Metadata table](https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/798/E-MTAB-798/Files/E-MTAB-798.sdrf.txt)

## PRISM secondary screen

GSE191092 stays a separate bulk RNA assay. The loader adds Broad's PRISM Repurposing 19Q4 secondary screen, Figshare [9393293 version 4](https://doi.org/10.6084/m9.figshare.9393293.v4), as its own viability assay. It fetches the secondary-screen README, cell-line metadata, replicate-collapsed treatment metadata, and replicate-collapsed log-fold-change matrix, and checks each file against the MD5 checksum Figshare publishes for that version. Raw files and the Parquet warehouse stay in `.data-cache/` and are not part of this repository.

```bash
pip install -r requirements.txt
python src/prism_loader.py load
python src/prism_loader.py query tamoxifen MCF7
python src/prism_loader.py query tamoxifen A549
```

Matrix columns join to treatment `column_name`. Matrix rows join to cell-line `row_name`. The query returns the published dose text, in the README's `uM` unit, and the published log-fold-change text. `NA` and blank matrix entries stay null. The secondary-screen README does not document exposure duration. `MCF7` and `A549` resolve to the CCLE names `MCF7_BREAST` and `A549_LUNG`. Screen `MTS010` is the publisher's recommended technical redo when both screens exist; the loader keeps every screen. In this release, tamoxifen is screen `HTS002` and has eight concentrations in both cell lines.

The dataset is CC BY 4.0. Cite DepMap, Broad; Corsello, Steven; Kocak, Mustafa; Golub, Todd (2019). PRISM Repurposing 19Q4 Dataset. figshare. Dataset. https://doi.org/10.6084/m9.figshare.9393293.v4. The MIT license does not cover it.

## DepMap expression and response models

Checkpoint `qhl-prism-hts002-0.1.0a1` is the frozen cell-model catalog in [catalog/](catalog/). Eligible lines are the catalog rows with `paired_data_status` of `paired`. Pretreatment expression is DepMap 24Q4 `OmicsExpressionProteinCodingGenesTPMLogp1.csv` ([27993248 version 1](https://doi.org/10.25452/figshare.plus.27993248.v1)), protein-coding log2(TPM+1), matched by DepMap ID. It is not a treated readout and it is not the GSE191092 liver assay. Development responses are the PRISM secondary-screen `HTS002` measurements. The expression matrix and the model metrics stay in `.data-cache/`.

```bash
python src/response_model.py
```

The comparison uses three predictors of HTS002 log2 fold change: the median response in a dose bin, an L2-penalized linear model on a Morgan fingerprint and log10 dose, and the same linear model with principal components of pretreatment expression. Scaffolds are Bemis-Murcko scaffolds. Compounds that share a scaffold stay together. Cell lines are split by the catalog field `same_donor_split_group`, so lines from one donor stay on the same side. The reported slices are held-out scaffolds with development cell lines, development scaffolds with held-out donor groups, and the cases where both are held out.

Gene medians, the variance filter, and the components are fit on development cell lines. Feature means and scales, the dose medians, and both linear models are fit on fit rows. A calibration holdout from those development rows sets a 90% absolute-residual interval. The structure model abstains when the maximum Tanimoto similarity to a development compound is below 0.30. The expression model also abstains when a cell line is farther from the development cell lines than the 95th percentile nearest-neighbor distance. The dose median abstains when its training bin has fewer than 30 rows.

The PRISM primary screen from Figshare 9393293 version 4 is reserved for one blind pass. It uses the same viability readout, DMSO control, and micromolar dose unit, and its matrix is not part of the HTS002 development rows. The command writes the secondary-screen metrics before it downloads or reads the primary-screen response matrix, then applies the frozen parameters once. Cite the expression release as Broad DepMap (2024). DepMap 24Q4 Public, version 1. figshare+. Dataset. https://doi.org/10.25452/figshare.plus.27993248.v1. The catalog and both public datasets are CC BY 4.0. The catalog's published MCF7 minus A549 check is reported as the preview's own diagnostic and is not refit.

## Cell-line contrast

Researchers can list the catalog's paired cell models by name, tissue, and disease, then contrast two of them for a molecule that stays on the local machine. Run `python src/response_model.py` first so the frozen fit exists. The molecule file is read and not copied into the repository. Put an unpublished structure under `unpublished/` or pass any local path. `unpublished/` is gitignored.

```bash
python src/cell_contrast.py models --name MCF7 --tissue breast --disease carcinoma
python src/cell_contrast.py contrast --cell-a MCF7 --cell-b A549 --smiles-file unpublished/molecule.smi
python src/cell_contrast.py evaluate
```

`models` keeps a row when every supplied filter matches. A name matches a DepMap ID, cell-line name, or CCLE name exactly, and otherwise matches a name or CCLE prefix. Tissue matches OncoTree lineage or PRISM primary tissue. Disease matches the OncoTree disease. `contrast` requires one cell model on each side. It predicts the eight nominal HTS002 doses. The difference is cell A minus cell B on the log2 fold-change scale. The structure model and the per-dose median do not use the cell line, so their predicted difference is zero. The expression model can differ between lines.

`evaluate` reuses the frozen fit. It does not refit. Cell lines stay inside the catalog donor group used for that fit. For each nominal dose, a calibration compound's error is the mean absolute error of its development cell pairs. Each development scaffold contributes the largest of those compound errors, and the 90% half-width is the conformal order statistic of the scaffold errors. A contrast is resolved when the interval excludes zero. Coverage is the fraction of answered intervals that contain the observed difference. The three slices are held-out scaffolds with development cell lines, development scaffolds with held-out donor groups, and the cases where both are held out.

## Drug–cell–dose interaction network

`src/interaction_network.py` trains a neural predictor of HTS002 log2 fold change relative to DMSO. The inputs are a Morgan fingerprint, DepMap 24Q4 pretreatment expression, and log10 concentration in micromolar. Drug, cell, and dose embeddings are concatenated with drug×cell, drug×dose, and cell×dose features. This is a conventional interaction network being evaluated for Helios. The output is not a clinical effect, and the screen does not document exposure duration. The model card and the artifact layout are in [docs/interaction-network.md](docs/interaction-network.md).

Run `python src/prism_loader.py load` and `python src/response_model.py` first when the caches are absent. Checkpoints stay in `.data-cache/interaction/` and are not committed.

```bash
python src/interaction_network.py check
python src/interaction_network.py pilot
python src/interaction_network.py predict \
  --checkpoint .data-cache/interaction/pilot/seed-1904 \
  --cell MCF7 \
  --smiles-file unpublished/molecule.smi \
  --doses 10,2.5,0.625
```

`check` is a few thousand real training rows. `pilot` is a labeled CPU pilot, not a full training run. Development validation chooses the loss. The previously inspected frozen holdout is scored afterward and does not choose the settings. `predict` reads a local structure for one catalog cell. `intake` checks an external expression file and does not return a patient prediction.

The CPU pilot in [docs/interaction-network.md](docs/interaction-network.md) trained two seeds on 1,364,701 HTS002 rows. On unseen scaffolds, and on unseen scaffolds with unseen donors, the per-dose median has lower MAE than the network (0.6941 versus 0.7201, and 0.6901 versus 0.7313). On unseen donors with training scaffolds the network MAE is 0.4672, lower than the dose median, and higher than a training compound-and-dose median at 0.4236. Cell-effect error stays within 0.01 of the dose median. Checkpoints stay local until provenance and benchmark review.

## Expression contribution

`src/expression_contribution.py` asks whether pretreatment expression improves that prediction once drug and dose are available. It keeps the pilot partitions and writes a separate artifact directory, `.data-cache/expression-ablation/`. The comparison is a per-dose median, a compound-and-dose median, a neural model with no cell input, the full network, the same network trained on a constant cell vector, and a factored network with an optional cell-difference loss. The model card is [docs/expression-contribution.md](docs/expression-contribution.md).

```bash
python src/expression_contribution.py run
```

On the locked development slices, pretreatment expression does not add reproducible absolute-error value beyond drug and dose. The full ensemble improves on a drug-only network for unseen scaffolds, and that improvement does not clear a constant-cell control when the donor is unseen as well. The per-dose median remains lower than every neural model on unseen chemistry (0.6941 versus 0.7235 on unseen scaffolds, and 0.6901 versus 0.7340 when the donor is unseen too). The result does not justify a larger model. Patient-response inference stays unavailable.

## Donor-signal diagnostic

`src/donor_signal_diagnostic.py` (version 0.2.0) asks a narrower question with a bounded CPU, linear experiment: for a known compound at a matched dose, can pretreatment expression predict differences between independent donor cell lines? New analysis reads development data only and evaluates on the existing unseen-donor development slice. It does not enlarge or retrain the interaction network, it reuses the locked pilot partition, and it does not score or read the frozen holdout. The model card is [docs/donor-signal-diagnostic.md](docs/donor-signal-diagnostic.md).

```bash
python src/donor_signal_diagnostic.py audit       # dose alignment + median replicate reconstruction
python src/donor_signal_diagnostic.py panel       # published PRISM drug-biomarker panel
python src/donor_signal_diagnostic.py known-drug  # drug-specific models per panel compound
python src/donor_signal_diagnostic.py run         # retained global cell-offset ridge
```

Broad's processing script collapses replicate wells with a median keyed on cell, screen, compound plate, compound and concentration. That median reproduces every published development label to within 10⁻¹⁰. Within-entry replicate SD has a median of 0.35 log2 units. No noise floor is claimed for the scored cell-effect metric; it is marked unknown. Seven panel compounds have development data, and all seven associations have the published sign. Separate dose-conditioned models per compound keep opposite gene effects apart: the ABCB1 coefficient is negative for tepoxalin and positive for taxanes, vincristine and carfilzomib. These drug-specific models lower pooled cell-effect error from 0.6915 (compound-dose median) to 0.6695 (bounded expression). A drug-specific tissue baseline reaches 0.6808, and neither expression model reproducibly beats it (intervals include zero). The retained global ridge does not beat the compound-dose median. All results are exploratory because the slice has already been inspected, and patient-response inference stays unavailable.

Version 0.1.0 results are superseded. Its noise floor of MAE 0.31 and the statement that donor differences are largely noise are withdrawn. It used mean aggregation and a two-cell difference, while the labels are medians and the metric uses deviations from a group mean. Its replicate audit read all HTS002 rows, including frozen-holdout measurements, as descriptive QC; no frozen-holdout prediction was scored. Its disulfiram, zardaverine and DCEBIO correlations used frozen-holdout rows. Its rank statistics broke ties by sort order, and its ridge selection reused a per-cell target computed from all training rows.

### Blinded-evaluation bundle

`src/known_drug_bundle.py` saves the seven known-drug models locally as a versioned, hash-checked bundle. Each compound has four models: compound-dose median, drug-specific tissue, biomarker and bounded expression. Each model is stored with its preprocessing, gene identifiers and tested concentrations. `predict` needs no response labels. It withholds a prediction, with a reason, for unknown compounds, concentrations more than 10% from a tested one, and missing genes, and it writes a timestamped record. Before releasing labels, the partner keeps a receipt of that record. `score` checks the receipt and the order of the timestamps, reconciles every request, and reports "insufficient evidence" when fewer than 10 independent donor groups support a drug. A SYNTHETIC rehearsal (`synthetic-cohort`) practices the whole handoff. Reloaded in a fresh process, the bundle reproduces all 3,473 evaluation predictions bit for bit. Scoring protocol 3 clears donors as a whole (every model of a donor must state no overlap), makes per-drug counts equal the reconciliation, and gives a partner-study verdict only with the registered frozen bundle; records made under protocol 2 keep their rules. Partner requirements are in [docs/partner-data-specification.md](docs/partner-data-specification.md). Weights, predictions and partner data stay in `.data-cache/`.

```bash
python src/known_drug_bundle.py export
python src/known_drug_bundle.py verify
```

## Equation benchmark 0.3.0

`src/equation_benchmark.py` asks whether measuring the cell beats drug, dose and tissue for 688 known drugs. The plan was fixed before any fit. Seven equations are scored on the same 335,998 unseen-donor rows: dose median, drug-specific tissue, drug-specific expression with dose-dependent weights, a new full equation, its nested versions, a shuffled-expression control, and the global ridge. Expression lowers the cell-effect error from 0.4223 (tissue) to 0.4187, a 0.85% reduction, and the shuffled control does not. The registered rule picks E3a. A post-hoc amendment picks E2, because the registered rule dropped the one term the data support. This is a development result, not confirmation. [`src/study_import.py`](src/study_import.py) writes versioned study manifests and a coverage table against GDSC2, whose outcomes stay unread. The model card is [docs/equation-benchmark.md](docs/equation-benchmark.md).

```bash
OPENBLAS_NUM_THREADS=1 python src/equation_benchmark.py run --n-boot 1000 --workers 4
python src/study_import.py coverage
```

## External test 1: GDSC2 8.5 (scored once: improvement not demonstrated)

`src/external_test.py` runs the first test of the expression equation on data that took no part in choosing it. Four checkpoints fitted on the same 329 PRISM donor groups (E2 expression, E1 tissue, E0 dose median, E3a) predict GDSC2 8.5 wells for 59 compounds verified by structure, at 214 drug-dose groups PRISM tested, in 466 cell models whose donors were never in a fit: 49,836 rows. It is a cross-assay transfer test (PRISM five-day pooled barcodes against GDSC2 four-day CellTiter-Glo). The analysis plan, the cohort, the predictions and their hashes were committed before any outcome was read; the scorer opened the outcomes once, on 2026-12-03, and recorded it. The seven-drug partner bundle is not involved.

Registered verdict: improvement not demonstrated. Cell-effect MAE is 0.38056 for E2 and 0.37720 for E1, a difference of +0.00336 (95% interval −0.00185 to +0.01066) on all 49,836 rows. As a descriptive secondary result, E2 orders cells within a drug and dose better than E1 (within-group Spearman difference +0.110, 95% interval +0.089 to +0.129, on the 161 groups where both are defined). GDSC2 8.5 is now development data. Details: [docs/external-test-1.md](docs/external-test-1.md).

```bash
python src/external_test.py verify
python tests/test_external_test.py
```

## E2 scale experiment (development): one multiplier on E2's cell effect

`src/e2_scale_experiment.py` tests one hypothesis formed after external test 1: E2 predicts useful variation between cells but exaggerates its size. One global multiplier λ between 0 and 1 scales E2's predicted deviation from the mean of its drug-dose group (λ = 0 predicts no cell difference, λ = 1 is E2). It is fitted on GDSC2 8.5 with five donor-grouped folds, on training donors only, and scored on held-out donors with the registered cell-effect MAE. The plan and the folds were committed before any fit. The labels are the ones external test 1 saved; the outcomes were not opened again.

Development result, on a study Helios has already inspected: λ is 0.37 to 0.49 across the folds. On held-out donors the scaled E2 has cell-effect MAE 0.39589, against 0.40462 for E0 (no cell difference), 0.40506 for E2 and 0.40566 for E1. Scaled E2 − E0 is −0.00873 (95% interval −0.01024 to −0.00672), below zero in all five folds: 2.2% of the error. Scaling leaves E2's within-group ranks unchanged. The candidate (λ = 0.434) is frozen in `experiments/gdsc2-e2-scale-dev-1/candidate.json` and is not confirmed; it needs an untouched study or a blinded experiment. Details and the confirmation test: [docs/e2-scale-experiment.md](docs/e2-scale-experiment.md).

```bash
python src/e2_scale_experiment.py check
python tests/test_e2_scale_experiment.py
```

## Equation search 1 (development): 134 interpretable equations against scaled E2

Can an interpretable equation predict the difference between cells better than E2 scaled by one multiplier? The plan, 134 formulas in seven families, folds, seeds, a 5 CPU-hour budget, the 0.004 minimum improvement and the selection rule were committed before any fit. The whole selection procedure was scored on outer donors, with the comparator's multiplier refitted in every training set, and rerun on 100 shuffled and 24 planted datasets.

By the plan's rule a new equation improves on scaled E2: cell-effect MAE 0.35589 against 0.39589 (difference −0.03999, 95% interval −0.04811 to −0.03089, all five folds; 0 of 100 shuffled datasets showed a gain). The equations selected add a per-drug gene signature fitted on GDSC2 itself; reshaping the PRISM-fitted terms (dose-shared, dose-smooth or support-weighted multipliers) gained 0.006 at most. A check made after the result shows most of the gain is the contrast between blood-cancer and solid-tumour lines, which the PRISM models never saw: among solid-tumour lines alone the gain is 0.006. This is a within-study development finding. No new candidate was frozen; scaled E2 stays the candidate for an independent test. Details: [docs/equation-search.md](docs/equation-search.md); all 134 formulas: [equation-results.md](experiments/equation-search-1/equation-results.md).

## Within-tissue RNA (development): does RNA order two lines of one tissue?

For two cell lines from the same tissue at the same known drug and dose, does baseline RNA help predict which responds more? E1 (drug, dose and tissue) ties every such pair; E2 adds each line's RNA. On 931,426 same-tissue pairs from GDSC2 8.5 (59 drugs, 462 donor groups), E2 orders 53.2% correctly against 50.0% for E1: +3.2 points, 95% donor-bootstrap interval +2.4 to +4.0. By the rule committed before the comparison, RNA helps. The effect is small. It is 58.2% when the two lines differ at least twofold, and 55.5% at the top dose. Two halves of the same replicate plates agree on 68.4% of pairs, which puts a perfect ordering at about 80%. E2 covers about 15% of the way from a coin toss to that ceiling and is wrong on the published talazoparib pair. This is a development result on labels already read; nothing was fitted. Details: [docs/within-tissue-rna.md](docs/within-tissue-rna.md).

```bash
python src/within_tissue_rna.py run
python tests/test_within_tissue_rna.py
```

## Research beta: compare two cell models at one dose

One path through the local workspace, all on its first tab, **Compare**:

1. Choose a drug.
2. Choose two cell models at the same dose.
3. Read the measured response beside each eligible model prediction.
4. Open the source.
5. See what the literature measured.
6. Predict for your own drug structure and untreated expression file
   (`cycle-response-1`, below; needs its rebuilt checkpoint).

Viability (log2 of viability over the same plate's vehicle, with the four
frozen viability models) and RNA-defined cycling fraction (percentage points,
Tahoe-100M at 24 h, with the held-out cell-state models) keep their own
endpoints, units and models and are never put on one axis.

- **Fresh clone:** the page opens on a committed Tahoe-100M pair (Topotecan at
  0.5 µM, BT-474 −0.9 pp against SW480 +11.7 pp; aggregates only, in
  `examples/compare/`).
- **Published pair:** the talazoparib pair from GDSC2 shows its measurements
  once you import Sanger's archive on the page.
- **Withheld predictions:** for an unfamiliar structure or a tumor-derived
  sample, the measurements stay and each withheld prediction gives its reason.
- **Synthetic example:** flagged SYNTHETIC on every measured value.

Install and launch commands for macOS and Linux (`bash`) and Windows
(PowerShell), setups and a five-minute walkthrough:
[docs/research-beta.md](docs/research-beta.md). The workspace needs only
`requirements-workspace.txt` (numpy, rdkit, duckdb). The full
`requirements.txt` is for training and pulls PyTorch.

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-workspace.txt
.venv/bin/python src/workspace.py serve
.venv/bin/python tests/install_check.py --fresh
node tests/research_beta.mjs --archive PATH/TO/GDSC2_public_raw_data_27Oct23.csv.zip
```

## Experiment workspace (local, research prototype)

`src/workspace.py` serves a page on your own machine where a scientist imports an experiment and inspects it: a drug (SMILES file, single-compound SDF or catalog identifier, drawn in 2D), coded samples with pretreatment expression, a clickable 96-, 384- or 1536-well plate map, and an optional file of measured outcomes. It shows what was uploaded, what was measured, and what the saved models predict where they have evidence, each value labelled measured or predicted with its unit and source. Every withheld prediction shows the checkpoint, the supported domain and the reason. It binds to `127.0.0.1` only, loads nothing from the internet, and never fits anything. It gives no treatment recommendation. On a fresh clone it runs on a synthetic demonstration checkpoint and says so. Guide, file formats and limits: [docs/workspace.md](docs/workspace.md). Synthetic example files: [examples/workspace/](examples/workspace).

```bash
python src/workspace.py serve
python tests/test_workspace.py
```

### Published experiment: talazoparib in two small cell lung cancer lines

**Load published experiment** opens a public GDSC2 release 8.5 study and answers four questions on the Results tab: what was tested, what happened, what Helios predicted, and what might explain the difference. Helios stores no reading: a fresh clone shows the study, its sources and an import button, and each user imports Sanger's official raw-data archive, which is checked by size and SHA-256 before the 775 wells are extracted on that machine. Credit: Genome Research Limited, under [Sanger's data usage policy](https://depmap.sanger.ac.uk/documentation/data-usage-policy/). At 10 nM talazoparib, NCI-H146 wells gave 74.1% of the CellTiter-Glo signal of their own plates' DMSO wells and NCI-H1105 wells gave 92.8%: the signal was 18.8 percentage points lower for NCI-H146 (+0.326 log2, NCI-H1105 minus NCI-H146). These plates record four days from treatment to readout. Sanger’s general GDSC2 protocol specifies 72 hours after dosing. The exact exposure for these plates is unresolved ([data dictionary](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC_Raw_Data_Description.pdf), [Sanger protocol](https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/#GDSC2)). E2 predicted the opposite order (a lower value for NCI-H1105), so its ordering of this pair is wrong; E1 gives both lines the same value because they share the same tissue. The published SLFN11 association also expects the opposite order, so it does not explain this pair, and SLFN11 is not among E2's genes. The plates overlap, so the measured difference is small next to plate-to-plate spread. The example was chosen by a committed rule before any of its outcomes or predictions were read. Without the research weights the predictions read *unavailable* and the measurements stay. Every imported well and the signed difference are checked against the archive, Helios's saved labels and the command line. Details and a three-minute script: [docs/published-walkthrough.md](docs/published-walkthrough.md).

```bash
python src/published_example.py check
python tests/test_published_example.py
```

## CTRPv2 feasibility (metadata only: not established)

`src/ctrp_feasibility.py` reserves CTRPv2 in the study registry and checks, from metadata alone, whether it could test the scaled E2 candidate: compounds by structure, doses, donor independence and expression. The dataset's public address no longer serves its files, so the two metadata tables could not be read and nothing is verified; no outcome was opened. The checker runs on the tables once they are available. A precision table from development data says a test needs about 90 donors and at least 20 compounds. Details: [docs/ctrpv2-feasibility.md](docs/ctrpv2-feasibility.md). The data a partner lab could supply instead: [docs/partner-scaled-e2-test.md](docs/partner-scaled-e2-test.md).

```bash
python src/ctrp_feasibility.py check
python tests/test_ctrp_feasibility.py
```

## Cell-state task 1 (development): Tahoe-100M, 28.4 million single-cell profiles

`src/cell_state.py` asks whether the change in the fraction of cycling cells after a known drug and dose can be predicted from information available before treatment, and whether more data helps. Cycling is an RNA-derived state estimate (Tirosh 2016 signature, Seurat rule).

The data are complete experimental groups from Tahoe-100M at a pinned revision: 381 wells (353 treated, 28 vehicle) on 14 plates, 131 compounds and 186 drug-dose treatments. Of the 28,423,994 QC-passing profiles streamed with no duplicates, 28,377,741 entered a computed change. 24,272,216 were held out by plate, behind 297 treated wells, 48 cell lines, 109 compounds and 140 treatments.

On the same 13,883 held-out conditions, predicting no change was best: 4.01 pp mean absolute error, against 4.40 pp for drug and dose and 4.34 pp for drug, dose and baseline state. **The larger dataset did not beat the strongest baseline**, and the registered decision is "not demonstrated". Using disjoint vehicle wells for predictor and reference, a separately labelled sensitivity analysis, changes nothing. The pre-registered example (Abemaciclib 0.05 µM, A549) measured −3.08 pp in one eligible well and has no held-out model prediction. The frozen checkpoint is reserved for sci-Plex 3, which has not been downloaded.

The workspace's **Cell state** tab shows control and treated distributions, measured and predicted change, and the cells and wells behind them. Details: [docs/cell-state.md](docs/cell-state.md).

```bash
python src/cell_state.py run
```

```bash
python src/cell_state_view.py --drug Abemaciclib --dose 0.05 --line CVCL_0023
```

```bash
python tests/test_cell_state.py
```

## Cycle response 1: an unfamiliar drug and an unfamiliar cell line (not demonstrated)

`src/cycle_response.py` asks whether a drug's structure, its dose and a cell line's untreated RNA profile predict the change in RNA-defined cycling fraction after 24 h when both the drug's scaffold and the line's donor are absent from training. Plan, splits and model families were committed before any fit; the checkpoint digest was pushed before the reserved rows were assembled.

- **Trained on:** 28,302 well-by-line rows aggregated from 48,650,595 unique Tahoe-100M profiles (290 drugs, 226 scaffold groups, 29 cell lines and donors, 1,000 wells, 14 plates, one study). All 95,624,334 QC-passing profiles of the release were scored once, with no duplicate identifiers. A profile-level encoder took optimiser steps on 47,760,451 unique profiles across the whole release, counted separately; the comparison used its 3.6-million-profile checkpoint.
- **Development comparisons (identical rows):** predicting the average change at each dose was best at 4.205 pp. Structure and dose (4.261), structure and expression (4.444 kernel, 4.722 boosted trees), pathway activity (4.380), dose-by-pathway (4.396), a single-cell encoder (4.300), JUMP morphology pretraining (4.411), a simulated 6-qubit circuit (4.396) and its matched classical network (4.659) were all worse. Shuffled pathway assignments did at least as well as real ones in 20 of 20 shuffles, and no single pathway passed the pre-registered gate.
- **Reserved test, scored once (within-study):** on 3,811 conditions of 84 drugs and 16 cell lines, all unseen, the frozen dose-mean model scored 4.19 pp (3.59 to 4.84) against 4.21 pp (3.62 to 4.85) for no change, a difference of −0.023 pp (−0.083 to +0.032). **No improvement over the strongest baseline was demonstrated.**
- **Why:** replicate wells of the same drug, dose and line differ by 4.28 pp, about the size of the error. More cells per well changed the error by 0.05 pp; more independent drugs and plates changed it by about 0.2 pp.

sci-Plex 3 and CTRPv2 stayed sealed and no independent study was opened. Details, limits and reproduction: [docs/cycle-response.md](docs/cycle-response.md); every number: [experiments/cycle-response-1/summary.md](experiments/cycle-response-1/summary.md); the one-hour GPU benchmark of the trainer (not yet run): [docs/gpu-benchmark.md](docs/gpu-benchmark.md).

```bash
python src/cycle_response.py freeze --check
```

```bash
python tests/test_cycle_response.py
```

## Blind comparison 1: frozen Helios against CellGemma on MIX-Seq (not scored: no conversion passed)

For the same drug, dose and 24-hour exposure, how close is each model to the measured change in cycling fraction, and can it order two cell lines that respond differently? A panel of 318 cases (11 drugs, 99 cell lines, 98 donors) was chosen from MIX-Seq metadata by a written rule before any response was read, with a prior-exposure audit for both models. The frozen Helios checkpoint (digest verified) answered 246 cases and abstained on 72; those predictions are hashed in `lock.json`. **The pre-registered conversion from CellGemma's predicted expression to a cycling-fraction change failed its development check** (out-of-fold error 2.18 pp against an allowed 1.86 pp; correlation 0.80), A separately versioned three-number conversion, fitted on the same inspected rows and frozen before fresh wells were read, then missed the same bar on 2,320 fresh Tahoe rows (82 new drugs): correlation 0.870 passes, error 2.09 pp against an allowed 2.02 pp does not. So CellGemma has not been run, no GPU has been rented and nothing has been scored. No MIX-Seq expression matrix has been fetched; sci-Plex 3 and CTRPv2 stay sealed. Method and reproduction: [docs/blind-comparison.md](docs/blind-comparison.md); status, digests and what is missing: [experiments/blind-comparison-1/summary.md](experiments/blind-comparison-1/summary.md).

## Gene response (Helios Lab, exploratory): which genes changed in which tumor cells after an intervention?

- **Screen.** The workspace's **Gene response** tab reads a coded sample manifest, a gene-expression table and an optional candidate table on this machine. Each candidate is proposed, documented as administered (with the source shown) or unknown; a file without a status loads as unknown, and administration is never inferred from the row count. It shows paired baseline and follow-up values, the unit, the signed change, cell counts and source for one patient or all patients. Measured values only.
- **Public example.** GSE243545 (idiotype DNA vaccine, lymphoplasmacytic lymphoma): 8 of 9 patients have both time points; 6 give a usable pair in mature B tumor cells and 7 in all tumor-clone cells.
- **Reproduction.** The published IGF1 rise in plasma-like tumor cells did not reproduce with the cell groups that can be rebuilt from the public files.
- **Held-out test.** A personal predictor using baseline RNA lost to predicting zero change (mean absolute error 0.218 against 0.183 log2 in 6 patients), so the screen makes no prediction.

Details: [docs/gene-response.md](docs/gene-response.md). Results on one page: [experiments/helios-response-1/results.md](experiments/helios-response-1/results.md).

## Evidence library (Helios Lab): sourced claims on tumour biology, and how well Helios finds and cites them

`experiments/evidence-library-1/` holds 149 claims (143 from 136 publications, 6 Reactome pathway entries) across eight topic areas from tumour genetics to clinical endpoints. Each claim stores its source, date, study population, measurement, evidence strength, limitations and contradictory findings, and is kept only if its quotation is found verbatim in the PubMed abstract of the cited record. Publications about the same patients are grouped, and primary research is kept apart from reviews. On 63 questions about study families held out from all fitting, the method in use was correct for 41 (95% interval 53% to 76%). It put the right entry first for 39 of the 42 questions the library can answer, and declined for only 3 of the 21 it cannot. Training did not help on held-out studies. Questions, answer key and scoring are automated: this is not expert review and not evidence of predictive value for any patient. Details: [docs/evidence-library.md](docs/evidence-library.md). Published-case reconstructions checked by an independent reader: [docs/display-recognition.md](docs/display-recognition.md). What a prospective blinded test would need: [docs/prospective-benchmark-audit.md](docs/prospective-benchmark-audit.md).

Evidence library 2 (1,582 claims, 886 written questions) is **not yet trained or scored**: 351 of 486 development questions have no answer key, and the reserved test is sealed. Strict integrity checks now stop any evaluation step when a file is missing or inconsistent, and a local expert-review page (`/review`) lets qualified researchers decide the keys with independent reviews, adjudication, agreement statistics and a tamper-evident history. Recovery, checks and the remaining requirements: [docs/evidence-library-2-readiness.md](docs/evidence-library-2-readiness.md).

## Literature evidence (development): can published experiments improve the cell-state prediction?

`src/literature_corpus.py`, `src/literature_extract.py` and `src/literature_benchmark.py` test one question. For the 131 Tahoe compounds, do previously published experiments improve prediction of the 24-hour change in cycling-cell fraction?

- **Corpus.** Records from PubMed, Europe PMC and ChEMBL 37 documents, frozen at 2025-02-19, before Tahoe-100M's first public release: 37,748 records, 34,589 eligible, every compound covered. Reviews, retractions and Tahoe-derived records are excluded, and the reserved test studies are kept sealed.
- **Extraction.** Experiments, not summaries: 4,720 accepted records, including 59 directly compatible DNA-content measurements for 13 compounds. A blinded audit of 80 records agreed on accept or reject for 75% at the first run and 85% after logged fixes. Its residual errors are listed.
- **Result.** The weights are fitted on training folds only and scored on cell-state task 1's held-out conditions and metric. **Improvement is not demonstrated**: −0.016 pp (95% interval −0.033 to +0.001) against the same model without literature, about 2% of the 0.81 pp repeatability room.
- **Descriptive.** For drug-and-dose pairs with no Tahoe training data, the curated mechanism lowers error by 0.16 pp against no change.
- **Why published measurements do not help.** Published DNA-content shifts are not the RNA-defined cycling fraction: Topotecan's published G2/M arrest predicted the wrong sign.

The **Cell state** tab's section **What the literature measured** shows, for the chosen condition:

- matching and conflicting studies, with their conditions and original sources;
- which records influenced the prediction, and by how much.

Details: [docs/literature-evidence.md](docs/literature-evidence.md).

```bash
python src/literature_benchmark.py run --workers 6
```

```bash
python src/literature_view.py --drug Abemaciclib --dose 0.05 --line CVCL_0023
```

```bash
python tests/test_literature_evidence.py
```

## Mechanism check (development): does a verified mechanism add to dose and potency?

`src/mechanism_check.py` follows up PR 16's descriptive mechanism result on the 2,152 conditions with no drug-and-dose training data. The plan was committed before anything was computed.

- **Verification.** Every ChEMBL 37 mechanism row for the 123 compounds in the task was rechecked against ChEMBL 35, prepared 2024-12-01 and sha256-verified. Of 154 rows, 149 are verified, 3 changed and 2 unverified. Only Topotecan's direction changes: before the cutoff its row named the mitochondrial isoform. 2,413 of 2,613 potency records are verified.
- **Comparison.** Dose and potency with the verified mechanism against the same model without it: −0.064 pp (95% interval −0.297 to +0.094), resampling compounds and cell lines. Mechanism labels beat shuffled labels (p = 0.014), but one compound, Larotrectinib, supplies 155% of the net gain.
- **Unknown drugs.** The 1,874 conditions whose parent compound was absent from training show no gain: +0.035 pp (−0.072 to +0.117). Only 5 of their 20 parents carry a verified mechanism.
- **Decision (registered rule): does not justify an independent test now.** Criteria 1 (size of the gain) and 4 (concentration) fail. sci-Plex 3 and CTRP v2 stay sealed.

Details: [docs/mechanism-check.md](docs/mechanism-check.md).

```bash
python src/mechanism_check.py run --workers 4
```

```bash
python tests/test_mechanism_check.py
```

## ChEMBL compound index: published evidence, human-cell measurements and Helios support, kept apart

`src/chembl_index.py` builds a local, searchable index of ChEMBL 37 (CC BY-SA 3.0). It holds 2,921,148 molecules and 2,642,607 distinct parent structures. A lookup reports three kinds of evidence separately:

- published target or assay evidence;
- human-cell measurements, in ChEMBL and in Helios's own releases;
- Helios prediction support.

Of the 1,719 structures Helios's releases measured, 784 have prediction support. A catalog entry alone never earns a prediction. The coverage intersection lists every combination of the five properties. Details: [docs/chembl-index.md](docs/chembl-index.md).

```bash
python src/chembl_index.py lookup abemaciclib
```

## Dataset coverage

`src/coverage_report.py` counts, for each release, what was available, passed QC, entered training and was held out:

- verified compounds;
- cell lines;
- known and unknown donors;
- single-cell profiles;
- treated wells;
- conditions;
- measured values.

Derived pair comparisons and model predictions sit in separate columns. Across releases the report finds 1,677 distinct compound structures, 1,114 cell lines and 1,070 known donors; 22 lines have an unknown donor. CTRP v2 and sci-Plex 3 are reserved, and nothing from them is counted or trained. Details: [docs/dataset-coverage.md](docs/dataset-coverage.md).

```bash
python src/coverage_report.py
```

## Attribution and reuse

The MIT license covers this repository's software and original cell illustration. Source datasets keep their own terms. GSE191092 was deposited by the Medina lab. GEO places no additional restrictions on public data and notes that submitters may retain rights. The viewer links the source for each paired observation. [GEO policy](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)

Open TG-GATEs attribution requested by its archive is “Toxicogenomics Project and Toxicogenomics Informatics Project under CC Attribution-Share Alike 2.1 Japan”. Its archive specifies share-alike for redistributed derivative data. The inventory fetches the sample table from its source. [Open TG-GATEs terms](https://dbarchive.biosciencedbc.jp/en/open-tggates/lic.html)

Tahoe-100M (Tahoe Therapeutics; Zhang et al., bioRxiv 2025, doi:10.1101/2025.02.20.639398) is CC0 and is read at revision `349e2a5`. Only aggregates derived from it are committed. ChEMBL 37 (EMBL-EBI) is CC BY-SA 3.0. Cite Mendez et al., Nucleic Acids Res. 2019;47(D1):D930-D940. ChEMBL IDs are kept, and the committed coverage counts are derived from it under the same licence. [ChEMBL licence](https://chembl.gitbook.io/chembl-interface-documentation/about#data-licensing)
