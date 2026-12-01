# HTS002 drug–cell–dose interaction network

This is a research predictor of the PRISM secondary-screen log2 fold change relative to DMSO. It is an established encoder-plus-interaction architecture being evaluated for QHL. It is not a new biological equation, a cell simulator, or a system for recommending treatment.

The output is not percentage cell death, tumor shrinkage, clinical efficacy, or a probability that a treatment works. The secondary-screen source does not document exposure duration. The exposure time is unknown, and the model does not make a time-dependent prediction.

Numerical predictions come from the trained network. This repository does not use a language model to invent them.

## Prediction task

| Item | Definition |
| --- | --- |
| Structure | One small molecule, as a SMILES file or a single-molecule SDF |
| Cell | Pretreatment expression aligned to the training gene schema |
| Dose | Concentration in micromolar |
| Output | Predicted PRISM log2 fold change relative to DMSO |
| Assay | `prism_repurposing_secondary_19q4`, screen `HTS002` |
| Expression | DepMap 24Q4 protein-coding log2(TPM+1), matched by DepMap ID |
| Control | DMSO |

GSE191092 bulk RNA stays a separate assay. Those measurements are not PRISM viability labels. Missing response values stay missing. Ambiguous compound structures are rejected and counted. They are not replaced with a guessed structure.

## Architecture

The network has four fitted parts:

- A drug encoder: a Morgan fingerprint (radius 2, 512 bits) passed through a small MLP.
- A cell encoder: genes selected, median-imputed, and z-scored on the training cell lines, then passed through a small MLP.
- A dose encoder: log10(concentration in micromolar) passed through a small MLP.
- A response head: the concatenated drug, cell, and dose embeddings, plus the elementwise products drug×cell, drug×dose, and cell×dose after linear maps into one shared width.

Dropout, AdamW weight decay, gradient clipping, and early stopping are on. The training loss is mean squared error or Huber loss. Development validation chooses between them. A tie keeps Huber loss. Seeds are fixed in `TrainConfig` before the pilot scores are computed. The reloadable inference checkpoint is the first of those seeds. It is not the seed with the lower error.

The widths used for this pilot are drug 32, cell 32, dose 16, interaction 32, and hidden 64. The expression encoder keeps 256 genes. Those sizes are a bounded CPU pilot, not a full training run.

## Partitions and leakage

Compounds that share a Bemis–Murcko scaffold stay together, including every dose and duplicate observation. Cell lines that share `same_donor_split_group` stay together.

The outer 30% scaffold holdout and the outer donor-group holdout use the same seeds as the already inspected frozen comparison (`1904` and `1905`). Development validation is carved only from the remaining groups (`1907` for scaffolds and `1908` for donor groups, each at 20%). Three development questions are scored:

- Unseen scaffolds, training donor groups.
- Training scaffolds, unseen donor groups.
- Unseen scaffolds and unseen donor groups.

Early stopping uses the unweighted mean of those three mean absolute errors. Gene selection, imputation, scaling, the baseline principal components, the dose medians, the linear baselines, and the network are fit on the training side of this development split only.

The outer holdout is scored after training and labeled exploratory. It was already inspected by the earlier linear comparison, so it does not choose the loss, the widths, or the stopping epoch. A reshuffle of that holdout is not independent confirmation. Independent confirmation needs a genuinely untouched, assay-compatible dataset.

`assert_split_separation` and `assert_preprocessing_provenance` check those rules when training starts.

## Comparisons

Every compared model is scored on the same eligible rows, and only on rows where every model is finite. The reference predictors, refit on the same training rows, are:

- The per-dose training median.
- The existing structure-only linear model.
- The existing additive structure-plus-expression linear model.

The additive linear model has no drug×cell term, so a cell-line difference it predicts does not change with the drug. Row error and a compound-level cell-effect error are both reported. The cell-effect error averages duplicate plate rows inside a cell, then averages within a compound, then averages across compounds. It does not treat every cell pair as an independent sample.

## Local artifacts

Large files stay in `.data-cache/interaction/`, which is gitignored. Weights are not part of this repository and are not a release. Publishing them waits on a review of data and license provenance and of the benchmark status.

```text
.data-cache/interaction/
  eligible_frame.npz          cached eligible rows and one expression vector per cell
  eligible_frame.json         source hashes, labels, and match counts
  check/                      small real-data training check, not the inference model
  pilot/metrics.json          measured pilot metrics
  pilot/split_manifest.json   scaffold and donor assignments
  pilot/seed-<seed>/
    state.pt                  tensor state dict
    state.pt.sha256
    arrays.npz                gene statistics, cell matrix, training fingerprints
    checkpoint.json           architecture, genes, doses, sources, seeds
```

`arrays.npz` is loaded with `allow_pickle=False`. `state.pt` is loaded with `weights_only=True`. A changed state file fails the checksum and is not applied.

A checkpoint records the model state, architecture, training settings, gene identifiers in input order, fitted preprocessing, Morgan settings, dose unit and training range, source versions and hashes, split membership used for the training fingerprints, seeds, and the state checksum.

## Commands

Install the pinned dependencies, then build the PRISM warehouse and the DepMap expression cache if they are not already present:

```bash
pip install -r requirements.txt
python src/prism_loader.py load
python src/response_model.py
```

The interaction commands reuse those caches. `check` is a few thousand training rows and confirms that the loss moves, the gradients stay finite, and a reload matches. `pilot` is the labeled CPU pilot. It is not a full training run.

```bash
python src/interaction_network.py check
python src/interaction_network.py pilot
python src/interaction_network.py compound-median
```

`compound-median` repeats the training compound-and-dose median. It does not train the network or choose the loss, the epoch, or the checkpoint.

Research inference reads a local structure and one eligible catalog cell. The compound is featurized from that structure. It is not assigned a learned identifier. The maximum Morgan Tanimoto similarity to the training chemistry is an applicability diagnostic. It is not a confidence probability. The command does not invent a confidence interval. Unsupported doses and cell lines outside the training donor groups are flagged. Malformed structures and files with more than one molecule are rejected.

```bash
python src/interaction_network.py predict \
  --checkpoint .data-cache/interaction/pilot/seed-1904 \
  --cell MCF7 \
  --smiles-file unpublished/molecule.smi \
  --doses 10,2.5,0.625
```

An external expression file can be checked for identifier alignment. Passing that check does not establish biological compatibility, and it does not enable a patient-response prediction.

The expression CSV has columns `gene_id,value` in DepMap 24Q4 `SYMBOL (ENTREZ)` labels and log2(TPM+1) values. The companion JSON has `schema_version` 1, `normalization` `log2(TPM+1)`, `gene_id_namespace` `depmap_24q4_symbol_entrez`, and non-empty `tissue`, `disease`, and `assay` strings.

```bash
python src/interaction_network.py intake \
  --checkpoint .data-cache/interaction/pilot/seed-1904 \
  --expression /path/to/local-expression.csv \
  --metadata /path/to/local-expression.json
```

Keep unpublished structures and private profiles on the local machine, under `unpublished/` or another untracked path. Rejection messages do not echo the file path, the structure, or the file contents.

## Tests

```bash
python tests/test_interaction_network.py
```

The tests cover donor and scaffold separation, training-only preprocessing, a synthetic check that drug identity and dose can change a cell ranking, missing and invalid inputs, checkpoint reload in a fresh process, shared evaluation rows, and error logs that omit private text. The synthetic ranking check is an implementation test. It is not a PRISM result.

## Model card

### What has been trained

One CPU pilot, `qhl-hts002-interaction-0.1.0-pilot`, on eligible PRISM HTS002 rows. The short `check` run used 8,192 training rows for 3 epochs. The pilot then fit the dose median, the structure linear model, and the additive structure-plus-expression linear model on the training partition. A 2-epoch development pass selected Huber loss, mean validation MAE 0.6467, ahead of squared error at 0.6512. Seeds 1904 and 1911 then trained under Huber loss. Both stopped after epoch 3 because the mean of the three development MAEs was best at epoch 1. The saved weights are that epoch. The inference checkpoint is seed 1904. Its mean validation MAE is 0.6467. Seed 1911 is 0.6443 and is reported beside it.

The network has 71,953 parameters. Gene selection kept 256 genes. Morgan fingerprints use radius 2 and 512 bits. Dropout is 0.1, weight decay is 10⁻⁴, the learning rate is 10⁻³, the batch size is 4,096, and the Huber delta is 1. The epoch cap was 6 and the patience was 2.

The check checkpoint is `.data-cache/interaction/check`. The pilot checkpoints are `.data-cache/interaction/pilot/seed-1904` and `seed-1911`, with `metrics.json` and `split_manifest.json` beside them. They are gitignored. A fresh process reloaded seed 1904 with `weights_only=True` and matched the in-process predictions on a probe batch.

### What has been measured

The machine was Linux 6.12.113+, 4 CPUs, no GPU, PyTorch 2.15.0+cpu. The check took 17.7 seconds and reached 835 MiB peak RSS. Its Huber training loss moved from 0.5629 to 0.5407 to 0.4979. Gradients stayed finite and the reload matched. The pilot took 442.5 seconds and reached 1,205 MiB peak RSS.

Eligible data are the catalog's 477 paired lines, all present in DepMap 24Q4 pretreatment expression (1,673 profiles, 19,193 genes, file MD5 `71794802b750ce77c422dad0720a40af`). HTS002 contributes 4,907,252 observed responses, 1,394 compound names, and 1,396 broad ids. Parsing keeps 1,361 structures and rejects 35. The modeled matrix has 4,786,390 rows. The screen is `HTS002` in `prism_repurposing_secondary_19q4`, Figshare `10.6084/m9.figshare.9393293.v4`. GSE191092 is excluded. Exposure time is null. Training doses in the saved checkpoint run from 2.54521×10⁻⁴ µM to 12.655 µM.

The development split has 1,364,701 training rows, 268 training cell lines, 263 training donor groups, and 577 training scaffolds. Validation has 144 scaffolds and 66 donor groups. The frozen exploratory holdout has 309 scaffolds and 141 donor groups. Rows below are the shared finite rows. A few hundred off-grid doses are absent from that intersection when the training dose median has no bin.

Development validation, mean of the two seeds:

| Slice | Compared rows | Dose median MAE / RMSE | Structure MAE / RMSE | Structure + expression MAE / RMSE | Interaction MAE / RMSE |
| --- | ---: | ---: | ---: | ---: | ---: |
| Unseen scaffold | 482,695 of 483,203 | 0.6941 / 1.2012 | 0.8524 / 1.2838 | 0.8519 / 1.2825 | 0.7201 / 1.2171 |
| Unseen donor | 336,589 of 336,589 | 0.7444 / 1.3061 | 0.8318 / 1.2878 | 0.8309 / 1.2874 | 0.4672 / 0.6960 |
| Both unseen | 118,550 of 118,675 | 0.6901 / 1.1961 | 0.8425 / 1.2772 | 0.8417 / 1.2767 | 0.7313 / 1.2325 |

Saved-epoch MAE for each seed, on every row in the slice: seed 1904 is 0.7285, 0.4709, and 0.7408; seed 1911 is 0.7245, 0.4727, and 0.7356. Mean absolute prediction difference between the seeds is 0.0944, 0.0611, and 0.0990. Both seeds agree on which model family wins each slice.

Compound-level cell-effect MAE, one value per compound after averaging duplicate plates inside a cell:

| Slice | Dose median | Structure | Structure + expression | Interaction |
| --- | ---: | ---: | ---: | ---: |
| Unseen scaffold | 0.4150 | 0.4150 | 0.4140 | 0.4055 |
| Unseen donor | 0.4238 | 0.4238 | 0.4236 | 0.4203 |
| Both unseen | 0.4086 | 0.4086 | 0.4085 | 0.4134 |

At the nominal 10 µM bin, the standard deviation across compounds of one cell pair's predicted difference is 0 for the dose median and the structure model, and about 10⁻¹⁶ for the additive expression model. For the interaction mean it is 0.0282, 0.1322, and 0.1054. The observed differences on those same pairs have standard deviations 0.744, 1.188, and 1.122.

The same pattern appears on the previously inspected frozen holdout, which was not used for training, stopping, or loss selection. Interaction MAE is 0.7365, 0.5531, and 0.7585 against dose-median MAE 0.6949, 0.7390, and 0.7010 on the unseen-scaffold, unseen-donor, and joint slices. Those numbers are exploratory. Reshuffling this holdout is not independent confirmation. The PRISM primary screen was not read for this pilot.

After the pilot, `compound-median` was run on the development slices only. On unseen scaffolds and on the joint slice, no row belongs to a training compound, so the diagnostic matches the dose median (MAE 0.6941 and 0.6901). On unseen donors, every nominal row belongs to a training compound. The training compound-and-dose median has MAE 0.4236 and RMSE 0.6383 on 336,258 nominal rows. The reloaded network mean on those same rows has MAE 0.4672; the seeds are 0.4709 and 0.4727.

### What failed

The interaction network has higher MAE and RMSE than the per-dose median on unseen scaffolds and on unseen scaffolds with unseen donors. That is a negative result for those generalization settings. The additive linear models also have higher MAE than the dose median on every development slice.

On unseen donors with training scaffolds, the network MAE of 0.4672 is lower than the dose median and lower than either linear model. It is higher than the training compound-and-dose median, 0.4236. The gain over the dose-only median is seen chemistry, and a compound-level training median already captures more of it.

Cell-effect error moves by less than 0.01 against the dose median. On the joint slice the network is worse. Predicted drug-dependent cell differences are nonzero, which the additive models do not produce, and they remain much smaller than the observed compound-to-compound spread of those differences.

Training loss kept falling after epoch 1 while the mean of the three validation MAEs rose. Unseen-scaffold error rose and the seen-scaffold slice improved. The stopping rule kept epoch 1. More epochs of this objective fit the training rows further and worsen the unseen-scaffold slices.

### What remains unsupported

- Patient-response inference, including any file that has only passed the expression intake check.
- Confidence intervals.
- Exposure-time or time-course predictions.
- Clinical efficacy, percentage cell death, and tumor shrinkage.
- A claim that similarity to the training chemistry is a probability.
- Mixing GSE191092, or any other bulk RNA assay, into the PRISM labels.
- Use of a cell line or chemistry outside the flagged applicability checks as if it were in the training support.
- Publishing the pilot weights as a released model.

### External validation required

A genuinely untouched dataset with the same response definition, or a pre-registered evaluation that was not inspected while these settings were chosen. Reshuffling the HTS002 frozen holdout, or rescoring the primary screen that was already read for the linear models, does not supply that confirmation.

### Next experiment

The follow-up is reported in [expression-contribution.md](expression-contribution.md). It keeps these scaffold and donor partitions. It does not subtract a compound median from the training target: an unseen compound has no training median, and a held-out response is not available at prediction time. The comparison is a drug-and-dose network, the full network, a constant cell vector, and a factored network whose cell term can be trained on training-cell contrasts. More epochs of the original loss are not the indicated follow-up: after epoch 1 the mean validation MAE rose, and the unseen-scaffold slices got worse while the seen-scaffold slice improved. The expression experiment reaches the same stopping pattern. It does not show a reproducible absolute-error gain from pretreatment expression beyond drug and dose, and it does not justify a larger model. Confirmation still needs a dataset that was not read while these settings were chosen.
