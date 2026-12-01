# Does pretreatment expression add information beyond drug and dose?

This experiment asks one question about the HTS002 interaction-network pilot: after drug structure and dose are available, does DepMap pretreatment expression improve prediction of the PRISM log2 fold change relative to DMSO?

The donor and scaffold partitions are the partitions locked by the pilot. The pilot checkpoints, metrics, and split manifest are not rewritten. New files are written under `.data-cache/expression-ablation/`. Patient-response inference stays unavailable. Exposure duration is not documented for this screen and is not predicted.

## What was fixed before training

The eligible-frame cache previously accepted a file when the source-file metadata matched. It did not record fingerprint length, radius, chirality, the resolved warehouse path, the catalog file hash, or the frame schema. A later run could reuse old fingerprints and record new settings. The cache identity now includes those fields (`FRAME_CACHE_SCHEMA`). A mismatch rebuilds the frame. A fingerprint matrix whose width disagrees with the recorded length is rejected even if the other fields were edited. Saving a checkpoint also rejects a fingerprint matrix whose width disagrees with the checkpoint settings.

Inference checkpoints now carry `manifest.json`. The manifest hashes `state.pt`, `arrays.npz`, and `checkpoint.json`. `arrays.npz` holds the expression matrix, gene statistics, and training fingerprints. The previous `state.pt` checksum did not detect a swapped expression matrix. New checkpoints fail to load when any of those files change. Pilot checkpoints that predate the manifest still load through the state checksum.

An SDF is rejected unless it contains exactly one record and that record parses. A file with one valid molecule and one malformed record is rejected before failed records are discarded.

## Models

All neural models use the pilot's Huber loss, widths, dropout, weight decay, learning rate, batch size, and seeds `1904` and `1911`. Early stopping uses the unweighted mean of absolute error on the three development slices, restricted to finite labels and nominal doses. The maximum is six epochs and patience is two. The exploratory frozen holdout is not used for stopping or selection.

| Label | Predictor |
| --- | --- |
| A | Training per-dose median |
| B | Training compound-and-dose median. A compound absent from training uses the per-dose median |
| C | Drug-plus-dose network. It has no cell encoder and no expression input |
| D | Full drug-plus-cell-plus-dose network |
| E | The full architecture, trained and evaluated with a constant cell vector |

The constant vector is the zero vector in the training-cell z-score space, which is the training-mean expression profile. Setting `use_interactions=False` on the full network is not model C or model E. That switch only removes explicit product features. The nonlinear head still receives concatenated drug and cell embeddings.

The factored experimental predictor is

```text
predicted response = drug_and_dose(structure, dose) + cell_dependent(structure, expression, dose)
```

For one compound and dose, the first term is shared, so a contrast between cells trains the second term. Absolute predictions for an unseen compound come from the drug-and-dose term learned on training structures. They do not use a compound median, and they do not use a held-out response. No residual target is formed by subtracting a compound median.

## Contrasts

Contrasts are built from training rows only. Duplicate plate measurements are averaged within a cell. Lines that share `same_donor_split_group` contribute one cell, the lowest cell index, so related lines are not treated as independent donors. Groups with fewer than two donor groups are dropped. Each training step with a positive contrast weight draws 1,024 pairs: compound-dose groups are drawn uniformly, then two distinct donors. The pairs are not stored in advance. The dose input is the nominal concentration. The contrast term uses one shared drug and dose embedding, so dropout in the drug encoder does not create a fake cell difference. Its weight multiplies the mean Huber loss of the cell-response difference.

The weights examined on development data are `0`, `0.25`, and `1`. Selection uses seed `1904` for two epochs with patience one, stops on absolute error, and then ranks the retained epoch by mean compound-macro cell-effect MAE across the three development slices. Ties prefer the lower absolute MAE and then the smaller weight, so the zero-weight control wins a tie. The chosen weight and the zero-weight control are then trained with the full budget. The short selection runs are not the reported checkpoints.

## Metrics

Every comparison on a slice uses one row set: finite labels, nominal dose codes, and finite predictions from every model in that comparison. Excluded rows are counted as nonfinite labels, off-grid doses, or nonfinite predictions. Compound-macro cell-effect error uses those same rows. A compound with only one remaining cell drops out of every model's compound count together.

The report keeps four summaries apart:

- each seed
- the mean and sample standard deviation of the per-seed scores
- the score of the prediction obtained by averaging the seeds
- the full-model seed `1904` checkpoint, which is the checkpoint the research inference CLI loads

The ensemble score is the error of the averaged prediction. It is not the average of the per-seed errors.

Cell-effect error is the mean, across compounds, of the mean absolute error of within-compound cell deviations. It is not optimized to match the observed spread of cell differences. Measurement noise is part of that spread.

Uncertainty for a difference in MAE or RMSE resamples scaffolds and donor groups together. A row's weight is the product of the two draw counts. Cell-effect intervals resample scaffolds of the already computed per-compound errors. They do not recompute within-compound demeaning under a new donor draw. Four hundred draws use seed `1904`. Rows and cell pairs are not treated as independent observations.

## Expression claim

Expression adds reproducible absolute-error value only when all of the following hold on both development slices that contain unseen scaffolds (`val_scaffold` and `val_both`):

- the full ensemble MAE is lower than the drug-plus-dose ensemble MAE, and the resampled 97.5 percentile of that difference is negative
- the same is true against the constant-cell network
- both seeds agree on the sign of the MAE difference versus the drug-plus-dose network
- permuting expression profiles among evaluation cells increases the full ensemble MAE

A gain only on seen scaffolds does not satisfy the rule. Cell-effect error is reported beside the absolute error and does not replace it. The previously inspected frozen holdout is scored once after training and is not part of the rule. Shuffling that holdout would not be a new confirmation set.

The permutation is an evaluation diagnostic. Each evaluated cell receives one other cell's profile, and that profile is used for every drug and dose of the cell. Labels are not changed. Profiles are not permuted during training.

## Reloadable checkpoints

The inference checkpoint is

```text
.data-cache/expression-ablation/full/seed-1904
```

The other trained directories are `drug-dose/`, `constant-cell/`, `factored-contrast-0/`, and, when the selected weight is not zero, `factored-contrast-<weight>/`. Each seed directory contains `state.pt`, `arrays.npz`, `checkpoint.json`, and `manifest.json`. The existing CLI loads the full interaction checkpoint. It does not load the drug-dose or factored families. The constant-cell checkpoint reloads the training-mean vector rather than the observed profiles.

## Run

Command, from the repository root, with the local PRISM warehouse and DepMap cache already present:

```bash
python3 -u src/expression_contribution.py run
```

The process used 4 CPUs, no GPU, and PyTorch 2.15.0+cpu. It finished in 377.5 seconds with a peak resident set of 2,637 MiB. It did not download the PRISM or DepMap files. The locked split manifest SHA-256 is `5cbb860268f4be2e6b301b663d1271761e64da0cc5ecbb2244c0b554ffbcdd78`. The pilot checkpoint `state.pt` remained `c564ed1e82b579834d42ae3affee06d82d0b4c13d859e4d3bf3e08c9bce09665`.

Unit tests covering the cache identity, fingerprint-width rejection, manifest and `arrays.npz` tamper, legacy checkpoint load, malformed SDF, shared evaluation rows, ensemble definition, and contrast construction:

```bash
python3 tests/test_interaction_network.py
python3 tests/test_expression_contribution.py
python3 tests/test_response_model.py
python3 tests/test_cell_contrast.py
```

Those four commands passed: 12, 9, 13, and 6 tests. `.github/workflows/unit-tests.yml` runs the same four files on Python 3.12 and installs the CPU wheel of PyTorch. It does not download the biological matrices.

The reloaded inference checkpoint reproduces its training predictions. Its manifest hashes are:

| File | SHA-256 |
| --- | --- |
| `state.pt` | `72d1667b57719398fd5a5ba876edcd7d06fa928a4ff6d3b1424be965e5b1150a` |
| `arrays.npz` | `15bed67c2f23d6e6f083b1ff66563f10676ad7510bba27340a47cde77e9dcc18` |
| `checkpoint.json` | `8fc42f024c777613ed343c910e58b0788133d4fa7213ce6a84e1a8ce1363d570` |

## Measured results

Pretreatment expression does not add reproducible absolute-error value beyond drug and dose under the pre-specified rule. The joint unseen-scaffold and unseen-donor slice does not separate the full model from the constant-cell control. Every neural model remains worse than the training per-dose median on unseen chemistry. These numbers do not justify a larger model or a patient-response claim.

A negative difference means the first model has lower error. Intervals are the 2.5 and 97.5 percentiles of 400 scaffold-and-donor resamples for row metrics, and of 400 scaffold resamples for cell-effect error.

### Contrast weight

The short seed-1904 run ranked mean development cell-effect MAE, then absolute MAE. Weight 1 was lowest on both.

| Weight | Mean cell-effect MAE | Mean absolute MAE |
| --- | ---: | ---: |
| 0 | 0.4152 | 0.6484 |
| 0.25 | 0.4150 | 0.6440 |
| 1 | 0.4137 | 0.6436 |

The reported factored models were retrained from scratch for both seeds. The contrast index has 5,485 training compound-dose groups and 1,338,220 donor observations. Seven related lines exist among the 477 profiles. After plate averaging, 24,908 compound-dose observations from the non-selected line of a donor were left out of the index. Held-out labels were not used.

Saved epoch is the development absolute-MAE minimum. Training loss was still falling at the last epoch.

| Model | Parameters | Seed 1904 saved epoch | Seed 1911 saved epoch |
| --- | ---: | --- | --- |
| Drug plus dose | 46,225 | 1 of 3 | 3 of 5 |
| Full | 71,953 | 1 of 3 | 1 of 3 |
| Constant cell | 71,953 | 1 of 3 | 2 of 4 |
| Factored, weight 0 | 77,202 | 2 of 4 | 3 of 5 |
| Factored, weight 1 | 77,202 | 1 of 3 | 3 of 5 |

### Development absolute error

Eligible rows are finite labels at nominal doses. No prediction was nonfinite. Off-grid doses were the only exclusions. Unseen-scaffold slices contain no training compound, so the compound-and-dose median equals the per-dose median there. On unseen donors, every evaluated row belongs to a training compound.

| Slice | Rows excluded for dose | A dose median | B compound-dose median | C drug-dose ensemble | D full ensemble | D inference seed 1904 | E constant-cell ensemble |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Unseen scaffold | 508 of 483,203 | 0.6941 / 1.2012 | 0.6941 / 1.2012 | 0.7539 / 1.2498 | 0.7235 / 1.2257 | 0.7401 / 1.2487 | 0.7427 / 1.2379 |
| Unseen donor | 331 of 336,589 | 0.7447 / 1.3066 | 0.4236 / 0.6383 | 0.4552 / 0.6793 | 0.4670 / 0.6911 | 0.4714 / 0.6969 | 0.4590 / 0.6822 |
| Both unseen | 125 of 118,675 | 0.6901 / 1.1961 | 0.6901 / 1.1961 | 0.7505 / 1.2480 | 0.7340 / 1.2401 | 0.7510 / 1.2623 | 0.7395 / 1.2364 |

Each cell is ensemble MAE / RMSE, except the inference column, which is the single checkpoint `predict` loads. Evaluated rows are 482,695, 336,258, and 118,550. Compound counts in the cell-effect table are 249, 689, and 249 for every model.

The ensemble MAE is not the average of the seed MAEs. On unseen scaffolds the drug-dose seed MAEs are 0.7605 and 0.7594 (mean 0.7599), while the averaged prediction has MAE 0.7539. Full-model seed MAEs are 0.7401 and 0.7181 (mean 0.7291); the averaged prediction has MAE 0.7235. Sample standard deviations of the full-model MAE are 0.0156, 0.0008, and 0.0157 on the three slices.

| Slice | Drug-dose seeds | Full seeds | Constant-cell seeds | Factored weight 0 | Factored weight 1 |
| --- | --- | --- | --- | --- | --- |
| Unseen scaffold | 0.7605, 0.7594 | 0.7401, 0.7181 | 0.7487, 0.7486 | 0.7400, 0.7384 | 0.7275, 0.7301 |
| Unseen donor | 0.4687, 0.4530 | 0.4714, 0.4725 | 0.4742, 0.4548 | 0.4509, 0.4471 | 0.4645, 0.4484 |
| Both unseen | 0.7572, 0.7559 | 0.7510, 0.7288 | 0.7458, 0.7451 | 0.7543, 0.7523 | 0.7389, 0.7424 |

### Cell-effect error

Compound-macro cell-effect MAE on the same rows. Models without cell variation match the dose median, as required: a drug-dose network and a constant cell vector assign the same prediction to every cell at a given compound and dose.

| Slice | Dose median and drug-dose | Full ensemble | Inference seed 1904 | Factored weight 0 | Factored weight 1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Unseen scaffold | 0.4150 | 0.4049 | 0.4065 | 0.4069 | 0.4046 |
| Unseen donor | 0.4238 | 0.4200 | 0.4210 | 0.4198 | 0.4190 |
| Both unseen | 0.4086 | 0.4128 | 0.4154 | 0.4133 | 0.4116 |

### Differences

| Comparison | Unseen scaffold | Unseen donor | Both unseen |
| --- | --- | --- | --- |
| Full − drug-dose MAE | -0.0304 [-0.0514, -0.0168] | 0.0119 [0.0059, 0.0173] | -0.0165 [-0.0409, -0.0023] |
| Full − drug-dose RMSE | -0.0241 [-0.0576, -0.0036] | 0.0118 [-0.0008, 0.0241] | -0.0079 [-0.0420, 0.0155] |
| Full − drug-dose cell-effect | -0.0100 [-0.0153, -0.0069] | -0.0039 [-0.0052, -0.0026] | 0.0042 [0.0019, 0.0059] |
| Full − constant-cell MAE | -0.0192 [-0.0339, -0.0084] | 0.0080 [0.0016, 0.0127] | -0.0055 [-0.0202, 0.0043] |
| Constant-cell − drug-dose MAE | -0.0112 [-0.0246, 0.0065] | 0.0038 [0.0027, 0.0051] | -0.0110 [-0.0270, 0.0045] |
| Factored weight 1 − weight 0 MAE | -0.0102 [-0.0190, -0.0018] | 0.0053 [0.0028, 0.0077] | -0.0122 [-0.0220, -0.0041] |
| Factored weight 1 − weight 0 cell-effect | -0.0023 [-0.0033, -0.0013] | -0.0009 [-0.0011, -0.0006] | -0.0017 [-0.0023, -0.0013] |

On unseen scaffolds, both full-model seeds beat the matched drug-dose seeds, the MAE interval versus the drug-dose ensemble is entirely negative, and the MAE interval versus the constant-cell ensemble is entirely negative. On the joint slice, both seeds again beat the drug-dose seeds and the MAE interval versus drug-dose is entirely negative, but the interval versus the constant-cell model includes zero. That failed gate is why the expression rule returns no. On unseen donors with training scaffolds, adding expression increases absolute error relative to the drug-dose network, and the training compound-and-dose median remains lower than every neural model (0.4236 versus 0.4552 and 0.4670).

The cell-effect movement is about 0.01 and changes sign. It is lower for the full model on unseen scaffolds and higher on the joint slice. It does not approach the scale of the observed within-compound variation, which is the 0.41 error of a model with no cell variation.

The contrast objective, at the selected weight of 1, lowers ensemble MAE by about 0.01 relative to weight 0 on the unseen-scaffold slices and raises it on seen chemistry. The cell-effect change is about 0.002. Weight 1 was chosen on development cell-effect, so that development comparison has a small selection advantage. The zero-weight model was still trained and is reported.

### Expression permutation

This diagnostic swaps pretreatment profiles among the cells in a development slice and keeps each swapped profile fixed across drugs and doses. Labels are unchanged. It was not used to choose a weight or an epoch.

| Slice | Cells | Full MAE | Permuted MAE | MAE increase | Cell-effect increase |
| --- | ---: | ---: | ---: | --- | --- |
| Unseen scaffold | 268 | 0.7235 | 0.7449 | 0.0215 [0.0159, 0.0287] | 0.0362 [0.0334, 0.0408] |
| Unseen donor | 67 | 0.4670 | 0.4790 | 0.0120 [0.0032, 0.0206] | 0.0128 [0.0111, 0.0146] |
| Both unseen | 67 | 0.7340 | 0.7388 | 0.0048 [-0.0028, 0.0128] | 0.0078 [0.0059, 0.0109] |

Permutation increases error on unseen scaffolds. On the joint slice the MAE increase is compatible with zero, in the same direction as the failed constant-cell comparison.

### Exploratory frozen holdout

These slices were scored once after training. They did not choose the loss, the epoch, the contrast weight, or the expression rule. They are not a new confirmation set.

| Slice | Evaluated rows | Dose median MAE | Drug-dose MAE | Full ensemble MAE | Inference seed 1904 MAE | Full − drug-dose MAE |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Unseen scaffold | 1,049,007 | 0.6949 | 0.7557 | 0.7388 | 0.7533 | -0.0169 [-0.0251, -0.0082] |
| Unseen donor | 984,059 | 0.7393 | 0.5425 | 0.5539 | 0.5613 | 0.0114 [0.0057, 0.0169] |
| Both unseen | 448,710 | 0.7010 | 0.7620 | 0.7601 | 0.7750 | -0.0019 [-0.0110, 0.0087] |

The compound-dose median on the exploratory unseen-donor slice is 0.5043, still below the drug-dose ensemble at 0.5425 and the full ensemble at 0.5539. About 73.9% of those evaluated rows belong to a training compound. The joint exploratory MAE difference between the full model and the drug-dose model includes zero.

## Checkpoints

Reloadable directories, each with `state.pt`, `arrays.npz`, `checkpoint.json`, and `manifest.json`:

```text
.data-cache/expression-ablation/full/seed-1904
.data-cache/expression-ablation/full/seed-1911
.data-cache/expression-ablation/drug-dose/seed-1904
.data-cache/expression-ablation/drug-dose/seed-1911
.data-cache/expression-ablation/constant-cell/seed-1904
.data-cache/expression-ablation/constant-cell/seed-1911
.data-cache/expression-ablation/factored-contrast-0/seed-1904
.data-cache/expression-ablation/factored-contrast-0/seed-1911
.data-cache/expression-ablation/factored-contrast-1/seed-1904
.data-cache/expression-ablation/factored-contrast-1/seed-1911
```

`full/seed-1904` is the checkpoint used by `python src/interaction_network.py predict`. The research CLI does not load the drug-dose or factored checkpoints. The constant-cell checkpoint serves the training-mean profile. None of these files are published, and patient-response inference remains unavailable.

## What the result does and does not support

Expression is not inert on unseen scaffolds with training donors: the full ensemble beats the drug-dose ensemble there, both seeds agree, permutation hurts, and the constant-cell interval is negative. That gain does not survive the constant-cell control when the scaffold and the donor are both unseen. It reverses on seen chemistry, where a compound-and-dose training median is the stronger baseline. It does not make a neural model better than the per-dose median on new chemistry. The checkpoint the inference command actually loads, seed 1904, is the weaker full-model seed on unseen scaffolds (MAE 0.7401 versus the ensemble 0.7235) and is still well above the dose median.

A larger model is not justified by this run. The saved epoch is early, later epochs reduce training loss while development absolute error rises, and the cell-effect change is about a hundredth of a log2 fold change. The remaining requirement is a dataset that was not read while these partitions and settings were chosen. Reshuffling the frozen HTS002 holdout, or rescoring the primary screen that was already inspected, does not supply that confirmation. Exposure duration is still unknown, and the output is still a PRISM log2 fold change relative to DMSO.
