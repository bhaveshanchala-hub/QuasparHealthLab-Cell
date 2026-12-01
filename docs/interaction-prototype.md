# Experimental tumor-response components

This prototype provides local expression-file validation and a numerical model
that can represent drug-dependent cell responses. It does not predict whether a
medication will work for a patient. No biologically trained interaction weights,
patient-response checkpoint, calibrated intervals, or clinical recommendations
are included. The existing frozen PRISM catalog and its results are unchanged.

## Run the software demonstration

From the repository root, with the requirements installed:

```sh
python src/interaction_model.py --synthetic-demo
python -m unittest discover -s tests -p 'test_interaction_prototype.py' -v
```

The demonstration fits on 15 synthetic drugs and 15 synthetic cells, then tests
on five different synthetic drugs and five different synthetic cells. Synthetic
descriptors are random numbers, not real structures or patient profiles. The
response formula intentionally contains the same interactions the model can
learn. Its error measures software behavior only. It is not a PRISM benchmark,
evidence of biological accuracy, or evidence of molecular scaffold generalization.

## Model interface

`InteractionRegressor.fit(drug, cell, dose_um, response)` accepts row-aligned
numerical matrices, positive dose values, and measured responses. `predict`
accepts the same descriptor schema. Training uses standardized ridge regression
with an unpenalized intercept. Scaling is fitted on training rows only.

For drug vector d, cell vector c, and l = log10(dose in micromolar), the feature
vector is `[d, c, l, d⊗c, d*l, c*l, (d⊗c)*l]`. The outer product d⊗c allows a
drug to change the ranking of two cells. Dose interactions allow the predicted
cell difference to vary with dose. Setting `interactions=False` supplies the
additive comparison. This is a conventional interaction baseline, not a new
physical law, LLM, atomistic simulator, or full virtual cell.

Inputs must be compact descriptors: the feature cap defaults to 2,048. Fit any
gene selection, PCA, molecular encoders, and hyperparameters on development
data only. The API checks dimensions but cannot detect reordered feature names;
callers must preserve the exact encoder and feature schema. There is no model
serialization or production inference interface yet. Raw DNA/VCF files, proteins,
peptides, drug combinations, exposure-time extrapolation, and clinical outcomes
are not modeled by these components.

## Validate a local expression file

Store private files outside the repository or in the gitignored `unpublished/`
directory. The importer makes no network requests and does not save the profile.
Gitignore is not a substitute for authorized institutional storage or access
control. Use synthetic inputs for public demonstrations.

The CSV must have exactly `gene_id,value` columns. Gene IDs must be unversioned
Ensembl gene identifiers; values must already be finite, nonnegative
`log2(TPM+1)`. Metadata is a JSON object, for example:

```json
{
  "schema_version": 1,
  "normalization": "log2(TPM+1)",
  "gene_id_namespace": "ensembl_gene_id_without_version",
  "tissue": "synthetic",
  "disease": "synthetic",
  "assay": "bulk RNA-seq"
}
```

Supply a JSON list of expected gene IDs, in the intended model input order:

```sh
python src/tumor_profile.py --expression unpublished/expression.csv --metadata unpublished/metadata.json --genes unpublished/genes.json
```

All expected genes must be present exactly once. Extra valid genes are ignored;
missing genes, duplicate IDs, malformed rows, nonfinite values, negative values,
and all-zero required profiles are rejected. Normalization is a declaration,
not something the importer can verify from the numbers. No automatic ID mapping
or conversion of counts/VCF into expression is performed. The current PRISM
expression pipeline uses a different source naming convention: a verified gene
mapping and fitted encoder are still required to connect these components.

Successful intake reports `schema_validated_only`, never patient suitability.
It does not feed a real patient into the synthetic demonstration.

## Evidence needed before biological use

The next benchmark must compare the interaction model against the frozen median
and additive baselines on identical eligible response rows, reporting abstention
separately. Keep donor groups, compound scaffolds, preprocessing, and tuning
separated appropriately. Existing test results have already been inspected;
further work on those splits is exploratory and requires a fresh confirmation
set. Cell-pair intervals need calibration for that specific target and population;
the current model ships no intervals.

Patient-derived cultures or organoids with pretreatment profiles and measured
drug responses would enable an external evaluation. Define dose, exposure time,
assay endpoint, controls, and replicates with the collaborating laboratory before
collecting data. A model trained on cancer cell lines cannot establish patient
benefit without that additional evidence.
