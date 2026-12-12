# Can expression predict donor differences for known compounds?

**Version 0.2.0** (`qhl-hts002-donor-signal-diagnostic-0.2.0`). This version
corrects the 0.1.0 draft. Every 0.1.0 result named in
[Superseded 0.1.0 results](#superseded-010-results) is **superseded** and should
not be cited.

The diagnostic asks one bounded question about the HTS002 development data: for
a known compound at a matched dose, do independent donor cell lines differ in
PRISM log2 fold change in a way that pretreatment DepMap expression predicts,
beyond a drug-and-dose median or a tissue label?

It is a CPU, linear experiment. It does not enlarge or retrain the interaction
network. It reuses the locked pilot partition and checks it against the
recorded split-manifest SHA-256. New analysis uses **development data only**:
rows whose compound scaffold and donor group both sit on the development side
of the outer split. Exploratory model evaluation uses the existing unseen-donor
development slice (`val_donor`: training scaffolds, unseen donor groups). The
frozen holdout is not scored, and version 0.2.0 does not read its replicate
measurements. Patient-response inference stays unavailable. Exposure duration
is undocumented for this screen and is not predicted. The output is a PRISM
log2 fold change relative to DMSO, not a clinical effect.

Code: [`src/donor_signal_diagnostic.py`](../src/donor_signal_diagnostic.py).
Tests: [`tests/test_donor_signal_diagnostic.py`](../tests/test_donor_signal_diagnostic.py).

## Inputs and provenance

The repository ships source, tests, the catalog CSVs, and model cards. It ships
no trained weights, split manifests, metrics, or matrices; `.gitignore`
excludes `.data-cache/`, `.geo-cache/`, and `unpublished/`. Every cache below
was rebuilt locally from the public sources and checked against the
publishers' MD5s.

| Input | Provenance |
| --- | --- |
| PRISM 19Q4 secondary warehouse (replicate-collapsed matrix and treatment table) | Figshare 9393293 v4, MD5-verified |
| PRISM 19Q4 replicate-level matrix and treatment table | Figshare 9393293 v4 file ids 20237730 (`75ec9780…`) and 20237760 (`bd7bd6f2…`), MD5-verified |
| Replicate aggregation | Broad's [`secondary_processing_script.R`](https://github.com/broadinstitute/repurposing/blob/8494cdc5876a7631afa6115a7263fda55e54e15d/secondary_processing_script.R), commit `8494cdc5` |
| DepMap 24Q4 expression | figshare+ 27993248 v1, MD5 `71794802…` |
| Locked pilot partition | reproduced; split-manifest SHA-256 `5cbb860268f4be2e6b301b663d1271761e64da0cc5ecbb2244c0b554ffbcdd78` (asserted at load) |

The partition has 1,364,701 training rows and 336,589 `val_donor` rows (66
unseen donor groups; 263 training donor groups). Development data are 335 cell
lines and 938 compounds (2,303,168 finite replicate-collapsed cell × column
entries).

## Stage 1 — measurement alignment

`python src/donor_signal_diagnostic.py audit`

**Dose alignment (unchanged rule).** All 1,396 HTS002 compounds have eight
columns forming a 4-fold series (median consecutive ratio 4.00000; range
3.99998–4.00007). The nominal 10/4^k grid is a label: across compounds one
nominal bin spans up to 3.66-fold (4.0-fold including GGTI-298), because each
series is centred on its own top dose. Within one compound each nominal bin is
one shared column, so a donor contrast compares identical published
concentrations. The rule excludes a (compound, bin) contrast that is off-grid
(|log10 deviation| > log10 2) or maps to more than one concentration. It
excludes one compound, GGTI-298 (`BRD-K19669037-001-01-1`).

**How Broad collapses replicates.** `secondary_processing_script.R` groups
replicate wells by `row_name, perturbation_type, screen_id, compound_plate,
broad_id, dose` and takes `median(log2.Viability.cb, na.rm = TRUE)`, where
`log2.Viability.cb` is the ComBat-corrected log2 viability. The same corrected
value is written per well as the replicate-level matrix. The 0.1.0 audit
averaged replicates with a mean and keyed them on compound and dose only.

**Median reconstruction (development rows).** Matching key: cell, screen,
compound plate, compound, and concentration. Row identifiers (cell
`row_name`, DepMap ID, collapsed column) and replicate identifiers (the
replicate column names) are kept in a private table,
`.data-cache/donor-signal-diagnostic/replicate_reconstruction.npz`.

| Check | Result |
| --- | ---: |
| Collapsed development columns (keys) | 7,504 |
| Keys matched by identical text / by identical number in another spelling (`6.1034e-4` vs `0.00061034`, `10` vs `10.0`) | 5,696 / 1,808 |
| Keys matched only within a tolerance, ambiguous, or unmatched | 0 / 0 / 0 |
| Compound-concentrations on more than one compound plate | 0 |
| Replicate wells per key | 3 (every key) |
| Wells assigned to more than one key; keys with mixed identity or a repeated plate-well | 0; 0 |
| Wells listed in metadata but absent from the replicate matrix | 2 (2 keys) |
| Collapsed cell × key entries | 2,513,840 |
| Published finite and reconstruction finite | 2,303,168 |
| Published missing and no finite well | 210,672 |
| Published missing but a finite well, or the reverse | 0, 0 |
| Entries with 0 / 1 / 2 / 3 finite wells | 210,672 / 405,651 / 619,440 / 1,278,077 |
| **Median reconstruction vs published**: max abs difference | **6.5 × 10⁻¹¹** (all 2,303,168 within 10⁻⁶) |
| Mean aggregation vs published (contrast): within 10⁻⁶; median / p99 / max abs difference | 44.5%; 0.015 / 0.53 / 2.31 |

The median collapse reproduces every published development label to
floating-point precision. The mean does not: it agrees only where one or two
wells are finite.

**Replicate variability, reported directly.** Development entries with at
least two finite wells (n = 1,897,517), log2 fold change:

| Quantity | p25 | median | p75 | p90 | mean |
| --- | ---: | ---: | ---: | ---: | ---: |
| Within-entry sample SD | 0.196 | 0.349 | 0.562 | 0.825 | 0.425 |
| Within-entry range (max − min) | 0.337 | 0.614 | 0.998 | 1.470 | 0.748 |
| \|well − entry median\| (all finite wells) | 0.000 | 0.134 | 0.379 | 0.695 | 0.259 |

The SD is largest at the highest concentration (nominal 10 µM: median 0.466,
mean 0.596) and falls to a median of about 0.32–0.33 at the four lowest
concentrations. Entries with two finite wells have a median SD of 0.289; those
with three have 0.373.

**Metric-specific noise: unknown.** No noise floor is estimated for the scored
cell-effect metric. That metric is a compound-macro mean of absolute
differences between label and predicted deviations from a (compound, dose)
group mean. A justified estimate would need (1) the distribution of a median of
one to three wells, not a Gaussian mean; (2) propagation through group-mean
centring, whose effect depends on group size; (3) a way to separate noise from
model error inside an absolute value; (4) a weighting over compounds, doses and
cells whose replicate variability differs; (5) a dependence model, because
wells share detection plates and pools and are ComBat-corrected per condition
across cells; and (6) uncertainty for the result. None of these has been
established, so the quantity is marked unknown.

## Stage 2 — positive-control panel (descriptive)

`python src/donor_signal_diagnostic.py panel`

Five published associations from Corsello et al. (2020), *Nat Cancer*
([PMC7328899](https://pmc.ncbi.nlm.nih.gov/articles/PMC7328899/)), declared
before any 0.2.0 result was computed. They are literature-informed diagnostics
on previously studied data, not validation and not discoveries. Every member is
reported. Spearman (averaged tied ranks) between the gene's expression and each
cell's mean on-grid log2 fold change uses development rows only.

| Member (published direction) | `broad_id` | Status | Gene | Spearman (cells) | Sign as published? |
| --- | --- | --- | --- | ---: | :---: |
| tepoxalin (high ABCB1 → sensitivity) | `BRD-K89714990-001-01-5` | analysed | ABCB1 | −0.183 (326) | yes |
| docetaxel (high ABCB1 → resistance) | `BRD-K30577245-341-01-9` | analysed | ABCB1 | +0.228 (325) | yes |
| paclitaxel | `BRD-K62008436-001-22-1` | analysed | ABCB1 | +0.252 (325) | yes |
| vincristine | `BRD-K12251893-065-04-7` | analysed | ABCB1 | +0.205 (333) | yes |
| vinorelbine | `BRD-K69280563-001-01-8` | excluded: structure not in the modeled frame | ABCB1 | — | — |
| carfilzomib | `BRD-K15179879-001-03-2` | analysed | ABCB1 | +0.270 (323) | yes |
| disulfiram (low MT1E/MT2A → sensitivity) | `BRD-K32744045-001-31-2` | excluded: scaffold in frozen holdout | MT1E, MT2A | — | — |
| anagrelide (high PDE3A → sensitivity) | `BRD-K62200014-003-10-5` | analysed | PDE3A | −0.180 (314) | yes |
| zardaverine | `BRD-K37561857-001-15-5` | excluded: scaffold in frozen holdout | PDE3A | — | — |
| tanaproget | `BRD-K99604664-001-01-1` | analysed | PDE3A | −0.185 (326) | yes |
| AG-1296 | — | excluded: not in HTS002 | PDE3A | — | — |
| DCEBIO | `BRD-K89299012-001-06-0` | excluded: scaffold in frozen holdout | PDE3A | — | — |

All seven analysed associations have the published sign. Three of the four
biomarker genes fall below the 256-gene training-variance cut used by the
interaction network: ABCB1 (rank 1,243), MT2A (388), and PDE3A (3,721); MT1E
(rank 11) is kept. The 0.1.0 panel also reported disulfiram, zardaverine and
DCEBIO. Their scaffolds are in the frozen holdout, so those correlations used
frozen-holdout rows; they are withdrawn.

## Stage 3a — known-drug test (drug-specific models)

`python src/donor_signal_diagnostic.py known-drug`

A single cell-constant offset cannot represent an association that points one
way for tepoxalin and the other way for taxanes: averaging the two drugs'
residuals cancels the gene. This test fits **separate models per compound**, so
a gene's coefficient can differ, and its sign can flip, between compounds.

**Model form.** For one compound, the prediction is `m_d + f(cell, dose)`.
`m_d` is the training median at the nominal dose. `f` is a ridge regression on
`[x, x·z]`: standardized cell features `x` and their interaction with the
standardized log10 concentration `z`. Design columns and the target are centred
on the training rows, so `f` only redistributes the level between cells and
every model keeps the compound-dose median as its level.

| Model | Features `x` |
| --- | --- |
| compound-dose median | none (`f = 0`) |
| drug-specific tissue baseline | one-hot OncoTree lineage of the training cells (an unseen lineage gets `f = 0`) |
| compact biomarker | the member's declared gene(s): ABCB1, or PDE3A |
| bounded broader expression | the 50 or 200 genes with the largest \|Pearson r\| with the training cells' mean residual, screened from all 19,193 genes |
| retained global cell-offset ridge | compound-dose median plus one cell-constant offset from 256 variance-selected genes, fit on every training compound |

**Selection and isolation.** Settings (penalty 10⁰–10⁵; 50 or 200 genes) are
chosen by pooled row MAE over five inner folds of training donor groups only;
ties go to stronger shrinkage. Inside **every** inner fold the compound-dose
median, the residual target, the gene screen, imputation, scaling, the dose
standardization and the tissue levels are refit from that fold's rows. The
retained global baseline refits its compound-dose median, per-cell target,
variance gene selection, imputation and scaling inside each of its inner folds.
Eligibility rules, fixed before the run: scaffold in the training partition,
at least 30 training cells, 10 training donor groups and 10 unseen-donor cells,
and the declared biomarker genes present.

**Panel members.** Seven are eligible: tepoxalin, docetaxel, paclitaxel,
vincristine, carfilzomib, anagrelide and tanaproget (251–267 training cells and
63–66 unseen-donor cells each). Excluded: vinorelbine (structure not in the
modeled frame), disulfiram, zardaverine and DCEBIO (scaffold in the frozen
holdout, not reopened), and AG-1296 (not in HTS002). With disulfiram excluded,
MT1E and MT2A are not tested. No scored row was dropped for a non-finite
prediction.

**Cell-effect MAE on identical rows** (deviation from the (compound, dose)
group mean; lower is better):

| Compound (rows / cells) | median | drug tissue | biomarker | bounded expression | global ridge |
| --- | ---: | ---: | ---: | ---: | ---: |
| tepoxalin (525 / 66) | 0.3250 | 0.3248 | 0.3225 | 0.3245 | 0.3251 |
| docetaxel (510 / 64) | 0.8536 | 0.8251 | 0.8403 | 0.7956 | 0.8534 |
| paclitaxel (508 / 64) | 0.8681 | 0.8601 | 0.8538 | 0.8275 | 0.8679 |
| vincristine (521 / 66) | 0.9905 | 0.9586 | 0.9700 | 0.9279 | 0.9903 |
| carfilzomib (385 / 65) | 1.0835 | 1.0799 | 1.0791 | 1.1037 | 1.0836 |
| anagrelide (504 / 63) | 0.3761 | 0.3746 | 0.3695 | 0.3683 | 0.3759 |
| tanaproget (520 / 65) | 0.3435 | 0.3426 | 0.3413 | 0.3394 | 0.3434 |
| **compound macro (7 / 3,473 rows)** | **0.6915** | **0.6808** | **0.6824** | **0.6695** | **0.6914** |

Pooled differences in compound-macro cell-effect MAE, with 95% percentile
intervals from 1,000 paired resamples of the 66 unseen donor groups (group means
recomputed in every draw; negative favours the first model; intervals are not
adjusted for the number of comparisons):

| Comparison | Difference | Interval |
| --- | ---: | --- |
| drug tissue − median | −0.0107 | [−0.0203, −0.0007] |
| biomarker − median | −0.0091 | [−0.0182, −0.0012] |
| bounded expression − median | −0.0219 | [−0.0395, −0.0037] |
| bounded expression − global ridge | −0.0218 | [−0.0394, −0.0036] |
| **biomarker − drug tissue** | +0.0015 | **[−0.0095, +0.0127]** |
| **bounded expression − drug tissue** | −0.0113 | **[−0.0293, +0.0069]** |
| global ridge − median | −0.0001 | [−0.0002, +0.0000] |

Per compound, bounded expression beats the median on docetaxel, paclitaxel
and vincristine (intervals below zero) and is worse on carfilzomib (+0.0201
[+0.0020, +0.0399]; +0.0238 [+0.0052, +0.0435] against drug tissue). No
expression model's interval against drug tissue lies below zero for any single
compound.

Mean within-dose Spearman between label and prediction (8 doses per
compound): the compound-dose median is undefined for every dose (constant
prediction, counted, not scored as zero). Drug tissue ranges 0.02–0.25,
biomarker 0.08–0.16, bounded expression −0.11 to 0.33, and the global ridge
−0.06 to 0.16.

**Training coefficients of the compact biomarker model** (per SD of
expression, at the mean log concentration; selected penalty 10³ for every
compound):

| Compound | Gene | Coefficient | Published sign |
| --- | --- | ---: | :---: |
| tepoxalin | ABCB1 | −0.034 | − (match) |
| docetaxel / paclitaxel / vincristine / carfilzomib | ABCB1 | +0.142 / +0.164 / +0.203 / +0.175 | + (match) |
| anagrelide / tanaproget | PDE3A | −0.093 / −0.060 | − (match) |

The ABCB1 coefficient is negative for tepoxalin and positive for the four
ABCB1-resistance drugs: the drug-specific models keep the opposite effects a
pooled target averages away. These are in-sample descriptions, not mechanism.

**Result.** On the seven eligible panel compounds, drug-specific models beat
the compound-dose median and the retained global ridge, whose offsets are
shrunk to nearly zero. The gain over the median is matched by a drug-specific
tissue baseline: neither the compact biomarker model nor the bounded
expression model reproducibly beats drug tissue (both intervals include
zero). Expression adds no demonstrated value beyond drug-specific tissue on
this slice. The slice has been inspected by earlier experiments, the intervals
are unadjusted, and seven compounds is a small panel, so this is exploratory.

## Stage 3b — retained global cell-offset ridge

`python src/donor_signal_diagnostic.py run`

The 0.1.0 comparison is kept as a baseline and rerun with every label-derived
artifact refit inside each inner fold and with the corrected rank statistic.
It scores 335,998 eligible rows of the unseen-donor slice (67 cells, 66 donor
groups, 688 compounds with a defined cell effect; one cell has an unseen
lineage and gets a tissue offset of 0).

| Model | Selected α (grid) | Row MAE | Compound-macro MAE | Cell-effect MAE | Within-group Spearman |
| --- | --- | ---: | ---: | ---: | --- |
| compound-dose median | — | 0.4237 | 0.4262 | 0.4241 | undefined: 5,481 constant-prediction groups, 1 group < 3 cells |
| tissue-aware | — | 0.4252 | 0.4276 | 0.4254 | 0.005 (5,481 groups) |
| expression ridge, 19,193 genes | 10⁵ (strongest) | 0.4236 | 0.4261 | 0.4239 | 0.043 |
| expression ridge, 256 genes | 10⁵ (strongest) | 0.4236 | 0.4261 | 0.4240 | 0.046 |
| biomarker compact, 4 genes | 10³ (strongest) | 0.4237 | 0.4262 | 0.4241 | −0.007 |

Cell-effect MAE differences, 300 paired donor resamples:

| Model | − tissue-aware | − compound-dose median |
| --- | --- | --- |
| expression ridge, 19,193 genes | [−0.0038, +0.0007] | [−0.0013, +0.0009] |
| expression ridge, 256 genes | [−0.0034, +0.0002] | [−0.00012, +0.00001] |
| biomarker compact | [−0.0033, +0.0003] | [−0.0001, +0.0001] |

Every global ridge selects the strongest penalty in its grid, so the optimum
may lie at still stronger shrinkage, i.e. at the median itself. No global
expression model beats the compound-dose median.

## Stage 4 — stricter, versioned expression claim rule

The v1 rule in [`expression-contribution.md`](expression-contribution.md) and
its historical result (expression adds no reproducible absolute-error value
beyond drug and dose) are unchanged; `src/expression_contribution.py` is not
modified.

`strict_expression_claim_v2` is for future experiments. It reads the schema
that `expression_contribution.run_experiment` writes:
`development[slice].models[family].per_seed["family/seed"].mae`,
`development[slice].differences[label].mae`, and
`expression_permutation.slices[slice].differences.permuted_minus_full.mae`.
On both unseen-scaffold development slices it requires:

- the protocol's seeds equal the declared seeds (1904, 1911), and every one of
  `full`, `drug_dose` and `constant_cell` reports a finite MAE for exactly those
  seeds;
- each declared seed's `full` MAE is below both comparators for the same seed;
- a finite estimate and 2.5/97.5 percentiles for `full_minus_drug_dose`,
  `full_minus_constant_cell` and `permuted_minus_full`;
- three one-sided tests per slice (m = 6): full − drug-plus-dose < 0, full −
  constant-cell < 0, permuted − full > 0. The p-value is the bootstrap p-value
  (1 + draws on the null side of zero) / (B + 1) from stored resampling draws,
  or a reported one-sided p-value for the same alternative. Each test must
  reject at the Bonferroni level 0.025 / 6 with an estimate of the matching
  sign, so at least 239 draws are needed. Bonferroni controls the familywise
  error of the six gate decisions; the claim needs every gate, so it is also a
  conservative intersection-union test.

Missing seeds, a non-finite comparator, a missing interval, or missing draws or
p-values return **`insufficient_evidence`**; only `supported` sets
`expression_adds_value`. The 0.1.0 widening factor `1 + log(m)/log(2)` had no
statistical basis and is removed. The expression-contribution report stores
percentile endpoints but not its resampling draws or p-values, so v2 returns
`insufficient_evidence` on that schema (tested with a report built by
`expression_contribution.assemble_slice` and `_conclusion`). That report is not
present in this checkout, and `claim-v2` also fails closed on a missing file.

Two guardrails are unchanged: a global expression permutation raising error is
an evaluation diagnostic, not proof of mechanism, and the factored neural heads
are not uniquely identified biological drug and cell effects.

## Stage 5 — bundle for a blinded evaluation

[`src/known_drug_bundle.py`](../src/known_drug_bundle.py) saves the seven
known-drug compounds' fitted models for a blinded test on partner data. The
partner-facing requirements are in
[`partner-data-specification.md`](partner-data-specification.md).

**Contents.** For each compound the bundle holds four models: the
compound-dose median, the drug-specific tissue baseline, the compact biomarker
model and the bounded-expression model. Each model is saved with its training
medians for imputation, means and standard deviations, dose standardization,
design-column means and coefficients. The bundle also records gene
identifiers (symbol and Entrez ID), the 21 training lineages, and the eight
tested concentrations with their training medians. It keeps the inner-fold
selection records, the compound identity (Broad ID, SMILES, InChIKey of the
recorded and largest-fragment structures) and a fixed evaluation plan. These
are exactly the objects that Stage 3a fitted on the training partition and
scored; `known_drug_test(keep_fitted=True)` hands them over. The fitted models
are not refit on further data. Arrays are stored without pickles, and every
array and the manifest are checked against SHA-256 digests at load. A bundle
version holds one content. Version `qhl-hts002-known-drug-models-0.2.0` has
content SHA-256 `1429a972c134447bb849806ae7e82530c1e545b00821a6460e712a9f924d02ec`
(168 arrays, 400 KB). It lives in `.data-cache/known-drug-bundle/` and is not
committed.

**Prediction without labels.** `predict` reads `requests.csv`, `cells.csv` and
`expression.csv` and refuses any column outside the specification, so a
response column cannot be passed. It writes `predictions.csv` (write-once) and
`prediction_record.json`. The record holds the UTC time and the SHA-256 of the
bundle, code, every input and the predictions. A model is withheld, with a
reason, when:

| Situation | Status |
| --- | --- |
| Compound ID is not a bundle compound, or its InChIKey matches only on the first block | `unknown_compound` (all models) |
| Concentration is more than 10% from every tested concentration of that compound; no interpolation or extrapolation | `unsupported_dose` (all models) |
| Unit is not M, mM, µM, nM or pM, or the value is not a positive number | `invalid_concentration` |
| A required gene column is absent, or its value is not finite; nothing is imputed | `missing_genes` (that expression model) |
| Cell is absent from the expression file, or from the cells file | `missing_expression`, `unknown_cell_model` |
| Lineage is blank | `missing_lineage` (tissue model). A lineage absent from training returns the median, as in Stage 3a |

Genes are matched by Entrez ID unless `--gene-key symbol` is given. Mean
|standardized expression| above 3 for the bounded model raises
`expression_scale_check`, a sign of a normalization mismatch. `check` reports
the same compatibility from metadata and gene identifiers alone. It also
counts the independent donor groups per drug and flags unstated donor overlap
and invalid exposure times.

**Scoring protocol 2 and the partner receipt.** The models, the bundle (same
content SHA-256) and the evaluation predictions are unchanged. Scoring protocol
`qhl-known-drug-scoring/2` adds rules on top of the plan stored in the bundle,
and each prediction record fixes the protocol's version and SHA-256.

- **Label matching:** one label per predicted request. Duplicate, unexpected or
  blank request IDs stop scoring. `reconciliation.csv` gives every request one
  status: eligible, or the first of `prediction_withheld`, `label_missing`,
  `label_not_finite`, `donor_overlaps_training`, `donor_overlap_unknown`,
  `no_donor_group` or `exposure_invalid`. `score.json` counts them and
  checks that they add up to the number of requests.
- **Exposure time:** numbers are compared as hours, so `24` and `24.0` are one
  group. Blank, `unknown` or `NA` stays `unknown` and forms its own group. Any
  other text excludes the row.
- **Independent analysis:** only cell models whose `overlaps_training_donors`
  is `no`. Blank, `unknown`, a missing column, or disagreeing columns exclude
  the model. The older `overlaps_training_cell_lines` column is still read.
- **Minimum information:** a drug enters the pooled comparison only with at
  least 10 independent donor groups that have a cell model in a group (drug,
  concentration, exposure, batch) of two or more. Each drug's eligible and
  contributing donor groups are reported. With no such drug, or fewer than
  1,000 resampling draws, a verdict is "insufficient evidence", never a
  negative result. The answer is "expression helps" only if one expression
  model beats both baselines.
- **Receipt:** before releasing labels, the partner runs `receipt` on the record
  it received and keeps the output: the record's SHA-256, the acknowledgement
  time and, optionally, the labels file's SHA-256. `score` refuses to run
  unless the record matches its own hash and the receipt's digest, the
  predictions, cells file, bundle and protocol match the record, the labels
  match the receipt (if committed), and record time ≤ acknowledgement < label
  release ≤ scoring time. The software cannot verify that the times are true,
  that the receipt was kept independently, or that no response was shared
  earlier. Those depend on the partner and are listed in every `score.json`.

**Scoring protocol 3.** New prediction records fix `qhl-known-drug-scoring/3`
(SHA-256 `534e7b9e…a572`). The bundle and its models are unchanged. Records
made under protocol 2 are still scored under protocol 2 (its text and SHA-256
`7180077f…8b9` are unchanged), and receipts written before protocol 3 are
still accepted. Protocol 3 adds:

- **Donor-level clearance:** a donor group is scored only if every cell model
  of that donor in the cells file states `no`. Cells of one donor that
  disagree exclude the whole donor; they are reported as
  `donor_overlap_contradictory`, with each cell's statement.
- **Exact counts:** each drug's `n_rows_in_comparison` equals its
  `reconciliation.csv` lines marked `in_primary_comparison = yes`, and is zero
  for a drug with insufficient evidence. Rows that would have contributed are
  counted separately (`n_rows_contributing`). Scoring stops if the counts
  disagree. `reconciliation.csv` now carries the Broad ID and assay batch.
- **Frozen bundle:** `score` needs `--bundle`, which must pass its own
  SHA-256 checks and be the bundle named in the record. A partner-study verdict
  also needs the bundle registered as frozen for the study
  (`1429a972…4d02ec`) and a cohort not labelled synthetic. Anything else is
  labelled "rehearsal only: no partner-study verdict".
- **Receipt format 2:** the receipt names the scoring protocol and its
  SHA-256, which must equal the record's.

Five SYNTHETIC regression tests cover these cases (`Protocol3Test`).

**Reload check.** `export` refit through `known_drug_test` reproduces the
existing evaluation (`known_drug_metrics.json`). All 116 per-compound metrics,
pooled metrics and resampling interval endpoints match, with maximum absolute
difference 0. `verify` then ran as a separate process that did not import the
training code. It reloaded the bundle and predicted from label-free
partner-format files: 3,473 unseen-donor development rows, 67 cells with
anonymized IDs, and compounds identified by InChIKey.

| Model | Rows | Bitwise equal to the evaluation predictions | Max abs difference |
| --- | ---: | ---: | ---: |
| compound-dose median | 3,473 | 3,473 | 0 |
| drug-specific tissue | 3,473 | 3,473 | 0 |
| compact biomarker | 3,473 | 3,473 | 0 |
| bounded expression | 3,473 | 3,473 | 0 |

Recomputing the per-compound cell-effect MAE, row MAE and within-dose Spearman,
plus the pooled metrics, from the reloaded predictions with the bundle's own
scorer reproduced 92 reported values. The maximum difference was 2.2 × 10⁻¹⁶,
from summation order. Pooled cell-effect MAE: 0.6915 (median), 0.6808
(tissue), 0.6824 (biomarker) and 0.6695 (bounded expression). These are
development rows with known labels, so this is a reproduction check, not a
blinded result.

After the scorer change, `verify` was run again. The reload check still
passes: 3,473 rows per model are bitwise equal, and the 92 metrics differ by
at most 2.2 × 10⁻¹⁶.

**SYNTHETIC rehearsal.** `synthetic-cohort` writes partner files that are not
measurements. Expression is drawn from the training means and standard
deviations, and labels do not depend on expression or lineage. The default
cohort has 30 donor groups, 36 cell models and 2,018 requests. It includes an
overlapping donor, an unstated one, an unseen lineage, unknown exposure, `72`
next to `72.0`, an unknown compound, an unsupported dose, 3 missing labels and
1 `NA` label. A full rehearsal (`check`, `predict`, `receipt`, `score`) accounted for all
2,018 requests. 1,900 were eligible. The 118 exclusions were 2 withheld
predictions, 3 missing and 1 non-finite label, 56 overlapping-donor rows and
56 unstated-overlap rows. 1,844 rows from 33 cell models and 27 independent
donor groups entered the comparison; each drug had 28 eligible and 27
contributing donor groups. The SYNTHETIC answer was "not demonstrated", as
expected for labels without expression signal. A 6-donor SYNTHETIC cohort gave
"insufficient evidence" (3 contributing donor groups per drug). On copies of
the files, an edited record, a re-hashed edited record, labels released before
acknowledgement and a duplicated label were each refused. None of these
results is evidence about the models.

Runtime on 4 CPUs: `export` 39 s (including the 1,000-draw known-drug test),
`verify` 0.65 s, and `score` 4.6 s for the 2,018-request SYNTHETIC cohort
(1,000 donor resamples).

Bundle-specific limitations: the models were fit on one pooled-barcode assay,
so a partner's readout and level differ. The primary metric uses within-group
deviations for that reason, and row error is secondary. Exposure time is not
modeled. Expression from another RNA-seq pipeline is standardized with PRISM
training means, so systematic shifts can bias the expression models. The 10%
dose tolerance and the scale warning threshold are design choices fixed in the
bundle, not estimates.

## Superseded 0.1.0 results

These 0.1.0 statements are superseded by 0.2.0 and withdrawn:

| 0.1.0 statement | Why it is superseded |
| --- | --- |
| "A measurement-noise floor of about MAE 0.31 on a collapsed donor difference, most of the ~0.42 cell-effect error; donor differences are largely noise" | Mean aggregation and a Gaussian two-cell difference, while the published labels are medians and the scored metric is a deviation from a group mean. Metric-specific noise is now unknown; replicate variability is reported directly. |
| Replicate audit over all 11,168 HTS002 (compound, dose) groups, collapsed ≈ mean of replicates | It read every HTS002 row, including frozen-holdout donors and scaffolds, as descriptive QC (no frozen-holdout prediction was scored). The collapse is a median with a plate-level key; 0.2.0 reads development rows only. |
| Panel correlations for disulfiram (+0.21 / +0.23), zardaverine (−0.22), DCEBIO (−0.16) | Scaffolds in the frozen holdout. |
| Rank ρ 0.034 (compound-dose median), 0.006, 0.025, 0.050, −0.005 | Ties were broken by sort order; the median's constant predictions received a value instead of being undefined. |
| Global ridge α 10⁴ / 10³ / 10² and the table of row, macro and cell-effect MAE with its intervals | Inner folds reused a per-cell target computed from all training rows. Refit results are in Stage 3b. |
| `strict_expression_claim_v2` with the `seed_mae` schema and interval multiplier | The schema does not exist in the report; the multiplier had no statistical basis. |
| "The cell-effect errors (~0.42–0.43) sit above the noise floor (~0.31), and no model closes that gap"; "Measurement first: budget against this floor" | Depended on the withdrawn floor. |

## Reproduce

```bash
pip install -r requirements.txt
python src/prism_loader.py load
python -c "import sys; sys.path.insert(0, 'src'); import response_model; response_model.load_expression()"
# replicate-level files, MD5-checked by the audit:
#   .data-cache/prism-19q4-replicate/secondary-screen-logfold-change.csv            (Figshare file 20237730)
#   .data-cache/prism-19q4-replicate/secondary-screen-replicate-treatment-info.csv  (Figshare file 20237760)
python src/donor_signal_diagnostic.py audit
python src/donor_signal_diagnostic.py panel
python src/donor_signal_diagnostic.py run
python src/donor_signal_diagnostic.py known-drug
python src/donor_signal_diagnostic.py claim-v2 --report .data-cache/expression-ablation/metrics.json
python tests/test_donor_signal_diagnostic.py
python src/known_drug_bundle.py export    # bundle + partner-format verification inputs
python src/known_drug_bundle.py verify    # fresh process: reload and reproduce
python src/known_drug_bundle.py describe
python src/known_drug_bundle.py check   --requests requests.csv --cells cells.csv --genes genes.txt
python src/known_drug_bundle.py predict --requests requests.csv --cells cells.csv --expression expression.csv --out DIR
python src/known_drug_bundle.py receipt --record DIR/prediction_record.json --labels labels.csv --out receipt.json   # partner, before release
python src/known_drug_bundle.py score   --predictions DIR --labels labels.csv --cells cells.csv --receipt receipt.json --labels-released-utc 2027-01-01T00:00:00Z --out SCORE_DIR
python src/known_drug_bundle.py synthetic-cohort --out REHEARSAL_DIR   # SYNTHETIC files for a rehearsal
python tests/test_known_drug_bundle.py
```

The expression line builds only the DepMap cache. `python src/response_model.py`
also builds it, but that command continues to its blind primary-screen pass.

Runtime on 4 CPUs, no GPU, Python 3.12, NumPy 1.26.4, with the warehouse,
expression cache and eligible frame already built: `audit` 43 s, `panel` 8 s,
`run` 71 s (300 resamples), `known-drug` 41 s (1,000 resamples). Peak resident
memory was about 1.25 GiB. Building the warehouse from the downloads took 8 min
and parsing expression 8 s. Matrices, metrics, and the private reconstruction
table stay in `.data-cache/` and are not committed.

## Limitations

- The unseen-donor development slice was inspected by earlier experiments, so
  every model comparison is exploratory, not confirmatory.
- Seven eligible compounds and 63–66 unseen-donor cells per compound give wide
  intervals. Intervals are percentile intervals and are not adjusted for the
  number of comparisons.
- Four of the twelve resolved panel members are excluded by the partition or
  the structure parser. The metallothionein association is not tested.
- Selected penalties at the edge of a grid (every global ridge; several
  bounded-expression fits at 10⁵) mean the optimum may lie outside the grid.
- The drug-specific tissue baseline uses OncoTree lineage from the catalog; a
  finer annotation might explain more of the gain.
- A genuinely untouched, assay-compatible dataset remains the requirement for
  any confirmatory claim that expression predicts donor response.
