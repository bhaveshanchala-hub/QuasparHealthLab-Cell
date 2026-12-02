# Can expression predict donor differences for known compounds?

This diagnostic asks one bounded question about the HTS002 development data: for a
known compound at a matched dose, do two independent donor cell lines differ in
PRISM log2 fold change in a way that pretreatment DepMap expression predicts,
beyond a drug-and-dose median or a tissue label?

It is a CPU, linear experiment. It does not enlarge or retrain the interaction
network. It reuses the locked pilot partition and evaluates only on the existing
unseen-donor development slice (`val_donor`: training scaffolds, unseen donor
groups). The previously inspected frozen holdout is not reopened. Patient-response
inference stays unavailable. Exposure duration is undocumented for this screen and
is not predicted. The output is a PRISM log2 fold change relative to DMSO, not a
clinical effect.

Code: [`src/donor_signal_diagnostic.py`](../src/donor_signal_diagnostic.py).
Tests: [`tests/test_donor_signal_diagnostic.py`](../tests/test_donor_signal_diagnostic.py).

## Artifacts present before this experiment

The repository ships source, tests, the three catalog CSVs, and the two model
cards. It ships **no** trained weights, split manifests, metrics, or expression
or PRISM matrices: `.gitignore` excludes `.data-cache/`, `.geo-cache/`, and
`unpublished/`. Nothing here was supplied as a pre-trained artifact by the
hosting of this repository. Every cache below was rebuilt locally from the
verified public sources and checked against the publishers' MD5s:

| Artifact | Status | Provenance |
| --- | --- | --- |
| PRISM 19Q4 secondary warehouse | rebuilt locally | Figshare 9393293 v4, MD5-verified |
| PRISM 19Q4 **replicate-level** files | downloaded locally | Figshare 9393293 v4 (file ids 20237760, 20237730, 20237766), MD5-verified |
| DepMap 24Q4 expression | rebuilt locally | figshare+ 27993248 v1, MD5 `71794802…` |
| Locked pilot split manifest | reproduced | SHA-256 `5cbb860268f4be2e6b301b663d1271761e64da0cc5ecbb2244c0b554ffbcdd78`, matches the value recorded in `expression-contribution.md` |
| Interaction / expression-ablation checkpoints | **not present** | gitignored; not required by this linear diagnostic |

The split manifest reproduces bit-for-bit, so the unseen-donor slice is the same
partition the earlier experiments used (train 1,364,701 rows; `val_donor` 336,589
rows across 66 unseen donor groups; 263 train donor groups).

## Stage 1 — measurement alignment

`python src/donor_signal_diagnostic.py audit`

**Identity and provenance.** Compounds are HTS002 `broad_id`s; cells are DepMap
IDs; donor groups are the catalog `same_donor_split_group`; concentrations are the
published `dose` text in micromolar; control is DMSO; assay is
`prism_repurposing_secondary_19q4`, screen `HTS002`. Exposure time is undocumented.

**Concentrations per nominal-dose group.** All 1,396 HTS002 compounds have exactly
eight columns forming a clean 4-fold series (median consecutive ratio 4.00000, min
3.99998, max 4.00007). The nominal 10/4^k grid is only a *label*: across compounds,
the published concentration inside one nominal bin spans up to ~3.6-fold, because
each compound's series is centered on its own top dose (bin 0 ranges 5.46–12.66 µM;
max |log10 deviation| from nominal ≈ 0.30).

**Formatting versus meaningful differences.** Decimal differences such as
`0.00061034` versus `0.000610352` are two spellings of one concentration and are
retained (tolerance 1e-3 in log10). The ~3.6-fold spread is *across compounds* and
does not change the concentration either donor sees: within one compound each
nominal bin maps to a single shared column, so a donor-vs-donor contrast is at an
identical published concentration by construction.

**Documented exclusion rule.** Exclude a (compound, nominal-bin) donor contrast
when the bin's published concentration is off-grid (|log10 deviation| > log10 2) or
when a compound resolves to more than one distinct concentration in one bin; both
donors must share the same concentration column. Applying it excludes exactly one
compound, **GGTI-298** (`BRD-K19669037-001-01-1`), whose series is 2× shifted so
that two doses (1.25, 5.0 µM) fall on bin boundaries. Every other compound is
dose-aligned.

**Replicate agreement (measurement-noise floor).** Measured from the official
replicate-level matrix `secondary-screen-logfold-change.csv` (489 cells ×
39,925 wells), never from the collapsed matrix, and never by treating different
cell lines as replicates. Every HTS002 (compound, dose) group is a genuine
**triplicate** (11,168 groups; 4.17M cell×group observations with ≥2 finite
replicates).

| Quantity | Value (log2 fold change) |
| --- | ---: |
| Within-triplicate SD, mean / median | 0.425 / 0.350 |
| Within-triplicate SD, p25 / p75 / p90 | 0.197 / 0.563 / 0.826 |
| Mean effective replicates per collapsed entry | 2.39 |
| Noise floor on a donor difference, raw single replicate | MAE ≈ 0.48 |
| Noise floor on a donor difference, collapsed label | MAE ≈ 0.31 |

The collapsed matrix is approximately the mean of its triplicate (median
|collapsed − mean(reps)| ≈ 0.05–0.07). Under a Gaussian model the noise alone puts
roughly **MAE ≈ 0.31** on a donor difference in the collapsed labels the models
use. That is most of the ~0.42 cell-effect error the models carry: the donor
differences at matched compound and dose are largely measurement noise.

## Stage 2 — positive-control panel

`python src/donor_signal_diagnostic.py panel`

Five published associations from the original PRISM publication (Corsello et al.,
2020, *Nat Cancer*, [PMC7328899](https://pmc.ncbi.nlm.nih.gov/articles/PMC7328899/)),
fixed before any new response result was inspected. These are literature-informed
diagnostics on previously studied data — not validation and not discoveries. Every
example is reported, including misses. Biomarker-response correlations are Spearman
between the gene's expression and each development cell's mean on-grid log2 fold
change for that compound (development cells only; the frozen holdout is excluded).

| Example (published direction) | Local `broad_id` | Gene | In 256 genes? (var rank) | Spearman | Sign OK? |
| --- | --- | --- | --- | ---: | :---: |
| tepoxalin, high ABCB1 → sensitivity | `BRD-K89714990-001-01-5` | ABCB1 | **no** (1243) | −0.18 | ✓ |
| docetaxel, high ABCB1 → resistance | `BRD-K30577245-341-01-9` | ABCB1 | no (1243) | +0.23 | ✓ |
| paclitaxel, ABCB1 → resistance | `BRD-K62008436-001-22-1` | ABCB1 | no | +0.25 | ✓ |
| vincristine, ABCB1 → resistance | `BRD-K12251893-065-04-7` | ABCB1 | no | +0.20 | ✓ |
| carfilzomib, ABCB1 → resistance | `BRD-K15179879-001-03-2` | ABCB1 | no | +0.27 | ✓ |
| vinorelbine, ABCB1 → resistance | in HTS002 | ABCB1 | no | — | **structure not in modeled frame** |
| disulfiram, low MT1E/MT2A → sensitivity | `BRD-K32744045-001-31-2` | MT1E / MT2A | **MT1E yes (11)** / MT2A no (388) | +0.21 / +0.23 | ✓ / ✓ |
| anagrelide, high PDE3A → sensitivity | `BRD-K62200014-003-10-5` | PDE3A | no (3721) | −0.18 | ✓ |
| zardaverine, PDE3A → sensitivity | `BRD-K37561857-001-15-5` | PDE3A | no | −0.22 | ✓ |
| tanaproget, PDE3A → sensitivity | `BRD-K99604664-001-01-1` | PDE3A | no | −0.18 | ✓ |
| DCEBIO, PDE3A → sensitivity | `BRD-K89299012-001-06-0` | PDE3A | no | −0.16 | ✓ |
| AG-1296, PDE3A → sensitivity | — | PDE3A | — | — | **not in HTS002** |

Two findings stand out:

1. **Every association with available data reproduces the published direction**
   (|Spearman| 0.16–0.27). The known drug–biomarker biology is present and
   direction-correct in the local pipeline.
2. **Three of the four biomarker genes are discarded by the current 256-gene
   variance selection** — ABCB1 (rank 1243), MT2A (388), and PDE3A (3721) all fall
   below the top-256 cut; only MT1E (rank 11) survives. The expression encoder the
   interaction network uses is blind to the genes the literature says carry the
   signal.

Misses: AG-1296 is not in HTS002; vinorelbine is in HTS002 but its structure is not
in the modeled frame (rejected during structure parsing). No example was swapped
for performing poorly.

## Stage 3 — expression-based diagnostic models

`python src/donor_signal_diagnostic.py run`

Five models predict row response as `compound-dose median + ŝ(cell)`, where the
per-cell term ŝ is the donor effect. All are fit on training rows only; the
compound-and-dose median, the per-cell training sensitivity target, imputation,
z-scoring, and the ridge penalty are each fit inside the corresponding
donor-grouped training folds. Expression ridges use the dual (kernel) form so the
broad gene set is tractable. Unseen tissues are handled explicitly (one eval cell
has an unseen tissue → tissue offset 0). Every model is scored on the identical
335,998 eligible rows of the unseen-donor slice (67 cells, 66 donor groups;
GGTI-298 excluded by the Stage-1 rule).

| Model | Features | α | Row MAE | Compound-macro MAE | Cell-effect MAE | Rank ρ |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| compound-dose median | — | — | 0.4237 | 0.4262 | 0.4234 | 0.034 |
| tissue-aware | lineage | — | 0.4252 | 0.4276 | 0.4247 | 0.006 |
| expression ridge, broad | 19,193 genes | 10⁴ | 0.4274 | 0.4299 | 0.4270 | 0.025 |
| expression ridge, 256 | 256 selected | 10³ | 0.4231 | 0.4256 | 0.4229 | 0.050 |
| biomarker compact | 4 panel genes | 10² | 0.4237 | 0.4262 | 0.4234 | −0.005 |

Paired donor-resampling intervals (400 resamples; donor-dependent group centering
recomputed inside each resample), cell-effect MAE difference versus the two
baselines (negative = better):

| Model | − tissue-aware | − compound-dose median |
| --- | --- | --- |
| expression ridge, broad | [−0.0022, +0.0089] | [−0.0002, +0.0096] |
| expression ridge, 256 | [−0.0037, −0.0002] | [−0.0015, +0.0005] |
| biomarker compact | [−0.0033, +0.0005] | [−0.0004, +0.0006] |

**Result.** No expression model reproducibly beats the compound-and-dose median on
the unseen-donor slice. The broad ridge is slightly *worse* than the median and
chose the strongest penalty in the grid (10⁴), i.e. it preferred to shrink toward
no cell term. The 256-gene ridge edges the tissue baseline by ~0.0005 (interval
just below zero) but its interval versus the compound-dose median covers zero. The
compact biomarker model is indistinguishable from the median. Within-group rank
correlations are ≈ 0 for every model: none orders the donors inside a
(compound, dose) group. The cell-effect errors (~0.42–0.43) sit above the
measurement-noise floor on the collapsed donor difference (~0.31), and no model
closes that gap.

**Interpretation and limits.** A cell-constant ŝ captures a donor's *global*
sensitivity, not compound-specific donor effects; it cannot represent an
association like ABCB1→tepoxalin that points one way for tepoxalin and the opposite
way for taxanes. That is a deliberate bound (the task is not to enlarge the
network), and it is why the per-compound panel correlations in Stage 2 — which *are*
compound-specific — reproduce while the pooled donor model does not. The
development slice has already been inspected by earlier experiments, so these
numbers are **exploratory**, not confirmatory.

## Stage 4 — tightened reporting

The original expression claim rule in
[`expression-contribution.md`](expression-contribution.md) and its result
(expression adds no reproducible absolute-error value beyond drug and dose) are
preserved unchanged.

`strict_expression_claim_v2` adds a **separately versioned, stricter rule for
future experiments**. Beyond v1 it requires, on each unseen-scaffold development
slice: both seeds beat *both* the drug-plus-dose and the constant-cell networks
(v1 checked both-seed agreement only against drug-plus-dose); the resampled 97.5th
percentile of the full-minus-constant-cell MAE difference is below zero; and the
expression-permutation increase stays positive after a multiplicity correction for
running the permutation diagnostic on several slices (its lower bound is widened by
a Bonferroni-style factor). v2 does not restate the v1 result and never mutates it.

Two guardrails, applied throughout:

- Global expression permutation raising error is an evaluation diagnostic, not
  proof of mechanism. It is reported, not interpreted as a biological claim.
- The factored neural heads are not labeled as uniquely identified biological drug
  and cell effects.

## Reproduce

```bash
pip install -r requirements.txt
python src/prism_loader.py load
python src/response_model.py        # builds the DepMap expression cache
# optional, for Stage-1 replicate agreement: place the replicate-level files in
# .data-cache/prism-19q4-replicate/ (Figshare 9393293 v4 file ids 20237760, 20237730)
python src/donor_signal_diagnostic.py audit
python src/donor_signal_diagnostic.py panel
python src/donor_signal_diagnostic.py run
python tests/test_donor_signal_diagnostic.py
```

Runtime: the `run` stage took ~362 s at the default 300 resamples (~473 s at the
400 resamples used for the table above) on 4 CPUs, no GPU; PyTorch is not required
(the diagnostic is pure NumPy linear algebra). The split manifest it reproduces is
the locked pilot manifest (SHA-256 `5cbb8602…`). Checkpoints and matrices stay in
`.data-cache/` and are not committed.

## Recommendation

The evidence points, in order, to **measurement** first and **representation**
second — not to a bigger model on this dataset.

1. **The donor-difference signal is near the measurement-noise floor.** Replicate
   triplicates put ~MAE 0.31 of irreducible noise on a collapsed donor difference,
   against a ~0.42 cell-effect error; the reproducible donor signal left for
   expression to explain is small. Any further modeling should budget against this
   floor and report it.
2. **The feature selection, not just the model, is misaligned.** The 256-gene
   variance filter discards 3 of 4 canonical PRISM biomarkers (ABCB1, MT2A, PDE3A),
   yet those genes show direction-correct, compound-specific correlations. Before
   enlarging anything, replace variance-ranked selection with response-aware or
   biomarker-informed features and model drug×gene interactions (the per-compound
   signal is real; the pooled cell-constant form cannot use it).
3. **A better-matched dataset is still what a confirmation needs.** These slices
   were already inspected. A genuinely untouched, assay-compatible dataset — not a
   reshuffle of the frozen HTS002 holdout and not the already-read primary screen —
   remains the requirement for any claim that expression predicts donor response.
