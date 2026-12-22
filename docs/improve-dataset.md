# The IMPROVE records: what they contain, and what they can and cannot test

This is the data investigation behind the question "can a learned ordering recover more
individually measured positives than binding alone?" It is not a result. No model has been fitted
against these records, and none of their outcome columns has been read.

Everything below is recomputed from the files by a tested adapter, not transcribed from the paper:

```bash
python -I src/improve_dataset.py audit .data-cache/vaccine-benchmark-1/improve
```

```bash
python -I tests/test_improve_dataset.py
```

The adapter is `src/improve_dataset.py`; its tests are `tests/test_improve_dataset.py` (24 tests,
of which 7 run only when the cached release is present and skip otherwise). The data is **not** in
this repository: it lives under `.data-cache/`, which is ignored, because the reuse terms are not
settled (below) and because research records do not belong in a product repository.

This file extends the earlier cohort audit in `experiments/vaccine-benchmark-1/improve-audit.md`,
which examined the cross-validation feature table. That audit is unchanged and still correct. What
is new here is the two files that audit did not open — the screened table with its outcome columns
and the separate table of peptides that were never screened — and the adapter that reads them.

## Where it comes from

| | |
|---|---|
| Paper | Borch et al., *Front. Immunol.* 2024, <https://doi.org/10.3389/fimmu.2024.1360281> |
| Repository | <https://github.com/SRHgroup/IMPROVE_paper> |
| Commit inspected | `c67094276b52358b5202ad9e5597acd87888ea1d` (18 May 2025) |
| Archive | `data.zip`, 103,626,234 bytes, sha256 `adf02eb5054a8aa4b6eccd3b6e0ff1200889d41ae05655fd6e55c5c347f720d9` |

Four files were extracted and kept. The adapter refuses any file that is not one of these exact
bytes, because every count in this document is a claim about them:

| File | Bytes | sha256 |
|---|---|---|
| `01_Validated_neoepitopes.txt` | 4,574,862 | `b27854c98a34b6bb83af248979cc3ea121534fa2e8d9e97415654dc0c0a95c95` |
| `01_Not_validated_neoepitopes_extra.txt` | 8,097,273 | `3e739b967c5887678b9bf2489927ec338aa9c662e0f42d661734d046591366c2` |
| `03_3_final_peptide_features_Partition_for_CV.txt` | 15,857,933 | `382edf8a372b9907c917b83714927abf321a88e83f8ed89a86a5ade476d23fe6` |
| `01_cedar_benchmark_neoepitopes.tsv` | 207,971 | `8ffee8e234eae7ecd7098a28d54648f5714b368f2e7b90db5e8658e453dde34d` |

To obtain them: download `data.zip` from the repository at that commit, verify the archive hash,
extract it into an empty directory, and copy those four files into
`.data-cache/vaccine-benchmark-1/improve/`. The first two are under `data/01_data_raw/`, the third
under `data/03_data_for_CV/IMPROVE/`, the fourth under `data/01_data_raw/`. The archive was 274 MB
once cloned and was deleted after extraction; nothing but the four files is kept.

## Permissions — unsettled, and that is the blocker

- The **article** states: *"This is an open-access article distributed under the terms of the
  Creative Commons Attribution License (CC BY)."* No version is printed on the PMC copy, and
  PubMed's licence metadata for the record is null.
- The article's Data availability statement reads, verbatim: *"All data and scripts used for the
  present manuscript can be found at: https://github.com/SRHgroup/IMPROVE_paper. To run IMPROVE and
  get an installation guide use the IMPROVE_TOOL page: https://github.com/SRHgroup/IMPROVE_tool."*
- The **repository carries no licence file of its own**. `git ls-files` at the inspected commit
  lists no `LICENSE`, `COPYING` or `CITATION` file.

So the data is openly downloadable and the authors point to it as the manuscript's data, but no
reuse licence attaches to the files themselves. Public availability is not permission. **Nothing is
published, redistributed or committed from these files, and no benchmark result derived from them
will be presented as a reusable artifact until the authors confirm terms in writing.**

### The exact request to the authors

Not sent. This milestone forbids contacting researchers; this is the text to send when that
changes. Contact: the corresponding author listed on the paper (`annbor@dtu.dk`).

> We are evaluating neoantigen shortlisting methods and would like to use the tables published with
> IMPROVE (`IMPROVE_paper`, commit `c670942`, `data.zip`) as an independent held-out comparison. We
> are asking for four things.
>
> 1. **Reuse terms.** May we use `01_Validated_neoepitopes.txt` and
>    `01_Not_validated_neoepitopes_extra.txt` for method comparison, and may we publish aggregate
>    results (counts, per-patient summaries) derived from them, with attribution? The repository
>    carries no licence file; we would like one sentence we can cite.
> 2. **Assay timing.** For each of the three cohorts, were the T-cell screens performed on material
>    drawn before treatment, during it, or at both time points, and is a per-sample time point
>    available? The paper states the material (PBMC in mUC; PBMC and TIL in melanoma TIL-ACT and the
>    basket trial) but we could not find the timing per sample. Without it we cannot say what a
>    positive means relative to therapy.
> 3. **The per-patient selection threshold.** The paper states a `RankEL` cutoff that varied by
>    patient (< 0.5 for patients with many candidates, relaxed otherwise, to reach at least 100
>    peptides per patient). Is the threshold actually used for each patient recorded anywhere? We
>    measure a minimum of 70 screened peptides for one patient, not 100, and we would like to know
>    whether that is a deviation, a withdrawal, or a counting difference.
> 4. **Overlap.** Do any of these 70 patients, or their peptides, appear in TESLA, CEDAR, NEPdb,
>    IEDB or the cohorts used to train NetMHCpan 4.0 / MHCflurry? We can check peptide identity
>    ourselves, but not patient identity across studies.

## What the files are

| File | Rows | Outcome columns | What it is |
|---|---|---|---|
| `01_Validated_neoepitopes.txt` | 17,520 | `response`, `identity`, `validation` | every peptide that went to T-cell screening |
| `01_Not_validated_neoepitopes_extra.txt` | 38,180 | **none** | peptides predicted for the same patients that were **never screened** |
| `03_3_final_peptide_features_Partition_for_CV.txt` | 17,520 | present | the same 17,520 assays with 85 prediction-time features and the CV fold |
| `01_cedar_benchmark_neoepitopes.tsv` | 3,545 | `response` | a separate CEDAR-derived benchmark bundled with the release |

That second row is the reason this dataset is worth the trouble. **An unscreened peptide is not a
negative.** Most published neoantigen tables fuse the two, and a method evaluated against the fused
set is rewarded for ranking untested peptides low. Here the two are separate files, and the
unscreened one carries no outcome column at all — so the adapter has no way to turn absence into a
negative, and offers none.

The adapter drops `response`, `identity` and `validation` from everything it returns. Reading them
takes an explicit reason and appends a dated line to `seal-opened.log` beside the data. As of this
document that file does not exist: **the outcomes have never been read.** The two earlier reveals in
this project (`experiments/vaccine-benchmark-1/reveal.json` and `reveal-rag.json`) are both on
TESLA's 6 patients, not on IMPROVE, so these 70 patients remain an unopened holdout.

## The measured shape of the screened set

All from `audit`, outcomes sealed:

| | |
|---|---|
| Assay rows | 17,520 |
| Patients | 70 (melanoma 26, bladder 24, basket 20) |
| Distinct mutant peptides | 15,293 |
| Distinct targets (one mutation in one patient) | 6,104 |
| Distinct gene symbols | 4,409 |
| Assay rows per patient | min 70, median 200, max 1,092 |
| Distinct targets per patient | min 5, median 69, max 312 |
| Assay rows per target | min 1, median 2, max 138 |
| Targets with a single assay row | 2,573 of 6,104 |
| Duplicate (patient, allele, peptide) rows | 0 |
| Missing values | `cellular_prevalence` 765, `Norm_peptide` 161, `Allele_Frequency` 58, `priority_Score` 58, `Expression_Level` 50 |

### One mutation is one target

A row here is one peptide tested on one allele. The same mutation appears on up to **138** rows —
different peptide registers, different alleles — and all of those rows measure the same underlying
target. 2,539 targets were screened on more than one allele and 3,321 with more than one peptide.
Counting rows as targets would let a method fill a three-target shortlist with three readings of one
mutation and call it three findings. The adapter therefore groups by `(Patient, Genomic_Position)`,
and the comparison will too.

**Every one of the 70 patients has more than three distinct targets** (minimum 5), so a
three-target budget is meaningful for all of them, and no patient is dropped for having too small a
pool. That is unusual and it is what makes this dataset usable for the primary metric.

## Screening was not a random sample of the pool

66 of the 70 patients appear in both files; 4 were screened with no unscreened remainder recorded,
and none appears only as unscreened. The screened share of a patient's predicted pool ranges from
**11.9 % to 98.0 %** (median 44.1 %) — so for most patients the majority of predicted peptides were
never tested.

What was tested was the stronger-binding end:

| Binding rank (`Mut_MHCrank_EL`) | Screened | Unscreened |
|---|---|---|
| ≤ 0.5 | **52.7 %** | 11.9 % |
| ≤ 2.0 | 92.1 % | **100 %** |

The paper says why, verbatim: *"The majority of the neopeptides included for T-cell screening were
classified as binders [NetMHCpan 4.0 and eluted ligand % Rank (RankEL) < 2]… Peptides from patients
with a high number of candidate mutations were selected using a more restrictive HLA binding
threshold (RankEL < 0.5), whereas the RankEL threshold was relaxed for patients with fewer
neopeptide candidates to meet the inclusion of a minimum of 100 neopeptides per patient."* And:
*"Only neopeptides from transcribed regions [TPM > 0.1] were included."*

This has one unavoidable consequence for any comparison run here, and it must be stated with the
result rather than discovered afterwards: **the eligible pool is already filtered by binding and by
expression.** A binding-based comparator is being judged on a pool it helped select, inside a band
where it has little room left to discriminate. That biases the comparison, and the direction is not
obvious — restricting to strong binders could flatter binding (its positives are concentrated
there) or handicap it (it cannot separate within the band). The honest handling is to report the
coverage, say that the pool is binding-filtered, and not describe the result as performance on an
unselected set of candidates. It is a comparison *within the screened band*, which is also the band
a researcher's shortlist is drawn from in practice.

## Overlap with data this project has used

The CEDAR benchmark bundled with the same release shares **0** peptides and **0** (allele, peptide)
pairs with the 17,520 screened rows, so the two do not contaminate each other.

Patient-level overlap with TESLA, and with the cohorts behind NetMHCpan 4.0 and MHCflurry, cannot
be checked from these files — patient identifiers are study-local codes. That is question 4 of the
request above, and until it is answered, "no overlap" is not a claim this project may make about the
external predictors whose outputs appear as features.

## Reconciling with the published totals

| Paper | Files | |
|---|---|---|
| 17,520 screened neopeptides | 17,520 rows | ✓ |
| 70 patients | 70 | ✓ |
| melanoma 26 / bladder 24 / basket 20 | 26 / 24 / 20 | ✓ |
| "on average, 250 (range 100–1,092)" per patient | mean 250.3, max 1,092, **min 70** | mean and max ✓, **minimum differs** |
| 467 recognized neopeptides | not read | sealed |

The minimum is the one real discrepancy: the paper describes a floor of 100 peptides per patient,
and one patient's screened set holds 70. It is small, but it is a difference between the text and
the files, and it goes in the request rather than being smoothed over.

The 467 recognized peptides are an **outcome** count. It is quoted in the paper and has deliberately
not been verified against the files, because verifying it means reading the sealed column.

## Two defects in the published files, and one of my own

**Both `01_Not_validated_neoepitopes_extra.txt` and `01_cedar_benchmark_neoepitopes.tsv` carry an
unnamed leading index column**: 20 header names over 21 data fields, and 7 over 8. Read by header
name — which is what every standard CSV reader does — every field shifts by one position and the
reader answers confidently with the neighbouring column's values. Nothing errors.

An earlier pass of this investigation did exactly that with the benchmark file and concluded, from
the shifted columns, that it shared nothing with the screened set. The conclusion happened to
survive a correct re-read, but it was not evidence when it was made: it was comparing normal
peptides against mutant peptides and row indices against allele names. The same defect in the
unscreened file first showed up as "0 patients in both files", which is false.

This is now a property of the adapter rather than a thing to remember: `read_table` **refuses** any
table whose data rows are wider than its header, and the caller must declare that it expects a
leading index, which is then named `_row_index` instead of displacing the real columns. Two tests
cover it, and the refusal names the file and both widths.

Earlier probe figures that the adapter has since corrected, recorded so the change is traceable:
distinct peptides 15,552 → **15,293**; distinct genes 5,920 → **4,409** (5,921 is the melanoma
cohort's row count, which is where that number came from); distinct mutations 6,104 is per patient,
while distinct genomic positions across patients is 6,016.

## What has not been established

- **Assay timing relative to treatment.** Not stated in the readable text for any cohort. A positive
  here may be a pre-existing response or one present under therapy, and that changes what the
  comparison means. This is the single most important missing field.
- **Reuse terms.** Above.
- **Cross-study patient overlap**, including with the training data of the external predictors whose
  scores are features.
- **Which threshold was applied to which patient.** Only the rule is published, not the per-patient
  value.

## Other datasets considered

The prior feasibility work in `experiments/vaccine-benchmark-1/evidence-audit.md` and
`docs/prospective-benchmark-audit.md` surveyed the alternatives, and nothing in this pass changes
its conclusions: TESLA (6 patients with usable per-peptide outcomes — already used for development,
too small for a fresh holdout, and already revealed), CEDAR (peptide-level, no patient structure, so
no per-patient budget), NEPdb and IEDB (aggregated across studies, positives over-represented, no
assayed negatives per patient), Müller/HiTIDE (restricted access). The Zhao cohort behind this
project's historical 20/80-vs-22/80 comparison is a single published cohort with a held-out split
inside it, and is preserved unchanged and not reused as fresh evidence.

IMPROVE is the only openly downloadable set found with per-patient structure, assayed negatives
separated from untested peptides, and more than three distinct targets for every patient.

## What this makes possible

A patient-level comparison of two orderings at a fixed budget of three distinct targets, on 70
patients, with the outcomes unread until the design is frozen — subject to the coverage caveat
above, and subject to reuse terms for anything published from it.

What it does not make possible: any claim about vaccine-induced response (these are recognition
assays, not post-vaccination endpoints), any claim about clinical benefit, and any claim about
performance on an unfiltered candidate pool.

The design itself — assay unit, eligible pool, endpoint, budget, tie policy, comparator, minimum
useful effect and decision rule — is committed separately before any fitting, as the build
specification requires.
