# Literature evidence for cell-state changes (development experiment)

**Question.** For the 131 compounds in QHL's Tahoe-100M cell-state analysis,
can previously published experiments improve prediction of the 24-hour change
in the fraction of cycling cells (S or G2/M, RNA-defined)?

**Status.** Development result on Tahoe-100M only. The literature corpus was
frozen at a cut-off before Tahoe-100M's first public release, and the weights
were fitted on training folds only. It has not been tested independently. The
reserved sci-Plex 3 and CTRP studies stay sealed: they were excluded by
identifier and title pattern before any text was read.

**Answer: not demonstrated.** On the 13,883 covered held-out conditions the
literature model's error is 4.01 pp, against 4.03 pp for the same model without
literature. The difference is −0.016 pp, with a 95% interval of −0.033 to
+0.001. It is about 2% of the 0.81 pp that perfect knowledge of the
reproducible effect could gain over no change (the plate-repeatability
ceiling). The literature model ties no change (4.01 pp) and beats drug and
dose (4.40 pp). Swapping evidence between compounds with similar publication
counts does about as well.

The one clear, compound-specific gain is descriptive and secondary. On the
2,152 conditions with no Tahoe training data for the drug and dose, the
literature lowers error by 0.16 pp against no change (−0.26 to −0.08). It also
beats the swap control there (−0.105 pp, −0.201 to −0.027). Almost all of
that gain comes from the curated mechanism.

Conditions with a directly compatible published measurement do not gain at
all (+0.026 pp, −0.082 to +0.165). Fitted weights shrink a published
DNA-content shift about 90-fold (w_EA median 0.011). A published S+G2/M
accumulation measured by DNA content is not the same quantity as Tahoe's
RNA-defined cycling fraction. The clearest example is Topotecan in BT-474: published
DNA-content G2/M arrest led QHL to predict the wrong sign
([section 4](#4-model-and-benchmark)).

| | |
|---|---:|
| Tahoe compounds (unique structures) | 131 (123) |
| Corpus records / eligible at the 2025-02-19 cut-off | 37,748 / 34,589 |
| Compounds with eligible records (median per compound) | 123 (87) |
| Eligible records with an accessible open-access full text / read | 5,436 / 535 |
| Extraction candidates / accepted | 26,331 / 4,720 |
| Compounds with a directly compatible measurement (type A) / records | 13 / 59 |
| Compounds with other-context direction (B) / mapped mechanism (C) | 83 / 32 |
| Compounds whose published directions conflict | 57 |
| Blinded audit, accept/reject agreement (first run, after fixes) | 75%, 85% |

Files:

- Plan, committed before any search, extraction or fit:
  [`plan.json`](../experiments/literature-evidence-1/plan.json).
- Amendments, each committed before the step it changes:
  - [`amendment-1.json`](../experiments/literature-evidence-1/amendment-1.json)
    (identifiers, before search);
  - [`amendment-2.json`](../experiments/literature-evidence-1/amendment-2.json)
    (audit allocation and extraction details, before extraction);
  - [`amendment-3.json`](../experiments/literature-evidence-1/amendment-3.json)
    (abbreviations and cell-line spellings, before extraction);
  - [`amendment-4.json`](../experiments/literature-evidence-1/amendment-4.json)
    (full-text transport: NCBI PMC when Europe PMC times out);
  - [`amendment-5.json`](../experiments/literature-evidence-1/amendment-5.json)
    (extractor fixes found by the blinded audit, before fitting).
- Identifiers and aliases:
  [`identifiers.json`](../experiments/literature-evidence-1/identifiers.json).
- Frozen corpus:
  [`corpus.json`](../experiments/literature-evidence-1/corpus.json). It holds
  the queries, run dates, every record found, its dates, full-text access and
  exclusion.
- Full texts read:
  [`fulltext_selection.json`](../experiments/literature-evidence-1/fulltext_selection.json).
- Extraction summary:
  [`extraction.json`](../experiments/literature-evidence-1/extraction.json).
- Blinded audit: [`audit.json`](../experiments/literature-evidence-1/audit.json).
- Result: [`result.json`](../experiments/literature-evidence-1/result.json),
  [`result.md`](../experiments/literature-evidence-1/result.md) and
  [`example.json`](../experiments/literature-evidence-1/example.json).

Row-level extraction records, the raw search responses and the full texts stay
on the machine that ran the searches (`.data-cache/literature-evidence-1`).

## 1. Corpus

### Identifiers

Each Tahoe compound is mapped to a ChEMBL 37 parent. The parent is chosen
first by preferred name, then by a named full InChIKey match, then by synonym,
then by the named parent with the most documents (amendment 1). Its aliases are:

- the ChEMBL preferred name;
- ChEMBL synonyms, excluding trade names;
- the Tahoe name without a trailing salt in parentheses.

Aliases that are ambiguous in biomedical text (for example "Edinburgh",
"gallate", "P-25") are dropped by a prespecified list.

| | |
|---|---|
| Tahoe drug names | 131 |
| Unique compounds | 123 |
| Aliases | 1,016 |
| Compound without a ChEMBL parent | 1 (DTP3) |

### Search

Three searches are run for each compound:

- **PubMed**, for the aliases together with cell-cycle terms;
- **Europe PMC**, for the same query;
- **ChEMBL 37 documents**, for every document that reports an activity of the
  compound's parent family.

The run metadata of every search is stored in `corpus.json` under `searches`:
the exact query, the run time in UTC and the hit counts.

### Cut-off and exclusions

The cut-off is **2025-02-19**, the day before the Tahoe-100M preprint's DOI
date (2025-02-20). Europe PMC first listed the preprint on 2025-02-24, and the
release's first Hugging Face commit is dated 2025-03-12. A record is eligible
only if every date we hold for it is on or before the cut-off: the Europe PMC
first publication date, the PubMed Entrez date and the ChEMBL year.

| Code | Excluded |
|---|---|
| `AFTER_CUTOFF` | any source's date after 2025-02-19; a ChEMBL-only document dated 2025 |
| `NO_DATE` | no date that can be checked against the cut-off |
| `TAHOE_REUSE` | title, abstract or ChEMBL document names Tahoe-100M, Tahoe Therapeutics, Vevo Therapeutics or the Tahoe preprint DOI |
| `RESERVED_SCIPLEX` | Srivatsan et al. 2020 (PMID 31806696) and any record mentioning sci-Plex, the reserved frozen test |
| `RESERVED_CTRP` | PMIDs 23993096, 26482930 and 26656090, and any record naming CTRP or the Cancer Therapeutics Response Portal |
| `REVIEW` | reviews, systematic reviews and meta-analyses: kept in the manifest, never a source of experiments |
| `NOT_ORIGINAL` | editorials, comments, news, errata, retraction notices, guidelines and trial protocols |
| `RETRACTED` | retracted publications |
| `OUT_OF_SCOPE_SOURCE` | patents, books and agricultural records (Europe PMC sources other than MED, PMC and PPR) |

ChEMBL 37 has no Tahoe or CTRP source. The reserved studies were never opened:
they are excluded by identifier and by pattern on titles and abstracts, before
any text is read.

### Full texts

Open-access full texts are fetched as JATS XML for:

- the eight highest-ranked eligible papers per compound (ranked by cell-cycle
  terms, a human cell line and the compound in the title or abstract);
- every ChEMBL document with a cell-cycle activity of the compound.

Each text is requested from Europe PMC first. If that times out, the same
PMCID is fetched from NCBI PMC (amendment 4).

| | |
|---|---:|
| Selected | 542 |
| Read: Europe PMC / NCBI PMC | 52 / 483 |
| Unavailable (no body) | 7 |
| Compounds with a full text read | 101 |
| Eligible records with an accessible full text that was not read | 4,894 |

## 2. Extraction: experiments, not summaries

`src/literature_extract.py` reads five channels:

| Channel | What is read |
|---|---|
| `chembl_cell_cycle` | ChEMBL cell-cycle activities, grouped by document, cell, dose, exposure and method; the control is ChEMBL's reference value (Rvb) |
| `fulltext_table` | phase-distribution tables in open-access full texts (rows of control and treated percentages) |
| `fulltext_sentence` | sentences in Results sections and figure or table captions |
| `abstract_sentence` | abstract sentences |
| `chembl_mechanism`, `chembl_potency` | curated mechanism of action; IC50/GI50 in human cell lines (viability, not cell-cycle state) |

Every record keeps these fields, each copied from the source or left missing:

- compound and the name the source used;
- cell model, with its Cellosaurus ID and tissue;
- dose in µM (mass concentrations are converted with the parent's molecular
  weight) and exposure in hours;
- assay and endpoint class;
- control;
- per-phase treated and control values with units;
- effect in pp and its direction;
- replicates or uncertainty;
- the exact locator (table and row, caption, section and sentence, or ChEMBL
  activity IDs) and the quoted passage.

Several doses or times in one sentence leave the single value missing. Nothing
is borrowed from neighbouring text except a cell model named alone in the same
paragraph, which is flagged "paragraph context".

Records are rejected with a code:

| Code | Meaning |
|---|---|
| `COMBINATION` | the compound is not given alone |
| `DERIVATIVE_OR_FORMULATION` | a derivative, conjugate or formulation |
| `NOT_A_MEASUREMENT` | a hypothesis, a class statement or someone else's finding |
| `NO_CELL_CYCLE_ENDPOINT` | no cell-cycle endpoint |
| `UNPARSEABLE` | the value cannot be read unambiguously |
| `EXCLUDED_SOURCE` | the source is outside the frozen corpus |

Null findings ("did not change the cell-cycle distribution") are kept as
direction 0. Conflicting findings are all kept.

A ChEMBL record that copies a full-text table row (same PMID, compound, cell,
dose and exposure) is linked to that row and not counted twice. Database
records carry the original paper's PMID and DOI. Reviews are excluded as
sources of experiments: an original experiment a review describes enters only
if the original paper is itself in the corpus.

### Evidence types

| Type | Definition | What it supplies |
|---|---|---|
| **A** comparable cell state | DNA-content (or RNA) phase fractions with a stated control, human cells, a single dose, 12–48 h | a numerical shift: Δ(S + G2/M) in pp, or −ΔG1 when only G1 is given |
| **B** other context | any other record with a direction: a qualitative statement, a different assay, or a type A record outside 10-fold of the dose | a direction (+1, 0, −1) |
| **C** mechanism | ChEMBL mechanism of action in the prespecified map (for example CDK4/6 inhibitor −1, tubulin inhibitor +1) | a direction |

Viability, IC50, proliferation rate and the RNA-defined cycling fraction are
kept apart. Only type A records supply a number in pp. IC50/GI50 values only
set how active a dose is, through a(dose) = dose / (dose + median IC50).

## 3. Blinded extraction audit

The audit ran after extraction and before any weight was fitted or any
feature was joined to a Tahoe outcome.

**Sample.** 40 accepted and 40 rejected records were drawn with seed
20261204, stratified by channel, with potency and mechanism rows included.

**Auditors.** Four independent agents each audited 20 records. They saw
only:

- the compound and its aliases;
- the source locator;
- the source itself: the abstract, the full-text JATS XML, or the ChEMBL
  activity rows.

They did not see the extracted fields, the accept or reject decision, or
how the sample was made up.

**Adjudication.** Every disagreement was then checked against the source
and given one of four verdicts:

| Verdict | Meaning |
|---|---|
| extractor | the extracted value is wrong |
| auditor | the auditor's value is wrong |
| ambiguous | the source supports both readings |
| missing by rule | the extractor left the value missing under the pre-registered rule that values come from the sentence or table row itself; the auditor read it from elsewhere in the source |

**Fixes and rescoring.** The systematic extractor bugs were fixed before
fitting, as the plan allows. The fixes are logged in
[`amendment-5.json`](../experiments/literature-evidence-1/amendment-5.json).
The corpus was re-extracted, and the same 80 records were rescored against
the same blinded answers.

| Field | Compared (first run) | Agreement, first run | Extractor errors, first run | Compared (after fixes) | Agreement, after fixes | Extractor errors, after fixes |
|---|---:|---|---|---:|---|---|
| accept or reject | 80 | 60 (75%; 65–83%) | 12 (15%; 9–24%) | 80 | 68 (85%) | 2 (2.5%) |
| endpoint class | 28 | 24 | 0 | 27 | 24 | 0 |
| direction | 25 | 22 | 3 (12%; 4–30%) | 24 | 23 | 0 |
| cell model | 23 | 10 | 7 (30%; 16–51%) | 20 | 11 | 4 |
| dose | 9 | 6 | 1 | 8 | 6 | 0 |
| exposure | 11 | 4 | 0 | 12 | 4 | 0 |
| effect (pp, within 1) | 5 | 4 | 1 | 5 | 5 | 0 |

Ranges are Wilson 95% intervals.

The first-run rates are the honest estimate of extraction error. The fixes
were designed from this same sample, so the post-fix rates are optimistic.

First-run errors, grouped:

- **Combinations missed** (5): "potentiated docetaxel-induced", "AR
  knockdown enhanced DTX-induced", "augmented the ability of ATRA",
  "Aphidicolin with or without RA", and a table of hepatocytes "treated with
  18α-GL and TGF-β1".
- **Compound name inside a protein name** (3): "mammalian target of
  rapamycin (mTOR)" made mTOR an abbreviation for rapamycin.
- **Direction** (3): a direction word reached across a second one ("a
  temporarily increasing peak followed by persistent decrease"); "arrested
  the cells before S phase" was read as S-phase accumulation; a table with a
  sub-G1 column took minus the G0/G1 change (+12.6 pp) instead of S plus
  G2/M (−1.6 pp).
- **Cell model** (7): generic dictionary names ("Cell line", "B cell"); one
  line taken from the paragraph for a sentence about "all four cell lines";
  lines missing from the dictionary (FA6, HOS, DOK) or too short to match
  safely (HK-2).
- **Model statements and non-phase findings**: "support for a model
  whereby", and p145 antigen levels across phases.
- **A missed G2 block**: "prevented from reaching mitosis by topotecan".

Residual errors after the fixes (6):

- four cell-model errors (FA6, HOS, HK-2, DOK);
- a co-treatment sentence whose subject is another drug;
- two sentences joined by the sentence splitter.

The 16 "missing by rule" disagreements are values (dose, exposure, cell
line) stated outside the sentence. They are left missing, not guessed. That
is why exposure agreement is low and is the main reason few records reach
type A.

A first version of the hyphenated-prefix rule also removed the compound
itself (87 S-adenosylmethionine records, trans-resveratrol, "all
trans-retinoic acid"). It was found on the whole re-extraction and narrowed
before the rescore. Amendment 5 records this.

## 4. Model and benchmark

For a held-out condition (compound, dose, cell line, plate):

    L0 = b + w_m · m
    L1 = b + w_m · m + w_A · E_A + w_B · E_B + w_C · E_C

- `m` is the drug-and-dose value from training plates (cell-state task 1's
  M1). It is 0 when fewer than five training conditions remain.
- `E_A` is the median Δ(S + G2/M) of type A records within 10-fold of the
  dose. Records in the same Cellosaurus line are preferred.
- `E_B` is a(dose) × the mean over papers of each paper's mean direction.
- `E_C` is a(dose) × the mechanism direction.
- Missing evidence is 0, the prespecified fallback, and the view says why.
- When no IC50 is known, a(dose) = 0.5.

The weights are fitted separately for each held-out (plate, cell line) fold.
The fit is a treatment-macro weighted least absolute deviation, with a free
intercept and non-negative slopes. It is solved exactly as a linear programme
with HiGHS (scipy 1.13.1). The `m` values of a fold's training rows are
themselves computed out of fold.

The benchmark reuses cell-state task 1 exactly:

- the same held-out conditions (leave one plate out, with the target's line
  also excluded);
- the same treatment-macro MAE;
- the same two-way cluster bootstrap (2,000 draws, seed 20261204).

The run checks that M0 and M1 reproduce `tahoe-cell-state-1/result.json`.

Comparators:

- no change (M0);
- drug and dose (M1);
- the same model without literature (L0);
- **swap control (L1_swap)**: each compound receives the literature of the
  compound with the nearest publication count, and the weights are refitted;
- a planted feature, which must be used, and a noise feature, which must not.

### Result

The run reproduced cell-state task 1 exactly: on the covered conditions, no
change scored 4.01 pp and drug and dose 4.40 pp.

Treatment-macro MAE in pp, with 95% two-way cluster bootstrap intervals for
the paired differences:

| Population | Conditions | No change | Drug and dose | L0 | L1 | L1 swapped | L1 − L0 | L1 − L1 swapped |
|---|---:|---:|---:|---:|---:|---:|---|---|
| **covered (primary)** | 13,883 | 4.01 | 4.40 | 4.03 | 4.01 | 4.04 | **−0.016 (−0.033 to +0.001)** | −0.022 (−0.059 to +0.011) |
| all eligible | 16,035 | 4.04 | 4.33 | 4.05 | 4.00 | 4.04 | −0.044 (−0.071 to −0.018) | −0.042 (−0.077 to −0.010) |
| covered, directly relevant evidence (E_A present) | 1,207 | 4.66 | 6.06 | 4.83 | 4.85 | 4.88 | +0.026 (−0.082 to +0.165) | −0.031 (−0.218 to +0.146) |
| covered, published measurement in the same line | 14 | 2.75 | 4.05 | 2.89 | 3.18 | 2.92 | +0.290 (−0.859 to +0.968) | +0.260 (−0.867 to +0.969) |
| covered, studied drug: a new experiment (any type A record) | 2,006 | 4.14 | 5.15 | 4.26 | 4.26 | 4.30 | +0.003 (−0.064 to +0.088) | −0.034 (−0.147 to +0.077) |
| covered, drug with no direct studies | 11,877 | 3.98 | 4.27 | 3.99 | 3.97 | 3.99 | −0.020 (−0.035 to −0.004) | −0.020 (−0.056 to +0.014) |
| uncovered: no Tahoe training data for the drug and dose | 2,152 | 4.13 | 4.13 | 4.09 | 3.96 | 4.07 | −0.129 (−0.223 to −0.054) | −0.105 (−0.201 to −0.027) |

- **Decision (pre-registered): not demonstrated.** The interval of L1 − L0
  on the covered conditions includes 0.
- **Per evidence type**, on the covered conditions:
  - E_A only: −0.001 pp (−0.004 to +0.002);
  - E_B only: −0.002 pp (−0.005 to +0.002);
  - E_C only: −0.018 pp (−0.035 to +0.000).

  The mechanism term carries what little there is.
- **Controls.** A planted feature (the measured change plus noise) lowers
  error by 2.53 pp (−3.02 to −2.08), so the fit uses real signal when it
  exists. A pure-noise feature changes nothing (−0.000 pp).
- **Learned weights**, median over the 665 folds (range):

  | Weight | L1 | L1 swapped |
  |---|---|---|
  | intercept | −0.39 pp | −0.39 pp |
  | w_m, drug and dose | 0.152 (0–0.306) | 0.172 (0–0.342) |
  | w_EA, per pp of published DNA-content shift | 0.011 (0–0.042) | 0.000 (0–0.008) |
  | w_EB, per unit of dose-scaled direction | 0.000 (0–0.209); non-zero in 72 folds | 0.000 (0–0) |
  | w_EC, per unit of dose-scaled direction | 1.28 (0.26–1.66) | 0.70 (0.29–1.75) |

  The swapped mechanism keeps some weight. Most mapped mechanisms point the
  same way (37 of 53 are −1), so a swapped direction still says "the drug
  slows cycling, more at active doses". That is why the swap control does
  nearly as well on the covered conditions.
- **Against the repeatability ceiling.** On conditions measured twice, no
  change scores 3.97 pp and a second plate 3.16 pp. At most about 0.81 pp
  can be gained over no change. The primary gain (0.016 pp) is about 2% of
  that. The descriptive gain on uncovered conditions (0.16 pp against no
  change) is about 20%. It is a secondary result among eight populations and
  needs an independent test.

### Worked example (chosen before any result)

Abemaciclib 0.05 µM in A549 (CVCL_0023), plate 13. Tahoe measured −3.08 pp.
This condition has no Tahoe drug-and-dose value (fewer than five training
conditions), so `m` falls back to 0.

| Term | Fold weight | Value | Contribution |
|---|---:|---:|---:|
| intercept | | | −0.204 pp |
| drug and dose `m` | 0.267 | 0 (fallback) | 0.000 |
| E_A: median of 9 published DNA-content shifts, other lines, within 10-fold of the dose | 0.000 | −18.6 pp | 0.000 |
| E_B: 20 sources, mean direction −0.77 × a(dose) 0.079 | 0.179 | −0.061 | −0.011 |
| E_C: CDK4/6 inhibitor (−1) × a(dose) 0.079 | 1.462 | −0.079 | −0.116 |
| **prediction** | | | **−0.330 pp** |

Here a(dose) = 0.05 / (0.05 + 0.582), where 0.582 µM is the median IC50/GI50
of 56 human cell-line records. The literature moves the prediction in the
right direction, but only a little. The error falls from 2.94 pp (L0) to
2.74 pp; no change errs by 3.08 pp.

Of the 65 published records, 53 point the same way as the prediction
(fewer cycling cells) and 7 the other way. 20 are previously published
measurements, none in A549. In this fold E_A has weight 0, so the published
−18.6 pp contributes nothing.

### Where literature misled QHL

Among covered conditions with E_A present, the largest change in error was
for Topotecan 0.5 µM in BT-474 (CVCL_0179, breast), plate 8. Tahoe measured −1.29 pp.

The four published DNA-content measurements within 10-fold of the dose (PC-3
2 µM at 24 h and at 48 h, M21 1.5 µM, A549 0.075 µM) report S+G2/M rising by
+9.7 to +58.8 pp, with a median of +22.2 pp. With w_EA = 0.042, that term
adds +0.94 pp, and the TOP1-inhibitor mechanism adds +0.79 pp. L1 predicts
+1.00 pp (error 2.28) where L0 predicted −0.79 pp (error 0.49).

Topoisomerase-I inhibitors arrest cells with S/G2 DNA content, which a
DNA-content assay counts as S or G2/M. Tahoe's RNA-defined state can instead
see fewer cells expressing the S and G2/M programmes. A published measurement
is evidence about a different quantity, and the view says so.

## 5. In the workspace

The **Cell state** tab has a section **What the literature measured** for the
chosen compound, dose and line. It shows:

- every accepted published record, with conditions, endpoint, effect,
  uncertainty, locator, the quoted passage and links to PubMed, PMC, the DOI
  or ChEMBL;
- whether each record matches this condition (same line, dose within
  10-fold);
- whether each record agrees or conflicts with the Tahoe measurement, and
  whether the published records disagree among themselves;
- which records influenced the held-out prediction, through which evidence
  type, with the fold weight and the term's contribution in pp;
- the prediction's arithmetic and every fallback with its reason;
- the benchmark verdict. The evidence stays visible whatever the verdict.

A published measurement QHL retrieved is labelled **Previously published
measurement**. It is not a Tahoe measurement and not a QHL prediction. A filter
shows only the records that influenced the prediction, the published
measurements, the same-line records, or those that agree or conflict.

In a fresh clone the section shows the committed worked example. After the
commands below it shows every compound. The section makes no network request:
the source links are ordinary links that the scientist chooses to open.

## Reproduce

```bash
python src/literature_corpus.py identifiers
```

```bash
python src/literature_corpus.py search
```

```bash
python src/literature_corpus.py freeze
```

```bash
python src/literature_corpus.py fulltext
```

```bash
python src/literature_extract.py extract
```

```bash
python src/literature_extract.py audit-sample
```

```bash
python src/literature_extract.py audit-score
```

```bash
python src/literature_benchmark.py run --workers 6
```

```bash
python src/literature_view.py --drug Abemaciclib --dose 0.05 --line CVCL_0023
```

```bash
python tests/test_literature_evidence.py
```

```bash
python tests/test_literature_view.py
```

The benchmark needs the local cell-state run (`python src/cell_state.py run`).
