# Evidence library and its evaluation (`evidence-library-1`)

**What this is.** A versioned, searchable library of sourced biological claims for tumour-immunology research, and a test of how well Helios finds, cites and declines to over-read that evidence.

**What this is not.** Research use only. It shows what published sources report. It is not a treatment recommendation, not a prediction about any patient, and not evidence that Helios has predictive value. Drafting, checking, question writing, judging and scoring were all automated; none of it is expert review.

- **Library:** `experiments/evidence-library-1/library.json` (version 1.0.0, built 2026-12-10), with `verification-receipt.json`.
- **Evaluation:** `questions.json`, `model.json`, `benchmark.json`, `first-run.json`, `embeddings.json`, and an unfilled `review-sheet.json` in the same folder.
- **Code:** `src/helios_evidence_build.py` (builds and re-checks the library against its sources), `src/helios_evidence.py` (search, fitting, scoring).
- **In the workspace:** Biology tab → *Evidence library*.

## 1. What the library holds

**149 independently sourced claims were added and verified: 143 literature claims from 136 publications, and 6 pathway entries from Reactome.** 144 literature claims were drafted; 1 was dropped because it repeated the quotation of another entry from the same publication.

| Topic area | Claims |
|---|---|
| Tumour genetics and gene expression | 18 |
| RNA and protein measurements | 18 |
| Tumour heterogeneity | 18 |
| Antigen presentation | 20 |
| Immune recognition | 20 |
| Tumour microenvironment | 19 |
| Immune response measurements | 18 |
| Clinical endpoints and their limitations | 18 |

Every entry stores the original source (PubMed id, DOI, citation, title), publication date, study population, cancer type, measurement type, evidence strength with a one-line reason, limitations, and contradictory or qualifying findings with their own sources.

- **Primary research is kept apart from reviews.** 134 claims come from primary research; 15 from reviews (4), meta-analyses (2), consensus guidelines (3) and a curated database (6). PubMed's own publication-type tags override the drafted label.
- **Publications about the same patients are grouped.** The 136 publications fall into 126 study families (132 with the six Reactome entries, each its own family); 6 families hold more than one publication (for example four TRACERx lung papers and four TCGA pan-cancer papers). Search results from the same family are marked as not independent of each other.
- **Evidence strength:** established 23, replicated 40, single study 69, contested 8, preliminary 9.
- **Contradictions:** 87 claims record 124 contradictory or qualifying findings; every one of their citations resolves in PubMed.

## 2. How each claim was verified

A claim is kept only if all of these hold (`python src/helios_evidence_build.py recheck` repeats them against the live sources):

1. **Verbatim quotation.** The supporting quotation is found word for word in the PubMed abstract of the cited record (after normalising dashes, case and spacing). An altered number or word fails. All 143 pass. The abstract itself is not stored, only its SHA-256.
2. **Identity.** The DOI equals the one PubMed lists, and the record is not retracted.
3. **Second bibliographic source.** Every publication was also looked up in Europe PMC: 136 of 136 found, titles agree for all, DOI agrees for 135; for the remaining one (a 1983 paper) PubMed lists no DOI and Europe PMC supplies it.
4. **Pathway entries.** The Reactome identifier resolves (release 98) and every listed gene is a participant.
5. **Wording check.** Whether a plain-language statement is faithful to its quotation cannot be machine-checked, so a separate automated reader compared each of the 143 statements with its quotation, and a second reader compared the flagged ones with the full abstract. Result: 97 supported by the quotation, 17 supported by the abstract beyond the quotation, and **29 reworded because the draft said more than the source**. Each search result shows which of the three applies.

**Not checked.** UniProt and the NCI website were blocked by the network policy of the build environment. No UniProt entry and no NCI page is claimed as checked. Full texts were not used for the library; a claim rests on what the abstract says.

Bibliographic records and abstracts come from PubMed (NCBI E-utilities); each entry links to its DOI.

## 3. How the evaluation was built

- **Questions.** 126 distinct scientific interpretation questions: direct 34, missing evidence 18, contradictory measurements 20, different specimens 18, ambiguous terminology 18, unsupported causal conclusions 18. For 34 of them the library holds no answer, by design; many of those sit close to an existing entry (the right finding in the wrong cancer type, specimen or measurement).
- **Answer key.** Two writers drafted the questions. For each question the top five entries of every untrained retriever were pooled with the writer's own key and shuffled; an independent judge, who saw neither the writer's key, the category nor which retriever proposed an entry, marked the entries that answer the question. The judge's marks are the key. Writer and judge agreed on which questions the library can answer in all 126 cases; 5 writer keys were narrowed and 1 widened. Before the model was frozen, 107 further entries ranked highly by some method but not yet judged were judged too; none was accepted.
- **Held-out study families.** 51 of the 126 literature families are reserved whole, per topic area, by a fixed hash. A question is a held-out question if any acceptable entry belongs to a reserved family; questions with no answer are split by a hash of their id. That gives 63 development and 63 held-out questions.
- **Methods compared.** Keyword search; semantic search in two forms (latent-semantic fitted on development text, and a released neural sentence encoder used without fine-tuning); the existing trained re-ranker with its weights frozen; knowledge-graph-assisted search (entities, contradiction links, study families); a re-ranker trained on this library's development questions; and graph search with a consistency check that declines when the question names a marker or cancer type the best entry does not cover.
- **Fitting.** Everything fitted uses development questions only: latent dimension, graph weights, re-ranker weights, each method's decline threshold, and which consistency rule is on. The model was committed before the held-out questions were scored.
- **Scoring.** *Correct* means the top entry is acceptable and Helios answered, or the library has no answer and Helios declined. *Unsupported conclusion* means Helios answered and its top entry is not acceptable. Intervals are Wilson 95%; paired comparisons use the exact McNemar test. The nine comparisons were listed in the code before scoring.

## 4. Results on held-out questions

63 held-out questions: 42 the library can answer, 21 it cannot.

| Method | Correct | 95% interval | Right entry first when an answer exists | Right paper cited, of answers given | Unsupported conclusions | Declined when no answer exists | Both sides shown on conflict questions | Correct on tuning questions | Correct in first run |
|---|---|---|---|---|---|---|---|---|---|
| Keyword search (BM25) | 40 of 63 (64%) | 51%–74% | 40 of 42 | 64% | 23 of 63 | 0 of 21 | 10/14 | 41 of 63 | 40 |
| Latent-semantic search | 32 of 63 (51%) | 39%–63% | 30 of 42 | 53% | 25 of 63 | 4 of 21 | 9/14 | 41 of 63 | 35 |
| Neural sentence encoder, as released | 45 of 63 (71%) | 59%–81% | 37 of 42 | 68% | 17 of 63 | 9 of 21 | 10/14 | 46 of 63 | 45 |
| Existing trained re-ranker (frozen) | 33 of 63 (52%) | 40%–64% | 34 of 42 | 54% | 26 of 63 | 2 of 21 | 9/14 | 41 of 63 | 33 |
| Graph-assisted search | 39 of 63 (62%) | 50%–73% | 39 of 42 | 62% | 24 of 63 | 0 of 21 | 13/14 | 43 of 63 | 39 |
| Re-ranker trained on this library | 39 of 63 (62%) | 50%–73% | 39 of 42 | 64% | 20 of 63 | 3 of 21 | 11/14 | 45 of 63 | 35 |
| Graph-assisted search with consistency check (in use) | 41 of 63 (65%) | 53%–76% | 39 of 42 | 64% | 21 of 63 | 3 of 21 | 13/14 | 51 of 63 | 41 |

Correct answers by category (held-out):

| Category | Keyword | Latent-semantic | Neural | Existing trained | Graph | Library-trained | Graph + check |
|---|---|---|---|---|---|---|---|
| Direct | 14/14 | 9/14 | 14/14 | 11/14 | 14/14 | 12/14 | 14/14 |
| Missing evidence | 0/10 | 2/10 | 6/10 | 1/10 | 0/10 | 1/10 | 1/10 |
| Contradictory measurements | 13/14 | 11/14 | 11/14 | 10/14 | 12/14 | 12/14 | 12/14 |
| Different specimens | 1/9 | 2/9 | 3/9 | 1/9 | 1/9 | 1/9 | 3/9 |
| Ambiguous terminology | 7/7 | 2/7 | 6/7 | 6/7 | 7/7 | 6/7 | 6/7 |
| Unsupported causal conclusion | 5/9 | 6/9 | 5/9 | 4/9 | 5/9 | 7/9 | 5/9 |

Paired comparisons (held-out, exact McNemar):

| Method | Compared with | Method right, other wrong | Other right, method wrong | p |
|---|---|---|---|---|
| Re-ranker trained on this library | Keyword search (BM25) | 3 | 4 | 1.0 |
| Re-ranker trained on this library | Neural sentence encoder, as released | 4 | 10 | 0.1796 |
| Re-ranker trained on this library | Graph-assisted search | 3 | 3 | 1.0 |
| Existing trained re-ranker (frozen) | Keyword search (BM25) | 2 | 9 | 0.0654 |
| Neural sentence encoder, as released | Keyword search (BM25) | 9 | 4 | 0.2668 |
| Graph-assisted search | Keyword search (BM25) | 0 | 1 | 1.0 |
| Graph-assisted search with consistency check | Graph-assisted search | 3 | 1 | 0.625 |
| Graph-assisted search with consistency check | Re-ranker trained on this library | 6 | 4 | 0.7539 |
| Graph-assisted search with consistency check | Keyword search (BM25) | 3 | 2 | 1.0 |

### What the results say

- **Finding the evidence works.** When the library holds the answer, keyword and graph search put an acceptable entry first for 39 or 40 of 42 questions about studies that nothing was fitted on.
- **Declining does not work yet.** When the library holds no answer, every method usually answers anyway. The method in use declined for 3 of 21 such questions; the best, the neural encoder, for 9 of 21. On the "different specimens" questions the best score was 3 of 9. A researcher must read each result against its stated cancer type, specimen and measurement, which every result shows.
- **Training did not help on independent studies.** The re-ranker trained on this library's questions scored 39 of 63 against 40 for keyword search. The existing trained re-ranker scored 33. The untrained neural encoder scored highest (45), and the library-trained re-ranker was not better than it (4 questions against 10).
- **The consistency check looked better in development than it is.** It was written after looking at development questions the library cannot answer, and scored 51 of 63 there. Held out, it scored 41 of 63: 3 questions gained and 1 lost against plain graph search, which is not distinguishable from chance.
- **Nothing is statistically distinguishable from keyword search** at this sample size. The intervals are wide (roughly ±12 points).
- **The neural encoder is not what the workspace uses.** The workspace runs with the standard library and numpy and cannot encode a new free-text question without the encoder model. Its benchmark row uses cached vectors for the benchmark questions only.

### Two scoring runs

The held-out questions were scored twice, and both runs are in `benchmark.json`. After the first scoring (model `66d4e076`), a leak test written beforehand failed: the latent-semantic method weighted words using document frequencies counted over every passage, including passages from reserved families, although it was described as fitted on development text only. No answer labels were involved, but the description was untrue. The weights now use development passages only; everything was refitted and committed (model `194aa3ad`) before the second scoring. Only the latent-semantic row (35 → 32) and the library-trained re-ranker (35 → 39) changed. No choice was made using either run.

### Limits of this evaluation

- Questions, answer key and scoring are automated. A model wrote the questions, a separately prompted model judged them, and the same family of model drafted the library. Agreement between them is not independent of shared blind spots.
- 63 held-out questions is a small sample.
- "Held out" means the study families' questions were never used for fitting. The passages themselves are in the search index, as they must be to be found.
- The questions measure finding, citing and declining. They do not measure whether a conclusion a scientist draws from the evidence is right.
- **Expert review is separate.** `review-sheet.json` lists the 63 held-out questions with their answer keys for a domain scientist. It ships unfilled and contains no automated score; nothing in it feeds the benchmark.

## 5. Using it

```bash
python src/helios_evidence.py library
```

```bash
python src/helios_evidence.py search "Does a high mutation count predict benefit from checkpoint blockade in every cancer type?"
```

```bash
python src/helios_evidence.py benchmark --split test
```

```bash
python tests/test_helios_evidence.py
```

In the workspace (`python src/workspace.py serve`), open the Biology tab.

![Evidence library search in the Biology tab](images/evidence-library-answer.png)

![Held-out evaluation as shown in the Biology tab](images/evidence-library-evaluation.png)
 Each result shows the statement, the verbatim quotation, the source link, who was studied, how it was measured, the strength of evidence and why, the limitations, any contradictory findings with their sources, the wording-check result, and whether it reports the same patients as another result. When Helios declines it says why, and lists the closest entries for reference only.

See also `docs/prospective-benchmark-audit.md` for what a prospective, blinded test of Helios would need, and `docs/display-recognition.md` for the published-case reconstructions.
