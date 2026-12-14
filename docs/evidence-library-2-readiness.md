# Evidence library 2: recovery, benchmark integrity, expert review and evaluation readiness

Status on 11 December 2026: **no method has been trained or scored on evidence library 2.** The benchmark
is not ready to train on. This page records what was preserved, the checks that now guard every
evaluation step, the expert-review tool that can supply the missing answer keys, and exactly what
remains before a scientifically valid training run.

Nothing here is evidence of better biological prediction. Retrieval and interpretation accuracy on
literature questions, once measured, will say nothing about any patient's outcome.

## 1. Recovery of the private build cache

The private build folder `.data-cache/evlib2/` is git-ignored and was never committed. It survived the
container restart intact. It was inventoried, backed up and the backup restored, all read-only
(`src/helios_evidence2_recovery.py`).

| Item | Count |
|---|---|
| Files (bytes) | 198 (19,068,492) |
| Writer inputs / written question files | 8 / 8 (360 development, 400 reserved-test questions) |
| Development judging inputs / judging map | 11 / 1 (486 questions, 3,377 candidates, mean 6.95 per question) |
| Completed development answer-key files | 3 of 11 (`judge_dev_0`, `_3`, `_6`: 135 of 486 questions) |
| Reserved-test judging inputs or keys | none (the test is sealed) |
| Instructions (writing, judging, auditing, drafting, review, annotation) | 6 |
| Claim-drafting, review and abstract files | 29 each, plus audit input/output and harvest logs |
| Agent scratch folders (`tmp_*`) | 36 files, kept as found, not run |

The backup is a deterministic tar.gz with a SHA-256 manifest inside and beside it. Restoring it into a
temporary folder reproduced all 198 files with matching checksums. It still matches the live cache file
for file. It is kept in `.data-cache/backups/` and is never committed, because it holds abstracts and
instructions.

```bash
python src/helios_evidence2_recovery.py inventory
```

```bash
python src/helios_evidence2_recovery.py backup
```

```bash
python src/helios_evidence2_recovery.py verify-backup .data-cache/backups/<archive>.tar.gz
```

```bash
python src/helios_evidence2_recovery.py check-vectors
```

**Committed question vectors, checked independently.** `question-vectors.npz` holds 1,646 unique texts
(384-dimensional, float16):

- 126 library-1 (legacy) questions;
- 760 question-plus-conclusion texts, one per written question (360 development and 400 test);
- the 760 conclusions on their own.

That is 0 missing, 0 extra and 0 overlapping, and it matches the private question files exactly.

**Not recoverable, and not invented.** The judging run for development pools 0–2 was stopped by a model
safeguard after `judge_dev_0` was written. The other judging runs ended before finishing, leaving only
`judge_dev_3` and `judge_dev_6`. Automated judging was **not** resumed or retried through another model or agent. The 351 missing
development keys do not exist anywhere, and no labels, metadata or study assignments were created to
fill them. 34 legacy questions have no source entry in the library, so no study family can be
assigned to them. Each is treated as its own group, and this is recorded rather than guessed.

## 2. Benchmark integrity checks

`src/helios_evidence2_integrity.py` checks the benchmark in stages: questions → development judging →
development keys → frozen → train → test judging → test keys → frozen → score. A stage passes only if
every earlier stage passes. Ingesting keys, training, cross-validation, pre-registration, writing
test pools and scoring all call it first. Any missing or inconsistent file stops evaluation and names
the file.

The checks cover:

- **Counts.** Exactly 360 new development questions, 126 legacy development questions and 400 reserved-test questions.
- **Question identity.**
  - Identifiers are unique and the question text is not duplicated.
  - Each writer's question set matches its input exactly.
  - Seeds sit on the right side of the split, and no study family appears on both sides.
  - Every question has a study family (or the recorded legacy exception).
- **Judging inputs.**
  - Every question is in exactly one judging input, and inputs are numbered without gaps.
  - The judging map matches the inputs exactly.
  - Each candidate's text is the mapped library entry's statement.
  - Each writer's seed entry is in its pool.
- **Answer keys.** Complete, valid and consistent with the candidate labels. Then they are frozen: a
  ledger records the SHA-256 of every input, key, map and question file, and any later change stops
  evaluation.
- **Digests recomputed before scoring.** The model digest is recomputed from its content (altered
  weights are refused). The library and embeddings digests, and the reserved-test question digest, must
  match the pre-registration.
- **Key sources.** Every key file is recorded as coming from an automated judge or an exported expert
  review.
- **Human-only policy.** The effective policy is the strictest of: the `--require-human-keys` flag,
  `QHL_REQUIRE_HUMAN_KEYS=1`, the committed manifest `experiments/evidence-library-2/key-policy.json`
  (written with `set-policy`, which refuses to weaken it), any frozen ledger that recorded the policy,
  and the pre-registration. Unsetting the environment variable therefore cannot weaken a registered
  experiment. The policy is enforced in `check`, `freeze-keys`, ingestion, training, cross-validation,
  pre-registration and scoring. Under it, `freeze-keys` also re-derives every installed expert key from
  the current accepted review history and refuses a stale or edited export. A frozen ledger is written
  once (exclusive create) and is never overwritten.

Results on the real cache:

| Stage | Result |
|---|---|
| questions | **pass**: 360 / 126 / 400; 34 legacy questions without a study family (recorded) |
| development judging | **pass**: 11 inputs, 486 questions, map consistent |
| development keys | **stopped**: 8 key files missing (`judge_dev_1, 2, 4, 5, 7, 8, 9, 10`); 135 of 486 questions have valid keys, all automated |
| train | **stopped**: as above, and the keys are not frozen |
| score | **stopped**: no test judging inputs, no model, no pre-registration (by design, the test is sealed) |

Regression tests run on synthetic builds (no private data): `tests/test_helios_evidence2_integrity.py`
(26 tests) and `tests/test_helios_evidence2_recovery.py` (6 tests). They cover:

- incomplete batches, truncated key files and gaps in numbering;
- duplicated questions and identifiers;
- altered model weights, an edited library and a wrong test-question digest;
- missing maps, questions missing from the map, and wrong or unknown mapped entries;
- seeds on the wrong side of the split, study families on both sides, and missing study families;
- keys edited after freezing;
- backup corruption and unsafe archive members.

## 3. Independent scientific review

`src/helios_review.py` and the page at `/review` in the local workspace let qualified researchers decide
the answer keys.

```bash
python src/workspace.py serve
```

Then open `http://127.0.0.1:8765/review`.

**What a reviewer sees, one question at a time:**

- the research question and the proposed conclusion;
- every candidate entry, with:
  - its plain statement;
  - the verbatim supporting passage from the source abstract;
  - the study population, cancer type and measurement;
  - the structured experimental context;
  - limitations and noted contradicting findings;
  - links to PubMed, the DOI and the full text.

Packets are built only from judging inputs that pass the integrity checks.

**What a reviewer never sees:**

- library entry ids;
- the question writer's intended answer;
- other reviewers' decisions;
- any automated assessment.

**How decisions are made:**

- **Labels.** The reviewer labels each candidate as supports, contradicts, related but not applicable,
  or irrelevant. They also record directness (measured or inferred), missing evidence, confidence and a
  comment.
- **Three separate judgements.** Relevance (is each entry applicable: supports or contradicts, versus
  related-not-applicable or irrelevant), stance (does each applicable entry support or contradict), and
  sufficiency (is the applicable evidence, taken together, enough for a verdict). `insufficient` is
  always allowed and keeps every entry's stance, so applicable conflicting evidence stays relevant for
  retrieval. `supported` needs at least one supporting entry and `contradicted` at least one
  contradicting entry. Reaching a verdict over applicable entries that disagree needs a written
  explanation. Keys carry `applicable` and `stance_conflict`; metrics report the conflicting-evidence
  questions separately (`questions_with_conflicting_evidence`).
- **Recusal.** A conflict of interest is recorded with its reason.
- **Qualifications.** Registration records the degree, field, years of experience, conflicts and an
  independence attestation. Reviews count only after a study coordinator verifies the qualifications
  (`verify-reviewer`, command line only).
- **Independent reviews.** Each question needs two independent reviews from verified reviewers.
- **Original reviews are kept.** A reviewer's first submission is their original, independent review
  and can never be replaced. A correction is a separate `review_corrected` event with a reason. It is
  allowed only while nobody else has reviewed the question, so nobody can change an answer after the
  other review exists. Status and agreement are computed from originals; any substantive correction
  sends the question to adjudication, and the adjudicator sees originals and corrections side by side.
- **Adjudication.** Disagreements on any label, the verdict or directness (or a corrected review) are
  assigned by the coordinator (`assign-adjudicator` or `assign-open`, command line only) to a third
  verified reviewer who neither reviewed nor recused. Only that assigned adjudicator can see the
  reviews, without names; the original reviewers and everyone else see nothing. A written rationale is
  required, and the question is then locked.

**Agreement.** Reported for verdicts and for candidate labels, using the original independent reviews
only (never corrections or adjudications). The page withholds agreement below 10 doubly reviewed
questions; per-pair statistics are command line only:

- percent agreement;
- Krippendorff's alpha (nominal), with a bootstrap 95% interval;
- Cohen's kappa for each reviewer pair.

**History.** An append-only, hash-chained log. Each event carries the hash of the one before it, so
editing, deleting or reordering any event is detected and further recording is refused. A correction
is a new event that supersedes the old one; both are kept.

**Separation from automated assessments.**

- `export-keys` writes human keys, with provenance, to the review folder.
- `install-keys` places them in the benchmark pool by pool. It archives, never deletes, any automated
  file it replaces, and it is refused once a split is frozen.
- `compare-automated` writes a separate, labelled report and is not part of the page.

Limits:

- **Identity and authorisation limits.** Registration issues a one-time access code (only its hash is
  stored); every reviewer action needs reviewer id plus code. This prevents casual impersonation on a
  shared machine, not a determined local user with file access. There are no coordinator accounts:
  coordinator actions (verification, adjudicator assignment, export, install) are command line only.
  Qualifications are self-declared until the coordinator verifies them. The server listens on the
  local machine without encryption. The page's history view shows roles, not reviewer ids.
- A multi-site study would need institutional sign-in, encrypted transport and role-based access.
  That is a deployment, and nothing has been deployed.
- The hash chain detects changes inside the log. To detect a wholesale replacement, record the chain
  head (shown on the page and by `status`) somewhere outside the machine.

Tests: `tests/test_helios_review.py` (15 tests), `tests/test_evidence2_defects.py` (13 regression
tests written to reproduce the three defects below before they were fixed) and the `ExpertReviewApi`
tests in `tests/test_workspace.py`.

**Defects found after the first version, and fixed.** Each was reproduced before the fix:

| Defect | Before | After |
|---|---|---|
| A. Reviewer independence | Any reviewer could read both decisions on a disagreement, resubmit, and turn it into "agreed"; agreement was computed from the revised review | Only the assigned adjudicator sees details; originals are immutable; corrections are separate and only allowed before another review; agreement uses originals |
| B. Human-only keys | The env variable made `check` refuse automated keys, but `freeze-keys` froze them; a second freeze overwrote the ledger; unsetting the variable silently dropped the policy | Policy enforced at every stage and persisted (manifest, ledger, pre-registration); ledger written once; installed expert keys re-verified against review history |
| C. Conflicting evidence | `insufficient` cleared supports and contradicts, so genuinely applicable conflicting entries became negative retrieval examples | Stances kept whatever the verdict; `key_relevant` = supports ∪ contradicts; conflict questions reported separately |

## 4. Evaluation readiness

The seven existing methods are unchanged: keyword, graph, neural, graph + neural, relevance classifier,
context-aware classifier and ensemble. The scorer reports, per method, with Wilson 95% intervals:

| Measure | Field |
|---|---|
| Evidence retrieval accuracy | `evidence_retrieval_top1`, `evidence_retrieval_top3` (questions whose key has applicable evidence) |
| Correct interpretation | `verdict_accuracy`, `accuracy_among_delivered_answers` |
| Unsupported conclusions | `unsupported_conclusion_rate_among_delivered`, `unsupported_conclusions_per_question` |
| Correct abstention | `correct_abstention_rate` (and `incorrect_abstention_rate`) |
| Citation accuracy | `citation_accuracy_among_delivered` |
| Generalisation to unseen study families | development: cross-validation grouped by study family; reserved test: every test question comes from a family no method saw, plus the subset whose key cites only test entries |

Paired comparisons use bootstrap intervals and exact McNemar tests. The four registered requirements
(R1–R4) are unchanged.

**Sealed test.** Test pools cannot be written until a trained model exists and a pre-registration
naming its recomputed digest has been written. Scoring refuses any model, library or test-question set
that differs from the pre-registration, and a second scoring run must reproduce the stored answers
exactly.

**Synthetic rehearsal.** `python src/helios_evidence2_rehearsal.py` runs the real pipeline, start to
finish, in a temporary folder. It uses a made-up library, made-up questions and made-up keys, and it
runs in CI. It passed every stage, and eight gates were observed refusing:

- test pools before pre-registration;
- incomplete development keys;
- training before the keys were frozen;
- scoring before test keys existed;
- altered model weights;
- a test key edited after freezing;
- automated keys frozen under the human-only policy;
- an attempt to overwrite a frozen ledger.

Its receipt is `experiments/evidence-library-2/rehearsal-receipt.json`. **Its scores are synthetic and
measure nothing.**

## 5. What must happen before a scientifically valid training run

1. **Answer keys for the 351 development questions without one** (pools 1, 2, 4, 5, 7, 8, 9 and 10). In
   this project, automated judging of this material was stopped by a model safeguard and must not be
   retried through another model or agent. The route provided is independent expert review.
2. **A decision on the 135 existing automated keys** (pools 0, 3 and 6). Pool 0 came from the run later
   stopped by the safeguard. The recommendation is to review all 486 questions with experts and set
   `QHL_REQUIRE_HUMAN_KEYS=1`, so training uses only expert keys.
3. **Qualified reviewers.** At least three verified reviewers: two independent reviewers per question
   and an adjudicator. The development set is 486 questions with 3,377 candidate entries, so about 972
   reviews plus adjudications. The reserved test needs another 800 reviews for 400 questions.
4. **A registered agreement threshold before keys are accepted.** The 40-question pilot
   (`experiments/evidence-review-pilot-1/`) registers one for the pilot; the full benchmark must
   register its own before agreement is seen.
5. **Freeze the development keys, then ingest, train and cross-validate by study family.** Report the
   development estimates as development estimates.
6. **Commit the pre-registration** (frozen model digest, library digest, reserved-test question digest,
   requirements) **before** any reserved-test pool is written.
7. **Reserved-test keys for all 400 questions,** produced by the same expert procedure. Freeze them,
   then score once.
8. **Accept or revise the treatment of the 34 legacy questions without a study family.** Each is
   currently its own group in grouped cross-validation.
9. **Hosting with authentication,** if reviewers are not on this machine. That is a deployment and
   needs explicit approval.

## 6. Model-free structured retrieval (usable today, no trained model)

The verdict pipeline above (`interpret`) needs the trained decision model, which is gated behind the
human-key policy and does not exist in a clean checkout. A separate, **model-free** surface does work in
a clean checkout and is what a researcher can use now: `retrieve(question, specimen, k)` in
`src/helios_evidence2.py`, the CLI `python src/helios_evidence2.py retrieve "<question>" --specimen
<specimen>`, the route `POST /api/helios/evidence2/retrieve`, and the **Find literature for a research
question** panel on the Biology tab.

It ranks the 1,582 verified claims by lexical (BM25) and, when offline embeddings are present, neural
sentence similarity, then lays out each retrieved publication with the fields a reviewer needs:

- **cancer type, study population, and number of patients** — the count is parsed from the population
  text only when the text states one (`n=…` or "… patients"); it is never fabricated, and a grouped
  number such as "150,000 patient samples" is read whole, not as a truncated fragment;
- **endpoint / assay**, the **quantitative finding** as the authors' verbatim quote, and **limitations**;
- which of five **immune-response phenomena** the claim speaks to — pre-existing recognition,
  post-vaccination reactivity, a newly detected response, an amplified response, or a clinical outcome
  (a coarse tag over a broad library, stated as such; the quotation is authoritative);
- the **DOI/PMID** and citation.

Evidence that **applies** to the selected specimen is kept apart from related other-context evidence
(same applicability check as `interpret`). Publications that draw on the **same registered patient
cohort** (a trial id, or a shared dataset such as TCGA or CPTAC) are flagged so a researcher does not
count overlapping patients as independent replications.

`retrieve` makes **no supported/contradicted verdict** — that needs the tested model. And retrieved
literature is **kept out of the numerical candidate ranking**: `ranking_separation.literature_in_ranking`
is `False`, because adding retrieval on top of the shared-input recognition model showed no incremental
ranking gain on independent development data (`vaccine_benchmark.py rag`). Literature stays an evidence
display until an incremental predictive contribution is demonstrated on independent data.

```bash
python src/helios_evidence2.py retrieve "Are melanoma neoantigens recognised by T cells before vaccination?" --specimen tumor_tissue -k 8
```

Regression tests cover the pure functions and the route in `tests/test_helios_evidence2.py` and
`tests/test_workspace.py` (the retrieval tests never skip, since no model is required).
