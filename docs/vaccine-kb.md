# Helios biology explainer — cancer-vaccine knowledge base (`vaccine-kb-1`)

This is the first version of Helios that can **read a cancer-vaccine study and explain the biology of a
coded tumor case, with evidence a scientist can inspect.** It adds a sourced knowledge base, a trained
passage-selector, a product view in the workspace, and a scoring rubric — all CPU-only, with no prompt text
committed to Git and no licensed data touched.

- **Code:** `src/helios_biology.py` (KB loader + validator, retrieval corpus, three passage-selection
  methods, evidence-rule classifier, product payload, scoring rubric, CLI).
- **Artifacts (versioned, in Git):** `experiments/vaccine-kb-1/kb.json`, `questions.json`, `case.json`,
  `ranker-weights.json`, `benchmark.json`, `scoring.json`.
- **Workspace:** the **Biology** tab in `src/workspace.py` / `src/workspace.html`
  (`GET /api/helios/biology`, `POST /api/helios/biology/answer`).
- **Tests:** `tests/test_helios_biology.py` (8 tests, incl. the two evidence-logic tests).
- **Research use only.** Explains published biology on a *coded* case; it is **not** a treatment
  recommendation, and it is kept **separate from patient-level prediction accuracy**
  (`experiments/vaccine-induced-1`).

Run it:

```bash
python src/helios_biology.py kb         # validate the knowledge base
python src/helios_biology.py train      # fit the ranker on dev questions only
python src/helios_biology.py benchmark  # keyword vs untrained retrieval vs trained
python src/helios_biology.py score      # automated rubric (scientist review left open)
python src/helios_biology.py ask "Did the vaccine produce a response that was not there before?"
python tests/test_helios_biology.py     # regression + evidence-logic tests
```

---

## 1. The versioned biological knowledge base

`kb.json` is `qhl-vaccine-biology-kb/1`, **v1.0.0**, with **25 claims** grounded in the neoantigen-vaccine
literature. It covers what tumor DNA and RNA reveal, how tumor variation changes interpretation, how
antigens are presented, what T-cell recognition means, and what is measured after vaccination — plus a
conceptual overview of the peptide, mRNA, and dendritic-cell platforms (what each delivers, and which
findings transfer between them).

| topic | claims |
|---|---|
| tumor_dna | 1 |
| tumor_rna | 1 |
| tumor_variation | 3 |
| antigen_presentation | 4 |
| tcell_recognition | 6 |
| post_vaccination_measurement | 10 |

Each claim records **source** (citation, DOI/PMID/PMCID), the **exact passage** (quote + location +
`verbatim` flag), **cancer type**, **study population**, **assay**, **timing**, and **exceptions**.
**24 of 25 passages are verbatim quotations**; the one non-verbatim claim is an internal computational
result (clearly labelled as such, not a literature quote).

**Contradictory and negative findings are preserved, not smoothed away** — e.g. a class-I prediction
pipeline that produced a ~60% CD4 / ~20% CD8 response split; a dexamethasone (steroid) confound; an
anti-PD-1 (checkpoint) confound; β2M/HLA loss as an escape route; and a case where peptide reactivity did
**not** translate to autologous-tumor recognition.

**Held out for evaluation.** Three whole trials and their follow-ups are reserved as the evaluation set and
kept out of ranker training: GAPVAC-101 (Hilf 2019, `10.1038/s41586-018-0810-y`), IVAC MUTANOME
(Sahin 2017, `10.1038/nature23003`), and the NeoVax follow-up (Hu 2021, `10.1038/s41591-020-01206-4`).
Their passages live in the retrieval corpus (they are the *targets* the test questions retrieve against),
but none of them is ever used as a **dev training** gold — the regression tests enforce this.

Grounding anchors (used for dev): Ott 2017 NeoVax melanoma (`10.1038/nature22991`), Keskin 2019 GBM
(`10.1038/s41586-018-0792-9`), Carreno 2015 dendritic-cell melanoma (`10.1126/science.aaa3828`).

---

## 2. One measurable capability: select the passage that answers the question

The task is **passage selection**: given a researcher's question, return the KB passage that answers it.
Three methods are compared on the **same** sourced corpus:

- **A — keyword (BM25):** classic lexical ranking. A strong baseline whenever a passage uses distinctive
  vocabulary.
- **B — untrained retrieval:** TF-IDF cosine + a fixed biology-concept / endpoint boost (`0.3·concept +
  0.2·endpoint`). **No labels are fit** — it only encodes which biology words matter.
- **C — trained ranker:** a listwise softmax logistic model over seven interpretable features —
  `[bias, cosine, concept_overlap, endpoint_match, endpoint_mismatch, temporal_match, negation_match]` —
  with weights fit **on the dev questions only**, with hard examples up-weighted (×2).

The question set (`questions.json`, `qhl-vaccine-biology-questions/1`) has **20 dev + 8 test** questions.
The **hard** dev questions are deliberately adversarial: wording is similar but the biology differs — e.g.
*pre-existing recognition* (detectable at baseline) vs a *newly detected* response (absent before, paired
pre/post). The test split is the held-out trials.

### What was actually trained, and on what

The fitted weights (`ranker-weights.json`, seed 1904, deterministic) are:

| feature | weight |
|---|---|
| cosine | **+2.56** |
| concept_overlap | **+1.04** |
| endpoint_match | **+0.90** |
| temporal_match | +0.40 |
| negation_match | −0.03 |
| endpoint_mismatch | +0.02 |
| bias | −0.00 |

The model learned to trust lexical cosine **and** the biology features — `concept_overlap`,
`endpoint_match`, `temporal_match` — that carry the pre-existing-vs-newly-detected and before-vs-after
distinctions pure keyword overlap cannot. It was fit on the **20 dev questions only**; the 5 held-out-trial
passages that back the test questions were excluded from training (recorded in the weights file as
`held_out_trials_excluded_from_training`, and enforced by `test_no_heldout_leakage_into_training`).

### Benchmark (reproduce with `python src/helios_biology.py benchmark`)

| split | method | acc@1 | acc@3 | MRR | hard acc@1 |
|---|---|---|---|---|---|
| dev | keyword | 0.700 | 0.950 | 0.823 | 0.625 |
| dev | untrained | 0.900 | 1.000 | 0.950 | 0.875 |
| dev | **trained** | **0.900** | **1.000** | 0.933 | **0.875** |
| test | keyword | 1.000 | 1.000 | 1.000 | 1.000 |
| test | untrained | 0.875 | 1.000 | 0.938 | 1.000 |
| test | **trained** | **1.000** | 1.000 | 1.000 | 1.000 |

**How many answers improved or got worse.** Against keyword on dev, training **corrected 4** questions
(`q_lowburden`, `q_class`, `q_intratumoral_hard`, `q_nobaseline_hard`) with **0 regressions**; hard-question
acc@1 rose from 0.625 → 0.875. On the held-out test split, trained matches keyword (1.000) and does not
trail it. **Honest reading:** keyword is already perfect on the test split because those passages use
distinctive vocabulary — training's measurable value shows on the **hard, generic-phrasing dev collisions**,
which is exactly where a scientist's loosely-worded question lands.

---

## 3. In the product: the Biology tab

`GET /api/helios/biology` returns the coded case, the selectable questions, and the benchmark summary;
`POST /api/helios/biology/answer` (`{candidate_id, question_id}`) returns, for one candidate and one
question:

- a **plain-English answer**,
- **what was measured in this patient** (the coded case's own measurements + the derived outcome),
- **what comes from other research** (the retrieved supporting passages, verbatim),
- **what remains unknown**,
- the **exact source** (citation, DOI, verbatim quote, location, exceptions).

The coded case `CODED-MEL-A` is built on the **public structure** of the NeoVax melanoma trial; it does
**not** re-identify any patient — candidate genes, HLA alleles, binding values and outcomes are
representative placeholders chosen to exercise the evidence rules.

![Biology tab: MELA-01 answered as newly detected, with verbatim Ott 2017 and Carreno 2015 evidence, a remains-unknown panel, and the exact source](images/vaccine-kb-biology-tab.png)

### Two evidence rules, enforced in code *and* tested

- **Rule A — a "newly detected" claim requires a pre-vaccination baseline.** Remove the baseline and Helios
  withdraws the claim: the outcome falls back to *present after vaccination* and the answer opens with
  *Unknown … the response may have pre-existed.* → `test_rule_A_no_baseline_withdraws_newly_detected`.
- **Rule B — a pooled-only result leaves the individual candidate unknown.** If the only positive evidence
  is an un-deconvoluted pool, the individual candidate's outcome is `unknown`, not a claimed response.
  → `test_rule_B_pooled_only_leaves_candidate_unknown`.

Both tests also check the **control** direction — an individually-deconvoluted, baseline-negative positive
(MELA-01) *is* correctly called `newly_detected`, so the rules are specific, not blanket caution.

---

## 4. Scoring: automated review vs scientist review (kept separate)

`python src/helios_biology.py score` writes `scoring.json` (`qhl-vaccine-biology-scoring/1`). For each of
the **8 test questions** it records whether the trained system:

1. **identifies the correct biological endpoint**,
2. **cites a passage that supports it**,
3. **acknowledges missing evidence** when the gold passage records exceptions.

Automated review rates on the test split: **endpoint 1.00, citation 1.00, missing-evidence 1.00.**

**Scientist review is a separate column and is never auto-filled** — each item carries an open
`scientist_review` block (`identifies_correct_endpoint / cites_supporting_passage /
acknowledges_missing_evidence / reviewer / reviewed_utc`, all `null`) for a human to complete. The
automated check is a machine check of endpoint/citation/missing-evidence, **not** a substitute for expert
judgement, and all of this is kept **separate from patient-level prediction accuracy**.

### One case training corrected, one case it still fails

- **Corrected — `q_intratumoral_hard`:** *"In glioblastoma, where did the vaccine-induced T cells end
  up?"* (gold `measure_intratumoral_trafficking`). **Keyword** ranked `measure_persistence_memory` first
  (gold only 2nd), misled by the shared "vaccine-induced T cells" vocabulary. The **trained** ranker (and
  the untrained one) put the intratumoral-trafficking passage first — the biology features separated
  *where the cells went* from *how long they persisted*.
- **Still failing — `q_newly_hard`:** *"Did the vaccine produce a response that had not been there before
  it was given?"* (gold `measure_paired_denovo`). The **trained** top-1 is wrong (`escape_b2m_hla_loss`),
  with the gold recoverable only at **rank 3**. Notably the **untrained** method gets this one right at
  rank 1 — a genuine limitation: hard-example up-weighting helped the collisions it corrected but cost this
  paraphrase, where "had not been there before" matches the *escape* passage's surface wording. It is
  reported, not hidden; acc@3 still recovers the gold.

---

## 5. Plain-English answer: what can a cancer researcher learn from Helios today?

**Before this version,** Helios ranked vaccine candidates and showed which inputs were present or missing.
It could tell you *which candidate looks promising*; it could not *read the study and explain the biology*.

**Now,** a researcher can pick a coded case candidate and a biological question and get, in plain English:
what was measured **in that patient**, what comes from **other research** (the exact verbatim passage, with
cancer type, population, assay, timing, and exceptions), and **what remains unknown** — with the evidence
logic enforced. Concretely, a researcher can now learn things the previous version could not express:

- **Whether a response is genuinely *new* or was already there** — and Helios refuses to call it "newly
  detected" without a pre-vaccination baseline (Rule A). This is the single most-confused distinction in
  the field, and it is now a checked behaviour, not a hope.
- **Whether an individual candidate's "positive" is real or just rides a pooled signal** — a pooled-only
  result is left *unknown* until deconvolution (Rule B).
- **The exact passage behind every claim**, so the scientist inspects the evidence rather than trusting a
  summary — including the contradictory and negative findings (CD4/CD8 inversion, steroid and checkpoint
  confounds, β2M/HLA escape, peptide-reactivity-without-tumor-recognition).

**How the answer was verified:**

1. **Grounding:** 24/25 passages are verbatim quotations checked against the source text (Ott 2017 full
   text via PubMed; companion-paper passages from their abstracts/figures); `python src/helios_biology.py
   kb` validates structure and provenance.
2. **The capability is measured, not asserted:** a three-way benchmark (keyword vs untrained vs trained) on
   the same corpus, with whole trials held out for evaluation and the ranker fit on dev only; training
   corrected 4 dev errors with 0 regressions, and one still-failing case is reported honestly.
3. **The evidence rules are tested both ways:** removing the baseline withdraws the "newly detected" claim;
   a pooled-only candidate is left unknown; and the control positive is still correctly called new —
   `tests/test_helios_biology.py`, 8/8 passing, in CI.
4. **Separation of concerns:** biology explanation and passage-selection quality are scored **separately**
   from patient-level prediction accuracy, and automated review is marked distinctly from (unfilled)
   scientist review.

Everything runs on CPU; no prompt is committed to Git; no licensed or reserved data is used; the coded case
re-identifies no patient; and nothing here is a treatment recommendation.
