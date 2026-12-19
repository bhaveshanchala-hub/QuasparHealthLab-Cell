# Helios capability matrix

**What this document is.** An audit of every Helios research milestone in this
repository (the other 39 documents under `docs/`, the matching `experiments/` folders and
`src/` modules). Each milestone was assigned to one of five capabilities. For
each capability it records the code that exists, the data it was trained on, the
population it was evaluated on, the strongest simpler method it had to beat, the
measured difference with its interval, and what is still missing.

**What it is not.** It does not add a result. Every number below is copied from a
committed result file or document, cited by path. No new scoring was run for this
audit.

**One rule throughout.** The five capabilities are scored on different things and
are never added together:

- Literature retrieval scores whether the right *publication* or *passage* was found.
- Biological interpretation scores whether a published finding was read or
  reproduced faithfully.
- Retrospective reconstruction scores whether Helios reproduces measurements that
  already exist.
- Candidate prioritisation scores whether a shortlist would have contained the
  better candidates, on data already used in development.
- Independent predictive validation scores frozen predictions against outcomes
  Helios had never read.

A retrieval accuracy of 1.000 says nothing about how well Helios predicts a cell's
response, and is never placed next to a prediction error in this document.

---

## Summary

| Capability | Strongest measured result | Beat the strongest simpler method? | Independent? |
|---|---|---|---|
| 1. Literature retrieval | evidence-library-1: 41/63 (65%, 53–76%) vs neural 45/63 and keyword 40/63 | **No.** Retrieval works when the answer exists (39–40 of 42), but the trained and graph methods add nothing over keyword search. Declining unanswerable questions fails (3/21). | No: automated questions and keys |
| 2. Biological interpretation | display-recognition-1: 12T 94/94 comparisons; independent reader first pass 50/55 | Not a comparison against a baseline. It is faithful reproduction with known errors (5 Helios errors on Mel15 found by a second reader). | Partly: second reader was automated, not an expert |
| 3. Retrospective reconstruction | within-tissue-rna-1: E2 orders same-tissue pairs 53.2% vs E1 50.0% (+3.2 points, 2.4–4.0) | **Yes, but weakly, on development data.** Covers ~15% of the distance to the replicate ceiling (80.3%). | No: GDSC2 already read |
| 4. Candidate prioritisation | cell-pick-1 at ~0.625 µM: RNA-guided pick −0.0070 log2FC vs drug-and-dose [−0.0126, −0.0012] | **Not at the registered primary dose** (−0.0027 [−0.0107, +0.0057]). The 0.625 µM result is a registered sensitivity analysis, i.e. an untested lead. | No: development donor groups |
| 5. Independent predictive validation | external-test-1 (GDSC2): E2 − E1 +0.00336 [−0.00185, +0.01066]; blind-reveal-1 (MIX-Seq): Helios − zero-change +0.11 pp [−0.22, +0.29] | **No.** Neither of the two scored independent tests beat its baseline. reporter-check-1 failed on specificity (16.9%). | Yes |

**Bottom line.** Helios can find and cite published evidence about as well as
keyword search, and it can reconstruct published measurements faithfully when a
second reader checks it. It has **not** shown, on any outcome it had not already
read, that a cell's pretreatment profile improves a prediction or a shortlist.
The only results that cleared a registered bar are on development data and are
small: 2–4% of the error, or 4% of the gap to a perfect choice.

---

## 1. Literature retrieval

Can Helios find the publication or passage that answers a biological question,
cite it, and decline when the evidence does not answer it?

| Field | Evidence |
|---|---|
| Implemented code | `src/helios_evidence_build.py`, `src/helios_evidence.py` (library 1); `src/helios_biology.py` (vaccine knowledge base); `src/helios_evidence2*.py` and `src/helios_review.py` (library 2, built but not scored) |
| Training data | Library 1: 149 sourced claims (143 from 136 publications, 6 Reactome); methods fit on 63 development questions. Vaccine KB: 25 claims; ranker fit on 20 development questions. Library 2: 1,582 claims and 486 development questions, but only 135 development answer keys exist, all automated |
| Evaluation population | Library 1: 63 held-out questions (42 answerable, 21 not), 51 of 126 study families held out whole. Vaccine KB: 8 questions from 3 held-out trials. Library 2: **none**; the 400-question test set is sealed and no method has been scored |
| Strongest baseline | Untrained neural sentence encoder (45/63) and BM25 keyword search (40/63) on library 1; keyword search (1.000) on the vaccine KB |
| Measured difference | Library 1 method in use 41/63 (65%, 53–76%); trained re-ranker 39/63. "Nothing is statistically distinguishable from keyword search" (`docs/evidence-library.md`). Declining: 3/21 for the method in use, best 9/21. Vaccine KB test: trained 1.000 = keyword 1.000; untrained 0.875 |
| Uncertainty | ±12 points on 63 questions; 8 questions on the vaccine KB. Questions, keys and scoring were all automated, so they share blind spots. The consistency check was designed after reading development questions (51/63 on development, 41/63 held out) |
| Missing evidence | Expert-written answer keys. The expert-review pilot (`experiments/evidence-review-pilot-1/`) is designed and pre-specified, but has no reviews yet. Library 2 now refuses automated keys by policy (`experiments/evidence-library-2/key-policy.json`) |
| Verdict | **Works as search; training adds nothing demonstrated; abstention fails.** |

---

## 2. Biological interpretation

Does Helios read or reproduce a published biological finding correctly, and does
a verified biological annotation add information to a prediction?

| Field | Evidence |
|---|---|
| Implemented code | `src/helios_display_recognition.py`, `src/helios_biology.py`, `src/gene_response.py`, `src/mechanism_check.py`, `src/literature_*.py` |
| Training data | display-recognition-1: none (published cases 12T, 4095, 4136, Mel15). helios-response-1: GSE243545, 9 patients. mechanism-check-1: ChEMBL 35 mechanisms (154 rows). literature-evidence-1: 4,720 accepted extractions from a corpus frozen at 2025-02-19 |
| Evaluation population | display-recognition-1: 94 comparisons for 12T; 55 cells checked by a second reader. helios-response-1: IGF1 rise in up to 6 patients. mechanism-check-1: 2,152 Tahoe conditions without a drug-and-dose value. literature-evidence-1: 13,883 covered Tahoe conditions |
| Strongest baseline | Second reader's reference table; the published claim itself; dose plus potency (mechanism); the same model without literature (literature) |
| Measured difference | display-recognition-1: 94/94 for 12T. The second reader's first pass agreed on 50/55 cells, and the 5 differences were Helios errors. The later 60/60 was reached after corrections, "a correction, not an independent confirmation". helios-response-1: the published IGF1 rise was **not reproduced** inside plasma-like cells (37.6% → 31.2%). mechanism-check-1: −0.064 pp [−0.297, +0.094], and 155% of the net gain came from one compound. literature-evidence-1: −0.016 pp [−0.033, +0.001] |
| Uncertainty | The second reader and adjudication were automated. The mechanism and literature tests are on Tahoe conditions already used |
| Missing evidence | Expert review of the reconstructed cases; any test where interpretation changes a decision |
| Verdict | **Faithful reconstruction with known error rate (~1 in 10 cells on first pass). Mechanism and literature features did not improve prediction.** |

---

## 3. Retrospective reconstruction

On data Helios has already read, does a model reproduce measured differences
between cells better than a simpler model?

| Experiment | Data, population | Strongest baseline | Measured difference [95% interval] | Verdict |
|---|---|---|---|---|
| within-tissue-rna-1 | GDSC2 8.5; 931,426 same-tissue pairs, 3,280 groups | E1 drug+dose+tissue (ties = 50.0%) | E2 53.2% (52.4–54.0); **+3.2 points (2.4–4.0)** | Improvement, weak, development |
| gdsc2-e2-scale-dev-1 | GDSC2, 466 donors, 5-fold by donor | E0 no cell difference | scaled E2 − E0 **−0.00873 (−0.01024, −0.00672)**, 2.2% of error | Improvement, development; hypothesis chosen after external-test-1 |
| equation-search-1 | GDSC2, 466 donors, outer donor folds | scaled E2 | −0.0400 (−0.0481, −0.0309); among solid lines only 0.006 | Mostly a blood-vs-solid contrast (post hoc); development |
| equation-benchmark-0.3.0 | PRISM val_donor, 66 groups | E1 tissue | E2 − E1 −0.00358 (−0.00653, −0.00079), 0.85% of error | Small; choice made after seeing results |
| expression-contribution | PRISM development slices | constant-cell network | −0.0055 [−0.0202, +0.0043] on both-unseen | No improvement |
| donor-signal-diagnostic | PRISM val_donor, 7 compounds | drug-specific tissue | −0.0113 [−0.0293, +0.0069] | No improvement |
| interaction-network | PRISM development slices | per-dose median | 0.7201 vs 0.6941 MAE on unseen scaffolds (worse) | Negative |
| tahoe-cell-state-1 | Tahoe, 13,883 conditions | no change (M0 4.01 pp) | M2 − M1 −0.054 pp (−0.251, +0.134); M2 worse than M0 | No improvement |
| cycle-response-1 | Tahoe reserved within-study test, 3,811 conditions | no change | −0.023 pp (−0.083, +0.032) | No improvement |
| published-example-1 | 1 GDSC2 pair (talazoparib, SCLC) | E0/E1 (tie) | E2 orders the pair the **wrong way** | Negative, one pair |

Implemented code: `src/within_tissue_rna.py`, `src/e2_scale_experiment.py`,
`src/equation_search.py`, `src/equation_benchmark.py`,
`src/expression_contribution.py`, `src/donor_signal_diagnostic.py`,
`src/interaction_network.py`, `src/cell_state.py`, `src/cycle_response.py`,
`src/published_example.py`. Training data: PRISM 19Q4 HTS002 + DepMap 24Q4
(263–329 donor groups) or Tahoe-100M (29–50 lines).

**Verdict.** Pretreatment RNA carries a small, reproducible ordering signal on
GDSC2 (3.2 points above a coin-flip tie-break). That signal disappears once a
drug-specific tissue baseline or a no-change baseline is used, and it was not
confirmed when tested on an independent assay (§5).

---

## 4. Experimental candidate prioritisation

Given a budget of three tests, would Helios's shortlist have contained better
candidates than the strongest simpler shortlist?

| Experiment | Population | Strongest baseline | Measured difference [95% interval] | Verdict |
|---|---|---|---|---|
| cell-pick-1, registered primary (~10 µM) | PRISM val_donor, 66 donor groups, 1,340 panels | drug-and-dose median | −0.0027 [−0.0107, +0.0057] log2FC | No improvement |
| cell-pick-1, registered sensitivity (~0.625 µM) | same | drug-and-dose median | **−0.0070 [−0.0126, −0.0012]**; also beats constant-profile and wrong-donor controls | **Untested lead**: 4% of the gap to the oracle pick, below the plan's 0.02 threshold |
| cell-pick-2 (post hoc dose contrast) | same | the same picks at other doses | 0.625 µM − 10 µM +0.004 [−0.014, +0.021]; 0.625 µM − 0.039 µM −0.010 [−0.021, +0.0004] | The lead is not specific to 0.625 µM |
| cell-pick-3 (repeatability challenger) | same | RNA picks | +0.0024 [−0.0013, +0.0059], sign flips across draws | No improvement |
| helios-shortlist-1 | Tahoe, 1,782,715 panel-gene pairs | compound structure only | 0 of 1,782,715 top-3s changed; 0.00 [0.00, 0.00] | Structural null (cell term could not reorder) |
| helios-shortlist-2, category A | same panels, second look | compound structure only | +0.0008 [−0.00006, +0.0018] | No improvement (registered); B +0.0015 [+0.0005, +0.0028] secondary only |
| vaccine-benchmark-1 | TESLA, 6 patients | top-3 NetMHCpan binding | net −1 patient [−0.667, +0.333] | No improvement; ~391 patients needed |

Code: `src/cell_pick*.py`, `src/helios_shortlist.py`, `src/helios_shortlist2.py`,
`src/vaccine_benchmark.py`.

**A separate, real result.** The compound-structure ranker (no cell information)
puts the best compound in its top three in 0.982 of familiar-compound panels,
against 0.794 for random (`docs/helios-shortlist.md`). That is ranking *compounds*,
not personalising to a cell, and it is on development data.

**Verdict.** No registered primary comparison shows that a cell's profile
improves the shortlist. The ~0.625 µM result is the best-supported hypothesis
Helios has. It is the one worth confirming blind, and the partner study in
`experiments/partner-validation-1/` is designed for exactly that.

---

## 5. Independent predictive validation

Frozen predictions scored once against outcomes Helios had never read.

| Test | What was frozen | Outcome population | Baseline | Difference [95% interval] | Verdict |
|---|---|---|---|---|---|
| gdsc2-external-test-1 | 4 PRISM-trained equations, prediction receipt before outcomes | GDSC2 8.5: 49,836 rows, 59 compounds, 466 cell models | E1 tissue | E2 − E1 **+0.00336 [−0.00185, +0.01066]**; no model beats E0 | **Not demonstrated** |
| blind-reveal-1 | cycle-response-1 checkpoint | MIX-Seq: 318 cases, 11 drugs, 99 lines | zero change | **+0.11 pp [−0.22, +0.29]**; 0 of 2,074 pairs ordered (all ties) | **Not demonstrated** |
| reporter-check-1 | tahoe-cell-state-1 RNA cycle rule | GSE146773: 1,059 FUCCI cells | reporter FACS gate | sensitivity 100%, **specificity 16.9% (13.3–21.2%)**, AUROC 0.75 | **Fails**: the zero point does not transfer |
| blind-comparison-1 | conversion to MIX-Seq | — | — | Conversion failed its own gate (MAE 2.09 vs 2.02 allowed); never scored | Not run |
| ctrpv2-feasibility-1, partner-scaled-e2-test | scaled E2 (λ = 0.434) | — | E0 | Data not reachable; no qualifying public cohort | Not run |
| partner-data-specification (7 drugs) | frozen bundle `1429a972…` | partner cohort | median and lineage | Protocol only | Not run |

**Verdict.** **Zero for three.** Every independent test that was scored failed to
beat its baseline. This is the most important line in this document.

---

## Which experiments reproduced an improvement, and which failed

**Cleared a pre-specified bar, all on development data:**

- within-tissue-rna-1: +3.2 ordering points over E1.
- gdsc2-e2-scale-dev-1: −0.0087 log2 over E0. This hypothesis was chosen after the
  independent test failed.
- equation-search-1: −0.040 over scaled E2. Most of this is a blood-vs-solid
  lineage contrast, found post hoc.
- equation-benchmark-0.3.0: −0.0036 over E1. The model choice was post hoc.
- helios-shortlist-1: the compound ranker beats random, with no cell information.
- helios-shortlist-2: category B only, which was the secondary category.
- cell-pick-1: the ~0.625 µM sensitivity analysis.

**Failed or not demonstrated:**

- Independent tests: external-test-1, blind-reveal-1, reporter-check-1.
- Retrieval: evidence-library-1 (training versus keyword search) and vaccine-kb-1
  (the held-out set).
- Tahoe cycling: tahoe-cell-state-1 and cycle-response-1.
- Biological features: literature-evidence-1 and mechanism-check-1.
- Expression: expression-contribution, donor-signal-diagnostic and the
  interaction network.
- Shortlists and picks: helios-shortlist-1 and helios-shortlist-2 (category A),
  cell-pick-1 at its primary dose, and cell-pick-3.
- vaccine-benchmark-1, and helios-response-1 (both the prediction test and the
  IGF1 reproduction).
- published-example-1: one pair, ordered the wrong way.

**Feasibility, infrastructure or not yet run:**

- Infrastructure: chembl-index, dataset-coverage, workspace, research-beta,
  helios-lab and helios-mycase.
- Never measured or never reached scoring: gpu-benchmark (never run on a GPU),
  blind-comparison-1, ctrpv2-feasibility-1, partner-scaled-e2-test and
  partner-data-specification.
- Feasibility only: prospective-benchmark-audit and vaccine-induced-1.
- Built but unscored: evidence-library-2.

---

## What this means for the next experiment

1. **Stop adding modelling work until one independent test succeeds.** Each new
   model so far has been tuned on data that was already read. The three
   independent tests all returned null.
2. **Confirm one lead rather than open new ones.** The ~0.625 µM RNA-guided pick is
   specific, small and pre-registerable. It is the confirmatory question in
   `experiments/partner-validation-1/`.
3. **Measure retrieval with experts before training on it.** The pilot in
   `experiments/evidence-review-pilot-1/` checks whether experts can agree. Only
   if they can is the full benchmark worth paying reviewers for.
