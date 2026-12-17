# Helios — scientific capability report

What the scientific engine actually contains, what a researcher can reach from Helios Studio, and what
is not present at all on a clean installation.

Compiled by reading the source at this branch, running the committed test suites, and re-measuring the
numbers quoted below. Where a number comes from a committed record rather than from a fresh run, the
record is named. Nothing here is an estimate.

---

## 1. Trained models

Nine components in this repository are genuinely fitted from data. Five more things that are often
mistaken for models are not.

### 1.1 Models in the vaccine workflow

| Model | Version string | What it predicts | Fitted on | Weights committed? | Reaches Studio? |
|---|---|---|---|---|---|
| TESLA shared model | `qhl-vaccine-benchmark-model/2` | existing T-cell recognition of a candidate | TESLA development candidates (6 patients, 608 tested candidates; Wells et al., PMID 33038342) | **no** — `.data-cache/vaccine-benchmark-1/shared-model.json`, git-ignored | yes, as a side-by-side comparison only; it never reorders the table |
| TESLA LOPO model | `qhl-vaccine-benchmark-model/1` | same, leave-one-patient-out | same | no | no |
| TESLA retrieval variant | `qhl-vaccine-benchmark-rag-model/1` | same, plus retrieval features | same | no | no |
| Zhao ELISPOT model | `qhl-vaccine-zhao-elspot-model/1` | post-vaccination ELISPOT response | Zhao 2026 development split (licensed supplement, DOI 10.3389/fimmu.2026.1829509.s001) | no | no — Advanced tools only |
| Synthetic demo ranker | `qhl-vaccine-case-demo-model/1` | nothing real: a software demonstration | invented synthetic cohort | **yes**, `experiments/vaccine-case-1/demo-model.json` | yes, on synthetic cases only, labelled as a demonstration |

All five are non-negative logistic models on a handful of oriented features. The shared model's features
are `binding_strength, tumor_abundance, binding_stability, frac_hydrophobic, agretopicity, foreignness`
(`src/vaccine_benchmark.py`, `SHARED_FEATURES`). Non-negativity is deliberate: a feature may contribute
in the published direction or not at all, never in reverse.

### 1.2 Models in the literature workflow

| Model | What it does | Fitted on | Committed? | Reaches Studio? |
|---|---|---|---|---|
| Evidence library 1 ranker | re-ranks retrieved claims; LSA k=48, 6 features, thresholds | 63 development questions | yes | no |
| Evidence library 2 ranker | would decide stance and abstention | — | **does not exist**: never fitted | no, and cannot be |
| Vaccine KB ranker | passage selection | 20 development questions | yes | no |
| Literature-evidence-1 weights | whether papers improve drug-response prediction | Tahoe conditions | yes | no |

**Studio's literature feature uses no model at all.** It is BM25 lexical search over the 1,582 verified
claims in `experiments/evidence-library-2/library.json`, which is committed. That choice is forced and
deliberate: library 2's `model.json` was never produced, so `helios_evidence2.interpret()` and
`decide()` cannot run anywhere, including here. Lexical search needs nothing but the committed library,
so the feature behaves identically on a clean install.

### 1.3 Not models, though they look like them

- `helios_neo.DEV_WEIGHTS` are TESLA fold means hard-coded in source, not a fit.
- `helios_encoder` is stock all-MiniLM-L6-v2 with no fine-tuning, and its ~90 MB of weights live in
  git-ignored `.data-cache/encoder`. Studio never needs it.
- `helios_context`, `gene_response`, `tg4050`, `sahin2026` and `helios_personalization` fit nothing.
- The drug-response checkpoints (E0–E3a, cell-pick, shortlist, equation-search) are real fitted models
  but belong to the drug-response track, not the vaccine workflow, and reach no vaccine screen.

---

## 2. Learned weights and their provenance

| Artifact | Provenance | On a clean clone |
|---|---|---|
| `.data-cache/vaccine-benchmark-1/shared-model.json` | fitted here from the licensed TESLA table | **absent** |
| `.data-cache/vaccine-zhao-1/…` (model, diagnostics, records) | fitted here from the licensed Zhao supplement | **absent** |
| `experiments/vaccine-case-1/demo-model.json` | fitted on invented data | present, labelled synthetic |
| `experiments/evidence-library-1/model.json` | fitted on 63 development questions | present |
| `experiments/vaccine-kb-1/…` | fitted on 20 development questions | present |
| `experiments/evidence-library-2/model.json` | — | **never existed** |

`vaccine_case.verify_genuine_model()` is the gate: a model file is accepted only if it declares format
`qhl-vaccine-benchmark-model/2`, records `provenance.kind == "genuine"`, names its source, reports a
non-zero training-candidate count, and matches its own recorded fingerprint. Anything else is reported
as `rejected`, and a missing file as `absent`. Studio prints whichever of the three applies rather than
hiding it.

In this development container the diagnosis is `verified`. On a clean install it is `absent`, and Studio
says so in the panel that explains the ordering.

---

## 3. Research datasets

### Present in git

| Dataset | What it is | Licence / source |
|---|---|---|
| `experiments/evidence-library-2/library.json` | 1,582 verified claims, 1,548 publications, 1,484 study families, 12 domains | each claim carries its own DOI/PMID and recorded verification |
| `experiments/evidence-library-1/` | the earlier 149-claim library and its 63-question held-out benchmark | same |
| `experiments/display-recognition-1/` | four published coded cases (12T, 4095, 4136, Mel15) with DOIs and PMIDs | published |
| `experiments/vaccine-case-1/`, `examples/vaccine-cases/**` | synthetic demonstration cases and the demo model | invented, prefixed `SYNTHETIC-` |
| `experiments/data-manifests/` | manifests for the large public datasets | metadata only |

### Local cache only, never in git (~49 GB)

PRISM 19Q4, GDSC2 8.5, DepMap 24Q4, Tahoe-100M, MIX-Seq, JUMP, ChEMBL 35/37, GSE146773 — all public,
none committed.

### Licensed or private, never in git and not redistributable

Sahin 2026 (14 patients, 251 targets), Zhao 2026 (352 patients, 2,317 targets), TG4050, TESLA Table S4
(6 patients), the partner cohort, and every fitted weight derived from them.

One naming trap worth knowing: `examples/vaccine-cases/four-candidate-check/authentic/` contains
invented test data despite the folder name, as its own README states.

---

## 4. Retrieval and literature components

| Component | Records | Measured result | Clean clone | In Studio |
|---|---|---|---|---|
| Evidence library 2 (`helios_evidence2`) | 1,582 claims | **never scored** as a whole | retrieval works (BM25); `interpret`/`decide` cannot run | **yes — this is what Studio searches** |
| Evidence library 1 (`helios_evidence`) | 149 claims, 63 held-out questions | correct 41/63 in-use, 45/63 neural, 40/63 keyword; 3/21 correct abstentions | works | no |
| Vaccine KB (`helios_biology`) | 25 claims, 28 questions | trained 1.000 = keyword 1.000 on 8 test questions | works, one fixed case | no |
| Literature-evidence-1 (`literature_view`) | 26,331 extracted records | −0.0165 \[−0.0335, +0.0008\]: "improvement not demonstrated" | committed example only | no |

The number that governs Studio's design is from the committed held-out benchmark of library 1
(`experiments/evidence-library-1/benchmark.json`, 63 questions, 42 answerable):

- lexical retrieval put a correct passage **first for 95.2%** of answerable questions (hit@3 97.6%);
- the automatic verdict built on that retrieval was correct for only **63.5%**, and abstained **zero**
  times — it answered all 21 questions whose answer is not in the library;
- by category it was 14/14 on direct questions but **0/10** on "what evidence is missing" and 1/9 on
  "different specimen" questions.

Retrieval finds the right passage; the automatic judgement on top of it does not. Studio therefore
shows passages with their citations and lets the researcher judge, and declines when lexical coverage
falls below a calibrated floor (0.58; on-topic questions score 0.666–1.460, off-topic 0.000–0.502,
re-measured on every test run).

**Literature has zero weight in ranking.** Enforced at `vaccine_case.py` ("retrieval is display only"),
`helios_evidence2._ranking_separation` (`literature_in_ranking: False`), and
`studio_research.search()` (`ranking_weight: 0.0`). The one experiment that tested retrieval as a
ranking feature changed 0 of 6 shortlists (Δ 0.0, CI \[0, 0\];
`experiments/vaccine-benchmark-1/report-rag-1.md`).

---

## 5. Evaluation benchmarks

Every scored vaccine-workflow benchmark and what it found:

| Benchmark | Data | Result |
|---|---|---|
| Zhao held-out evaluation (primary, pre-registered) | 80 held-out patients with >3 eligible targets | learned 0.275 vs binding-only 0.250 — **+2.5 points, CI \[−2.5, +7.5\]**, below the pre-registered +5-point bar. Binding stays the default. |
| TESLA development reveal (pre-registered challenger) | 6 patients | challenger `shortlist_selection` 0.5 vs binding 0.667, CI \[−0.667, +0.333\] — **the challenger lost** |
| TESLA retrieval comparison | same 6 patients | retrieval changed 0 of 6 shortlists; the `shared_model` variant scored 0.833 vs 0.667 |
| Evidence library 1 retrieval | 63 held-out questions | 41/63 in use; see §4 |
| Evidence library 2 | 400-question sealed test | **not scored** — no model, and the key policy requires human keys |
| Expert review pilot | — | **designed, no reviews collected** |
| studio-usability-1 (this milestone) | generated cases + committed library | software properties only; see §7 |

Two cautions about how these have been reported:

1. `docs/vaccine-case.md` and `docs/decision-metric.md` headline "5/6 vs 4/6" for TESLA. That is the
   `shared_model` figure from `reveal-rag.json`, not the **pre-registered challenger**, which lost
   (0.5 vs 0.667). `docs/capability-matrix.md` reports the registered one. The registered result is the
   one that counts.
2. The repository's own summary remains accurate: **every independent test that was scored failed to
   beat its baseline.**

---

## 6. What reaches each surface

| Component | Studio (`/vaccine-cases`) | Advanced tools (`?advanced=1`) | Workspace page (`/`) | CLI only | Clean install |
|---|---|---|---|---|---|
| Case import, ordering, abstention | **yes** | yes | — | yes | yes |
| Per-candidate evidence, five states apart | **yes** | yes | — | yes | yes |
| Literature retrieval (BM25, library 2) | **yes, new this milestone** | no | yes (`retrieve`) | yes | yes |
| Case-record gap question | **yes, new this milestone** | partly | — | yes | yes |
| Live draft comparison | **yes, new this milestone** | no | — | — | yes |
| Learned-model side-by-side | **yes, as information** | yes | — | yes | reported `absent` |
| Zhao evaluation, diagnostics, TG4050 | no | yes | — | yes | data absent |
| Ranking freeze, outcomes, lock | no | yes | — | yes | yes |
| Evidence library interpretation (`decide`) | no | no | no | no | **nowhere: no model** |
| Expert review packets (`/review`) | no | no | needs `.data-cache/evlib2` | — | absent |
| Literature accuracy audit | no | no | no | yes | yes |

Before this milestone, Studio showed **no literature at all** and ordered targets by a client-side sort
of the supplied binding value, while the server was already computing the learned shortlist and sending
it in the same response — unread. Both are now fixed: the order comes from the engine, and the learned
comparison is shown explicitly as information that does not reorder anything.

The packaged ZIP ships less than a clone: `pilot/build_studio.py` omits both evidence libraries, the
vaccine KB, literature-evidence-1 and three of the four published cases. **The literature feature
therefore does not work from the ZIP** unless the library is added to the include list — see
`docs/limitations.md`.

---

## 7. What this milestone measured

`python src/studio_eval.py run` → `experiments/studio-usability-1/result.json`:

| Measure | Result |
|---|---|
| Ordering matches the engine | 8 / 8 generated cases (nM, %Rank, ties, partial, none eligible, all missing, mixed scales, single) |
| Evidence shown equals evidence recorded | 222 measurements across 5 committed cases, **0 mismatched** |
| Absent measurements reported, never as negatives | correct for every candidate |
| Contradictions never silently resolved | import refused, non-silently |
| Citation integrity | 60/60 retrieved passages carry an identifier and the library's verification; 54/60 primary research; 57 distinct study families |
| Off-topic questions declined | 10/10, while 10/10 on-topic questions return passages |
| Machine latency | import 20 candidates 0.08 s; reopen and order 0.004 s; index build 0.9–11 s once, in a background thread; search 0.02 s median |

**Not measured, because it needs people:** time a researcher takes to review a case, accuracy a
researcher achieves, researcher task completion, and any improvement over their current manual
workflow. No researcher has used this build. The protocols sit unrun in
`experiments/evidence-review-pilot-1/` and `pilot/`.

---

## 8. Known gaps

- Library 2 has no scored benchmark and no fitted model; only 135 of 486 development answer keys exist
  and all of them are automated, while `key-policy.json` requires human keys.
- No human-verified literature accuracy exists anywhere in the project. The claim re-read was automated
  (0 of 60 material statement errors, 2 of 60 context errors).
- Library 2 records no passage location finer than "abstract"; the vaccine KB is the only claim set
  with a passage locator.
- 27 of 1,582 claims carry no DOI or PMID. All 27 are database releases (for example Reactome release
  98) identified by release plus stable id; Studio labels the identifier type rather than implying a
  paper.
- No calibration has been evaluated for any learned component in this repository. See
  `docs/model-weight-verification.md` §6.
