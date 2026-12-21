# Result: the learned ordering did not beat binding, and the seal stayed shut

**Plan `helios-candidate-ranking/1`** (`docs/candidate-ranking-plan.md`), executed as written. This is
the development stage only. The 22 sealed patients have not been read, because the decision rule
written before fitting says the seal opens only on a gain of +5 percentage points or better, and the
measured gain is **−8.3 points**.

Reproduce:

```bash
python -I src/candidate_ranking.py develop .data-cache/vaccine-benchmark-1/improve
```

```bash
python -I src/candidate_ranking.py prove .data-cache/vaccine-benchmark-1/improve
```

```bash
python -I src/candidate_ranking.py explore .data-cache/vaccine-benchmark-1/improve
```

Each writes its report to `.data-cache/vaccine-benchmark-1/ranking/` (not committed: the inputs are
research records whose reuse terms are unsettled). `python -I tests/test_candidate_ranking.py` is 33
tests over the machinery, including the split digest against the real release.

## The headline

48 development patients, 4,435 distinct targets, no abstentions (all eight features are present on
every row). 290 of those targets are measured positives, and 44 of the 48 patients have at least one
positive target somewhere in their eligible pool — so 44 is the ceiling any ordering could reach, and
4 patients cannot be helped by any method.

**Fraction of patients with a measured positive among their top three distinct targets:**

| Ordering | Patients with a hit | Rate | Positives in the top three |
|---|---|---|---|
| **Binding order (`RankEL`, the current default)** | **24 / 48** | **0.500** | **31** |
| Challenger (8 features, L2 logistic) | 20 / 48 | 0.417 | 26 |
| Challenger without RNA features | 22 / 48 | 0.458 | 27 |
| Expression order (reference floor) | 11 / 48 | 0.229 | 11 |

| Comparison | Difference | 95 % interval | Wins | Losses | Ties |
|---|---|---|---|---|---|
| Challenger − binding | **−8.3 points** | −18.8 to 0.0 | 1 | 5 | 42 |
| Challenger − expression | +18.8 points | +2.1 to +35.4 | 13 | 4 | 31 |
| Challenger without RNA − binding | −4.2 points | −14.6 to +6.3 | 2 | 4 | 42 |
| Challenger − challenger without RNA | −4.2 points | −10.4 to 0.0 | 0 | 2 | 46 |

Patient-level bootstrap, 10,000 resamples, seed recorded in code. Per cohort, the challenger was at
or below the binding order everywhere: melanoma 9/18 against 9/18, bladder 6/16 against 8/16, basket
5/14 against 7/14.

**Decision, by the rule committed before fitting: do not open the seal, do not change the Studio
default, keep the challenger out of the product.** The sealed arm's outcomes remain unread and those
22 patients remain available for a future, better-designed attempt.

Two things the table also says, and both matter:

- **The RNA features did not help.** Dropping them made the ordering slightly *better* (−4.2 against
  −8.3). Helios therefore has no measured basis for claiming that its RNA evidence improves the
  ordering, and this report is where that claim stops.
- **The challenger clearly beats expression ordering** (+18.8 points, interval above zero). So the
  model is doing something. It is just not doing anything binding rank was not already doing.

## The weights are learning — the negative result is a finding, not a bug

A model that loses has to be shown to be a model, or the result means nothing.

| Check | Value |
|---|---|
| Within-patient concordance, real labels | 0.598 |
| Same, labels shuffled **within each patient** (keeps every patient's positive count) | 0.456 |
| Same, labels shuffled across all targets | 0.432 |
| Two fits of the same data | identical weight vectors, bit for bit |
| Artifact sha256 | `18f9dccae335b64c96e8de207c39b5c323938418a29d68542f0d9fb3b688df73` |
| Sealed patients | 22 |
| Sealed labels reachable from a development fit | **0** |

The real-label ordering sits well above both shuffle controls, so the weights carry signal. The fit
is deterministic by construction — Newton steps on a fixed design, no seed, no shuffling, no library
solver choices — so "reproducible" here means identical, not close. And outcomes are filtered to one
arm before they are returned, so changing every sealed label would leave the development transforms,
weights, scores and shortlists untouched.

### What the weights actually rest on

Coefficients on standardised features, from the model fitted on all 48 development patients
(L2 = 100, the strongest value in the grid, chosen by inner grouped validation in every fold):

| Feature | Coefficient | Within-patient concordance with it **removed** |
|---|---|---|
| `RankEL` | −0.193 | **0.544** |
| `VarAlFreq` | −0.096 | 0.599 |
| `SelfSim` | −0.098 | 0.601 |
| `Expression` | −0.059 | 0.606 |
| `rna_af` | −0.047 | 0.598 |
| `CelPrev` | +0.046 | 0.597 |
| `RankEL_wt` | −0.005 | 0.600 |
| `rna_total` | −0.003 | 0.602 |
| *all eight* | | 0.598 |

Removing binding rank costs 0.054 of concordance. Removing any other single feature changes it by at
most 0.008, and removing `Expression`, `RankEL_wt`, `rna_total` or `SelfSim` makes it slightly
*better*. The model is binding rank plus a small amount of noise, and the inner validation's choice
of the heaviest available penalty says the same thing in another way.

## Why it lost

Investigated post hoc, on development patients only. **Exploratory: not a registered comparison, not
eligible for promotion, never scored against the sealed arm.**

**1. Only binding carries within-patient signal.** Each feature's own ordering, measured directly
(no fitting involved, so nothing is held out):

| Feature | Better when | Within-patient concordance |
|---|---|---|
| `RankEL` | lower | **0.618** |
| `RankEL_wt` | lower | 0.562 |
| `SelfSim` | lower | 0.548 |
| `rna_total` | higher | 0.528 |
| `CelPrev` | lower | 0.516 |
| `VarAlFreq` | lower | 0.510 |
| `rna_af` | lower | 0.508 |
| `Expression` | higher | 0.507 |

Expression, the DNA variant fraction, clonality and the RNA variant fraction are at or barely above
chance *within a patient*. They are not useless quantities — they are what a researcher reads to
decide whether a target is real — but they do not order one patient's targets.

**2. The fit was solving a different problem from the metric.** The challenger was fitted to predict
whether a target is positive across all development targets at once. Part of what that learns is
which *patients* have positives, and patient-level signal cannot improve a within-patient shortlist;
it can only distort it. Centring every feature within its own patient, which removes exactly that
component, recovers almost all of the loss:

| Ordering | Within-patient concordance | Patients with a hit |
|---|---|---|
| Binding order | 0.618 | 24 / 48 |
| Challenger as planned | 0.598 | 20 / 48 |
| Challenger, features centred within patient *(exploratory)* | 0.616 | 25 / 48 |

The centred variant comes to **+2.1 points** over binding, 95 % interval 0.0 to +6.3 — still short of
the +5 bar, and with an interval touching zero. It is worth noting that this lands close to this
project's historical Zhao comparison (+2.5 points, interval −2.5 to +7.5, also short of the bar) on a
different cohort with a different endpoint. Two independent attempts have now produced a small
positive point estimate that does not survive its own interval. That is a consistent picture, and the
consistent reading of it is that the evidence available at prediction time does not reorder a
binding-filtered shortlist by a useful margin.

**3. The pool was selected by the comparator.** The study screened peptides it had already filtered
by binding rank and expression, so the comparator is being judged inside a band it chose, and
whatever discriminating power binding has outside that band is invisible here. This cuts both ways
and cannot be corrected for with these records; it is stated with the result rather than discovered
after it.

**4. The ceiling is low for everyone.** 24 of 48 patients get a hit in three from the best method
available, and 4 patients have no positive to find. Ordering is not the binding constraint on this
task — the hit rate of the assay pool is.

## What changed in the product

Nothing from the experiment. That is the correct outcome and it was decided in advance:

- Studio's default ordering is unchanged: binding rank, with the same thresholds.
- The challenger is not shipped, not exposed in the interface, and not available to score a
  researcher's case. It lives in the evaluation workspace.
- The historical Zhao comparison (20/80 binding, 22/80 learned, +2.5 points, interval −2.5 to +7.5,
  registered bar not met) is preserved unchanged and was not reused as evidence here.
- A future default change still requires a fresh compatible evaluation, ≥ +5 points with a paired
  95 % lower bound above zero, adequate coverage, settled reuse terms, and separate human review.

One thing in the product did change, and it came from the parity work rather than from the model: the
draft now starts with three distinct mutations instead of three candidate rows. That is a correctness
fix to the existing binding order, described in the next section; the ordering rule, the scale and the
binder threshold are untouched.

## Parity, and the defect looking for it found

The plan's requirement is that the order a researcher reads is the order the evaluation code would
produce, through every surface. `tests/test_ranking_parity.py` checks one stored revision four ways —
an implementation written separately from the product (`candidate_ranking.studio_order` and
`studio_shortlist`), the engine the browser worker runs (`GET /api/vaccine-cases/<key>/studio`), the
comparison screen (`candidate_review.compare`) and a save/clear/reopen round trip — and
`tests/browser_candidate_review.cjs` checks the fifth, the record the page downloads, against the
engine's own answer in the same session. An incompatible case is part of that suite: the shipped
fixture reports affinity in nM, the challenger was fitted on an eluted-ligand percentile rank, the
refusal says so in those words, and the evidence review is untouched by it.

Writing that suite turned up a real defect in the product, not in the model. Helios ranked **rows**
and seeded the draft with the first three of them, while the comparison screen groups rows by
mutation. A mutation predicted on two transcripts or two HLAs is two rows of one target, so three
slots could cover two targets — exactly what `BUILD.md` §3 forbids. The shipped fixture does not show
it, because its three strongest rows are three distinct mutations; a fixture with one extra row, a
second HLA of the strongest mutation, reproduced it at once, and the three slots held two targets.

The fix is in `qhl_studio.ordering`: the engine still ranks every row, and still ranks them with
`vaccine_benchmark`, but the draft takes the strongest row of each distinct mutation. The grouping
rule is `candidate_review.target_key` — one definition, now used by both the comparison and the
order — and it reaches the engine from the reconciliation record of the revision, so a reopened case
starts the same draft as a freshly opened one. Every underlying row stays in the table and in the
order; the row that lost a slot is named in `folded_into_starting_set`, in a limitation line on the
screen, and in the exported record. A candidate table opened without a reconciliation record carries
no variant coordinates, so it gets no grouping and behaves exactly as before.

Three of the new tests fail against the previous behaviour and pass against the fix; the check was
run both ways rather than assumed.

## One data-integrity note from the records themselves

The published outcome column mixes two encodings in the same field: 8,320 rows of the development arm
carry `yes`/`no` and 4,174 carry `1`/`0`. Both are read, the tally is reported in the run record
rather than smoothed over, and anything else — a blank, a `maybe`, an `NA` — is refused rather than
guessed at. A reader that handled only one encoding would silently drop the other, which for a column
of this kind means dropping either most of the positives or most of the negatives.

## The recommended next experiment

Not another model on these records. The measured constraints say the useful next step is about the
*pool*, not the ordering:

1. **Ask the authors the four questions** in `docs/improve-dataset.md` — above all the assay timing,
   without which a positive here cannot be interpreted, and the reuse terms, without which nothing
   derived from these records can be published.
2. **Then test the ordering where binding has not already filtered the pool.** The honest version of
   this experiment needs targets a binding filter would have rejected, scored by the same assay. That
   is a prospective design — the shortlist-and-assay workflow in `docs/processed-pipeline-next.md`
   and the coded manifest in §6 of the build specification are what collect it — not a re-analysis.
3. **If a learned ordering is attempted again on retrospective data, fit it to the metric**: a
   within-patient (conditional) model, declared in a new plan version before fitting, with the 22
   sealed patients still unopened as its holdout.
