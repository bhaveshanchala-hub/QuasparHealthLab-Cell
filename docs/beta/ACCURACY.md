# Accuracy: three scorecards, kept apart

Helios Studio is measured in three separate ways. They answer different questions and they are never
combined into one percentage.

| Scorecard | Question it answers | Status |
|---|---|---|
| 1. Record correctness | Does the application show, save, export and keep exactly what it was given? | Measured. 0 defects in 50,973 checks after one defect was found and fixed. |
| 2. Literature retrieval | Does a search return the passages a researcher would judge relevant, and decline when the library is inadequate? | **Not measured.** No human-reviewed answer key exists for the library in use. |
| 3. Target order (ranking) | Does the order of targets predict which targets produce a response? | Binding only. The one learned ranker evaluated missed its registered bar. Any new model: insufficient data. |

Every figure below comes from a file in `docs/beta/accuracy/`, produced by a command that refuses to
write over an existing result. All inputs are synthetic or published; no private data was used.

```bash
python src/studio_scorecard.py records --out NEW_DIR
```

```bash
python src/studio_scorecard.py retrieval --out NEW_DIR
```

```bash
python src/studio_scorecard.py ranking --out NEW_DIR
```

```bash
python -m hosted.bench.records --out NEW_DIR
```

## 1. Record correctness

**What is counted.** The scorecard writes candidate tables from a seeded generator and, from the same
numbers and by rules stated in `src/studio_records.py`, writes down what must be shown for each table.
The rules are written there independently and are not imported from the engine, so a mistake in the
engine cannot also be a mistake in the expectation:

- yes → measured, positive; no → measured, negative; blank → unknown, never negative
- one binding scale per case; nM and %Rank together → no order is offered
- stronger supplied binding first; ties keep the order of the uploaded table; no binding value → last
- within the threshold: nM ≤ 500, %Rank ≤ 2; the starting set is the first three within the threshold
- no target within the threshold, or no binding values → an empty starting set, stated as such

It then drives the application and compares every answer. Cases of 1, 3, 20, 200 and 1,000 targets in
nM, plus 20-target cases in %Rank, with mixed scales and with no binding values; six hand-written edge
cases, each with and without evidence on some rows; ties, values exactly at the threshold, missing
values, empty starting sets, drafts of every target, refused saves, refused tables, and a restart.

**Result** (`records-local.json`, `records-hosted.json`, commit `087ac70`):

| Category — a defect means… | Local app: checked / defects | Hosted workspace: checked / defects |
|---|---|---|
| A target missing from or repeated in an answer | 42 / 0 | 57 / 0 |
| A binding value, expression value, unit or allele differs from the upload | 5,176 / 0 | 5,300 / 0 |
| An evidence state differs from the uploaded cell (a blank shown as negative counts here) | 5,176 / 0 | 5,306 / 0 |
| The order, threshold flags, starting set or stated abstention differs from the rules | 5,382 / 0 | 5,538 / 0 |
| The stated method, scale, threshold, synthetic flag, source file or "no learned model" is wrong | 170 / 0 | 201 / 0 |
| A saved draft read back differently, or a refused save changed something | 56 / 0 | 57 / 0 |
| The exported record differs from what was shown and saved | 1,284 / 0 | 2,623 / 0 |
| A measured outcome stored or exported with a different label, or a non-negative state treated as negative | counted in hosted | 103 / 0 |
| An outcome attachable or visible before the freeze, the frozen order moved, or the exposure record changed | counted in hosted | 18 / 0 |
| A value, draft or outcome from another case, patient or lab appeared, or another lab's case was reachable | 6,460 / 0 | 7,898 / 0 |
| A malformed table accepted in whole or part, or refused without naming row and field | 20 / 0 | 57 / 0 |
| An answer after a restart differs from the answer before it | 24 / 0 | 25 / 0 |
| **Total** | **23,790 / 0** | **27,183 / 0** |

The hosted run goes through the real HTTP interface on a throwaway PostgreSQL database with two labs
holding the same case code and the same target ids, a freeze, a measured-outcome table with a reasoned
correction, exports and a restart of the service. 1,001 targets is refused whole (HTTP 422) with
nothing stored; it is reported as a refused size, not as a result.

**The scorecard can fail.** `tests/test_studio_scorecard.py` plants four faults — a binding value
changed by 0.1, a blank cell shown as a measured negative, a reordered starting set and a dropped
target — and requires each to be counted as a defect.

### The defect it found

On its first run the scorecard reported 74 defects, all with one cause
(`before/records-hosted.json`, commit `7a21d37`, 74 defects in 19,264 checks).

The engine's evidence matrix lists targets that carry an assay result before targets that carry none.
That listing order was being passed on as the tie-break. Of two equally strong binders, the later row
of the file could be placed first, and at the edge of the starting set this decided which target
started a draft. With four targets at 8.2 nM and assay results on the second and fourth, the starting
set was the second, fourth and first target instead of the first three. The same order appeared when
no binding order is offered, under the words "the order of the uploaded file".

This was a real error in what researchers were shown, in both the local application and the hosted
workspace. It affected only cases with tied binding values, or with no usable binding order, where
some rows carry evidence and others do not. It did not change any binding value, evidence state or
threshold flag. It is fixed in `src/qhl_studio.py` (commit `3c6f0de`); two regression tests in
`tests/test_studio_ranking.py` fail before the fix and pass after. Orders that were already frozen
are stored as they were frozen and are not recomputed.

### What this scorecard does not cover

- Filters, the selected subset on screen and the comparison panel are computed in the page. They are
  exercised by the browser tests (`tests/browser_studio.cjs`, `hosted/tests/browser_hosted.cjs`), which
  pass, but they are not counted item by item here.
- The local application accepts any expression-unit label and shows it exactly as supplied (it flags
  mixed units as not comparable). The hosted service restricts unit labels. That difference is
  reported in `records-local.json` and is not scored as a defect.
- Every table is synthetic. A real export from a laboratory system may contain shapes these tables do
  not.

## 2. Literature retrieval

**Library 2 has no accuracy benchmark scored by people.** The hit rate published for the earlier
library (library 1) describes that library. It is not this library's score, and the application no
longer presents it as one (`library_status()` now reports `accuracy_measured: false`).

**Not measured**, and not estimated: recall at 5, rank of the first relevant passage, citation
correctness (whether the cited paper supports the stated claim), false answers, whether abstention
happens when it should, stance and sufficiency. Each needs relevance judgements by people on a frozen
question set separated by study family. The repository's policy requires human keys
(`experiments/evidence-library-2/key-policy.json`). Questions with a human-reviewed key: **0**.
Automated or generated keys used: **0**. A key written by a model would measure agreement with that
model, not relevance, so none was written.

The statements in the library were drafted and checked by two automated readers when it was built.
That is not expert review.

**What a machine can check** (`retrieval.json`). These are counts of what the software did on
questions written by the developers. They are consistency checks, not accuracy.

| Check | Result |
|---|---|
| Passages returned for the fixed on-topic check questions that carry a DOI, PMID or database identifier | 51 of 51 |
| On-topic developer questions answered / off-topic questions declined | 10 of 10 / 10 of 10 |
| Searches repeated that gave an identical answer | 96 of 96 |
| Passages listed as matches (48 probe questions) that fall below the coverage floor on their own | 0 of 201 |
| Weight of any retrieved text in the order of targets | 0 |

### The direction filter

The brief asked to check whether "Which studies report the opposite?" lets unrelated negative papers
through because another passage matched. It did. The issue was demonstrated on the unmodified code
first (`before/direction-filter.json`), then fixed, and both behaviours remain selectable.

The library decides whether it has anything to say by a coverage floor: the best passage must cover
enough of the question's informative words. Before the change that test was applied to the best
passage only. Once any passage cleared it, the direction filter returned the highest-scoring negative
or inconclusive passages whatever their own match.

| 48 probe questions, "the opposite" | As first shipped (`legacy`) | Now (`passage`, default) |
|---|---|---|
| Questions where the library matched | 44 | 44 |
| Passages shown as "the opposite" | 264 | 37 |
| Of those, below the floor on their own | **227** | **0** |
| Questions showing at least one such passage | 43 | 0 |
| Questions where every shown passage was such | 22 | 0 |

An example from the before-run: for "epitope spreading occurs after cancer vaccination" the page
listed two negative findings whose only word in common with the question was "cancer".

Now each passage must clear the floor itself to be listed as a match. When passages are close to the
question but none is recorded as negative or inconclusive, the answer says so and adds that this is
not evidence that no such study exists. Without a direction filter, weaker passages are shown in a
collapsed "loosely related, not counted" list. The scores and their order are unchanged; only which
passages are presented as matches changed. `search(..., method="legacy")` reproduces the earlier
behaviour for comparison.

"Below the floor" is the software's own criterion applied per passage. It is not a human judgement of
relevance, and the fall from 227 to 0 is not a measured gain in retrieval accuracy. It removes a
display behaviour that contradicted the library's own rule.

**Challengers.** BM25 with citations remains the method. No other retrieval method is offered as
better, because without a human-reviewed key there is nothing to compare one on.

## 3. Target order (ranking)

**Default: binding only**, the binding value the researcher supplies, on its own scale.

Checked as a clean install would run it, with no model file present (`ranking.json`):

| Check | Result |
|---|---|
| Real model status on a clean install | absent |
| Learned or licensed weight files tracked in git | none |
| Cases where the order was unchanged after redrawing every column except binding | 12 of 12 |
| Cases where the starting set was unchanged after the same | 12 of 12 |
| Cases where a learned model took part in the order | 0 of 12 |
| Coded (non-synthetic) cases offered any model comparison | 0 of 6 |
| Synthetic cases whose demonstration model is labelled synthetic | 6 of 6 |

These show which inputs move the order. They say nothing about whether the order predicts a response.

The repository tracks two files of text vectors for the literature library
(`experiments/evidence-library-2/*.npz`). They are not ranking weights and neither the Studio search
nor the target order reads them. The synthetic demonstration model is shown on synthetic cases only,
labelled as such, and never reorders the table.

**The one evaluation of a learned ranker**, quoted unchanged from its registered record
(`docs/zhao-eval-plan.md`). It was not rescored, re-read or used for tuning to produce this report.

| | Top-three coverage, 80 held-out patients |
|---|---|
| Learned ranker | 22 of 80 |
| Binding only | 20 of 80 |
| Difference | +2.5 percentage points |
| Paired 95% interval | −2.5 to +7.5 |
| Registered bar | **not met** |
| Decision | binding stays the default |

**A new learned model: insufficient data.** Real contributed outcomes eligible for training: 0. The
contribution gate is off by default and no contribution has been received. The offline pipeline that
would fit, evaluate and gate a model exists and is tested on synthetic data only
(`hosted/tests/test_pipeline.py`, 13 tests): fitting happens offline from an immutable snapshot,
never inside a request and never on upload; the proposed bar is +5 percentage points in top-three
coverage with the entire paired 95% interval above zero, on held-out patients from sites the model
never saw, approved by a person. On synthetic data the pipeline correctly reports "insufficient data"
when the eligibility rules are not met. That demonstrates the gate, not a model.

**Not claimed anywhere:** a probability of response, a treatment recommendation, tumor simulation or
vaccine efficacy.

## What has not been measured at all

No researcher has used this build. Time to review a case, accuracy a researcher achieves with it, and
any improvement over a manual workflow are unmeasured. The eight-person pilot protocol exists,
unregistered and unrun (`experiments/studio-pilot-1/`: `run: false`, `participants: 0`).
