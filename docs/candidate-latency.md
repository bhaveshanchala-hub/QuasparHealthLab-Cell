# What a researcher waits for, measured before and after

This is the latency record for the candidate-review work: the same machine, the same browser and the
same three generated cases (20, 100 and 1,000 targets), measured on the base the work started from and
on the branch as it stands. Every figure here is wall clock from a harness in this repository. None of
it is a scientific measurement, and nothing here says anything about accuracy.

## How to reproduce it

Two harnesses, both committed:

```bash
node tests/perf_candidate_review.cjs /path/to/python 8931 --reps 7 --sizes 20,100,1000 --out browser.json
```

```bash
python -I tests/perf_ranking.py --reps 9 --sizes 20,100,1000 --out engine.json
```

The browser harness drives a packaged build in Chromium: it opens the page, waits for the engine, drops
the three files, answers the import questions, confirms, and waits for a table with rows in it. The
engine harness runs the same Kernel the browser worker runs, out of the browser, where the held view of
a revision can be cleared before each repetition. `--root DIR` serves the bundle from another checkout,
which is how the base tree was measured with the same harness. `node tests/perf_candidate_review.cjs`
needs `NODE_PATH=/opt/node-tools/node_modules` in this container, and Chromium at `/opt/pw-browsers`.

Both write their raw samples, not only the quantiles, because a single run is noisy enough at 1,000
targets that two runs of the *same* tree can differ by a second.

## The machine

Four CPUs, 15 GB of memory, Linux 6.18.44-fc-v3140, one container, no GPU, nothing else running during
the measured passes. Browser: the container's pinned Chromium, one tab, served over loopback. Engine
out of browser: CPython 3.12.3 with NumPy 1.26.4. In the browser: the same Python modules under Pyodide
0.27.7 with NumPy 2.0.2, in a Web Worker.

**How the before/after passes were run.** The first attempt compared one run of each tree and was
worthless: it reported the engine 25% *slower* after while the browser reported it faster, and an
interleaved re-run showed almost all of that was the machine, not the code. Every before/after figure
below therefore comes from passes that alternate base, branch, base, branch on an otherwise idle
machine, with the samples of three passes pooled per side. Phases that no change touches - serving the
cached page, starting the engine - are left in the tables on purpose: they are the drift sentinel. When
they move by more than the phase under test, the comparison is noise.

## The base, the features, and the optimisation

Three states are measured, because the features and the optimisation pull in opposite directions:

* **before** - commit `33360d50690b4798aaabbe05fe3d60a885c7ff8b`, the base this work started from.
* **milestone** - the branch with the candidate-review work in it, before any optimisation.
* **after** - the branch as it stands, with the three changes described under *What was optimised*.

## The engine, out of the browser (p50, ms)

| phase | targets | before | milestone | after |
|---|---:|---:|---:|---:|
| read and validate the dropped files | 20 | 0.3 | 0.3 | 0.3 |
| accept the files into a revision | 20 | 20.5 / 22.6 | 19.7 / 20.2 | 18.9 |
| rank the case and build the review table | 20 | 12.1 / 11.0 | 12.0 / 12.3 | 9.2 |
| read and validate the dropped files | 100 | 0.6 | 0.6 | 0.6 |
| accept the files into a revision | 100 | 70.4 / 73.0 | 68.7 / 74.6 | 50.5 |
| rank the case and build the review table | 100 | 43.9 / 43.5 | 45.9 / 47.1 | 32.7 |
| read and validate the dropped files | 1000 | 3.2 / 3.6 | 3.2 / 3.2 | 3.2 |
| accept the files into a revision | 1000 | 845.9 / 861.2 | 814.9 / 837.3 | 544.1 |
| rank the case and build the review table | 1000 | 586.3 / 608.6 | 620.0 / 638.5 | 366.6 |

Nine repetitions per cell. Two numbers in a cell are two interleaved passes of that tree, shown
separately rather than averaged, so the spread between passes of one tree is visible beside the
difference between trees.

Read against the base, the features cost about 30 ms on the ranking step at 1,000 targets - the
distinct-target reconciliation, which is what makes the draft start from three mutations rather than
three rows - and nothing measurable at 20 or 100. The optimisation then took about 300 ms off accepting
the files and about 250 ms off ranking at 1,000. A second interleaved pair, run immediately before and
after the optimisation, said the same: accept 870 / 938 before against 540 / 692 after, rank 695 / 745
before against 411 / 482 after.

## The browser, 1,000 targets (p50 / p95, ms)

| phase | before | after | change in p50 |
|---|---|---|---|
| drop to the import review on screen | 880 / 916 | 888 / 915 | +8 (+1%) |
| confirmation to a usable table | 2983 / 3444 | 2951 / 3467 | −32 (−1%) |
| drop to a usable table (the whole wait) | 4239 / 4672 | 4194 / 4681 | −45 (−1%) |
| edit the draft and see the page redraw | 41.0 / 53.4 | 48.8 / 80.2 | +7.8 (+19%) |
| compare the shortlist (click to panel) | not in that tree | 295 / 436 | new |
| stored case returned by the engine | 434 / 553 | 438 / 551 | +4 (+1%) |
| page ready, cached *(sentinel)* | 237 / 281 | 197 / 308 | −40 |
| engine startup, page open to ready *(sentinel)* | 2543 / 3019 | 2497 / 3406 | −46 |

Twenty-seven samples a side for the import phases, sixty for the edit, pooled from three interleaved
passes. The sentinels moved by as much as the phases under test, which is the honest reading of this
table: **in the browser, at 1,000 targets, the whole of this work - features and optimisation together
- is within the noise of the base.** The engine got measurably faster and the payload got smaller, and
the researcher's wait did not change.

One real regression: **editing the draft redraws about 8 ms slower** at 1,000 targets, from the compare
bar and the distinct-target shape it recomputes on each redraw. At 44 ms p95 before and 80 ms p95 after
it is inside the 100 ms aim, and 20- and 100-target cases are unchanged at about 31 ms p50.

## The branch across all three sizes (p50 / p95, ms, seven repetitions)

| phase | 20 | 100 | 1000 |
|---|---|---|---|
| drop to the import review on screen | 861 / 917 | 850 / 861 | 866 / 903 |
| confirmation to a usable table | 1429 / 2280 | 1872 / 2680 | 2953 / 3789 |
| the engine alone: accept and rank, nothing drawn | 1000 / 1176 | 1028 / 1188 | 2254 / 2623 |
| drop to a usable table (the whole wait) | 2681 / 3498 | 3108 / 3881 | 4150 / 5008 |
| stored case returned by the engine | 8.2 / 8.8 | 32.2 / 36.4 | 495 / 601 |
| compare the shortlist (click to panel) | 90 / 94 | 93 / 128 | 342 / 406 |
| edit the draft and see the page redraw | 30.9 / 31.6 | 30.6 / 34.4 | 51.3 / 74.7 |
| engine startup, page open to ready (cold) | — | — | 2989 |
| engine startup, page open to ready (warm) | — | — | 2496 |

*the engine alone* is the same files accepted through the worker with no page to redraw. It is the one
row that says where the remaining wait lives.

## Against the two aims in the build file

| aim | measured | met? |
|---|---|---|
| under 100 ms p95 for edits at 1,000 rows | 74.7 ms p95 (80.2 ms pooled across the paired passes) | yes |
| under 2 s median from confirmation to a usable table at 1,000 | 2.95 s | **no** |

The supplied processed run measured 2,931 ms median from confirmation to a usable table and 54.8 ms p95
for edits at 1,000 rows. Both figures are reproduced here within the spread of this machine; neither
improved.

**Why the second aim is missed, measured rather than guessed.** Of the 2,953 ms median wait at 1,000
targets, 2,254 ms is the worker and about 700 ms is the page drawing a thousand rows. The same engine
work, on the same machine, out of the browser, takes about 950 ms: the worker is roughly 2.4 times
slower than CPython on identical code, which is the cost of Pyodide. A profile of that path
(`qhl_studio.describe` 2.2 s cumulative of a 2.8 s run; `shortlist_comparison` 1.6 s over four calls;
one generator expression inside `_binding_strength_pct` evaluated 3,997,600 times) is what the
optimisation below was aimed at, and it did cut the CPython figure by a third. Closing the rest of the
gap means either less Python per row in the worker or an engine that is not Python in the browser;
neither is a change this milestone can make without touching the single authority the build file keeps.

There is also a fixed cost of about one second per import, visible as *the engine alone* reading 1,000
ms at 20 targets and 1,028 ms at 100: at those sizes the wait is almost entirely that fixed cost, not
the case.

## What was optimised

Three changes, all behaviour-preserving, each found by the profile and not by guessing:

1. **The within-patient binding percentile is read off a sorted list instead of counted.**
   `vaccine_benchmark._binding_strength_pct` counted every candidate against every other, which is
   quadratic; it now bisects the sorted pool for the same number, and keeps the plain counting for a
   pool holding a value that cannot be ordered. `tests/test_vaccine_benchmark.py` holds the two
   readings to the same answer on ties, duplicates, missing values, a single-value pool and a %Rank
   pool.
2. **One screen computes the model-versus-binding comparison once.** `qhl_studio.describe` already held
   the case's shortlist comparison; `ordering` asked the case for it again, for an identical answer, at
   about half a second per screen at 1,000 targets. It is now passed through.
   `tests/test_studio_ranking.py` counts the calls.
3. **The page is no longer sent two parts of the assessment that no screen reads.** The shortlist
   comparison and the coverage report are about 2 MB of a 7.4 MB answer at 1,000 targets, and the
   screens read neither; the payload is now 5.4 MB. They are left out of the page's copy only: the
   engine still holds both in full, `GET /api/vaccine-cases/<key>/assessment?rev=<n>` returns them, and
   the payload names what it did not send and where to read it, so nothing is quietly missing.
   `tests/test_studio_local.py` checks both halves of that.

**Proof that the first two changed no answer.** The described view of a 1,000-target case was dumped
from the tree at the commit before the optimisation and from the tree after it and compared field by
field: the two differ in one field, the case's creation timestamp, and in nothing else. The 26 Python
suites pass on both.

## What was not measured, and why

* **Model inference has no row of its own.** Binding order is the default and the only ranking a case is
  scored by; the learned model is development-only and is not reachable from Studio, so there is no
  inference step in this path to time. The ranking step in the engine table is that whole computation.
* **Comparing the shortlist has no "before" figure.** The panel does not exist in the base tree, so the
  harness records the phase as skipped there rather than inventing a baseline.
* **Cold start is measured once per run, not nine times**, because it is a cold start: three samples
  across the three passes at 1,000 targets.
* **No measurement here is from a researcher's own machine.** Every figure is this container, and a
  laptop will differ - most of all in the worker, which is where the wait is.
