# Sample Map: checks that ran

Run on 2026-12-19 on one Linux machine (4 logical CPUs, Intel Xeon 2.10 GHz, 16 GB, Python 3.12.3,
Node 22, headless Chromium 158), against the commit that added the view
(`e85c71302fc6f1ef06afb13a16460b9af7bac3e7`).

**These are correctness checks on fictional records and timings on one computer. They do not measure
research accuracy, predictive performance, demand, clinical value, production latency or time saved. No
human study has taken place.**

## New checks for the view

| Check | Command | Result |
| --- | --- | --- |
| Engine and local server | `python -I tests/test_sample_map.py` | 39 tests: 38 pass, 1 skipped (the pilot cases need `--pilot`) |
| The same, with the kit's pilot cases | `python -I tests/test_sample_map.py --pilot <kit>/pilot` | 39 of 39 pass |
| Browser | `node tests/browser_sample_map.cjs <python> 8926 --pilot <kit>/pilot` | 9 of 9 groups pass |
| Browser, without the pilot folder | `node tests/browser_sample_map.cjs <python> 8926` | 8 pass, 1 reported as skipped |
| Deliberate faults | six one-line faults, each in a throwaway copy | each one made the engine tests fail |

The pilot cases and the coordinator answer key come from the kit. They are not stored in this repository,
which is why the tests take the folder as an argument and report a skip without it.

What the checks cover is listed in the [README](README.md#checks-that-were-run).

## Regular checks, rerun with the view in place

| Check | Command | Result |
| --- | --- | --- |
| Every Python test file, one process each | `python tests/<file>` for the 83 `tests/test_*.py` files and `tests/check_pilot.py` | 84 of 84 pass |
| Studio browser test | `node tests/browser_studio.cjs <python> 8915` | pass |
| Brand guard, including these documents | `python tests/test_brand.py` | pass |
| Package build, clean install and launch | `python tests/check_studio_package.py` | pass; the package holds the four new files |
| Hosted service | `hosted/tests/test_hosted.py` (21 tests), `test_pipeline.py` (13), `test_backup.py` (2), `test_serve.py` (1), `test_records.py` (1), against a local PostgreSQL 16 | all pass |
| Hosted browser test | `python hosted/tests/run_browser.py` | pass |
| Frozen records | `git diff --stat 3495dbb HEAD -- experiments` | empty: no benchmark record, result or learned weight changed |

Eleven of the 84 Python files had finished shortly before the commit was made, while a one-line change to
the width of the exported figure's footnotes was still uncommitted. Those eleven were run again on the
commit and pass.

## Linux, macOS and Windows

After the branch was pushed, the Studio install workflow was started by hand on commit `1f66b33`
(run 50526082516). It installs from a clean checkout and runs the engine tests and both browser tests,
including the two new ones, without the pilot folder. All three jobs passed: `ubuntu-latest`,
`macos-latest` and `windows-latest`.

The workflow starts by itself only for pull requests and for the beta branch, so later commits on this
branch are not checked automatically.

## What did not run

- **The four older walkthrough scripts** (`tests/*.mjs`). They are not part of any workflow. Two of them
  already failed before this work, on the commit this branch starts from, and were left as they are.
- **Any study with people.** The kit's pilot plan has not been carried out, and no result was simulated.
- **Real records.** Every record used is fictional. The crosswalk checks have never seen a real case.

## Response times

```bash
node tests/perf_sample_map.cjs <python> 8927 --out docs/sample-map/perf/latency-2026-12-19.json
```

One run, on the machine described above, with nothing else running. One headless Chromium at 1366 x 768
against one local server, four specimens per case. Import and draft editing are measured separately.
Percentiles are nearest rank over every sample. **Nothing was discarded and nothing was skipped.** The
table below is copied from [`perf/latency-2026-12-19.json`](perf/latency-2026-12-19.json).

| Step | Targets | Rows | Samples | p50 ms | p95 ms | Slowest ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Import, server round trip | 20 | 78 | 20 | 52.2 | 127.2 | 139.8 |
| Import, server round trip | 100 | 394 | 20 | 13.7 | 57.0 | 58.4 |
| Import, server round trip | 1,000 | 3,917 | 20 | 84.6 | 221.4 | 252.2 |
| Import in the page, click to painted | 20 | 78 | 10 | 44.9 | 46.6 | 46.6 |
| Import in the page, click to painted | 100 | 394 | 10 | 71.8 | 80.5 | 80.5 |
| Import in the page, click to painted | 1,000 | 3,917 | 10 | 322.8 | 486.4 | 486.4 |
| Draft edit, handler and layout | 20 | 78 | 200 | 2.6 | 3.6 | 5.4 |
| Draft edit, handler and layout | 100 | 394 | 200 | 3.1 | 6.0 | 8.1 |
| Draft edit, handler and layout | 1,000 | 3,917 | 200 | 7.7 | 9.9 | 18.5 |
| Draft edit, to painted | 20 | 78 | 200 | 33.3 | 33.6 | 57.8 |
| Draft edit, to painted | 100 | 394 | 200 | 33.3 | 33.7 | 37.0 |
| Draft edit, to painted | 1,000 | 3,917 | 200 | 33.4 | 47.0 | 50.8 |
| Measurement switch, to painted | 20 | 78 | 30 | 33.3 | 33.6 | 35.0 |
| Measurement switch, to painted | 100 | 394 | 30 | 46.0 | 53.2 | 61.7 |
| Measurement switch, to painted | 1,000 | 3,917 | 30 | 231.1 | 281.0 | 313.2 |
| Save, server round trip | 20 | 78 | 30 | 5.8 | 47.5 | 48.3 |
| Save, server round trip | 100 | 394 | 30 | 6.6 | 49.4 | 135.2 |
| Save, server round trip | 1,000 | 3,917 | 30 | 26.0 | 64.0 | 66.0 |

How to read it:

- **Rows** is the number of data rows in the generated file. It is a little under targets x 4 because the
  generator leaves some rows out on purpose, so that the "No row" state is exercised.
- **"To painted"** waits two animation frames after the action, so it has a floor of about 33 ms on a
  60 Hz display. **"Handler and layout"** is the work the page itself does for one tick of a checkbox.
- **Draft editing stays near that floor at every size.** With 1,000 targets the page's own work for one
  edit was 7.7 ms at the median and 9.9 ms at the 95th percentile.
- **Import and measurement switches grow with the number of targets**, because both redraw the whole
  target list: about a third of a second to import 1,000 targets in the page, about a quarter of a second
  to switch measurement.
- The 20-target server import was the first thing measured and is slower than the 100-target one. That is
  start-up cost in the first requests. It was kept in, as measured.
- The report records `uncommitted_changes: true`. At that moment the only uncommitted files were the
  documents in this folder. No code differed from the commit.

An earlier run on the same machine, before the commit and with other work in progress, gave the same
picture (for example a 1,000-target draft edit at 8.3 ms median and 11.7 ms at the 95th percentile for
the page's own work). It is not kept as a record.
