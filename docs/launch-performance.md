# Measured latency of the browser workspace

Every number below was measured by `tests/perf_workspace.cjs`, which drives the real page in
Chromium and records **visible completion** — the moment the browser has the result on screen or the
file in hand, not the moment a server replied. Fictional records only. These are local
measurements on one machine; none of them is a public-site measurement, and none of them says
anything about scientific accuracy.

- **Platform:** Linux 6.18.44 x64, 4 CPU, 15.7 GiB, inside the development container.
- **Server:** `python -I src/studio_bundle.py --serve PORT` on loopback. **Not a public address.**
- **Repetitions:** 20 per row at 20 and 100 targets, 12–20 at 1,000, except where the row says
  otherwise (an import is 3–5 reps because each one builds and parses a whole new file).
- **First visit and warm visit are kept apart.** A first visit downloads about 17 MB of Python
  runtime; a warm visit reads it from the browser cache.

Reproduce with:

```bash
node tests/perf_workspace.cjs /path/to/python 8975 --reps 20 --sizes 20,100,1000 --out perf.json
```

## Opening the page

| | median | p95 |
|---|---|---|
| First visit, page ready (runtime fetched) | 268 ms | — |
| First visit, engine ready in the tab | 2,559 ms | — |
| Warm visit, page ready (cached) | 211 ms | 225 ms |
| Warm visit, engine ready in the tab | 2,463 ms | 2,479 ms |

The page itself appears in about a fifth of a second. **The engine takes about 2.5 seconds more
before a file can be opened**, warm or cold: that is Python starting inside the tab, and it is the
largest fixed cost in the product. The file controls stay disabled until it is ready, so nothing can
be chosen and silently dropped.

## Working with a case

p50 / p95 / p99 in milliseconds. "—" means fewer than 20 repetitions, where a p99 would be noise.

| | 20 targets | 100 targets | 1,000 targets |
|---|---|---|---|
| Open a file (file picker → first row) | 249 / 2,072 / — | 354 / 3,869 / — | 2,716 / 4,553 / — |
| Open the case again from the sidebar | 87 / 91 / 97 | 145 / 245 / 245 | 1,352 / 1,408 / — |
| Edit a populated draft (count redrawn) | 50 / 59 / 68 | 69 / 96 / 103 | **191 / 243 / —** |
| Draw the evidence map | 27 / 56 / 57 | 65 / 89 / 93 | 186 / 214 / — |
| Export the case (file in hand) | 33 / 36 / — | 33 / 36 / — | 51 / 78 / — |
| Add a corrected revision | 238 / — / — | 364 / — / — | 2,690 / — / — |
| Render What changed? | 95 / 104 / — | 311 / 314 / — | 3,436 / 3,527 / — |
| Open the Sample Map | 51 / — / — | 30 / — / — | 137 / — / — |
| Heap used after the size | 11.8 MB | 21.3 MB | 14.3 MB |

The p95 on the first row is much higher than its median in every column: the **first** import of a
session pays for the engine's first real work, and the ones after it do not. With three to five
repetitions that one slow run lands on the p95 by construction.

Switching the measurement inside the Sample Map was **not** timed over a researcher's own records.
Opened over a case, the map is empty until a reviewed crosswalk links specimens, which is the
product's rule, not a gap in the harness; the measurement switch on the built-in sample is covered
by `tests/browser_sample_map.cjs`.

## The one change the measurements asked for

Editing a draft at 1,000 targets redrew all 1,000 rows of the evidence table to change one bookmark.

| Editing a populated draft, 1,000 targets | median | p95 |
|---|---|---|
| Before (`4e07758`) | 307 ms | 373 ms |
| After (`100986a`, only the changed row is rewritten) | **191 ms** | **243 ms** |

Nothing else was changed, and every other row above moved only by run-to-run variance on a shared
four-CPU container. The remaining ~190 ms is the browser laying out a thousand-row grid; taking it
further would mean rendering only the visible rows, which is a change to the table that holds the
evidence, and no researcher need at that size has been shown. It was not attempted.

## The provisional targets, against what was measured

| Target | Measured | Met? |
|---|---|---|
| Interface feedback under 100 ms | 50 ms at 20 targets, 69 ms at 100, 191 ms at 1,000 | **At 20 and 100. Not at 1,000.** |
| Draft edits under 100 ms | the same row | **At 20 and 100. Not at 1,000.** |
| Opening a case under 1 s | 87 ms at 20, 145 ms at 100, 1,352 ms at 1,000 | **At 20 and 100. Not at 1,000.** |
| Importing 1,000 targets under 2 s | 2,716 ms median, 4,553 ms p95 | **No — about 35% over.** |
| Literature answers under 500 ms | **not measured** in this release | Unproven |
| Stable scrolling in large tables | no number taken; no dropped frames observed by eye | Unproven |
| No data corruption | the record suites pass, and the browser check compares every displayed row with the file | Supported by tests |
| No cross-visitor exposure | the hosted tenancy tests pass; in the workspace nothing leaves the tab | Supported by tests |

These remain **targets, not guarantees**. The honest summary: at the sizes a candidate registry
actually has — tens of targets, occasionally a few hundred — every interaction target is met with
room to spare. At a thousand targets the application is usable but slower than the targets allow:
about 2.7 s to open a file, 1.4 s to reopen the case, 3.4 s to render a comparison. The 2.5 s engine
start is paid once per visit, before any of that.

## What these numbers are not

They were taken against a loopback preview server in a container, not against a public address, and
not on a researcher's own laptop or phone. A first visit over a real network will be slower than
268 ms, because the 17 MB runtime has to cross it. Nothing here is a measurement of researcher
usability, and nothing here is a measurement of predictive accuracy: those are separate categories
and they are reported separately.
