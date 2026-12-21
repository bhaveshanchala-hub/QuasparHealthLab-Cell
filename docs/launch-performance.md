# Measured latency of the browser workspace, before and after

Every number below was measured by `tests/perf_workspace.cjs`, which drives the real page in
Chromium and records **visible completion** — the moment the browser has the result on screen or the
file in hand, not the moment a server replied. Fictional records only. These are local
measurements on one machine; none of them is a public-site measurement, and none of them says
anything about scientific accuracy.

- **Platform:** Linux 6.18.44-fc-v3140 x64, 4 CPU, 15.7 GiB, inside the development container.
- **Server:** `python -I src/studio_bundle.py --serve PORT` on loopback. **Not a public address.**
- **Repetitions:** 20 per row for the interactions, 10 for the ones that write a file or ask the
  literature, 3–5 for an import (each one builds and parses a whole new file) and 1 for a step that
  can only happen once in a session. Every row below prints its own `n`.
- **First visit and warm visit are kept apart**, and labelled as such.
- **Before** is commit `361fa58`, measured 2026-12-21T05:17Z. **After** is this release, measured
  2026-12-21T05:59Z. Both runs used `--reps 20 --sizes 20,100,1000` on the same idle container.

Reproduce with:

```bash
node tests/perf_workspace.cjs /path/to/python 8975 --reps 20 --sizes 20,100,1000 --out perf.json
```

## What was profiled before anything was changed

Nothing was optimised on a hunch. Each bottleneck was profiled first, in the engine itself
(`cProfile` over the same routes the worker calls) and in the page (stage timings reported by the
worker through `window.HELIOS_HOST.stages`).

| Bottleneck | What the profile showed | What was done |
|---|---|---|
| "What changed?" at 1,000 targets, 2,086 ms in the engine | `case_changes` described the whole case **four times**, once per measurement, and each description rebuilt the evidence matrix and the shortlist comparison | `sample_map.compare_scan` works out everything that does not depend on the measurement once, and `changes` consumes it |
| Reopening a case, 482 ms cold in the engine | every read of a case re-described it from disk, including the parts that cannot change while the workspace is open | `studio_local.Kernel._described` keeps the last four revision views in memory; the saved drafts are still read from the case on every call, because those do change |
| Importing 1,000 targets, 1,075 ms in the engine | `import_case` described the case, then `load` described it again | the import seeds the cache with the description it already made |
| Engine start, 2,351 ms of which `loadPyodide` was **1,992 ms** | starting CPython in WebAssembly is the whole cost; NumPy and the literature library were loaded inside it, before the engine reported ready | NumPy and the literature library now load in the background after the engine reports ready; no message is answered until they are in place |
| Editing a draft at 1,000 targets | the draft panel searched the whole table for every identifier in the draft and for every measurement counted — several hundred linear scans for one click | the row of each identifier, and the call each measurement reported, are worked out once when a case opens (`index()` in `studio.js`) |
| 18 MB first download | nothing was compressed, and a reload re-fetched every file in full | the server compresses what gains from it, publishes an entity tag per file, and the page asks for each engine file by the checksum it will verify, so a kept copy is correct by construction |

## Opening the page

| | n | Before p50 | After p50 | Before p95 | After p95 |
|---|---:|---:|---:|---:|---:|
| First visit, page ready (runtime fetched) | 1 | 305 | 388 | — | — |
| First visit, engine ready in the tab | 1 | 2,758 | 2,960 | — | — |
| Warm visit, page ready (cached) | 3 | 166 | 219 | 228 | 248 |
| Warm visit, engine ready in the tab | 3 | 2,838 | **2,725** | 2,878 | 3,060 |

With one and three repetitions these rows are the noisiest in the report; the page-ready
differences are inside their own run-to-run spread and are **not** claimed as a change in either
direction. The engine start is treated below as an unmet objective, not as an improvement.

## Working with a case

p50 / p95 in milliseconds, before → after.

| | 20 targets | 100 targets | 1,000 targets |
|---|---|---|---|
| Open a file (picker → first row), n=3–5 | 252 → 318 / 2,139 → 2,373 | 425 → 347 / 4,544 → 4,290 | 2,833 → **2,964** / 7,387 → 7,525 |
| Open the case again from the sidebar, n=20 | 86 → 100 / 136 → 140 | 243 → **128** / 249 → **135** | 1,411 → **897** / 1,880 → **1,136** |
| Edit a populated draft (count redrawn), n=20 | 51 → 54 / 67 → 65 | 69 → 67 / 74 → 73 | 201 → 233 / 239 → 288 |
| Edit a populated draft (in the page), n=20 | — → 30 / — → 30 | — → 29 / — → 31 | — → **39** / — → **50** |
| Draw the evidence map, n=20 | 53 → 47 / 77 → 54 | 81 → 82 / 111 → 90 | 199 → 246 / 227 → 317 |
| Export the case (file in hand), n=10 | 48 → 33 / 52 → 34 | 48 → 48 / 51 → 53 | 68 → 66 / 84 → 86 |
| Add a corrected revision, n=1 | 366 → 238 | 421 → 516 | 3,132 → 2,915 |
| Render What changed?, n=10 | 127 → **58** / 232 → **62** | 336 → **82** / 838 → **93** | 3,467 → **392** / 3,487 → **910** |
| Open the Sample Map, n=1 | 80 → 74 | 83 → 84 | 121 → 147 |
| Heap used after the size | 8.8 → 10.2 MB | 10.0 → 11.3 MB | 14.6 → 19.5 MB |

### The two draft-edit rows

The first is what the harness can see from outside: it includes Playwright finding the right row by
its text among a thousand rows on the page, and its own frame-by-frame polling. No researcher waits
for that. The second times the application itself — the click handler and the paint that follows —
measured inside the page with the row already in hand. **It is the honest figure for the
objective**, and the first is kept so this release can be compared with the previous one.

The index added in this release moved the in-page figure at 1,000 targets from 36 ms to 29 ms p50
and from 63 ms to 41 ms p95 in a paired measurement taken minutes apart (stashing only
`src/studio/studio.js`). The 39/50 ms in the table above is the same measurement in the full final
run, on a container that had just finished the Python suite.

### What was previously unmeasured, and now is

| | 20 targets | 100 targets | 1,000 targets | Objective |
|---|---|---|---|---|
| Ask the literature, library loaded on the first question, n=1 | 200 | 185 | 267 | — |
| Ask the literature, library in memory, n=10 | 161 / 208 | 177 / 222 | 236 / 342 | under 500 ms ✓ |
| Jump to the end of the table, n=10 | 33 / 34 | 33 / 34 | 34 / 35 | — |
| Frame gap while scrolling, n=3–59 | 16.7 / 16.7 | 16.7 / 16.7 | **16.7 / 16.7** | smooth |

A 16.7 ms gap between drawn frames is 60 frames a second, held at every size, including while
scrolling a thousand-row table. Scrolling was the objective the previous report could not support
with a number; it is now supported with 59 measured frame gaps at 1,000 targets.

## What a visitor downloads

Measured in a real browser by summing the body and header bytes of every response, for a first
visit and then for a reload of the same context.

| | Before | After |
|---|---:|---:|
| First visit, 21 requests | 18.26 MB | **10.06 MB** |
| Reload of the same page | 10.12 MB | **0.01 MB** |

Three mechanisms, each verified over the wire:

- **Compression.** `pyodide.asm.wasm` 10,105,545 → 3,158,299 bytes, `pyodide.asm.js` 1,255,688 →
  235,936, `studio.js` 63,070 → 23,150. Files that carry their own compression (the stdlib zip, the
  NumPy wheel, `engine.zip`, the font) are sent as they are. A compressed body is undone by the
  browser before the page sees it, so the checksum the page verifies is still the checksum of the
  file as it was built — a regression test asserts exactly that.
- **Entity tags.** Every file is served with a tag taken from the checksum the manifest publishes. A
  browser that returns the tag is answered `304` with no body.
- **Addressing by checksum.** The page asks for each engine file as `name?v=<checksum>`, so the
  server may mark it cacheable for a year. A different build has a different checksum and therefore
  a different address, so nothing stale can be served. Asked for by name alone, the same file keeps
  the old one-hour freshness.

The privacy sweep was tightened rather than loosened to allow this: the only query string any
request may now carry is a 32-character lowercase checksum, and anything else fails the test.

## The objectives, against what was measured

| Objective | Measured | Met? |
|---|---|---|
| Engine ready under 1.5 s warm | 2,725 ms p50 | **No.** See below. |
| Import 1,000 targets under 2 s | 2,964 ms p50, 7,525 ms p95, n=3 | **No.** Unchanged within the noise of three repetitions. |
| Reopen a case under 1 s | 897 ms p50, 1,136 ms p95 at 1,000 targets | **Yes** at the median; the p95 is over. |
| Draft interaction under 100 ms | 39 ms p50 / 50 ms p95 in the page at 1,000 targets | **Yes.** |
| What changed? under 1 s | 392 ms p50, 910 ms p95 at 1,000 targets | **Yes.** |
| Literature retrieval under 500 ms once initialised | 236 ms p50, 342 ms p95 at 1,000 targets | **Yes.** |
| Stable scrolling in large tables | 16.7 ms frame gap at every size | **Yes**, now measured. |
| No record corruption | 84 Python test files pass with 0 failures; the browser checks compare every displayed row against the file | Supported by tests |

### Why the 1.5 s engine start was not reached

The stage timings say it plainly. Over three warm loads, the engine reported ready at 2,351 /
2,436 / 2,213 ms, and `loadPyodide` alone — starting CPython in WebAssembly, before any Helios code
runs — took 1,992 / 2,086 / 1,859 ms of that. Moving NumPy and the literature library out of the
critical path took the remainder down to roughly 350 ms and is the reason the warm figure moved at
all. **There is no further 1.2 seconds to find inside the browser.** Reaching 1.5 s would mean
running the engine somewhere other than the researcher's own tab, which is the one thing this
architecture exists to avoid, so it was not attempted and is reported as a missed objective instead.

### Differences this report does not claim as wins

- Opening a file at 1,000 targets reads 131 ms slower after than before at the median, on three
  repetitions with a p95 above 7 s. The engine-side profile of the same work improved (1,075 → 609
  ms median), so the browser figure is dominated by file construction and parsing, not by the
  engine. Either way it misses the objective.
- Drawing the evidence map at 1,000 targets reads 47 ms slower (p95 90 ms slower) across 20
  repetitions. Nothing in this release touches that path, and no explanation was found; it is
  recorded as measured rather than explained away.
- "Add a corrected revision" at 100 targets reads 95 ms slower on a single repetition.

## What these numbers are not

They were taken against a loopback preview server in a container, not against a public address, and
not on a researcher's own laptop or phone. A first visit over a real network will be slower than
388 ms, because about 10 MB of Python runtime has to cross it. Nothing here is a measurement of
researcher usability, and nothing here is a measurement of predictive accuracy: those are separate
categories and they are reported separately.
