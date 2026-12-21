# Processed-results intake: what was tested, what it costs, what is still missing

This is the evidence behind the processed-results path described in `docs/processed-intake.md`. It
records what ran, what was skipped, what could not run here at all, and what it took in milliseconds
on one machine. Everything below is a local run on the branch `claude/helios-intake-kit`; nothing is
published, deployed or pushed.

Three things are separate throughout, and the words are not interchangeable:

* **Case review** — reading processed files that already exist and holding the evidence together.
  This is what Helios Studio does.
* **Candidate discovery** — producing candidates from sequence. An upstream pipeline does this.
  Studio never performed it and never claims to have.
* **Prediction** — a binding prediction made by a predictor the researcher ran. Studio displays it
  under the method version and unit the researcher declared, and converts nothing.

No statement here is a clinical claim or a claim about vaccine effectiveness.

## Test results

Counted from the runs recorded below, on this container, on 21 December 2026.

| Outcome | Count | What it means |
| --- | --- | --- |
| Passed | 1,552 engine tests across 86 files, plus 10 browser suites | Ran to completion and asserted what it set out to assert |
| Skipped | 10 engine tests | The test itself declared a precondition absent on this machine (see below) |
| Unavailable here | the hosted PostgreSQL suites | No database on this container; they are exercised by `.github/workflows/hosted.yml`, not by me |
| Regressions found | 1 | `tests/test_studio_scorecard.py`, found by the full sweep, fixed in commit `ff39fa4` |
| Regressions outstanding | 0 | The sweep was re-run after the fix |

A skip is not a pass. The ten skips are: `tests/test_external_test.py` 1 of 47,
`tests/test_sample_map.py` 5 of 48, `tests/test_workspace.py` 4 of 77 — each one guards on an
optional input that is not in the repository.

### The regression, in full

The origin rule added for this work (an ordinary import refuses files carrying example patient codes
unless the researcher declares the import synthetic) also caught `src/studio_scorecard.py`, which
measures the engine on tables it invents with those codes. The scorecard was not declaring that
origin, so six of its checks errored. The fix was to declare it — `data_origin:
studio.ORIGIN_SYNTHETIC` at the three `studio.ingest` call sites — not to relax the rule. The other
callers were checked at the same time: `hosted/intake.py` already sets an origin, `src/studio_pilot.py`
uses codes that are not example codes, and `src/studio_eval.py` and `src/studio_local.py` pass their
own.

### Acceptance tests written for this path

`tests/test_processed_acceptance.py` — 23 tests, all passing — holds the cases the kit does not:

| Group | Cases |
| --- | --- |
| A file edited between review and import | The digest shown at review is the digest of the reconciled bytes; a file changed after review is refused and named; unchanged bytes import; an edited file becomes a revision, not a second case |
| An interrupted import | A failed first import leaves no half-written case and does not leak the failure text; a failed revision leaves the earlier case, ledger and rows byte-identical, and they survive save, clear and reopen; **a revision folder left behind by a killed process no longer blocks the next import** (this was a real defect, reproduced before it was fixed); a record left without its revision is refused |
| The same case over revisions | Three revisions each keep their own verified record; the first record is unchanged after the third; all three survive save, clear and reopen; a deliberately mismatched genome build is refused and the three revisions stay; an identical re-drop is refused |
| Against a public reference export | A vendored copy matches sha256 `10496ad9…`; the page reads the real pVACseq report and names the roles it still needs; nothing opens from a report alone |
| Without any candidate predictions | The review step offers the variants-and-RNA review and names the missing export; the variants and the genes are read and no case is stored; the read counts behind each variant survive; every variant and gene counts as unmatched rather than as read into a candidate; a report that yields no candidate leaves an earlier case and its ledger untouched and adds no revision; a case still needs the report |

Earlier files cover the rest of the required cases: header conventions, multiple transcripts,
consecutive variants in one gene, specimen mismatch, reversed DNA sample order, a valid negative, and
zero, missing, conflicting, unsupported and duplicate rows live in `tests/test_processed_intake.py`
(77 tests) and `tests/test_processed_path.py` (24 tests); origin lives in
`tests/test_studio_origin.py` (26 tests).

### The public reference export

The export is `Test.all_epitopes.tsv` from pVACtools v7.1.7 (Clear BSD licence, redistributable,
573,649 bytes, sha256 `10496ad9bf0edc43ce3cd9a25c5ef36a59c5c2c3e4bc457124a5e1dadd6d8882`). Of its 842
rows, **688 are accepted** and **154 are refused with a reason**: 80 "not a single-base substitution"
and 74 "unsupported variant class". That is 18.3% of a real report refused by the current profile, and
the refusal is itself the measurement asked for — how much of a real file this path cannot read, and
why. No private research material is in the repository.

### Browser suites

All ten passed on this container.

| Suite | Result |
| --- | --- |
| `browser_workspace.cjs` | 16 checks |
| `browser_multi_specimen.cjs` | 9 checks |
| `browser_privacy.cjs` | 8 checks |
| `browser_privacy_sweep.cjs` | 9 checks |
| `browser_formats.cjs` | 6 checks |
| `browser_quality.cjs` | 7 checks |
| `browser_sample_map.cjs` | 1,000 targets × 4 specimens, no page errors, no request left this computer |
| `browser_sample_map_changes.cjs` | 8 checks |
| `browser_processed.cjs` | 13 checks |
| `browser_processed_offline.cjs` | 7 checks |

`browser_processed_offline.cjs` is the one that matters most for this release: it builds the package,
zips it, extracts it into an empty folder, serves only that extraction, and **aborts every request
that is not to the origin**. It then walks the whole path — drop, review, confirm, case, candidate,
both exports, Sample Map, reload, clear — in a desktop context with reduced motion and again on an
iPhone 13 viewport. After reload the workspace is empty and browser storage reads
`{local: 0, session: 0, databases: 0, cookie: 0}`. Across the run, 58 requests were made and all 58
went to the one origin; none carried a file name, patient code or candidate.

### Other checks

* **Kit parity** — `tests/kit_parity.py --kit …/Helios-Intake`: 7 parity checks pass. An ordinary
  import refuses the kit's example and names `SYNTHETIC-017`; the explicit synthetic mode opens the
  same six candidates; the origin is recorded and the Sample Map offers the example to neither side;
  origin and values survive save and reopen; the removal receipt names the origin; a **renamed**
  example opened as research records that no example codes were found, and the same renamed file
  opened as an example records the declaration as the basis. Names alone establish nothing.
* **Minimal documented install** — a fresh Python 3.12 virtual environment with `numpy==1.26.4` and
  nothing else runs `test_processed_intake`, `test_processed_path`, `test_processed_acceptance`,
  `test_studio_local`, `test_studio_origin` and `test_brand`.
* **CI** — `.github/workflows/unit-tests.yml` runs the new engine tests;
  `.github/workflows/workspace.yml` runs `browser_processed.cjs` (port 8938) and
  `browser_processed_offline.cjs` (port 8939). Both files parse.

## What it costs

Wall clock on one container: Linux x64, 4 CPU, 16.9 GB, engine in a Web Worker in the tab, local
preview server. Seven repetitions per warm measurement unless stated. **Sequencing, upstream
computation, wet-lab validation and vaccine manufacture are outside every number here**, and these are
engineering targets, not a claim about research time.

| What | Rows | n | p50 (ms) | p95 (ms) |
| --- | ---: | ---: | ---: | ---: |
| Cold start, page open to engine ready | — | 1 | 2,592 | 2,592 |
| ·  of which page ready (runtime fetched) | — | 1 | 316 | 316 |
| ·  of which engine ready in the tab | — | 1 | 2,276 | 2,276 |
| Page ready, cached | — | 3 | 203 | 208 |
| Validate the files (review on screen) | 20 | 7 | 89 | 1,534 |
| Validate the files (review on screen) | 1,000 | 7 | 110 | 128 |
| First usable table (confirm to first row) | 20 | 7 | 1,410 | 1,429 |
| First usable table (confirm to first row) | 1,000 | 7 | 2,931 | 2,964 |
| Edit the draft and see the page redraw | 1,000 | 20 | 46 | 55 |
| Printable evidence summary (file in hand) | 1,000 | 7 | 104 | 118 |
| Coded evidence record (file in hand) | 1,000 | 7 | 117 | 122 |
| **The whole workflow (drop to table)** | 20 | 7 | **2,612** | 2,641 |
| **The whole workflow (drop to table)** | 1,000 | 7 | **4,052** | 4,225 |

Read against the two visible engineering targets:

* **2 s** — file validation meets it comfortably (110 ms at 1,000 rows). Cold start does not: 2.6 s,
  of which 2.3 s is the Python engine starting in the worker. First usable table at 1,000 rows does
  not either (2.9 s). The whole workflow is timed separately, as asked, and is 2.6 s / 4.1 s — a
  workflow figure, never to be reported as the 2 s target met.
* **100 ms** — a 1,000-row draft edit to paint is 46 ms p50 and 55 ms p95, inside the target. The
  p95 of 1,534 ms on the 20-row validation is the first repetition after a cold engine, not steady
  state; the p50 of 89 ms is what a second file costs.

### Before and after, same device, same harness

The processed path has no "before": the capability is new in this branch, so there is nothing to
compare it against and no figure for it is a comparison. What can be compared is the pre-existing CSV
path, to show this work did not slow it down. `tests/perf_workspace.cjs` was run on the release tip
`2f68e63` (extracted with `git archive`, same vendored runtime) and on this branch, back to back on
this machine, 7 repetitions, 20 and 1,000 targets.

| What | Targets | Before p50 | After p50 | Change |
| --- | ---: | ---: | ---: | ---: |
| Open a file (picker to first row) | 1,000 | 2,098 | 2,210 | +112 |
| Open the case again from the sidebar | 1,000 | 879 | 871 | −8 |
| Edit a populated draft (count redrawn) | 1,000 | 278 | 250 | −28 |
| Edit a populated draft (in the page) | 1,000 | 49.3 | 37.9 | −11.4 |
| Jump to the end of the table | 1,000 | 34 | 33 | −1 |
| Draw the evidence map | 1,000 | 207 | 191 | −16 |
| Export the case (file in hand) | 1,000 | 74 | 65 | −9 |
| Add a corrected revision | 1,000 | 2,615 | 2,664 | +49 |
| Render What changed? | 1,000 | 271 | 271 | 0 |
| Open the Sample Map | 1,000 | 149 | 125 | −24 |
| Engine ready in the tab (warm) | — | 2,234 | 2,225 | −9 |

Every difference is within the run-to-run spread of this container (the 1,000-target file open has a
p95 above 5.5 s in both runs). The honest reading is that the CSV path is unchanged, not that it got
faster. The full rows for both runs are in the timing files listed at the end.

## Format support

`docs/processed-intake.md` holds the format support matrix: which file kinds are read, which are
recognized and refused with a reason, and the exact processed export needed for each role. In short,
one bounded profile is supported — a paired somatic VCF (4.2/4.3, PASS, single-base, single-alternate),
a gene-level tumor RNA table with declared units, and a documented pVACseq `all_epitopes.tsv` class I
subset — plus the unchanged CSV/JSON candidate import. Everything else is explained and refused.

## The single biggest remaining limitation

**The profile is narrow, and the narrowness is the product's main limit, not a setting.** Helios
reads single-base, single-alternate somatic variants and the class I subset of a predictor report. On
the public pVACseq reference export, 154 of 842 rows — 18.3% — are refused: insertions, deletions,
multi-base substitutions and variant classes outside the profile. A researcher whose case turns on an
indel neoantigen cannot review it here at all. Widening the profile is the next piece of engineering
work and each widening needs its own tests against a real report; it is not a flag to turn on.

Second to that, and recorded in `docs/limitations.md`: the IC50 unit is declared by the researcher
because the predictor's own documentation does not state it. Helios converts nothing, repeats the
declaration everywhere the number appears, never equates a percentile with a nanomolar value, and
cannot tell whether the declaration is wrong.

## What is next, and what this release is not

`docs/processed-pipeline-next.md` is the proposal for the stage after this one: a lab-approved,
versioned bioinformatics workflow on a researcher's own workstation or institution-managed compute,
starting with curated annotated somatic results, tumor RNA and confirmed HLA, with raw sequencing
(FASTQ/BAM/CRAM) gated behind an end-to-end comparison against an independent reference, its own
pre-registered validation, a privacy review and realistic resource tests. Raw sequencing stays
unsupported in Studio until that work has passed its own gates.

`docs/pilot/processed/README.md` is a randomized two-period crossover, designed and not run, that
would time one review from compatible processed files to a signed shortlist in a scientist's usual
tools and in Helios. No participant has been recruited and no participant result exists.

## Where the artefacts are

* Timings: `helios-processed-timings/1` from `tests/perf_processed.cjs`, and the two
  `perf_workspace.cjs` runs for the before/after comparison.
* Screenshots: the guide, the confirmation step, the case, the tumor profile and a candidate's
  sources, plus the offline and phone walkthroughs.
* Walkthrough: `python -I src/studio_bundle.py --serve 8800`, open `http://127.0.0.1:8800/`, choose
  the clearly labelled synthetic example, confirm the roles, and read the case. The same walkthrough
  runs from an extracted package with the network off.
