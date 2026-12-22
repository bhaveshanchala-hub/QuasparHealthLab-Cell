# Spatial tumour review: tested handoff

## What was tested, and where it sits

| | |
|---|---|
| base | `1c6e395` (`claude/helios-candidate-review`; `33360d5` is an ancestor) |
| head | `claude/helios-spatial-review`, 11 commits |
| state | **local only. Nothing has been pushed, merged or deployed.** |
| kit integrity | `python -I tests/check_fixtures.py <checkout>` — PASS, exit 0, including parity against this checkout |
| engine suites | 96 of 96 Python suites pass, including 26 in `tests/test_spatial_review.py` |
| browser suites | 15 of 15 pass, plus `tests/browser_spatial.cjs` (56 checks) and `tests/browser_spatial_edges.cjs` (26 checks) |
| packaged build | both spatial suites re-run against the extracted ZIP served by plain `python3 -m http.server`: 82 checks, 0 failed |

## Replaying the branch

The bundle is the safer artifact and carries no caveat:

```bash
git fetch /path/to/helios-spatial-review.bundle 'refs/heads/*:refs/heads/*'
```

The patch reproduces the branch **only with `--keep-cr`**:

```bash
git checkout -b replay 1c6e395 && git am --keep-cr /path/to/helios-spatial-review.patch
```

The kit's position tables use CRLF endings and their SHA-256 is declared in the case file that names
them. A plain `git am` strips those carriage returns, three checksums change, the importer refuses its
own fixtures, and ten spatial tests fail on a tree meant to be identical. With `--keep-cr` the replayed
tree matches the branch byte for byte and all 26 spatial tests pass. `.gitattributes` keeps every other
git operation off those files.

## Running it

```bash
python3 -m http.server 8080 --directory site
```

from the extracted ZIP, then <http://127.0.0.1:8080/>. A browser will not load a worker over `file://`,
so a static server is needed; any will do, and it must never be exposed to the internet.

From the repository instead:

```bash
python src/studio_bundle.py --serve 8951 --version check
```

Then: **Explore in 3D → Open the synthetic example →** switch **Measurement** to **T-cell recognition**.
The example opens with the supplied draft, in which **Target 3** is `SYNTHETIC-C08` where the baseline
has `SYNTHETIC-C19`: SYNTH-S03 has lost its positive record and is unresolved, SYNTH-S04 has gained one,
and the voxel count and the geometry have not moved. **Back to baseline** removes the change; choosing
`SYNTHETIC-C08` for **Target 3** makes it again, and **Undo** takes it back. (An earlier version of
this note said the example opens on the baseline. It does not.)
**Replay observed results** is the other mode; with nothing released it says
"No follow-up results available." and lists what it would take.

## Re-running the checks

```bash
python -I tests/test_spatial_review.py
```

```bash
python -I tests/check_fixtures.py /path/to/checkout
```

```bash
NODE_PATH=<playwright> node tests/browser_spatial.cjs
```

```bash
NODE_PATH=<playwright> node tests/browser_spatial_edges.cjs
```

```bash
NODE_PATH=<playwright> node tests/perf_spatial.cjs > perf.json
```

```bash
python -I tests/perf_spatial.py > engine.json
```

The browser harnesses expect a build served on port 8951 unless `PORT` says otherwise.

## What works with what

| The researcher has | They get |
|---|---|
| a description, expression table or bulk data | the existing evidence view with sources; a clearly non-spatial presentation; **no anatomy drawn** |
| an imaging volume alone | labelled 2D slices; **no tumour boundary** |
| a reviewed binary segmentation | the isolated 3D surface, the voxel count, mm³ and mL, with the limits on screen |
| …plus reviewed sample positions | markers at their voxels, slices centred on a chosen specimen, obscured markers distinguished |
| …plus a Sample Map document | the evidence at each point, one measurement at a time, traced to file, row, assay and revision |
| …plus a second shortlist | which places gain and lose support, which target caused each change, markers fixed, geometry untouched |
| observed follow-up results | the dated results with assay and source — **never drawn on the lesion**, and the view says why |

## Has any real clinical or external validation happened?

**No.** Not in this milestone and not before it. Every file used is invented; the intensity volume is
generated numeric texture, neither CT nor MRI. No patient data, no clinical scan, no external cohort and
no independent reader has been involved. No usability study has been run. The geometry was cross-checked
against the kit's own reference values and against VTK 9.3.1 reading the same files — that is software
agreeing with software, not clinical validation.

## Known limits of this handoff

- `tests/research_beta.mjs` fails two checks on this machine, as it did at the base commit: the frozen
  cycle-response model is absent, so those checks pass only vacuously on a tree that has it. Recorded in
  `docs/candidate-verification.md`; not caused by this branch and not fixed here. Run again later on
  both revisions it passed 28 of 28; see `docs/spatial-surface-handoff.md`.
- Frame rate on real graphics hardware is unmeasured — this container has none.
- Phone *performance* is unmeasured; the phone *layout* is tested down to 390 px.
- The researcher's own-files path was, at this handoff, tested through the engine and the kernel and
  not through a file picker. That gap is closed in `docs/spatial-surface-handoff.md`.

## What the reports say

- `docs/spatial-capabilities.md` — what works, what is refused, what nobody knows.
- `docs/spatial-performance.md` — the measurements, with machine, repetitions and skips.
- `docs/spatial-analysis-plan.md` — the proposed study, not run, and the five fields missing before it
  could be.
- `docs/spatial-twin-feasibility.md` — what the literature establishes about spatial evidence, which
  datasets exist, the nine things that are missing, a proposed independent validation plan, and why the
  required cohort does not exist yet.
