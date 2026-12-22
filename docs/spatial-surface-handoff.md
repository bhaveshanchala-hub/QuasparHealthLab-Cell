# Smooth 3D display and own-files acceptance: handoff

## What was tested, and where it sits

| | |
|---|---|
| base | `81b46d0` — the pushed head of `claude/helios-spatial-review` (the kit's tested revision `02daff1` is an ancestor; the two commits after it change one test and one document, and no file the patch touches) |
| head | `claude/helios-surface-review`, the commits listed below |
| state | **local only. Nothing has been pushed, merged, deployed or sent anywhere.** |
| kit integrity | `SHA256SUMS` verified; `surface.patch` passed `git apply --check` and was applied unmodified as the first commit |
| data | **every file used is invented.** No patient record, clinical scan or real measurement was opened, downloaded or displayed |

```
d4feebd  Draw the lesion smooth, and keep the voxels one click away      (the kit's patch, as supplied)
a277549  Open a researcher's own case the way it was stored, and hold what is not stated
eb79a8c  Carry the synthetic spatial example into the hosted image
0d1b7e2  Accept the upload the page actually sends to a hosted lab workspace
ca3a95a  Measure the smooth display against the build before it
(head)   this note and the real-case note
```

**The tested commit is `ca3a95a`.** The release archive was built from it and carries the build label
`surface-ca3a95a83cc3`. The head commit after it adds this note, `docs/spatial-real-case.md`, a
correction to `docs/spatial-handoff.md` and the walkthrough script; it changes no file under `src/`
or `hosted/` and no test that was run.

## What changed for a researcher

- The lesion is drawn smooth by default, titled **Smooth · display only**, with **Voxel faces** beside
  it. Every number, marker, ruler and slice is the same in both.
- Selecting a specimen marks it in all three slices with a crosshair and its name. Each slice is
  lettered at its edges from the file's own transform.
- A case stored any way round opens correctly. Before this, a volume stored posterior-inferior-left
  was cut along the wrong grid axes and labelled as if it were right-anterior-superior.
- A position with no unit or no coordinate system is held, with its numbers kept as written. Before
  this, a blank was read as millimetres in RAS and the point was placed.
- An invented site in files opened as research records is refused.
- A link one voxel across is no longer drawn thinner than it was segmented.
- A description file fills in the form, shows whether each file's checksum matches it, and is the only
  thing that can mark a researcher's own case synthetic.
- After a refusal the same files can be corrected and opened without choosing them again; closing a
  review while it is still opening no longer leaves it open behind the next one.

## Defects found and fixed while verifying

| Found by | Defect | Fix |
|---|---|---|
| the own-files case | slices cut along the wrong axes for a volume not stored RAS; edge letters wrong | planes are chosen from the transform; `Volume.anatomy()`, `plane()` |
| the importer review | blank unit or coordinate system silently became `mm` / `RAS` | held as `convention_not_stated`; nothing placed |
| the importer review | a row with every coordinate blank could not be told from an unmapped specimen | held as `no_position`; one blank coordinate is refused by row and name |
| the importer review | `synthetic_landmark` sites accepted in a research-origin review | refused |
| the bridge fixture | a one-voxel link drawn at about a third of its width in smooth mode | its corners are pinned; 44 vertices held on the fixture |
| the picker flow | second attempt after a refusal failed: "ArrayBuffer at index 0 is already detached" | the picker keeps the files and reads them again at confirmation |
| the picker flow | choosing files with the same names again did nothing | the picker is cleared before each use |
| rapid close | a review that finished opening after it was closed stayed open | each open carries a session number; a late answer is closed and dropped |
| the hosted image build | the build context left out the example the bundle now needs | `hosted/deploy/build_context.py` copies and digests the five example files |
| the hosted browser test | every good upload to a hosted lab workspace was refused (`data_origin — Unsupported field`) | the field the page sends is validated and set aside; the server still decides the stored origin |

The last two are corrections to an earlier report: see "Hosted checks" below.

## Checks run on `ca3a95a`, and their results

Engine and unit level, with the engine's own Python:

| Check | Result |
|---|---|
| all 96 `tests/test_*.py`, one process each | 96 passed, 1,858 tests, 0 failures (longest `test_prism.py`, 753 s) |
| `tests/test_spatial_review.py` | 41 passed |
| `node tests/check_spatial_surface.cjs <python>` (the kit's) | passed: 83,110 voxels, 32,988 triangles, largest display shift 0.7056343 mm, 36 projections — the kit's own figures |
| `node tests/check_spatial_surface_case.cjs <python>` | passed: bridge drawn 2.0 × 1.2 mm in smooth mode |
| `tests/test_brand.py` | passed |

In a browser, against the development build:

| Check | Result |
|---|---|
| `tests/browser_spatial.cjs` | 61 checks, 0 failed |
| `tests/browser_spatial_edges.cjs` | 26 checks, 0 failed — in 13 of 14 runs; see "Unresolved" |
| `tests/browser_spatial_own_files.cjs` | 116 checks, 0 failed |
| the 14 other Studio suites (`browser_workspace`, `_processed`, `_processed_offline`, `_multi_specimen`, `_privacy`, `_privacy_sweep`, `_formats`, `_quality`, `_candidate_review`, `_candidate_handoff`, `clean_install_studio`, `_sample_map`, `_sample_map_changes`, `_studio`) | 14 of 14 passed |

Against the release archive, extracted into an empty folder and served by plain `python3 -m http.server`:

| Check | Result |
|---|---|
| `tests/browser_spatial.cjs` | 61 checks, 0 failed |
| `tests/browser_spatial_edges.cjs` | 26 checks, 0 failed |
| `tests/browser_spatial_own_files.cjs` | 116 checks, 0 failed |
| the walkthrough video and the "after" screenshots | recorded from this copy |

No assertion was removed and no threshold was changed to make anything pass. The kit's patch added
five stricter checks to `tests/browser_spatial.cjs` (56 → 61); they pass as supplied.

### What the own-files test does

It runs `tests/make_spatial_acceptance_case.py`, which shares no code with Helios, to write SYNTH-417
and a separate reference in physical millimetres. It then opens the five files through the page's
ordinary **Choose files** button and the browser's file chooser, and compares what Helios shows with
that reference: voxel count, volume, spacing, orientation, handedness, triangle count, bounds, which
specimens are placed, held and unmapped, and each specimen's answer for all three measurements. It
projects every site itself from the reference coordinates and the on-screen ruler and requires each
marker centre within one pixel, at three camera positions, in both display modes. It samples the
picture against the reference voxels: lit inside, dark outside, both specks and the bridge drawn. It
edits a draft, saves a baseline and undoes, checking that geometry, markers and source digests do not
move. It makes eight rapid selections and requires no stale marker or slice. It closes during opening
and during surface preparation, switches to the example and back, and repeats the layout checks at
1920 × 1080, 1024 × 1366 and 390 × 844.

Refusals, each through the picker: mismatched frame, blank frame, another case, another visit, a
blank row frame, no frame column, a missing coordinate, centimetres, a position table drawn on
another mask, invented sites opened as research records (with and without a description), a ninth
specimen. Held rather than placed: no unit, no coordinate system, no coordinate-system column, no
position, a point outside the frame, a point outside the mask, and a blood specimen.

### File formats exercised

| File | Exactly what was tested |
|---|---|
| segmentation | NIfTI-1 single file, little-endian, `n+1`, `uint8`; gzip `.nii.gz` in the browser, plain `.nii` in the engine tests only; `sform` only, and `sform` + `qform` in agreement; RAS storage and PIL (mirrored) storage; isotropic-ish and 0.8 × 1.2 × 2.0 mm voxels |
| image | NIfTI-1 `.nii.gz`, `uint8` and `int16`, same grid as its segmentation |
| positions | CSV, comma-separated, UTF-8, LF and CRLF endings; RAS and LPS; millimetres |
| evidence | CSV, the Sample Map table, LF endings |
| description | JSON: case, lesion, time point, frame, grid, transform, file checksums, origin |

Other scalar types the reader lists (`int8`, `uint16`, `int32`, `uint32`, `float32`, `float64`),
big-endian files, two-file `.hdr`/`.img` pairs, oblique acquisitions beyond the small tilt in the unit
tests, DICOM and meshes were **not** exercised in a browser. DICOM and meshes are not read at all.

## Performance

`docs/spatial-performance.md` §7 has the table. In short, on this machine, software-rendered:
first usable 3D 2.34–2.57 s before, 2.63–2.68 s after; ordinary startup +26,217 bytes and no
measurable time; site selection p50 128–135 ms before, 91–99 ms after; edit-to-paint p50 33 ms both; dragging 26–28 frames a
second in both modes; page heap 29 MB both. A 553,152-triangle surface falls back to voxel faces with
the smooth button disabled, stalls the page 0.63 s on open and turns at 5.7 frames a second.

## Hosted checks: a correction

An earlier message said the hosted CI failures on the pull request were pre-existing and not caused
by the spatial branch. That was wrong.

1. **`container` job — caused by the spatial branch.** The Studio bundle began reading the example
   from `tests/fixtures/spatial/`; the image build context copied nothing from `tests/`, so the image
   could not be built. Fixed in `eb79a8c`. Verified locally: the context builds and verifies (95
   files), the app-only package builds, and a layered image built from a cached base contains all five
   example files, none of the excluded test or pilot files, and runs as the unprivileged user.
2. **`service` job, hosted browser test — a real defect from the earlier intake work,** hidden at the
   base commit because a step before it failed first. Every good upload to a hosted lab workspace was
   refused. Fixed in `0d1b7e2`. Verified locally against PostgreSQL 16: `hosted/tests/test_hosted.py`
   24 passed, `hosted/tests/run_browser.py` passed.
3. **`service` job, "two worker processes" timing step** — the step that failed at the base commit.
   Passed here three times in three. Not reproduced, not changed.

**Not verified:** the hosted CI itself. It runs on a push, and nothing was pushed. A from-scratch
image build was attempted and failed at package installation because this machine cannot reach the
package mirrors; the layered build above is what stands in for it.

## Unresolved, unverified and not done

- **One unexplained failure.** `tests/browser_spatial_edges.cjs` failed once in 14 runs on the
  development build: a click reported as intercepted by the controls bar, then a timeout. Its log was
  overwritten by the next run. Thirteen other runs, eight of them consecutive, passed 26 of 26, as did
  the run against the release archive. Not reproduced, not explained, not fixed.
- **Graphics hardware.** Every frame here was drawn by a software rasterizer. Smoothness, the
  large-surface case and first-open time on a real graphics card were not measured.
- **A phone.** The layout is tested at 390 × 844 with touch emulation. No phone was used.
- **Other browsers.** Chromium only.
- **No picture export exists.** The app exports a CSV, which now carries the display-only sentence and
  the reason each unplaced specimen was not placed. A screenshot of the 3D frame keeps the title
  "Smooth · display only", the voxel count, the ruler and the orientation triad, because they are
  drawn inside the frame; the longer notice sits just under it.
- **Recorded line segments.** Not supported. See `docs/spatial-real-case.md`.
- **A real case.** None. See `docs/spatial-real-case.md` for what was found and what is needed.
- **A reader study.** Nobody outside this work has used the view. Whether researchers can use it
  unaided is untested.
- **Clinical use.** None, and none is claimed.
- **The older cell-response track.** See below.

### `tests/research_beta.mjs` and `tests/gene_response.mjs`, on both revisions

These two belong to the older cell-response workspace, which this work does not touch. Earlier notes
recorded two failing checks in the first and one in the second on this machine. Both were run again,
on this head and on `81b46d0`, each with the same local model files:

| | `81b46d0` | this head |
|---|---|---|
| `tests/research_beta.mjs` | 28 checks passed, 0 failed (frozen models present, no archive) | 28 passed, 0 failed |
| `tests/gene_response.mjs` | 48 checks passed, 0 failed | 48 passed, 0 failed |

**The earlier failures did not recur on either revision.** Nothing in that track was changed here, so
this is not a fix and the earlier failures are not explained: the earlier runs shared the machine with
long-running jobs, and the first of those tests has a five-minute wait in it that was seen to time
out. They should be treated as passing today and unreliable under load until someone finds out why.

## Reproducing

```bash
python src/studio_bundle.py --serve 8951 --version check
```

```bash
python -I tests/test_spatial_review.py
```

```bash
node tests/check_spatial_surface.cjs python
```

```bash
node tests/check_spatial_surface_case.cjs python
```

```bash
NODE_PATH=<playwright> node tests/browser_spatial.cjs
```

```bash
NODE_PATH=<playwright> node tests/browser_spatial_edges.cjs
```

```bash
NODE_PATH=<playwright> PYTHON=python node tests/browser_spatial_own_files.cjs
```

```bash
NODE_PATH=<playwright> PORT=8951 node tests/perf_spatial_surface.cjs > surface.json
```

```bash
python tests/make_spatial_acceptance_case.py /tmp/acceptance
```

```bash
NODE_PATH=<playwright> node tests/spatial_surface_walkthrough.cjs http://127.0.0.1:8951 /tmp/walkthrough /tmp/acceptance
```

The browser scripts expect a build on port 8951 unless `PORT` says otherwise. For the release archive,
extract it, run `python3 -m http.server 8955 --directory site`, and pass `PORT=8955`.

## Has any real-world evidence been used?

**No.** Both cases are invented and say so on screen. The intensity volumes are generated texture,
neither CT nor MRI. The "independent reference" is a second calculation on invented data, not an
independent observer and not an anatomical ground truth. Nothing here measures whether the view
represents tissue correctly, because no tissue was involved.
