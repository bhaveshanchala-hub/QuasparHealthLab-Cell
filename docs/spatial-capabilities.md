# Spatial tumour review: what it does, what it refuses, and what nobody knows yet

This separates three things that are easy to confuse: software behaviour that has been tested, software
behaviour that has deliberately been left out, and scientific questions the software cannot settle.
Everything in the first column was run on the packaged build or the engine; the test that establishes
each claim is named.

**Nothing here has been used on a real patient scan.** Every file in the fixtures is invented. The
intensity volume is generated numeric texture, not CT and not MRI. No clinical or external validation of
any kind has taken place.

## 1. What a researcher can do today

| With only… | They get | Established by |
|---|---|---|
| a description, expression table or bulk data | the existing evidence view with source attribution, and a clearly non-spatial presentation; no anatomy is drawn | `tests/test_sample_map.py`; the spatial view is never opened without a segmentation |
| an imaging volume alone | labelled 2D slices with their plane, index and origin; **no tumour boundary** | `spatial_volume.Volume.plane`; `_declaration` refuses a review with no reviewed mask |
| a reviewed binary segmentation (with or without its image) | the isolated 3D surface in physical millimetres, its voxel count and its volume in mm³ and mL, with the limitations stated on screen. The surface is drawn **smooth by default, as a display only**, with **Voxel faces** one click away; every number comes from the voxels | `tests/test_spatial_review.py::TheKitGeometry`; `tests/browser_spatial.cjs`; `tests/check_spatial_surface.cjs` |
| a segmentation plus reviewed sample positions | each sampled specimen placed at its voxel; the chosen specimen marked with a crosshair and its name in **all three body planes**, each plane lettered at its four edges from the file's own transform; obscured markers distinguished from visible ones; every specimen reachable from the list even when its marker is hidden or shares a voxel | `tests/browser_spatial.cjs`; `tests/browser_spatial_own_files.cjs` |
| their own files, stored any way round | the same review. A volume stored posterior-inferior-left is cut along the grid axis that really is each body plane, and LPS positions are shown as the RAS millimetres they are | `tests/browser_spatial_own_files.cjs` (116 checks, through the ordinary file picker); `tests/test_spatial_review.py::AFileStoredAnotherWayRoundIsReadTheSameWay` |
| …plus a Sample Map document | the evidence at each sampled point for one measurement at a time, traced to file, row, assay, revision and position source | `tests/test_spatial_review.py::TheEvidenceAtEachSample` (all 24 states) |
| …plus a second shortlist | which sampled locations gain and lose supporting evidence, with the target that caused each change named, the markers fixed in place, and the geometry untouched | `tests/browser_spatial.cjs` (the required S03/S04 swap); `tests/test_spatial_review.py` |
| observed follow-up results released by this workspace | the dated results grouped by time point with assay and source, **never drawn on the lesion** | `tests/test_spatial_review.py::TheTwoSeparatedModes`; `tests/browser_spatial_edges.cjs` |
| two dated scans of one lesion, each with its own reviewed segmentation | the two volumes measured separately, side by side, with the difference stated as a difference between two measurements | `spatial_case.beside`; `tests/test_spatial_review.py` |

Verified facts on the kit's own fixture, against the kit's independent reference and VTK 9.3.1:
83,110 selected voxels, 65.74130859375 mL, 32,988 exact voxel-face triangles, four specimens placed,
none held, none unmapped. `python -I tests/check_fixtures.py <checkout>` passes, exit 0, including
parity against this checkout.

A second synthetic case, SYNTH-417, is written by `tests/make_spatial_acceptance_case.py` with no Helios
code and a reference in physical millimetres worked out separately: a 96 × 70 × 40 grid of
0.8 × 1.2 × 2.0 mm voxels stored posterior-inferior-left (a mirrored grid), 10,781 selected voxels,
20.69952 mL, four components of 10,634, 144, 2 and 1 voxels, a bridge one voxel across, eight specimens
of which six are placed (two in one voxel), one held and one unmapped. The engine and the browser agree
with that reference on every count, coordinate, held reason and answer.

### The smooth display, and why it cannot be mistaken for a boundary

- It is a copy made for drawing. The engine's voxel-face surface, the voxel count, the volume and every
  site coordinate are untouched by it, and a test compares the source arrays byte for byte.
- It is labelled where it is drawn: the view's own title reads "Smooth · display only", and the line
  under it gives the largest distance any vertex was moved (0.706 mm on the example, 0.753 mm on
  SYNTH-417 — always under the smallest voxel edge) and sends the reader to the original slices.
- That distance is a display diagnostic. It is not an estimate of anatomical accuracy and says nothing
  about how well the segmentation follows the tissue.
- A link one voxel across was being drawn at about a third of its width (0.71 × 0.43 mm for a
  2.0 × 1.2 mm link). Corners of such links are now held in place, so a thin connection is not shown
  thinner than it was segmented. Single-voxel components are not moved at all.
- **Voxel faces** shows the boundary exactly as segmented. The markers, the ruler and the slices are
  the same in both modes; the browser test checks that no marker moves when the mode changes.
- Over 320,000 triangles the smooth copy is not built and the voxel faces are shown. If the engine has
  to pool voxels to draw a very large surface, the button reads **Reduced faces** and the title says so.
- No texture, vessel, spread, cell type or sampling location is drawn that was not in the files.

## 2. What it refuses, and why

Each of these is refused on its own grounds, with its own message, and tested with restated checksums so
the check is exercised rather than short-circuited by a byte mismatch.

| Input | Refused because |
|---|---|
| a mask whose transform mirrors left and right | it is a mirror image of the reviewed one; voxel data matching is not enough |
| a position table for another case, lesion, time point or frame | a sample from another one is not placed in this one |
| positions drawn on a different segmentation | a position belongs to the segmentation it was drawn on |
| a volume whose qform and sform disagree | Helios does not choose between two transforms |
| a volume with neither | there is no trustworthy transform to place anything with |
| centimetres, or any unit but millimetres | the table is not converted for the researcher |
| a coordinate that is blank, non-numeric, non-finite or absurd | a position is three numbers or it is not a position |
| one specimen with two positions | a specimen has one reviewed position in one frame |
| a 4D file, an unsupported datatype, a truncated file, an oversized file | named in the refusal, and checked **before** memory is allocated |
| a point outside the mask, or outside the frame | held for a reviewer; never shown as a confirmed intratumoral marker, and the specimens already accepted are untouched |
| a position whose unit or coordinate system is not stated | **held**, with its numbers kept exactly as written. Helios used to read a blank as millimetres in RAS; it no longer assumes either |
| a row with no coordinates at all | listed and held as "no position". A blank is never read as zero |
| a row with one coordinate missing | refused, naming the row and the coordinate |
| an invented site (`synthetic_landmark`) in files opened as research records | refused: an invented site is never shown as a recorded one |
| a ninth specimen | refused in words. This view takes at most eight specimens per case |
| a specimen with no coordinates | listed as **Unmapped**, in its own list, with its evidence still read |

A case is synthetic only when its own description file says `"origin": "synthetic"`. It then opens
labelled "Synthetic · your files"; without that word the files are research records.

**Recorded line segments are not a supported geometry.** A tracked biopsy core recorded as two endpoints
cannot be opened as a core: the position table takes one point per specimen. Nothing collapses a segment
to a point; a table with no `x`, `y`, `z` columns places nothing.

Limits enforced before allocation: 512 MB per file, 1 GB decompressed (incremental, with a hard
ceiling — no unbounded decompression), 268,435,456 voxels, 4,096 per dimension, 4,194,304 triangles.

**Not in this release, and said so in the product:** assisted or automatic segmentation of any kind,
DICOM series and DICOM SEG import, resampling, reorientation or registration of a supplied volume, and
mapping a point from one scan or time point onto another.

## 3. What the software will not do, as a matter of design

- It does not generate or recommend an injection point, access path, route, dose, administration
  schedule, vaccine formulation or clinical decision.
- It does not predict tumour shrinkage, tumour killing, probability of response or patient benefit from
  anatomy. Forecasting is disabled and stays disabled; `docs/spatial-analysis-plan.md` records what
  would have to be true before that question could even be asked.
- It does not interpolate between sampled points, draw a coverage heat map, or claim anything about
  tissue that was not sampled. Counts are of sampled specimens; the view says so in those words.
- It does not imply that the fraction of positive samples is the fraction of tumour volume affected.
- It does not place a result from blood or a lymph node on tumour tissue.
- It does not attribute a change between two scans to a treatment on the strength of when it happened.
- It does not animate the lesion. Nothing pulses or drifts, because movement would imply a biological
  process nobody observed.
- It does not train on a researcher's upload, and no ranking model is promoted from anything here.

## 4. What is not known, and what the software cannot tell you

- **Whether verified spatial evidence predicts anything.** Not measured. The study that would answer it
  is proposed in `docs/spatial-analysis-plan.md` and cannot be run on the data Helios can reach: an
  outcome row names the candidate and the *kind* of specimen, never *which* sampled specimen, so there
  is nothing to join a result to a place with. Five missing fields are listed there and on screen.
- **Whether a researcher entered the right point.** Spatial consistency cannot establish that. Helios
  checks that a position is in the frame, in the mask, in the right case, lesion and time point, and
  drawn on this segmentation. It cannot check that the needle went where the form says it did.
- **Whether the sampled points represent the lesion.** Four cores in a 66 mL lesion sample a vanishing
  fraction of it. Nothing in this view speaks for the rest, and the limits panel says so.
- **How this behaves on real clinical images.** Unknown. The fixtures are synthetic phantoms. Real
  volumes are larger, noisier, and arrive with headers these tests have not seen.
- **Whether researchers find it usable.** No usability study has been run.

## 5. Privacy, as implemented and as tested

Imaging stays on the machine. The page loads its engine and the verified manifest, then locks itself
with `connect-src 'none'` and proves the lock by making a request that must fail. After that no image
byte, header, case identifier, file name or measurement can leave: there is nowhere for it to go. The
browser suite checks that no request is made while a lesion is open, that no `.nii` file is ever
fetched, and that the whole workflow runs with the network switched off, using a marker specific to this
case. Voxels are dropped when the review is closed; the engine then holds none.

Raw scans are excluded from the routine export, which carries positions, measurements and source
references, not image data. On reopening a project, a record is restored only against an exact checksum
match of the file re-attached by the researcher.

This is an architecture, not a certification. Helios makes no claim of certified privacy or
anonymization, and a header can still identify a patient to anyone who has the file.

## 6. Measured performance

On this container (4 CPUs, 15.7 GB, software rendering, no graphics card), packaged build, kit fixture:
edit-to-paint p50 33.5 ms and p95 38.3 ms against the kit's target of under 100 ms at p95; the engine
itself answers in 2.4 ms at p50. Rotation runs at about 19–21 frames a second on a software rasterizer.
The spatial review costs ordinary Studio startup about 65 ms at p50 and 0.37 MB, measured with the two
builds interleaved.

Engine-side scaling on synthetic volumes, which are smoother than real anatomy and so understate surface
cost: at 28.3 M voxels, reading 560 ms, measuring 257 ms, surface 966 ms, peak resident memory 376 MB.
**None of this is a measurement of a real scan**, and the small phantom says nothing about one.
Full numbers, with repetitions and machine, in `docs/spatial-performance.md`.
