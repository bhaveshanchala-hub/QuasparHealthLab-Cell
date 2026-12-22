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
| a reviewed binary segmentation (with or without its image) | the isolated 3D surface in physical millimetres, its voxel count and its volume in mm³ and mL, with the limitations stated on screen | `tests/test_spatial_review.py::TheKitGeometry`; `tests/browser_spatial.cjs` |
| a segmentation plus reviewed sample positions | each sampled specimen placed at its voxel, the slices centred on a chosen specimen, obscured markers distinguished from visible ones | `tests/browser_spatial.cjs` (4 markers, per-marker occlusion, three planes) |
| …plus a Sample Map document | the evidence at each sampled point for one measurement at a time, traced to file, row, assay, revision and position source | `tests/test_spatial_review.py::TheEvidenceAtEachSample` (all 24 states) |
| …plus a second shortlist | which sampled locations gain and lose supporting evidence, with the target that caused each change named, the markers fixed in place, and the geometry untouched | `tests/browser_spatial.cjs` (the required S03/S04 swap); `tests/test_spatial_review.py` |
| observed follow-up results released by this workspace | the dated results grouped by time point with assay and source, **never drawn on the lesion** | `tests/test_spatial_review.py::TheTwoSeparatedModes`; `tests/browser_spatial_edges.cjs` |
| two dated scans of one lesion, each with its own reviewed segmentation | the two volumes measured separately, side by side, with the difference stated as a difference between two measurements | `spatial_case.beside`; `tests/test_spatial_review.py` |

Verified facts on the kit's own fixture, against the kit's independent reference and VTK 9.3.1:
83,110 selected voxels, 65.74130859375 mL, 32,988 exact voxel-face triangles, four specimens placed,
none held, none unmapped. `python -I tests/check_fixtures.py <checkout>` passes, exit 0, including
parity against this checkout.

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
| a specimen with no coordinates | listed as **Unmapped**, in its own list, with its evidence still read |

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
