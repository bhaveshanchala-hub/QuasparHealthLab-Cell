# Spatial review: measured performance

Everything below was measured on this machine, with these harnesses, on these volumes. Nothing is
estimated and nothing is extrapolated except where it says so.

```bash
python src/studio_bundle.py --serve 8951 --version check
```

```bash
NODE_PATH=<playwright> node tests/perf_spatial.cjs > perf.json
```

```bash
python -I tests/perf_spatial.py > engine.json
```

## The machine

4 CPUs (Intel Xeon @ 2.10 GHz), 15.7 GB RAM, Linux 6.18.44, one shared container.
Graphics: **software rendering (SwiftShader). There is no graphics card.** Every frame rate here is a
software rasterizer's; a researcher's laptop will do better.
Python 3.12.3, NumPy 1.26.4 on the desktop engine; Pyodide 0.27.7 with NumPy 2.0.2 in the browser.
The container runs other work, so figures taken minutes apart drift by 10–20%. Where a comparison
mattered, the two sides were interleaved rather than run one after the other.

## 1. What the spatial review costs a researcher who never opens it

Eight startups of each build, alternating between them so drift falls on both. "Before" is the branch
point `1c6e395`, served from a worktree, which has no spatial review at all.

| | requests | transferred | p50 | p95 | mean |
|---|---|---|---|---|---|
| before (`1c6e395`) | 15 | 9.64 MB | 2,837 ms | 3,027 ms | 2,826 ms |
| after (this branch) | 17 | 10.01 MB | 2,902 ms | 3,242 ms | 2,910 ms |

**+65 ms at p50, +0.37 MB, +2 requests.** The two extra files are `spatial.js` and `example.zip`.

This was not free by default. The example archive was first unpacked into the worker's filesystem at
startup for everybody, which cost **263 ms at p50**. It now travels in the verified manifest as before
but is unpacked the first time a lesion is asked for, which is the difference between the two numbers.

## 2. Opening a lesion (packaged build, kit fixture: 112 × 96 × 72, 83,110 selected voxels)

Three opens, each from a fresh page load. Times are from the click.

| | min | p50 | p95 |
|---|---|---|---|
| review open (geometry and evidence answered) | 1,113 ms | 2,868 ms | 3,139 ms |
| time to first slice | 2,947 ms | 3,175 ms | 3,341 ms |
| time to first usable surface (drawn and read back) | 3,371 ms | 3,662 ms | 3,816 ms |

The spread is machine load, not the fixture: the same harness measured 792 ms / 2,327 ms / 2,741 ms on a
quieter run. Treat the minima as the fixture's cost and the spread as this container's noise.

Surface built: 32,988 triangles, exact voxel faces, no reduction, 213 ms in the browser engine.

## 3. Edit to paint — the kit's stated target

Twenty-five target swaps, each timed from the call to the frame on screen (two animation frames after
the panel is written), on `peptide_ifn_gamma`.

| | p50 | p95 | max |
|---|---|---|---|
| before | 86.5 ms | 107.7 ms | — |
| **after** | **33.5 ms** | **38.3 ms** | 51.1 ms |

**Target: under 100 ms at p95 on this fixture. Met, with room.**

The engine was never the problem: the worker answers an evidence request in **2.4 ms at p50, 16.2 ms at
p95**. The rest was the browser redrawing all 32,988 triangles for a picture that had not changed. The
shortlist changes what the markers say, not where they are or what the surface looks like — the kit
requires precisely that the pins stay put — so the markers are now re-placed over the surface already on
screen.

## 4. Rotating, idling, memory

- **Rotation: 58–64 frames in 3.0 s, about 19–21 fps**, dragging continuously, on a software
  rasterizer with no GPU.
- **Idle: the viewer draws nothing.** It renders on demand and stops on `visibilitychange`. (The
  harness's own counter keeps a loop running to count frames; the viewer's does not.)
- **Page heap: 29.8 MB used while a lesion is open.** The engine, the Python runtime and the voxels
  live in the worker, whose WebAssembly heap is not visible from the page — section 5 covers those.
- **After closing: zero reviews open, and the engine holds no voxels.** Checked by asking the engine,
  not by watching the screen.

## 5. Engine scaling — because a phantom says nothing about a scan

Synthetic ellipsoids, built in the harness, measured in the desktop engine. **Ellipsoids are smoother
than a lesion, so they produce fewer surface triangles per voxel than real anatomy would.** Reading and
measuring do not depend on shape; surface time does. Best of three for read, measure and slice; one run
for surface.

| volume | voxels | read | measure | one slice | surface | triangles | peak RSS |
|---|---|---|---|---|---|---|---|
| kit fixture | 774 K | 8.6 ms | 3.5 ms | 15.2 ms | 28.9 ms | 32,988 | 48.5 MB |
| 128×128×56 | 918 K | 8.5 ms | 5.3 ms | 6.8 ms | 41.2 ms | 61,804 | 58.2 MB |
| 256×256×108 | 7.1 M | 149 ms | 70.5 ms | 9.5 ms | 255 ms | 243,004 | 142.8 MB |
| 320×320×138 | 14.1 M | 294 ms | 153 ms | 10.9 ms | 527 ms | 383,292 | 216.8 MB |
| 448×448×141 | 28.3 M | 560 ms | 257 ms | 10.9 ms | 966 ms | 657,364 | 375.7 MB |

Reading is linear at roughly 20 ns a voxel; measuring at about half that; a single slice is flat,
because it touches one plane. Peak resident memory grows at about 12 MB per million voxels.

A 512 × 512 × 300 chest volume is 78.6 M voxels — inside the 268 M ceiling, and on this curve about
1.6 s to read and 2.7 s to surface, with roughly 1 GB resident. **That is an extrapolation from
synthetic ellipsoids on this machine, not a measurement**, and real anatomy will produce more triangles
per voxel than an ellipsoid does.

## 6. Failures and skips, recorded honestly

- No failures in `tests/perf_spatial.cjs` or `tests/perf_spatial.py`.
- `performance.memory` is Chromium-only; the page-heap figures do not exist on other browsers.
- Frame rate on real graphics hardware was **not measured**: this container has none.
- Timings on a phone were **not measured**. The phone *layout* is tested (`tests/browser_spatial.cjs`,
  `tests/browser_spatial_edges.cjs` down to 390 px), the phone *performance* is not.
- Nothing here was measured on a clinical image, because none was used at any point.

## 7. The smooth display, like for like with the build before it

```bash
NODE_PATH=<playwright> PORT=8951 node tests/perf_spatial_surface.cjs > surface.json
```

The same script was run against the build before the smooth display (`81b46d0`, served from a second
checkout on another port) and against this one, twice each, interleaved: before, after, before, after.
Both are the built application in headless Chromium on the shipped example. Each cell is the median of
that run; the two runs are shown rather than averaged. **Rendering was software (SwiftShader) in every
run** — the harness reads the renderer name from the browser and records it.

| | before (`81b46d0`) | after |
|---|---|---|
| Ordinary startup to an engine that answers, 5 boots | 2,597 / 2,777 ms | 2,526 / 2,590 ms |
| Bytes fetched by ordinary startup, all files | 18,808,510 | 18,834,727 (**+26,217**) |
| …of which the page's own files (no Python runtime) | 1,898,289 | 1,924,506 |
| …of which `spatial.js` | 47,056 | 67,493 |
| Open the example: review answered | 715 / 714 ms | 733 / 743 ms |
| First slice on screen | 2,004 / 2,154 ms | 2,158 / 2,123 ms |
| First usable 3D surface on screen | 2,342 / 2,574 ms | 2,681 / 2,631 ms |
| Smooth display ready | — | 2,681 / 2,631 ms (the same frame) |
| Surface preparation inside that | 137 / 180 ms | 367 / 310 ms |
| Longest main-thread task while opening | 133 / 150 ms | 140 / 140 ms |
| Longest gap between frames while opening | 167 / 167 ms | 167 / 150 ms |
| Select a site → readout, three planes and source on screen, 24 picks, p50 / p95 | 135 / 146 and 128 / 154 ms | 99 / 113 and 91 / 117 ms |
| Change one target → painted, 40 edits, p50 / p95 | 33.2 / 38.2 and 33.3 / 35.1 ms | 33.4 / 35.5 and 33.3 / 34.4 ms |
| Dragging the camera, voxel faces | 25.6 / 26.7 fps, p95 frame 50 ms | 26.8 / 28.5 fps, p95 frame 50 ms |
| Dragging the camera, smooth | — | 26.5 / 27.6 fps, p95 frame 50 ms |
| Page heap with the review open | 29.6 / 29.1 MB | 28.6 / 28.4 MB |
| Page heap after closing it, reviews left open | 21.6 MB, 0 | 21.7 MB, 0 |

What that says, and only that:

- The smooth copy is built in a worker. It adds roughly 150–200 ms before the first surface is shown,
  because the surface is not shown until the copy exists; it adds no long task to the page.
- Ordinary startup pays 26 KB more and no measurable time. Nothing spatial runs until a review is opened.
- Selecting a site and editing a draft are not slower. Frame rate while dragging is unchanged, and it is
  a software rasterizer's frame rate.
- Peak memory here is the page's heap only. The voxels and the engine live in a worker whose memory the
  page cannot read; `tests/perf_spatial.py` covers the engine side and was not re-run for this change,
  which does not touch how volumes are read.

### Surfaces too large to smooth

Two synthetic lattices of separate 2-voxel cubes — the worst case for a surface, and nothing like
tissue — opened through the file picker:

| | 120³ grid, 92,192 voxels | 200³ grid, 1,099,008 voxels |
|---|---|---|
| Triangles the engine sent | 553,152, exact | 87,156, pooled 2×2×2 by the engine |
| What the view did | voxel faces; **Smooth** disabled | reduced faces; **Smooth** disabled |
| What it said | "Original voxel faces … exceeds the 320,000 triangle smoothing budget" | "Reduced voxel faces … pooled 2x2x2 for display only; every measurement still comes from the original voxels" |
| Voxel count shown vs the file | equal | equal |
| Open → drawn | 2.8 s | 1.3 s |
| Longest main-thread task | **634 ms** | 213 ms |
| Dragging the camera | **5.7 fps** | 22.8 fps |
| Page heap | 98 MB | 35 MB |

The first column is a real weakness: half a million triangles stall the page for 0.6 s on open and
turn at under 6 frames a second on a software rasterizer. It is correct and honestly labelled, and it
is slow. Whether a graphics card makes it comfortable was not measured.

### Not measured

- Any of this on graphics hardware, on a phone, or in a browser other than Chromium.
- Worker memory, from the page.
- A clinical image. None was used.
