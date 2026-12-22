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
