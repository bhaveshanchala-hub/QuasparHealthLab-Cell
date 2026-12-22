"""How the spatial engine scales with voxel count, measured rather than guessed.

    python -I tests/perf_spatial.py            # the shipped fixture, then three larger synthetic volumes

The browser harness (tests/perf_spatial.cjs) measures the packaged application on the small kit
fixture. This measures the engine itself on volumes large enough to say something about a real scan:
reading, measuring, slicing and building a surface at 0.9 M, 7.1 M, 14.2 M and 28.3 M voxels.

Every volume here is synthetic. The shapes are ellipsoids, which are smoother than a lesion and so
produce fewer surface triangles per voxel than real anatomy would; the reading and measuring times do
not depend on shape, but the surface time does. Nothing here is a measurement of a clinical scan.
"""
import gzip
import io
import os
import resource
import struct
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))

import numpy as np                                                  # noqa: E402
import spatial_volume as sv                                         # noqa: E402

FIX = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures", "spatial")


def header(shape, spacing):
    """A minimal NIfTI-1 header with an sform, written the way the fixtures are written."""
    head = bytearray(352)
    struct.pack_into("<i", head, 0, 348)
    struct.pack_into("<8h", head, 40, 3, shape[0], shape[1], shape[2], 1, 1, 1, 1)
    struct.pack_into("<h", head, 70, 2)                             # uint8
    struct.pack_into("<h", head, 72, 8)
    struct.pack_into("<8f", head, 76, 1.0, spacing[0], spacing[1], spacing[2], 0, 0, 0, 0)
    struct.pack_into("<f", head, 108, 352.0)
    struct.pack_into("<f", head, 112, 1.0)
    struct.pack_into("<B", head, 123, sv.MM)
    struct.pack_into("<h", head, 254, 1)                            # sform_code: scanner
    for row, axis in enumerate(range(3)):
        srow = [0.0, 0.0, 0.0, -spacing[axis] * shape[axis] / 2.0]
        srow[axis] = spacing[axis]
        struct.pack_into("<4f", head, 280 + row * 16, *srow)
    head[344:348] = b"n+1\0"
    return bytes(head)


def ellipsoid(shape, spacing):
    """A filled ellipsoid at about 40% of each half-extent, as a uint8 mask."""
    grids = np.ogrid[tuple(slice(0, n) for n in shape)]
    total = 0.0
    for axis, g in enumerate(grids):
        half = shape[axis] / 2.0
        total = total + ((g - half) / (0.8 * half)) ** 2
    return (total <= 1.0).astype(np.uint8)


def timed(label, work, runs=3):
    best, value = None, None
    for _ in range(runs):
        start = time.perf_counter()
        value = work()
        took = (time.perf_counter() - start) * 1000.0
        best = took if best is None else min(best, took)
    return {"what": label, "best_ms": round(best, 1)}, value


def peak_MB():
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 1)


def measure(name, data, voxels):
    out = {"volume": name, "voxels": voxels, "file_bytes": len(data)}
    read, mask = timed("read and validate", lambda: sv.read_volume(data, "mask", name + ".nii.gz"))
    out["read_ms"] = read["best_ms"]
    facts, _ = timed("measure", lambda: mask.label_facts(1), runs=3)
    out["measure_ms"] = facts["best_ms"]
    out["mL"] = mask.label_facts(1)["mL"]
    plane, _ = timed("one slice", lambda: mask.plane(2, mask.array.shape[2] // 2), runs=3)
    out["slice_ms"] = plane["best_ms"]
    surf, surface = timed("surface", lambda: mask.surface(1), runs=1)
    out["surface_ms"] = surf["best_ms"]
    out["triangles"] = surface["triangles"]
    out["surface_exact"] = surface["exact"]
    out["surface_bytes"] = len(surface["positions"]) + len(surface["normals"]) + len(surface["indices"])
    out["peak_rss_MB_after"] = peak_MB()
    mask.forget()
    return out


def main():
    report = {
     "machine": {"cpus": os.cpu_count(),
                 "numpy": np.__version__,
                 "python": sys.version.split()[0],
                 "peak_rss_MB_at_start": peak_MB()},
     "caveat": "Synthetic ellipsoids, smoother than a lesion, so fewer surface triangles per voxel "
               "than real anatomy. Read and measure times do not depend on shape; surface time does. "
               "None of these is a clinical scan.",
     "limits": dict(sv.LIMITS),
     "volumes": [],
    }

    with open(os.path.join(FIX, "SYNTH-mask.nii.gz"), "rb") as handle:
        kit = handle.read()
    report["volumes"].append(measure("SYNTH-mask (the kit fixture)", kit, 112 * 96 * 72))

    for shape, spacing in [((128, 128, 56), (1.5, 1.5, 3.0)),
                           ((256, 256, 108), (0.9, 0.9, 1.5)),
                           ((320, 320, 138), (0.7, 0.7, 1.2)),
                           ((448, 448, 141), (0.5, 0.5, 1.0))]:
        voxels = shape[0] * shape[1] * shape[2]
        body = ellipsoid(shape, spacing).transpose(2, 1, 0).tobytes()   # k-major, as NIfTI stores it
        raw = header(shape, spacing) + body
        buffer = io.BytesIO()
        with gzip.GzipFile(fileobj=buffer, mode="wb", compresslevel=6) as gz:
            gz.write(raw)
        name = "synthetic-%dx%dx%d" % shape
        report["volumes"].append(measure(name, buffer.getvalue(), voxels))
        del raw, body, buffer

    report["machine"]["peak_rss_MB_at_end"] = peak_MB()
    import json
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
