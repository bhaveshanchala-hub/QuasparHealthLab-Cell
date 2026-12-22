"""An invented case for the own-files acceptance test, and the physical-space answers it should give.

    python tests/make_spatial_acceptance_case.py <output directory>

Nothing here imports Helios. The files are written with ``struct`` and NumPy from shapes defined in
patient millimetres, and the reference beside them is worked out from those shapes and this file's own
arithmetic. The acceptance test hands the files to Studio through the ordinary file picker and compares
what the engine says with the reference, so the two can disagree and one of them has to be wrong.

SYNTH-417 is not a scan of anyone. It is deliberately unlike the example that ships with Studio:

* a sagittal acquisition, stored posterior-inferior-left (i runs front to back, j head to foot, k right to
  left), which is also a mirrored grid: the transform has a negative determinant;
* thick, unequal voxels of 0.8 x 1.2 x 2.0 mm on a 96 x 70 x 40 grid that is not centred on the origin;
* a transform stated twice, as an sform and as a qform that agree;
* positions written in LPS, the DICOM convention, rather than RAS;
* a lesion with a second lobe joined by a bridge one voxel across, a detached satellite, and two specks
  of one and two voxels.

Output: ``files/`` holds what a researcher would choose in the picker. ``reference/expected.json`` holds
the answers and is never given to the application.
"""
import gzip
import hashlib
import json
import struct
import sys
from pathlib import Path

import numpy as np

CASE, LESION, VISIT, FRAME = "SYNTH-417", "L02", "T3", "SYNTH-F17"
SHAPE = (96, 70, 40)
# Column n is where one step along grid axis n goes, in RAS millimetres.
STEP = np.array([[0.0, 0.0, -2.0],
                 [-0.8, 0.0, 0.0],
                 [0.0, -1.2, 0.0]])
ORIGIN = np.array([37.0, 41.6, 52.4])
AFFINE = np.eye(4)
AFFINE[:3, :3] = STEP
AFFINE[:3, 3] = ORIGIN
TARGETS = ["SYNTHETIC-K01", "SYNTHETIC-K02", "SYNTHETIC-K03", "SYNTHETIC-K04", "SYNTHETIC-K05"]
BASELINE = TARGETS[:3]
DRAFT = [TARGETS[0], TARGETS[1], TARGETS[4]]
FIELDS = ("gene_expressed", "displayed", "peptide_ifn_gamma")


def centres():
    """The RAS position of every voxel centre, as three arrays shaped like the grid."""
    i, j, k = np.meshgrid(*(np.arange(n, dtype="f8") for n in SHAPE), indexing="ij")
    return [STEP[r, 0] * i + STEP[r, 1] * j + STEP[r, 2] * k + ORIGIN[r] for r in range(3)]


def ellipsoid(x, y, z, centre, radii):
    return sum(((v - c) / r) ** 2 for v, c, r in zip((x, y, z), centre, radii)) <= 1.0


def to_voxel(ras):
    """Which voxel a point falls in, by this file's own inverse of the transform."""
    exact = np.linalg.solve(STEP, np.asarray(ras, dtype="f8") - ORIGIN)
    return exact, [int(np.floor(v + 0.5)) for v in exact]


def lesion():
    x, y, z = centres()
    main = ellipsoid(x, y, z, (-3.0, 4.0, 10.0), (17.0, 14.0, 19.0))
    # A shallow dent so that the outline is not a perfect ellipsoid from any side.
    main &= ~ellipsoid(x, y, z, (16.0, 18.0, 30.0), (9.0, 8.0, 9.0))
    lobe = ellipsoid(x, y, z, (-4.0, -24.0, 8.0), (7.0, 6.0, 8.0))
    satellite = ellipsoid(x, y, z, (14.0, 24.0, -16.0), (4.0, 3.6, 4.6))
    mask = main | lobe | satellite
    # The bridge: one voxel across, running front to back along grid axis i between the lobe and the
    # main mass. It is laid along a line of voxel centres and stops as soon as it touches both.
    _, start = to_voxel((-4.0, -24.0, 8.0))
    j, k = start[1], start[2]
    column = np.zeros(SHAPE, dtype=bool)
    lobe_i = np.nonzero(lobe[:, j, k])[0]
    main_i = np.nonzero(main[:, j, k])[0]
    assert lobe_i.size and main_i.size, "the bridge line misses one of the two bodies"
    low, high = sorted((int(main_i.max()), int(lobe_i.min())))
    assert high - low > 6, "the two bodies already touch, so there is nothing to bridge"
    column[low:high + 1, j, k] = True
    bridge = column & ~main & ~lobe
    mask |= bridge
    specks = np.zeros(SHAPE, dtype=bool)
    specks[8, 60, 34] = True
    specks[80, 6, 4] = True
    specks[81, 6, 4] = True
    assert not (specks & mask).any()
    mask |= specks
    return mask, {"main": main, "lobe": lobe, "satellite": satellite, "bridge": bridge, "specks": specks}


def components(mask):
    """Face-connected pieces and their sizes, by a flood fill written here rather than borrowed."""
    seen = np.zeros(mask.shape, dtype=bool)
    sizes = []
    for seed in zip(*np.nonzero(mask)):
        if seen[seed]:
            continue
        stack, size = [seed], 0
        seen[seed] = True
        while stack:
            i, j, k = stack.pop()
            size += 1
            for di, dj, dk in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
                n = (i + di, j + dj, k + dk)
                if all(0 <= n[a] < mask.shape[a] for a in range(3)) and mask[n] and not seen[n]:
                    seen[n] = True
                    stack.append(n)
        sizes.append(size)
    return sorted(sizes, reverse=True)


def open_faces(mask):
    """How many voxel faces look out of the lesion: the number of squares an exact surface must have."""
    padded = np.pad(mask, 1)
    return int(sum(np.count_nonzero(np.diff(padded.astype("i1"), axis=a)) for a in range(3)))


def runs(mask):
    out = []
    for j in range(mask.shape[1]):
        for k in range(mask.shape[2]):
            line = np.nonzero(mask[:, j, k])[0]
            if not line.size:
                continue
            breaks = np.nonzero(np.diff(line) > 1)[0]
            starts = [line[0]] + [line[b + 1] for b in breaks]
            ends = [line[b] for b in breaks] + [line[-1]]
            out.extend([j, k, int(a), int(b)] for a, b in zip(starts, ends))
    return out


def quaternion():
    """The qform that says the same thing as the sform: a proper rotation, with qfac carrying the mirror."""
    spacing = np.linalg.norm(STEP, axis=0)
    rotation = STEP / spacing
    qfac = 1.0
    if np.linalg.det(rotation) < 0:
        rotation = rotation.copy()
        rotation[:, 2] *= -1.0
        qfac = -1.0
    a = 0.5 * np.sqrt(max(0.0, 1.0 + rotation[0, 0] + rotation[1, 1] + rotation[2, 2]))
    assert a > 0.25, "this orientation needs the other branch of the quaternion formula"
    b = (rotation[2, 1] - rotation[1, 2]) / (4 * a)
    c = (rotation[0, 2] - rotation[2, 0]) / (4 * a)
    d = (rotation[1, 0] - rotation[0, 1]) / (4 * a)
    return spacing, qfac, (b, c, d)


def nifti(array, code, bits):
    """A NIfTI-1 single file, little-endian, with millimetres stated and both transforms set."""
    spacing, qfac, (b, c, d) = quaternion()
    head = bytearray(348)
    struct.pack_into("<i", head, 0, 348)
    struct.pack_into("<8h", head, 40, 3, *array.shape, 1, 1, 1, 1)
    struct.pack_into("<h", head, 70, code)
    struct.pack_into("<h", head, 72, bits)
    struct.pack_into("<8f", head, 76, qfac, *spacing, 0.0, 0.0, 0.0, 0.0)
    struct.pack_into("<f", head, 108, 352.0)            # vox_offset
    struct.pack_into("<f", head, 112, 1.0)              # scl_slope
    struct.pack_into("<f", head, 116, 0.0)              # scl_inter
    head[123] = 2                                        # xyzt_units: millimetres
    struct.pack_into("<2h", head, 252, 1, 1)            # qform_code, sform_code: scanner anatomical
    struct.pack_into("<3f", head, 256, b, c, d)
    struct.pack_into("<3f", head, 268, *ORIGIN)
    for row in range(3):
        struct.pack_into("<4f", head, 280 + 16 * row, *AFFINE[row])
    head[344:348] = b"n+1\0"
    return bytes(head) + b"\0\0\0\0" + array.astype(array.dtype.newbyteorder("<")).tobytes(order="F")


def squeeze(data):
    """gzip with no timestamp and no name in it, so the same input always gives the same file."""
    import io
    out = io.BytesIO()
    with gzip.GzipFile(fileobj=out, mode="wb", mtime=0, filename="") as stream:
        stream.write(data)
    return out.getvalue()


def image(mask):
    """An invented scalar picture: a darker field, a brighter lesion, texture that means nothing."""
    rng = np.random.default_rng(417)
    x, y, z = centres()
    field = 260.0 + 40.0 * np.sin(x / 13.0) * np.cos(y / 17.0) + 30.0 * np.cos(z / 11.0)
    field += rng.normal(0.0, 22.0, SHAPE)
    field[mask] += 310.0
    return np.clip(np.rint(field), 0, 2000).astype("<i2")


# name, RAS millimetres, kind, what should happen to it. Studio reads at most eight specimens for a case,
# so these eight are chosen to be awkward: a pair in one voxel, a neighbour a few millimetres away, one
# on the bridge, one in the detached satellite, one outside the segmentation, and one with no row at all.
SITES = [
    ("SYNTH-P01", (-9.0, 8.0, 16.4), "synthetic_landmark", "inside_mask"),
    # Two specimens recorded inside one voxel, a third of a millimetre apart.
    ("SYNTH-P02", (5.0, -1.6, 11.6), "synthetic_landmark", "inside_mask"),
    ("SYNTH-P03", (5.3, -1.4, 11.9), "synthetic_landmark", "inside_mask"),
    # And a third about two millimetres from them, in the next voxel.
    ("SYNTH-P04", (6.6, 0.0, 12.8), "synthetic_landmark", "inside_mask"),
    ("SYNTH-P05", None, "synthetic_landmark", "inside_mask"),        # set on the bridge below
    ("SYNTH-P06", (14.2, 23.8, -15.7), "synthetic_landmark", "inside_mask"),
    ("SYNTH-H01", (30.0, 30.0, 40.0), "synthetic_landmark", "outside_mask"),
]
UNMAPPED = ["SYNTH-U01"]


def evidence_rows():
    """Invented calls, made by a rule that has nothing to do with where a specimen is."""
    specimens = [s[0] for s in SITES] + UNMAPPED
    rows, table = [], {}
    for n, specimen in enumerate(specimens):
        for t, target in enumerate(TARGETS):
            cells = []
            for f in range(len(FIELDS)):
                pick = (3 * n + 5 * t + 4 * f + (n * t) % 4) % 7
                cells.append("yes" if pick == 0 else "" if pick == 5 else "no")
            rows.append([target, CASE, specimen] + cells)
            table[(specimen, target)] = cells
    return rows, table


def status(table, specimen, chosen, field):
    """The counting rule as it is written for researchers, applied to yes, no and blank only."""
    said = [table[(specimen, t)][field] for t in chosen]
    if "yes" in said:
        return "yes"
    if said and all(v == "no" for v in said):
        return "no"
    return "open"


def main(target):
    out = Path(target)
    files, ref = out / "files", out / "reference"
    files.mkdir(parents=True, exist_ok=True)
    ref.mkdir(parents=True, exist_ok=True)
    mask, parts = lesion()

    bridge_cells = np.argwhere(parts["bridge"])
    assert len(bridge_cells) >= 5, "the bridge is too short to be a bridge"
    assert len({(int(c[1]), int(c[2])) for c in bridge_cells}) == 1, "the bridge is more than one voxel across"
    middle = bridge_cells[len(bridge_cells) // 2]
    on_bridge = STEP @ middle.astype("f8") + ORIGIN

    mask_bytes = squeeze(nifti(mask.astype("u1"), 2, 8))
    image_bytes = squeeze(nifti(image(mask), 4, 16))
    (files / "ACC-mask.nii.gz").write_bytes(mask_bytes)
    (files / "ACC-image.nii.gz").write_bytes(image_bytes)
    mask_sha = hashlib.sha256(mask_bytes).hexdigest()

    lines = ["patient,specimen,lesion,time_point,frame,coordinate_system,unit,x,y,z,mask_sha256,location_kind"]
    sites = []
    for row, (name, ras, kind, expect) in enumerate(SITES, start=2):
        if name == "SYNTH-P05":
            ras = tuple(float(v) for v in on_bridge)
        unit = "" if expect == "convention_not_stated" else "mm"
        entry = {"specimen": name, "row": row, "kind": kind, "placement": expect}
        if ras is None:
            cells = ["", "", ""]
        else:
            lps = (-ras[0], -ras[1], ras[2])
            cells = [repr(round(float(v), 6)) for v in lps]
            entry["written_lps_mm"] = [round(float(v), 6) for v in lps]
            if expect in ("inside_mask", "outside_mask", "out_of_frame"):
                exact, voxel = to_voxel(ras)
                inside_frame = all(0 <= voxel[a] < SHAPE[a] for a in range(3))
                assert inside_frame == (expect != "out_of_frame"), name
                if inside_frame:
                    assert bool(mask[tuple(voxel)]) == (expect == "inside_mask"), (name, voxel)
                    entry["voxel"] = voxel
                    entry["offset_mm"] = float(np.linalg.norm(STEP @ (exact - np.array(voxel))))
                entry["ras_mm"] = [round(float(v), 6) for v in ras]
        sites.append(entry)
        lines.append(",".join([CASE, name, LESION, VISIT, FRAME, "LPS", unit] + cells + [mask_sha, kind]))
    by_name = {s["specimen"]: s for s in sites}
    assert by_name["SYNTH-P02"]["voxel"] == by_name["SYNTH-P03"]["voxel"], "the shared voxel is not shared"
    assert by_name["SYNTH-P04"]["voxel"] != by_name["SYNTH-P02"]["voxel"]
    assert parts["satellite"][tuple(by_name["SYNTH-P06"]["voxel"])]
    assert parts["bridge"][tuple(by_name["SYNTH-P05"]["voxel"])]
    sites_text = "\n".join(lines) + "\n"
    (files / "ACC-sites.csv").write_text(sites_text)

    rows, table = evidence_rows()
    evidence_text = "\n".join([",".join(("candidate_id", "patient", "specimen") + FIELDS)]
                              + [",".join(r) for r in rows]) + "\n"
    (files / "ACC-evidence.csv").write_text(evidence_text)

    declared = {
        "origin": "synthetic", "case": CASE, "lesion": LESION, "time_point": VISIT, "frame": FRAME,
        "synthetic_modality": "invented scalar intensity, no clinical units",
        "grid": list(SHAPE), "coordinate_system": "RAS", "length_unit": "mm",
        "sform": [[float(v) for v in r] for r in AFFINE],
        "files_sha256": {
            "ACC-mask.nii.gz": mask_sha,
            "ACC-image.nii.gz": hashlib.sha256(image_bytes).hexdigest(),
            "ACC-sites.csv": hashlib.sha256(sites_text.encode()).hexdigest(),
            "ACC-evidence.csv": hashlib.sha256(evidence_text.encode()).hexdigest(),
        },
        "surface_label": 1,
        "sample_source": "invented specimen-specific calls, no patient records",
    }
    (files / "ACC-case.json").write_text(json.dumps(declared, indent=2) + "\n")

    # The reference, in physical space. The box is of the voxels themselves, corners included.
    cells = np.argwhere(mask).astype("f8")
    corners = []
    for di in (-0.5, 0.5):
        for dj in (-0.5, 0.5):
            for dk in (-0.5, 0.5):
                corners.append((cells + (di, dj, dk)) @ STEP.T + ORIGIN)
    corners = np.concatenate(corners)
    voxel_mm3 = abs(float(np.linalg.det(STEP)))
    placed = [s["specimen"] for s in sites if s["placement"] == "inside_mask"]
    expected = {
        "what_this_is": "Answers for SYNTH-417 worked out without Helios. An invented case; not a patient.",
        "case": CASE, "lesion": LESION, "time_point": VISIT, "frame": FRAME,
        "grid": list(SHAPE), "spacing_mm": [float(v) for v in np.linalg.norm(STEP, axis=0)],
        "axis_directions": "PIL", "determinant_sign": -1,
        "affine": [[float(v) for v in r] for r in AFFINE],
        "voxels": int(mask.sum()), "voxel_mm3": voxel_mm3,
        "mm3": float(mask.sum() * voxel_mm3), "mL": float(mask.sum() * voxel_mm3 / 1000.0),
        "bounds_ras_mm": [[float(v) for v in corners.min(axis=0)], [float(v) for v in corners.max(axis=0)]],
        "components": components(mask), "open_faces": open_faces(mask),
        "parts": {name: int(part.sum()) for name, part in parts.items()},
        # Every selected voxel, as runs along the first grid axis: [j, k, first i, last i].
        "voxel_runs": runs(mask),
        "bridge_voxels": [[int(v) for v in c] for c in bridge_cells],
        "speck_voxels": [[int(v) for v in c] for c in np.argwhere(parts["specks"])],
        "sites": sites, "placed": placed,
        "held": {s["specimen"]: s["placement"] for s in sites if s["placement"] != "inside_mask"},
        "unmapped": UNMAPPED,
        "shared_voxel": {"voxel": by_name["SYNTH-P02"]["voxel"], "specimens": ["SYNTH-P02", "SYNTH-P03"]},
        "targets": TARGETS, "baseline": BASELINE, "draft": DRAFT, "fields": list(FIELDS),
        "status": {
            field: {side: {s: status(table, s, chosen, f) for s in [x[0] for x in SITES] + UNMAPPED}
                    for side, chosen in (("baseline", BASELINE), ("draft", DRAFT))}
            for f, field in enumerate(FIELDS)},
        "files_sha256": declared["files_sha256"],
    }
    (ref / "expected.json").write_text(json.dumps(expected, indent=2) + "\n")
    print(json.dumps({k: expected[k] for k in ("voxels", "mL", "components", "parts", "bounds_ras_mm")}))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
