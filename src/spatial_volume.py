"""Reading a NIfTI-1 image and a reviewed binary segmentation, and measuring them in millimetres.

This module is a bounded reader for one declared profile, not a general medical-imaging library. It
decides nothing about evidence and nothing about a case: it reads a file, says what the file says, and
refuses the file when what it says is incomplete, ambiguous or outside the profile. Every refusal names
the reason in a sentence a researcher can act on, and no refusal rewrites, repairs or reinterprets the
input.

What this profile supports, exactly:

* NIfTI-1 single-file images: magic ``n+1\\0``, header 348 bytes, voxel data at ``vox_offset``, either
  byte order. Plain ``.nii`` and gzip-compressed ``.nii.gz``. The two-file ``ni1\\0`` form (.hdr/.img)
  is not supported, and neither is NIfTI-2, DICOM, DICOM SEG, NRRD or any assisted segmentation.
* Three spatial dimensions. ``dim[0]`` must be 3, or 4 with a single volume; any other fourth or fifth
  dimension is refused rather than silently reduced.
* Scalar voxel types: int8, uint8, int16, uint16, int32, uint32, float32, float64. Complex, RGB and
  vector types are refused.
* Spatial units: millimetres (``xyzt_units`` code 2). A file that does not state its units is refused,
  because a measurement in unknown units is not a measurement.
* Transforms: an affine from ``sform`` or from ``qform``. Which one was used is recorded, never chosen
  silently. If both are set and they disagree, the file is refused. If neither is set, the file is
  refused: the NIfTI "method 1" fallback puts the origin at the first voxel by convention, which is a
  guess about the patient, not a measurement of one.
* A segmentation must be an integer type holding one label and background, with identity scaling.

The volume of a segmentation is the number of selected voxels times the absolute determinant of the
affine's linear part, in cubic millimetres, converted to millilitres by dividing by 1000. It is computed
from the voxels as they arrived and never from anything that was drawn.
"""
import hashlib
import math
import struct
import zlib
from collections import OrderedDict

# The array library is imported on first use, not when this module loads. In the browser workspace the
# engine is imported before the array library has finished arriving, so an import at the top of the file
# would decide, once and for the whole session, that it is missing.
np = None


def _arrays():
    """The array library, or None. Resolved once, on the first volume anyone reads."""
    global np
    if np is None:
        try:
            import numpy
        except ImportError:             # pragma: no cover - the reader refuses to read volumes without it
            return None
        np = numpy
    return np

FORMAT = "helios-spatial-volume/1"
# Every limit this reader applies, in one place, so a refusal can quote the number it hit.
LIMITS = OrderedDict([
    ("file_bytes", 512 * 1024 * 1024),          # the compressed or plain file as it arrives
    ("decompressed_bytes", 1024 * 1024 * 1024),  # what a .nii.gz is allowed to become, checked while reading
    ("voxels", 256 * 1024 * 1024),               # i*j*k, checked from the header before anything is allocated
    ("dimension", 4096),                         # any single axis
    ("triangles", 4 * 1024 * 1024),              # a display surface, before any reduction
])
# NIfTI datatype code -> (numpy dtype character, bytes per voxel, integer?)
DATATYPES = OrderedDict([
    (2, ("u1", 1, True)), (4, ("i2", 2, True)), (8, ("i4", 4, True)), (16, ("f4", 4, False)),
    (64, ("f8", 8, False)), (256, ("i1", 1, True)), (512, ("u2", 2, True)), (768, ("u4", 4, True)),
])
UNSUPPORTED_TYPES = {32: "complex64", 128: "RGB24", 1536: "float128", 1792: "complex128",
                     2304: "RGBA32", 1024: "int64", 1280: "uint64"}
UNIT_NAMES = {0: "not stated", 1: "metres", 2: "millimetres", 3: "micrometres"}
MM = 2
ROLES = ("image", "mask")
# The two orientations a location table may be written in. A NIfTI transform is RAS by definition.
SYSTEMS = {"RAS": (1.0, 1.0, 1.0), "LPS": (-1.0, -1.0, 1.0)}
# What a researcher is told this reader accepts, in the words the view puts on screen. It is the module
# docstring in short form, kept here so the application never has to describe the profile from memory.
PROFILE = OrderedDict([
    ("id", FORMAT),
    ("reads", ["NIfTI-1 single-file images (magic n+1, header 348 bytes), either byte order",
               "plain .nii and gzip-compressed .nii.gz",
               "three spatial dimensions, or four with a single volume",
               "int8, uint8, int16, uint16, int32, uint32, float32, float64",
               "millimetres (xyzt_units code 2)",
               "a transform from sform or qform, recorded by name",
               "a segmentation that is an integer image with identity scaling and one label"]),
    ("refuses", ["the two-file ni1 form (.hdr/.img), NIfTI-2, DICOM, DICOM SEG and NRRD",
                 "complex, RGB and vector voxel types",
                 "a file that does not state its spatial units",
                 "a file whose sform and qform disagree, and a file that sets neither",
                 "a 4D or 5D file with more than one volume",
                 "a truncated file, a nonfinite voxel, or a file over the stated limits"]),
    ("not_in_this_release", ["assisted or automatic segmentation of any kind",
                             "DICOM series and DICOM SEG import",
                             "resampling, reorientation or registration of a supplied volume",
                             "mapping a point from one scan or time point onto another"]),
    ("measurement", "selected voxels x |det(linear part of the affine)|, in mm3, divided by 1000 for mL"),
])


class SpatialError(ValueError):
    """A file outside the supported profile, or a measurement the file cannot support."""


def digest(data):
    return hashlib.sha256(data).hexdigest()


def _gunzip(data, cap):
    """Decompress a gzip member with a hard ceiling, without trusting its own size field."""
    out, got = [], 0
    stream = zlib.decompressobj(31)
    view = memoryview(data)
    step = 1 << 20
    for at in range(0, len(view), step):
        chunk = stream.decompress(view[at:at + step], max(0, cap + 1 - got))
        got += len(chunk)
        out.append(chunk)
        if got > cap:
            raise SpatialError(f"This file expands to more than the {cap // (1024 * 1024)} MB this "
                               "reader will hold. Supply a smaller volume, or crop it before import.")
        while stream.unconsumed_tail:
            chunk = stream.decompress(stream.unconsumed_tail, max(0, cap + 1 - got))
            got += len(chunk)
            out.append(chunk)
            if got > cap:
                raise SpatialError(f"This file expands to more than the {cap // (1024 * 1024)} MB this "
                                   "reader will hold. Supply a smaller volume, or crop it before import.")
    return b"".join(out)


def _quaternion_affine(header, pixdim):
    """The qform affine, built the way the NIfTI-1 specification defines it."""
    b, c, d = header["quatern"]
    squared = 1.0 - (b * b + c * c + d * d)
    if squared < -1e-7:
        raise SpatialError("The rotation stored in this file is not a valid one "
                           "(its quaternion is longer than 1), so its qform transform cannot be used.")
    a = math.sqrt(max(0.0, squared))
    qfac = -1.0 if pixdim[0] < 0 else 1.0
    dx, dy, dz = pixdim[1], pixdim[2], pixdim[3] * qfac
    rotation = [
        [a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)],
        [2 * (b * c + a * d), a * a + c * c - b * b - d * d, 2 * (c * d - a * b)],
        [2 * (b * d - a * c), 2 * (c * d + a * b), a * a + d * d - c * c - b * b],
    ]
    scale = (dx, dy, dz)
    rows = [[rotation[r][col] * scale[col] for col in range(3)] + [header["qoffset"][r]] for r in range(3)]
    return rows + [[0.0, 0.0, 0.0, 1.0]]


def _close(one, other, tol=1e-4):
    return all(abs(a - b) <= tol * max(1.0, abs(a), abs(b))
               for ra, rb in zip(one, other) for a, b in zip(ra, rb))


def determinant(affine):
    (a, b, c, _), (d, e, f, _), (g, h, i, _) = affine[:3]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def _invert(affine):
    """The inverse of the 3x3 linear part with its translation, for world -> voxel."""
    det = determinant(affine)
    if abs(det) < 1e-12:
        raise SpatialError("The transform in this file collapses the image to a plane or a line "
                           "(its determinant is zero), so no position in it can be located.")
    (a, b, c, tx), (d, e, f, ty), (g, h, i, tz) = affine[:3]
    adj = [[(e * i - f * h), -(b * i - c * h), (b * f - c * e)],
           [-(d * i - f * g), (a * i - c * g), -(a * f - c * d)],
           [(d * h - e * g), -(a * h - b * g), (a * e - b * d)]]
    inv = [[adj[r][col] / det for col in range(3)] for r in range(3)]
    shift = [-sum(inv[r][col] * t for col, t in enumerate((tx, ty, tz))) for r in range(3)]
    return [inv[r] + [shift[r]] for r in range(3)] + [[0.0, 0.0, 0.0, 1.0]]


def _apply(matrix, point):
    return [sum(row[col] * value for col, value in enumerate(point)) + row[3] for row in matrix[:3]]


def _header(data, name):
    """Read and check the 348-byte header, in either byte order, before any voxel is touched."""
    if len(data) < 352:
        raise SpatialError(f"{name} is too short to be a NIfTI image: a header alone is 348 bytes.")
    order = None
    for candidate in ("<", ">"):
        if struct.unpack_from(candidate + "i", data, 0)[0] == 348:
            order = candidate
            break
    if order is None:
        raise SpatialError(f"{name} does not begin with a NIfTI-1 header. "
                           "This reader accepts single-file NIfTI-1 images (.nii and .nii.gz) only.")
    magic = bytes(data[344:348])
    if magic == b"ni1\0":
        raise SpatialError(f"{name} is the two-file NIfTI form, which keeps its voxels in a separate "
                           ".img file. Supply the single-file form (.nii or .nii.gz).")
    if magic != b"n+1\0":
        raise SpatialError(f"{name} is not a single-file NIfTI-1 image (its magic is {magic!r}). "
                           "NIfTI-2, DICOM, DICOM SEG and NRRD are not supported in this profile.")
    get = lambda offset, fmt: struct.unpack_from(order + fmt, data, offset)
    dim = get(40, "8h")
    head = {
        "order": "little" if order == "<" else "big",
        "dim": dim, "datatype": get(70, "h")[0], "bitpix": get(72, "h")[0], "pixdim": get(76, "8f"),
        "vox_offset": get(108, "f")[0], "scl_slope": get(112, "f")[0], "scl_inter": get(116, "f")[0],
        "xyzt_units": get(123, "B")[0], "qform_code": get(252, "h")[0], "sform_code": get(254, "h")[0],
        "quatern": get(256, "3f"), "qoffset": get(268, "3f"),
        "srow": [list(get(280 + 16 * r, "4f")) for r in range(3)],
        "intent_code": get(68, "h")[0], "descrip": bytes(data[148:228]).split(b"\0")[0],
    }
    if head["dim"][0] == 4 and dim[4] in (0, 1):
        head["dim"] = (3,) + tuple(dim[1:4]) + (1, 1, 1, 1)
    if head["dim"][0] != 3:
        raise SpatialError(f"{name} holds {head['dim'][0]} dimensions. This profile reads one three-"
                           "dimensional volume; a time series or a vector image must be split first.")
    shape = tuple(int(v) for v in head["dim"][1:4])
    if any(v < 1 for v in shape):
        raise SpatialError(f"{name} reports an empty axis ({'x'.join(str(v) for v in shape)}).")
    if any(v > LIMITS["dimension"] for v in shape):
        raise SpatialError(f"{name} has an axis longer than {LIMITS['dimension']} voxels "
                           f"({'x'.join(str(v) for v in shape)}).")
    if shape[0] * shape[1] * shape[2] > LIMITS["voxels"]:
        raise SpatialError(f"{name} holds more than {LIMITS['voxels']:,} voxels, more than this reader "
                           "will allocate.")
    head["shape"] = shape
    return head


def _affine_of(head, name):
    """Which transform to believe, said out loud. Never a silent choice between two."""
    from_s = [list(row) for row in head["srow"]] + [[0.0, 0.0, 0.0, 1.0]] if head["sform_code"] > 0 else None
    from_q = _quaternion_affine(head, head["pixdim"]) if head["qform_code"] > 0 else None
    if from_s and not all(all(math.isfinite(v) for v in row) for row in from_s):
        raise SpatialError(f"The sform transform in {name} holds a value that is not a finite number.")
    if from_q and not all(all(math.isfinite(v) for v in row) for row in from_q):
        raise SpatialError(f"The qform transform in {name} holds a value that is not a finite number.")
    if from_s and from_q:
        if not _close(from_s, from_q, 1e-3):
            raise SpatialError(
                f"{name} carries two transforms that disagree about where its voxels are. "
                "Helios will not choose between them. Export the image with one agreed transform, "
                "or say which of the two the reviewer accepts.")
        return from_s, "sform (qform agrees)"
    if from_s:
        return from_s, "sform"
    if from_q:
        return from_q, "qform"
    raise SpatialError(
        f"{name} states no spatial transform (both qform_code and sform_code are 0). Without one, a "
        "position in this image cannot be placed in physical space. Helios does not fall back to the "
        "voxel grid, because that would invent an origin for the patient.")


class Volume:
    """One read volume: what the header said, the voxels as they arrived, and the measurements they allow.

    The voxel array is kept as it came. Nothing here smooths, resamples, reflects or rescales it.
    """

    def __init__(self, name, role, head, affine, affine_source, array, sha256, file_bytes):
        self.name = name
        self.role = role
        self.head = head
        self.affine = affine
        self.affine_source = affine_source
        self.array = array                      # shape (ni, nj, nk), i fastest, exactly as stored
        self.sha256 = sha256
        self.file_bytes = file_bytes
        self._inverse = _invert(affine)

    # ------------------------------------------------------------------ what the file says about itself
    def facts(self):
        shape = self.head["shape"]
        spacing = [round(math.sqrt(sum(self.affine[r][c] ** 2 for r in range(3))), 10) for c in range(3)]
        return OrderedDict([
            ("format", FORMAT), ("name", self.name), ("role", self.role), ("sha256", self.sha256),
            ("file_bytes", self.file_bytes), ("byte_order", self.head["order"]),
            ("grid", list(shape)), ("voxel_count", shape[0] * shape[1] * shape[2]),
            ("datatype", DATATYPES[self.head["datatype"]][0]),
            ("spacing_mm", spacing), ("length_unit", "mm"),
            ("coordinate_system", "RAS"),
            ("affine", [list(row) for row in self.affine]), ("affine_source", self.affine_source),
            ("voxel_volume_mm3", round(abs(determinant(self.affine)), 10)),
            ("axis_directions", self.orientation()),
            ("tilt_deg", self.anatomy()["tilt_deg"]),
            ("view_grid_axes", [self.anatomy()["axes"][w][0] for w in range(3)]),
            ("left_right", f"moving along the first grid axis moves towards the patient's "
                           f"{DIRECTION_WORDS[self.orientation()[0]]}"),
            ("handedness", "right-handed" if determinant(self.affine) > 0 else "left-handed"),
            ("scaling", OrderedDict([("slope", self.head["scl_slope"]), ("intercept", self.head["scl_inter"])])),
        ])

    def orientation(self):
        """Which anatomical direction each grid axis increases towards, as the usual three letters.

        'RAS' means the first axis goes towards the patient's right, the second towards the front, the
        third towards the head. A file that has been flipped left to right reads 'LAS' here, which is
        what makes the mistake visible rather than invisible.
        """
        out = [None, None, None]
        for world, (grid, sign) in enumerate(self.anatomy()["axes"]):
            out[grid] = "RAS"[world] if sign > 0 else "LPI"[world]
        return "".join(out)

    def anatomy(self):
        """Which grid axis runs along each patient axis, which way, and how far the grid is tilted.

        ``axes`` has three entries, for right, anterior and superior in that order: the grid axis that
        lies closest to it, and +1 if a larger index moves that way or -1 if it moves the other way.
        The three are always different grid axes, including for a tilted acquisition, where taking each
        column's largest component on its own can name one patient axis twice. ``tilt_deg`` is the
        largest angle between a grid axis and the patient axis it was matched to: 0 for an axis-aligned
        file, and worth saying out loud when it is not, because the cross-sections are then cut along
        the grid and only approximately along the body.
        """
        columns = []
        for c in range(3):
            column = [self.affine[r][c] for r in range(3)]
            length = math.sqrt(sum(v * v for v in column)) or 1.0
            columns.append([v / length for v in column])
        best, chosen = -1.0, (0, 1, 2)
        for order in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            score = sum(abs(columns[order[w]][w]) for w in range(3))
            if score > best + 1e-12:
                best, chosen = score, order
        axes = [(chosen[w], 1 if columns[chosen[w]][w] >= 0 else -1) for w in range(3)]
        tilt = max(math.degrees(math.acos(min(1.0, abs(columns[chosen[w]][w])))) for w in range(3))
        return {"axes": axes, "tilt_deg": round(tilt, 4) + 0.0}

    # --------------------------------------------------------------------------------- coordinates
    def to_ras(self, ijk):
        """Voxel indices (zero-based, voxel centres) to physical millimetres."""
        out = _apply(self.affine, [float(v) for v in ijk])
        return [round(v, 10) + 0.0 for v in out]

    def to_ijk(self, xyz):
        """Physical millimetres to voxel indices: the exact position, the voxel it falls in, and whether
        that voxel is inside the grid at all. Nothing is snapped to the nearest voxel of interest."""
        exact = _apply(self._inverse, [float(v) for v in xyz])
        voxel = [int(math.floor(v + 0.5)) for v in exact]
        shape = self.head["shape"]
        inside = all(0 <= voxel[a] < shape[a] for a in range(3))
        return OrderedDict([("exact", [round(v, 10) + 0.0 for v in exact]), ("voxel", voxel),
                            ("in_frame", inside),
                            ("offset_mm", round(math.dist(self.to_ras(voxel), [float(v) for v in xyz]), 10)
                             if inside else None)])

    def value_at(self, voxel):
        i, j, k = voxel
        shape = self.head["shape"]
        if not (0 <= i < shape[0] and 0 <= j < shape[1] and 0 <= k < shape[2]):
            return None
        return self.array[i, j, k].item()

    # --------------------------------------------------------------------------------- measurements
    def labels(self):
        values = np.unique(self.array)
        return [int(v) for v in values if v != 0]

    def label_facts(self, label=1):
        """The measurement: counted voxels times the absolute determinant, in mm3 and mL.

        Computed on the stored grid. A display surface never enters this number.
        """
        selected = self.array == label
        count = int(selected.sum())
        if not count:
            raise SpatialError(f"No voxel in {self.name} carries label {label}. "
                               f"The labels it does carry are {self.labels() or 'none'}.")
        per_voxel = abs(determinant(self.affine))
        mm3 = count * per_voxel
        shape = self.head["shape"]
        spacing = [round(math.sqrt(sum(self.affine[r][c] ** 2 for r in range(3))), 10) for c in range(3)]
        where = np.nonzero(selected)
        box = [[int(where[a].min()), int(where[a].max())] for a in range(3)]
        centre = [float(where[a].mean()) for a in range(3)]
        return OrderedDict([
            ("label", label), ("voxels", count),
            ("mm3", round(mm3, 10) if mm3 % 1 else float(mm3)), ("mL", round(mm3 / 1000.0, 13)),
            ("voxel_volume_mm3", round(per_voxel, 10)),
            ("grid_extent_mm", [round(shape[a] * spacing[a], 10) for a in range(3)]),
            ("bounding_box_ijk", box),
            ("bounding_box_extent_mm", [round((box[a][1] - box[a][0] + 1) * spacing[a], 10) for a in range(3)]),
            ("centroid_ijk", [round(v, 6) for v in centre]),
            ("centroid_ras_mm", self.to_ras(centre)),
            ("how", "selected voxels x |det(linear part of the affine)|, in mm3, divided by 1000 for mL"),
        ])

    # --------------------------------------------------------------------------------- pictures
    def window(self, low=1.0, high=99.0):
        """The display range, from percentiles of the stored values. Display only; no measurement."""
        flat = self.array.reshape(-1)
        step = max(1, flat.size // 400000)
        sample = flat[::step].astype("f8")
        sample = sample[np.isfinite(sample)]
        if not sample.size:
            return [0.0, 1.0]
        lo, hi = (float(np.percentile(sample, low)), float(np.percentile(sample, high)))
        return [lo, hi if hi > lo else lo + 1.0]

    def plane(self, axis, index, window=None, label=None):
        """One cross-section as 8-bit grey, drawn the same way round whatever order the file is stored in.

        ``axis`` names the view, not a grid axis: 0 is sagittal, 1 coronal, 2 axial. Which grid axis is
        held fixed for it comes from the transform, so a sagittal acquisition's first grid axis is not
        called sagittal just because it is first. The picture is row-major with the first row at the
        TOP, and it is always laid out with the patient's right on the right of a coronal or axial
        view, anterior on the right of a sagittal view, and superior or anterior at the top. Where the
        stored order runs the other way the picture is turned to match, the turn is reported, and the
        four edges are named, so nothing has to be guessed about left and right.
        """
        shape = self.head["shape"]
        if axis not in (0, 1, 2):
            raise SpatialError("A cross-section is one of sagittal, coronal or axial.")
        found = self.anatomy()
        depth, depth_sign = found["axes"][axis]
        index = int(index)
        if not 0 <= index < shape[depth]:
            raise SpatialError(f"There is no slice {index} along that axis: {self.name} has "
                               f"{shape[depth]}.")
        across_world, up_world = ((1, 2), (0, 2), (0, 1))[axis]
        across, across_sign = found["axes"][across_world]
        up, up_sign = found["axes"][up_world]
        taken = [slice(None)] * 3
        taken[depth] = index
        face = self.array[tuple(taken)]
        if across > up:                     # the slice keeps the grid's own order; make it [across, up]
            face = face.T
        if across_sign < 0:
            face = face[::-1, :]
        if up_sign < 0:
            face = face[:, ::-1]
        # Picture space: across to the right, up the screen. The array is [across, up] from here on.
        if window == "mask":
            lo, hi = [0.0, 1.0]
            grey = np.where(face == (1 if label is None else label), 255, 0).astype("u1")
        else:
            if window == "full":
                values = self.array
                lo, hi = float(values.min()), float(values.max())
                hi = hi if hi > lo else lo + 1.0
            elif window in (None, "robust"):
                lo, hi = self.window()
            else:
                lo, hi = [float(v) for v in window]
            scaled = (face.astype("f4") - lo) * (255.0 / max(1e-9, hi - lo))
            grey = np.clip(scaled, 0, 255).astype("u1")
        picture = np.ascontiguousarray(grey.T[::-1])        # rows top-down, columns across
        centre = [0.0, 0.0, 0.0]
        centre[depth] = index
        names = ("x (right)", "y (anterior)", "z (superior)")
        plus, minus = "RAS", "LPI"
        return OrderedDict([
            ("axis", axis), ("plane", ("sagittal", "coronal", "axial")[axis]), ("index", index),
            ("grid_axis", int(depth)), ("index_letter", "ijk"[depth]),
            ("index_increases_towards", (plus if depth_sign > 0 else minus)[axis]),
            ("width", int(shape[across])), ("height", int(shape[up])),
            ("across_axis", names[across_world]), ("up_axis", names[up_world]),
            ("across_grid_axis", int(across)), ("up_grid_axis", int(up)),
            ("across_flipped", across_sign < 0), ("up_flipped", up_sign < 0),
            ("edges", OrderedDict([("left", minus[across_world]), ("right", plus[across_world]),
                                   ("top", plus[up_world]), ("bottom", minus[up_world])])),
            ("tilt_deg", found["tilt_deg"]),
            ("origin_ras_mm", self.to_ras(centre)),
            ("across_mm", round(math.sqrt(sum(self.affine[r][across] ** 2 for r in range(3))), 10)),
            ("up_mm", round(math.sqrt(sum(self.affine[r][up] ** 2 for r in range(3))), 10)),
            ("window", [lo, hi]),
            ("bytes", picture.tobytes()),
        ])

    def surface(self, label=1, cap=None):
        """The boundary of the selected voxels as triangles, in physical millimetres.

        Every triangle is a face of a voxel that carries the label and whose neighbour does not, so the
        surface is the segmentation itself: nothing is smoothed and no isosurface is interpolated. When
        the exact boundary would exceed the triangle cap the mask is pooled into whole blocks of voxels
        for display only; the reduction is reported so it can be stated on screen.
        """
        cap = cap or LIMITS["triangles"]
        mask = self.array == label
        if not mask.any():
            raise SpatialError(f"No voxel in {self.name} carries label {label}.")
        step, pooled = 1, mask
        while True:
            faces = _face_count(pooled)
            if faces * 2 <= cap or step >= 8:
                break
            step *= 2
            pooled = _pool(mask, step)
        quads = _faces(pooled)
        matrix = np.array(self.affine, dtype="f8")
        linear, offset = matrix[:3, :3], matrix[:3, 3]
        chunks, normals, counts = [], [], []
        # A block of voxels covers index space [b*step - 0.5, b*step + step - 0.5] on each axis. The
        # boundary face in direction (axis, sign) sits at one end of that span, and its four corners are
        # placed in millimetres by the same affine the measurements use.
        for (axis, sign), cells in quads.items():
            if cells is None:
                continue
            column = linear[:, axis]
            length = float(np.linalg.norm(column)) or 1.0
            normal = (sign * column / length)
            other = [a for a in (0, 1, 2) if a != axis]
            corners = np.empty((cells.shape[0], 4, 3), dtype="f8")
            for n, (du, dv) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))):
                point = np.empty_like(cells)
                point[:, axis] = cells[:, axis] * step - 0.5 + (step if sign > 0 else 0)
                point[:, other[0]] = cells[:, other[0]] * step - 0.5 + du * step
                point[:, other[1]] = cells[:, other[1]] * step - 0.5 + dv * step
                corners[:, n, :] = point @ linear.T + offset
            # Which way round the corners must be listed so that each triangle's own normal points
            # outwards. Worked out from the geometry, not assumed from the transform's handedness, so a
            # left-handed affine still renders outwards.
            first = corners[0]
            cross = np.cross(first[1] - first[0], first[2] - first[0])
            forwards = float(cross @ normal) > 0
            chunks.append(corners.reshape(-1, 3))
            normals.append(np.repeat(normal[None, :], cells.shape[0] * 4, axis=0))
            counts.append((cells.shape[0], forwards))
        points = np.concatenate(chunks) if chunks else np.zeros((0, 3))
        facing = np.concatenate(normals) if normals else np.zeros((0, 3))
        index = np.empty(sum(c * 6 for c, _ in counts), dtype="u4")
        at, base = 0, 0
        for count, forwards in counts:
            quad = np.arange(count, dtype="u4") * 4
            order = (0, 1, 2, 0, 2, 3) if forwards else (0, 2, 1, 0, 3, 2)
            index[at:at + count * 6] = (base + quad[:, None] + np.array(order, dtype="u4")).reshape(-1)
            at += count * 6
            base += count * 4
        low = points.min(axis=0) if points.size else np.zeros(3)
        high = points.max(axis=0) if points.size else np.ones(3)
        span = np.where(high > low, high - low, 1.0)
        # Positions travel as 16-bit steps of the mesh's own bounding box, which is how a renderer wants
        # them. The box is stated in millimetres so the page decodes to the same physical point, and no
        # measurement is read from either.
        quantised = np.clip(np.rint((points - low) / span * 65535.0), 0, 65535).astype("<u2")
        bytes_per_index = 2 if points.shape[0] <= 65536 else 4
        return OrderedDict([
            ("label", label), ("step", step), ("exact", step == 1),
            ("attribution", "voxel faces of the supplied segmentation, no smoothing" if step == 1 else
             f"voxel faces of the segmentation pooled {step}x{step}x{step} for display only; "
             "every measurement still comes from the original voxels"),
            ("vertices", int(points.shape[0])), ("triangles", int(index.size // 3)),
            ("bounds", [[round(float(v), 6) for v in low], [round(float(v), 6) for v in high]]),
            ("positions", quantised.tobytes()),
            ("normals", np.clip(np.rint(facing * 127.0), -127, 127).astype("i1").tobytes()),
            ("indices", index.astype("<u2" if bytes_per_index == 2 else "<u4").tobytes()),
            ("index_bytes", bytes_per_index),
        ])

    def forget(self):
        """Drop the voxels. Called when a review is closed, cleared or replaced."""
        self.array = None
        return True


DIRECTION_WORDS = {"R": "right", "L": "left", "A": "front", "P": "back", "S": "head", "I": "feet"}


def _faces_outwards(corners, normal):
    """True when corners 0,1,2 wind so that their cross product follows the outward normal."""
    a, b, c = corners[0], corners[1], corners[2]
    u = [b[i] - a[i] for i in range(3)]
    v = [c[i] - a[i] for i in range(3)]
    cross = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    return sum(cross[i] * normal[i] for i in range(3)) > 0


def _pool(mask, step):
    """Whole blocks of voxels, selected when any voxel in the block is. Display only."""
    shape = mask.shape
    pad = [(-shape[a]) % step for a in range(3)]
    if any(pad):
        mask = np.pad(mask, [(0, pad[a]) for a in range(3)])
    small = mask.reshape(mask.shape[0] // step, step, mask.shape[1] // step, step,
                         mask.shape[2] // step, step)
    return small.any(axis=(1, 3, 5))


def _face_count(mask):
    total = 0
    for axis in (0, 1, 2):
        shifted = np.zeros_like(mask)
        index = [slice(None)] * 3
        index[axis] = slice(1, None)
        other = [slice(None)] * 3
        other[axis] = slice(None, -1)
        shifted[tuple(other)] = mask[tuple(index)]
        total += int((mask & ~shifted).sum())
        shifted[:] = False
        shifted[tuple(index)] = mask[tuple(other)]
        total += int((mask & ~shifted).sum())
    return total


def _faces(mask):
    """Which voxel faces are on the boundary, per direction, as an (N, 3) array of block indices."""
    out = OrderedDict()
    for axis in (0, 1, 2):
        for sign in (1, -1):
            neighbour = np.zeros_like(mask)
            front = [slice(None)] * 3
            back = [slice(None)] * 3
            if sign > 0:
                front[axis] = slice(None, -1)
                back[axis] = slice(1, None)
            else:
                front[axis] = slice(1, None)
                back[axis] = slice(None, -1)
            neighbour[tuple(front)] = mask[tuple(back)]
            where = np.nonzero(mask & ~neighbour)
            out[(axis, sign)] = np.stack(where, axis=1).astype("f8") if where[0].size else None
    return out


def read_volume(data, role="image", name=None, limits=LIMITS, label=None):
    """Read one NIfTI-1 file into a Volume, or refuse it with a reason.

    ``role='mask'`` applies the extra rules a segmentation must satisfy: an integer type, identity
    scaling, and background plus at most one label.
    """
    if _arrays() is None:
        raise SpatialError("The array library this reader needs is not available in this process.")
    if role not in ROLES:
        raise SpatialError("A volume is read either as an image or as a segmentation.")
    name = name or ("segmentation" if role == "mask" else "image")
    if not isinstance(data, (bytes, bytearray, memoryview)):
        raise SpatialError(f"{name} did not arrive as bytes.")
    data = bytes(data)
    sha = digest(data)
    file_bytes = len(data)
    if file_bytes > limits["file_bytes"]:
        raise SpatialError(f"{name} is {file_bytes / 1e6:.0f} MB, over the "
                           f"{limits['file_bytes'] // (1024 * 1024)} MB this reader accepts.")
    if data[:2] == b"\x1f\x8b":
        data = _gunzip(data, limits["decompressed_bytes"])
    head = _header(data, name)
    code = head["datatype"]
    if code in UNSUPPORTED_TYPES:
        raise SpatialError(f"{name} stores {UNSUPPORTED_TYPES[code]} voxels, which this profile does "
                           "not read. Supported: int8, uint8, int16, uint16, int32, uint32, float32, "
                           "float64.")
    if code not in DATATYPES:
        raise SpatialError(f"{name} declares voxel type {code}, which is not a NIfTI-1 scalar type.")
    kind, width, integer = DATATYPES[code]
    if head["bitpix"] and head["bitpix"] != width * 8:
        raise SpatialError(f"{name} disagrees with itself about its voxel size "
                           f"({head['bitpix']} bits for a {width * 8}-bit type).")
    units = head["xyzt_units"] & 0x07
    if units != MM:
        raise SpatialError(
            f"{name} states its spatial units as {UNIT_NAMES.get(units, units)}. This profile measures "
            "in millimetres only, and will not guess: re-export the file in millimetres.")
    offset = int(head["vox_offset"]) if head["vox_offset"] >= 352 else 352
    shape = head["shape"]
    needed = shape[0] * shape[1] * shape[2] * width
    if len(data) - offset < needed:
        raise SpatialError(f"{name} is truncated: its header describes "
                           f"{'x'.join(str(v) for v in shape)} voxels of {width} bytes "
                           f"({needed:,} bytes) but only {max(0, len(data) - offset):,} bytes follow.")
    affine, source = _affine_of(head, name)
    slope, inter = head["scl_slope"], head["scl_inter"]
    if not (math.isfinite(slope) and math.isfinite(inter)):
        raise SpatialError(f"{name} carries a scaling factor that is not a finite number.")
    dtype = np.dtype(("<" if head["order"] == "little" else ">") + kind)
    flat = np.frombuffer(data, dtype=dtype, count=shape[0] * shape[1] * shape[2], offset=offset)
    array = np.ascontiguousarray(flat.reshape(shape[::-1]).T)    # i fastest in the file -> (i, j, k)
    if role == "mask":
        if not integer:
            raise SpatialError(f"{name} stores {kind} voxels. A segmentation must be an integer label "
                               "image, so that a label is a label and not a rounded number.")
        if (slope not in (0.0, 1.0)) or inter != 0.0:
            raise SpatialError(f"{name} carries a scaling factor (slope {slope}, intercept {inter}). "
                               "A segmentation must store its labels unscaled.")
        present = [int(v) for v in np.unique(array)]
        if present == [0] or not present:
            raise SpatialError(f"{name} selects no voxel at all: every voxel is background.")
        non_zero = [v for v in present if v != 0]
        if len(non_zero) > 1:
            raise SpatialError(f"{name} holds {len(non_zero)} labels ({', '.join(map(str, non_zero[:6]))}"
                               f"{'…' if len(non_zero) > 6 else ''}). This profile reads one reviewed "
                               "binary tumour segmentation; split a multi-label file first.")
        if any(v < 0 for v in non_zero):
            raise SpatialError(f"{name} holds a negative label ({min(non_zero)}).")
        if label is not None and label not in non_zero:
            raise SpatialError(f"{name} does not carry the reviewed label {label}; it carries "
                               f"{non_zero[0]}.")
    else:
        sample = array.reshape(-1)[::max(1, array.size // 200000)]
        if not integer and not np.isfinite(sample.astype("f8")).all():
            raise SpatialError(f"{name} holds values that are not finite numbers (NaN or infinity) "
                               "where an intensity is expected.")
    return Volume(name, role, head, affine, source, array, sha, file_bytes)


def same_frame(image, mask):
    """Whether an image and a segmentation describe the same voxels in the same place. Refuses, loudly,
    the one mistake that looks like nothing: a transform that has been reflected left to right."""
    if image.head["shape"] != mask.head["shape"]:
        return (f"The segmentation is {'x'.join(str(v) for v in mask.head['shape'])} voxels and the "
                f"image is {'x'.join(str(v) for v in image.head['shape'])}. Helios does not resample "
                "one onto the other: supply a segmentation on the image's own grid.")
    if _close(image.affine, mask.affine):
        return None
    flipped = [[-v if c == 0 else v for c, v in enumerate(row)] for row in mask.affine[:3]] + [mask.affine[3]]
    mirror = (determinant(image.affine) * determinant(mask.affine) < 0)
    if mirror:
        return ("The image and the segmentation disagree about which side of the body is the patient's "
                "left: their transforms are mirror images of one another. One of the two files has been "
                "flipped. Helios will not guess which, and will not read a left-right flip as agreement.")
    return ("The image and the segmentation carry different transforms, so the same voxel in the two "
            "files is at two different places. Supply a segmentation exported in the image's frame.")


def to_system(xyz, system):
    """A point written in RAS or LPS, returned in the RAS millimetres a NIfTI transform speaks."""
    if system not in SYSTEMS:
        raise SpatialError(f"'{system}' is not a coordinate system this profile reads. "
                           f"Write positions in {' or '.join(SYSTEMS)}.")
    return [round(sign * float(v), 10) + 0.0 for sign, v in zip(SYSTEMS[system], xyz)]
