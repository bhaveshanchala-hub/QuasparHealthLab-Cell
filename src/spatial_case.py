"""A reviewed spatial record: one lesion, one time point, one frame, and the samples placed inside it.

What this module does is narrow on purpose. It checks that an image, a segmentation and a table of
sample positions really describe the same thing, places each sample on a voxel, and then asks the
existing Sample Map engine - not a copy of it - what the evidence at that sample says. It adds no
measurement of its own, interpolates nothing between samples, and says nothing about tissue that was
never sampled.

The rules it enforces, each of which has a test:

* The case, lesion, time point and frame on every row must be the ones the reviewer declared. A row for
  another case is refused by name, and nothing of the previously accepted record is touched.
* The position table must name the segmentation it was drawn on, by checksum. A table drawn on a
  different mask is refused even when both files are intact.
* A sample with no position is Unmapped. Its evidence is still read and still shown; only its place is
  unknown. No marker is invented for it, and it is never placed at the nearest voxel of interest.
* A sample that falls outside the frame, or inside the frame but outside the segmentation, is held for
  review and never shown as a confirmed intratumoural marker.
* Blood, lymph node and separate-lesion samples are not placed in this lesion, whatever they share with
  it. Another lesion needs its own reviewed geometry.
"""
import csv
import io
import json
import re
from collections import OrderedDict

import sample_map as smap
import spatial_volume as sv

FORMAT = "helios-spatial-case/1"
COLUMNS = ("patient", "specimen", "lesion", "time_point", "frame", "coordinate_system", "unit",
           "x", "y", "z", "mask_sha256", "location_kind")
REQUIRED = ("patient", "specimen", "x", "y", "z")
# Which kinds of sample may be placed inside this lesion's segmentation, and which may never be.
PLACEABLE = OrderedDict([
    ("synthetic_landmark", "an invented position in the synthetic example"),
    ("tissue_core", "a tissue core taken from this lesion"),
    ("tissue_region", "a region of this lesion"),
    ("surgical_specimen", "tissue taken from this lesion at surgery"),
])
ELSEWHERE = OrderedDict([
    ("blood", "a blood sample, which has no position inside a lesion"),
    ("lymph_node", "a lymph node, which is its own site and needs its own reviewed geometry"),
    ("other_lesion", "a different lesion, which needs its own reviewed image and segmentation"),
    ("metastasis", "a separate metastasis, which needs its own reviewed image and segmentation"),
    ("unknown_site", "a sample whose site is not stated"),
])
PLACEMENTS = OrderedDict([
    ("inside_mask", "Inside the reviewed segmentation"),
    ("outside_mask", "Inside the image, outside the segmentation - held for review"),
    ("out_of_frame", "Outside this image altogether - held for review"),
    ("convention_not_stated", "Unit or coordinate system not stated - held for review"),
    ("no_position", "No position recorded on this row - held for review"),
])
MAX_SAMPLES = 64
NUMBER = re.compile(r"^[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?$")


class SpatialRefused(ValueError):
    """An import that cannot be accepted, with the reason in the message."""


def _rows(text, name):
    try:
        reader = csv.DictReader(io.StringIO(text))
        header = reader.fieldnames or []
        rows = list(reader)
    except Exception:
        raise SpatialRefused(f"{name} could not be read as a table.")
    seen = [h for h in header if h]
    if len(seen) != len(set(seen)):
        dupes = sorted({h for h in seen if seen.count(h) > 1})
        raise SpatialRefused(f"{name} repeats the column heading {', '.join(dupes)}. "
                             "Helios will not guess which of two columns with one name to read.")
    missing = [c for c in REQUIRED if c not in header]
    if missing:
        raise SpatialRefused(f"{name} has no {', '.join(missing)} column. A position table needs "
                             f"{', '.join(COLUMNS)}.")
    if not rows:
        raise SpatialRefused(f"{name} holds no rows.")
    if len(rows) > MAX_SAMPLES:
        raise SpatialRefused(f"{name} holds {len(rows)} positions; this view takes at most {MAX_SAMPLES}.")
    return rows, header


def _number(value, field, specimen, line):
    text = (value or "").strip()
    if not text:
        raise SpatialRefused(f"Row {line} ({specimen}) has no {field} coordinate. A position is three "
                             "numbers or it is not a position; leave the sample unmapped instead.")
    if not NUMBER.match(text):
        raise SpatialRefused(f"Row {line} ({specimen}) gives {field} as '{text}', which is not a number.")
    number = float(text)
    if number != number or number in (float("inf"), float("-inf")):
        raise SpatialRefused(f"Row {line} ({specimen}) gives {field} as '{text}', which is not finite.")
    if abs(number) > 1e6:
        raise SpatialRefused(f"Row {line} ({specimen}) puts {field} at {number} mm, outside any "
                             "plausible frame.")
    return number


def read_locations(text, declared, mask, name="locations.csv"):
    """The position table, checked against what the reviewer declared and against the mask it names."""
    rows, _ = _rows(text, name)
    placed, held, seen = [], [], {}
    for index, row in enumerate(rows):
        line = index + 2
        specimen = (row.get("specimen") or "").strip()
        if not specimen:
            raise SpatialRefused(f"Row {line} of {name} names no specimen.")
        if specimen in seen:
            raise SpatialRefused(f"{name} lists {specimen} twice, on rows {seen[specimen]} and {line}. "
                                 "One specimen has one reviewed position in one frame.")
        seen[specimen] = line
        case = (row.get("patient") or "").strip()
        if case != declared["case"]:
            raise SpatialRefused(
                f"Row {line} of {name} is for case {case or '(blank)'}, and this review is for "
                f"{declared['case']}. Nothing of the accepted record has been changed. Import the "
                "positions for this case, or open the other case in its own review.")
        for field, key in (("lesion", "lesion"), ("time_point", "time_point"), ("frame", "frame")):
            value = (row.get(field) or "").strip()
            if declared.get(key) and value != declared[key]:
                raise SpatialRefused(
                    f"Row {line} of {name} says {field.replace('_', ' ')} {value or '(blank)'}, and this "
                    f"review is of {declared[key]}. A sample from another {field.replace('_', ' ')} is "
                    "not placed in this one.")
        unit = (row.get("unit") or "").strip()
        if unit and unit != "mm":
            raise SpatialRefused(f"Row {line} of {name} gives its position in {unit}. This profile reads "
                                 "millimetres; convert the table before importing it.")
        system = (row.get("coordinate_system") or "").strip().upper()
        if system and system not in sv.SYSTEMS:
            raise SpatialRefused(f"Row {line} of {name} is written in '{system}'. Positions are read in "
                                 f"{' or '.join(sv.SYSTEMS)}.")
        stated = (row.get("mask_sha256") or "").strip().lower()
        if stated and stated != mask.sha256:
            raise SpatialRefused(
                f"Row {line} of {name} was drawn on a different segmentation (it names "
                f"{stated[:12]}…, this one is {mask.sha256[:12]}…). Positions are not carried from one "
                "segmentation to another.")
        kind = (row.get("location_kind") or "").strip() or "unknown_site"
        if kind == "synthetic_landmark" and declared.get("origin") != "synthetic":
            raise SpatialRefused(
                f"Row {line} of {name} is an invented position (synthetic_landmark), and these files were "
                "opened as research records. An invented site is never shown as a recorded one. Open the "
                "case with a description that declares it synthetic, or correct the row.")
        cells = [(row.get(axis) or "").strip() for axis in ("x", "y", "z")]
        if kind in ELSEWHERE:
            # Blood, a node, another lesion: listed with its evidence, never placed in this one. Whatever
            # is written in its coordinate cells is not read, because it could only be a place somewhere
            # else.
            held.append(OrderedDict([
                ("specimen", specimen), ("line", line), ("file", name), ("location_kind", kind),
                ("placement", "not_in_this_lesion"),
                ("why", "This sample is " + ELSEWHERE[kind] + ". It is listed with its evidence and "
                        "is not placed inside this lesion."),
            ]))
            continue
        if not any(cells):
            # No position at all is an honest row: the specimen exists and where it came from was not
            # recorded. It is listed with its evidence and it is never a marker. A blank is not a zero.
            held.append(OrderedDict([
                ("specimen", specimen), ("line", line), ("file", name), ("location_kind", kind),
                ("placement", "no_position"),
                ("why", "This row records no position. The specimen is listed with its evidence and is "
                        "not placed; a blank coordinate is never read as zero."),
            ]))
            continue
        xyz = [_number(row.get(axis), axis, specimen, line) for axis in ("x", "y", "z")]
        if not unit or not system:
            # Three numbers without a stated unit or a stated axis convention could be millimetres in
            # RAS, or LPS, or voxel indices. Helios does not pick one: the numbers are kept exactly as
            # written and the row waits for a person, with nothing drawn for it.
            lacking = " or ".join(w for w, have in (("unit", unit), ("coordinate system", system)) if not have)
            held.append(OrderedDict([
                ("specimen", specimen), ("line", line), ("file", name), ("location_kind", kind),
                ("coordinate_system", system or None), ("unit", unit or None), ("given", xyz),
                ("placement", "convention_not_stated"),
                ("why", f"This row does not state its {lacking}, so its three numbers cannot be read as a "
                        "place in this image. It is held for review and nothing is assumed for it."),
            ]))
            continue
        record = OrderedDict([
            ("specimen", specimen), ("line", line), ("file", name), ("location_kind", kind),
            ("coordinate_system", system), ("given", xyz), ("ras_mm", sv.to_system(xyz, system)),
        ])
        if kind not in PLACEABLE:
            raise SpatialRefused(
                f"Row {line} of {name} describes its position as '{kind}', which this profile does not "
                f"know. Use one of {', '.join(PLACEABLE)} for a position inside this lesion, or one of "
                f"{', '.join(ELSEWHERE)} for a sample that is not in it.")
        found = mask.to_ijk(record["ras_mm"])
        record["voxel"] = found["voxel"]
        record["exact_ijk"] = found["exact"]
        record["offset_mm"] = found["offset_mm"]
        if not found["in_frame"]:
            record["placement"] = "out_of_frame"
            record["why"] = ("This position is outside the image it names, so it cannot be a marker in "
                             "it. It is held for review.")
            record.pop("voxel", None)
            held.append(record)
            continue
        inside = mask.value_at(found["voxel"]) == declared.get("surface_label", 1)
        record["placement"] = "inside_mask" if inside else "outside_mask"
        record["mask_value"] = mask.value_at(found["voxel"])
        if not inside:
            record["why"] = ("This position is inside the image but outside the reviewed segmentation, "
                             "so Helios does not show it as a confirmed intratumoural sample. It is held "
                             "for review, and it is not moved to the nearest selected voxel.")
            held.append(record)
            continue
        placed.append(record)
    return placed, held


def _declaration(declared, mask, image, files_seen):
    """The reviewer's statement about what these files are, checked against the files themselves."""
    for key in ("case", "frame"):
        if not str(declared.get(key) or "").strip():
            raise SpatialRefused(f"The review does not state its {key}. A spatial review is of one case "
                                 "in one frame of reference.")
    if declared.get("coordinate_system", "RAS").upper() != "RAS":
        raise SpatialRefused("A NIfTI transform places voxels in RAS millimetres. Declare RAS for the "
                            "image; a position table may still be written in LPS.")
    stated = {k: v.lower() for k, v in (declared.get("files_sha256") or {}).items()}
    for name, digest in files_seen.items():
        if name in stated and stated[name] != digest:
            raise SpatialRefused(
                f"{name} is not the file this review names: its checksum is {digest[:12]}…, and the "
                f"review names {stated[name][:12]}…. Nothing has been read from it.")
    label = declared.get("surface_label", 1)
    labels = mask.labels()
    if label not in labels:
        raise SpatialRefused(f"The review names label {label} as the tumour, and the segmentation "
                             f"carries {', '.join(map(str, labels)) or 'none'}.")
    if declared.get("grid") and list(declared["grid"]) != list(mask.head["shape"]):
        raise SpatialRefused(
            f"The review names a {'x'.join(str(v) for v in declared['grid'])} grid and the segmentation "
            f"is {'x'.join(str(v) for v in mask.head['shape'])}.")
    if image is not None:
        problem = sv.same_frame(image, mask)
        if problem:
            raise SpatialRefused(problem)
    if declared.get("sform"):
        stated_affine = [list(r) for r in declared["sform"]]
        if not sv._close(stated_affine, mask.affine):
            if sv.determinant(stated_affine) * sv.determinant(mask.affine) < 0:
                raise SpatialRefused(
                    "The segmentation disagrees with the review about which side of the body is the "
                    "patient's left: its transform is a mirror image of the reviewed one. Helios will "
                    "not read a left-right flip as agreement.")
            raise SpatialRefused(
                "The transform in the segmentation is not the one this review was written against. "
                "Helios will not read a file whose geometry has moved since it was reviewed.")
    return label


def _bytes_of(entry):
    if "bytes" in entry:
        return bytes(entry["bytes"])
    text = entry.get("text")
    if text is None:
        raise SpatialRefused(f"{entry.get('name', 'a file')} arrived empty.")
    return text.encode("utf-8")


STATED = ("case", "lesion", "time_point", "frame", "grid", "sform", "files_sha256", "surface_label")


def _stated(data):
    """What a description file says, reduced to the statements this view checks. Returns (dict, None) or
    (None, why it was not read). Nothing in it is trusted: every statement is checked against the files
    when the review is opened, and anything it says beyond these keys is left unread."""
    if len(data) > 256 * 1024:
        return None, "too large to be a description of one case"
    try:
        raw = json.loads(data.decode("utf-8"))
    except (UnicodeDecodeError, ValueError):
        return None, "not readable as a description (it is not valid JSON)"
    if not isinstance(raw, dict):
        return None, "not a description of a case"
    out = OrderedDict()
    for key in ("case", "lesion", "time_point", "frame"):
        if isinstance(raw.get(key), str) and raw[key].strip():
            out[key] = raw[key].strip()[:120]
    if isinstance(raw.get("grid"), list) and len(raw["grid"]) == 3 and all(
            isinstance(v, int) and not isinstance(v, bool) for v in raw["grid"]):
        out["grid"] = list(raw["grid"])
    rows = raw.get("sform")
    if (isinstance(rows, list) and len(rows) in (3, 4) and all(
            isinstance(r, list) and len(r) == 4 and all(
                isinstance(v, (int, float)) and not isinstance(v, bool) and v == v for v in r) for r in rows)):
        out["sform"] = [[float(v) for v in r] for r in rows]
    sums = raw.get("files_sha256")
    if isinstance(sums, dict):
        kept = OrderedDict((str(k), v.lower()) for k, v in sums.items()
                           if isinstance(v, str) and re.fullmatch(r"[0-9a-fA-F]{64}", v))
        if kept:
            out["files_sha256"] = kept
    if isinstance(raw.get("surface_label"), int) and not isinstance(raw.get("surface_label"), bool):
        out["surface_label"] = raw["surface_label"]
    # A description may say the case is invented. It cannot say anything else about where it came from:
    # without that one word the files are research records.
    if raw.get("origin") == "synthetic":
        out["origin"] = "synthetic"
    return out, None


def inspect(files):
    """What a set of dropped files looks like before anything is accepted: which role each one can play,
    and what is still missing. Reads headers only; no voxel is loaded and nothing is stored."""
    out, missing, declaration = [], [], None
    for entry in files:
        name = entry.get("name") or "file"
        data = _bytes_of(entry)
        role, detail = None, ""
        lowered = name.lower()
        if lowered.endswith((".nii", ".nii.gz")):
            try:
                volume = sv.read_volume(data, role="mask", name=name)
                role, detail = "segmentation", (f"{'x'.join(str(v) for v in volume.head['shape'])} voxels, "
                                                f"label {volume.labels()[0]}, {volume.orientation()}")
            except sv.SpatialError as mask_error:
                try:
                    volume = sv.read_volume(data, role="image", name=name)
                    role = "image"
                    detail = (f"{'x'.join(str(v) for v in volume.head['shape'])} voxels, "
                              f"{volume.facts()['datatype']}, {volume.orientation()}")
                except sv.SpatialError as image_error:
                    detail = str(image_error)
                else:
                    detail += f" · not read as a segmentation: {mask_error}"
        elif lowered.endswith(".csv"):
            head = data[:4096].decode("utf-8", "replace").splitlines()[:1]
            columns = [c.strip() for c in (head[0].split(",") if head else [])]
            if {"x", "y", "z"} <= set(columns):
                role, detail = "positions", f"{len(data.splitlines()) - 1} rows"
            elif "candidate_id" in columns:
                role, detail = "evidence", f"{len(data.splitlines()) - 1} rows"
            else:
                detail = "a table Helios does not recognise for this view"
        elif lowered.endswith(".json"):
            stated, problem = _stated(data)
            if problem:
                detail = problem
            elif declaration is not None:
                detail = "a second description. Only one is read; remove the one that does not belong."
            else:
                declaration = stated
                role = "declaration"
                detail = "; ".join(filter(None, [
                    f"case {stated['case']}" if stated.get("case") else "no case stated",
                    f"frame {stated['frame']}" if stated.get("frame") else "no frame stated",
                    "declares the case synthetic" if stated.get("origin") == "synthetic" else None,
                    f"checksums for {len(stated['files_sha256'])} files" if stated.get("files_sha256") else None]))
        out.append(OrderedDict([("name", name), ("bytes", len(data)), ("role", role), ("detail", detail),
                                ("sha256", sv.digest(data))]))
    # A description that names a file's checksum is checked against the file here, where the researcher
    # can see it, as well as when the review is opened.
    named = (declaration or {}).get("files_sha256") or {}
    for f in out:
        if f["name"] in named:
            f["matches_description"] = named[f["name"]] == f["sha256"]
    have = {f["role"] for f in out}
    if "segmentation" in have:
        # Why an image is not a segmentation is only worth saying when no segmentation was found.
        for f in out:
            if f["role"] == "image":
                f["detail"] = f["detail"].split(" · not read as a segmentation")[0]
    if "segmentation" not in have:
        missing.append("a reviewed binary tumour segmentation (.nii or .nii.gz)")
    if "evidence" not in have:
        missing.append("the Sample Map evidence table for this case")
    if "positions" not in have:
        missing.append("a table of sample positions (optional: without it every sample stays unmapped)")
    if "image" not in have:
        missing.append("the imaging volume the segmentation was drawn on (optional: without it the "
                       "surface is shown on its own, with no slices)")
    return OrderedDict([("files", out), ("missing", missing), ("declaration", declaration),
                        ("ready", "segmentation" in have and "evidence" in have)])


def open_review(files, declared, document=None):
    """Accept these files as one reviewed spatial record, or refuse them with a reason.

    Returns the record: the geometry facts, the placed samples, the held and unmapped ones, and the
    Sample Map document the evidence will be read from. The voxel arrays stay in the record in memory;
    nothing here writes them to disk.
    """
    named = {}
    for entry in files:
        name = entry.get("name") or "file"
        if name in named:
            raise SpatialRefused(f"Two files were supplied as {name}.")
        named[name] = _bytes_of(entry)
    digests = {name: sv.digest(data) for name, data in named.items()}
    volumes = {name: data for name, data in named.items() if name.lower().endswith((".nii", ".nii.gz"))}
    tables = {name: data for name, data in named.items() if name.lower().endswith(".csv")}
    if not volumes:
        raise SpatialRefused("No NIfTI file was supplied. A spatial review needs at least a reviewed "
                             "binary tumour segmentation.")
    mask_name = declared.get("mask_file")
    if not mask_name:
        candidates = [n for n in volumes if "mask" in n.lower() or "seg" in n.lower() or "label" in n.lower()]
        if len(candidates) == 1:
            mask_name = candidates[0]
        elif len(volumes) == 1:
            mask_name = next(iter(volumes))
        else:
            raise SpatialRefused("Say which of these NIfTI files is the reviewed segmentation. Helios "
                                 "does not choose between them by name.")
    mask = sv.read_volume(volumes[mask_name], role="mask", name=mask_name,
                          label=declared.get("surface_label", 1))
    image = None
    others = [n for n in volumes if n != mask_name]
    if len(others) > 1:
        raise SpatialRefused("More than one imaging volume was supplied. A review is of one image.")
    if others:
        image = sv.read_volume(volumes[others[0]], role="image", name=others[0])
    label = _declaration(declared, mask, image, digests)

    evidence_name = next((n for n in tables if "candidate_id" in tables[n][:4096].decode("utf-8", "replace")
                          .splitlines()[0]), None)
    if document is None:
        # Nothing in the workspace to read from, so the evidence must arrive with the files. In the
        # application the document comes from the Sample Map the researcher already reviewed, and this
        # branch is the standalone and example path.
        if evidence_name is None:
            raise SpatialRefused("No Sample Map evidence table was supplied, so there is nothing to show "
                                 "at the samples. A table of candidate calls per specimen is required.")
        parsed = smap.parse_files([{"name": evidence_name,
                                    "text": tables[evidence_name].decode("utf-8", "replace")}])
        document = smap._document(declared.get("map_id") or "SPATIAL-" + declared["case"], "csv", parsed)
    elif evidence_name is not None:
        raise SpatialRefused("This review already reads the Sample Map you reviewed in this workspace. "
                             "Remove the evidence table: Helios will not read the same measurements from "
                             "two places at once.")
    if document["rule"]["id"] != smap.RULE_ID:
        raise SpatialRefused("The evidence engine in this build applies a different counting rule than "
                             "the one this review names.")

    position_name = next((n for n in tables if n != evidence_name and
                          {"x", "y", "z"} <= set(c.strip() for c in
                                                 tables[n][:4096].decode("utf-8", "replace")
                                                 .splitlines()[0].split(","))), None)
    placed, held = ([], [])
    if position_name:
        placed, held = read_locations(tables[position_name].decode("utf-8", "replace"), declared, mask,
                                      position_name)
    known = set(document["samples"])
    for record in placed + held:
        if record["specimen"] not in known:
            raise SpatialRefused(
                f"{record['specimen']} has a position but no evidence row in "
                f"{evidence_name or 'the reviewed Sample Map'}. A marker is never shown for a specimen "
                "whose results are not in the reviewed evidence.")
    ordered = [r for s in document["samples"] for r in placed if r["specimen"] == s]
    held_ordered = [r for s in document["samples"] for r in held if r["specimen"] == s]
    unmapped = [OrderedDict([("specimen", s), ("why", "No position was supplied for this specimen in "
                                                      "this frame. Its evidence is shown here; its place "
                                                      "in the lesion is unknown.")])
                for s in document["samples"]
                if s not in {r["specimen"] for r in placed + held}]
    facts = mask.label_facts(label)
    overlaps = OrderedDict()
    for record in ordered:
        overlaps.setdefault(tuple(record["voxel"]), []).append(record["specimen"])
    return OrderedDict([
        ("format", FORMAT),
        ("case", declared["case"]), ("lesion", declared.get("lesion")),
        ("time_point", declared.get("time_point")), ("frame", declared["frame"]),
        ("origin", declared.get("origin", "research")),
        ("label", label),
        ("geometry", facts),
        ("mask", mask.facts()), ("image", image.facts() if image is not None else None),
        ("files", [OrderedDict([("name", n), ("sha256", digests[n]), ("bytes", len(named[n]))])
                   for n in sorted(named)]),
        ("samples", ordered), ("held", held_ordered), ("unmapped", unmapped),
        ("shared_voxels", [OrderedDict([("voxel", list(v)), ("specimens", s)])
                           for v, s in overlaps.items() if len(s) > 1]),
        ("document", document),
        ("evidence_from", "supplied_table" if evidence_name else "sample_map"),
        ("volumes", OrderedDict([("mask", mask), ("image", image)])),
        ("rule", smap.RULE_ID), ("rule_text", smap.RULE_TEXT),
        ("measurements", [OrderedDict([("field", f), ("title", t)])
                          for f, t in zip(smap.FIELDS, smap.TITLES)]),
    ])


def evidence(review, baseline, draft, measurement):
    """What the chosen targets say at each sample, read through the Sample Map engine itself.

    One measurement at a time. The geometry is repeated unchanged so that a caller can prove a draft
    changed the evidence and not the lesion.
    """
    if measurement not in smap.FIELDS:
        raise SpatialRefused(f"'{measurement}' is not one of the measurements this evidence holds "
                             f"({', '.join(smap.FIELDS)}).")
    index = smap.FIELDS.index(measurement)
    document = review["document"]
    rows = smap.review(document, list(baseline or []), list(draft or []), index)
    at = {row["specimen"]: row for row in rows}
    place = {r["specimen"]: r for r in review["samples"]}
    held = {r["specimen"]: r for r in review["held"]}

    def joined(specimen, extra):
        row = at[specimen]
        out = OrderedDict([("specimen", specimen), ("baseline", row["baseline"]), ("draft", row["draft"])])
        out.update(extra)
        return out

    samples = []
    for record in review["samples"]:
        samples.append(joined(record["specimen"], OrderedDict([
            ("voxel", record["voxel"]), ("ras_mm", record["ras_mm"]),
            ("placement", record["placement"]), ("location_source",
                                                 OrderedDict([("file", record["file"]),
                                                              ("row", record["line"]),
                                                              ("coordinate_system",
                                                               record["coordinate_system"])])),
        ])))
    review_needed = [joined(s, OrderedDict([("placement", held[s]["placement"]), ("why", held[s]["why"]),
                                            ("location_source",
                                             OrderedDict([("file", held[s]["file"]),
                                                          ("row", held[s]["line"])]))]))
                     for s in held]
    unmapped = [joined(r["specimen"], OrderedDict([("placement", "unmapped"), ("why", r["why"])]))
                for r in review["unmapped"]]
    counts = OrderedDict()
    for side in ("baseline", "draft"):
        states = [row[side]["status"] for row in samples]
        counts[side] = OrderedDict([
            ("mapped", len(samples)),
            ("positive", states.count("yes")), ("negative", states.count("no")),
            ("unresolved", states.count("open")), ("empty", states.count("empty")),
            ("held_for_review", len(review_needed)), ("unmapped", len(unmapped)),
            ("of", f"{len(samples)} of {len(document['samples'])} sampled specimens have a reviewed "
                   f"position in this frame"),
        ])
    # Two different things can happen to a specimen when a target is swapped, and they are kept apart
    # because they mean different things to a researcher. Its answer can change, which is what the review
    # is for. Or its answer can stay the same while the targets supporting it change, which is worth
    # saying plainly rather than reporting as a change of evidence.
    moved, resupported = [], []
    for row in samples + review_needed + unmapped:
        gained = [t for t in row["draft"]["positives"] if t not in row["baseline"]["positives"]]
        lost = [t for t in row["baseline"]["positives"] if t not in row["draft"]["positives"]]
        if not gained and not lost and row["baseline"]["status"] == row["draft"]["status"]:
            continue
        entry = OrderedDict([
            ("specimen", row["specimen"]),
            ("from", row["baseline"]["status"]), ("to", row["draft"]["status"]),
            ("status_changed", row["baseline"]["status"] != row["draft"]["status"]),
            ("gained", gained), ("lost", lost),
        ])
        (moved if entry["status_changed"] else resupported).append(entry)
    changed = moved
    return OrderedDict([
        ("measurement", measurement), ("title", smap.TITLES[index]),
        ("baseline", list(baseline or [])), ("draft", list(draft or [])),
        ("geometry", review["geometry"]),
        ("samples", samples), ("held", review_needed), ("unmapped", unmapped),
        ("counts", counts), ("changed", changed), ("resupported", resupported),
        ("rule", smap.RULE_ID),
        ("limits", ["Counts refer to sampled specimens only, never to a share of the lesion's volume.",
                    "Nothing is inferred for tissue that was not sampled.",
                    "A selection in a draft is a choice of targets to review, not a biological result.",
                    "A specimen listed as newly supported by a different target has not changed its "
                    "answer: the same observation is now credited to another target in the draft."]),
    ])


def sources(review, specimen, measurement):
    """Every source row behind one sample's answer for one measurement: the target, the state it is in,
    the file and row it came from, and why that state counts or does not."""
    if measurement not in smap.FIELDS:
        raise SpatialRefused(f"'{measurement}' is not a measurement this evidence holds.")
    index = smap.FIELDS.index(measurement)
    document = review["document"]
    if specimen not in document["samples"]:
        raise SpatialRefused(f"{specimen} is not a specimen in this evidence.")
    at = document["samples"].index(specimen)
    out = []
    for entry in document["targets"]:
        target = entry["id"]
        state = smap.cell_state(document, target, at, index)
        out.append(OrderedDict([
            ("target", target), ("label", smap.short(target)), ("identity", entry.get("identity")),
            ("state", state), ("state_label", smap.STATES[state]),
            ("counts", state in ("yes", "no")),
            ("why", smap.WHY.get(state, "")),
            ("source", smap._origin(document, target, at, index)),
        ]))
    return OrderedDict([("specimen", specimen), ("measurement", measurement),
                        ("title", smap.TITLES[index]), ("targets", out),
                        ("revision", smap.revision_of(document)), ("digest", document["digest"])])


# ------------------------------------------------------------------ observed follow-up results
#
# The second of the two modes, and the one that has to be most careful. Comparing drafts asks what the
# evidence already in hand says about two selections. Replaying observed results asks what actually
# happened to a patient, which is a different kind of claim and is held to a different standard here.
#
# The standard: an observed result is shown only when the researcher has released it through the
# existing locked outcome workflow, with its date, its assay and where it came from. It is never drawn
# on the lesion, because an outcome row records which candidate was assayed and what sort of specimen it
# came from, and not which of this case's sampled specimens it came from. Without that identity there is
# no honest way to place it, and guessing would put a measurement in a place nobody measured.
MISSING_TO_PLACE = (
    "specimen_id: which sampled specimen the assayed material came from, written the way the Sample Map "
    "and the position table write it",
    "lesion_id: which lesion that specimen came from, for a patient with more than one",
    "frame: the imaging frame the specimen's position was reviewed in",
    "scan_time_point: the dated imaging time point the specimen belongs to, so a result is not carried "
    "across scans",
    "collected: the date the material was taken, separately from the date it was assayed",
)
REPLAY_LIMITS = (
    "An observed result is shown where it was recorded, not where it might have come from. None of "
    "these results is placed on the lesion.",
    "A result from blood or a lymph node is a result from blood or a lymph node. It is not evidence "
    "about tumour tissue and is never shown as such.",
    "Timing is not attribution. A change seen after a treatment was given is not, on that ground, a "
    "change caused by it.",
    "Nothing here is a prediction. Helios does not forecast shrinkage, response or benefit from "
    "anatomy, and does not produce an injection point, route, dose, schedule or formulation.",
)
NOTHING_YET = "No follow-up results available."


def follow_up(review, released):
    """What a researcher's released observations say, grouped by time point and kept off the lesion.

    ``released`` is whatever the workspace found for this case through the locked outcome workflow, or
    None. This function does not read files, does not look up a case, and cannot open a result that the
    workflow has not released.
    """
    out = OrderedDict([
        ("format", FORMAT), ("mode", "replay"),
        ("case", review["case"]), ("lesion", review["lesion"]), ("frame", review["frame"]),
        ("scan_time_point", review["time_point"]),
        ("available", False), ("why", NOTHING_YET), ("study", None),
        ("time_points", []), ("rows", []), ("counts", OrderedDict()),
        ("placed_on_the_lesion", []),
        ("missing_to_place", list(MISSING_TO_PLACE)),
        ("limits", list(REPLAY_LIMITS)),
    ])
    if not released or not released.get("outcomes"):
        if released and released.get("why"):
            out["why"] = released["why"]
        return out
    record = released["outcomes"]
    rows = []
    for row in record.get("records") or []:
        rows.append(OrderedDict([
            ("candidate", row.get("candidate_id")),
            ("tested", bool(row.get("tested"))),
            ("call", row.get("call")),
            ("time_point", row.get("time_point") or "not_stated"),
            ("specimen_source", row.get("specimen_source") or "not_stated"),
            ("assay", row.get("assay")), ("assay_definition", row.get("assay_definition")),
            ("quality_flag", row.get("quality_flag")),
            ("prior_exposure", row.get("prior_exposure")),
            ("provenance", row.get("provenance")), ("note", row.get("note")),
            ("placed", False),
            ("why_not_placed", "This result names the kind of specimen it came from, not which of this "
                               "case's sampled specimens. It is shown where it was recorded."),
        ]))
    order = {name: n for n, name in enumerate(("baseline", "on_treatment", "follow_up", "not_stated"))}
    rows.sort(key=lambda r: (order.get(r["time_point"], 9), str(r["candidate"])))
    grouped = OrderedDict()
    for row in rows:
        grouped.setdefault(row["time_point"], []).append(row)
    counts = OrderedDict([("rows", len(rows)), ("tested", sum(1 for r in rows if r["tested"]))])
    for name in ("tumor", "blood", "lymph_node", "other", "not_stated"):
        counts[name] = sum(1 for r in rows if r["tested"] and r["specimen_source"] == name)
    out["available"] = True
    out["why"] = None
    out["study"] = OrderedDict([
        ("key", released.get("key")), ("revision", released.get("revision")),
        ("released", record.get("read") or record.get("imported") or record.get("accepted")),
        ("version", record.get("version")), ("reason", record.get("reason")),
        ("content_sha256", record.get("content_sha256")),
        ("kind", released.get("kind") or "outcome_release"),
    ])
    out["time_points"] = [OrderedDict([("time_point", name), ("rows", group)])
                          for name, group in grouped.items()]
    out["rows"] = rows
    out["counts"] = counts
    return out


def beside(first, second):
    """Two dated reviews of the same case, measured separately and reported side by side.

    Each volume is the measurement of its own segmentation in its own frame. The difference between
    them is the difference between two measurements and nothing more: no voxel of one is matched to a
    voxel of the other, no point is carried across, and no cause is attached to the change.
    """
    for review in (first, second):
        if review["case"] != first["case"]:
            raise SpatialRefused("Two time points of the same case can be shown together. These are "
                                 "different cases, and are kept apart.")
    if first["lesion"] != second["lesion"]:
        raise SpatialRefused("These two reviews name different lesions. A separate lesion needs its own "
                             "reviewed geometry and is not compared with this one.")
    if first["time_point"] == second["time_point"]:
        raise SpatialRefused("Both reviews carry the same time point, so there is nothing dated to "
                             "compare. Give each scan its own reviewed time point.")
    sides = []
    for review in (first, second):
        sides.append(OrderedDict([
            ("id", review.get("id")), ("time_point", review["time_point"]),
            ("frame", review["frame"]),
            ("segmentation", review["mask"]["name"]), ("sha256", review["mask"]["sha256"]),
            ("voxels", review["geometry"]["voxels"]), ("mm3", review["geometry"]["mm3"]),
            ("mL", review["geometry"]["mL"]),
            ("voxel_mm", review["mask"]["spacing_mm"]),
            ("axis_directions", review["mask"]["axis_directions"]),
            ("how", review["geometry"]["how"]),
        ]))
    same_frame = first["frame"] == second["frame"]
    return OrderedDict([
        ("format", FORMAT), ("case", first["case"]), ("lesion", first["lesion"]),
        ("sides", sides),
        ("difference_mL", round(sides[1]["mL"] - sides[0]["mL"], 6)),
        ("same_frame", same_frame),
        ("limits", [
            "Each volume is measured from its own segmentation in its own frame. The difference is the "
            "difference between two measurements.",
            "No position in one scan is matched to a position in the other. Helios does not carry a "
            "marker, a boundary or a measurement from one time point to another.",
            "A missing time point is missing. Nothing is interpolated or filled in between these two.",
            "A change in volume is not attributed to any treatment. Timing alone does not establish a "
            "cause." + ("" if same_frame else " These two reviews were also taken in different frames."),
        ]),
    ])
