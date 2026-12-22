"""The spatial review as the application holds it: one open review, its routes, and what it forgets.

The scan is the most identifying thing a researcher will ever hand this application, so the rule here is
that it is held for exactly as long as it is being looked at and no longer. The voxels live in this
process's memory, never on disk and never in a project file. Closing the review, clearing the workspace
or opening another one drops them. A saved project keeps only what a reviewer needs to recognise the
record again - the case, the frame, the transform, the checksums, the counts and the measured volume -
and reopening it asks for the same file back, by checksum, before anything is drawn again.

What crosses the boundary into the page is also bounded. The surface and the slices leave as compact
binary blobs, base64 in the JSON reply, because they are what a renderer needs. Measurements never come
from those blobs: the volume, the positions and the counts are computed from the stored voxels and the
affine, so a reduced display mesh cannot change a number a researcher reads.
"""
import base64
import json
import re
from collections import OrderedDict
from datetime import datetime, timezone
from pathlib import Path

import sample_map as smap
import spatial_case as spatial
import spatial_volume as sv

FORMAT = "helios-spatial-review/1"
# Two reviews at once, and no more: one scan, or two dated scans of the same lesion shown side by side.
# Each one holds a whole imaging volume in memory, so the ceiling is a memory ceiling as much as a
# scientific one. Opening a third drops the oldest rather than growing without end.
MAX_OPEN = 2
MAX_FILE_BYTES = sv.LIMITS["file_bytes"]
OK_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}")
WINDOWS = ("full", "robust")
# Where the synthetic example lives: unpacked beside the engine in the browser workspace, or in the
# repository's fixtures on a desktop checkout. The same five files either way, read by checksum from the
# description they ship with.
EXAMPLE_DIRS = ("/example", str(Path(__file__).resolve().parent.parent / "tests" / "fixtures" / "spatial"))
EXAMPLE_FILES = ("SYNTH-volume.nii.gz", "SYNTH-mask.nii.gz", "locations.csv", "evidence.csv")
# In grid-axis order: axis 0 is sagittal (fixed i), 1 coronal, 2 axial, as the reader has it.
AXES = ("sagittal", "coronal", "axial")


class SpatialStore:
    """At most one open spatial review, held in memory for as long as it is on screen."""

    def __init__(self):
        self.open = OrderedDict()

    # ------------------------------------------------------------------------------- open and close
    def inspect(self, files):
        return spatial.inspect(_files(files))

    def accept(self, files, declared, document=None, origin="research"):
        read = _files(files)
        declared = dict(declared or {})
        declared.setdefault("origin", origin)
        record = spatial.open_review(read, declared, document=document)
        if len(self.open) >= MAX_OPEN:
            self.close(next(iter(self.open)))
        rid = "SR-" + record["case"] + "-" + record["frame"]
        if not OK_ID.fullmatch(rid):
            raise spatial.SpatialRefused("This case is named in a way this view does not accept.")
        record["id"] = rid
        record["opened"] = datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")
        self.open[rid] = record
        return self.summary(rid)

    def record(self, rid):
        found = self.open.get(rid)
        if found is None:
            raise spatial.SpatialRefused("That spatial review is not open. The imaging it was drawn from "
                                         "is not kept after a review is closed; open the files again.")
        return found

    def close(self, rid=None):
        """Forget the voxels. Everything derived from them goes with them."""
        for key in ([rid] if rid else list(self.open)):
            record = self.open.pop(key, None)
            if record is not None:
                volumes = record.pop("volumes", {})
                for volume in volumes.values():
                    if volume is not None:
                        volume.forget()
        return {"closed": True, "open": list(self.open)}

    clear = close

    def example(self):
        """The synthetic example, opened from the files shipped with this build.

        It is made up: an invented lesion with invented measurements and no clinical meaning. It is kept
        apart from a researcher's own records on purpose, and it is never substituted for an input Helios
        could not read.
        """
        folder = next((Path(d) for d in EXAMPLE_DIRS if (Path(d) / "case.json").is_file()), None)
        if folder is None:
            raise spatial.SpatialRefused("The synthetic example is not part of this build.")
        meta = json.loads((folder / "case.json").read_text(encoding="utf-8"))
        files = [{"name": name, "bytes": (folder / name).read_bytes()} for name in EXAMPLE_FILES]
        declared = OrderedDict([("case", meta["case"]), ("lesion", meta.get("lesion")),
                                ("time_point", meta.get("time_point")), ("frame", meta["frame"]),
                                ("grid", meta.get("grid")), ("sform", meta.get("sform")),
                                ("surface_label", meta.get("surface_label", 1)),
                                ("files_sha256", meta.get("files_sha256") or {}),
                                ("mask_file", "SYNTH-mask.nii.gz")])
        out = self.accept(files, declared, origin="synthetic")
        out["example"] = OrderedDict([("baseline", list(meta.get("baseline") or [])),
                                      ("draft", list(meta.get("draft") or [])),
                                      ("notice", "Invented data. This is not a scan of a person, the "
                                                 "intensities are generated numbers rather than CT or MRI, "
                                                 "and nothing here carries clinical meaning.")])
        return out

    def replay(self, rid, released):
        """The observed-results mode for one open review. See spatial_case.follow_up."""
        return spatial.follow_up(self.record(rid), released)

    def beside(self, ids):
        """Two open reviews of the same lesion at two dated time points, measured separately."""
        if not isinstance(ids, (list, tuple)) or len(ids) != 2:
            raise spatial.SpatialRefused("Name the two dated reviews to show side by side.")
        first, second = (self.record(str(one)) for one in ids)
        out = spatial.beside(first, second)
        out["sides"][0]["id"], out["sides"][1]["id"] = str(ids[0]), str(ids[1])
        return out

    # ------------------------------------------------------------------------------------- reading
    def summary(self, rid):
        """Everything about the record except the voxels and anything drawn from them."""
        record = self.record(rid)
        document = record["document"]
        return OrderedDict([
            ("format", FORMAT), ("id", rid), ("opened", record["opened"]),
            ("case", record["case"]), ("lesion", record["lesion"]),
            ("time_point", record["time_point"]), ("frame", record["frame"]),
            ("origin", record["origin"]),
            ("geometry", record["geometry"]), ("mask", record["mask"]), ("image", record["image"]),
            ("files", record["files"]),
            ("samples", [OrderedDict([(k, r[k]) for k in
                                      ("specimen", "voxel", "ras_mm", "placement", "location_kind",
                                       "file", "line", "offset_mm")])
                         for r in record["samples"]]),
            ("held", record["held"]), ("unmapped", record["unmapped"]),
            ("shared_voxels", record["shared_voxels"]),
            ("measurements", record["measurements"]),
            ("targets", [t["id"] for t in document["targets"]]),
            ("specimens", list(document["samples"])),
            ("map_id", document["map_id"]), ("evidence_digest", document["digest"]),
            ("evidence_from", record["evidence_from"]),
            ("rule", record["rule"]), ("rule_text", record["rule_text"]),
            # A view is named for the body, and the grid axis it holds fixed is read from the transform:
            # in a sagittal acquisition the first grid axis is not the sagittal one.
            ("slice_planes", [OrderedDict([("axis", a), ("grid_axis", record["mask"]["view_grid_axes"][i]),
                                           ("index_letter", "ijk"[record["mask"]["view_grid_axes"][i]]),
                                           ("count", record["mask"]["grid"][record["mask"]["view_grid_axes"][i]])])
                              for i, a in enumerate(("sagittal", "coronal", "axial"))]),
            ("has_image", record["image"] is not None),
            ("limits", _limits(record)),
        ])

    def evidence(self, rid, payload):
        record = self.record(rid)
        payload = payload if isinstance(payload, dict) else {}
        return spatial.evidence(record, _ids(record, payload.get("baseline"), "baseline"),
                                _ids(record, payload.get("draft"), "draft"),
                                _measurement(payload.get("measurement")))

    def sources(self, rid, payload):
        record = self.record(rid)
        payload = payload if isinstance(payload, dict) else {}
        return spatial.sources(record, str(payload.get("specimen") or ""),
                               _measurement(payload.get("measurement")))

    def surface(self, rid, payload=None):
        """The display mesh, as compact arrays. Attribution travels with it, and so does the fact that no
        measurement is taken from it."""
        record = self.record(rid)
        mask = record["volumes"]["mask"]
        built = mask.surface(record["label"])
        box = built["bounds"]
        return OrderedDict([
            ("id", rid), ("label", built["label"]), ("step", built["step"]), ("exact", built["exact"]),
            ("attribution", built["attribution"]),
            ("vertices", built["vertices"]), ("triangles", built["triangles"]),
            ("bounds_ras_mm", box),
            ("positions", _b64(built["positions"])), ("normals", _b64(built["normals"])),
            ("indices", _b64(built["indices"])), ("index_bytes", built["index_bytes"]),
            ("measured_from", "The volume, the sample positions and every count are computed from the "
                             "stored voxels and the transform, never from this mesh."),
        ])

    def plane(self, rid, payload):
        payload = payload if isinstance(payload, dict) else {}
        record = self.record(rid)
        axis = str(payload.get("axis") or "axial")
        if axis not in AXES:
            raise spatial.SpatialRefused(f"'{axis}' is not one of {', '.join(AXES)}.")
        window = str(payload.get("window") or "robust")
        if window not in WINDOWS:
            raise spatial.SpatialRefused("An intensity window is 'full' or 'robust'.")
        index = payload.get("index")
        if not isinstance(index, int) or isinstance(index, bool):
            raise spatial.SpatialRefused("A slice is named by its whole-number index.")
        source = record["volumes"]["image"] or record["volumes"]["mask"]
        plane = source.plane(AXES.index(axis), index, window)
        outline = record["volumes"]["mask"].plane(AXES.index(axis), index, "mask")
        out = OrderedDict([(k, plane[k]) for k in
                           ("axis", "plane", "index", "grid_axis", "index_letter", "index_increases_towards",
                            "width", "height", "across_axis", "up_axis",
                            "across_grid_axis", "up_grid_axis", "across_flipped", "up_flipped", "edges",
                            "tilt_deg", "origin_ras_mm", "across_mm", "up_mm", "window")])
        out["from"] = "image" if record["volumes"]["image"] is not None else "segmentation"
        out["pixels"] = _b64(plane["bytes"])
        out["mask"] = _b64(outline["bytes"])
        # Where each verified sample sits in this picture, in the picture's own pixel coordinates, so the
        # page places a marker without doing geometry of its own. The row is counted from the top, which
        # is how the image was written, and a sample on another plane is still reported with its depth so
        # the view can say how far away it is rather than drawing it as if it were here.
        depth, across, up = plane["grid_axis"], plane["across_grid_axis"], plane["up_grid_axis"]

        def along(value, count, flipped):
            return (count - 1 - value) if flipped else value

        out["samples"] = [OrderedDict([
            ("specimen", r["specimen"]),
            ("x", round(along(r["exact_ijk"][across], plane["width"], plane["across_flipped"]) + 0.5, 6)),
            ("y", round(plane["height"] - 0.5
                        - along(r["exact_ijk"][up], plane["height"], plane["up_flipped"]), 6)),
            ("slice", r["voxel"][depth]),
            ("slices_away", abs(r["voxel"][depth] - index)),
            ("on_this_plane", r["voxel"][depth] == index),
            ("placement", r["placement"])]) for r in record["samples"]]
        return out

    # --------------------------------------------------------------------------------- project file
    def saved(self):
        """What a project file keeps: the record, never the scan."""
        out = []
        for rid, record in self.open.items():
            out.append(OrderedDict([
                ("format", FORMAT), ("id", rid), ("case", record["case"]), ("lesion", record["lesion"]),
                ("time_point", record["time_point"]), ("frame", record["frame"]),
                ("origin", record["origin"]), ("label", record["label"]),
                ("geometry", record["geometry"]),
                ("affine", record["mask"]["affine"]), ("grid", record["mask"]["grid"]),
                ("files", record["files"]), ("map_id", record["document"]["map_id"]),
                ("evidence_digest", record["document"]["digest"]),
                # Where the measurements came from, so reopening asks for the same thing again: the
                # Sample Map reviewed in this workspace, or the table that arrived with the files.
                ("evidence_from", record["evidence_from"]),
                ("samples", [OrderedDict([("specimen", r["specimen"]), ("ras_mm", r["ras_mm"]),
                                          ("voxel", r["voxel"]), ("placement", r["placement"]),
                                          ("location_kind", r["location_kind"]),
                                          ("file", r["file"]), ("line", r["line"])])
                             for r in record["samples"]]),
                ("held", [OrderedDict([("specimen", r["specimen"]), ("placement", r["placement"])])
                          for r in record["held"]]),
                ("unmapped", [r["specimen"] for r in record["unmapped"]]),
                ("notice", "The imaging and the segmentation are not in this file. Reopening this review "
                           "asks for the same files again and checks them by checksum before it draws "
                           "anything."),
            ]))
        return out

    def awaiting(self, stored):
        """A reopened project's spatial records, each waiting for its files to be handed back."""
        out = []
        for item in stored or []:
            if not isinstance(item, dict) or item.get("format") != FORMAT:
                raise spatial.SpatialRefused("This project holds a spatial review this version cannot read.")
            needed = [f for f in (item.get("files") or []) if isinstance(f, dict) and f.get("sha256")]
            if not needed:
                raise spatial.SpatialRefused("A spatial review in this project names no files to reattach.")
            # The record is carried through unchanged, so a project that is reopened and saved again
            # still holds the same spatial record it was saved with.
            waiting = OrderedDict(item)
            waiting["needs"] = [OrderedDict([("name", f.get("name")), ("sha256", f.get("sha256")),
                                             ("bytes", f.get("bytes"))]) for f in needed]
            waiting["why"] = ("Helios does not keep imaging after a session. Hand back the same files and "
                              "it will check their checksums before it draws the lesion again.")
            out.append(waiting)
        return out

    def reattach(self, waiting, files, document=None):
        """Reopen a saved spatial review from the same files, or say exactly what does not match."""
        if not isinstance(waiting, dict):
            raise spatial.SpatialRefused("That saved spatial review is not one this workspace holds.")
        read = _files(files)
        have = {f["name"]: sv.digest(f["bytes"]) for f in read}
        for want in waiting.get("needs") or []:
            digest = have.get(want["name"])
            if digest is None:
                raise spatial.SpatialRefused(
                    f"{want['name']} was not among the files you chose. This review was saved against "
                    "that file and is not drawn from another one.")
            if digest != want["sha256"]:
                raise spatial.SpatialRefused(
                    f"{want['name']} is not the file this review was saved with: its checksum is now "
                    f"{digest[:12]}…, and the review names {want['sha256'][:12]}…. Nothing was read from "
                    "it, and the saved record is unchanged.")
        declared = OrderedDict([("case", waiting["case"]), ("frame", waiting["frame"]),
                                ("lesion", waiting.get("lesion")), ("time_point", waiting.get("time_point")),
                                ("files_sha256", {f["name"]: f["sha256"] for f in waiting["needs"]})])
        opened = self.accept(read, declared, document=document)
        if opened["geometry"]["voxels"] != (waiting.get("geometry") or {}).get("voxels"):
            self.close(opened["id"])
            raise spatial.SpatialRefused(
                "The segmentation no longer holds the number of selected voxels this review was saved "
                "with. Nothing has been drawn.")
        return opened


# ----------------------------------------------------------------------------------------- helpers
def _limits(record):
    out = ["Counts and volumes describe the reviewed segmentation and the specimens that were sampled. "
           "Nothing is inferred for tissue that was not sampled.",
           "The smooth display can shift surface vertices. Check boundaries against the original "
           "voxels. Surface colour is illustrative and no anatomy outside the segmentation is modeled."]
    if record["image"] is None:
        out.append("No imaging volume was supplied, so the segmentation is shown on its own and there are "
                   "no slices to review it against.")
    if record["held"]:
        out.append(f"{len(record['held'])} sample(s) are held for review and are not shown as confirmed "
                   "markers inside the lesion.")
    if record["unmapped"]:
        out.append(f"{len(record['unmapped'])} sampled specimen(s) have no position in this frame. Their "
                   "evidence is shown in the list; their place in the lesion is unknown.")
    if not record["samples"]:
        out.append("No specimen has a reviewed position in this frame, so this view shows the lesion and "
                   "its evidence separately.")
    return out


def _files(files):
    if not isinstance(files, list) or not files:
        raise spatial.SpatialRefused("Choose the files for this review.")
    if len(files) > 8:
        raise spatial.SpatialRefused("A spatial review reads at most eight files.")
    out = []
    for entry in files:
        if not isinstance(entry, dict):
            raise spatial.SpatialRefused("Each file needs a name and its contents.")
        name = entry.get("name")
        if not isinstance(name, str) or not name or "/" in name or "\\" in name or len(name) > 160:
            raise spatial.SpatialRefused("A file name may not carry a path.")
        data = entry.get("bytes")
        if isinstance(data, str):
            data = entry["bytes"].encode("utf-8") if entry.get("text_encoded") else base64.b64decode(data)
        elif isinstance(data, (bytes, bytearray, memoryview)):
            data = bytes(data)
        elif data is None and isinstance(entry.get("text"), str):
            data = entry["text"].encode("utf-8")
        else:
            # A buffer handed over by the page arrives as whatever the runtime converts it to. If it
            # holds bytes, it is read as bytes; if it does not, it is not a file.
            try:
                data = bytes(data)
            except Exception:
                raise spatial.SpatialRefused(f"{name} did not arrive as a file.") from None
        if len(data) > MAX_FILE_BYTES:
            raise spatial.SpatialRefused(
                f"{name} is {len(data) // (1024 * 1024)} MB and this profile reads at most "
                f"{MAX_FILE_BYTES // (1024 * 1024)} MB in one file.")
        out.append({"name": name, "bytes": data})
    return out


def _ids(record, ids, which):
    if ids is None:
        return []
    if not isinstance(ids, list) or not all(isinstance(i, str) for i in ids):
        raise spatial.SpatialRefused(f"The {which} is a list of target identifiers.")
    if len(ids) > smap.MAX_DRAFT:
        raise spatial.SpatialRefused(f"A {which} holds at most {smap.MAX_DRAFT} targets.")
    if len(set(ids)) != len(ids):
        raise spatial.SpatialRefused(f"The {which} names the same target twice.")
    known = {t["id"] for t in record["document"]["targets"]}
    unknown = [i for i in ids if i not in known]
    if unknown:
        raise spatial.SpatialRefused(f"{unknown[0]} is not a target in this evidence.")
    return list(ids)


def _measurement(value):
    if value is None:
        return smap.FIELDS[0]
    if not isinstance(value, str) or value not in smap.FIELDS:
        raise spatial.SpatialRefused(f"Choose one of {', '.join(smap.FIELDS)}; one measurement is read at "
                                     "a time, and they are never pooled.")
    return value


def _b64(data):
    return base64.b64encode(bytes(data)).decode("ascii")


def route(store, method, parts, payload, files=None, document_for=None, released_for=None):
    """The spatial routes, in the shape the kernel answers with.

    ``document_for`` is how this view reaches the evidence a researcher already reviewed in this
    workspace: given a map id it returns that Sample Map document, or None for the standalone path.
    ``released_for`` is the only way this view can reach an observed result: given a case name it
    returns what the workspace's locked outcome workflow has released for it, or None. There is no
    other path to an outcome from here, which is what keeps the two modes apart.
    """
    if method == "GET":
        if not parts:
            return {"open": [store.summary(rid) for rid in store.open], "format": FORMAT,
                    "profile": sv.PROFILE, "limits": dict(sv.LIMITS)}
        if len(parts) == 1:
            return store.summary(parts[0])
        if len(parts) == 2 and parts[1] == "surface":
            return store.surface(parts[0])
        if len(parts) == 2 and parts[1] == "replay":
            case = store.record(parts[0])["case"]
            return store.replay(parts[0], released_for(case) if released_for else None)
        raise spatial.SpatialRefused("Not found")
    payload = payload if isinstance(payload, dict) else {}
    if parts == ["inspect"]:
        return store.inspect(files or payload.get("files"))
    if parts == ["open"]:
        declared = payload.get("declared")
        if not isinstance(declared, dict):
            raise spatial.SpatialRefused("Confirm the case, lesion, time point and frame these files "
                                         "belong to before opening them.")
        document = None
        if declared.get("map_id") and document_for is not None:
            document = document_for(declared["map_id"])
        return store.accept(files or payload.get("files"), declared, document=document,
                            origin=payload.get("origin") or "research")
    if parts == ["example"]:
        return store.example()
    if parts == ["beside"]:
        return store.beside((payload or {}).get("ids"))
    if parts == ["close"]:
        return store.close(payload.get("id"))
    if len(parts) == 2:
        rid, action = parts
        if action == "evidence":
            return store.evidence(rid, payload)
        if action == "sources":
            return store.sources(rid, payload)
        if action == "slice":
            return store.plane(rid, payload)
        if action == "surface":
            return store.surface(rid, payload)
        if action == "close":
            return store.close(rid)
    raise spatial.SpatialRefused("Not found")
