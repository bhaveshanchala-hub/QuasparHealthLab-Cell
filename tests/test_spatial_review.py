"""The vertical slice: the kit's synthetic case, from two NIfTI files and two tables to the per-specimen
evidence a researcher reads, with the geometry checked against the kit's independent reference.

Everything here is the invented case in tests/fixtures/spatial, copied from the review kit. No clinical
scan and no patient record is involved. The expected numbers were computed by the kit, not by this code,
and the evidence answers were produced by the Sample Map module at the pinned base commit.
"""
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
FIX = ROOT / "tests" / "fixtures" / "spatial"

import spatial_case  # noqa: E402
import spatial_volume as sv  # noqa: E402
import spatial_review  # noqa: E402

GEOMETRY = json.loads((FIX / "expected-geometry.json").read_text())
EVIDENCE = json.loads((FIX / "expected-evidence.json").read_text())
DECLARED = json.loads((FIX / "case.json").read_text())


def supply(*names, locations="locations.csv"):
    """The files a researcher hands over, named as they are on disk."""
    out = []
    for name in names:
        path = FIX / (locations if name == "locations.csv" else name)
        out.append({"name": name, "bytes": path.read_bytes()})
    return out


def restated(**replacements):
    """The reviewer's declaration with a named file swapped for another, and its checksum restated.

    The kit is explicit that a substituted fixture needs its own manifest: a checksum that still named
    the original file would be caught by the identity check before any geometry was read, which would
    test the wrong thing.
    """
    declared = json.loads(json.dumps(DECLARED))
    for name, source in replacements.items():
        declared["files_sha256"][name] = sv.digest((FIX / source).read_bytes())
    return declared


def opened(locations="locations.csv", declared=None):
    files = supply("SYNTH-volume.nii.gz", "SYNTH-mask.nii.gz", "locations.csv", "evidence.csv",
                   locations=locations)
    if declared is None:
        declared = DECLARED if locations == "locations.csv" else restated(**{"locations.csv": locations})
    return spatial_case.open_review(files, declared)


class TheKitGeometry(unittest.TestCase):
    """Physical facts, against the kit's own reference reader rather than against this code."""

    def test_the_mask_volume_is_the_voxel_count_times_the_transform(self):
        truth = GEOMETRY["SYNTH-mask.nii.gz"]
        mask = sv.read_volume((FIX / "SYNTH-mask.nii.gz").read_bytes(), role="mask")
        facts = mask.label_facts(DECLARED["surface_label"])
        self.assertEqual(facts["voxels"], truth["mask_voxels"])
        self.assertEqual(facts["mm3"], truth["mm3"])
        self.assertEqual(facts["mL"], truth["mL"])
        # The kit measures the segmentation edge to edge on the grid, which is its bounding box.
        self.assertEqual(facts["bounding_box_extent_mm"], truth["edge_to_edge_grid_extent_mm"])

    def test_a_rotated_anisotropic_label_image_indexes_and_orients_correctly(self):
        truth = GEOMETRY["QA-box.nii"]
        box = sv.read_volume((FIX / "QA-box.nii").read_bytes(), role="mask")
        facts = box.label_facts(1)
        self.assertEqual((facts["voxels"], facts["mm3"], facts["mL"]),
                         (truth["mask_voxels"], truth["mm3"], truth["mL"]))
        self.assertEqual(box.to_ras(truth["landmark_ijk"]), truth["landmark_RAS_mm"])
        self.assertEqual(box.to_ras([4.5, 7, 4.5]), truth["voxel_centroid_RAS_mm"])
        # And back again: the inverse must land on the voxel the kit names, not on its neighbour.
        self.assertEqual(box.to_ijk(truth["landmark_RAS_mm"])["voxel"], list(truth["landmark_ijk"]))

    def test_each_sample_lands_on_the_voxel_the_kit_names_and_inside_the_mask(self):
        review = opened()
        want = GEOMETRY["SYNTH-mask.nii.gz"]["landmark_ijk"]
        self.assertEqual([s["voxel"] for s in review["samples"]], [list(v) for v in want])
        self.assertTrue(all(s["placement"] == "inside_mask" for s in review["samples"]))
        self.assertEqual([s["specimen"] for s in review["samples"]],
                         ["SYNTH-S01", "SYNTH-S02", "SYNTH-S03", "SYNTH-S04"])


class TheEvidenceAtEachSample(unittest.TestCase):
    """The spatial view must read the same answers as the table, through the same engine."""

    def test_all_24_states_match_the_sample_map_reference(self):
        review = opened()
        for measurement, entries in EVIDENCE.items():
            got = spatial_case.evidence(review, DECLARED["baseline"], DECLARED["draft"], measurement)
            self.assertEqual([{k: v for k, v in row.items() if k in ("specimen", "baseline", "draft")}
                              for row in got["samples"]], entries, measurement)

    def test_the_swap_changes_the_evidence_and_not_the_geometry(self):
        review = opened()
        before = spatial_case.evidence(review, DECLARED["baseline"], DECLARED["baseline"], "peptide_ifn_gamma")
        after = spatial_case.evidence(review, DECLARED["baseline"], DECLARED["draft"], "peptide_ifn_gamma")
        count = lambda r, side: sum(1 for s in r["samples"] if s[side]["status"] == "yes")
        self.assertEqual(count(before, "draft"), 3)
        self.assertEqual(count(after, "draft"), 3)           # the same count, different specimens
        changed = {s["specimen"]: (s["baseline"]["status"], s["draft"]["status"])
                   for s in after["samples"] if s["baseline"]["status"] != s["draft"]["status"]}
        self.assertEqual(changed, {"SYNTH-S03": ("yes", "open"), "SYNTH-S04": ("no", "yes")})
        self.assertEqual(before["geometry"], after["geometry"])
        self.assertEqual(before["geometry"]["voxels"], GEOMETRY["SYNTH-mask.nii.gz"]["mask_voxels"])


class WhatMustBeRefused(unittest.TestCase):
    def test_a_mirrored_mask_is_refused_on_its_transform_not_its_bytes(self):
        files = supply("SYNTH-volume.nii.gz", "evidence.csv", "locations.csv")
        files.append({"name": "SYNTH-mask.nii.gz", "bytes": (FIX / "REJECT-mirrored-mask.nii.gz").read_bytes()})
        # Its checksum is the one the manifest names, so only the geometry check can catch it.
        declared = restated(**{"SYNTH-mask.nii.gz": "REJECT-mirrored-mask.nii.gz"})
        with self.assertRaises(spatial_case.SpatialRefused) as caught:
            spatial_case.open_review(files, declared)
        self.assertIn("left", str(caught.exception).lower())

    def test_a_table_for_another_case_is_refused(self):
        files = supply("SYNTH-volume.nii.gz", "SYNTH-mask.nii.gz", "evidence.csv")
        files.append({"name": "locations.csv", "bytes": (FIX / "REJECT-wrong-case.csv").read_bytes()})
        declared = restated(**{"locations.csv": "REJECT-wrong-case.csv"})
        with self.assertRaises(spatial_case.SpatialRefused) as caught:
            spatial_case.open_review(files, declared)
        self.assertIn("SYNTH-OTHER", str(caught.exception))

    def test_a_missing_location_stays_unmapped_and_is_never_placed(self):
        review = opened(locations="locations-partial.csv")
        self.assertEqual([s["specimen"] for s in review["samples"]],
                         ["SYNTH-S01", "SYNTH-S02", "SYNTH-S03"])
        self.assertEqual([s["specimen"] for s in review["unmapped"]], ["SYNTH-S04"])
        got = spatial_case.evidence(review, DECLARED["baseline"], DECLARED["draft"], "peptide_ifn_gamma")
        self.assertEqual([s["specimen"] for s in got["unmapped"]], ["SYNTH-S04"])
        # The evidence for an unmapped specimen is still read and shown; only its position is unknown.
        self.assertEqual(got["unmapped"][0]["draft"]["status"], "yes")
        self.assertNotIn("voxel", got["unmapped"][0])


def bytes_of(name):
    return (FIX / name).read_bytes()


def with_header(name, **fields):
    """A fixture volume with named header fields rewritten, and nothing else touched.

    This is how a wrong file is made for a test. It is never how a researcher's file is treated: Helios
    refuses what it cannot read and repairs nothing.
    """
    import struct
    raw = bytearray(gzip_or_raw(name))
    for field, (offset, form, value) in fields.items():
        struct.pack_into(form, raw, offset, *(value if isinstance(value, tuple) else (value,)))
    return bytes(raw)


def gzip_or_raw(name):
    import gzip
    raw = bytes_of(name)
    return gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw


def supplied(mask_bytes=None, locations_text=None, evidence_text=None):
    """The four files with one of them replaced, and the declaration's checksums restated to match."""
    files, declared = [], json.loads(json.dumps(DECLARED))
    replace = {"SYNTH-mask.nii.gz": mask_bytes, "locations.csv": locations_text,
               "evidence.csv": evidence_text}
    for name in ("SYNTH-volume.nii.gz", "SYNTH-mask.nii.gz", "locations.csv", "evidence.csv"):
        body = replace.get(name)
        if body is None:
            body = bytes_of(name)
        elif isinstance(body, str):
            body = body.encode()
        files.append({"name": name, "bytes": body})
        declared["files_sha256"][name] = sv.digest(body)
    return files, declared


class WhatElseMustBeRefused(unittest.TestCase):
    """The adversarial inputs the kit's acceptance list names, each refused on its own grounds."""

    def refusal(self, **kwargs):
        files, declared = supplied(**kwargs)
        with self.assertRaises((spatial_case.SpatialRefused, sv.SpatialError)) as caught:
            spatial_case.open_review(files, declared)
        return str(caught.exception)

    def test_a_position_in_the_wrong_units_is_refused_not_converted(self):
        text = (FIX / "locations.csv").read_text().replace(",mm,", ",cm,", 1)
        self.assertIn("millimetres", self.refusal(locations_text=text))

    def test_a_position_that_is_not_a_number_is_refused(self):
        rows = (FIX / "locations.csv").read_text().splitlines()
        head = rows[0].split(",")
        cell = rows[1].split(",")
        cell[head.index("x")] = "nan"
        rows[1] = ",".join(cell)
        said = self.refusal(locations_text="\n".join(rows) + "\n")
        self.assertTrue("not finite" in said or "not a number" in said, said)

    def test_one_specimen_cannot_hold_two_positions(self):
        rows = (FIX / "locations.csv").read_text().rstrip().splitlines()
        text = "\n".join(rows + [rows[1]]) + "\n"
        said = self.refusal(locations_text=text)
        self.assertIn("twice", said)
        self.assertIn("one reviewed position", said)

    def test_a_segmentation_with_a_time_axis_is_refused(self):
        # dim[0] = 4, dim[4] = 2: two volumes in one file, which this profile does not read.
        said = self.refusal(mask_bytes=with_header("SYNTH-mask.nii.gz",
                                                   rank=(40, "<h", 4), time=(48, "<h", 2)))
        self.assertIn("4", said)

    def test_a_datatype_this_profile_does_not_read_is_named_in_the_refusal(self):
        said = self.refusal(mask_bytes=with_header("SYNTH-mask.nii.gz",
                                                   kind=(70, "<h", 128), bits=(72, "<h", 24)))
        self.assertIn("RGB24", said)

    def test_a_truncated_file_is_refused_before_anything_is_allocated(self):
        whole = gzip_or_raw("SYNTH-mask.nii.gz")
        said = self.refusal(mask_bytes=whole[: len(whole) // 3])
        self.assertTrue("short" in said or "truncated" in said or "ends" in said, said)

    def test_a_segmentation_whose_two_transforms_disagree_is_refused(self):
        # A valid qform that places the volume elsewhere than the sform does. Helios does not choose.
        said = self.refusal(mask_bytes=with_header(
            "SYNTH-mask.nii.gz", qform=(252, "<h", 1),
            quat=(256, "<3f", (0.0, 0.0, 0.0)), offset=(268, "<3f", (90.0, 90.0, 90.0))))
        self.assertIn("two transforms that disagree", said)
        self.assertIn("will not choose", said)

    def test_a_segmentation_with_no_usable_transform_is_refused(self):
        said = self.refusal(mask_bytes=with_header("SYNTH-mask.nii.gz", sform=(254, "<h", 0)))
        self.assertTrue("transform" in said, said)


class TheRendererFollowsTheSuppliedMask(unittest.TestCase):
    """A changed but valid segmentation must change the geometry, the volume and the surface.

    The kit's design reference ships a precomputed mesh. This is the check that the product does not.
    """

    @staticmethod
    def _dented():
        """The kit mask with one 12 x 12 x 12 voxel block cleared: still valid, visibly different."""
        import numpy
        raw = bytearray(gzip_or_raw("SYNTH-mask.nii.gz"))
        head, body = raw[:352], numpy.frombuffer(bytes(raw[352:]), dtype=numpy.uint8).copy()
        grid = body.reshape((72, 96, 112))               # k, j, i as NIfTI stores it
        before = int(grid.sum())
        grid[30:42, 40:52, 50:62] = 0
        return bytes(head) + grid.tobytes(), before, int(grid.sum())

    def test_a_dented_mask_is_measured_and_drawn_as_it_arrived(self):
        dented, before, after = self._dented()
        self.assertEqual(before, 83110)
        self.assertLess(after, before)

        kit = spatial_case.open_review(*supplied())
        # The positions name the segmentation they were drawn on, so a reviewer who changes the mask
        # restates that too. Without it the import is refused, which is the next test.
        redrawn = (FIX / "locations.csv").read_text().replace(
            sv.digest(bytes_of("SYNTH-mask.nii.gz")), sv.digest(dented))
        changed = spatial_case.open_review(*supplied(mask_bytes=dented, locations_text=redrawn))

        self.assertEqual(kit["geometry"]["voxels"], 83110)
        self.assertEqual(changed["geometry"]["voxels"], after)
        self.assertNotEqual(changed["geometry"]["mL"], kit["geometry"]["mL"])
        self.assertAlmostEqual(changed["geometry"]["mL"],
                               after * kit["geometry"]["voxel_volume_mm3"] / 1000.0, places=9)

        # And the surface the viewer is handed follows the voxels, not a stored mesh.
        kit_surface = kit["volumes"]["mask"].surface(1)
        changed_surface = changed["volumes"]["mask"].surface(1)
        self.assertEqual(kit_surface["triangles"], 32988)
        self.assertNotEqual(changed_surface["triangles"], kit_surface["triangles"])
        self.assertTrue(changed_surface["exact"])
        for review in (kit, changed):
            for volume in review["volumes"].values():
                if volume is not None:
                    volume.forget()


class APositionOutsideTheLesionIsHeldNotPlaced(unittest.TestCase):
    """A point that is not in the segmentation is a question for a reviewer, not a marker."""

    @staticmethod
    def _moved(specimen, x, y, z):
        rows = (FIX / "locations.csv").read_text().rstrip().splitlines()
        head = rows[0].split(",")
        for n, row in enumerate(rows[1:], start=1):
            cell = row.split(",")
            if cell[head.index("specimen")] == specimen:
                for field, value in (("x", x), ("y", y), ("z", z)):
                    cell[head.index(field)] = str(value)
                rows[n] = ",".join(cell)
        return "\n".join(rows) + "\n"

    def test_a_point_inside_the_frame_but_outside_the_mask_is_held_for_review(self):
        # The corner of the grid: inside the image, nowhere near the lesion.
        review = spatial_case.open_review(
            *supplied(locations_text=self._moved("SYNTH-S02", -41.0, -44.0, -40.0)))
        held = {row["specimen"]: row for row in review["held"]}
        self.assertIn("SYNTH-S02", held)
        self.assertEqual(held["SYNTH-S02"]["placement"], "outside_mask")
        self.assertNotIn("SYNTH-S02", [row["specimen"] for row in review["samples"]])
        for volume in review["volumes"].values():
            if volume is not None:
                volume.forget()

    def test_a_point_outside_the_imaging_frame_is_held_for_review(self):
        review = spatial_case.open_review(
            *supplied(locations_text=self._moved("SYNTH-S02", 400.0, 400.0, 400.0)))
        held = {row["specimen"]: row for row in review["held"]}
        self.assertEqual(held["SYNTH-S02"]["placement"], "out_of_frame")
        # And what was already accepted is untouched: the other three are still placed.
        self.assertEqual(len(review["samples"]), 3)
        for volume in review["volumes"].values():
            if volume is not None:
                volume.forget()


class AnAmbiguousPositionIsNeverAVerifiedPoint(unittest.TestCase):
    """Three numbers are a place only when the row says what they are measured in and along which axes.

    The first importer read a blank unit as millimetres and a blank coordinate system as RAS. Both are
    guesses, and an LPS table read as RAS puts every marker on the wrong side of the patient without a
    single number looking wrong. So a row that does not say is held, with its numbers kept as written.
    """

    @staticmethod
    def _edited(specimen, **cells):
        rows = (FIX / "locations.csv").read_text().rstrip().splitlines()
        head = rows[0].split(",")
        for n, row in enumerate(rows[1:], start=1):
            cell = row.split(",")
            if cell[head.index("specimen")] == specimen:
                for field, value in cells.items():
                    cell[head.index(field)] = value
                rows[n] = ",".join(cell)
        return "\n".join(rows) + "\n"

    @staticmethod
    def _without(column):
        rows = (FIX / "locations.csv").read_text().rstrip().splitlines()
        at = rows[0].split(",").index(column)
        return "\n".join(",".join(c for i, c in enumerate(r.split(",")) if i != at) for r in rows) + "\n"

    def _held(self, text, specimen="SYNTH-S02"):
        files, declared = supplied(locations_text=text)
        review = spatial_case.open_review(files, declared)
        placed = [s["specimen"] for s in review["samples"]]
        held = {r["specimen"]: r for r in review["held"]}
        self.assertNotIn(specimen, placed)
        self.assertIn(specimen, held)
        return review, held[specimen]

    def test_a_row_with_no_unit_is_held_and_its_numbers_are_kept_as_written(self):
        review, row = self._held(self._edited("SYNTH-S02", unit=""))
        self.assertEqual(row["placement"], "convention_not_stated")
        self.assertIn("unit", row["why"])
        self.assertEqual(row["given"], [10.5, 11.25, 5.625])
        self.assertNotIn("voxel", row)
        self.assertNotIn("ras_mm", row)
        self.assertEqual([s["specimen"] for s in review["samples"]], ["SYNTH-S01", "SYNTH-S03", "SYNTH-S04"])

    def test_a_row_with_no_coordinate_system_is_held_not_read_as_ras(self):
        _, row = self._held(self._edited("SYNTH-S02", coordinate_system=""))
        self.assertEqual(row["placement"], "convention_not_stated")
        self.assertIn("coordinate system", row["why"])
        self.assertNotIn("voxel", row)

    def test_a_table_with_no_unit_column_places_nothing(self):
        files, declared = supplied(locations_text=self._without("unit"))
        review = spatial_case.open_review(files, declared)
        self.assertEqual(review["samples"], [])
        self.assertEqual({r["placement"] for r in review["held"]}, {"convention_not_stated"})
        self.assertEqual(len(review["held"]), 4)

    def test_a_table_with_no_coordinate_system_column_places_nothing(self):
        files, declared = supplied(locations_text=self._without("coordinate_system"))
        review = spatial_case.open_review(files, declared)
        self.assertEqual(review["samples"], [])
        self.assertEqual(len(review["held"]), 4)

    def test_a_row_with_no_position_is_listed_and_a_blank_never_becomes_zero(self):
        review, row = self._held(self._edited("SYNTH-S02", x="", y="", z=""))
        self.assertEqual(row["placement"], "no_position")
        for key in ("given", "voxel", "ras_mm"):
            self.assertNotIn(key, row)
        # The origin of this frame is inside the lesion, so a blank read as zero would have been placed.
        self.assertEqual(review["volumes"]["mask"].value_at(
            review["volumes"]["mask"].to_ijk([0.0, 0.0, 0.0])["voxel"]), 1)
        got = spatial_case.evidence(review, DECLARED["baseline"], DECLARED["draft"], "displayed")
        self.assertNotIn("SYNTH-S02", [s["specimen"] for s in got["samples"]])
        self.assertIn("SYNTH-S02", [s["specimen"] for s in got["held"]])
        self.assertEqual(got["counts"]["draft"]["mapped"], 3)

    def test_one_missing_coordinate_is_refused_rather_than_filled_in(self):
        files, declared = supplied(locations_text=self._edited("SYNTH-S02", z=""))
        with self.assertRaises(spatial_case.SpatialRefused) as caught:
            spatial_case.open_review(files, declared)
        self.assertIn("no z coordinate", str(caught.exception))

    def test_an_invented_site_is_refused_when_the_files_are_opened_as_research_records(self):
        files, declared = supplied()
        declared["origin"] = "research"
        with self.assertRaises(spatial_case.SpatialRefused) as caught:
            spatial_case.open_review(files, declared)
        self.assertIn("invented position", str(caught.exception))
        declared.pop("origin")
        with self.assertRaises(spatial_case.SpatialRefused):
            spatial_case.open_review(files, declared)

    def test_a_row_for_another_visit_or_another_frame_is_refused(self):
        for field, value, word in (("time_point", "T1", "time point"), ("frame", "SYNTH-F02", "frame"),
                                   ("frame", "", "frame")):
            files, declared = supplied(locations_text=self._edited("SYNTH-S03", **{field: value}))
            with self.assertRaises(spatial_case.SpatialRefused) as caught:
                spatial_case.open_review(files, declared)
            self.assertIn(word, str(caught.exception))
            self.assertIn("Row 4", str(caught.exception))

    def test_a_table_with_no_frame_column_is_refused(self):
        files, declared = supplied(locations_text=self._without("frame"))
        with self.assertRaises(spatial_case.SpatialRefused) as caught:
            spatial_case.open_review(files, declared)
        self.assertIn("frame", str(caught.exception))


class AFileStoredAnotherWayRoundIsReadTheSameWay(unittest.TestCase):
    """SYNTH-417: a mirrored sagittal acquisition with unequal voxels, checked against answers worked out
    without Helios in tests/make_spatial_acceptance_case.py.

    The first importer named its three cross-sections by grid axis, which is right only for a file
    stored right-anterior-superior. Most scanner exports are not, and for those it would have called a
    coronal plane sagittal and written "right" on the wrong side.
    """

    @classmethod
    def setUpClass(cls):
        import importlib.util
        import tempfile
        spec = importlib.util.spec_from_file_location("acceptance_case",
                                                      ROOT / "tests" / "make_spatial_acceptance_case.py")
        maker = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(maker)
        cls.tmp = tempfile.TemporaryDirectory()
        import contextlib
        import io
        with contextlib.redirect_stdout(io.StringIO()):
            maker.main(cls.tmp.name)
        root = Path(cls.tmp.name)
        cls.want = json.loads((root / "reference" / "expected.json").read_text())
        cls.declared = json.loads((root / "files" / "ACC-case.json").read_text())
        cls.files = [{"name": p.name, "bytes": p.read_bytes()}
                     for p in sorted((root / "files").iterdir()) if p.suffix != ".json"]
        cls.store = spatial_review.SpatialStore()
        cls.case = cls.store.accept(cls.files, cls.declared)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_the_engine_and_the_reference_measure_the_same_lesion(self):
        want, got = self.want, self.case
        self.assertEqual(got["geometry"]["voxels"], want["voxels"])
        self.assertAlmostEqual(got["geometry"]["mL"] / want["mL"], 1.0, places=6)
        self.assertEqual(got["mask"]["axis_directions"], "PIL")
        self.assertEqual(got["mask"]["handedness"], "left-handed")
        self.assertIn("qform agrees", got["mask"]["affine_source"])
        self.assertEqual(got["origin"], "synthetic")
        surface = self.store.surface(got["id"])
        self.assertTrue(surface["exact"])
        self.assertEqual(surface["triangles"], 2 * want["open_faces"])
        for end in (0, 1):
            for axis in range(3):
                self.assertAlmostEqual(surface["bounds_ras_mm"][end][axis], want["bounds_ras_mm"][end][axis],
                                       places=4)

    def test_every_site_lands_where_the_reference_puts_it(self):
        want, got = self.want, self.case
        by = {s["specimen"]: s for s in want["sites"]}
        self.assertEqual([s["specimen"] for s in got["samples"]], want["placed"])
        for site in got["samples"]:
            ref = by[site["specimen"]]
            self.assertEqual(site["voxel"], ref["voxel"])
            for a in range(3):
                self.assertAlmostEqual(site["ras_mm"][a], ref["ras_mm"][a], places=5)
            self.assertAlmostEqual(site["offset_mm"], ref["offset_mm"], places=4)
            self.assertEqual(site["line"], ref["row"])
        self.assertEqual({h["specimen"]: h["placement"] for h in got["held"]}, want["held"])
        self.assertEqual([u["specimen"] for u in got["unmapped"]], want["unmapped"])
        self.assertEqual(got["shared_voxels"], [want["shared_voxel"]])

    def test_the_counting_rule_gives_the_reference_answers_for_both_selections(self):
        want = self.want
        for field in want["fields"]:
            got = self.store.evidence(self.case["id"], {"baseline": want["baseline"], "draft": want["draft"],
                                                        "measurement": field})
            rows = got["samples"] + got["held"] + got["unmapped"]
            self.assertEqual(len(rows), 8)
            for row in rows:
                for side in ("baseline", "draft"):
                    self.assertEqual(row[side]["status"], want["status"][field][side][row["specimen"]],
                                     (field, side, row["specimen"]))

    def test_each_view_is_named_for_the_body_and_laid_out_one_way_round(self):
        import base64
        want, case = self.want, self.case
        affine, shape = want["affine"], want["grid"]
        # Where the grid's voxel centres begin along each patient axis, and how far apart they are
        # along it. Worked out here from the reference transform, with nothing asked of the engine.
        world = {}
        for w in range(3):
            g = max(range(3), key=lambda c: abs(affine[w][c]))
            ends = [affine[w][3], affine[w][3] + affine[w][g] * (shape[g] - 1)]
            world[w] = {"grid": g, "low": min(ends), "step": abs(affine[w][g]), "count": shape[g]}
        self.assertEqual([v["axis"] for v in case["slice_planes"]], ["sagittal", "coronal", "axial"])
        self.assertEqual([v["grid_axis"] for v in case["slice_planes"]], [world[w]["grid"] for w in range(3)])
        letters = {"sagittal": ("P", "A", "S", "I"), "coronal": ("L", "R", "S", "I"),
                   "axial": ("L", "R", "A", "P")}
        layout = {"sagittal": (1, 2), "coronal": (0, 2), "axial": (0, 1)}
        by = {s["specimen"]: s for s in want["sites"]}
        for view, name in enumerate(("sagittal", "coronal", "axial")):
            across, up = layout[name]
            for site in case["samples"]:
                ref = by[site["specimen"]]
                index = ref["voxel"][world[view]["grid"]]
                got = self.store.plane(case["id"], {"axis": name, "index": index})
                self.assertEqual((got["width"], got["height"]), (world[across]["count"], world[up]["count"]))
                self.assertEqual(tuple(got["edges"][e] for e in ("left", "right", "top", "bottom")),
                                 letters[name])
                self.assertAlmostEqual(got["across_mm"], world[across]["step"], places=5)
                self.assertAlmostEqual(got["up_mm"], world[up]["step"], places=5)
                dot = next(d for d in got["samples"] if d["specimen"] == site["specimen"])
                self.assertTrue(dot["on_this_plane"])
                # A larger column is further towards the right-hand edge letter, in millimetres.
                x = (ref["ras_mm"][across] - world[across]["low"]) / world[across]["step"] + 0.5
                y = got["height"] - 0.5 - (ref["ras_mm"][up] - world[up]["low"]) / world[up]["step"]
                self.assertAlmostEqual(dot["x"], x, places=3, msg=(name, site["specimen"]))
                self.assertAlmostEqual(dot["y"], y, places=3, msg=(name, site["specimen"]))
                # And the picture was turned with the marker: the voxel under it is in the segmentation.
                outline = base64.b64decode(got["mask"])
                self.assertEqual(outline[int(dot["y"]) * got["width"] + int(dot["x"])], 255,
                                 (name, site["specimen"]))

    def test_the_shipped_example_is_drawn_exactly_as_before(self):
        example = spatial_review.SpatialStore().example()
        self.assertEqual([v["grid_axis"] for v in example["slice_planes"]], [0, 1, 2])
        self.assertEqual(example["mask"]["tilt_deg"], 0.0)

    def test_a_tilted_grid_still_gets_three_different_views_and_says_how_tilted_it_is(self):
        import math
        tilted = object.__new__(sv.Volume)
        c, s = math.cos(math.radians(40)), math.sin(math.radians(40))
        # Rotated 40 degrees about the head-foot axis, then stored with the second axis first.
        tilted.affine = [[-s, c, 0.0, 0.0], [c, s, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]]
        found = tilted.anatomy()
        self.assertEqual(sorted(g for g, _ in found["axes"]), [0, 1, 2])
        self.assertAlmostEqual(found["tilt_deg"], 40.0, places=3)
        self.assertEqual(len(set(tilted.orientation())), 3)
        # At 45 degrees and beyond, taking each column's largest component names one body axis twice.
        c, s = math.cos(math.radians(50)), math.sin(math.radians(50))
        tilted.affine = [[c, s, 0.0, 0.0], [s * 1.0001, -c, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]]
        self.assertEqual(sorted(g for g, _ in tilted.anatomy()["axes"]), [0, 1, 2])


class PositionsBelongToOneSegmentation(unittest.TestCase):

    def test_positions_drawn_on_another_mask_are_refused(self):
        dented, _, _ = TheRendererFollowsTheSuppliedMask._dented()
        files, declared = supplied(mask_bytes=dented)
        with self.assertRaises(spatial_case.SpatialRefused) as caught:
            spatial_case.open_review(files, declared)
        self.assertIn("not carried from one segmentation to another", str(caught.exception))


class TheTwoSeparatedModes(unittest.TestCase):
    """Comparing drafts and replaying observed results are different claims, held apart."""

    def test_with_nothing_released_the_replay_says_so_and_shows_nothing(self):
        got = spatial_case.follow_up(opened(), None)
        self.assertFalse(got["available"])
        self.assertEqual(got["why"], "No follow-up results available.")
        self.assertEqual(got["rows"], [])
        self.assertEqual(got["placed_on_the_lesion"], [])
        # It still says what it would take, so a researcher is not left guessing.
        self.assertTrue(any("specimen_id" in line for line in got["missing_to_place"]))

    def test_a_frozen_case_without_read_back_results_is_not_a_result(self):
        got = spatial_case.follow_up(opened(), {"key": "VC-1", "revision": 1, "outcomes": None,
                                                "why": "no filled-in results have been read back yet."})
        self.assertFalse(got["available"])
        self.assertIn("read back", got["why"])

    def test_released_results_are_dated_sourced_and_never_placed_on_the_lesion(self):
        released = {"key": "VC-1", "revision": 2, "outcomes": {
            "version": 1, "read": "2026-02-02T00:00:00Z", "reason": "laboratory return",
            "content_sha256": "a" * 64,
            "records": [
                {"candidate_id": "C-1", "tested": True, "call": "positive", "time_point": "follow_up",
                 "specimen_source": "blood", "assay": "IFN-gamma ELISpot",
                 "assay_definition": "spots above background", "quality_flag": "ok",
                 "prior_exposure": "none", "provenance": "laboratory return 2026-02-02"},
                {"candidate_id": "C-2", "tested": True, "call": "negative", "time_point": "baseline",
                 "specimen_source": "tumor", "assay": "IHC", "quality_flag": "ok",
                 "prior_exposure": "none", "provenance": "laboratory return 2026-02-02"},
                {"candidate_id": "C-3", "tested": False, "call": None, "prior_exposure": "not_stated"},
            ]}}
        got = spatial_case.follow_up(opened(), released)
        self.assertTrue(got["available"])
        self.assertEqual(got["counts"]["rows"], 3)
        self.assertEqual(got["counts"]["tested"], 2)
        self.assertEqual(got["counts"]["blood"], 1)
        self.assertEqual(got["counts"]["tumor"], 1)
        # Nothing reaches the lesion, including the result that came from tumour tissue.
        self.assertEqual(got["placed_on_the_lesion"], [])
        self.assertTrue(all(row["placed"] is False for row in got["rows"]))
        # Baseline comes before follow-up, and each row keeps its assay and where it came from.
        self.assertEqual([group["time_point"] for group in got["time_points"]],
                         ["baseline", "follow_up", "not_stated"])
        self.assertEqual(got["rows"][0]["assay"], "IHC")
        self.assertTrue(all(row["provenance"] or not row["tested"] for row in got["rows"]))
        self.assertTrue(any("blood" in line and "not evidence about tumour tissue" in line
                            for line in got["limits"]))
        self.assertTrue(any("Timing is not attribution" in line for line in got["limits"]))
        self.assertEqual(got["study"]["content_sha256"], "a" * 64)

    @staticmethod
    def _at(time_point, lesion=None):
        """The same positions, declared as a different dated scan. A second scan needs its own reviewed
        positions: Helios will not carry the first scan's points across, as the next test shows."""
        files = supply("SYNTH-volume.nii.gz", "SYNTH-mask.nii.gz", "evidence.csv")
        text = (FIX / "locations.csv").read_text().replace("T0", time_point)
        if lesion:
            text = text.replace("L01", lesion)
        body = text.encode()
        files.append({"name": "locations.csv", "bytes": body})
        declared = json.loads(json.dumps(DECLARED))
        declared["files_sha256"]["locations.csv"] = sv.digest(body)
        declared["time_point"] = time_point
        if lesion:
            declared["lesion"] = lesion
        return files, declared

    def test_a_second_scan_will_not_borrow_the_first_scan_s_positions(self):
        with self.assertRaises(spatial_case.SpatialRefused) as caught:
            spatial_case.open_review(supply("SYNTH-volume.nii.gz", "SYNTH-mask.nii.gz",
                                            "locations.csv", "evidence.csv"),
                                     dict(DECLARED, time_point="T1"))
        self.assertIn("another time point", str(caught.exception))

    def test_two_time_points_are_measured_separately_and_nothing_is_carried_across(self):
        first = opened()
        second = spatial_case.open_review(*self._at("T1"))
        got = spatial_case.beside(first, second)
        self.assertEqual([side["time_point"] for side in got["sides"]], ["T0", "T1"])
        self.assertEqual([side["voxels"] for side in got["sides"]], [83110, 83110])
        self.assertEqual(got["difference_mL"], 0.0)
        self.assertTrue(any("No position in one scan is matched" in line for line in got["limits"]))
        self.assertTrue(any("not attributed to any treatment" in line for line in got["limits"]))

    def test_two_scans_of_different_lesions_are_not_compared(self):
        first = opened()
        other = spatial_case.open_review(*self._at("T1", lesion="L02"))
        with self.assertRaises(spatial_case.SpatialRefused) as caught:
            spatial_case.beside(first, other)
        self.assertIn("own reviewed geometry", str(caught.exception))


if __name__ == "__main__":
    unittest.main(verbosity=2)
