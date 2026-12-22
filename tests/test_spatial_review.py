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
