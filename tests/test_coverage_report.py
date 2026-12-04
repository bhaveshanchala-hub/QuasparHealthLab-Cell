#!/usr/bin/env python3
"""Synthetic tests for the dataset coverage report: no release files, no network.

Checks the conventions the report promises: every stage has the same columns, absent quantities read n/a and
unobtained ones unknown, unknown donors are counted, compounds and cell lines are deduplicated across releases
with their source identifiers kept, and derived comparisons and model predictions never enter the measured
columns. The reserved releases show nothing read and nothing trained.
"""

import csv
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import coverage_report as cr  # noqa: E402

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
CAFFEINE = "Cn1c(=O)c2c(ncn2C)n(C)c1=O"


class Fixture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        tmp = Path(cls.tmp.name)
        (tmp / "model").mkdir()
        with open(tmp / "model" / "Model.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["ModelID", "PatientID", "RRID", "CellLineName"])
            w.writerows([["ACH-1", "PT-1", "CVCL_0001", "One"], ["ACH-2", "PT-1", "CVCL_0002", "One-b"],
                         ["ACH-3", "", "CVCL_0003", "Three"]])
        cls.saved = cr.DEPMAP, cr.OUT_DIR, cr.COMPOUND_CROSSWALK, cr.CELL_CROSSWALK
        cr.DEPMAP = tmp
        cr.OUT_DIR = tmp / "out"
        cr.COMPOUND_CROSSWALK = cr.OUT_DIR / "compound-crosswalk.csv"
        cr.CELL_CROSSWALK = cr.OUT_DIR / "cell-line-crosswalk.csv"

    @classmethod
    def tearDownClass(cls):
        cr.DEPMAP, cr.OUT_DIR, cr.COMPOUND_CROSSWALK, cr.CELL_CROSSWALK = cls.saved
        cls.tmp.cleanup()

    def identity(self):
        ident = cr.Identity()
        a, c = ident.structure(ASPIRIN)[:14], ident.structure(CAFFEINE)[:14]
        ident.add_compound(a, "R1", "R1:asp")
        ident.add_compound(a, "R1", "R1:asp-salt")
        ident.add_compound(a, "R2", "R2:aspirin")
        ident.add_compound(c, "R2", "R2:caffeine")
        ident.add_compound(c, "Catalog", "X:1")            # a release that is not a measurement
        for key, rel, sid in (("ACH-1", "R1", "L1"), ("ACH-1", "R2", "line-1"), ("ACH-2", "R2", "line-2"),
                              ("ACH-3", "R1", "L3"), ("unmapped-9", "R2", "line-9"),
                              ("ACH-1", "DepMap 24Q4 expression", "ACH-1")):
            ident.add_cell(key, rel, sid)
        return ident, a, c


class Conventions(Fixture):
    def test_stage_has_every_column_and_keeps_extras_as_notes(self):
        s = cr.stage(cell_lines=3, vehicle_wells=2, definition="d")
        self.assertEqual(list(s)[:len(cr.COLUMNS)], list(cr.COLUMNS))
        self.assertEqual(s["cell_lines"], 3)
        self.assertEqual(s["single_cell_profiles"], cr.NA)
        self.assertEqual(s["notes"], {"vehicle_wells": 2, "definition": "d"})

    def test_unknown_donors_are_counted_not_dropped(self):
        ident, _, _ = self.identity()
        self.assertEqual(ident.donors(["ACH-1", "ACH-2", "ACH-3"], unmapped=2), (1, 3))

    def test_deduplication_across_releases_keeps_source_identifiers(self):
        ident, a, c = self.identity()
        d = cr.deduplicate(ident, {"R1", "R2"})
        self.assertEqual(d["compounds"]["distinct_parent_structures"], 2)
        self.assertEqual(d["compounds"]["sum_over_releases"], 3)
        self.assertEqual(d["compounds"]["release_combinations"], {"R1 + R2": 1, "R2": 1})
        cells = d["cell_lines"]
        self.assertEqual((cells["distinct_cell_lines"], cells["with_depmap_id"], cells["without_depmap_id"]),
                         (4, 3, 1))
        self.assertEqual(cells["with_depmap_24q4_expression"], 1)
        self.assertEqual(d["donors"]["distinct_known_donors"], 1)              # ACH-1 and ACH-2 share PT-1
        self.assertEqual(d["donors"]["cell_lines_with_unknown_donor"], 2)      # ACH-3 and the unmapped line
        cr.write_crosswalks(ident)
        with open(cr.COMPOUND_CROSSWALK, newline="") as f:
            rows = list(csv.DictReader(f))
        by_conn = {r["parent_connectivity"]: r for r in rows}
        self.assertEqual(by_conn[a]["R1"], "R1:asp; R1:asp-salt")
        self.assertEqual(by_conn[c]["Catalog"], "X:1")
        with open(cr.CELL_CROSSWALK, newline="") as f:
            cells_rows = {r["depmap_id_or_source_id"]: r for r in csv.DictReader(f)}
        self.assertEqual(cells_rows["ACH-1"]["depmap_patient_id"], "PT-1")
        self.assertEqual(cells_rows["ACH-3"]["depmap_patient_id"], "")

    def test_markdown_keeps_derived_and_predicted_out_of_the_measured_columns(self):
        ident, _, _ = self.identity()
        release = {"release": "R1", "stages": {
            "available": cr.stage(compounds_verified=2, conditions=10, measured_values=30, definition="all rows"),
            "passed_qc": cr.stage(compounds_verified=2, conditions=9, measured_values=27),
            "entered_training": cr.stage(conditions=0, measured_values=0),
            "held_out": cr.stage(conditions=9, measured_values=27)},
            "derived_pair_comparisons": {"count": 1234567, "what": "pairs"},
            "model_predictions": {"count": 7654321, "what": "predictions"}}
        out = {"created_utc": "2026-01-01T00:00:00+00:00", "releases": [release, cr.sciplex()],
               "deduplicated": cr.deduplicate(ident, {"R1", "R2"})}
        md = cr.markdown(out)
        measured_table = md.split("| Release | Derived pair comparisons")[0]
        self.assertNotIn("1,234,567", measured_table)
        self.assertNotIn("7,654,321", measured_table)
        self.assertIn("| R1 | 1,234,567 | 7,654,321 |", md)
        self.assertIn("| R1 | available | 2 | n/a |", md)
        self.assertIn("R1, available: all rows", md)

    def test_reserved_releases_show_nothing_read_and_nothing_trained(self):
        for rec in (cr.ctrp(), cr.sciplex()):
            st = rec["stages"]
            self.assertTrue(all(v == cr.UNKNOWN for k, v in st["available"].items() if k in cr.COLUMNS))
            self.assertTrue(all(v == 0 for k, v in st["entered_training"].items() if k in cr.COLUMNS))
            self.assertEqual(rec["model_predictions"]["count"], 0)
            self.assertIn("reserved", rec["role"])


if __name__ == "__main__":
    unittest.main()
