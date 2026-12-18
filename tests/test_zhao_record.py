"""Regression tests for immutable Zhao evaluation records (src/zhao_record.py) and the neutral patient browser.

CI-safe: records are built from a synthetic cohort (no licensed workbook needed). A workbook-gated test checks
the real persisted record reproduces the published numbers and the audit's category partition.
"""
import json
import os
import sys
import unittest
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import zhao_record as zr       # noqa: E402
import zhao2026 as z           # noqa: E402

HAVE_XLSX = z.CANONICAL_XLSX.exists()


def _t(row, patient, responder, N=100.0, U=0.5):
    return OrderedDict([
        ("source_row", row), ("peptide_id", str(row)), ("patient", patient),
        ("patient_grouping", "explicit"), ("cancer_type", "Test"),
        ("elspot_ratio", 9.0 if responder else 1.0), ("elspot_censored_ge5", False),
        ("responder", responder),
        ("predictors", OrderedDict([("E", "SNV"), ("F", "AAAAAAAAA"), ("G", "AAAAAAAAV"), ("H", "9"),
                                    ("I", "5"), ("J", "0.1"), ("K", "HLA-A02:01"), ("L", "10"), ("M", "500"),
                                    ("N", str(N)), ("O", "0.2"), ("P", "1.5"), ("Q", "0.8"), ("R", "0.2"),
                                    ("S", "0.2"), ("T", "-0.5"), ("U", str(U))])),
    ])


def _cohort(n_patients=40, per=6):
    targets, row = [], 3
    for pi in range(1, n_patients + 1):
        for j in range(per):
            responder = (pi + j) % 4 == 0
            targets.append(_t(row, str(pi), responder, N=20.0 + 7 * j, U=0.8 if responder else 0.3))
            row += 1
    return targets


class RecordRoundTrip(unittest.TestCase):
    def setUp(self):
        self.rec = zr.build_record(targets=_cohort(), run_id="test/run")

    def test_record_has_all_required_sections(self):
        for k in ("schema_version", "dataset_fingerprint", "evaluation_plan", "training_manifest",
                  "evaluation_manifest", "model", "frozen_selections", "outcome_release",
                  "primary_result", "exploratory_diagnostics", "record_fingerprint"):
            self.assertIn(k, self.rec)
        self.assertIn("learned_weights", self.rec["model"])
        self.assertTrue(self.rec["outcome_release"]["released"])

    def test_write_is_atomic_and_leaves_no_temp(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            dest = Path(d) / "r.json"
            zr.write_record(self.rec, dest)
            self.assertTrue(dest.exists())
            self.assertEqual([p for p in Path(d).iterdir() if p.name.startswith(".tmp-record-")], [])
            loaded = zr.load_record(dest)
            self.assertEqual(loaded["record_fingerprint"], self.rec["record_fingerprint"])

    def test_scoring_reads_frozen_and_is_idempotent(self):
        s1 = zr.score_record(self.rec)
        s2 = zr.score_record(self.rec)
        self.assertEqual(s1, s2)                                   # duplicate scoring => identical
        self.assertEqual(s1["coverage_at_3_learned"],
                         self.rec["primary_result"]["coverage_at_3_learned"])

    def test_tampered_record_is_rejected(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            dest = Path(d) / "r.json"
            zr.write_record(self.rec, dest)
            obj = json.loads(dest.read_text(), object_pairs_hook=OrderedDict)
            obj["primary_result"]["coverage_at_3_learned"] = 0.99   # alter a result after writing
            dest.write_text(json.dumps(obj))
            with self.assertRaises(zr.RecordTampered):
                zr.load_record(dest)

    def test_interrupted_write_does_not_clobber_existing_record(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            dest = Path(d) / "r.json"
            zr.write_record(self.rec, dest)
            good_fp = zr.load_record(dest)["record_fingerprint"]
            other = zr.build_record(targets=_cohort(n_patients=20), run_id="test/run2")
            real_replace = os.replace

            def boom(src, dst):
                raise OSError("simulated crash during os.replace")
            os.replace = boom
            try:
                with self.assertRaises(OSError):
                    zr.write_record(other, dest)
            finally:
                os.replace = real_replace
            # the original record is intact and no temp file is left behind
            self.assertEqual(zr.load_record(dest)["record_fingerprint"], good_fp)
            self.assertEqual([p for p in Path(d).iterdir() if p.name.startswith(".tmp-record-")], [])

    def test_changed_inputs_make_the_record_stale(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            # a record whose stored workbook sha will not match a different file's sha
            fake = Path(d) / "wb.xlsx"
            fake.write_bytes(b"ORIGINAL")
            rec = zr.build_record(targets=_cohort(), run_id="test/stale")
            rec["dataset_fingerprint"]["workbook_sha256"] = z._sha256_file(fake)
            rec["record_fingerprint"] = zr.record_fingerprint(rec)
            ok, _ = zr.verify_against_inputs(rec, fake)
            self.assertTrue(ok)
            fake.write_bytes(b"CHANGED")                            # inputs changed on disk
            ok, reason = zr.verify_against_inputs(rec, fake)
            self.assertFalse(ok)
            self.assertIn("STALE", reason)
            dest = Path(d) / "r.json"
            zr.write_record(rec, dest)
            with self.assertRaises(zr.RecordStale):
                zr.load_or_build(path=fake, record_path=dest)      # never silently rescored

    def test_separate_run_ids_do_not_overwrite(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            a = Path(d) / "a.json"
            b = Path(d) / "b.json"
            zr.write_record(zr.build_record(targets=_cohort(), run_id="run/a"), a)
            zr.write_record(zr.build_record(targets=_cohort(n_patients=20), run_id="run/b"), b)
            self.assertTrue(a.exists() and b.exists())
            self.assertEqual(zr.load_record(a)["run_id"], "run/a")
            self.assertEqual(zr.load_record(b)["run_id"], "run/b")


class PatientBrowser(unittest.TestCase):
    def test_table_is_neutral_order_and_categories_partition(self):
        rec = zr.build_record(targets=_cohort(), run_id="test/browser")
        table = zr.patient_table(rec)
        pids = [r["patient"] for r in table]
        self.assertEqual(pids, sorted(pids, key=zr._patient_sort_key))   # deterministic, not method-ranked
        cats = {r["category"] for r in table}
        self.assertTrue(cats <= set(zr.CATEGORIES))

    def test_default_selected_patient_is_not_a_method_winner(self):
        rec = zr.build_record(targets=_cohort(), run_id="test/browser2")
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            # emulate page selection without a workbook: first patient in deterministic order
            table = zr.patient_table(rec)
            default = table[0]["patient"]
            self.assertEqual(default, sorted((r["patient"] for r in table), key=zr._patient_sort_key)[0])


@unittest.skipUnless(HAVE_XLSX, "licensed Zhao workbook not present")
class RealRecord(unittest.TestCase):
    def test_persisted_record_reproduces_published_numbers_and_partition(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            rec = zr.build_record(run_id="zhao-eval/test")
            dest = Path(d) / "r.json"
            zr.write_record(rec, dest)
            loaded = zr.load_record(dest)                           # fingerprint verifies
            s = zr.score_record(loaded)
            self.assertEqual(s["denominator_patients_gt3_eligible"], 80)
            self.assertEqual(s["coverage_at_3_binding"], 0.25)
            self.assertEqual(s["coverage_at_3_learned"], 0.275)
            self.assertFalse(loaded["primary_result"]["decision_show_learned_by_default"])

    def test_page_payload_categories_match_the_audit(self):
        p = zr.page_payload()
        self.assertTrue(p["available"])
        cc = p["category_counts"]
        self.assertEqual(cc["no_responder"], 53)
        self.assertEqual(cc["both"] + cc["learned_only"] + cc["binding_only"] + cc["neither"], 27)
        self.assertEqual(sum(cc.values()), 80)
        self.assertEqual(p["default_method"], "binding")
        self.assertEqual(len(p["patient_table"]), 80)


if __name__ == "__main__":
    unittest.main(verbosity=2)
