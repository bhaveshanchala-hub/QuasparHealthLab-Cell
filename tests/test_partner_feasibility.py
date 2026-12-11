"""Partner validation 1: feasibility checker, lock/receipt/release and scorer.

Runs without private data. Tests that need the frozen cell-pick bundle (kept outside Git) are skipped when it is
absent. Every file written here is SYNTHETIC."""
import csv
import datetime as dt
import json
import shutil
import sys
import tempfile
import importlib.util
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import partner_feasibility as pf  # noqa: E402
import partner_study as ps  # noqa: E402

HAVE_SCIPY = importlib.util.find_spec("scipy") is not None
BUNDLE = ROOT / ".data-cache" / "cell-pick-1" / "bundle"
T0 = dt.datetime(2027, 1, 4, 9, 0, tzinfo=dt.timezone.utc)


class Feasibility(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.d = self.tmp / "p"
        pf.synthetic_example(self.d)

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def _edit_models(self, col, value, row=0):
        with open(self.d / "models.csv", newline="") as fh:
            rows = list(csv.DictReader(fh))
        fields = list(rows[0])
        if col not in fields:
            fields.append(col)
        rows[row][col] = value
        with open(self.d / "models.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)

    def test_synthetic_example_passes_and_is_labelled(self):
        r = pf.check(self.d)
        self.assertTrue(r["ok"], r["problems"])
        self.assertTrue(r["synthetic"])
        self.assertTrue(r["metadata_only"])
        self.assertEqual(r["summary"]["donor_group_status"], {"eligible": 21, "overlap_unknown": 3})

    def test_outcome_file_refused(self):
        (self.d / "tumour_response.csv").write_text("model_code,compound_id,log2_fold_change\nM1000,BRD-K00000000,-1\n")
        r = pf.check(self.d)
        self.assertFalse(r["ok"])
        self.assertTrue(any("outcome file" in p for p in r["problems"]))

    def test_profile_values_refused_at_feasibility(self):
        (self.d / "profiles.csv").write_text("model_code,TP53 (7157)\nM1000,4.2\n")
        r = pf.check(self.d)
        self.assertFalse(r["ok"])
        self.assertTrue(any("expression values" in p for p in r["problems"]))

    def test_identifier_column_refused(self):
        self._edit_models("patient_name", "x")
        r = pf.check(self.d)
        self.assertTrue(any("patient_name" in p and "identifiers" in p for p in r["problems"]))

    def test_clinical_outcome_column_refused(self):
        self._edit_models("overall_survival", "12")
        r = pf.check(self.d)
        self.assertTrue(any("overall_survival" in p and "clinical outcomes" in p for p in r["problems"]))

    def test_outcome_column_refused_in_metadata(self):
        self._edit_models("ic50", "1.2")
        self.assertFalse(pf.check(self.d)["ok"])

    def test_date_value_flagged(self):
        self._edit_models("site_band", "2024-03-01")
        r = pf.check(self.d)
        self.assertTrue(any("date or e-mail" in p for p in r["problems"]))

    def test_contradictory_overlap_statements(self):
        self._edit_models("donor_group_code", "D501", row=0)  # M1000 now shares D501 with M1001
        self._edit_models("overlaps_training_donors", "yes", row=0)
        r = pf.check(self.d)
        self.assertIn("contradictory_overlap_statements", r["summary"]["donor_group_status"])

    def test_targets_read_from_committed_sample_size(self):
        t = pf.targets()
        self.assertEqual(t["confirmatory_donor_groups"], 38)
        self.assertEqual(t["minimum_useful_donor_groups"], 20)

    @unittest.skipUnless(HAVE_SCIPY, "scipy not installed (minimal install)")
    def test_sample_size_reproduces_committed_file(self):
        committed = json.loads(pf.SAMPLE_SIZE_PATH.read_text())
        self.assertEqual(pf._n_paired(pf.MCID, 0.1057), committed["recommendation"]["confirmatory_donor_groups"])

    def test_sap_names_the_frozen_bundle(self):
        sap = ps.sap()
        self.assertEqual(sap["primary"]["mcid"], pf.MCID)
        self.assertEqual(sap["eligibility"]["primary_concentration_um"], pf.PRIMARY_UM)
        self.assertEqual(sap["separate_domains"]["clinical_outcomes"], "not requested and refused")


def _write_lock(tmp, diffs, oracle_gap=0.5):
    """A handcrafted lock (no bundle): one model per donor; RNA picks respond `diff` more than drug-and-dose."""
    lock = tmp / "lock"
    lock.mkdir()
    rows, resp = [], []
    for i, diff in enumerate(diffs):
        m, d = f"M{1000 + i}", f"D{500 + i}"
        panel = [f"BRD-K{10000000 + j:08d}" for j in range(10)]
        for c in panel:
            rows.append([m, d, "panel", 0, c])
        for meth, comps in (("rna", panel[0:3]), ("drug_and_dose", panel[3:6]),
                            ("constant_profile", panel[3:6]), ("wrong_donor", panel[3:6])):
            for k, c in enumerate(comps, 1):
                rows.append([m, d, meth, k, c])
        vals = {c: -0.5 for c in panel}
        for c in panel[3:6]:
            vals[c] = -1.0
        for c in panel[0:3]:
            vals[c] = -1.0 + diff
        for c in panel[6:9]:
            vals[c] = -1.0 - oracle_gap
        for c, v in vals.items():
            resp.append([m, c, "0.625", "120", f"{v:.5f}", "3", "yes"])
    with open(lock / "predictions.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["model_code", "donor_group_code", "method", "pick_rank", "compound_id"])
        w.writerows(rows)
    record = {"format": ps.RECORD_FORMAT, "study": "partner-validation-1", "created_utc": T0.isoformat(),
              "sap_sha256": ps.sha256_file(ps.SAP_PATH),
              "code_sha256": {n: ps.sha256_file(ROOT / "src" / n) for n in
                              ("partner_study.py", "partner_feasibility.py", "cell_pick_predict.py")},
              "predictions": {"file": "predictions.csv", "sha256": ps.sha256_file(lock / "predictions.csv")},
              "synthetic": True}
    (lock / "record.json").write_text(json.dumps(record))
    receipt = ps.make_receipt(lock / "record.json", "SYNTHETIC", now=T0 + dt.timedelta(hours=1))
    (tmp / "receipt.json").write_text(json.dumps(receipt))
    with open(tmp / "resp.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["model_code", "compound_id", "concentration_um", "exposure_h", "log2_fold_change",
                    "n_replicates", "qc_pass"])
        w.writerows(resp)
    return lock


class LockAndScore(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def _score(self, diffs, released=None):
        lock = _write_lock(self.tmp, diffs)
        return ps.score(lock, self.tmp / "receipt.json", self.tmp / "resp.csv",
                        (released or T0 + dt.timedelta(days=10)).isoformat())

    def test_receipt_cannot_precede_record(self):
        lock = _write_lock(self.tmp, [0.0] * 3)
        with self.assertRaises(ps.StudyError):
            ps.make_receipt(lock / "record.json", now=T0 - dt.timedelta(hours=1))

    def test_release_before_acknowledgement_refused(self):
        with self.assertRaisesRegex(ps.StudyError, "released before"):
            self._score([0.0] * 3, released=T0 + dt.timedelta(minutes=30))

    def test_changed_predictions_refused(self):
        lock = _write_lock(self.tmp, [0.0] * 3)
        with open(lock / "predictions.csv", "a") as fh:
            fh.write("M1000,D500,rna,4,BRD-K99999999\n")
        with self.assertRaisesRegex(ps.StudyError, "predictions.csv changed"):
            ps.score(lock, self.tmp / "receipt.json", self.tmp / "resp.csv", (T0 + dt.timedelta(days=1)).isoformat())

    def test_changed_record_refused(self):
        lock = _write_lock(self.tmp, [0.0] * 3)
        rec = json.loads((lock / "record.json").read_text())
        rec["created_utc"] = (T0 - dt.timedelta(days=1)).isoformat()
        (lock / "record.json").write_text(json.dumps(rec))
        with self.assertRaisesRegex(ps.StudyError, "record changed"):
            ps.score(lock, self.tmp / "receipt.json", self.tmp / "resp.csv", (T0 + dt.timedelta(days=1)).isoformat())

    def test_changed_plan_refused(self):
        lock = _write_lock(self.tmp, [0.0] * 3)
        rec = json.loads((lock / "record.json").read_text())
        rec["sap_sha256"] = "0" * 64
        (lock / "record.json").write_text(json.dumps(rec))
        receipt = ps.make_receipt(lock / "record.json", now=T0 + dt.timedelta(hours=1))
        (self.tmp / "receipt.json").write_text(json.dumps(receipt))
        with self.assertRaisesRegex(ps.StudyError, "analysis plan changed"):
            ps.score(lock, self.tmp / "receipt.json", self.tmp / "resp.csv", (T0 + dt.timedelta(days=1)).isoformat())

    def test_fewer_than_20_donor_groups_is_pilot_only(self):
        r = self._score([-0.2 + 0.01 * i for i in range(10)])
        self.assertEqual(r["primary"]["verdict"], "pilot only: report estimates, no conclusion")

    def test_clear_benefit_with_controls(self):
        r = self._score([-0.2 + 0.01 * (i % 5) for i in range(24)])
        self.assertTrue(r["primary"]["verdict"].startswith("RNA-guided picking is better"))
        self.assertLess(r["primary"]["rna_minus_drug_and_dose_95"]["upper"], 0)

    def test_small_benefit_flagged_below_mcid(self):
        r = self._score([-0.02 + 0.002 * (i % 5) for i in range(24)])
        self.assertIn("smaller than the minimum difference", r["primary"]["verdict"])

    def test_equivalence(self):
        r = self._score([0.01 * ((i % 5) - 2) for i in range(24)])
        self.assertEqual(r["primary"]["verdict"], "no practically meaningful benefit (equivalence)")

    def test_worse(self):
        r = self._score([0.2 + 0.01 * (i % 5) for i in range(24)])
        self.assertEqual(r["primary"]["verdict"], "RNA-guided picking is worse")

    def test_incomplete_panel_excluded_and_counted(self):
        lock = _write_lock(self.tmp, [-0.1] * 21)
        lines = (self.tmp / "resp.csv").read_text().splitlines()
        (self.tmp / "resp.csv").write_text("\n".join(lines[:-1]) + "\n")   # drop one outcome of the last model
        r = ps.score(lock, self.tmp / "receipt.json", self.tmp / "resp.csv", (T0 + dt.timedelta(days=1)).isoformat())
        self.assertEqual(r["models_excluded_incomplete_panel"], 1)
        self.assertEqual(r["models_scored"], 20)

    def test_t_quantile_without_scipy(self):
        # textbook values: t(0.975, 19) = 2.0930, t(0.95, 9) = 1.8331, t(0.975, 1) = 12.706
        self.assertAlmostEqual(ps.t_ppf(0.975, 19), 2.0930, places=3)
        self.assertAlmostEqual(ps.t_ppf(0.95, 9), 1.8331, places=3)
        self.assertAlmostEqual(ps.t_ppf(0.975, 1), 12.706, places=2)

    def test_regret_and_active_share(self):
        r = self._score([0.0] * 20)
        self.assertAlmostEqual(r["secondary"]["regret_vs_best_3"]["drug_and_dose"], 0.5, places=4)
        self.assertEqual(r["secondary"]["share_donor_groups_with_active_pick"]["rna"], 1.0)


@unittest.skipUnless(BUNDLE.exists(), "frozen cell-pick bundle not present (kept outside Git)")
class WithFrozenBundle(unittest.TestCase):
    def test_rehearsal_end_to_end(self):
        tmp = Path(tempfile.mkdtemp())
        try:
            r = ps.rehearse(BUNDLE, tmp, n_donors=8)
            self.assertTrue(r["synthetic"])
            self.assertEqual(r["verdict"], "pilot only: report estimates, no conclusion")
            self.assertTrue(r["early_release"].startswith("refused"))
            rec = json.loads((tmp / "lock" / "record.json").read_text())
            self.assertTrue(rec["no_outcome_read"])
            self.assertEqual(rec["bundle"]["arrays_sha256"], ps.sap()["frozen_model"]["arrays_sha256"])
        finally:
            shutil.rmtree(tmp)

    def test_predict_refuses_when_outcomes_present(self):
        tmp = Path(tempfile.mkdtemp())
        try:
            pf.synthetic_example(tmp / "p", n_donors=4, bundle=BUNDLE)
            (tmp / "p" / "tumour_response.csv").write_text("model_code\n")
            with self.assertRaisesRegex(ps.StudyError, "outcomes must not be in the directory"):
                ps.predict(tmp / "p", BUNDLE, tmp / "lock")
        finally:
            shutil.rmtree(tmp)

    def test_bundle_check_counts_supported_compounds(self):
        tmp = Path(tempfile.mkdtemp())
        try:
            pf.synthetic_example(tmp / "p", bundle=BUNDLE)
            r = pf.check(tmp / "p", BUNDLE)
            self.assertTrue(r["ok"], r["problems"])
            self.assertEqual(set(r["summary"]["panel_rows_by_support"]), {"supported"})
            self.assertTrue(r["summary"]["genes"]["meets_coverage_rule"])
        finally:
            shutil.rmtree(tmp)


if __name__ == "__main__":
    unittest.main(verbosity=1)
