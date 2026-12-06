"""Unit tests for the TESLA retrospective-ranking feasibility planner. No licensed data, no network."""
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import vaccine_feasibility as vf  # noqa: E402


class Recovered(unittest.TestCase):
    def test_all_hits_in_budget(self):
        r, n = vf._recovered([5, 4, 3, 2, 1], [True, True, True, False, False], 3, np.random.default_rng(0))
        self.assertEqual((r, n), (3.0, 3))

    def test_no_hits_in_budget(self):
        r, n = vf._recovered([5, 4, 3, 2, 1], [False, False, False, True, True], 3, np.random.default_rng(0))
        self.assertEqual((r, n), (0.0, 2))

    def test_tie_at_boundary_is_fractional(self):
        # top (score 9) certain and not recognized; 2 slots among 4 tied at 5, 2 recognized -> 2*2/4 = 1.0
        r, n = vf._recovered([9, 5, 5, 5, 5], [False, True, True, False, False], 3, np.random.default_rng(0))
        self.assertAlmostEqual(r, 1.0)
        self.assertEqual(n, 2)


class Budget(unittest.TestCase):
    def test_reference_and_ceiling(self):
        patients = [
            {"patient": "A", "recognized": [True, False, False, False], "scores": {"m": [1.0, 0, 0, 0]}},
            {"patient": "B", "recognized": [True] * 5, "scores": {"m": [5, 4, 3, 2, 1]}},
        ]
        out = vf.budget_of_three(patients, ["m"], budget=3)
        a, b = out["per_patient"]
        self.assertEqual((a["random_pick"], a["ceiling"], a["m"]), (0.75, 1.0, 1.0))
        self.assertEqual((b["m"], b["ceiling"], b["random_pick"]), (3.0, 3.0, 3.0))
        self.assertEqual(out["summary"]["m"]["total_recovered"], 4.0)


class Paired(unittest.TestCase):
    def test_unit_is_patient(self):
        patients = vf.synthetic_fixture()
        p = vf.paired_advantage(patients, "composite", "binding_baseline")
        self.assertEqual(p["resampling_unit"], "patient")
        self.assertEqual(p["n_patients"], vf.TESLA_PATIENTS)
        self.assertEqual(len(p["per_patient_diffs"]), vf.TESLA_PATIENTS)
        self.assertLessEqual(p["ci95"][0], p["observed_mean_diff_per_patient"])
        self.assertGreaterEqual(p["ci95"][1], p["observed_mean_diff_per_patient"])


class Fixture(unittest.TestCase):
    def test_matches_public_marginals_only(self):
        patients = vf.synthetic_fixture()
        self.assertEqual(len(patients), vf.TESLA_PATIENTS)
        total = sum(len(p["recognized"]) for p in patients)
        pos = sum(int(np.sum(p["recognized"])) for p in patients)
        self.assertEqual(total, vf.TESLA_CANDIDATES)
        self.assertEqual(pos, vf.TESLA_POSITIVES)

    def test_composite_beats_shuffled(self):
        patients = vf.synthetic_fixture()
        out = vf.budget_of_three(patients, ["composite", "shuffled_control"])
        self.assertGreater(out["summary"]["composite"]["total_recovered"],
                           out["summary"]["shuffled_control"]["total_recovered"])


class Audit(unittest.TestCase):
    def test_verdict_is_cautious(self):
        f = vf.feasibility()
        self.assertEqual(f["n_patients"], 6)
        self.assertIn("not powered", f["verdict"].lower())
        self.assertEqual(f["base_recognition_rate"], round(37 / 608, 4))

    def test_audit_commits_no_data(self):
        a = vf.audit_record()
        self.assertTrue(a["committed_data"].startswith("none"))
        self.assertEqual(a["design"]["public_marginals"]["candidates"], 608)
        self.assertEqual(len(a["design_sha256"]), 64)


if __name__ == "__main__":
    unittest.main(verbosity=2)
