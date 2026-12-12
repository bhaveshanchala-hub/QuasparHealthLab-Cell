"""Regression tests for the pre-registered Zhao held-out evaluation (src/zhao_eval.py).

CI-safe: the plan, split, eligibility, tie-handling and decision-rule wiring are tested on a synthetic cohort.
A workbook-gated test checks the committed real run reproduces and lands on the published negative result.
"""
import sys
import unittest
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import zhao_eval as ze         # noqa: E402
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


class Plan(unittest.TestCase):
    def test_plan_has_preregistered_fields(self):
        p = ze.plan()
        for k in ("primary_endpoint", "comparator", "challenger", "split", "eligibility", "tie_handling",
                  "improvement_rule", "excluded_from_primary", "retrieval_exclusions"):
            self.assertIn(k, p)
        self.assertEqual(p["seed"], ze.SEED)
        self.assertEqual(p["budget"], 3)
        self.assertIn("219", p["excluded_from_primary"])


class SplitAndEligibility(unittest.TestCase):
    def test_split_is_deterministic_and_whole_patient(self):
        pats = [str(i) for i in range(1, 60)]
        dev1, held1 = ze.assign_split(pats)
        dev2, held2 = ze.assign_split(pats)
        self.assertEqual((dev1, held1), (dev2, held2))
        self.assertEqual(set(dev1) & set(held1), set())          # no patient in both arms
        self.assertEqual(set(dev1) | set(held1), set(pats))

    def test_eligibility_is_prediction_time_only(self):
        resp = _t(3, "1", True, N=50.0)
        nonresp = _t(4, "1", False, N=50.0)
        self.assertTrue(ze._eligible(resp) and ze._eligible(nonresp))   # outcome does not affect eligibility
        no_binding = _t(5, "1", True, N=50.0); no_binding["predictors"]["N"] = ""
        self.assertFalse(ze._eligible(no_binding))

    def test_tiebreak_prefers_stronger_binder_then_row(self):
        a = _t(10, "1", False, N=5.0)
        b = _t(11, "1", False, N=500.0)
        # equal score -> stronger binder (a) ranks first
        picks = ze._rank_top([b, a], {10: 1.0, 11: 1.0}, budget=1)
        self.assertEqual(picks[0]["source_row"], 10)


class RunWiring(unittest.TestCase):
    def test_run_on_synthetic_cohort_structure_and_reproducibility(self):
        targets = _cohort()
        r1 = ze.run_evaluation(targets=targets)
        r2 = ze.run_evaluation(targets=targets)
        self.assertEqual(r1["frozen_picks_before_scoring"], r2["frozen_picks_before_scoring"])
        self.assertEqual(r1["primary_result"], r2["primary_result"])
        pr = r1["primary_result"]
        # denominator counts only patients with >3 eligible targets
        self.assertGreaterEqual(pr["denominator_patients_gt3_eligible"], 1)
        # gained + lost + ties == denominator
        self.assertEqual(pr["patients_gained"] + pr["patients_lost"] + pr["ties"],
                         pr["denominator_patients_gt3_eligible"])
        # decision rule is a pure function of the reported numbers
        expect = bool(pr["difference_pct_points"] >= ze.MCID_PCT_POINTS and pr["ci_excludes_zero"]
                      and pr["difference_pct_points"] > 0)
        self.assertEqual(pr["decision_show_learned_by_default"], expect)
        # model trained only on dev patients; training patient list matches the dev arm
        self.assertEqual(r1["model"]["training_patients"], r1["split"]["dev_patients"])

    def test_small_patients_reported_separately(self):
        # a cohort where every patient has exactly 3 eligible targets -> all "small", denominator 0
        targets, row = [], 3
        for pi in range(1, 20):
            for j in range(3):
                targets.append(_t(row, str(pi), (pi % 4 == 0), N=20.0 + j))
                row += 1
        r = ze.run_evaluation(targets=targets)
        self.assertEqual(r["primary_result"]["denominator_patients_gt3_eligible"], 0)
        self.assertGreaterEqual(r["small_patients_reported_separately"]["n_patients_le3_eligible"], 1)


@unittest.skipUnless(HAVE_XLSX, "licensed Zhao workbook not present")
class RealRun(unittest.TestCase):
    def test_real_run_reproduces_and_is_a_negative_result(self):
        r = ze.run_evaluation()
        pr = r["primary_result"]
        self.assertEqual(r["split"]["n_patients_total"], 351)
        self.assertEqual(pr["denominator_patients_gt3_eligible"], 80)
        # committed pre-registration => the learned ranking does NOT meet the improvement bar
        self.assertFalse(pr["decision_show_learned_by_default"])
        self.assertFalse(pr["ci_excludes_zero"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
