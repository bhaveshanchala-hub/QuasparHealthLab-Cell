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


class CasePageExample(unittest.TestCase):
    """Part 4: the case-page held-out example and its graceful degradation."""

    def test_held_out_example_is_traceable_and_scored_as_rank(self):
        targets = _cohort()
        ex = ze.held_out_example(targets=targets)
        self.assertTrue(ex["available"])
        # both frozen shortlists, each at most the budget, each row traceable to its source worksheet row
        for key in ("learned_shortlist", "binding_shortlist"):
            self.assertLessEqual(len(ex[key]), ze.BUDGET)
            for i, row in enumerate(ex[key]):
                self.assertEqual(row["rank_position"], i + 1)
                for f in ("source_row", "peptide_id", "measured_outcome", "is_responder", "source"):
                    self.assertIn(f, row)
                self.assertIn(str(row["source_row"]), row["source"])
        # score is labelled a RANK, never a probability (calibration not evaluated)
        self.assertIn("RANK", ex["score_label"])
        self.assertIn("not a probability", ex["score_label"])
        # shortlists_differ flag is exactly the row-list comparison
        lr = [r["source_row"] for r in ex["learned_shortlist"]]
        br = [r["source_row"] for r in ex["binding_shortlist"]]
        self.assertEqual(ex["shortlists_differ"], lr != br)

    def test_recovered_outcomes_match_the_shortlist_rows(self):
        targets = _cohort()
        ex = ze.held_out_example(targets=targets)
        by_responder = {r["source_row"]: r["is_responder"] for r in ex["learned_shortlist"] + ex["binding_shortlist"]}
        rec = ex["recovered_outcomes"]
        learned_rows = [r["source_row"] for r in ex["learned_shortlist"]]
        binding_rows = [r["source_row"] for r in ex["binding_shortlist"]]
        self.assertEqual(rec["learned_recovered_a_responder"], any(by_responder[r] for r in learned_rows))
        self.assertEqual(rec["binding_recovered_a_responder"], any(by_responder[r] for r in binding_rows))
        # the listed recovered rows are exactly the responder rows inside each shortlist
        self.assertEqual(rec["learned_responder_rows"], [r for r in learned_rows if by_responder[r]])

    def test_payload_degrades_gracefully_without_the_workbook(self):
        if HAVE_XLSX:
            self.skipTest("workbook present; graceful-degradation path not exercised")
        payload = ze.case_page_payload()
        self.assertFalse(payload["available"])
        self.assertIn("plan", payload)                       # the pre-registered plan is still shown
        self.assertEqual(payload["plan"]["budget"], 3)


@unittest.skipUnless(HAVE_XLSX, "licensed Zhao workbook not present")
class CasePagePayloadReal(unittest.TestCase):
    def test_payload_defaults_to_binding_on_the_negative_result(self):
        payload = ze.case_page_payload()
        self.assertTrue(payload["available"])
        # the pre-registered improvement bar was missed, so binding remains the default
        self.assertEqual(payload["default_method"], "binding")
        self.assertFalse(payload["primary_result"]["decision_show_learned_by_default"])
        self.assertTrue(payload["example"]["available"])
        # every example row traces to a worksheet source row
        for row in payload["example"]["learned_shortlist"] + payload["example"]["binding_shortlist"]:
            self.assertIn("worksheet row", row["source"])


class ExploratoryDiagnostics(unittest.TestCase):
    """Part 1: the exploratory diagnostics are internally consistent and scored from the FROZEN selections."""

    def test_diagnostics_are_consistent_on_synthetic_cohort(self):
        r = ze.run_evaluation(targets=_cohort())
        d = r["exploratory_diagnostics"]
        pr = r["primary_result"]
        n = pr["denominator_patients_gt3_eligible"]
        self.assertEqual(d["denominator_primary_patients"], n)
        # no-responder + with-responder partitions the primary patients
        self.assertEqual(d["patients_with_no_responsive_target"]
                         + d["patients_with_at_least_one_responsive_target"], n)
        # forced-win + decidable partitions the with-responder patients
        self.assertEqual(d["patients_any_three_selections_recover"]
                         + d["patients_where_a_different_three_could_change_coverage"],
                         d["patients_with_at_least_one_responsive_target"])
        # uniform-random coverage is a probability
        self.assertTrue(0.0 <= d["uniform_random_expected_coverage_at_3"] <= 1.0)
        # identical-set count never exceeds the denominator
        self.assertLessEqual(d["identical_selected_sets_learned_vs_binding"], n)

    def test_scoring_reads_frozen_selections_not_a_rerank(self):
        # coverage must equal the number of frozen top-3 lists containing a responder
        targets = _cohort()
        r = ze.run_evaluation(targets=targets)
        by_row = {t["source_row"]: t for t in targets}
        frozen = r["frozen_picks_before_scoring"]
        cov_l = sum(1 for s in frozen.values() if any(by_row[x]["responder"] for x in s["learned_top3"]))
        n = r["primary_result"]["denominator_patients_gt3_eligible"]
        self.assertAlmostEqual(r["primary_result"]["coverage_at_3_learned"], cov_l / n, places=6)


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

    def test_exploratory_diagnostics_reproduce_the_independent_audit(self):
        d = ze.run_evaluation()["exploratory_diagnostics"]
        self.assertEqual(d["total_eligible_targets_primary"], 585)
        self.assertEqual(d["patients_with_no_responsive_target"], 53)
        self.assertEqual(d["patients_with_at_least_one_responsive_target"], 27)
        self.assertEqual(d["patients_any_three_selections_recover"], 6)
        self.assertEqual(d["patients_where_a_different_three_could_change_coverage"], 21)
        self.assertAlmostEqual(d["uniform_random_expected_coverage_at_3"], 0.2479, places=4)
        self.assertEqual(d["identical_selected_sets_learned_vs_binding"], 22)
        self.assertEqual(d["total_responsive_targets_recovered_learned"], 33)
        self.assertEqual(d["total_responsive_targets_recovered_binding"], 34)
        # the direction the note describes: learned covers MORE patients but recovers FEWER total responders
        self.assertGreater(d["total_responsive_targets_recovered_binding"],
                           d["total_responsive_targets_recovered_learned"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
