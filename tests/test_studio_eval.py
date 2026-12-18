"""The product-value harness must measure the software and never invent a researcher.

Run directly:  python tests/test_studio_eval.py
"""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import studio_eval as se  # noqa: E402


class Harness(unittest.TestCase):
    def test_ordering_matches_the_engine_on_every_input_shape(self):
        out = se.ordering_consistency()
        self.assertEqual(out["passed"], out["cases"], out["failures"])
        self.assertGreaterEqual(out["cases"], 8)
        methods = {c["method"] for c in out["detail"]}
        self.assertIn("binding_nm", methods)
        self.assertIn("binding_rank", methods)
        self.assertIn("case_order", methods)          # the mixed-scale refusal

    def test_shown_evidence_is_the_recorded_evidence(self):
        out = se.evidence_fidelity()
        self.assertEqual(out["mismatched"], 0, out["problems"])
        self.assertGreater(out["measurements_checked"], 100)
        self.assertEqual(out["accuracy"], 1.0)

    def test_absent_measurements_are_reported_and_never_called_negative(self):
        out = se.missing_detection()
        self.assertTrue(out["correct"])
        self.assertTrue(out["every_candidate_reports_the_absent_display_assay"])
        self.assertTrue(out["never_called_negative"])

    def test_a_contradiction_is_never_silently_resolved(self):
        out = se.conflict_detection()
        self.assertFalse(out["silently_resolved"])

    def test_citations_always_carry_an_identifier_and_verification(self):
        out = se.citation_integrity()
        self.assertEqual(out["identifier_rate"], 1.0)
        self.assertEqual(out["verified_rate"], 1.0)
        self.assertGreater(out["passages"], 30)

    def test_off_topic_questions_are_declined(self):
        out = se.retrieval_discrimination()
        self.assertEqual(out["declined_off_topic"], out["off_topic"])
        self.assertEqual(out["answered_on_topic"], out["on_topic"])
        self.assertTrue(out["separated"])


class NoFabricatedResearchers(unittest.TestCase):
    def test_the_record_states_that_no_researcher_has_used_this_build(self):
        human = se.run()["human_evaluation"]
        self.assertFalse(human["run"])
        self.assertEqual(human["participants"], 0)
        self.assertIn("No researcher has used this build", human["statement"])

    def test_the_harness_reports_machine_time_only(self):
        out = se.system_latency()
        self.assertIn("No human timing is recorded here", out["note"])
        for key in out:
            self.assertNotIn("researcher", key)
            self.assertNotIn("minutes_saved", key)

    def test_no_measure_claims_a_clinical_or_efficacy_result(self):
        banned = ("efficacy", "survival", "tumor destruction", "tumour destruction", "cure", "response_rate")
        text = repr(se.run()).lower()
        for word in banned:
            self.assertNotIn(word, text, f"the record must not claim {word}")


if __name__ == "__main__":
    unittest.main()
