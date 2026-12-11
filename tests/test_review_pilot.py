"""Tests for the expert-review pilot (src/helios_review_pilot.py).

Synthetic fixture only: the reviews below are made-up test inputs that exercise the code paths. They are not
expert labels for any real question and nothing here is written to the real pilot history."""
import copy
import json
import os
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))

import helios_evidence2_integrity as hi  # noqa: E402
import helios_review as hr  # noqa: E402
import helios_review_pilot as pilot  # noqa: E402
import test_helios_evidence2_integrity as fx  # noqa: E402

PERSON = {"name": "Test Reviewer", "highest_degree": "PhD", "field_of_expertise": "tumour immunology",
          "years_research_experience": 7, "conflicts_of_interest": "None", "attestation": True}
SUPPORTED = {"labels": {"C1": "supports", "C2": "irrelevant"}, "verdict": "supported", "directness": "measured",
             "missing": None, "confidence": "high", "seconds_spent": 600}
INSUFFICIENT = {"labels": {"C1": "related_not_applicable", "C2": "irrelevant"}, "verdict": "insufficient",
                "directness": None, "missing": "Synthetic test note.", "confidence": "medium", "seconds_spent": 900,
                "question_issue": "question_ambiguous"}


class Pilot(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.build, self.exp, self.lib = fx.build_fixture(self.tmp)
        for c in self.lib["claims"]:                       # give the synthetic entries evidence categories
            c["domain"] = "alpha" if c["id"] in ("d0", "d1") else "beta"
        self.plan_dir = self.tmp / "pilot-plan"
        self.plan_dir.mkdir()
        self.store = self.tmp / "pilot-store"
        self.sel = pilot.select(self.ctx(), n=4, min_per_domain=1)
        (self.plan_dir / "selection.json").write_text(json.dumps(self.sel, indent=1) + "\n")
        shutil.copy(pilot.PLAN_DIR / "plan.json", self.plan_dir / "plan.json")
        shutil.copy(pilot.PLAN_DIR / "plan.md", self.plan_dir / "plan.md")
        self._env = mock.patch.dict(os.environ, {"QHL_REQUIRE_HUMAN_KEYS": ""})
        self._env.start()

    def tearDown(self):
        self._env.stop()
        shutil.rmtree(self.tmp, ignore_errors=True)

    def ctx(self):
        return hi.Ctx(build=self.build, library=copy.deepcopy(self.lib), legacy=copy.deepcopy(fx.LEGACY),
                      expected=fx.EXPECTED, exp=self.exp, write_files=1)

    def review(self):
        return pilot.PilotReview(self.store, plan_dir=self.plan_dir, ctx=self.ctx())

    def reviewers(self, rv, *ids):
        codes = {}
        for rid in ids:
            codes[rid] = rv.register(dict(PERSON, reviewer_id=rid))["access_code"]
            rv.verify_reviewer(rid, "Coordinator", "public record checked")
        return codes

    # ---------------------------------------------------------------- selection
    def test_selection_is_deterministic_and_balanced(self):
        again = pilot.select(self.ctx(), n=4, min_per_domain=1)
        self.assertEqual(again, self.sel)
        qids = [q["qid"] for q in self.sel["questions"]]
        self.assertEqual(len(qids), 4)
        self.assertTrue(all(q.startswith("dev_") for q in qids), "legacy questions are excluded")
        self.assertEqual(self.sel["balance"]["domains"], 2)
        self.assertEqual(len({q["study_family"] for q in self.sel["questions"]}), 4)
        self.assertNotIn("intended", json.dumps(self.sel["questions"]), "no per-question intended verdict")
        self.assertNotIn("question", self.sel["questions"][0], "no question text in the selection")

    def test_committed_selection_and_plan_are_consistent(self):
        plan = json.loads((pilot.PLAN_DIR / "plan.json").read_text())
        sel = json.loads((pilot.PLAN_DIR / "selection.json").read_text())
        self.assertEqual(sel["selected"], 40)
        self.assertEqual(len({q["qid"] for q in sel["questions"]}), 40)
        self.assertEqual(len({q["study_family"] for q in sel["questions"]}), 40)
        self.assertEqual(sel["balance"]["domains"], 12)
        self.assertNotIn("intended", json.dumps(sel["questions"]))
        rule = plan["decision_rule"]
        self.assertEqual((rule["proceed_alpha"], rule["proceed_lower_bound"], rule["rethink_below_alpha"]),
                         (0.67, 0.50, 0.40))
        md = (pilot.PLAN_DIR / "plan.md").read_text()
        for token in ("0.67", "0.50", "0.40", "36/40", "20 min"):
            self.assertIn(token, md)
        if (ROOT / ".data-cache" / "evlib2" / "judge_in_dev_0.json").exists():   # private cache present
            self.assertEqual(pilot.select(), sel, "the committed selection is reproducible from the cache")

    # ---------------------------------------------------------------- registration
    def test_reviews_refused_until_registered_and_after_a_plan_change(self):
        rv = self.review()
        self.reviewers(rv, "rev-a")
        q = rv.packets.order[0]
        with self.assertRaisesRegex(hr.ReviewRefused, "not registered"):
            rv.submit("rev-a", q, SUPPORTED)
        with self.assertRaisesRegex(hr.ReviewRefused, "already has events"):
            pilot.register("Coordinator", self.plan_dir, self.store)     # registering after reviewers joined
        shutil.rmtree(self.store)
        pilot.register("Coordinator", self.plan_dir, self.store)
        with self.assertRaisesRegex(hr.ReviewRefused, "already registered"):
            pilot.register("Coordinator", self.plan_dir, self.store)
        rv = self.review()
        self.reviewers(rv, "rev-a")
        rv.submit("rev-a", q, SUPPORTED)
        plan = json.loads((self.plan_dir / "plan.json").read_text())
        plan["decision_rule"]["proceed_alpha"] = 0.5                     # weakening the rule after the fact
        (self.plan_dir / "plan.json").write_text(json.dumps(plan))
        self.reviewers(rv, "rev-b")
        with self.assertRaisesRegex(hr.ReviewRefused, "plan.json changed after registration"):
            rv.submit("rev-b", q, SUPPORTED)

    # ---------------------------------------------------------------- separation
    def test_pilot_reviews_never_become_answer_keys(self):
        pilot.register("Coordinator", self.plan_dir, self.store)
        rv = self.review()
        self.reviewers(rv, "rev-a", "rev-b")
        for q in rv.packets.order:
            rv.submit("rev-a", q, SUPPORTED)
            rv.submit("rev-b", q, SUPPORTED)
        with self.assertRaisesRegex(hr.ReviewRefused, "never become answer keys"):
            rv.export_keys()
        with self.assertRaisesRegex(hr.ReviewRefused, "never become answer keys"):
            rv.install_keys(build=self.build)
        self.assertFalse((self.build / "key-sources-dev.json").exists())
        self.assertEqual(set(rv.packets.order), {q["qid"] for q in self.sel["questions"]})
        self.assertEqual(list(rv.packets.pools), ["pilot-1"])

    def test_changed_judging_inputs_are_refused(self):
        p = self.build / "judge_in_dev_0.json"
        items = json.loads(p.read_text())
        items[0]["question"] += " (edited)"
        p.write_text(json.dumps(items))
        with self.assertRaises(hr.ReviewRefused):
            self.review().packets

    # ---------------------------------------------------------------- measures
    def test_report_measures_time_disagreement_missing_evidence_and_feedback(self):
        pilot.register("Coordinator", self.plan_dir, self.store)
        rv = self.review()
        self.reviewers(rv, "rev-a", "rev-b", "rev-c")
        qs = rv.packets.order
        rv.submit("rev-a", qs[0], SUPPORTED)
        rv.submit("rev-b", qs[0], SUPPORTED)
        rv.submit("rev-a", qs[1], SUPPORTED)
        rv.submit("rev-b", qs[1], INSUFFICIENT)
        with self.assertRaises(hr.ReviewRefused):
            rv.submit("rev-c", qs[2], dict(SUPPORTED, question_issue="not-a-flag"))
        rv.record_feedback("rev-a", "Synthetic feedback text for the test.", "Coordinator")
        rep = pilot.report(rv)
        self.assertEqual(rep["questions"], 4)
        self.assertEqual(rep["questions_with_two_original_reviews"], 2)
        self.assertEqual(rep["disagreement_frequency"]["verdict"], {"questions": 1, "of": 2})
        self.assertEqual(rep["minutes_per_review"]["n"], 4)
        self.assertEqual(rep["minutes_per_review"]["median"], 10.0)        # 10, 10, 10 and 15 minutes
        self.assertEqual(rep["missing_evidence"], {"insufficient_original_reviews": 1, "with_a_note": 1})
        self.assertEqual(rep["question_issues"].get("question_ambiguous"), 1)
        self.assertEqual(rep["reviewer_feedback_received"], 1)
        self.assertEqual(rep["decision"], "incomplete")                  # fewer than 36 doubly reviewed
        text = json.dumps(rep)
        for leak in ("rev-a", "rev-b", "Synthetic feedback", "Synthetic test note", "Test Reviewer"):
            self.assertNotIn(leak, text)
        self.assertEqual(rep["registration_problems"], [])

    def test_feedback_is_hidden_from_the_page_history(self):
        rv = self.review()
        self.reviewers(rv, "rev-a")
        rv.record_feedback("rev-a", "Synthetic feedback.", "Coordinator")
        rows = rv.history_view()["events"]
        self.assertEqual(rows[0]["type"], "reviewer_feedback")
        self.assertEqual(rows[0]["actor"], "coordinator")
        self.assertNotIn("Synthetic feedback", json.dumps(rv.history_view()))

    def test_workspace_serves_the_pilot_as_a_separate_study(self):
        import workspace
        self.assertIsInstance(workspace.review_factory("pilot-1")(), pilot.PilotReview)
        self.assertNotIsInstance(workspace.review_factory("benchmark")(), pilot.PilotReview)
        self.assertNotEqual(pilot.STORE, hr.STORE)


if __name__ == "__main__":
    unittest.main()
