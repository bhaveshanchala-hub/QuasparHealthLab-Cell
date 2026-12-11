"""Regression tests for three independently reproduced defects in the evidence-library-2 benchmark.

A. Reviewer independence: disagreement details leaked to anyone; an original reviewer could change an answer
   after a disagreement existed and make it disappear without adjudication; agreement used revised reviews.
B. Human-only keys: QHL_REQUIRE_HUMAN_KEYS=1 was checked but freeze_keys still froze automated keys; an
   environment change silently weakened a registered experiment; a frozen ledger could be overwritten;
   exported keys were not checked against the current review history.
C. Conflicting evidence: derive_keys cleared supporting and contradicting entries when the verdict was
   insufficient, so genuinely applicable conflicting evidence became a negative retrieval example.

Synthetic fixture only (no private data). Each test was written to fail on the code before the fix."""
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

import helios_evidence2 as he2  # noqa: E402
import helios_evidence2_integrity as hi  # noqa: E402
import helios_review as hr  # noqa: E402
import test_helios_evidence2_integrity as fx  # noqa: E402

PERSON = {"name": "A. Reviewer", "highest_degree": "PhD", "field_of_expertise": "tumour immunology",
          "years_research_experience": 9, "conflicts_of_interest": "None", "attestation": True}
SUPPORTED = {"labels": {"C1": "supports", "C2": "irrelevant"}, "verdict": "supported", "directness": "measured",
             "missing": None, "confidence": "high"}
INSUFFICIENT = {"labels": {"C1": "related_not_applicable", "C2": "irrelevant"}, "verdict": "insufficient",
                "directness": None, "missing": "A study in patients' tumour tissue.", "confidence": "medium"}
CONFLICT = {"labels": {"C1": "supports", "C2": "contradicts"}, "verdict": "insufficient", "directness": None,
            "missing": "A larger study resolving the disagreement.", "confidence": "medium"}


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.build, self.exp, self.lib = fx.build_fixture(self.tmp)
        self.store = self.tmp / "review"
        self.rv = hr.Review(self.store, packets=hr.Packets("dev", self.ctx()))
        self.qids = self.rv.packets.order
        self.codes = {}
        self._env = mock.patch.dict(os.environ, {"QHL_REQUIRE_HUMAN_KEYS": ""})
        self._env.start()

    def tearDown(self):
        self._env.stop()
        shutil.rmtree(self.tmp, ignore_errors=True)

    def ctx(self):
        return hi.Ctx(build=self.build, library=copy.deepcopy(self.lib), legacy=copy.deepcopy(fx.LEGACY),
                      expected=fx.EXPECTED, exp=self.exp, write_files=1, review_store=self.store)

    def reviewer(self, rid, verified=True):
        rec = self.rv.register(dict(PERSON, reviewer_id=rid))
        self.codes[rid] = rec["access_code"]
        if verified:
            self.rv.verify_reviewer(rid, "Coordinator", "CV checked")
        return rid


# ------------------------------------------------------------------------------------------------- A
class ReviewerIndependence(Base):
    def disagreement(self):
        a, b, c, d = (self.reviewer(x) for x in ("rev-a", "rev-b", "rev-c", "rev-d"))
        q = self.qids[0]
        self.rv.submit(a, q, SUPPORTED)
        self.rv.submit(b, q, INSUFFICIENT)
        return a, b, c, d, q

    def test_disagreement_details_only_for_the_assigned_adjudicator(self):
        a, b, c, d, q = self.disagreement()
        for who in (a, b, c, d):                         # nobody is assigned yet: nobody sees decisions
            self.assertNotIn("labels", json.dumps(self.rv.disagreements(who)), who)
        with self.assertRaises(hr.ReviewRefused):
            self.rv.assign_adjudicator(q, a, by="Coordinator")      # reviewed it: not eligible
        self.rv.assign_adjudicator(q, c, by="Coordinator")
        self.assertEqual([x["qid"] for x in self.rv.disagreements(c)], [q])
        self.assertIn("labels", json.dumps(self.rv.disagreements(c)))
        for who in (a, b, d):                            # original reviewers and others still see nothing
            self.assertEqual(self.rv.disagreements(who), [], who)
        with self.assertRaises(hr.ReviewRefused):
            self.rv.adjudicate(d, q, dict(SUPPORTED, rationale="The deciding entry measured the same context."))
        self.rv.adjudicate(c, q, dict(SUPPORTED, rationale="The deciding entry measured the same context."))
        self.assertEqual(self.rv.status(self.rv.state(), q), "adjudicated")

    def test_original_reviewer_cannot_change_answer_after_another_review_exists(self):
        a, b, c, d, q = self.disagreement()
        for who, payload in ((b, SUPPORTED), (a, INSUFFICIENT)):
            with self.assertRaises(hr.ReviewRefused):
                self.rv.submit(who, q, payload)                     # resubmitting is not a correction
            with self.assertRaises(hr.ReviewRefused):
                self.rv.correct(who, q, dict(payload, reason="changed my mind"))
        self.assertEqual(self.rv.status(self.rv.state(), q), "disagreement")

    def test_corrections_are_separate_and_initial_agreement_uses_originals(self):
        a, b = self.reviewer("rev-a"), self.reviewer("rev-b")
        q = self.qids[0]
        first = self.rv.submit(a, q, INSUFFICIENT)
        with self.assertRaises(hr.ReviewRefused):
            self.rv.correct(a, q, SUPPORTED)                        # a correction needs a reason
        corr = self.rv.correct(a, q, dict(SUPPORTED, reason="Mislabelled C1 before anyone else reviewed."))
        self.assertEqual(corr["type"], "review_corrected")
        self.assertEqual(corr["payload"]["corrects"], first["hash"])
        self.rv.submit(b, q, SUPPORTED)
        st = self.rv.state()
        self.assertEqual(st["reviews"][q][a]["original"]["verdict"], "insufficient")
        self.assertEqual(st["reviews"][q][a]["corrections"][0]["verdict"], "supported")
        ag = self.rv.agreement()
        self.assertEqual(ag["verdict"]["percent_all_agree"], 0.0)  # original independent reviews
        self.assertEqual(self.rv.status(st, q), "disagreement")    # a corrected review goes to adjudication

    def test_access_codes_authenticate_reviewers(self):
        a = self.reviewer("rev-a")
        self.rv.authenticate(a, self.codes[a])
        for bad in ("", "wrong", self.codes[a][:-1]):
            with self.assertRaises(hr.ReviewRefused):
                self.rv.authenticate(a, bad)
        self.assertNotIn(self.codes[a], self.rv.history.path.read_text())   # only a hash is stored


# ------------------------------------------------------------------------------------------------- B
class HumanOnlyPolicy(Base):
    def test_freeze_refuses_automated_keys_when_humans_are_required(self):
        with mock.patch.dict(os.environ, {"QHL_REQUIRE_HUMAN_KEYS": "1"}):
            r = hi.freeze_keys(self.ctx(), "dev")
        self.assertFalse(r["frozen"])
        self.assertFalse(hi.ledger_path(self.ctx(), "dev").exists())

    def test_manifest_policy_cannot_be_weakened_by_the_environment(self):
        hi.set_policy(self.ctx(), human_keys_required=True, by="Coordinator")
        r = hi.check("keys:dev", self.ctx(), require_human=False)
        self.assertFalse(r["ok"])
        self.assertTrue(r["info"]["policy"]["human_keys_required"])
        self.assertFalse(hi.freeze_keys(self.ctx(), "dev")["frozen"])
        with self.assertRaises(SystemExit):
            hi.set_policy(self.ctx(), human_keys_required=False, by="Someone")

    def test_frozen_ledger_cannot_be_overwritten(self):
        self.assertTrue(hi.freeze_keys(self.ctx(), "dev")["frozen"])
        before = hi.ledger_path(self.ctx(), "dev").read_bytes()
        r = hi.freeze_keys(self.ctx(), "dev")
        self.assertFalse(r["frozen"])
        self.assertEqual(hi.ledger_path(self.ctx(), "dev").read_bytes(), before)

    def test_policy_recorded_at_freezing_survives_an_environment_change(self):
        self.human_keys_everywhere()
        with mock.patch.dict(os.environ, {"QHL_REQUIRE_HUMAN_KEYS": "1"}):
            self.assertTrue(hi.freeze_keys(self.ctx(), "dev")["frozen"], hi.check("keys:dev", self.ctx())["problems"])
        led = json.loads(hi.ledger_path(self.ctx(), "dev").read_text())
        self.assertTrue(led["policy"]["human_keys_required"])
        r = hi.check("frozen:dev", self.ctx())                       # environment variable now unset
        self.assertTrue(r["info"]["policy"]["human_keys_required"])

    def human_keys_everywhere(self):
        a, b = self.reviewer("rev-a"), self.reviewer("rev-b")
        for q in self.qids:
            self.rv.submit(a, q, SUPPORTED)
            self.rv.submit(b, q, SUPPORTED)
        self.rv.export_keys()
        self.rv.install_keys(build=self.build, replace_automated=True)

    def test_install_refuses_an_export_that_no_longer_matches_the_history(self):
        a, b = self.reviewer("rev-a"), self.reviewer("rev-b")
        for q in self.qids:
            self.rv.submit(a, q, SUPPORTED)
            self.rv.submit(b, q, SUPPORTED)
        self.rv.export_keys()
        kp = self.store / "keys" / "judge_dev_0.json"
        keys = json.loads(kp.read_text())
        keys[0]["verdict"], keys[0]["labels"]["C1"], keys[0]["directness"] = "insufficient", "irrelevant", None
        keys[0]["missing"] = "forged"
        kp.write_text(json.dumps(keys, indent=1) + "\n")
        pp = self.store / "keys" / "provenance_dev_0.json"
        prov = json.loads(pp.read_text())
        prov["key_file_sha256"] = hi.sha_file(kp)                    # a consistent forgery of the export
        pp.write_text(json.dumps(prov))
        with self.assertRaises(hr.ReviewRefused):
            self.rv.install_keys(build=self.build, replace_automated=True)

    def test_freeze_rechecks_installed_human_keys_against_the_history(self):
        self.human_keys_everywhere()
        kp = self.build / "judge_dev_0.json"
        keys = json.loads(kp.read_text())
        keys[0]["missing"] = "edited after installation"
        kp.write_text(json.dumps(keys, indent=1) + "\n")
        sp = self.build / "key-sources-dev.json"
        src = json.loads(sp.read_text())
        src["dev_0"]["key_sha256"] = hi.sha_file(kp)                  # forged consistently in the build
        sp.write_text(json.dumps(src))
        pv = self.build / "key-provenance" / "provenance_dev_0.json"
        prov = json.loads(pv.read_text())
        prov["key_file_sha256"] = hi.sha_file(kp)
        pv.write_text(json.dumps(prov))
        r = hi.freeze_keys(self.ctx(), "dev")
        self.assertFalse(r["frozen"])
        self.assertTrue(any("review history" in p for p in r["problems"]), r["problems"])


# ------------------------------------------------------------------------------------------------- C
class ConflictingEvidence(Base):
    def keys_with_conflict(self):
        kp = self.build / "judge_dev_0.json"
        keys = json.loads(kp.read_text())
        keys[0].update(labels={"C1": "supports", "C2": "contradicts"}, verdict="insufficient", directness=None,
                       missing="Two applicable studies disagree.")
        keys[1].update(labels={"C1": "related_not_applicable", "C2": "irrelevant"}, verdict="insufficient",
                       directness=None, missing="Nothing applicable.")
        kp.write_text(json.dumps(keys))
        with mock.patch.object(he2, "BUILD", self.build):
            return he2.derive_keys("dev"), keys[0]["qid"], keys[1]["qid"]

    def test_conflicting_applicable_entries_stay_relevant(self):
        derived, conflict_q, empty_q = self.keys_with_conflict()
        k = derived[conflict_q]
        self.assertEqual(k["verdict"], "insufficient")              # 3. sufficiency: withheld
        self.assertEqual(len(k["supports"]), 1)                      # 2. stance: kept
        self.assertEqual(len(k["contradicts"]), 1)
        self.assertTrue(k["stance_conflict"])
        q = {"id": conflict_q, "key": k, "conclusion": "x"}
        self.assertEqual(he2.key_relevant(q), set(k["supports"]) | set(k["contradicts"]))   # 1. relevance
        self.assertEqual(he2.key_relevant({"id": empty_q, "key": derived[empty_q]}), set())

    def test_scoring_separates_retrieval_from_sufficiency(self):
        derived, conflict_q, empty_q = self.keys_with_conflict()
        cq = {"id": conflict_q, "key": derived[conflict_q], "conclusion": "x"}
        eq = {"id": empty_q, "key": derived[empty_q], "conclusion": "x"}
        rel = sorted(he2.key_relevant(cq))
        shows = {"decline": False, "cited": rel, "verdict": "insufficient"}
        declines = {"decline": True, "cited": [], "verdict": "insufficient"}
        concludes = {"decline": False, "cited": rel, "verdict": "supported"}
        self.assertTrue(he2.correct_decision(cq, shows))             # showing the conflicting evidence is right
        self.assertTrue(he2.correct_verdict(cq, shows))
        self.assertFalse(he2.correct_decision(cq, declines))         # hiding applicable evidence is a miss
        self.assertFalse(he2.correct_verdict(cq, concludes))         # concluding is unsupported
        m = he2.metrics([cq, eq], {conflict_q: {"x": shows}, empty_q: {"x": declines}}, "x")
        self.assertEqual(m["evidence_retrieval_top1"]["n"], 1)       # the conflict question has evidence
        self.assertEqual(m["correct_abstention_rate"]["n"], 1)       # only the empty one should be declined
        self.assertEqual(m["questions_with_conflicting_evidence"]["n"], 1)
        self.assertEqual(m["questions_with_conflicting_evidence"]["verdict_accuracy"]["rate"], 1.0)

    def test_reviewers_can_withhold_a_verdict_without_hiding_stance(self):
        a = self.reviewer("rev-a")
        self.rv.submit(a, self.qids[0], CONFLICT)                    # both stances, verdict withheld
        b = self.reviewer("rev-b")
        with self.assertRaises(hr.ReviewRefused):                   # concluding over a conflict needs a reason
            self.rv.submit(b, self.qids[0], dict(CONFLICT, verdict="supported", directness="measured"))
        self.rv.submit(b, self.qids[0], dict(CONFLICT, verdict="supported", directness="measured",
                                              comment="C2 used a cell line; C1 measured patient tissue directly."))


if __name__ == "__main__":
    unittest.main(verbosity=1)
