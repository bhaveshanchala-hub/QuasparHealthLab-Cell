"""Tests for the independent expert review (src/helios_review.py) on a synthetic benchmark (no private data):
blinding, validation, verification, agreement, adjudication, the hash-chained history and the human-key
export kept apart from automated keys."""
import copy
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))

import helios_evidence2_integrity as hi  # noqa: E402
import helios_review as hr  # noqa: E402
import test_helios_evidence2_integrity as fx  # noqa: E402

PERSON = {"name": "A. Reviewer", "highest_degree": "PhD", "field_of_expertise": "tumour immunology",
          "years_research_experience": 9, "conflicts_of_interest": "None", "attestation": True}
SUPPORTED = {"labels": {"C1": "supports", "C2": "irrelevant"}, "verdict": "supported", "directness": "measured",
             "missing": None, "confidence": "high"}
INSUFFICIENT = {"labels": {"C1": "related_not_applicable", "C2": "irrelevant"}, "verdict": "insufficient",
                "directness": None, "missing": "A study in patients' tumour tissue.", "confidence": "medium"}


def synthetic_review(tmp):
    build, exp, lib = fx.build_fixture(tmp)
    ctx = hi.Ctx(build=build, library=copy.deepcopy(lib), legacy=copy.deepcopy(fx.LEGACY), expected=fx.EXPECTED,
                 exp=exp, write_files=1, review_store=tmp / "review")
    return hr.Review(tmp / "review", packets=hr.Packets("dev", ctx)), build


class ExpertReview(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.rv, self.build = synthetic_review(self.tmp)
        self.qids = self.rv.packets.order

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def reviewer(self, rid, verified=True):
        self.rv.register(dict(PERSON, reviewer_id=rid))
        if verified:
            self.rv.verify_reviewer(rid, "Coordinator", "CV and publication record checked")
        return rid

    # --- packets -------------------------------------------------------------------------------
    def test_packet_is_blinded(self):
        p = self.rv.packets.packet(self.qids[0])
        self.assertEqual({c["label"] for c in p["candidates"]}, {"C1", "C2"})
        flat = json.dumps(p)
        for forbidden in ('"id"', '"seed"', '"intended"', '"study_family"', '"verdict"'):
            self.assertNotIn(forbidden, flat)
        self.assertNotIn("labels", flat)

    def test_packets_refuse_inconsistent_inputs(self):
        (self.build / "judge_map_dev.json").unlink()
        ctx = hi.Ctx(build=self.build, library=copy.deepcopy(fx.make_library()), legacy=copy.deepcopy(fx.LEGACY),
                     expected=fx.EXPECTED, exp=self.tmp / "exp", write_files=1)
        with self.assertRaises(hr.ReviewRefused):
            hr.Packets("dev", ctx)

    # --- registration and validation ----------------------------------------------------------------
    def test_registration_requires_attestation_and_unique_id(self):
        with self.assertRaises(hr.ReviewRefused):
            self.rv.register(dict(PERSON, reviewer_id="rev-a", attestation=False))
        with self.assertRaises(hr.ReviewRefused):
            self.rv.register(dict(PERSON, reviewer_id="Bad Id!"))
        self.reviewer("rev-a")
        with self.assertRaises(hr.ReviewRefused):
            self.rv.register(dict(PERSON, reviewer_id="rev-a"))

    def test_review_validation(self):
        r, q = self.reviewer("rev-a"), self.qids[0]
        bad = [dict(SUPPORTED, labels={"C1": "supports"}),                        # a candidate left unlabelled
               dict(SUPPORTED, labels={"C1": "agrees", "C2": "irrelevant"}),      # unknown label
               dict(SUPPORTED, verdict="contradicted"),                           # verdict not from the labels
               dict(SUPPORTED, directness=None),                                  # directness needed
               dict(INSUFFICIENT, directness="measured"),                         # directness not allowed
               dict(INSUFFICIENT, missing=""),                                    # say what is missing
               dict(SUPPORTED, confidence="certain")]
        for payload in bad:
            with self.assertRaises(hr.ReviewRefused, msg=payload):
                self.rv.submit(r, q, payload)
        with self.assertRaises(hr.ReviewRefused):
            self.rv.submit("nobody", q, SUPPORTED)
        self.assertEqual(self.rv.history.verify()["events"], 2)    # only registration + verification recorded

    # --- independence, counting, agreement ---------------------------------------------------------
    def test_unverified_reviews_do_not_count_and_reviews_stay_private(self):
        a, b = self.reviewer("rev-a"), self.reviewer("rev-b", verified=False)
        q = self.qids[0]
        self.rv.submit(a, q, SUPPORTED)
        self.rv.submit(b, q, SUPPORTED)
        st = self.rv.state()
        self.assertEqual(self.rv.status(st, q), "awaiting_reviews")
        self.assertIsNone(self.rv.reviewer_view("rev-c", q)["own_review"])
        view = json.dumps(self.rv.reviewer_view(b, q))
        self.assertNotIn("rev-a", view)
        self.rv.verify_reviewer(b, "Coordinator", "checked")
        self.assertEqual(self.rv.status(self.rv.state(), q), "agreed")

    def test_correction_is_separate_and_the_original_is_kept(self):
        a = self.reviewer("rev-a")
        q = self.qids[0]
        first = self.rv.submit(a, q, SUPPORTED)
        with self.assertRaises(hr.ReviewRefused):
            self.rv.submit(a, q, INSUFFICIENT)                                     # not a second original
        second = self.rv.correct(a, q, dict(INSUFFICIENT, reason="I misread the specimen of C1."))
        self.assertEqual(second["payload"]["corrects"], first["hash"])
        entry = self.rv.state()["reviews"][q][a]
        self.assertEqual((entry["original"]["verdict"], entry["current"]["verdict"]), ("supported", "insufficient"))
        self.assertEqual([e["type"] for e in self.rv.history.events()][-2:], ["review_submitted", "review_corrected"])

    def test_recusal_is_recorded_and_not_counted(self):
        a, b = self.reviewer("rev-a"), self.reviewer("rev-b")
        q = self.qids[0]
        with self.assertRaises(hr.ReviewRefused):
            self.rv.submit(a, q, {"recused": True})
        self.rv.submit(a, q, {"recused": True, "reason": "co-author of the source study"})
        self.rv.submit(b, q, SUPPORTED)
        self.assertEqual(len(self.rv.counted(self.rv.state(), q)), 1)
        self.assertNotIn(q, self.rv.queue(a))

    def test_disagreement_and_adjudication(self):
        a, b, c = self.reviewer("rev-a"), self.reviewer("rev-b"), self.reviewer("rev-c")
        u = self.reviewer("rev-u", verified=False)
        q = self.qids[0]
        self.rv.submit(a, q, SUPPORTED)
        self.rv.submit(b, q, INSUFFICIENT)
        self.assertEqual(self.rv.status(self.rv.state(), q), "disagreement")
        self.assertEqual(self.rv.disagreements(c), [])                             # not assigned yet
        self.rv.assign_adjudicator(q, c, by="Coordinator")
        d = self.rv.disagreements(c)[0]
        self.assertEqual(d["differs_on"], ["C1", "directness", "verdict"])
        self.assertNotIn("rev-a", json.dumps(d))                                    # anonymised
        decision = dict(SUPPORTED, rationale="The deciding entry measured the same context directly.")
        with self.assertRaises(hr.ReviewRefused):
            self.rv.adjudicate(a, q, decision)                                      # reviewed it
        with self.assertRaises(hr.ReviewRefused):
            self.rv.adjudicate(u, q, decision)                                      # not verified
        with self.assertRaises(hr.ReviewRefused):
            self.rv.adjudicate(c, q, dict(decision, rationale="ok"))                # no rationale
        with self.assertRaises(hr.ReviewRefused):
            self.rv.adjudicate(c, self.qids[1], decision)                           # nothing to resolve
        self.rv.adjudicate(c, q, decision)
        self.assertEqual(self.rv.status(self.rv.state(), q), "adjudicated")
        with self.assertRaises(hr.ReviewRefused):
            self.rv.correct(a, q, dict(INSUFFICIENT, reason="second thoughts afterwards"))   # locked

    def test_agreement_statistics(self):
        a, b = self.reviewer("rev-a"), self.reviewer("rev-b")
        for n, q in enumerate(self.qids):
            self.rv.submit(a, q, SUPPORTED)
            self.rv.submit(b, q, SUPPORTED if n % 2 == 0 else INSUFFICIENT)
        ag = self.rv.agreement()
        self.assertEqual(ag["verdict"]["units"], len(self.qids))
        self.assertEqual(ag["verdict"]["percent_all_agree"], 0.5)
        self.assertEqual(ag["verdict_by_reviewer_pair"][0]["questions"], len(self.qids))
        self.assertEqual(ag["candidate_labels"]["units"], 2 * len(self.qids))

    def test_statistics_match_hand_calculations(self):
        self.assertEqual(hr.cohen_kappa([("a", "a"), ("a", "b"), ("b", "b"), ("b", "b")]), 0.5)
        self.assertEqual(hr.krippendorff_alpha([["a", "a"], ["b", "b"], ["a", "b"]]), 0.4444)
        self.assertEqual(hr.krippendorff_alpha([["a", "a"], ["b", "b"]]), 1.0)
        self.assertIsNone(hr.krippendorff_alpha([["a", "a"], ["a", "a"]]))          # no variation: undefined
        self.assertIsNone(hr.cohen_kappa([]))

    # --- history ---------------------------------------------------------------------------------
    def _lines(self):
        return self.rv.history.path.read_text().splitlines()

    def _write(self, lines):
        self.rv.history.path.write_text("\n".join(lines) + "\n")

    def test_history_detects_edit_deletion_and_reordering(self):
        a = self.reviewer("rev-a")
        self.rv.submit(a, self.qids[0], SUPPORTED)
        self.rv.submit(a, self.qids[1], SUPPORTED)
        good = self._lines()
        self.assertTrue(self.rv.history.verify()["ok"])
        edited = json.loads(good[2])
        edited["payload"]["verdict"] = "contradicted"
        for lines, why in ((good[:2] + [json.dumps(edited)] + good[3:], "edited"),
                           (good[:2] + good[3:], "deleted"),
                           ([good[0], good[2], good[1]] + good[3:], "follow")):
            self._write(lines)
            chk = self.rv.history.verify()
            self.assertFalse(chk["ok"])
            self.assertIn(why, chk["first_problem"])
            with self.assertRaises(hr.ReviewRefused):
                self.rv.submit(a, self.qids[2], SUPPORTED)
        self._write(good)
        self.assertTrue(self.rv.history.verify()["ok"])

    # --- export ------------------------------------------------------------------------------------
    def test_export_only_complete_pools_and_never_into_the_build(self):
        a, b, c = self.reviewer("rev-a"), self.reviewer("rev-b"), self.reviewer("rev-c")
        before = {p.name: p.read_bytes() for p in self.build.glob("judge_dev_*.json")}
        pool0 = [it["qid"] for it in self.rv.packets.pools["dev_0"]]
        for q in pool0:
            self.rv.submit(a, q, SUPPORTED)
            self.rv.submit(b, q, INSUFFICIENT if q == pool0[0] else SUPPORTED)
        out = self.rv.export_keys()
        self.assertEqual(out["written"], [])                                          # one disagreement open
        self.rv.assign_open(by="Coordinator")
        self.rv.adjudicate(c, pool0[0], dict(INSUFFICIENT, rationale="Applicable entries are from mouse models only."))
        out = self.rv.export_keys()
        self.assertEqual(out["written"], ["judge_dev_0.json"])
        self.assertEqual(out["pools_waiting"], {"dev_1": 3})
        keys = json.loads((self.tmp / "review" / "keys" / "judge_dev_0.json").read_text())
        self.assertEqual(hi.judge_problems(self.rv.packets.pools["dev_0"], keys), [])
        self.assertEqual(keys[0]["verdict"], "insufficient")
        prov = json.loads((self.tmp / "review" / "keys" / "provenance_dev_0.json").read_text())
        self.assertEqual(prov["source"], "independent expert review (human)")
        self.assertEqual(prov["questions"][0]["basis"], "adjudicated")
        self.assertEqual(prov["history_head"], self.rv.history.verify()["head"])
        self.assertEqual(before, {p.name: p.read_bytes() for p in self.build.glob("judge_dev_*.json")})

    def _complete_pool(self, pool):
        a, b = "rev-a", "rev-b"
        for q in [it["qid"] for it in self.rv.packets.pools[pool]]:
            self.rv.submit(a, q, SUPPORTED)
            self.rv.submit(b, q, SUPPORTED)

    def _ctx(self):
        return hi.Ctx(build=self.build, library=copy.deepcopy(fx.make_library()), legacy=copy.deepcopy(fx.LEGACY),
                      expected=fx.EXPECTED, exp=self.tmp / "exp", write_files=1, review_store=self.tmp / "review")

    def test_install_human_keys_records_sources_and_archives_automated(self):
        self.reviewer("rev-a"), self.reviewer("rev-b")
        self._complete_pool("dev_0")
        self.rv.export_keys()
        automated = (self.build / "judge_dev_0.json").read_bytes()
        out = self.rv.install_keys(build=self.build)
        self.assertEqual(out["installed"], [])                                   # automated file present
        self.assertIn("dev_0", out["skipped"])
        out = self.rv.install_keys(build=self.build, replace_automated=True)
        self.assertEqual(out["installed"], ["judge_dev_0.json"])
        self.assertEqual((self.build / "automated-keys" / "judge_dev_0.json").read_bytes(), automated)
        self.assertEqual(self.rv.history.events()[-1]["type"], "keys_installed")
        r = hi.check("keys:dev", self._ctx())
        self.assertTrue(r["ok"], r["problems"])
        self.assertEqual(r["info"]["key_sources_dev"]["questions_by_source"], {hi.HUMAN: 3, hi.AUTOMATED: 3})
        r = hi.check("keys:dev", self._ctx(), require_human=True)
        self.assertFalse(r["ok"])
        self.assertTrue(any("automated answer keys" in p for p in r["problems"]))
        self._complete_pool("dev_1")
        self.rv.export_keys()
        self.rv.install_keys(build=self.build, replace_automated=True)
        self.assertTrue(hi.check("keys:dev", self._ctx(), require_human=True)["ok"])

    def test_installed_human_key_cannot_be_edited_or_installed_after_freezing(self):
        self.reviewer("rev-a"), self.reviewer("rev-b")
        self._complete_pool("dev_0")
        self.rv.export_keys()
        self.rv.install_keys(build=self.build, replace_automated=True)
        kp = self.build / "judge_dev_0.json"
        keys = json.loads(kp.read_text())
        keys[0]["missing"] = "edited by hand"
        kp.write_text(json.dumps(keys))
        r = hi.check("keys:dev", self._ctx())
        self.assertTrue(any("not the exported file" in p for p in r["problems"]), r["problems"])
        self.rv.install_keys(build=self.build, replace_automated=True)            # restore the exported file
        self.assertTrue(hi.freeze_keys(self._ctx(), "dev")["frozen"])
        with self.assertRaises(hr.ReviewRefused):
            self.rv.install_keys(build=self.build, replace_automated=True)

    def test_compare_automated_is_a_separate_report(self):
        a, b = self.reviewer("rev-a"), self.reviewer("rev-b")
        for q in self.qids:
            self.rv.submit(a, q, SUPPORTED)
            self.rv.submit(b, q, SUPPORTED)
        self.rv.export_keys()
        rep = hr.compare_automated(self.rv, build=self.build)
        self.assertIn("separate", rep["report"])
        self.assertEqual(rep["questions"], len(self.qids))
        self.assertEqual(rep["verdict"]["percent_agreement"], 1.0)


if __name__ == "__main__":
    unittest.main(verbosity=1)
