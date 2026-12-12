"""Regression test for the weights proof (src/vaccine_weights_proof.py), deliverable 2.

CI-safe: it points QHL_REAL_MODEL_PATH at a temp file so load_real_model finds no licensed artifact and the
proof writes a deterministic model/2 there; all three surfaces (in-process page, CLI subprocess, exported
lock) then demonstrably read that ONE identical file. The test asserts: the model provenance is reported
(cohort, endpoint, feature definitions, learned weights, artifact hash); every candidate score and the final
top three agree across page, CLI and lock; and flipping held-out outcomes leaves the saved weights, the scores
and the picks unchanged.
"""
import os
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import vaccine_weights_proof as wp   # noqa: E402


class WeightsProof(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.work_dir = Path(self._tmp.name) / "wd"
        self.model_path = Path(self._tmp.name) / "model" / "shared-model.json"
        self._prev = os.environ.get("QHL_REAL_MODEL_PATH")
        os.environ["QHL_REAL_MODEL_PATH"] = str(self.model_path)   # no licensed artifact -> deterministic model

    def tearDown(self):
        if self._prev is None:
            os.environ.pop("QHL_REAL_MODEL_PATH", None)
        else:
            os.environ["QHL_REAL_MODEL_PATH"] = self._prev
        self._tmp.cleanup()

    def test_all_surfaces_agree_and_outcomes_cannot_move_the_picks(self):
        rep = wp.prove(self.work_dir)
        # real artifact absent here -> verification pending, deterministic model used for the software check
        self.assertFalse(rep["real_model_available"])
        self.assertIn("PENDING", rep["real_model_verification"])
        # provenance is fully reported
        prov = rep["model_provenance"]
        self.assertEqual(prov["model_version"], "qhl-vaccine-benchmark-model/2")
        self.assertIn("endpoint", prov)
        self.assertIn("binding_strength", prov["feature_definitions"])
        self.assertIn("binding_strength", prov["learned_weights"])
        self.assertEqual(len(prov["content_sha256"]), 64)
        self.assertEqual(len(prov["artifact_file_sha256"]), 64)
        # the three surfaces agree on every candidate score, both top-threes and the model fingerprint
        par = rep["parity"]
        self.assertTrue(par["per_candidate_scores_page_equals_cli"], rep)
        self.assertTrue(par["qhl_top3_page_cli_lock_equal"], rep)
        self.assertTrue(par["binding_top3_page_cli_lock_equal"], rep)
        self.assertTrue(par["model_fingerprint_page_cli_lock_equal"], rep)
        self.assertTrue(par["all_surfaces_agree"], rep)
        # the exported lock carries the picks, and the case record carries the lock
        self.assertTrue(rep["export_has_lock"])
        # held-out outcomes changed, yet weights/scores/picks are unchanged
        inv = rep["held_out_invariance"]
        self.assertTrue(inv["held_out_outcomes_changed"])
        self.assertTrue(inv["scores_unchanged"], rep)
        self.assertTrue(inv["picks_unchanged"], rep)
        self.assertTrue(inv["artifact_file_sha256_unchanged"], rep)


if __name__ == "__main__":
    unittest.main(verbosity=2)
