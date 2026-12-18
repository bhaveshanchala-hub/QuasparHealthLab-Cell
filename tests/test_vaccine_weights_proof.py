"""Regression test for the weights proof (src/vaccine_weights_proof.py), deliverable 2, with the Part-1
provenance fix.

CI-safe: QHL_REAL_MODEL_PATH points at a temp file, so no licensed artifact is read.

Two modes are covered:
  * clean install (no genuine model at the path): the proof must NOT install a placeholder at that path; a
    coded case reports the ranking unavailable on all three surfaces (page, CLI, export); locking is refused;
    and a deterministic placeholder is isolated to a fixture and rejected even when planted at the model path.
  * genuine model present (a stamped shared-model/2 fixture at the path): all three surfaces agree on every
    candidate score, both top-threes and the model fingerprint; flipping held-out outcomes moves nothing; and
    the placeholder is still rejected.
"""
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import vaccine_weights_proof as wp   # noqa: E402
import vaccine_case as vc            # noqa: E402


def _genuine_fixture_model():
    """A stamped shared-model/2 fixture (clearly labelled as a unit-test cohort) that passes
    verify_genuine_model, so the genuine code path can be exercised without the licensed TESLA data."""
    m = wp._deterministic_fallback_model()
    m["n_train_candidates"] = 10
    manifest = {
        "source": "unit-test fixture cohort (NOT a real model)",
        "endpoint": "existing recognition (test)",
        "n_train_candidates": 10,
        "features": list(m["features"]),
    }
    return vc.stamp_genuine_model(m, manifest)


class WeightsProofCleanInstall(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.work_dir = Path(self._tmp.name) / "wd"
        self.model_path = Path(self._tmp.name) / "model" / "shared-model.json"
        self._prev = os.environ.get("QHL_REAL_MODEL_PATH")
        os.environ["QHL_REAL_MODEL_PATH"] = str(self.model_path)   # no artifact at this path

    def tearDown(self):
        if self._prev is None:
            os.environ.pop("QHL_REAL_MODEL_PATH", None)
        else:
            os.environ["QHL_REAL_MODEL_PATH"] = self._prev
        self._tmp.cleanup()

    def test_no_placeholder_installed_and_ranking_unavailable_everywhere(self):
        rep = wp.prove(self.work_dir)
        self.assertEqual(rep["mode"], "clean-install (no genuine model)")
        self.assertFalse(rep["real_model_available"])
        self.assertIn("PENDING", rep["real_model_verification"])
        # the proof must NOT have written any model to the (overridden) real-model path
        self.assertFalse(self.model_path.exists(), "prove() planted a model at the canonical path")
        # ranking withheld on all three surfaces; locking refused; evidence matrix still rendered
        un = rep["ranking_unavailable_across_surfaces"]
        self.assertFalse(un["page_supported"])
        self.assertFalse(un["cli_supported"])
        self.assertFalse(un["export_supported"])
        self.assertTrue(un["all_three_surfaces_withhold_ranking"], rep)
        self.assertTrue(un["lock_refused"], rep)
        self.assertTrue(un["evidence_matrix_still_rendered"], rep)
        # the placeholder is isolated to a fixture and rejected, including when planted at the model path
        rej = rep["placeholder_isolated_and_rejected"]
        self.assertTrue(rej["fixture_path_is_isolated"], rep)
        self.assertTrue(rej["placeholder_rejected_in_process"], rep)
        self.assertTrue(rej["coded_case_ranking_unavailable_when_placeholder_is_at_model_path"], rep)
        self.assertTrue(rej["coded_case_flagged_artifact_present_but_rejected"], rep)

    def test_planted_placeholder_at_path_is_rejected_by_load_real_model(self):
        # Simulate the OLD bug's residue: a deterministic placeholder sitting at the real-model path.
        self.model_path.parent.mkdir(parents=True, exist_ok=True)
        self.model_path.write_text(json.dumps(wp._deterministic_fallback_model(), indent=1))
        self.assertIsNone(vc.load_real_model(), "a placeholder at the model path must not load as real")
        model, status = vc.real_model_diagnosis()
        self.assertIsNone(model)
        self.assertTrue(status.startswith("rejected"), status)


class WeightsProofGenuine(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.work_dir = Path(self._tmp.name) / "wd"
        self.model_path = Path(self._tmp.name) / "model" / "shared-model.json"
        self.model_path.parent.mkdir(parents=True, exist_ok=True)
        self.model_path.write_text(json.dumps(_genuine_fixture_model(), indent=1))
        self._prev = os.environ.get("QHL_REAL_MODEL_PATH")
        os.environ["QHL_REAL_MODEL_PATH"] = str(self.model_path)

    def tearDown(self):
        if self._prev is None:
            os.environ.pop("QHL_REAL_MODEL_PATH", None)
        else:
            os.environ["QHL_REAL_MODEL_PATH"] = self._prev
        self._tmp.cleanup()

    def test_all_surfaces_agree_and_outcomes_cannot_move_the_picks(self):
        rep = wp.prove(self.work_dir)
        self.assertEqual(rep["mode"], "genuine model verified")
        self.assertTrue(rep["real_model_available"])
        # provenance is fully reported, including the genuine stamp and that the fingerprint recomputes
        prov = rep["model_provenance"]
        self.assertEqual(prov["model_version"], "qhl-vaccine-benchmark-model/2")
        self.assertEqual(prov["provenance_kind"], "genuine")
        self.assertTrue(prov["fingerprint_recomputes"], rep)
        self.assertIn("binding_strength", prov["feature_definitions"])
        self.assertIn("binding_strength", prov["learned_weights"])
        self.assertEqual(len(prov["content_sha256"]), 64)
        # the three surfaces agree on every candidate score, both top-threes and the model fingerprint
        par = rep["parity"]
        self.assertTrue(par["per_candidate_scores_page_equals_cli"], rep)
        self.assertTrue(par["qhl_top3_page_cli_lock_equal"], rep)
        self.assertTrue(par["binding_top3_page_cli_lock_equal"], rep)
        self.assertTrue(par["model_fingerprint_page_cli_lock_equal"], rep)
        self.assertTrue(par["all_surfaces_agree"], rep)
        self.assertTrue(rep["export_has_lock"])
        # held-out outcomes changed, yet weights/scores/picks are unchanged
        inv = rep["held_out_invariance"]
        self.assertTrue(inv["held_out_outcomes_changed"])
        self.assertTrue(inv["scores_unchanged"], rep)
        self.assertTrue(inv["picks_unchanged"], rep)
        self.assertTrue(inv["artifact_file_sha256_unchanged"], rep)
        # even with a genuine model present, the deterministic placeholder is still rejected
        self.assertTrue(rep["placeholder_isolated_and_rejected"]["placeholder_rejected_in_process"], rep)


if __name__ == "__main__":
    unittest.main(verbosity=2)
