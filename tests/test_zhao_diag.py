#!/usr/bin/env python3
"""Regression tests for the Zhao model diagnostics (Part 5): are the weights learning, and are the frozen
predictions immune to held-out outcomes?

Synthetic-cohort tests run without the workbook. Workbook-gated tests check the real fitted model's
diagnostics (zero-weight features, learning + immutability, baselines read from the immutable primary).

Run directly:  python tests/test_zhao_diag.py
"""
import sys
import unittest
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import zhao2026 as z            # noqa: E402
import zhao_eval as ze          # noqa: E402
import zhao_diag as zd          # noqa: E402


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


def _cohort(n_patients=60, per=6):
    """Responders carry a stronger presentation_mhcflurry (U) so a learning model has real signal to find."""
    targets, row = [], 3
    for pi in range(1, n_patients + 1):
        for j in range(per):
            responder = (pi + j) % 4 == 0
            targets.append(_t(row, str(pi), responder, N=20.0 + 7 * j, U=0.85 if responder else 0.25))
            row += 1
    return targets


class PureDiagnostics(unittest.TestCase):
    def test_feature_definitions_cover_every_model_feature_with_units(self):
        defs = zd.feature_definitions()
        for f in z.MODEL_FEATURES:
            self.assertIn(f, defs)
            self.assertTrue(defs[f]["unit"])
            self.assertTrue(defs[f]["source_column"])

    def test_learning_test_detects_a_model_that_responds_to_training_data(self):
        dev, _, _, _ = zd._dev_held(targets=_cohort())
        l2, _ = ze._tune_l2(dev)
        lt = zd.learning_test(dev, l2)
        self.assertTrue(lt["weights_change_under_permuted_labels"])
        self.assertTrue(lt["weights_change_on_disjoint_training_half"])
        self.assertIn("learning", lt["verdict"])

    def test_immutability_frozen_predictions_ignore_flipped_outcomes(self):
        it = zd.immutability_test(targets=_cohort())
        self.assertTrue(it["frozen_predictions_unchanged_after_flipping_all_outcomes"])
        self.assertEqual(it["patients_whose_selections_changed"], [])

    def test_full_report_has_all_required_sections(self):
        rep = zd.diagnostics(targets=_cohort())
        for k in ("learned_weights", "zero_weight_features", "feature_definitions",
                  "weight_stability_across_dev_folds", "missing_data_sensitivity", "train_vs_validation",
                  "baselines", "version_provenance", "learning_test", "immutability_test"):
            self.assertIn(k, rep)
        # non-negative logistic: no weight is negative
        self.assertTrue(all(w >= -1e-9 for w in rep["learned_weights"].values()))


WB_PRESENT = z.CANONICAL_XLSX.exists()


@unittest.skipUnless(WB_PRESENT, "licensed Zhao workbook not present under .data-cache/")
class RealModel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rep = zd.diagnostics()

    def test_model_is_learning_and_predictions_are_immutable(self):
        self.assertIn("learning", self.rep["learning_test"]["verdict"])
        self.assertTrue(self.rep["immutability_test"]["frozen_predictions_unchanged_after_flipping_all_outcomes"])

    def test_some_features_receive_zero_weight(self):
        # the real fit is sparse: at least one feature is dropped to zero
        self.assertTrue(self.rep["zero_weight_features"])

    def test_baselines_match_the_immutable_primary_result(self):
        b = self.rep["baselines"]
        self.assertEqual(b["held_out_learned_coverage_at_3"], 0.275)
        self.assertEqual(b["held_out_binding_coverage_at_3"], 0.25)

    def test_training_uses_development_patients_only(self):
        tc = self.rep["training_cohort"]
        dev = set(tc["development_patients"])
        held = set(tc["held_out_patients_closed_to_tuning"])
        self.assertEqual(dev & held, set())   # no leakage between arms


if __name__ == "__main__":
    unittest.main(verbosity=2)
