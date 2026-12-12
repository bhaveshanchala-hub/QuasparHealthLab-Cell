"""Regression tests for the Zhao 2026 importer and the separately versioned ELISPOT endpoint model.

The reconciliation tests require the licensed workbook under .data-cache/ and are skipped when it is absent
(as on CI). The encoder/model/identity tests run on tiny synthetic targets and are always on.
"""
import copy
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import zhao2026 as z            # noqa: E402
import vaccine_case as vc       # noqa: E402

HAVE_XLSX = z.CANONICAL_XLSX.exists()


def _syn_target(row, patient, responder, N=100.0, O=0.2, P=1.5, Q=0.8, R=0.2, S=0.2, T=-0.5, U=0.6,
                ratio=None, censored=False):
    preds = {"E": "SNV", "F": "AAAAAAAAA", "G": "AAAAAAAAV", "H": "9", "I": "5", "J": "0.1",
             "K": "HLA-A02:01", "L": "10", "M": "500",
             "N": str(N), "O": str(O), "P": str(P), "Q": str(Q), "R": str(R), "S": str(S),
             "T": str(T), "U": str(U)}
    from collections import OrderedDict
    return OrderedDict([
        ("source_row", row), ("peptide_id", str(row)), ("patient", patient),
        ("patient_grouping", "explicit"), ("cancer_type", "Test"),
        ("elspot_ratio", ratio), ("elspot_censored_ge5", censored), ("responder", responder),
        ("predictors", OrderedDict(preds)),
    ])


def _syn_cohort(n_patients=12, per=8):
    targets = []
    row = 3
    for pi in range(1, n_patients + 1):
        for j in range(per):
            # make a few responders, correlated loosely with presentation score U
            U = 0.9 if (pi + j) % 3 == 0 else 0.3
            responder = (pi + j) % 3 == 0
            targets.append(_syn_target(row, str(pi), responder, U=U, N=50.0 + 5 * j))
            row += 1
    return targets


class ZhaoModel(unittest.TestCase):
    def test_every_predictor_is_documented_with_unit_and_direction(self):
        for col, spec in z.PREDICTORS.items():
            self.assertTrue(spec.get("name"), col)
            self.assertTrue(spec.get("unit"), col)
            self.assertIn("direction", spec, col)
        # the outcome column is NOT in the predictor set
        self.assertNotIn(z.COL_OUTCOME, z.PREDICTORS)

    def test_outcome_parsing_threshold_and_ge5_sentinel(self):
        self.assertEqual(z._parse_outcome("1.99")[2], False)
        self.assertEqual(z._parse_outcome("2.0")[2], True)
        r, cens, resp = z._parse_outcome("≥5.0")
        self.assertTrue(cens and resp and r is None)

    def test_encoder_never_reads_the_outcome(self):
        t = _syn_target(3, "1", True, ratio=9.9)
        feats = z.encode_row_features(t["predictors"])
        self.assertEqual(set(feats), set(z.MODEL_FEATURES))
        # mutate the outcome; features must be identical
        t2 = copy.deepcopy(t); t2["elspot_ratio"] = 0.0; t2["responder"] = False
        self.assertEqual(feats, z.encode_row_features(t2["predictors"]))

    def test_fit_verify_and_tamper_detection(self):
        model = z.fit_endpoint_model(_syn_cohort())
        self.assertEqual(model["format"], z.ZHAO_MODEL_FORMAT)
        self.assertGreater(model["n_train_targets"], 0)
        ok, reason = z.verify_zhao_model(model)
        self.assertTrue(ok, reason)
        bad = copy.deepcopy(model); bad["weights"]["stability"] += 0.1
        self.assertFalse(z.verify_zhao_model(bad)[0])

    def test_separate_identity_from_tesla_recognition_model(self):
        model = z.fit_endpoint_model(_syn_cohort())
        # the TESLA recognition loader must reject the Zhao endpoint model (different format id)
        self.assertFalse(vc.verify_genuine_model(model)[0])
        self.assertEqual(model["provenance"]["training_manifest"]["doi"], z.SOURCE["doi"])

    def test_apply_requires_a_verified_model(self):
        model = z.fit_endpoint_model(_syn_cohort())
        bad = copy.deepcopy(model); bad["bias"] += 1.0        # breaks the fingerprint
        with self.assertRaises(z.ZhaoError):
            z.apply_endpoint_model(bad, _syn_cohort(2, 3))

    def test_binding_only_comparator_orientation(self):
        targets = [_syn_target(3, "1", False, N=10.0), _syn_target(4, "1", False, N=1000.0)]
        bo = z.binding_only_scores(targets)
        self.assertGreater(bo[3], bo[4])                       # stronger binder (lower nM) ranks higher


@unittest.skipUnless(HAVE_XLSX, "licensed Zhao workbook not present")
class ZhaoReconcile(unittest.TestCase):
    def test_reconciles_published_quantities(self):
        rep = z.reconcile()
        self.assertTrue(rep["reconciles"], rep["checks"])
        self.assertEqual(rep["n_targets"], 2317)
        self.assertEqual(rep["n_patients"], 352)
        self.assertEqual(rep["n_responders"], 313)
        self.assertEqual(rep["n_responders_ge5_sentinel"], 55)
        self.assertEqual(rep["unparseable_outcome_rows"], [])

    def test_orphan_rows_preserved_attributed_and_excluded(self):
        rep = z.reconcile()
        self.assertEqual(rep["orphan_rows"]["rows"], [1614, 1615, 1616, 1617, 1618, 1619, 1620, 1621])
        self.assertEqual(rep["orphan_rows"]["excluded_from_primary"], ["219"])

    def test_all_targets_kept_and_outcome_is_label_only(self):
        targets = z.read_targets()
        self.assertEqual(len(targets), 2317)
        # every model feature is derivable without the outcome
        feats = z.encode_row_features(targets[0]["predictors"])
        self.assertEqual(set(feats), set(z.MODEL_FEATURES))


if __name__ == "__main__":
    unittest.main(verbosity=2)
