"""Synthetic unit tests for the donor-signal diagnostic.

These do not download the PRISM or DepMap matrices. They exercise the pure
numerical helpers (dual ridge, cell-effect error, rank correlation, the
compound-dose table, training-only preprocessing, donor-grouped alpha
selection), the stricter v2 expression-claim rule, and the integrity of the
positive-control panel constants.
"""

import math
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import donor_signal_diagnostic as dsd  # noqa: E402


class DualRidgeTest(unittest.TestCase):
    def test_matches_primal_ridge(self):
        rng = np.random.default_rng(0)
        n, p = 20, 200  # p > n, the regime the dual form is for
        x = rng.standard_normal((n, p))
        y = rng.standard_normal(n)
        x_new = rng.standard_normal((7, p))
        alpha = 3.0
        predict = dsd._dual_ridge_fit(x, y, alpha)
        dual_pred = predict(x_new)
        primal_w = np.linalg.solve(x.T @ x + alpha * np.eye(p), x.T @ y)
        primal_pred = x_new @ primal_w
        self.assertTrue(np.allclose(dual_pred, primal_pred, atol=1e-6))

    def test_larger_alpha_shrinks_predictions(self):
        rng = np.random.default_rng(1)
        x = rng.standard_normal((15, 50))
        y = rng.standard_normal(15)
        x_new = rng.standard_normal((5, 50))
        small = dsd._dual_ridge_fit(x, y, 1.0)(x_new)
        large = dsd._dual_ridge_fit(x, y, 1e6)(x_new)
        self.assertLess(np.abs(large).mean(), np.abs(small).mean())


class CellEffectTest(unittest.TestCase):
    def test_constant_prediction_has_cell_effect_error_equal_to_centered_labels(self):
        # two compounds, one dose, three cells; a cell-constant prediction
        compound = np.array([0, 0, 0, 1, 1, 1])
        codes = np.array([0, 0, 0, 0, 0, 0])
        y = np.array([1.0, 2.0, 3.0, 0.0, 0.0, 6.0])
        pred = np.full(6, 5.0)  # constant -> predicted within-group deviation is 0
        mae, n_comp = dsd._cell_effect_mae(y, pred, compound, codes)
        # compound 0 deviations: [-1,0,1] -> mean abs = 2/3; compound 1: [-2,-2,4] -> 8/3
        self.assertEqual(n_comp, 2)
        self.assertAlmostEqual(mae, (2 / 3 + 8 / 3) / 2, places=6)

    def test_perfect_prediction_zero_error(self):
        compound = np.array([0, 0, 0])
        codes = np.array([0, 0, 0])
        y = np.array([1.0, 2.0, 9.0])
        mae, n = dsd._cell_effect_mae(y, y.copy(), compound, codes)
        self.assertAlmostEqual(mae, 0.0, places=9)
        self.assertEqual(n, 1)

    def test_singleton_group_excluded(self):
        compound = np.array([0, 1])
        codes = np.array([0, 0])
        y = np.array([1.0, 2.0])
        mae, n = dsd._cell_effect_mae(y, y, compound, codes)
        self.assertEqual(n, 0)
        self.assertTrue(math.isnan(mae))


class RankCorrelationTest(unittest.TestCase):
    def test_monotone_prediction_rho_one(self):
        compound = np.array([0, 0, 0, 0])
        codes = np.array([0, 0, 0, 0])
        y = np.array([1.0, 2.0, 3.0, 4.0])
        pred = np.array([10.0, 20.0, 30.0, 40.0])
        rho, n = dsd._rank_correlation(y, pred, compound, codes)
        self.assertEqual(n, 1)
        self.assertAlmostEqual(rho, 1.0, places=6)

    def test_reversed_prediction_rho_negative(self):
        compound = np.array([0, 0, 0, 0])
        codes = np.array([0, 0, 0, 0])
        y = np.array([1.0, 2.0, 3.0, 4.0])
        pred = -y
        rho, _ = dsd._rank_correlation(y, pred, compound, codes)
        self.assertAlmostEqual(rho, -1.0, places=6)


class CompoundDoseTableTest(unittest.TestCase):
    def test_median_and_fallback(self):
        responses = np.array([2.0, 4.0, 10.0, 100.0])
        compound = np.array([0, 0, 1, 0])
        codes = np.array([0, 0, 0, 1])
        mask = np.array([True, True, True, True])
        table, dose_table = dsd._compound_dose_table(responses, compound, codes, mask)
        self.assertAlmostEqual(table[0 * 8 + 0], 3.0)   # compound 0, dose 0: median(2,4)
        self.assertAlmostEqual(table[1 * 8 + 0], 10.0)  # compound 1, dose 0
        # an unseen compound falls back to the per-dose median
        rows = np.array([2])
        pred = dsd._predict_compound_dose(rows, np.array([0, 0, 5]), np.array([0, 0, 0]),
                                          {0 * 8 + 0: 3.0}, dose_table)
        self.assertTrue(np.isfinite(pred[0]))


class PreprocessingTest(unittest.TestCase):
    def test_fit_uses_training_rows_only(self):
        matrix = np.array([[1.0, 10.0],
                           [3.0, 30.0],
                           [1000.0, -1000.0]])  # row 2 is held out
        train = np.array([0, 1])
        med, mu, sd = dsd._standardize_fit(matrix, train)
        self.assertAlmostEqual(mu[0], 2.0)   # mean of rows 0,1 only
        self.assertAlmostEqual(mu[1], 20.0)
        design = dsd._design(matrix, np.array([0, 1]), np.array([0, 1]), med, mu, sd)
        self.assertTrue(np.allclose(design.mean(axis=0), 0.0, atol=1e-9))

    def test_imputation_fills_with_training_median(self):
        matrix = np.array([[1.0], [3.0], [np.nan]])
        train = np.array([0, 1])
        med, mu, sd = dsd._standardize_fit(matrix, train)
        design = dsd._design(matrix, np.array([2]), np.array([0]), med, mu, sd)
        self.assertTrue(np.isfinite(design[0, 0]))


class SelectAlphaTest(unittest.TestCase):
    def test_rejects_over_regularization_when_signal_exists(self):
        rng = np.random.default_rng(2)
        n_cells = 60
        matrix = rng.standard_normal((n_cells, 5))
        true_w = np.array([2.0, -1.0, 0.0, 0.0, 0.0])
        target = matrix @ true_w + 0.1 * rng.standard_normal(n_cells)
        donor_groups = [f"d{i}" for i in range(n_cells)]  # each cell its own donor
        train_cells = np.arange(n_cells)
        alpha, err = dsd._select_alpha(matrix, train_cells, np.arange(5), target,
                                       donor_groups, [1e-3, 1.0, 1e6], n_folds=5, seed=0)
        # with real signal and n >> p, the crushing penalty must not win
        self.assertNotEqual(alpha, 1e6)
        self.assertLess(err, target.std())

    def test_prefers_strong_penalty_when_only_noise(self):
        rng = np.random.default_rng(5)
        n_cells = 40
        matrix = rng.standard_normal((n_cells, 30))
        target = rng.standard_normal(n_cells)  # no relationship to features
        donor_groups = [f"d{i}" for i in range(n_cells)]
        alpha, _ = dsd._select_alpha(matrix, np.arange(n_cells), np.arange(30), target,
                                     donor_groups, [1e-3, 1.0, 1e6], n_folds=5, seed=0)
        self.assertEqual(alpha, 1e6)  # heavy shrinkage generalizes best on pure noise


class StrictClaimV2Test(unittest.TestCase):
    def _report(self, full, drug, constant, perm_est, perm_lo):
        block = {
            "seed_mae": {"full": full, "drug_dose": drug, "constant_cell": constant},
            "full_minus_constant_cell_mae_ci": [None, (full[0] - constant[0])],
            "permutation": {"mae_increase": perm_est, "mae_increase_ci": [perm_lo, perm_est + (perm_est - perm_lo)]},
        }
        return {"development": {"val_scaffold": block, "val_both": block}}

    def test_passes_only_when_both_controls_beaten(self):
        # full beats drug AND constant on both seeds, constant CI negative, and a
        # tight permutation interval that survives the multiplicity widening
        rep = self._report(full=[0.70, 0.71], drug=[0.75, 0.76], constant=[0.74, 0.75],
                           perm_est=0.05, perm_lo=0.045)
        out = dsd.strict_expression_claim_v2(rep)
        self.assertTrue(out["expression_adds_value"])

    def test_fails_when_constant_cell_not_beaten(self):
        rep = self._report(full=[0.70, 0.71], drug=[0.75, 0.76], constant=[0.69, 0.70],
                           perm_est=0.05, perm_lo=0.03)
        out = dsd.strict_expression_claim_v2(rep)
        self.assertFalse(out["expression_adds_value"])

    def test_fails_when_permutation_not_robust_to_multiplicity(self):
        rep = self._report(full=[0.70, 0.71], drug=[0.75, 0.76], constant=[0.74, 0.75],
                           perm_est=0.01, perm_lo=0.001)  # barely positive, dies under widening
        out = dsd.strict_expression_claim_v2(rep, permutation_multiplicity=3)
        self.assertFalse(out["slices"]["val_scaffold"]["permutation_positive_after_multiplicity"])


class PanelIntegrityTest(unittest.TestCase):
    def test_entries_well_formed(self):
        for entry in dsd.PANEL:
            self.assertIn(entry["expected_corr_sign"], (-1, 1))
            self.assertTrue(entry["genes"])
            self.assertTrue(entry["compound_names"])
            self.assertTrue(entry["quote"].strip())

    def test_gene_symbol_parsing(self):
        self.assertEqual(dsd.gene_symbol("ABCB1 (5243)"), "ABCB1")
        self.assertEqual(dsd.gene_symbol("PDE3A (5139)"), "PDE3A")

    def test_spearman_basic(self):
        self.assertAlmostEqual(dsd._spearman([1, 2, 3], [1, 2, 3]), 1.0, places=6)
        self.assertAlmostEqual(dsd._spearman([1, 2, 3], [3, 2, 1]), -1.0, places=6)
        self.assertTrue(math.isnan(dsd._spearman([1, 1, 1], [1, 2, 3])))


if __name__ == "__main__":
    unittest.main(verbosity=2)
