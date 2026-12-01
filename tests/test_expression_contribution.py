import sys
import unittest
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import expression_contribution
import interaction_network


class MetricReportingTests(unittest.TestCase):
    def test_ensemble_score_is_not_the_mean_of_scores(self):
        y = np.zeros(2)
        named = {
            "full/1904": np.array([1.0, 1.0]),
            "full/1911": np.array([-1.0, -1.0]),
        }
        summary = expression_contribution.summarize_predictions(named, y, np.array([True, True]))
        self.assertAlmostEqual(summary["per_seed_mean"]["mae"], 1.0)
        self.assertAlmostEqual(summary["ensemble_prediction"]["mae"], 0.0)
        self.assertNotAlmostEqual(
            summary["ensemble_prediction"]["mae"], summary["per_seed_mean"]["mae"]
        )

    def test_comparisons_share_rows_and_report_exclusions(self):
        y = np.array([0.0, 2.0, 5.0, np.nan, 2.0])
        codes = np.array([0, 0, 0, 0, -1])
        mask = np.ones(5, dtype=bool)
        predictions = {
            "dose_median/0": np.array([0.0, 2.0, 0.0, 0.0, np.nan]),
            "full/1904": np.array([0.0, 1.0, np.nan, 9.0, 4.0]),
            "full/1911": np.array([0.0, 3.0, 4.0, 9.0, 4.0]),
        }
        config = expression_contribution.ExperimentConfig()
        config.bootstrap_draws = 30
        report = expression_contribution.assemble_slice(
            "development_unseen_scaffold", y, codes,
            np.array([0, 0, 1, 1, 1]),
            np.array([0, 1, 0, 1, 0]),
            ["scaffold-a", "scaffold-b"],
            ["donor-a", "donor-b"],
            mask, predictions, config,
            [("full_minus_dose_median", "full", "dose_median")],
            np.random.default_rng(1),
            inference_name="full/1904",
        )
        self.assertEqual(report["exclusions"]["n_evaluated"], 2)
        self.assertEqual(report["exclusions"]["excluded_nonfinite_label"], 1)
        self.assertEqual(report["exclusions"]["excluded_off_grid_dose"], 1)
        self.assertEqual(report["exclusions"]["excluded_nonfinite_prediction"], 1)
        self.assertEqual(report["models"]["full"]["ensemble_prediction"]["n"], 2)
        self.assertEqual(report["models"]["dose_median"]["per_seed"]["dose_median/0"]["n"], 2)
        self.assertEqual(report["models"]["full"]["inference_checkpoint"]["n"], 2)
        self.assertEqual(
            report["models"]["full"]["ensemble_cell_effect"]["n_compounds"],
            report["models"]["dose_median"]["ensemble_cell_effect"]["n_compounds"],
        )
        self.assertEqual(report["models"]["full"]["ensemble_cell_effect"]["n_compounds"], 1)


class ModelTests(unittest.TestCase):
    def test_drug_dose_predictions_do_not_use_expression(self):
        config = expression_contribution.ExperimentConfig()
        config.pilot.n_bits = 8
        model = expression_contribution.build_drug_dose(config, 3)
        fingerprint = np.zeros((2, 8), dtype=np.float32)
        fingerprint[:, 1] = 1.0
        doses = np.array([1.0, 10.0])
        first = np.zeros((2, 4), dtype=np.float32)
        second = np.ones((2, 4), dtype=np.float32)
        left = expression_contribution.predict_rows(
            model, "drug_dose", fingerprint, first, doses,
            np.array([0, 1]), np.array([0, 1]), np.array([0, 1]), 2,
        )
        right = expression_contribution.predict_rows(
            model, "drug_dose", fingerprint, second, doses,
            np.array([0, 1]), np.array([0, 1]), np.array([0, 1]), 2,
        )
        self.assertTrue(np.allclose(left, right))

    def test_factored_base_cancels_in_a_cell_contrast(self):
        torch.manual_seed(4)
        model = expression_contribution.FactoredResponseNet(8, 4, 8, 8, 4, 8, 16, 0.0)
        model.eval()
        fingerprint = torch.rand(5, 8)
        dose = torch.rand(5, 1)
        cell_a = torch.rand(5, 4)
        cell_b = torch.rand(5, 4)
        base_a, part_a = model.components(fingerprint, cell_a, dose)
        base_b, part_b = model.components(fingerprint, cell_b, dose)
        self.assertTrue(torch.allclose(base_a, base_b))
        difference = model(fingerprint, cell_a, dose) - model(fingerprint, cell_b, dose)
        self.assertTrue(torch.allclose(difference, part_a - part_b))
        paired = model.paired_difference(fingerprint, cell_a, cell_b, dose)
        self.assertTrue(torch.allclose(paired, part_a - part_b))


class ContrastTests(unittest.TestCase):
    def test_contrasts_use_training_donors_without_building_every_pair(self):
        responses = np.array([1.0, 3.0, 10.0, 7.0, 999.0])
        cell_index = np.array([0, 0, 1, 2, 3])
        compound_index = np.zeros(5, dtype=np.int64)
        codes = np.zeros(5, dtype=np.int64)
        donors = np.array(["donor-a", "donor-b", "donor-c", "donor-held"])
        train = np.array([True, True, True, True, False])
        index = expression_contribution.build_contrast_index(
            responses, cell_index, compound_index, codes, donors, train
        )
        self.assertEqual(index.n_groups, 1)
        self.assertEqual(index.n_observations, 3)
        self.assertNotIn(999.0, set(index.response.tolist()))
        self.assertEqual(index.related_lines_not_used_as_extra_evidence, 0)
        sampled = index.sample(12, np.random.default_rng(2))
        self.assertEqual(len(sampled["cell_i"]), 12)
        self.assertTrue(np.all(sampled["donor_i"] != sampled["donor_j"]))
        self.assertNotIn(3, set(sampled["cell_i"].tolist() + sampled["cell_j"].tolist()))
        # Plates 1 and 3 average to 2. The sampled responses are those cell means.
        self.assertIn(2.0, set(np.round(index.response, 6).tolist()))

    def test_related_donor_lines_are_not_separate_evidence(self):
        responses = np.array([1.0, 5.0, 9.0])
        cell_index = np.array([0, 1, 2])
        compound_index = np.zeros(3, dtype=np.int64)
        codes = np.zeros(3, dtype=np.int64)
        donors = np.array(["donor-a", "donor-a", "donor-b"])
        train = np.ones(3, dtype=bool)
        index = expression_contribution.build_contrast_index(
            responses, cell_index, compound_index, codes, donors, train
        )
        self.assertEqual(index.n_observations, 2)
        self.assertEqual(index.related_lines_not_used_as_extra_evidence, 1)
        self.assertEqual(set(index.cell.tolist()), {0, 2})
        self.assertNotIn(5.0, set(index.response.tolist()))


class DesignTests(unittest.TestCase):
    def test_permutation_is_fixed_inside_a_cell_and_leaves_labels_alone(self):
        expression = np.array([
            [1.0, 0.0],
            [0.0, 1.0],
            [0.0, 0.0],
        ], dtype=np.float32)
        cell_index = np.array([0, 1, 1, 2, 0])
        mask = np.ones(5, dtype=bool)
        labels = np.array([0.2, 0.4, 0.4, 0.6, 0.2])
        permuted, note = expression_contribution.permute_expression(expression, cell_index, mask, 11)
        self.assertFalse(note["labels_changed"])
        for cell in (0, 1, 2):
            rows = np.flatnonzero(cell_index == cell)
            self.assertTrue(np.all(permuted[cell_index[rows]] == permuted[cell]))
        self.assertFalse(np.allclose(permuted, expression))
        self.assertTrue(np.array_equal(labels, np.array([0.2, 0.4, 0.4, 0.6, 0.2])))

    def test_locked_split_mismatch_is_rejected(self):
        partition = {
            "train_scaffolds": {"a"},
            "val_scaffolds": {"b"},
            "frozen_test_scaffolds": {"c"},
            "train_donors": {"d1"},
            "val_donors": {"d2"},
            "frozen_test_donors": {"d3"},
        }
        manifest = {key: sorted(values) for key, values in partition.items()}
        expression_contribution.assert_locked_partition(partition, manifest)
        manifest["val_donors"] = ["d3"]
        manifest["frozen_test_donors"] = ["d2"]
        with self.assertRaises(AssertionError):
            expression_contribution.assert_locked_partition(partition, manifest)

    def test_cell_effect_helper_matches_the_compound_macro_metric(self):
        rng = np.random.default_rng(5)
        y = rng.normal(size=40)
        predicted = y + rng.normal(scale=0.2, size=40)
        y[3] = np.nan
        compound = rng.integers(0, 6, size=40)
        cell = rng.integers(0, 5, size=40)
        codes = rng.integers(0, 3, size=40)
        mask = np.ones(40, dtype=bool)
        original = interaction_network.compound_cell_effects(
            y, predicted, compound, cell, codes, mask
        )
        fast = expression_contribution.cell_effect_details(
            y, predicted, compound, cell, codes, mask
        )
        self.assertEqual(fast["n_compounds"], original["n_compounds"])
        self.assertAlmostEqual(fast["cell_effect_mae"], original["cell_effect_mae"])
        self.assertAlmostEqual(fast["macro_response_mae"], original["macro_response_mae"])


if __name__ == "__main__":
    unittest.main()
