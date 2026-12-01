import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(1, str(ROOT / "tests"))
import cell_contrast
import response_model
from test_response_model import synthetic_config, synthetic_frame


def catalog_for(labels, shared=None):
    rows = []
    for label in labels:
        group = shared if shared and label in shared else label
        rows.append({
            "depmap_id_exact": label,
            "prism_matrix_row_id": label,
            "cell_line_name": "MCF7" if label == labels[0] else f"LINE-{label[-2:]}",
            "prism_ccle_name": "MCF7_BREAST" if label == labels[0] else f"LINE{label[-2:]}_LUNG",
            "oncotree_lineage": "Breast" if label == labels[0] else "Lung",
            "oncotree_primary_disease": "Invasive Breast Carcinoma" if label == labels[0] else "Non-Small Cell Lung Cancer",
            "prism_primary_tissue": "breast" if label == labels[0] else "lung",
            "same_donor_split_group": group,
            "paired_data_status": "paired",
        })
    rows.append({
        "depmap_id_exact": "ACH-999999",
        "prism_matrix_row_id": "ACH-999999_FAILED_STR",
        "cell_line_name": "DROPPED",
        "prism_ccle_name": "DROPPED_LUNG",
        "oncotree_lineage": "Lung",
        "oncotree_primary_disease": "Non-Small Cell Lung Cancer",
        "prism_primary_tissue": "lung",
        "same_donor_split_group": "ACH-999999",
        "paired_data_status": "failed_str_row",
    })
    return rows


class SelectionTests(unittest.TestCase):
    def test_name_tissue_and_disease_filter_together(self):
        rows = catalog_for(["ACH-000000", "ACH-000001"])
        breast = cell_contrast.select_models(rows, tissue="breast", disease="carcinoma")
        self.assertEqual([row["depmap_id_exact"] for row in breast], ["ACH-000000"])
        exact = cell_contrast.select_models(rows, name="MCF7")
        self.assertEqual(len(exact), 1)
        prefix = cell_contrast.select_models(rows, name="LINE-")
        self.assertEqual(len(prefix), 1)
        excluded = cell_contrast.select_models(rows, name="DROPPED", paired_only=True)
        self.assertEqual(excluded, [])
        kept = cell_contrast.select_models(rows, name="DROPPED", paired_only=False)
        self.assertEqual(len(kept), 1)

    def test_one_smiles_file_is_read_and_a_second_structure_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "local.smi"
            path.write_text("# unpublished\nCCO\n", encoding="utf-8")
            self.assertEqual(cell_contrast.read_smiles(path), "CCO")
            path.write_text("CCO\nCC\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                cell_contrast.read_smiles(path)


class DifferenceTests(unittest.TestCase):
    def setUp(self):
        self.config = synthetic_config()
        self.frame, self.expression_ids, self.expression = synthetic_frame(self.config)
        self.frame["donor_groups"] = list(self.frame["cell_labels"])
        self.frame["donor_groups"][1] = self.frame["donor_groups"][0]
        self.metrics, self.frozen, self.audit = response_model.compare(
            self.frame["cell_index"],
            self.frame["compound_index"],
            self.frame["cell_labels"],
            self.frame["compound_labels"],
            self.frame["scaffolds"],
            self.frame["fingerprints"],
            self.frame["doses"],
            self.frame["responses"],
            self.expression_ids,
            self.expression,
            self.config,
            self.frame["donor_groups"],
        )

    def test_pair_counts_match_the_three_pairs(self):
        residual = np.array([0.0, 1.0, 3.0])
        prediction = np.array([0.0, 0.2, 2.0])
        n_pairs, sum_abs, n_resolved, n_covered, n_both, sum_predicted = cell_contrast._pair_counts(
            residual, prediction, 1.5
        )
        self.assertEqual(n_pairs, 3)
        self.assertAlmostEqual(sum_abs, 1.0 + 3.0 + 2.0)
        self.assertEqual(n_resolved, 2)
        self.assertEqual(n_covered, 1)
        self.assertEqual(n_both, 0)
        self.assertAlmostEqual(sum_predicted, 0.2 + 2.0 + 1.8)

    def test_calibration_rows_match_the_fit(self):
        found = cell_contrast.calibration_row_index(
            self.frame["cell_labels"],
            self.frame["scaffolds"],
            self.frame["cell_index"],
            self.frame["compound_index"],
            self.config,
            self.frame["donor_groups"],
        )
        self.assertTrue(np.array_equal(found, self.audit["calibration_idx"]))

    def test_expression_improves_the_held_out_cell_difference(self):
        metrics = cell_contrast.evaluate_differences(
            self.frozen, self.frame, self.expression_ids, self.expression
        )
        expression = metrics["models"]["structure_expression"]["unseen_cell"]["overall"]
        structure = metrics["models"]["structure"]["unseen_cell"]["overall"]
        median = metrics["models"]["dose_median"]["unseen_cell"]["overall"]
        self.assertLess(expression["mae"], structure["mae"])
        self.assertLess(expression["mae"], median["mae"])
        self.assertEqual(structure["resolution_rate"], 0.0)
        self.assertEqual(median["resolution_rate"], 0.0)
        self.assertGreater(expression["resolution_rate"], 0.0)
        self.assertGreater(expression["coverage"], 0.0)
        sets = cell_contrast._slice_cell_sets(self.frozen, self.frame)
        first, second = self.frame["cell_labels"][0], self.frame["cell_labels"][1]
        self.assertEqual(first in sets["unseen_cell"], second in sets["unseen_cell"])

    def test_contrast_reads_a_local_file_and_reports_the_donor_group(self):
        rows = catalog_for(self.frame["cell_labels"], shared={
            self.frame["cell_labels"][0], self.frame["cell_labels"][1]
        })
        # Give the shared pair the same catalog donor group as the frame.
        rows[0]["same_donor_split_group"] = self.frame["donor_groups"][0]
        rows[1]["same_donor_split_group"] = self.frame["donor_groups"][1]
        rows[1]["cell_line_name"] = "A549"
        predicted, abstain, codes, _scores = cell_contrast.predict_responses(
            self.frozen, self.frame, self.expression_ids, self.expression
        )
        widths = cell_contrast.difference_half_widths(
            self.frozen, self.frame, predicted, codes, abstain
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "unpublished.smi"
            path.write_text("CCO\n", encoding="utf-8")
            smiles = cell_contrast.read_smiles(path)
        result = cell_contrast.contrast_curves(
            self.frozen, rows, self.expression_ids, self.expression,
            "MCF7", "A549", smiles, widths,
        )
        self.assertEqual(result["cell_a"]["donor_group"], result["cell_b"]["donor_group"])
        self.assertEqual(
            result["cell_a"]["donor_group_in_fit"],
            result["cell_b"]["donor_group_in_fit"],
        )
        for dose in result["doses"]:
            self.assertEqual(dose["structure"]["difference"], 0.0)
            self.assertEqual(dose["dose_median"]["difference"], 0.0)
        text = cell_contrast.format_contrast(result)
        self.assertIn("not written into the repository", text)
        self.assertIn("Donor group", text)


if __name__ == "__main__":
    unittest.main()
