import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import response_model


SMILES = r"CC\C(c1ccccc1)=C(/c1ccccc1)c1ccc(OCCN(C)C)cc1"


def synthetic_config():
    return response_model.Config(
        n_bits=16,
        n_components=2,
        gene_keep=4,
        alpha=1e-4,
        test_fraction=0.30,
        calibration_fraction=0.20,
        tanimoto_min=0.30,
        min_bin_count=1,
        chunk=64,
        seed=1904,
    )


def synthetic_frame(config):
    n_cells = 12
    n_genes = 4
    n_compounds = 8
    cell_labels = [f"ACH-{index:06d}" for index in range(n_cells)]
    compound_labels = [f"BRD-{index}" for index in range(n_compounds)]
    scaffolds = [f"S{index // 2}" for index in range(n_compounds)]
    fingerprints = np.zeros((n_compounds, config.n_bits), dtype=np.float64)
    for index in range(n_compounds):
        fingerprints[index, index // 2] = 1
        fingerprints[index, 8 + index] = 1
    expression = np.zeros((n_cells, n_genes), dtype=np.float64)
    expression[:, 0] = np.linspace(-2.0, 2.0, n_cells)
    expression[:, 1] = np.linspace(0.0, 1.0, n_cells)
    cell_index = []
    compound_index = []
    doses = []
    responses = []
    for cell in range(n_cells):
        for compound in range(n_compounds):
            for dose in (10.0, 2.5, 0.625, 0.15625):
                cell_index.append(cell)
                compound_index.append(compound)
                doses.append(dose)
                responses.append(expression[cell, 0] + math.log10(dose))
    frame = {
        "cell_index": np.asarray(cell_index, dtype=np.int64),
        "compound_index": np.asarray(compound_index, dtype=np.int64),
        "cell_labels": cell_labels,
        "compound_labels": compound_labels,
        "scaffolds": scaffolds,
        "fingerprints": fingerprints,
        "doses": np.asarray(doses, dtype=np.float64),
        "responses": np.asarray(responses, dtype=np.float64),
        "match": {
            "n_expression_profiles": n_cells,
            "n_prism_depmap_ids": n_cells,
            "n_cell_lines_matched": n_cells,
            "n_cell_lines_in_matrix": n_cells,
            "matrix_ids_missing_from_expression": [],
            "n_compound_names": n_compounds,
            "n_broad_ids": n_compounds,
            "n_observed_responses": len(responses),
            "n_broad_ids_with_structure": n_compounds,
            "n_broad_ids_rejected": 0,
        },
    }
    return frame, cell_labels, expression


class ChemistryTests(unittest.TestCase):
    def test_repeated_smiles_keep_one_structure_and_conflicts_stay_out(self):
        parsed = response_model.structure_from_smiles(", ".join([SMILES] * 5), 128, 2)
        self.assertIsNotNone(parsed)
        self.assertIn("scaffold", parsed)
        self.assertIsNone(response_model.structure_from_smiles("CCO, CC", 128, 2))
        acyclic = response_model.structure_from_smiles("CCO, CCO", 128, 2)
        self.assertEqual(acyclic["scaffold"], "acyclic")
        benzene = response_model.structure_from_smiles("c1ccccc1", 128, 2)
        toluene = response_model.structure_from_smiles("Cc1ccccc1", 128, 2)
        self.assertEqual(benzene["scaffold"], toluene["scaffold"])
        self.assertNotEqual(benzene["scaffold"], acyclic["scaffold"])

    def test_library_rejects_an_ambiguous_field(self):
        library, rejected = response_model.build_structure_library(
            [("A", "CCO, CCO"), ("B", "CCO, CC")],
            32,
            2,
        )
        self.assertIn("A", library)
        self.assertEqual(rejected["B"], "ambiguous_or_unparseable")


class SplitAndDoseTests(unittest.TestCase):
    def test_holdout_covers_every_id_once(self):
        development, test = response_model.holdout_ids(
            [f"id-{index}" for index in range(20)], 1904, 0.30
        )
        self.assertTrue(development.isdisjoint(test))
        self.assertEqual(development | test, {f"id-{index}" for index in range(20)})
        self.assertGreaterEqual(len(test), 1)
        self.assertGreaterEqual(len(development), 2)

    def test_nominal_doses_and_off_grid_doses(self):
        codes = response_model.dose_codes(
            [10.0, 2.5, 0.0006103515625, 100.0]
        )
        self.assertEqual(codes[:3].tolist(), [0, 1, 7])
        self.assertLess(int(codes[3]), 0)

    def test_conformal_quantile_uses_the_calibration_order_statistic(self):
        quantile = response_model.conformal_quantile(np.arange(1, 11), 0.90)
        self.assertEqual(quantile, 10.0)

    def test_tanimoto_of_identical_and_disjoint_fingerprints(self):
        query = np.array([[1, 1, 0], [1, 0, 0]], dtype=np.float64)
        reference = np.array([[1, 1, 0], [0, 0, 1]], dtype=np.float64)
        similarity = response_model.max_tanimoto(query, reference)
        self.assertAlmostEqual(similarity[0], 1.0)
        self.assertAlmostEqual(similarity[1], 0.5)


class PreprocessingTests(unittest.TestCase):
    def test_gene_statistics_use_the_development_cell_lines(self):
        train = np.array([
            [0.0, 1.0, 0.0],
            [0.0, 3.0, 0.0],
            [2.0, 5.0, 0.0],
        ])
        held_out = np.array([[100.0, 100.0, 9.0]])
        preprocessor = response_model.ExpressionPreprocessor.fit(
            train, gene_keep=3, n_components=1
        )
        medians = dict(zip(preprocessor.gene_index.tolist(), preprocessor.median.tolist()))
        self.assertEqual(medians[0], 0.0)
        self.assertEqual(medians[1], 3.0)
        self.assertNotIn(2, set(preprocessor.gene_index.tolist()))
        transformed = preprocessor.transform(np.vstack([train, held_out]))
        self.assertEqual(transformed.shape, (4, 1))
        self.assertTrue(np.all(np.isfinite(transformed)))

    def test_missing_expression_tokens_stay_missing(self):
        values = response_model._expression_values(["NA", "1.5", ""], 3)
        self.assertTrue(math.isnan(values[0]))
        self.assertEqual(float(values[1]), 1.5)
        self.assertTrue(math.isnan(values[2]))


class ComparisonTests(unittest.TestCase):
    def setUp(self):
        self.config = synthetic_config()
        self.frame, self.expression_ids, self.expression = synthetic_frame(self.config)

    def _compare(self, responses=None, expression=None):
        frame = self.frame
        return response_model.compare(
            frame["cell_index"],
            frame["compound_index"],
            frame["cell_labels"],
            frame["compound_labels"],
            frame["scaffolds"],
            frame["fingerprints"],
            frame["doses"],
            frame["responses"] if responses is None else responses,
            self.expression_ids,
            self.expression if expression is None else expression,
            self.config,
        )

    def test_splits_are_disjoint_and_expression_improves_held_out_cells(self):
        metrics, _frozen, audit = self._compare()
        self.assertTrue(audit["development_scaffolds"].isdisjoint(audit["test_scaffolds"]))
        self.assertEqual(
            audit["development_scaffolds"] | audit["test_scaffolds"],
            set(self.frame["scaffolds"]),
        )
        self.assertTrue(audit["development_cells"].isdisjoint(audit["test_cells"]))
        self.assertEqual(
            audit["development_cells"] | audit["test_cells"],
            set(self.frame["cell_labels"]),
        )
        self.assertTrue(set(audit["fit_idx"]).isdisjoint(set(audit["calibration_idx"])))
        slices = audit["slices"]
        self.assertFalse(np.any(slices["unseen_scaffold"] & slices["unseen_cell"]))
        self.assertFalse(np.any(slices["unseen_scaffold"] & slices["unseen_both"]))
        self.assertFalse(np.any(slices["unseen_cell"] & slices["unseen_both"]))
        for name in response_model.SLICE_NAMES:
            self.assertGreater(metrics["models"]["structure"][name]["n"], 0)
        expression_error = metrics["models"]["structure_expression"]["unseen_cell"]["mae"]
        structure_error = metrics["models"]["structure"]["unseen_cell"]["mae"]
        median_error = metrics["models"]["dose_median"]["unseen_cell"]["mae"]
        self.assertLess(expression_error, structure_error)
        self.assertLess(expression_error, median_error)
        self.assertEqual(audit["structure_coef"].size, self.config.n_bits + 2)
        self.assertEqual(
            audit["expression_coef"].size,
            self.config.n_bits + 2 + metrics["n_components"],
        )

    def test_shared_donor_group_is_held_out_together(self):
        groups = list(self.frame["cell_labels"])
        groups[1] = groups[0]
        _metrics, _frozen, audit = response_model.compare(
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
            groups,
        )
        first, second = self.frame["cell_labels"][0], self.frame["cell_labels"][1]
        self.assertEqual(
            first in audit["development_cells"],
            second in audit["development_cells"],
        )
        self.assertEqual(first in audit["test_cells"], second in audit["test_cells"])
        self.assertTrue(audit["development_donor_groups"].isdisjoint(audit["test_donor_groups"]))

    def test_fit_ignores_held_out_responses_and_held_out_expression(self):
        _metrics, _frozen, audit = self._compare()
        responses = self.frame["responses"].copy()
        cell_labels = np.asarray(self.frame["cell_labels"], dtype=object)[self.frame["cell_index"]]
        scaffolds = np.asarray(self.frame["scaffolds"], dtype=object)[self.frame["compound_index"]]
        held_out = np.array([
            cell not in audit["development_cells"] or scaffold not in audit["development_scaffolds"]
            for cell, scaffold in zip(cell_labels, scaffolds)
        ])
        responses[held_out] = 999.0
        expression = self.expression.copy()
        for index, label in enumerate(self.expression_ids):
            if label in audit["test_cells"]:
                expression[index, 3] = 25.0
        _again, _frozen_again, repeat = self._compare(responses, expression)
        self.assertTrue(np.allclose(audit["structure_coef"], repeat["structure_coef"]))
        self.assertTrue(np.allclose(audit["expression_coef"], repeat["expression_coef"]))
        self.assertEqual(audit["dose_medians"], repeat["dose_medians"])
        self.assertEqual(audit["half_widths"], repeat["half_widths"])
        self.assertTrue(np.allclose(audit["gene_median"], repeat["gene_median"]))
        self.assertNotIn(3, set(repeat["gene_index"].tolist()))

    def test_blind_file_is_opened_after_secondary_metrics_are_written(self):
        with tempfile.TemporaryDirectory() as directory:
            opened = {}

            def blind_loader(frozen):
                path = Path(directory) / "secondary_metrics.json"
                self.assertTrue(path.exists())
                opened["coef"] = frozen.structure.coef.copy()
                return self.frame

            _secondary, blind, audit, path = response_model.run_study(
                self.frame,
                self.expression_ids,
                self.expression,
                blind_loader,
                directory,
                self.config,
                {"assay": response_model.SECONDARY_ASSAY},
            )
            self.assertTrue(path.exists())
            self.assertTrue((Path(directory) / "blind_metrics.json").exists())
            loaded, frame = response_model.load_frozen(Path(directory) / "frozen")
            self.assertTrue(np.allclose(loaded.structure.coef, audit["structure_coef"]))
            self.assertEqual(frame["cell_labels"], self.frame["cell_labels"])
            self.assertEqual(loaded.dose.medians, audit["dose_medians"])
        self.assertTrue(np.array_equal(opened["coef"], audit["structure_coef"]))
        self.assertIn("overall", blind["evaluation"]["models"]["dose_median"])
        self.assertNotEqual(response_model.PRIMARY_ASSAY, response_model.SECONDARY_ASSAY)

    def test_primary_frame_uses_frozen_structures_and_keeps_nulls_unscored(self):
        _metrics, frozen, _audit = self._compare()
        library = {
            label: {
                "scaffold": self.frame["scaffolds"][index],
                "fingerprint": self.frame["fingerprints"][index],
                "canonical": f"CANON-{label}",
            }
            for index, label in enumerate(self.frame["compound_labels"])
        }
        with tempfile.TemporaryDirectory() as directory:
            matrix = Path(directory) / "primary.csv"
            matrix.write_text(
                ",BRD-0::1,BRD-1::1\n"
                "ACH-000000,0.5,NA\n"
                "ACH-000001,-0.2,0.1\n",
                encoding="utf-8",
            )
            cells = [
                ("ACH-000000", "ACH-000000"),
                ("ACH-000001", "ACH-000001"),
                ("ACH-999999", "ACH-999999"),
            ]
            treatments = [
                {
                    "column_name": "BRD-0::1",
                    "broad_id": "BRD-0",
                    "name": "a",
                    "dose": "10",
                    "smiles": "CCO",
                },
                {
                    "column_name": "BRD-1::1",
                    "broad_id": "BRD-1",
                    "name": "b",
                    "dose": "2.5",
                    "smiles": "CCO",
                },
            ]
            frame = response_model._primary_frame(
                matrix, cells, treatments, frozen, library, self.expression_ids
            )
        self.assertEqual(frame["responses"].size, 3)
        self.assertNotIn("ACH-999999", frame["cell_labels"])
        self.assertEqual(frame["match"]["n_cells_without_expression"], 1)
        self.assertEqual(frame["match"]["n_smiles_disagreements"], 2)
        self.assertTrue(np.allclose(
            frame["fingerprints"][frame["compound_labels"].index("BRD-0")],
            library["BRD-0"]["fingerprint"],
        ))


if __name__ == "__main__":
    unittest.main()
