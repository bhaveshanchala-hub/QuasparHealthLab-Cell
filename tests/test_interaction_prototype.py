import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from interaction_model import InteractionRegressor, synthetic_demo
from tumor_profile import load_profile


class InteractionTests(unittest.TestCase):
    def test_held_out_synthetic_interactions(self):
        result = synthetic_demo()
        self.assertLess(result["interaction_mae"], result["additive_mae"] / 10)
        self.assertFalse(result["biological_validation"])

    def test_drug_changes_cell_ranking_and_dose_changes_difference(self):
        rows = np.array([(d, c, t) for d in (-1, 1) for c in (-1, 1)
                         for t in (-1, 0, 1)], dtype=float)
        d, c, t = rows.T
        model = InteractionRegressor(alpha=1e-6).fit(d[:, None], c[:, None], 10**t,
                                                     d * c * (2 + t))
        pred = model.predict(np.array([[-1], [-1], [1], [1], [1], [1]]),
                             np.array([[-1], [1], [-1], [1], [-1], [1]]),
                             np.array([1, 1, 1, 1, 10, 10]))
        self.assertLess(pred[1] - pred[0], 0)
        self.assertGreater(pred[3] - pred[2], 0)
        self.assertGreater(pred[5] - pred[4], pred[3] - pred[2])

    def test_rejections(self):
        model = InteractionRegressor()
        with self.assertRaises(ValueError):
            model.predict([[1]], [[1]], [1])
        for dose in ([0], [-1], [float("nan")]):
            with self.assertRaises(ValueError):
                model.fit([[1]], [[1]], dose, [1])
        with self.assertRaises(ValueError):
            InteractionRegressor(max_features=2).fit([[1]], [[1]], [1], [1])
        model.fit([[1], [2]], [[1], [2]], [1, 2], [1, 2])
        mean = model.mean_.copy()
        model.predict([[99]], [[99]], [1])
        np.testing.assert_array_equal(mean, model.mean_)
        with self.assertRaises(ValueError):
            model.predict([[1, 2]], [[1]], [1])


class ProfileTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name)
        self.csv = self.path / "expression.csv"
        self.meta = self.path / "metadata.json"
        self.genes = ["ENSG000001", "ENSG000002"]
        self.metadata = dict(schema_version=1, normalization="log2(TPM+1)",
                             gene_id_namespace="ensembl_gene_id_without_version",
                             tissue="synthetic", disease="synthetic", assay="bulk RNA-seq")
        self.meta.write_text(json.dumps(self.metadata))
        self.csv.write_text("gene_id,value\nENSG000002,2\nENSG000001,1\n")

    def test_alignment(self):
        profile = load_profile(self.csv, self.meta, self.genes)
        np.testing.assert_array_equal(profile.values, [1, 2])

    def test_invalid_profiles(self):
        invalid = ["gene_id,value\nENSG000001,1\n",  # missing gene
                   "gene_id,value\nENSG000001,1\nENSG000001,2\n",  # duplicate
                   "gene_id,value\nENSG000001,nan\nENSG000002,2\n",
                   "gene_id,value\nENSG000001,-1\nENSG000002,2\n",
                   "gene_id,value\nENSG000001,0\nENSG000002,0\n",
                   "gene_id,value\nENSG000001,1,extra\nENSG000002,2\n",
                   "##fileformat=VCFv4.2\n"]
        for data in invalid:
            with self.subTest(data=data):
                self.csv.write_text(data)
                with self.assertRaises(ValueError):
                    load_profile(self.csv, self.meta, self.genes)

    def test_rejects_unknown_normalization(self):
        self.metadata["normalization"] = "counts"
        self.meta.write_text(json.dumps(self.metadata))
        with self.assertRaises(ValueError):
            load_profile(self.csv, self.meta, self.genes)

    def test_cli_does_not_echo_private_values(self):
        genes = self.path / "genes.json"
        genes.write_text(json.dumps(self.genes))
        self.csv.write_text("PRIVATE_IDENTIFIER_123\n")
        result = subprocess.run([sys.executable, str(ROOT / "src/tumor_profile.py"),
                                 "--expression", str(self.csv), "--metadata", str(self.meta),
                                 "--genes", str(genes)], capture_output=True, text=True)
        self.assertEqual(result.returncode, 2)
        self.assertNotIn("PRIVATE_IDENTIFIER_123", result.stdout + result.stderr)
        self.assertNotIn(str(self.path), result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
