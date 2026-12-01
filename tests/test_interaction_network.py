import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import torch
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import interaction_network
import response_model


SECRET = "PATIENT-SECRET-9981"
DISTINCTIVE_SMILES = "CC(=O)Oc1ccccc1C(=O)O"


def _toy_config(**overrides):
    settings = dict(
        n_bits=8,
        radius=2,
        gene_keep=4,
        drug_dim=8,
        cell_dim=8,
        dose_dim=4,
        inter_dim=8,
        hidden=16,
        dropout=0.0,
        weight_decay=0.0,
        learning_rate=1e-2,
        batch_size=256,
        max_epochs=60,
        patience=60,
        huber_delta=1.0,
        gradient_clip=5.0,
        losses=("mse",),
        seeds=(7,),
        seed=7,
        outer_test_fraction=0.30,
        validation_fraction=0.20,
        tanimoto_flag=0.30,
    )
    settings.update(overrides)
    return interaction_network.TrainConfig(**settings)


class SplitTests(unittest.TestCase):
    def test_shared_donors_and_duplicate_doses_stay_together(self):
        n_compounds = 10
        n_cells = 9
        scaffolds = [f"S{index}" for index in range(n_compounds)]
        donors = [f"D{index}" for index in range(n_cells)]
        donors[1] = donors[0]
        cell_index = []
        compound_index = []
        for cell in range(n_cells):
            for compound in range(n_compounds):
                cell_index.extend((cell, cell))
                compound_index.extend((compound, compound))
        cell_index = np.asarray(cell_index, dtype=np.int64)
        compound_index = np.asarray(compound_index, dtype=np.int64)
        partition = interaction_network.assign_partitions(
            scaffolds, donors, cell_index, compound_index, _toy_config()
        )
        interaction_network.assert_split_separation(partition, cell_index, compound_index)
        self.assertTrue(partition["train_scaffolds"].isdisjoint(partition["val_scaffolds"]))
        self.assertTrue(partition["train_scaffolds"].isdisjoint(partition["frozen_test_scaffolds"]))
        self.assertTrue(partition["val_scaffolds"].isdisjoint(partition["frozen_test_scaffolds"]))
        self.assertTrue(partition["train_donors"].isdisjoint(partition["val_donors"]))
        self.assertTrue(partition["train_donors"].isdisjoint(partition["frozen_test_donors"]))
        donor_names = ("train", "val_donor", "exploratory_donor")
        for name in donor_names:
            mask = partition["masks"][name]
            for compound in range(n_compounds):
                left = mask[(cell_index == 0) & (compound_index == compound)]
                right = mask[(cell_index == 1) & (compound_index == compound)]
                self.assertTrue(np.array_equal(left, right))
        for mask in partition["masks"].values():
            pair = mask.reshape(-1, 2)
            self.assertTrue(np.all(pair[:, 0] == pair[:, 1]))
        covered = np.zeros(cell_index.shape[0], dtype=np.int16)
        for mask in partition["masks"].values():
            covered += mask.astype(np.int16)
        self.assertTrue(np.all(covered == 1))
        self.assertGreater(int(partition["masks"]["val_scaffold"].sum()), 0)
        self.assertGreater(int(partition["masks"]["val_donor"].sum()), 0)
        self.assertGreater(int(partition["masks"]["val_both"].sum()), 0)
        self.assertFalse(np.any(partition["masks"]["train"] & partition["masks"]["exploratory_both"]))

    def test_preprocessing_uses_training_cells_only(self):
        matrix = np.array([
            [0.0, 1.0, 4.0],
            [0.0, 3.0, 0.0],
            [5.0, 9.0, 8.0],
            [6.0, np.nan, 7.0],
        ], dtype=np.float64)
        genes = ["G0", "G1", "G2"]
        train_positions = np.array([0, 1])
        schema = interaction_network.fit_gene_schema(matrix, train_positions, genes, keep=2)
        interaction_network.assert_preprocessing_provenance(
            matrix, train_positions, genes, 2, schema
        )
        transformed = schema.transform(matrix)
        gene_one = genes.index("G1")
        if gene_one in set(schema.gene_index):
            column = int(np.flatnonzero(schema.gene_index == gene_one)[0])
            raw = matrix[:, gene_one]
            filled = np.where(np.isfinite(raw), raw, np.nanmedian(raw[train_positions]))
            self.assertFalse(np.allclose(filled, np.nan_to_num(raw, nan=0.0)))
            expected = (filled - schema.mean[column]) / schema.std[column]
            self.assertTrue(np.allclose(transformed[:, column], expected.astype(np.float32)))
        leaked = interaction_network.GeneSchema.fit(matrix, genes, 2)
        self.assertFalse(np.allclose(leaked.mean, schema.mean))
        self.assertEqual(interaction_network._source_record()["exposure_time"], None)
        self.assertNotEqual(
            response_model.SECONDARY_ASSAY,
            response_model.prism_loader.LIVER_ASSAY_ID,
        )
        self.assertIn("pretreatment", interaction_network._source_record()["expression_transform"])


class InteractionCapacityTests(unittest.TestCase):
    def test_rankings_depend_on_drug_and_dose(self):
        config = _toy_config()
        n_drugs = 6
        n_cells = 6
        doses = (0.1, 1.0, 10.0)
        drug_sign = np.array([1.0, 1.0, 1.0, -1.0, -1.0, -1.0])
        cell_sign = np.array([1.0, 1.0, 1.0, -1.0, -1.0, -1.0])
        fingerprint = np.zeros((n_drugs, config.n_bits), dtype=np.float32)
        expression = np.zeros((n_cells, 4), dtype=np.float32)
        fingerprint[:, 0] = (drug_sign > 0).astype(np.float32)
        fingerprint[:, 1] = (drug_sign < 0).astype(np.float32)
        expression[:, 0] = (cell_sign > 0).astype(np.float32)
        expression[:, 1] = (cell_sign < 0).astype(np.float32)
        cell_index = []
        compound_index = []
        dose_values = []
        responses = []
        for drug in range(n_drugs):
            for cell in range(n_cells):
                for dose in doses:
                    cell_index.append(cell)
                    compound_index.append(drug)
                    dose_values.append(dose)
                    responses.append(drug_sign[drug] * cell_sign[cell] * math.log10(dose))
        cell_index = np.asarray(cell_index, dtype=np.int64)
        compound_index = np.asarray(compound_index, dtype=np.int64)
        dose_values = np.asarray(dose_values, dtype=np.float64)
        responses = np.asarray(responses, dtype=np.float64)
        train_drugs = {0, 1, 3, 4}
        train_cells = {0, 1, 3, 4}
        val_drugs = {2, 5}
        val_cells = {2, 5}
        drug_train = np.isin(compound_index, list(train_drugs))
        cell_train = np.isin(cell_index, list(train_cells))
        drug_val = np.isin(compound_index, list(val_drugs))
        cell_val = np.isin(cell_index, list(val_cells))
        masks = {
            "train": drug_train & cell_train,
            "val_scaffold": drug_val & cell_train,
            "val_donor": drug_train & cell_val,
            "val_both": drug_val & cell_val,
        }
        model = interaction_network.build_model(config, expression.shape[1], config.seed, True)
        before = interaction_network.predict_indices(
            model, fingerprint, expression, dose_values, cell_index, compound_index,
            np.flatnonzero(masks["train"]), config.batch_size,
        )
        first_loss = float(np.mean(np.abs(before - responses[masks["train"]])))
        trained = interaction_network.train_network(
            model, fingerprint, expression, dose_values, responses, cell_index, compound_index,
            np.flatnonzero(masks["train"]), masks, config, config.seed, "mse",
            config.max_epochs, config.patience,
        )
        self.assertLess(trained["history"][-1]["train_loss"], trained["history"][0]["train_loss"])
        self.assertTrue(all(math.isfinite(step["train_loss"]) for step in trained["history"]))
        probe = model.drug[0].weight
        probe.grad = None
        batch = np.flatnonzero(masks["train"])[:8]
        prediction = interaction_network._forward_batch(
            model, fingerprint, expression, dose_values, cell_index, compound_index, batch
        )
        loss = interaction_network._loss("mse", 1.0)(
            prediction, torch.from_numpy(responses[batch].astype(np.float32))
        )
        loss.backward()
        self.assertTrue(torch.isfinite(probe.grad).all())

        def difference(drug, dose):
            rows = np.flatnonzero((compound_index == drug) & np.isclose(dose_values, dose))
            order = np.argsort(cell_index[rows])
            predicted = interaction_network.predict_indices(
                model, fingerprint, expression, dose_values, cell_index, compound_index,
                rows[order], 32,
            )
            return float(predicted[0] - predicted[3])

        high_a = difference(0, 10.0)
        high_b = difference(3, 10.0)
        low_a = difference(0, 0.1)
        self.assertGreater(high_a, 1.0)
        self.assertLess(high_b, -1.0)
        self.assertLess(low_a, -1.0)
        self.assertLess(abs(difference(0, 1.0)), 0.4)
        additive = []
        design = []
        target = []
        for row in np.flatnonzero(masks["train"]):
            design.append(np.concatenate([
                fingerprint[compound_index[row]],
                expression[cell_index[row]],
                [math.log10(dose_values[row])],
            ]))
            target.append(responses[row])
        coefficient, *_ = np.linalg.lstsq(np.asarray(design), np.asarray(target), rcond=None)
        for drug in range(n_drugs):
            row_a = np.concatenate([fingerprint[drug], expression[0], [1.0]])
            row_b = np.concatenate([fingerprint[drug], expression[3], [1.0]])
            additive.append(float((row_a - row_b) @ coefficient))
        self.assertLess(float(np.std(additive)), 1e-8)
        self.assertGreater(abs(high_a - high_b), 1.0)
        self.assertLess(trained["best_validation_mae"], first_loss)


class MetricTests(unittest.TestCase):
    def test_models_share_finite_rows_and_compounds_are_not_pairs(self):
        y = np.array([1.0, np.nan, 3.0, 0.0])
        predicted = np.array([1.0, 8.0, 3.0, 2.0])
        other = np.array([1.0, 8.0, np.nan, 2.0])
        compared = interaction_network.score_aligned({"a": predicted, "b": other}, y)
        self.assertEqual(compared["n_compared"], 2)
        self.assertEqual(compared["models"]["a"]["n"], compared["models"]["b"]["n"])
        with self.assertRaises(AssertionError):
            interaction_network.score_aligned({"a": predicted[:2]}, y)
        observed = np.array([1.0, 3.0, 6.0, 0.0, 4.0])
        expected = np.array([1.0, 3.0, 6.0, 2.0, 2.0])
        compound = np.array([0, 0, 0, 1, 1])
        cell = np.array([0, 0, 1, 0, 1])
        codes = np.zeros(5, dtype=np.int64)
        mask = np.ones(5, dtype=bool)
        effects = interaction_network.compound_cell_effects(
            observed, expected, compound, cell, codes, mask
        )
        # Compound 0 matches exactly. Compound 1 has cell means 0 and 4
        # against a constant 2, so its cell-effect error is 2. The macro
        # average is one value per compound.
        self.assertEqual(effects["n_compounds"], 2)
        self.assertAlmostEqual(effects["cell_effect_mae"], 1.0)
        constant = np.full(4, 2.0)
        dependence_constant = interaction_network.drug_dependent_difference(
            np.array([1.0, 0.0, 1.0, 0.0]),
            constant,
            np.array([0, 0, 1, 1]),
            np.array([0, 1, 0, 1]),
            np.zeros(4, dtype=np.int64),
            np.ones(4, dtype=bool),
        )
        varying = np.array([3.0, 0.0, 0.0, 3.0])
        dependence_varying = interaction_network.drug_dependent_difference(
            varying, varying,
            np.array([0, 0, 1, 1]),
            np.array([0, 1, 0, 1]),
            np.zeros(4, dtype=np.int64),
            np.ones(4, dtype=bool),
        )
        self.assertAlmostEqual(dependence_constant["predicted_difference_std"], 0.0)
        self.assertGreater(dependence_varying["predicted_difference_std"], 0.5)
        with self.assertRaises(AssertionError):
            interaction_network.slice_report(
                {"a": np.zeros(2)}, observed, compound, cell, codes, mask
            )

    def test_compound_dose_reference_uses_training_rows_only(self):
        frame = {
            "responses": np.array([1.0, 5.0, 9.0, 0.0]),
            "doses": np.array([10.0, 10.0, 10.0, 10.0]),
            "compound_index": np.array([0, 0, 1, 1]),
            "scaffolds": ["a", "b"],
        }
        partition = {
            "masks": {
                "train": np.array([True, False, False, False]),
                "val_scaffold": np.array([False, False, True, False]),
                "val_donor": np.array([False, True, False, False]),
                "val_both": np.array([False, False, False, True]),
            }
        }
        report = interaction_network.compound_dose_reference(frame, partition)
        self.assertAlmostEqual(report["val_donor"]["rows"]["mae"], 4.0)
        self.assertAlmostEqual(report["val_scaffold"]["rows"]["mae"], 8.0)
        self.assertEqual(report["val_donor"]["fraction_rows_with_training_compound"], 1.0)
        self.assertEqual(report["val_scaffold"]["fraction_rows_with_training_compound"], 0.0)
        self.assertIsNone(report["val_scaffold"]["rows_with_training_compound"])
        self.assertEqual(report["val_donor"]["role"], "post_hoc_diagnostic_not_used_for_selection")


class CheckpointAndInputTests(unittest.TestCase):
    def _checkpoint(self, directory, cell_id, in_training=True):
        config = _toy_config(n_bits=16, gene_keep=2)
        genes = ["GENE_A (1)", "GENE_B (2)", "GENE_C (3)"]
        matrix = np.array([
            [1.0, 2.0, 4.0],
            [1.5, 2.5, 0.5],
            [3.0, 0.0, 1.0],
        ], dtype=np.float64)
        schema = interaction_network.fit_gene_schema(matrix, np.array([0, 1]), genes, 2)
        fingerprint = np.zeros((2, config.n_bits), dtype=np.float32)
        fingerprint[0, 0] = 1.0
        fingerprint[1, 3] = 1.0
        frame = {
            "fingerprints": fingerprint,
            "scaffolds": ["scaffold-a", "scaffold-b"],
            "cell_matrix": matrix,
            "doses": np.array([0.1, 1.0, 10.0, 0.1, 1.0, 10.0]),
            "cell_labels": [cell_id, "ACH-000999", "ACH-HELD-OUT"],
            "donor_groups": ["donor-train", "donor-train", "donor-held"],
            "sources": interaction_network._source_record(),
        }
        model = interaction_network.build_model(config, len(schema.gene_ids), 3, True)
        partition = {
            "train_scaffolds": {"scaffold-a"},
            "train_donors": {"donor-train"},
            "masks": {"train": np.array([True, True, True, False, False, False])},
        }
        if not in_training:
            partition["train_donors"] = {"someone-else"}
        interaction_network.save_checkpoint(
            directory, model, schema, config, frame,
            {"role": "unit", "train_donors": sorted(partition["train_donors"])},
            partition,
        )
        return schema

    def test_fresh_process_reload_matches(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp) / "ckpt"
            self._checkpoint(directory, "ACH-000019")
            predictor = interaction_network.load_predictor(directory)
            fingerprint = np.zeros((2, 16), dtype=np.float32)
            fingerprint[:, 4] = 1.0
            expression = predictor.cell_expression[:1].repeat(2, axis=0)
            doses = np.array([1.0, 10.0])
            expected = predictor.predict_rows(fingerprint, expression, doses)
            arrays = Path(tmp) / "probe.npz"
            np.savez(arrays, fp=fingerprint, expr=expression, doses=doses, expected=expected)
            script = Path(tmp) / "reload.py"
            script.write_text(
                "import sys\n"
                "import numpy as np\n"
                "sys.path.insert(0, sys.argv[1])\n"
                "import interaction_network\n"
                "predictor = interaction_network.load_predictor(sys.argv[2])\n"
                "probe = np.load(sys.argv[3])\n"
                "got = predictor.predict_rows(probe['fp'], probe['expr'], probe['doses'])\n"
                "if not np.allclose(got, probe['expected'], rtol=1e-5, atol=1e-5):\n"
                "    raise SystemExit(1)\n",
                encoding="utf-8",
            )
            seen = {}

            def _guard(path, *args, **kwargs):
                seen["weights_only"] = kwargs.get("weights_only")
                return original_load(path, *args, **kwargs)

            original_load = torch.load
            torch.load = _guard
            try:
                reloaded = interaction_network.load_predictor(directory)
                again = reloaded.predict_rows(fingerprint, expression, doses)
            finally:
                torch.load = original_load
            self.assertTrue(seen.get("weights_only"))
            self.assertTrue(np.allclose(again, expected))
            completed = subprocess.run(
                [sys.executable, str(script), str(ROOT / "src"), str(directory), str(arrays)],
                check=False, capture_output=True, text=True,
            )
            self.assertEqual(completed.returncode, 0, completed.stderr)
            state = directory / "state.pt"
            digest = interaction_network.sha256_file(state)
            state.write_bytes(state.read_bytes() + b" ")
            with self.assertRaises(ValueError):
                interaction_network.load_predictor(directory)
            state.write_bytes(state.read_bytes()[:-1])
            self.assertEqual(interaction_network.sha256_file(state), digest)

    def test_invalid_inputs_and_private_text_stay_out_of_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            directory = tmp / "ckpt"
            schema = self._checkpoint(directory, "ACH-000019")
            self.assertIsNone(interaction_network.read_structure(tmp / "missing.smi", 16, 2))
            bad_smiles = tmp / "bad.smi"
            bad_smiles.write_text(f"{DISTINCTIVE_SMILES}\n{SECRET}\n", encoding="utf-8")
            self.assertIsNone(interaction_network.read_structure(bad_smiles, 16, 2))
            empty = tmp / "empty.smi"
            empty.write_text("\n", encoding="utf-8")
            self.assertIsNone(interaction_network.read_structure(empty, 16, 2))
            ambiguous = tmp / "ambiguous.smi"
            ambiguous.write_text("CCO, CCC\n", encoding="utf-8")
            self.assertIsNone(interaction_network.read_structure(ambiguous, 16, 2))
            writer = Chem.SDWriter(str(tmp / "two.sdf"))
            writer.write(Chem.MolFromSmiles("CCO"))
            writer.write(Chem.MolFromSmiles("CCC"))
            writer.close()
            self.assertIsNone(interaction_network.read_structure(tmp / "two.sdf", 16, 2))
            one = tmp / "one.sdf"
            writer = Chem.SDWriter(str(one))
            writer.write(Chem.MolFromSmiles(DISTINCTIVE_SMILES))
            writer.close()
            parsed = interaction_network.read_structure(one, 16, 2)
            self.assertIsNotNone(parsed)
            self.assertEqual(parsed["fingerprint"].shape[0], 16)

            predictor = interaction_network.load_predictor(directory)
            with self.assertRaises(ValueError):
                predictor.predict_catalog_cell("ACH-000019", parsed, np.array([0.0]))
            with self.assertRaises(ValueError):
                predictor.predict_catalog_cell("ACH-NOT-IN-CHECKPOINT", parsed, np.array([1.0]))
            flagged = predictor.predict_catalog_cell("ACH-000019", parsed, np.array([10.0, 1000.0]))
            self.assertIn("unsupported_dose", flagged["flags"])
            self.assertIsNone(flagged["confidence_interval"])
            self.assertTrue(flagged["similarity_is_not_a_confidence"])
            self.assertFalse(flagged["patient_response_inference"])
            self.assertIsNone(flagged["exposure_time"])
            self.assertEqual(flagged["endpoint"], interaction_network.ENDPOINT)
            held = predictor.predict_catalog_cell("ACH-HELD-OUT", parsed, np.array([10.0]))
            self.assertIn("unfamiliar_cellular_context", held["flags"])

            expression = tmp / "profile.csv"
            lines = ["gene_id,value"]
            for gene in schema.gene_ids:
                lines.append(f"{gene},1.25")
            lines.append(f"{SECRET},7.777")
            expression.write_text("\n".join(lines) + "\n", encoding="utf-8")
            metadata = tmp / "profile.json"
            metadata.write_text(json.dumps({
                "schema_version": 1,
                "normalization": "log2(TPM+1)",
                "gene_id_namespace": interaction_network.GENE_NAMESPACE,
                "tissue": "breast",
                "disease": "carcinoma",
                "assay": "local",
                "subject": SECRET,
            }), encoding="utf-8")
            profile = interaction_network.validate_profile(expression, metadata, schema.gene_ids)
            self.assertFalse(profile["patient_prediction_available"])
            self.assertFalse(profile["biological_compatibility_established"])
            self.assertEqual(profile["status"], "identifier_alignment_only")
            broken = tmp / "broken.csv"
            broken.write_text(f"gene_id,value\n{schema.gene_ids[0]},-1\n{SECRET},4\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                interaction_network.validate_profile(broken, metadata, schema.gene_ids)

            predict = subprocess.run(
                [
                    sys.executable, str(ROOT / "src" / "interaction_network.py"), "predict",
                    "--checkpoint", str(directory),
                    "--cell", "MCF7",
                    "--smiles-file", str(bad_smiles),
                    "--doses", "10",
                ],
                check=False, capture_output=True, text=True,
            )
            self.assertEqual(predict.returncode, 1)
            self.assertEqual(predict.stderr, interaction_network.PUBLIC_REJECTION)
            self.assertNotIn(SECRET, predict.stderr + predict.stdout)
            self.assertNotIn(DISTINCTIVE_SMILES, predict.stderr + predict.stdout)
            intake = subprocess.run(
                [
                    sys.executable, str(ROOT / "src" / "interaction_network.py"), "intake",
                    "--checkpoint", str(directory),
                    "--expression", str(broken),
                    "--metadata", str(metadata),
                ],
                check=False, capture_output=True, text=True,
            )
            self.assertEqual(intake.returncode, 1)
            self.assertEqual(intake.stderr, interaction_network.PUBLIC_REJECTION)
            self.assertNotIn(SECRET, intake.stderr + intake.stdout)
            accepted = subprocess.run(
                [
                    sys.executable, str(ROOT / "src" / "interaction_network.py"), "intake",
                    "--checkpoint", str(directory),
                    "--expression", str(expression),
                    "--metadata", str(metadata),
                ],
                check=False, capture_output=True, text=True,
            )
            self.assertEqual(accepted.returncode, 0, accepted.stderr)
            body = json.loads(accepted.stdout)
            self.assertFalse(body["patient_prediction_available"])
            self.assertNotIn(SECRET, accepted.stdout)
            self.assertNotIn("7.777", accepted.stdout)
            self.assertNotIn("1.25", accepted.stdout)


if __name__ == "__main__":
    unittest.main()
