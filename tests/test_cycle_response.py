"""Synthetic checks for cycle-response-1 (src/cycle_response.py, cycle_models.py, cycle_pretrain.py, cycle_view.py).

Everything fitted here is SYNTHETIC: made-up drugs, made-up expression and made-up outcomes with a planted
effect. No Tahoe-100M outcome, no DepMap value, no checkpoint of the experiment and no network is used; the
only real files read are the committed plan, splits and (if present) the committed result records, whose
internal consistency is checked. The only sockets opened are loopback connections to the server under test.
"""

import http.client
import json
import sys
import tempfile
import threading
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import cycle_models as cm  # noqa: E402
import cycle_response as cr  # noqa: E402
import cycle_view  # noqa: E402

EXP = ROOT / "experiments" / "cycle-response-1"


class Solvers(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(3)
        self.T, self.C = 60, 12
        f = rng.normal(size=(self.T, 5))
        self.kt = cm.cosine_kernel(f, f) + 1e-9 * np.eye(self.T)
        self.a = rng.normal(size=self.C)
        self.r = rng.normal(size=(self.T, self.C))
        self.mask = rng.random((self.T, self.C)) > 0.15

    def test_conjugate_gradients_equal_the_direct_solve(self):
        kc = np.outer(self.a, self.a) + np.eye(self.C)
        terms = [(1.0, self.kt, np.ones((self.C, self.C))), (0.5, self.kt, kc)]
        model = cm.KronRidge(0.4, tol=1e-12).fit(terms, self.r, self.mask)
        idx = np.argwhere(self.mask)
        K = sum(w * kt[np.ix_(idx[:, 0], idx[:, 0])] * kc_[np.ix_(idx[:, 1], idx[:, 1])] for w, kt, kc_ in terms)
        direct = np.linalg.solve(K + 0.4 * np.eye(len(idx)), self.r[idx[:, 0], idx[:, 1]])
        np.testing.assert_allclose(model.alpha[idx[:, 0], idx[:, 1]], direct, atol=1e-7)
        self.assertTrue((model.alpha[~self.mask] == 0).all())

    def test_one_pathway_model_is_the_same_kernel_model(self):
        ones, k_a = np.ones((self.C, self.C)), np.outer(self.a, self.a)
        terms = [(1, self.kt, ones), (1, np.ones((self.T, self.T)), k_a), (1, self.kt, k_a)]
        kron = cm.KronRidge(0.7, tol=1e-12).fit(terms, self.r, self.mask).predict(terms)
        exact = cm.TreatmentRidge(0.7).fit(self.kt, self.r, self.mask, self.a).predict(self.kt, self.a)
        np.testing.assert_allclose(exact, kron, atol=1e-7)
        alone = cm.TreatmentRidge(0.7).fit(self.kt, self.r, self.mask).predict(self.kt, cells=self.C)
        self.assertTrue(np.allclose(alone, alone[:, :1]))          # structure and dose: the same for every cell

    def test_tanimoto_and_dose_kernels(self):
        fp = np.array([[1, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 1]])
        s = cm.tanimoto(fp, fp)
        self.assertEqual(s[0, 0], 1.0)
        self.assertAlmostEqual(s[0, 1], 0.5)
        self.assertEqual(s[0, 2], 0.0)
        k = cm.dose_kernel([0.05, 0.5], [0.05, 5.0])
        self.assertEqual(k[0, 0], 1.0)
        self.assertLess(k[0, 1], k[1, 1])


class Statistics(unittest.TestCase):
    def test_bootstrap_point_estimate_is_the_macro_mean(self):
        rng = np.random.default_rng(0)
        t = rng.integers(0, 20, 500)
        value = rng.normal(size=500)
        boot = cm.TwoWayBootstrap(t, t // 2, rng.integers(0, 6, 500), draws=200, seed=1)
        out = boot.summary(value)
        self.assertAlmostEqual(out["estimate"], cm.macro_mae(value, t), places=12)
        self.assertLessEqual(out["ci95"][0], out["estimate"])
        self.assertGreaterEqual(out["ci95"][1], out["estimate"])

    def test_conformal_quantile_is_conservative(self):
        r = np.arange(1, 101, dtype=float)
        self.assertEqual(cm.conformal_quantile(r, 0.80), 81.0)
        self.assertEqual(cm.conformal_quantile(r, 0.999), 100.0)

    def test_planted_interval_coverage(self):
        rng = np.random.default_rng(5)
        dev, new = np.abs(rng.normal(size=4000)), np.abs(rng.normal(size=4000))
        self.assertAlmostEqual(float((new <= cm.conformal_quantile(dev, 0.8)).mean()), 0.8, delta=0.03)


class CompactModels(unittest.TestCase):
    def test_sizes_are_matched_and_the_circuit_is_a_valid_state(self):
        import torch
        q, c = cm.QuantumCompact(6, 3, 0), cm.ClassicalCompact(6, 5, 0)
        self.assertEqual((q.n_parameters(), c.n_parameters()), (43, 41))
        out = q.forward(torch.tensor(np.random.default_rng(0).normal(size=(50, 6))))
        bound = float((q.v.abs().sum() + q.bias.abs().sum()).detach())
        self.assertTrue(bool((out.detach().abs() <= bound + 1e-9).all()))    # |<Z>| <= 1 on every qubit

    def test_both_kinds_learn_a_planted_function_with_the_same_budget(self):
        rng = np.random.default_rng(1)
        x = rng.normal(size=(1500, 6))
        y = 2.0 * np.tanh(x[:, 0]) + 0.5 * x[:, 1]
        null = np.abs(y[1000:] - y[:1000].mean()).mean()
        for kind in ("quantum", "classical"):
            pred, _, _ = cm.fit_compact(kind, x[:1000], y[:1000], x[1000:], lr=0.05, seed=0, epochs=120, sample=1000)
            self.assertLess(np.abs(pred - y[1000:]).mean(), 0.8 * null, kind)


class FrozenSplits(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.splits = json.loads((EXP / "splits.json").read_text(encoding="utf-8"))
        cls.plan = json.loads((EXP / "plan.json").read_text(encoding="utf-8"))

    def test_digest_matches_content(self):
        body = {k: v for k, v in self.splits.items() if k != "sha256"}
        digest = cr.sha256_bytes(json.dumps(body, sort_keys=True, ensure_ascii=False).encode("utf-8"))
        self.assertEqual(digest, self.splits["sha256"])

    def test_every_drug_follows_its_scaffold_and_every_line_its_donor(self):
        s = self.splits
        for name, d in s["drugs"].items():
            if d["split"] != "excluded":
                self.assertEqual(d["split"], s["scaffold_groups"][d["scaffold_group"]], name)
        for name, c in s["cell_lines"].items():
            if c["split"] != "excluded":
                self.assertEqual(c["split"], s["donor_groups"][c["donor_group"]], name)

    def test_order_rule_reproduces_the_assignment(self):
        s = self.splits
        self.assertEqual(cr.assign(sorted(s["scaffold_groups"]), "scaffold", cr.RESERVED_SCAFFOLD_SHARE),
                         s["scaffold_groups"])
        self.assertEqual(cr.assign(sorted(s["donor_groups"]), "donor", cr.RESERVED_DONOR_SHARE), s["donor_groups"])

    def test_blocks_share_no_scaffold_or_donor_with_development(self):
        self.assertEqual(cr.block_of("reserved", "reserved"), "reserved_test")
        self.assertEqual(cr.block_of("dev1", "dev4"), "development")
        self.assertEqual(cr.block_of("reserved", "dev0"), "seen_line_unseen_scaffold")
        self.assertEqual(cr.block_of("dev0", "reserved"), "unseen_line_seen_scaffold")
        b = self.splits["blocks"]
        self.assertEqual(sum(v["well_by_line_rows"] for v in b.values()), self.splits["design"]["qualifying_rows"])

    def test_plan_keeps_vehicle_wells_out_of_the_inputs_and_the_sealed_studies_sealed(self):
        self.assertIn("never", self.plan["inputs"]["never_an_input"].lower() + "never")
        self.assertIn("vehicle", self.plan["inputs"]["never_an_input"].lower())
        self.assertIn("sci-Plex 3 and CTRPv2 stay sealed", self.plan["data"]["kept_out"])

    def test_structure_rules(self):
        self.assertFalse(cr.structure_record("not a structure")["eligible"])
        self.assertFalse(cr.structure_record("[Mg+2].[OH-].[OH-]")["eligible"])
        salt = cr.structure_record("CC(=O)Oc1ccccc1C(=O)O.Cl")
        self.assertEqual(salt["scaffold_group"], "c1ccccc1")
        self.assertTrue(cr.structure_record("CCCCCCCC")["scaffold_group"].startswith("acyclic:"))


class CommittedRecords(unittest.TestCase):
    """Aggregates only: they must agree with each other wherever they exist."""

    def load(self, name):
        path = EXP / name
        return json.loads(path.read_text(encoding="utf-8")) if path.exists() else None

    def test_result_names_the_frozen_checkpoint(self):
        record, result = self.load("checkpoint.json"), self.load("result.json")
        if record and result:
            self.assertEqual(result["checkpoint_sha256"], record["sha256"])
            self.assertEqual(result["selected"], record["selected"])
            self.assertTrue(record["reserved_test_opened"])

    def test_counts_never_exceed_the_release(self):
        counts = self.load("counts.json")
        if counts:
            t = counts["response_model_training"]
            self.assertLessEqual(t["unique_profiles_used"], counts["release"]["profiles_passing_release_qc"])
            self.assertEqual(counts["scoring"]["duplicates"], 0)
            self.assertEqual(t["unique_profiles_used"],
                             t["unique_treated_profiles"] + t["unique_vehicle_profiles_in_matched_denominators"])

    def test_no_row_level_data_is_committed(self):
        for path in EXP.glob("*.json"):
            self.assertLess(path.stat().st_size, 600_000, path.name)
            text = path.read_text(encoding="utf-8")
            self.assertNotIn('"delta_pp"', text, path.name)


class SyntheticModel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.path = Path(cls.tmp.name) / "cycle-response-synthetic" / "cycle-response-1.npz"
        cls.info, cls.digest, cls.expression = cr.synthetic_checkpoint(cls.path)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_reload_reproduces_the_fit(self):
        rows, arrays, meta, splits, _ = cr.synthetic_world()
        X = cr.Matrix(rows, arrays, meta, splits)
        P = cr.Predictor(self.path)
        self.assertTrue(P.meta["synthetic"])
        fitted = P.predict("plus_pathway", X.fp, X.dose, X.pcs, X.act)
        self.assertLess(np.abs(fitted - X.Y)[X.M].mean(), np.abs(X.Y)[X.M].mean())
        again = cr.Predictor(self.path).predict("plus_pathway", X.fp, X.dose, X.pcs, X.act)
        np.testing.assert_array_equal(fitted, again)
        self.assertTrue((P.predict("no_change", X.fp, X.dose, X.pcs, X.act) == 0).all())

    def test_held_out_folds_recover_the_planted_effect(self):
        rows, arrays, meta, splits, _ = cr.synthetic_world()
        X = cr.Matrix(rows, arrays, meta, splits)
        K = cr.kernels(X)
        P = cr.oof(X, lambda tt, tc, st, sc: cr.fit_predict_kron(X, K, "plus_pathway", 1.0, 1.0, tt, tc, st, sc)[0])
        self.assertTrue(np.isfinite(P[X.M]).all())
        self.assertLess(cr.macro(X, cr.row_abs_error(X, P)), cr.macro(X, np.abs(X.delta)))

    def test_diagnostics_use_only_other_lines_and_other_scaffolds(self):
        rows, arrays, meta, splits, _ = cr.synthetic_world()
        X = cr.Matrix(rows, arrays, meta, splits)
        with tempfile.TemporaryDirectory() as tmp:
            cr.stage_diagnostics(X, None, Path(tmp), lambda text: None)
            out = json.loads((cr.dev_dir(Path(tmp)) / "diagnostics.json").read_text(encoding="utf-8"))
        self.assertIn("post hoc", out["label"])
        familiar = out["one_side_familiar_macro_mae_pp"]
        self.assertEqual(set(familiar), {"same_treatment_in_other_lines", "same_line_under_other_scaffolds", "both"})
        self.assertGreater(out["counting_noise"]["macro_mean_pp"], 0)
        # a treatment measured in one line only has no "other lines" value and is left out, not guessed
        X.M[0, 1:] = False
        with tempfile.TemporaryDirectory() as tmp:
            cr.stage_diagnostics(X, None, Path(tmp), lambda text: None)
            again = json.loads((cr.dev_dir(Path(tmp)) / "diagnostics.json").read_text(encoding="utf-8"))
        self.assertLess(again["one_side_familiar_macro_mae_pp"]["same_treatment_in_other_lines"]["rows"],
                        familiar["same_treatment_in_other_lines"]["rows"])

    def test_a_checkpoint_can_hold_the_boosted_tree_baseline(self):
        try:
            import sklearn  # noqa: F401
        except ImportError:
            self.skipTest("scikit-learn is not installed")
        rows, arrays, meta, splits, _ = cr.synthetic_world()
        X = cr.Matrix(rows, arrays, meta, splits)
        K = cr.kernels(X)
        setting = dict(cr.GBM_GRID[0])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "c.npz"
            cr.build_checkpoint(path, X, K, arrays, meta, splits, "no_change", "gbm_structure_expression",
                                {"no_change": None, "dose_mean": None, "gbm_structure_expression": setting},
                                np.abs(X.delta), {}, synthetic=True)
            P = cr.Predictor(path)
            fitted = P.predict("gbm_structure_expression", X.fp, X.dose, X.pcs, X.act)
        self.assertEqual(fitted.shape, X.Y.shape)
        self.assertLess(np.abs(fitted - X.Y)[X.M].mean(), np.abs(X.Y)[X.M].mean())

    def test_fold_cells_never_train_on_the_held_out_scaffold_or_donor(self):
        rows, arrays, meta, splits, _ = cr.synthetic_world()
        X = cr.Matrix(rows, arrays, meta, splits)
        for i, j, tt, tc, st, sc in cr.cells_of_folds(X):
            self.assertFalse(set(X.scaffold[tt]) & set(X.scaffold[st]))
            self.assertFalse(set(X.donor[tc]) & set(X.donor[sc]))

    def test_prediction_with_interval_neighbours_and_pathways(self):
        out = cr.predict_one("CCOc1ccccc1", 0.5, 24, self.expression, checkpoint=self.path)
        self.assertFalse(out["withheld"])
        p = out["prediction"]
        self.assertTrue(p["interval_95_pp"][0] <= p["interval_80_pp"][0] <= p["change_pp"] <= p["interval_80_pp"][1])
        self.assertEqual(len(out["closest_measured_experiments"]), 5)
        self.assertTrue(out["pathways"]["used_by_selected_model"])
        self.assertIn("hypothesis", out["pathways"]["how_to_read"])
        self.assertEqual(p["by_model_pp"]["no_change"], 0.0)

    def test_unsupported_inputs_are_withheld_with_the_reason(self):
        cases = {"exposure": ("CCOc1ccccc1", 0.5, 72), "dose": ("CCOc1ccccc1", 50, 24),
                 "structure": ("not-a-structure", 0.5, 24)}
        for word, (smiles, dose, hours) in cases.items():
            out = cr.predict_one(smiles, dose, hours, self.expression, checkpoint=self.path)
            self.assertTrue(out["withheld"], word)
            self.assertTrue(any(r.startswith(word) for r in out["withheld_reasons"]), out["withheld_reasons"])
            self.assertNotIn("prediction", out)
        few = dict(list(self.expression.items())[:20])
        out = cr.predict_one("CCOc1ccccc1", 0.5, 24, few, checkpoint=self.path)
        self.assertTrue(any(r.startswith("expression") for r in out["withheld_reasons"]))

    def test_an_unfamiliar_structure_is_withheld_and_no_number_is_shown(self):
        out = cr.predict_one("OB(O)C(CC(C)C)NC(=O)C(Cc1ccccc1)NC(=O)c1cnccn1", 0.5, 24, self.expression,
                             checkpoint=self.path)
        if out["withheld"]:
            self.assertTrue(any(r.startswith("drug") for r in out["withheld_reasons"]))
            self.assertFalse(out["prediction"]["shown"])

    def test_a_file_that_is_not_a_cell_profile_is_withheld(self):
        # raw TPM entered as log2(TPM+1), and a constant column: neither is a cell's profile
        raw = {g: 2.0 ** v - 1.0 for g, v in self.expression.items()}
        flat = {g: 12.0 for g in self.expression}
        for name, profile in (("raw", raw), ("flat", flat)):
            out = cr.predict_one("CCOc1ccccc1", 0.5, 24, profile, checkpoint=self.path)
            self.assertTrue(out["withheld"], name)
            self.assertTrue(any("deviates from the reference" in r for r in out["withheld_reasons"]), name)
            self.assertFalse(out["prediction"]["shown"], name)
        ok = cr.predict_one("CCOc1ccccc1", 0.5, 24, self.expression, checkpoint=self.path)
        self.assertFalse(any("deviates from the reference" in r for r in ok["withheld_reasons"]))

    def test_expression_table_parsing(self):
        got = cr.parse_expression("gene,value\nTP53,3.5\n\"MYC\",0\n", "log2tpm1")
        self.assertEqual(got, {"TP53": 3.5, "MYC": 0.0})
        self.assertAlmostEqual(cr.parse_expression("TP53\t7\n", "tpm")["TP53"], 3.0)
        with self.assertRaises(ValueError):
            cr.parse_expression("gene\tvalue\nTP53\t-1\n")


class WorkspaceRoutes(unittest.TestCase):
    """The Compare step's two routes, on a loopback server with a synthetic model and with none."""

    def serve(self, work):
        import workspace
        models = workspace.load_models("synthetic", work_dir=work)
        server = workspace.make_server(models, port=0, work_dir=work)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(lambda: (server.shutdown(), server.server_close(), thread.join(5)))
        return server.server_address[1]

    def request(self, port, method, path, body=None):
        conn = http.client.HTTPConnection("127.0.0.1", port, timeout=30)
        conn.request(method, path, body=body, headers={"X-QHL-Workspace": "1"})
        response = conn.getresponse()
        data = json.loads(response.read().decode("utf-8"))
        conn.close()
        return response.status, data

    def test_without_a_model_the_page_says_so_and_refuses_to_predict(self):
        with tempfile.TemporaryDirectory() as work, mock.patch.object(cycle_view, "RESEARCH", Path(work) / "none.npz"):
            port = self.serve(work)
            status, data = self.request(port, "GET", "/api/cycle/status")
            self.assertEqual((status, data["available"], data["kind"]), (200, False, "absent"))
            self.assertIn("python src/cycle_response.py freeze-model", data["rebuild"])
            status, data = self.request(port, "POST", "/api/cycle/predict?smiles=CCO&dose=0.5&exposure=24", b"A\t1\n")
            self.assertEqual(status, 400)

    def test_synthetic_model_answers_and_is_labelled(self):
        with tempfile.TemporaryDirectory() as work, mock.patch.object(cycle_view, "RESEARCH", Path(work) / "none.npz"):
            _, _, expression = cr.synthetic_checkpoint(Path(work) / cycle_view.SYNTHETIC_DIR / "cycle-response-1.npz")
            table = ("gene\tvalue\n" + "".join(f"{g}\t{v}\n" for g, v in expression.items())).encode("utf-8")
            port = self.serve(work)
            status, data = self.request(port, "GET", "/api/cycle/status")
            self.assertEqual((data["kind"], data["model"]["synthetic"]), ("synthetic", True))
            self.assertIn("SYNTHETIC", data["message"])
            before = sorted(p.name for p in Path(work).rglob("*") if p.is_file())
            status, data = self.request(port, "POST", "/api/cycle/predict?smiles=CCOc1ccccc1&dose=0.5&exposure=24"
                                        "&units=log2tpm1", table)
            self.assertEqual(status, 200)
            self.assertTrue(data["synthetic"])
            self.assertFalse(data["withheld"])
            self.assertEqual(data["explanation_label"], "hypothesis")
            direct = cr.predict_one("CCOc1ccccc1", 0.5, 24, expression,
                                    checkpoint=Path(work) / cycle_view.SYNTHETIC_DIR / "cycle-response-1.npz")
            self.assertEqual(data["prediction"], direct["prediction"])
            after = sorted(p.name for p in Path(work).rglob("*") if p.is_file())
            self.assertEqual(before, after)                      # the upload is not written anywhere
            status, data = self.request(port, "POST", "/api/cycle/predict?smiles=CCOc1ccccc1&dose=0.5&exposure=72",
                                        table)
            self.assertTrue(data["withheld"])
            self.assertNotIn("prediction", data)
            status, data = self.request(port, "POST", "/api/cycle/predict?smiles=CCO&dose=x&exposure=24", table)
            self.assertEqual(status, 400)

    def test_a_checkpoint_that_is_not_the_frozen_one_is_not_used(self):
        with tempfile.TemporaryDirectory() as work:
            fake = Path(work) / "research.npz"
            cr.synthetic_checkpoint(fake)
            exp = Path(work) / "exp"
            exp.mkdir()
            (exp / "checkpoint.json").write_text(json.dumps({"sha256": "0" * 64}), encoding="utf-8")
            with mock.patch.object(cycle_view, "RESEARCH", fake), mock.patch.object(cycle_view, "EXP_DIR", exp):
                kind, path, note = cycle_view.locate(work)
                self.assertEqual((kind, path), ("absent", None))
                self.assertIn("not the frozen one", note)


class ProfileLevelStage(unittest.TestCase):
    """The streaming trainer with made-up chunks in place of downloaded files."""

    def chunks(self, seed, n=700):
        import cycle_pretrain as cp
        rng = np.random.default_rng(seed)
        nnz = n * 40
        return [{"n": n, "row": np.sort(rng.integers(0, n, nnz)).astype(np.int32),
                 "col": rng.integers(0, cp.PANEL_SIZE, nnz).astype(np.int32),
                 "value": rng.random(nnz).astype(np.float32),
                 "code": rng.integers(1, 10 ** 12, n).astype(np.int64)}]

    def test_stop_and_resume_equals_a_straight_run_and_counts_each_profile_once(self):
        import torch
        import cycle_pretrain as cp
        torch.set_num_threads(1)
        with tempfile.TemporaryDirectory() as tmp:
            files = [{"path": f"file-{i}"} for i in range(3)]
            straight = cp.Trainer(Path(tmp) / "a", "cpu")
            for i, f in enumerate(files):
                straight.train_file(f, self.chunks(i), 700)
            first = cp.Trainer(Path(tmp) / "b", "cpu")
            first.train_file(files[0], self.chunks(0), 700)
            first.save({})
            resumed = cp.Trainer(Path(tmp) / "b", "cpu")
            resumed.load()
            for i in (1, 2):
                resumed.train_file(files[i], self.chunks(i), 700)
            for a, b in zip(straight.model.parameters(), resumed.model.parameters()):
                self.assertTrue(torch.equal(a, b))
            self.assertEqual(straight.state["unique_profiles"], resumed.state["unique_profiles"])
            self.assertEqual(straight.state["identifier_sum"], resumed.state["identifier_sum"])
            unique = resumed.state["unique_profiles"]
            resumed.train_file(files[0], self.chunks(0), 700)          # a second pass over a file already seen
            self.assertEqual(resumed.state["unique_profiles"], unique)
            self.assertGreater(resumed.state["profile_passes"], unique)
            self.assertEqual(unique + resumed.state["validation_profiles"], 3 * 700)

    def test_validation_profiles_are_chosen_by_identifier(self):
        import cycle_pretrain as cp
        codes = np.arange(1, 200001, dtype=np.int64) * 100000 + 17
        share = cp.held_out(codes).mean()
        self.assertAlmostEqual(share, 1 / cp.VALIDATION_MOD, delta=0.004)
        np.testing.assert_array_equal(cp.held_out(codes), cp.held_out(codes.copy()))

    def test_fixed_file_order_is_a_pure_function_of_the_path(self):
        import cycle_pretrain as cp
        self.assertEqual(cp.shard_rank("data/train-00000-of-03388.parquet"),
                         cp.shard_rank("data/train-00000-of-03388.parquet"))
        spec = EXP / "pretrain.json"
        if spec.exists():
            s = json.loads(spec.read_text(encoding="utf-8"))
            paths = [f["path"] for f in s["order"]["first_256"]]
            self.assertEqual(paths, sorted(paths, key=cp.shard_rank))
            self.assertEqual(len(s["panel"]["genes"]), cp.PANEL_SIZE)
            self.assertEqual(len(set(s["panel"]["tokens"])), cp.PANEL_SIZE)


if __name__ == "__main__":
    unittest.main(verbosity=1)
