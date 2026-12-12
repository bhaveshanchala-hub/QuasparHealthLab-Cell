"""Synthetic checks for the 0.3.0 equation benchmark.

No PRISM or DepMap download is needed. The checks show that the shared
``FamilyFit`` reproduces the existing ``DrugSpecificModel`` for the tissue and
expression equations, solves the new full equation exactly (with its separate
tissue penalty), selects settings inside donor-grouped folds as the 0.2.0 test
does, scores with donor weights exactly as resampling with copies does, and
that the shuffled control never leaves a cell with its own profile.
"""

import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

SRC = Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC))
import donor_signal_diagnostic as dsd  # noqa: E402
import equation_benchmark as eb  # noqa: E402

DOSES = 10.0 / 4.0 ** np.arange(8)


def _data(seed=0, n_cells=90, n_genes=12):
    rng = np.random.default_rng(seed)
    matrix = rng.standard_normal((n_cells, n_genes))
    tissue = np.array(["Lung", "Breast", "Skin"], dtype=object)[np.arange(n_cells) % 3]
    tissue_effect = {"Lung": 0.3, "Breast": -0.2, "Skin": 0.0}
    rows = []
    for drug in (0, 1):
        sign = 1.0 if drug == 0 else -1.0
        for cell in range(n_cells):
            for code, dose in enumerate(DOSES):
                if rng.random() < 0.05:
                    continue  # a few missing doses
                strength = (8 - code) / 8.0
                y = (-0.5 * strength + sign * strength * matrix[cell, 0] + 0.4 * matrix[cell, 1]
                     + strength * tissue_effect[tissue[cell]] + 0.15 * rng.standard_normal())
                rows.append((drug, cell, code, dose, y))
    rows = np.array(rows)
    data = {
        "compound_index": rows[:, 0].astype(np.int64), "cell_index": rows[:, 1].astype(np.int64),
        "codes": rows[:, 2].astype(np.int64), "doses": rows[:, 3], "responses": rows[:, 4],
        "matrix": matrix, "gene_ids": [f"G{i} ({100 + i})" for i in range(n_genes)], "n_compounds": 2,
        "cell_tissue": tissue,
    }
    donor_of_cell = [f"donor{c // 2}" for c in range(n_cells)]
    return data, donor_of_cell


def _rows(data, drug, cells):
    return np.flatnonzero((data["compound_index"] == drug) & np.isin(data["cell_index"], cells))


class FamilyFitTest(unittest.TestCase):
    def setUp(self):
        self.data, self.donor = _data()
        self.tr = _rows(self.data, 0, np.arange(0, 70))
        self.ev = _rows(self.data, 0, np.arange(70, 90))
        self.fit = eb.FamilyFit(gene_counts=(3, 6)).fit(self.data, self.tr, self.data["matrix"])

    def test_tissue_and_expression_equal_the_existing_models(self):
        for alpha in (1e3, 10.0, 1.0):
            old = dsd.DrugSpecificModel("drug_tissue").fit(self.data, self.tr).predict(self.data, self.ev, alpha)
            new = self.fit.predict(self.data, self.ev, self.data["matrix"], eb.E1, None, 1.0, [alpha])[:, 0]
            np.testing.assert_allclose(new, old, rtol=0, atol=1e-10)
            for k in (3, 6):
                old = dsd.DrugSpecificModel("bounded_expression", n_genes=k).fit(self.data, self.tr)
                new = self.fit.predict(self.data, self.ev, self.data["matrix"], eb.E2, k, 1.0, [alpha])[:, 0]
                np.testing.assert_allclose(new, old.predict(self.data, self.ev, alpha), rtol=0, atol=1e-10)
                np.testing.assert_array_equal(np.sort(self.fit.cols[self.fit.position[k]]), old.cols)

    def test_full_equation_is_the_exact_ridge_with_a_tissue_penalty(self):
        fit = self.fit
        design = fit.design(self.data, fit.train_rows, self.data["matrix"]) - fit.col_mean
        resid = self.data["responses"][fit.train_rows] - fit.dose_median[self.data["codes"][fit.train_rows]]
        target = resid - resid.mean()
        for eq in (eb.E3, eb.E3A):
            for lam in (1.0, 0.1):
                coef, subset, cols = fit.coefficients(eq, 3, lam, [10.0])
                penalty = np.array([10.0 * lam if c in set(cols.get("T", [])) | set(cols.get("Tz", [])) else 10.0
                                    for c in subset])
                d = design[:, subset]
                direct = np.linalg.solve(d.T @ d + np.diag(penalty), d.T @ target)
                np.testing.assert_allclose(coef[:, 0], direct, rtol=1e-8, atol=1e-10)
        # without expression the full equation is the tissue baseline
        parts = fit.parts(self.data, self.ev, self.data["matrix"], eb.E3, 3, 1.0, [1e12])
        self.assertLess(np.abs(parts["X"]).max() + np.abs(parts["Xz"]).max(), 1e-8)

    def test_unseen_lineage_gets_no_tissue_part(self):
        data = dict(self.data)
        data["cell_tissue"] = self.data["cell_tissue"].copy()
        data["cell_tissue"][75] = "Ampulla of Vater"
        rows = _rows(data, 0, [75])
        parts = self.fit.parts(data, rows, data["matrix"], eb.E3, 3, 1.0, [1.0])
        self.assertTrue(np.all(parts["T"] == 0) and np.all(parts["Tz"] == 0))
        self.assertTrue(np.any(parts["X"] != 0))

    def test_selection_matches_the_existing_nested_selection(self):
        finals, choice, _folds, _plan = eb.select_and_fit(self.data, self.tr, self.donor, 1904, self.data["matrix"],
                                                          equations=(eb.E1, eb.E2), gene_counts=(3, 6))
        rules = dict(dsd.KNOWN_DRUG_RULES, bounded_expression_gene_counts=(3, 6))
        for eq, kind in ((eb.E1, "drug_tissue"), (eb.E2, "bounded_expression")):
            model, record = dsd.select_drug_specific(kind, self.data, self.tr, self.donor, 1904, rules=rules)
            self.assertEqual(choice[eq]["alpha"], record["alpha"])
            if eq == eb.E2:
                self.assertEqual(choice[eq]["n_genes"], record["n_genes"])
            mine = finals["real"].predict(self.data, self.ev, self.data["matrix"], eq, choice[eq]["n_genes"], 1.0,
                                          [choice[eq]["alpha"]])[:, 0]
            np.testing.assert_allclose(mine, model.predict(self.data, self.ev, record["alpha"]), atol=1e-10)

    def test_fold_records_never_mix_donors(self):
        plan = dsd.inner_folds(self.tr, self.data["cell_index"], self.donor, 5, 1904)
        for fit_rows, val_rows in plan:
            a = {self.donor[c] for c in self.data["cell_index"][fit_rows]}
            b = {self.donor[c] for c in self.data["cell_index"][val_rows]}
            self.assertFalse(a & b)

    def test_stability_summary_reports_folds(self):
        finals, choice, folds, _ = eb.select_and_fit(self.data, self.tr, self.donor, 1904, self.data["matrix"],
                                                     equations=(eb.E3,), gene_counts=(3, 6))
        summary = eb.stability_summary(finals["real"], folds, choice, self.data["gene_ids"], eb.E3, top=3)
        self.assertEqual(summary["n_folds"], 5)
        self.assertEqual(summary["top_weights"][0]["gene"], "G0 (100)")
        self.assertGreaterEqual(summary["top_weights"][0]["folds_selected_same_sign"], 4)
        shares = summary["term_variance_share_validation_rows"]
        self.assertAlmostEqual(sum(v["mean"] for v in shares.values()), 1.0, places=6)


class ScorerTest(unittest.TestCase):
    def _random(self, seed=3):
        rng = np.random.default_rng(seed)
        n = 600
        comp = rng.integers(0, 5, n)
        code = rng.integers(0, 4, n)
        cell = rng.integers(0, 30, n)
        donor = [f"d{c // 2}" for c in cell]
        y = rng.standard_normal(n)
        p = y + 0.5 * rng.standard_normal(n)
        q = y + 0.8 * rng.standard_normal(n)
        return y, p, q, comp, code, cell, donor

    def test_unit_weights_equal_the_existing_metrics(self):
        y, p, q, comp, code, cell, donor = self._random()
        scorer = eb.PairedScorer(y, comp, code, cell, donor)
        _per, macro = scorer.cell_effect([scorer.aggregate(p), scorer.aggregate(q)])
        self.assertAlmostEqual(macro[0], dsd._cell_effect_mae(y, p, comp, code, cell)[0], places=12)
        self.assertAlmostEqual(macro[1], dsd._cell_effect_mae(y, q, comp, code, cell)[0], places=12)
        _rper, rmacro = scorer.row_error([p])
        self.assertAlmostEqual(rmacro[0], dsd._compound_macro_mae(y, p, comp)[0], places=12)

    def test_donor_weights_equal_resampling_with_copies(self):
        y, p, _q, comp, code, cell, donor = self._random(seed=5)
        scorer = eb.PairedScorer(y, comp, code, cell, donor)
        groups = {}
        for i, d in enumerate(donor):
            groups.setdefault(d, []).append(i)
        groups = {d: np.asarray(v) for d, v in groups.items()}
        draws = dsd._cluster_draws(groups, 3, seed=11)
        rng = np.random.default_rng(11)
        for idx, copy_id in draws:
            picked = rng.integers(0, len(groups), size=len(groups))
            counts = np.bincount(picked, minlength=len(groups))
            key = cell[idx] * 1000 + copy_id
            expected = dsd._cell_effect_mae(y[idx], p[idx], comp[idx], code[idx], key)[0]
            _per, macro = scorer.cell_effect([scorer.aggregate(p)], counts)
            self.assertAlmostEqual(macro[0], expected, places=12)
            _rper, rmacro = scorer.row_error([p], counts)
            self.assertAlmostEqual(rmacro[0], dsd._compound_macro_mae(y[idx], p[idx], comp[idx])[0], places=12)

    def test_bootstrap_is_paired(self):
        y, p, _q, comp, code, cell, donor = self._random()
        scorer = eb.PairedScorer(y, comp, code, cell, donor)
        macro, per = eb.paired_bootstrap(scorer, [p, p], ["a", "b"], {"same": ("a", "b")}, n_boot=20)
        self.assertEqual(set(macro["same"]["cell_effect"]), {0.0})
        self.assertTrue(np.all(per["same"][np.isfinite(per["same"])] == 0.0))


class ControlAndRuleTest(unittest.TestCase):
    def test_shuffled_expression_has_no_fixed_points_within_lineage(self):
        data, _donor = _data(n_cells=40)
        data["cell_tissue"] = data["cell_tissue"].copy()
        data["cell_tissue"][7] = "Bone"
        data["cell_tissue"][8] = "Eye"
        dev = list(range(40))
        shuffled, record = eb.shuffled_matrix(data, dev, seed=1)
        self.assertEqual(record["n_cells_with_own_profile"], 0)
        for c in dev:
            self.assertFalse(np.array_equal(shuffled[c], data["matrix"][c]))
            source = int(np.flatnonzero((data["matrix"] == shuffled[c]).all(axis=1))[0])
            if c not in (7, 8):
                self.assertEqual(data["cell_tissue"][source], data["cell_tissue"][c])
        self.assertEqual(sorted(map(tuple, shuffled.tolist())), sorted(map(tuple, data["matrix"].tolist())))

    def test_winner_rule(self):
        def table(**improves):
            out = {k: {"improves": improves.get(k, False)} for k in eb.DECISIONS}
            out["_point"] = {eb.E2: 0.5, eb.E3A: 0.4}
            return out
        self.assertEqual(eb.choose_winner(table())["winner"], eb.E0)
        self.assertEqual(eb.choose_winner(table(D1=True))["winner"], eb.E1)
        # expression beats tissue but not its shuffled control: not chosen
        self.assertEqual(eb.choose_winner(table(D1=True, D3=True, D7=True, D8=True))["winner"], eb.E1)
        self.assertEqual(eb.choose_winner(table(D1=True, D3=True, D6=True, D7=True, D8=True))["winner"], eb.E3)
        self.assertEqual(eb.choose_winner(table(D1=True, D3=True, D4=True, D6=True, D8=True))["winner"], eb.E3A)
        self.assertEqual(eb.choose_winner(table(D1=True, D2=True, D4=True, D6=True))["winner"], eb.E3A)
        self.assertEqual(eb.choose_winner(table(D5=True))["winner"], eb.G)


def _write_checkpoint(path, data, equation=eb.E3, drug=1, train_cells=np.arange(0, 70)):
    """A one-drug checkpoint on synthetic data, with the reference rows the dose table is read from."""
    tr = _rows(data, drug, train_cells)
    fit = eb.FamilyFit(gene_counts=(3, 6)).fit(data, tr, data["matrix"])
    choice = {"n_genes": 3, "tissue_penalty": 0.1, "alpha": 10.0}
    arrays, meta = eb._checkpoint_arrays(fit, equation, choice, "c0000")
    path = Path(path)
    np.savez(path / "arrays.npz", **arrays)
    np.savez(path / "reference_predictions.npz", cells=np.array([f"cell{c}" for c in range(90)]),
             broads=np.array(["drug-1"]), cell=data["cell_index"][tr].astype(np.int32),
             broad=np.zeros(tr.size, dtype=np.int32), conc=data["doses"][tr], code=data["codes"][tr].astype(np.int8),
             prediction=np.zeros(tr.size))
    genes = [data["gene_ids"][int(c)] for c in fit.cols] if equation != eb.E1 else []
    manifest = {"checkpoint_format": eb.CHECKPOINT_FORMAT, "equation": equation,
                "features": {"gene_ids": data["gene_ids"]},
                "compounds": [{"broad_id": "drug-1", "prefix": "c0000", "screened_gene_ids": genes, **meta}],
                "arrays_sha256": eb.file_sha256(path / "arrays.npz"),
                "reference_predictions_sha256": eb.file_sha256(path / "reference_predictions.npz")}
    (path / "manifest.json").write_text(json.dumps(manifest))
    return fit


def _frame(data, order=None):
    order = np.arange(len(data["gene_ids"])) if order is None else np.asarray(order)
    headers = [data["gene_ids"][int(g)] for g in order]
    return eb.ExpressionFrame(headers, {f"cell{c}": data["matrix"][c][order] for c in range(90)})


def _predictions(records):
    return np.array([np.nan if r["prediction"] is None else r["prediction"] for r in records])


class CheckpointTest(unittest.TestCase):
    def setUp(self):
        self.data, _ = _data()
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path = Path(self.tmp.name)
        self.fit = _write_checkpoint(self.path, self.data)
        self.ev = _rows(self.data, 1, np.arange(70, 90))
        self.lineage = {f"cell{c}": str(self.data["cell_tissue"][c]) for c in range(90)}
        self.requests = [{"cell_id": f"cell{c}", "compound_id": "drug-1", "concentration": float(d), "unit": "uM"}
                         for c, d in zip(self.data["cell_index"][self.ev], self.data["doses"][self.ev])]

    def test_saved_checkpoint_reproduces_the_fit(self):
        expected = self.fit.predict(self.data, self.ev, self.data["matrix"], eb.E3, 3, 0.1, [10.0])[:, 0]
        records = eb.predict_requests(self.path, self.requests, _frame(self.data), self.lineage, strict=True)
        np.testing.assert_allclose(_predictions(records), expected, rtol=0, atol=1e-12)
        np.testing.assert_array_equal([r["dose_code"] for r in records], self.data["codes"][self.ev])
        with open(self.path / "arrays.npz", "ab") as handle:
            handle.write(b"x")
        with self.assertRaisesRegex(ValueError, "differ"):
            eb.load_checkpoint(self.path)

    def test_equivalent_units_give_identical_predictions(self):
        base = _predictions(eb.predict_requests(self.path, self.requests, _frame(self.data), self.lineage))
        for unit, factor in (("nM", 1e3), ("mM", 1e-3), ("M", 1e-6), ("pM", 1e6), ("µM", 1.0)):
            converted = [{**r, "concentration": r["concentration"] * factor, "unit": unit} for r in self.requests]
            records = eb.predict_requests(self.path, converted, _frame(self.data), self.lineage, strict=True)
            np.testing.assert_array_equal(_predictions(records), base)
        # a concentration inside the frozen 1.10-fold tolerance is predicted at the tested concentration
        nudged = [{**r, "concentration": r["concentration"] * 1.08} for r in self.requests]
        records = eb.predict_requests(self.path, nudged, _frame(self.data), self.lineage, strict=True)
        np.testing.assert_array_equal(_predictions(records), base)
        np.testing.assert_array_equal([r["tested_concentration_uM"] for r in records],
                                      self.data["doses"][self.ev])

    def test_reordered_gene_columns_give_identical_predictions(self):
        base = _predictions(eb.predict_requests(self.path, self.requests, _frame(self.data), self.lineage))
        rng = np.random.default_rng(7)
        for _ in range(3):
            order = rng.permutation(len(self.data["gene_ids"]))
            records = eb.predict_requests(self.path, self.requests, _frame(self.data, order), self.lineage,
                                          strict=True)
            np.testing.assert_array_equal(_predictions(records), base)
        # extra columns, and bare Entrez ids as headers, change nothing
        headers = [h.split("(")[1].rstrip(")") for h in self.data["gene_ids"]] + ["EXTRA (999999)", "no id"]
        rows = {f"cell{c}": np.r_[self.data["matrix"][c], 5.0, 6.0] for c in range(90)}
        records = eb.predict_requests(self.path, self.requests, eb.ExpressionFrame(headers, rows), self.lineage,
                                      strict=True)
        np.testing.assert_array_equal(_predictions(records), base)

    def test_inconsistent_doses_are_refused(self):
        frame = _frame(self.data)
        first = self.requests[0]
        code = int(self.data["codes"][self.ev][0])

        def problem(**changes):
            record = eb.predict_requests(self.path, [{**first, **changes}], frame, self.lineage)[0]
            self.assertIsNone(record["prediction"])
            self.assertIsNone(record["dose_code"])
            return record["problem"]

        self.assertIsNone(eb.predict_requests(self.path, [{**first, "dose_code": code}], frame,
                                              self.lineage)[0]["problem"])
        self.assertRegex(problem(dose_code=(code + 1) % 8), "^conflicting_dose_code:")
        self.assertRegex(problem(concentration=first["concentration"] * 1.5), "^off_grid:")
        self.assertRegex(problem(concentration=first["concentration"] * 2.0), "^off_grid:")
        # the same number in another unit is another dose: off the grid, or in conflict with the stated code
        self.assertRegex(problem(unit="mM"), "^off_grid:")
        self.assertRegex(problem(unit="nM", dose_code=code), "^(conflicting_dose_code|off_grid):")
        self.assertEqual(problem(unit="ug/mL"), "unit_not_accepted:ug/mL")
        self.assertEqual(problem(unit=""), "unit_not_accepted:blank")
        self.assertEqual(problem(concentration="ten"), "concentration_not_a_number")
        self.assertEqual(problem(concentration=0.0), "concentration_not_positive")
        self.assertEqual(problem(concentration=float("nan")), "concentration_not_positive")
        self.assertEqual(problem(compound_id="drug-2"), "unknown_compound")
        self.assertEqual(problem(dose_code="high"), "dose_code_not_an_integer:high")
        with self.assertRaisesRegex(eb.InferenceRefused, "conflicting_dose_code"):
            eb.predict_requests(self.path, [{**first, "dose_code": (code + 1) % 8}], frame, self.lineage, strict=True)

    def test_ambiguous_doses_and_gene_columns_are_refused(self):
        tested = {0: 10.0, 1: 9.5, 2: 0.625}
        self.assertRegex(eb.resolve_dose(tested, 9.8, "uM")[2], "^ambiguous_dose:")
        self.assertEqual(eb.resolve_dose(tested, 0.625, "uM"), (2, 0.625, None))
        self.assertEqual(eb.resolve_dose(tested, 625, "nM")[:2], (2, 0.625))
        self.assertEqual(eb.resolve_dose({}, 1.0, "uM")[2], "compound_has_no_tested_dose")
        with self.assertRaisesRegex(eb.InferenceRefused, "two expression columns"):
            eb.ExpressionFrame(["A (5)", "A (5)"], {})
        with self.assertRaisesRegex(eb.InferenceRefused, "two expression columns"):
            eb.ExpressionFrame(["5", "5"], {})
        # a gene the drug's model needs is absent: refused, never filled in by position
        needed = eb.gene_identifier(self.data["gene_ids"][int(self.fit.cols[0])])
        keep = [i for i, g in enumerate(self.data["gene_ids"]) if eb.gene_identifier(g) != needed]
        record = eb.predict_requests(self.path, self.requests[:1], _frame(self.data, keep), self.lineage)[0]
        self.assertEqual((record["prediction"], record["problem"]), (None, "missing_genes"))
        record = eb.predict_requests(self.path, [{**self.requests[0], "cell_id": "cell-x"}], _frame(self.data),
                                     {**self.lineage, "cell-x": "Lung"})[0]
        self.assertEqual(record["problem"], "missing_expression")
        record = eb.predict_requests(self.path, self.requests[:1], _frame(self.data), {})[0]
        self.assertEqual(record["problem"], "missing_lineage")

    def test_entrez_ids_shared_by_two_genes_need_their_symbol(self):
        # DepMap 24Q4 carries 17 Entrez ids on two columns each; such a gene is matched on symbol and id together
        shared = eb.shared_entrez_ids(["RLN2 (6013)", "RLN1 (6013)", "TP53 (7157)"])
        self.assertEqual(shared, {"6013"})
        frame = eb.ExpressionFrame(["TP53 (7157)", "RLN1 (6013)", "RLN2 (6013)"], {})
        self.assertEqual(frame.positions(["RLN2 (6013)", "RLN1 (6013)", "TP53 (7157)"], shared), [2, 1, 0])
        # a renamed symbol still matches when its Entrez id is unique on both sides
        self.assertEqual(eb.ExpressionFrame(["P53 (7157)"], {}).positions(["TP53 (7157)"], shared), [0])
        self.assertEqual(eb.ExpressionFrame(["7157"], {}).positions(["TP53 (7157)"], shared), [0])
        # a shared Entrez id without the right symbol is not guessed, even when only one column carries it
        self.assertIsNone(eb.ExpressionFrame(["6013", "7157"], {}).positions(["RLN1 (6013)"], shared))
        self.assertIsNone(eb.ExpressionFrame(["RLN3 (6013)"], {}).positions(["RLN1 (6013)"], shared))
        # two input columns with one Entrez id: only an exact symbol match is accepted
        frame = eb.ExpressionFrame(["A (5)", "B (5)"], {})
        self.assertEqual(frame.positions(["B (5)"]), [1])
        self.assertIsNone(frame.positions(["C (5)"]))
        self.assertIsNone(frame.positions(["no id"]))

    def test_dose_table_needs_the_recorded_reference_rows(self):
        table = eb.checkpoint_dose_table(self.path)
        self.assertEqual(sorted(table["drug-1"]), list(range(8)))
        np.testing.assert_allclose([table["drug-1"][k] for k in range(8)], DOSES)
        with tempfile.TemporaryDirectory() as tmp:
            other = Path(tmp)
            data, _ = _data(seed=3)
            _write_checkpoint(other, data)
            with open(other / "reference_predictions.npz", "ab") as handle:
                handle.write(b"x")
            with self.assertRaisesRegex(ValueError, "reference predictions differ"):
                eb.predict_requests(other, self.requests[:1], _frame(data), self.lineage)


if __name__ == "__main__":
    unittest.main()
