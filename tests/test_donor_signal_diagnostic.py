"""Synthetic unit tests for the donor-signal diagnostic (version 0.2.0).

These do not download the PRISM or DepMap matrices. They cover the numerical
helpers, averaged tied ranks and undefined Spearman cases, Broad's median
replicate collapse and its full matching key, drug-specific models that keep
opposite gene effects apart, isolation of inner-fold training artifacts, and
``strict_expression_claim_v2`` on the report schema that
``expression_contribution`` actually writes.
"""

import copy
import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import donor_signal_diagnostic as dsd  # noqa: E402
import expression_contribution  # noqa: E402


class DualRidgeTest(unittest.TestCase):
    def test_matches_primal_ridge(self):
        rng = np.random.default_rng(0)
        n, p = 20, 200  # p > n, the regime the dual form is for
        x = rng.standard_normal((n, p))
        y = rng.standard_normal(n)
        x_new = rng.standard_normal((7, p))
        alpha = 3.0
        dual_pred = dsd._dual_ridge_fit(x, y, alpha)(x_new)
        primal_w = np.linalg.solve(x.T @ x + alpha * np.eye(p), x.T @ y)
        self.assertTrue(np.allclose(dual_pred, x_new @ primal_w, atol=1e-6))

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
        compound = np.array([0, 0, 0, 1, 1, 1])
        codes = np.zeros(6, dtype=int)
        y = np.array([1.0, 2.0, 3.0, 0.0, 0.0, 6.0])
        pred = np.full(6, 5.0)
        mae, n_comp = dsd._cell_effect_mae(y, pred, compound, codes)
        self.assertEqual(n_comp, 2)
        self.assertAlmostEqual(mae, (2 / 3 + 8 / 3) / 2, places=6)

    def test_perfect_prediction_zero_error(self):
        y = np.array([1.0, 2.0, 9.0])
        mae, n = dsd._cell_effect_mae(y, y.copy(), np.zeros(3, dtype=int), np.zeros(3, dtype=int))
        self.assertAlmostEqual(mae, 0.0, places=9)
        self.assertEqual(n, 1)

    def test_singleton_group_excluded(self):
        y = np.array([1.0, 2.0])
        mae, n = dsd._cell_effect_mae(y, y, np.array([0, 1]), np.array([0, 0]))
        self.assertEqual(n, 0)
        self.assertTrue(math.isnan(mae))

    def test_matches_expression_contribution_definition_with_duplicate_plates(self):
        rng = np.random.default_rng(3)
        n = 400
        compound = rng.integers(0, 6, n)
        codes = rng.integers(0, 8, n)
        cell = rng.integers(0, 12, n)  # repeated (compound, dose, cell) rows act as duplicate plates
        y = rng.standard_normal(n)
        pred = rng.standard_normal(n)
        ours, n_ours = dsd._cell_effect_mae(y, pred, compound, codes, cell)
        theirs = expression_contribution.cell_effect_details(y, pred, compound, cell, codes, np.ones(n, dtype=bool))
        self.assertEqual(n_ours, theirs["n_compounds"])
        self.assertAlmostEqual(ours, theirs["cell_effect_mae"], places=12)


class RankAndSpearmanTest(unittest.TestCase):
    def test_average_ranks_share_tied_positions(self):
        self.assertTrue(np.array_equal(dsd.average_ranks([3.0, 1.0, 2.0, 2.0]), [4.0, 1.0, 2.5, 2.5]))
        self.assertTrue(np.array_equal(dsd.average_ranks([5.0, 5.0, 5.0]), [2.0, 2.0, 2.0]))

    def test_floating_point_noise_counts_as_a_tie(self):
        noisy = np.array([0.3, 0.1 + 0.2, 0.3])  # 0.1 + 0.2 != 0.3 in binary floating point
        self.assertNotEqual(noisy[1], noisy[0])
        self.assertTrue(dsd.is_constant(noisy))
        self.assertTrue(np.array_equal(dsd.average_ranks(noisy), [2.0, 2.0, 2.0]))

    def test_spearman_with_ties_matches_pearson_of_averaged_ranks(self):
        a = np.array([1.0, 2.0, 2.0, 3.0, 4.0])
        b = np.array([1.0, 3.0, 2.0, 2.0, 5.0])
        ra = np.array([1.0, 2.5, 2.5, 4.0, 5.0])
        rb = dsd.average_ranks(b)
        self.assertTrue(np.array_equal(rb, [1.0, 4.0, 2.5, 2.5, 5.0]))
        expected = float(np.corrcoef(ra, rb)[0, 1])
        self.assertAlmostEqual(dsd._spearman(a, b), expected, places=12)

    def test_order_of_tied_rows_does_not_change_rho(self):
        # argsort-of-argsort ranks break ties by position; averaged ranks do not
        y = np.array([1.0, 2.0, 3.0, 4.0])
        tied = np.array([0.0, 0.0, 1.0, 1.0])
        flipped = dsd._spearman(y[::-1], tied[::-1])
        self.assertAlmostEqual(dsd._spearman(y, tied), flipped, places=12)
        self.assertAlmostEqual(dsd._spearman(y, tied), float(np.corrcoef([1, 2, 3, 4], [1.5, 1.5, 3.5, 3.5])[0, 1]))

    def test_constant_inputs_are_undefined_with_a_reason(self):
        out = dsd.spearman_details([1.0, 2.0, 3.0], [0.1 + 0.2, 0.3, 0.3])
        self.assertIsNone(out["rho"])
        self.assertEqual(out["reason"], "constant_second_input")
        self.assertEqual(dsd.spearman_details([1, 1, 1], [1, 2, 3])["reason"], "constant_first_input")
        self.assertEqual(dsd.spearman_details([1, 2], [1, 2])["reason"], "fewer_than_3_pairs")
        self.assertTrue(math.isnan(dsd._spearman([1, 1, 1], [1, 2, 3])))

    def test_within_group_rank_counts_undefined_groups(self):
        compound = np.array([0, 0, 0, 0, 1, 1, 1, 2, 2])
        codes = np.zeros(9, dtype=int)
        y = np.array([1.0, 2.0, 3.0, 4.0, 1.0, 2.0, 3.0, 1.0, 2.0])
        # compound 0: monotone; compound 1: constant prediction (a compound-dose
        # median); compound 2: too few cells
        pred = np.array([1.0, 2.0, 3.0, 4.0, 0.7, 0.7, 0.7, 1.0, 2.0])
        out = dsd._rank_correlation(y, pred, compound, codes)
        self.assertEqual(out["n_groups_defined"], 1)
        self.assertEqual(out["n_groups_total"], 3)
        self.assertEqual(out["n_groups_undefined"]["constant_prediction"], 1)
        self.assertEqual(out["n_groups_undefined"]["fewer_than_3_pairs"], 1)
        self.assertAlmostEqual(out["mean_spearman"], 1.0)

    def test_constant_predictions_everywhere_are_undefined_not_zero(self):
        compound = np.repeat(np.arange(3), 4)
        codes = np.zeros(12, dtype=int)
        y = np.arange(12, dtype=float)
        pred = np.repeat([0.1 + 0.2, 0.5, 0.7], 4)
        pred[1] = 0.3  # float-noise tie with 0.1 + 0.2
        out = dsd._rank_correlation(y, pred, compound, codes)
        self.assertIsNone(out["mean_spearman"])
        self.assertEqual(out["n_groups_undefined"]["constant_prediction"], 3)
        self.assertEqual(out["undefined_reason"], "no_group_with_a_defined_correlation")


class ReplicateCollapseTest(unittest.TestCase):
    def test_median_not_mean_and_missing_wells_are_removed(self):
        rep = np.array([[0.0, 1.0, 10.0, np.nan],
                        [np.nan, np.nan, np.nan, 2.0]])
        slots = np.array([[0, 1, 2], [0, 1, 3], [0, 1, -1]])
        reps, n_wells, n_finite, median, mean = dsd.collapse_replicates(rep, np.array([0, 0, 1]), slots)
        self.assertEqual(median[0], 1.0)            # median of 0, 1, 10 (the mean would be 3.67)
        self.assertAlmostEqual(mean[0], 11 / 3)
        self.assertEqual(median[1], 0.5)            # two finite wells: their midpoint
        self.assertTrue(np.isnan(median[2]))        # no finite well -> missing, like R's NA
        self.assertEqual(n_wells.tolist(), [3, 3, 2])
        self.assertEqual(n_finite.tolist(), [3, 2, 0])

    def test_matching_key_keeps_compound_plates_apart_and_resolves_formatting(self):
        replicate_columns = {}
        for plate, values in (("PLATE_A", ("0.00061034", "10")), ("PLATE_B", ("0.00061034",))):
            for dose in values:
                for well in ("w1", "w2", "w3"):
                    replicate_columns[f"{plate}:{well}:{dose}"] = {
                        "broad_id": "BRD-1", "dose": dose if plate == "PLATE_B" else
                        {"0.00061034": "6.1034e-4", "10": "10"}[dose],
                        "screen_id": "HTS002", "compound_plate": plate, "detection_plate": plate,
                        "well": f"{well}{dose}", "perturbation_type": "experimental_treatment"}
        collapsed = [
            ("BRD-1::0.00061034::HTS002::A", "HTS002", "PLATE_A", "BRD-1", "0.00061034"),
            ("BRD-1::0.00061034::HTS002::B", "HTS002", "PLATE_B", "BRD-1", "0.00061034"),
            ("BRD-1::10.0::HTS002::A", "HTS002", "PLATE_A", "BRD-1", "10.0"),
            ("BRD-1::2.5::HTS002::A", "HTS002", "PLATE_A", "BRD-1", "2.5"),
        ]
        mapping, report = dsd.match_collapsed_to_replicates(collapsed, replicate_columns)
        a = mapping["BRD-1::0.00061034::HTS002::A"]["replicates"]
        b = mapping["BRD-1::0.00061034::HTS002::B"]["replicates"]
        self.assertTrue(all(name.startswith("PLATE_A") for name in a))
        self.assertTrue(all(name.startswith("PLATE_B") for name in b))
        self.assertFalse(set(a) & set(b))  # same compound and dose, different plate: not pooled
        self.assertEqual(report["routes"]["exact_text"], 1)
        self.assertEqual(report["routes"]["numeric_equal_text_differs"], 2)
        self.assertEqual(report["routes"]["no_replicate_wells"], 1)
        self.assertNotIn("BRD-1::2.5::HTS002::A", mapping)
        self.assertEqual(report["n_compound_concentrations_on_more_than_one_plate"], 1)

    def test_replicate_matrix_reader_keeps_identifiers_and_missing_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "rep.csv"
            path.write_text(",c1,c2,c3\nACH-1,0.5,NA,1.5\nACH-2,,2.0,NaN\nACH-3,1,1,1\n", encoding="utf-8")
            rows, names, matrix, info = dsd.read_replicate_matrix(path, {"c1", "c3"}, keep_rows={"ACH-1", "ACH-2"})
        self.assertEqual(rows, ["ACH-1", "ACH-2"])
        self.assertEqual(names, ["c1", "c3"])
        self.assertEqual(matrix[0].tolist(), [0.5, 1.5])
        self.assertTrue(np.isnan(matrix[1]).all())
        self.assertEqual(info["n_rows_in_file"], 3)

    def test_metric_noise_is_unknown_without_a_justified_estimator(self):
        noise = dsd.metric_specific_noise()
        self.assertEqual(noise["status"], "unknown")
        self.assertTrue(noise["reasons"])


def _synthetic_two_drug_data(seed=0, n_cells=120, effect=1.0, noise=0.1):
    """Two drugs whose response to gene 0 has opposite sign. Gene 1 is noise."""
    rng = np.random.default_rng(seed)
    matrix = rng.standard_normal((n_cells, 6))
    doses = 10.0 / 4.0 ** np.arange(8)
    rows = []
    for drug, sign in ((0, +1.0), (1, -1.0)):
        for cell in range(n_cells):
            for code, dose in enumerate(doses):
                strength = (8 - code) / 8.0  # stronger at higher concentration
                y = -0.5 * strength + sign * effect * strength * matrix[cell, 0] + noise * rng.standard_normal()
                rows.append((drug, cell, code, dose, y))
    rows = np.array(rows)
    data = {
        "compound_index": rows[:, 0].astype(np.int64),
        "cell_index": rows[:, 1].astype(np.int64),
        "codes": rows[:, 2].astype(np.int64),
        "doses": rows[:, 3],
        "responses": rows[:, 4],
        "matrix": matrix,
        "gene_ids": [f"G{i} ({i})" for i in range(matrix.shape[1])],
        "n_compounds": 2,
        "cell_tissue": np.array(["lung" if c % 2 else "breast" for c in range(n_cells)], dtype=object),
    }
    donor_of_cell = [f"donor{c // 2}" for c in range(n_cells)]  # two lines share each donor
    return data, donor_of_cell


class OppositeGeneEffectTest(unittest.TestCase):
    RULES = {**dsd.KNOWN_DRUG_RULES, "alphas": (1e3, 1e1, 1e-1), "bounded_expression_gene_counts": (2,)}

    def test_drug_specific_models_keep_opposite_effects_the_global_offset_averages_them(self):
        data, donor_of_cell = _synthetic_two_drug_data()
        # every fourth donor group (both of its lines) is held out
        train_cell = np.array([int(donor_of_cell[c][5:]) % 4 != 0 for c in range(len(donor_of_cell))])
        train = np.flatnonzero(train_cell[data["cell_index"]])
        held = np.flatnonzero(~train_cell[data["cell_index"]])
        global_model, record = dsd.fit_global_ridge(data, train, "biomarker", (1e3, 1e1, 1e-1), donor_of_cell,
                                                    seed=0, biomarker_cols=np.array([0]))
        global_pred = global_model.predict(data, held, record["alpha"])
        signs = {}
        errors = {}
        for drug in (0, 1):
            tr = train[data["compound_index"][train] == drug]
            ev = held[data["compound_index"][held] == drug]
            model, sel = dsd.select_drug_specific("biomarker", data, tr, donor_of_cell, seed=0,
                                                  gene_cols=np.array([0]), rules=self.RULES)
            coef = model.coefficients(model.selected_alpha)
            signs[drug] = np.sign(coef[0])
            pred = model.predict(data, ev, alpha=model.selected_alpha)
            y = data["responses"][ev]
            errors[drug] = (
                dsd._cell_effect_mae(y, pred, data["compound_index"][ev], data["codes"][ev], data["cell_index"][ev])[0],
                dsd._cell_effect_mae(y, global_pred[data["compound_index"][held] == drug],
                                     data["compound_index"][ev], data["codes"][ev], data["cell_index"][ev])[0],
            )
        self.assertEqual(signs[0], 1.0)
        self.assertEqual(signs[1], -1.0)
        # the global per-cell target averages +g and -g to about zero
        offsets = global_model.cell_offsets(data, np.arange(len(donor_of_cell)), record["alpha"])
        self.assertLess(np.abs(offsets).max(), 0.1)
        for drug in (0, 1):
            drug_specific, global_offset = errors[drug]
            self.assertLess(drug_specific, 0.5 * global_offset)

    def test_bounded_expression_screens_the_signal_gene_inside_fit(self):
        data, donor_of_cell = _synthetic_two_drug_data(seed=4)
        rows = np.flatnonzero(data["compound_index"] == 1)
        model = dsd.DrugSpecificModel("bounded_expression", n_genes=1).fit(data, rows)
        self.assertEqual(model.cols.tolist(), [0])

    def test_tissue_model_returns_the_median_for_an_unseen_tissue(self):
        data, donor_of_cell = _synthetic_two_drug_data(seed=5)
        data["cell_tissue"] = data["cell_tissue"].copy()
        data["cell_tissue"][-1] = "never_seen"
        rows = np.flatnonzero((data["compound_index"] == 0) & (data["cell_index"] < 100))
        model = dsd.DrugSpecificModel("drug_tissue").fit(data, rows)
        held = np.flatnonzero((data["compound_index"] == 0) & (data["cell_index"] == len(donor_of_cell) - 1))
        pred = model.predict(data, held, alpha=1.0)
        self.assertTrue(np.allclose(pred, model.dose_median[data["codes"][held]]))


class InnerFoldIsolationTest(unittest.TestCase):
    def test_drug_specific_artifacts_ignore_rows_outside_fit(self):
        data, donor_of_cell = _synthetic_two_drug_data(seed=6)
        fit_rows = np.flatnonzero((data["compound_index"] == 0) & (data["cell_index"] < 80))
        for kind in ("drug_tissue", "biomarker", "bounded_expression"):
            before = dsd.DrugSpecificModel(kind, gene_cols=np.array([0, 1]), n_genes=3).fit(data, fit_rows).artifacts()
            mutated = {**data, "responses": data["responses"].copy(), "matrix": data["matrix"].copy()}
            outside = np.ones(mutated["responses"].size, dtype=bool)
            outside[fit_rows] = False
            mutated["responses"][outside] = 1e6
            mutated["matrix"][80:] = -1e6  # cells never in the fit rows
            after = dsd.DrugSpecificModel(kind, gene_cols=np.array([0, 1]), n_genes=3).fit(mutated, fit_rows).artifacts()
            for key, value in before.items():
                if value is None:
                    self.assertIsNone(after[key])
                elif isinstance(value, np.ndarray):
                    self.assertTrue(np.allclose(value, after[key], equal_nan=True), f"{kind}:{key}")
                else:
                    self.assertAlmostEqual(value, after[key], msg=f"{kind}:{key}")

    def test_every_inner_fold_refits_on_its_own_fit_rows(self):
        data, donor_of_cell = _synthetic_two_drug_data(seed=7)
        train = np.flatnonzero((data["compound_index"] == 1) & (data["cell_index"] < 100))
        seen = []

        class Recording(dsd.DrugSpecificModel):
            def fit(self, data_, rows):
                super().fit(data_, rows)
                seen.append((np.asarray(rows).copy(), self.dose_median.copy()))
                return self

        original = dsd.DrugSpecificModel
        dsd.DrugSpecificModel = Recording
        try:
            rules = {**dsd.KNOWN_DRUG_RULES, "alphas": (10.0, 1.0)}
            dsd.select_drug_specific("bounded_expression", data, train, donor_of_cell, seed=3,
                                     gene_cols=None, rules={**rules, "bounded_expression_gene_counts": (2, 3)})
        finally:
            dsd.DrugSpecificModel = original
        plan = dsd.inner_folds(train, data["cell_index"], donor_of_cell, rules["inner_folds"], 3)
        # one fit per fold and gene count, then one refit on every training row
        self.assertEqual(len(seen), len(plan) * 2 + 1)
        for fold_number, (fit_rows, val_rows) in enumerate(plan):
            for rows, dose_median in seen[2 * fold_number: 2 * fold_number + 2]:
                self.assertTrue(np.array_equal(np.sort(rows), np.sort(fit_rows)))
                self.assertFalse(set(rows.tolist()) & set(val_rows.tolist()))
                fit_donors = {donor_of_cell[c] for c in data["cell_index"][rows]}
                val_donors = {donor_of_cell[c] for c in data["cell_index"][val_rows]}
                self.assertFalse(fit_donors & val_donors)
                # the label-derived baseline comes from this fold's fit rows only
                codes = data["codes"][rows]
                expected = [np.median(data["responses"][rows][codes == c]) for c in range(8)]
                self.assertTrue(np.allclose(dose_median, expected))
        self.assertTrue(np.array_equal(np.sort(seen[-1][0]), np.sort(train)))

    def test_selection_does_not_see_evaluation_rows(self):
        data, donor_of_cell = _synthetic_two_drug_data(seed=8)
        train = np.flatnonzero((data["compound_index"] == 0) & (data["cell_index"] < 90))
        _m, first = dsd.select_drug_specific("biomarker", data, train, donor_of_cell, seed=1,
                                             gene_cols=np.array([0, 2]))
        mutated = {**data, "responses": data["responses"].copy(), "matrix": data["matrix"].copy()}
        mutated["responses"][data["cell_index"] >= 90] = -50.0
        mutated["matrix"][90:] = 50.0
        _m, second = dsd.select_drug_specific("biomarker", mutated, train, donor_of_cell, seed=1,
                                              gene_cols=np.array([0, 2]))
        self.assertEqual(first, second)

    def test_global_ridge_inner_folds_refit_the_label_derived_target(self):
        data, donor_of_cell = _synthetic_two_drug_data(seed=9)
        train = np.flatnonzero(data["cell_index"] < 100)
        fits = []

        class Recording(dsd.GlobalCellOffsetRidge):
            def fit(self, data_, rows):
                super().fit(data_, rows)
                fits.append((np.asarray(rows).copy(), self.cdm.table.copy(), self.train_cells.copy()))
                return self

        original = dsd.GlobalCellOffsetRidge
        dsd.GlobalCellOffsetRidge = Recording
        try:
            dsd.fit_global_ridge(data, train, "broad", (10.0, 1.0), donor_of_cell, seed=2)
        finally:
            dsd.GlobalCellOffsetRidge = original
        plan = dsd.inner_folds(train, data["cell_index"], donor_of_cell, dsd.GLOBAL_INNER_FOLDS, 2)
        self.assertEqual(len(fits), len(plan) + 1)
        for (rows, table, cells), (fit_rows, val_rows) in zip(fits, plan):
            self.assertTrue(np.array_equal(np.sort(rows), np.sort(fit_rows)))
            self.assertFalse(set(cells.tolist()) & set(data["cell_index"][val_rows].tolist()))
            expected = dsd.CompoundDoseMedian().fit(data["responses"], data["compound_index"], data["codes"],
                                                    fit_rows, 2).table
            self.assertTrue(np.allclose(table, expected, equal_nan=True))

    def test_global_ridge_rejects_over_regularization_when_signal_exists(self):
        rng = np.random.default_rng(2)
        n_cells = 80
        matrix = rng.standard_normal((n_cells, 5))
        cell_effect = matrix @ np.array([1.0, -0.5, 0.0, 0.0, 0.0])
        rows = [(d, c, k, 10.0 / 4 ** k, cell_effect[c] + 0.05 * rng.standard_normal())
                for d in range(3) for c in range(n_cells) for k in range(8)]
        rows = np.array(rows)
        data = {"compound_index": rows[:, 0].astype(int), "cell_index": rows[:, 1].astype(int),
                "codes": rows[:, 2].astype(int), "doses": rows[:, 3], "responses": rows[:, 4],
                "matrix": matrix, "gene_ids": [f"G{i}" for i in range(5)], "n_compounds": 3}
        donors = [f"d{i}" for i in range(n_cells)]
        _model, record = dsd.fit_global_ridge(data, np.arange(rows.shape[0]), "broad", (1e6, 1.0, 1e-3), donors, 0)
        self.assertNotEqual(record["alpha"], 1e6)


def _pr7_report(seed=0, full_shift=-0.3, constant_shift=0.0, drug_shift=0.0, perm_shift=0.4, draws=40):
    """A report built with expression_contribution's own slice assembly and rule."""
    rng = np.random.default_rng(seed)
    config = expression_contribution.ExperimentConfig()
    config.bootstrap_draws = draws
    n_compounds, n_cells = 6, 8
    compound = np.repeat(np.arange(n_compounds), n_cells * 2)
    cell = np.tile(np.repeat(np.arange(n_cells), 2), n_compounds)
    codes = np.tile([0, 1], n_compounds * n_cells)
    y = rng.standard_normal(compound.size)
    scaffolds = [f"s{i}" for i in range(n_compounds)]
    donors = [f"d{i}" for i in range(n_cells)]
    mask = np.ones(y.size, dtype=bool)

    def noisy(scale):
        return y + scale * rng.standard_normal(y.size)

    predictions = {}
    for s in config.seeds:
        predictions[f"full/{s}"] = noisy(1.0 + full_shift)
        predictions[f"drug_dose/{s}"] = noisy(1.0 + drug_shift)
        predictions[f"constant_cell/{s}"] = noisy(1.0 + constant_shift)
    comparisons = [("full_minus_drug_dose", "full", "drug_dose"),
                   ("constant_cell_minus_drug_dose", "constant_cell", "drug_dose"),
                   ("full_minus_constant_cell", "full", "constant_cell")]
    development = {}
    permutation = {"role": "exploratory_diagnostic", "slices": {}}
    for name in ("val_scaffold", "val_donor", "val_both"):
        development[name] = expression_contribution.assemble_slice(
            expression_contribution.SLICE_ROLE[name], y, codes, compound, cell, scaffolds, donors, mask,
            predictions, config, comparisons, np.random.default_rng(seed + 1))
        perm = {}
        for s in config.seeds:
            perm[f"permuted/{s}"] = noisy(1.0 + full_shift + perm_shift)
            perm[f"full/{s}"] = predictions[f"full/{s}"]
        permutation["slices"][name] = expression_contribution.assemble_slice(
            "exploratory_expression_permutation", y, codes, compound, cell, scaffolds, donors, mask, perm,
            config, [("permuted_minus_full", "permuted", "full")], np.random.default_rng(seed + 2))
    return {
        "experiment_id": expression_contribution.EXPERIMENT_ID,
        "protocol": config.as_dict(),
        "development": development,
        "expression_permutation": permutation,
        "conclusion": expression_contribution._conclusion(development, permutation),
    }


def _attach_draws(report, value_by_label, n=1000, spread=0.001):
    out = copy.deepcopy(report)
    rng = np.random.default_rng(11)
    for name in dsd.CLAIM_V2_SLICES:
        for section, label, _alt in dsd.CLAIM_V2_TESTS:
            block = (out["development"][name] if section == "development"
                     else out["expression_permutation"]["slices"][name])
            block["differences"][label]["mae"]["draws"] = (
                value_by_label[label] + spread * rng.standard_normal(n)).tolist()
            block["differences"][label]["mae"]["estimate"] = value_by_label[label]
    return out


class StrictClaimV2Test(unittest.TestCase):
    STRONG = {"full_minus_drug_dose": -0.2, "full_minus_constant_cell": -0.2, "permuted_minus_full": 0.2}

    def test_actual_report_schema_without_resamples_is_insufficient_evidence(self):
        report = _pr7_report()
        original = copy.deepcopy(report)
        out = dsd.strict_expression_claim_v2(report)
        self.assertEqual(out["verdict"], "insufficient_evidence")
        self.assertFalse(out["expression_adds_value"])
        self.assertTrue(any("neither resampling draws nor a one-sided p-value" in m for m in out["missing_evidence"]))
        self.assertEqual(report, original)  # never mutates; the v1 result is untouched
        self.assertEqual(out["v1_result_read_only"], original["conclusion"]["expression_adds_reproducible_value"])
        # the seeds and finite comparators were read from the real schema
        self.assertFalse(any("per_seed" in m or "seeds" in m for m in out["missing_evidence"]))

    def test_supported_only_with_resamples_and_every_seed_beating_both_comparators(self):
        report = _attach_draws(_pr7_report(full_shift=-0.6), self.STRONG)
        out = dsd.strict_expression_claim_v2(report)
        seed_checks = out["slices"]["val_scaffold"]["seed_checks"]
        if seed_checks["every_seed_beats_drug_dose"] and seed_checks["every_seed_beats_constant_cell"]:
            self.assertEqual(out["verdict"], "supported", out)
            self.assertTrue(out["expression_adds_value"])
        else:  # pragma: no cover - guards the synthetic draw
            self.fail("synthetic full model should beat both comparators on every seed")

    def test_resamples_crossing_zero_are_not_supported(self):
        weak = dict(self.STRONG, full_minus_constant_cell=-0.0005)
        report = _attach_draws(_pr7_report(full_shift=-0.6), weak, spread=0.01)
        out = dsd.strict_expression_claim_v2(report)
        self.assertEqual(out["verdict"], "not_supported")
        test = out["slices"]["val_scaffold"]["tests"]["full_minus_constant_cell"]
        self.assertGreater(test["p_value"], test["level"])

    def test_missing_seed_fails_closed(self):
        report = _attach_draws(_pr7_report(full_shift=-0.6), self.STRONG)
        del report["development"]["val_both"]["models"]["full"]["per_seed"]["full/1911"]
        out = dsd.strict_expression_claim_v2(report)
        self.assertEqual(out["verdict"], "insufficient_evidence")
        self.assertFalse(out["expression_adds_value"])

    def test_undeclared_protocol_seeds_fail_closed(self):
        report = _attach_draws(_pr7_report(full_shift=-0.6), self.STRONG)
        report["protocol"]["seeds"] = [1904]
        self.assertEqual(dsd.strict_expression_claim_v2(report)["verdict"], "insufficient_evidence")

    def test_non_finite_comparator_fails_closed(self):
        report = _attach_draws(_pr7_report(full_shift=-0.6), self.STRONG)
        report["development"]["val_scaffold"]["models"]["constant_cell"]["per_seed"]["constant_cell/1904"]["mae"] = float("nan")
        self.assertEqual(dsd.strict_expression_claim_v2(report)["verdict"], "insufficient_evidence")

    def test_missing_comparison_interval_fails_closed(self):
        report = _attach_draws(_pr7_report(full_shift=-0.6), self.STRONG)
        del report["development"]["val_both"]["differences"]["full_minus_constant_cell"]
        out = dsd.strict_expression_claim_v2(report)
        self.assertEqual(out["verdict"], "insufficient_evidence")
        report = _attach_draws(_pr7_report(full_shift=-0.6), self.STRONG)
        report["expression_permutation"]["slices"]["val_scaffold"]["differences"]["permuted_minus_full"]["mae"]["percentile_97_5"] = None
        self.assertEqual(dsd.strict_expression_claim_v2(report)["verdict"], "insufficient_evidence")

    def test_too_few_resamples_or_wrong_p_value_fail_closed(self):
        report = _attach_draws(_pr7_report(full_shift=-0.6), self.STRONG, n=50)
        out = dsd.strict_expression_claim_v2(report)
        self.assertEqual(out["verdict"], "insufficient_evidence")
        self.assertGreater(out["min_bootstrap_draws"], 50)
        report = _pr7_report(full_shift=-0.6)
        for name in dsd.CLAIM_V2_SLICES:
            for section, label, alt in dsd.CLAIM_V2_TESTS:
                block = (report["development"][name] if section == "development"
                         else report["expression_permutation"]["slices"][name])
                block["differences"][label]["mae"]["p_value_one_sided"] = 1e-6
                block["differences"][label]["mae"]["p_value_alternative"] = "greater" if alt == "less" else "less"
        self.assertEqual(dsd.strict_expression_claim_v2(report)["verdict"], "insufficient_evidence")

    def test_empty_or_missing_report_is_insufficient(self):
        self.assertEqual(dsd.strict_expression_claim_v2({})["verdict"], "insufficient_evidence")
        out = dsd.evaluate_claim_v2_file("/nonexistent/metrics.json")
        self.assertEqual(out["verdict"], "insufficient_evidence")

    def test_bootstrap_p_value(self):
        draws = np.array([-0.3, -0.2, -0.1, 0.1])
        self.assertAlmostEqual(dsd.bootstrap_p_value(draws, "less"), 2 / 5)
        self.assertAlmostEqual(dsd.bootstrap_p_value(draws, "greater"), 4 / 5)
        with self.assertRaises(ValueError):
            dsd.bootstrap_p_value([np.nan], "less")

    def test_v1_rule_text_is_unchanged(self):
        rule = expression_contribution.ExperimentConfig().as_dict()["expression_claim_rule"]
        self.assertTrue(rule.startswith("Pretreatment expression adds reproducible predictive value only"))
        self.assertIn("both seeds agree in sign", rule)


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

    def test_superseded_results_are_labeled(self):
        old = dsd.SUPERSEDED_RESULTS["qhl-hts002-donor-signal-diagnostic-0.1.0"]
        self.assertEqual(old["status"], "superseded")
        self.assertEqual(old["superseded_by"], dsd.EXPERIMENT_ID)


if __name__ == "__main__":
    unittest.main(verbosity=2)
