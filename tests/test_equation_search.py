"""Tests of the equation search on synthetic designs. No measured response is read."""

import json
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import equation_benchmark as eb  # noqa: E402
import equation_search as es  # noqa: E402


def dataset(seed=1, noise=0.05, signal=None, **kwargs):
    design = es.synthetic_design(seed=seed, **kwargs)
    ds = es.Dataset(design, np.zeros(design.n_rows))
    rng = np.random.default_rng(seed + 100)
    level = rng.normal(0, 1, design.n_groups)[design.row_group]
    ds.y = level + (signal(ds) if signal else 0.0) + rng.normal(0, noise, design.n_rows)
    return ds


def formula(fid):
    return next(f for f in es.build_registry() if f["id"] == fid)


class RegistryTest(unittest.TestCase):
    def test_registry_is_deterministic_and_within_the_declared_range(self):
        a, b = es.build_registry(), es.build_registry()
        self.assertEqual(es.canonical_sha256(a), es.canonical_sha256(b))
        self.assertEqual(len({f["id"] for f in a}), len(a))
        self.assertGreaterEqual(len(a), 100)
        self.assertLessEqual(len(a), 200)
        self.assertEqual(sum(f["same_formula_as_comparator"] for f in a), 1)

    def test_formulas_differ_in_structure_not_only_in_settings(self):
        formulas = es.build_registry()
        structures = {json.dumps([f["base"], f["stage"]], sort_keys=True) for f in formulas}
        self.assertEqual(len(structures), len(formulas))
        for f in formulas:
            self.assertTrue(f["settings"])
            self.assertTrue(f["equation"].startswith("cell effect = "))

    def test_committed_registry_and_plan_match_the_code(self):
        if not es.PLAN_PATH.exists():
            self.skipTest("the plan is not written yet")
        plan = json.loads(es.PLAN_PATH.read_text(encoding="utf-8"))
        summary = es.registry_summary(es.build_registry())
        self.assertEqual(plan["search"]["registry_sha256"], summary["registry_sha256"])
        self.assertEqual(es.canonical_sha256(json.loads(es.REGISTRY_PATH.read_text(encoding="utf-8"))),
                         summary["registry_sha256"])
        self.assertEqual(plan["search"]["formulas"], summary["formulas"])
        self.assertEqual(plan["search"]["settings"], summary["settings"])
        self.assertEqual(plan["selection"]["minimum_worthwhile_improvement"], es.DELTA)
        self.assertEqual(plan["budget"]["cpu_seconds"], es.CPU_BUDGET_SECONDS)
        self.assertEqual(plan["controls"]["shuffles"], es.N_SHUFFLES)
        self.assertEqual(plan["biomarker_panel"]["sha256"], es.sha256_file(es.PANEL_PATH))


class MetricTest(unittest.TestCase):
    def test_fast_metric_equals_the_registered_scorer(self):
        ds = dataset(seed=3, noise=0.5)
        rows = es.Rows(ds, np.flatnonzero(ds.d.row_fold == 0))
        preds = [ds.feature("e2")[rows.index], ds.feature("e1")[rows.index], np.zeros(rows.index.size)]
        fast = rows.error(np.column_stack(preds))
        keep = np.flatnonzero(rows.keep[rows.group])
        scorer = eb.PairedScorer(rows.y[keep], rows.compound[keep], rows.group[keep], ds.d.row_cell[rows.index][keep],
                                 [ds.d.labels["donors"][c] for c in ds.d.row_cell[rows.index][keep]])
        _per, macro = scorer.cell_effect([scorer.aggregate(p[keep]) for p in preds])
        np.testing.assert_allclose(fast, macro, atol=1e-12)

    def test_groups_below_the_minimum_carry_no_weight(self):
        ds = dataset(seed=4, n_cells=40)
        rows = es.Rows(ds, np.flatnonzero(ds.d.row_fold == 0))
        self.assertTrue((rows.count[rows.keep] >= es.MIN_GROUP).all())
        self.assertTrue((rows.w[~rows.keep[rows.group]] == 0).all())


class FitTest(unittest.TestCase):
    def test_global_multiplier_is_recovered_by_both_losses(self):
        ds = dataset(signal=lambda ds: 0.4 * ds.feature("e2"), noise=0.01)
        train = es.Train(ds, np.arange(ds.d.n_rows))
        fits = es.fit_formula(formula("S.e2:global"), train)
        for fit in fits:
            self.assertAlmostEqual(float(fit["base"]["theta"][0][0]), 0.4, delta=0.01)
        self.assertAlmostEqual(es.fit_comparator(train), 0.4, delta=0.01)

    def test_activity_multiplier_is_recovered(self):
        ds = dataset(signal=lambda ds: (0.15 + 0.25 * np.abs(ds.d.group_e0[ds.d.row_group])) * ds.feature("e2"),
                     noise=0.01)
        fit = es.fit_formula(formula("S.e2:activity"), es.Train(ds, np.arange(ds.d.n_rows)))[0]
        self.assertAlmostEqual(float(fit["base"]["theta"][0][0]), 0.15, delta=0.02)
        self.assertAlmostEqual(float(fit["base"]["theta"][1][0]), 0.25, delta=0.02)

    def test_per_drug_multipliers_are_recovered_and_shrink_with_tau(self):
        truth = np.linspace(0.1, 0.9, 6)
        ds = dataset(signal=lambda ds: truth[ds.d.row_compound] * ds.feature("e2"), noise=0.01)
        f = formula("S.e2:per_drug")
        fits = es.fit_formula(f, es.Train(ds, np.arange(ds.d.n_rows)))
        weak = fits[0]["base"]["theta"]
        estimate = weak[0][0] + weak[1]
        np.testing.assert_allclose(estimate, truth, atol=0.12)  # the weakest shrinkage still pulls toward the mean
        self.assertTrue((np.diff(estimate) > 0).all())
        self.assertTrue((np.abs(estimate - truth.mean()) < np.abs(truth - truth.mean()) + 1e-9).all())
        spread = [float(np.ptp(fit["base"]["theta"][1])) for fit in fits]
        self.assertTrue(all(a >= b for a, b in zip(spread[:-1], spread[1:])))

    def test_tissue_offsets_and_gene_weights_are_recovered(self):
        rng = np.random.default_rng(5)
        u = rng.normal(0, 0.5, (6, 5))
        ds = dataset(signal=lambda ds: u[ds.d.row_compound, ds.lineage], noise=0.01, n_cells=120)
        train = es.Train(ds, np.arange(ds.d.n_rows))
        fit = es.fit_formula(formula("T.tissue.flat"), train)[0]
        null = float(train.error(np.zeros(train.index.size))[0])
        self.assertLess(float(train.error(es.predict(fit, train))[0]), 0.25 * null)
        ds = dataset(signal=lambda ds: 0.3 * (ds.d.expr[ds.feat_cell, 7] - 3.0), noise=0.01, n_cells=120)
        train = es.Train(ds, np.arange(ds.d.n_rows))
        fits = es.fit_formula(formula("G.genes.flat"), train)
        stage = fits[0]["stages"][0]
        self.assertTrue((np.asarray(stage["universe"])[stage["genes"][:, 0]] == 7).all())
        self.assertLess(float(train.error(es.predict(fits[0], train))[0]),
                        0.25 * float(train.error(np.zeros(train.index.size))[0]))

    def test_every_formula_fits_and_predicts_from_stored_weights(self):
        ds = dataset(seed=2, noise=0.4, n_cells=100)
        train = es.Train(ds, np.flatnonzero(ds.d.row_fold != 0))
        held = es.Rows(ds, np.flatnonzero(ds.d.row_fold == 0))
        for f in es.build_registry():
            fits = es.fit_formula(f, train)
            self.assertEqual(len(fits), len(f["settings"]), f["id"])
            direct = es.predict(fits[-1], held)
            stored = json.loads(json.dumps(es._plain(fits[-1])))
            np.testing.assert_allclose(es.predict(stored, held), direct, atol=1e-12, err_msg=f["id"])
            self.assertTrue(np.isfinite(direct).all(), f["id"])


class LeakageTest(unittest.TestCase):
    def test_held_out_outcomes_change_no_weight_and_no_choice(self):
        formulas = [f for f in es.build_registry() if f["id"] in (
            "S.e2:global", "S.e2:per_drug", "S.e2:spread", "B.e2:global+e1:global", "T.tissue.spread@e2:global",
            "G.genes.spread", "C.prolif.flat", "TG.tissue_genes.flat")]
        a = dataset(seed=6, noise=0.3, signal=lambda ds: 0.5 * ds.feature("e2"), n_cells=120)
        b = es.Dataset(a.d, a.y.copy())
        held = a.d.row_fold == 0
        b.y[held] = np.random.default_rng(0).normal(0, 3, int(held.sum()))
        ra = es.search_fold(a, 0, formulas, n_boot=20)
        rb = es.search_fold(b, 0, formulas, n_boot=20)
        self.assertEqual(ra["selected"], rb["selected"])
        self.assertEqual(ra["best_inner_formula"], rb["best_inner_formula"])
        self.assertEqual(ra["comparator_lambda"], rb["comparator_lambda"])
        self.assertEqual(ra["inner_errors"], rb["inner_errors"])
        for fid in ra["fitted"]:
            self.assertEqual(json.dumps(es._plain(ra["fitted"][fid]), sort_keys=True),
                             json.dumps(es._plain(rb["fitted"][fid]), sort_keys=True))
        self.assertNotEqual(ra["cell_effect_mae"], rb["cell_effect_mae"])

    def test_inner_folds_keep_a_donor_together_and_exclude_the_outer_fold(self):
        design = es.synthetic_design(seed=1)
        inner = es.inner_assignment(design, 2)
        outer_donors = {design.labels["donors"][i] for i in range(design.n_cells) if design.cell_fold[i] == 2}
        self.assertFalse(outer_donors & set(inner))
        self.assertEqual(set(inner.values()), set(range(es.INNER_FOLDS)))
        self.assertEqual(inner, es.inner_assignment(design, 2))


class SelectionTest(unittest.TestCase):
    ORDER = ["simple", "complex", "same"]

    def test_falls_back_to_the_comparator_below_the_minimum_improvement(self):
        selected, best, margin = es.choose({"simple": 0.3970, "complex": 0.3990}, 0.4000, {"simple": 1, "complex": 9},
                                           self.ORDER, set())
        self.assertIsNone(selected)
        self.assertEqual(best, "simple")
        self.assertAlmostEqual(margin, 0.003)

    def test_selects_a_new_equation_at_the_minimum_improvement(self):
        selected, _best, _m = es.choose({"simple": 0.3950, "complex": 0.3990}, 0.4000, {"simple": 1, "complex": 9},
                                        self.ORDER, set())
        self.assertEqual(selected, "simple")

    def test_ties_go_to_the_formula_with_fewer_weights(self):
        selected, _best, _m = es.choose({"simple": 0.3905, "complex": 0.3900}, 0.4000, {"simple": 1, "complex": 9},
                                        self.ORDER, set())
        self.assertEqual(selected, "simple")

    def test_the_comparators_own_formula_is_never_a_new_equation(self):
        selected, best, _m = es.choose({"same": 0.3800, "complex": 0.3990}, 0.4000, {"same": 1, "complex": 9},
                                       self.ORDER, {"same"})
        self.assertIsNone(selected)
        self.assertEqual(best, "same")

    def test_decision_needs_every_criterion(self):
        good = {"selected": ["x"] * 5, "comparisons": {f"{es.PROCEDURE}_minus_{es.COMPARATOR}": {
            "difference": -0.006, "interval_95": [-0.009, -0.002], "folds_below_zero": 5}}}
        quiet = {"fraction_with_apparent_gain_over_E0": 0.0}
        self.assertEqual(es.decide(good, quiet)["verdict"], "a new equation improves on scaled E2")
        for change in ({"difference": -0.003}, {"interval_95": [-0.009, 0.001]}, {"folds_below_zero": 3}):
            bad = json.loads(json.dumps(good))
            bad["comparisons"][f"{es.PROCEDURE}_minus_{es.COMPARATOR}"].update(change)
            self.assertEqual(es.decide(bad, quiet)["verdict"], "no new equation improves on scaled E2")
        self.assertEqual(es.decide(good, {"fraction_with_apparent_gain_over_E0": 0.2})["verdict"],
                         "no new equation improves on scaled E2")
        self.assertEqual(es.decide(dict(good, selected=[None] * 5), quiet)["verdict"],
                         "no new equation improves on scaled E2")


class ControlTest(unittest.TestCase):
    def test_a_shuffle_moves_every_cells_features_and_no_outcome(self):
        design = es.synthetic_design(seed=1)
        y = np.random.default_rng(0).normal(0, 1, design.n_rows)
        real, shuffled = es.make_dataset(design, y, ("real",)), es.make_dataset(design, y, ("shuffle", 3))
        self.assertTrue((shuffled.permutation != np.arange(design.n_cells)).all())
        self.assertEqual(sorted(shuffled.permutation), list(range(design.n_cells)))
        np.testing.assert_array_equal(real.y, shuffled.y)
        self.assertFalse(np.allclose(real.feature("e2"), shuffled.feature("e2")))
        np.testing.assert_array_equal(shuffled.permutation, es.make_dataset(design, y, ("shuffle", 3)).permutation)

    def test_a_planted_effect_is_added_through_the_shuffled_features(self):
        design = es.synthetic_design(seed=1)
        y = np.zeros(design.n_rows)
        ds = es.make_dataset(design, y, ("planted", "incumbent_only", 1.0, 0))
        np.testing.assert_allclose(ds.y, 0.4 * ds.feature("e2"))
        half = es.make_dataset(design, y, ("planted", "incumbent_only", 0.5, 0))
        self.assertFalse(np.array_equal(ds.permutation, half.permutation))

    def test_declared_controls(self):
        specs = es.control_specs()
        self.assertEqual(sum(s[0] == "shuffle" for s in specs), es.N_SHUFFLES)
        self.assertEqual(sum(s[0] == "planted" for s in specs), len(es.PLANTED) * 2 * es.PLANT_REPLICATES)
        self.assertEqual(len(set(specs)), len(specs))

    def test_the_search_finds_a_planted_new_term_and_ignores_noise(self):
        formulas = [f for f in es.build_registry() if f["id"] in (
            "S.e2:global", "S.e2:activity", "T.tissue.flat@e2:global", "C.prolif.flat")]
        rng = np.random.default_rng(8)
        u = rng.normal(0, 0.6, (6, 5))
        planted = dataset(seed=9, noise=0.3, n_cells=200,
                          signal=lambda ds: 0.4 * ds.feature("e2") + u[ds.d.row_compound, ds.lineage])
        record = es.search_fold(planted, 0, formulas, n_boot=50)
        self.assertEqual(record["selected"], "T.tissue.flat@e2:global")
        self.assertLess(record["cell_effect_mae"][es.PROCEDURE], record["cell_effect_mae"][es.COMPARATOR] - es.DELTA)
        self.assertLess(record["fast_metric_check"], 1e-12)
        noise = dataset(seed=10, noise=0.6, n_cells=200)
        record = es.search_fold(noise, 0, formulas, n_boot=50)
        self.assertIsNone(record["selected"])
        self.assertEqual(record["cell_effect_mae"][es.PROCEDURE], record["cell_effect_mae"][es.COMPARATOR])

    def test_the_search_stops_at_the_budget(self):
        design = es.synthetic_design(seed=1)
        y = np.random.default_rng(0).normal(0, 0.5, design.n_rows)
        specs = [("real",), ("shuffle", 0), ("shuffle", 1), ("shuffle", 2), ("shuffle", 3)]
        original = es.build_registry
        es.build_registry = lambda: [f for f in original() if f["id"] in ("S.e2:global", "S.e1:global")]
        try:
            by_spec, used, stopped = es.run_search(design, y, specs, workers=2, budget_seconds=1e-9, n_boot=10,
                                                   n_boot_control=10, log=lambda *_: None)
        finally:
            es.build_registry = original
        self.assertEqual(set(by_spec), {("real",)})
        self.assertEqual(stopped["reason"], "CPU budget reached")
        self.assertEqual(len(stopped["datasets_not_attempted"]), 4)
        self.assertGreater(used, 0)


class OutputTest(unittest.TestCase):
    def test_table_lists_every_formula_and_examples_reproduce(self):
        formulas = [f for f in es.build_registry() if f["id"] in (
            "S.e2:global", "S.e2:per_lineage", "T.tissue.spread@e2:global", "TG.tissue_genes.flat", "C.prolif_pan.flat")]
        ds = dataset(seed=11, noise=0.3, n_cells=150, signal=lambda ds: 0.5 * ds.feature("e2"))
        records = [es.search_fold(ds, k, formulas, n_boot=20) for k in range(5)]
        table = es.formula_table(formulas, records)
        self.assertEqual([t["formula"] for t in table], [f["id"] for f in formulas])
        self.assertTrue(all(t["status"] == "ok" for t in table))
        pooled = es.pool_folds(records)
        self.assertEqual(len(pooled["selected"]), 5)
        row = es.example_row(ds.d)
        for f in formulas:
            stored = json.loads(json.dumps(es._plain(records[0]["fitted"][f["id"]])))
            example = es.worked_example(ds, f, stored, row, 0)
            total = sum(t["product"] for t in example["terms"])
            self.assertAlmostEqual(total, example["sum_of_terms"], places=10, msg=f["id"])
            self.assertAlmostEqual(example["predicted_cell_effect_log2"],
                                   example["sum_of_terms"] - example["reference"]["mean"], places=12)
            for term in example["terms"]:
                if "genes" in term:
                    by_hand = term["A[drug, dose]"] * sum(g["b"] * (g["log2_tpm_plus_1"] - g["training_mean"])
                                                          / g["training_sd"] for g in term["genes"])
                    self.assertAlmostEqual(by_hand, term["product"], places=5)
        worse = es._drugs_worse(records, ds.d.labels["compound_names"])
        self.assertEqual(worse[f"{es.PROCEDURE}_minus_{es.COMPARATOR}"]["compounds"], ds.d.n_compounds)


class BiomarkerTest(unittest.TestCase):
    def panel(self, **changes):
        entry = {"id": "T01", "compound": "synthetic drug 0", "gene": "SYNGENE3", "role": "testable", "flags": [],
                 "expected_direction": "higher expression, lower viability (more sensitive)",
                 "expected_sign_of_correlation_with_log2_viability": -1, "context_lineages": None, "note": None}
        entry.update(changes)
        return {"rule": {}, "associations": [entry]}

    def setUp(self):
        self.design = es.synthetic_design(seed=4, n_cells=120)
        d = self.design
        rng = np.random.default_rng(9)
        self.y = -0.8 * d.expr[d.row_cell, 3].astype(float) + rng.normal(0, 0.2, d.n_rows)
        self.noise = rng.normal(0, 1, d.n_rows)

    def score(self, panel, predictions=None):
        predictions = predictions if predictions is not None else {"noise": self.noise, "truth": self.y}
        return es.biomarker_check(self.design, self.y, predictions, panel=panel, n_boot=200)["associations"][0]

    def test_agreement_contradiction_and_inconclusive_follow_the_rule(self):
        row = self.score(self.panel())
        self.assertEqual(row["measured_in_gdsc2_development_data"]["call"], "agreement")
        self.assertLess(row["measured_in_gdsc2_development_data"]["interval_95"][1], 0)
        self.assertEqual(row["model_implied"]["truth"]["call"], "agreement")
        self.assertEqual(row["model_implied"]["noise"]["call"], "inconclusive")
        self.assertEqual(row["measurement"], "viability")
        row = self.score(self.panel(expected_sign_of_correlation_with_log2_viability=1))
        self.assertEqual(row["measured_in_gdsc2_development_data"]["call"], "contradiction")

    def test_a_constant_prediction_is_inconclusive(self):
        row = self.score(self.panel(), {"flat": np.zeros(self.design.n_rows)})
        self.assertEqual(row["model_implied"]["flat"]["call"], "inconclusive")
        self.assertNotIn("spearman", row["model_implied"]["flat"])

    def test_context_only_entries_are_not_scored(self):
        out = es.biomarker_check(self.design, self.y, {"noise": self.noise}, n_boot=50,
                                 panel=self.panel(role="context_only", note="class inference"))
        self.assertEqual(out["associations"][0]["status"], "context only: not scored")
        self.assertEqual(out["summary"]["scored"], 0)
        self.assertNotIn("model_implied", out["associations"][0])

    def test_cell_context_is_used_when_enough_cells_exist(self):
        d = self.design
        big = d.labels["lineages"][int(np.argmax(np.bincount(d.cell_lineage)))]
        row = self.score(self.panel(context_lineages=[big]))
        self.assertTrue(row["cell_context_used"].startswith("the source's lineages"))
        self.assertLess(row["measured_in_gdsc2_development_data"]["cells"], d.n_cells)
        small = es.synthetic_design(seed=4, n_cells=20)
        y = np.zeros(small.n_rows)
        out = es.biomarker_check(small, y, {}, n_boot=20, panel=self.panel(context_lineages=[small.labels["lineages"][0]]))
        self.assertIn("context not matched", out["associations"][0]["cell_context_used"])

    def test_training_screen_sources_are_not_counted_as_independent(self):
        panel = self.panel(flags=["the source reuses the training screen (PRISM Repurposing)"])
        out = es.biomarker_check(self.design, self.y, {"truth": self.y}, panel=panel, n_boot=50)
        self.assertEqual(out["summary"]["scored"], 1)
        self.assertEqual(out["summary"]["scored_with_a_source_independent_of_the_training_screen"], 0)
        self.assertEqual(out["summary"]["model_implied"]["truth"]["independent_of_the_training_screen"], {})

    def test_held_out_effects_come_from_the_fold_that_never_saw_the_cell(self):
        ds = dataset(seed=6, signal=lambda ds: 0.5 * ds.feature("e2"))
        f = formula("S.e2:global")
        weights = {}
        for fold in range(5):
            train = es.Train(ds, np.flatnonzero(ds.d.row_fold != fold))
            weights[fold] = es.fit_formula(f, train)[0]
        effects = es.held_out_cell_effects(ds, weights)
        self.assertTrue(np.all(np.isfinite(effects)))
        for fold in range(5):
            held = es.Rows(ds, np.flatnonzero(ds.d.row_fold == fold))
            np.testing.assert_allclose(effects[held.index], held.center(es.predict(weights[fold], held)))
        changed = dict(weights)
        changed[0] = es.fit_formula(f, es.Train(ds, np.flatnonzero(ds.d.row_fold == 0)))[0]
        other = es.held_out_cell_effects(ds, changed)
        self.assertTrue(np.array_equal(other[ds.d.row_fold != 0], effects[ds.d.row_fold != 0]))

    def test_the_committed_panel_was_recorded_with_sources_and_roles(self):
        panel = json.loads(es.PANEL_PATH.read_text(encoding="utf-8"))
        self.assertGreaterEqual(panel["counts"]["testable"], 10)
        for a in panel["associations"]:
            self.assertIn(a["role"], ("testable", "context_only"))
            self.assertIn(a["expected_sign_of_correlation_with_log2_viability"], (-1, 1))
            self.assertTrue(a["cell_context"] and a["evidence"] and a["biomarker_measured_as"])
            for source in a["sources"]:
                self.assertTrue(panel["sources"][source]["pmid"])
            if not a["numerical_viability_measurement_with_units"]:
                self.assertEqual(a["role"], "context_only", a["id"])
            if any("training screen" in f for f in a["flags"]):
                self.assertEqual(a["role"], "context_only", a["id"])


class GlossaryTest(unittest.TestCase):
    def test_every_symbol_of_every_equation_is_defined_with_a_unit(self):
        for f in es.build_registry():
            terms = es.terms_defined(f)
            self.assertEqual(terms[0]["symbol"], "cell effect")
            for t in terms:
                self.assertTrue(t["definition"] and t["unit"], f["id"])
            symbols = " ".join(t["symbol"] for t in terms)
            for term in f["base"]:
                self.assertIn(es.FEATURES[term["feature"]][2], symbols)


class GuardTest(unittest.TestCase):
    def test_the_module_cannot_open_outcomes_again(self):
        source = (ROOT / "src" / "equation_search.py").read_text(encoding="utf-8")
        for word in ("run_score", "build_labels", "iter_plates", "scan_wells", "OPEN_PHRASE", "RAW_ZIP", "_open_raw",
                     "INTENSITY", "confirmation_allowed"):
            self.assertNotIn(word, source, word)

    def test_committed_result_is_aggregate_only(self):
        if not es.RESULT_PATH.exists():
            self.skipTest("the search has not been run")
        text = es.RESULT_PATH.read_text(encoding="utf-8") + es.CONTROLS_PATH.read_text(encoding="utf-8")
        for word in ("SIDM", "ACH-", "GDSC2-8.5|", "donor:PT-"):
            self.assertNotIn(word, text)
        result = json.loads(es.RESULT_PATH.read_text(encoding="utf-8"))
        self.assertEqual(result["plan_sha256"], es.sha256_file(es.PLAN_PATH))
        self.assertEqual(result["attempts"]["formulas"], len(es.build_registry()))
        self.assertIn(result["decision"]["verdict"], ("a new equation improves on scaled E2",
                                                      "no new equation improves on scaled E2"))


if __name__ == "__main__":
    unittest.main()
