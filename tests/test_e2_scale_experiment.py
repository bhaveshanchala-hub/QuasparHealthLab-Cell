"""Synthetic checks for the E2 scale experiment (one global multiplier on E2's cell effect).

No GDSC2 outcome is read here: every cohort row, prediction and outcome in the
fitting and scoring checks is SYNTHETIC. The only real files read are
label-free ones committed with the experiments (plans, folds, the cohort
table, receipts and aggregate results).

The checks show that a donor is never in two folds, that the multiplier is the
exact minimizer of the registered metric on training rows, that held-out
outcomes cannot move it, that a positive multiplier keeps every within-group
rank, that the decision rule reports a planted gain and not noise, that the
experiment cannot run on a reserved release or open the raw outcomes, and that
the registered external result is unchanged.
"""

import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import e2_scale_experiment as ex  # noqa: E402
import external_test as xt  # noqa: E402
import study_import as si  # noqa: E402

E2 = xt.EQUATIONS.index("E2_expression")


def cohort_row(drug, conc, model, broad, code=0):
    conc = repr(float(conc))
    return {"row_id": f"SYN|{drug}|{conc}|{model}", "prism_broad_id": broad, "gdsc_drug_id": str(drug),
            "gdsc_conc_uM": conc, "dose_code": str(code), "sanger_model_id": model, "donor_group": "donor:" + model,
            "assay": "Glo", "duration_days": "4"}


def synthetic(scale=0.4, noise=0.05, n_compounds=6, doses=2, n_donors=60, seed=0):
    """SYNTHETIC rows, predictions and outcomes: outcome = base + scale * (E2 cell effect) + noise."""
    rng = np.random.default_rng(seed)
    rows, predictions, labels = [], [], {}
    for c in range(n_compounds):
        for d in range(doses):
            base = float(rng.normal(-1.0, 0.5))
            for i in range(n_donors):
                row = cohort_row(100 + c, 10.0 / 4 ** d, f"M{i:03d}", f"BRD-{c}", code=d)
                effect = float(rng.normal(0.0, 0.3))
                tissue = 0.1 * ((i % 4) - 1.5)
                rows.append(row)
                predictions.append({"row_id": row["row_id"], "E0_dose_median": repr(base),
                                    "E1_tissue": repr(base + tissue), "E2_expression": repr(base + effect),
                                    "E3a_full_without_dose_expression": repr(base + effect)})
                labels[row["row_id"]] = base + 0.3 + scale * effect + float(rng.normal(0.0, noise))
    return rows, predictions, labels


def folds_of(rows):
    return ex.assign_folds(r["donor_group"] for r in rows)


class FoldTest(unittest.TestCase):
    def test_every_donor_is_in_exactly_one_fold_whatever_the_row_order(self):
        donors = [f"donor:{i}" for i in range(103)]
        folds = ex.assign_folds(donors + donors)
        self.assertEqual(sorted(folds), sorted(donors))
        self.assertEqual(folds, ex.assign_folds(reversed(donors)))
        sizes = [sum(1 for v in folds.values() if v == k) for k in range(ex.N_FOLDS)]
        self.assertEqual(sum(sizes), 103)
        self.assertLessEqual(max(sizes) - min(sizes), 1)
        self.assertNotEqual(folds, ex.assign_folds(donors, salt="another"))

    def test_committed_folds_are_the_plans_assignment_of_the_frozen_cohort(self):
        plan, _digest = ex.load_plan()
        cohort = xt.read_table(xt.COHORT_CSV)
        folds = ex.read_folds()
        self.assertEqual(folds, ex.assign_folds(r["donor_group"] for r in cohort))
        self.assertEqual(xt.sha256_file(ex.FOLDS_CSV), plan["cross_validation"]["folds_sha256"])
        self.assertEqual(len(folds), 466)
        for row in cohort[:2000]:
            self.assertIn(row["donor_group"], folds)

    def test_plan_coverage_is_what_the_metadata_gives(self):
        plan, _digest = ex.load_plan()
        stated = plan["cross_validation"]["coverage_from_metadata"]
        got = ex.fold_coverage(xt.read_table(xt.COHORT_CSV), ex.read_folds(), 10, 10)
        self.assertEqual(got["held_out_rows_scored"], stated["held_out_rows_scored"])
        self.assertEqual(got["cohort_rows"], stated["cohort_rows"])
        self.assertEqual(got["fewest_compounds_in_a_fold"], stated["fewest_compounds_in_a_fold"])
        self.assertEqual(got["fewest_groups_in_a_fold"], stated["fewest_groups_in_a_fold"])
        for fold, line in zip(got["folds"], stated["per_fold"]):
            self.assertEqual((fold["held_out_donor_groups"], fold["held_out_rows"], fold["held_out_scored"]["rows"],
                              fold["held_out_scored"]["groups"], fold["held_out_scored"]["compounds"],
                              fold["training"]["donor_groups"], fold["training"]["rows"],
                              fold["training"]["groups"]),
                             (line["held_out_donor_groups"], line["held_out_rows"], line["scored_rows"],
                              line["scored_groups"], line["scored_compounds"], line["training_donor_groups"],
                              line["training_rows"], line["training_groups"]))


class MultiplierTest(unittest.TestCase):
    def scored(self, **kw):
        rows, predictions, labels = synthetic(**kw)
        return xt.Scored(rows, predictions, labels, 10, 10)

    def terms(self, scored, **kw):
        return ex.cell_effect_terms(scored.y, scored.preds[E2], scored.group, scored.compound, **kw)

    def test_a_planted_multiplier_is_recovered(self):
        for scale in (0.25, 0.4, 0.9):
            lam, _error = ex.fit_on(self.scored(scale=scale, noise=0.0))
            self.assertAlmostEqual(lam, scale, places=9)
            lam, _error = ex.fit_on(self.scored(scale=scale, noise=0.05))
            self.assertAlmostEqual(lam, scale, delta=0.03)

    def test_the_multiplier_stays_between_zero_and_one(self):
        self.assertEqual(ex.fit_on(self.scored(scale=-0.5))[0], 0.0)      # E2 points the wrong way: no cell effect
        self.assertEqual(ex.fit_on(self.scored(scale=1.7))[0], 1.0)       # E2 too small: never scaled up

    def test_it_is_the_smallest_minimizer_of_the_training_error(self):
        for seed in range(5):
            scored = self.scored(scale=0.3, noise=0.4, seed=seed)
            a, b, w = self.terms(scored)
            lam = ex.fit_multiplier(a, b, w)
            best = ex.scaled_error(lam, a, b, w)
            for value in np.linspace(0.0, 1.0, 2001):
                self.assertLessEqual(best, ex.scaled_error(float(value), a, b, w) + 1e-12)
            if lam > 0:
                self.assertGreater(ex.scaled_error(max(lam - 1e-4, 0.0), a, b, w), best)

    def test_the_training_error_is_the_registered_metric(self):
        scored = self.scored(scale=0.3, noise=0.4, n_donors=40)
        a, b, w = self.terms(scored)
        for lam in (0.0, 0.17, 0.5, 1.0):
            preds = ex.scale_predictions(scored.preds[E2], scored.group, lam)
            _per, macro = scored.scorer.cell_effect([scored.scorer.aggregate(preds)])
            self.assertAlmostEqual(ex.scaled_error(lam, a, b, w), float(macro[0]), places=12)
        rng = np.random.default_rng(4)
        counts = np.bincount(rng.integers(0, 40, size=40), minlength=40)        # a donor draw, some donors absent
        a, b, w = self.terms(scored, row_weight=counts[scored.scorer.row_donor])
        preds = ex.scale_predictions(scored.preds[E2], scored.group, 0.3)
        _per, macro = scored.scorer.cell_effect([scored.scorer.aggregate(preds)], counts)
        self.assertAlmostEqual(ex.scaled_error(0.3, a, b, w), float(macro[0]), places=12)

    def test_zero_is_e0_and_one_is_e2(self):
        scored = self.scored(scale=0.3, noise=0.4)
        by_name = dict(zip(ex.MODELS, ex.model_predictions(scored, 0.0)))
        _per, macro = scored.scorer.cell_effect([scored.scorer.aggregate(p) for p in by_name.values()])
        errors = dict(zip(ex.MODELS, macro))
        self.assertAlmostEqual(errors[ex.SCALED], errors["E0_dose_median"], places=12)
        one = ex.model_predictions(scored, 1.0)
        np.testing.assert_allclose(one[0], one[1], rtol=0, atol=1e-12)
        _per, macro = scored.scorer.cell_effect([scored.scorer.aggregate(p) for p in one])
        self.assertAlmostEqual(float(macro[0]), float(macro[1]), places=12)

    def test_group_means_use_predictions_only(self):
        scored = self.scored()
        first = ex.scale_predictions(scored.preds[E2], scored.group, 0.4)
        scored.y[:] = 99.0                                                    # outcomes cannot enter the prediction
        np.testing.assert_array_equal(first, ex.scale_predictions(scored.preds[E2], scored.group, 0.4))


class HeldOutTest(unittest.TestCase):
    """Held-out outcomes enter nothing that is fitted."""

    def setUp(self):
        self.rows, self.predictions, self.labels = synthetic(scale=0.4, noise=0.3, seed=2)
        self.folds = folds_of(self.rows)

    def run_cv(self, labels):
        return ex.cross_validate(self.rows, self.predictions, labels, self.folds, 10, 10, n_boot=20, seed=1)

    def test_changing_held_out_outcomes_does_not_move_the_folds_multiplier(self):
        before = self.run_cv(self.labels)
        changed = dict(self.labels)
        for position, row in enumerate(self.rows):
            if self.folds[row["donor_group"]] == 0:
                changed[row["row_id"]] = -50.0 + position % 13
        after = self.run_cv(changed)
        self.assertEqual(before["folds"][0]["lambda"], after["folds"][0]["lambda"])
        self.assertEqual(before["folds"][0]["training"], after["folds"][0]["training"])
        self.assertNotEqual(before["folds"][0]["cell_effect_mae"], after["folds"][0]["cell_effect_mae"])
        self.assertNotEqual([f["lambda"] for f in before["folds"][1:]], [f["lambda"] for f in after["folds"][1:]])

    def test_training_and_held_out_donors_are_disjoint_and_every_donor_is_scored_once(self):
        cv = self.run_cv(self.labels)
        donors = len({r["donor_group"] for r in self.rows})
        self.assertEqual(sum(f["held_out"]["donor_groups"] for f in cv["folds"]), donors)
        for fold in cv["folds"]:
            self.assertEqual(fold["training"]["donor_groups"] + fold["held_out"]["donor_groups_in_fold"], donors)
        self.assertEqual(cv["pooled"]["coverage"]["held_out_rows_scored"], len(self.rows))
        original = xt.Scored
        with mock.patch.object(xt, "Scored", side_effect=lambda rows, *a, **k: original(self.rows, *a, **k)):
            with self.assertRaises(RuntimeError):                            # a set holding both sides is refused
                ex.cross_validate(self.rows, self.predictions, self.labels, self.folds, 10, 10, n_boot=2, seed=1)

    def test_all_four_models_are_scored_on_the_same_rows(self):
        cv = self.run_cv(self.labels)
        for fold in cv["folds"]:
            self.assertEqual(sorted(fold["cell_effect_mae"]), sorted(ex.MODELS))
            held = xt.Scored([r for r in self.rows if self.folds[r["donor_group"]] == fold["fold"]],
                             self.predictions, self.labels, 10, 10)
            preds = ex.model_predictions(held, fold["lambda"])
            self.assertEqual({p.size for p in preds}, {fold["held_out"]["rows"]})
            _per, macro = held.scorer.cell_effect([held.scorer.aggregate(p) for p in preds])
            self.assertEqual(fold["cell_effect_mae"], {n: float(macro[i]) for i, n in enumerate(ex.MODELS)})

    def test_small_held_out_groups_are_not_scored_and_coverage_says_so(self):
        rows, predictions, labels = synthetic(n_compounds=3, n_donors=60, seed=5)
        few = [r for r in rows if not (r["gdsc_drug_id"] == "100" and int(r["sanger_model_id"][1:]) >= 30)]
        cv = ex.cross_validate(few, predictions, labels, folds_of(few), 10, 10, n_boot=5, seed=1)
        self.assertLess(cv["pooled"]["coverage"]["held_out_rows_scored"], len(few))
        self.assertLess(cv["pooled"]["coverage"]["fraction_of_cohort_rows_scored"], 1.0)
        self.assertEqual(cv["pooled"]["coverage"]["fewest_compounds_in_a_fold"], 2)


class RankTest(unittest.TestCase):
    def test_a_positive_multiplier_keeps_every_within_group_rank(self):
        rows, predictions, labels = synthetic(scale=0.4, noise=0.3, seed=7)
        scored = xt.Scored(rows, predictions, labels, 10, 10)
        for lam in (1e-6, 0.03, 0.4, 1.0):
            check = ex.rank_check(scored, ex.model_predictions(scored, lam))
            self.assertEqual(check["groups_with_rank_vector_identical_to_E2"], check["groups_checked"])
            self.assertEqual(check["groups_checked"], len(scored.group_keys))
            self.assertEqual(check["abs_spearman_difference_scaled_vs_E2"], 0.0)
            self.assertGreater(check["within_group_spearman"]["E2_expression"], 0.2)

    def test_zero_has_no_ordering_and_a_negative_multiplier_would_reverse_it(self):
        rows, predictions, labels = synthetic(scale=0.4, noise=0.3, seed=7)
        scored = xt.Scored(rows, predictions, labels, 10, 10)
        zero = ex.rank_check(scored, ex.model_predictions(scored, 0.0))
        self.assertEqual(zero["groups_with_rank_vector_identical_to_E2"], 0)
        reverse = ex.rank_check(scored, ex.model_predictions(scored, -0.5))
        self.assertEqual(reverse["groups_with_rank_vector_identical_to_E2"], 0)
        self.assertAlmostEqual(reverse["within_group_spearman"][ex.SCALED],
                               -reverse["within_group_spearman"]["E2_expression"], places=12)

    def test_cross_validation_reports_the_check_for_every_fold(self):
        rows, predictions, labels = synthetic(scale=0.4, noise=0.3, seed=7)
        cv = ex.cross_validate(rows, predictions, labels, folds_of(rows), 10, 10, n_boot=5, seed=1)
        for fold in cv["folds"]:
            ranks = fold["ranks"]
            self.assertEqual(ranks["groups_with_rank_vector_identical_to_E2"], ranks["groups_checked"])
            self.assertEqual(ranks["groups_checked"], fold["held_out"]["groups"])


def fold_entry(lam, vs_e0, vs_e2=-0.01):
    return {"lambda": lam, "comparisons": {ex.PRIMARY: {"difference": vs_e0}, ex.AGAINST_E2: {"difference": vs_e2}}}


def cv_of(lambdas, vs_e0, interval, vs_e2_interval=(-0.02, -0.01)):
    folds = [fold_entry(a, b) for a, b in zip(lambdas, vs_e0)]
    return {"folds": folds, "pooled": {"comparisons": {
        ex.PRIMARY: {"difference": float(np.mean(vs_e0)), "interval_95": list(interval)},
        ex.AGAINST_E2: {"difference": -0.01, "interval_95": list(vs_e2_interval), "folds_below_zero": len(folds)}}}}


class DecisionTest(unittest.TestCase):
    def test_rule(self):
        gain = ex.decide(cv_of([0.3] * 5, [-0.01] * 5, (-0.02, -0.001)))
        self.assertEqual(gain["verdict"], ex.VERDICT_GAIN)
        self.assertTrue(all(gain["criteria"].values()))
        self.assertTrue(gain["magnitude_exaggerated"]["supported"])
        # one fold the wrong way, or an interval that reaches zero: not reproducible
        self.assertEqual(ex.decide(cv_of([0.3] * 5, [-0.01] * 4 + [0.002], (-0.02, -0.001)))["verdict"],
                         ex.VERDICT_UNSTABLE)
        self.assertEqual(ex.decide(cv_of([0.3] * 5, [-0.01] * 5, (-0.02, 0.001)))["verdict"], ex.VERDICT_UNSTABLE)
        self.assertEqual(ex.decide(cv_of([0.3] * 4 + [0.0], [-0.01] * 4 + [0.0], (-0.02, -0.001)))["verdict"],
                         ex.VERDICT_UNSTABLE)
        # no multiplier above zero, or no gain on average: zero cell difference still best
        self.assertEqual(ex.decide(cv_of([0.0] * 5, [0.0] * 5, (0.0, 0.0)))["verdict"], ex.VERDICT_ZERO)
        self.assertEqual(ex.decide(cv_of([0.2] * 5, [0.004] * 5, (0.001, 0.008)))["verdict"], ex.VERDICT_ZERO)
        self.assertEqual(ex.decide(cv_of([0.2] * 5, [0.0] * 5, (-0.001, 0.001)))["verdict"], ex.VERDICT_ZERO)
        # a multiplier of one is not an exaggeration
        self.assertFalse(ex.decide(cv_of([1.0] * 5, [-0.01] * 5, (-0.02, -0.001)))["magnitude_exaggerated"]["supported"])


class ExperimentTest(unittest.TestCase):
    """The whole analysis on SYNTHETIC outcomes."""

    def setUp(self):
        self.plan = ex.load_plan()[0]

    def run_on(self, **kw):
        rows, predictions, labels = synthetic(**kw)
        return ex.run_experiment(rows, predictions, {-10: labels, -5: labels}, folds_of(rows), self.plan, n_boot=60)

    def test_an_exaggerated_signal_gives_a_reproducible_gain(self):
        out = self.run_on(scale=0.3, noise=0.15, n_compounds=8, n_donors=100, seed=11)
        self.assertEqual(out["decision"]["verdict"], ex.VERDICT_GAIN)
        self.assertTrue(out["decision"]["magnitude_exaggerated"]["supported"])
        for value in out["cross_validation"]["pooled"]["lambda"]["per_fold"]:
            self.assertAlmostEqual(value, 0.3, delta=0.08)
        self.assertAlmostEqual(out["all_donors_fit"]["lambda"], 0.3, delta=0.05)
        low, high = out["all_donors_fit"]["lambda_interval_95"]
        self.assertTrue(low <= out["all_donors_fit"]["lambda"] <= high)
        profile = out["all_donors_fit"]["in_sample_error_profile"]
        self.assertEqual([p["lambda"] for p in profile][:3] + [profile[-1]["lambda"]], [0.0, 0.05, 0.1, 1.0])
        self.assertAlmostEqual(min(profile, key=lambda p: p["cell_effect_mae"])["lambda"], 0.3, delta=0.051)
        self.assertGreater(profile[0]["cell_effect_mae"], out["all_donors_fit"]["in_sample_cell_effect_mae"][ex.SCALED])
        self.assertGreater(profile[-1]["cell_effect_mae"],
                           out["all_donors_fit"]["in_sample_cell_effect_mae"][ex.SCALED])
        self.assertEqual(out["sensitivity"]["floor_log2_-5"]["verdict"], ex.VERDICT_GAIN)

    def test_no_signal_is_not_a_gain(self):
        for seed in (1, 2, 3):
            out = self.run_on(scale=0.0, noise=0.4, n_compounds=8, n_donors=100, seed=seed)
            self.assertNotEqual(out["decision"]["verdict"], ex.VERDICT_GAIN)
            self.assertLess(max(out["cross_validation"]["pooled"]["lambda"]["per_fold"]), 0.25)

    def test_a_correctly_sized_signal_keeps_the_multiplier_at_one(self):
        out = self.run_on(scale=1.2, noise=0.2, n_compounds=8, n_donors=100, seed=4)
        self.assertEqual(out["cross_validation"]["pooled"]["lambda"]["per_fold"], [1.0] * 5)
        self.assertFalse(out["decision"]["magnitude_exaggerated"]["supported"])
        pooled = out["cross_validation"]["pooled"]["comparisons"][ex.AGAINST_E2]
        self.assertAlmostEqual(pooled["difference"], 0.0, places=12)

    def test_result_holds_aggregates_only_and_the_table_comes_from_it(self):
        out = self.run_on(scale=0.3, noise=0.2, seed=11)
        text = json.dumps(out)
        self.assertNotIn("SYN|", text)                                         # no row id
        self.assertNotIn("donor:M", text)                                      # no donor or cell identifier
        table = ex.render_table(out)
        self.assertIn(out["decision"]["verdict"], table)
        self.assertEqual(table.count("\n| 0 |") + table.count("\n| 4 |"), 2)
        self.assertNotIn("SYN|", table)


class GuardTest(unittest.TestCase):
    def registry(self, d, confirmed):
        registry = {"format": si.REGISTRY_FORMAT, "releases": {}}
        si.register_release(registry, si.finalize_manifest({
            "format": si.STUDY_MANIFEST_FORMAT, "study": "GDSC2", "release": "8.5", "manifest_version": 1,
            "role": "reserved_confirmation", "files": [], "outcomes_read": False,
            "endpoints": [{"kind": "viability", "name": "v", "unit": "log2", "timing": "post_treatment"}]}), when="t0")
        if confirmed:
            si.record_use(registry, "GDSC2", "8.5", "confirmation", checkpoint_sha256="c" * 64, when="t1")
        path = Path(d) / "registry.json"
        si.save_registry(registry, path)
        return path

    def test_a_reserved_release_cannot_be_used_for_fitting(self):
        with tempfile.TemporaryDirectory() as d:
            path = self.registry(d, confirmed=False)
            with self.assertRaises(SystemExit) as caught:
                ex.record_development_use([path])
            self.assertIn("reserved until the one-time confirmation", str(caught.exception))
            entry = si.load_registry(path)["releases"]["GDSC2@8.5"]
            self.assertEqual((entry["role"], len(entry["events"])), ("reserved_confirmation", 1))

    def test_development_use_is_recorded_once_and_the_confirmation_is_kept(self):
        with tempfile.TemporaryDirectory() as d:
            path = self.registry(d, confirmed=True)
            self.assertEqual(ex.record_development_use([path], when="t2"), "t2")
            self.assertEqual(ex.record_development_use([path], when="t3"), "t2")
            entry = si.load_registry(path)["releases"]["GDSC2@8.5"]
            self.assertEqual(entry["role"], "development")
            self.assertEqual([e["event"] for e in entry["events"]], ["registered", "confirmation", "fitting"])
            self.assertEqual(entry["events"][1]["checkpoint_sha256"], "c" * 64)
            self.assertFalse(si.confirmation_allowed(si.load_registry(path), "GDSC2", "8.5"))

    def test_the_code_has_no_path_to_the_raw_outcomes_or_the_one_time_run(self):
        source = (ROOT / ex.CODE_FILE).read_text(encoding="utf-8")
        for name in ("run_score", "build_labels", "iter_plates", "scan_wells", "OPEN_PHRASE", "RAW_ZIP", "_open_raw",
                     "INTENSITY", "confirmation_allowed"):
            self.assertNotIn(name, source, name)

    def test_changed_or_foreign_labels_are_refused(self):
        plan = ex.load_plan()[0]
        rows, predictions, labels = synthetic(n_compounds=2, n_donors=12)
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            xt.write_table(rows, list(rows[0]), d / "cohort.csv.gz")
            xt.write_table(predictions, list(predictions[0]), d / "predictions.csv.gz")
            report = {"cohort_rows": len(rows)}
            (d / "result.json").write_text(json.dumps({"labels": report, "primary": {"rows": len(rows)}}))
            paths = {"labels_path": d / "labels.csv.gz", "cohort_path": d / "cohort.csv.gz",
                     "predictions_path": d / "predictions.csv.gz", "result_path": d / "result.json"}
            _labels, _record, problems = ex.verify_labels(plan, **paths)
            self.assertIn("are not at", problems[0])
            xt.save_labels({-10: labels, -5: labels}, report, paths["labels_path"])
            _labels, record, problems = ex.verify_labels(plan, **paths)
            self.assertIn("the labels differ from the plan's SHA-256", problems)        # not the planned labels
            self.assertTrue(record["row_ids_equal_cohort"])
            fewer = {k: v for k, v in labels.items() if k != rows[0]["row_id"]}
            xt.save_labels({-10: fewer, -5: fewer}, report, paths["labels_path"])
            _labels, record, problems = ex.verify_labels(plan, **paths)
            self.assertFalse(record["row_ids_equal_cohort"])
            self.assertFalse(record["rows_equal_committed_result"])

    def test_run_needs_the_committed_plan_and_refuses_a_second_result(self):
        with mock.patch.object(ex, "plan_commit", return_value=(None, "the plan has not been committed")), \
                mock.patch.object(ex, "verify_labels", side_effect=AssertionError("labels were read")):
            with self.assertRaises(SystemExit) as caught:
                ex.run(log=lambda *_: None)
            self.assertIn("Commit the plan", str(caught.exception))
        with tempfile.TemporaryDirectory() as d:
            existing = Path(d) / "result.json"
            existing.write_text("{}")
            with mock.patch.object(ex, "plan_commit", return_value=("c" * 40, None)), \
                    mock.patch.object(ex, "RESULT_PATH", existing), \
                    mock.patch.object(ex, "verify_labels", side_effect=AssertionError("labels were read")):
                with self.assertRaises(SystemExit) as caught:
                    ex.run(log=lambda *_: None)
                self.assertIn("a result already exists", str(caught.exception))


class FrozenRecordTest(unittest.TestCase):
    """Committed, label-free files: the plan, and the registered record this experiment must leave alone."""

    def test_plan_matches_the_code(self):
        plan, _digest = ex.load_plan()
        self.assertEqual(plan["scoring"]["primary_comparison"], [ex.SCALED, "E0_dose_median"])
        self.assertEqual((plan["model"]["lambda"]["lower"], plan["model"]["lambda"]["upper"]), (0.0, 1.0))
        with tempfile.TemporaryDirectory() as d:
            for change in (lambda p: p["model"]["lambda"].update(upper=2.0),
                           lambda p: p["cross_validation"].update(folds=10),
                           lambda p: p["scoring"]["group_minimum"].update(cell_models=3),
                           lambda p: p["uncertainty"].update(draws=10),
                           lambda p: p["scoring"].update(primary_comparison=[ex.SCALED, "E2_expression"])):
                other = json.loads(ex.PLAN_PATH.read_text(encoding="utf-8"))
                change(other)
                (Path(d) / "plan.json").write_text(json.dumps(other), encoding="utf-8")
                with self.assertRaises(ValueError):
                    ex.load_plan(Path(d) / "plan.json")

    def test_the_registered_external_result_is_unchanged(self):
        plan, _digest = ex.load_plan()
        inputs = ex.frozen_inputs()
        for key in ("cohort_sha256", "predictions_sha256", "external_result_sha256", "analysis_plan_sha256",
                    "receipt_sha256"):
            self.assertEqual(inputs[key], plan["inputs"][key], key)
        _receipt, problems, code_changes = xt.verify_receipt(raw_path=None)
        self.assertEqual((problems, code_changes), ([], []))                  # plan, cohort, predictions, scorer
        external = json.loads(xt.RESULT_PATH.read_text(encoding="utf-8"))
        self.assertEqual(external["verdict"], "improvement not demonstrated")
        registry = si.load_registry(xt.REGISTRY_COMMITTED)["releases"]["GDSC2@8.5"]
        confirmations = [e for e in registry["events"] if e["event"] == "confirmation"]
        self.assertEqual(len(confirmations), 1)
        self.assertEqual(confirmations[0]["checkpoint_sha256"], external["receipt_sha256"])
        self.assertEqual(confirmations[0]["utc"], external["outcomes_opened_utc"])

    def test_committed_result_follows_the_plan(self):
        report = ex.check()
        self.assertEqual(report["problems"], [])
        if not ex.RESULT_PATH.exists():
            self.skipTest("the experiment has not been run yet")
        result = json.loads(ex.RESULT_PATH.read_text(encoding="utf-8"))
        plan, digest = ex.load_plan()
        self.assertEqual(result["plan_sha256"], digest)
        self.assertEqual(result["inputs"]["labels_sha256"], plan["inputs"]["labels"]["sha256"])
        self.assertEqual(len(result["cross_validation"]["folds"]), ex.N_FOLDS)
        text = ex.RESULT_PATH.read_text(encoding="utf-8")
        for marker in ("SIDM", "ACH-", "GDSC2-8.5|", "donor:PT-"):
            self.assertNotIn(marker, text, marker)                             # aggregates only
        registry = si.load_registry(xt.REGISTRY_COMMITTED)["releases"]["GDSC2@8.5"]
        events = [e["event"] for e in registry["events"]]
        self.assertLess(events.index("confirmation"), events.index("fitting"))
        self.assertEqual(registry["role"], "development")


if __name__ == "__main__":
    unittest.main()
