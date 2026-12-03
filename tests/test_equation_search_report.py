#!/usr/bin/env python3
"""Checks of the equation-search report renderer on small made-up result files."""
from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import equation_search_report as rep  # noqa: E402


def table_row(formula, family, inner, held, comparator=0.40, e0=0.41, status="ok", same=False):
    row = {"formula": formula, "family": family, "equation": f"cell effect = l·{formula}", "weights_fitted_on": "made up",
           "settings_tried": "2", "same_formula_as_comparator": str(same), "folds_fitted": "5", "failures": "0",
           "status": status}
    if status == "ok":
        row.update({"weights": "3", "inner_cv_error": f"{inner:.6f}", "held_out_error": f"{held:.6f}",
                    "held_out_minus_scaled_E2": f"{held - comparator:.6f}", "held_out_minus_E0": f"{held - e0:.6f}",
                    "folds_below_scaled_E2": "2", "folds_below_E0": "4", "spearman": "0.150000",
                    "times_best_in_inner_folds": "0", "times_selected": "0"})
    else:
        row.update({k: "" for k in ("weights", "inner_cv_error", "held_out_error", "held_out_minus_scaled_E2",
                                    "held_out_minus_E0", "folds_below_scaled_E2", "folds_below_E0", "spearman",
                                    "times_best_in_inner_folds", "times_selected")})
        row["failures"] = "4"
    return row


def made_up():
    names = [rep.PROCEDURE, rep.COMPARATOR, "E0_dose_median", "E1_tissue", "E2_expression"]
    mae = dict(zip(names, (0.400, 0.400, 0.410, 0.412, 0.411)))
    comparisons = {f"{rep.PROCEDURE}_minus_{n}": {"difference": mae[rep.PROCEDURE] - mae[n], "interval_95": [-0.012, 0.001],
                                                  "folds_below_zero": 3, "folds_above_zero": 0, "per_fold": [0.0] * 5}
                   for n in names[1:]}
    table = [table_row("S.a", "S", 0.401, 0.3995, same=True), table_row("S.b", "S", 0.399, 0.402),
             table_row("G.c", "G", 0.405, 0.394), table_row("T.d", "T", 0, 0, status="failed: inner fold 0: ValueError: x")]
    example = {
        "row_id": "ROW-1", "outer_fold_of_the_cell": 0, "cell_model": "CELL-1", "depmap_id": "MODEL-1", "lineage": "Lung",
        "compound": "Compound A", "prism_broad_id": "BRD-X", "tested_concentration_uM": 2.5,
        "zc_log10_concentration_minus_origin": 0.25, "E0_log2_fold_change": -1.0,
        "terms": [{"term": "l·dE2", "value": 0.5, "weight": 0.4, "product": 0.2},
                  {"term": "sum_g b[drug, g]·x[g]", "A[drug, dose]": 1.5, "value": -0.2, "product": -0.3,
                   "genes": [{"gene": "GENE1 (1)", "log2_tpm_plus_1": 5.0, "training_mean": 4.0, "training_sd": 2.0,
                              "x": 0.5, "b": -0.4}]}],
        "sum_of_terms": -0.1, "reference": {"what": "mean", "cells": 12, "mean": 0.05},
        "predicted_cell_effect_log2": -0.15, "predicted_log2_fold_change": -1.15, "note": ""}
    card = {"formula": "G.c", "equation": "cell effect = l·dE2 + A[drug, dose]·sum_g b[drug, g]·x[g]",
            "terms": [{"symbol": "dE2", "definition": "E2's expression term", "unit": "log2 units"},
                      {"symbol": "x[g]", "definition": "standardized expression | of gene g", "unit": "SD"}],
            "weights_file": ".data-cache/equation-search-1/weights/abc.json", "weights_sha256": "f" * 64,
            "table_row": {"inner_cv_error": 0.405, "held_out_error": 0.394, "held_out_minus_scaled_E2": -0.006,
                          "held_out_minus_E0": -0.016, "folds_below_scaled_E2": 2, "weights": 3,
                          "times_best_in_inner_folds": 0, "times_selected": 0},
            "worked_example": example}
    shuffle = {"runs": 20, "fraction_with_apparent_gain_over_E0": 0.05,
               "fraction_with_any_gain_over_E0_and_interval_below_zero": 0.1,
               "fraction_selecting_a_new_equation_in_any_fold": 0.15, "fraction_passing_rule_against_scaled_E2": 0.0,
               "fraction_where_best_single_formula_by_held_out_error_gains_delta_over_E0": 0.6,
               "procedure_minus_E0": {"mean": 0.0005, "min": -0.004, "max": 0.003},
               "best_single_formula_by_held_out_error_minus_E0": {"mean": -0.005, "min": -0.011}, "runs_detail": []}
    planted = {"tissue_offsets@1.0": {"truth": "0.4·dE2 + u[drug, lineage]", "magnitude": 1.0, "runs": 4,
                                      "fraction_selecting_a_new_equation_in_any_fold": 1.0,
                                      "fraction_passing_rule_against_scaled_E2": 0.75,
                                      "mean_procedure_minus_E0": -0.05, "mean_procedure_minus_scaled_E2": -0.03,
                                      "selected_formulas": {"T.x": 18, rep.COMPARATOR: 2}, "best_inner_formulas": {},
                                      "mean_comparator_lambda": 0.4, "runs_detail": []}}
    measured = {"cells": 40, "spearman": -0.4, "interval_95": [-0.6, -0.1], "call": "agreement"}
    implied = {"cells": 40, "spearman": 0.3, "interval_95": [0.05, 0.5], "call": "contradiction"}
    unsure = {"cells": 40, "spearman": 0.1, "interval_95": [-0.2, 0.4], "call": "inconclusive", "why": "the interval includes zero"}
    scored = {"id": "B01", "compound": "Compound A", "gene": "GENE1", "expected_direction": "higher expression, lower viability",
              "role": "testable", "flags": ["source reuses the training screen"], "measurement": "viability",
              "tested_concentration_uM": 2.5, "cell_context_used": "all lineages",
              "expected_sign_of_correlation_with_log2_viability": -1, "measured_in_gdsc2_development_data": measured,
              "model_implied": {"E1_tissue": unsure, "G.c": implied}, "status": "scored"}
    context = {"id": "B02", "compound": "Compound B", "gene": "GENE2", "expected_direction": "higher expression, higher viability",
               "role": "context_only", "flags": [], "measurement": "viability", "status": "context only: not scored",
               "why": "qualitative statement"}
    tallies = {"all_scored": {"agreement": 1}, "independent_of_the_training_screen": {}}
    biomarkers = {"panel_sha256": "a" * 64, "associations": [scored, context],
                  "summary": {"associations": 2, "scored": 1, "context_only": 1,
                              "scored_with_a_source_independent_of_the_training_screen": 0,
                              "measured_in_gdsc2_development_data": tallies,
                              "model_implied": {"E1_tissue": {"all_scored": {"inconclusive": 1},
                                                              "independent_of_the_training_screen": {}},
                                                "G.c": {"all_scored": {"contradiction": 1},
                                                        "independent_of_the_training_screen": {}}}}}
    panel = {"associations": [
        {"id": "B01", "expected_direction": scored["expected_direction"], "cell_context": "a panel of cell lines",
         "evidence": "IC50 in µM", "sources": ["s1"]},
        {"id": "B02", "expected_direction": context["expected_direction"], "cell_context": "", "evidence": "", "sources": ["s1"]}],
        "sources": {"s1": {"citation": "Author A. Title. Journal 2000.", "pmid": "1", "response_data_from": "own experiments",
                           "checked_from": "abstract only"}}}
    result = {
        "decision": {"verdict": "no new equation improves on scaled E2", "criteria": {"x": False}},
        "pooled": {"cell_effect_mae": mae, "comparisons": comparisons, "selected": [None] * 5,
                   "best_inner_formula": ["S.b"] * 5, "comparator_lambda": [0.43] * 5},
        "spearman": {n: 0.15 for n in names}, "attempts": {"formulas": 4, "settings": 8,
                                                           "formula_settings_times_outer_folds": 40,
                                                           "formulas_with_a_failure": 1, "formulas_fitted_in_all_folds": 3},
        "budget": {"cpu_seconds_declared": 18000, "cpu_seconds_used": 9000.0, "stopped": None, "datasets_completed": 25},
        "coverage": {}, "comparator_check": {"largest_difference": 0.0},
        "folds": [{"fold": k, "selected": None, "best_inner_formula": "S.b", "inner_margin_over_comparator": 0.001,
                   "comparator_lambda": 0.43, "comparator_inner_error": 0.400, "selected_inner_error": 0.399,
                   "cell_effect_mae": mae, "held_out": {"rows": 900, "groups": 30, "compounds": 5, "donors": 93}}
                  for k in range(5)],
        "drugs": {f"{rep.PROCEDURE}_minus_E0_dose_median": {
            "compounds": 3, "worse": 1, "better": 2, "interval_above_zero": ["Compound C"],
            "interval_below_zero": ["Compound A"], "per_compound": [
                {"compound": "Compound C", "difference": 0.02, "interval_95": [0.005, 0.03], "folds": 5},
                {"compound": "Compound B", "difference": -0.001, "interval_95": [-0.01, 0.01], "folds": 5},
                {"compound": "Compound A", "difference": -0.03, "interval_95": [-0.05, -0.01], "folds": 4}]}}}
    controls = {"shuffles": shuffle, "planted": planted, "declared": {"shuffles": 20, "planted_runs": 4, "bootstrap_draws": 300}}
    plan = {"selection": {"minimum_worthwhile_improvement": 0.004},
            "controls": {"shuffle": "cells are permuted", "planted": {"what": "a known effect is added", "expected": "found"}}}
    return {"result": result, "controls": controls, "finalists": [card], "biomarkers": biomarkers, "plan": plan,
            "panel": panel, "table": table}


class NumberTest(unittest.TestCase):
    def test_minus_sign_plus_sign_zero_and_missing(self):
        self.assertEqual(rep.num(-0.00873), "−0.00873")
        self.assertEqual(rep.num(0.00873, 5, True), "+0.00873")
        self.assertEqual(rep.num(0.00873), "0.00873")
        self.assertEqual(rep.num(-0.0000001, 5, True), "0.00000")
        self.assertEqual(rep.num(None), "–")
        self.assertEqual(rep.num(""), "–")
        self.assertEqual(rep.interval([-0.01, 0.002]), "−0.01000 to +0.00200")

    def test_a_bar_inside_a_cell_does_not_break_the_table(self):
        text = rep.markdown_table(["a"], [["x | y"]])
        self.assertIn("x \\| y", text)


class ResultsTableTest(unittest.TestCase):
    def setUp(self):
        self.data = made_up()
        self.text = rep.results_markdown(self.data)

    def test_every_formula_is_listed_once_ranked_by_inner_error_with_failures_last(self):
        rows = rep.formula_rows(self.data["table"])
        self.assertEqual([r[1].split("`")[1] for r in rows], ["S.b", "S.a", "G.c", "T.d"])
        self.assertEqual([r[0] for r in rows], [1, 2, 3, "–"])
        self.assertTrue(rows[-1][-1].startswith("failed"))
        full = self.text.split("## All 4 formulas")[1]
        for row in self.data["table"]:
            self.assertEqual(full.count(f"`{row['formula']}`"), 1)

    def test_verdict_comparators_and_the_warning_about_held_out_ranking(self):
        self.assertIn("no new equation improves on scaled E2", self.text)
        for label in rep.SHOWN.values():
            self.assertIn(label, self.text)
        self.assertIn("plays no part in the verdict", self.text)
        self.assertIn("scaled E2's own formula", self.text)

    def test_per_fold_table_shows_the_margin_and_the_fallback(self):
        line = next(l for l in self.text.splitlines() if l.startswith("| 0 | 93 |"))
        self.assertIn("| +0.00100 | none: scaled E2 used | 0.4300 |", line)
        self.assertIn("needs +0.00400", self.text)

    def test_per_compound_table_names_the_drugs_that_got_worse(self):
        section = self.text.split("## Per compound: procedure − E0 (no cell difference)")[1].split("## All")[0]
        self.assertIn("3 compounds; 1 worse and 2 better", section)
        self.assertIn("| Compound C | +0.02000 | +0.00500 to +0.03000 | 5 | worse, interval above zero |", section)
        self.assertIn("| Compound B | −0.00100 | −0.01000 to +0.01000 | 5 | better |", section)
        self.assertIn("| Compound A | −0.03000 | −0.05000 to −0.01000 | 4 | better, interval below zero |", section)
        self.assertLess(section.index("Compound C"), section.index("Compound A"))

    def test_family_table_counts_formulas_and_failures(self):
        line = next(l for l in self.text.splitlines() if l.startswith("| T |"))
        self.assertEqual([c.strip() for c in line.split("|")][3:6], ["1", "2", "1"])

    def test_summary_separates_selection_from_the_best_looking_single_formula(self):
        s = rep.summary(self.data)
        self.assertEqual(s["best_single_formula_by_held_out_error"]["formula"], "G.c")
        self.assertEqual(s["best_formula_by_inner_error"]["formula"], "S.b")
        self.assertEqual(s["formulas_below_scaled_E2_on_held_out_donors"], 2)
        self.assertEqual(s["formulas_at_least_the_minimum_below_scaled_E2"], 1)
        self.assertEqual(s["formulas_with_a_failure"], 1)


class FinalistsTest(unittest.TestCase):
    def setUp(self):
        self.text = rep.finalists_markdown(made_up())

    def test_equation_terms_units_and_arithmetic_are_shown(self):
        for piece in ("cell effect = l·dE2 + A[drug, dose]·sum_g b[drug, g]·x[g]", "| Symbol | Definition | Unit |",
                      "standardized expression \\| of gene g", "Sum of the terms: **−0.100000**",
                      "12 held-out cells", "**−0.150000 log2 units**", "**−1.150000**", "A = 1.500000"):
            self.assertIn(piece, self.text)

    def test_gene_products_are_weight_times_standardized_expression(self):
        self.assertIn("| GENE1 (1) | 5.0000 | 4.0000 | 2.0000 | +0.5000 | −0.400000 | −0.200000 |", self.text)

    def test_a_finalist_is_not_called_a_winner_and_the_outcome_is_not_shown(self):
        self.assertIn("A finalist is not a winner", self.text)
        self.assertIn("selected no new equation in any fold", self.text)
        self.assertIn("Its measured value is not shown", self.text)
        self.assertIn("python src/equation_search.py example", self.text)


class ControlsTest(unittest.TestCase):
    def test_shares_counts_and_budget(self):
        text = rep.controls_markdown(made_up())
        self.assertIn("| Apparent gain: pooled procedure − E0 at most −0.004 | 1 | 5% |", text)
        self.assertIn("| Without nesting: the best single formula by held-out error gains 0.004 over E0 | 12 | 60% |", text)
        self.assertIn("Used: 2.50 CPU-hours", text)
        self.assertIn("Stopped early: no.", text)
        self.assertIn("3 of 4", text)
        self.assertIn("`T.x` × 18", text)

    def test_an_early_stop_is_stated_with_what_was_not_attempted(self):
        data = made_up()
        data["result"]["budget"]["stopped"] = {"reason": "CPU budget reached", "datasets_not_attempted": [["shuffle", 98], ["shuffle", 99]]}
        text = rep.controls_markdown(data)
        self.assertIn("yes, CPU budget reached; 2 datasets were not attempted", text)

    def test_missing_controls_are_said_to_be_missing(self):
        data = made_up()
        data["controls"]["shuffles"], data["controls"]["planted"] = None, {}
        text = rep.controls_markdown(data)
        self.assertIn("No shuffled dataset was completed", text)
        self.assertIn("No planted dataset was completed", text)


class BiomarkerTest(unittest.TestCase):
    def setUp(self):
        self.text = rep.biomarker_markdown(made_up())

    def test_measured_and_model_implied_are_separate_rows(self):
        self.assertIn("| Measured viability | agreement: ρ = −0.400 (−0.600 to −0.100), 40 cells |", self.text)
        self.assertIn("| Model-implied: `G.c` | contradiction: ρ = +0.300 (+0.050 to +0.500), 40 cells |", self.text)
        self.assertIn("| Model-implied: `E1_tissue` | inconclusive: ρ = +0.100 (−0.200 to +0.400), 40 cells |", self.text)

    def test_source_flags_and_context_only_entries(self):
        self.assertIn("source reuses the training screen", self.text)
        self.assertIn("PMID 1", self.text)
        self.assertIn("checked from abstract only", self.text)
        not_scored = self.text.split("## Not scored")[1]
        self.assertIn("| B02 | Compound B | GENE2 |", not_scored)
        self.assertIn("qualitative statement", not_scored)

    def test_viability_is_kept_apart_from_other_measurements(self):
        self.assertIn("Everything here is **viability**", self.text)
        self.assertIn("never merged", self.text)


class CommittedTest(unittest.TestCase):
    def test_renderer_uses_the_standard_library_only(self):
        source = (ROOT / "src" / "equation_search_report.py").read_text(encoding="utf-8")
        for name in ("numpy", "equation_search ", "equation_benchmark", "external_test", ".data-cache"):
            self.assertNotIn("import " + name, source)
        self.assertNotIn("labels", source.replace("no outcome, label or", ""))

    def test_committed_markdown_is_what_the_result_files_render_to(self):
        if not (rep.EXP_DIR / "result.json").exists():
            self.skipTest("no result yet")
        rendered = rep.render(rep.load())
        for name, text in rendered.items():
            self.assertEqual((rep.EXP_DIR / name).read_text(encoding="utf-8"), text, name)
        table = rep.load()["table"]
        self.assertEqual(rendered["equation-results.md"].count("\n| ") - 0 >= len(table), True)


if __name__ == "__main__":
    unittest.main()
