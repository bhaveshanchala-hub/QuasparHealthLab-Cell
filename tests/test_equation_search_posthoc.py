#!/usr/bin/env python3
"""Checks of the post hoc helpers of equation search 1 on hand-made numbers. No measured response is read."""
from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import equation_search_posthoc as ph  # noqa: E402


class MetricTest(unittest.TestCase):
    def setUp(self):
        # two compounds; compound 0 has groups 0 and 1, compound 1 has group 2
        self.group = np.array([0, 0, 1, 1, 2, 2])
        self.compound = np.array([0, 0, 0, 0, 1, 1])
        self.obs = np.array([1.0, 3.0, 0.0, 4.0, 2.0, 2.0])
        self.pred = np.array([0.0, 0.0, 1.0, 3.0, 5.0, 9.0])
        self.keep = np.array([True, True, True])

    def test_hand_computed_value(self):
        # group 0: |(-1) - 0|, |1 - 0| -> 1; group 1: |(-2) - (-1)|, |2 - 1| -> 1; group 2: |0 - (-2)|, |0 - 2| -> 2
        value = ph.cell_effect_mae(self.obs, self.pred, self.group, self.compound, self.keep)
        self.assertAlmostEqual(value, (1.0 + 2.0) / 2)

    def test_a_level_shift_of_a_group_changes_nothing(self):
        shifted = self.pred + np.array([7.0, 7.0, -3.0, -3.0, 0.5, 0.5])
        self.assertAlmostEqual(ph.cell_effect_mae(self.obs, shifted, self.group, self.compound, self.keep),
                               ph.cell_effect_mae(self.obs, self.pred, self.group, self.compound, self.keep))

    def test_groups_not_kept_and_compounds_without_groups_are_left_out(self):
        value = ph.cell_effect_mae(self.obs, self.pred, self.group, self.compound, np.array([True, False, False]))
        self.assertAlmostEqual(value, 1.0)
        self.assertTrue(np.isnan(ph.cell_effect_mae(self.obs, self.pred, self.group, self.compound,
                                                    np.array([False, False, False]))))

    def test_unit_multiplicity_equals_no_weight_and_doubling_every_row_changes_nothing(self):
        plain = ph.cell_effect_mae(self.obs, self.pred, self.group, self.compound, self.keep)
        self.assertAlmostEqual(ph.cell_effect_mae(self.obs, self.pred, self.group, self.compound, self.keep,
                                                  np.ones(6)), plain)
        self.assertAlmostEqual(ph.cell_effect_mae(self.obs, self.pred, self.group, self.compound, self.keep,
                                                  np.full(6, 2.0)), plain)

    def test_eligible_groups_count_different_cell_models(self):
        group = np.array([0, 0, 0, 1, 1, 1])
        cell = np.array([5, 5, 6, 7, 8, 9])
        self.assertEqual(ph.eligible_groups(group, cell, 3, minimum=3).tolist(), [False, True, False])


class DifferenceTest(unittest.TestCase):
    def test_equal_and_unequal_structures(self):
        a = {"kind": "genes", "coef": [[1.0, 2.0], [3.0, 4.0]], "stages": [{"amp": [1.0]}, {"amp": [2.0]}]}
        b = json.loads(json.dumps(a))
        self.assertEqual(ph.largest_difference(a, b), 0.0)
        b["coef"][1][0] = 3.5
        self.assertAlmostEqual(ph.largest_difference(a, b), 0.5)
        self.assertEqual(ph.largest_difference(a, dict(b, kind="tissue")), float("inf"))
        self.assertEqual(ph.largest_difference({"x": [1.0, 2.0]}, {"x": [1.0]}), float("inf"))
        self.assertEqual(ph.largest_difference({"x": 1.0}, {"y": 1.0}), float("inf"))


class CommittedTest(unittest.TestCase):
    def test_committed_post_hoc_files_are_aggregates_and_say_what_they_are(self):
        found = 0
        for path in (ph.LEAK_PATH, ph.SPLIT_PATH):
            if not path.exists():
                continue
            found += 1
            text = path.read_text(encoding="utf-8")
            for word in ("SIDM", "ACH-", "GDSC2-8.5|", "donor:PT-"):
                self.assertNotIn(word, text)
            self.assertTrue(json.loads(text)["status"].startswith("post hoc"))
        if not found:
            self.skipTest("no post hoc file yet")

    def test_committed_leak_check_passed_and_split_reproduces_the_committed_folds(self):
        if not (ph.LEAK_PATH.exists() and ph.SPLIT_PATH.exists()):
            self.skipTest("no post hoc file yet")
        leak = json.loads(ph.LEAK_PATH.read_text(encoding="utf-8"))
        self.assertTrue(leak["passed"])
        self.assertEqual(leak["selected_in_the_search"], leak["selected_with_scrambled_held_out_outcomes"])
        self.assertEqual(leak["largest_difference_in_a_weight_of_the_selected_formula"], 0.0)
        split = json.loads(ph.SPLIT_PATH.read_text(encoding="utf-8"))
        self.assertLess(split["self_check"]["largest_difference"], 1e-12)
        subsets = split["subsets"]
        self.assertEqual(subsets["blood"]["cell_models_in_cohort"] + subsets["solid"]["cell_models_in_cohort"],
                         subsets["all"]["cell_models_in_cohort"])

    def test_the_module_cannot_open_outcomes_again_or_start_the_search(self):
        source = (ROOT / "src" / "equation_search_posthoc.py").read_text(encoding="utf-8")
        for word in ("run_score", "build_labels", "INTENSITY", "confirmation_allowed", "command_run", "run_search"):
            self.assertNotIn(word, source, word)


if __name__ == "__main__":
    unittest.main()
