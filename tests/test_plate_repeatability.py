#!/usr/bin/env python3
"""Synthetic tests for the plate-repeatability analysis: no Tahoe files, no network."""

import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import plate_repeatability as pr  # noqa: E402


def vrow(sample, plate, line, n, cyc_count):
    return {"sample": sample, "plate": plate, "cell_line": line, "vehicle": True, "n": n,
            "S": cyc_count, "G2M": 0, "G1": n - cyc_count, "Undecided": 0}


def pred(drug, dose, line, plate, delta):
    return {"drug": drug, "dose_uM": dose, "cell_line": line, "plate": plate, "measured_delta_pp": delta}


class Vehicle(unittest.TestCase):
    def test_vehicle_pairs_difference_and_sampling(self):
        rows = [vrow("a", "plate1", "L1", 1000, 300), vrow("b", "plate1", "L1", 1000, 250),
                vrow("c", "plate2", "L1", 1000, 300), vrow("d", "plate2", "L1", 50, 10)]      # too few cells
        pairs = pr.vehicle_pairs(rows)
        self.assertEqual(len(pairs), 1)
        self.assertAlmostEqual(pairs[0]["delta_pp"], 5.0)
        p = 0.275
        self.assertAlmostEqual(pairs[0]["sampling_sd_pp"], 100 * np.sqrt(p * (1 - p) * 2 / 1000))


class Replicates(unittest.TestCase):
    def test_perfect_replicates_have_zero_ceiling(self):
        preds = []
        for i, d in enumerate([-8.0, -2.0, 0.0, 3.0, 9.0]):
            preds += [pred(f"D{i}", 5.0, "L1", "plate6", d), pred(f"D{i}", 5.0, "L1", "plate14", d)]
        sets = pr.replicate_sets(preds)
        a = pr.agreement(sets["plates 6 and 14 (designed replicate pair, 5 uM)"])
        self.assertAlmostEqual(a["r"], 1.0)
        self.assertAlmostEqual(a["ceiling_mae_pp"], 0.0)
        self.assertAlmostEqual(a["room_pp"], a["no_change_mae_pp"])

    def test_pure_noise_leaves_no_room(self):
        rng = np.random.default_rng(1)
        preds = []
        for i in range(400):
            preds += [pred(f"D{i}", 5.0, "L1", "plate6", rng.normal(0, 4)),
                      pred(f"D{i}", 5.0, "L1", "plate14", rng.normal(0, 4))]
        a = pr.agreement(pr.replicate_sets(preds)["plates 6 and 14 (designed replicate pair, 5 uM)"])
        self.assertLess(abs(a["r"]), 0.15)
        self.assertLess(abs(a["room_pp"]), 0.4)        # the ceiling is about the no-change error

    def test_plate13_is_paired_with_its_lowest_numbered_partner(self):
        preds = [pred("X", 0.5, "L1", "plate13", 1.0), pred("X", 0.5, "L1", "plate9", 2.0),
                 pred("X", 0.5, "L1", "plate4", 3.0)]
        sets = pr.replicate_sets(preds)
        self.assertEqual(sets["plate 13 against a partner plate (multi-dose set)"], [(("X", 0.5), 1.0, 3.0)])
        self.assertEqual(sets["every condition measured twice (first two plates)"], [(("X", 0.5), 3.0, 2.0)])


class Offsets(unittest.TestCase):
    def test_shared_offset_is_detected(self):
        rng = np.random.default_rng(2)
        preds = []
        for g in range(30):
            off = rng.normal(0, 3)
            preds += [pred(f"D{t}", 5.0, f"L{g}", "plate6", off + rng.normal(0, 1)) for t in range(12)]
        s = pr.shared_offset(preds)
        self.assertGreater(s["icc"], 0.7)
        self.assertEqual(s["groups"], 30)


if __name__ == "__main__":
    unittest.main()
