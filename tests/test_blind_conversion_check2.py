"""Synthetic checks for conversion check 2 (src/blind_conversion_check2.py). No Tahoe or MIX-Seq value is read,
except the committed records' internal consistency."""

import json
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import blind_conversion_check2 as c2  # noqa: E402


def meta():
    samples, splits = {}, {"drugs": {}, "cell_lines": {}}
    for p in (1, 2):
        for k in range(8):
            drug = f"D{p}{k}"
            samples[f"s{p}{k}"] = {"plate": f"plate{p}", "drug": drug, "dose_uM": 0.5, "vehicle": False}
            splits["drugs"][drug] = {"scaffold_group": f"G{k % 4}" if k < 6 else f"U{p}{k}",
                                     "split": "reserved" if k == 7 else "dev1"}
        samples[f"v{p}"] = {"plate": f"plate{p}", "drug": "DMSO_TF", "dose_uM": 0.0, "vehicle": True}
    samples["s99"] = {"plate": "plate2", "drug": "D10", "dose_uM": 5.0, "vehicle": False}
    return samples, splits


class Selection(unittest.TestCase):
    def test_rule_skips_used_wells_drugs_scaffolds_reserved_and_repeats(self):
        samples, splits = meta()
        chosen = c2.select_wells(samples, splits, check1_treated=["s10"], per_plate=6)
        drugs = [samples[s]["drug"] for s in chosen]
        self.assertNotIn("s10", chosen)
        self.assertNotIn("s99", chosen)                      # check 1's drug D10, on another plate
        self.assertNotIn("s17", chosen)                      # reserved fold
        self.assertNotIn("s27", chosen)
        for s in chosen:                                      # scaffold G0 was check 1's
            self.assertNotEqual(splits["drugs"][samples[s]["drug"]]["scaffold_group"], "G0")
        self.assertEqual(len(drugs), len(set(drugs)))
        self.assertEqual(sorted(chosen), chosen)
        self.assertEqual(chosen, c2.select_wells(samples, splits, check1_treated=["s10"], per_plate=6))


class Scoring(unittest.TestCase):
    def rows(self, noise, n=300, seed=1):
        rng = np.random.default_rng(seed)
        out = []
        for i in range(n):
            ds, dg = rng.normal(0, 0.02, 2)
            y = 1.0 + 150 * ds + 250 * dg + rng.normal(0, noise)
            out.append({"drug": f"d{i % 40}", "cell_line": f"c{i % 12}", "delta_pp": y, "counting_sd_pp": 1.0,
                        "log_score_s": ds, "log_score_g2m": dg})
        return out

    def test_fit_recovers_three_numbers_and_a_tight_relation_passes(self):
        rows = self.rows(noise=0.5)
        coef = c2.fit(rows)
        self.assertAlmostEqual(coef["slope_s_pp_per_unit"], 150, delta=10)
        self.assertAlmostEqual(coef["slope_g2m_pp_per_unit"], 250, delta=10)
        res = c2.evaluate(c2.predict(coef, rows), rows, draws=200)
        self.assertTrue(res["passed"])
        lo, hi = res["ratio_conversion_to_zero_change"]["ci95"]
        self.assertLessEqual(lo, res["ratio_conversion_to_zero_change"]["value"])
        self.assertGreaterEqual(hi, res["ratio_conversion_to_zero_change"]["value"])

    def test_a_loose_relation_fails_on_the_error_criterion(self):
        rows = self.rows(noise=6.0)
        res = c2.evaluate(c2.predict(c2.fit(rows), rows), rows, draws=200)
        self.assertFalse(res["passed"])
        self.assertFalse(res["mae_passes"])
        self.assertAlmostEqual(res["allowed_mae_pp"], 0.5 * res["zero_change_mae_pp"]["value"], places=3)

    def test_weighted_pearson_matches_unweighted_with_equal_weights(self):
        a, b = np.arange(10.0), np.arange(10.0) ** 1.5
        self.assertAlmostEqual(c2.weighted_pearson(a, b, np.ones(10)), float(np.corrcoef(a, b)[0, 1]), places=10)


class Records(unittest.TestCase):
    def test_check_1_is_preserved_and_check_2_records_agree(self):
        if not c2.PLAN.exists():
            self.skipTest("check 2 not frozen yet")
        plan = json.loads(c2.PLAN.read_text())
        self.assertEqual(plan["check_1"], c2.check1_records())
        self.assertFalse(json.loads((c2.bc.EXP_DIR / "conversion.json").read_text())["passed"])
        self.assertEqual(json.loads(c2.FROZEN.read_text())["plan_sha256"], c2.bc.sha256_file(c2.PLAN))
        self.assertEqual(plan["wells_sha256"], c2.bc.sha256_file(c2.WELLS))
        wells = json.loads(c2.WELLS.read_text())["treated_wells"]
        self.assertEqual(len({w["drug"] for w in wells}), len(wells))
        self.assertTrue(all(w["qhl_fold"].startswith("dev") for w in wells))
        if c2.RESULT.exists():
            res = json.loads(c2.RESULT.read_text())
            self.assertEqual(res["frozen_sha256"], c2.bc.sha256_file(c2.FROZEN))
            self.assertEqual(res["passed"], res["pearson_passes"] and res["mae_passes"])


if __name__ == "__main__":
    unittest.main()
