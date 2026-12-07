"""Tests for src/helios_personalization.py (§3 reproducibility-gated personalization analysis).

The scoring and bootstrap helpers are pure functions and are tested unconditionally. The full run needs the
opened Tahoe development cache (.data-cache, git-ignored), absent in CI, so that assertion is gated on it.
"""
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import helios_personalization as hp  # noqa: E402


class TopKHits(unittest.TestCase):
    def test_strict_hit_and_reproducibility_gate(self):
        # compound 0 is the clear winner for "decrease" (most negative), well beyond the margin
        measured = np.array([-1.0, -0.1, 0.0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8])
        pred = measured.copy()
        ok = np.ones(10, dtype=bool)
        r = hp._topk_hits(pred, measured, ok, sign=-1.0, s_g_panel=0.1, picks=3, z_rep=1.0)
        self.assertTrue(r["reproducible"])      # margin 0.9 >> 0.1
        self.assertTrue(r["strict"])            # winner is in top-3 of pred
        self.assertEqual(r["line_best"], 0)
        self.assertAlmostEqual(r["eff_lost"], 0.0, places=6)

    def test_not_reproducible_when_margin_below_noise(self):
        measured = np.array([-0.52, -0.50, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
        ok = np.ones(10, dtype=bool)
        r = hp._topk_hits(measured, measured, ok, sign=-1.0, s_g_panel=0.1, picks=3, z_rep=1.0)
        self.assertFalse(r["reproducible"])     # margin 0.02 < 0.1

    def test_effect_lost_when_winner_missed(self):
        measured = np.array([-1.0, -0.9, -0.8, -0.7, -0.6, -0.5, -0.4, -0.3, -0.2, -0.1])
        # prediction orders everything backwards: winner (slot 0) is ranked last
        pred = -measured
        ok = np.ones(10, dtype=bool)
        r = hp._topk_hits(pred, measured, ok, sign=-1.0, s_g_panel=0.01, picks=3, z_rep=1.0)
        self.assertFalse(r["strict"])
        self.assertGreater(r["eff_lost"], 0.0)  # the top-3 it chose are worse than the measured best

    def test_insufficient_valid_returns_none(self):
        measured = np.array([np.nan] * 9 + [-1.0])
        ok = np.array([False] * 9 + [True])
        self.assertIsNone(hp._topk_hits(measured, measured, ok, -1.0, 0.1, 3, 1.0))


class ClusterBootstrap(unittest.TestCase):
    def test_point_estimate_is_the_mean(self):
        pairs = [("L1", 1.0), ("L1", 0.0), ("L2", 1.0), ("L3", 1.0)]
        pt, lo, hi, n = hp._cluster_bootstrap(pairs, n_boot=500, seed=1)
        self.assertAlmostEqual(pt, 0.75, places=6)
        self.assertEqual(n, 3)
        self.assertLessEqual(lo, pt)
        self.assertGreaterEqual(hi, pt)

    def test_empty_is_nan(self):
        pt, lo, hi, n = hp._cluster_bootstrap([], n_boot=10, seed=1)
        self.assertTrue(np.isnan(pt))
        self.assertEqual(n, 0)


class Regime(unittest.TestCase):
    def test_familiar_vs_unfamiliar(self):
        self.assertEqual(hp._regime("familiar_compound_unseen_line"), "familiar")
        self.assertEqual(hp._regime("unseen_scaffold_familiar_line"), "unfamiliar")
        self.assertEqual(hp._regime("unseen_scaffold_unseen_line"), "unfamiliar")


class TopSet(unittest.TestCase):
    def test_topset_picks_the_strongest_in_direction(self):
        pred = np.array([-0.9, -0.5, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8])
        ok = np.ones(10, dtype=bool)
        self.assertEqual(hp._topset(pred, ok, sign=-1.0, picks=3), {0, 1, 2})


@unittest.skipUnless(hp.available(), "Tahoe development cache absent (fresh checkout / CI)")
class FullRun(unittest.TestCase):
    def test_run_produces_crossline_and_method_blocks(self):
        res = hp.run(gene_stride=200)   # coarse stride keeps the test quick
        self.assertIn("cross_line_winner_change", res)
        self.assertIn("repeat_plate_check", res)
        self.assertIn("method_comparison", res)
        self.assertIn("registered_improvement", res)
        for dose, s in res["cross_line_winner_change"].items():
            self.assertGreaterEqual(s["panel_gene_units"], 0)
            self.assertLessEqual(s["reproducible_changes"], s["panel_gene_units"])
        rp = res["repeat_plate_check"]["overall"]
        # agreement is a rate in [0,1]; change-repeat count cannot exceed changed line-pairs
        self.assertGreaterEqual(rp["panel_gene_line_units"], 0)
        if rp["winner_agreement_rate"] is not None:
            self.assertGreaterEqual(rp["winner_agreement_rate"], 0.0)
            self.assertLessEqual(rp["winner_agreement_rate"], 1.0)
        self.assertLessEqual(res["repeat_plate_check"]["overall"]["line_pairs_changed"],
                             10**12)   # sanity: finite, present


if __name__ == "__main__":
    unittest.main()
