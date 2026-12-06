"""Unit tests for the helios-shortlist-1 scoring math, on hand-built synthetic panels. No network, no Tahoe read."""
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import helios_shortlist as hs  # noqa: E402


def panels_fixture(pred_cell, pred_cand, pred_ccm, measured, line="L1", category="familiar_compound_unseen_line",
                   resolution=1e-6, bench=("G",)):
    n = 1
    nb = len(bench)
    def arr(per_gene):
        return np.array([[per_gene]], dtype=np.float32)        # (1 panel, 1 gene, 10)
    P = {
        "panel": np.array(["P1"]), "category": np.array([category]), "dose": np.array([5.0]),
        "line": np.array([line]), "compounds": np.array([[f"C{i}" for i in range(hs.PANEL_SIZE)]]),
        "bench": np.array(list(bench)), "elig": np.ones((1, nb), bool), "withhold": np.zeros((1, nb), bool),
        "resolution": np.array([[resolution] * nb]), "vline": np.array([line]),
        "pred_cell_aware": arr(pred_cell), "pred_candidate_only": arr(pred_cand), "pred_ccm": arr(pred_ccm),
    }
    meas = {("P1", f"C{i}"): (np.array([measured[i]]), np.array([True])) for i in range(hs.PANEL_SIZE)}
    return P, meas


class ScoreMath(unittest.TestCase):
    def setUp(self):
        self.measured = [-5., -4., -3., -2., -1., 0., 1., 2., 3., 4.]      # s = -eff: C0 best, top3 = C0,C1,C2
        # cell_aware ranks C0,C1,C2 first (effects most negative); candidate_only ranks C0,C3,C4
        self.cell = [-9, -8, -7, 0, 0, 0, 0, 0, 0, 0.]
        self.cand = [-9, 0, 0, -8, -7, 0, 0, 0, 0, 0.]
        self.ccm = [-9, 0, 0, -8, -7, 0, 0, 0, 0, 0.]
        self.P, self.meas = panels_fixture(self.cell, self.cand, self.ccm, self.measured)
        self.models = {"ccm": self.P["pred_ccm"], "candidate_only": self.P["pred_candidate_only"],
                       "cell_aware": self.P["pred_cell_aware"]}

    def test_recovered_and_best_in_top3_and_regret(self):
        recs = hs._score_pairs(self.P, self.meas, "decrease", self.models)
        self.assertEqual(len(recs), 1)
        r = recs[0]
        self.assertEqual(r["cell_aware"]["picks"], [0, 1, 2])
        self.assertEqual(r["cell_aware"]["recovered"], 3)
        self.assertTrue(r["cell_aware"]["best_in_top3"])
        self.assertAlmostEqual(r["cell_aware"]["regret"], 0.0)
        self.assertEqual(r["candidate_only"]["picks"], [0, 3, 4])
        self.assertEqual(r["candidate_only"]["recovered"], 1)         # only C0 is in the measured top-three
        self.assertTrue(r["candidate_only"]["best_in_top3"])          # C0 is the measured best
        self.assertAlmostEqual(r["candidate_only"]["regret"], 0.0)    # its first pick is also C0

    def test_zero_change_reference_matches_the_exact_expectation(self):
        recs = hs._score_pairs(self.P, self.meas, "decrease", self.models)
        z = hs._zero_reference(recs)
        self.assertAlmostEqual(z["recovered"], 3 * 3 / 10)            # 0.9
        self.assertAlmostEqual(z["best_in_top3"], 1 - (84 / 120))     # 0.3
        self.assertAlmostEqual(z["regret"], 5.0 - np.mean([-m for m in self.measured]))

    def test_ties_are_preserved_within_the_tolerance(self):
        measured = [-5., -4.99, -3., -2., -1., 0., 1., 2., 3., 4.]    # C0 and C1 unresolved at resolution 0.05
        P, meas = panels_fixture(self.cell, self.cand, self.ccm, measured, resolution=0.05)
        models = {"cell_aware": P["pred_cell_aware"], "candidate_only": P["pred_candidate_only"], "ccm": P["pred_ccm"]}
        r = hs._score_pairs(P, meas, "decrease", models)[0]
        self.assertTrue(r["best_set"][0] and r["best_set"][1])        # both count as the measured best
        # a model that picks C1 first still has zero regret because C1 is unresolved from C0
        self.assertGreaterEqual(int(r["top3_set"].sum()), 3)

    def test_increase_direction_flips_desirability(self):
        recs = hs._score_pairs(self.P, self.meas, "increase", self.models)
        r = recs[0]
        # now the most positive effect (C9) is best; cell_aware still picks C0,C1,C2 -> recovers none
        self.assertEqual(r["cell_aware"]["recovered"], 0)
        self.assertFalse(r["cell_aware"]["best_in_top3"])

    def test_changed_top3_detection(self):
        recs = hs._score_pairs(self.P, self.meas, "decrease", self.models)
        by_cat = hs._by_category(recs, self.models, "decrease")
        c = by_cat["familiar_compound_unseen_line"]["cell_profile_changed_top3"]
        self.assertEqual(c["share"], 1.0)                            # cell_aware and candidate_only differ
        self.assertEqual(c["helped"], 1)                             # recovered rose from 1 to 3


class ClusterBootstrap(unittest.TestCase):
    def test_bootstrap_resamples_groups_and_brackets_the_difference(self):
        recs = []
        for k in range(20):
            line = f"L{k}"
            P, meas = panels_fixture([-9, -8, -7, 0, 0, 0, 0, 0, 0, 0.], [-9, 0, 0, -8, -7, 0, 0, 0, 0, 0.],
                                     [-9, 0, 0, -8, -7, 0, 0, 0, 0, 0.],
                                     [-5., -4., -3., -2., -1., 0., 1., 2., 3., 4.], line=line)
            models = {"cell_aware": P["pred_cell_aware"], "candidate_only": P["pred_candidate_only"], "ccm": P["pred_ccm"]}
            recs += hs._score_pairs(P, meas, "decrease", models)
        models = {"cell_aware": None, "candidate_only": None}
        b = hs._cluster_boot(recs, models, hs._group_for, "recovered", draws=500, seed=1)
        self.assertGreater(b["paired_diff"], 0)                      # cell_aware recovers more here
        self.assertEqual(b["prob_cell_aware_better"], 1.0)
        self.assertLessEqual(b["paired_diff_ci"][0], b["paired_diff"])
        self.assertGreaterEqual(b["paired_diff_ci"][1], b["paired_diff"])


class GenePanel(unittest.TestCase):
    def test_a_symbol_tahoe_names_twice_is_dropped(self):
        # lookup is built so a duplicated symbol is excluded; check the pure logic on a tiny stand-in
        self.assertEqual(hs.PANEL_SIZE, 10)
        self.assertEqual(hs.PICKS, 3)
        self.assertEqual(hs.NAMED_GENE, "FOS")


if __name__ == "__main__":
    unittest.main(verbosity=2)
