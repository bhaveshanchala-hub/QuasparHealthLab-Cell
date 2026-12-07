"""Dependency-light regression tests for cell-pick-1.

They cover the Part-4 required checks: donor leakage (no eval donor in any fit),
missing genes (absent gene != measured zero), and retrieval fallback, plus the
panel/scoring/bootstrap arithmetic and the checkpoint fresh-process verify. The
tests that need the PRISM warehouse self-skip when it is absent.
"""
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import cell_pick as cp  # noqa: E402


class Encoder(unittest.TestCase):
    def setUp(self):
        self.gene_ids = ["AAA (1)", "BBB (2)", "CCC (3)", "DDD (4)"]
        self.enc = cp.CellEncoder(self.gene_ids)

    def test_absent_is_not_measured_zero(self):
        # upload omits DDD (absent) and gives CCC a measured zero
        headers = ["AAA (1)", "BBB (2)", "CCC (3)"]
        row = [1.5, 0.0, 0.0]
        out = self.enc.encode(headers, row)
        pos = {g: i for i, g in enumerate(self.gene_ids)}
        # CCC measured zero: present, value 0.0
        self.assertTrue(out["present"][pos["CCC (3)"]])
        self.assertEqual(out["values"][pos["CCC (3)"]], 0.0)
        # DDD absent: not present, NaN
        self.assertFalse(out["present"][pos["DDD (4)"]])
        self.assertTrue(np.isnan(out["values"][pos["DDD (4)"]]))
        self.assertEqual(out["n_present"], 3)
        self.assertEqual(out["n_absent"], 1)

    def test_rename_matches_by_unique_entrez(self):
        # a renamed symbol still matches through its (unique) Entrez id
        out = self.enc.encode(["RENAMED (2)"], [7.0])
        self.assertTrue(out["present"][1])
        self.assertEqual(out["values"][1], 7.0)
        self.assertEqual(out["n_present"], 1)

    def test_unknown_column_ignored(self):
        out = self.enc.encode(["ZZZ (999)", "AAA (1)"], [3.0, 4.0])
        self.assertEqual(out["n_columns_matched_to_model"], 1)
        self.assertEqual(out["n_present"], 1)
        self.assertEqual(out["values"][0], 4.0)

    def test_explicit_nan_stays_absent(self):
        out = self.enc.encode(["AAA (1)"], [float("nan")])
        self.assertFalse(out["present"][0])
        self.assertEqual(out["n_present"], 0)

    def test_manifest_stable(self):
        m1 = self.enc.manifest()
        m2 = cp.CellEncoder(self.gene_ids).manifest()
        self.assertEqual(m1, m2)
        self.assertEqual(m1["encoder_version"], cp.ENCODER_VERSION)


class Picks(unittest.TestCase):
    def test_picks_lowest_three(self):
        pred = np.array([0.5, -2.0, -1.0, 0.0, -3.0])
        idx = cp.pick_indices(pred)
        self.assertEqual(sorted(idx.tolist()), [1, 2, 4])

    def test_nan_never_picked(self):
        pred = np.array([np.nan, -0.1, np.nan, -0.2, -0.3, 0.0])
        idx = cp.pick_indices(pred)
        self.assertNotIn(0, idx.tolist())
        self.assertNotIn(2, idx.tolist())
        self.assertEqual(sorted(idx.tolist()), [1, 3, 4])


class Panels(unittest.TestCase):
    def test_outcome_blind_deterministic_and_sized(self):
        cell_to_compounds = {5: set(range(12)), 9: set(range(3))}
        positions = {5: 5, 9: 9}
        panels = cp.build_panels(cell_to_compounds, positions)
        self.assertIn(5, panels)          # 12 >= 10
        self.assertNotIn(9, panels)       # 3 < 10 -> not scored
        self.assertEqual(len(panels[5]), cp.R_PANELS)
        for panel in panels[5]:
            self.assertEqual(len(panel), cp.PANEL_SIZE)
            self.assertEqual(len(set(panel)), cp.PANEL_SIZE)
        again = cp.build_panels(cell_to_compounds, positions)
        self.assertEqual(panels[5], again[5])   # seeded, reproducible


class Scoring(unittest.TestCase):
    def test_score_oracle_and_hit(self):
        cell = 0
        panel = list(range(10))
        measured = {(cell, c): float(v) for c, v in enumerate(
            [-3.0, -2.5, -2.0, -0.5, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5])}
        # a method that ranks exactly by measured value
        pred = {m: {(cell, c): measured[(cell, c)] for c in panel} for m in cp.METHODS}
        panels = {cell: [panel]}
        cell_scores, oracle, random_ref, detail = cp.score_panels(panels, measured, pred)
        # best three measured are -3.0,-2.5,-2.0 -> mean -2.5
        self.assertAlmostEqual(oracle[cell], -2.5)
        self.assertAlmostEqual(cell_scores["expression"][cell], -2.5)
        self.assertAlmostEqual(random_ref[cell], float(np.mean(list(measured.values()))))
        # at least one pick <= -1.0 -> hit
        self.assertTrue(detail[0][2]["expression"]["hit"])

    def test_donor_macro(self):
        values = {0: 1.0, 1: 3.0, 2: 10.0}      # donors: cells 0,1 -> donor A; cell 2 -> donor B
        donor_of_cell = ["A", "A", "B"]
        donor_means, overall = cp.donor_macro(values, donor_of_cell)
        self.assertAlmostEqual(donor_means["A"], 2.0)
        self.assertAlmostEqual(donor_means["B"], 10.0)
        self.assertAlmostEqual(overall, 6.0)     # macro over donors, not cells


class Bootstrap(unittest.TestCase):
    def test_below_zero_when_strictly_better(self):
        donor_of_cell = ["A", "B", "C", "D"]
        cells = [0, 1, 2, 3]
        cell_scores = {"A": {c: -2.0 for c in cells}, "B": {c: -1.0 for c in cells}}
        comparisons = {"A_minus_B": ("A", "B")}
        out = cp.paired_bootstrap(cell_scores, donor_of_cell, comparisons, n_boot=200)
        self.assertTrue(out["A_minus_B"]["below_zero"])
        self.assertLess(out["A_minus_B"]["estimate"], 0.0)

    def test_not_below_zero_when_tied(self):
        donor_of_cell = ["A", "B", "C", "D"]
        cells = [0, 1, 2, 3]
        cell_scores = {"A": {c: -1.0 for c in cells}, "B": {c: -1.0 for c in cells}}
        comparisons = {"A_minus_B": ("A", "B")}
        out = cp.paired_bootstrap(cell_scores, donor_of_cell, comparisons, n_boot=200)
        self.assertFalse(out["A_minus_B"]["below_zero"])


class ChangeAnalysis(unittest.TestCase):
    def test_helped_hurt_unresolved(self):
        # three panels: one where expression helps, one where it hurts, one unchanged
        detail = [
            (0, 0, {"dose_median": {"picks": (1, 2, 3), "score": 0.0, "hit": False},
                    "expression": {"picks": (1, 2, 4), "score": -1.0, "hit": True}}),
            (0, 1, {"dose_median": {"picks": (1, 2, 3), "score": -1.0, "hit": True},
                    "expression": {"picks": (1, 2, 5), "score": 0.0, "hit": False}}),
            (0, 2, {"dose_median": {"picks": (1, 2, 3), "score": -0.5, "hit": False},
                    "expression": {"picks": (1, 2, 3), "score": -0.5, "hit": False}}),
        ]
        # fill the other methods so change_analysis can iterate METHODS
        for _c, _p, row in detail:
            for m in cp.METHODS:
                row.setdefault(m, row["dose_median"])
        out = cp.change_analysis(detail, measured={})
        self.assertEqual(out["expression"]["n_changed"], 2)
        self.assertEqual(out["expression"]["helped"], 1)
        self.assertEqual(out["expression"]["hurt"], 1)


class DonorLeakageGuard(unittest.TestCase):
    def test_overlapping_donor_raises(self):
        # minimal data: the overlap check runs before any fit
        cell_index = np.array([0, 1, 2, 3], dtype=np.int64)
        codes = np.array([0, 0, 0, 0], dtype=np.int64)
        responses = np.array([-1.0, -1.0, -1.0, -1.0], dtype=np.float64)
        data = {"cell_index": cell_index, "codes": codes, "responses": responses}
        donor_of_cell = ["D1", "D1", "D2", "D2"]   # cell 0 and cell 1 share donor D1
        cp._STATE.clear()
        cp._STATE.update({"data": data, "donor_of_cell": donor_of_cell})
        tr = np.array([0], dtype=np.int64)   # donor D1
        ev = np.array([1], dtype=np.int64)   # donor D1 again -> leakage
        with self.assertRaises(AssertionError):
            cp._compound_job((0, tr, ev))
        cp._STATE.clear()


class RetrievalFallback(unittest.TestCase):
    def _data(self, coords, responses, cells):
        n = coords.shape[0]
        return {"cell_index": np.arange(n, dtype=np.int64),
                "responses": np.asarray(responses, dtype=np.float64),
                "codes": np.zeros(n, dtype=np.int64)}

    def test_fallback_when_no_support(self):
        # train cells clustered near origin; eval cell far away -> no neighbour in radius
        embed = np.array([[0.0, 0.0], [0.1, 0.0], [0.0, 0.1], [50.0, 50.0]])
        data = {"cell_index": np.arange(4, dtype=np.int64),
                "responses": np.array([-2.0, -2.1, -1.9, 0.0]),
                "codes": np.zeros(4, dtype=np.int64)}
        tr0 = np.array([0, 1, 2], dtype=np.int64)
        eval_cells = np.array([3], dtype=np.int64)
        dose_median0 = -0.5
        preds, evidence = cp.retrieval_predict(embed, data, tr0, eval_cells, dose_median0)
        self.assertTrue(evidence[0]["fallback"])
        self.assertAlmostEqual(preds[0], dose_median0)

    def test_uses_neighbours_when_supported(self):
        # eval cell sits inside the training cluster -> support, prediction shifts
        embed = np.array([[0.0, 0.0], [0.1, 0.0], [0.0, 0.1], [0.05, 0.05]])
        responses = np.array([-2.0, -2.0, -2.0, 0.0])   # cell 3's own label unused by retrieval
        data = {"cell_index": np.arange(4, dtype=np.int64),
                "responses": responses, "codes": np.zeros(4, dtype=np.int64)}
        tr0 = np.array([0, 1, 2], dtype=np.int64)
        eval_cells = np.array([3], dtype=np.int64)
        dose_median0 = -0.5
        preds, evidence = cp.retrieval_predict(embed, data, tr0, eval_cells, dose_median0)
        self.assertFalse(evidence[0]["fallback"])
        # neighbour residuals = -2.0 - (-0.5) = -1.5 -> prediction ~ -0.5 + (-1.5) = -2.0
        self.assertAlmostEqual(preds[0], -2.0, places=6)
        self.assertGreaterEqual(evidence[0]["support"], cp.RETRIEVAL_MIN_SUPPORT)


class CheckpointVerify(unittest.TestCase):
    def _payload(self):
        return {
            "plan_sha256": "a" * 64, "code_commit": "deadbeef",
            "split_manifest_sha256": "b" * 64,
            "primary_metric": "donor-macro mean measured log2fc",
            "summary": {m: {"mean_measured_log2fc_of_picks": -1.0 - i * 0.01}
                        for i, m in enumerate(cp.METHODS)},
            "oracle_mean_of_3": -2.0, "random_pick_mean_of_3": -0.5,
            "contrasts": {"expression_vs_dose_median":
                          {"estimate": -0.2, "interval_95": [-0.4, -0.05], "below_zero": True}},
            "success": {"cell_profile_helps": True, "representations_passing": ["expression"]},
        }

    def test_save_and_fresh_verify(self):
        with tempfile.TemporaryDirectory() as tmp:
            cp_dir = Path(tmp) / "cp"
            cp.save_checkpoint(self._payload(), checkpoint_dir=cp_dir)
            summary = cp.verify_checkpoint_fresh(cp_dir)
            expected = -1.0 - cp.METHODS.index("expression") * 0.01
            self.assertAlmostEqual(summary["expression"], expected)

    def test_tamper_detected(self):
        with tempfile.TemporaryDirectory() as tmp:
            cp_dir = Path(tmp) / "cp"
            cp.save_checkpoint(self._payload(), checkpoint_dir=cp_dir)
            decision = cp_dir / "decision.json"
            body = json.loads(decision.read_text())
            body["summary_donor_macro"]["expression"] = 999.0
            decision.write_text(json.dumps(body, sort_keys=True, indent=2))
            with self.assertRaises(ValueError):
                cp.load_checkpoint(cp_dir)

    def test_write_once(self):
        with tempfile.TemporaryDirectory() as tmp:
            cp_dir = Path(tmp) / "cp"
            cp.save_checkpoint(self._payload(), checkpoint_dir=cp_dir)
            with self.assertRaises(FileExistsError):
                cp.save_checkpoint(self._payload(), checkpoint_dir=cp_dir)


if __name__ == "__main__":
    unittest.main()
