"""reporter-check-1 on synthetic data only: matching, exclusions, the unchanged rule, scoring and the freeze."""
import gzip
import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import blind_compare as bc  # noqa: E402
import reporter_check as rc  # noqa: E402


def toy_matrix():
    """Six genes: S, G2M, their two controls and two others. Cells: S-high, G2M-high, flat, equal, empty."""
    genes = ["ENSG01", "ENSG02", "ENSG03", "ENSG04", "ENSG05", "ENSG06"]
    rule = {"S": ["ENSG01"], "G2M": ["ENSG02"], "S_control": ["ENSG03"], "G2M_control": ["ENSG04"]}
    values = np.array([[50, 1, 5, 5, 20, 20],      # S
                       [1, 50, 5, 5, 20, 20],      # G2M
                       [1, 1, 20, 20, 30, 30],     # both below their controls: G1
                       [30, 30, 5, 5, 10, 10],     # equal and positive: undecided
                       [0, 0, 0, 0, 0, 0]], dtype=float)
    return genes, rule, values


class Matching(unittest.TestCase):
    def test_exclusions_apply_in_order_and_ids_match_exactly(self):
        rna = ["A1_355", "A2_355", "A3_355", "A4_355", "A5_355", "A6_355", "a7_355", "A01_356", "B1_357"]
        geo = {"A1_355": "G1", "A2_355": "S-ph", "A3_355": "NotAssigned", "A4_355": "G2M", "A5_355": "NotAssigned",
               "A6_355": "G2M", "a7_355": "G1", "A01_356": "G1", "C1_357": "G1"}
        fucci = {"A1_355": "G1", "A2_355": "S-ph", "A3_355": "N/A", "A4_355": "G1", "A6_355": "G2M",
                 "a7_355": "G1", "A01_356": "G1"}
        detected = np.array([900, 900, 900, 900, 900, 100, 900, 900, 900])
        total = np.array([1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0])
        kept, counts, dropped = rc.match_cells(rna, geo, fucci, detected, total)
        self.assertEqual(kept, {"A1_355": "G1"})
        self.assertEqual(dropped["B1_357"], "no_geo_record")       # RNA without a GEO record
        self.assertEqual(dropped["C1_357"], "no_geo_record")       # GEO record without RNA
        self.assertEqual(dropped["a7_355"], "bad_cell_id")         # case matters
        self.assertEqual(dropped["A01_356"], "bad_cell_id")        # zero padding is not the id
        self.assertEqual(dropped["A5_355"], "no_fluorescence")
        self.assertEqual(dropped["A3_355"], "not_gated")
        self.assertEqual(dropped["A4_355"], "labels_disagree")
        self.assertEqual(dropped["A2_355"], "no_counts")
        self.assertEqual(dropped["A6_355"], "few_genes")
        self.assertEqual(sum(counts.values()), len(dropped))
        self.assertEqual(list(counts), list(rc.EXCLUSIONS))

    def test_a_duplicated_cell_id_stops_the_run(self):
        with self.assertRaises(SystemExit):
            rc.match_cells(["A1_355", "A1_355"], {"A1_355": "G1"}, {"A1_355": "G1"})

    def test_readers(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            (d / "s.txt").write_text(
                "^SAMPLE = GSM1\n!Sample_title = Single U2OS cell A1_355\n"
                "!Sample_characteristics_ch1 = cell cycle phase: G2M\n!Sample_characteristics_ch1 = cell line: U2OS\n"
                "^SAMPLE = GSM2\n!Sample_title = Single U2OS cell P24_357\n"
                "!Sample_characteristics_ch1 = cell cycle phase: NotAssigned\n")
            self.assertEqual(rc.read_geo_labels(d / "s.txt"), {"A1_355": "G2M", "P24_357": "NotAssigned"})
            with gzip.open(d / "f.csv.gz", "wt") as f:
                f.write("cell,phase_by_facs_gating,raw_green530\nA1_355,G2M,5.0\nB2_356,N/A,1.0\n")
            self.assertEqual(rc.read_fucci(d / "f.csv.gz"), {"A1_355": "G2M", "B2_356": "N/A"})
            with gzip.open(d / "c.csv.gz", "wt") as f:
                f.write(",ENSG01,ENSG02\nA1_355,1.5,0\nB2_356,0,3\n")
            self.assertEqual(rc.read_ids(d / "c.csv.gz"), (["ENSG01", "ENSG02"], ["A1_355", "B2_356"]))
            genes, cells, values = rc.read_matrix(d / "c.csv.gz")
            self.assertEqual(values.tolist(), [[1.5, 0.0], [0.0, 3.0]])
            self.assertEqual(rc.labels_digest({"b": "G1", "a": "S-ph"}), rc.labels_digest({"a": "S-ph", "b": "G1"}))


class Rule(unittest.TestCase):
    def test_gene_sets_need_exactly_one_column(self):
        genes = ["ENSG01", "ENSG02", "ENSG02", "ENSG03.4", "ENSG09"]
        rule = {"S": ["ENSG01", "ENSG07"], "G2M": ["ENSG02"], "S_control": ["ENSG03"], "G2M_control": ["ENSG09"]}
        sets, coverage = rc.gene_sets(genes, rule)
        self.assertEqual(sets["S"].tolist(), [0])
        self.assertEqual(sets["G2M"].tolist(), [])                 # two columns: not used
        self.assertEqual(sets["S_control"].tolist(), [3])          # a version suffix is ignored
        self.assertEqual(coverage, {"S": [1, 2], "G2M": [0, 1], "S_control": [1, 1], "G2M_control": [1, 1]})

    def test_calls_are_the_unchanged_rule(self):
        genes, rule, values = toy_matrix()
        sets, _ = rc.gene_sets(genes, rule)
        phase, s, g2m, total, detected = rc.call_cells(values, sets)
        self.assertEqual(phase.tolist(), [1, 2, 0, 3, 3])
        c, g = np.nonzero(values)
        theirs, _ = bc.cell_phases(g, c, values[c, g], len(values), sets)
        self.assertEqual(phase.tolist(), theirs.tolist())          # the function used at the MIX-Seq reveal
        x = np.log1p(1e4 * values[0] / values[0].sum())
        self.assertAlmostEqual(s[0], x[0] - x[2])
        self.assertAlmostEqual(g2m[0], x[1] - x[3])
        self.assertEqual(detected.tolist(), [6, 6, 6, 6, 0])
        self.assertEqual(total[4], 0)

    def test_the_rule_ignores_library_size(self):
        genes, rule, values = toy_matrix()
        sets, _ = rc.gene_sets(genes, rule)
        a = rc.call_cells(values[:4], sets)
        b = rc.call_cells(values[:4] * 7.5, sets)
        self.assertEqual(a[0].tolist(), b[0].tolist())
        np.testing.assert_allclose(a[1], b[1])


class Scoring(unittest.TestCase):
    def setUp(self):
        # reporter gate, QHL phase code
        pairs = ([("G1", 0)] * 6 + [("G1", 1)] * 2 + [("G1", 3)] * 2 +          # 10 G1: 8 not cycling by QHL
                 [("S-ph", 1)] * 3 + [("S-ph", 0)] * 2 +                        # 5 S-ph: 3 called
                 [("G2M", 2)] * 4 + [("G2M", 1)] * 1 + [("G2M", 3)] * 1)        # 6 G2M: 5 called, 1 undecided
        self.reporter = [r for r, _ in pairs]
        self.phase = np.array([p for _, p in pairs])

    def test_sensitivity_specificity_and_confusion(self):
        s = rc.summarize(self.reporter, self.phase)
        self.assertEqual((s["sensitivity"]["count"], s["sensitivity"]["of"]), (8, 11))
        self.assertEqual((s["specificity"]["count"], s["specificity"]["of"]), (8, 10))   # undecided is not cycling
        self.assertEqual((s["when_qhl_calls_s_g2m_reporter_agrees"]["count"],
                          s["when_qhl_calls_s_g2m_reporter_agrees"]["of"]), (8, 10))
        self.assertEqual(s["confusion"]["G1"], {"G1": 6, "S": 2, "G2M": 0, "Undecided": 2})
        self.assertEqual(s["confusion"]["S-ph"], {"G1": 2, "S": 3, "G2M": 0, "Undecided": 0})
        self.assertEqual(s["confusion"]["G2M"], {"G1": 0, "S": 1, "G2M": 4, "Undecided": 1})
        self.assertAlmostEqual(s["qhl_s_g2m_fraction"], round(10 / 21, 4))
        self.assertAlmostEqual(s["reporter_s_g2m_fraction"], round(11 / 21, 4))
        self.assertAlmostEqual(s["difference_pp"], round(100 * (10 - 11) / 21, 2))
        lo, hi = s["sensitivity"]["ci95"]
        self.assertTrue(lo < 8 / 11 < hi)

    def test_plate_rows_compare_the_same_cells(self):
        cells = [f"A{i + 1}_355" for i in range(10)] + [f"B{i + 1}_356" for i in range(11)]
        rows = rc.plate_rows(cells, self.reporter, self.phase, draws=200)
        self.assertEqual([r["plate"] for r in rows], ["355", "356"])
        self.assertEqual(rows[0]["cells"], 10)
        self.assertEqual(rows[0]["reporter_s_g2m_fraction"], 0.0)      # the ten G1 cells
        self.assertEqual(rows[0]["difference_pp"], 20.0)
        self.assertEqual(rows[1]["difference_pp"], round(100 * (8 - 11) / 11, 2))
        self.assertTrue(rows[1]["difference_ci95_pp"][0] <= rows[1]["difference_pp"] <= rows[1]["difference_ci95_pp"][1])
        self.assertEqual(rows, rc.plate_rows(cells, self.reporter, self.phase, draws=200))   # seeded

    def test_wilson_and_auroc(self):
        self.assertEqual(rc.wilson(0, 0), [None, None])
        lo, hi = rc.wilson(50, 100)
        self.assertAlmostEqual(lo, 0.4038, places=3)
        self.assertAlmostEqual(hi, 0.5962, places=3)
        self.assertEqual(rc.auroc([1, 2, 3, 4], [False, False, True, True]), 1.0)
        self.assertEqual(rc.auroc([4, 3, 2, 1], [False, False, True, True]), 0.0)
        self.assertEqual(rc.auroc([1, 1, 1, 1], [False, True, False, True]), 0.5)      # ties count half
        self.assertIsNone(rc.auroc([1, 2], [True, True]))

    def test_reading_guide(self):
        good = {"sensitivity": {"value": 0.9}, "specificity": {"value": 0.85}}
        weak = {"sensitivity": {"value": 0.95}, "specificity": {"value": 0.4}}
        near, far = [{"difference_pp": 4.0}], [{"difference_pp": 4.0}, {"difference_pp": -12.0}]
        auc = lambda v: {"auroc_larger_score_reporter_s_g2m_vs_g1": v}  # noqa: E731
        self.assertEqual(rc.reading(good, near, auc(0.95))["label"], "rule_agrees_with_reporter_here")
        self.assertEqual(rc.reading(good, far, auc(0.95))["label"], "scores_separate_but_the_threshold_misplaces_cells")
        self.assertEqual(rc.reading(weak, near, auc(0.93))["label"], "scores_separate_but_the_threshold_misplaces_cells")
        self.assertEqual(rc.reading(weak, near, auc(0.70))["label"], "scores_do_not_track_the_reporter_here")
        self.assertEqual(rc.reading(weak, near, auc(0.85))["label"], "partial")

    def test_end_to_end_on_a_synthetic_file(self):
        genes, rule, values = toy_matrix()
        cells = ["A1_355", "A2_355", "A3_355", "A4_355", "A5_355"]
        geo = dict(zip(cells, ["S-ph", "G2M", "G1", "G1", "G1"]))
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "c.csv.gz"
            with gzip.open(path, "wt") as f:
                f.write("," + ",".join(genes) + "\n")
                for c, row in zip(cells, values):
                    f.write(c + "," + ",".join(str(v) for v in row) + "\n")
            out, per_cell, dropped = rc.analyse(path, rule, geo, dict(geo), min_genes=3)
        self.assertEqual(out["matched"], 4)
        self.assertEqual(dropped, {"A5_355": "no_counts"})
        self.assertEqual(out["all_plates"]["sensitivity"]["value"], 1.0)
        self.assertEqual(out["all_plates"]["specificity"]["value"], 1.0)       # G1 and Undecided are not cycling
        self.assertEqual([r["qhl"] for r in per_cell], ["S", "G2M", "G1", "Undecided"])


class SharedLines(unittest.TestCase):
    def test_each_shared_line_counts_once(self):
        tahoe = {"ACH-1": 0.30, "ACH-2": 0.50, "ACH-3": 0.40, "ACH-9": 0.10}
        mixseq = {"ACH-1": {"1": (90, 100), "3": (70, 100)},       # mean of experiments 0.80
                  "ACH-2": {"10": (300, 500)},                     # 0.60; many cells, still one line
                  "ACH-3": {"1": (20, 50)},                        # 0.40
                  "ACH-7": {"1": (50, 50)}}                        # not in Tahoe
        out = rc.shared_lines(tahoe, mixseq, {"ACH-1": "ONE"}, draws=200)
        self.assertEqual(out["shared_lines"], 3)
        by = {r["depmap_model"]: r for r in out["lines"]}
        self.assertEqual(by["ACH-1"]["difference_pp"], 50.0)
        self.assertEqual(by["ACH-2"]["difference_pp"], 10.0)
        self.assertEqual(by["ACH-3"]["difference_pp"], 0.0)
        self.assertEqual(out["mean_difference_pp"]["value"], 20.0)             # (50 + 10 + 0) / 3, not cell weighted
        self.assertEqual(out["lines_with_a_large_difference"], 1)
        self.assertEqual(out["lines"][0]["name"], "ONE")                       # largest difference first
        self.assertEqual(out["lines_higher_in_mixseq"], 2)
        self.assertEqual(out["rank_correlation_across_lines"], rc.spearman([0.3, 0.5, 0.4], [0.8, 0.6, 0.4]))

    def test_spearman(self):
        self.assertEqual(rc.spearman([1, 2, 3, 4], [10, 20, 30, 40]), 1.0)
        self.assertEqual(rc.spearman([1, 2, 3, 4], [4, 3, 2, 1]), -1.0)
        self.assertIsNone(rc.spearman([1, 2], [1, 2]))


class Sealing(unittest.TestCase):
    def test_run_refuses_without_a_freeze_and_when_the_code_changed(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            keep = (rc.PLAN, rc.GENES, rc.FREEZE, rc.RESULT)
            rc.PLAN, rc.GENES, rc.FREEZE, rc.RESULT = d / "plan.json", d / "genes.json", d / "freeze.json", d / "r.json"
            try:
                with self.assertRaises((SystemExit, FileNotFoundError)):
                    rc.command_run(None)                                       # no freeze at all
                rc.PLAN.write_text("{}")
                rc.GENES.write_text("{}")
                rc.FREEZE.write_text(json.dumps({
                    "plan_sha256": bc.sha256_file(rc.PLAN), "rule_genes_sha256": bc.sha256_file(rc.GENES),
                    "scoring_code_sha256": {"src/reporter_check.py": "0" * 64}, "inputs_sha256": {}}))
                with self.assertRaisesRegex(SystemExit, "scoring code changed"):
                    rc.command_run(None)
                rc.PLAN.write_text('{"edited": true}')
                with self.assertRaisesRegex(SystemExit, "changed after the freeze"):
                    rc.command_run(None)
                rc.RESULT.write_text("{}")
                with self.assertRaisesRegex(SystemExit, "made once"):
                    rc.command_run(None)
            finally:
                rc.PLAN, rc.GENES, rc.FREEZE, rc.RESULT = keep


class Records(unittest.TestCase):
    def test_committed_records_name_each_other(self):
        if not rc.PLAN.exists():
            self.skipTest("not registered yet")
        plan = json.loads(rc.PLAN.read_text())
        self.assertEqual(plan["rule_genes_sha256"], bc.sha256_file(rc.GENES))
        rule = json.loads(rc.GENES.read_text())["sets"]
        self.assertEqual((len(rule["S"]), len(rule["G2M"])), (43, 54))
        self.assertEqual(list(plan["exclusions"]["rules"]), list(rc.EXCLUSIONS))
        self.assertIn("EXPLORATORY", plan["exploratory_shared_lines"]["label"])
        if not rc.FREEZE.exists():
            return
        freeze = json.loads(rc.FREEZE.read_text())
        self.assertEqual(freeze["plan_sha256"], bc.sha256_file(rc.PLAN))
        self.assertEqual(freeze["rule_genes_sha256"], bc.sha256_file(rc.GENES))
        for f, h in freeze["scoring_code_sha256"].items():
            self.assertEqual(bc.sha256_file(ROOT / f), h, f)                    # nothing changed after the freeze
        if rc.RESULT.exists():
            res = json.loads(rc.RESULT.read_text())
            self.assertEqual(res["freeze_sha256"], bc.sha256_file(rc.FREEZE))
            p = res["primary"]
            self.assertEqual(p["matched"] + p["excluded"], p["cells_in_file"])
            self.assertEqual(sum(sum(row.values()) for row in p["all_plates"]["confusion"].values()), p["matched"])
            self.assertEqual(sum(r["cells"] for r in p["by_plate"]), p["matched"])
            self.assertNotIn("_355", rc.RESULT.read_text())                     # aggregates only, no cell ids
        if rc.SHARED.exists():
            self.assertIn("EXPLORATORY", json.loads(rc.SHARED.read_text())["label"])


if __name__ == "__main__":
    unittest.main()
