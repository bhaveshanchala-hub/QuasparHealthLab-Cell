"""Checks for cell-state task 1 (src/cell_state.py, src/tahoe_release.py) on synthetic data only.

Nothing is downloaded. The checks show that the selection follows the plan;
that a cell's S and G2/M scores, its phase and the marker-entry removal follow
Seurat's rule; that control genes come from equal-size expression bins and are
reproducible; that cell identifiers round-trip and duplicates are dropped; that
a held-out prediction never uses its own plate or its own cell line; that the
bootstrap weights a condition by its treatment's and its line's draw counts;
that the decision follows the interval; that fewer cells per condition is a
hypergeometric draw from the real counts; and that partial row-group reads
return exactly the rows a full read returns.
"""

import io
import json
import math
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import cell_state as cs  # noqa: E402
import tahoe_release as tr  # noqa: E402

PLAN = cs.load_plan()


def list_arrays(cells):
    """cells: list of {token: count}; adds the marker entry first, as the release does."""
    genes = [[cs.MARKER_TOKEN] + list(c) for c in cells]
    expr = [[-2.0] + [float(v) for v in c.values()] for c in cells]
    return pa.array(genes, pa.list_(pa.int64())), pa.array(expr, pa.list_(pa.float32()))


class Plan(unittest.TestCase):
    def test_plan_fixes_signature_rule_coverage_metric_and_decision(self):
        sig = PLAN["state"]["signature"]
        self.assertEqual((len(sig["s_genes"]), len(sig["g2m_genes"])), (43, 54))
        self.assertEqual(len(set(sig["s_genes"]) | set(sig["g2m_genes"])), 97)
        self.assertIn("100 profiled cells", PLAN["eligibility"]["minimum_cells"])
        self.assertIn("at least 5", PLAN["eligibility"]["minimum_training_conditions"])
        self.assertEqual((PLAN["primary"]["uncertainty"]["draws"], PLAN["primary"]["uncertainty"]["seed"]),
                         (2000, cs.SEED))
        self.assertIn("below 0", PLAN["primary"]["decision"]["helps"])
        self.assertEqual(PLAN["data"]["revision"], tr.REVISION)
        self.assertIn("Not downloaded or opened", PLAN["frozen_test"]["reserved_study"])
        self.assertIn("post-treatment expression", PLAN["inputs_and_outcomes"]["outcome_side_only"])


class Selection(unittest.TestCase):
    def samples(self):
        s = {}
        k = 0
        for p in (1, 2, 6, 13, 14):
            for d, c in (("DMSO_TF", 0.0), ("DMSO_TF", 0.0), (f"X{p}", 5.0), ("Shared", 0.5)):
                k += 1
                s[f"smp_{k}"] = {"sample": f"smp_{k}", "plate": f"plate{p}", "drug": d, "dose_uM": c,
                                 "vehicle": d == "DMSO_TF"}
        s["smp_99"] = {"sample": "smp_99", "plate": "plate2", "drug": "Other", "dose_uM": 0.5, "vehicle": False}
        return s

    def test_complete_plates_partner_wells_and_their_vehicles(self):
        s = self.samples()
        chosen = cs.select_wells(s)
        by_plate = Counter(s[n]["plate"] for n in chosen)
        self.assertEqual(by_plate["plate6"], 4)
        self.assertEqual(by_plate["plate14"], 4)
        self.assertEqual(by_plate["plate13"], 4)
        # plate1 and plate2: the treatment shared with plate13, plus both vehicle wells; X1, X2, Other are not
        self.assertEqual(by_plate["plate1"], 3)
        self.assertEqual(by_plate["plate2"], 3)
        self.assertNotIn("smp_99", chosen)
        self.assertEqual(Counter(chosen.values())["vehicle"], 10)


class Scoring(unittest.TestCase):
    def setUp(self):
        self.sig = {"S": [10, 11], "G2M": [20, 21]}
        self.ctl = {"S": [30, 31], "G2M": [40]}
        self.scorer = cs.Scorer(self.sig, self.ctl, vocab=100)

    def test_scores_follow_lognormalize_and_module_score(self):
        cells = [{10: 3, 11: 1, 30: 1, 20: 1, 99: 15}, {20: 6, 21: 2, 40: 1, 99: 11}, {99: 10}]
        genes, expr = list_arrays(cells)
        out = self.scorer.score(genes, expr)
        for i, c in enumerate(cells):
            total = sum(c.values())
            x = {t: math.log1p(1e4 * v / total) for t, v in c.items()}
            mean = lambda toks: sum(x.get(t, 0.0) for t in toks) / len(toks)  # noqa: E731
            self.assertAlmostEqual(out["s_score"][i], mean([10, 11]) - mean([30, 31]), places=5)
            self.assertAlmostEqual(out["g2m_score"][i], mean([20, 21]) - mean([40]), places=5)
            self.assertEqual(out["total"][i], total)
            self.assertEqual(out["n_genes"][i], len(c))
        self.assertEqual(out["phase"].tolist()[:2], [1, 2])     # S wins in cell 0, G2M in cell 1
        self.assertEqual(out["phase"][2], 3)                     # both scores 0: equal, Undecided

    def test_both_negative_is_g1_and_a_missing_marker_is_refused(self):
        genes, expr = list_arrays([{30: 5, 31: 5, 40: 5, 99: 1}])
        self.assertEqual(self.scorer.score(genes, expr)["phase"].tolist(), [0])
        bad_g = pa.array([[10, 11]], pa.list_(pa.int64()))
        bad_e = pa.array([[1.0, 1.0]], pa.list_(pa.float32()))
        with self.assertRaises(ValueError):
            self.scorer.score(bad_g, bad_e)

    def test_control_genes_come_from_equal_bins_and_are_reproducible(self):
        universe = np.arange(3, 3 + 240, dtype=np.int64)
        mean_x = np.zeros(400)
        mean_x[universe] = np.linspace(0, 5, len(universe))
        sig = {"S": [100, 200], "G2M": [150]}
        a, settings = cs.control_genes(mean_x, universe, sig, seed=5, nbin=24, ctrl=4)
        b, _ = cs.control_genes(mean_x, universe, sig, seed=5, nbin=24, ctrl=4)
        self.assertEqual(a, b)
        rank = {t: i for i, t in enumerate(universe.tolist())}
        bin_of = lambda t: (rank[t] * 24) // len(universe)  # noqa: E731
        for name in ("S", "G2M"):
            allowed = {bin_of(t) for t in sig[name]}
            self.assertTrue(all(bin_of(t) in allowed for t in a[name]))
        self.assertLessEqual(len(a["S"]), 8)
        self.assertEqual(settings["bins"], 24)


class Identifiers(unittest.TestCase):
    def test_barcode_round_trip_and_refusal(self):
        codes = ["01_001_052-lib_1105", "96_384_007-lib_0042", "96_384_007-lib_042", "05_010_020-lib_999"]
        got = cs.barcode_codes(pa.array(codes))
        self.assertEqual([cs.barcode_text(c) for c in got], codes)
        self.assertEqual(len(set(got.tolist())), 4)        # 'lib_042' and 'lib_0042' stay distinct
        for bad in ("01_001_052-lib_11", "01_001_052-lib_12345", "1_001_052-lib_1105"):
            with self.assertRaises(ValueError):
                cs.barcode_codes(pa.array([bad]))

    def test_stream_stops_at_first_failure(self):
        calls = []

        def boom(path, table):
            calls.append(path)
            raise ValueError("bad file")
        footers = {f"f{i}": {"groups": []} for i in range(50)}
        with self.assertRaises(ValueError):
            cs.stream_files({p: [] for p in footers}, footers, {"s"}, boom, http=object(), workers=2,
                            log=lambda *a: None)
        self.assertLess(len(calls), 50)

    def test_aggregate_drops_duplicate_cells(self):
        samples = {"s1": {"sample": "s1", "plate": "plate1", "drug": "D", "dose_uM": 1.0, "vehicle": False}}
        cells = pa.table({"cell": [5, 5, 6], "sample": ["s1"] * 3, "cell_line": ["L"] * 3,
                          "s_score": np.array([0.2, 0.2, -0.1], np.float32),
                          "g2m_score": np.array([0.1, 0.1, -0.2], np.float32),
                          "phase": np.array([1, 1, 0], np.int8)})
        rows, counts = cs.aggregate(cells, samples)
        self.assertEqual(counts["duplicates_removed"], 1)
        self.assertEqual((rows[0]["n"], rows[0]["S"], rows[0]["G1"]), (2, 1, 1))
        self.assertEqual(sum(rows[0]["hist_s"]), 2)

    def test_aggregate_matches_a_plain_count_in_sorted_order(self):
        rng = np.random.default_rng(5)
        names = ["s10", "s2", "s1", "vehicle_b"]
        samples = {n: {"sample": n, "plate": "plate1", "drug": "D", "dose_uM": 1.0, "vehicle": n.startswith("v")}
                   for n in names}
        n = 3000
        cell = rng.integers(0, 2500, n)                       # many repeated cell IDs
        smp = rng.choice(names, n)
        line = rng.choice(["CVCL_B", "CVCL_A", "CVCL_C"], n)
        # a repeated ID always carries the same well and line, as in the release
        first_of = {}
        for i, c in enumerate(cell):
            first_of.setdefault(c, i)
        smp = np.array([smp[first_of[c]] for c in cell])
        line = np.array([line[first_of[c]] for c in cell])
        phase = rng.integers(0, 4, n).astype(np.int8)
        phase = np.array([phase[first_of[c]] for c in cell], np.int8)
        score = rng.normal(0, 0.3, n).astype(np.float32)
        cells = pa.table({"cell": cell, "sample": pa.array(smp).dictionary_encode(),
                          "cell_line": pa.array(line).dictionary_encode(), "s_score": score, "g2m_score": score,
                          "phase": phase})
        rows, counts = cs.aggregate(cells, samples)
        seen, want = set(), {}
        for c, sm, ln, ph in zip(cell, smp, line, phase):
            if c in seen:
                continue
            seen.add(c)
            want.setdefault((sm, ln), [0, 0, 0, 0])[ph] += 1
        self.assertEqual([(r["sample"], r["cell_line"]) for r in rows], sorted(want))
        for r in rows:
            self.assertEqual([r["G1"], r["S"], r["G2M"], r["Undecided"]], want[(r["sample"], r["cell_line"])])
        self.assertEqual(counts["unique_profiles"], len(seen))
        self.assertEqual(counts["duplicates_removed"], n - len(seen))

    def test_phase_agreement_compares_with_the_provider_column(self):
        import pyarrow.parquet as pq
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            barcodes = ["01_001_001-lib_0001", "01_001_002-lib_0001", "01_001_003-lib_042", "01_001_004-lib_0001"]
            pq.write_table(pa.table({"sample": ["s1", "s1", "s1", "s2"], "BARCODE_SUB_LIB_ID": barcodes,
                                     "phase": ["G1", "S", "G2M", "S"], "pass_filter": ["full"] * 4}),
                           tmp / "obs_metadata.parquet")
            (tmp / "cells").mkdir()
            codes = np.asarray(cs.barcode_codes(pa.array(barcodes[:3])))
            pq.write_table(pa.table({"cell": codes, "sample": ["s1"] * 3, "phase": np.array([0, 2, 2], np.int8)}),
                           tmp / "cells" / "part-0.parquet")
            saved = cs.tr.META_DIR
            cs.tr.META_DIR = tmp
            try:
                out = cs.phase_agreement(tmp / "cells")
            finally:
                cs.tr.META_DIR = saved
        self.assertEqual((out["profiles_compared"], out["not_found_in_obs"]), (3, 0))
        self.assertAlmostEqual(out["same_phase"], 2 / 3)          # G1 = G1, S != G2M, G2M = G2M
        self.assertAlmostEqual(out["same_cycling_call"], 1.0)


class HeldOut(unittest.TestCase):
    def test_prediction_never_uses_its_plate_or_its_line(self):
        rows = cs.synthetic_rows("composition", seed=3, plates=3, treatments=6, lines=8)
        C = cs.Conditions(rows)
        base, _ = C.baselines()
        preds, ntrain = cs.predict(C, C.delta, base)
        for i in range(0, len(C.delta), 7):
            pool = (C.t == C.t[i]) & (C.p != C.p[i]) & (C.l != C.l[i])
            if pool.sum() >= cs.MIN_TRAIN:
                self.assertAlmostEqual(preds["M1_drug_dose"][i], C.delta[pool].mean(), places=9)
                b = base[C.p[i], C.l[pool]]
                r = (b * C.delta[pool]).sum() / (b * b).sum()
                self.assertAlmostEqual(preds["M2_drug_dose_composition"][i], r * base[C.p[i], C.l[i]], places=9)
                self.assertEqual(ntrain[i], pool.sum())
            self.assertEqual(preds["M0_no_change"][i], 0.0)
        # changing the held-out plate's own measurements leaves its predictions unchanged
        bumped = C.delta.copy()
        bumped[C.p == 0] += 50
        again, _ = cs.predict(C, bumped, base)
        same = C.p == 0
        np.testing.assert_allclose(again["M1_drug_dose"][same], preds["M1_drug_dose"][same])

    def test_baseline_excludes_the_held_out_plate(self):
        rows = cs.synthetic_rows("none", seed=4, plates=3, treatments=3, lines=4)
        C = cs.Conditions(rows)
        b, n = C.baselines()
        for p in range(len(C.plates)):
            other = [q for q in range(len(C.plates)) if q != p]
            np.testing.assert_allclose(b[p], C.veh_k[other].sum(0) / C.veh_n[other].sum(0))

    def test_too_few_training_conditions_is_not_covered(self):
        rows = cs.synthetic_rows("none", seed=5, plates=2, treatments=2, lines=4)
        C = cs.Conditions(rows)
        base, _ = C.baselines()
        preds, ntrain = cs.predict(C, C.delta, base)
        self.assertTrue(np.all(ntrain <= 3))
        self.assertTrue(np.all(np.isnan(preds["M1_drug_dose"])))


class Decision(unittest.TestCase):
    def test_composition_helps_additive_does_not_and_too_few_is_insufficient(self):
        helps = cs.analyze(cs.synthetic_rows("composition", seed=1), PLAN, n_boot=200, log=None,
                           scale=False, controls=False)["primary"]
        self.assertEqual(helps["decision"], "baseline composition helps")
        add = cs.analyze(cs.synthetic_rows("additive", seed=1), PLAN, n_boot=200, log=None,
                         scale=False, controls=False)["primary"]
        self.assertNotEqual(add["decision"], "baseline composition helps")
        few = cs.analyze(cs.synthetic_rows("composition", seed=1, treatments=10, lines=12), PLAN, n_boot=100,
                         log=None, scale=False, controls=False)["primary"]
        self.assertEqual(few["decision"], "insufficient evidence")

    def test_bootstrap_weights_treatment_and_line_draws(self):
        t = np.array([0, 0, 1, 1])
        l = np.array([0, 1, 0, 1])
        e = np.array([1.0, 3.0, 5.0, 7.0])
        boot = cs.Boot(t, l, 2, 2, draws=1, seed=0)
        boot.wt = np.array([[2, 0]])
        boot.wl = np.array([[0, 2]])
        self.assertAlmostEqual(boot.draws(e)[0], 3.0)           # treatment 0 only, line 1 only
        self.assertAlmostEqual(boot.point(e), (2.0 + 6.0) / 2)

    def test_scale_and_controls_run_and_full_cells_equal_the_primary(self):
        r = cs.analyze(cs.synthetic_rows("composition", seed=2, plates=3, treatments=30, lines=20), PLAN,
                       n_boot=50, log=None)
        full = [x for x in r["scale"]["cells_per_condition"] if x["cells_per_condition"] == "all"][0]
        self.assertAlmostEqual(full["M1"]["mean"], r["primary"]["M1_drug_dose"]["value"], places=9)
        k10 = r["scale"]["cells_per_condition"][0]
        self.assertGreater(k10["M1"]["mean"], full["M1"]["mean"])
        lines_all = [x for x in r["scale"]["independent_conditions"] if x["training_lines"] == "all"][0]
        self.assertAlmostEqual(lines_all["M1"]["mean"], r["primary"]["M1_drug_dose"]["value"], places=9)
        self.assertLess(r["controls"]["planted"]["M2_minus_M1"]["value"], 0)
        self.assertIn("permuted_baseline", r["controls"])

    def test_resampling_draws_from_the_real_counts(self):
        rows = cs.synthetic_rows("none", seed=6, plates=2, treatments=6, lines=6)
        C = cs.Conditions(rows)
        rng = np.random.default_rng(0)
        d, vn, vk, used = cs.resample_training(C, 10 ** 9, rng)
        np.testing.assert_allclose(d, C.delta)                   # k above every count keeps all cells
        d, vn, vk, used = cs.resample_training(C, 10, rng)
        self.assertEqual(used, 10 * len(C.delta))
        self.assertTrue(np.all(vk <= vn))


class PartialReads(unittest.TestCase):
    def test_row_groups_by_sample_range_and_sparse_reads_match_a_full_read(self):
        n = 3000
        samples = [f"smp_{1000 + i // 400}" for i in range(n)]
        table = pa.table({
            "genes": pa.array([[1, 5 + i % 7] for i in range(n)], pa.list_(pa.int64())),
            "expressions": pa.array([[-2.0, 1.0 + i % 3] for i in range(n)], pa.list_(pa.float32())),
            "drug": ["x"] * n, "sample": samples,
            "BARCODE_SUB_LIB_ID": [f"01_{i % 1000:03d}_{i // 1000:03d}-lib_0001" for i in range(n)],
            "cell_line_id": ["CVCL_0001"] * n, "plate": ["plate6"] * n})
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "f.parquet"
            pq.write_table(table, path, row_group_size=500)
            data = path.read_bytes()

            class FakeHttp:
                calls = 0

                def get(self, p, start=None, end=None):
                    FakeHttp.calls += 1
                    return data if start is None else data[start:end]

            footer = tr.parse_footer(data[-262144:], len(data))
            self.assertEqual(footer["rows"], n)
            reads = tr.plan_reads({"f": footer}, {"smp_1003"})
            self.assertEqual(reads["f"], [2, 3])                 # rows 1200-1599 live in groups 2 and 3
            got = tr.read_groups(FakeHttp(), "f", footer, reads["f"])
            want = pq.ParquetFile(path).read_row_groups([2, 3], columns=list(tr.NEEDED_COLUMNS))
            self.assertTrue(got.equals(want))


class ObsCheck(unittest.TestCase):
    def test_streamed_counts_must_equal_obs(self):
        rows = [{"sample": "s1", "cell_line": "A", "n": 10}, {"sample": "s1", "cell_line": "B", "n": 4}]
        self.assertEqual(cs.verify_against_obs(rows, {"s1": {"A": 10, "B": 4}})["mismatched"], 0)
        bad = cs.verify_against_obs(rows, {"s1": {"A": 10, "B": 5, "C": 2}})
        self.assertEqual((bad["mismatched"], bad["missing"]), (1, 1))


class Addendum(unittest.TestCase):
    """Addendum 1: footprint, control overlap, disjoint-control sensitivity, reconciliation, example labels."""

    @classmethod
    def setUpClass(cls):
        cls.plan = cs.load_plan()
        cls.rows = cs.synthetic_rows("composition", seed=2, plates=4, treatments=12, lines=12)
        for r in cls.rows:
            r["hist_s"] = r["hist_g2m"] = [0] * (len(cs.HIST_EDGES) - 1)
        cls.res = cs.analyze(cls.rows, cls.plan, n_boot=60, log=None, scale=True, controls=True)

    def test_footprint_matches_predict_and_never_trains_on_the_target_line(self):
        P = self.res["_predictions"]
        cov = P["covered"]
        self.assertTrue(cov.any())
        self.assertTrue(np.array_equal(P["footprint"]["conditions"][cov], P["ntrain"][cov]))
        self.assertFalse(P["footprint"]["target_line_conditions"][cov].any())
        self.assertTrue((P["footprint"]["plates"][cov] >= 1).all())
        self.assertIn("parallel vehicle controls", self.res["prediction_time_inputs"]["M2_drug_dose_composition"])

    def test_overlap_audit_finds_shared_wells_only_in_training(self):
        co = self.res["control_overlap"]
        self.assertEqual(co["held_out_targets"]["shared_vehicle_wells"], 0)
        tc = co["training_conditions"]
        self.assertGreater(tc["training_uses"], 0)
        self.assertEqual(tc["uses_with_shared_wells"], tc["training_uses"])
        share = tc["share_of_baseline_profiles_from_the_conditions_own_reference_wells"]
        self.assertTrue(0 < share["min"] <= share["mean"] <= share["max"] < 1)

    def test_disjoint_controls_use_no_well_twice_and_score_all_models_on_one_set(self):
        sens = self.res["disjoint_control_sensitivity"]
        self.assertIn("not the registered primary", sens["label"])
        self.assertEqual(len(sens["assignments"]), 2)
        for a in sens["assignments"]:
            self.assertEqual(a["wells_in_both_roles"], 0)
            self.assertEqual(a["predictor_wells_n"], 4)          # one of the two vehicle wells on each of 4 plates
            self.assertEqual(a["reference_wells_n"], 4)
            self.assertGreater(a["covered_conditions"], 0)
            for m in cs.MODELS:
                self.assertIsNotNone(a[m]["value"])

    def test_benchmark_reports_every_model_against_both_baselines(self):
        p = self.res["primary"]
        for key in ("M2_drug_dose_composition_minus_M1_drug_dose", "M1_drug_dose_minus_M0_no_change",
                    "M2_drug_dose_composition_minus_M0_no_change", "M2b_slope_minus_M0_no_change"):
            self.assertIsNotNone(p[key]["interval_95"])
        st = self.res["benchmark_statement"]
        self.assertIn(st["strongest_baseline"], (cs.NULL, cs.COMPARATOR))
        self.assertIn("strongest baseline", st["reading"])
        for row in self.res["scale"]["cells_per_condition"] + self.res["scale"]["independent_conditions"]:
            self.assertIsNotNone(row["M0"])

    def test_reconciliation_adds_up(self):
        n_all = sum(r["n"] for r in self.rows)
        stream = {"profiles_streamed": n_all + 7, "duplicates_removed": 7, "unique_profiles": n_all}
        profiles, rec = cs.profile_counts(self.rows, self.res, stream, n_all, {"mismatched": 0, "missing": 0})
        self.assertEqual(rec["selected"]["profiles"], n_all)
        self.assertEqual(rec["streamed"]["profiles"] - rec["unique_processed"]["duplicates_removed"],
                         rec["unique_processed"]["profiles"])
        a, u, h = rec["analyzed"], rec["used_for_training"], rec["held_out"]
        self.assertEqual(a["profiles"], profiles["analyzed"])
        self.assertEqual(rec["excluded_from_analysis"]["profiles"], n_all - a["profiles"])
        for b in (a, u, h):
            self.assertEqual(b["profiles"], b["treated_profiles"] + b["vehicle_profiles"])
            self.assertLessEqual(b["compounds"], b["drug_dose_treatments"])
        self.assertLessEqual(h["treated_profiles"], a["treated_profiles"])
        self.assertLessEqual(u["treated_wells"], a["treated_wells"])
        self.assertEqual(h["conditions_well_by_line"], int(self.res["_predictions"]["covered"].sum()))

    def test_example_carries_errors_counts_and_training_labels_and_the_write_up_renders(self):
        saved = cs.EXAMPLE
        cs.EXAMPLE = {"drug": "D00", "dose_uM": 0.5, "cell_line": "L03", "cell_name": "line three",
                      "wells": {"plate1": "t0_0", "plate2": "t0_1"}}
        try:
            preds = cs.prediction_records(self.res)
            ex = cs.example_from_predictions(self.rows, preds)
        finally:
            cs.EXAMPLE = saved
        self.assertEqual(len(ex["experiments"]), 2)
        for e in ex["experiments"]:
            h = e["held_out_prediction"]
            self.assertEqual(len(e["vehicle_wells"]), 2)
            self.assertGreater(e["treated"]["n"], 0)
            if h[cs.PRIMARY] is not None:
                self.assertAlmostEqual(e["absolute_error_pp"][cs.PRIMARY], abs(h[cs.PRIMARY] - h["measured_delta_pp"]))
            self.assertFalse(h["target_line_in_training"])
            self.assertIn("not in training", e["training_status"]["condition"])
        n_all = sum(r["n"] for r in self.rows)
        profiles, rec = cs.profile_counts(self.rows, self.res, {"profiles_streamed": n_all, "duplicates_removed": 0,
                                                                 "unique_profiles": n_all}, n_all,
                                          {"mismatched": 0, "missing": 0})
        out = cs._json_safe(dict(profiles=profiles, profile_reconciliation=rec, **cs._strip(self.res),
                                 phase_agreement_with_provider={"same_phase": 0.9, "same_cycling_call": 0.95,
                                                                "profiles_compared": 10},
                                 frozen_checkpoint={"path": "x", "sha256": "0" * 64}, example=ex))
        md = cs.markdown(out, self.plan)
        for heading in ("## Profile reconciliation", "minus no change (M0)", "## Inputs at prediction time",
                        "parallel vehicle controls", "not the registered primary", "## Example"):
            self.assertIn(heading, md)


if __name__ == "__main__":
    unittest.main(verbosity=1)
