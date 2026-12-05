"""Synthetic checks for blind-reveal-1 (src/blind_reveal.py). No Tahoe-100M or MIX-Seq expression is read; the
committed records are checked for internal consistency only."""

import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import blind_reveal as br  # noqa: E402
import cell_state as cs  # noqa: E402


def tiny_score():
    """A universe of 6 genes: 2 cycle (0, 1), 3 control (2, 3, 4), 1 other (5)."""
    return {"genes": ["S1", "G1", "K1", "K2", "K3", "OTHER"], "mixseq_symbols": ["S1", "G1", "K1", "K2", "K3", "OTHER"],
            "cycle_index": [0, 1], "control_index": [2, 3, 4]}


class GeneScore(unittest.TestCase):
    def test_universe_needs_one_tahoe_token_and_one_mixseq_row_with_2016_aliases_for_signature_genes(self):
        decoder = ["CENPU", "MCM2", "TOP2A", "DUP", "NOTOKEN", "CTRL1", "CTRL2", "PLAIN", "OLDNEW"]
        mixseq = ["MLF1IP", "MCM2", "TOP2A", "DUP", "dup", "NOTOKEN", "CTRL1", "CTRL2", "PLAIN", "OLDX"]
        tokens = {g: 1 for g in decoder}
        tokens["NOTOKEN"] = 2
        genes, mix, c, k, cov = br.gene_universe(
            decoder, mixseq, tokens, {"S": ["MCM2", "CENPU"], "G2M": ["TOP2A", "MISSING"]},
            {"MLF1IP": "CENPU", "OLDX": "OLDNEW"}, {"S": ["CTRL1", "MCM2"], "G2M": ["CTRL2", "ABSENT"]})
        self.assertEqual(genes, ["CENPU", "MCM2", "TOP2A", "CTRL1", "CTRL2", "PLAIN"])   # OLDNEW is no signature gene
        self.assertEqual(mix[0], "MLF1IP")
        self.assertEqual([genes[i] for i in c], ["CENPU", "MCM2", "TOP2A"])
        self.assertEqual([genes[i] for i in k], ["CTRL1", "CTRL2"])                    # MCM2 is a cycle gene
        self.assertEqual(cov["S"], [2, 2])
        self.assertEqual(cov["G2M"], [1, 2])
        self.assertEqual(cov["G2M_control"], [1, 2])

    def test_score_ignores_library_size_and_rises_with_cycle_expression(self):
        gs = tiny_score()
        v = np.array([5.0, 3.0, 10.0, 8.0, 6.0, 100.0])
        self.assertAlmostEqual(br.profile_score(v, gs), br.profile_score(7 * v, gs), places=12)
        up = v.copy()
        up[:2] *= 2
        self.assertGreater(br.profile_score(up, gs), br.profile_score(v, gs))
        x = np.log1p(br.LIBRARY_TOTAL * v / v.sum())
        self.assertAlmostEqual(br.profile_score(v, gs), x[:2].mean() - x[2:5].mean(), places=12)

    def test_decoder_profiles_map_to_the_universe_by_expm1(self):
        x = np.log1p(np.array([0.0, 4.0, 9.0]))
        self.assertTrue(np.allclose(br.to_universe(x, np.array([2, 1])), [9.0, 4.0]))


class FakeScorer:
    def __init__(self, phase):
        self.phase = phase

    def score(self, g_col, e_col):
        return {"phase": self.phase}


def tahoe_table(cells):
    """cells: [(sample, line, {token: count})] -> a table shaped like a Tahoe-100M batch."""
    import pyarrow as pa
    genes = [[cs.MARKER_TOKEN] + list(c[2]) for c in cells]
    expr = [[0.0] + list(map(float, c[2].values())) for c in cells]
    return pa.table({"genes": pa.array(genes, type=pa.list_(pa.int64())),
                     "expressions": pa.array(expr, type=pa.list_(pa.float32())),
                     "sample": [c[0] for c in cells], "cell_line_id": [c[1] for c in cells]})


class Reducer(unittest.TestCase):
    def test_parts_sum_to_the_direct_pseudobulk_per_well_line_and_half(self):
        import pyarrow.parquet as pq
        gs = tiny_score()
        token_u = np.full(100, -1, dtype=np.int64)
        for i, t in enumerate((11, 12, 13, 14, 15, 16)):
            token_u[t] = i
        keep, cyc, ctl = br.kept(gs)
        slot = np.full(6, -1, dtype=np.int64)
        slot[keep] = np.arange(len(keep))
        rng = np.random.default_rng(3)
        cells = []
        for i in range(40):
            s = "w1" if i < 25 else "v1"
            line = "L1" if i % 3 else ("L2" if i % 5 else "OUT")
            cells.append((s, line, {t: int(rng.integers(1, 6)) for t in (11, 12, 13, 14, 15, 16, 99)}))
        table = tahoe_table(cells)
        phase = rng.integers(0, 3, len([c for c in cells if c[1] != "OUT"]))
        reduce = br.make_reducer(token_u, slot, len(keep), ["L1", "L2"], FakeScorer(phase))
        with tempfile.TemporaryDirectory() as d:
            part = reduce(table)
            pq.write_table(part, Path(d) / "a.parquet")
            pq.write_table(reduce(table.slice(0, 0)), Path(d) / "b.parquet")
            groups = [(s, c, h) for s in ("w1", "v1") for c in ("L1", "L2") for h in (0, 1)]
            n, k, tot, counts = br.aggregate(d, groups, len(keep))
        kept_cells = [c for c in cells if c[1] != "OUT"]
        for gi, (s, line, h) in enumerate(groups):
            members = [j for j, c in enumerate(kept_cells) if c[0] == s and c[1] == line and j % 2 == h]
            self.assertEqual(n[gi], len(members))
            self.assertEqual(k[gi], sum(phase[j] in (1, 2) for j in members))
            self.assertEqual(tot[gi], sum(sum(v for t, v in kept_cells[j][2].items() if t != 99) for j in members))
            want = [sum(kept_cells[j][2][10 + 1 + keep[q]] for j in members) for q in range(len(keep))]
            self.assertTrue(np.allclose(counts[gi], want))
        with tempfile.TemporaryDirectory() as d:                # the in-memory totals give the same sums
            acc = br.Accumulator(groups, len(keep), Path(d) / "agg.npz")
            acc.add("file-a", part)
            acc.add("file-a", part)                             # a file is added once
            acc.add("file-b", None)
            acc.save()
            again = br.Accumulator(groups, len(keep), Path(d) / "agg.npz")
            self.assertEqual(again.done, {"file-a", "file-b"})
            for x, y in zip((again.cells, again.cycling, again.total, again.counts), (n, k, tot, counts)):
                self.assertTrue(np.allclose(x, y))

    def test_rows_take_halves_and_the_same_plate_vehicle(self):
        gs = tiny_score()
        keep, cyc, ctl = br.kept(gs)
        groups = [("w1", "L1", 0), ("w1", "L1", 1), ("v1", "L1", 0), ("v1", "L1", 1)]
        cells = np.array([60.0, 60.0, 80.0, 80.0])
        cycling = np.array([20.0, 22.0, 40.0, 38.0])
        counts = np.array([[5, 5, 10, 10, 10], [6, 4, 10, 10, 10], [9, 9, 10, 10, 10], [8, 9, 10, 10, 10]], float)
        total = counts.sum(1) + 50
        samples = {"w1": {"vehicle": False, "plate": "p1"}, "v1": {"vehicle": True, "plate": "p1"}}
        rows = [{"sample": "w1", "plate": "p1", "drug": "D", "dose_uM": 0.5, "cell_line": "L1", "delta_pp": -1.0}]
        out, skipped = br.score_rows(rows, samples, cells, cycling, total, counts, {g: i for i, g in enumerate(groups)},
                                     cyc, ctl)
        r = out[0]
        full = br.score_of(counts[:2].sum(0), total[:2].sum(), cyc, ctl) - br.score_of(counts[2:].sum(0),
                                                                                         total[2:].sum(), cyc, ctl)
        self.assertAlmostEqual(r["delta_pp"], 100 * full, places=9)
        self.assertAlmostEqual(r["half_a"], 100 * (br.score_of(counts[0], total[0], cyc, ctl)
                                                   - br.score_of(counts[2], total[2], cyc, ctl)), places=9)
        self.assertEqual((r["n"], r["vehicle_n"], r["cycling"]), (120, 160, 42))
        self.assertAlmostEqual(r["cycling_pp"], 100 * (42 / 120 - 78 / 160))
        rows[0]["cell_line"] = "L9"
        self.assertEqual(br.score_rows(rows, samples, cells, cycling, total, counts,
                                       {g: i for i, g in enumerate(groups)}, cyc, ctl)[1], {"missing": 1})


class Feasibility(unittest.TestCase):
    def rows(self, signal, k, n=400, seed=2):
        rng = np.random.default_rng(seed)
        out = []
        for i in range(n):
            nt, nv = int(rng.integers(100, 300)), 1000
            truth = rng.normal(0, signal)
            ha = [nt // 2, nt - nt // 2, nv // 2, nv // 2]
            sd_half = math.sqrt(k * (1 / ha[0] + 1 / ha[2]))
            a, b = truth + rng.normal(0, sd_half), truth + rng.normal(0, sd_half)
            out.append({"delta_pp": (a + b) / 2, "half_a": a, "half_b": b, "half_cells": ha, "n": nt,
                        "vehicle_n": nv})
        return out

    def cases(self, n):
        return [{"cells": {"1": {"treated": n, "vehicle": n}}} for _ in range(20)]

    def gs(self, s=43, g=54):
        return {"coverage": {"S": [s, 43], "G2M": [g, 54], "S_control": [1600, 1717], "G2M_control": [1900, 2049]}}

    def test_a_clear_signal_passes_and_the_noise_constant_is_recovered(self):
        checks, ok = br.feasibility(self.rows(signal=2.0, k=20.0), self.gs(), self.cases(200))
        self.assertTrue(ok)
        self.assertAlmostEqual(checks["noise_to_signal"]["per_cell_variance_points2"], 20.0, delta=3.0)

    def test_noise_at_small_cell_counts_or_missing_genes_fails(self):
        self.assertFalse(br.feasibility(self.rows(signal=0.2, k=20.0), self.gs(), self.cases(30))[1])
        self.assertFalse(br.feasibility(self.rows(signal=2.0, k=20.0), self.gs(s=30), self.cases(200))[1])


def panel(n_lines=4):
    cases = []
    for d, dose in (("DrugA", 1.0), ("DrugB", 5.0)):
        for j in range(n_lines):
            cases.append({"case_id": f"{d}|{j}", "drug": d, "dose_uM": dose, "cell_line": f"L{j}",
                          "depmap_model": f"ACH-{j}", "experiments": ["1"], "at_least_100_cells": j % 2 == 0,
                          "qhl_stratum": "new_scaffold_and_new_donor" if j < 3 else "mixed",
                          "cellgemma_stratum": "unknown"})
    return {"cases": cases}


def measured(p, values, var=0.01):
    return {c["case_id"]: [{"experiment": "1", "n_treated": 120, "n_vehicle": 90,
                            "cycling": {"value": values[i], "var": var},
                            "gene_score": {"value": values[i] / 10, "var": var / 100}}]
            for i, c in enumerate(p["cases"])}


def pred_file(p, values, key):
    return {"predictions": [{"case_id": c["case_id"], key: v, "reasons": [] if v is not None else ["dose: outside"]}
                            for c, v in zip(p["cases"], values)]}


class Evaluate(unittest.TestCase):
    def test_cycling_errors_tolerance_answered_share_and_all_tied_pairs(self):
        p = panel()
        y = [1.0, -3.0, 12.0, 0.5, -2.0, 4.0, 15.0, -1.0]
        qhl = [0.4, 0.4, 0.4, None, -1.0, -1.0, -1.0, -1.0]                # one value per dose, as the locked model
        res, table = br.evaluate(p, measured(p, y), {"qhl": pred_file(p, qhl, "prediction_pp"),
                                                     "zero_change": pred_file(p, [0.0] * 8, "prediction_pp")}, "cycling")
        a = res["all_cases"]
        self.assertEqual(a["answered_share"]["qhl"], 0.875)
        self.assertEqual(a["own_answered"]["qhl"]["cases"], 7)
        e = np.abs(np.array([0.4, 0.4, 0.4, -1, -1, -1, -1]) - np.array([1, -3, 12, -2, 4, 15, -1]))
        self.assertAlmostEqual(a["own_answered"]["qhl"]["mae"], round(float(e.mean()), 4))
        self.assertAlmostEqual(a["own_answered"]["qhl"]["within_tolerance_share"], round(float((e <= 10).mean()), 4))
        self.assertEqual(a["same_cases"]["cases"], 7)
        self.assertIn("qhl_minus_zero_change", a["paired_difference_in_mae"])
        self.assertIn("QHL new_scaffold_and_new_donor", res["subsets"])
        pr = res["pairs"]
        self.assertEqual(pr["pairs"], 12)
        self.assertEqual(pr["primary"]["qhl"]["correct"], 0)
        self.assertEqual(pr["primary"]["qhl"]["tied"] + pr["primary"]["qhl"]["not_answered"],
                         pr["responding_differently"])
        self.assertEqual(pr["primary"]["zero_change"]["tied"], pr["responding_differently"])
        self.assertEqual(table[3]["qhl_prediction"], "")
        self.assertEqual(table[3]["qhl_abstained_because"], "dose: outside")
        self.assertEqual(list(table[0])[:3], ["drug", "dose_uM", "cell_line"])

    def test_gene_score_ordering_counts_correct_wrong_and_ties(self):
        p = panel()
        y = [1.0, -3.0, 12.0, 0.5, -2.0, 4.0, 15.0, -1.0]
        good = [v / 10 for v in y]
        bad = [-v / 10 for v in y]
        files = {"qhl_cycle_score_1": pred_file(p, good, "prediction"),
                 "cellgemma": pred_file(p, bad, "prediction"),
                 "cellgemma_reference_only": pred_file(p, [0.2] * 8, "prediction"),
                 "zero_change": pred_file(p, [0.0] * 8, "prediction")}
        res, _ = br.evaluate(p, measured(p, y), files, "gene_score")
        pr = res["pairs"]["primary"]
        self.assertEqual(pr["qhl_cycle_score_1"]["accuracy_ties_not_correct"], 1.0)
        self.assertEqual(pr["cellgemma"]["wrong"], res["pairs"]["responding_differently"])
        self.assertEqual(pr["cellgemma_reference_only"]["tied"], res["pairs"]["responding_differently"])
        self.assertIsNone(res["tolerance"])
        self.assertNotIn("within_tolerance_share", res["all_cases"]["own_answered"]["cellgemma"])
        self.assertEqual(res["all_cases"]["same_cases"]["cases"], 8)
        self.assertLess(res["all_cases"]["own_answered"]["qhl_cycle_score_1"]["mae"], 1e-9)


class Development(unittest.TestCase):
    def test_candidates_selection_and_a_checkpoint_predict_one_can_read(self):
        import cycle_response as cr
        rows, arrays, meta, splits, x = cr.synthetic_world(seed=11)
        X = cr.Matrix(rows, arrays, meta, splits)
        K = cr.kernels(X)
        grids = ((1.0,), ((1.0, 1.0),), ({"max_leaf_nodes": 7, "l2_regularization": 0.0},))
        cands = br.develop_models(X, K, log=lambda *a: None, grids=grids)
        self.assertEqual(list(cands), ["no_change", "dose_mean", "structure_dose", "structure_expression",
                                       "gbm_structure_expression"])
        selected = min(cands, key=lambda f: cands[f][2])
        self.assertNotEqual(selected, "no_change")                 # planted effects are learnable
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "c.npz"
            settings = {f: cands[f][0] for f in ("no_change", "dose_mean", selected)}
            info, digest = br.build_checkpoint(path, X, K, arrays, meta, splits, selected, settings,
                                               cr.row_abs_error(X, cands[selected][1]))
            self.assertEqual(info["model_name"], "qhl-cycle-score-1")
            P = cr.Predictor(path)
            fit = P.predict(selected, X.fp, X.dose, X.pcs, X.act)
            self.assertTrue(np.isfinite(fit).all())
            smiles = next(iter(cr.structure_record(s) for s in ["c1ccccc1CCO"]))["parent_smiles"]
            out = cr.predict_one(smiles, 0.5, 24, {g: float(v) for g, v in zip(meta["panel_genes"], x[0])},
                                 checkpoint=P)
            self.assertIn("withheld", out)
            out = cr.predict_one(smiles, 10.0, 24, {g: float(v) for g, v in zip(meta["panel_genes"], x[0])},
                                 checkpoint=P)
            self.assertTrue(any(r.startswith("dose") for r in out["withheld_reasons"]))


def synthetic_arm(seed, n_cycling, n_resting, lines=("ACH-0", "ACH-1")):
    """A tiny 10x-style arm: cycling cells express the signature genes, resting cells do not."""
    plan = json.loads((ROOT / "experiments" / "tahoe-cell-state-1" / "plan.json").read_text())
    rec = json.loads((ROOT / "experiments" / "tahoe-cell-state-1" / "control-genes.json").read_text())
    sig, controls = plan["state"]["signature"], rec["control_symbols"]
    cyc = set(sig["s_genes"]) | set(sig["g2m_genes"])
    symbols = sorted(cyc | set(controls["S"][:300]) | set(controls["G2M"][:300]))
    rng = np.random.default_rng(seed)
    is_sig = np.array([s in cyc for s in symbols])
    cells, entries, barcodes = [], [], []
    k = 0
    for line, (nc, nr) in zip(lines, zip(n_cycling, n_resting)):
        for cycling in [True] * nc + [False] * nr:
            counts = rng.poisson(np.where(is_sig, 6.0 if cycling else 0.02, 1.0))
            counts[0] = max(counts[0], 1)
            barcodes.append(f"CELL{k:05d}-1")
            cells.append((barcodes[-1], line))
            entries += [(g + 1, k + 1, int(v)) for g, v in enumerate(counts) if v]
            k += 1
    text = "%%MatrixMarket matrix coordinate integer general\n%\n" + f"{len(symbols)} {k} {len(entries)}\n"
    return barcodes, symbols, (text + "".join(f"{g} {c} {v}\n" for g, c, v in entries)).encode(), cells


class CyclingOnly(unittest.TestCase):
    def test_without_a_gene_score_definition_only_cells_and_cycling_are_measured(self):
        barcodes, symbols, data, cells = synthetic_arm(4, n_cycling=(10, 40), n_resting=(50, 20))
        out, coverage = br.arm_measure(barcodes, symbols, data, cells)
        self.assertEqual(out, {"ACH-0": {"cells": 60, "cycling": 10}, "ACH-1": {"cells": 60, "cycling": 40}})
        self.assertEqual(coverage["S"][0], coverage["S"][1])


class OpeningReceipt(unittest.TestCase):
    """The reveal on synthetic archives: a write-once receipt, an interrupted run, and its recovery."""

    def setUp(self):
        import blind_mixseq as mx
        self.mx = mx
        self.tmp = tempfile.TemporaryDirectory()
        d = Path(self.tmp.name)
        self.saved = (br.OPENING, br.ATTEMPTS, dict(br.RESULT), dict(br.TABLE), mx.ARMS, mx.arm_cells)
        br.OPENING, br.ATTEMPTS = d / "opening.json", d / "reveal-attempts.jsonl"
        br.RESULT = {k: d / f"result-{k}.json" for k in self.saved[2]}
        br.TABLE = {k: d / f"table-{k}.csv" for k in self.saved[3]}
        self.arms = {"T1.zip": synthetic_arm(11, n_cycling=(10, 40), n_resting=(50, 20)),
                     "V1.zip": synthetic_arm(12, n_cycling=(36, 36), n_resting=(24, 24))}
        mx.ARMS = (("1", "D1", "T1.zip", "V1.zip"),)
        mx.arm_cells = lambda dest, experiment, archive, treated: [(b, "NAME", a) for b, a in self.arms[archive][3]]
        cases = [{"case_id": f"D1|{j}", "drug": "D1", "dose_uM": 1.0, "cell_line": f"L{j}", "depmap_model": f"ACH-{j}",
                  "experiments": ["1"], "at_least_100_cells": False, "qhl_stratum": "new_scaffold_and_new_donor",
                  "cellgemma_stratum": "unknown"} for j in range(2)]
        self.panel = {"cases": cases}
        self.files = {"cycling": {"qhl": pred_file(self.panel, [0.5, None], "prediction_pp"),
                                  "zero_change": pred_file(self.panel, [0.0, 0.0], "prediction_pp")}}

    def tearDown(self):
        br.OPENING, br.ATTEMPTS, br.RESULT, br.TABLE, self.mx.ARMS, self.mx.arm_cells = self.saved
        self.tmp.cleanup()

    def opener(self, fail_on=None):
        def read(archive):
            if archive == fail_on:
                raise ConnectionError("the download stopped")
            a = self.arms[archive]
            return a[0], [["ENSG", s] for s in a[1]], a[2]
        return read

    def test_reveal_needs_a_receipt_for_this_lock(self):
        with self.assertRaisesRegex(SystemExit, "no opening receipt"):
            br.reveal(self.panel, self.files, "lock-a", opener=self.opener())
        br.write_opening("lock-a", "commit-a", ["cycling"], ["gene_score"])
        with self.assertRaisesRegex(SystemExit, "another lock"):
            br.reveal(self.panel, self.files, "lock-b", opener=self.opener())
        self.assertFalse(br.ATTEMPTS.exists())                      # nothing was read

    def test_an_interrupted_run_resumes_under_the_original_receipt(self):
        br.write_opening("lock-a", "commit-a", ["cycling"], ["gene_score"])
        original = br.OPENING.read_bytes()
        with self.assertRaisesRegex(SystemExit, "preserved"):       # the receipt is written once
            br.write_opening("lock-a", "commit-b", ["cycling"], ["gene_score"])
        with self.assertRaises(FileExistsError):
            br.write_once(br.OPENING, b"{}")
        with self.assertRaises(ConnectionError):                    # the treated arm is read, the vehicle fails
            br.reveal(self.panel, self.files, "lock-a", opener=self.opener(fail_on="V1.zip"), log=lambda *_: None)
        self.assertEqual(br.OPENING.read_bytes(), original)
        self.assertFalse(any(p.exists() for p in br.RESULT.values()))
        self.assertFalse(any(p.exists() for p in br.TABLE.values()))
        with self.assertRaisesRegex(SystemExit, "preserved"):       # recovery cannot re-date the opening
            br.write_opening("lock-a", "commit-a", ["cycling"], ["gene_score"])
        out = br.reveal(self.panel, self.files, "lock-a", opener=self.opener(), log=lambda *_: None)
        self.assertEqual(br.OPENING.read_bytes(), original)
        res = out["cycling"]
        self.assertEqual(res["opening"]["sha256"], br.sha256_file(br.OPENING))
        self.assertEqual(res["opening"]["opened_utc"], json.loads(original)["opened_utc"])
        self.assertEqual((res["opening"]["starts"], res["opening"]["interrupted_starts"]), (2, 1))
        log = [json.loads(x) for x in br.ATTEMPTS.read_text().splitlines()]
        self.assertEqual([(a["event"], a.get("kind")) for a in log],
                         [("start", "first"), ("start", "resumed after an interrupted run"), ("complete", None)])
        self.assertEqual(list(out), ["cycling"])                    # the dropped score is not computed or written
        self.assertFalse(br.RESULT["gene_score"].exists())
        self.assertAlmostEqual(res["measured"]["mean_abs_change"],
                               round((abs(100 * (10 / 60 - 36 / 60)) + abs(100 * (40 / 60 - 36 / 60))) / 2, 4))
        self.assertEqual(res["all_cases"]["answered_share"]["qhl"], 0.5)
        table = br.TABLE["cycling"].read_text().splitlines()
        self.assertEqual(len(table), 3)
        self.assertNotIn("gene_score", table[0])
        with self.assertRaisesRegex(SystemExit, "runs once"):
            br.reveal(self.panel, self.files, "lock-a", opener=self.opener())
        self.assertEqual(br.OPENING.read_bytes(), original)


class Measurement(unittest.TestCase):
    def test_arm_score_matches_direct_pseudobulk_and_has_a_bootstrap_error(self):
        gs = tiny_score()
        rng = np.random.default_rng(5)
        symbols = ["S1", "G1", "K1", "K2", "K3", "OTHER", "NOTINU"]
        n_cells = 30
        dense = rng.poisson(3, size=(len(symbols), n_cells))
        entries = [(gi + 1, ci + 1, int(dense[gi, ci])) for gi in range(len(symbols)) for ci in range(n_cells)
                   if dense[gi, ci]]
        mtx = ("%%MatrixMarket matrix coordinate integer general\n"
               f"{len(symbols)} {n_cells} {len(entries)}\n" + "\n".join(f"{g} {c} {v}" for g, c, v in entries) + "\n")
        barcodes = [f"b{i}" for i in range(n_cells)]
        cells = [(b, "ACH-1" if i < 20 else "ACH-2") for i, b in enumerate(barcodes)]
        out, _ = br.arm_measure(barcodes, symbols, mtx.encode(), cells, gs, draws=50)
        sub = dense[:6, :20].sum(1).astype(float)
        self.assertAlmostEqual(out["ACH-1"]["score"], br.profile_score(sub, gs), places=9)
        self.assertEqual(out["ACH-1"]["cells"], 20)
        self.assertGreater(out["ACH-1"]["score_se"], 0)


class Sealing(unittest.TestCase):
    def test_reveal_refuses_without_a_complete_lock(self):
        with tempfile.TemporaryDirectory() as d:
            old_lock, old_res = br.LOCK, dict(br.RESULT)
            br.LOCK = Path(d) / "lock.json"
            br.RESULT = {k: Path(d) / f"{k}.json" for k in old_res}
            try:
                with self.assertRaises(SystemExit):
                    br.command_reveal(None)
                br.LOCK.write_text(json.dumps({"complete": False, "missing": ["gene_score/cellgemma"]}))
                with self.assertRaisesRegex(SystemExit, "cellgemma"):
                    br.command_reveal(None)
            finally:
                br.LOCK, br.RESULT = old_lock, old_res

    def test_the_measure_path_opens_matrices_only_through_this_lock(self):
        import blind_mixseq as mx
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaisesRegex(SystemExit, "sealed"):
                mx.open_matrix(Path(d), "any.zip", Path(d) / "lock.json")


class Records(unittest.TestCase):
    def test_carried_predictions_are_byte_identical_and_the_plan_hashes_agree(self):
        if not br.PLAN.exists():
            self.skipTest("not registered yet")
        import blind_compare as bc
        plan = json.loads(br.PLAN.read_text())
        lock = json.loads(bc.LOCK_PATH.read_text())
        for name, (src, dst) in br.CARRIED.items():
            self.assertEqual(br.sha256_file(dst), lock["predictions"][name]["sha256"])
            self.assertEqual(plan["evaluation_1"]["models"][name]["sha256"], br.sha256_file(dst))
        self.assertEqual(plan["evaluation_2"]["gene_score_sha256"], br.sha256_file(br.GENES))
        gs = json.loads(br.GENES.read_text())
        self.assertEqual(len(gs["genes"]), gs["sizes"]["universe"])
        self.assertFalse(set(gs["cycle_index"]) & set(gs["control_index"]))
        self.assertEqual(plan["cases"]["eligible"], 318)

    def test_lock_receipt_and_result_name_each_other(self):
        if not br.LOCK.exists():
            self.skipTest("not locked yet")
        lock = json.loads(br.LOCK.read_text())
        feas = json.loads(br.FEASIBILITY.read_text())
        self.assertEqual(lock["entries"]["feasibility_sha256"], br.sha256_file(br.FEASIBILITY))
        self.assertEqual(lock["entries"]["addenda_sha256"],
                         {p.name: br.sha256_file(p) for p in sorted(br.EXP.glob("addendum-*.json"))})
        if not feas["feasible"]:                                   # evaluation 2 dropped: cycling files only
            self.assertEqual(lock["entries"]["evaluations"], ["cycling"])
            self.assertEqual(sorted(lock["predictions"]), ["cycling/qhl", "cycling/zero_change"])
            self.assertFalse(any(p.exists() for p in br.SCORE_PRED.values()))
            self.assertFalse(br.RESULT["gene_score"].exists())
        for name, (src, dst) in br.CARRIED.items():
            self.assertEqual(lock["predictions"][f"cycling/{name}"]["sha256"], br.sha256_file(dst))
        if br.OPENING.exists():
            opening = json.loads(br.OPENING.read_text())
            self.assertEqual(opening["lock_sha256"], br.sha256_file(br.LOCK))   # the lock is not edited afterwards
            self.assertEqual(opening["endpoints"], lock["entries"]["evaluations"])
        if br.RESULT["cycling"].exists():
            res = json.loads(br.RESULT["cycling"].read_text())
            self.assertEqual(res["lock_sha256"], br.sha256_file(br.LOCK))
            self.assertEqual(res["opening"]["sha256"], br.sha256_file(br.OPENING))
            self.assertEqual(res["all_cases"]["cases"], 318)
            rows = br.TABLE["cycling"].read_text().splitlines()
            self.assertEqual(len(rows), 319)

    def test_post_hoc_record_is_descriptive_and_names_the_result(self):
        import blind_reveal_posthoc as ph
        rows = [{"experiment": "1", "line": "A", "pt": 0.5, "pv": 1.0},
                {"experiment": "1", "line": "B", "pt": 0.9, "pv": 0.8},
                {"experiment": "3", "line": "A", "pt": 0.2, "pv": 0.6},
                {"experiment": "1", "line": "A", "pt": 0.7, "pv": 1.0}]       # same vehicle arm, another drug
        d = ph.describe(rows, np.array([0.2, 0.4]))
        self.assertEqual(d["case_experiments"], 4)
        self.assertEqual(d["mixseq_vehicle_arms"]["arms"], 3)                 # a shared vehicle arm counts once
        self.assertEqual(d["mixseq_vehicle_arms"]["exactly_1"], 1)
        self.assertEqual(d["share_of_case_experiments_with_an_increase"], 0.25)
        self.assertEqual(d["tahoe_vehicle_lines"]["max"], 0.4)
        out = ROOT / ph.OUT
        if out.exists():
            rec = json.loads(out.read_text())
            self.assertIn("post hoc", rec["status"])
            self.assertEqual(rec["lock_sha256"], br.sha256_file(br.LOCK))
            self.assertEqual(rec["result_sha256"], br.sha256_file(br.RESULT["cycling"]))


if __name__ == "__main__":
    unittest.main()
