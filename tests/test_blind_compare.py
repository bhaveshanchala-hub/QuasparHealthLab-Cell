"""Synthetic checks for blind-comparison-1 (src/blind_compare.py, src/blind_mixseq.py).

Everything measured or scored here is SYNTHETIC: made-up counts, made-up cells and made-up predictions. No
MIX-Seq value, no DepMap value, no model weight and no network is used. The only real files read are committed
records (the plan, the panel, the frozen cell-cycle signature and control genes, and the lock when present),
whose internal consistency is checked.
"""

import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import blind_compare as bc  # noqa: E402
import blind_mixseq as mx  # noqa: E402
import blind_report as br  # noqa: E402

EXP = ROOT / "experiments" / "blind-comparison-1"


def signature():
    plan = json.loads((ROOT / "experiments" / "tahoe-cell-state-1" / "plan.json").read_text())
    rec = json.loads((ROOT / "experiments" / "tahoe-cell-state-1" / "control-genes.json").read_text())
    return plan["state"]["signature"], rec["control_symbols"]


def synthetic_arm(seed, n_cycling, n_resting, lines=("ACH-A", "ACH-B")):
    """A tiny 10x-style arm: cycling cells express the signature genes, resting cells do not."""
    sig, controls = signature()
    symbols = sorted(set(sig["s_genes"]) | set(sig["g2m_genes"]) | set(controls["S"][:300]) | set(controls["G2M"][:300]))
    rng = np.random.default_rng(seed)
    is_sig = np.array([s in set(sig["s_genes"]) | set(sig["g2m_genes"]) for s in symbols])
    cells, entries, barcodes = [], [], []
    k = 0
    for line, (nc, nr) in zip(lines, zip(n_cycling, n_resting)):
        for cycling in [True] * nc + [False] * nr:
            lam = np.where(is_sig, 6.0 if cycling else 0.02, 1.0)
            counts = rng.poisson(lam)
            counts[0] = max(counts[0], 1)
            barcode = f"CELL{k:05d}-1"
            barcodes.append(barcode)
            cells.append((barcode, line))
            entries += [(g + 1, k + 1, int(v)) for g, v in enumerate(counts) if v]
            k += 1
    text = "%%MatrixMarket matrix coordinate integer general\n%\n" + f"{len(symbols)} {k} {len(entries)}\n"
    text += "".join(f"{g} {c} {v}\n" for g, c, v in entries)
    return barcodes, symbols, text.encode(), cells


class Measurement(unittest.TestCase):
    def test_signature_is_matched_by_symbol_and_by_its_2016_names(self):
        sig, _ = signature()
        symbols = [g for g in sig["s_genes"] if g != "CENPU"] + ["MLF1IP", "ACTB"]
        sets, coverage = bc.mixseq_sets(symbols)
        self.assertEqual(coverage["S"], [len(sig["s_genes"]), len(sig["s_genes"])])
        self.assertEqual(coverage["G2M"][0], 0)

    def test_matrix_parser_checks_its_header(self):
        g, c, v, n_genes, n_cells = bc.parse_matrix(b"%%MatrixMarket\n%x\n3 2 2\n1 1 4\n3 2 1\n")
        self.assertEqual((g.tolist(), c.tolist(), v.tolist(), n_genes, n_cells), ([0, 2], [0, 1], [4.0, 1.0], 3, 2))
        with self.assertRaises(SystemExit):
            bc.parse_matrix(b"%%MatrixMarket\n3 2 5\n1 1 4\n3 2 1\n")

    def test_cycling_fraction_of_a_synthetic_arm(self):
        barcodes, symbols, data, cells = synthetic_arm(1, n_cycling=(30, 10), n_resting=(10, 30))
        out, coverage = bc.measure_arm(barcodes, symbols, data, cells)
        self.assertEqual(out["ACH-A"]["cells"], 40)
        self.assertEqual(out["ACH-B"]["cells"], 40)
        self.assertEqual(out["ACH-A"]["cycling"], 30)
        self.assertEqual(out["ACH-B"]["cycling"], 10)

    def test_a_classified_barcode_missing_from_the_matrix_stops_the_measurement(self):
        barcodes, symbols, data, cells = synthetic_arm(2, n_cycling=(3, 3), n_resting=(3, 3))
        with self.assertRaises(SystemExit):
            bc.measure_arm(barcodes, symbols, data, cells + [("NOT-A-CELL-1", "ACH-A")])


def case(drug, line, experiments=("1",), q="mixed", g="unknown", big=False):
    return {"case_id": f"{drug}|1uM|{line}", "drug": drug, "dose_uM": 1.0, "depmap_model": line, "cell_line": line,
            "experiments": list(experiments), "qhl_stratum": q, "cellgemma_stratum": g, "at_least_100_cells": big}


def measured_row(experiment, delta, n=100, p_v=0.5):
    p_t = p_v + delta / 100
    return {"experiment": experiment, "n_treated": n, "n_vehicle": n, "treated_cycling_pct": 100 * p_t,
            "vehicle_cycling_pct": 100 * p_v, "delta_pp": delta,
            "var_pp2": 1e4 * (p_t * (1 - p_t) / n + p_v * (1 - p_v) / n), "bulk_treated": None, "bulk_vehicle": None}


def predictions(model, cases, values, reasons=None):
    rows = [{"case_id": c["case_id"], "prediction_pp": v, "abstained": v is None,
             "reasons": [] if v is not None else [(reasons or "dose: outside the trained range")]}
            for c, v in zip(cases, values)]
    return {"model": model, "predictions": rows}


class Scoring(unittest.TestCase):
    def setUp(self):
        self.cases = [case("D1", "L1"), case("D1", "L2"), case("D1", "L3"), case("D2", "L1"), case("D2", "L2")]
        deltas = [-30.0, -5.0, -29.0, 0.0, 10.0]
        self.measured = {c["case_id"]: [measured_row("1", d)] for c, d in zip(self.cases, deltas)}
        self.files = {
            "qhl": predictions("qhl", self.cases, [0.5, 0.5, 0.5, None, 0.5]),
            "cellgemma": predictions("cellgemma", self.cases, [-20.0, -10.0, -1.0, 2.0, 4.0]),
            "zero_change": predictions("zero_change", self.cases, [0.0] * 5),
            "cellgemma_reference_only": predictions("cellgemma_reference_only", self.cases, [1.0] * 5)}
        self.panel = {"cases": self.cases}

    def test_errors_are_on_the_cases_both_models_answered(self):
        result, table = bc.score(self.panel, self.measured, self.files)
        s = result["all_cases"]
        self.assertEqual(s["answered_by_both"], 4)
        self.assertEqual(s["answered_share"]["qhl"], 0.8)
        self.assertEqual(s["answered_share"]["cellgemma"], 1.0)
        self.assertAlmostEqual(s["same_cases"]["qhl"]["mae_pp"]["mean"], (30.5 + 5.5 + 29.5 + 9.5) / 4, places=3)
        self.assertAlmostEqual(s["same_cases"]["cellgemma"]["mae_pp"]["mean"], (10 + 5 + 28 + 6) / 4, places=3)
        self.assertAlmostEqual(s["same_cases"]["zero_change"]["mae_pp"]["mean"], (30 + 5 + 29 + 10) / 4, places=3)
        self.assertAlmostEqual(s["paired_difference_in_mae_pp"]["qhl_minus_cellgemma"]["mean"], 18.75 - 12.25, places=3)
        self.assertAlmostEqual(s["same_cases"]["cellgemma"]["within_tolerance_share"], 0.75)
        self.assertAlmostEqual(s["same_cases"]["qhl"]["drug_macro_mae_pp"], ((30.5 + 5.5 + 29.5) / 3 + 9.5) / 2, places=3)
        self.assertEqual(s["own_answered"]["cellgemma"]["cases"], 5)

    def test_the_table_has_one_row_per_case_and_the_reason_for_an_abstention(self):
        _, table = bc.score(self.panel, self.measured, self.files)
        self.assertEqual(len(table), 5)
        self.assertEqual(table[3]["qhl_prediction_pp"], "")
        self.assertIn("dose", table[3]["qhl_abstained_because"])
        self.assertEqual(table[0]["cellgemma_abs_error_pp"], 10.0)
        self.assertEqual(table[0]["measured_change_pp"], -30.0)

    def test_pairs_count_ties_and_skip_pairs_that_do_not_differ(self):
        result, _ = bc.score(self.panel, self.measured, self.files)
        p = result["pairs"]
        self.assertEqual(p["pairs"], 4)                       # three within D1, one within D2
        self.assertEqual(p["responding_differently"], 2)      # L1-L2 and L2-L3 of D1; L1-L3 differ by 1 pp
        self.assertEqual(p["by_model"]["qhl"]["tied"], 2)
        self.assertEqual(p["by_model"]["qhl"]["accuracy"], 0.0)
        self.assertIsNone(p["by_model"]["qhl"]["accuracy_excluding_ties"])
        self.assertEqual(p["by_model"]["cellgemma"]["correct"], 1)
        self.assertEqual(p["by_model"]["cellgemma"]["wrong"], 1)

    def test_a_case_measured_twice_takes_the_mean_and_reports_the_disagreement(self):
        cases = [case("D1", "L1", experiments=("1", "3")), case("D1", "L2")]
        measured = {cases[0]["case_id"]: [measured_row("1", -20.0), measured_row("3", -10.0)],
                    cases[1]["case_id"]: [measured_row("1", 0.0)]}
        files = {m: predictions(m, cases, [0.0, 0.0]) for m in bc.PREDICTION_FILES}
        result, table = bc.score({"cases": cases}, measured, files)
        self.assertEqual(table[0]["measured_change_pp"], -15.0)
        self.assertEqual(result["replicates"]["mean_abs_difference_between_experiments_pp"], 10.0)

    def test_the_report_renders_a_synthetic_result(self):
        result, _ = bc.score(self.panel, self.measured, self.files)
        text = "\n".join(br.result_section(json.loads(json.dumps(result))))
        self.assertIn("| QHL (frozen) | 80.0% | 18.75 (", text)
        self.assertIn("| CellGemma + conversion | 100.0% | 12.25 (", text)
        self.assertIn("| qhl − cellgemma | +6.50 (", text)
        self.assertIn("4 same-drug, same-experiment pairs; 2 respond differently", text)

    def test_the_committed_summary_is_what_the_records_give(self):
        self.assertEqual((EXP / "summary.md").read_text(encoding="utf-8"), br.build())

    def test_bootstrap_interval_contains_the_mean_of_a_constant_difference(self):
        w = bc.boot_weights(np.array(["a", "a", "b", "c"]), np.array(["x", "y", "x", "z"]), draws=200)
        got = bc.interval(np.full(4, 2.5), w)
        self.assertEqual(got["mean"], 2.5)
        self.assertEqual(got["ci95"], [2.5, 2.5])


class Conversion(unittest.TestCase):
    def rows(self, noise, n=400, seed=0):
        rng = np.random.default_rng(seed)
        out = []
        for i in range(n):
            f = rng.normal(0, 0.05)
            out.append({"delta_pp": 200 * f + rng.normal(0, noise), "fold": f"dev{i % 5}", "log_score": f,
                        "relative": f * 3 + rng.normal(0, 0.2)})
        return out

    def test_a_tight_relation_passes_and_a_loose_one_fails(self):
        cands, chosen, zero, passed = bc.fit_conversion(self.rows(noise=1.0))
        self.assertEqual(chosen, "log_score")
        self.assertTrue(passed)
        self.assertAlmostEqual(cands["log_score"]["slope_pp_per_unit"], 200, delta=10)
        _, _, _, passed = bc.fit_conversion(self.rows(noise=30.0))
        self.assertFalse(passed)

    def test_features_of_identical_profiles_are_zero(self):
        sets = {"cycle": np.array([0, 1]), "control": np.array([2, 3])}
        x = bc.log_profile(np.array([[5.0, 3.0, 10.0, 2.0, 80.0]]))
        f = bc.features(x, x, sets)
        self.assertEqual(float(f["log_score"][0]), 0.0)
        self.assertEqual(float(f["relative"][0]), 0.0)
        self.assertAlmostEqual(float(np.expm1(x).sum()), bc.LIBRARY_TOTAL, places=6)
        halved = bc.log_profile(np.array([[2.5, 1.5, 10.0, 2.0, 84.0]]))
        self.assertAlmostEqual(float(bc.features(halved, x, sets)["relative"][0]), -0.5, places=6)


class CellGemmaPath(unittest.TestCase):
    def test_prompt_follows_the_card_and_ranks_ties_in_gene_order(self):
        genes = ["A", "B", "C", "D"]
        ctrl = np.array([1.0, 2.0, 2.0, 0.0])
        prompt = bc.build_prompt(bc.perturbation_text("Drug X", "CCO", 0.5), genes, ctrl, ctrl)
        self.assertTrue(prompt.startswith(bc.PREAMBLE + "\n\nDrug name: Drug X\nDrug SMILES: CCO\nConcentration: 0.5 uM\n\n"))
        self.assertIn("Source: B C A\n\nMean Global prediction: B C A\nTarget: ", prompt)

    def test_reconstruct_passes_ranks_to_the_decoder_and_ignores_unknown_genes(self):
        seen = {}

        def decoder(features, control):
            seen["features"], seen["control"] = features, control
            return np.where(features[:, 0] > 0, 0.5, -0.25)

        genes = ["A", "B", "C"]
        baseline = np.array([1.0, 2.0, 3.0], dtype=np.float32)
        pred, n_up, n_down = bc.reconstruct("+B -C +NOTAGENE -a", genes, baseline, decoder)
        self.assertEqual((n_up, n_down), (1, 2))
        self.assertEqual(pred.tolist(), [0.75, 2.5, 2.75])
        self.assertEqual(seen["features"][:, :4].tolist(), [[1, 0, 1, 2], [0, 0, 1, 2], [0, 1, 1, 2]])
        self.assertEqual(seen["features"][:, 4:].tolist(), [[0] * 7 + [1]] * 3)
        same, _, _ = bc.reconstruct("", genes, baseline, decoder)
        self.assertEqual(same.tolist(), baseline.tolist())

    def test_safetensors_reader(self):
        header = {"w": {"dtype": "F32", "shape": [2, 2], "data_offsets": [0, 16]},
                  "n": {"dtype": "I64", "shape": [], "data_offsets": [16, 24]}, "__metadata__": {}}
        blob = json.dumps(header).encode()
        data = len(blob).to_bytes(8, "little") + blob + np.arange(4, dtype=np.float32).tobytes() + np.int64(7).tobytes()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x.safetensors"
            path.write_bytes(data)
            got = bc.read_safetensors(path)
        self.assertEqual(got["w"].tolist(), [[0.0, 1.0], [2.0, 3.0]])
        self.assertEqual(int(got["n"]), 7)


class EndToEnd(unittest.TestCase):
    """measure_panel + score on synthetic archives: the path the one-time scorer takes, with no real file."""

    def test_synthetic_archives_give_the_planted_changes(self):
        arms = {"T1.zip": synthetic_arm(11, n_cycling=(10, 40), n_resting=(50, 20)),      # treated: 16.7%, 66.7%
                "V1.zip": synthetic_arm(12, n_cycling=(36, 36), n_resting=(24, 24))}      # vehicle: 60%, 60%
        genes = [g for g in arms["T1.zip"][1]][:200] + ["NOT_IN_MIXSEQ"]
        saved = (mx.ARMS, mx.open_matrix, mx.arm_cells, bc.decoder_genes)
        mx.ARMS = (("1", "D1", "T1.zip", "V1.zip"),)
        mx.open_matrix = lambda dest, archive, lock: (arms[archive][0], [["ENSG", s] for s in arms[archive][1]],
                                                      arms[archive][2])
        mx.arm_cells = lambda dest, experiment, archive, treated: [(b, "NAME", a) for b, a in arms[archive][3]]
        bc.decoder_genes = lambda: (genes, np.zeros(len(genes), dtype=np.float32))
        try:
            cases = [dict(case("D1", "ACH-A"), experiments=["1"]), dict(case("D1", "ACH-B"), experiments=["1"])]
            measured, coverage = bc.measure_panel({"cases": cases}, log=lambda *_: None)
        finally:
            mx.ARMS, mx.open_matrix, mx.arm_cells, bc.decoder_genes = saved
        a, b = (measured[c["case_id"]][0] for c in cases)
        self.assertEqual((a["n_treated"], a["n_vehicle"], b["n_treated"], b["n_vehicle"]), (60, 60, 60, 60))
        self.assertAlmostEqual(a["delta_pp"], 100 * (10 / 60 - 36 / 60), places=6)
        self.assertAlmostEqual(b["delta_pp"], 100 * (40 / 60 - 36 / 60), places=6)
        self.assertEqual(a["bulk_treated"].shape, (len(genes),))
        self.assertEqual(float(a["bulk_treated"][-1]), 0.0)
        files = {"qhl": predictions("qhl", cases, [0.5, 0.5]),
                 "cellgemma": predictions("cellgemma", cases, [-30.0, 1.0]),
                 "zero_change": predictions("zero_change", cases, [0.0, 0.0]),
                 "cellgemma_reference_only": predictions("cellgemma_reference_only", cases, [-1.0, -1.0])}
        sets = {"cycle": np.arange(0, 50), "control": np.arange(50, 200)}
        conversion = {"feature": "relative", "intercept_pp": 0.0, "slope_pp_per_unit": 50.0}
        result, table = bc.score({"cases": cases}, measured, files, conversion, sets)
        self.assertEqual(result["pairs"]["responding_differently"], 1)
        self.assertEqual(result["pairs"]["by_model"]["cellgemma"]["correct"], 1)
        self.assertEqual(result["pairs"]["by_model"]["qhl"]["tied"], 1)
        self.assertIn("conversion_ceiling", result)
        self.assertEqual(table[0]["cellgemma_abs_error_pp"], round(abs(-30.0 - a["delta_pp"]), 2))
        json.dumps(result)                                        # the result is plain data


class Sealing(unittest.TestCase):
    def test_the_matrix_reader_refuses_without_a_complete_lock(self):
        with tempfile.TemporaryDirectory() as tmp:
            lock = Path(tmp) / "lock.json"
            with self.assertRaises(SystemExit):
                mx.open_matrix(Path(tmp), "DMSO_24hr_expt1.zip", lock)
            lock.write_text(json.dumps({"complete": False}))
            with self.assertRaises(SystemExit):
                mx.open_matrix(Path(tmp), "DMSO_24hr_expt1.zip", lock)

    def test_metadata_reads_never_name_the_matrix(self):
        source = (ROOT / "src" / "blind_mixseq.py").read_text()
        body = source[source.index("def fetch_metadata"):source.index("def read_classifications")]
        self.assertNotIn('"matrix.mtx"), ', body)
        self.assertIn('("classifications.csv", out), ("genes.tsv", genes)', body)


class Records(unittest.TestCase):
    def test_committed_panel_matches_its_hash_and_its_rule(self):
        panel = json.loads((EXP / "panel.json").read_text())
        self.assertEqual(bc.sha256_bytes(bc.canonical(panel["cases"])), panel["cases_sha256"])
        self.assertEqual(len({c["case_id"] for c in panel["cases"]}), len(panel["cases"]))
        for c in panel["cases"]:
            self.assertEqual(c["exposure_h"], 24)
            self.assertEqual(c["dose_uM"], bc.DOSES_UM[c["drug"]])
            for cells in c["cells"].values():
                self.assertGreaterEqual(min(cells["treated"], cells["vehicle"]), bc.MIN_CELLS)
        for drug, n in panel["counts"]["by_drug"].items():
            self.assertGreaterEqual(n, bc.MIN_LINES_PER_DRUG)
        self.assertNotIn("matrix.mtx", [m for f in panel["source"]["files"].values() for m in f.get("members_read", {})])

    def test_plan_keeps_the_sealed_studies_sealed_and_fixes_the_tolerance(self):
        plan = json.loads((EXP / "plan.json").read_text())
        self.assertIn("sci-Plex 3 and CTRPv2 are not downloaded", plan["panel"]["sealed"])
        self.assertIn("at most 10 pp", plan["scoring"]["tolerance"])
        self.assertEqual(bc.TOLERANCE_PP, 10.0)

    def test_lock_and_predictions_agree_with_the_committed_files(self):
        lock_path = EXP / "lock.json"
        if not lock_path.exists():
            self.skipTest("not locked yet")
        lock = json.loads(lock_path.read_text())
        panel = json.loads((EXP / "panel.json").read_text())
        self.assertEqual(lock["entries"]["cases_sha256"], panel["cases_sha256"])
        self.assertEqual(lock["entries"]["plan_sha256"], bc.sha256_file(EXP / "plan.json"))
        for name, rec in lock["predictions"].items():
            path = EXP / rec["file"]
            self.assertEqual(bc.sha256_file(path), rec["sha256"])
            body = json.loads(path.read_text())
            self.assertEqual([r["case_id"] for r in body["predictions"]], [c["case_id"] for c in panel["cases"]])
            for r in body["predictions"]:
                self.assertEqual(r["prediction_pp"] is None, bool(r["abstained"]))
                if r["abstained"]:
                    self.assertTrue(r["reasons"])
        self.assertEqual(lock["complete"], not lock["missing"])
        if not lock["complete"]:
            self.assertFalse((EXP / "result.json").exists(), "a result exists although the lock is not complete")


if __name__ == "__main__":
    unittest.main()
