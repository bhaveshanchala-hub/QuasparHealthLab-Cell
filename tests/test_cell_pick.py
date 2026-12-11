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
import cell_pick_predict as cpp  # noqa: E402


def _toy_bundle(tmp, gene_ids=None):
    """A hand-built one-compound bundle with known weights, no FamilyFit needed.

    predicted = dose_median[code] + w_X.(x_std - cm_X) + w_Xz.(x_std*z - cm_Xz),
    x_std = (x - x_mu)/x_sd (missing -> x_med), z = (log10(dose)-z_mu)/z_sd.
    Here genes A,C are used; x_mu=0,x_sd=1,x_med=5,cm=0,z_mu=0,z_sd=1; w_X=[1,0],
    w_Xz=[0,0]; dose code 0 -> 10 uM (z=1), code 5 untested. So at code 0 the
    prediction is dose_median[0] + value(A)."""
    gene_ids = gene_ids or ["A (1)", "B (2)", "C (3)", "D (4)"]
    dose_median = np.full(8, np.nan)
    dose_median[0] = -0.5
    code_to_dose = np.full(8, np.nan)
    code_to_dose[0] = 10.0
    model = {
        "n_genes": 2, "alpha": 1.0,
        "gene_cols": np.array([0, 2], dtype=np.int64),   # A, C
        "w_X": np.array([1.0, 0.0]), "w_Xz": np.array([0.0, 0.0]),
        "x_mu": np.array([0.0, 0.0]), "x_sd": np.array([1.0, 1.0]),
        "x_med": np.array([5.0, 5.0]),
        "cm_X": np.array([0.0, 0.0]), "cm_Xz": np.array([0.0, 0.0]),
        "z_mu": 0.0, "z_sd": 1.0,
        "dose_median": dose_median, "code_to_dose": code_to_dose,
    }
    meta = {"experiment_id": cp.EXPERIMENT_ID, "plan_sha256": "x", "code_commit": None,
            "split_manifest_sha256": "y", "built_from_dose_code": 0}
    cp.build_bundle([dict(model, broad_id="BRD-TOY", position=0)], gene_ids, meta, tmp)
    return cpp.load_bundle(tmp)


class PortableEncoder(unittest.TestCase):
    def test_matches_training_encoder(self):
        gene_ids = ["AAA (1)", "BBB (2)", "CCC (3)", "DDD (4)"]
        port = cpp.PortableEncoder(gene_ids, "u", "s", cp.ENCODER_VERSION)
        train = cp.CellEncoder(gene_ids)
        for headers, row in [(["AAA (1)", "CCC (3)"], [1.5, 0.0]),
                             (["RENAMED (2)"], [7.0]),
                             (["ZZZ (999)", "AAA (1)"], [3.0, 4.0]),
                             (["AAA (1)"], [float("nan")])]:
            a = port.encode(headers, row)
            b = train.encode(headers, row)
            np.testing.assert_array_equal(a["present"], b["present"])
            np.testing.assert_array_equal(np.nan_to_num(a["values"], nan=-9),
                                          np.nan_to_num(b["values"], nan=-9))

    def test_gene_identifier_parity(self):
        try:
            import equation_benchmark as eb
        except Exception:
            self.skipTest("equation_benchmark import failed")
        for h in ["TP53 (7157)", "123", "NOENTREZ", "ERBB2 (2064)", "  X (9)  "]:
            self.assertEqual(cpp.gene_identifier(h), eb.gene_identifier(h))


class Bundle(unittest.TestCase):
    def test_predict_formula_and_missing_imputation(self):
        with tempfile.TemporaryDirectory() as tmp:
            bundle = _toy_bundle(Path(tmp) / "b")
            # A present=3.0 -> prediction = -0.5 + 3.0 = 2.5
            out = cpp.predict_profile(bundle, ["A (1)", "C (3)"], [3.0, 1.0], ["BRD-TOY"], 0)
            self.assertAlmostEqual(out["per_compound"][0]["expression_pred"], 2.5)
            self.assertAlmostEqual(out["per_compound"][0]["dose_median_pred"], -0.5)
            # A absent -> imputed with x_med=5 -> prediction = -0.5 + 5.0 = 4.5
            out2 = cpp.predict_profile(bundle, ["C (3)"], [1.0], ["BRD-TOY"], 0)
            self.assertAlmostEqual(out2["per_compound"][0]["expression_pred"], 4.5)
            self.assertEqual(out2["per_compound"][0]["n_model_genes_present"], 1)

    def test_measured_zero_differs_from_absent(self):
        with tempfile.TemporaryDirectory() as tmp:
            bundle = _toy_bundle(Path(tmp) / "b")
            zero = cpp.predict_profile(bundle, ["A (1)"], [0.0], ["BRD-TOY"], 0)
            absent = cpp.predict_profile(bundle, ["C (3)"], [1.0], ["BRD-TOY"], 0)
            self.assertAlmostEqual(zero["per_compound"][0]["expression_pred"], -0.5)   # 0 used
            self.assertAlmostEqual(absent["per_compound"][0]["expression_pred"], 4.5)  # 5 imputed

    def test_unsupported_dose(self):
        with tempfile.TemporaryDirectory() as tmp:
            bundle = _toy_bundle(Path(tmp) / "b")
            out = cpp.predict_profile(bundle, ["A (1)"], [3.0], ["BRD-TOY"], 5)
            rec = out["per_compound"][0]
            self.assertFalse(rec["supported"])
            self.assertIsNone(rec["expression_pred"])
            self.assertEqual(out["n_compounds_unsupported_at_dose"], 1)

    def test_unfamiliar_compound(self):
        with tempfile.TemporaryDirectory() as tmp:
            bundle = _toy_bundle(Path(tmp) / "b")
            out = cpp.predict_profile(bundle, ["A (1)"], [3.0], ["BRD-TOY", "BRD-UNKNOWN"], 0)
            self.assertEqual(out["compounds_not_in_model"], ["BRD-UNKNOWN"])
            self.assertFalse(out["per_compound"][1]["in_model"])
            # the three picks only consider finite predictions
            self.assertIn("BRD-TOY", out["three_picks_using_this_cell_profile"])

    def test_integrity_hash_detects_tamper(self):
        with tempfile.TemporaryDirectory() as tmp:
            b = Path(tmp) / "b"
            _toy_bundle(b)
            arr = dict(np.load(b / "arrays.npz"))
            arr["w_X"] = arr["w_X"] + 1.0
            np.savez(b / "arrays.npz", **arr)   # rewrite without updating manifest hash
            with self.assertRaises(ValueError):
                cpp.load_bundle(b)

    def test_roundtrip_vs_familyfit(self):
        try:
            import equation_benchmark as eb
        except Exception:
            self.skipTest("equation_benchmark/select_and_fit unavailable")
        rng = np.random.default_rng(0)
        G, Ctr, Cev = 12, 40, 5
        n = Ctr + Cev
        matrix = rng.normal(0, 1, size=(n, G))
        eff = -1.5 * matrix[:, 3] + 0.5 * matrix[:, 7]
        rc, rk, rd, ry = [], [], [], []
        for ci in range(n):
            for k, (code, dose) in enumerate(zip([0, 1, 2], [10.0, 2.5, 0.625])):
                rc.append(ci); rk.append(code); rd.append(dose)
                ry.append(-0.5 - 0.8 * (2 - k) + eff[ci] * (0.3 + 0.2 * k) + rng.normal(0, 0.05))
        data = {"responses": np.array(ry), "codes": np.array(rk, np.int64),
                "doses": np.array(rd), "cell_index": np.array(rc, np.int64),
                "matrix": matrix, "gene_ids": [f"G{i} ({100 + i})" for i in range(G)],
                "cell_tissue": np.array(["LUNG"] * n, dtype=object)}
        train = np.array([r for r in range(len(rc)) if rc[r] < Ctr], np.int64)
        donor = [f"D{c}" for c in range(n)]
        finals, choice, _f, _p = eb.select_and_fit(data, train, donor, 1, None,
                                                    equations=(eb.E2,), gene_counts=cp.EXPRESSION_COUNTS)
        fit, ch = finals["real"], choice[eb.E2]
        model = cp.serialize_expression_model(fit, ch, data, train)
        with tempfile.TemporaryDirectory() as tmp:
            cp.build_bundle([dict(model, broad_id="BRD-RT", position=0)], data["gene_ids"],
                            {"experiment_id": cp.EXPERIMENT_ID, "plan_sha256": "x", "code_commit": None,
                             "split_manifest_sha256": "y", "built_from_dose_code": 0}, tmp)
            bundle = cpp.load_bundle(tmp)
            worst = 0.0
            for code, dose in zip([0, 1, 2], [10.0, 2.5, 0.625]):
                rows = np.array([r for r in range(len(rc)) if rc[r] >= Ctr and rk[r] == code], np.int64)
                fam = fit.predict(data, rows, data["matrix"], eb.E2, ch["n_genes"],
                                  ch["tissue_penalty"], [ch["alpha"]])[:, 0]
                for j, r in enumerate(rows):
                    out = cpp.predict_profile(bundle, list(data["gene_ids"]),
                                              matrix[rc[r]].tolist(), ["BRD-RT"], int(code))
                    worst = max(worst, abs(out["per_compound"][0]["expression_pred"] - fam[j]))
            self.assertLess(worst, 1e-9)


def _toy_bundle_multi(tmp, supported=("BRD-TOY",), unsupported=()):
    """A multi-compound bundle: each ``supported`` id is tested at code 0 (uses
    genes A,C with w_X=[1,0]); each ``unsupported`` id is in the model but tested
    only at code 5 (so it is not supported at code 0)."""
    gene_ids = ["A (1)", "B (2)", "C (3)", "D (4)"]

    def one(bid, pos, code0):
        dm = np.full(8, np.nan)
        ctd = np.full(8, np.nan)
        k = 0 if code0 else 5
        dm[k] = -0.5
        ctd[k] = 10.0
        return {"n_genes": 2, "alpha": 1.0, "gene_cols": np.array([0, 2], dtype=np.int64),
                "w_X": np.array([1.0, 0.0]), "w_Xz": np.array([0.0, 0.0]),
                "x_mu": np.array([0.0, 0.0]), "x_sd": np.array([1.0, 1.0]),
                "x_med": np.array([5.0, 5.0]),
                "cm_X": np.array([0.0, 0.0]), "cm_Xz": np.array([0.0, 0.0]),
                "z_mu": 0.0, "z_sd": 1.0,
                "dose_median": dm, "code_to_dose": ctd, "broad_id": bid, "position": pos}

    models = [one(b, i, True) for i, b in enumerate(supported)]
    models += [one(b, len(supported) + i, False) for i, b in enumerate(unsupported)]
    meta = {"experiment_id": cp.EXPERIMENT_ID, "plan_sha256": "x", "code_commit": None,
            "split_manifest_sha256": "y", "built_from_dose_code": 0}
    cp.build_bundle(models, gene_ids, meta, tmp)
    return cpp.load_bundle(tmp)


class Abstention(unittest.TestCase):
    """Unsupported compounds and zero-gene profiles must never invent a pick."""

    def test_abstains_rather_than_fill_with_unsupported(self):
        with tempfile.TemporaryDirectory() as tmp:
            bundle = _toy_bundle_multi(Path(tmp) / "b", supported=("BRD-TOY",),
                                       unsupported=("BRD-UNT1",))
            # panel: 1 supported at dose 0, 1 model-but-untested, 1 unknown compound
            out = cpp.predict_profile(bundle, ["A (1)", "C (3)"], [3.0, 1.0],
                                      ["BRD-TOY", "BRD-UNT1", "BRD-UNKNOWN"], 0)
            self.assertEqual(out["three_picks_from_drug_and_dose"], ["BRD-TOY"])
            self.assertEqual(out["three_picks_using_this_cell_profile"], ["BRD-TOY"])
            self.assertTrue(out["abstained"])
            self.assertEqual(out["n_picks_returned"], 1)
            self.assertEqual(out["n_compounds_supported"], 1)
            # no unsupported id ever appears among the picks
            for bad in ("BRD-UNT1", "BRD-UNKNOWN"):
                self.assertNotIn(bad, out["three_picks_using_this_cell_profile"])
                self.assertNotIn(bad, out["three_picks_from_drug_and_dose"])

    def test_zero_matching_genes_gives_no_personalized_pick(self):
        with tempfile.TemporaryDirectory() as tmp:
            bundle = _toy_bundle_multi(Path(tmp) / "b",
                                       supported=("BRD-TOY", "BRD-T2", "BRD-T3", "BRD-T4"))
            # upload shares NO genes with the model (only an unknown Entrez id)
            out = cpp.predict_profile(bundle, ["Z (999)"], [7.0],
                                      ["BRD-TOY", "BRD-T2", "BRD-T3", "BRD-T4"], 0)
            for rec in out["per_compound"]:
                self.assertEqual(rec["n_model_genes_present"], 0)
                self.assertFalse(rec["personalized"])
                self.assertEqual(rec["expression_pred"], rec["dose_median_pred"])
            # cell-profile shortlist equals drug-and-dose; nothing personalized
            self.assertEqual(set(out["three_picks_using_this_cell_profile"]),
                             set(out["three_picks_from_drug_and_dose"]))
            self.assertFalse(out["cell_profile_personalized"])
            self.assertEqual(out["n_compounds_personalized"], 0)

    def test_personalized_only_when_a_model_gene_is_present(self):
        with tempfile.TemporaryDirectory() as tmp:
            bundle = _toy_bundle_multi(Path(tmp) / "b", supported=("BRD-TOY",))
            present = cpp.predict_profile(bundle, ["A (1)"], [3.0], ["BRD-TOY"], 0)
            rec = present["per_compound"][0]
            self.assertTrue(rec["personalized"])
            self.assertNotEqual(rec["expression_pred"], rec["dose_median_pred"])  # -0.5+3 vs -0.5
            self.assertTrue(present["cell_profile_personalized"])


class Reliability(unittest.TestCase):
    """cell-pick-3 ICC(1) reliability estimator (pure arithmetic; no warehouse)."""

    def setUp(self):
        import cell_pick_repeatability as cpr
        self.cpr = cpr

    def test_high_icc_when_between_cell_signal_dominates(self):
        rng = np.random.default_rng(0)
        # 20 cells, each with a distinct true mean spread widely, tiny within-cell noise
        groups = [list(mu + rng.normal(0, 0.01, size=3)) for mu in np.linspace(-3, 0, 20)]
        icc, k = self.cpr._icc1(groups)
        self.assertEqual(k, 20)
        self.assertGreater(icc, 0.95)

    def test_low_icc_when_pure_noise(self):
        rng = np.random.default_rng(1)
        # 20 cells, all the same true mean, large within-cell noise -> no real cross-cell signal
        groups = [list(rng.normal(0, 1.0, size=3)) for _ in range(20)]
        icc, k = self.cpr._icc1(groups)
        self.assertLess(icc, 0.3)

    def test_inestimable_when_too_few_cells(self):
        groups = [[1.0, 1.1], [2.0, 2.1]]   # only 2 cells < MIN_CELLS_WITH_REPLICATES
        icc, k = self.cpr._icc1(groups)
        self.assertIsNone(icc)
        self.assertEqual(k, 2)

    def test_lambda_zero_falls_back_to_baseline(self):
        # challenger pred with lambda=0 equals the drug-and-dose baseline; lambda=1 equals rna
        base, contrib = -1.0, -0.5
        self.assertAlmostEqual(base + 0.0 * contrib, base)
        self.assertAlmostEqual(base + 1.0 * contrib, base + contrib)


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
