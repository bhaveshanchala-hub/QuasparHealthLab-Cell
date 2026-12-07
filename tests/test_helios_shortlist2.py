"""Unit tests for helios-shortlist-2: the vectorized scorer agrees with helios-shortlist-1's per-pair math,
the committed artifacts are internally consistent, and the research prediction command gates correctly.

The tests that need the fitted model (.data-cache/helios-shortlist-2/model.npz, git-ignored) are skipped when
it is absent, as in CI. No network and no Tahoe read."""
import argparse
import json
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import helios_shortlist as hs            # noqa: E402
import helios_shortlist2 as h2           # noqa: E402

EXP = ROOT / "experiments" / "helios-shortlist-2"
HAS_MODEL = (h2.LOCAL / "model.npz").exists()


def one_panel(pred, measured, resolution=1e-6, nb=1):
    """A single panel, one gene, ten candidates; pred/measured are length-10 effect vectors."""
    P = {
        "panel": np.array(["P1"]), "category": np.array(["familiar_compound_unseen_line"]),
        "dose": np.array([5.0]), "line": np.array(["L1"]),
        "compounds": np.array([[f"C{i}" for i in range(hs.PANEL_SIZE)]]),
        "bench": np.array(["G"]), "elig": np.ones((1, nb), bool), "withhold": np.zeros((1, nb), bool),
        "resolution": np.array([[resolution]]), "vline": np.array(["L1"]),
    }
    meas = np.array(measured, float).reshape(1, 1, hs.PANEL_SIZE)
    mok = np.ones((1, 1, hs.PANEL_SIZE), bool)
    pr = np.array(pred, float).reshape(1, 1, hs.PANEL_SIZE)
    return P, meas, mok, pr


class VectorizedScoreMath(unittest.TestCase):
    """The new tensor scorer must give the same per-pair answers as helios-shortlist-1's _score_pairs."""

    def setUp(self):
        self.measured = [-5., -4., -3., -2., -1., 0., 1., 2., 3., 4.]      # C0 best; measured top3 = C0,C1,C2
        self.cell = [-9, -8, -7, 0, 0, 0, 0, 0, 0, 0.]                     # picks C0,C1,C2
        self.cand = [-9, 0, 0, -8, -7, 0, 0, 0, 0, 0.]                     # picks C0,C3,C4
        self.P, self.meas, self.mok, _ = one_panel(self.cell, self.measured)
        self.elig = self.P["elig"]
        self.tol = hs.TIE_Z * self.P["resolution"][[0]]

    def test_truth_sets_and_zero_reference(self):
        tr = h2.truth(self.meas, self.mok, self.elig, self.tol, "decrease")
        self.assertTrue(tr["valid"][0, 0])
        # best set = {C0}, top3 set = {C0,C1,C2}
        self.assertEqual(int(tr["best_set"][0, 0].sum()), 1)
        self.assertEqual(int(tr["top3_set"][0, 0].sum()), 3)
        self.assertAlmostEqual(tr["ref"]["recovered"][0, 0], 3 * 3 / 10)
        self.assertAlmostEqual(tr["ref"]["best_in_top3"][0, 0], 1 - (84 / 120))

    def test_model_metrics_match_v1(self):
        tr = h2.truth(self.meas, self.mok, self.elig, self.tol, "decrease")
        for pred, picks, recov, reg0 in [(self.cell, {0, 1, 2}, 3, 0.0), (self.cand, {0, 3, 4}, 1, 0.0)]:
            pr = np.array(pred, float).reshape(1, 1, hs.PANEL_SIZE)
            mm = h2.model_metrics(tr, pr, self.meas, "decrease")
            self.assertEqual(set(mm["picks"][0, 0].tolist()), picks)
            self.assertEqual(int(mm["recovered"][0, 0]), recov)
            self.assertTrue(bool(mm["best_in_top3"][0, 0]))
            self.assertAlmostEqual(mm["regret"][0, 0], reg0)

    def test_matches_helios_shortlist_1_score_pairs(self):
        """Cross-check the two implementations on the same fixture."""
        P1, meas1 = _v1_fixture(self.cell, self.cand, self.cand, self.measured)
        recs = hs._score_pairs(P1, meas1, "decrease",
                               {"ccm": P1["pred_ccm"], "candidate_only": P1["pred_candidate_only"],
                                "cell_aware": P1["pred_cell_aware"]})
        r = recs[0]
        tr = h2.truth(self.meas, self.mok, self.elig, self.tol, "decrease")
        mm = h2.model_metrics(tr, np.array(self.cell, float).reshape(1, 1, hs.PANEL_SIZE), self.meas, "decrease")
        self.assertEqual(int(mm["recovered"][0, 0]), r["cell_aware"]["recovered"])
        self.assertAlmostEqual(mm["regret"][0, 0], r["cell_aware"]["regret"])
        self.assertEqual(bool(mm["best_in_top3"][0, 0]), r["cell_aware"]["best_in_top3"])

    def test_tie_aware_best_set(self):
        # two candidates within resolution of the best are both "best"
        measured = [-5., -5., -3., -2., -1., 0., 1., 2., 3., 4.]
        P, meas, mok, _ = one_panel(self.cell, measured, resolution=1.0)      # tol = 1.96
        tr = h2.truth(meas, mok, P["elig"], hs.TIE_Z * P["resolution"][[0]], "decrease")
        self.assertEqual(int(tr["best_set"][0, 0].sum()), 2)                  # C0 and C1 tie for best


class GroupBootstrap(unittest.TestCase):
    def test_group_boot_reproduces_cluster_boot(self):
        """group_boot over panels must equal hs._cluster_boot over the equivalent per-pair records."""
        rng = np.random.default_rng(3)
        n_panels, n_lines = 40, 6
        panel_line = np.array([f"L{i % n_lines}" for i in range(n_panels)])
        # one gene per panel so a panel is one pair; random 0..3 recovered values
        a_vals = rng.integers(0, 4, n_panels).astype(float)
        b_vals = rng.integers(0, 4, n_panels).astype(float)
        recs = [{"line": panel_line[i], "category": "familiar_compound_unseen_line",
                 "cell_aware": {"recovered": a_vals[i]}, "candidate_only": {"recovered": b_vals[i]}}
                for i in range(n_panels)]
        v1 = hs._cluster_boot(recs, {"cell_aware": None, "candidate_only": None}, hs._group_for, "recovered")
        den = np.ones(n_panels)
        got = h2.group_boot(panel_line, a_vals, b_vals, den)
        # the bootstrap draws are the guaranteed-equal quantities (same seed, same group stream)
        self.assertAlmostEqual(got["a_interval"][0], v1["cell_aware_ci"][0], places=9)
        self.assertAlmostEqual(got["a_interval"][1], v1["cell_aware_ci"][1], places=9)
        self.assertAlmostEqual(got["interval"][0], v1["paired_diff_ci"][0], places=9)
        self.assertAlmostEqual(got["interval"][1], v1["paired_diff_ci"][1], places=9)
        # the observed mean difference equals (mean_a - mean_b) exactly
        self.assertAlmostEqual(got["difference"], got["a"] - got["b"], places=12)


class CommittedArtifacts(unittest.TestCase):
    def test_contexts_metadata(self):
        c = json.loads((EXP / "contexts.json").read_text())
        # every Tahoe benchmark line is an established cell line; no patient-derived or blood-cancer rows
        self.assertEqual(c["sample_sources_present"], [h2.SAMPLE_SOURCE_CELL_LINE])
        self.assertIn("Lung", c["cancer_types"])
        self.assertEqual(c["cancer_types"]["Liver"]["training_lines"], 0)     # Liver is naturally unseen
        self.assertGreaterEqual(c["cancer_types"]["Liver"]["held_out_lines"], 1)
        self.assertEqual(set(c["transfer_pooled"]), {"Bowel", "Lung", "Pancreas"})

    def test_result_reproduces_v1_and_names_a_served_model(self):
        r = json.loads((EXP / "result.json").read_text())
        self.assertTrue(r["regression_vs_helios_shortlist_1"]["reproduces_helios_shortlist_1"])
        self.assertEqual(r["directions"]["decrease"]["scored_panel_gene_pairs"], 1782715)
        dec = r["directions"]["decrease"]["decisions"]
        self.assertIn(dec["served_model"], ("candidate_only", "cell_interaction"))
        # patient-derived and blood cancers report zero coverage
        src = r["directions"]["decrease"]["by_sample_source"]
        for absent in ("patient-derived tumor population", "blood cancer (Lymphoid or Myeloid lineage)"):
            self.assertEqual(src[absent]["panel_gene_pairs"], 0)

    def test_demonstration_cases_one_per_held_out_cancer_type(self):
        r = json.loads((EXP / "result.json").read_text())
        cases = r["demonstration_cases"]
        c = json.loads((EXP / "contexts.json").read_text())
        held = [t for t, v in c["cancer_types"].items() if v["held_out_lines"]]
        self.assertEqual(len({x["cancer_type"] for x in cases}), len(held))


class Structure(unittest.TestCase):
    def test_smiles_parses_and_name_is_rejected_as_structure(self):
        fp, scaf, is_smiles, _ = h2._structure("CC(=O)Oc1ccccc1C(=O)O")      # aspirin
        self.assertIsNotNone(fp)
        self.assertTrue(is_smiles)
        fp2, _, _, _ = h2._structure("not a molecule at all")
        self.assertIsNone(fp2)

    def test_load_profile_json_and_tsv(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            j = Path(d) / "p.json"; j.write_text('{"FOS": 6.1, "EGFR": 5.0}')
            self.assertEqual(h2._load_profile(j), {"FOS": 6.1, "EGFR": 5.0})
            t = Path(d) / "p.tsv"; t.write_text("gene\tvalue\nFOS\t6.1\nEGFR\t5.0\n")
            self.assertEqual(h2._load_profile(t), {"FOS": 6.1, "EGFR": 5.0})


@unittest.skipUnless(HAS_MODEL, "needs the fitted model under .data-cache (git-ignored); runs locally, skipped in CI")
class RankCommand(unittest.TestCase):
    def _run(self, argv):
        import io
        import contextlib
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            h2.command_rank(argparse.Namespace(**argv))
        return json.loads(buf.getvalue())

    def _args(self, **kw):
        base = dict(cell_line=None, profile=None, cancer_type=None, sample_source=h2.SAMPLE_SOURCE_CELL_LINE,
                    gene="FOS", readout="RNA", direction="decrease", dose="5.0", hours="24", candidates=None)
        base.update(kw)
        return base

    def test_validated_line_ranks(self):
        d = self._run(self._args(cell_line="A549", candidates="Docetaxel,Rapamycin,Tofacitinib"))
        self.assertEqual(d["validation"]["gate"], "rankable")
        self.assertEqual(d["validation"]["cancer_type_scope"], "validated")
        self.assertEqual(len(d["top_three"]), 3)
        self.assertEqual(d["served_model"], "candidate_only")

    def test_patient_derived_is_insufficient_and_keeps_label(self):
        import tempfile
        with tempfile.TemporaryDirectory() as dd:
            p = Path(dd) / "prof.json"; p.write_text('{"FOS": 6.0, "MYC": 7.0}')
            d = self._run(self._args(profile=str(p), cancer_type="Acute myeloid leukemia",
                                     sample_source="patient-derived tumor population",
                                     candidates="Docetaxel,Rapamycin"))
        self.assertEqual(d["validation"]["gate"], "insufficient")
        self.assertEqual(d["ranking_withheld"], "Insufficient evidence to rank")
        self.assertEqual(d["selection"]["cancer_type_as_entered"], "Acute myeloid leukemia")
        self.assertTrue(any("patient" in m for m in d["validation"]["missing_comparison"]))

    def test_import_unseen_cancer_type_preserves_label(self):
        """A correctly formatted profile with a never-seen cancer type imports and keeps the researcher's label."""
        import tempfile
        with tempfile.TemporaryDirectory() as dd:
            p = Path(dd) / "prof.json"; p.write_text('{"FOS": 6.0, "EGFR": 5.0, "TP53": 4.0}')
            d = self._run(self._args(profile=str(p), cancer_type="Adrenocortical carcinoma (unseen)",
                                     candidates="Docetaxel,Rapamycin,Tofacitinib"))
        self.assertEqual(d["selection"]["cancer_type_as_entered"], "Adrenocortical carcinoma (unseen)")
        self.assertIn(d["validation"]["cancer_type_scope"], ("transfer", "insufficient"))

    def test_smiles_candidate_ranks(self):
        d = self._run(self._args(cell_line="A549", candidates="Docetaxel,CC(=O)Oc1ccccc1C(=O)O"))
        names = [r["candidate"] for r in d.get("ranking", [])]
        self.assertIn("CC(=O)Oc1ccccc1C(=O)O", names)

    def test_non_rna_readout_insufficient(self):
        d = self._run(self._args(cell_line="A549", readout="protein", candidates="Docetaxel,Rapamycin"))
        self.assertEqual(d["validation"]["gate"], "insufficient")


def _v1_fixture(cell, cand, ccm, measured, line="L1", resolution=1e-6):
    P = {
        "panel": np.array(["P1"]), "category": np.array(["familiar_compound_unseen_line"]),
        "dose": np.array([5.0]), "line": np.array([line]),
        "compounds": np.array([[f"C{i}" for i in range(hs.PANEL_SIZE)]]),
        "bench": np.array(["G"]), "elig": np.ones((1, 1), bool), "withhold": np.zeros((1, 1), bool),
        "resolution": np.array([[resolution]]), "vline": np.array([line]),
        "pred_cell_aware": np.array([[cell]], dtype=np.float32),
        "pred_candidate_only": np.array([[cand]], dtype=np.float32),
        "pred_ccm": np.array([[ccm]], dtype=np.float32),
    }
    meas = {("P1", f"C{i}"): (np.array([measured[i]]), np.array([True])) for i in range(hs.PANEL_SIZE)}
    return P, meas


if __name__ == "__main__":
    unittest.main(verbosity=2)
