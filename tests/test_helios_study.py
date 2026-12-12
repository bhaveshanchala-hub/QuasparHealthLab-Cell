"""helios-response-1 on synthetic data only: label rules, the held-out test, the IGF1 rule and the records.

    python tests/test_helios_study.py
"""
import csv
import json
import os
import sys
import tempfile
import unittest
from collections import OrderedDict
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import helios_report  # noqa: E402
import helios_study as hs  # noqa: E402


def contig(barcode, chain, cdr3, umis=5, v="V1", j="J1", productive="True"):
    return dict(barcode=barcode, chain=chain, cdr3=cdr3, cdr3_nt=cdr3.lower(), umis=str(umis), v_gene=v, j_gene=j,
                productive=productive, contig_id=f"{barcode}_{chain}_{cdr3}")


def synthetic_cohort(patients=6, genes=400, cells=120, effect=0.0, seed=3, baseline_only=("LPL-006",)):
    """A Cohort with made-up counts. `effect` moves the first 40 genes at follow-up in every patient."""
    import scipy.sparse as sp
    rng = np.random.default_rng(seed)
    cohort = hs.Cohort.__new__(hs.Cohort)
    cohort.rehearsal = False
    names = [f"G{i:03d}" for i in range(genes)]
    for k, g in enumerate(("IGF1", "FOS", "MT-CO1", *hs.PLASMA_GENES, *hs.B_GENES)):
        names[-1 - k] = g
    cohort.symbols, cohort.index = names, {s: i for i, s in enumerate(names)}
    cohort.ensembl = [f"ENSG{i:011d}" for i in range(genes)]
    cohort.groups = OrderedDict()
    level = rng.gamma(2.0, 2.0, genes)
    for number, patient in enumerate(hs.PATIENTS[:patients]):
        own = level * np.exp(rng.normal(0, 0.3, genes))
        for when in hs.HASHTAG_TIME:
            if when == "follow-up" and patient in baseline_only:
                continue
            rate = own.copy()
            if when == "follow-up":
                rate[:40] *= 2.0 ** effect
            counts = rng.poisson(rate[:, None] * np.ones((1, cells)))
            pop = np.array([hs.MATURE_B] * (cells - 40) + [hs.PLASMA_LIKE] * 30 + [hs.INTERMEDIATE] * 10)
            igf1 = cohort.index["IGF1"]
            counts[igf1] = 0
            plasma = pop == hs.PLASMA_LIKE
            counts[igf1, plasma] = rng.random(plasma.sum()) < (0.6 if when == "follow-up" else 0.15)
            cohort.groups[(patient, when)] = OrderedDict(
                number=number, accession=f"GSM{number}{when[0]}", receptor_accession=f"GSMB{number}{when[0]}",
                prefix=f"GSM{number}{when[0]}_made_up", receptor_prefix=f"GSMB{number}{when[0]}_made_up",
                counts=sp.csc_matrix(counts), total=counts.sum(0), tumor=np.ones(cells, bool), pop=pop, cells=cells + 50)
    cohort.patients = [p for p in hs.PATIENTS[:patients]]
    return cohort


class LabelRules(unittest.TestCase):
    def test_hashtags_split_a_mixed_sample_and_set_aside_doublets(self):
        rng = np.random.default_rng(1)
        low, high = lambda n: rng.poisson(120, n), lambda n: rng.poisson(1800, n)  # noqa: E731
        h1 = np.concatenate([high(300), low(280), high(30), low(40)])
        h2 = np.concatenate([low(300), high(280), high(30), low(40)])
        when, cuts = hs.demux(h1, h2)
        self.assertEqual([int((when == k).sum()) for k in ("baseline", "follow-up", "both", "neither")],
                         [300, 280, 30, 40])
        self.assertTrue(all(2.1 < c < 3.2 for c in cuts))

    def test_hashtag_one_is_baseline_as_in_the_authors_readme(self):
        self.assertEqual(hs.HASHTAG_TIME, ("baseline", "follow-up"))

    def test_one_group_of_hashtag_counts_is_refused(self):
        with self.assertRaises(ValueError):
            hs.otsu(np.full(10, 2.0))

    def test_dominant_clone_and_the_light_chain_paired_with_it(self):
        rows = []
        for i in range(30):
            rows += [contig(f"t{i}", "IGH", "CTUMORW"), contig(f"t{i}", "IGK", "CLIGHTF")]
        for i in range(5):
            rows += [contig(f"n{i}", "IGH", f"CNORMAL{i}W"), contig(f"n{i}", "IGK", "CLIGHTF", v="V9")]
        rows += [contig("u", "IGH", "CJUNKW", productive="False"), contig("l", "IGK", "CLIGHTF"),
                 contig("x", "IGL", "COTHERF"), contig("t0", "IGH", "CLOWW", umis=1)]
        cells = hs.best_contigs(rows)
        self.assertNotIn("u", cells)                                       # unproductive contigs are ignored
        self.assertEqual(cells["t0"]["IGH"]["cdr3"], "CTUMORW")            # the contig with most UMIs wins
        clone = hs.dominant_clone(list(cells.values()))
        self.assertEqual((clone["heavy_cdr3"], clone["cells_with_this_heavy_chain"]), ("CTUMORW", 30))
        kind = lambda b: hs.receptor_kind(cells.get(b), clone["heavy_cdr3"], clone["light"])  # noqa: E731
        self.assertEqual([kind(b) for b in ("t1", "n1", "l", "x", "absent")],
                         ["heavy+light", "other", "light only", "other", "none"])
        self.assertEqual(hs.is_tumor(["heavy+light", "heavy", "light only", "other", "none"]).tolist(),
                         [True, True, True, False, False])
        self.assertEqual(hs.is_tumor(["heavy+light", "heavy", "light only"], strict=True).tolist(),
                         [True, False, False])

    def test_a_same_cdr3_light_chain_with_another_v_gene_is_not_the_clone(self):
        cell = {"L": contig("a", "IGK", "CLIGHTF", v="V9")}
        self.assertEqual(hs.receptor_kind(cell, "CTUMORW", ["V1", "J1", "clightf"]), "other")

    def test_populations_need_a_margin_and_a_floor(self):
        pop = hs.population(plasma=[2.0, 0.2, 1.2, 0.3, 0.9], b=[0.3, 2.0, 1.0, 0.6, 0.2])
        self.assertEqual(pop.tolist(), [hs.PLASMA_LIKE, hs.MATURE_B, hs.INTERMEDIATE, hs.INTERMEDIATE,
                                        hs.INTERMEDIATE])
        self.assertTrue(hs.in_population(hs.ALL_TUMOR, pop).all())

    def test_marker_genes_do_not_include_the_reproduced_gene(self):
        self.assertNotIn("IGF1", hs.PLASMA_GENES + hs.B_GENES)

    def test_the_value_is_log2_of_counts_per_ten_thousand(self):
        self.assertAlmostEqual(hs.log2cp10k(np.array([3.0, 9997.0]))[0], np.log2(4.0))
        self.assertEqual(hs.log2cp10k(np.zeros(3)).tolist(), [0, 0, 0])

    def test_the_baseline_split_is_fixed_and_disjoint(self):
        a, b = hs.split_cells(101, 2, (0, 0)), hs.split_cells(101, 2, (0, 0))
        self.assertEqual(a.tolist(), b.tolist())
        self.assertEqual([(a == k).sum() for k in (0, 1, -1)], [50, 50, 1])
        self.assertNotEqual(a.tolist(), hs.split_cells(101, 2, (1, 0)).tolist())


class HeldOutTest(unittest.TestCase):
    def test_no_follow_up_of_the_held_out_patient_reaches_its_prediction(self):
        rng = np.random.default_rng(0)
        x, y = rng.normal(size=(5, 60)), rng.normal(size=(5, 60))
        base, _ = hs.predict(x, y)
        changed = y.copy()
        changed[2] += 100
        other, _ = hs.predict(x, changed)
        for name in hs.PREDICTORS:
            np.testing.assert_allclose(base[name][2], other[name][2])       # patient 2's own change is unused
            if name != "zero_change":
                self.assertFalse(np.allclose(base[name][0], other[name][0]))

    def test_the_cohort_mean_is_the_other_patients_mean(self):
        y = np.arange(12.0).reshape(4, 3)
        out, _ = hs.predict(np.zeros((4, 3)), y)
        np.testing.assert_allclose(out["cohort_mean_change"][0], y[1:].mean(0))
        np.testing.assert_allclose(out["zero_change"], 0)

    def test_a_planted_personal_effect_is_found_and_reported_as_a_win(self):
        rng = np.random.default_rng(5)
        x = rng.normal(5, 1, size=(8, 300))
        half_b = x + rng.normal(0, 0.05, size=x.shape)
        follow = half_b - 0.6 * (x - x.mean(0)) + rng.normal(0, 0.05, size=x.shape)
        rows, summary, _ = hs.held_out_test(x, half_b, follow, [f"P{i}" for i in range(8)])
        self.assertEqual(summary["reading"], "personal_model_lower_error_than_both_baselines")
        self.assertTrue(all(-0.7 < rows[p]["personal_slope"] < -0.5 for p in rows))
        self.assertEqual(summary["paired_difference_in_error"]["personal_baseline_minus_zero_change"]
                         ["patients_where_personal_is_lower"], 8)

    def test_with_no_change_zero_change_wins(self):
        rng = np.random.default_rng(6)
        x = rng.normal(5, 1, size=(7, 300))
        rows, summary, _ = hs.held_out_test(x, x + rng.normal(0, 0.1, x.shape), x + rng.normal(0, 0.1, x.shape),
                                            [f"P{i}" for i in range(7)])
        self.assertEqual(summary["reading"], "personal_model_lost_to_zero_change")
        self.assertEqual(summary["zero_change"]["coverage"], 0.0)
        self.assertIsNone(summary["zero_change"]["direction_accuracy"])

    def test_a_shared_change_is_won_by_the_other_patients_mean(self):
        rng = np.random.default_rng(7)
        x = rng.normal(5, 1, size=(7, 300))
        shift = rng.normal(0, 1, 300)
        rows, summary, _ = hs.held_out_test(x, x.copy(), x + shift + rng.normal(0, 0.1, x.shape),
                                            [f"P{i}" for i in range(7)])
        self.assertEqual(summary["best_baseline"], "cohort_mean_change")
        self.assertFalse(summary["personal_model_beats_both_baselines"])
        self.assertGreater(summary["cohort_mean_change"]["direction_accuracy"], 0.95)

    def test_direction_is_scored_only_above_the_noise_threshold(self):
        y = np.array([1.0, -1.0, 0.2, -0.3, 2.0])
        p = {"zero_change": np.zeros(5), "cohort_mean_change": np.array([0.5, 0.5, 0.5, 0.5, 0.05]),
             "personal_baseline": np.array([0.5, -0.5, -0.5, 0.5, 0.5])}
        row = hs.score_patient(y, p, noise=0.5)
        self.assertEqual(row["genes_changed"], 3)
        self.assertEqual(row["cohort_mean_change"]["direction_calls"], 2)   # 0.05 is below the call threshold
        self.assertAlmostEqual(row["cohort_mean_change"]["coverage"], 2 / 3, places=3)
        self.assertEqual(row["cohort_mean_change"]["direction_accuracy"], 0.5)
        self.assertEqual(row["personal_baseline"]["direction_accuracy"], 1.0)
        self.assertEqual(row["zero_change"]["direction_calls"], 0)
        self.assertAlmostEqual(row["zero_change"]["mean_absolute_error"], np.abs(y).mean(), places=4)

    def test_the_noise_threshold_never_drops_below_the_floor(self):
        self.assertEqual(hs.noise_threshold(np.zeros(100), np.full(100, 0.1)), hs.NOISE_FLOOR)
        self.assertAlmostEqual(hs.noise_threshold(np.zeros(100), np.full(100, 0.9)), 0.9)

    def test_every_patient_counts_once(self):
        def row(e):
            return {name: dict(mean_absolute_error=e[i], coverage=1.0, direction_accuracy=1.0,
                               correct_share_of_changed=1.0, direction_calls=5) for i, name in enumerate(hs.PREDICTORS)}
        rows = OrderedDict(A=row((1.0, 1.0, 1.0)), B=row((3.0, 5.0, 2.0)))
        summary = hs.summarize(rows, draws=200)
        self.assertEqual(summary["zero_change"]["mean_absolute_error"], 2.0)
        self.assertEqual(summary["personal_baseline"]["mean_absolute_error"], 1.5)
        self.assertEqual(summary["reading"], "personal_model_not_separable_from_zero_change")

    def test_eligible_genes_need_counts_in_every_patient(self):
        counts = np.array([[10, 50, 9, 80], [30, 10, 40, 80]])
        keep = hs.eligible_genes(counts, excluded=[False, False, False, True])
        self.assertEqual(keep.tolist(), [True, True, False, False])

    def test_the_committed_inputs_round_trip(self):
        rng = np.random.default_rng(2)
        values = [rng.normal(size=(3, 5)).round(5) for _ in range(3)]
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "inputs.csv"
            hs.write_inputs(path, dict(genes=list("ABCDE"), patients=["P1", "P2", "P3"], values=values))
            back = hs.read_inputs(path)
        self.assertEqual((back["genes"], back["patients"]), (list("ABCDE"), ["P1", "P2", "P3"]))
        for a, b in zip(values, back["values"]):
            np.testing.assert_allclose(a, b, atol=1e-5)


class Igf1Rule(unittest.TestCase):
    @staticmethod
    def pooled(before, after, p):
        make = lambda pct, mean: dict(cells=100, percent_expressing=pct, mean_ln1p_cp10k=mean)  # noqa: E731
        return dict(baseline=make(*before), follow_up=make(*after), p_value=p)

    def test_the_four_verdicts(self):
        quiet = self.pooled((0.1, 0.001), (0.2, 0.002), 0.6)
        up = self.pooled((20, 0.3), (30, 0.5), 0.018)
        self.assertEqual(hs.igf1_verdict(up, quiet), "reproduced")
        self.assertEqual(hs.igf1_verdict(self.pooled((20, 0.3), (30, 0.5), 0.2), quiet),
                         "same_direction_not_significant")
        self.assertEqual(hs.igf1_verdict(self.pooled((30, 0.5), (20, 0.3), 0.01), quiet),
                         "not_reproduced_in_plasma_like")
        self.assertEqual(hs.igf1_verdict(up, self.pooled((5, 0.1), (6, 0.1), 0.6)), "not_reproduced_mature_b_differs")
        empty = self.pooled((None, None), (None, None), None)
        empty["baseline"]["cells"] = 0
        self.assertEqual(hs.igf1_verdict(empty, quiet), "not_evaluable_no_cells")

    def test_rank_sum(self):
        self.assertIsNone(hs.rank_sum([], [1.0]))
        self.assertIsNone(hs.rank_sum([0.0, 0.0], [0.0]))
        self.assertLess(hs.rank_sum(np.zeros(40), np.ones(40)), 1e-6)

    def test_the_summary_counts_cells_and_umis(self):
        s = hs.igf1_summary([0, 2, 0, 1], [10000, 10000, 10000, 10000])
        self.assertEqual((s["cells"], s["cells_expressing"], s["percent_expressing"], s["igf1_umis"]), (4, 2, 50.0, 3))
        self.assertAlmostEqual(s["pooled_log2_cp10k"], np.log2(1 + 0.75), places=4)


class WholeRun(unittest.TestCase):
    """The run step end to end on a made-up cohort, without touching the study's records."""

    @classmethod
    def setUpClass(cls):
        cls.cohort = synthetic_cohort(effect=1.0)
        freeze = dict(sha256="0" * 64, frozen_utc="2026-01-01T00:00:00Z")
        cls.prediction, cls.inputs, cls.reproduction, cls.trace = hs.analyse(
            cls.cohort, freeze, make=lambda **kw: cls.cohort)

    def test_baseline_only_patient_is_listed_not_scored(self):
        t = self.prediction["tests"]["primary"]
        self.assertEqual(t["patients_not_evaluable"], {"LPL-006": "follow-up unavailable"})
        self.assertEqual(t["patients_evaluable"], hs.PATIENTS[:5])
        self.assertEqual((t["patients_with_both_time_points"], t["coverage"]), (5, 1.0))

    def test_marker_and_mitochondrial_genes_are_not_scored(self):
        genes = set(self.inputs["primary"]["genes"])
        self.assertFalse(genes & ({"MT-CO1"} | set(hs.PLASMA_GENES) | set(hs.B_GENES)))

    def test_a_change_shared_by_all_patients_goes_to_the_other_patients_mean(self):
        summary = self.prediction["tests"]["primary"]["summary"]
        self.assertEqual(summary["best_baseline"], "cohort_mean_change")
        self.assertLess(summary["cohort_mean_change"]["mean_absolute_error"],
                        summary["zero_change"]["mean_absolute_error"])

    def test_too_few_cells_is_not_evaluable(self):
        cohort = synthetic_cohort(cells=85)                              # 45 mature B cells: halves of 22
        record, inputs = hs.run_test(cohort, hs.MATURE_B)
        self.assertIsNone(inputs)
        self.assertTrue(record["status"].startswith("not run"))
        self.assertIn("too few cells", record["patients_not_evaluable"]["LPL-001"])

    def test_the_reproduction_is_labelled_and_reports_both_populations(self):
        self.assertTrue(self.reproduction["label"].startswith("REPRODUCTION"))
        self.assertEqual(self.reproduction["verdict"], "reproduced")
        plasma = self.reproduction["result"][hs.PLASMA_LIKE]
        self.assertEqual(plasma["pooled_over_patients"]["baseline"]["cells"], 150)        # 5 paired patients x 30
        self.assertEqual(len(plasma["patients_percent_expressing_up"]), 5)
        self.assertEqual(self.reproduction["result"][hs.MATURE_B]["pooled_over_patients"]["baseline"]["igf1_umis"], 0)
        self.assertEqual(set(self.reproduction["sensitivity"]), {
            "margin_0.25", "margin_1.0", "tumor_needs_heavy_and_light_chain", "lpl002_published_target_clone"})

    def test_the_trace_row_adds_up(self):
        row = self.trace["rows"][0]
        for when in ("baseline", "follow_up"):
            s = row[when]
            self.assertAlmostEqual(
                s["value"], np.log2(1 + 1e4 * s["gene_umis_in_population"] / s["all_umis_in_population"]), places=4)
        self.assertAlmostEqual(row["signed_change"], row["follow_up"]["value"] - row["baseline"]["value"], places=3)

    def test_the_example_holds_aggregates_only_and_marks_missing_follow_up_by_absence(self):
        with tempfile.TemporaryDirectory() as d:
            info = hs.example_files(self.cohort, set(self.inputs["primary"]["genes"]), out_dir=d)
            with open(Path(d) / "manifest.csv", newline="") as f:
                manifest = list(csv.DictReader(f))
            with open(Path(d) / "expression.csv", newline="") as f:
                expression = list(csv.reader(f))
        self.assertEqual(info["measurements"], (5 * 2 + 1) * 3)
        self.assertEqual({m["time_point"] for m in manifest if m["patient_id"] == "LPL-006"}, {"pre-vaccine"})
        self.assertEqual({m["unit"] for m in manifest}, {hs.UNIT})
        self.assertEqual(len(expression[0]) - 1, info["measurements_with_cells"])
        self.assertIn("IGF1", [row[0] for row in expression])
        self.assertNotIn("barcode", ",".join(manifest[0]))

    def test_the_results_page_renders(self):
        labels = dict(geo_patients=9, patients_with_both_time_points=list("abcdefgh"), baseline_only=["LPL-006"],
                      lpl008_hashtags={"baseline": 1, "follow-up": 2, "both": 3, "neither": 4}, minimum_cells=25,
                      pairs_with_enough_cells={hs.MATURE_B: dict(pairs=6)})
        page = helios_report.results_markdown(labels, self.reproduction, self.prediction, self.trace)
        for text in ("REPRODUCTION", "Held-out prediction test (exploratory)", "One row traced to its source",
                     "Zero change", "LPL-001"):
            self.assertIn(text, page)
        json.dumps(self.prediction, allow_nan=False)
        json.dumps(self.reproduction, allow_nan=False)


class Records(unittest.TestCase):
    """The committed records, when they exist."""

    def test_the_plan_matches_the_code(self):
        if hs.PLAN.exists():
            self.assertEqual(hs.read_json(hs.PLAN), json.loads(json.dumps(hs.plan_record())))

    def test_nothing_changed_after_the_freeze(self):
        if hs.FREEZE.exists():
            hs.verify_freeze(local=False)

    def test_the_rehearsal_found_no_change(self):
        if hs.REHEARSAL.exists():
            rehearsal = hs.read_json(hs.REHEARSAL)
            for key in hs.TEST_POPULATIONS:
                self.assertEqual(rehearsal[key]["summary"]["lowest_error"], "zero_change")

    def test_the_result_names_the_freeze_and_recomputes_from_the_committed_aggregates(self):
        if not hs.PREDICTION.exists():
            return
        result = hs.read_json(hs.PREDICTION)
        self.assertEqual(result["freeze_sha256"], hs.sha256_file(hs.FREEZE))
        self.assertEqual(hs.read_json(hs.REPRODUCTION)["freeze_sha256"], hs.sha256_file(hs.FREEZE))
        self.assertIn("EXPLORATORY", result["status"])
        for key in hs.TEST_POPULATIONS:
            t = result["tests"][key]
            if t["status"] != "run":
                continue
            inputs = hs.read_inputs(Path(str(hs.PREDICTION_INPUTS).format(key=key)))
            self.assertEqual(inputs["patients"], t["patients_evaluable"])
            rows, summary, _ = hs.held_out_test(*inputs["values"], inputs["patients"])
            self.assertEqual(summary["reading"], t["summary"]["reading"])
            for name in hs.PREDICTORS:
                self.assertAlmostEqual(summary[name]["mean_absolute_error"],
                                       t["summary"][name]["mean_absolute_error"], delta=2e-4)
                for p in inputs["patients"]:
                    self.assertAlmostEqual(rows[p][name]["mean_absolute_error"],
                                           t["patients"][p][name]["mean_absolute_error"], delta=2e-4)

    def test_no_per_cell_data_is_committed(self):
        for path in list(hs.EXP.glob("*")) + list(hs.EXAMPLE.glob("*")):
            text = path.read_text()
            self.assertNotRegex(text, r"[ACGT]{16}-1", path.name)           # no 10x cell barcodes

    def test_the_labels_record_counts_pairs(self):
        if hs.LABELS.exists():
            labels = hs.read_json(hs.LABELS)
            self.assertEqual(labels["geo_patients"], 9)
            self.assertEqual(labels["baseline_only"], ["LPL-006"])
            self.assertEqual(len(labels["patients_with_both_time_points"]), 8)
            self.assertTrue(all(f["geo_record_matches_file_name"] for f in labels["files"]))


if __name__ == "__main__":
    unittest.main(verbosity=1)
