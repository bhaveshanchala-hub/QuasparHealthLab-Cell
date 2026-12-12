"""Checks for the within-tissue RNA experiment (src/within_tissue_rna.py), on synthetic data only.

No GDSC2 label, prediction file or raw archive is read. The checks show that
pairs are formed only within one drug, dose and tissue and never within one
donor; that a pair scores 1, 0 or 0.5 as the plan says and equal labels are not
scored; that E1, constant within a tissue, scores exactly 0.5; that the
decision follows the interval (planted RNA signal: helps; none: not
demonstrated; reversed: worse; too few compounds or donors: insufficient
evidence); that the bootstrap weights a pair by its two donors' draw counts;
that the shuffled and planted controls behave; and that per-plate values
rebuilt from a raw file reproduce external test 1's labels and give the
replicate ceiling.
"""

import copy
import json
import math
import sys
import tempfile
import unittest
from collections import OrderedDict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import external_test as xt  # noqa: E402
import within_tissue_rna as wt  # noqa: E402

PLAN = wt.load_plan()


def small_plan():
    plan = copy.deepcopy(PLAN)
    plan["primary"]["decision"]["minimum_compounds"] = 5
    plan["primary"]["decision"]["minimum_donor_groups"] = 20
    return plan


def table(scenario, seed=0, **kw):
    cohort, predictions, labels = wt.synthetic_inputs(scenario, seed=seed, **kw)
    return wt.Table(cohort, predictions, labels)


class Plan(unittest.TestCase):
    def test_plan_states_the_question_comparison_and_decision_before_any_result(self):
        self.assertEqual(PLAN["format"], wt.PLAN_FORMAT)
        self.assertIn("same tissue", PLAN["question"])
        self.assertIn("same known drug at the same dose", PLAN["question"])
        self.assertEqual(PLAN["primary"]["comparison"], "E2_expression minus E1_tissue, on the same pairs")
        decision = PLAN["primary"]["decision"]
        self.assertEqual((decision["minimum_compounds"], decision["minimum_donor_groups"]), (30, 200))
        self.assertEqual((PLAN["primary"]["uncertainty"]["draws"], PLAN["primary"]["uncertainty"]["seed"]),
                         (2000, 20261203))
        self.assertIn("not run again", PLAN["data"]["labels"]["note"])


class Pairs(unittest.TestCase):
    def test_pairs_stay_within_drug_dose_and_tissue_and_never_within_a_donor(self):
        t = table("none", compounds=2, doses=2, per_lineage=6, shared_donors=2)
        I, J, skipped = t.pairs()
        self.assertTrue(len(I) > 0)
        self.assertTrue(np.all(t.stratum[I] == t.stratum[J]))
        self.assertTrue(np.all(t.donor[I] != t.donor[J]))
        # Each stratum holds 6 lines, two of them from one donor: 15 pairs, 1 not formed.
        self.assertEqual(skipped, len(t.strata))
        self.assertEqual(len(I), 14 * len(t.strata))
        for i, j in zip(I[:50], J[:50]):
            a, b = t.rows[i], t.rows[j]
            self.assertEqual((a["gdsc_drug_id"], a["gdsc_conc_uM"], a["oncotree_lineage"]),
                             (b["gdsc_drug_id"], b["gdsc_conc_uM"], b["oncotree_lineage"]))

    def test_pair_scores_agree_disagree_tie_and_equal_labels(self):
        p = np.array([0.0, 1.0, 1.0 + 1e-12, -1.0])
        y = np.array([0.0, 2.0, 2.0, 2.0])
        I, J = np.array([0, 0, 1, 1]), np.array([1, 3, 2, 3])
        score, scored = wt.pair_scores(p, y, I, J)
        # (0,1): both rise: agree. (0,3): prediction falls, label rises: disagree.
        # (1,2): prediction tie (1e-12 <= 1e-9) but equal labels: not scored. (1,3): equal labels: not scored.
        self.assertEqual(score.tolist()[:2], [1.0, 0.0])
        self.assertEqual(scored.tolist(), [True, True, False, False])
        score, _ = wt.pair_scores(np.array([0.0, 1e-10]), np.array([0.0, 1.0]), np.array([0]), np.array([1]))
        self.assertEqual(score.tolist(), [0.5])

    def test_each_compound_is_one_vote(self):
        score = np.array([1.0, 1.0, 1.0, 0.0])
        compound = np.array([0, 0, 0, 1])
        self.assertEqual(wt.macro(score, np.ones(4), compound, 2), (0.5, 2))
        self.assertEqual(wt.macro(score, np.array([1.0, 1.0, 1.0, 0.0]), compound, 2), (1.0, 1))


class Decision(unittest.TestCase):
    def run_scenario(self, scenario, plan=None, **kw):
        return wt.analyze(table(scenario, seed=3, **kw), plan or small_plan(), n_boot=200, seed=4, log=None)

    def test_e1_ties_every_same_tissue_pair(self):
        r = self.run_scenario("rna")
        self.assertEqual(r["e1_pairs_not_tied"], 0)
        self.assertEqual(r["primary"]["E1_tissue"]["value"], 0.5)
        self.assertEqual(r["primary"]["E0_dose_median"]["value"], 0.5)

    def test_planted_rna_signal_helps_none_is_not_demonstrated_and_reversed_is_worse(self):
        helps = self.run_scenario("rna")["primary"]
        none = self.run_scenario("none")["primary"]
        worse = self.run_scenario("reversed")["primary"]
        self.assertEqual(helps["decision"], "RNA helps order same-tissue pairs")
        self.assertGreater(helps["E2_expression_minus_E1_tissue"]["interval_95"][0], 0)
        self.assertEqual(none["decision"], "not demonstrated")
        self.assertEqual(worse["decision"], "RNA orders same-tissue pairs worse than a tie")
        self.assertAlmostEqual(helps["E2_expression_minus_E1_tissue"]["value"],
                               helps["E2_expression"]["value"] - 0.5, places=12)

    def test_too_few_compounds_or_donors_is_insufficient_evidence_whatever_the_interval(self):
        r = self.run_scenario("rna", plan=PLAN)["primary"]
        self.assertEqual(r["decision"], "insufficient evidence")
        self.assertTrue(any("minimum 30" in reason for reason in r["decision_reasons"]))
        self.assertTrue(any("minimum 200" in reason for reason in r["decision_reasons"]))

    def test_controls_shuffled_is_near_a_tie_and_planted_is_above_it(self):
        r = self.run_scenario("none")
        self.assertLess(abs(r["controls"]["shuffled_E2"]["mean"] - 0.5), 0.03)
        planted = r["controls"]["planted"]["E2_expression"]
        self.assertGreater(planted["interval_95"][0], 0.55)

    def test_secondary_subsets_and_per_compound_rows(self):
        r = self.run_scenario("rna")
        names = set(r["secondary"])
        for name in ("size:0-0.25", "size:0.25-1", "size:1-inf", "dose:code 0", "dose:other codes",
                     "lineage:Lung", "donors:frozen_holdout", "donors:not_in_prism_split", "floor -5"):
            self.assertIn(name, names)
        self.assertEqual(len(r["per_compound"]["rows"]), 12)
        self.assertTrue(all(row["interval_95"] for row in r["per_compound"]["rows"]))
        self.assertIsNone(r["published_pair"])
        self.assertIn("RNA helps", wt.markdown({**r, "question": PLAN["question"],
                                                "development_note": PLAN["limits"][0]}))


class Bootstrap(unittest.TestCase):
    def test_a_pair_weighs_the_product_of_its_donors_draw_counts(self):
        t = table("none", compounds=1, doses=1, lineages=("Lung",), per_lineage=4, shared_donors=0)
        I, J, _ = t.pairs()
        score = np.arange(len(I), dtype=np.float64) % 2
        subset = wt.Subset("x", np.ones(len(I), bool), I, J, t, OrderedDict(s=score), len(t.compounds))
        counts = np.array([2, 1, 0, 3])          # donor 2 not drawn; donor 0 twice; donor 3 three times
        subset.draw(counts)
        w = counts[t.donor[I]] * counts[t.donor[J]]
        self.assertAlmostEqual(subset.draws["s"][0], float((w * score).sum() / w.sum()), places=12)
        self.assertTrue(np.all(t.donor[I] != t.donor[J]))


class ReplicatePlates(unittest.TestCase):
    def test_per_plate_rebuild_reproduces_the_labels_and_gives_a_ceiling(self):
        cohort, predictions, _ = wt.synthetic_inputs("rna", seed=5, compounds=2, doses=1, per_lineage=8)
        rng = np.random.default_rng(6)
        truth = {r["row_id"]: float(rng.normal(-0.5, 0.6)) for r in cohort}
        plan = json.loads(xt.PLAN_PATH.read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as tmp:
            first = xt.write_synthetic_raw(Path(tmp) / "a.csv", cohort, truth, seed=7, noise=0.05)
            second = xt.write_synthetic_raw(Path(tmp) / "b.csv", cohort, truth, seed=8, noise=0.05)
            lines = first.read_text().splitlines()
            for line in second.read_text().splitlines()[1:]:     # a second plate per cell line, renamed
                fields = line.split(",")
                fields[1], fields[2] = "T" + fields[1][1:], "9" + fields[2]
                lines.append(",".join(fields))
            raw = Path(tmp) / "raw.csv"
            raw.write_text("\n".join(lines) + "\n")
            labels, _ = xt.build_labels(raw, cohort, plan, [-5])
            plates = wt.build_plate_values(raw, cohort, plan["labels"])
        self.assertTrue(all(len(p) == 2 for p in plates.values()))
        check = wt.check_plates(plates, labels)
        self.assertEqual({v["largest_difference"] for v in check.values()}, {0.0})
        self.assertEqual({v["rows_missing"] for v in check.values()}, {0})
        some = next(iter(plates.values()))
        a, b = wt.halves(some, -10)
        self.assertEqual((a, b), (wt.plate_log2(sorted(some)[0][1], -10), wt.plate_log2(sorted(some)[1][1], -10)))
        t = wt.Table(cohort, predictions, labels, plates=plates)
        r = wt.analyze(t, small_plan(), n_boot=50, seed=1, log=None)
        ceiling = r["replicate_ceiling"]
        self.assertEqual(ceiling["rows_with_two_or_more_plates"], len(cohort))
        r_value = ceiling["half_agreement"]["value"]
        self.assertGreater(r_value, 0.8)          # two plates of the same truth, 5% noise
        self.assertAlmostEqual(ceiling["ceiling"]["value"], (1 + math.sqrt(2 * r_value - 1)) / 2, places=12)

    def test_one_plate_has_no_halves(self):
        self.assertIsNone(wt.halves([("S1", [0.5])], -10))


if __name__ == "__main__":
    unittest.main(verbosity=1)
