"""The challenger ordering: its machinery, its guards, and the split it is not allowed to re-derive.

    python tests/test_candidate_ranking.py

The arithmetic is tested on synthetic tables where the right answer is known by construction, so a
passing suite says the pipeline does what the plan says, not that a number came out nice. The checks
against the real release run only when the cache is present and skip otherwise — except the split
digest, which is a constant from the plan and is checked against the recomputation whenever the data
is there, because a split that drifts invalidates everything downstream.

What is deliberately NOT tested here: whether the challenger wins. That is a measurement, it is
recorded in `docs/candidate-ranking-result.md`, and a test that asserted a particular result would be
a test of the data rather than of the code.
"""
import json
import os
import shutil
import sys
import tempfile
import unittest
from collections import OrderedDict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import improve_dataset as improve      # noqa: E402
import candidate_ranking as ranking    # noqa: E402

SCREENED_HEADER = ["Sample", "Patient", "HLA_allele", "Norm_peptide", "Mut_peptide",
                   "Mut_MHCrank_EL", "Genomic_Position", "Gene_Symbol", "Expression_Level",
                   "cohort", "identity", "response", "validation"]
FEATURE_HEADER = (["Patient", "HLA_allele", "Mut_peptide", "Genomic_Position"]
                  + list(ranking.FEATURES))

PEPTIDES = "ACDEFGHIKLMNPQRSTVWY"


def rows_for(cohorts, targets_each=6, positives_each=2):
    """A synthetic screen: every patient has `targets_each` mutations, the first few positive."""
    screened, features = [], []
    for cohort, patients in cohorts.items():
        for patient in patients:
            for n in range(targets_each):
                peptide = (PEPTIDES[n % len(PEPTIDES)] * 4 + patient[-1] * 2 + "LV")[:9]
                position = "chr1:%d" % (1000 + 10 * n)
                positive = n < positives_each
                # The signal is in the binding rank: positives bind better.
                rank = 0.05 + 0.02 * n if positive else 0.9 + 0.05 * n
                screened.append([
                    "S-" + patient, patient, "HLA-A02:01", peptide.replace("L", "M"), peptide,
                    "%.4f" % rank, position, "GENE%d" % n, "%.1f" % (10 + n),
                    cohort, "1" if positive else "0", "yes" if positive else "no", "yes"])
                features.append([
                    patient, "HLA-A02:01", peptide, position,
                    "%.4f" % rank, "%.4f" % (rank * 2), "%.1f" % (10 + n),
                    "%.2f" % (0.3 if positive else 0.1), "%d" % (40 + n),
                    "%.2f" % (0.4 if positive else 0.2), "%.3f" % (0.9 - 0.01 * n),
                    "%.3f" % (0.8 + 0.001 * n)])
    return screened, features


def write(path, header, rows):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(value) for value in row) + "\n")


class Fixture(unittest.TestCase):
    """Two cohorts of four patients, so both arms of the split are non-empty."""

    cohorts = OrderedDict([("melanoma", ["P1", "P2", "P3", "P4"]),
                           ("bladder", ["P5", "P6", "P7", "P8"])])

    def setUp(self):
        self.folder = tempfile.mkdtemp(prefix="ranking-")
        self.addCleanup(shutil.rmtree, self.folder, True)
        screened, features = rows_for(self.cohorts)
        write(os.path.join(self.folder, improve.SCREENED), SCREENED_HEADER, screened)
        write(os.path.join(self.folder, improve.FEATURES), FEATURE_HEADER, features)
        write(os.path.join(self.folder, improve.UNSCREENED),
              [c for c in SCREENED_HEADER if c not in improve.SEALED],
              [["1"] + [r[i] for i, c in enumerate(SCREENED_HEADER)
                        if c not in improve.SEALED] for r in screened[:2]])
        write(os.path.join(self.folder, improve.CEDAR),
              ["HLA_allele", "Norm_peptide", "Mut_peptide", "response",
               "NetMHCExp", "Foreignness", "Expression"],
              [["1", "HLA-A02:01", "AAAAMAAAV", "AAAALAAAL", "1", "0.4", "0", "0.1"]])
        self.prints = OrderedDict(
            (name, (os.path.getsize(os.path.join(self.folder, name)),
                    improve._digest(os.path.join(self.folder, name))))
            for name in (improve.SCREENED, improve.UNSCREENED,
                         improve.FEATURES, improve.CEDAR))

    def screened(self, **kw):
        return improve.screened(self.folder, fingerprints=self.prints, **kw)


class Splitting(Fixture):
    def test_whole_patients_go_to_one_arm_and_the_shares_are_as_planned(self):
        arms = ranking.split(self.screened())
        self.assertEqual(len(arms), 8)
        per_cohort = OrderedDict()
        for meta in arms.values():
            per_cohort.setdefault(meta["cohort"], []).append(meta["arm"])
        for cohort, found in per_cohort.items():
            self.assertEqual(found.count(ranking.SEALED), 2, cohort)   # ceil(0.3 * 4)
            self.assertEqual(found.count(ranking.DEVELOPMENT), 2, cohort)

    def test_the_split_depends_only_on_the_patient_code(self):
        first = ranking.split(self.screened())
        shuffled = list(reversed(self.screened()))
        self.assertEqual(ranking.split(shuffled), first, "row order must not move a patient")

    def test_a_split_that_does_not_match_the_plan_is_refused(self):
        arms = ranking.split(self.screened())
        with self.assertRaises(improve.Refused) as caught:
            ranking.check_split(arms)
        self.assertIn("recorded in the plan", str(caught.exception))

    def test_folds_hold_whole_patients_and_do_not_depend_on_order(self):
        patients = ["P%d" % n for n in range(1, 13)]
        folds = ranking.fold_of(patients)
        self.assertEqual(sorted(folds), sorted(patients))
        self.assertEqual(ranking.fold_of(list(reversed(patients))), folds)
        counts = OrderedDict()
        for fold in folds.values():
            counts[fold] = counts.get(fold, 0) + 1
        self.assertEqual(len(counts), ranking.FOLDS)
        self.assertLessEqual(max(counts.values()) - min(counts.values()), 1,
                             "the folds stay balanced to within one patient")


class Targets(Fixture):
    def features(self):
        return improve.features(self.folder, fingerprints=self.prints)

    def test_the_representative_row_is_the_best_binding_one(self):
        rows = self.features()
        extra = OrderedDict(rows[0])
        extra["Mut_peptide"] = "ZZZZZZZZZ"
        extra["RankEL"] = "0.0001"                    # same mutation, better binding
        reps = ranking.representatives(rows + [extra])
        target = ranking.target_key(rows[0])
        self.assertEqual(reps[rows[0]["Patient"]][target]["Mut_peptide"], "ZZZZZZZZZ")

    def test_the_wrong_table_is_refused_rather_than_ordered_by_the_tie_rule(self):
        """The screened table spells the binding column differently; a silent tie-only order is
        indistinguishable from a working one, so it is refused instead."""
        with self.assertRaises(improve.Refused) as caught:
            ranking.representatives(self.screened())
        self.assertIn("Mut_MHCrank_EL", str(caught.exception))

    def test_a_tie_is_broken_by_peptide_then_position_not_by_row_order(self):
        rows = self.features()
        first = OrderedDict(rows[0]); first["Mut_peptide"] = "BBBBBBBBB"
        second = OrderedDict(rows[0]); second["Mut_peptide"] = "AAAAAAAAA"
        reps = ranking.representatives([first, second])
        target = ranking.target_key(first)
        self.assertEqual(reps[first["Patient"]][target]["Mut_peptide"], "AAAAAAAAA")
        reps = ranking.representatives([second, first])
        self.assertEqual(reps[second["Patient"]][target]["Mut_peptide"], "AAAAAAAAA")

    def test_the_target_key_is_the_same_shape_the_labels_use(self):
        """The join that silently returned nothing, the first time this ran."""
        rows = self.screened()
        grouped = improve.targets(rows)
        patient = rows[0]["Patient"]
        self.assertIn(ranking.target_key(rows[0]), grouped[patient])

    def test_transforms_are_the_ones_the_plan_declares(self):
        reps = ranking.representatives(improve.features(self.folder, fingerprints=self.prints))
        index, matrix, missing = ranking.design(reps)
        self.assertEqual(matrix.shape[1], len(ranking.FEATURES))
        self.assertEqual([gaps for gaps in missing if gaps], [])
        row = reps[index[0][0]][index[0][1]]
        position = list(ranking.FEATURES).index("Expression")
        self.assertAlmostEqual(matrix[0][position], np.log1p(float(row["Expression"])))
        position = list(ranking.FEATURES).index("RankEL")
        self.assertAlmostEqual(matrix[0][position], np.log(float(row["RankEL"])))

    def test_an_unreadable_feature_is_marked_missing_not_guessed(self):
        rows = improve.features(self.folder, fingerprints=self.prints)
        rows[0]["Expression"] = "not a number"
        reps = ranking.representatives(rows)
        index, matrix, missing = ranking.design(reps)
        flagged = [gaps for gaps in missing if gaps]
        self.assertEqual(flagged, [["Expression"]])


class Model(unittest.TestCase):
    def test_the_fit_is_deterministic_to_the_last_bit(self):
        rng = np.random.default_rng(7)
        x = rng.normal(size=(200, 3))
        y = (x[:, 0] + rng.normal(scale=0.3, size=200) > 0).astype(float)
        first, second = ranking.fit(x, y, 1.0), ranking.fit(x, y, 1.0)
        self.assertTrue(np.array_equal(first, second))

    def test_the_weights_follow_the_signal_and_shrink_with_the_penalty(self):
        rng = np.random.default_rng(11)
        x = rng.normal(size=(600, 2))
        y = (2.0 * x[:, 0] + rng.normal(scale=0.5, size=600) > 0).astype(float)
        light = ranking.fit(x, y, 0.01)
        heavy = ranking.fit(x, y, 1000.0)
        self.assertGreater(light[1], 1.0, "the informative feature carries a positive weight")
        self.assertLess(abs(light[2]), abs(light[1]))
        self.assertLess(abs(heavy[1]), abs(light[1]), "more penalty, smaller weights")

    def test_predictions_use_the_stored_transform_not_the_calling_data(self):
        rng = np.random.default_rng(13)
        x = rng.normal(size=(100, 2)) * 10 + 5
        y = (x[:, 0] > 5).astype(float)
        model = ranking.train(x, y, 1.0)
        self.assertEqual(len(model["mean"]), 2)
        one = ranking.predict(x[:1], model)
        again = ranking.predict(np.vstack([x[:1], x[:1] * 3]), model)[:1]
        self.assertAlmostEqual(float(one[0]), float(again[0]), places=12)


class Metric(unittest.TestCase):
    reps = OrderedDict([("P1", OrderedDict([
        (("a",), {"RankEL": "0.1", "Mut_peptide": "A", "Genomic_Position": "1"}),
        (("b",), {"RankEL": "0.2", "Mut_peptide": "B", "Genomic_Position": "2"}),
        (("c",), {"RankEL": "0.3", "Mut_peptide": "C", "Genomic_Position": "3"}),
        (("d",), {"RankEL": "0.4", "Mut_peptide": "D", "Genomic_Position": "4"}),
    ]))])

    def scores(self, values):
        return {("P1", (name,)): value for name, value in values.items()}

    def test_the_shortlist_is_three_and_follows_the_declared_order(self):
        picks = ranking.shortlist(self.reps, self.scores(
            {"a": 0.1, "b": 0.9, "c": 0.5, "d": 0.2}), False)
        self.assertEqual(picks["P1"], [("b",), ("c",), ("d",)])

    def test_a_tie_falls_back_to_binding_then_peptide(self):
        picks = ranking.shortlist(self.reps, self.scores(
            {"a": 0.5, "b": 0.5, "c": 0.5, "d": 0.5}), False)
        self.assertEqual(picks["P1"], [("a",), ("b",), ("c",)], "ties break by RankEL")

    def test_a_patient_with_no_positive_anywhere_still_counts(self):
        picks = ranking.shortlist(self.reps, self.scores(
            {"a": 0.9, "b": 0.5, "c": 0.4, "d": 0.1}), False)
        hits = ranking.recovered(picks, {})
        self.assertEqual(hits, {"P1": 0})
        hits = ranking.recovered(picks, {("P1", ("d",)): 1})
        self.assertEqual(hits, {"P1": 0}, "the positive is outside the three")
        hits = ranking.recovered(picks, {("P1", ("a",)): 1})
        self.assertEqual(hits, {"P1": 1})

    def test_concordance_is_measured_within_a_patient(self):
        labels = {("P1", ("a",)): 1, ("P1", ("b",)): 0,
                  ("P1", ("c",)): 0, ("P1", ("d",)): 0}
        perfect = ranking.concordance(self.reps, self.scores(
            {"a": 1.0, "b": 0.1, "c": 0.1, "d": 0.1}), False, labels)
        self.assertEqual((perfect["pairs"], perfect["concordance"]), (3, 1.0))
        backwards = ranking.concordance(self.reps, self.scores(
            {"a": 0.0, "b": 0.9, "c": 0.9, "d": 0.9}), False, labels)
        self.assertEqual(backwards["concordance"], 0.0)
        flat = ranking.concordance(self.reps, self.scores(
            {"a": 0.5, "b": 0.5, "c": 0.5, "d": 0.5}), False, labels)
        self.assertEqual(flat["concordance"], 0.5, "ties count as half, not as a win")

    def test_an_identical_pair_of_methods_shows_no_difference(self):
        hits = OrderedDict([("P1", 1), ("P2", 0), ("P3", 1)])
        found = ranking.paired_bootstrap(hits, dict(hits), list(hits), draws=200)
        self.assertEqual((found["difference"], found["low"], found["high"]), (0.0, 0.0, 0.0))

    def test_a_clear_difference_has_an_interval_above_zero(self):
        better = OrderedDict(("P%d" % n, 1) for n in range(20))
        worse = OrderedDict(("P%d" % n, 0) for n in range(20))
        found = ranking.paired_bootstrap(better, worse, list(better), draws=500)
        self.assertEqual(found["difference"], 1.0)
        self.assertGreater(found["low"], 0.0)


class Outcomes(Fixture):
    def arms(self):
        return ranking.split(self.screened())

    def test_only_the_asked_for_arm_comes_back(self):
        arms = self.arms()
        labels, info = ranking.outcomes(self.folder, arms, ranking.DEVELOPMENT,
                                        "a test", self.prints)
        sealed = {p for p, meta in arms.items() if meta["arm"] == ranking.SEALED}
        self.assertTrue(sealed)
        self.assertEqual([key for key in labels if key[0] in sealed], [])
        self.assertEqual(info["arm"], ranking.DEVELOPMENT)
        self.assertEqual(sum(labels.values()), 2 * 4, "two positives for each of four patients")

    def test_both_published_encodings_of_the_outcome_are_read(self):
        _, info = ranking.outcomes(self.folder, self.arms(), ranking.DEVELOPMENT,
                                   "a test", self.prints)
        self.assertEqual(set(info["row_encodings"]), {"yes", "no"})

    def test_an_unknown_outcome_value_is_refused_rather_than_guessed(self):
        path = os.path.join(self.folder, improve.SCREENED)
        with open(path, encoding="utf-8") as fh:
            text = fh.read().replace("\tyes\t", "\tmaybe\t", 1)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(text)
        prints = OrderedDict(self.prints)
        prints[improve.SCREENED] = (os.path.getsize(path), improve._digest(path))
        with self.assertRaises(improve.Refused) as caught:
            ranking.outcomes(self.folder, ranking.split(
                improve.screened(self.folder, fingerprints=prints)),
                ranking.DEVELOPMENT, "a test", prints)
        self.assertIn("maybe", str(caught.exception))

    def test_reading_outcomes_needs_a_reason_and_leaves_a_receipt(self):
        with self.assertRaises(improve.Refused):
            ranking.outcomes(self.folder, self.arms(), ranking.DEVELOPMENT, "  ", self.prints)
        ranking.outcomes(self.folder, self.arms(), ranking.SEALED, "scoring once", self.prints)
        with open(os.path.join(self.folder, improve.RECEIPT), encoding="utf-8") as fh:
            lines = [json.loads(line) for line in fh if line.strip()]
        self.assertEqual(len(lines), 1)
        self.assertIn("sealed arm", lines[0]["reason"])

    def test_an_unknown_arm_is_refused(self):
        with self.assertRaises(improve.Refused):
            ranking.outcomes(self.folder, self.arms(), "everything", "a test", self.prints)


class Pipeline(Fixture):
    """The whole development stage on synthetic data, where the right answer is built in."""

    def setUp(self):
        super(Pipeline, self).setUp()
        self.work = tempfile.mkdtemp(prefix="ranking-work-")
        self.addCleanup(shutil.rmtree, self.work, True)
        self.plan_digest = ranking.SPLIT_DIGEST
        ranking.SPLIT_DIGEST = ranking.split_digest(ranking.split(self.screened()))
        self.addCleanup(setattr, ranking, "SPLIT_DIGEST", self.plan_digest)

    def test_development_runs_end_to_end_and_never_touches_the_sealed_arm(self):
        report = ranking.develop(self.folder, self.work, self.prints)
        self.assertEqual(report["plan"], ranking.PLAN)
        self.assertEqual(report["patients"], 4)
        self.assertEqual(report["targets"], 24)
        self.assertEqual(report["targets_abstained"], 0)
        self.assertEqual(report["positives_available"]["patients_with_any_positive_target"], 4)
        names = [row["method"] for row in report["results"]]
        self.assertEqual(names, ["challenger", "challenger_without_rna",
                                 "binding_order", "expression_order"])
        for row in report["results"]:
            self.assertEqual(row["patients"], 4)
        with open(os.path.join(self.folder, improve.RECEIPT), encoding="utf-8") as fh:
            opened = [json.loads(line) for line in fh if line.strip()]
        self.assertEqual([line["reason"].split(" arm:")[0] for line in opened],
                         [ranking.DEVELOPMENT])

    def test_a_signal_that_is_really_there_is_found(self):
        """In the fixture the positives are the best binders, so both methods should find them."""
        report = ranking.develop(self.folder, self.work, self.prints)
        rates = {row["method"]: row["rate"] for row in report["results"]}
        self.assertEqual(rates["binding_order"], 1.0)
        self.assertEqual(rates["challenger"], 1.0)

    def test_the_decision_rule_is_evaluated_not_assumed(self):
        report = ranking.develop(self.folder, self.work, self.prints)
        decision = report["decision"]
        self.assertEqual(decision["minimum_effect"], ranking.MIN_EFFECT)
        self.assertIs(decision["open_the_seal"], decision["measured"] >= ranking.MIN_EFFECT)

    def test_the_weight_proof_separates_learning_from_chance(self):
        report = ranking.prove(self.folder, self.work, self.prints)
        self.assertIs(report["reproducible"]["same_weights_twice"], True)
        self.assertEqual(len(report["reproducible"]["artifact_sha256"]), 64)
        learning = report["learning"]
        self.assertGreater(learning["within_patient_concordance"],
                           learning["labels_shuffled_within_each_patient"])
        self.assertEqual(report["seal"]["sealed_labels_reachable_from_development"], 0)
        self.assertEqual(report["seal"]["sealed_patients"], 4)

    def test_the_exploration_is_labelled_as_exploration(self):
        report = ranking.explore(self.folder, self.work, self.prints)
        self.assertEqual(report["stage"], "exploratory")
        self.assertIn("not eligible for promotion", report["status"])
        self.assertEqual(set(report["single_feature_ordering"]), set(ranking.FEATURES))


REAL = ROOT / improve.DEFAULT_FOLDER


@unittest.skipUnless((REAL / improve.SCREENED).exists(),
                     "the IMPROVE tables are not committed; see docs/improve-dataset.md")
class RealSplit(unittest.TestCase):
    """The one real-data assertion that matters before anything else: the split is the planned one."""

    def test_the_recomputed_split_matches_the_digest_in_the_plan(self):
        arms = ranking.split(improve.screened(str(REAL)))
        self.assertEqual(ranking.split_digest(arms), ranking.SPLIT_DIGEST)
        self.assertEqual(ranking.check_split(arms), ranking.SPLIT_DIGEST)

    def test_the_arms_are_the_sizes_the_plan_records(self):
        arms = ranking.split(improve.screened(str(REAL)))
        counts = OrderedDict()
        for meta in arms.values():
            row = counts.setdefault(meta["cohort"], OrderedDict(
                [(ranking.DEVELOPMENT, 0), (ranking.SEALED, 0)]))
            row[meta["arm"]] += 1
        self.assertEqual(counts["melanoma"][ranking.SEALED], 8)
        self.assertEqual(counts["bladder"][ranking.SEALED], 8)
        self.assertEqual(counts["Basket"][ranking.SEALED], 6)
        self.assertEqual(sum(row[ranking.DEVELOPMENT] for row in counts.values()), 48)

    def test_the_split_is_not_a_cohort_in_disguise(self):
        arms = ranking.split(improve.screened(str(REAL)))
        for arm in (ranking.DEVELOPMENT, ranking.SEALED):
            cohorts = {meta["cohort"] for meta in arms.values() if meta["arm"] == arm}
            self.assertEqual(len(cohorts), 3, "every cohort appears in both arms")

    def test_the_split_is_reproducible_from_patient_codes_alone(self):
        rows = improve.screened(str(REAL))
        codes = OrderedDict()
        for row in rows:
            codes[row["Patient"]] = row["cohort"]
        rebuilt = ranking.split([OrderedDict([("Patient", patient), ("cohort", cohort)])
                                 for patient, cohort in codes.items()])
        self.assertEqual(ranking.split_digest(rebuilt), ranking.SPLIT_DIGEST)
        self.assertEqual(len(codes), 70)


if __name__ == "__main__":
    unittest.main(verbosity=2)
