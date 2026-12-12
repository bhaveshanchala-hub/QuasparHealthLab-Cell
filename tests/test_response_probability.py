"""Regression checks for the empirical PRISM response estimate served to researchers."""

import json
import math
import sys
import tempfile
import unittest
from collections import defaultdict
from pathlib import Path
from unittest.mock import patch

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import fit_response_probability as builder  # noqa: E402
import response_probability as response  # noqa: E402


class ResponseProbabilityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.options = response.options()
        cls.compounds = cls.options["compounds"]
        cls.artifact = json.loads((ROOT / "experiments" / "response-probability-1" / "model.json")
                                  .read_text(encoding="utf-8"))

    def test_menu_exposes_unique_supported_compounds_and_measured_doses(self):
        self.assertTrue(self.compounds)
        seen = set()
        for compound in self.compounds:
            self.assertNotIn(compound["id"], seen)
            seen.add(compound["id"])
            self.assertTrue(compound["name"])
            doses = compound["doses"]
            self.assertTrue(doses)
            self.assertEqual(len(doses), len(set(doses)))
            self.assertTrue(all(math.isfinite(dose) and dose > 0 for dose in doses))

        expected = {(row["compound_id"], row["dose_um"]) for row in self.artifact["conditions"]}
        available = {(c["id"], dose) for c in self.compounds for dose in c["doses"]}
        self.assertEqual(available, expected)

    def test_displayed_probability_equals_weighted_observed_rate(self):
        conditions = self.artifact["conditions"]
        prior_counts = defaultdict(lambda: [0, 0])
        for row in conditions:
            counts = prior_counts[row["nominal_dose_um"]]
            counts[0] += row["train_hits"]
            counts[1] += row["train_donors"]
            self.assertGreaterEqual(row["train_donors"], 20)
        # Exercise real responses across the catalog, including both ends. No model or oracle is mocked.
        sampled_rows = conditions[::max(1, len(conditions) // 25)] + [conditions[-1]]
        for row in sampled_rows:
            compound_id, dose = row["compound_id"], row["dose_um"]
            with self.subTest(compound=compound_id, dose=dose):
                r = response.estimate(compound_id, dose)
                self.assertEqual(r["compound_id"], compound_id)
                self.assertEqual(r["dose_um"], dose)
                hits, donors = r["hits"], r["donors"]
                self.assertIs(type(hits), int)
                self.assertIs(type(donors), int)
                self.assertTrue(0 <= hits <= donors)
                weight, prior = r["prior_weight"], r["prior_rate"]
                self.assertEqual((hits, donors), (row["train_hits"], row["train_donors"]))
                prior_hits, prior_n = prior_counts[row["nominal_dose_um"]]
                self.assertAlmostEqual(prior, prior_hits / prior_n, places=6)
                self.assertEqual(weight, 10)
                self.assertTrue(0 <= prior <= 1)
                p = (hits + weight * prior) / (donors + weight)
                self.assertAlmostEqual(r["probability"], p, places=6)
                self.assertTrue(math.isfinite(r["median_log2fc"]))
                self.assertAlmostEqual(r["median_log2fc"], row["median_log2fc"], places=6)

    def test_reported_validation_counts_reconcile(self):
        validation = self.options["validation"]
        overall = validation["overall"]
        n = overall["n_observations"]
        self.assertGreater(n, 0)
        self.assertEqual(sum(b["n"] for b in overall["calibration"]), n)
        self.assertEqual(sum(d["n_observations"] for d in validation["by_dose"]), n)
        observed_hits = 0
        for b in overall["calibration"]:
            if not b["n"]:
                continue
            self.assertLessEqual(b["lower"], b["predicted_mean"])
            self.assertLessEqual(b["predicted_mean"], b["upper"])
            self.assertTrue(0 <= b["observed_rate"] <= 1)
            observed_hits += b["n"] * b["observed_rate"]
        self.assertAlmostEqual(observed_hits / n, overall["prevalence"], places=5)
        for name in ("model", "drug_dose_raw", "dose_only"):
            self.assertTrue(0 <= overall["brier"][name] <= 1)

    def test_reference_training_observations_match_the_published_screen(self):
        # Independent recount from the PRISM 19Q4 matrix and catalog, with seed 1905/1908 donor masks.
        # Collapse lines from each training donor to the median before counting responses <= -1.
        result = response.estimate("BRD-K23984367-075-15-2", 0.625)
        self.assertEqual((result["hits"], result["donors"]), (0, 245))
        self.assertAlmostEqual(result["median_log2fc"], 0.449671486262, places=9)

    def test_no_donor_overlap_and_validation_bucket_scores_reproduce(self):
        validation = json.loads((ROOT / "experiments" / "response-probability-1" / "validation.json")
                                .read_text(encoding="utf-8"))
        prior_plan = json.loads((ROOT / "experiments" / "cell-pick-1" / "plan.json").read_text(encoding="utf-8"))
        split = validation["split"]
        self.assertEqual(split["manifest_sha256"], self.artifact["split_sha256"])
        self.assertEqual(split["manifest_sha256"], prior_plan["partitions"]["split_manifest_sha256"])
        train, held = set(split["train_donors"]), set(split["validation_donors"])
        self.assertEqual((len(train), len(held)), (263, 66))
        self.assertTrue(train.isdisjoint(held))
        self.assertTrue(split["train_scaffolds_only"])
        conditions = {(c["compound_id"], c["dose_um"]): c for c in self.artifact["conditions"]}
        observed_count = hits = 0
        squared_error = defaultdict(float)
        seen = set()
        for row in validation["conditions"]:
            key = row["compound_id"], row["dose_um"]
            self.assertNotIn(key, seen)
            seen.add(key)
            c = conditions[key]
            k, n = row["validation_hits"], row["validation_donors"]
            self.assertTrue(0 <= k <= n <= len(held))
            hits += k
            observed_count += n
            for method, p in (("model", c["probability"]), ("dose_only", c["dose_prior"]),
                              ("drug_dose_raw", c["train_hits"] / c["train_donors"])):
                squared_error[method] += k * (1 - p) ** 2 + (n - k) * p ** 2
        self.assertEqual(seen, conditions.keys())
        self.assertEqual(observed_count, validation["overall"]["n_observations"])
        self.assertAlmostEqual(hits / observed_count, validation["overall"]["prevalence"])
        for method, loss in squared_error.items():
            self.assertAlmostEqual(loss / observed_count, validation["overall"]["brier"][method])

    def test_compares_at_nominal_level_using_each_actual_concentration(self):
        rows = self.artifact["conditions"]
        shifted = next(r for r in rows if r["dose_um"] != r["nominal_dose_um"])
        nominal = shifted["nominal_dose_um"]
        standard = next(r for r in rows if r["dose_um"] == nominal)
        ids = [shifted["compound_id"], standard["compound_id"]]
        with self.assertRaises(ValueError):
            response.estimate(shifted["compound_id"], nominal)
        reply = response.compare(ids, nominal)
        self.assertEqual(reply["nominal_dose_um"], nominal)
        self.assertEqual(reply["threshold_log2fc"], -1)
        self.assertEqual(reply["source_url"], self.options["source_url"])
        self.assertEqual({r["compound_id"] for r in reply["rows"]}, set(ids))
        estimates = [r["probability"] for r in reply["rows"]]
        self.assertEqual(estimates, sorted(estimates, reverse=True))
        self.assertEqual({r["dose_um"] for r in reply["rows"]}, {shifted["dose_um"], standard["dose_um"]})
        for r in reply["rows"]:
            self.assertEqual(r["nominal_dose_um"], nominal)
            self.assertEqual(r["probability"], response.estimate(r["compound_id"], r["dose_um"])["probability"])

    def test_refuses_whole_invalid_comparison(self):
        c = self.compounds[0]["id"]
        for bad in ([c, c], [c, "UNKNOWN"], [], c, None, [None], [[c]], [c] * 11):
            with self.subTest(panel=bad), self.assertRaises(ValueError):
                response.compare(bad, 0.625)
        for bad in (1, True, "0.625", math.nan, 10 ** 400):
            with self.subTest(dose=bad), self.assertRaises(ValueError):
                response.compare([c], bad)

    def test_refuses_mismatched_model_validation_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            validation = json.loads((response.STUDY / "validation.json").read_text(encoding="utf-8"))
            validation["model_sha256"] = "0" * 64
            (directory / "model.json").write_text(json.dumps(self.artifact), encoding="utf-8")
            (directory / "validation.json").write_text(json.dumps(validation), encoding="utf-8")
            with patch.object(response, "STUDY", directory):
                response._catalog.cache_clear()
                with self.assertRaises(RuntimeError):
                    response.options()
            response._catalog.cache_clear()

    def test_refuses_unmeasured_doses_and_unknown_identifiers(self):
        compound = self.compounds[0]
        unsupported = max(compound["doses"]) * 2
        for bad in ("UNKNOWN-COMPOUND", "", None):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                response.estimate(bad, compound["doses"][0])
        for bad in (unsupported, 0, -1, math.inf, math.nan, True, False, None, {}, []):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                response.estimate(compound["id"], bad)


class GroupedFitTests(unittest.TestCase):
    def test_top_three_scores_the_same_complete_panels_and_exact_random_expectation(self):
        rows = [{"compound_id": str(i), "probability": i / 10, "train_hits": i, "train_donors": 10}
                for i in range(10)]
        heldout = np.zeros((2, 10))
        heldout[0, [7, 8, 9]] = -1
        heldout[1, 0] = np.nan
        check = builder.top_three_check(rows, heldout)
        self.assertEqual(check["complete_donor_panels"], 1)
        self.assertEqual(check["incomplete_donor_panels_excluded"], 1)
        means = check["mean_measured_hits_in_three"]
        self.assertEqual(means["model"], 3)
        self.assertEqual(means["drug_dose_raw"], 3)
        self.assertAlmostEqual(means["random_expected"], 0.9)

    def test_training_rates_use_train_donors_only_and_exclude_unsupported_conditions(self):
        # A and B share a nominal dose. C is under the support threshold, D has a different dose.
        conditions = [dict(compound_id=name, name=name, nominal_dose_um=dose, dose_um=dose)
                      for name, dose in [("A", 10.0), ("B", 10.0), ("C", 10.0), ("D", 2.5)]]
        table = np.zeros((24, len(conditions)))
        table[:4, 0] = -1.0  # equality at the response threshold is an event
        table[:16, 1] = -1.5
        table[:19, 2] = -8.0
        table[19:21, 2] = np.nan
        table[18:20, 3] = -2.5
        table[20, 0] = np.nan
        train = np.arange(len(table)) < 21
        rows = builder.fit_conditions(conditions, table, train)
        table[~train, :] = -1000
        changed = builder.fit_conditions(conditions, table, train)
        self.assertEqual(changed, rows)
        by_id = {row["compound_id"]: row for row in rows}
        self.assertEqual(set(by_id), {"A", "B", "D"})
        a, b, d = by_id["A"], by_id["B"], by_id["D"]
        self.assertEqual((a["train_hits"], a["train_donors"]), (4, 20))
        self.assertEqual((b["train_hits"], b["train_donors"]), (16, 21))
        self.assertEqual(d["train_hits"], 2)
        self.assertAlmostEqual(a["dose_prior"], 20 / 41, places=6)
        self.assertAlmostEqual(b["dose_prior"], 20 / 41, places=6)
        self.assertAlmostEqual(d["dose_prior"], 2 / 21, places=6)
        self.assertAlmostEqual(a["probability"], (4 + 10 * (20 / 41)) / 30, places=6)


if __name__ == "__main__":
    unittest.main()
