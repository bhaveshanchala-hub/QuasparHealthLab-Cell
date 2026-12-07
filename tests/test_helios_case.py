"""Tests for src/helios_case.py — the real-case spine that carries a researcher's own case identity
(case id, candidate ids, sample source, cancer type, gene, endpoint, dose, exposure, model version and
units) through rank -> plan -> lock -> export -> score.

Model-free behavior (normalization, the manual/unsupported path, versioned locks, outcome matching, exports,
import parsers) is tested unconditionally. The supported predictive-rank path needs the fitted model, which
is absent in a fresh CI checkout (.data-cache is git-ignored), so those assertions are gated on its presence.
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import helios_case as hc  # noqa: E402
import helios_shortlist2 as h2  # noqa: E402

MODEL_PRESENT = (h2.LOCAL / "model.npz").exists()


def supported_case():
    return {
        "case_id": "CASE-2026-017", "sample_source": "established cell line", "cancer_type": "Lung",
        "gene": "FOS", "direction": "decrease", "dose_uM": 5, "exposure_hours": 24, "cell_line": "A549",
        "candidates": [
            {"candidate_id": "C01", "token": "Docetaxel", "units": 2, "cost": 100},
            {"candidate_id": "C02", "token": "Rapamycin", "units": 2, "cost": 100},
            {"candidate_id": "C03", "token": "Tofacitinib", "units": 2, "cost": 110},
            {"candidate_id": "C04", "token": "Vinblastine (sulfate)", "units": 4, "cost": 140},
            {"candidate_id": "C05", "token": "Abemaciclib", "units": 2, "cost": 120}]}


def blood_case():
    return {
        "case_id": "CASE-LEUK-003", "sample_source": "blood cancer population",
        "cancer_type": "Acute myeloid leukemia", "gene": "MYC", "direction": "decrease",
        "dose_uM": 5, "exposure_hours": 24, "cell_line": "PATIENT-AML-coded",
        "candidates": [
            {"candidate_id": "D1", "token": "Venetoclax", "units": 2, "cost": 120},
            {"candidate_id": "D2", "token": "Azacitidine", "units": 2, "cost": 90},
            {"candidate_id": "D3", "token": "Cytarabine", "units": 2, "cost": 80},
            {"candidate_id": "D4", "token": "Midostaurin", "units": 2, "cost": 130}]}


class Normalization(unittest.TestCase):
    def test_valid_case_has_no_errors_and_stamps_model_identity(self):
        case, errs = hc.normalize_case(supported_case())
        self.assertEqual(errs, [])
        self.assertEqual(case["model_version"], h2.EXPERIMENT)
        self.assertEqual(case["effect_unit"], h2.hs.EFFECT_UNIT)
        self.assertFalse(case["synthetic"])

    def test_unknown_cancer_label_is_preserved_verbatim(self):
        spec = supported_case(); spec["cancer_type"] = "Ampullary adenocarcinoma, intestinal subtype"
        case, errs = hc.normalize_case(spec)
        self.assertEqual(errs, [])
        self.assertEqual(case["cancer_type"], "Ampullary adenocarcinoma, intestinal subtype")

    def test_sample_source_is_required_and_validated(self):
        spec = supported_case(); del spec["sample_source"]
        _, errs = hc.normalize_case(spec)
        self.assertTrue(any("sample_source" in e or "sample source" in e for e in errs))
        spec = supported_case(); spec["sample_source"] = "a petri dish"
        _, errs = hc.normalize_case(spec)
        self.assertTrue(any("sample_source" in e for e in errs))

    def test_unknown_sample_source_is_allowed(self):
        spec = supported_case(); spec["sample_source"] = "unknown"
        _, errs = hc.normalize_case(spec)
        self.assertEqual(errs, [])

    def test_blood_cancer_profile_is_accepted(self):
        _, errs = hc.normalize_case(blood_case())
        self.assertEqual(errs, [])

    def test_candidate_count_bounds(self):
        spec = supported_case(); spec["candidates"] = spec["candidates"][:1]
        _, errs = hc.normalize_case(spec)
        self.assertTrue(errs)


class ManualUnsupportedPath(unittest.TestCase):
    def setUp(self):
        self.case, _ = hc.normalize_case(blood_case())
        self.doc = hc.rank(self.case)

    def test_ranking_is_withheld_for_unsupported_sample(self):
        self.assertEqual(self.doc["validation"]["gate"], "insufficient")
        self.assertIn("ranking_withheld", self.doc)
        self.assertTrue(self.doc["validation"]["missing_comparison"])

    def test_initial_manual_selection_needs_no_reason(self):
        pl = hc.plan(self.case, self.doc, overrides=[{"select": "D1"}, {"select": "D2"}, {"select": "D3"}])
        ms = pl["manual_shortlist"]
        self.assertEqual(ms["shortlist"], ["D1", "D2", "D3"])
        self.assertFalse(ms["deviates_from_base"])
        self.assertTrue(ms["feasible"])

    def test_unknown_candidate_id_is_rejected(self):
        with self.assertRaises(ValueError):
            hc.plan(self.case, self.doc, overrides=[{"select": "NOPE"}])

    def test_changing_an_established_selection_requires_a_reason(self):
        base = ["D1", "D2", "D3"]
        with self.assertRaises(ValueError):
            hc.plan(self.case, self.doc, base_shortlist=base, overrides=[{"remove": "D3"}])
        pl = hc.plan(self.case, self.doc, base_shortlist=base,
                     overrides=[{"remove": "D3", "reason": "prior exposure", "initials": "BA"}])
        self.assertEqual(pl["manual_shortlist"]["shortlist"], ["D1", "D2"])
        self.assertTrue(pl["manual_shortlist"]["deviates_from_base"])

    def test_missing_evidence_is_named(self):
        pl = hc.plan(self.case, self.doc, overrides=[{"select": "D1"}])
        self.assertTrue(pl["missing_for_predictive_rank"])


class VersionedLock(unittest.TestCase):
    def setUp(self):
        self.case, _ = hc.normalize_case(blood_case())
        self.doc = hc.rank(self.case)

    def test_lock_binds_case_identity(self):
        pl = hc.plan(self.case, self.doc, overrides=[{"select": "D1"}, {"select": "D2"}])
        lk = hc.lock(self.case, pl, version=1)
        self.assertEqual(lk["locked"]["case_id"], "CASE-LEUK-003")
        self.assertEqual(lk["locked"]["model_version"], h2.EXPERIMENT)
        self.assertEqual(lk["locked"]["sample_source"], "blood cancer population")
        self.assertIsNone(lk["previous_sha256"])

    def test_override_makes_a_new_version_preserving_the_prior_lock(self):
        pl1 = hc.plan(self.case, self.doc, overrides=[{"select": "D1"}, {"select": "D2"}, {"select": "D3"}])
        lk1 = hc.lock(self.case, pl1, version=1)
        pl2 = hc.plan(self.case, self.doc, base_shortlist=["D1", "D2", "D3"],
                      overrides=[{"remove": "D3", "reason": "x", "initials": "BA"},
                                 {"add": "D4", "reason": "x", "initials": "BA"}])
        lk2 = hc.lock(self.case, pl2, version=2, previous=lk1)
        self.assertEqual(lk2["version"], 2)
        self.assertEqual(lk2["previous_sha256"], lk1["sha256"])
        self.assertNotEqual(lk2["sha256"], lk1["sha256"])

    def test_lock_accepts_a_bare_sha_as_previous(self):
        pl = hc.plan(self.case, self.doc, overrides=[{"select": "D1"}])
        lk = hc.lock(self.case, pl, version=2, previous="deadbeef")
        self.assertEqual(lk["previous_sha256"], "deadbeef")


class OutcomeMatching(unittest.TestCase):
    def setUp(self):
        self.case, _ = hc.normalize_case(blood_case())
        self.doc = hc.rank(self.case)
        self.pl = hc.plan(self.case, self.doc, overrides=[{"select": "D1"}, {"select": "D2"}, {"select": "D3"}])
        self.lk = hc.lock(self.case, self.pl, version=1)

    def test_outcomes_from_the_wrong_case_do_not_match(self):
        sc = hc.score(self.case, self.lk, {"case_id": "SOMETHING-ELSE", "endpoint_direction": "decrease",
                      "effect_unit": self.case["effect_unit"], "rows": [{"candidate_id": "D1", "measured_effect": -0.4}]})
        self.assertFalse(sc["matched"])
        self.assertTrue(sc["mismatches"])

    def test_unit_mismatch_does_not_match(self):
        sc = hc.score(self.case, self.lk, {"case_id": self.case["case_id"], "endpoint_direction": "decrease",
                      "effect_unit": "something other than the model's", "rows": []})
        self.assertFalse(sc["matched"])

    def test_untested_candidates_stay_unknown(self):
        sc = hc.score(self.case, self.lk, {"case_id": self.case["case_id"], "endpoint_direction": "decrease",
                      "effect_unit": self.case["effect_unit"],
                      "rows": [{"candidate_id": "D1", "measured_effect": -0.55}]})
        self.assertTrue(sc["matched"])
        self.assertEqual(sc["n_tested"], 1)
        self.assertEqual(sc["n_unknown"], 2)
        status = {r["candidate_id"]: r["status"] for r in sc["per_candidate"]}
        self.assertEqual(status["D2"], "unknown")
        self.assertEqual(status["D3"], "unknown")
        self.assertNotIn(status["D2"], ("negative", "miss"))


class Exports(unittest.TestCase):
    def setUp(self):
        self.case, _ = hc.normalize_case(blood_case())
        self.doc = hc.rank(self.case)
        self.pl = hc.plan(self.case, self.doc, overrides=[{"select": "D1"}, {"select": "D2"}])
        self.lk = hc.lock(self.case, self.pl, version=1)
        self.ex = hc.exports(self.case, self.doc, self.pl, lock_doc=self.lk)

    def test_filenames_carry_the_case_id_not_hx014(self):
        names = dict(self.ex["filenames"])
        for v in names.values():
            self.assertIn("CASE-LEUK-003", v)
            self.assertNotIn("HX-014", v)

    def test_sample_sheet_carries_sample_source_and_model_version(self):
        csv = self.ex["sample_sheet_csv"]
        self.assertIn("blood cancer population", csv)
        self.assertIn(h2.EXPERIMENT, csv)

    def test_results_table_marks_untested_rows(self):
        rows = self.ex["results_table_rows"]
        cand_rows = [r for r in rows if r.get("role") == "test"]
        self.assertTrue(cand_rows)
        self.assertTrue(all(r["outcome"] in ("unknown", "pending") for r in cand_rows))

    def test_real_case_is_not_labelled_synthetic(self):
        self.assertNotIn("SYNTHETIC", self.ex["sample_sheet_csv"])


class ImportParsers(unittest.TestCase):
    def test_candidates_csv_reports_row_level_errors(self):
        rows, errs = hc.parse_candidates_csv("candidate_id,token,units,cost\nX1,DrugA,2,100\nX2,,bad,100\n")
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["candidate_id"], "X1")
        self.assertTrue(any("row 2" in e for e in errs))

    def test_profile_json_skips_comment_keys(self):
        prof, errs = hc.parse_profile('{"MYC": 9.2, "_note": "ignore me", "CD34": 7.1}')
        self.assertEqual(errs, [])
        self.assertEqual(prof, {"MYC": 9.2, "CD34": 7.1})

    def test_profile_tsv_is_accepted(self):
        prof, errs = hc.parse_profile("MYC\t9.2\nCD34\t7.1\n")
        self.assertEqual(errs, [])
        self.assertAlmostEqual(prof["MYC"], 9.2)

    def test_templates_are_nonempty(self):
        self.assertIn("candidate_id", hc.template_candidates_csv())
        self.assertTrue(hc.template_profile_json().strip())


class NoWeightsManualWorkflow(unittest.TestCase):
    """The no-weights path must be usable, never a crash. With the fitted model absent (a fresh checkout /
    CI runner), even a well-formed, otherwise-supported case degrades to a withheld ranking and a usable
    manual plan -> lock -> export -> score. This is forced here by making the model look absent, so it runs
    regardless of whether .data-cache holds weights in the current environment."""
    def setUp(self):
        self._orig = hc.model_available
        hc.model_available = lambda: False

    def tearDown(self):
        hc.model_available = self._orig

    def test_rank_withholds_without_weights_and_names_the_missing_model(self):
        case, _ = hc.normalize_case(supported_case())
        doc = hc.rank(case)
        self.assertEqual(doc["validation"]["gate"], "insufficient")
        self.assertIn("ranking_withheld", doc)
        reason = " ".join(doc["validation"]["missing_comparison"]).lower()
        self.assertIn("model", reason)
        self.assertTrue(any("not built" in m or "absent" in m for m in doc["validation"]["missing_comparison"]))

    def test_manual_plan_lock_export_score_without_weights(self):
        case, _ = hc.normalize_case(supported_case())
        doc = hc.rank(case)
        pl = hc.plan(case, doc, overrides=[{"select": "C01"}, {"select": "C02"}, {"select": "C03"}])
        self.assertEqual(pl["manual_shortlist"]["shortlist"], ["C01", "C02", "C03"])
        self.assertFalse(pl["supported_for_predictive_rank"])
        lk = hc.lock(case, pl, version=1)
        self.assertEqual(lk["locked"]["case_id"], "CASE-2026-017")
        ex = hc.exports(case, doc, pl, lock_doc=lk)
        self.assertTrue(dict(ex["filenames"]))
        sc = hc.score(case, lk, {"case_id": case["case_id"], "endpoint_direction": "decrease",
                      "effect_unit": case["effect_unit"],
                      "rows": [{"candidate_id": "C01", "measured_effect": -0.4}]})
        self.assertTrue(sc["matched"])
        self.assertEqual(sc["n_tested"], 1)
        self.assertEqual(sc["n_unknown"], 2)


@unittest.skipUnless(MODEL_PRESENT, "fitted model.npz absent (fresh checkout / CI) — real-weights integration check")
class SupportedPredictiveRank(unittest.TestCase):
    """Real-weights integration check: only runs where the fitted model is present (not in CI)."""
    def setUp(self):
        self.case, _ = hc.normalize_case(supported_case())
        self.doc = hc.rank(self.case)

    def test_supported_case_is_rankable_and_carries_candidate_ids(self):
        self.assertEqual(self.doc["validation"]["gate"], "rankable")
        ids = {r["candidate_id"] for r in self.doc["ranking"]}
        self.assertEqual(ids, {"C01", "C02", "C03", "C04", "C05"})

    def test_plan_builds_a_feasible_budget_shortlist(self):
        pl = hc.plan(self.case, self.doc)
        self.assertTrue(pl["supported_for_predictive_rank"])
        sl = pl["practical_shortlist"]
        self.assertLessEqual(len(sl["shortlist"]), self.case["constraints"]["slots"])
        self.assertLessEqual(sl["material_units_used"], self.case["constraints"]["material_units"])

    def test_served_model_is_the_cell_blind_default(self):
        self.assertEqual(self.doc["served_model"], "candidate_only")


if __name__ == "__main__":
    unittest.main()
