"""Tests for src/helios_neo.py (the in-app neoantigen shortlist explanation). Self-contained: no licensed data."""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import helios_neo as hn  # noqa: E402


class SyntheticCase(unittest.TestCase):
    def setUp(self):
        self.case = hn.synthetic_case()
        self.ex = hn.explain(self.case)

    def test_explain_has_picks_for_three_methods(self):
        picks = self.ex["picks"]
        for m in ("binding_baseline", "evidence_model", "shortlist"):
            self.assertIn(m, picks)
            self.assertLessEqual(len(picks[m]), hn.PICKS)

    def test_every_candidate_carries_the_required_fields(self):
        for c in self.ex["candidates"]:
            for key in ("candidate_id", "source_gene", "hla_allele", "from_this_tumor", "peptide_intrinsic",
                        "cross_patient_evidence", "picked_by", "shortlisted", "shortlist_reason",
                        "missing_inputs", "assay_outcome", "source_gene_vs_measured_change"):
                self.assertIn(key, c)
            self.assertIn("SOURCE GENE", c["source_gene_vs_measured_change"])

    def test_source_gene_kept_distinct_from_measured_change(self):
        # the tumor input is the source gene's baseline expression, explicitly NOT a measured change
        c = self.ex["candidates"][0]
        self.assertIn("source_gene_expression_tumor_abundance", c["from_this_tumor"])
        self.assertIn("baseline expression", c["source_gene_vs_measured_change"])

    def test_redundant_candidate_is_deferred_not_shortlisted(self):
        # NEOX-02 shares A*02:01 and overlaps the peptide of NEOX-01, which is a stronger bet
        by = {c["candidate_id"]: c for c in self.ex["candidates"]}
        self.assertTrue(by["NEOX-01"]["shortlisted"])
        self.assertFalse(by["NEOX-02"]["shortlisted"])
        self.assertIn("redundant", by["NEOX-02"]["shortlist_reason"].lower())

    def test_non_binder_flagged_and_not_picked(self):
        by = {c["candidate_id"]: c for c in self.ex["candidates"]}
        self.assertFalse(by["NEOX-10"]["confident_binder"])   # 780 nM > 500 nM floor
        self.assertFalse(by["NEOX-10"]["picked_by"]["shortlist"])

    def test_missing_input_is_listed(self):
        by = {c["candidate_id"]: c for c in self.ex["candidates"]}
        self.assertIn("measured_affinity", by["NEOX-03"]["missing_inputs"])   # NEOX-03 has no measured affinity

    def test_assay_confirmation_counts_present(self):
        conf = self.ex["confirmed_by_assay"]
        self.assertIsNotNone(conf)
        for m in ("binding_baseline", "evidence_model", "shortlist"):
            self.assertIn("recognized", conf[m])
            self.assertIn("got_at_least_one", conf[m])

    def test_untested_pick_counts_as_unknown_not_a_hit(self):
        # NEOX-05 is untested and is a shortlist pick in the synthetic case -> counts as an unknown pick
        conf = self.ex["confirmed_by_assay"]["shortlist"]
        self.assertGreaterEqual(conf["unknown_picks"], 1)


class Coverage(unittest.TestCase):
    def test_colorectal_is_outside_development_coverage(self):
        ex = hn.explain(hn.synthetic_case())           # cancer_type colorectal
        self.assertFalse(ex["population_coverage"]["within_development_coverage"])
        self.assertIn("caution", ex["population_coverage"])

    def test_melanoma_is_within_coverage(self):
        case = dict(hn.synthetic_case()); case["cancer_type"] = "melanoma"
        ex = hn.explain(case)
        self.assertTrue(ex["population_coverage"]["within_development_coverage"])


class Parsing(unittest.TestCase):
    def test_good_and_bad_cases(self):
        import json
        case, errs = hn.parse_case_json(json.dumps(hn.synthetic_case()))
        self.assertEqual(errs, [])
        self.assertIsNotNone(case)
        bad, e2 = hn.parse_case_json("{\"nope\": 1}")
        self.assertTrue(e2)
        none, e3 = hn.parse_case_json("not json")
        self.assertIsNone(none)
        self.assertTrue(e3)

    def test_missing_candidate_id_is_reported(self):
        import json
        text = json.dumps({"case_id": "x", "candidates": [{"source_gene": "G"}]})
        case, errs = hn.parse_case_json(text)
        self.assertTrue(any("candidate_id" in e for e in errs))


if __name__ == "__main__":
    unittest.main()
