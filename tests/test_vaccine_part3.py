"""Part 3 regression tests: the SAME verified patient/specimen feature join powers the case page, the coverage
report and the retrospective eligibility check — including separately uploaded features.

Covered:
  * a WRONG-PATIENT feature upload is rejected (candidate-id match is not enough) on the page AND in the retro
    audit, so another patient's features can never be borrowed; the shortlist stays withheld and the coverage
    report marks the target not comparable;
  * a PARTIALLY LABELLED patient (some candidates carry the pretreatment binding input, some do not) withholds
    the numerical ranking and the coverage report says exactly how many targets are comparable and why the
    rest are not;
  * a correctly-scoped separate features upload joins and makes the target comparable;
  * observed outcomes are never counted as a prediction input (outcome present + input absent => not
    comparable).
"""
import sys
import tempfile
import unittest
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import vaccine_case as vc            # noqa: E402
import sahin2026_retro as retro      # noqa: E402


def _case(store, patient="PT1", specimen="PT1 tumour"):
    return store.create(title=f"case {patient}", patient=patient, tumour_type="melanoma",
                        specimen=specimen, specimen_type="tumour", synthetic=True)


def _cand(cid, patient, specimen=None, with_binding=False, with_outcome=None):
    rec = OrderedDict([("candidate_id", cid), ("patient", patient), ("mhc_allele", "HLA-A*02:01"),
                       ("peptide", "SIINFEKLV")])
    if specimen is not None:
        rec["specimen"] = specimen
    if with_binding:
        rec["pretreatment"] = OrderedDict([("predicted_binding_nm", 60.0), ("tumor_expression", 12.0),
                                           ("binding_stability", 1.2), ("frac_hydrophobic", 0.45),
                                           ("agretopicity", 2.1), ("foreignness", 0.3)])
    return rec


class WrongPatientFeatureUpload(unittest.TestCase):
    def test_feature_for_another_patient_is_rejected_not_joined(self):
        with tempfile.TemporaryDirectory() as d:
            store = vc.VaccineCaseStore(Path(d) / "vaccine-cases")
            case = _case(store, patient="PT1")
            # a candidate with NO inline pretreatment, and a separately uploaded feature whose patient is WRONG
            case.import_json("candidates", {"patient": "PT1", "records": [_cand("C1", "PT1")]})
            case.import_json("features", {"patient": "PT9", "records": [OrderedDict([
                ("candidate_id", "C1"), ("patient", "PT9"),       # <-- different patient
                ("pretreatment", OrderedDict([("predicted_binding_nm", 5.0)]))])]})
            rows, rejected = case.candidates_with_pretreatment_checked()
            # the feature was NOT joined (candidate has no binding input) and the mismatch was recorded
            self.assertEqual(len(rows), 1)
            self.assertNotIn("pretreatment", rows[0])
            self.assertTrue(any(r["reason"] == "feature_patient_mismatch" for r in rejected))
            # the numerical shortlist is withheld; coverage marks the target not comparable
            sc = case.shortlist()
            self.assertFalse(sc["supported"])
            cov = case.coverage_report()
            self.assertEqual(cov["n_comparable"], 0)
            self.assertEqual(cov["n_not_comparable"], 1)
            self.assertIn("rejected_records", cov)
            # the retro audit, using the SAME join, also sees the rejection and stays infeasible
            v = retro.audit_join_feasibility(case)
            self.assertFalse(v["feasible"])
            self.assertTrue(v["prediction_side"]["feature_records_rejected_on_provenance"])

    def test_correctly_scoped_feature_upload_joins_and_is_comparable(self):
        with tempfile.TemporaryDirectory() as d:
            store = vc.VaccineCaseStore(Path(d) / "vaccine-cases")
            case = _case(store, patient="PT1")
            case.import_json("candidates", {"patient": "PT1", "records": [_cand("C1", "PT1")]})
            case.import_json("features", {"patient": "PT1", "records": [OrderedDict([
                ("candidate_id", "C1"), ("patient", "PT1"),
                ("predicted_binding_nm", 40.0), ("tumor_expression", 15.0), ("binding_stability", 1.1),
                ("frac_hydrophobic", 0.4), ("agretopicity", 2.0), ("foreignness", 0.25)])]})
            rows, rejected = case.candidates_with_pretreatment_checked()
            self.assertEqual(rejected, [])
            self.assertIn("pretreatment", rows[0])
            cov = case.coverage_report()
            self.assertEqual(cov["n_comparable"], 1)


class PartiallyLabelledPatient(unittest.TestCase):
    def test_some_candidates_missing_binding_withholds_ranking_and_coverage_explains(self):
        with tempfile.TemporaryDirectory() as d:
            store = vc.VaccineCaseStore(Path(d) / "vaccine-cases")
            case = _case(store, patient="PT1")
            cands = [_cand("C1", "PT1", with_binding=True),
                     _cand("C2", "PT1", with_binding=True),
                     _cand("C3", "PT1", with_binding=False)]       # <-- one unlabelled target
            case.import_json("candidates", {"patient": "PT1", "records": cands})
            # outcomes for two of the three (partial outcome labelling), via a paired pre/post file
            case.import_json("prepost", {"patient": "PT1", "records": [
                OrderedDict([("candidate_id", "C1"), ("patient", "PT1"),
                             ("induced_call", "newly_detected"), ("source", {"citation": "t"})]),
                OrderedDict([("candidate_id", "C2"), ("patient", "PT1"),
                             ("induced_call", "no_response"), ("source", {"citation": "t"})])]})
            sc = case.shortlist()
            self.assertFalse(sc["supported"])                      # any missing binding withholds the ranking
            self.assertIn("C3", sc["missing_binding_for"])
            cov = case.coverage_report()
            self.assertEqual(cov["n_candidates"], 3)
            self.assertEqual(cov["n_comparable"], 2)               # C1, C2 carry the input
            self.assertEqual(cov["n_not_comparable"], 1)           # C3 does not
            self.assertEqual(cov["n_with_observed_outcome"], 2)    # C1, C2 have outcomes
            self.assertEqual(cov["n_scorable"], 2)
            self.assertIn("data_request", cov)
            by = {r["candidate_id"]: r for r in cov["per_candidate"]}
            self.assertFalse(by["C3"]["comparable_in_ranking"])
            self.assertTrue(any("binding" in w for w in by["C3"]["unavailable_reasons"]))

    def test_outcome_without_input_is_not_comparable(self):
        """A target with an observed outcome but NO pretreatment input is not comparable — outcomes are read
        only to score, never as a prediction input."""
        with tempfile.TemporaryDirectory() as d:
            store = vc.VaccineCaseStore(Path(d) / "vaccine-cases")
            case = _case(store, patient="PT1")
            case.import_json("candidates", {"patient": "PT1", "records": [_cand("C1", "PT1", with_binding=False)]})
            case.import_json("prepost", {"patient": "PT1", "records": [
                OrderedDict([("candidate_id", "C1"), ("patient", "PT1"),
                             ("induced_call", "newly_detected"), ("source", {"citation": "t"})])]})
            cov = case.coverage_report()
            self.assertEqual(cov["n_with_observed_outcome"], 1)
            self.assertEqual(cov["n_comparable"], 0)
            self.assertEqual(cov["n_scorable"], 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
