"""Regression tests for the honest retrospective feasibility test (src/sahin2026_retro.py).

Covers: the pre-registration is complete and fixed before any outcome join; the Sahin study is excluded from
the retrieval index; the feasibility audit on the real Sahin fixture is INFEASIBLE and names the exact missing
prediction-input columns; and a POSITIVE control (a case whose candidates DO carry the pretreatment inputs and
a response category) flips the audit to feasible — so the verdict is data-driven, not hard-wired.
"""
import json
import sys
import tempfile
import unittest
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import sahin2026 as sh            # noqa: E402
import sahin2026_retro as retro   # noqa: E402
import vaccine_case as vc         # noqa: E402


class PreRegistration(unittest.TestCase):
    def test_plan_is_complete_and_fixed_before_outcomes(self):
        plan = retro.pre_registration()
        self.assertTrue(plan["registered_before_any_outcome_join"])
        self.assertEqual(plan["budget"], vc.BUDGET)
        self.assertEqual(plan["budget"], 3)
        for k in ("eligible_pool", "endpoint", "mapping_rule", "baseline", "missing_data_policy",
                  "retrieval_exclusion", "scoring", "label", "clinical_benefit"):
            self.assertIn(k, plan)
        self.assertEqual(plan["scoring"]["passes"], 1)                 # scored once
        self.assertIn("newly detected OR amplified", plan["endpoint"]["definition"])
        self.assertIn("UNANSWERED", plan["clinical_benefit"])
        # prediction inputs must NOT include any outcome-side field
        self.assertIn("forbidden", json.dumps(plan["prediction_side"]).lower())

    def test_write_plan_round_trips(self):
        with tempfile.TemporaryDirectory() as d:
            p = retro.write_plan(Path(d) / "plan.json")
            back = json.loads(Path(p).read_text())
        self.assertEqual(back["format"], "qhl-vaccine-retro-plan/1")

    def test_study_excluded_from_retrieval_index(self):
        excl = retro.RETRIEVAL_EXCLUSIONS
        self.assertEqual(excl["study"]["doi"], sh.SOURCE["doi"])
        self.assertIn("excluded", excl["rule"].lower())
        self.assertIn("zero ranking weight", excl["rule"].lower())


class FeasibilityAudit(unittest.TestCase):
    def _sahin_case(self, work_dir):
        case, report = sh._emit_case(sh._fixture_rows(), "SYNTHETIC-FIXTURE", "synthetic", work_dir,
                                     synthetic=True)
        self.assertIsNotNone(case)
        return case

    def test_sahin_fixture_is_infeasible_and_names_missing_columns(self):
        with tempfile.TemporaryDirectory() as d:
            case = self._sahin_case(d)
            v = retro.audit_join_feasibility(case)
        self.assertFalse(v["feasible"])
        self.assertEqual(v["on_screen"], "ranking comparison unavailable")
        # outcome side present (the authors' categories), prediction side absent
        self.assertTrue(v["outcome_side"]["response_categories_present"])
        self.assertGreater(v["outcome_side"]["n_responding_targets"], 0)
        self.assertEqual(sorted(v["prediction_side"]["missing_prediction_input_columns"]),
                         sorted(retro.PREDICTION_INPUTS.keys()))
        self.assertIn("predicted_binding_nm_or_rank",
                      v["prediction_side"]["missing_prediction_input_columns"])
        self.assertIn("data_request", v)

    def test_positive_control_with_pretreatment_inputs_is_feasible(self):
        """A case whose candidates DO carry pretreatment inputs and a response category flips to feasible —
        proving the audit reflects the data, not a hard-coded 'unavailable'."""
        pid = "PX"
        cands, pre = [], []
        for i in range(3):
            cid = f"PX-T{i}"
            cands.append(OrderedDict([
                ("candidate_id", cid), ("patient", pid), ("mhc_allele", "HLA-A*02:01"),
                ("peptide", "SIINFEKLV"),
                ("pretreatment", OrderedDict([
                    ("predicted_binding_nm", 50.0 + i), ("tumor_expression", 10.0 + i),
                    ("binding_stability", 1.0 + i), ("frac_hydrophobic", 0.4),
                    ("agretopicity", 2.0), ("foreignness", 0.3)])),
            ]))
            pre.append(OrderedDict([("candidate_id", cid), ("patient", pid),
                                    ("induced_call", "newly_detected" if i == 0 else "no_response"),
                                    ("source", OrderedDict([("citation", "unit-test")]))]))
        with tempfile.TemporaryDirectory() as d:
            store = vc.VaccineCaseStore(Path(d) / "vaccine-cases")
            case = store.create(title="pos control", patient=pid, tumour_type="x",
                                specimen=f"{pid} PBMC", specimen_type="PBMC", synthetic=True)
            case.import_json("candidates", {"patient": pid, "records": cands})
            case.import_json("prepost", {"patient": pid, "records": pre})
            v = retro.audit_join_feasibility(case)
        self.assertTrue(v["feasible"], v)
        self.assertEqual(v["prediction_side"]["candidates_missing_required_binding"], 0)
        self.assertEqual(v["prediction_side"]["missing_prediction_input_columns"], [])
        self.assertIn("next", v)


class DataRequest(unittest.TestCase):
    def test_data_request_names_prediction_inputs_and_keeps_outcome_separate(self):
        msg = retro.retro_data_request()
        self.assertIn("predicted_binding_nm_or_rank", msg)
        self.assertIn("tumor_expression", msg)
        self.assertIn("ranking comparison unavailable", msg)
        self.assertIn("OUTCOME-side", msg)
        self.assertIn(".data-cache/", msg)


if __name__ == "__main__":
    unittest.main(verbosity=2)
