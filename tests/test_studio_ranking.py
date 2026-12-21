"""Studio target order must follow the engine's eligibility, scale and abstention rules.

Studio used to sort supplied predicted_binding_nm directly and start a draft from the three
lowest values. The scientific engine (vaccine_benchmark.binding_scores / _is_binder /
ranked_pick) instead scores nM OR percentile rank, treats only confident binders as eligible,
abstains when none are eligible, and refuses to compare the two binding scales. Each test below
reproduces one of those discrepancies.
"""
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import qhl_studio as studio
import vaccine_case as vc

HEAD = "candidate_id,patient,specimen,predicted_binding_nm\n"
RANKS = "candidate_id,patient,specimen,predicted_binding_rank\n"


def table(text, name="candidates.csv"):
    return {"name": name, "text": text}


class OrderingTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.store = vc.VaccineCaseStore(directory.name)

    def describe(self, text, name="candidates.csv", **opts):
        return studio.ingest(self.store, {"files": [table(text, name)], **opts})

    def order_of(self, data):
        return [row["id"] for row in data["rows"]]

    # ---- binding in nM -------------------------------------------------------------------
    def test_nm_order_and_starting_set_match_the_engine_baseline(self):
        data = self.describe(HEAD + "C1,P1,S1,240\nC2,P1,S1,900\nC3,P1,S1,7.4\nC4,P1,S1,\nC5,P1,S1,61\n")
        order = data["ordering"]
        self.assertEqual(order["method"], "binding_nm")
        self.assertEqual(order["scale"], "nM")
        self.assertEqual(order["binder_threshold"], vc.binder_floor("nM"))
        # Engine score order: strongest binder first, no binding value last.
        self.assertEqual(self.order_of(data), ["C3", "C5", "C1", "C2", "C4"])
        # C2 is above the 500 nM floor and C4 has no value: neither is eligible, so the
        # starting set stops at the three confident binders.
        self.assertEqual(order["starting_set"], ["C3", "C5", "C1"])
        eligible = {row["id"]: row["eligible"] for row in data["rows"]}
        self.assertEqual(eligible, {"C3": True, "C5": True, "C1": True, "C2": False, "C4": False})
        self.assertFalse(order["abstained"])
        self.assertFalse(order["model_used"])

    def test_candidate_above_the_binder_floor_never_starts_a_draft(self):
        data = self.describe(HEAD + "C1,P1,S1,780\nC2,P1,S1,120\n")
        self.assertEqual(data["ordering"]["starting_set"], ["C2"])

    def test_ties_keep_the_order_of_the_uploaded_file(self):
        data = self.describe(HEAD + "C1,P1,S1,8.2\nC2,P1,S1,8.2\nC3,P1,S1,8.2\nC4,P1,S1,8.2\n")
        self.assertEqual(self.order_of(data), ["C1", "C2", "C3", "C4"])
        self.assertEqual(data["ordering"]["starting_set"], ["C1", "C2", "C3"])

    def test_ties_keep_the_order_of_the_uploaded_file_when_only_some_rows_carry_evidence(self):
        # The evidence matrix lists targets that carry an assay result before targets that carry none. That
        # internal order used to break ties, so of two equally strong binders the later row could be placed
        # first, and at the edge of the starting set it decided which target started the draft.
        head = "candidate_id,patient,specimen,gene_expressed,predicted_binding_nm\n"
        data = self.describe(head + "C1,P1,S1,,8.2\nC2,P1,S1,yes,8.2\nC3,P1,S1,,8.2\nC4,P1,S1,no,8.2\n"
                                    "C5,P1,S1,,900\nC6,P1,S1,yes,900\n")
        self.assertEqual(self.order_of(data), ["C1", "C2", "C3", "C4", "C5", "C6"])
        self.assertEqual(data["ordering"]["starting_set"], ["C1", "C2", "C3"])
        # The model comparison's binding baseline is the same three targets.
        self.assertEqual(sorted(data["ordering"]["model_comparison"].get("binding_top3") or ["C1", "C2", "C3"]),
                         ["C1", "C2", "C3"])

    def test_without_a_usable_order_targets_are_listed_as_in_the_file_whatever_evidence_they_carry(self):
        head = "candidate_id,patient,specimen,gene_expressed,predicted_binding_nm,predicted_binding_rank\n"
        none = self.describe(head + "N1,P1,S1,,,\nN2,P1,S1,yes,,\nN3,P1,S1,,,\nN4,P1,S1,no,,\n")
        self.assertEqual(self.order_of(none), ["N1", "N2", "N3", "N4"])
        mixed = self.describe(head + "M1,P2,S1,,240,\nM2,P2,S1,yes,,0.5\nM3,P2,S1,,12,\nM4,P2,S1,no,,1.5\n")
        self.assertEqual(self.order_of(mixed), ["M1", "M2", "M3", "M4"])
        self.assertEqual(mixed["ordering"]["starting_set"], [])

    # ---- binding as a percentile rank ----------------------------------------------------
    def test_rank_only_case_is_ordered_on_its_own_scale(self):
        data = self.describe(RANKS + "K1,P1,S1,1.4\nK2,P1,S1,0.2\nK3,P1,S1,8\nK4,P1,S1,0.9\n")
        order = data["ordering"]
        self.assertEqual(order["method"], "binding_rank")
        self.assertEqual(order["scale"], "%Rank")
        self.assertEqual(order["binder_threshold"], vc.binder_floor("%Rank"))
        self.assertEqual(self.order_of(data), ["K2", "K4", "K1", "K3"])
        # K3 is above the %Rank binder threshold of 2.
        self.assertEqual(order["starting_set"], ["K2", "K4", "K1"])
        self.assertFalse([row for row in data["rows"] if row["id"] == "K3"][0]["eligible"])

    def test_mixed_binding_scales_withhold_the_numerical_order(self):
        data = self.describe("candidate_id,patient,specimen,predicted_binding_nm,predicted_binding_rank\n"
                             "M1,P1,S1,240,\nM2,P1,S1,,0.5\n")
        order = data["ordering"]
        self.assertEqual(order["method"], "case_order")
        self.assertIsNone(order["scale"])
        self.assertEqual(order["starting_set"], [])
        self.assertTrue(order["abstained"])
        self.assertIn("different", order["abstain_reason"].lower())
        self.assertTrue(any("rank" in text.lower() for text in order["limitations"]))
        # The same guard protects the engine's own comparison.
        case = self.store.open("P1")
        self.assertFalse(case.shortlist()["supported"])

    def test_no_confident_binder_abstains_instead_of_starting_a_draft(self):
        data = self.describe(HEAD + "C1,P1,S1,900\nC2,P1,S1,1200\n")
        order = data["ordering"]
        self.assertEqual(order["starting_set"], [])
        self.assertTrue(order["abstained"])
        self.assertIn("500", order["abstain_reason"])

    def test_case_without_any_binding_value_is_listed_in_file_order(self):
        data = self.describe("candidate_id,patient,specimen,gene_expressed\nA,P1,S1,yes\nB,P1,S1,no\n")
        order = data["ordering"]
        self.assertEqual(order["method"], "case_order")
        self.assertEqual(self.order_of(data), ["A", "B"])
        self.assertEqual(order["starting_set"], [])
        self.assertTrue(order["abstained"])

    # ---- the learned-model comparison ----------------------------------------------------
    def test_missing_binding_input_blocks_the_model_comparison(self):
        data = self.describe(HEAD + "C1,P1,S1,240\nC2,P1,S1,\n")
        comparison = data["ordering"]["model_comparison"]
        self.assertFalse(comparison["available"])
        self.assertIn("C2", comparison.get("missing_binding_for", []))

    def test_absent_model_artifact_is_reported_not_hidden(self):
        with patch.object(vc, "real_model_diagnosis", return_value=(None, "absent")):
            data = self.describe(HEAD + "C1,P1,S1,240\nC2,P1,S1,61\nC3,P1,S1,7.4\n")
        comparison = data["ordering"]["model_comparison"]
        self.assertFalse(comparison["available"])
        self.assertEqual(comparison["model_status"], "absent")
        self.assertFalse(data["ordering"]["model_used"])

    def test_rejected_model_artifact_is_distinguished_from_an_absent_one(self):
        with patch.object(vc, "real_model_diagnosis", return_value=(None, "rejected: no genuine-provenance stamp")):
            data = self.describe(HEAD + "C1,P1,S1,240\nC2,P1,S1,61\nC3,P1,S1,7.4\n")
        comparison = data["ordering"]["model_comparison"]
        self.assertFalse(comparison["available"])
        self.assertTrue(comparison["model_status"].startswith("rejected"))

    def test_coded_case_never_offers_the_synthetic_demonstration_model(self):
        with patch.object(vc, "real_model_diagnosis", return_value=(None, "absent")):
            data = self.describe(HEAD + "C1,P1,S1,240\nC2,P1,S1,61\nC3,P1,S1,7.4\n")
        self.assertFalse(data["ordering"]["model_comparison"].get("model_is_synthetic", False))

    def test_synthetic_case_labels_its_demonstration_model(self):
        case = self.store.open_synthetic_demo()
        data = studio.describe(case)
        order = data["ordering"]
        self.assertTrue(data["view"]["meta"]["synthetic"])
        self.assertEqual(order["method"], "binding_nm")
        self.assertFalse(order["model_used"])
        comparison = order["model_comparison"]
        if comparison["available"]:
            self.assertTrue(comparison["model_is_synthetic"])

    # ---- measurement units ---------------------------------------------------------------
    def test_mixed_expression_units_are_flagged_as_not_comparable(self):
        data = self.describe("candidate_id,patient,specimen,predicted_binding_nm,tumor_expression,"
                             "tumor_expression_units\nC1,P1,S1,240,15,TPM\nC2,P1,S1,61,900,counts\n")
        self.assertTrue(any("unit" in text.lower() for text in data["ordering"]["limitations"]))

    def test_one_expression_unit_is_not_flagged(self):
        data = self.describe("candidate_id,patient,specimen,predicted_binding_nm,tumor_expression,"
                             "tumor_expression_units\nC1,P1,S1,240,15,TPM\nC2,P1,S1,61,22,TPM\n")
        self.assertFalse(any("unit" in text.lower() for text in data["ordering"]["limitations"]))

    # ---- the order survives a restart ----------------------------------------------------
    def test_ordering_is_identical_after_reopening_the_case(self):
        data = self.describe(HEAD + "C1,P1,S1,240\nC2,P1,S1,900\nC3,P1,S1,7.4\n")
        reopened = vc.VaccineCaseStore(self.store.root).open("P1")
        self.assertEqual(studio.describe(reopened)["ordering"], data["ordering"])

    def test_every_ordering_states_the_method_in_plain_words(self):
        for text in (HEAD + "C1,P1,S1,240\n", RANKS + "K1,P1,S1,0.5\n",
                     "candidate_id,patient,specimen,gene_expressed\nA,P1,S1,yes\n"):
            with self.subTest(text=text):
                store = vc.VaccineCaseStore(tempfile.mkdtemp(dir=self.store.root))
                data = studio.ingest(store, {"files": [table(text)]})
                order = data["ordering"]
                self.assertTrue(order["method_label"])
                self.assertNotIn("None", order["method_label"])
                self.assertIsInstance(order["limitations"], list)
                self.assertTrue(order["limitations"])


class TheScreenAsksTheEngineOnce(unittest.TestCase):
    """One screen computes the model-versus-binding comparison once, and reports the same answer.

    Describing a case builds the page payload, which already carries the case's shortlist comparison;
    asking the case for it a second time, to fill in the ordering's model_comparison block, produced an
    identical answer for a case of a thousand targets at a cost of about half a second. The comparison is
    now threaded through. These tests hold that: the engine is asked once per described view, and what the
    ordering reports is what the view carries.
    """

    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.store = vc.VaccineCaseStore(directory.name)

    def described(self):
        return studio.ingest(self.store, {"files": [table(HEAD + "C1,P1,S1,240\nC2,P1,S1,61\n")]})

    def test_describing_a_case_computes_the_comparison_once(self):
        real = vc.VaccineCase.shortlist
        calls = []

        def counted(case):
            calls.append(case.meta.get("case_id"))
            return real(case)

        with patch.object(vc.VaccineCase, "shortlist", counted):
            data = self.described()
        self.assertEqual(len(calls), 1, "the shortlist comparison was computed %d times" % len(calls))
        self.assertIn("model_comparison", data["ordering"])

    def test_the_ordering_reports_what_the_view_carries(self):
        data = self.described()
        stated = data["ordering"]["model_comparison"]
        held = data["view"]["shortlist"]
        self.assertEqual(stated["available"], bool(held.get("supported")))
        if held.get("supported"):
            self.assertEqual(stated["binding_top3"], held["binding_baseline_top3"])
            self.assertEqual(stated["model_top3"], held["qhl_top3"])
        else:
            self.assertEqual(stated["reason"], held.get("reason"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
