#!/usr/bin/env python3
"""Regression tests for the TG4050 authentic paired-vaccine importer (Part 6).

Pure-function tests run on a small synthetic record set (no workbook needed). Workbook-gated tests run only
when the licensed Supplementary Data 1 is present under .data-cache/ and verify the published reconciliation,
the preserved Figure 3 discrepancy, and that no sequences leak into the repo-safe summary.

Run directly (no pytest):  python tests/test_tg4050.py
"""
import sys
import unittest
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import tg4050 as tg  # noqa: E402


def _rec(source_row, patient, neo, response, seq="SEQ", **over):
    """A synthetic record with all columns present (DFR/SFC filled so nothing reads as missing)."""
    base = OrderedDict([("source_row", source_row)])
    for key in tg.COL:
        base[key] = ""
    base["patient"] = patient
    base["neoantigen"] = neo
    base["sequence"] = seq
    base["response"] = response
    for p in ("bl", "d64"):
        base[f"{p}_sfc_1"] = base[f"{p}_sfc_2"] = base[f"{p}_sfc_3"] = "1"
        base[f"{p}_dmso_1"] = base[f"{p}_dmso_2"] = base[f"{p}_dmso_3"] = "1"
        base[f"{p}_dfr_adjp"] = "0.5"
        base[f"{p}_bgsub_sfc_per_mio"] = "<17"
    base["pair_dfr_adjp"] = "0.5"
    base["fold_change"] = "NA"
    base.update(over)
    base["is_mva_control"] = neo.upper() == tg.MVA_LABEL
    return base


def _cohort():
    """Two patients: HN01 (MVA control + de novo + stable + no response), HN02 (amplified + no response)."""
    return [
        _rec(4, "Pt HN01", "MVA", "De novo", seq="MVA"),
        _rec(5, "Pt HN01", "1", "De novo", seq="AAA"),
        _rec(6, "Pt HN01", "2", "Stable", seq="BBB"),
        _rec(7, "Pt HN01", "3", "No response", seq="CCC"),
        _rec(8, "Pt HN02", "MVA", "No response", seq="MVA"),
        _rec(9, "Pt HN02", "1", "Amplified", seq="DDD"),
        _rec(10, "Pt HN02", "2", "No response", seq="EEE"),
    ]


class PureFunctions(unittest.TestCase):
    def test_mva_controls_are_separated_from_patient_targets(self):
        recs = _cohort()
        pt = [r for r in recs if not r["is_mva_control"]]
        mva = [r for r in recs if r["is_mva_control"]]
        self.assertEqual(len(mva), 2)
        self.assertEqual(len(pt), 5)

    def test_response_map_keeps_the_two_questions_distinct(self):
        # Stable = recognized before, NOT a newly induced response.
        self.assertEqual(tg.RESPONSE_MAP["Stable"]["recognized_before"], True)
        self.assertEqual(tg.RESPONSE_MAP["Stable"]["response_after"], False)
        # De novo = not before, yes after.
        self.assertEqual(tg.RESPONSE_MAP["De novo"]["recognized_before"], False)
        self.assertEqual(tg.RESPONSE_MAP["De novo"]["response_after"], True)
        # Amplified = both.
        self.assertEqual(tg.RESPONSE_MAP["Amplified"]["recognized_before"], True)
        self.assertEqual(tg.RESPONSE_MAP["Amplified"]["response_after"], True)

    def test_evidence_summary_counts_the_two_questions(self):
        s = tg.evidence_summary(_cohort())
        self.assertEqual(s["patient_target_records"], 5)
        self.assertEqual(dict(s["induced_call_counts"]),
                         {"newly_detected": 1, "amplified": 1, "pre_existing_unchanged": 1, "no_response": 2})
        # recognized before = Amplified(1) + Stable(1) = 2; response after = De novo(1) + Amplified(1) = 2
        self.assertEqual(s["recognized_before_vaccination_baseline_positive"], 2)
        self.assertEqual(s["response_after_vaccination_de_novo_or_amplified"], 2)

    def test_evidence_records_carry_baseline_and_d64_provenance(self):
        recs = tg.evidence_records(_cohort(), patient="Pt HN02")
        self.assertEqual(len(recs), 2)   # MVA excluded by default
        amp = next(r for r in recs if r["author_response_call"] == "Amplified")
        self.assertIn("baseline", amp)
        self.assertIn("day64", amp)
        self.assertEqual(amp["recognized_before_vaccination"], True)
        self.assertEqual(amp["response_newly_detected_or_increased_after"], True)
        self.assertEqual(amp["source"]["source_row"], 9)
        self.assertEqual(amp["source"]["doi"], tg.SOURCE["doi"])

    def test_evidence_summary_leaks_no_sequences(self):
        # The repo-safe summary must not contain any peptide sequence anywhere.
        import json
        blob = json.dumps(tg.evidence_summary(_cohort()))
        for seq in ("AAA", "BBB", "CCC", "DDD", "EEE"):
            self.assertNotIn(seq, blob)

    def test_reconcile_flags_discrepancies_against_expected(self):
        # The synthetic cohort does NOT match the published totals, so reconcile must say so (not crash).
        report = tg.reconcile(_cohort())
        self.assertFalse(report["matches_expected"])
        self.assertTrue(report["discrepancies"])

    def test_feasibility_baseline_joins_but_selection_does_not(self):
        f = tg.join_feasibility(_cohort())
        self.assertTrue(f["baseline_per_target_join"]["feasible"])
        self.assertFalse(f["candidate_selection_comparison"]["feasible"])
        self.assertTrue(f["candidate_selection_comparison"]["missing_to_do_it_without_inventing_values"])


# --------------------------------------------------------------------------- workbook-gated
WB = tg.workbook_status()
HAVE_WB = WB["present"] and WB["verified"]


@unittest.skipUnless(HAVE_WB, "licensed TG4050 workbook not present under .data-cache/")
class RealWorkbook(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = tg.read_records()

    def test_reconciliation_reproduces_the_published_audit(self):
        r = tg.reconcile(self.records)
        self.assertTrue(r["matches_expected"], r["discrepancies"])
        self.assertEqual(r["patients"], 13)
        self.assertEqual(r["total_records"], 387)
        self.assertEqual(r["mva_control_records"], 13)
        self.assertEqual(r["patient_target_records"], 374)
        self.assertEqual(dict(r["all_records_response"]),
                         {"No response": 322, "Stable": 22, "Amplified": 9, "De novo": 34})
        self.assertEqual(dict(r["patient_target_response"]),
                         {"De novo": 26, "Amplified": 6, "Stable": 21, "No response": 321})

    def test_figure3_discrepancy_is_preserved_not_reconciled(self):
        f = tg.figure3_discrepancy(self.records)
        self.assertEqual(f["figure_reports_neoantigens"], 362)
        self.assertEqual(f["supplementary_data_1_patient_target_records"], 374)
        self.assertEqual(f["unexplained_gap"], 12)
        self.assertIn("UNRESOLVED", f["status"])
        # every tested hypothesis must be rejected (none explains the gap)
        self.assertTrue(all(not h["explains_gap"] for h in f["hypotheses_tested"]))
        self.assertIn("362 individual neoantigens", f["figure_legend_quote"])

    def test_no_baseline_or_d64_values_are_missing(self):
        r = tg.reconcile(self.records)
        self.assertEqual(r["missing_baseline_bgsub_sfc"], 0)
        self.assertEqual(r["missing_d64_bgsub_sfc"], 0)

    def test_evidence_summary_matches_audit_and_hides_sequences(self):
        import json
        s = tg.evidence_summary(self.records)
        self.assertEqual(dict(s["induced_call_counts"]),
                         {"newly_detected": 26, "amplified": 6, "pre_existing_unchanged": 21, "no_response": 321})
        self.assertEqual(s["recognized_before_vaccination_baseline_positive"], 27)   # 6 amplified + 21 stable
        self.assertEqual(s["response_after_vaccination_de_novo_or_amplified"], 32)   # 26 de novo + 6 amplified
        # a real peptide sequence must never appear in the repo-safe summary
        seq0 = tg.read_records()[0]["sequence"]
        self.assertTrue(seq0)
        self.assertNotIn(seq0, json.dumps(s))

    def test_data_request_names_missing_fields_and_the_denominator_gap(self):
        req = tg.data_request(self.records)
        self.assertEqual(req["unresolved_denominator"]["gap"], 12)
        self.assertTrue(req["missing_fields_for_a_selection_comparison"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
