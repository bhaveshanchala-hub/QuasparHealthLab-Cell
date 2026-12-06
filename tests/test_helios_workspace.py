"""Unit test for the Helios Lab case assembled by the workspace server (src/workspace.py helios_case)."""
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import workspace as ws  # noqa: E402


class HeliosCase(unittest.TestCase):
    def test_case_has_three_views_worth_of_data(self):
        c = ws.helios_case()
        self.assertTrue(c["synthetic"])
        self.assertEqual(c["case"], "HX-014")
        # Candidates view: ten candidates, one insufficient
        self.assertEqual(len(c["plan"]["candidates"]), 10)
        self.assertEqual([h["id"] for h in c["plan"]["insufficient_evidence"]], ["H09"])
        # Study plan view: the shortlist and the dropped pick
        sl = c["plan"]["practical_shortlist"]
        self.assertEqual(sorted(sl["shortlist"]), ["H01", "H03", "H07"])
        self.assertEqual(sl["material_units_used"], 7)
        self.assertTrue(any(d["id"] == "H06" for d in sl["biologically_ranked_but_dropped"]))
        # lock present
        self.assertEqual(len(c["lock"]["sha256"]), 64)
        # Results view: the synthetic outcome counts
        self.assertEqual(c["outcome"]["n_hits_found"], 2)
        self.assertEqual(c["outcome"]["n_known_hit_missed"], 1)
        self.assertEqual(c["outcome"]["n_selected_negative"], 1)

    def test_candidate_evidence_fields_present(self):
        c = ws.helios_case()
        for cand in c["plan"]["candidates"]:
            ev = cand.get("evidence", {})
            self.assertIn("supporting_tumor_features", ev)
            self.assertIn("contrary_evidence", ev)
            self.assertIn("source", ev)

    def test_benchmark_absent_until_scored(self):
        # Until experiments/helios-shortlist-1/result.json exists, the Results view has no benchmark block.
        c = ws.helios_case()
        if not (ROOT / "experiments" / "helios-shortlist-1" / "result.json").exists():
            self.assertIsNone(c["benchmark"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
