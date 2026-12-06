"""Unit tests for the HX-014 study planner: biological ranking vs practical shortlist, lock, outcomes."""
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import helios_plan as hp  # noqa: E402


class Ranking(unittest.TestCase):
    def test_biological_order_and_insufficient(self):
        candidates, limits, control = hp.hx014_case()
        ranking, held = hp.biological_ranking(candidates, "decrease")
        # most negative effect ranks first; H01(-1.9) > H06(-1.7) > H07(-1.5) > H03(-1.4)
        self.assertEqual([r["id"] for r in ranking[:4]], ["H01", "H06", "H07", "H03"])
        # H09 has no effect -> held as insufficient, not ranked
        self.assertEqual([h["id"] for h in held], ["H09"])
        self.assertNotIn("H09", [r["id"] for r in ranking])

    def test_direction_flip(self):
        cands = [{"id": "A", "predicted_effect": 1.0, "units": 1, "cost": 1},
                 {"id": "B", "predicted_effect": -1.0, "units": 1, "cost": 1}]
        inc, _ = hp.biological_ranking(cands, "increase")
        dec, _ = hp.biological_ranking(cands, "decrease")
        self.assertEqual(inc[0]["id"], "A")
        self.assertEqual(dec[0]["id"], "B")


class Shortlist(unittest.TestCase):
    def test_hx014_shortlist_is_h01_h03_h07(self):
        candidates, limits, control = hp.hx014_case()
        sl = hp.practical_shortlist(candidates, limits, control, "decrease")
        self.assertEqual(sorted(sl["shortlist"]), ["H01", "H03", "H07"])
        self.assertEqual(sl["material_units_used"], 7)   # 2+2+2 + 1 control
        self.assertEqual(sl["cost_used"], 430)           # 100+110+120 + 100 control
        self.assertLessEqual(sl["material_units_used"], limits["material_units"])
        self.assertLessEqual(sl["cost_used"], limits["money"])

    def test_h06_dropped_because_it_does_not_fit(self):
        candidates, limits, control = hp.hx014_case()
        sl = hp.practical_shortlist(candidates, limits, control, "decrease")
        dropped = {d["id"]: d for d in sl["biologically_ranked_but_dropped"]}
        self.assertIn("H06", dropped)
        self.assertFalse(dropped["H06"]["fits"])
        self.assertEqual(dropped["H06"]["units_if_swapped"], 9)   # exceeds the 8-unit budget

    def test_shortlist_respects_a_tight_budget(self):
        candidates, limits, control = hp.hx014_case()
        tight = dict(limits, material_units=5)      # control(1) + only 2 candidates of 2 units
        sl = hp.practical_shortlist(candidates, tight, control, "decrease")
        self.assertEqual(sl["slots_used"], 2)
        self.assertLessEqual(sl["material_units_used"], 5)


class Outcomes(unittest.TestCase):
    def test_hx014_outcome_counts(self):
        o = hp.score_outcomes(["H01", "H03", "H07"], ["H01", "H06", "H07"])
        self.assertEqual(o["n_hits_found"], 2)
        self.assertEqual(o["hits_found"], ["H01", "H07"])
        self.assertEqual(o["known_hit_missed"], ["H06"])   # positive but not tested
        self.assertEqual(o["selected_negative"], ["H03"])  # tested but not positive
        self.assertTrue(o["synthetic"])


class Lock(unittest.TestCase):
    def test_lock_is_deterministic_and_order_independent(self):
        a = hp.lock_shortlist({"shortlist": ["H01", "H03", "H07"], "shared_control": "C",
                               "slots": 3, "material_units_budget": 8, "money_budget": 500})
        b = hp.lock_shortlist({"shortlist": ["H07", "H01", "H03"], "shared_control": "C",
                               "slots": 3, "material_units_budget": 8, "money_budget": 500})
        self.assertEqual(a["sha256"], b["sha256"])
        self.assertEqual(len(a["sha256"]), 64)

    def test_full_plan_runs(self):
        plan = hp.hx014_plan()
        self.assertEqual(plan["case"], "HX-014")
        self.assertTrue(plan["synthetic"])
        self.assertEqual(sorted(plan["practical_shortlist"]["shortlist"]), ["H01", "H03", "H07"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
