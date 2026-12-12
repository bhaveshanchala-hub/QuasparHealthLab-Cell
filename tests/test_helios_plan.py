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


class SwapMargins(unittest.TestCase):
    def test_top_two_and_shortlist_swap(self):
        plan = hp.hx014_plan()
        m = hp.swap_margins(plan, "decrease")
        self.assertTrue(m["synthetic"])
        self.assertEqual(m["top_two"]["leader"], "H01")
        self.assertEqual(m["top_two"]["runner_up"], "H06")
        self.assertAlmostEqual(m["top_two"]["margin"], 0.2, places=4)   # 1.9 - 1.7
        self.assertTrue(m["top_two"]["close"])                           # under 0.3
        self.assertEqual(m["shortlist_swap"]["weakest_selected"], "H03")
        self.assertEqual(m["shortlist_swap"]["strongest_left_off"], "H06")
        self.assertAlmostEqual(m["shortlist_swap"]["margin"], 0.3, places=4)


class Overrides(unittest.TestCase):
    def test_swap_in_alternative_is_recorded_and_flagged_over_budget(self):
        candidates, limits, control = hp.hx014_case()
        base = ["H01", "H03", "H07"]
        ov = hp.apply_overrides(candidates, limits, control, base, [
            {"action": "remove", "id": "H03", "reason": "prioritise biology", "by": "AB"},
            {"action": "add", "id": "H06", "reason": "strongest signal", "by": "AB"}], "decrease")
        self.assertEqual(sorted(ov["shortlist"]), ["H01", "H06", "H07"])
        self.assertFalse(ov["feasible"])
        self.assertTrue(ov["over_budget"])
        self.assertEqual(ov["material_units_used"], 9)
        self.assertEqual([o["id"] for o in ov["overrides"]], ["H03", "H06"])
        self.assertTrue(all(o["reason"] and o["by"] == "AB" for o in ov["overrides"]))

    def test_override_requires_a_reason(self):
        candidates, limits, control = hp.hx014_case()
        with self.assertRaises(ValueError):
            hp.apply_overrides(candidates, limits, control, ["H01"],
                               [{"action": "remove", "id": "H01", "reason": "", "by": "AB"}], "decrease")

    def test_suggest_replacement_fits_the_freed_budget(self):
        candidates, limits, control = hp.hx014_case()
        rep = hp.suggest_replacement(candidates, limits, control, ["H01", "H03", "H07"], "H03", "decrease")
        self.assertIsNotNone(rep)
        self.assertLessEqual(rep["units_after"], limits["material_units"])   # the suggestion actually fits


class Exports(unittest.TestCase):
    def test_three_identifiable_exports_carry_the_synthetic_label(self):
        plan = hp.hx014_plan()
        outcome = hp.score_outcomes(["H01", "H03", "H07"], ["H01", "H06", "H07"])
        ex = hp.exports(plan, outcome)
        # study plan is valid JSON and carries the lock + synthetic flag
        import json
        study = json.loads(ex["study_plan_json"])
        self.assertTrue(study["synthetic"])
        self.assertEqual(len(study["lock"]["sha256"]), 64)
        # sample sheet: one row per tested candidate + the shared control, all labelled synthetic
        sample_lines = [ln for ln in ex["sample_sheet_csv"].splitlines() if ln]
        self.assertEqual(len(sample_lines), 1 + 3 + 1)                       # header + 3 tests + control
        self.assertTrue(all("SYNTHETIC" in ln for ln in sample_lines[1:]))
        # results: three separately identifiable rows, each with its own id, plus the control row
        rows = ex["results_table_rows"]
        test_rows = [r for r in rows if r["role"] == "test"]
        self.assertEqual(len(test_rows), 3)
        self.assertEqual(len({r["result_id"] for r in test_rows}), 3)
        self.assertTrue(all(r["label"] == "SYNTHETIC" for r in rows))

    def test_exports_follow_an_override(self):
        plan = hp.hx014_plan()
        outcome = hp.score_outcomes(["H01", "H07", "H06"], ["H01", "H06", "H07"])
        ex = hp.exports(plan, outcome, ["H01", "H07", "H06"], override_plan={"note": "overridden"})
        import json
        study = json.loads(ex["study_plan_json"])
        self.assertEqual(study["shortlist"], ["H01", "H07", "H06"])
        self.assertIn("override_plan", study)
        self.assertIn("H06", ex["sample_sheet_csv"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
