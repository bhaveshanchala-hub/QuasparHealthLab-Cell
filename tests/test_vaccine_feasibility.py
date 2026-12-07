"""Unit tests for the TESLA retrospective-ranking feasibility planner. No licensed data, no network."""
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import vaccine_feasibility as vf  # noqa: E402


class Recovered(unittest.TestCase):
    def test_all_hits_in_budget(self):
        r, n = vf._recovered([5, 4, 3, 2, 1], [True, True, True, False, False], 3, np.random.default_rng(0))
        self.assertEqual((r, n), (3.0, 3))

    def test_no_hits_in_budget(self):
        r, n = vf._recovered([5, 4, 3, 2, 1], [False, False, False, True, True], 3, np.random.default_rng(0))
        self.assertEqual((r, n), (0.0, 2))

    def test_tie_at_boundary_is_fractional(self):
        # top (score 9) certain and not recognized; 2 slots among 4 tied at 5, 2 recognized -> 2*2/4 = 1.0
        r, n = vf._recovered([9, 5, 5, 5, 5], [False, True, True, False, False], 3, np.random.default_rng(0))
        self.assertAlmostEqual(r, 1.0)
        self.assertEqual(n, 2)


class Budget(unittest.TestCase):
    def test_reference_and_ceiling(self):
        patients = [
            {"patient": "A", "recognized": [True, False, False, False], "scores": {"m": [1.0, 0, 0, 0]}},
            {"patient": "B", "recognized": [True] * 5, "scores": {"m": [5, 4, 3, 2, 1]}},
        ]
        out = vf.budget_of_three(patients, ["m"], budget=3)
        a, b = out["per_patient"]
        self.assertEqual((a["random_pick"], a["ceiling"], a["m"]), (0.75, 1.0, 1.0))
        self.assertEqual((b["m"], b["ceiling"], b["random_pick"]), (3.0, 3.0, 3.0))
        self.assertEqual(out["summary"]["m"]["total_recovered"], 4.0)


class Paired(unittest.TestCase):
    def test_unit_is_patient(self):
        patients = vf.synthetic_fixture()
        p = vf.paired_advantage(patients, "composite", "binding_baseline")
        self.assertEqual(p["resampling_unit"], "patient")
        self.assertEqual(p["n_patients"], vf.TESLA_PATIENTS)
        self.assertEqual(len(p["per_patient_diffs"]), vf.TESLA_PATIENTS)
        self.assertLessEqual(p["ci95"][0], p["observed_mean_diff_per_patient"])
        self.assertGreaterEqual(p["ci95"][1], p["observed_mean_diff_per_patient"])


class Fixture(unittest.TestCase):
    def test_matches_public_marginals_only(self):
        patients = vf.synthetic_fixture()
        self.assertEqual(len(patients), vf.TESLA_PATIENTS)
        total = sum(len(p["recognized"]) for p in patients)
        pos = sum(int(np.sum(p["recognized"])) for p in patients)
        self.assertEqual(total, vf.TESLA_CANDIDATES)
        self.assertEqual(pos, vf.TESLA_POSITIVES)

    def test_composite_beats_shuffled(self):
        patients = vf.synthetic_fixture()
        out = vf.budget_of_three(patients, ["composite", "shuffled_control"])
        self.assertGreater(out["summary"]["composite"]["total_recovered"],
                           out["summary"]["shuffled_control"]["total_recovered"])


class Audit(unittest.TestCase):
    def test_verdict_is_cautious(self):
        f = vf.feasibility()
        self.assertEqual(f["n_patients"], 6)
        self.assertIn("not powered", f["verdict"].lower())
        self.assertEqual(f["base_recognition_rate"], round(37 / 608, 4))

    def test_audit_commits_no_data(self):
        a = vf.audit_record()
        self.assertTrue(a["committed_data"].startswith("none"))
        self.assertEqual(a["design"]["public_marginals"]["candidates"], 608)
        self.assertEqual(len(a["design_sha256"]), 64)


def _synthetic_candidates():
    """A tiny synthetic candidate list (NOT TESLA data) to exercise the panel view: two patients, three
    full panels of 10, built so the comparator's behaviour is predictable."""
    cands = []
    # patient P1: 20 candidates (two panels). In panel 0 the two positives are strong binders (low nM);
    # in panel 1 the positive is a weak binder (above the floor) so it cannot be a confident pick.
    for i in range(20):
        panel = i // 10
        recognized = (panel == 0 and i in (0, 1)) or (panel == 1 and i == 10)
        if panel == 0:
            aff = 10.0 + i if recognized else 2000.0 + i      # positives are the strongest binders
        else:
            aff = 5000.0 if recognized else 50.0 + i          # positive is a weak binder -> not picked
        cands.append({"patient": "P1", "candidate": f"P1-{i:03d}", "recognized": recognized,
                      "binding_affinity": aff})
    # patient P2: 10 candidates, ALL weak binders (> floor) -> the comparator abstains on the whole panel.
    for i in range(10):
        cands.append({"patient": "P2", "candidate": f"P2-{i:03d}", "recognized": i == 0,
                      "binding_affinity": 3000.0 + i})
    return cands


class Separability(unittest.TestCase):
    def test_inputs_and_outcome_are_separable_in_the_obtainable_table(self):
        s = vf.separability()
        self.assertIn(vf.COMPARATOR_INPUT, s["inputs_present"])
        self.assertEqual(s["outcome_present"], "VALIDATED")
        self.assertTrue(s["inputs_separable_from_outcome"])
        self.assertEqual(s["missing_partner_inputs_for_retrospective"], [])
        self.assertTrue(len(s["missing_partner_inputs_for_prospective"]) >= 1)


class Reconstruction(unittest.TestCase):
    def test_panels_are_outcome_blind_and_full_only(self):
        cands = _synthetic_candidates()
        panels, dropped = vf.reconstruct_panels(cands, panel_size=10)
        # 3 full panels (P1 x2, P2 x1); every panel has exactly 10 members
        self.assertEqual(len(panels), 3)
        self.assertTrue(all(len(p["members"]) == 10 for p in panels))
        self.assertTrue(all(p["reconstructed"] for p in panels))
        self.assertEqual(dropped["dropped_candidates_in_partial_panels"], 0)
        # the order key is the candidate id, never the label: shuffling input order gives the same panels
        import random
        shuffled = cands[:]
        random.Random(1).shuffle(shuffled)
        panels2, _ = vf.reconstruct_panels(shuffled, panel_size=10)
        self.assertEqual([[m["candidate"] for m in p["members"]] for p in panels],
                         [[m["candidate"] for m in p["members"]] for p in panels2])

    def test_partial_panels_dropped_and_counted(self):
        cands = _synthetic_candidates() + [{"patient": "P1", "candidate": "P1-900", "recognized": True,
                                            "binding_affinity": 1.0}]
        panels, dropped = vf.reconstruct_panels(cands, panel_size=10)
        self.assertEqual(len(panels), 3)                       # the extra candidate makes a partial panel
        self.assertEqual(dropped["dropped_candidates_in_partial_panels"], 1)
        self.assertEqual(dropped["dropped_positives_in_partial_panels"], 1)


class Comparator(unittest.TestCase):
    def test_abstains_when_no_confident_binder(self):
        members = [{"candidate": f"x{i}", "recognized": i == 0, "binding_affinity": 3000.0} for i in range(10)]
        picks, abstained = vf.comparator_pick(members, budget=3, floor_nm=500.0)
        self.assertTrue(abstained)
        self.assertEqual(picks, [])

    def test_picks_strongest_binders(self):
        members = [{"candidate": f"x{i}", "recognized": i in (0, 1), "binding_affinity": aff}
                   for i, aff in enumerate([10, 20, 30, 600, 700])]
        picks, abstained = vf.comparator_pick(members, budget=3, floor_nm=500.0)
        self.assertFalse(abstained)
        self.assertEqual([m["candidate"] for m in picks], ["x0", "x1", "x2"])    # only the 3 binders <=500


class Panels(unittest.TestCase):
    def test_metrics_and_untested_unknown(self):
        agg, per_panel = vf.score_panels(_synthetic_candidates(), budget=3, panel_size=10, floor_nm=500.0)
        d = agg["denominators"]
        r = agg["results"]
        self.assertEqual(d["panels"], 3)
        self.assertEqual(d["panels_abstained"], 1)               # P2 all-weak -> abstain
        self.assertEqual(r["abstentions"], 1)
        self.assertEqual(r["hits_in_three"], 2)                  # P1 panel 0: both strong-binder positives
        # P1 panel 1 positive is a weak binder: picked candidates miss it -> a complete miss, and it counts
        # as a known positive missed; its being unselected is "unknown", never scored as a true negative.
        self.assertEqual(r["complete_misses_panels_with_positive_but_zero_recovered"], 1)
        self.assertGreaterEqual(r["known_positives_missed"], 1)
        self.assertIn("UNKNOWN", agg["comparator"]["untested_candidates"])
        self.assertEqual(d["positives_in_abstained_panels"], 1)  # P2's single positive, not claimed


class PanelsLock(unittest.TestCase):
    def test_lock_is_deterministic_and_commits_rule_only(self):
        a, b = vf.panels_lock(), vf.panels_lock()
        self.assertEqual(a["sha256"], b["sha256"])
        self.assertEqual(len(a["sha256"]), 64)
        self.assertEqual(a["spec"]["comparator_input"], vf.COMPARATOR_INPUT)
        self.assertEqual(a["spec"]["budget"], 3)
        self.assertIn("not committed", a["note"])


class ShadowAndGpu(unittest.TestCase):
    def test_shadow_never_acts_before_graduation(self):
        s = vf.shadow_mode_protocol()
        self.assertIn("never", s)
        self.assertIn("graduation", " ".join(s.keys()).lower() + s["graduation_criteria"].lower())

    def test_no_gpu_rented(self):
        g = vf.gpu_proposal()
        self.assertFalse(g["gpu_needed_for_this_benchmark"])
        self.assertFalse(g["if_a_future_ranker_needed_a_gpu"]["rented_now"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
