"""Dependency-light regression tests for vaccine-induced-1.

Cover: the synthetic fixture reproduces Ott 2017 public marginals exactly; lock-before-reveal
verifies; abstention is honoured (no confident binder -> no forced pick); pick_three respects
the budget and the binder floor; the changed-pick classifier returns helped/hurt/no-effect
correctly; coverage and the patient-clustered bootstrap are arithmetically right; and the
`score` command refuses any path outside .data-cache/.
"""
import types
import unittest
from pathlib import Path

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import vaccine_induced as vi  # noqa: E402


class Fixture(unittest.TestCase):
    def test_cd8_marginals_exact(self):
        c = vi.synthetic_fixture(arm="cd8")
        self.assertEqual(len(c), 91)
        self.assertEqual(len({r["patient"] for r in c}), 6)
        self.assertEqual(sum(r["responder"] for r in c), 15)

    def test_cd4_marginals_exact(self):
        c = vi.synthetic_fixture(arm="cd4")
        self.assertEqual(len(c), 97)
        self.assertEqual(len({r["patient"] for r in c}), 6)
        self.assertEqual(sum(r["responder"] for r in c), 58)

    def test_fixture_deterministic(self):
        self.assertEqual(vi.synthetic_fixture(arm="cd8"), vi.synthetic_fixture(arm="cd8"))


class Pipeline(unittest.TestCase):
    def test_lock_verified_and_bounds(self):
        c = vi.synthetic_fixture(arm="cd8")
        res = vi.run_pipeline(c, "t")
        self.assertTrue(res["lock_verified"])
        for m in vi.METHODS:
            self.assertTrue(0 <= res["coverage_at_3"][m] <= res["n_patients"])
        # ceiling is an upper bound on every method's coverage
        for m in vi.METHODS:
            self.assertLessEqual(res["coverage_at_3"][m], res["ceiling_at_3_patients"])

    def test_cd4_is_saturated(self):
        # 60% responders -> every method catches a responder for every patient at budget 3
        res = vi.run_pipeline(vi.synthetic_fixture(arm="cd4"), "t")
        for m in vi.METHODS:
            self.assertEqual(res["coverage_at_3"][m], res["n_patients"])

    def test_lopo_scores_cover_all_and_deterministic(self):
        c = vi.synthetic_fixture(arm="cd8")
        s1 = vi._lopo_scores(c, include_published=False)
        s2 = vi._lopo_scores(c, include_published=False)
        self.assertEqual(set(s1), {r["cand_id"] for r in c})
        self.assertEqual(s1, s2)


class Abstention(unittest.TestCase):
    def test_abstains_when_no_binder(self):
        # all IC50 above the 500 nM floor -> no confident pick, not a forced spend
        cands = [{"patient": "P1", "cand_id": f"P1-{k}", "ic50_nm": 900.0,
                  "expr_tpm": 10.0, "mut_class": "anchor_sSNV", "responder": 0} for k in range(5)]
        scores = {c["cand_id"]: 1.0 for c in cands}
        ids, abst = vi.pick_three(cands, scores)
        self.assertEqual(ids, [])
        self.assertTrue(abst)

    def test_picks_only_binders_and_respects_budget(self):
        cands = ([{"patient": "P1", "cand_id": f"b{k}", "ic50_nm": 50.0,
                   "expr_tpm": 10.0, "mut_class": "anchor_sSNV", "responder": 0} for k in range(5)]
                 + [{"patient": "P1", "cand_id": f"x{k}", "ic50_nm": 800.0,
                     "expr_tpm": 10.0, "mut_class": "anchor_sSNV", "responder": 0} for k in range(5)])
        scores = {c["cand_id"]: (10.0 if c["cand_id"].startswith("x") else 1.0) for c in cands}
        ids, abst = vi.pick_three(cands, scores)
        self.assertFalse(abst)
        self.assertEqual(len(ids), 3)
        self.assertTrue(all(i.startswith("b") for i in ids))  # non-binders never picked despite higher score


def _mk(ids, resp_ids):
    cands = []
    for i in ids:
        cands.append({"patient": "P1", "cand_id": i, "ic50_nm": 50.0, "expr_tpm": 1.0,
                      "mut_class": "anchor_sSNV", "responder": 1 if i in resp_ids else 0})
    return cands


class ChangedPickCase(unittest.TestCase):
    def _case(self, b_ids, c_ids, resp_ids):
        all_ids = list(dict.fromkeys(b_ids + c_ids))
        cands = _mk(all_ids, resp_ids)
        picks = {"B_pretreatment": {"P1": b_ids}, "C_plus_published": {"P1": c_ids}}
        abst = {"B_pretreatment": {"P1": False}, "C_plus_published": {"P1": False}}
        return vi.changed_pick_case(cands, picks, abst)

    def test_helped(self):
        case = self._case(["n1", "n2", "n3"], ["r1", "n1", "n2"], {"r1"})
        self.assertEqual(case["B_hit"], 0)
        self.assertEqual(case["C_hit"], 1)
        self.assertTrue(case["verdict"].startswith("helped"))
        self.assertIn("r1", case["added_by_published"])

    def test_hurt(self):
        case = self._case(["r1", "n1", "n2"], ["n1", "n2", "n3"], {"r1"})
        self.assertEqual(case["B_hit"], 1)
        self.assertEqual(case["C_hit"], 0)
        self.assertTrue(case["verdict"].startswith("hurt"))
        self.assertIn("r1", case["removed_by_published"])

    def test_no_net_effect(self):
        case = self._case(["r1", "n1", "n2"], ["r1", "n2", "n3"], {"r1"})
        self.assertEqual(case["B_hit"], 1)
        self.assertEqual(case["C_hit"], 1)
        self.assertTrue(case["verdict"].startswith("no net effect"))

    def test_identical_picks_is_none(self):
        case = self._case(["a", "b", "c"], ["a", "b", "c"], {"a"})
        self.assertIsNone(case)


class Scoring(unittest.TestCase):
    def test_coverage_and_gained_lost(self):
        # two patients; craft picks so method gains P2 and loses nothing vs baseline
        cands = _mk(["P1-r", "P1-n", "P2-r", "P2-n"], {"P1-r", "P2-r"})
        for c in cands:
            c["patient"] = c["cand_id"][:2]
        picks = {
            "A_binding": {"P1": ["P1-n"], "P2": ["P2-n"]},         # 0 hits
            "B_pretreatment": {"P1": ["P1-r"], "P2": ["P2-r"]},    # 2 hits
            "C_plus_published": {"P1": ["P1-n"], "P2": ["P2-r"]},  # 1 hit
        }
        abst = {m: {"P1": False, "P2": False} for m in picks}
        detail = vi.coverage_detail(cands, picks, abst)
        self.assertEqual(detail["A_binding"]["coverage_at_3"], 0)
        self.assertEqual(detail["B_pretreatment"]["coverage_at_3"], 2)
        gained, lost = vi.gained_lost(detail, "B_pretreatment", "A_binding")
        self.assertEqual(sorted(gained), ["P1", "P2"])
        self.assertEqual(lost, [])

    def test_bootstrap_ci_ordering(self):
        cands = _mk(["P1-r", "P2-r"], {"P1-r", "P2-r"})
        for c in cands:
            c["patient"] = c["cand_id"][:2]
        picks = {"A_binding": {"P1": [], "P2": []},
                 "B_pretreatment": {"P1": ["P1-r"], "P2": ["P2-r"]}}
        abst = {m: {"P1": False, "P2": False} for m in picks}
        detail = vi.coverage_detail(cands, picks, abst)
        boot = vi.paired_bootstrap(detail, "B_pretreatment", "A_binding", draws=500)
        self.assertEqual(boot["n_patients"], 2)
        self.assertLessEqual(boot["ci95"][0], boot["mean_per_patient"])
        self.assertLessEqual(boot["mean_per_patient"], boot["ci95"][1])


class Gate(unittest.TestCase):
    def test_score_refuses_outside_data_cache(self):
        args = types.SimpleNamespace(path="/tmp/not_allowed.json")
        with self.assertRaises(SystemExit):
            vi.command_score(args)


if __name__ == "__main__":
    unittest.main()
