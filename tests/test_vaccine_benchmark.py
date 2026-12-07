"""Tests for src/vaccine_benchmark.py (the >=1-hit-in-three recognition benchmark).

All unconditional tests run on the clearly-synthetic fixture or on small hand-built cases; none touch the
licensed TESLA table. The one real-data reveal is gated on the local cache (absent in CI / fresh checkout).
"""
import json
import math
import os
import shutil
import sys
import tempfile
import unittest
from collections import OrderedDict
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import vaccine_benchmark as vb  # noqa: E402


def _cand(patient, cid, mhc, pep, net, rec, tested=True, **kw):
    base = dict(patient=patient, candidate=cid, mhc_allele=mhc, peptide=pep, pep_len=float(len(pep)),
                net_affinity=net, measured_affinity=net, tumor_abundance=10.0, binding_stability=0.5,
                frac_hydrophobic=0.4, agretopicity=0.1, foreignness=0.3, number_predicting=5.0,
                recognized=rec, tested=tested)
    base.update(kw)
    return OrderedDict(base)


class Orientation(unittest.TestCase):
    def test_stronger_binder_and_more_foreign_orient_higher(self):
        strong = _cand("1", "c1", "A*02:01", "AAAAAAAAA", 20.0, True, foreignness=0.9)
        weak = _cand("1", "c2", "A*02:01", "CCCCCCCCC", 480.0, False, foreignness=0.0)
        os_strong = vb._oriented(strong)
        os_weak = vb._oriented(weak)
        # net_affinity oriented = -log10(nM): stronger binder (lower nM) must score higher
        self.assertGreater(os_strong[0], os_weak[0])
        # foreignness is index 6, oriented as-is
        self.assertGreater(os_strong[6], os_weak[6])

    def test_missing_feature_is_none_not_zero(self):
        c = _cand("1", "c", "A*02:01", "AAAAAAAAA", 50.0, False, foreignness=None)
        self.assertIsNone(vb._oriented(c)[6])


class NonNegLogistic(unittest.TestCase):
    def test_weights_are_nonnegative_and_separate_a_clean_signal(self):
        rng = np.random.default_rng(0)
        # one informative oriented feature; higher -> label 1
        X = np.zeros((200, len(vb.EVIDENCE_FEATURES)))
        X[:, 0] = rng.normal(0, 1, 200)
        y = (X[:, 0] + rng.normal(0, 0.3, 200) > 0).astype(float)
        w, b = vb._fit_nonneg_logistic(X, y)
        self.assertTrue(np.all(w >= -1e-9))         # projection holds
        self.assertGreater(w[0], 0.3)               # the informative feature earns weight
        # a feature anti-correlated with the oriented direction is clamped to ~0, not negative
        Xbad = X.copy(); Xbad[:, 1] = -X[:, 0]
        w2, _ = vb._fit_nonneg_logistic(Xbad, y)
        self.assertLessEqual(w2[1], 1e-6)


class PeptideOverlapRedundancy(unittest.TestCase):
    def test_nested_and_shared_kmer_peptides_are_redundant(self):
        self.assertTrue(vb._overlap("VLASLCLYV", "VLASLCLYVV"))      # one contains the other
        self.assertTrue(vb._overlap("YLNEAVFNFV", "YLNEAVFNF"))      # one contains the other
        self.assertFalse(vb._overlap("AAAAAAAAA", "CCCCCCCCC"))      # no shared 7-mer

    def test_same_allele_is_redundant(self):
        a = _cand("1", "a", "A*02:01", "AAAAAAAAA", 50.0, False)
        b = _cand("1", "b", "A*02:01", "CCCCCCCCC", 60.0, False)
        self.assertTrue(vb._redundant(a, b))
        c = _cand("1", "c", "B*07:02", "GGGGGGGGG", 60.0, False)
        self.assertFalse(vb._redundant(a, c))


class ShortlistDiversifies(unittest.TestCase):
    def test_shortlist_prefers_a_distinct_bet_over_a_redundant_higher_score(self):
        # three same-allele high scorers that overlap; one distinct allele lower scorer.
        cs = [
            _cand("1", "c1", "A*02:01", "KLMNPQRST", 10.0, False),
            _cand("1", "c2", "A*02:01", "KLMNPQRSTV", 11.0, False),   # overlaps c1
            _cand("1", "c3", "A*02:01", "LMNPQRSTVW", 12.0, False),   # overlaps c1/c2
            _cand("1", "c4", "B*07:02", "GGGGGGGGG", 50.0, False),    # distinct allele
        ]
        shrunk = {"c1": 3.0, "c2": 2.9, "c3": 2.8, "c4": 1.0}        # c1>c2>c3>c4 by score
        picked, abst = vb.shortlist_pick(cs, shrunk, budget=3)
        ids = [c["candidate"] for c in picked]
        self.assertFalse(abst)
        self.assertEqual(ids[0], "c1")             # best first
        self.assertIn("c4", ids)                   # the distinct allele is pulled in over a 3rd redundant one
        self.assertNotEqual(ids[1], "c2")          # a redundant near-duplicate is deferred

    def test_abstains_when_no_confident_binder(self):
        cs = [_cand("1", "c1", "A*02:01", "AAAAAAAAA", 900.0, False)]   # above the 500 nM floor
        picked, abst = vb.shortlist_pick(cs, {"c1": 1.0}, budget=3)
        self.assertTrue(abst)
        self.assertEqual(picked, [])


class MissingLabelRule(unittest.TestCase):
    def test_untested_pick_is_unknown_not_a_hit_or_miss(self):
        cands_by_id = {
            "t_pos": _cand("1", "t_pos", "A*02:01", "AAAAAAAAA", 10.0, True, tested=True),
            "u1": _cand("1", "u1", "A*02:01", "CCCCCCCCC", 20.0, False, tested=False),
            "u2": _cand("1", "u2", "A*02:01", "DDDDDDDDD", 30.0, False, tested=False),
        }
        got, nh, ntp, nu = vb._hit_row(cands_by_id, ["u1", "u2"])
        self.assertFalse(got); self.assertEqual((nh, ntp, nu), (0, 0, 2))
        got, nh, ntp, nu = vb._hit_row(cands_by_id, ["t_pos", "u1"])
        self.assertTrue(got); self.assertEqual((nh, ntp, nu), (1, 1, 1))


class PairedContrastMath(unittest.TestCase):
    def test_discordant_counts_and_difference(self):
        # chal hits on patients where comp misses: 2 gains, 1 loss, rest concordant
        chal = [1, 1, 0, 1, 0]
        comp = [0, 0, 1, 1, 0]
        res = vb.paired_contrast(chal, comp, ["P1", "P2", "P3", "P4", "P5"], list(range(5)))
        self.assertEqual(res["discordant_challenger_only"], 2)
        self.assertEqual(res["discordant_comparator_only"], 1)
        self.assertAlmostEqual(res["observed_rate_difference"], (3 / 5) - (2 / 5), places=6)

    def test_unknown_patients_dropped_pairwise(self):
        chal = [1, None, 0]
        comp = [0, 1, None]
        res = vb.paired_contrast(chal, comp, ["P1", "P2", "P3"], [0, 1, 2])
        self.assertEqual(res["n_paired_patients"], 1)     # only P1 has both outcomes


class PowerMath(unittest.TestCase):
    def test_fixed_net_mcid_needs_more_patients_as_discordant_rate_rises(self):
        # Connor McNemar: holding the net MCID fixed, a higher discordant-pair rate dilutes the per-pair
        # effect, so MORE patients are needed. Either way TESLA's 6 is far short.
        lo = vb.power_needed(discordant_rate=0.2)
        hi = vb.power_needed(discordant_rate=0.5)
        self.assertGreater(hi["n_patients_needed"], lo["n_patients_needed"])
        self.assertGreater(lo["n_patients_needed"], 6)
        self.assertEqual(hi["implied_p01_comparator_only"], round((0.5 - 0.1) / 2, 4))


class SyntheticPipeline(unittest.TestCase):
    def test_demo_runs_and_reports_every_method(self):
        cands = vb.synthetic_fixture()
        self.assertEqual(len(cands), 608)
        self.assertEqual(sum(1 for c in cands if c["recognized"]), 37)
        picks, abstain, extras = vb.build_picks(cands)
        for m in ("binding_baseline", "evidence_model", "shortlist_selection"):
            self.assertEqual(len(picks[m]), 6)        # one pick list per patient
        reveal = vb.score_reveal(cands, picks, abstain, extras)
        s = reveal["summary_ge1_hit_rate"]
        for m in vb.METHOD_ORDER:
            self.assertIn(m, s)
        # every method should beat the random-pick reference on this easy synthetic signal
        self.assertGreater(s["binding_baseline"]["ge1_hit_rate"], s["random_pick"]["ge1_hit_rate"])

    def test_freeze_hash_is_stable_and_label_blind(self):
        cands = vb.synthetic_fixture()
        picks, abstain, extras = vb.build_picks(cands)
        lock1 = vb.freeze_picks(cands, picks, abstain, extras)
        # the digest must be STABLE across runs (no timestamp in the hashed content)
        lock1b = vb.freeze_picks(cands, picks, abstain, extras)
        self.assertEqual(lock1["picks_manifest_sha256"], lock1b["picks_manifest_sha256"])
        # binding picks are fully label-blind; evidence/shortlist depend on training labels, so compare binding
        cands2 = [OrderedDict(c) for c in cands]
        cands2[0]["recognized"] = not cands2[0]["recognized"]
        picks2, abstain2, extras2 = vb.build_picks(cands2)
        self.assertEqual(picks["binding_baseline"], picks2["binding_baseline"])

    def test_evidence_is_leave_one_patient_out(self):
        cands = vb.synthetic_fixture()
        _, weights = vb.evidence_scores_lopo(cands)
        self.assertEqual(set(weights), {c["patient"] for c in cands})   # one fold per patient


class LeakGuard(unittest.TestCase):
    def test_lock_and_reveal_refuse_a_path_outside_data_cache(self):
        class A: path = "/etc/passwd"
        self.assertEqual(vb.command_lock(A()), 2)
        self.assertEqual(vb.command_reveal(A()), 2)


class Trichotomy(unittest.TestCase):
    """hit / miss / indeterminate are the three registered outcomes; the status helper and the full scorer
    must agree, and an untested pick is never silently a negative."""
    def test_status_helper_covers_every_case(self):
        self.assertEqual(vb._status_from_counts(True, 1, 0, True), "hit")        # a confirmed positive
        self.assertEqual(vb._status_from_counts(True, 1, 2, True), "hit")        # positive wins over unknowns
        self.assertEqual(vb._status_from_counts(False, 3, 0, True), "miss")      # three confirmed negatives
        self.assertEqual(vb._status_from_counts(False, 2, 1, True), "indeterminate")  # an untested pick, none +
        self.assertEqual(vb._status_from_counts(False, 0, 3, True), "indeterminate")  # all untested
        self.assertEqual(vb._status_from_counts(None, 0, 0, False), "abstained")      # no confident binder

    def _extras_for(self, patients):
        ctrl = OrderedDict((str(s), OrderedDict((p, {"picks": [], "abstained": True}) for p in patients))
                           for s in vb.CONTROL_SHIFTS)
        return OrderedDict([("control_per_shift", ctrl), ("evidence_weights_lopo", OrderedDict())])

    def test_score_reveal_classifies_hit_miss_indeterminate(self):
        cands = [
            _cand("A", "a_pos", "A*02:01", "AAAAAAAAA", 10.0, True, tested=True),
            _cand("A", "a_neg1", "A*02:01", "CCCCCCCCC", 20.0, False, tested=True),
            _cand("A", "a_neg2", "A*02:01", "DDDDDDDDD", 30.0, False, tested=True),
            _cand("A", "a_neg3", "A*02:01", "EEEEEEEEE", 40.0, False, tested=True),
            _cand("A", "a_unt", "A*02:01", "FFFFFFFFF", 50.0, False, tested=False),
        ]
        picks = OrderedDict([
            ("binding_baseline", {"A": ["a_pos", "a_neg1", "a_neg2"]}),      # a confirmed positive -> hit
            ("evidence_model", {"A": ["a_neg1", "a_neg2", "a_neg3"]}),       # three confirmed negatives -> miss
            ("shortlist_selection", {"A": ["a_neg1", "a_neg2", "a_unt"]}),   # an untested pick, none + -> indet
            ("wrong_patient_control", {"A": []}),
        ])
        abstain = OrderedDict((m, {"A": False}) for m in vb.METHOD_ORDER)
        rev = vb.score_reveal(cands, picks, abstain, self._extras_for(["A"]))
        row = rev["per_patient"][0]
        self.assertEqual(row["binding_baseline"]["status"], "hit")
        self.assertEqual(row["evidence_model"]["status"], "miss")
        self.assertEqual(row["shortlist_selection"]["status"], "indeterminate")

    def test_outcomes_matched_by_patient_and_candidate(self):
        # Patient B carries a candidate with the SAME id "x1" but a POSITIVE outcome; A's own "x1" is negative.
        # Matching must stay within the patient: A's pick of "x1" resolves to A's negative, not B's positive.
        cands = [
            _cand("A", "x1", "A*02:01", "AAAAAAAAA", 10.0, False, tested=True),
            _cand("A", "a_pos", "A*02:01", "GGGGGGGGG", 15.0, True, tested=True),
            _cand("A", "a_neg", "A*02:01", "CCCCCCCCC", 20.0, False, tested=True),
            _cand("B", "x1", "B*07:02", "AAAAAAAAA", 10.0, True, tested=True),
            _cand("B", "b_neg", "B*07:02", "CCCCCCCCC", 20.0, False, tested=True),
        ]
        picks = OrderedDict((m, {"A": ["x1", "a_neg"], "B": ["x1", "b_neg"]}) for m in vb.METHOD_ORDER)
        picks["wrong_patient_control"] = {"A": [], "B": []}
        abstain = OrderedDict((m, {"A": False, "B": False}) for m in vb.METHOD_ORDER)
        rev = vb.score_reveal(cands, picks, abstain, self._extras_for(["A", "B"]))
        # A's picks ["x1"(neg), "a_neg"(neg)] -> miss; B's picks ["x1"(pos), "b_neg"] -> hit. If matching were by
        # candidate id alone, the shared id "x1" would collide and this would not come out one-hit-one-miss.
        statuses = sorted(r["binding_baseline"]["status"] for r in rev["per_patient"])
        self.assertEqual(statuses, ["hit", "miss"])


class BlindFlow(unittest.TestCase):
    """Fit->save model->label-free picks, and verify-everything-before-reveal with abort-without-writing."""
    def test_picks_are_generated_from_a_label_free_view(self):
        cands = vb.synthetic_fixture()
        model = vb.fit_model(cands)
        full_picks, _, _ = vb.build_picks(cands, model=model)
        blind_picks, _, _ = vb.build_picks(vb.blind_view(cands), model=model)
        # identical picks whether or not the candidate rows carry outcomes -> generation never reads the label
        self.assertEqual(full_picks, blind_picks)

    def test_model_hash_is_stable_across_save_load(self):
        cands = vb.synthetic_fixture()
        m = vb.fit_model(cands)
        h1 = vb._model_sha256(m)
        tmp = tempfile.mkdtemp()
        try:
            p = Path(tmp) / "model.json"
            vb.vf.write_json(p, m)
            h2 = vb._model_sha256(vb.vf.read_json(p))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        self.assertEqual(h1, h2)

    def test_verify_lock_passes_fresh_and_fails_on_tamper(self):
        cands = vb.synthetic_fixture()
        model = vb.fit_model(cands)
        blind = vb.blind_view(cands)
        picks, abstain, extras = vb.build_picks(blind, model=model)
        tmp = tempfile.mkdtemp()
        orig = (vb.EXP, vb.LOCAL)
        try:
            vb.EXP = Path(tmp) / "exp"; vb.EXP.mkdir()
            vb.LOCAL = Path(tmp) / ".data-cache" / "vb"; vb.LOCAL.mkdir(parents=True)
            lock = vb.freeze_picks(blind, picks, abstain, extras, model=model)
            manifest = vb.vf.read_json(vb.LOCAL / "picks-manifest.json")
            saved_model = vb.vf.read_json(vb.LOCAL / "model.json")
            self.assertTrue(vb.verify_lock(lock, saved_model, manifest, blind)["ok"])
            # tamper the model -> model hash check fails
            bad = json.loads(json.dumps(saved_model))
            first = next(iter(bad["folds"]))
            bad["folds"][first]["bias"] += 1.0
            self.assertFalse(vb.verify_lock(lock, bad, manifest, blind)["model_sha256"])
            self.assertFalse(vb.verify_lock(lock, bad, manifest, blind)["ok"])
            # tamper a committed comparator -> comparator check fails
            lock2 = json.loads(json.dumps(lock)); lock2["comparator"] = "something_else"
            self.assertFalse(vb.verify_lock(lock2, saved_model, manifest, blind)["comparator"])
            # tamper the manifest picks -> picks hash check fails
            man2 = json.loads(json.dumps(manifest))
            some_p = next(iter(man2["picks"]["binding_baseline"]))
            man2["picks"]["binding_baseline"][some_p] = ["TAMPERED"]
            self.assertFalse(vb.verify_lock(lock, saved_model, man2, blind)["picks_manifest_sha256"])
        finally:
            vb.EXP, vb.LOCAL = orig
            shutil.rmtree(tmp, ignore_errors=True)

    def _with_tmp_paths(self):
        tmp = tempfile.mkdtemp()
        exp = Path(tmp) / "exp"; exp.mkdir()
        local = Path(tmp) / ".data-cache" / "vb"; local.mkdir(parents=True)
        data = Path(tmp) / ".data-cache" / "tesla.xlsx"; data.write_text("dummy")
        return tmp, exp, local, data

    def test_reveal_without_a_lock_aborts_and_writes_no_score(self):
        tmp, exp, local, data = self._with_tmp_paths()
        orig = (vb.EXP, vb.LOCAL, vb.load_tesla_full)
        try:
            vb.EXP, vb.LOCAL = exp, local
            vb.load_tesla_full = lambda p: vb.synthetic_fixture()

            class A:
                path = str(data)
            rc = vb.command_reveal(A())
            self.assertEqual(rc, 2)                                   # refused
            self.assertFalse((exp / "reveal.json").exists())          # nothing written
        finally:
            vb.EXP, vb.LOCAL, vb.load_tesla_full = orig
            shutil.rmtree(tmp, ignore_errors=True)

    def test_lock_then_reveal_writes_only_after_verification(self):
        tmp, exp, local, data = self._with_tmp_paths()
        orig = (vb.EXP, vb.LOCAL, vb.load_tesla_full)
        try:
            vb.EXP, vb.LOCAL = exp, local
            vb.load_tesla_full = lambda p: vb.synthetic_fixture()

            class A:
                path = str(data)
            self.assertEqual(vb.command_lock(A()), 0)
            self.assertTrue((exp / "picks-lock.json").exists())
            self.assertTrue((local / "model.json").exists())
            self.assertTrue((local / "picks-manifest.json").exists())
            self.assertEqual(vb.command_reveal(A()), 0)
            self.assertTrue((exp / "reveal.json").exists())
            rev = vb.vf.read_json(exp / "reveal.json")
            self.assertTrue(rev["lock_verification"]["ok"])
            # now tamper the committed lock and confirm reveal refuses and leaves the old score untouched
            (exp / "reveal.json").unlink()
            lk = vb.vf.read_json(exp / "picks-lock.json")
            lk["picks_manifest_sha256"] = "0" * 64
            vb.vf.write_json(exp / "picks-lock.json", lk)
            self.assertEqual(vb.command_reveal(A()), 3)               # mismatch -> refused
            self.assertFalse((exp / "reveal.json").exists())          # no score written
        finally:
            vb.EXP, vb.LOCAL, vb.load_tesla_full = orig
            shutil.rmtree(tmp, ignore_errors=True)


@unittest.skipUnless(vb.DEFAULT_S4.exists(), "local TESLA Table S4 absent (fresh checkout / CI)")
class RealReveal(unittest.TestCase):
    def test_reveal_scores_and_hash_matches(self):
        cands = vb.load_tesla_full(str(vb.DEFAULT_S4))
        self.assertEqual(len(cands), 608)
        picks, abstain, extras = vb.build_picks(cands)
        reveal = vb.score_reveal(cands, picks, abstain, extras)
        self.assertEqual(reveal["n_patients"], 6)
        for m in vb.METHOD_ORDER:
            r = reveal["summary_ge1_hit_rate"][m]["ge1_hit_rate"]
            if r is not None:
                self.assertTrue(0.0 <= r <= 1.0)


if __name__ == "__main__":
    unittest.main()
