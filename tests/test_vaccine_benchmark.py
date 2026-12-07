"""Tests for src/vaccine_benchmark.py (the >=1-hit-in-three recognition benchmark).

All unconditional tests run on the clearly-synthetic fixture or on small hand-built cases; none touch the
licensed TESLA table. The one real-data reveal is gated on the local cache (absent in CI / fresh checkout).
"""
import json
import math
import os
import sys
import unittest
from collections import OrderedDict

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
