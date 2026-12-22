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
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp, True)
        orig = vb.LOCAL
        vb.LOCAL = Path(tmp) / "cache"          # never freeze into the real .data-cache from a test
        self.addCleanup(lambda: setattr(vb, "LOCAL", orig))
        cands = vb.synthetic_fixture()
        picks, abstain, extras = vb.build_picks(cands)
        lock1 = vb.freeze_picks(cands, picks, abstain, extras, allow_overwrite=True)
        # the digest must be STABLE across runs (no timestamp in the hashed content)
        lock1b = vb.freeze_picks(cands, picks, abstain, extras, allow_overwrite=True)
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
        orig = (vb.EXP, vb.LOCAL, vb.load_tesla_full, vb.load_features_only)
        try:
            vb.EXP, vb.LOCAL = exp, local
            vb.load_tesla_full = lambda p: vb.synthetic_fixture()
            vb.load_features_only = lambda p: vb.blind_view(vb.synthetic_fixture())

            class A:
                path = str(data)
            rc = vb.command_reveal(A())
            self.assertEqual(rc, 2)                                   # refused
            self.assertFalse((exp / "reveal.json").exists())          # nothing written
        finally:
            vb.EXP, vb.LOCAL, vb.load_tesla_full, vb.load_features_only = orig
            shutil.rmtree(tmp, ignore_errors=True)

    def test_lock_then_reveal_writes_only_after_verification(self):
        tmp, exp, local, data = self._with_tmp_paths()
        orig = (vb.EXP, vb.LOCAL, vb.load_tesla_full, vb.load_features_only)
        try:
            vb.EXP, vb.LOCAL = exp, local
            vb.load_tesla_full = lambda p: vb.synthetic_fixture()
            vb.load_features_only = lambda p: vb.blind_view(vb.synthetic_fixture())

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
            vb.EXP, vb.LOCAL, vb.load_tesla_full, vb.load_features_only = orig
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

    def test_tesla_result_preserved_after_external_refactor(self):
        """The six-patient TESLA result must not move when Part 2 added the external path. The stable, reported
        invariants are the picks hash, the scoring-code hash and the rates/gained/lost. (The model_sha256 is an
        internal artifact sensitive to BLAS/numpy float repr across environments, so it is NOT asserted here.)"""
        cands = vb.load_tesla_full(str(vb.DEFAULT_S4))
        model = vb.fit_model(cands)
        picks, abstain, extras = vb.build_picks(vb.blind_view(cands), model=model)
        code = vb.coded_ids(vb.blind_view(cands))
        digest = vb.vf.sha256_text(vb._canonical(
            vb._picks_hashable(picks, abstain, extras["control_per_shift"], code)))
        self.assertEqual(digest, "45471345f95c6ed459b5ba8bf049edfa6d73e7af68548da7d4e32ec87c9998da")
        self.assertEqual(vb.scoring_code_sha256(),
                         "1bbdd247237b16e33537e3ce983e56219037c3742aea669434fb42951e85f5fe")
        labeled = vb.attach_outcomes(vb.blind_view(cands), vb.load_outcomes(cands))
        reveal = vb.score_reveal(labeled, picks, abstain,
                                 OrderedDict([("control_per_shift", extras["control_per_shift"]),
                                              ("evidence_weights_lopo", vb._fold_weights_report(model))]))
        self.assertEqual(reveal["summary_ge1_hit_rate"]["binding_baseline"]["ge1_hit_rate"], 0.6667)
        self.assertEqual(reveal["summary_ge1_hit_rate"]["shortlist_selection"]["ge1_hit_rate"], 0.5)
        self.assertEqual(reveal["patients_gained_a_hit_vs_baseline"], ["P2"])
        self.assertEqual(reveal["patients_lost_a_hit_vs_baseline"], ["P3", "P1"])

    def test_features_only_equals_blind_view_of_full(self):
        """load_features_only must give exactly blind_view(load_tesla_full), so the dev reveal can verify on a
        view that never read the outcome column while scoring stays identical."""
        self.assertEqual(vb.load_features_only(str(vb.DEFAULT_S4)),
                         vb.blind_view(vb.load_tesla_full(str(vb.DEFAULT_S4))))


class UnitsRankVsNm(unittest.TestCase):
    """Percentile %Rank and affinity in nM are different quantities and never interchanged."""
    def test_is_binder_routes_by_quantity(self):
        self.assertTrue(vb._is_binder({"net_affinity": 450.0, "net_affinity_rank": None}))    # 450 nM = binder
        self.assertFalse(vb._is_binder({"net_affinity": None, "net_affinity_rank": 450.0}))   # 450 %Rank = not
        self.assertTrue(vb._is_binder({"net_affinity": None, "net_affinity_rank": 1.5}))      # 1.5 %Rank = binder
        self.assertFalse(vb._is_binder({"net_affinity": 600.0, "net_affinity_rank": None}))   # 600 nM = not
        self.assertFalse(vb._is_binder({"net_affinity": None, "net_affinity_rank": None}))    # neither = not

    def test_binding_scores_use_rank_when_nm_absent(self):
        cands = [OrderedDict(patient="E1", candidate="a", net_affinity=None, net_affinity_rank=0.2),
                 OrderedDict(patient="E1", candidate="b", net_affinity=None, net_affinity_rank=1.8)]
        sc = vb.binding_scores(cands)
        self.assertGreater(sc[("E1", "a")], sc[("E1", "b")])          # lower %Rank ranks stronger


class BindingPercentileIsTheCountedDefinition(unittest.TestCase):
    """The within-patient binding percentile is read off a sorted list; it has to equal the count.

    The definition is "how many of this patient's pool are weaker, plus half of those that tie, over the
    size of the pool". Counting that for every candidate against every other is quadratic, and a case of a
    thousand targets pays for it on every screen, so the shipped version bisects the sorted pool instead.
    These tests hold the two to the same answer, ties, missing values and a %Rank pool included, so the
    faster reading cannot drift away from the definition it stands for.
    """

    @staticmethod
    def counted(cands):
        """The definition, written out as a count, exactly as the docstring states it."""
        out = {}
        for _, cs in vb._by_patient(cands).items():
            strengths = []
            for c in cs:
                if c.get("net_affinity") is not None:
                    strengths.append(-c["net_affinity"])
                elif c.get("net_affinity_rank") is not None:
                    strengths.append(-c["net_affinity_rank"])
                else:
                    strengths.append(None)
            known = sorted(s for s in strengths if s is not None)
            n = len(known)
            for c, s in zip(cs, strengths):
                if s is None:
                    out[(c["patient"], c["candidate"])] = None
                elif n <= 1:
                    out[(c["patient"], c["candidate"])] = 0.5
                else:
                    lo = sum(1 for k in known if k < s)
                    eq = sum(1 for k in known if k == s)
                    out[(c["patient"], c["candidate"])] = (lo + 0.5 * eq) / n
        return out

    def pool(self, n, patients=2, ties=True):
        rows = []
        for p in range(patients):
            for i in range(n):
                nm = float(50 + (i % 7) * 25) if ties else float(50 + i)
                rows.append(OrderedDict(patient="P%d" % p, candidate="c%d-%d" % (p, i),
                                        net_affinity=None if i % 11 == 0 else nm,
                                        net_affinity_rank=0.5 + (i % 5) if i % 11 == 0 and i % 2 else None))
        return rows

    def test_the_two_readings_agree_on_a_pool_full_of_ties(self):
        rows = self.pool(60)
        self.assertEqual(vb._binding_strength_pct(rows), self.counted(rows))

    def test_the_two_readings_agree_when_every_value_is_distinct(self):
        rows = self.pool(40, ties=False)
        self.assertEqual(vb._binding_strength_pct(rows), self.counted(rows))

    def test_a_pool_of_one_and_a_pool_of_none_keep_their_answers(self):
        one = [OrderedDict(patient="P", candidate="a", net_affinity=100.0, net_affinity_rank=None)]
        self.assertEqual(vb._binding_strength_pct(one), {("P", "a"): 0.5})
        none = [OrderedDict(patient="P", candidate="a", net_affinity=None, net_affinity_rank=None)]
        self.assertEqual(vb._binding_strength_pct(none), {("P", "a"): None})

    def test_a_rank_pool_is_percentiled_within_itself(self):
        rows = [OrderedDict(patient="P", candidate="a", net_affinity=None, net_affinity_rank=0.2),
                OrderedDict(patient="P", candidate="b", net_affinity=None, net_affinity_rank=1.8),
                OrderedDict(patient="P", candidate="c", net_affinity=None, net_affinity_rank=1.8)]
        got = vb._binding_strength_pct(rows)
        self.assertEqual(got, self.counted(rows))
        # The strongest of three: two are weaker, and it ties with itself, so (2 + 0.5) / 3.
        self.assertAlmostEqual(got[("P", "a")], 2.5 / 3)
        self.assertEqual(max(got.values()), got[("P", "a")])    # and nothing in the pool reads stronger
        self.assertEqual(got[("P", "b")], got[("P", "c")])     # a tie is a tie


class SharedModelVersion(unittest.TestCase):
    def test_shared_model_is_version_2_global_over_shared_inputs(self):
        m = vb.fit_shared_model(vb.synthetic_fixture(), source="SYNTH")
        self.assertEqual(m["format"], "qhl-vaccine-benchmark-model/2")
        self.assertEqual(tuple(m["features"]), vb.SHARED_FEATURES)
        self.assertNotIn("folds", m)                                 # global, not LOPO
        self.assertIn("measured_affinity", vb.EVIDENCE_FEATURES)     # present in model/1
        self.assertNotIn("measured_affinity", m["features"])         # deliberately absent from the shared model
        self.assertTrue(all(w >= -1e-9 for w in m["weights"].values()))

    def test_shared_model_applies_to_patients_not_in_training(self):
        m = vb.fit_shared_model(vb.synthetic_fixture())
        ext = [OrderedDict(patient="NEW", candidate="x", mhc_allele="A*02:01", peptide="PEPTIDEAA",
                           net_affinity=None, net_affinity_rank=0.3, tumor_abundance=40.0,
                           binding_stability=0.7, frac_hydrophobic=0.4, agretopicity=0.1, foreignness=0.6)]
        sc = vb.apply_shared_model(m, ext)                           # no KeyError on an unseen patient
        self.assertIn(("NEW", "x"), sc)
        self.assertTrue(0.0 <= sc[("NEW", "x")] <= 1.0)


class ExternalFeatureLoader(unittest.TestCase):
    def test_refuses_an_outcome_column_in_the_colmap(self):
        with self.assertRaises(ValueError):
            vb.load_external_features("/dev/null",
                                      colmap=OrderedDict([("patient", "Patient"), ("response", "response")]))

    def _write_tsv(self, path, rows):
        import csv
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(rows)

    def test_feature_loader_reads_rank_not_nm_and_no_outcomes(self):
        tmp = tempfile.mkdtemp()
        try:
            p = Path(tmp) / "f.tsv"
            self._write_tsv(p, [OrderedDict(candidate="c1", patient="E1", mhc_allele="A*02:01",
                                            peptide="PEPTIDEAA", net_affinity_rank="0.4", tumor_abundance="10",
                                            binding_stability="0.5", frac_hydrophobic="0.4",
                                            agretopicity="0.1", foreignness="0.3")])
            cs = vb.load_external_features(str(p), colmap=vb.CANONICAL_COLMAP, id_cols=("candidate",))
            self.assertEqual(len(cs), 1)
            self.assertIsNone(cs[0]["net_affinity"])                 # no nM
            self.assertEqual(cs[0]["net_affinity_rank"], 0.4)        # %Rank read
            self.assertIsNone(cs[0]["recognized"]); self.assertIsNone(cs[0]["tested"])
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


class ExternalPredictReveal(unittest.TestCase):
    """The external feature-only prediction + evaluator reveal, and the abort-before-outcomes guarantee."""
    def _fixture(self, tmp):
        import csv
        feats, outs = [], []
        for pi in range(4):
            pat = f"EX{pi+1}"
            for j in range(8):
                cid = f"{pat}_c{j}"
                rank = 0.3 if (j % 3 == 0) else 2.5           # some strong binders, some non-binders
                rec = 1 if (j == 0) else 0                    # one recognized strong binder per patient
                feats.append(OrderedDict(candidate=cid, patient=pat, mhc_allele="A*02:01",
                                         peptide=f"PEPTIDE{j}{pi}", net_affinity_rank=rank, tumor_abundance=20,
                                         binding_stability=0.5, frac_hydrophobic=0.4, agretopicity=0.1,
                                         foreignness=0.3))
                outs.append(OrderedDict(patient=pat, candidate=cid, mhc_allele="A*02:01",
                                        peptide=f"PEPTIDE{j}{pi}", response=rec))
        fp, op = Path(tmp) / "features.tsv", Path(tmp) / "outcomes.tsv"
        for path, rows in ((fp, feats), (op, outs)):
            with open(path, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
                w.writeheader(); w.writerows(rows)
        mp = Path(tmp) / "model.json"
        vb.vf.write_json(mp, vb.fit_shared_model(vb.synthetic_fixture(), source="SYNTH"))
        return fp, op, mp

    def test_predict_then_reveal_roundtrip(self):
        tmp = tempfile.mkdtemp()
        try:
            fp, op, mp = self._fixture(tmp)
            ld = Path(tmp) / "lock"
            rc = vb.main(["predict-external", "--features", str(fp), "--model", str(mp),
                          "--out-dir", str(ld), "--colmap", "canonical"])
            self.assertEqual(rc, 0)
            self.assertTrue((ld / "picks-lock.json").exists())
            rc = vb.main(["reveal-external", "--features", str(fp), "--outcomes", str(op),
                          "--lock-dir", str(ld), "--colmap", "canonical"])
            self.assertEqual(rc, 0)
            rev = vb.vf.read_json(ld / "reveal.json")
            self.assertTrue(rev["lock_verification"]["ok"])
            self.assertEqual(rev["challenger"], "shared_model")
            self.assertIn("binding_baseline", rev["summary_ge1_hit_rate"])
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_bad_lock_aborts_before_outcomes_file_is_opened(self):
        tmp = tempfile.mkdtemp()
        orig = vb.load_external_outcomes
        opened = {"called": False}

        def tripwire(*a, **k):
            opened["called"] = True
            raise AssertionError("outcomes file must NOT be opened when the lock is invalid")
        try:
            fp, op, mp = self._fixture(tmp)
            ld = Path(tmp) / "lock"
            self.assertEqual(vb.main(["predict-external", "--features", str(fp), "--model", str(mp),
                                      "--out-dir", str(ld), "--colmap", "canonical"]), 0)
            # tamper the committed lock
            lk = vb.vf.read_json(ld / "picks-lock.json"); lk["model_sha256"] = "0" * 64
            vb.vf.write_json(ld / "picks-lock.json", lk)
            vb.load_external_outcomes = tripwire
            rc = vb.main(["reveal-external", "--features", str(fp), "--outcomes", str(op),
                          "--lock-dir", str(ld), "--colmap", "canonical"])
            self.assertEqual(rc, 3)                               # refused
            self.assertFalse(opened["called"])                    # outcomes loader never reached
            self.assertFalse((ld / "reveal.json").exists())       # no score written
        finally:
            vb.load_external_outcomes = orig
            shutil.rmtree(tmp, ignore_errors=True)


class RetrievalFeatures(unittest.TestCase):
    """Retrieved-evidence features, and the whole-patient hold-out that keeps them leakage-safe."""
    def _idx(self):
        return [
            OrderedDict(peptide="AAAAAAAAA", mhc_allele="A*02:01", recognized=True, donor="D1",
                        source_study="X", source_pmid="111"),
            OrderedDict(peptide="AAAAAAAAA", mhc_allele="A*02:01", recognized=False, donor="D2",
                        source_study="X", source_pmid="111"),
            OrderedDict(peptide="BBBBBBBCC", mhc_allele="A*02:01", recognized=True, donor="D3",
                        source_study="X", source_pmid="111"),
        ]

    def test_exact_kmer_and_allele_rate(self):
        idx = self._idx()
        f = vb.retrieval_features(OrderedDict(peptide="AAAAAAAAA", mhc_allele="A*02:01"), idx)
        self.assertEqual(f["ret_exact_pos"], 1.0)                 # one recognized exact match (D1)
        self.assertEqual(f["ret_kmer_pos"], 0.0)                  # exact match not double-counted as a kmer
        self.assertAlmostEqual(f["ret_allele_pos_rate"], 2.0 / 3.0)  # 2 recognized of 3 same-allele rows

    def test_kmer_match_without_exact(self):
        idx = [OrderedDict(peptide="AAAAAAAZZ", mhc_allele="B*07:02", recognized=True, donor="D1",
                           source_study="X", source_pmid="111")]
        f = vb.retrieval_features(OrderedDict(peptide="AAAAAAAYY", mhc_allele="C*01:02"), idx)
        self.assertEqual(f["ret_kmer_pos"], 1.0)                  # shared 7-mer "AAAAAAA"
        self.assertIsNone(f["ret_allele_pos_rate"])              # no same-allele prior

    def test_filter_index_drops_held_out_donor_and_sealed_pmids(self):
        idx = self._idx() + [OrderedDict(peptide="QQQQQQQQQ", mhc_allele="A*02:01", recognized=True,
                                         donor="DX", source_study="Kristensen", source_pmid="34813506")]
        kept = vb.filter_index(idx, exclude_donors={"D1"})
        self.assertNotIn("D1", {r["donor"] for r in kept})        # held-out donor removed
        self.assertNotIn("34813506", {r["source_pmid"] for r in kept})  # sealed-test PMID removed

    def test_evidence_rows_carry_citation(self):
        rows = vb.evidence_rows(vb.synthetic_fixture())
        self.assertTrue(all(r["source_pmid"] and r["source_study"] and r["donor"] for r in rows))


class RagComparison(unittest.TestCase):
    def test_rag_runs_on_synthetic_and_writes_coded_aggregate(self):
        tmp = tempfile.mkdtemp()
        exp = vb.ROOT / "experiments" / "vaccine-benchmark-1"
        synth_out = exp / "reveal-rag-synth.json"
        pre_existing = synth_out.exists()
        try:
            rc = vb.main(["rag", "--synthetic", "--out-dir", str(Path(tmp) / "rag")])
            self.assertEqual(rc, 0)
            agg = vb.vf.read_json(synth_out)
            for k in ("summary_ge1_hit_rate", "retrieval_changed_pick_vs_shared_model",
                      "paired_contrast_vs_shared_model", "paired_contrast_vs_shuffled_control",
                      "patients_gained_a_hit_vs_shared_model", "patients_lost_a_hit_vs_shared_model",
                      "model_sha256", "picks_manifest_sha256", "scoring_code_sha256"):
                self.assertIn(k, agg)
            self.assertTrue(agg["lock_verification"]["ok"])
            for m in ("binding_baseline", "shared_model", "shared_model_plus_retrieval",
                      "retrieval_shuffled_control"):
                self.assertIn(m, agg["summary_ge1_hit_rate"])
            # coded ids only (no raw patient ids / peptides leak into the committed aggregate)
            txt = json.dumps(agg)
            self.assertNotIn("peptide", txt.lower())
        finally:
            if not pre_existing and synth_out.exists():
                synth_out.unlink()
            shutil.rmtree(tmp, ignore_errors=True)

    def test_shuffle_control_permutes_but_preserves_multiset(self):
        cands = vb.synthetic_fixture()
        byp = vb._by_patient(cands)
        p = sorted(byp)[0]
        idx = vb.evidence_rows(cands)
        feats = vb._feats_for(byp[p], idx, exclude_donors=set())
        import numpy as _np
        shuffled = vb._shuffle_feats(byp[p], feats, _np.random.default_rng(1))
        # same set of feature vectors, (generally) reassigned to different candidates
        orig_vals = sorted(tuple(sorted(v.items())) for v in feats.values())
        shuf_vals = sorted(tuple(sorted(v.items())) for v in shuffled.values())
        self.assertEqual(orig_vals, shuf_vals)                    # multiset preserved

    def test_retrieval_feature_weights_are_nonnegative(self):
        cands = vb.synthetic_fixture()
        idx = vb.evidence_rows(cands)
        byp = vb._by_patient(cands)
        feats = {}
        for q in sorted(byp):
            feats.update(vb._feats_for(byp[q], idx, exclude_donors={q}))
        m = vb.fit_rag_model([c for c in cands if c.get("tested")], feats)
        self.assertEqual(tuple(m["features"]), vb.RAG_FEATURES)
        self.assertTrue(all(w >= -1e-9 for w in m["weights"].values()))


class RetrievalEvidenceCard(unittest.TestCase):
    def test_card_lists_matches_with_citation_and_excludes_own_patient(self):
        idx = [
            OrderedDict(peptide="AAAAAAAAA", mhc_allele="A*02:01", recognized=True, donor="SELF",
                        source_study="X", source_pmid="111"),            # same patient -> must be excluded
            OrderedDict(peptide="AAAAAAAAA", mhc_allele="A*02:01", recognized=True, donor="OTHER",
                        source_study="TESLA", source_pmid="33038342"),
        ]
        card = vb.retrieval_evidence_card(
            OrderedDict(patient="SELF", candidate="c", peptide="AAAAAAAAA", mhc_allele="A*02:01"), idx)
        self.assertTrue(card["display_only"])
        self.assertEqual(card["retrieved_prior_recognized_exact"], 1)     # only the OTHER-patient match
        self.assertTrue(all(m["donor"] != "SELF" for m in card["matches"]))
        self.assertTrue(all("PMID" in m["source"] for m in card["matches"]))


@unittest.skipUnless(vb.DEFAULT_S4.exists(), "local TESLA Table S4 absent (fresh checkout / CI)")
class RagRealTesla(unittest.TestCase):
    def test_tesla_neoepitopes_are_private_so_retrieval_has_no_cross_patient_exact_match(self):
        """The load-bearing fact behind the development result: TESLA neoepitopes are private, so the index has
        no cross-patient exact peptide match; the only populated retrieved signal is the coarse allele rate."""
        full = vb.load_tesla_full(str(vb.DEFAULT_S4))
        idx = vb.evidence_rows([c for c in full if c.get("tested")])
        byp = vb._by_patient(full)
        p = sorted(byp)[0]
        feats = vb._feats_for(byp[p], idx, exclude_donors={p})       # whole-patient hold-out
        self.assertTrue(all(f["ret_exact_pos"] == 0.0 for f in feats.values()))
        self.assertTrue(all(f["ret_kmer_pos"] == 0.0 for f in feats.values()))


class FrozenArtifactsStayFrozen(unittest.TestCase):
    """A frozen TESLA freeze may only be rewritten by the lock command itself.

    Reproduces a real defect: `command_demo` and one unit test called `freeze_picks()` with no output
    directory, so running the synthetic demo (or the test suite) overwrote the genuine frozen
    `picks-manifest.json` and `model.json` under .data-cache with synthetic-fixture content. The committed
    lock still detected the mismatch, so no wrong result could be scored, but the freeze itself was
    destroyed and could only be restored by refitting from the licensed workbook.
    """

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.orig = (vb.EXP, vb.LOCAL)
        vb.EXP = Path(self.tmp) / "exp"; vb.EXP.mkdir()
        vb.LOCAL = Path(self.tmp) / "cache"; vb.LOCAL.mkdir()
        self.addCleanup(self._restore)

    def _restore(self):
        vb.EXP, vb.LOCAL = self.orig

    def test_synthetic_demo_never_writes_into_the_frozen_directory(self):
        class A:
            pass
        vb.command_demo(A())
        self.assertFalse((vb.LOCAL / "picks-manifest.json").exists(),
                         "the synthetic demo overwrote the frozen pick manifest")
        self.assertFalse((vb.LOCAL / "model.json").exists(),
                         "the synthetic demo overwrote the frozen model")

    def test_freezing_again_over_a_committed_lock_refuses(self):
        cands = vb.synthetic_fixture()
        picks, abstain, extras = vb.build_picks(cands)
        lock = vb.freeze_picks(cands, picks, abstain, extras, allow_overwrite=True)
        vb.vf.write_json(vb.EXP / "picks-lock.json", lock)
        before = (vb.LOCAL / "picks-manifest.json").read_bytes()
        # different picks produce a different manifest: freezing them again must be refused outright
        picks2 = {m: {k: v for k, v in d.items() if k != sorted(d)[-1]} for m, d in picks.items()}
        with self.assertRaises(vb.FrozenArtifactError):
            vb.freeze_picks(cands, picks2, abstain, extras)
        self.assertEqual((vb.LOCAL / "picks-manifest.json").read_bytes(), before,
                         "a refused freeze must leave the frozen manifest byte-identical")
        # the lock command is the one caller allowed to re-freeze
        vb.freeze_picks(cands, picks2, abstain, extras, allow_overwrite=True)
        self.assertNotEqual((vb.LOCAL / "picks-manifest.json").read_bytes(), before)

    def test_freezing_the_same_picks_again_is_allowed(self):
        cands = vb.synthetic_fixture()
        picks, abstain, extras = vb.build_picks(cands)
        lock = vb.freeze_picks(cands, picks, abstain, extras, allow_overwrite=True)
        vb.vf.write_json(vb.EXP / "picks-lock.json", lock)
        again = vb.freeze_picks(cands, picks, abstain, extras)   # identical content: no overwrite happens
        self.assertEqual(lock["picks_manifest_sha256"], again["picks_manifest_sha256"])


if __name__ == "__main__":
    unittest.main()
