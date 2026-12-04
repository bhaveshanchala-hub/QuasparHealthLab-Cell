#!/usr/bin/env python3
"""Synthetic tests for the literature-evidence experiment: no network, no ChEMBL, no Tahoe files."""

import math
import sys
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import cell_state as cs  # noqa: E402
import literature_benchmark as lb  # noqa: E402
import literature_corpus as lc  # noqa: E402
import literature_extract as le  # noqa: E402


class Corpus(unittest.TestCase):
    def rec(self, **kw):
        base = {"pmid": "1", "title": "Drug X arrests cells", "abstract": "G1 arrest", "types": ["journal article"],
                "epmc_first_pdate": "2020-01-01", "pubmed_entrez": "2020-01-02", "epmc_source": "MED"}
        base.update(kw)
        return base

    def test_cutoff_uses_the_latest_source_date(self):
        self.assertIsNone(lc.classify(self.rec()))
        self.assertEqual(lc.classify(self.rec(pubmed_entrez="2025-02-20")), "AFTER_CUTOFF")
        self.assertIsNone(lc.classify(self.rec(epmc_first_pdate="2025-02-19", pubmed_entrez="2025-02-19")))
        self.assertEqual(lc.classify(self.rec(epmc_first_pdate=None, pubmed_entrez=None, chembl_year=2025)),
                         "AFTER_CUTOFF")
        self.assertIsNone(lc.classify(self.rec(epmc_first_pdate=None, pubmed_entrez=None, chembl_year=2019)))

    def test_reserved_and_tahoe_records_are_excluded(self):
        self.assertEqual(lc.classify(self.rec(pmid="31806696")), "RESERVED_SCIPLEX")
        self.assertEqual(lc.classify(self.rec(pmid="26482930")), "RESERVED_CTRP")
        self.assertEqual(lc.classify(self.rec(abstract="we used sci-Plex profiles")), "RESERVED_SCIPLEX")
        self.assertEqual(lc.classify(self.rec(abstract="data from the Cancer Therapeutics Response Portal")),
                         "RESERVED_CTRP")
        self.assertEqual(lc.classify(self.rec(abstract="reanalysis of Tahoe-100M")), "TAHOE_REUSE")

    def test_publication_types(self):
        self.assertEqual(lc.classify(self.rec(types=["review", "journal article"])), "REVIEW")
        self.assertEqual(lc.classify(self.rec(types=["retracted publication", "journal article"])), "RETRACTED")
        self.assertEqual(lc.classify(self.rec(types=["editorial"])), "NOT_ORIGINAL")
        self.assertIsNone(lc.classify(self.rec(types=["comment", "research-article"])))

    def test_names_and_aliases(self):
        self.assertEqual(lc.name_variants("Docetaxel (trihydrate)"), ["Docetaxel"])
        self.assertEqual(lc.name_variants("(R)-Verapamil (hydrochloride)"), ["(R)-Verapamil"])
        self.assertIn("Elagolix", lc.name_variants("Elagolix sodium"))
        amb = {"gallate"}
        self.assertFalse(lc.keep_alias("Gallate", amb))
        self.assertFalse(lc.keep_alias("ABC", amb))
        self.assertTrue(lc.keep_alias("LY2835219", amb))
        self.assertTrue(lc.keep_alias("CPT-11", amb))
        self.assertFalse(lc.keep_alias("Lidocaine component of emla", amb))

    def test_primary_parent_prefers_a_named_parent(self):
        k0 = "QFJCIRLUMZQUOT-UHFFFAOYSA-N"
        parents = [dict(molregno=1, chembl_id="C1", pref_name=None, inchikey=k0, docs=2, family=[1]),
                   dict(molregno=2, chembl_id="C2", pref_name="SIROLIMUS", inchikey="QFJCIRLUMZQUOT-HPLJOQBZSA-N",
                        docs=150, family=[2])]
        p, rule = lc.choose_primary(k0, ["Rapamycin"], parents, {2: {"rapamycin", "sirolimus"}})
        self.assertEqual((p["chembl_id"], rule), ("C2", "synonym match"))
        self.assertEqual(lc.evidence_family(p, parents), [1, 2])


class Sentences(unittest.TestCase):
    def setUp(self):
        self.are = le.alias_pattern(["Abemaciclib", "Docetaxel", "Adenosine"])

    def judge(self, s):
        return le.judge_sentence(s, self.are, [])

    def test_directions(self):
        self.assertEqual(self.judge("Abemaciclib induced G1 arrest in MCF-7 cells.")[2], -1)
        self.assertEqual(self.judge("Docetaxel caused accumulation of cells in the G2/M phase.")[2], 1)
        self.assertEqual(self.judge("Docetaxel did not affect the cell cycle distribution.")[2], 0)
        self.assertEqual(self.judge("Abemaciclib blocked the G1/S transition.")[2], -1)

    def test_rejections(self):
        self.assertEqual(self.judge("Docetaxel in combination with cisplatin induced G2/M arrest.")[1], "COMBINATION")
        self.assertEqual(self.judge("Docetaxel-loaded nanoparticles induced G2/M arrest.")[1],
                         "DERIVATIVE_OR_FORMULATION")
        self.assertEqual(self.judge("Adenosine monophosphate-activated protein kinase induced G1 arrest.")[1],
                         "NOT_A_MEASUREMENT")
        self.assertEqual(self.judge("CDK4/6 inhibitors (palbociclib, abemaciclib) induce G1 arrest.")[1],
                         "NOT_A_MEASUREMENT")
        self.assertEqual(self.judge("Docetaxel has been reported to cause G2/M arrest.")[1], "NOT_A_MEASUREMENT")
        self.assertEqual(self.judge("Docetaxel increased the sub-G1 fraction.")[1], "NO_CELL_CYCLE_ENDPOINT")
        self.assertEqual(self.judge("Docetaxel caused G2/M arrest in some and G1 arrest in other cells.")[1],
                         "UNPARSEABLE")
        acc, code, d, _ = self.judge("Abemaciclib alone induced G1 arrest; the combination did not.")
        self.assertTrue(acc)

    def test_quantities(self):
        s = "Abemaciclib (1 µM, 24 h) increased cells in G0/G1 phase from 45.2% to 68.1%."
        q = le.from_to_values(s)
        self.assertEqual(q, [{"phase": "G1", "control": 45.2, "treated": 68.1}])
        self.assertEqual(le.shift_from_phases({"G1": 22.9}), (-22.9, "minus the change in G0/G1"))
        self.assertEqual(le.shift_from_phases({"S": 3.0, "G2M": 5.0})[0], 8.0)
        self.assertEqual(le.shift_from_phases({"G2M": 5.0}), (None, None))
        self.assertEqual(le.direction_from_deltas({"G1": 1.0}), 0)
        self.assertEqual(le.parse_doses("at 100 nM")[0]["uM"], [0.1])
        self.assertAlmostEqual(le.parse_doses("5 µg/mL", mw=500)[0]["uM"][0], 10.0)
        self.assertEqual([t["h"] for t in le.parse_times("for 24 h then 2 days")], [24.0, 48.0])

    def test_local_abbreviation(self):
        pat, abbr = le.doc_alias_pattern(["Abemaciclib"], "We used abemaciclib (Abe) at 1 µM.")
        self.assertEqual(abbr, ["Abe"])
        self.assertEqual(pat.findall("Abe induced arrest; abe is lower case"), ["Abe"])

    def test_cell_matcher(self):
        m = le.CellMatcher([("MDA-MB-231", "CVCL_0062", "breast"), ("HeLa", "CVCL_0030", "cervix"),
                            ("Fibroblast", None, None), ("2008", None, None)])
        found = [c[0] for c in m.find("MDA MB 231 and HeLa fibroblast cells in 2008")]
        self.assertEqual(found, ["MDA-MB-231", "HeLa"])


TABLE = """<table-wrap id="t1"><label>Table 1</label><caption><p>Cell cycle distribution of A549 cells treated with
docetaxel for 24 h (flow cytometry).</p></caption><table><thead><tr><th>Group</th><th>G0/G1 (%)</th><th>S (%)</th>
<th>G2/M (%)</th></tr></thead><tbody><tr><td>Control</td><td>60.1 ± 1.2</td><td>25.0</td><td>14.9</td></tr>
<tr><td>10 nM</td><td>30.0 ± 2.0</td><td>20.0</td><td>50.0</td></tr>
<tr><td>Docetaxel + cisplatin</td><td>20.0</td><td>20.0</td><td>60.0</td></tr></tbody></table></table-wrap>"""


class Tables(unittest.TestCase):
    def test_phase_table(self):
        tw = ET.fromstring(TABLE)
        cells = le.CellMatcher([("A549", "CVCL_0023", "lung")])
        recs = le.parse_table(tw, le.alias_pattern(["Docetaxel"]), {"compound_key": "K"}, cells, 807.9)
        self.assertEqual(len(recs), 2)
        ok, combo = recs
        self.assertTrue(ok["accepted"])
        self.assertAlmostEqual(ok["effect_pp"], 30.1)
        self.assertEqual(ok["direction"], 1)
        self.assertAlmostEqual(ok["dose_uM"], 0.01)
        self.assertEqual(ok["exposure_h"], 24.0)
        self.assertEqual(ok["cellosaurus_id"], "CVCL_0023")
        self.assertEqual(combo["rejection_code"], "COMBINATION")

    def test_shift_prefers_s_plus_g2m_and_bare_dose_rows_take_their_own_number(self):
        # audit fix 1: S + G2/M when both are reported (here sub-G1 makes it differ from minus the G0/G1 change)
        self.assertEqual(le.shift_from_phases({"G1": -10.0, "S": 2.0, "G2M": 3.0})[0], 5.0)
        self.assertEqual(le.shift_from_phases({"G1": 8.0})[0], -8.0)
        # audit fix 2: a bare-number row takes its own number with the caption's unit, never the caption's dose
        xml = """<table-wrap><label>Table 6</label><caption><p>Docetaxel (nM) for 24 h in A549 cells;
        cells were seeded at 10 ng/ml insulin.</p></caption><table>
        <tr><th>Docetaxel</th><th>G0/G1</th><th>S</th><th>G2/M</th></tr>
        <tr><td>Control</td><td>60</td><td>25</td><td>15</td></tr>
        <tr><td>0.1</td><td>50</td><td>25</td><td>25</td></tr>
        <tr><td>1</td><td>30</td><td>20</td><td>50</td></tr></table></table-wrap>"""
        cells = le.CellMatcher([("A549", "CVCL_0023", "lung")])
        recs = le.parse_table(ET.fromstring(xml), le.alias_pattern(["Docetaxel"]), {"compound_key": "K"}, cells,
                              807.9)
        self.assertEqual([r["dose_uM"] for r in recs], [0.0001, 0.001])
        self.assertEqual([r["effect_pp"] for r in recs], [10.0, 30.0])

    def test_audit_fixes_on_sentences(self):
        def judge(aliases, s):
            are, _ = le.doc_alias_pattern(aliases, s)
            return le.judge_sentence(s, are, aliases, s)
        # fix 3: a protein named after the compound, and abbreviations it defines
        self.assertEqual(judge(["rapamycin"], "The mammalian target of rapamycin pathway caused G1 arrest.")[1],
                         "NOT_A_MEASUREMENT")
        self.assertEqual(le.local_abbreviations("mammalian target of rapamycin (mTOR) signalling", ["rapamycin"]), [])
        self.assertEqual(le.local_abbreviations("abemaciclib (Abe) was added", ["abemaciclib"]), ["Abe"])
        self.assertEqual(judge(["rapamycin"], "The target-of-rapamycin pathway caused G1 arrest.")[1], "NOT_A_MEASUREMENT")
        self.assertEqual(judge(["retinoic acid"], "13-cis-retinoic acid induced G1 arrest.")[1],
                         "DERIVATIVE_OR_FORMULATION")
        # ... but a prefix that names the compound itself is kept
        for s in ("All trans-retinoic acid induced G1 arrest.", "S-adenosylmethionine induced G1 arrest."):
            self.assertTrue(judge(["retinoic acid", "adenosylmethionine"], s)[0], s)
        # fix 4: another agent or a genetic perturbation modifies the compound's effect
        for s in ("Gambogic acid potentiated docetaxel-induced G2/M arrest.",
                  "SIK inhibition augmented the ability of docetaxel to induce G2/M arrest.",
                  "Docetaxel-induced G2/M arrest was attenuated by FEN1 overexpression.",
                  "Cells accumulate in G1 after exposure to aphidicolin with or without docetaxel."):
            self.assertEqual(judge(["docetaxel"], s)[1], "COMBINATION", s)
        # fix 6: a model statement is not a measurement
        self.assertEqual(judge(["vinblastine"], "This supports a model whereby vinblastine causes mitotic arrest.")[1],
                         "NOT_A_MEASUREMENT")
        # fix 7: the direction word governs the nearest phase; "before S phase" is G1; transient then opposite is none
        self.assertEqual(judge(["olaparib"], "Olaparib decreased cell viability and increased the percentage of "
                                             "cells in G2/M phase.")[2], 1)
        self.assertEqual(judge(["rapamycin"], "Rapamycin arrested the cells in vitro before S phase.")[2], -1)
        self.assertIsNone(judge(["tretinoin"], "With tretinoin, S-phase cells showed a temporarily increasing peak "
                                               "followed by persistent decrease of S-phase proportion.")[2])
        # fix 9: prevented from reaching mitosis is a G2 block
        self.assertEqual(judge(["topotecan"], "G2 cells were prevented from reaching mitosis by topotecan.")[2], 1)
        # the single-agent sentence is still accepted
        self.assertEqual(judge(["abemaciclib"], "Abemaciclib induced G1 arrest in MCF7 cells.")[:3], (True, None, -1))

    def test_audit_fixes_on_cells_and_tables(self):
        # fix 5: generic dictionary names are not cell models
        cm = le.CellMatcher([("Cell line", None, None), ("B cell", None, None), ("CAL-27", "CVCL_1107", "oral"),
                             ("NK-92", "CVCL_2142", "blood")])
        self.assertEqual([c[0] for c in cm.find("Cell line; CAL-27 and B cell")], ["CAL-27"])
        # fix 8: a sentence about several lines takes no single line from its paragraph
        e = {"compound_key": "K", "aliases": [{"alias": "resveratrol"}]}
        para = "We studied the NK cell lines KHYG-1, NKL and NK-92. Resveratrol induced G0/G1 arrest in all cell lines."
        r = le.sentence_record(e, "abstract_sentence", {}, "loc", "Resveratrol induced G0/G1 arrest in all cell lines.",
                               para, cm, None, True, None, -1, "stated")
        self.assertIsNone(r["cell_model"])
        r = le.sentence_record(e, "abstract_sentence", {}, "loc", "Resveratrol induced G0/G1 arrest.", para, cm, None,
                               True, None, -1, "stated")
        self.assertEqual((r["cell_model"], r["cell_context"]), ("NK-92", "paragraph context"))
        # fixes 3 and 4 for rows that rely on the caption: co-treatment named in the caption
        xml = """<table-wrap><label>Table 6</label><caption><p>DNA content of A549 cells after treatment with
        Docetaxel and TGF-β1 (8 ng/ml).</p></caption><table>
        <tr><th>Dose (nM)</th><th>G0/G1</th><th>S</th><th>G2/M</th></tr>
        <tr><td>0</td><td>60</td><td>25</td><td>15</td></tr>
        <tr><td>1</td><td>30</td><td>20</td><td>50</td></tr></table></table-wrap>"""
        recs = le.parse_table(ET.fromstring(xml), le.alias_pattern(["Docetaxel"]), {"compound_key": "K"},
                              le.CellMatcher([("A549", "CVCL_0023", "lung")]), 807.9)
        self.assertEqual([(r["accepted"], r["rejection_code"]) for r in recs], [(False, "COMBINATION")])

    def test_type_a_needs_compatibility(self):
        r = dict(accepted=True, channel="fulltext_table", direction=1, endpoint_class="cycling_fraction_dna",
                 effect_pp=30.0, species="Homo sapiens", exposure_h=24.0, dose_uM=0.01, control_value={"G1": 60})
        self.assertEqual(le.evidence_type(r), "A")
        self.assertEqual(le.evidence_type(dict(r, exposure_h=72.0)), "B")
        self.assertEqual(le.evidence_type(dict(r, effect_pp=None)), "B")
        self.assertEqual(le.evidence_type(dict(r, species="non-human or in vivo")), "B")
        self.assertIsNone(le.evidence_type(dict(r, direction=None)))


class Audit(unittest.TestCase):
    def test_allocation(self):
        a = le.audit_allocation({"x": 100, "y": 10, "z": 2, "w": 0}, 40, {"p": 3, "m": 3})
        self.assertEqual(sum(a.values()), 40)
        self.assertEqual(a["z"], 2)
        self.assertGreater(a["x"], a["y"])

    def test_wilson_and_compare(self):
        lo, hi = le.wilson(9, 10)
        self.assertTrue(lo < 0.9 < hi)
        rec = dict(accepted=True, channel="abstract_sentence", endpoint_class="qualitative_cell_cycle", direction=-1,
                   cell_model="MCF7", dose_uM=1.0, exposure_h=24.0, effect_pp=None)
        c = le.compare(rec, {"accept": True, "endpoint_class": "qualitative_cell_cycle", "direction": -1,
                             "cell_model": "MCF-7", "dose_uM": 1.0, "exposure_h": 48.0})
        self.assertTrue(c["accept"] and c["direction"] and c["cell_model"] and c["dose"])
        self.assertFalse(c["exposure"])


class Benchmark(unittest.TestCase):
    def test_nonneg_lad(self):
        rng = np.random.default_rng(0)
        X = rng.normal(size=(3000, 3))
        y = 1.0 + 0.6 * X[:, 0] - 0.5 * X[:, 1] + rng.laplace(scale=0.5, size=3000)
        b, w = lb.nonneg_lad(X, y, np.ones(3000))
        self.assertAlmostEqual(b, 1.0, delta=0.1)
        self.assertAlmostEqual(w[0], 0.6, delta=0.06)
        self.assertEqual(w[1], 0.0)                    # a negative effect is held at zero
        self.assertLess(w[2], 0.06)

    def test_inner_values_match_brute_force(self):
        rows = cs.synthetic_rows(seed=3, plates=4, treatments=6, lines=8, cells=200)
        C = cs.Conditions(rows)
        F = lb.Folds(C)
        p, l = 0, 0
        idx = np.where((C.p != p) & (C.l != l))[0]
        m, n = F.inner(p, l, idx)
        for j in idx[:40]:
            pool = [i for i in range(len(C.delta)) if C.t[i] == C.t[j] and C.p[i] not in (p, C.p[j])
                    and C.l[i] not in (l, C.l[j])]
            self.assertEqual(n[list(idx).index(j)], len(pool))
            if len(pool) >= lb.MIN_INNER:
                self.assertAlmostEqual(m[list(idx).index(j)], float(np.mean(C.delta[pool])))

    def test_planted_feature_is_used_and_noise_is_not(self):
        rows = cs.synthetic_rows(seed=5, plates=4, treatments=12, lines=10, cells=300)
        C = cs.Conditions(rows)
        rng = np.random.default_rng(1)
        N = len(C.delta)
        F = {k: np.zeros(N) for k in ("EA", "EB", "EC", "EA_swap", "EB_swap", "EC_swap")}
        F["planted"] = C.delta + rng.normal(0, 0.5, N)
        F["noise"] = rng.normal(0, 1, N)
        res = lb.run_folds(C, F, workers=1, log=lambda *a: None)
        wp = np.median([r[3]["planted"][1][1] for r in res])
        wn = np.median([r[3]["noise"][1][1] for r in res])
        self.assertGreater(wp, 0.5)
        self.assertLess(wn, 0.2)

    def test_features_dose_window_same_line_and_fallback(self):
        def rec(i, et, dose=None, cvcl=None, eff=None, d=None, ch="fulltext_table", **kw):
            return dict(record_id=str(i), compound_key="K", accepted=True, evidence_type=et, channel=ch,
                        dose_uM=dose, cellosaurus_id=cvcl, effect_pp=eff, direction=d, source_record_key=f"P{i}",
                        cell_model="X", **kw)
        recs = [rec(1, "A", 1.0, "CVCL_1", -10.0, -1), rec(2, "A", 1.0, "CVCL_2", -2.0, -1),
                rec(3, "A", 100.0, "CVCL_1", 5.0, 1), rec(4, "B", d=1), rec(5, "C", d=-1, ch="chembl_mechanism")]
        ev = lb.Evidence(recs, ["K"])
        f = ev.features("K", 0.5, "CVCL_1")
        self.assertEqual(f["EA"], -10.0)                 # same line preferred
        self.assertTrue(f["A_same_line"])
        g = ev.features("K", 0.5, "CVCL_9")
        self.assertEqual(g["EA"], -6.0)                  # median over lines within 10-fold
        self.assertEqual(f["a"], 0.5)                    # no potency: fallback
        self.assertAlmostEqual(f["EB"], 0.5 * 1.0)       # record 3 is outside the window -> other context (+1)
        self.assertAlmostEqual(f["EC"], -0.5)
        self.assertIsNone(ev.features("K", 5000.0, "CVCL_1")["EA"])

    def test_swap_partners(self):
        p = lb.swap_partners({"a": 1, "b": 2, "c": 3, "d": 4, "e": 5})
        self.assertEqual(p["a"], "b")
        self.assertEqual(p["b"], "a")
        self.assertEqual({p["c"], p["d"], p["e"]}, {"c", "d", "e"})
        self.assertTrue(all(p[k] != k for k in p))


if __name__ == "__main__":
    unittest.main()
