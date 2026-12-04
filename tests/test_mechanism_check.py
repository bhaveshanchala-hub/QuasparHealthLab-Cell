#!/usr/bin/env python3
"""Synthetic tests for the mechanism check: no network, no ChEMBL release, no Tahoe files."""

import sys
import unittest
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import mechanism_check as mc  # noqa: E402


class Dump(unittest.TestCase):
    def test_parse_tuple_handles_escapes_nulls_and_numbers(self):
        s = "(1,'O\\'Neil','a,b),(c',NULL,2.5,-3,'x''y','\\\\')"
        vals, end = mc.parse_tuple(s, 0)
        self.assertEqual(vals, [1, "O'Neil", "a,b),(c", None, 2.5, -3, "x'y", "\\"])
        self.assertEqual(end, len(s))

    def test_parse_insert_reads_every_tuple(self):
        line = "INSERT INTO `t` VALUES (1,'a'),(2,'b,c'),(3,NULL);\n"
        self.assertEqual(mc.parse_insert(line), [[1, "a"], [2, "b,c"], [3, None]])

    def test_tuple_at_recovers_the_row_around_an_identifier(self):
        line = (b"INSERT INTO `molecule_dictionary` VALUES (1,'A),(B','CHEMBL1',4),"
                b"(2,NULL,'CHEMBL2',0);\n")
        pos = line.index(b"'CHEMBL1'")
        self.assertEqual(mc._tuple_at(line, pos), [1, "A),(B", "CHEMBL1", 4])
        pos = line.index(b"'CHEMBL2'")
        self.assertEqual(mc._tuple_at(line, pos), [2, None, "CHEMBL2", 0])

    def test_activity_regex_finds_tuple_starts(self):
        line = b"INSERT INTO `activities` VALUES (31863,5,6,7,8,'='),(31864,5,NULL,7,8,'>');\n"
        ids = [int(m.group(1)) for m in mc._TUPLE_START.finditer(line)]
        self.assertEqual(ids, [31863, 31864])
        m = list(mc._TUPLE_START.finditer(line))[1]
        vals, _ = mc.parse_tuple(line[m.start(1) - 1:].decode(), 0)
        self.assertEqual(vals[0], 31864)
        self.assertIsNone(vals[2])


class Fit(unittest.TestCase):
    def data(self, n=600, seed=1):
        rng = np.random.default_rng(seed)
        X = np.column_stack([rng.random(n), rng.normal(size=n), (rng.random(n) < 0.3).astype(float),
                             rng.normal(size=n)])
        y = 0.4 - 2.0 * X[:, 0] + 0.7 * X[:, 1] + 1.5 * X[:, 3] + rng.laplace(scale=0.3, size=n)
        w = rng.choice([1.0, 0.5, 0.25], n)
        return X, y, w

    def test_dual_matches_primal_and_recovers_signs(self):
        X, y, w = self.data()
        nn = (False, False, False, True)
        b, beta = mc.lad(X, y, w, nn)
        b2, beta2 = mc._lad_primal(X, y, w, nn)
        obj = lambda b_, be: float(np.sum(w * np.abs(y - b_ - X @ be)))  # noqa: E731
        self.assertAlmostEqual(obj(b, beta), obj(b2, beta2), places=6)
        self.assertLess(beta[0], -1.5)                     # free slope may be negative
        self.assertGreater(beta[3], 1.2)

    def test_nonnegative_slope_is_held_at_zero_when_the_truth_is_negative(self):
        X, y, w = self.data(seed=2)
        y = y - 3.0 * X[:, 3]                              # true E_C slope now -1.5
        b, beta = mc.lad(X, y, w, (False, False, False, True))
        self.assertEqual(beta[3], 0.0)

    def test_dead_column_gets_zero(self):
        X, y, w = self.data(seed=3)
        X[:, 2] = 0.0
        _, beta = mc.lad(X, y, w, (False, False, False, True))
        self.assertEqual(beta[2], 0.0)


class Verification(unittest.TestCase):
    @staticmethod
    def direction(moa):
        return {"cyclin-dependent kinase 4 inhibitor": -1, "dna topoisomerase i inhibitor": 1}.get(mc.norm_text(moa), 0)

    def row(self, mec, moa, target, mol="CHEMBL1", action="INHIBITOR"):
        return {"mec_id": mec, "molecule": mol, "moa": moa, "action": action, "target": target, "target_name": None,
                "refs": [], "direction37": self.direction(moa)}

    def test_statuses(self):
        r37 = [self.row(1, "Cyclin-dependent kinase 4 inhibitor", "T4"),
               self.row(2, "DNA topoisomerase I inhibitor", "T1"),
               self.row(3, "Cyclin-dependent kinase 4 inhibitor", "T9")]
        r35 = [self.row(10, "cyclin-dependent  kinase 4 inhibitor", "T4"),       # same up to case and spaces
               self.row(2, "DNA intercalator", "T1"),                            # same mec_id, text changed
               self.row(11, "Something else", "T7")]                             # dropped from ChEMBL 37 later
        rows, removed = mc.classify_rows(r37, r35, self.direction)
        self.assertEqual([r["status"] for r in rows], ["verified", "changed", "unverified"])
        self.assertEqual(rows[1]["direction35"], 0)
        self.assertEqual([q["mec_id"] for q in removed], [11])
        d, cls = mc.compound_direction(rows, removed)
        self.assertEqual(d, -1.0)                                # changed row maps to 0; unverified row ignored
        self.assertEqual(cls, ["CDK4/6"])
        d_strict, _ = mc.compound_direction(rows, removed, strict=True)
        self.assertEqual(d_strict, -1.0)

    def test_changed_row_uses_the_pre_cutoff_version(self):
        r37 = [self.row(5, "Something else", "T1")]
        r35 = [self.row(5, "DNA topoisomerase I inhibitor", "T1")]
        rows, _ = mc.classify_rows(r37, r35, self.direction)
        self.assertEqual(rows[0]["status"], "changed")
        self.assertEqual(mc.compound_direction(rows)[0], 1.0)
        self.assertEqual(mc.compound_direction(rows, strict=True)[0], 0.0)

    def test_dated_source_needs_date_compound_and_target(self):
        row = {"refs": [{"type": "PubMed", "id": "1"}, {"type": "FDA", "id": "label/2018/x.pdf"},
                        {"type": "PubMed", "id": "2"}]}
        arts = {"1": {"date": "2025-03-01", "title": "Drugx blocks CDK4", "abstract": ""},
                "2": {"date": "2014-05-02", "title": "Discovery of drugx", "abstract": "A selective CDK4 inhibitor."}}
        src = mc.dated_source(row, ["Drugx"], ["CDK4", "Cyclin-dependent kinase 4"], arts)
        self.assertEqual(src["pmid"], "2")                       # PMID 1 is after the cutoff
        arts["2"]["abstract"] = "A selective CDK2 inhibitor."
        self.assertIsNone(mc.dated_source(row, ["Drugx"], ["CDK4"], arts))
        self.assertIsNone(mc.mentions("pre-drugxyl", ["drugx"]))

    def test_classes(self):
        self.assertEqual(mc.mech_class("Cyclin-dependent kinase 6 inhibitor"), "CDK4/6")
        self.assertEqual(mc.mech_class("Tubulin polymerisation inhibitor"), "tubulin")
        self.assertEqual(mc.mech_class("Coiled-coil domain-containing protein 6/Tyrosine-protein kinase receptor RET "
                                       "inhibitor"), "RET")
        self.assertIsNone(mc.mech_class("DOPA decarboxylase inhibitor"))


class Report(unittest.TestCase):
    def setup(self):
        t = np.array([0, 0, 1, 1, 2, 2, 3, 3])
        l = np.array([0, 1, 0, 1, 0, 1, 0, 1])
        g_of_t = np.array([0, 0, 1, 2])                      # treatments 0 and 1 share compound 0
        return t, l, g_of_t

    def test_cluster_bootstrap_point_is_treatment_macro(self):
        t, l, g = self.setup()
        err = np.array([1.0, 3.0, 2.0, 2.0, 0.0, 4.0, 1.0, 1.0])
        boot = mc.ClusterBoot(t, g, l, np.ones(8, bool), 200, 7)
        self.assertAlmostEqual(boot.point(err, np.ones(8, bool)), np.mean([2.0, 2.0, 2.0, 1.0]))
        s = boot.summary(err, np.ones(8, bool))
        self.assertLessEqual(s["interval_95"][0], s["interval_95"][1])
        self.assertEqual(mc.cs_point(err, np.ones(8, bool), t), boot.point(err, np.ones(8, bool)))

    def test_shares_sum_to_one_and_name_the_driver(self):
        t, l, g = self.setup()
        diff = np.array([-1.0, -1.0, -0.1, -0.1, 0.0, 0.0, 0.1, 0.1])
        groups = np.array(["A", "A", "B", "B", "C", "C", "D", "D"], dtype=object)
        out, total = mc.shares(diff, np.ones(8, bool), t, groups)
        self.assertAlmostEqual(sum(v["share_of_gain"] for v in out.values()), 1.0)
        self.assertEqual(next(iter(out)), "A")
        self.assertAlmostEqual(out["A"]["share_of_gain"], 1.0)
        self.assertAlmostEqual(out["A"]["difference_without"], 0.0)
        self.assertAlmostEqual(total, -0.25)


if __name__ == "__main__":
    unittest.main()
