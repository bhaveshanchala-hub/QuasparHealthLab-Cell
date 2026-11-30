import json
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from build import summarize


META = """!Sample_title\tControl Donor 1 [A]\t500 nM simvastatin Donor 1 [B]\t2000 nM simvastatin Donor 1 [C]\tControl Donor 2 [D]\t500 nM simvastatin Donor 2 [E]
!Sample_geo_accession\tGSM1\tGSM2\tGSM3\tGSM4\tGSM5
"""
EXPR = """Gene\tE\tA\tC\tD\tB
ENSG00000113161.7\t15\t1\t3\t10\t2
ENSG00000130164.3\t11\t2\t2\t10\t3
"""


class PairedResponses(unittest.TestCase):
    def test_pair_by_donor_and_column_name(self):
        study = summarize(META, EXPR)["conditions_nM"]
        self.assertEqual(study["500"]["HMGCR"]["median"], 3)
        self.assertEqual(study["500"]["HMGCR"]["pairs"][1]["control"], "GSM4")
        self.assertEqual(len(study["2000"]["LDLR"]["pairs"]), 1)
        self.assertEqual(study["2000"]["LDLR"]["median"], 0)

    def test_reject_missing_control(self):
        with self.assertRaisesRegex(ValueError, "Matched control missing"):
            summarize(META.replace("Control Donor 2", "Control Donor 3"), EXPR)

    def test_reject_unknown_sample_or_nonfinite(self):
        for expr in [EXPR.replace("Gene\tE", "Gene\tX"), EXPR.replace("\t15\t", "\tnan\t")]:
            with self.subTest(expr=expr), self.assertRaises(ValueError):
                summarize(META, expr)

    def test_shipped_example(self):
        viewer = (ROOT / "index.html").read_text(encoding="utf-8")
        record = json.loads(re.search(r'<script id="study" type="application/json">(.*?)</script>',
                                      viewer).group(1))
        self.assertEqual(record["accession"], "GSE191092")
        self.assertEqual(record["hours"], 24)
        for dose, n in [("500", 4), ("2000", 3)]:
            for gene in ["HMGCR", "LDLR"]:
                entries = record["conditions_nM"][dose][gene]["pairs"]
                self.assertEqual(len({e["donor"] for e in entries}), n)
                self.assertTrue(all(0 <= entry["delta"] <= 2 for entry in entries),
                                "The fixed plot scale must cover every displayed measurement")


if __name__ == "__main__":
    unittest.main()
