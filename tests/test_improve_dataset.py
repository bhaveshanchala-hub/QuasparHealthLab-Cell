"""The IMPROVE adapter: what it refuses, and what it never reads.

    python tests/test_improve_dataset.py

Most of this runs against small synthetic tables written into a temporary folder, because the real
IMPROVE tables are research records that are not committed to this repository and are not present on
a clean checkout. The three properties under test are the ones a quiet failure would cost us:

* A table whose data rows are wider than its header is refused, not realigned by guesswork. The
  published unscreened table and the bundled benchmark both carry an unnamed leading index column,
  and reading either by header name shifts every field by one. That is not hypothetical: an earlier
  pass of this investigation read the benchmark that way and concluded, from the wrong columns, that
  it shared nothing with the screened set.
* The outcome columns are dropped unless a caller gives a reason, which is written to a receipt file
  beside the data. An evaluation that looked cannot later be described as one that did not.
* A file that is not the release the recorded counts were measured on is refused.

The checks against the real tables run only when the cache is present, and skip otherwise.
"""
import json
import os
import shutil
import sys
import tempfile
import unittest
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import improve_dataset as improve  # noqa: E402

SCREENED_HEADER = ["Sample", "Patient", "HLA_allele", "Norm_peptide", "Mut_peptide",
                   "Mut_MHCrank_EL", "Genomic_Position", "Gene_Symbol", "Expression_Level",
                   "cohort", "identity", "response", "validation"]

# Three patients. P1 has four distinct mutations across five assay rows (two alleles on one
# mutation). P2 has four. P3 has three, so it cannot separate two orderings at a budget of three.
SCREENED_ROWS = [
    ("S1", "P1", "HLA-A02:01", "AAAAAAAAV", "AAAAAAAAL", "0.2", "chr1:100", "GENE1", "42", "melanoma", "1", "1", "yes"),
    ("S1", "P1", "HLA-B07:02", "AAAAAAAAV", "AAAAAAAAL", "0.4", "chr1:100", "GENE1", "42", "melanoma", "1", "0", "yes"),
    ("S1", "P1", "HLA-A02:01", "CCCCCCCCV", "CCCCCCCCL", "1.5", "chr1:200", "GENE2", "7", "melanoma", "0", "0", "yes"),
    ("S1", "P1", "HLA-A02:01", "DDDDDDDDV", "DDDDDDDDL", "0.9", "chr1:300", "GENE3", "", "melanoma", "0", "0", "yes"),
    ("S1", "P1", "HLA-A02:01", "EEEEEEEEV", "EEEEEEEEL", "3.0", "chr1:400", "GENE4", "1", "melanoma", "0", "0", "yes"),
    ("S2", "P2", "HLA-A01:01", "FFFFFFFFV", "FFFFFFFFL", "0.1", "chr2:100", "GENE5", "12", "bladder", "1", "1", "yes"),
    ("S2", "P2", "HLA-A01:01", "GGGGGGGGV", "GGGGGGGGL", "0.3", "chr2:200", "GENE6", "3", "bladder", "0", "0", "yes"),
    ("S2", "P2", "HLA-A01:01", "HHHHHHHHV", "HHHHHHHHL", "0.6", "chr2:300", "GENE7", "9", "bladder", "0", "0", "yes"),
    ("S2", "P2", "HLA-A01:01", "IIIIIIIIV", "IIIIIIIIL", "2.5", "chr2:400", "GENE8", "0", "bladder", "0", "0", "yes"),
    ("S3", "P3", "HLA-A03:01", "KKKKKKKKV", "KKKKKKKKL", "0.2", "chr3:100", "GENE9", "5", "Basket", "1", "1", "yes"),
    ("S3", "P3", "HLA-A03:01", "LLLLLLLLV", "LLLLLLLLL", "0.8", "chr3:200", "GENE10", "6", "Basket", "0", "0", "yes"),
    ("S3", "P3", "HLA-A03:01", "MMMMMMMMV", "MMMMMMMML", "1.9", "chr3:300", "GENE11", "4", "Basket", "0", "0", "yes"),
]

# The unscreened table: the same header minus the three outcome columns, plus an unnamed leading
# index, exactly as the published file is shaped.
UNSCREENED_ROWS = [
    ("1", "S1", "P1", "HLA-A02:01", "NNNNNNNNV", "NNNNNNNNL", "1.8", "chr1:500", "GENE12", "2", "melanoma"),
    ("2", "S1", "P1", "HLA-A02:01", "PPPPPPPPV", "PPPPPPPPL", "1.9", "chr1:600", "GENE13", "2", "melanoma"),
    ("3", "S2", "P2", "HLA-A01:01", "QQQQQQQQV", "QQQQQQQQL", "1.7", "chr2:500", "GENE14", "8", "bladder"),
]

BENCH_ROWS = [
    ("1", "HLA-A02:01", "RRRRRRRRV", "RRRRRRRRL", "1", "0.4", "0", "0.001"),
    ("2", "HLA-A02:01", "AAAAAAAAV", "AAAAAAAAL", "0", "0.2", "0", "0.002"),
]


def write(path, header, rows):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")


class Fixture(unittest.TestCase):
    """A synthetic stand-in for the release, with its own fingerprints."""

    def setUp(self):
        self.folder = tempfile.mkdtemp(prefix="improve-")
        self.addCleanup(shutil.rmtree, self.folder, True)
        write(os.path.join(self.folder, improve.SCREENED), SCREENED_HEADER, SCREENED_ROWS)
        write(os.path.join(self.folder, improve.UNSCREENED),
              [c for c in SCREENED_HEADER if c not in improve.SEALED], UNSCREENED_ROWS)
        write(os.path.join(self.folder, improve.CEDAR),
              ["HLA_allele", "Norm_peptide", "Mut_peptide", "response",
               "NetMHCExp", "Foreignness", "Expression"], BENCH_ROWS)
        write(os.path.join(self.folder, improve.FEATURES),
              ["Patient", "HLA_allele", "Mut_peptide", "Partition"],
              [(r[1], r[2], r[4], "1") for r in SCREENED_ROWS])
        self.prints = OrderedDict(
            (name, (os.path.getsize(os.path.join(self.folder, name)),
                    improve._digest(os.path.join(self.folder, name))))
            for name in (improve.SCREENED, improve.UNSCREENED,
                         improve.FEATURES, improve.CEDAR))

    def path(self, name):
        return os.path.join(self.folder, name)


class ReadTable(Fixture):
    def test_a_table_wider_than_its_header_is_refused(self):
        """Realigning by guesswork would answer with the wrong column, silently."""
        with self.assertRaises(improve.Refused) as caught:
            improve.read_table(self.path(improve.UNSCREENED))
        self.assertIn("header names over", str(caught.exception))
        self.assertIn("wrong column", str(caught.exception))

    def test_a_declared_leading_index_is_named_not_merged(self):
        names, rows = improve.read_table(self.path(improve.UNSCREENED), leading_index=True)
        self.assertEqual(names[0], improve.ROW_INDEX)
        self.assertEqual(rows[0]["Patient"], "P1")
        self.assertEqual(rows[0]["HLA_allele"], "HLA-A02:01")
        self.assertEqual(rows[0][improve.ROW_INDEX], "1")

    def test_a_table_matching_its_header_needs_no_declaration(self):
        names, rows = improve.read_table(self.path(improve.SCREENED))
        self.assertEqual(names, SCREENED_HEADER)
        self.assertEqual(len(rows), len(SCREENED_ROWS))

    def test_a_ragged_row_is_refused_with_its_line_number(self):
        path = os.path.join(self.folder, "ragged.tsv")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("a\tb\tc\n1\t2\t3\n4\t5\n")
        with self.assertRaises(improve.Refused) as caught:
            improve.read_table(path)
        self.assertIn("row 3", str(caught.exception))

    def test_an_empty_table_is_refused(self):
        path = os.path.join(self.folder, "empty.tsv")
        open(path, "w", encoding="utf-8").close()
        with self.assertRaises(improve.Refused):
            improve.read_table(path)


class Seal(Fixture):
    def test_the_outcome_columns_are_not_returned(self):
        rows = improve.screened(self.folder, fingerprints=self.prints)
        self.assertEqual(len(rows), len(SCREENED_ROWS))
        for row in rows:
            for column in improve.SEALED:
                self.assertNotIn(column, row)
        self.assertIn("Mut_MHCrank_EL", rows[0])
        self.assertFalse(os.path.exists(os.path.join(self.folder, improve.RECEIPT)))

    def test_opening_the_outcomes_needs_a_reason_and_leaves_a_receipt(self):
        with self.assertRaises(improve.Refused):
            improve.screened(self.folder, open_outcomes="   ", fingerprints=self.prints)
        self.assertFalse(os.path.exists(os.path.join(self.folder, improve.RECEIPT)))

        rows = improve.screened(self.folder, open_outcomes="scoring the sealed holdout once",
                                fingerprints=self.prints)
        self.assertEqual(rows[0]["response"], "1")
        with open(os.path.join(self.folder, improve.RECEIPT), encoding="utf-8") as fh:
            lines = [json.loads(line) for line in fh if line.strip()]
        self.assertEqual(len(lines), 1)
        self.assertEqual(lines[0]["columns"], list(improve.SEALED))
        self.assertEqual(lines[0]["reason"], "scoring the sealed holdout once")
        self.assertTrue(lines[0]["opened"].endswith("Z"))

        improve.screened(self.folder, open_outcomes="again", fingerprints=self.prints)
        with open(os.path.join(self.folder, improve.RECEIPT), encoding="utf-8") as fh:
            self.assertEqual(len([line for line in fh if line.strip()]), 2)

    def test_the_benchmark_and_feature_tables_drop_outcomes_too(self):
        bench = improve.cedar(self.folder, fingerprints=self.prints)
        self.assertEqual(len(bench), len(BENCH_ROWS))
        self.assertNotIn("response", bench[0])
        self.assertEqual(bench[0]["Mut_peptide"], "RRRRRRRRL")
        for row in improve.features(self.folder, fingerprints=self.prints):
            for column in improve.SEALED:
                self.assertNotIn(column, row)

    def test_the_unscreened_rows_carry_no_outcome_to_mistake_for_a_negative(self):
        rows = improve.unscreened(self.folder, fingerprints=self.prints)
        self.assertEqual(len(rows), len(UNSCREENED_ROWS))
        for row in rows:
            for column in improve.SEALED:
                self.assertNotIn(column, row)


class Identity(Fixture):
    def test_a_file_that_is_not_the_recorded_release_is_refused(self):
        with open(self.path(improve.SCREENED), "a", encoding="utf-8") as fh:
            fh.write("\n")
        with self.assertRaises(improve.Refused) as caught:
            improve.screened(self.folder, fingerprints=self.prints)
        self.assertIn("not the release", str(caught.exception))

    def test_a_missing_file_says_where_to_look(self):
        os.remove(self.path(improve.SCREENED))
        with self.assertRaises(improve.Refused) as caught:
            improve.screened(self.folder, fingerprints=self.prints)
        self.assertIn("docs/improve-dataset.md", str(caught.exception))

    def test_an_unrecorded_file_is_reported_as_unrecorded(self):
        found = improve.check_file(self.folder, improve.SCREENED, OrderedDict())
        self.assertIs(found["recorded"], False)
        self.assertEqual(len(found["sha256"]), 64)


class Units(Fixture):
    def test_one_mutation_in_one_patient_is_one_target(self):
        rows = improve.screened(self.folder, fingerprints=self.prints)
        grouped = improve.targets(rows)
        self.assertEqual(sorted(grouped), ["P1", "P2", "P3"])
        self.assertEqual(len(grouped["P1"]), 4, "five rows, four mutations")
        self.assertEqual(sum(len(hits) for hits in grouped["P1"].values()), 5)
        self.assertEqual([len(hits) for hits in grouped["P1"].values()], [2, 1, 1, 1])

    def test_a_patient_with_three_targets_cannot_separate_two_orderings(self):
        rows = improve.screened(self.folder, fingerprints=self.prints)
        fit = improve.eligible(rows)
        self.assertEqual(sorted(fit), ["P1", "P2"])
        self.assertEqual(fit["P1"], 4)
        self.assertNotIn("P3", fit, "three distinct targets: both methods return the same three")

    def test_overlap_is_counted_on_the_keys_it_is_asked_for(self):
        rows = improve.screened(self.folder, fingerprints=self.prints)
        bench = improve.cedar(self.folder, fingerprints=self.prints)
        by_peptide = improve.shared(rows, bench, ("Mut_peptide",))
        self.assertEqual(by_peptide["shared"], 1, "AAAAAAAAL is in both")
        both = improve.shared(rows, bench, ("HLA_allele", "Mut_peptide"))
        self.assertEqual(both["shared"], 1)


class Audit(Fixture):
    def test_the_audit_reads_no_outcome_and_counts_what_it_claims(self):
        report = improve.audit(self.folder, fingerprints=self.prints)
        self.assertEqual(report["profile"], improve.PROFILE)
        self.assertEqual(report["sealed_columns_read"], [])
        self.assertEqual(report["sealed_columns_present"], list(improve.SEALED))
        self.assertEqual(report["screened"]["assay_rows"], 12)
        self.assertEqual(report["screened"]["patients"], 3)
        self.assertEqual(report["screened"]["distinct_targets"], 11)
        self.assertEqual(report["screened"]["duplicate_assay_keys"], 0)
        self.assertEqual(report["eligible_patients"]["patients"], 2)
        self.assertEqual(report["eligible_patients"]["excluded"], ["P3"])
        self.assertEqual(report["unscreened"]["outcome_columns"], [])
        self.assertEqual(report["unscreened"]["patients_in_both"], 2)
        self.assertEqual(report["unscreened"]["screened_only"], 1)
        self.assertEqual(report["feature_table"]["joins_one_to_one"]["shared"], 12)
        self.assertEqual(report["missing_values"], {"Expression_Level": 1})
        self.assertFalse(os.path.exists(os.path.join(self.folder, improve.RECEIPT)))

    def test_the_audit_refuses_a_folder_it_cannot_identify(self):
        with self.assertRaises(improve.Refused):
            improve.audit(self.folder)   # the real fingerprints, the synthetic files


REAL = ROOT / improve.DEFAULT_FOLDER


@unittest.skipUnless((REAL / improve.SCREENED).exists(),
                     "the IMPROVE tables are not committed; see docs/improve-dataset.md")
class RealTables(unittest.TestCase):
    """The counts recorded in docs/improve-dataset.md, recomputed from the cached release.

    These are the numbers the analysis plan depends on. If the release changes, the adapter refuses
    before this test can disagree.
    """

    @classmethod
    def setUpClass(cls):
        cls.report = improve.audit(str(REAL))

    def test_the_published_totals_reconcile(self):
        screened = self.report["screened"]
        self.assertEqual(screened["assay_rows"], 17520)
        self.assertEqual(screened["patients"], 70)
        self.assertEqual(screened["duplicate_assay_keys"], 0)
        self.assertEqual(screened["assay_rows_per_patient"]["median"], 200.0)
        self.assertEqual(screened["assay_rows_per_patient"]["max"], 1092)
        self.assertEqual(screened["assay_rows_per_patient"]["min"], 70,
                         "the paper states a minimum of 100 per patient; the files hold 70")

    def test_every_patient_has_more_than_three_distinct_targets(self):
        self.assertEqual(self.report["screened"]["distinct_targets"], 6104)
        self.assertEqual(self.report["eligible_patients"]["patients"], 70)
        self.assertEqual(self.report["eligible_patients"]["excluded"], [])
        self.assertEqual(self.report["screened"]["assay_rows_per_target"]["max"], 138,
                         "counting rows as targets would count one mutation up to 138 times")

    def test_the_unscreened_rows_are_not_negatives(self):
        unscreened = self.report["unscreened"]
        self.assertEqual(unscreened["rows"], 38180)
        self.assertEqual(unscreened["outcome_columns"], [])
        self.assertEqual(unscreened["patients_in_both"], 66)
        self.assertEqual(unscreened["screened_only"], 4)
        self.assertEqual(unscreened["unscreened_only"], 0)

    def test_screening_was_not_a_random_sample_of_the_pool(self):
        bias = self.report["selection_bias"]
        self.assertAlmostEqual(bias["screened_rank_le_0.5"], 0.5268, places=4)
        self.assertAlmostEqual(bias["unscreened_rank_le_0.5"], 0.1189, places=4)
        self.assertAlmostEqual(bias["unscreened_rank_le_2.0"], 1.0, places=4)

    def test_the_bundled_benchmark_shares_nothing_with_the_screened_set(self):
        overlap = self.report["overlap_with_bundled_benchmark"]
        self.assertEqual(overlap["by_peptide"]["shared"], 0)
        self.assertEqual(overlap["by_allele_and_peptide"]["shared"], 0)
        self.assertEqual(overlap["by_peptide"]["right"], 3281)

    def test_the_feature_table_is_the_same_assays(self):
        joined = self.report["feature_table"]["joins_one_to_one"]
        self.assertEqual((joined["left"], joined["right"], joined["shared"]),
                         (17520, 17520, 17520))

    def test_the_audit_leaves_the_seal_intact(self):
        self.assertEqual(self.report["sealed_columns_read"], [])
        self.assertEqual(self.report["sealed_columns_present"], list(improve.SEALED))


if __name__ == "__main__":
    unittest.main(verbosity=2)
