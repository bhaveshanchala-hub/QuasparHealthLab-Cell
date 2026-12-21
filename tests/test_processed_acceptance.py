"""Acceptance checks for the processed-results path, beyond what the intake kit asked for.

    python tests/test_processed_acceptance.py

The kit's own parity check and `tests/test_processed_intake.py` cover the reading rules; this file
covers the things a researcher's day does to a workspace and the kit never mentions: a file edited
between the review and the import, an import killed halfway, the same case revised again and again,
and a build that does not match. The question each check asks is the same one: after the failure, is
the case that was already there exactly as it was?

`tests/external/pvactools-v7.1.7/` holds a redistributable public export, so one check runs the whole
path on a file this project did not write. Everything else is the shipped synthetic example.
"""
import json
import os
import shutil
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))

import processed_intake as processed                                             # noqa: E402
import studio_local                                                              # noqa: E402
from test_processed_path import FIXTURES, PathCase, ROLES, manifest, shipped     # noqa: E402

EXTERNAL = ROOT / "tests" / "external" / "pvactools-v7.1.7" / "Test.all_epitopes.tsv"


def edited(name, old, new):
    """One dropped file with one value changed, as a researcher re-exporting a table would send it."""
    files = shipped()
    for item in files:
        if item["name"] == name:
            self_text = item["text"]
            assert old in self_text, old
            item["text"] = self_text.replace(old, new, 1)
    return files


class EditedBetweenReviewAndImport(PathCase):
    """The review shows a digest. The import must be of the bytes that digest was taken from."""

    def test_the_digest_stored_is_of_the_bytes_that_were_reconciled(self):
        review = self.inspect()
        before = {f["name"]: f["sha256"] for f in review["files"]}
        files = edited("expression.csv", "EG-01,42,", "EG-01,44,")
        opened = self.open_case(files=files)
        held = self.ledger_of(opened["local"]["key"])["ledger"]["file_sha256"]
        self.assertNotEqual(held["rna_expression"], before["expression.csv"],
                            "the record must describe what was read, not what was previewed")
        self.assertEqual(held["rna_expression"], processed.digest(
            next(f["text"] for f in files if f["name"] == "expression.csv").encode("utf-8")))

    def test_a_file_changed_after_the_review_is_refused_rather_than_read(self):
        review = self.inspect()
        seen = {f["name"]: f["sha256"] for f in review["files"]}
        files = edited("expression.csv", "EG-01,42,", "EG-01,44,")
        body = self.refused("POST", "/api/vaccine-cases/processed-import", {
            "files": files, "roles": dict(ROLES), "manifest": manifest(), "seen": seen})
        self.assertIn("expression.csv", body["error"])
        self.assertIn("changed", body["error"].lower())
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])

    def test_the_same_bytes_pass_the_same_check(self):
        review = self.inspect()
        seen = {f["name"]: f["sha256"] for f in review["files"]}
        opened = self.open_case(seen=seen)
        self.assertEqual(self.ledger_of(opened["local"]["key"])["ledger"]["file_sha256"][
            "rna_expression"], seen["expression.csv"])

    def test_an_edited_file_is_a_revision_of_the_same_case_not_a_second_case(self):
        first = self.open_case()
        key = first["local"]["key"]
        self.open_case(files=edited("expression.csv", "EG-01,42,", "EG-01,44,"), revise=key)
        self.assertEqual(len(self.ok("GET", "/api/vaccine-cases")["cases"]), 1)
        one, two = (self.ledger_of(key, n)["ledger"]["file_sha256"]["rna_expression"] for n in (1, 2))
        self.assertNotEqual(one, two, "each revision keeps the digest of the files it was built from")


class AnInterruptedImport(PathCase):
    """A workspace that was killed mid-import is a workspace, not a wreck."""

    def kill_after(self, calls):
        """Let `calls` imports through, then fail inside the one after, where files are being written."""
        real = studio_local.studio.ingest
        state = {"n": 0}

        def ingest(*a, **k):
            state["n"] += 1
            if state["n"] > calls:
                raise RuntimeError("the machine went away")
            return real(*a, **k)

        studio_local.studio.ingest = ingest
        self.restore = lambda: setattr(studio_local.studio, "ingest", real)
        self.addCleanup(self.restore)

    def test_a_first_import_that_fails_leaves_no_half_written_case(self):
        self.kill_after(0)
        status, body = self.k.handle("POST", "/api/vaccine-cases/processed-import",
                                     {"files": shipped(), "roles": dict(ROLES), "manifest": manifest()})
        self.assertEqual(status, 400, body)
        self.assertNotIn("the machine went away", json.dumps(body),
                         "a crash is reported as a failure, not as a message from inside the engine")
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])
        left = sorted(p.name for p in (self.dir / "memory" / "cases").glob("*/r1*")) \
            if (self.dir / "memory" / "cases").exists() else []
        self.assertEqual(left, [], "no revision, no record and no leftover staging")

    def test_a_failed_revision_leaves_the_case_and_its_record_exactly_as_they_were(self):
        opened = self.open_case()
        key = opened["local"]["key"]
        before = self.ledger_of(key)
        rows = self.ok("GET", f"/api/vaccine-cases/{key}/studio")["rows"]
        self.kill_after(0)
        self.assertEqual(self.k.handle("POST", "/api/vaccine-cases/processed-import", {
            "files": edited("expression.csv", "EG-01,42,", "EG-01,44,"),
            "roles": dict(ROLES), "manifest": manifest(), "revise": key})[0], 400)
        self.restore()
        self.assertEqual(len(self.ok("GET", "/api/vaccine-cases")["cases"]), 1)
        shown = self.ok("GET", f"/api/vaccine-cases/{key}/studio")
        self.assertEqual(len(shown["local"]["revisions"]), 1, "the failed revision was never recorded")
        self.assertEqual(shown["rows"], rows)
        self.assertEqual(self.ledger_of(key), before)
        # And the case is still whole after the workspace has been through a project file.
        saved = self.ok("POST", "/api/project/save", {})
        self.ok("POST", "/api/project/clear", {})
        self.ok("POST", "/api/project/open", {"text": saved["text"]})
        key = self.ok("GET", "/api/vaccine-cases")["cases"][0]["case_id"]
        self.assertEqual(self.ok("GET", f"/api/vaccine-cases/{key}/studio")["rows"], rows)
        self.assertEqual(self.ledger_of(key)["ledger"], before["ledger"])

    def test_a_revision_folder_left_by_a_killed_process_does_not_block_the_next_import(self):
        opened = self.open_case()
        key = opened["local"]["key"]
        folder = self.dir / "memory" / "cases" / key
        # What a kill between the rename and the index write leaves behind: a second revision on
        # disk that the workspace has no record of.
        shutil.copytree(folder / "r1", folder / "r2")
        (folder / "r2.json").write_text((folder / "r1.json").read_text(encoding="utf-8"),
                                        encoding="utf-8")
        (folder / "r2.ledger.json").write_text("{\"profile\": \"wreckage\"}", encoding="utf-8")
        again = self.open_case(files=edited("expression.csv", "EG-01,42,", "EG-01,44,"), revise=key)
        self.assertEqual(again["local"]["revision"], 2)
        held = self.ledger_of(key, 2)
        self.assertEqual(held["ledger"]["profile"], processed.PROFILE,
                         "the new revision replaced the leftover, it did not read it")
        self.assertEqual(self.ledger_of(key, 1)["ledger"]["file_sha256"]["rna_expression"],
                         processed.digest((FIXTURES / "expression.csv").read_bytes()))

    def test_a_record_left_without_its_revision_is_not_served_as_one(self):
        key = self.open_case()["local"]["key"]
        (self.dir / "memory" / "cases" / key / "r2.ledger.json").write_text("{}", encoding="utf-8")
        self.refused("GET", f"/api/vaccine-cases/{key}/ledger?rev=2")


class TheSameCaseOverRevisions(PathCase):
    """Three revisions of one case, each with its own record, none of them rewritten."""

    def revisions(self):
        return len(self.ok("GET", f"/api/vaccine-cases/{self.key}/studio")["local"]["revisions"])

    def setUp(self):
        super().setUp()
        self.key = self.open_case()["local"]["key"]
        for old, new in (("EG-01,42,", "EG-01,44,"), ("EG-03,8.7,", "EG-03,9.1,")):
            self.open_case(files=edited("expression.csv", old, new), revise=self.key)

    def test_every_revision_keeps_its_own_record_and_verifies_on_its_own(self):
        digests = []
        for n in (1, 2, 3):
            held = self.ledger_of(self.key, n)
            self.assertEqual(held["revision"], n)
            self.assertEqual(held["profile"], processed.PROFILE)
            digests.append(held["ledger_sha256"])
        self.assertEqual(len(set(digests)), 3, "three revisions, three records")

    def test_the_first_record_is_unchanged_after_the_third_was_written(self):
        first = self.ledger_of(self.key, 1)
        self.assertEqual(first["ledger"]["file_sha256"]["rna_expression"],
                         processed.digest((FIXTURES / "expression.csv").read_bytes()))
        self.assertEqual(first["ledger"]["manifest"]["patient"], "SYNTHETIC-017")

    def test_the_records_survive_a_save_and_a_reopen_together(self):
        saved = self.ok("POST", "/api/project/save", {})
        before = [self.ledger_of(self.key, n) for n in (1, 2, 3)]
        self.ok("POST", "/api/project/clear", {})
        self.ok("POST", "/api/project/open", {"text": saved["text"]})
        key = self.ok("GET", "/api/vaccine-cases")["cases"][0]["case_id"]
        self.assertEqual([self.ledger_of(key, n) for n in (1, 2, 3)], before)

    def test_a_mismatched_build_is_refused_and_the_revisions_that_existed_stay(self):
        body = self.refused("POST", "/api/vaccine-cases/processed-import", {
            "files": edited("expression.csv", "EG-01,42,", "EG-01,45,"), "roles": dict(ROLES),
            "manifest": manifest(build="GRCh37"), "revise": self.key})
        self.assertIn("GRCh37", body["error"])
        self.assertIn("GRCh38", body["error"])
        self.assertEqual(self.revisions(), 3)
        self.assertEqual(self.ledger_of(self.key, 3)["ledger"]["manifest"]["build"], "GRCh38")

    def test_an_identical_re_drop_is_refused_and_adds_nothing(self):
        body = self.refused("POST", "/api/vaccine-cases/processed-import", {
            "files": edited("expression.csv", "EG-03,8.7,", "EG-03,9.1,"), "roles": dict(ROLES),
            "manifest": manifest(), "revise": self.key})
        self.assertIn("identical", body["error"].lower())
        self.assertEqual(self.revisions(), 3)


@unittest.skipUnless(EXTERNAL.exists(), "the public reference export is not vendored here")
class AgainstAPublicReferenceExport(PathCase):
    """The whole path, on a file this project did not write.

    The export is pVACtools v7.1.7's own `tests/test_data/aggregate_all_epitopes/Test.all_epitopes.tsv`,
    redistributable under The Clear BSD License and vendored with its licence. It is a report with no
    VCF and no RNA table beside it, which is what makes it useful here: it is read with the two
    missing inputs named rather than invented.
    """

    def test_the_vendored_copy_is_the_bytes_the_tests_were_written_against(self):
        self.assertEqual(processed.digest(EXTERNAL.read_bytes()),
                         "10496ad9bf0edc43ce3cd9a25c5ef36a59c5c2c3e4bc457124a5e1dadd6d8882")

    def test_the_page_reads_the_real_report_and_names_what_is_missing(self):
        review = self.ok("POST", "/api/vaccine-cases/processed-inspect", {
            "files": [{"name": EXTERNAL.name, "text": EXTERNAL.read_text(encoding="utf-8")}]})
        self.assertEqual(review["roles"].get("epitope_predictions"), EXTERNAL.name)
        self.assertFalse(review["ready"])
        self.assertTrue(set(review["missing_roles"]) >= {
            processed.ROLE_TITLES["somatic_vcf"], processed.ROLE_TITLES["rna_expression"]})
        self.assertEqual(review["files"][0]["sha256"], processed.digest(EXTERNAL.read_bytes()))

    def test_nothing_opens_from_a_report_alone(self):
        self.refused("POST", "/api/vaccine-cases/processed-import", {
            "files": [{"name": EXTERNAL.name, "text": EXTERNAL.read_text(encoding="utf-8")}],
            "roles": {"epitope_predictions": EXTERNAL.name}, "manifest": manifest()})
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])


class WithoutAnyCandidatePredictions(PathCase):
    """A researcher who has variants and RNA but has not run a predictor still gets a review.

    Nothing is stored, no case is opened and no candidate is invented. What the files do say is read,
    and the exact export that would turn it into a candidate review is named.
    """

    @staticmethod
    def two_files():
        return [f for f in shipped() if f["name"] != "results.all_epitopes.tsv"]

    @staticmethod
    def two_roles():
        return {r: n for r, n in ROLES.items() if r != "epitope_predictions"}

    def review(self):
        return self.ok("POST", "/api/vaccine-cases/processed-import", {
            "files": self.two_files(), "roles": self.two_roles(), "manifest": manifest()})["review"]

    def test_the_review_step_offers_the_variants_and_rna_review(self):
        review = self.inspect(files=self.two_files())
        self.assertFalse(review["ready"], "a candidate review still needs the predictor report")
        self.assertTrue(review["variants_and_rna_ready"])
        self.assertEqual(review["review_kind"], "variants_and_rna")
        self.assertEqual(review["missing_roles"],
                         [processed.ROLE_TITLES["epitope_predictions"]])

    def test_the_variants_and_the_rna_are_read_and_no_case_is_opened(self):
        review = self.review()
        self.assertEqual(review["review_kind"], "variants_and_rna")
        self.assertFalse(review["stored"])
        self.assertEqual(review["candidates"], [], "no candidate is invented without a predictor report")
        self.assertEqual(len(review["variants"]), 7)
        self.assertEqual(len(review["genes"]), 4)
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [],
                         "a review is not a case: nothing was stored")

    def test_the_read_counts_behind_each_variant_survive_into_the_review(self):
        first = self.review()["variants"][0]
        self.assertEqual((first["chromosome"], first["reference"], first["alternate"]), ("7", "C", "T"))
        self.assertEqual(first["normal_dna_alt_reads"], 0)
        self.assertTrue(first["tumor_dna_alt_reads"] > 0)

    def test_the_review_names_the_export_that_is_missing(self):
        review = self.review()
        self.assertIn("all_epitopes.tsv", review["needed_export"])
        report = review["inputs"]["epitope_predictions"]
        self.assertFalse(report["present"])
        self.assertEqual((report["rows"], report["accepted"]), (0, 0))
        self.assertTrue(any("no candidate report" == i.get("reason") for i in review["issues"]),
                        "the review must say why there are no candidates")

    def test_every_variant_and_gene_counts_as_unmatched_rather_than_as_read_into_a_candidate(self):
        counts = self.review()["counts"]
        self.assertEqual(counts["candidate_rows_read"], 0)
        self.assertEqual(counts["candidates_accepted"], 0)
        self.assertEqual(counts["variants_with_no_candidate"], counts["variants_accepted"])
        self.assertEqual(counts["genes_with_no_candidate"], counts["genes_accepted"])

    def test_a_report_that_yields_no_candidate_leaves_an_earlier_case_untouched(self):
        opened = self.open_case()
        key = opened["local"]["key"]
        before = json.dumps(self.ledger_of(key), sort_keys=True)
        header = (FIXTURES / "results.all_epitopes.tsv").read_text(encoding="utf-8").splitlines()[0]
        files = [f for f in shipped() if f["name"] != "results.all_epitopes.tsv"]
        files.append({"name": "results.all_epitopes.tsv", "text": header + "\n"})
        answer = self.ok("POST", "/api/vaccine-cases/processed-import", {
            "files": files, "roles": dict(ROLES), "manifest": manifest(), "revise": key})
        self.assertEqual(answer["review"]["candidates"], [])
        self.assertEqual(answer["review"]["review_kind"], "variants_and_rna")
        listed = self.ok("GET", "/api/vaccine-cases")["cases"]
        self.assertEqual(len(listed), 1)
        self.assertEqual(listed[0]["revisions"], 1,
                         "a reconciliation with no candidates adds no revision")
        self.assertEqual(json.dumps(self.ledger_of(key), sort_keys=True), before)

    def test_the_candidate_review_still_needs_the_report_to_open_a_case(self):
        opened = self.open_case()
        self.assertEqual(len(opened["local"]["revisions"]), 1)
        self.assertEqual(len(self.ledger_of(opened["local"]["key"])["ledger"]["candidates"]), 6)


if __name__ == "__main__":
    unittest.main(verbosity=1 if os.environ.get("QUIET") else 2)
