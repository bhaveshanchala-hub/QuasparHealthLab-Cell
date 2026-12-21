"""The one usable path: drop processed exports, confirm what they are, open one case.

    python tests/test_processed_path.py

This exercises the workspace engine the page talks to, not the reading rules themselves
(`tests/test_processed_intake.py` covers those). What is checked here is the journey: what the
researcher is shown before anything is opened, what the answers they confirm are allowed to say, that
the reconciliation record is stored with the revision and survives a save and a reopen, and that a
refusal leaves the workspace exactly as it was.

The files under `tests/fixtures/processed/` are the shipped synthetic example. They are invented and
labelled as such; no researcher's records appear here.
"""
import copy
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import processed_intake as processed                                             # noqa: E402
from studio_local import Kernel                                                  # noqa: E402

FIXTURES = ROOT / "tests" / "fixtures" / "processed"
ROLES = {"somatic_vcf": "paired.vcf", "rna_expression": "expression.csv",
         "epitope_predictions": "results.all_epitopes.tsv"}


def shipped():
    """The three data files as the page sends them: a name and the text that was read."""
    return [{"name": name, "text": (FIXTURES / name).read_text(encoding="utf-8")}
            for name in ("paired.vcf", "expression.csv", "results.all_epitopes.tsv")]


def manifest(**changes):
    """The answers a researcher confirms in the page, written out here rather than read from a file."""
    answers = {
        "patient": "SYNTHETIC-017", "specimen": "BX-02",
        "tumor_dna": "T17", "normal_dna": "N17", "normal_source": "blood_cell_dna",
        "tumor_rna": "R17", "primary_site": "Skin", "biopsy_site": "Liver",
        "time_point": "unknown", "diagnosis": "unknown", "context_source": "SYNTHETIC-PATH-01",
        "build": "GRCh38", "hla": ["HLA-A*02:01", "HLA-B*07:02"],
        "predictor": "pVACseq", "predictor_version": "example-7.1.7",
        "binding_units": "nM", "data_origin": "synthetic", "confirmed": True,
    }
    answers.update(changes)
    return answers


class PathCase(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp(prefix="helios-processed-path-"))
        self.addCleanup(shutil.rmtree, self.dir, ignore_errors=True)
        self.k = Kernel(self.dir / "memory")

    def ok(self, method, path, payload=None):
        status, body = self.k.handle(method, path, payload)
        self.assertEqual(status, 200, json.dumps(body, default=str)[:500])
        return body

    def refused(self, method, path, payload=None):
        status, body = self.k.handle(method, path, payload)
        self.assertEqual(status, 409, json.dumps(body, default=str)[:500])
        return body

    def inspect(self, files=None):
        return self.ok("POST", "/api/vaccine-cases/processed-inspect", {"files": files or shipped()})

    def open_case(self, files=None, roles=None, **extra):
        payload = {"files": files or shipped(), "roles": dict(ROLES if roles is None else roles),
                   "manifest": manifest(), **extra}
        return self.ok("POST", "/api/vaccine-cases/processed-import", payload)

    def ledger_of(self, key, revision=None):
        path = f"/api/vaccine-cases/{key}/ledger" + (f"?rev={revision}" if revision else "")
        return self.ok("GET", path)


class BeforeAnythingOpens(PathCase):
    """What the page can show about a drop, while the workspace still holds nothing."""

    def test_each_file_gets_a_proposed_role_and_a_reason_for_it(self):
        review = self.inspect()
        self.assertEqual(review["roles"], ROLES)
        for entry in review["files"]:
            self.assertTrue(entry["because"], entry["name"])
            self.assertEqual(entry["sha256"], processed.digest(
                (FIXTURES / entry["name"]).read_bytes()), entry["name"])
        self.assertEqual(review["missing_roles"], [])
        self.assertTrue(review["ready"])
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [],
                         "inspecting a drop opens nothing")

    def test_every_manifest_answer_is_asked_and_none_is_filled_in_silently(self):
        review = self.inspect()
        asked = [q["field"] for q in review["questions"]]
        self.assertEqual(asked, list(processed.QUESTIONS))
        for question in review["questions"]:
            self.assertTrue(question["label"] and question["help"], question["field"])
            self.assertIsInstance(question["proposed"], list)

    def test_a_proposal_is_only_what_a_file_says_about_itself(self):
        asked = {q["field"]: q for q in self.inspect()["questions"]}
        self.assertEqual(asked["build"]["proposed"], ["GRCh38"])
        self.assertEqual(asked["build"]["from_file"], processed.ROLE_TITLES["somatic_vcf"])
        self.assertEqual(sorted(asked["tumor_dna"]["proposed"]), ["N17", "T17"])
        self.assertEqual(asked["patient"]["proposed"], ["SYNTHETIC-017"])
        self.assertEqual(asked["hla"]["proposed"], ["HLA-A*02:01", "HLA-B*07:02"])
        for field in ("primary_site", "biopsy_site", "diagnosis", "time_point"):
            self.assertEqual(asked[field]["proposed"], [], f"{field} is never read out of a sequence")
            self.assertTrue(asked[field]["unknown_allowed"], field)
        self.assertEqual(asked["binding_units"]["proposed"], [],
                         "the unit of a score is the laboratory's statement, not a guess")

    def test_a_file_this_profile_does_not_read_is_explained_and_names_what_is_needed(self):
        files = shipped() + [{"name": "tumour.fasta", "text": ">chr1\nACGTACGTAC\n"}]
        review = self.inspect(files)
        unread = [f for f in review["files"] if not f.get("role")]
        self.assertEqual([f["name"] for f in unread], ["tumour.fasta"])
        self.assertIn("sequence", unread[0]["explanation"].lower())
        self.assertEqual(review["roles"], ROLES, "one unreadable file does not unsettle the others")

    def test_a_drop_with_a_role_missing_says_which_one(self):
        review = self.inspect(shipped()[:2])
        self.assertEqual(review["missing_roles"], [processed.ROLE_TITLES["epitope_predictions"]])
        self.assertFalse(review["ready"])

    def test_an_open_case_with_the_same_codes_is_named_before_a_second_drop_opens(self):
        self.open_case()
        review = self.inspect()
        self.assertEqual(review["existing"]["revisions"], 1)
        self.assertTrue(review["existing"]["key"])

    def test_a_file_that_was_not_read_as_text_is_refused_rather_than_guessed_at(self):
        files = shipped() + [{"name": "run.bam", "text": None}]
        body = self.refused("POST", "/api/vaccine-cases/processed-inspect", {"files": files})
        self.assertIn("run.bam", body["error"])

    def test_a_drop_of_nothing_and_a_drop_of_too_many_are_both_refused(self):
        self.refused("POST", "/api/vaccine-cases/processed-inspect", {"files": []})
        many = [{"name": f"f{i}.tsv", "text": "x"} for i in range(9)]
        self.refused("POST", "/api/vaccine-cases/processed-inspect", {"files": many})


class OneCaseOpens(PathCase):
    """The confirmed answers and the three files become exactly one case."""

    def test_the_case_opens_with_the_rows_that_were_read_and_the_origin_that_was_declared(self):
        opened = self.open_case(title="Example review")
        self.assertEqual(opened["local"]["revision"], 1)
        self.assertEqual(opened["local"]["data_origin"], "synthetic")
        self.assertTrue(opened["view"]["meta"]["synthetic"])
        self.assertEqual(len(opened["rows"]), 6)
        self.assertEqual(opened["view"]["meta"]["patient"], "SYNTHETIC-017")
        self.assertEqual(len(self.ok("GET", "/api/vaccine-cases")["cases"]), 1)

    def test_the_researchers_answers_are_what_the_case_records_not_the_file_contents(self):
        opened = self.open_case()
        held = self.ledger_of(opened["local"]["key"])["ledger"]["manifest"]
        self.assertEqual(held["primary_site"], "Skin")
        self.assertEqual(held["biopsy_site"], "Liver")
        self.assertEqual(held["binding_units"], "nM")
        self.assertEqual(held["data_origin"], "synthetic")

    def test_a_role_naming_a_file_that_was_not_dropped_is_refused(self):
        body = self.refused("POST", "/api/vaccine-cases/processed-import", {
            "files": shipped(), "manifest": manifest(),
            "roles": dict(ROLES, epitope_predictions="other.tsv")})
        self.assertIn("other.tsv", body["error"])

    def test_unconfirmed_answers_open_nothing(self):
        for payload in ({"files": shipped(), "roles": dict(ROLES)},
                        {"files": shipped(), "manifest": manifest(), "roles": "all of them"},
                        {"files": shipped(), "roles": dict(ROLES), "manifest": manifest(confirmed=False)}):
            self.refused("POST", "/api/vaccine-cases/processed-import", payload)
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])

    def test_a_report_with_no_readable_candidate_row_opens_nothing_and_still_reports(self):
        files = shipped()
        head, *body = files[2]["text"].strip().split("\n")
        # Every candidate row moved to a position the VCF does not carry: the variants and the RNA
        # are still read, but nothing can be joined, so there is no candidate table to open.
        files[2]["text"] = "\n".join([head] + [row.replace("\t710", "\t999") for row in body]) + "\n"
        # Nothing opens, exactly as before. What the files do say now comes back as a review rather
        # than as a refusal alone, so the same counts and the same refused rows are still reported.
        answer = self.ok("POST", "/api/vaccine-cases/processed-import", {
            "files": files, "roles": dict(ROLES), "manifest": manifest()})
        review = answer["review"]
        self.assertEqual(review["counts"]["variants_accepted"], 7)
        self.assertEqual(review["counts"]["candidates_accepted"], 0)
        self.assertEqual(review["candidates"], [])
        self.assertFalse(review["stored"])
        self.assertTrue(review["issues"])
        self.assertEqual(len(review["variants"]), 7)
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])

    def test_a_failed_second_drop_leaves_the_first_case_exactly_as_it_was(self):
        first = self.open_case()
        before = self.ok("GET", "/api/vaccine-cases/" + first["local"]["key"] + "/studio")
        broken = shipped()
        broken[0]["text"] = broken[0]["text"].replace("##reference=GRCh38", "##reference=GRCh37")
        self.refused("POST", "/api/vaccine-cases/processed-import", {
            "files": broken, "roles": dict(ROLES), "manifest": manifest()})
        after = self.ok("GET", "/api/vaccine-cases/" + first["local"]["key"] + "/studio")
        self.assertEqual(after, before)
        self.assertEqual(len(self.ok("GET", "/api/vaccine-cases")["cases"]), 1)

    def test_a_second_drop_of_the_same_specimen_becomes_a_revision_and_leaves_the_first_intact(self):
        first = self.open_case()
        key = first["local"]["key"]
        rows = self.ok("GET", f"/api/vaccine-cases/{key}/studio")["rows"]
        # A revision has to carry different evidence; re-dropping the same files is refused on purpose.
        self.refused("POST", "/api/vaccine-cases/processed-import", {
            "files": shipped(), "roles": dict(ROLES), "manifest": manifest(), "revise": key})
        again = shipped()
        again[1]["text"] = again[1]["text"].replace("EG-01,42,", "EG-01,44,")
        second = self.open_case(files=again, revise=key)
        self.assertEqual(second["local"]["revision"], 2)
        self.assertEqual(len(self.ok("GET", "/api/vaccine-cases")["cases"]), 1)
        self.assertEqual(self.ok("GET", f"/api/vaccine-cases/{key}/studio?rev=1")["rows"], rows)
        self.assertNotEqual(self.ledger_of(key, 1)["ledger"]["genes"],
                            self.ledger_of(key, 2)["ledger"]["genes"],
                            "each revision keeps its own record")

    def test_research_records_are_not_added_to_a_case_opened_as_an_example(self):
        first = self.open_case()
        body = self.refused("POST", "/api/vaccine-cases/processed-import", {
            "files": shipped(), "roles": dict(ROLES), "revise": first["local"]["key"],
            "manifest": manifest(data_origin="research")})
        self.assertIn("example", body["error"].lower() + body.get("detail", "").lower())
        self.assertEqual(len(self.ok("GET", f"/api/vaccine-cases/{first['local']['key']}/studio")
                             ["local"]["revisions"]), 1)


class TheRecordBehindTheCase(PathCase):
    """The reconciliation record: stored with the revision, verified, and never rebuilt from the table."""

    def test_the_ledger_holds_what_the_candidate_table_cannot(self):
        opened = self.open_case()
        held = self.ledger_of(opened["local"]["key"])
        self.assertEqual(held["profile"], processed.PROFILE)
        ledger = held["ledger"]
        self.assertEqual(set(ledger["file_sha256"]), set(ROLES))
        self.assertEqual(ledger["file_names"], ROLES)
        self.assertEqual(len(ledger["candidates"]), 6)
        self.assertEqual(len(ledger["variants"]), 7)
        self.assertEqual(ledger["unlinked_variant_rows"], [9, 12])
        self.assertTrue(ledger["omitted_from_table"], "the CSV loses fields and says which")
        for candidate in ledger["candidates"]:
            self.assertTrue(candidate["sources"], candidate["candidate_id"])

    def test_the_same_gene_expression_with_different_variant_rna_is_in_the_record(self):
        """The shipped example's question: two candidates, one expression, two kinds of RNA evidence."""
        first, second = self.ledger_of(self.open_case()["local"]["key"])["ledger"]["candidates"][:2]
        self.assertEqual(first["gene_expression"], second["gene_expression"])
        self.assertNotEqual((first["variant_rna_fraction"], first["variant_rna_depth"]),
                            (second["variant_rna_fraction"], second["variant_rna_depth"]))
        self.assertIsNone(second["variant_rna_fraction"])

    def test_no_sequence_text_is_kept_in_the_case_or_in_its_record(self):
        opened = self.open_case()
        whole = json.dumps([opened, self.ledger_of(opened["local"]["key"])], default=str)
        self.assertNotIn("peptide_sequence", whole)
        self.assertNotIn("SIINFEKL", whole)
        for candidate in self.ledger_of(opened["local"]["key"])["ledger"]["candidates"]:
            self.assertIsInstance(candidate["epitope_length"], int)
            self.assertFalse([k for k in candidate if "epitope" in k and k != "epitope_length"])

    def test_a_record_that_no_longer_matches_its_digest_is_refused_rather_than_shown(self):
        key = self.open_case()["local"]["key"]
        path = self.dir / "memory" / "cases" / key / "r1.ledger.json"
        drifted = json.loads(path.read_text(encoding="utf-8"))
        drifted["candidates"][0]["predicted_affinity"] = 1.0
        path.write_text(json.dumps(drifted), encoding="utf-8")
        body = self.refused("GET", f"/api/vaccine-cases/{key}/ledger")
        self.assertIn("digest", body["error"])

    def test_a_case_opened_as_a_candidate_table_has_no_record_and_says_so(self):
        table = ("candidate_id,patient,specimen,mhc_allele,predicted_binding_nm\n"
                 "LB-1,LB-9,LB-9-T1,HLA-A*02:01,18\n")
        opened = self.ok("POST", "/api/vaccine-cases/studio-import",
                         {"files": [{"name": "candidates.csv", "text": table}]})
        held = self.ledger_of(opened["local"]["key"])
        self.assertIsNone(held["ledger"])
        self.assertIsNone(held["profile"])
        self.assertIn("candidate table", held["why"])

    def test_a_revision_that_is_not_in_the_workspace_is_refused(self):
        key = self.open_case()["local"]["key"]
        self.refused("GET", f"/api/vaccine-cases/{key}/ledger?rev=4")

    def test_the_record_survives_a_save_a_clear_and_a_reopen_byte_for_byte(self):
        key = self.open_case(title="Example review")["local"]["key"]
        before = copy.deepcopy(self.ledger_of(key))
        project = self.ok("POST", "/api/project/save")
        self.ok("POST", "/api/project/clear")
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])
        self.ok("POST", "/api/project/open", {"text": project["text"]})
        cases = self.ok("GET", "/api/vaccine-cases")["cases"]
        self.assertEqual(len(cases), 1)
        after = self.ledger_of(cases[0]["case_id"])
        self.assertEqual(after["ledger_sha256"], before["ledger_sha256"])
        self.assertEqual(json.dumps(after["ledger"], sort_keys=True, default=str),
                         json.dumps(before["ledger"], sort_keys=True, default=str))

    def test_a_record_that_describes_another_case_is_not_stored_against_this_one(self):
        """A project file is not trusted: its record has to describe the case it arrives with."""
        key = self.open_case()["local"]["key"]
        project = self.ok("POST", "/api/project/save")
        self.ok("POST", "/api/project/clear")
        tampered = json.loads(project["text"])
        for case in tampered["cases"]:
            for revision in case["revisions"]:
                if revision.get("ledger"):
                    revision["ledger"]["manifest"]["patient"] = "SOMEONE-ELSE"
        self.refused("POST", "/api/project/open", {"text": json.dumps(tampered)})
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [], key)


if __name__ == "__main__":
    unittest.main(verbosity=1)
