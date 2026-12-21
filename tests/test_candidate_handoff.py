"""The two entry paths, the review that waits, and the handoff to a laboratory's own generator.

    python tests/test_candidate_handoff.py

A researcher who has a candidate report opens a candidate review. A researcher who has only the
paired somatic VCF and the tumour RNA table opens a review of those, with no candidates and none
invented. What is checked here is the second path's continuation: the reviewed context Helios keeps
so the report can be added to it later, the coded job a laboratory's own generator can be pointed at,
the preflight that says whether a returned report belongs to this context, and the import that opens
the case without asking the manifest questions again while rechecking every one of their answers.

Also checked: that Helios still does not generate candidates, says exactly which requirements would
each have to be verified first, and never claims a run it did not do.

The files under `tests/fixtures/processed/` are the shipped synthetic example.
"""
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))

import candidate_handoff as handoff                                              # noqa: E402
import processed_intake as processed                                             # noqa: E402
from test_processed_path import PathCase, ROLES, manifest, shipped               # noqa: E402

TWO = [r for r in ("somatic_vcf", "rna_expression")]
RUN = {
    "tool": "pVACseq", "tool_version": "example-7.1.7",
    "reference_build": "GRCh38", "reference_sha256": "a" * 64,
    "annotation_release": "example-110", "predictor": "example-predictor",
    "predictor_version": "example-2.0", "alleles": ["HLA-A*02:01", "HLA-B*07:02"],
    "ran_offline": "yes", "approved_by": "Example laboratory committee",
}


class HandoffCase(PathCase):
    """One workspace, with the helpers for the path that starts without a candidate report."""

    def variants_and_rna(self, files=None):
        """Open the two-file path and return (answer, context)."""
        chosen = files or [f for f in shipped() if f["name"] != ROLES["epitope_predictions"]]
        answer = self.ok("POST", "/api/vaccine-cases/processed-import", {
            "files": chosen, "roles": {r: ROLES[r] for r in TWO}, "manifest": manifest()})
        return answer, answer.get("context")

    def report_file(self):
        return [f for f in shipped() if f["name"] == ROLES["epitope_predictions"]][0]

    def all_three(self):
        return shipped()


class TheTwoEntryPaths(HandoffCase):
    """Which path a researcher is on is said out loud, not discovered from what appears."""

    def test_both_paths_are_named_with_what_each_one_needs_and_opens(self):
        out = self.ok("GET", "/api/vaccine-cases/entry-paths")
        paths = {p["path"]: p for p in out["paths"]}
        self.assertEqual(set(paths), {"candidate_report", "variants_and_rna"})
        self.assertEqual(paths["candidate_report"]["needs"],
                         ["somatic_vcf", "rna_expression", "epitope_predictions"])
        self.assertEqual(paths["variants_and_rna"]["needs"], ["somatic_vcf", "rna_expression"])
        self.assertIn("no candidates", paths["variants_and_rna"]["opens"])
        # Every role a researcher may be asked for is named, in the profile's own words.
        self.assertEqual(set(out["roles"]), {"somatic_vcf", "rna_expression", "epitope_predictions"})

    def test_generation_is_unavailable_and_says_which_requirements_are_unverified(self):
        out = self.ok("GET", "/api/vaccine-cases/entry-paths")["generation"]
        self.assertIs(out["available"], False)
        self.assertEqual([r["verified"] for r in out["requirements"]], [False] * 5)
        named = " ".join(r["requirement"] for r in out["requirements"]).lower()
        for word in ("approved tool", "annotations", "versions", "authorization", "offline"):
            self.assertIn(word, named)
        # Every requirement says why it is not verified, rather than only that it is not.
        self.assertTrue(all(r["why_not"] for r in out["requirements"]))
        self.assertIn("does not generate candidate reports", out["reason"])

    def test_nothing_in_the_workspace_offers_to_run_a_generator(self):
        for path in ("/api/vaccine-cases/generate", "/api/vaccine-cases/run",
                     "/api/vaccine-cases/predict"):
            status, _body = self.k.handle("POST", path, {})
            self.assertEqual(status, 409)


class AReviewThatWaits(HandoffCase):
    """The two-file path leaves a reviewed context behind, so the report can join it later."""

    def test_the_two_file_path_opens_no_case_and_holds_the_confirmed_answers(self):
        answer, context = self.variants_and_rna()
        self.assertEqual(answer["review"]["review_kind"], "variants_and_rna")
        self.assertEqual(answer["review"]["candidates"], [])
        self.assertIs(answer["review"]["stored"], False)
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])
        # The context carries the answers and the fingerprints of the two files they were confirmed
        # against, and nothing else: no file contents, no candidates.
        self.assertEqual(context["manifest"]["patient"], "SYNTHETIC-017")
        self.assertEqual(set(context["file_sha256"]), {"somatic_vcf", "rna_expression"})
        self.assertEqual(context["missing_role"], "epitope_predictions")
        self.assertIn("all_epitopes", context["needed_export"])
        body = json.dumps(context)
        self.assertNotIn("##fileformat", body)
        self.assertNotIn("Median MT IC50", body)

    def test_the_context_is_listed_and_keyed_by_the_coded_specimen(self):
        _answer, context = self.variants_and_rna()
        listed = self.ok("GET", "/api/vaccine-cases/pending")["pending"]
        self.assertEqual([c["key"] for c in listed], [context["key"]])
        self.assertEqual(context["key"],
                         handoff.context_key("SYNTHETIC-017", "BX-02"))
        # Reviewing the same specimen again replaces its own context instead of piling up.
        self.variants_and_rna()
        self.assertEqual(len(self.ok("GET", "/api/vaccine-cases/pending")["pending"]), 1)

    def test_a_context_can_be_dropped_and_is_then_unknown(self):
        _answer, context = self.variants_and_rna()
        self.ok("POST", f"/api/vaccine-cases/pending/{context['key']}/remove", {})
        self.assertEqual(self.ok("GET", "/api/vaccine-cases/pending")["pending"], [])
        self.refused("POST", f"/api/vaccine-cases/pending/{context['key']}/preflight",
                     {"files": self.all_three()})

    def test_a_key_that_is_not_one_this_workspace_wrote_is_refused(self):
        self.refused("POST", "/api/vaccine-cases/pending/../../etc/job", {})
        self.refused("POST", "/api/vaccine-cases/pending/await-00/job", {})


class TheJobManifest(HandoffCase):
    """The coded job a laboratory's own generator can be pointed at."""

    def setUp(self):
        super().setUp()
        _answer, self.context = self.variants_and_rna()
        self.out = self.ok("POST", f"/api/vaccine-cases/pending/{self.context['key']}/job", {})
        self.job = self.out["job"]

    def test_it_carries_the_confirmed_build_alleles_units_and_input_fingerprints(self):
        self.assertEqual(self.job["format"], handoff.JOB)
        self.assertEqual(self.job["reference_build"], "GRCh38")
        self.assertEqual(self.job["alleles"], ["HLA-A*02:01", "HLA-B*07:02"])
        self.assertEqual(self.job["binding_units_expected"], "nM")
        self.assertEqual([i["role"] for i in self.job["inputs"]], ["somatic_vcf", "rna_expression"])
        self.assertEqual([i["sha256"] for i in self.job["inputs"]],
                         [self.context["file_sha256"][r] for r in ("somatic_vcf", "rna_expression")])
        self.assertEqual(self.out["sha256"],
                         __import__("hashlib").sha256(self.out["text"].encode("utf-8")).hexdigest())

    def test_it_asks_for_the_report_and_names_the_columns_the_profile_reads(self):
        self.assertEqual(self.job["wanted"]["role"], "epitope_predictions")
        self.assertEqual(self.job["wanted"]["columns_required"], list(processed.REQUIRED_COLUMNS))

    def test_it_asks_the_run_to_declare_itself_and_says_helios_ran_nothing(self):
        asked = [d["field"] for d in self.job["declare_with_the_output"]]
        self.assertEqual(asked, list(handoff.RUN_FIELDS))
        said = " ".join(self.job["helios_did_not"])
        self.assertIn("did not run this tool", said)
        self.assertIn("was sent anywhere", said)

    def test_it_carries_no_file_contents_and_no_path_on_this_machine(self):
        text = self.out["text"]
        self.assertNotIn("##fileformat", text)
        self.assertNotIn(str(self.dir), text)


class ThePreflight(HandoffCase):
    """Whether the files in hand belong to this reviewed context, before anything is opened."""

    def setUp(self):
        super().setUp()
        _answer, self.context = self.variants_and_rna()

    def check(self, files, **extra):
        return self.ok("POST", f"/api/vaccine-cases/pending/{self.context['key']}/preflight",
                       {"files": files, **extra})

    def failures(self, out):
        return " ".join(c["text"] for c in out["checks"] if not c["ok"])

    def test_the_same_two_files_and_the_report_are_ready_and_nothing_is_stored(self):
        out = self.check(self.all_three())
        self.assertIs(out["ready"], True, self.failures(out))
        self.assertEqual(set(out["roles"]), set(ROLES))
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])
        self.assertEqual(len(self.ok("GET", "/api/vaccine-cases/pending")["pending"]), 1)

    def test_a_changed_input_is_named_and_the_report_is_not_added_against_it(self):
        files = self.all_three()
        for f in files:
            if f["name"] == ROLES["somatic_vcf"]:
                f["text"] = f["text"].replace("##fileformat", "##edited\n##fileformat")
        out = self.check(files)
        self.assertIs(out["ready"], False)
        self.assertIs(out["files_ready"], False)
        self.assertIn("not the same file any more", self.failures(out))

    def test_a_wrong_run_record_is_not_reported_as_a_wrong_file(self):
        """A declaration is answered where it is asked, so it must not read as a file to choose again.

        The two are separate states: the files can be exactly the reviewed ones while the declared run
        does not hold together. The workspace keeps its one action available on `files_ready`, so a
        researcher corrects the declaration in place instead of starting the check over.
        """
        short = {k: v for k, v in RUN.items() if k != "approved_by"}
        out = self.check(self.all_three(), run=short)
        self.assertIs(out["ready"], False)
        self.assertIs(out["files_ready"], True, self.failures(out))
        self.assertIn("approved by", out["run_problem"])
        out = self.check(self.all_three(), run=dict(RUN, reference_build="GRCh37"))
        self.assertIs(out["ready"], False)
        self.assertIs(out["files_ready"], True)
        self.assertIn("GRCh37", self.failures(out))
        # And a file problem is still a file problem even when the run record is perfect.
        files = self.all_three()
        for f in files:
            if f["name"] == ROLES["rna_expression"]:
                f["text"] = f["text"] + "\n"
        out = self.check(files, run=dict(RUN))
        self.assertIs(out["files_ready"], False)

    def test_a_missing_report_says_which_export_is_wanted(self):
        two = [f for f in shipped() if f["name"] != ROLES["epitope_predictions"]]
        out = self.check(two)
        self.assertIs(out["ready"], False)
        self.assertIn("all_epitopes", self.failures(out))

    def test_a_report_naming_an_unconfirmed_allele_is_refused_by_name(self):
        files = self.all_three()
        for f in files:
            if f["name"] == ROLES["epitope_predictions"]:
                f["text"] = f["text"].replace("HLA-B*07:02", "HLA-C*07:02")
        out = self.check(files)
        self.assertIs(out["ready"], False)
        self.assertIn("HLA-C*07:02", self.failures(out))
        self.assertIn("does not add an allele", self.failures(out))

    def test_a_complete_run_record_is_read_and_an_incomplete_one_names_what_is_missing(self):
        out = self.check(self.all_three(), run=dict(RUN))
        self.assertIs(out["ready"], True, self.failures(out))
        self.assertEqual(out["run"]["tool"], "pVACseq")
        self.assertIn("did not run this tool", out["run"]["recorded_by_helios"])
        short = {k: v for k, v in RUN.items() if k not in ("annotation_release", "approved_by")}
        out = self.check(self.all_three(), run=short)
        self.assertIs(out["ready"], False)
        self.assertIn("annotation release", out["run_problem"])
        self.assertIn("approved by", out["run_problem"])
        self.assertIsNone(out["run"])

    def test_a_run_that_was_not_declared_offline_is_not_taken_as_offline(self):
        out = self.check(self.all_three(), run=dict(RUN, ran_offline="not sure"))
        self.assertIs(out["ready"], False)
        self.assertIn("ran offline", out["run_problem"])

    def test_a_run_on_another_build_or_with_unconfirmed_alleles_is_flagged(self):
        out = self.check(self.all_three(), run=dict(RUN, reference_build="GRCh37"))
        self.assertIs(out["ready"], False)
        self.assertIn("GRCh37", self.failures(out))
        out = self.check(self.all_three(), run=dict(RUN, reference_build="hg38"))
        self.assertIn("same assembly under different conventions", self.failures(out))
        out = self.check(self.all_three(), run=dict(RUN, alleles=["HLA-A*02:01", "HLA-C*07:02"]))
        self.assertIs(out["ready"], False)
        self.assertIn("HLA-C*07:02", self.failures(out))


class AddingTheReport(HandoffCase):
    """The report joins the context, and the case opens without the setup being repeated."""

    def setUp(self):
        super().setUp()
        _answer, self.context = self.variants_and_rna()

    def add(self, files=None, **extra):
        return self.ok("POST", f"/api/vaccine-cases/pending/{self.context['key']}/report",
                       {"files": files or self.all_three(), **extra})

    def test_the_case_opens_from_files_alone_with_no_manifest_in_the_request(self):
        opened = self.add()
        key = opened["local"]["key"]
        self.assertEqual(opened["from_context"], self.context["key"])
        self.assertIs(opened["run_declared"], False)
        self.assertTrue(opened["rows"])
        held = self.ok("GET", "/api/vaccine-cases")["cases"][0]
        self.assertEqual((held["patient"], held["specimen"]), ("SYNTHETIC-017", "BX-02"))
        # The same case the one-step path opens: the manifest answers were the confirmed ones.
        ledger = self.ok("GET", f"/api/vaccine-cases/{key}/ledger")["ledger"]
        self.assertEqual(ledger["manifest"], self.context["manifest"])
        self.assertEqual(set(ledger["file_sha256"]), set(ROLES))

    def test_the_ledger_records_the_context_the_checks_and_the_declared_run(self):
        opened = self.add(run=dict(RUN))
        self.assertIs(opened["run_declared"], True)
        ledger = self.ok("GET", f"/api/vaccine-cases/{opened['local']['key']}/ledger")["ledger"]
        came = ledger["from_context"]
        self.assertEqual(came["context"], self.context["key"])
        self.assertEqual(came["inputs_unchanged"], ["somatic_vcf", "rna_expression"])
        self.assertTrue(all(c["ok"] for c in came["checks"]))
        self.assertEqual(ledger["run"]["approved_by"], "Example laboratory committee")
        self.assertIn("did not run this tool", ledger["run"]["recorded_by_helios"])

    def test_a_case_opened_without_a_run_record_says_so_rather_than_implying_one(self):
        opened = self.add()
        ledger = self.ok("GET", f"/api/vaccine-cases/{opened['local']['key']}/ledger")["ledger"]
        self.assertIsNone(ledger["run"])

    def test_the_wait_is_over_so_the_context_goes(self):
        self.add()
        self.assertEqual(self.ok("GET", "/api/vaccine-cases/pending")["pending"], [])
        self.refused("POST", f"/api/vaccine-cases/pending/{self.context['key']}/report",
                     {"files": self.all_three()})

    def test_a_report_that_does_not_belong_to_this_context_opens_nothing(self):
        files = self.all_three()
        for f in files:
            if f["name"] == ROLES["rna_expression"]:
                f["text"] = f["text"].replace("42", "43")
        body = self.refused("POST", f"/api/vaccine-cases/pending/{self.context['key']}/report",
                            {"files": files})
        self.assertIn("not the same file any more", body["error"])
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])
        self.assertEqual(len(self.ok("GET", "/api/vaccine-cases/pending")["pending"]), 1)

    def test_a_readable_report_with_no_candidate_for_this_case_keeps_the_review(self):
        files = self.all_three()
        for f in files:
            if f["name"] == ROLES["epitope_predictions"]:
                head, *rows = f["text"].strip().split("\n")
                f["text"] = "\n".join([head] + [r.replace("\t710", "\t999") for r in rows]) + "\n"
        body = self.refused("POST", f"/api/vaccine-cases/pending/{self.context['key']}/report",
                            {"files": files})
        self.assertIn("no case was opened", body["error"])
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])
        self.assertEqual(len(self.ok("GET", "/api/vaccine-cases/pending")["pending"]), 1)

    def test_the_case_matches_the_one_the_single_step_path_opens(self):
        from_context = self.add()
        self.k.handle("POST", "/api/project/clear")
        direct = self.ok("POST", "/api/vaccine-cases/processed-import", {
            "files": self.all_three(), "roles": dict(ROLES), "manifest": manifest()})
        self.assertEqual(from_context["basis"], direct["basis"])
        self.assertEqual([r["id"] for r in from_context["rows"]], [r["id"] for r in direct["rows"]])


class AcrossASaveAndAReopen(HandoffCase):
    """A reviewed context survives the project file, because the answers in it were confirmed once."""

    def test_the_context_is_saved_reopened_and_still_accepts_its_report(self):
        _answer, context = self.variants_and_rna()
        saved = self.ok("POST", "/api/project/save")
        self.assertEqual(saved["pending"], 1)
        self.assertEqual(saved["cases"], 0)
        self.ok("POST", "/api/project/clear")
        self.assertEqual(self.ok("GET", "/api/vaccine-cases/pending")["pending"], [])
        reopened = self.ok("POST", "/api/project/open", {"text": saved["text"]})
        self.assertEqual([c["key"] for c in reopened["pending"]], [context["key"]])
        opened = self.ok("POST", f"/api/vaccine-cases/pending/{context['key']}/report",
                         {"files": self.all_three()})
        self.assertTrue(opened["rows"])

    def test_a_project_whose_context_no_longer_matches_its_own_records_is_refused(self):
        self.variants_and_rna()
        saved = self.ok("POST", "/api/project/save")
        self.ok("POST", "/api/project/clear")
        body = json.loads(saved["text"])
        body["pending"][0]["file_sha256"]["somatic_vcf"] = "not a digest"
        self.refused("POST", "/api/project/open", {"text": json.dumps(body)})
        self.assertEqual(self.ok("GET", "/api/vaccine-cases/pending")["pending"], [])
        body = json.loads(saved["text"])
        body["pending"][0]["manifest"]["hla"] = ["not an allele"]
        self.refused("POST", "/api/project/open", {"text": json.dumps(body)})
        body = json.loads(saved["text"])
        body["pending"][0]["specimen"] = "BX-99"
        body["pending"][0]["manifest"]["specimen"] = "BX-99"
        self.refused("POST", "/api/project/open", {"text": json.dumps(body)})

    def test_a_project_with_a_case_and_a_waiting_context_keeps_both(self):
        self.ok("POST", "/api/vaccine-cases/processed-import", {
            "files": self.all_three(), "roles": dict(ROLES), "manifest": manifest()})
        other = [dict(f, text=f["text"].replace("BX-02", "BX-03"))
                 for f in shipped() if f["name"] != ROLES["epitope_predictions"]]
        answer = self.ok("POST", "/api/vaccine-cases/processed-import", {
            "files": other, "roles": {r: ROLES[r] for r in TWO},
            "manifest": manifest(specimen="BX-03")})
        saved = self.ok("POST", "/api/project/save")
        self.assertEqual((saved["cases"], saved["pending"]), (1, 1))
        self.ok("POST", "/api/project/clear")
        reopened = self.ok("POST", "/api/project/open", {"text": saved["text"]})
        self.assertEqual(len(reopened["cases"]), 1)
        self.assertEqual([c["key"] for c in reopened["pending"]], [answer["context"]["key"]])


if __name__ == "__main__":
    unittest.main(verbosity=2)
