"""Where a case's data came from, and that the answer survives everything the workspace does to it.

    python tests/test_studio_origin.py

Helios keeps two kinds of records apart: a researcher's own, and the invented examples that demonstrate
the application. The two must never be mixed, and a case must never lose the answer to "which of the two
is this?" — not through a revision, not through saving and reopening a project, not in the Sample Map,
not in an export, and not when a case is removed.

The rule these tests hold the engine to is that a name proves nothing. A file called
SYNTHETIC-candidates.csv holding a laboratory's own codes is a researcher's file; a file called
candidates.csv holding example codes is an example. Origin is established by what the researcher
declared when they opened the files, and the example codes in a file only decide whether that
declaration is believable enough to open at all.

Every identifier here is invented for the test.
"""
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import sample_map as smap                                                        # noqa: E402
import studio_local                                                             # noqa: E402
from studio_local import Kernel                                                  # noqa: E402

HEAD = "candidate_id,patient,specimen,mhc_allele,predicted_binding_nm,tumor_expression,tumor_expression_units"
OWN = (("LB-0041", "HLA-A*02:01", "18", "42.0"),
       ("LB-0042", "HLA-B*07:02", "260", "8.5"),
       ("LB-0043", "HLA-A*01:01", "95", "0.4"))
# The example's shape: an example case code, and target codes that carry no marker of their own. This is
# how the shipped example and the intake kit's generated example both look.
EXAMPLE = (("SYN-0001", "HLA-A*02:01", "38", "41.5"),
           ("SYN-0002", "HLA-A*02:01", "120", "12.0"),
           ("SYN-0003", "HLA-B*07:02", "460", "3.2"))


def table(rows=OWN, patient="LB-2291", specimen="LB-2291-T1"):
    lines = [HEAD]
    for cid, allele, nm, expr in rows:
        lines.append(",".join([cid, patient, specimen, allele, nm, expr, "TPM"]))
    return "\n".join(lines) + "\n"


def own(name="candidates.csv", **kw):
    return [{"name": name, "text": table(**kw)}]


def example(name="candidates.csv"):
    return [{"name": name, "text": table(EXAMPLE, patient="SYNTHETIC-017", specimen="SYNTHETIC-017-BX02")}]


class OriginCase(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp(prefix="helios-origin-"))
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

    def opened(self, files, **extra):
        return self.ok("POST", "/api/vaccine-cases/studio-import", {"files": files, **extra})


class TheTwoPaths(OriginCase):
    """A researcher's own records, and an example opened on purpose."""

    def test_a_researchers_own_records_open_as_research_and_say_how_that_was_established(self):
        data = self.opened(own())
        self.assertEqual(data["view"]["meta"]["data_origin"], "research")
        self.assertFalse(data["view"]["meta"]["synthetic"])
        self.assertEqual(data["local"]["data_origin"], "research")
        self.assertIn("no example codes", data["local"]["origin_basis"])
        self.assertEqual(data["local"]["data_label"], smap.DATA_LABELS[smap.RESEARCH])

    def test_the_ordinary_import_of_an_example_is_refused_and_points_at_the_example_mode(self):
        """The defect this fixes: the example used to open as if it were a researcher's own records."""
        body = self.refused("POST", "/api/vaccine-cases/studio-import", {"files": example()})
        self.assertIn("example", body["error"].lower())
        self.assertEqual(body.get("open_as"), "synthetic")
        self.assertIn("SYNTHETIC-017", [m["code"] for m in body["example_codes"]])
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [], "nothing was opened")

    def test_the_same_example_opens_in_the_example_mode_and_carries_the_evidence_of_it(self):
        data = self.opened(example(), origin="synthetic")
        meta = data["view"]["meta"]
        self.assertEqual(meta["data_origin"], "synthetic")
        self.assertIs(meta["synthetic"], True)
        self.assertEqual(data["local"]["data_origin"], "synthetic")
        self.assertIn("SYNTHETIC-017", data["local"]["origin_basis"])
        self.assertEqual(data["local"]["data_label"], "Synthetic IDs")
        self.assertEqual(data["local"]["data"], smap.SYNTHETIC)
        listed = self.ok("GET", "/api/vaccine-cases")["cases"][0]
        self.assertEqual(listed["data_origin"], "synthetic")
        self.assertIs(listed["synthetic"], True)

    def test_the_old_import_form_flag_still_opens_an_example(self):
        """The desktop form's "synthetic" checkbox means the same thing as the explicit mode."""
        data = self.opened(example(), synthetic=True)
        self.assertEqual(data["view"]["meta"]["data_origin"], "synthetic")

    def test_an_unknown_origin_cannot_be_claimed_through_a_request(self):
        for claimed in ("unknown", "", "demo", True, 1):
            body = self.refused("POST", "/api/vaccine-cases/studio-import",
                                {"files": own(), "origin": claimed})
            self.assertIn("origin", body["error"].lower())


class NamesProveNothing(OriginCase):
    """A file name, and a target code, are not evidence of where data came from."""

    def test_a_researchers_file_named_like_the_example_still_opens_as_research(self):
        data = self.opened(own(name="SYNTHETIC-candidates.csv"))
        self.assertEqual(data["view"]["meta"]["data_origin"], "research")
        self.assertFalse(data["view"]["meta"]["synthetic"])

    def test_a_renamed_example_is_refused_on_the_ordinary_path_just_the_same(self):
        body = self.refused("POST", "/api/vaccine-cases/studio-import",
                            {"files": example(name="our-targets-2026.csv")})
        self.assertEqual(body.get("open_as"), "synthetic")
        self.assertIn("SYNTHETIC-017", [m["code"] for m in body["example_codes"]])

    def test_a_renamed_example_opens_in_the_example_mode_under_its_new_name(self):
        data = self.opened(example(name="our-targets-2026.csv"), origin="synthetic")
        self.assertEqual(data["view"]["meta"]["data_origin"], "synthetic")
        self.assertIn("SYNTHETIC-017", data["local"]["origin_basis"])

    def test_an_example_target_code_is_enough_to_stop_the_ordinary_path(self):
        rows = (("SYNTHETIC-T1", "HLA-A*02:01", "18", "42.0"),) + OWN[1:]
        body = self.refused("POST", "/api/vaccine-cases/studio-import",
                            {"files": [{"name": "candidates.csv", "text": table(rows)}]})
        self.assertIn("SYNTHETIC-T1", [m["code"] for m in body["example_codes"]])

    def test_the_preview_says_which_codes_carry_the_example_marker_before_anything_opens(self):
        preview = self.ok("POST", "/api/vaccine-cases/inspect", {"files": example()})
        codes = [m["code"] for m in preview["example_codes"]]
        self.assertEqual(sorted(codes), ["SYNTHETIC-017", "SYNTHETIC-017-BX02"])
        self.assertEqual(self.ok("POST", "/api/vaccine-cases/inspect", {"files": own()})["example_codes"], [])


class RevisionsCannotMix(OriginCase):
    def test_a_research_case_refuses_a_revision_opened_as_an_example(self):
        key = self.opened(own())["local"]["key"]
        rows = OWN[:2] + (("LB-0044", "HLA-B*44:02", "41", "17.2"),)
        body = self.refused("POST", "/api/vaccine-cases/studio-import",
                            {"files": [{"name": "candidates.csv", "text": table(rows)}],
                             "revise": key, "origin": "synthetic"})
        self.assertIn("own research records", body["error"])
        self.assertEqual(len(self.ok("GET", "/api/vaccine-cases/" + key + "/studio")
                             ["local"]["revisions"]), 1, "the earlier revision is untouched")

    def test_an_example_case_refuses_a_revision_claimed_as_research(self):
        """The same files, the same codes, declared the other way round: still refused."""
        key = self.opened(example(), origin="synthetic")["local"]["key"]
        rows = EXAMPLE[:2] + (("SYN-0004", "HLA-B*07:02", "610", "3.2"),)
        body = self.refused("POST", "/api/vaccine-cases/studio-import",
                            {"files": [{"name": "candidates.csv",
                                        "text": table(rows, patient="SYNTHETIC-017",
                                                      specimen="SYNTHETIC-017-BX02")}],
                             "revise": key, "origin": "research"})
        self.assertIn("example codes", body["error"])
        self.assertEqual(len(self.ok("GET", "/api/vaccine-cases/" + key + "/studio")
                             ["local"]["revisions"]), 1, "the example is untouched")

    def test_a_case_of_the_other_kind_is_not_even_matched_to_this_one(self):
        """Different codes are refused before origin is reached: a revision is of one case only."""
        key = self.opened(example(), origin="synthetic")["local"]["key"]
        body = self.refused("POST", "/api/vaccine-cases/studio-import",
                            {"files": own(), "revise": key})
        self.assertIn("same codes", body["error"])

    def test_a_corrected_example_is_accepted_as_a_revision_in_the_example_mode(self):
        key = self.opened(example(), origin="synthetic")["local"]["key"]
        rows = EXAMPLE[:2] + (("SYN-0004", "HLA-B*07:02", "610", "3.2"),)
        data = self.opened([{"name": "candidates.csv",
                             "text": table(rows, patient="SYNTHETIC-017", specimen="SYNTHETIC-017-BX02")}],
                           revise=key, origin="synthetic")
        self.assertEqual(len(data["local"]["revisions"]), 2)
        self.assertEqual(data["view"]["meta"]["data_origin"], "synthetic")


class ProvenanceSurvives(OriginCase):
    def both(self):
        research = self.opened(own())["local"]["key"]
        synthetic = self.opened(example(), origin="synthetic")["local"]["key"]
        return research, synthetic

    def test_saving_and_reopening_a_project_keeps_each_case_on_its_own_side(self):
        research, synthetic = self.both()
        saved = self.ok("POST", "/api/project/save")
        self.assertIn('"origin": "research"', saved["text"])
        self.assertIn('"origin": "synthetic"', saved["text"])
        self.ok("POST", "/api/project/clear")
        self.ok("POST", "/api/project/open", {"text": saved["text"]})
        got = {c["case_id"]: c["data_origin"] for c in self.ok("GET", "/api/vaccine-cases")["cases"]}
        self.assertEqual(got, {research: "research", synthetic: "synthetic"})
        self.assertEqual(self.ok("GET", f"/api/vaccine-cases/{synthetic}/studio")["view"]["meta"]["data_origin"],
                         "synthetic")

    def test_a_project_saved_before_origins_were_recorded_reopens_as_unknown(self):
        """Older project files say nothing about where their records came from, and that is not research."""
        self.opened(own())
        saved = json.loads(self.ok("POST", "/api/project/save")["text"])
        for case in saved["cases"]:
            case.pop("origin", None)
            case.pop("origin_basis", None)
        self.ok("POST", "/api/project/clear")
        self.ok("POST", "/api/project/open", {"text": json.dumps(saved)})
        listed = self.ok("GET", "/api/vaccine-cases")["cases"][0]
        self.assertEqual(listed["data_origin"], "unknown")
        self.assertFalse(listed["synthetic"], "unknown provenance is not an example either")
        data = self.ok("GET", f"/api/vaccine-cases/{listed['case_id']}/studio")
        self.assertEqual(data["view"]["meta"]["data_origin"], "unknown")
        self.assertIn("before", data["local"]["origin_basis"])

    def test_an_unknown_origin_case_is_not_offered_to_the_research_sample_map(self):
        self.opened(own())
        saved = json.loads(self.ok("POST", "/api/project/save")["text"])
        for case in saved["cases"]:
            case.pop("origin", None)
        self.ok("POST", "/api/project/clear")
        self.ok("POST", "/api/project/open", {"text": json.dumps(saved)})
        self.assertEqual(self.ok("GET", "/api/sample-map")["linkable_cases"], [],
                         "a case of unknown provenance is never offered as the researcher's own records")

    def test_a_researchers_own_case_is_offered_and_an_example_is_not(self):
        research, _ = self.both()
        offered = [c["case_id"] for c in self.ok("GET", "/api/sample-map")["linkable_cases"]]
        self.assertEqual(offered, [research])

    def test_removing_a_case_says_what_was_removed(self):
        _, synthetic = self.both()
        gone = self.ok("POST", f"/api/vaccine-cases/{synthetic}/remove", {})
        self.assertEqual(gone["removed"], synthetic)
        self.assertEqual(gone["data_origin"], "synthetic")

    def test_a_removed_example_does_not_leave_its_origin_behind_for_the_next_case(self):
        """Keys are reused. The case that takes a key takes its own origin with it, not the old one."""
        synthetic = self.opened(example(), origin="synthetic")["local"]["key"]
        self.ok("POST", f"/api/vaccine-cases/{synthetic}/remove", {})
        again = self.opened(own())
        self.assertEqual(again["local"]["data_origin"], "research")
        self.assertFalse(again["view"]["meta"]["synthetic"])

    def test_the_what_changed_export_names_the_origin(self):
        key = self.opened(example(), origin="synthetic")["local"]["key"]
        rows = EXAMPLE[:2] + (("SYN-0004", "HLA-B*07:02", "610", "3.2"),)
        self.opened([{"name": "candidates.csv",
                      "text": table(rows, patient="SYNTHETIC-017", specimen="SYNTHETIC-017-BX02")}],
                    revise=key, origin="synthetic")
        out = self.ok("POST", f"/api/vaccine-cases/{key}/export", {"format": "changes"})
        self.assertIn("synthetic", out["filename"])


class ExamplesAreNotContributions(unittest.TestCase):
    """Nothing opened as an example can be offered as a contribution of research data."""

    def test_the_hosted_check_refuses_an_example_in_a_real_data_workspace(self):
        sys.path.insert(0, str(ROOT))
        from hosted import config as hosted_config
        from hosted import intake as hosted_intake
        settings = hosted_config.Settings()
        payload = {"files": [{"name": "candidates.csv",
                              "text": table(EXAMPLE, patient="SYNTHETIC-017",
                                            specimen="SYNTHETIC-017-BX02")}]}
        with self.assertRaises(hosted_intake.IntakeRefused) as caught:
            hosted_intake.check(payload, settings, synthetic_only=False)
        self.assertIn("example", str(caught.exception).lower())

    def test_the_hosted_check_refuses_a_declared_example_even_with_ordinary_codes(self):
        sys.path.insert(0, str(ROOT))
        from hosted import config as hosted_config
        from hosted import intake as hosted_intake
        payload = {"synthetic": True, "files": [{"name": "candidates.csv", "text": table()}]}
        with self.assertRaises(hosted_intake.IntakeRefused):
            hosted_intake.check(payload, hosted_config.Settings(), synthetic_only=False)

    def test_the_hosted_check_still_accepts_an_example_in_the_synthetic_workspace(self):
        sys.path.insert(0, str(ROOT))
        from hosted import config as hosted_config
        from hosted import intake as hosted_intake
        settings = hosted_config.Settings()
        payload = {"synthetic": True,
                   "files": [{"name": "candidates.csv",
                              "text": table((("SYNTHETIC-T1", "HLA-A*02:01", "18", "42.0"),),
                                            patient="SYNTHETIC-017", specimen="SYNTHETIC-017-BX02")}]}
        clean, n = hosted_intake.check(payload, settings, synthetic_only=True)
        self.assertEqual((clean["synthetic"], clean["data_origin"], n), (True, "synthetic", 1))


class TheDesktopImporterAgrees(unittest.TestCase):
    """The same rule in the importer the desktop product uses, not only in the workspace around it."""

    def setUp(self):
        self.dir = Path(tempfile.mkdtemp(prefix="helios-origin-desk-"))
        self.addCleanup(shutil.rmtree, self.dir, ignore_errors=True)

    def store(self):
        import vaccine_case as vc
        return vc.VaccineCaseStore(self.dir / "cases")

    def test_the_importer_refuses_an_example_that_was_not_declared_as_one(self):
        import qhl_studio as studio
        with self.assertRaises(studio.CaseError) as caught:
            studio.ingest(self.store(), {"files": [{"name": "candidates.csv",
                                                    "text": table(EXAMPLE, patient="SYNTHETIC-017",
                                                                  specimen="SYNTHETIC-017-BX02")}]})
        self.assertIn("example", str(caught.exception).lower())

    def test_the_importer_records_the_declared_origin_in_the_case_itself(self):
        import qhl_studio as studio
        result = studio.ingest(self.store(), {"files": [{"name": "candidates.csv", "text": table()}],
                                              "data_origin": "research"})
        self.assertEqual(result["view"]["meta"]["data_origin"], "research")


if __name__ == "__main__":
    unittest.main(verbosity=1)
