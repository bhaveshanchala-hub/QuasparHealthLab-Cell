"""The browser-local workspace engine: reading a researcher's own files, keeping revisions apart,
answering "What changed?", the project file, and the Sample Map policy for research records.

    python tests/test_studio_local.py [--seed N]

Every case here is invented for the test. The files use ordinary-looking coded identifiers with no
SYNTHETIC prefix, because that is what a researcher's own table looks like. The randomised section
generates whole datasets from a seed and checks the engine against a rule written out again here from
the generated truth, so no expected answer in this file was copied from the engine's own output.
"""
import argparse
import hashlib
import json
import random
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import sample_map as smap                                                        # noqa: E402
import studio_bundle                                                             # noqa: E402
import studio_intake as intake                                                   # noqa: E402
from studio_local import Kernel                                                  # noqa: E402

SEED = 20261220

# One registry, written the way a laboratory might write it: its own codes, its own column order.
HEAD = ("candidate_id,patient,specimen,mhc_allele,predicted_binding_nm,tumor_expression,"
        "tumor_expression_units,gene_expressed,displayed,hla_class,assay,peptide_ifn_gamma,"
        "t_cell_source,peptide_assay")
ROWS = (
    # id,        allele,     nM,    expr,  rna,  shown, class,  assay,            ifn,          source,  protocol
    ("LB-0041", "HLA-A*02:01", "18", "42.0", "yes", "yes", "I", "mass spectrometry", "positive", "tumor_infiltrating", "IFN-gamma ELISpot"),
    ("LB-0042", "HLA-B*07:02", "260", "8.5", "yes", "no", "I", "mass spectrometry", "", "", ""),
    ("LB-0043", "HLA-A*01:01", "95", "0.4", "no", "", "", "", "negative", "tumor_infiltrating", "IFN-gamma ELISpot"),
    ("LB-0044", "HLA-B*44:02", "41", "17.2", "yes", "yes", "II", "mass spectrometry", "", "", ""),
)


def registry(rows=ROWS, patient="LB-2291", specimen="LB-2291-T1", head=HEAD):
    lines = [head]
    for cid, allele, nm, expr, rna, shown, hla, assay, ifn, source, protocol in rows:
        lines.append(",".join([cid, patient, specimen, allele, nm, expr, "TPM", rna, shown,
                               hla, assay, ifn, source, protocol]))
    return "\n".join(lines) + "\n"


def file(text, name="candidates.csv"):
    return {"name": name, "text": text}


def rows_of(text):
    """The registry's data lines, so a test can reorder or edit them without rebuilding the table."""
    head, *body = text.strip().split("\n")
    return head, body


class KernelCase(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp(prefix="helios-local-"))
        self.addCleanup(shutil.rmtree, self.dir, ignore_errors=True)
        self.k = Kernel(self.dir / "memory")

    def ok(self, method, path, payload=None):
        status, body = self.k.handle(method, path, payload)
        self.assertEqual(status, 200, json.dumps(body, default=str)[:400])
        return body

    def refused(self, method, path, payload=None):
        status, body = self.k.handle(method, path, payload)
        self.assertEqual(status, 409, json.dumps(body, default=str)[:400])
        return body

    def opened(self, text=None, **extra):
        return self.ok("POST", "/api/vaccine-cases/studio-import",
                       {"files": [file(text if text is not None else registry())], **extra})


class IntakeTests(KernelCase):
    """What the researcher is told before anything is opened."""

    def test_the_templates_describe_the_fields_and_carry_a_blank_and_an_example(self):
        t = self.ok("GET", "/api/vaccine-cases/templates")
        self.assertTrue(t["blank"]["filename"].endswith(".csv"))
        self.assertEqual(len(t["blank"]["text"].strip().split("\n")), 1, "the blank table has headers only")
        self.assertIn("candidate_id", t["blank"]["text"])
        self.assertGreater(len(t["example"]["text"].strip().split("\n")), 2, "the example has rows")
        self.assertTrue(t["example"]["notes"])
        for field in t["fields"]:
            self.assertTrue(field["meaning"], field["field"])
            self.assertIn("required", field)
        self.assertEqual({tab["kind"] for tab in t["tables"]},
                         {"candidates", "features", "rna", "display", "tcell"})
        self.assertIn("CSV", t["supported"])
        self.assertIn("Raw sequencing", t["not_supported"])

    def test_an_example_template_is_never_mistaken_for_a_researchers_own_records(self):
        """Downloading the example and opening it is allowed, but it is not labelled as research."""
        t = self.ok("GET", "/api/vaccine-cases/templates")
        preview = self.ok("POST", "/api/vaccine-cases/inspect",
                          {"files": [file(t["example"]["text"], t["example"]["filename"])]})
        self.assertTrue(preview["ok"], json.dumps(preview["issues"])[:300])
        self.assertNotIn("SYNTHETIC", json.dumps(preview["case"]), "the example does not claim to be the demo")

    def test_a_researchers_own_identifiers_are_accepted_without_a_prefix(self):
        preview = self.ok("POST", "/api/vaccine-cases/inspect", {"files": [file(registry())]})
        self.assertTrue(preview["ok"], json.dumps(preview["issues"])[:300])
        self.assertEqual(preview["case"], {"patient": ["LB-2291"], "specimen": ["LB-2291-T1"]})
        self.assertEqual(preview["files"][0]["rows"], 4)
        self.assertEqual(preview["files"][0]["kind"], "candidates")
        self.assertFalse(preview["needs_confirmation"])

    def test_familiar_column_names_are_recognised_and_ambiguous_ones_are_asked_about(self):
        """A laboratory writes "peptide" or "HLA"; the engine proposes a field and waits to be told."""
        head = HEAD.replace("candidate_id", "peptide_id").replace("mhc_allele", "HLA Allele")
        preview = self.ok("POST", "/api/vaccine-cases/inspect", {"files": [file(registry(head=head))]})
        chosen = {c["header"]: c["field"] for c in preview["files"][0]["columns"]}
        self.assertEqual(chosen["peptide_id"], "candidate_id")
        self.assertEqual(chosen["HLA Allele"], "mhc_allele")

    def test_a_column_it_does_not_know_is_named_and_left_out_until_the_researcher_decides(self):
        text = registry(head=HEAD + ",lab_notes", rows=tuple(r for r in ROWS))
        text = "\n".join(line + (",free text" if i else "") for i, line in enumerate(text.strip().split("\n")))
        preview = self.ok("POST", "/api/vaccine-cases/inspect", {"files": [file(text + "\n")]})
        unknown = [c for c in preview["files"][0]["columns"] if c["header"] == "lab_notes"]
        self.assertEqual(len(unknown), 1)
        self.assertEqual(unknown[0]["status"], "unknown")
        self.assertIsNone(unknown[0]["field"], "nothing is guessed for it")
        self.assertIn("candidate_id", unknown[0]["choices"], "the researcher is offered the fields")
        self.assertTrue(preview["needs_confirmation"], "the import waits to be told what the column is")
        self.assertFalse(preview["ok"])

    def test_each_problem_names_the_file_the_row_and_the_field(self):
        broken = list(ROWS)
        broken[1] = ("LB-0041",) + broken[1][1:]                             # a duplicate identifier
        broken[2] = broken[2][:2] + ("not-a-number",) + broken[2][3:]         # a binding value that is text
        broken[3] = broken[3][:5] + ("maybe",) + broken[3][6:]                # a yes/no field that is neither
        preview = self.ok("POST", "/api/vaccine-cases/inspect", {"files": [file(registry(tuple(broken)))]})
        self.assertFalse(preview["ok"])
        errors = [i for i in preview["issues"] if i["level"] == "error"]
        self.assertTrue(errors)
        for issue in errors:
            self.assertEqual(issue["file"], "candidates.csv")
            self.assertIsInstance(issue["row"], int)
            self.assertGreaterEqual(issue["row"], 2, "row 1 is the header")
        fields = {i["field"] for i in errors}
        self.assertTrue({"candidate_id", "predicted_binding_nm", "displayed"} & fields, fields)

    def test_two_specimens_in_one_registry_are_refused_with_both_codes_named(self):
        text, body = rows_of(registry())
        body[-1] = body[-1].replace("LB-2291-T1", "LB-2291-T2")
        preview = self.ok("POST", "/api/vaccine-cases/inspect", {"files": [file(text + "\n" + "\n".join(body))]})
        self.assertFalse(preview["ok"])
        self.assertIn("LB-2291-T2", json.dumps(preview["issues"]))

    def test_a_registry_covering_several_specimens_is_explained_once_not_row_by_row(self):
        """The same target under four specimens is a different shape of table, not four duplicate rows."""
        head, body = rows_of(registry())
        many = [line.replace("LB-2291-T1", f"LB-2291-T{1 + i // len(body)}") for i in range(len(body) * 4)
                for line in [body[i % len(body)]]]
        preview = self.ok("POST", "/api/vaccine-cases/inspect", {"files": [file(head + "\n" + "\n".join(many))]})
        self.assertFalse(preview["ok"])
        errors = [i for i in preview["issues"] if i["level"] == "error"]
        self.assertEqual(len(errors), 1, errors)
        self.assertIn("4 specimens", errors[0]["message"])
        self.assertIn("Sample Map", errors[0]["message"])
        for code in ("LB-2291-T1", "LB-2291-T4"):
            self.assertIn(code, errors[0]["message"])
        self.assertNotIn("appears twice", json.dumps(preview["issues"]))
        self.assertEqual(preview["case"]["patient"], ["LB-2291"], "the case code was still read")

    def test_an_unsupported_file_is_explained_rather_than_half_read(self):
        for name, text in (("reads.fastq", "@SEQ1\nACGT\n+\n!!!!\n"),
                           ("results.xlsx", "PK\x03\x04 binary"),
                           ("notes.txt", "The patient was seen on Tuesday.")):
            with self.subTest(name=name):
                preview = self.ok("POST", "/api/vaccine-cases/inspect", {"files": [file(text, name)]})
                self.assertFalse(preview["ok"])
                self.assertIsNone(preview["files"][0]["kind"])
                said = json.dumps(preview["issues"])
                self.assertIn(name, said)
                self.assertNotIn("ACGT", said, "no part of the file is echoed back")

    def test_an_empty_table_and_a_header_without_rows_are_both_refused(self):
        for text in ("", "\n", HEAD + "\n"):
            with self.subTest(text=repr(text)[:20]):
                preview = self.ok("POST", "/api/vaccine-cases/inspect", {"files": [file(text)]})
                self.assertFalse(preview["ok"])

    def test_the_same_records_as_json_open_as_the_same_rows(self):
        head, body = rows_of(registry())
        names = head.split(",")
        records = [dict(zip(names, line.split(","))) for line in body]
        as_csv = self.opened()
        self.k.reset()
        as_json = self.ok("POST", "/api/vaccine-cases/studio-import",
                          {"files": [file(json.dumps(records), "candidates.json")]})
        self.assertEqual(sorted(r["id"] for r in as_csv["rows"]),
                         sorted(r["id"] for r in as_json["rows"]))
        self.assertEqual(as_csv["view"]["meta"]["case_id"], as_json["view"]["meta"]["case_id"])
        self.assertEqual([r["evidence"]["counts"] for r in as_csv["rows"]],
                         [r["evidence"]["counts"] for r in as_json["rows"]])
        self.assertNotEqual(as_csv["basis"], as_json["basis"], "the files differ, so their record differs")

    def test_a_registry_alone_and_a_registry_with_separate_tables_reach_the_same_evidence(self):
        """The optional tables carry the same measurements out of the registry into files of their own."""
        plain = registry(rows=tuple(r[:4] + ("", "", "", "", "", "", "") for r in ROWS))
        rna = "candidate_id,patient,specimen,gene_expressed\n" + "".join(
            f"{r[0]},LB-2291,LB-2291-T1,{r[4]}\n" for r in ROWS if r[4])
        display = "candidate_id,patient,specimen,displayed,hla_class,assay\n" + "".join(
            f"{r[0]},LB-2291,LB-2291-T1,{r[5]},{r[6]},{r[7]}\n" for r in ROWS if r[5])
        tcell = ("candidate_id,patient,specimen,peptide_ifn_gamma,t_cell_source,peptide_assay\n" + "".join(
            f"{r[0]},LB-2291,LB-2291-T1,{r[8]},{r[9]},{r[10]}\n" for r in ROWS if r[8]))
        together = self.opened()
        counts = {r["id"]: r["evidence"]["counts"] for r in together["rows"]}
        self.k.reset()
        apart = self.ok("POST", "/api/vaccine-cases/studio-import", {"files": [
            file(plain), file(rna, "rna.csv"), file(display, "display.csv"), file(tcell, "tcell.csv")]})
        self.assertEqual({r["id"]: r["evidence"]["counts"] for r in apart["rows"]}, counts)
        self.assertEqual(len(apart["local"]["revisions"][0]["files"]), 4)


class CaseTests(KernelCase):
    """One case is one coded case and specimen. Opening files never disturbs what is already open."""

    def test_opening_a_file_shows_the_rows_that_are_in_it(self):
        data = self.opened()
        self.assertEqual(sorted(r["id"] for r in data["rows"]), sorted(r[0] for r in ROWS))
        self.assertEqual(data["local"]["revision"], 1)
        self.assertTrue(data["local"]["latest"])
        self.assertEqual(data["local"]["data"], smap.RESEARCH)
        self.assertEqual(data["local"]["data_label"], smap.DATA_LABELS[smap.RESEARCH])
        first = next(r for r in data["rows"] if r["id"] == "LB-0041")
        self.assertEqual(first["allele"], "HLA-A*02:01")
        self.assertEqual(first["binding_nm"], 18.0)
        self.assertEqual(first["expression_units"], "TPM")

    def test_every_value_can_be_traced_to_the_file_and_row_it_came_from(self):
        data = self.opened()
        where = data["local"]["where"]
        spot = where["LB-0041"]["displayed"]
        self.assertEqual(spot["file"], "candidates.csv")
        self.assertEqual(spot["row"], 2, "the first record is the line after the header")
        self.assertEqual(spot["column"], "displayed")

    def test_a_stated_t_cell_source_reaches_the_evidence_and_an_unstated_one_stays_unresolved(self):
        """Where the T cells came from decides whether a response belongs to this specimen. A file that
        states tumour-infiltrating lymphocytes must be read as such; one that leaves the column empty
        stays unresolved, and blood-derived T cells are a result about the patient, not the specimen."""
        for source, expected in (("tumor_infiltrating", "yes"), ("peripheral_blood", "pooled"),
                                 ("not_stated", "unsourced"), ("", "unsourced")):
            with self.subTest(source=source):
                self.k.reset()
                rows = (("LB-0041", "HLA-A*02:01", "18", "42.0", "yes", "yes", "I", "mass spectrometry",
                         "positive", source, "IFN-gamma ELISpot" if source else ""),)
                data = self.opened(registry(rows))
                cell = next(c for state in data["rows"][0]["evidence"]["by_state"].values()
                            for c in state if c["key"] == "recognized_before")
                self.assertEqual(cell["t_cell_source"] or "", source,
                                 "the source the file states is the source the evidence carries")
                specimen = data["view"]["meta"]["specimen"] if "specimen" in data["view"]["meta"] \
                    else "LB-2291-T1"
                self.assertEqual(smap._case_state(cell, specimen, 2), expected)

    def test_a_refused_import_leaves_the_workspace_exactly_as_it_was(self):
        before = self.opened()
        state = self.ok("GET", "/api/vaccine-cases")
        self.refused("POST", "/api/vaccine-cases/studio-import",
                     {"files": [file("candidate_id\nbroken-without-a-case\n")]})
        self.assertEqual(self.ok("GET", "/api/vaccine-cases"), state)
        after = self.ok("GET", f"/api/vaccine-cases/{before['local']['key']}/studio")
        self.assertEqual([r["id"] for r in after["rows"]], [r["id"] for r in before["rows"]])
        self.assertEqual(after["basis"], before["basis"])

    def test_the_same_case_cannot_be_opened_twice_and_the_message_says_how_to_revise(self):
        self.opened()
        said = self.refused("POST", "/api/vaccine-cases/studio-import", {"files": [file(registry())]})
        self.assertIn("already open", said["error"])
        self.assertIn("Add revised data", said["error"])

    def test_identical_files_are_not_accepted_as_a_second_revision(self):
        key = self.opened()["local"]["key"]
        said = self.refused("POST", "/api/vaccine-cases/studio-import",
                            {"files": [file(registry())], "revise": key})
        self.assertIn("identical", said["error"])

    def test_a_revision_has_to_carry_the_same_case_and_specimen_codes(self):
        key = self.opened()["local"]["key"]
        other = registry(patient="LB-2292", specimen="LB-2292-T1")
        said = self.refused("POST", "/api/vaccine-cases/studio-import",
                            {"files": [file(other)], "revise": key})
        self.assertIn("LB-2292", said["error"])
        self.assertIn("LB-2291", said["error"])

    def test_an_unrelated_case_with_the_same_candidate_codes_carries_nothing_over(self):
        """Two laboratories number their candidates from one. Nothing may travel between the cases."""
        first = self.opened()
        changed = tuple(r[:4] + ("no", "no", "", "", "negative", r[9] or "tumor_infiltrating",
                                 r[10] or "IFN-gamma ELISpot") for r in ROWS)
        second = self.opened(registry(changed, patient="LB-2292", specimen="LB-2292-T1"))
        self.assertNotEqual(second["local"]["key"], first["local"]["key"])
        self.assertEqual(sorted(r["id"] for r in second["rows"]),
                         sorted(r["id"] for r in first["rows"]))
        for row in second["rows"]:
            states = row["evidence"]["by_state"]
            self.assertFalse([m for m in states.get("measured", []) if m["call"] == "positive"],
                             "no positive record from the other case appears here")
        again = self.ok("GET", f"/api/vaccine-cases/{first['local']['key']}/studio")
        self.assertEqual(again["basis"], first["basis"], "the first case is untouched")

    def test_an_earlier_revision_stays_readable_after_a_later_one_is_opened(self):
        key = self.opened()["local"]["key"]
        head, body = rows_of(registry())
        body[0] = body[0].replace(",yes,yes,I,", ",yes,no,I,")                 # one display call corrected
        self.ok("POST", "/api/vaccine-cases/studio-import",
                {"files": [file(head + "\n" + "\n".join(body) + "\n")], "revise": key})
        first = self.ok("GET", f"/api/vaccine-cases/{key}/studio?rev=1")
        second = self.ok("GET", f"/api/vaccine-cases/{key}/studio?rev=2")
        self.assertEqual(first["local"]["revision"], 1)
        self.assertFalse(first["local"]["latest"])
        self.assertTrue(second["local"]["latest"])
        self.assertNotEqual(first["basis"], second["basis"])
        self.assertEqual(len(second["local"]["revisions"]), 2)

    def test_a_case_can_be_removed_and_leaves_nothing_behind(self):
        key = self.opened()["local"]["key"]
        self.ok("POST", f"/api/vaccine-cases/{key}/remove", {})
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])
        self.assertIn("not in this workspace",
                      self.refused("GET", f"/api/vaccine-cases/{key}/studio")["error"])


class ChangeTests(KernelCase):
    """What changed? holds the selection still and compares two revisions of the evidence."""

    def setUp(self):
        super().setUp()
        self.key = self.opened()["local"]["key"]

    def revise(self, body):
        head, _ = rows_of(registry())
        return self.ok("POST", "/api/vaccine-cases/studio-import",
                       {"files": [file(head + "\n" + "\n".join(body) + "\n")], "revise": self.key})

    def changes(self, ids=("LB-0041", "LB-0042", "LB-0043"), a=1, b=2):
        return self.ok("POST", f"/api/vaccine-cases/{self.key}/changes",
                       {"ids": list(ids), "from": a, "to": b})

    def test_the_same_records_in_a_different_order_are_not_a_scientific_change(self):
        head, body = rows_of(registry())
        self.revise(list(reversed(body)))
        result = self.changes()
        self.assertTrue(result["identical"], json.dumps(result["values"])[:300])
        self.assertEqual(result["records_changed"], 0)
        self.assertEqual(result["values_changed"], 0)
        for measurement in result["measurements"]:
            self.assertTrue(measurement["identical"])
            self.assertTrue(measurement["moved"], "the rows did move, and that is said plainly")
            self.assertEqual([c for c in measurement["calls"] if c["changed"]], [])

    def test_one_corrected_call_is_found_with_both_source_rows(self):
        head, body = rows_of(registry())
        body[0] = body[0].replace(",yes,yes,I,", ",yes,no,I,")                 # LB-0041 display yes -> no
        self.revise(body)
        result = self.changes()
        self.assertFalse(result["identical"])
        display = next(m for m in result["measurements"] if m["measurement"] == "Surface display")
        responsible = [r for c in display["calls"] for r in c["responsible"] if r["target"] == "LB-0041"]
        self.assertTrue(responsible, json.dumps(display["summary"])[:300])
        spot = responsible[0]
        self.assertEqual((spot["before"], spot["after"]), ("yes", "no"))
        self.assertEqual(spot["kind"], "corrected")
        self.assertEqual(spot["before_source"]["row"], 2)
        self.assertEqual(spot["after_source"]["row"], 2)
        self.assertEqual(spot["before_source"]["file"], "candidates.csv")

    def test_a_record_that_becomes_blank_is_reported_as_unresolved_not_as_a_negative(self):
        head, body = rows_of(registry())
        body[0] = body[0].replace(",positive,tumor_infiltrating,IFN-gamma ELISpot", ",,,")
        self.revise(body)
        result = self.changes()
        tcell = next(m for m in result["measurements"] if m["measurement"] == "T-cell recognition")
        changed = [c for c in tcell["calls"] if c["changed"]]
        self.assertTrue(changed, json.dumps(tcell["summary"])[:300])
        self.assertEqual((changed[0]["before"], changed[0]["after"]), ("yes", "open"))
        self.assertIn("LB-0041", changed[0]["why"])

    def test_a_removed_record_and_an_added_one_are_both_named(self):
        head, body = rows_of(registry())
        extra = body[0].replace("LB-0041", "LB-0045")
        self.revise(body[1:] + [extra])
        result = self.changes(ids=("LB-0042", "LB-0043", "LB-0044"))
        first = result["measurements"][0]
        self.assertIn("LB-0045", first["targets_added"])
        self.assertIn("LB-0041", first["targets_removed"])

    def test_a_value_correction_is_separated_from_a_change_of_state(self):
        head, body = rows_of(registry())
        body[1] = body[1].replace(",260,", ",120,")                            # a binding value corrected
        self.revise(body)
        result = self.changes()
        self.assertEqual(result["records_changed"], 0, "no measurement changed")
        for measurement in result["measurements"]:
            self.assertTrue(measurement["identical"], measurement["measurement"])
            self.assertEqual([c for c in measurement["calls"] if c["changed"]], [])
        self.assertFalse(result["identical"], "something did change, and it was a value")
        values = [v for v in result["values"] if v["target"] == "LB-0042"]
        self.assertTrue(values)
        self.assertEqual(values[0]["field"], "predicted_binding_nm")
        self.assertEqual(values[0]["before_source"]["column"], "predicted_binding_nm")
        self.assertEqual((values[0]["before"], values[0]["after"]), (260.0, 120.0))
        self.assertGreaterEqual(result["values_changed"], 1)

    def test_a_saved_comparison_is_flagged_when_its_evidence_moves_under_it(self):
        opened = self.ok("GET", f"/api/vaccine-cases/{self.key}/studio")
        self.ok("POST", f"/api/vaccine-cases/{self.key}/studio-drafts",
                {"ids": ["LB-0041", "LB-0042", "LB-0043"], "name": "First three", "note": "",
                 "basis": opened["basis"], "revision": 0})
        head, body = rows_of(registry())
        body[0] = body[0].replace(",yes,yes,I,", ",yes,no,I,")
        self.revise(body)
        result = self.changes()
        saved = [s for s in result["saved"] if s["name"] == "First three"]
        self.assertTrue(saved)
        self.assertTrue(saved[0]["needs_review"], json.dumps(saved[0])[:300])
        self.assertTrue(saved[0]["reason"])

    def test_a_change_report_can_be_downloaded_and_says_which_comparison_it_is(self):
        head, body = rows_of(registry())
        body[0] = body[0].replace(",yes,yes,I,", ",yes,no,I,")
        self.revise(body)
        report = self.ok("POST", f"/api/vaccine-cases/{self.key}/export",
                         {"format": "changes", "modality": 1, "ids": ["LB-0041", "LB-0042", "LB-0043"],
                          "from": 1, "to": 2})
        self.assertTrue(report["filename"].endswith(".csv"))
        self.assertIn("What changed?", report["text"])
        self.assertIn("LB-0041", report["text"])
        self.assertNotIn("SYNTHETIC", report["text"])

    def test_comparing_a_revision_with_itself_reports_no_change(self):
        head, body = rows_of(registry())
        body[0] = body[0].replace(",yes,yes,I,", ",yes,no,I,")
        self.revise(body)
        same = self.changes(a=2, b=2)
        self.assertTrue(same["identical"])
        self.assertEqual(same["records_changed"], 0)

    def test_a_draft_of_every_target_in_the_case_can_still_be_compared(self):
        """A draft in a case is not limited to three picks, so the comparison must not be either.

        Reproduces: a researcher who kept four targets in one draft, saved the project and opened it
        again was refused with "Choose up to three targets" and could not see what changed at all.
        """
        head, body = rows_of(registry())
        body[0] = body[0].replace(",yes,yes,I,", ",yes,no,I,")
        self.revise(body)
        every = [cid for cid, *_ in ROWS]
        self.assertGreater(len(every), 3, "this case should hold more targets than a vaccine draft may")
        result = self.changes(ids=every)
        self.assertEqual(result["selection"], every)
        self.assertEqual(result["measurements"][0]["selection"], every)
        self.assertTrue(all(r["in_selection"] for r in result["measurements"][0]["records"]))

    def test_a_selection_is_still_checked_target_by_target(self):
        head, body = rows_of(registry())
        body[0] = body[0].replace(",yes,yes,I,", ",yes,no,I,")
        self.revise(body)
        for bad in (["LB-0041", "LB-0041"], ["LB-9999"], ["LB-0041", 3], "LB-0041"):
            out = self.refused("POST", f"/api/vaccine-cases/{self.key}/changes",
                               {"ids": bad, "from": 1, "to": 2})
            self.assertIn("at most once", out["error"], f"{bad!r} was accepted")


class RandomTests(KernelCase):
    """Datasets this test invents, checked against the counting rule written out again here.

    The rule, from docs/sample-map/README.md: for one measurement and a chosen set of targets, a specimen
    is Positive when at least one chosen target has a usable positive record, Negative only when every
    chosen target has an explicit negative, and Unresolved otherwise.
    """

    @staticmethod
    def call_for(truth, ids, field):
        values = [truth[cid][field] for cid in ids]
        if any(v == "yes" for v in values):
            return "Positive"
        if values and all(v == "no" for v in values):
            return "Negative"
        return "Unresolved"

    def generate(self, rng, n):
        """A registry of n targets with calls drawn at random, and the truth behind it."""
        truth, rows = {}, []
        for i in range(n):
            cid = f"RX-{rng.randrange(1000, 9999)}-{i:03d}"
            rna, shown = rng.choice(["yes", "no", ""]), rng.choice(["yes", "no", ""])
            seen = {"yes": "positive", "no": "negative", "": ""}[rng.choice(["yes", "no", ""])]
            truth[cid] = {"gene_expressed": rna, "displayed": shown,
                          "peptide_ifn_gamma": {"positive": "yes", "negative": "no", "": ""}[seen]}
            rows.append((cid, "HLA-A*02:01", str(rng.randrange(5, 900)), f"{rng.random() * 50:.1f}",
                         rna, shown, "I" if shown else "", "mass spectrometry" if shown else "",
                         seen, "tumor_infiltrating" if seen else "",
                         "IFN-gamma ELISpot" if seen else ""))
        return truth, rows

    CALLS = {"Positive": "yes", "Negative": "no", "Unresolved": "open"}

    def test_the_call_the_engine_makes_matches_the_rule_on_datasets_it_has_not_seen(self):
        """A second revision that corrects only a predicted-binding value leaves every call where it was,
        so both sides of the comparison are read against the rule."""
        rng = random.Random(SEED)
        for run in range(8):
            with self.subTest(run=run, seed=SEED):
                self.k.reset()
                truth, rows = self.generate(rng, rng.randrange(6, 20))
                patient, specimen = f"RG-{run}", f"RG-{run}-T1"
                data = self.opened(registry(tuple(rows), patient=patient, specimen=specimen))
                key = data["local"]["key"]
                priced = [(r[0], r[1], str(int(r[2]) + 1)) + r[3:] for r in rows]
                self.ok("POST", "/api/vaccine-cases/studio-import",
                        {"files": [file(registry(tuple(priced), patient=patient, specimen=specimen))],
                         "revise": key})
                ids = rng.sample([r[0] for r in rows], 3)
                answer = self.ok("POST", f"/api/vaccine-cases/{key}/changes",
                                 {"ids": ids, "from": 1, "to": 2})
                self.assertEqual(answer["records_changed"], 0,
                                 "a correction to a predicted value is not a change of evidence")
                for modality, field in enumerate(("gene_expressed", "displayed", "peptide_ifn_gamma")):
                    measurement = answer["measurements"][modality]
                    self.assertEqual(len(measurement["calls"]), 1)
                    expected = self.CALLS[self.call_for(truth, ids, field)]
                    self.assertEqual(measurement["calls"][0]["before"], expected,
                                     f"{measurement['measurement']} on {ids}")
                    self.assertEqual(measurement["calls"][0]["after"], expected)

    def test_a_generated_correction_is_found_and_nothing_else_is_reported_as_changed(self):
        rng = random.Random(SEED + 1)
        for run in range(6):
            with self.subTest(run=run, seed=SEED + 1):
                self.k.reset()
                truth, rows = self.generate(rng, rng.randrange(6, 16))
                data = self.opened(registry(tuple(rows), patient=f"RC-{run}", specimen=f"RC-{run}-T1"))
                key = data["local"]["key"]
                # Correct one display call to its opposite and shuffle the file, then compare.
                place = rng.randrange(len(rows))
                target = rows[place][0]
                was = rows[place][5]
                now = "no" if was == "yes" else "yes"
                revised = list(rows)
                revised[place] = revised[place][:5] + (now,) + ("I", "mass spectrometry") + revised[place][8:]
                rng.shuffle(revised)
                self.ok("POST", "/api/vaccine-cases/studio-import",
                        {"files": [file(registry(tuple(revised), patient=f"RC-{run}",
                                                 specimen=f"RC-{run}-T1"))], "revise": key})
                ids = [target] + rng.sample([r[0] for r in rows if r[0] != target], 2)
                result = self.ok("POST", f"/api/vaccine-cases/{key}/changes",
                                 {"ids": ids, "from": 1, "to": 2})
                display = next(m for m in result["measurements"] if m["measurement"] == "Surface display")
                moved = {r["target"] for r in display["records"] if r["kind"] != "unchanged"}
                self.assertEqual(moved, {target}, json.dumps(display["summary"])[:300])
                after = dict(truth[target], displayed=now)
                expected = self.call_for(dict(truth, **{target: after}), ids, "displayed")
                self.assertEqual(display["calls"][0]["after"], self.CALLS[expected])
                self.assertEqual(display["calls"][0]["before"],
                                 self.CALLS[self.call_for(truth, ids, "displayed")])


class ProjectTests(KernelCase):
    """The project file: the researcher's own copy, reopened by running its files through again."""

    def test_a_saved_project_reopens_with_the_same_records_and_drafts(self):
        data = self.opened()
        key = data["local"]["key"]
        self.ok("POST", f"/api/vaccine-cases/{key}/studio-drafts",
                {"ids": ["LB-0041", "LB-0042"], "name": "Pair", "note": "a note",
                 "basis": data["basis"], "revision": 0})
        saved = self.ok("POST", "/api/project/save")
        self.assertTrue(saved["filename"].endswith(".helios.json"))
        self.assertEqual(saved["cases"], 1)
        self.assertIn("did not send it anywhere", saved["text"])
        self.ok("POST", "/api/project/clear")
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])
        self.ok("POST", "/api/project/open", {"text": saved["text"]})
        back = self.ok("GET", f"/api/vaccine-cases/{key}/studio")
        self.assertEqual(back["basis"], data["basis"])
        self.assertEqual([r["id"] for r in back["rows"]], [r["id"] for r in data["rows"]])
        self.assertEqual([d["name"] for d in back["drafts"]], ["Pair"])

    def test_a_project_whose_records_were_edited_outside_helios_is_refused_and_opens_nothing(self):
        self.opened()
        saved = self.ok("POST", "/api/project/save")
        self.ok("POST", "/api/project/clear")
        tampered = saved["text"].replace("LB-0041", "LB-9999", 1)
        said = self.refused("POST", "/api/project/open", {"text": tampered})
        self.assertTrue(said["error"])
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [], "nothing was opened")

    def test_a_project_cannot_be_opened_on_top_of_open_work(self):
        self.opened()
        saved = self.ok("POST", "/api/project/save")
        said = self.refused("POST", "/api/project/open", {"text": saved["text"]})
        self.assertIn("clear", said["error"].lower())

    def test_anything_that_is_not_a_project_file_is_refused(self):
        for text in ("", "not json", json.dumps({"format": "something-else"}), json.dumps([1, 2])):
            with self.subTest(text=text[:20]):
                self.refused("POST", "/api/project/open", {"text": text})

    def test_saving_with_an_empty_workspace_says_what_to_do_first(self):
        said = self.refused("POST", "/api/project/save")
        self.assertIn("Open your data", said["error"])

    def test_clearing_the_workspace_leaves_no_record_of_the_case(self):
        self.opened()
        self.ok("POST", "/api/project/clear")
        self.assertEqual(self.ok("GET", "/api/vaccine-cases")["cases"], [])
        self.assertEqual(self.ok("GET", "/api/sample-map")["maps"], [])
        left = [p for p in (self.dir / "memory").rglob("*") if p.is_file()]
        self.assertEqual(left, [], f"files left behind: {left[:3]}")


class PagePayloadTests(KernelCase):
    """What travels to the page, and what the engine keeps for whoever asks.

    The engine's reading of a revision carries the whole assessment. The screens read the header, the
    table, the questions, the map and the drafts; they never read the shortlist comparison or the
    coverage report, and at a thousand targets those are about a quarter of the answer the worker
    serializes, copies and the page parses before a row appears. They are therefore left out of the
    page's copy - and only out of the page's copy.
    """

    def opened_case(self):
        held = self.opened()
        return held["local"]["key"], held

    def test_the_page_is_told_what_it_was_not_sent_and_where_to_read_it(self):
        key, held = self.opened_case()
        for part in Kernel.PAGE_OMITS:
            self.assertIsNone(held["view"][part], "%s travelled to the page" % part)
        note = held["view"]["not_sent_to_the_page"]
        self.assertEqual(note["parts"], list(Kernel.PAGE_OMITS))
        self.assertIn("assessment", note["where"])
        again = self.ok("GET", "/api/vaccine-cases/%s/studio" % key)
        self.assertEqual(again["view"]["not_sent_to_the_page"], note, "a reopened case says the same")

    def test_the_engine_still_holds_the_whole_assessment(self):
        key, _ = self.opened_case()
        got = self.ok("GET", "/api/vaccine-cases/%s/assessment" % key)
        self.assertEqual(got["key"], key)
        self.assertEqual(got["revision"], 1)
        full = self.k._described(key)[3]["view"]
        for part in Kernel.PAGE_OMITS:
            self.assertIsNotNone(got[part], "the engine lost %s" % part)
            self.assertEqual(got[part], full[part], "%s came back changed" % part)
        # The shortlist comparison needs the versioned model fitted on the licensed TESLA cohort, which
        # lives under .data-cache/ and is deliberately absent from a clean checkout and from CI. So
        # which branch this takes is a property of the machine, not of the engine, and both are checked:
        # with the model, the ranking carries its binding baseline; without it, the engine says it is
        # unsupported and names what is missing, rather than ranking a real case with a demonstration
        # model. A test that passes only where private data happens to sit is not a test.
        shortlist = got["shortlist"]
        if shortlist.get("supported") is False:
            self.assertEqual(shortlist["real_model_status"], "absent")
            self.assertIn("expected_model_file", shortlist["what_is_missing"])
            self.assertIn("NOT ranked", shortlist["reason"])
        else:
            self.assertIn("binding_baseline_top3", shortlist)

    def test_each_revision_is_served_its_own_assessment(self):
        key, _ = self.opened_case()
        head, body = rows_of(registry())
        body[0] = body[0].replace(",yes,yes,I,", ",yes,no,I,")                 # one display call corrected
        self.ok("POST", "/api/vaccine-cases/studio-import",
                {"files": [file(head + "\n" + "\n".join(body) + "\n")], "revise": key})
        first = self.ok("GET", "/api/vaccine-cases/%s/assessment?rev=1" % key)
        second = self.ok("GET", "/api/vaccine-cases/%s/assessment?rev=2" % key)
        self.assertEqual(first["revision"], 1)
        self.assertEqual(second["revision"], 2)
        for n, got in ((1, first), (2, second)):
            full = self.k._described(key, n)[3]["view"]
            for part in Kernel.PAGE_OMITS:
                self.assertEqual(got[part], full[part], "revision %d was served another reading" % n)
        self.assertEqual(self.ok("GET", "/api/vaccine-cases/%s/assessment" % key)["revision"], 2,
                         "without a revision the latest one is read")

    def test_an_unknown_case_is_refused_rather_than_answered_emptily(self):
        self.refused("GET", "/api/vaccine-cases/NOPE/assessment")


class MapTests(KernelCase):
    """The Sample Map over a researcher's own records: one specimen freely, more only after a review."""

    def test_the_fictional_example_cannot_be_loaded_into_a_research_workspace(self):
        for action in ("example", "import", "example-revision"):
            with self.subTest(action=action):
                said = self.refused("POST", f"/api/sample-map/{action}", {"name": "x.csv", "text": "y"})
                self.assertEqual(said["error"], smap.REVIEWED_RESEARCH)

    def test_two_specimens_are_compared_only_through_a_completed_reviewed_crosswalk(self):
        core = self.opened(registry(patient="LB-2291", specimen="LB-2291-T1"))
        margin = self.opened(registry(patient="LB-2291", specimen="LB-2291-T2"))
        keys = [core["local"]["key"], margin["local"]["key"]]
        listed = self.ok("GET", "/api/sample-map")
        self.assertEqual({c["case_id"] for c in listed["linkable_cases"]}, set(keys))
        blank = self.ok("GET", "/api/sample-map/crosswalk-template")
        self.assertIs(blank["synthetic"], False)
        self.refused("POST", "/api/sample-map/link", {"crosswalk": blank, "cases": keys})
        done = json.loads(json.dumps(blank))
        done["case"] = {"label": "LB-2291", "same_case_reviewed": True}
        for record in done["records"]:
            record["time_point"] = "pre-treatment biopsy"
        for target in done["targets"]:
            target["identity"] = "peptide " + target["target"]
        done["review"] = {"reviewer": "LB-REVIEWER-1", "reviewed_on": "2026-12-01",
                          "confirms_identity_time_point_and_assays": True}
        view = self.ok("POST", "/api/sample-map/link", {"crosswalk": done, "cases": keys})
        self.assertEqual(len(view["records"]), 2)
        self.assertEqual(smap.data_of(view), smap.RESEARCH)

    def test_one_specimen_on_its_own_is_always_reviewable(self):
        self.opened()
        listed = self.ok("GET", "/api/sample-map")
        self.assertEqual(len(listed["linkable_cases"]), 1)
        self.assertEqual(listed["data"], smap.RESEARCH)


class BundleTests(unittest.TestCase):
    """The files the page is built from: the same bytes every time, and nothing that reaches outward."""

    @classmethod
    def setUpClass(cls):
        cls.runtime = ROOT / "vendor" / "pyodide" / "runtime"
        if not (cls.runtime / "pyodide.js").is_file():
            raise unittest.SkipTest("the browser runtime is not fetched: python vendor/pyodide/fetch.py")

    def built(self, build="test"):
        return studio_bundle.files(ROOT, self.runtime, build)

    def test_the_same_commit_builds_the_same_bytes(self):
        first, second = self.built(), self.built()
        self.assertEqual(sorted(first), sorted(second))
        for name in first:
            self.assertEqual(first[name], second[name], name)

    def test_the_manifest_names_every_file_with_the_digest_it_was_served_with(self):
        import hashlib
        built = self.built()
        manifest = json.loads(built["manifest.json"].decode("utf-8"))
        for name, entry in manifest["files"].items():
            self.assertIn(name, built, name)
            self.assertEqual(hashlib.sha256(built[name]).hexdigest(), entry["sha256"], name)
            self.assertEqual(len(built[name]), entry["bytes"], name)

    def test_a_compressed_answer_carries_the_same_bytes_the_manifest_vouches_for(self):
        import gzip
        built = self.built()
        ready = studio_bundle.prepare(built)
        manifest = json.loads(built["manifest.json"].decode("utf-8"))
        self.assertIn("pyodide.asm.wasm", ready["gzip"], "the runtime is the download worth compressing")
        for name in ready["gzip"]:
            where = "/" if name == "index.html" else "/workspace/" + name
            status, headers, body = studio_bundle.response(
                built, where, accept="gzip, deflate", ready=ready)
            self.assertEqual(status, 200, name)
            self.assertEqual(headers["Content-Encoding"], "gzip", name)
            self.assertEqual(headers["Vary"], "Accept-Encoding", name)
            self.assertLess(len(body), len(built[name]), name)
            # What the page checks is the file as it was built, so that is what must come back out.
            opened = gzip.decompress(body)
            self.assertEqual(opened, built[name], name)
            if name in manifest["files"]:          # the manifest itself is written after the files it lists
                self.assertEqual(hashlib.sha256(opened).hexdigest(), manifest["files"][name]["sha256"], name)
        plain = studio_bundle.response(built, "/workspace/pyodide.asm.wasm", ready=ready)[1]
        self.assertNotIn("Content-Encoding", plain, "a browser that asked for no encoding gets the file")

    def test_a_browser_that_already_holds_a_file_is_told_so_instead_of_being_sent_it_again(self):
        built = self.built()
        ready = studio_bundle.prepare(built)
        tag = studio_bundle.response(built, "/workspace/studio.js", ready=ready)[1]["ETag"]
        status, headers, body = studio_bundle.response(built, "/workspace/studio.js", match=tag, ready=ready)
        self.assertEqual((status, body), (304, b""))
        self.assertEqual(headers["ETag"], tag)
        other = studio_bundle.response(built, "/workspace/studio.js", match='"not-this-build"', ready=ready)
        self.assertEqual(other[0], 200)
        self.assertEqual(other[2] and len(other[2]) > 0, True)

    def test_a_file_asked_for_by_its_checksum_may_be_kept_and_one_asked_for_by_name_may_not(self):
        built = self.built()
        ready = studio_bundle.prepare(built)
        manifest = json.loads(built["manifest.json"].decode("utf-8"))
        digest = manifest["files"]["engine.zip"]["sha256"][:32]
        kept = studio_bundle.response(built, "/workspace/engine.zip", query="v=" + digest, ready=ready)[1]
        self.assertEqual(kept["Cache-Control"], "public, max-age=31536000, immutable")
        plain = studio_bundle.response(built, "/workspace/engine.zip", ready=ready)[1]
        self.assertEqual(plain["Cache-Control"], "public, max-age=3600")
        wrong = studio_bundle.response(built, "/workspace/engine.zip", query="v=" + "0" * 32, ready=ready)[1]
        self.assertEqual(wrong["Cache-Control"], "public, max-age=3600", "a checksum that does not match")
        page = studio_bundle.response(built, "/", ready=ready)[1]
        self.assertEqual(page["Cache-Control"], "no-cache", "the page itself is always checked again")

    def test_the_page_asks_for_every_engine_file_by_the_checksum_it_will_verify(self):
        text = (ROOT / "src" / "studio" / "local" / "workspace.js").read_text(encoding="utf-8")
        self.assertIn("'?v='+manifest.files[name].sha256", text)

    def test_the_page_forbids_connections_and_the_frame_forbids_them_outright(self):
        self.assertIn("connect-src 'self'", studio_bundle.PAGE_CSP)
        self.assertIn("default-src 'none'", studio_bundle.PAGE_CSP)
        self.assertIn("connect-src 'none'", studio_bundle.FRAME_CSP)
        self.assertIn("frame-ancestors 'none'", studio_bundle.PAGE_CSP)

    def test_nothing_in_the_workspace_code_calls_out_or_stores_anything(self):
        import re
        for path in sorted((ROOT / "src" / "studio" / "local").glob("*.js")):
            text = path.read_text(encoding="utf-8")
            self.assertNotRegex(text, r"https?://(?!www\.w3\.org)", path.name)
            for forbidden in ("localStorage", "sessionStorage", "navigator.sendBeacon", "serviceWorker"):
                self.assertNotIn(forbidden, text, f"{path.name} uses {forbidden}")
            for reached in ("indexedDB.", "new WebSocket", "new EventSource", "new XMLHttpRequest"):
                self.assertNotIn(reached, text, f"{path.name} reaches for {reached}")
            for call in re.findall(r"\bfetch\(([^)]*)", text):
                self.assertFalse(call.strip().startswith(("'http", '"http', "`http")),
                                 f"{path.name} fetches {call[:40]}")

    def test_the_worker_removes_every_way_of_opening_a_connection(self):
        """The page has already forbidden connections; the worker takes the APIs away as well, so a
        mistake in the engine cannot become a request."""
        worker = (ROOT / "src" / "studio" / "local" / "kernel.worker.js").read_text(encoding="utf-8")
        for api in ("XMLHttpRequest", "WebSocket", "EventSource", "WebTransport",
                    "RTCPeerConnection", "BroadcastChannel", "indexedDB", "caches"):
            self.assertIn(f"'{api}'", worker, f"the worker does not take {api} away")
        taken = worker.split("for(const name of [")[1].split("\n")[1]
        self.assertIn("value:undefined", taken, "the names are replaced with nothing")
        self.assertIn("writable:false", taken, "and cannot be put back")
        self.assertIn("sendBeacon", worker)
        self.assertIn("does not load code after it starts", worker, "importScripts is closed too")

    def test_the_notices_for_the_runtime_travel_with_it(self):
        notices = self.built()["THIRD-PARTY-NOTICES.txt"].decode("utf-8")
        for needed in ("Pyodide", "NumPy", "Python", "DM Sans"):
            self.assertIn(needed, notices)
        self.assertIn("Mozilla Public License", notices + " ")


def main(argv=None):
    global SEED
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=SEED, help="the seed the generated datasets come from")
    known, rest = parser.parse_known_args(argv)
    SEED = known.seed
    print(f"generated datasets from seed {SEED}")
    unittest.main(argv=[sys.argv[0]] + rest, verbosity=1)


if __name__ == "__main__":
    main()
