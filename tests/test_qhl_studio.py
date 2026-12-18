"""Local Studio intake, store compatibility and blinded projections."""
import http.client
import json
import sys
import tempfile
import threading
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import qhl_studio as studio
import vaccine_case as vc

TABLE = ("candidate_id,patient,specimen,gene_expressed,displayed,peptide_ifn_gamma,"
         "predicted_binding_nm,tumor_expression,mhc_allele\n"
         "C01,PILOT1,S1,yes,no,positive,240,15,HLA-A01\n"
         "C02,PILOT1,S1,,,not_tested,150,0,\n")


def file(text=TABLE, name="coded.csv"):
    return {"name": name, "text": text}


class StudioTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.store = vc.VaccineCaseStore(directory.name)

    def intake(self, *files, **opts):
        return studio.ingest(self.store, {"files": list(files), **opts})

    def test_one_table_and_restart(self):
        result = self.intake(file())
        self.assertEqual(result["files"], ["coded.csv"])
        self.assertEqual(result["view"]["study_mode"], "blinded")
        self.assertTrue(result["view"]["matrix"]["post_vaccination_withheld_blinded"])
        a, b = result["view"]["matrix"]["candidates"]
        self.assertEqual([a[k]["call"] for k in ("expressed", "displayed", "recognized_before")],
                         ["positive", "negative", "positive"])
        self.assertEqual(a["expressed"]["source_refs"][0]["citation"], "coded.csv")
        for field in ("expressed", "displayed", "recognized_before", "induced_after"):
            self.assertEqual(b[field]["state"], "unknown")
        # Rows arrive in the engine's binding order (strongest binder first), not registry order.
        self.assertEqual([row["id"] for row in result["rows"]], ["C02", "C01"])
        rows = {row["id"]: row for row in result["rows"]}
        self.assertEqual(rows["C02"]["expression"], 0)
        self.assertEqual({k: v for k, v in rows["C01"].items() if k != "evidence"},
                         {"id": "C01", "expression": 15, "binding_nm": 240,
                          "binding_rank": None, "allele": "HLA-A01",
                          "expression_units": None, "eligible": True})
        # every row carries its evidence classified by how it is known
        counts = rows["C01"]["evidence"]["counts"]
        self.assertEqual(counts["measured"], 3)                     # RNA, display, pre-vaccination T cell
        self.assertEqual(counts["unknown"], 3)                      # the three assays nobody supplied
        self.assertEqual(rows["C02"]["evidence"]["counts"]["unknown"], 6)
        self.assertIn("not a negative result", rows["C01"]["evidence"]["note"])
        reopened = vc.VaccineCaseStore(self.store.root).open("PILOT1")
        self.assertEqual(studio.describe(reopened), result)

    def test_json_and_multiple_inputs(self):
        features = file("candidate_id,predicted_binding_rank\nK1,0.5", "features.csv")
        calls = file(json.dumps({"patient": "P1", "source": {"citation": "Local assay"},
                                 "records": [{"candidate_id": "K1", "displayed": True}]}), "display.json")
        registry = file('{"candidates":[{"candidate_id":"K1","specimen":"S1"}]}', "candidates.json")
        result = self.intake(features, calls, registry, study_mode="retrospective")
        self.assertEqual(result["rows"][0]["binding_rank"], 0.5)
        self.assertEqual(result["view"]["study_mode"], "retrospective")
        cell = result["view"]["matrix"]["candidates"][0]["displayed"]
        self.assertEqual(cell["source_refs"][0]["citation"], "Local assay")

    def test_existing_templates(self):
        for fmt in ("csv", "json"):
            with self.subTest(fmt=fmt):
                result = self.intake(file(vc.template_text("candidates", fmt), "candidates." + fmt),
                                     synthetic=fmt == "json")
                self.assertEqual(result["rows"][0]["binding_nm"], 42)
                self.assertNotIn("PEPTIDE1", json.dumps(result))

    def test_direct_assay_and_peptide_are_independent(self):
        result = self.intake(file(
            "candidate_id,peptide_ifn_gamma,tumor_recognition,tumor_recognition_source,"
            "tumor_expression,tumor_expression_units\n"
            "C01,,yes,Assay 7 row 3,0,TPM\n"
            "C02,yes,no,Fig. 1b,4,\n"
            "C03,no,not_tested,,,\n"
            "C04,yes,,Reference only,,\n"), patient="P1", specimen="S1")
        cells = {row["candidate_id"]: row for row in result["view"]["matrix"]["candidates"]}
        self.assertEqual(cells["C01"]["recognized_before"]["state"], "unknown")
        self.assertEqual(cells["C01"]["autologous_recognition"]["call"], "positive")
        self.assertEqual(cells["C01"]["autologous_recognition"]["note"], "Assay 7 row 3")
        self.assertEqual(cells["C02"]["recognized_before"]["call"], "positive")
        self.assertEqual(cells["C02"]["autologous_recognition"]["call"], "negative")
        self.assertEqual(cells["C03"]["autologous_recognition"]["state"], "unknown")
        self.assertEqual(cells["C04"]["autologous_recognition"]["state"], "unknown")
        self.assertTrue(all(cell["killing"]["state"] == "unknown" for cell in cells.values()))
        rows = {row["id"]: row for row in result["rows"]}
        self.assertEqual(rows["C01"]["expression_units"], "TPM")
        self.assertIsNone(rows["C02"]["expression_units"])
        self.assertEqual(studio.describe(self.store.open("P1")), result)

    def test_direct_assay_alone_in_json_or_tcell_table(self):
        row = {"candidate_id": "C01", "tumor_recognition": False,
               "tumor_recognition_source": "Run 2 / C01"}
        for name in ("tcell.json", "candidates.json"):
            docs = [file(json.dumps([row]), name)]
            if name == "tcell.json":
                docs.append(file("candidate_id\nC01"))
            result = self.intake(*docs, patient=name.split(".")[0], specimen="S1")
            cell = result["view"]["matrix"]["candidates"][0]
            self.assertEqual(cell["autologous_recognition"]["call"], "negative")
            self.assertEqual(cell["autologous_recognition"]["source_refs"][0]["citation"], name)
            self.assertEqual(cell["recognized_before"]["state"], "unknown")

    def test_documented_assay_required_and_bound_to_registry(self):
        registry = file("candidate_id\nC01")
        for bad in ({"tumor_recognition_source": None}, {"tumor_recognition_source": "unknown"},
                    {"tumor_recognition_source": " "}, {"tumor_recognition_source": "123"},
                    {"tumor_recognition_source": "MRN 123"}, {"tumor_recognition_source": "a" * 121},
                    {"candidate_id": "OTHER"}, {"patient": "P2"}, {"specimen": "S2"},
                    {"tumor_recognition": 0.7}, {"clinical_response": "yes"}):
            row = {"candidate_id": "C01", "tumor_recognition": "no",
                   "tumor_recognition_source": "Assay A", **bad}
            with self.subTest(bad=bad), self.assertRaises(vc.CaseError):
                self.intake(registry, file(json.dumps([row]), "tcell.json"), patient="P1", specimen="S1")
            self.assertEqual(list(self.store.root.iterdir()), [])

    def test_duplicate_history_is_unchanged(self):
        result = self.intake(file())
        with self.assertRaisesRegex(vc.CaseError, "already exists"):
            self.intake(file(TABLE.replace("240", "555")))
        self.assertEqual(studio.describe(self.store.open("PILOT1")), result)

    def test_failed_staging_leaves_no_case(self):
        with patch.object(vc.VaccineCase, "view", side_effect=vc.CaseError("bad view")):
            with self.assertRaisesRegex(vc.CaseError, "bad view"):
                self.intake(file())
        self.assertEqual(list(self.store.root.iterdir()), [])

    def test_malformed_and_ambiguous_rejected(self):
        for files in (
            [file(TABLE.replace("C02", "C01"))],
            [file(TABLE.replace("PILOT1", "PILOT2", 1))],
            [file(TABLE.replace("S1", "S2", 1))],
            [file(TABLE.replace("240", "NaN"))],
            [file(TABLE.replace("yes", "0.6"))],
            [file(TABLE.replace("PILOT1", ".."))],
            [file(TABLE.replace("gene_expressed", "responder"))],
            [file(TABLE.replace("gene_expressed", "displayed"))],
            [file(TABLE.replace("C01", ""))],
            [file(TABLE.replace("mhc_allele", "sequence"))],
            [file(TABLE, "raw.vcf")],
            [file(TABLE, "tumour.fasta")],
            [file("candidate_id\nC01")],
            [file(), file("candidate_id,gene_expressed\nC01,yes", "rna.csv")],
            [file(), file("candidate_id,predicted_binding_nm\nC01,100", "features.csv")],
            [file(), file("candidate_id,predicted_binding_nm\nC90,100", "features.csv")],
            [file('{"patient":"P","patient":"Q","records":[]}', "candidates.json")],
            [file('{"patient":"P","records":[{"candidate_id":"Q","patient":"T","specimen":"A"}]}', "case.json")],
        ):
            with self.subTest(files=files), self.assertRaises(vc.CaseError):
                self.intake(*files)
            self.assertEqual(list(self.store.root.iterdir()), [])

    def test_preexisting_cases(self):
        for case in (self.store.open_synthetic_demo(), self.store.open_published(vc.published_examples()[0]["key"])):
            data = studio.describe(case)
            self.assertEqual(len(data["rows"]), data["view"]["matrix"]["n_candidates"])
            self.assertGreater(len(data["rows"]), 0)
            self.assertNotIn('"peptide":', json.dumps(data["rows"]))

    def test_blind_view_hides_existing_paired_outcomes(self):
        self.intake(file())
        case = self.store.open("PILOT1")
        case.import_json("prepost", {"records": [{"candidate_id": "C01", "patient": "PILOT1",
                         "specimen": "S1", "assay": "PRIVATE_OUTCOME", "induced_call": "newly_detected"}]})
        result = studio.describe(case)
        self.assertNotIn("PRIVATE_OUTCOME", json.dumps(result))
        self.assertEqual(result["view"]["matrix"]["candidates"][0]["induced_after"]["state"], "unknown")


class GapScopeHTTP(unittest.TestCase):
    """Scope is checked at the real HTTP boundary, before the local case query runs."""

    @classmethod
    def setUpClass(cls):
        import workspace
        directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        cls.server = workspace.make_server(workspace.UnavailableModels(), port=0, work_dir=directory.name)
        cls.addClassCleanup(cls.server.server_close)
        cls.ids = [f"C{i:02d}" for i in range(1, 53)]
        rows = [f"{cid},SCOPE,S1," + ("" if cid == "C51" else "yes") for cid in cls.ids]
        text = "candidate_id,patient,specimen,gene_expressed\n" + "\n".join(rows)
        studio.ingest(cls.server.vaccine_cases, {"files": [file(text)], "synthetic": True})
        thread = threading.Thread(target=cls.server.serve_forever, args=(0.02,), daemon=True)
        thread.start()
        cls.addClassCleanup(thread.join, 2)
        cls.addClassCleanup(cls.server.shutdown)

    def ask(self, case_id="SYNTHETIC-SCOPE", **fields):
        conn = http.client.HTTPConnection(*self.server.server_address, timeout=10)
        try:
            conn.request("POST", f"/api/vaccine-cases/{case_id}/studio-ask",
                         json.dumps({"kind": "gaps", **fields}),
                         {"Content-Type": "application/json", "X-QHL-Workspace": "1"})
            response = conn.getresponse()
            return response.status, json.loads(response.read())
        finally:
            conn.close()

    def test_literature_query_requires_case_but_never_builds_private_case_view(self):
        # The public library can answer from the question alone. Keep scope checks in place.
        with patch.object(vc.VaccineCase, "view", return_value={"private": "test-only"}) as view, \
             patch.object(studio.sr, "ask", return_value={"ok": True}) as ask:
            for mode in ("support", "contradict", "replication"):
                status, _ = self.ask(kind=mode, question="test query")
                self.assertEqual(status, 200)
                self.assertEqual(ask.call_args.args[0], {})
            self.assertEqual(view.call_count, 0)
            ask.reset_mock()
            status, _ = self.ask(case_id="NOT-HERE", kind="support", question="test query")
            self.assertEqual(status, 409)  # workspace returns 409 for a missing case
            ask.assert_not_called()

    def test_all_51_selected_targets_including_the_only_missing_rna(self):
        status, data = self.ask(ids=self.ids[:51])
        self.assertEqual(status, 200)
        candidates = data["answer"]["candidates"]
        self.assertCountEqual([c["candidate_id"] for c in candidates], self.ids[:51])
        missing = [c["candidate_id"] for c in candidates
                   if any("Expressed" in q["question"] for q in c["missing"])]
        self.assertEqual(missing, ["C51"])

    def test_absent_or_empty_selection_checks_the_whole_case(self):
        for fields in ({}, {"ids": []}):
            status, data = self.ask(**fields)
            self.assertEqual(status, 200)
            self.assertCountEqual([c["candidate_id"] for c in data["answer"]["candidates"]], self.ids)

    def test_invalid_selection_never_falls_back_to_all_or_a_partial_list(self):
        for ids in (None, "C01", {}, [None], [""], ["C01", 2], ["C01", "C01"], self.ids[:50] + ["UNKNOWN"]):
            with self.subTest(ids=ids):
                status, data = self.ask(ids=ids)
                self.assertEqual(status, 400)
                self.assertIn("error", data)
                self.assertNotIn("answer", data)


if __name__ == "__main__":
    unittest.main()
