"""Ensure editable drafts stay separate from research records, even after reopening."""
import json
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import qhl_studio
import studio_drafts as drafts
import vaccine_case as vc


class DraftTests(unittest.TestCase):
    def setUp(self):
        root = tempfile.TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.store = vc.VaccineCaseStore(root.name)
        self.case = self.create("P1")
        self.initial = drafts.load(self.case)
        self.payload = {"basis": self.initial["basis"], "revision": 0,
                        "ids": ["C03", "C01"], "name": "My draft", "note": "Check sources."}

    def create(self, patient):
        data = qhl_studio.ingest(self.store, {
            "patient": patient, "specimen": "S1", "synthetic": True,
            "files": [{"name": "case.csv",
                       "text": "candidate_id,gene_expressed,predicted_binding_nm\n"
                               "C01,yes,120\nC02,no,210\nC03,,45\nC04,yes,890\n"}]})
        return self.store.open(data["view"]["meta"]["case_id"])

    def reopen(self):
        return vc.VaccineCaseStore(self.store.root).open(self.case.case_id)

    def test_revision_roundtrip_and_reopen(self):
        self.assertEqual(self.initial["drafts"], [])
        first = drafts.save(self.case, self.payload)
        self.assertEqual(first["revision"], 1)
        self.assertEqual(first["ids"], ["C03", "C01"])
        self.assertEqual(first["note"], self.payload["note"])
        self.assertEqual(first["name"], self.payload["name"])
        revision = dict(self.payload, revision=1, ids=["C02"], name="Follow-up", note="")
        second = drafts.save(self.reopen(), revision)
        self.assertEqual(second["revision"], 2)
        self.assertEqual(second["ids"], ["C02"])
        stored = drafts.load(self.reopen())
        self.assertEqual(stored["basis"], self.initial["basis"])
        self.assertEqual(stored["drafts"], [first, second])

    def test_stale_tab_does_not_overwrite_newer_draft(self):
        other_tab = self.reopen()
        first = drafts.save(self.case, self.payload)
        with self.assertRaises(vc.CaseError):
            drafts.save(other_tab, dict(self.payload, ids=["C04"]))
        self.assertEqual(drafts.load(other_tab)["drafts"], [first])

    def test_simultaneous_edits_accept_exactly_one(self):
        def attempt(target):
            try:
                return drafts.save(self.reopen(), dict(self.payload, ids=[target]))
            except vc.CaseError:
                return None

        with ThreadPoolExecutor(max_workers=2) as pool:
            accepted = [r for r in pool.map(attempt, ("C01", "C02")) if r is not None]
        self.assertEqual(len(accepted), 1)
        self.assertEqual(drafts.load(self.reopen())["drafts"], accepted)

    def test_wrong_case_even_with_identical_candidate_ids(self):
        other = self.create("P2")
        other_data = drafts.load(other)
        self.assertEqual(self.initial["rows"], other_data["rows"])
        self.assertNotEqual(self.initial["basis"], other_data["basis"])
        with self.assertRaises(vc.CaseError):
            drafts.save(other, self.payload)
        self.assertEqual(drafts.load(other)["drafts"], [])
        self.assertEqual(drafts.load(self.case)["drafts"], [])

    def test_new_evidence_invalidates_old_basis(self):
        first = drafts.save(self.case, self.payload)
        self.case.import_json("display", {"records": [
            {"patient": "P1", "specimen": "S1", "candidate_id": "C01", "displayed": True}]})
        updated = drafts.load(self.reopen())
        self.assertNotEqual(updated["basis"], self.initial["basis"])
        with self.assertRaises(vc.CaseError):
            drafts.save(self.case, dict(self.payload, revision=1))
        self.assertEqual(drafts.load(self.case)["drafts"], [first])
        second = drafts.save(self.case, dict(self.payload, revision=1, basis=updated["basis"]))
        self.assertEqual(second["basis"], updated["basis"])
        self.assertEqual(drafts.load(self.case)["drafts"], [first, second])

    def test_revisions_must_be_integers(self):
        for expected, invalid in [(0, [False, 0.0, "0", None]), (1, [True, 1.0, "1", None])]:
            for revision in invalid:
                with self.subTest(revision=revision), self.assertRaises(vc.CaseError):
                    drafts.save(self.case, dict(self.payload, revision=revision))
                self.assertEqual(len(drafts.load(self.case)["drafts"]), expected)
            drafts.save(self.case, dict(self.payload, revision=expected))

    def test_invalid_edits_never_append(self):
        first = drafts.save(self.case, self.payload)
        for invalid in ({"ids": ["C01", "C01"]}, {"ids": ["C01", "MISSING"]},
                        {"ids": [None]}, {"ids": ["C01", {}]}, {"ids": "C01"},
                        {"ids": None}, {"name": "bad\nname"}, {"name": "a" * 81},
                        {"note": 101}, {"note": "a" * 1501}, {"revision": 9},
                        {"basis": None}):
            with self.subTest(invalid=invalid):
                payload = {**self.payload, "revision": 1, **invalid}
                with self.assertRaises(vc.CaseError):
                    drafts.save(self.case, payload)
                self.assertEqual(drafts.load(self.reopen())["drafts"], [first])

    def test_hidden_outcomes_are_excluded_from_draft_and_basis(self):
        self.case.import_json("prepost", {"records": [
            {"patient": "P1", "specimen": "S1", "candidate_id": "C01",
             "assay": "HIDDEN_ASSAY", "induced_call": "newly_detected"}]})
        drafts.save(self.case, self.payload)
        data = drafts.load(self.reopen())
        self.assertEqual(data["basis"], self.initial["basis"])
        self.assertTrue(data["view"]["matrix"]["post_vaccination_withheld_blinded"])
        self.assertFalse(data["view"]["outcome_exposed_before_freeze"])
        self.assertNotIn("HIDDEN_ASSAY", json.dumps(data))
        self.assertIsNone(self.case.recorded_ranking())

    def test_frozen_ranking_and_evidence_are_unchanged(self):
        self.case.record_ranking(["C04", "C02", "C01", "C03"])
        self.case.freeze_ranking()
        snapshot = drafts.load(self.case)
        files = {p: p.read_bytes() for p in self.case.dir.rglob("*") if p.is_file()}
        drafts.save(self.case, dict(self.payload, basis=snapshot["basis"]))
        reopened = drafts.load(self.reopen())
        self.assertEqual(snapshot["view"], reopened["view"])
        self.assertEqual(snapshot["rows"], reopened["rows"])
        self.assertTrue(reopened["view"]["ranking_frozen"])
        self.assertEqual(reopened["view"]["recorded_ranking"]["case_ranking"], ["C04", "C02", "C01", "C03"])
        self.assertEqual(reopened["drafts"][0]["ids"], ["C03", "C01"])
        for path, content in files.items():
            self.assertEqual(path.read_bytes(), content, path.name)


if __name__ == "__main__":
    unittest.main()
