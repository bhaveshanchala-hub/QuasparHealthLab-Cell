"""Regression tests for the Sahin et al., Nature 2026 post-vaccination importer (src/sahin2026.py).

These exercise the whole pipeline with NO licensed data: a hand-built minimal xlsx (stdlib zipfile, so the
dependency-free named-sheet reader is tested without openpyxl) in the REAL columnar schema (one row per
target; ex vivo category in a column; post-IVS in separate columns), the published-total reconciliation on the
clearly-synthetic fixture, provenance (workbook hash + exact PHYSICAL source row), the ex-vivo/post-IVS split,
and the end-to-end "open one patient, inspect each target, trace to its source row" path through the evidence
matrix. A final test runs against the authentic workbook only when it is present and verified (skipped in CI).
"""
import json
import sys
import unittest
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import sahin2026 as sh          # noqa: E402
import vaccine_case as vc       # noqa: E402

MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
RELO = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
PKG = "http://schemas.openxmlformats.org/package/2006/relationships"


def _sheet_xml(rows):
    out = [f'<worksheet xmlns="{MAIN}"><sheetData>']
    for ri, row in enumerate(rows, start=1):
        out.append(f'<row r="{ri}">')
        for ci, val in enumerate(row):
            col = chr(ord("A") + ci)
            out.append(f'<c r="{col}{ri}" t="inlineStr"><is><t>{val}</t></is></c>')
        out.append("</row>")
    out.append("</sheetData></worksheet>")
    return "".join(out)


def _build_xlsx(path, target_sheet, target_rows, decoy_rows):
    """Write a minimal 2-sheet xlsx. The DECOY sheet is first; the target sheet is second, so resolving by
    display name (not sheet order) is actually tested."""
    ct = ('<?xml version="1.0"?>'
          '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
          '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
          '<Default Extension="xml" ContentType="application/xml"/>'
          '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.'
          'spreadsheetml.sheet.main+xml"/></Types>')
    root_rels = (f'<Relationships xmlns="{PKG}"><Relationship Id="rId1" '
                 'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
                 'Target="xl/workbook.xml"/></Relationships>')
    workbook = (f'<workbook xmlns="{MAIN}" xmlns:r="{RELO}"><sheets>'
                f'<sheet name="decoy" sheetId="1" r:id="rId1"/>'
                f'<sheet name="{target_sheet}" sheetId="2" r:id="rId2"/></sheets></workbook>')
    wb_rels = (f'<Relationships xmlns="{PKG}">'
               '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/'
               'relationships/worksheet" Target="worksheets/sheet1.xml"/>'
               '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/'
               'relationships/worksheet" Target="worksheets/sheet2.xml"/></Relationships>')
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("[Content_Types].xml", ct)
        z.writestr("_rels/.rels", root_rels)
        z.writestr("xl/workbook.xml", workbook)
        z.writestr("xl/_rels/workbook.xml.rels", wb_rels)
        z.writestr("xl/worksheets/sheet1.xml", _sheet_xml(decoy_rows))
        z.writestr("xl/worksheets/sheet2.xml", _sheet_xml(target_rows))


# The REAL columnar header (subset): one row per target; ex vivo category in a column; post-IVS separate.
HEADER = ["Patient ID in paper", "gene", "substitution", "Type of Cells", "Mean Spot Count",
          "Ex-vivo response", "Post-IVS\nCD4 response", "Post-IVS\nCD8 response", "Post-IVS \nbest response",
          "HLA-restriction for CD8 responses", "Minimal epitope"]


def _row(patient, gene, sub, ex_vivo, cd8_post="n.e."):
    return [patient, gene, sub, "Bulk PBMC", "42.0", ex_vivo, "n.e.", cd8_post, cd8_post,
            "HLA-A*02:01", "SIINFEKL"]


class NamedSheetReader(unittest.TestCase):
    def test_reads_target_sheet_by_name_with_source_rows_and_hash(self):
        import tempfile
        rows = [
            HEADER,
            _row("P1", "GENE1", "A10B", "de novo response"),
            _row("P1", "GENE2", "C20D", "no response"),
            _row("P2", "GENE3", "E30F", "amplified response", cd8_post="amplified response"),
        ]
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "s.xlsx"
            _build_xlsx(p, sh.SHEET_NAME, rows, decoy_rows=[["junk"], ["ignored"]])
            parsed, sha, ftype = sh.read_rows(p)
        self.assertEqual(ftype, "xlsx")
        self.assertEqual(len(sha), 64)                       # a real sha256 of the workbook
        self.assertEqual([r["Patient ID in paper"] for r in parsed], ["P1", "P1", "P2"])
        self.assertEqual([r["Ex-vivo response"] for r in parsed],
                         ["de novo response", "no response", "amplified response"])
        # PHYSICAL source rows are 1-based within the sheet, header = row 1, first data row = 2
        self.assertEqual([r["_source_row"] for r in parsed], [2, 3, 4])

    def test_missing_sheet_names_the_sheets_present(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "s.xlsx"
            _build_xlsx(p, "something else", [HEADER], decoy_rows=[["x"]])
            with self.assertRaises(sh.ImportError_) as cm:
                sh.read_rows(p)
        self.assertIn("not found", str(cm.exception))


class Reconcile(unittest.TestCase):
    def test_fixture_matches_published_ex_vivo_totals(self):
        rep = sh.reconcile(sh._fixture_rows())
        self.assertTrue(rep["matches_expected"])
        self.assertEqual(rep["discrepancies"], [])
        self.assertEqual(rep["ex_vivo_patients"], 14)
        self.assertEqual(rep["ex_vivo_targets"], 251)
        self.assertEqual(rep["ex_vivo"], {"newly_detected": 41, "amplified": 2, "no_response": 208})
        # post-IVS readout rows are counted SEPARATELY and never folded into the 251 ex vivo targets
        self.assertGreater(rep["post_ivs_readout_rows"], 0)
        self.assertLess(rep["post_ivs_readout_rows"], rep["ex_vivo_targets"])

    def test_broken_totals_do_not_reconcile(self):
        rows = sh._fixture_rows()
        # flip one ex-vivo 'no response' to 'de novo response' -> totals no longer match the published figures
        for r in rows:
            if r.get("Ex-vivo response") == "no response":
                r["Ex-vivo response"] = "de novo response"
                break
        rep = sh.reconcile(rows)
        self.assertFalse(rep["matches_expected"])
        self.assertTrue(any("newly_detected" in d or "no_response" in d for d in rep["discrepancies"]))

    def test_unmapped_required_column_raises(self):
        cm = dict(sh.DEFAULT_COLMAP)
        cm["patient"] = None
        with self.assertRaises(sh.ImportError_):
            sh.reconcile(sh._fixture_rows(), colmap=cm)

    def test_per_patient_reconcile_on_fixture(self):
        # the fixture distributes targets across BC01..BC14; a per-patient reconcile runs (no P1..P14 collision)
        rep = sh.reconcile(sh._fixture_rows(), patient="BC01")
        self.assertEqual(rep["scope"], "BC01")
        self.assertGreater(rep["ex_vivo_targets"], 0)


class CaseInputs(unittest.TestCase):
    def test_build_inputs_carry_category_source_row_and_keep_post_ivs_separate(self):
        rows = sh._fixture_rows()
        pat, cand_obj, prepost_obj = sh.build_case_inputs(rows)
        # every ex-vivo prepost record for this patient carries an induced_call category and an exact source row
        self.assertTrue(prepost_obj["records"])
        for rec in prepost_obj["records"]:
            self.assertIn(rec["induced_call"], ("newly_detected", "amplified", "no_response"))
            self.assertIsNotNone(rec["source"]["source_row"])
            self.assertEqual(rec["source"]["doi"], sh.SOURCE["doi"])
        # post-IVS rows are kept in a SEPARATE list, never carrying an ex-vivo induced_call
        self.assertNotIn("induced_call", json.dumps(prepost_obj["post_ivs_records"]))
        # one candidate per target row of this patient; the ex-vivo induced records cover exactly those targets,
        # and the post-IVS records are a SUBSET of the same targets (a separate assay on the same rows)
        self.assertEqual(len(cand_obj["records"]), len(prepost_obj["records"]))
        self.assertLessEqual(len(prepost_obj["post_ivs_records"]), len(cand_obj["records"]))


class EndToEndOpen(unittest.TestCase):
    def _emit(self, work_dir):
        return sh._emit_case(sh._fixture_rows(), "SYNTHETIC-FIXTURE", "synthetic", work_dir, synthetic=True)

    def test_open_patient_each_target_has_call_and_traces_to_source_row(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            case, report = self._emit(d)
            self.assertIsNotNone(case)
            self.assertTrue(report["matches_expected"])
            self.assertTrue(case.meta["synthetic"])
            m = case.evidence_matrix()
            rows = m["candidates"]
            self.assertTrue(rows)
            for r in rows:
                ia = r["induced_after"]
                # question 4 carries the authors' category; the three display/recognition questions stay UNKNOWN
                self.assertIn(ia["call"], ("positive", "negative"))
                self.assertIn(ia.get("subtype"), ("newly_detected", "amplified", "no_response"))
                self.assertEqual(r["expressed"]["state"], "unknown")
                self.assertEqual(r["displayed"]["state"], "unknown")
                self.assertEqual(r["recognized_before"]["state"], "unknown")
                # each result traces back to an exact PHYSICAL source row in the named sheet
                refs = ia["source_refs"]
                self.assertTrue(refs, "induced cell must carry a source reference")
                self.assertIsNotNone(refs[0]["source_row"])
                self.assertEqual(refs[0]["location"], sh.SOURCE["location"])

    def test_refuses_to_emit_a_case_when_totals_do_not_reconcile(self):
        import tempfile
        rows = sh._fixture_rows()[:10]          # a truncated table cannot reconcile to 251
        with tempfile.TemporaryDirectory() as d:
            case, report = sh._emit_case(rows, "x", "synthetic", d, synthetic=True)
        self.assertIsNone(case)
        self.assertFalse(report["matches_expected"])


class DataRequest(unittest.TestCase):
    def test_missing_data_request_names_the_exact_columns_and_location(self):
        msg = sh.missing_data_request()
        self.assertIn("n=251 targets", msg)
        self.assertIn("Patient ID in paper", msg)
        self.assertIn("de novo response", msg)
        self.assertIn("no response", msg)
        self.assertIn(".data-cache/", msg)


@unittest.skipUnless(sh.workbook_status()["verified"],
                     "authentic Sahin workbook not present/verified under .data-cache/ (licensed; not in CI)")
class AuthenticWorkbook(unittest.TestCase):
    """Runs ONLY when the licensed workbook is present at the documented path and its SHA-256 matches."""
    def test_full_and_P5_reconcile_and_open_P5_row_78(self):
        import tempfile
        rows, sha, ftype = sh.read_rows(sh.CANONICAL_XLSX)
        self.assertEqual(sha, sh.EXPECTED_SHA256)
        full = sh.reconcile(rows)
        self.assertTrue(full["matches_expected"])
        self.assertEqual(full["ex_vivo_patients"], 14)
        self.assertEqual(full["ex_vivo_targets"], 251)
        self.assertEqual(full["ex_vivo"], {"newly_detected": 41, "amplified": 2, "no_response": 208})
        p5 = sh.reconcile(rows, patient="P5")
        self.assertTrue(p5["matches_expected"])
        self.assertEqual(p5["ex_vivo_targets"], 20)
        self.assertEqual(p5["ex_vivo"], {"newly_detected": 2, "amplified": 1, "no_response": 17})
        # open the authentic P5 case and check physical worksheet row 78 against the workbook
        with tempfile.TemporaryDirectory() as d:
            store = vc.VaccineCaseStore(Path(d) / "vaccine-cases")
            case, _ = sh.open_authentic(store, patient="P5")
            m = case.evidence_matrix()
            self.assertEqual(len(m["candidates"]), 20)
            row78 = [r for r in m["candidates"]
                     if r["induced_after"].get("source_refs")
                     and r["induced_after"]["source_refs"][0].get("source_row") == 78]
            self.assertEqual(len(row78), 1, "exactly one target should trace to physical row 78")
            self.assertEqual(row78[0]["candidate_id"], "SAHIN2026-P5-SP100-H317Q")
            self.assertEqual(row78[0]["induced_after"]["call"], "negative")


if __name__ == "__main__":
    unittest.main(verbosity=2)
