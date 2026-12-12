"""Regression tests for the Sahin et al., Nature 2026 post-vaccination importer (src/sahin2026.py).

These exercise the whole pipeline with NO licensed data: a hand-built minimal xlsx (stdlib zipfile, so the
dependency-free named-sheet reader is tested without openpyxl), the published-total reconciliation on the
clearly-synthetic fixture, provenance (workbook hash + exact source row), the ex-vivo/post-IVS split, and the
end-to-end "open one patient, inspect each target, trace to source row" path through the evidence matrix.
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


HEADER = ["Patient", "Target", "Assay", "Response", "Gene", "HLA", "Peptide"]


class NamedSheetReader(unittest.TestCase):
    def test_reads_target_sheet_by_name_with_source_rows_and_hash(self):
        import tempfile
        rows = [
            HEADER,
            ["P1", "T1", "ex vivo", "newly detected", "GENE1", "HLA-A*02:01", "SIINFEKL"],
            ["P1", "T2", "ex vivo", "no response", "GENE2", "HLA-B*07:02", "AAKLMNPQR"],
            ["P2", "T3", "post-IVS", "newly detected", "GENE3", "HLA-A*01:01", "KLMNPQRST"],
        ]
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "s.xlsx"
            _build_xlsx(p, sh.SHEET_NAME, rows, decoy_rows=[["junk"], ["ignored"]])
            parsed, sha, ftype = sh.read_rows(p)
        self.assertEqual(ftype, "xlsx")
        self.assertEqual(len(sha), 64)                       # a real sha256 of the workbook
        self.assertEqual([r["Patient"] for r in parsed], ["P1", "P1", "P2"])
        self.assertEqual([r["Response"] for r in parsed], ["newly detected", "no response", "newly detected"])
        # source rows are 1-based within the sheet, header = row 1, first data row = 2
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
        # post-IVS rows are counted SEPARATELY and never folded into the 251 ex vivo targets
        self.assertEqual(rep["post_ivs_targets"], 6)

    def test_broken_totals_do_not_reconcile(self):
        rows = sh._fixture_rows()
        # flip one ex-vivo 'no response' to 'newly detected' -> totals no longer match the published figures
        for r in rows:
            if r["Assay"] == "ex vivo" and r["Response"] == "no response":
                r["Response"] = "newly detected"
                break
        rep = sh.reconcile(rows)
        self.assertFalse(rep["matches_expected"])
        self.assertTrue(any("newly_detected" in d for d in rep["discrepancies"]))

    def test_unmapped_required_column_raises(self):
        cm = dict(sh.DEFAULT_COLMAP)
        cm["patient"] = None
        with self.assertRaises(sh.ImportError_):
            sh.reconcile(sh._fixture_rows(), colmap=cm)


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
        # post-IVS rows are kept in a SEPARATE list, never in the ex-vivo induced records
        self.assertNotIn("induced_call", json.dumps(prepost_obj["post_ivs_records"]))
        # a candidate exists for every assayed target of this patient (ex vivo + post-IVS), and the ex-vivo
        # induced records cover exactly the ex-vivo subset
        self.assertEqual(len(cand_obj["records"]),
                         len(prepost_obj["records"]) + len(prepost_obj["post_ivs_records"]))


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
                # each result traces back to an exact source row in the named sheet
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
        self.assertIn("ex vivo vs post-IVS", msg)
        self.assertIn("newly detected / amplified / no response", msg)
        self.assertIn(".data-cache/", msg)


if __name__ == "__main__":
    unittest.main(verbosity=2)
