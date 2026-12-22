"""Two rows that disagree are never read as one fact.

    python tests/test_processed_integrity.py

The Candidate Review kit shipped a standalone script, `check_candidate_integrity.py`, that found
twelve ways a conflicting or malformed row changed what a researcher saw. That script is not part of
this repository and will not run in CI, so its eighteen checks are restated here as tests, against
the same shipped fixture, plus the coverage the kit asked for and did not carry:

  * equivalent repeats are still one fact, and conflicting ones stop the import naming both rows
  * no row wins by arriving first: a conflict is refused whichever order the rows are in
  * a non-blank value a field cannot read refuses that row, and never becomes a quiet unknown
  * zero, unknown, withheld, conflicting and negative stay five separate states
  * refusing a source row also withdraws the evidence that depended on it
  * a conflict leaves an earlier case, its revisions and its drafts exactly as they were
  * a revision read under earlier rules says so, and names the rows to re-check, unchanged

Boundary values are pinned deliberately: 0 and 100 are percentiles, 100.1 is not; a depth of 0 is a
measurement and a depth of -2 is not; a reported expression of 0 is a value and Infinity is not.
"""
import csv
import io
import json
import shutil
import sys
import unittest
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))

import processed_intake as processed                                             # noqa: E402
from test_processed_path import FIXTURES, PathCase, ROLES, manifest, shipped     # noqa: E402

VCF, RNA, MANIFEST, EPITOPES = processed.VCF, processed.RNA, processed.MANIFEST, processed.EPITOPES
FILES = {role: (FIXTURES / name).read_bytes() for role, name in (
    (VCF, "paired.vcf"), (RNA, "expression.csv"),
    (MANIFEST, "case.json"), (EPITOPES, "results.all_epitopes.tsv"))}
HEADER, *BODY = list(csv.reader(io.StringIO(FILES[EPITOPES].decode("utf-8-sig")), delimiter="\t"))


def report(body, columns=HEADER):
    """The candidate report rewritten from rows, as bytes."""
    stream = io.StringIO()
    csv.writer(stream, delimiter="\t", lineterminator="\n").writerows([columns, *body])
    return stream.getvalue().encode()


def edited(index, fields):
    """The shipped rows with one row's fields replaced, adding any column the fixture lacks."""
    columns, rows = list(HEADER), [list(r) for r in BODY]
    for name, value in fields.items():
        if name not in columns:
            columns.append(name)
            for row in rows:
                row.append("NA")
        rows[index][columns.index(name)] = value
    return rows, columns


def refused_rows(result, role=EPITOPES):
    return {n for reason, rows in result["inputs"][role]["refused_rows"].items()
            if str(reason).strip() for n in rows}


class Fixture(unittest.TestCase):
    """The shipped example reads the same way every time, which every later check relies on."""

    def setUp(self):
        self.base = processed.reconcile(dict(FILES))
        self.by_row = {c["row"]: c for c in self.base["candidates"]}

    def test_the_fixture_reads_as_six_distinct_candidates(self):
        self.assertEqual(len(self.base["candidates"]), 6)
        self.assertEqual(len({c["candidate_id"] for c in self.base["candidates"]}), 6)
        self.assertFalse(refused_rows(self.base))

    def test_one_gene_carries_two_distinct_variant_observations(self):
        a, b = self.by_row[2], self.by_row[3]
        self.assertEqual(a["gene_id"], b["gene_id"])
        self.assertNotEqual(a["position"], b["position"])
        # The same gene-level number, and only one of the two has variant-specific RNA behind it.
        self.assertEqual(a["gene_expression"], b["gene_expression"], "42")
        self.assertEqual(a["variant_rna_depth"], "40")
        self.assertEqual(Decimal(a["variant_rna_fraction"]), Decimal("0.25"))
        self.assertIsNone(b["variant_rna_depth"])
        self.assertIsNone(b["variant_rna_fraction"])

    def test_a_reported_zero_is_not_an_unknown(self):
        zero = self.by_row[4]
        self.assertIsNotNone(zero["variant_rna_fraction"])
        self.assertEqual(Decimal(zero["variant_rna_fraction"]), 0)

    def test_reversing_the_report_changes_nothing(self):
        def signature(result):
            return sorted((c["candidate_id"], c["predicted_affinity"], c["variant_rna_depth"],
                           c["variant_rna_fraction"], c["predicted_percentile"])
                          for c in result["candidates"])

        reversed_read = processed.reconcile({**FILES, EPITOPES: report(BODY[::-1])})
        self.assertEqual(signature(reversed_read), signature(self.base))

    def test_the_rules_that_read_a_case_are_recorded_with_it(self):
        self.assertEqual(self.base["rules"], processed.RULES)


class ConflictingDuplicates(unittest.TestCase):
    """A repeated key whose facts disagree stops the import and names both source rows."""

    def setUp(self):
        self.base = processed.reconcile(dict(FILES))

    def assert_names_both_rows(self, error, first, second):
        message = str(error)
        self.assertIn(str(first), message, message)
        self.assertIn(str(second), message, message)
        self.assertTrue(any(word in message.lower() for word in
                            ("conflict", "disagree", "differ", "ambiguous")), message)
        self.assertTrue(any(word in message.lower() for word in ("row", "line")), message)

    def test_a_candidate_repeated_with_a_different_affinity_is_refused_either_way_round(self):
        clash = edited(0, {"Median MT IC50 Score": "4200"})[0][0]
        for position, rows in (("first", [clash, *BODY]), ("last", [*BODY, clash])):
            with self.subTest(position=position):
                with self.assertRaises(processed.ProfileError) as caught:
                    processed.reconcile({**FILES, EPITOPES: report(rows)})
                self.assert_names_both_rows(caught.exception, 2, 3 if position == "first" else 8)
                # The value that would have won by position is named, so the researcher can see
                # which two rows to look at rather than being told only that something repeated.
                self.assertIn("4200", str(caught.exception))

    def test_a_gene_repeated_with_a_different_expression_is_refused_either_way_round(self):
        lines = FILES[RNA].decode().splitlines()
        at = next(i for i, line in enumerate(lines) if ",42,TPM," in line)
        changed = lines[at].replace(",42,TPM,", ",0,TPM,")
        for position, rows in (("first", [*lines[:at], changed, *lines[at:]]),
                               ("last", [*lines, changed])):
            with self.subTest(position=position):
                with self.assertRaises(processed.ProfileError) as caught:
                    processed.reconcile({**FILES, RNA: ("\n".join(rows) + "\n").encode()})
                self.assert_names_both_rows(caught.exception, at + 1,
                                            at + 2 if position == "first" else len(rows))

    def test_a_variant_repeated_with_different_read_counts_is_refused_either_way_round(self):
        lines = FILES[VCF].decode().splitlines()
        at = next(i for i, line in enumerate(lines) if "25,16" in line)
        changed = lines[at].replace("25,16", "25,0")
        for position, rows in (("first", [*lines[:at], changed, *lines[at:]]),
                               ("last", [*lines, changed])):
            with self.subTest(position=position):
                with self.assertRaises(processed.ProfileError) as caught:
                    processed.reconcile({**FILES, VCF: ("\n".join(rows) + "\n").encode()})
                self.assert_names_both_rows(caught.exception, at + 1,
                                            at + 2 if position == "first" else len(rows))

    def test_an_equivalent_repeat_is_still_read_as_one_fact(self):
        # The same row twice says one thing twice. It is set aside as a repeat, not refused as a
        # conflict, and the case reads exactly as it does without it.
        doubled = processed.reconcile({**FILES, EPITOPES: report([BODY[0], *BODY])})
        self.assertEqual(len(doubled["candidates"]), len(self.base["candidates"]))
        self.assertEqual([c["candidate_id"] for c in doubled["candidates"]],
                         [c["candidate_id"] for c in self.base["candidates"]])
        self.assertIn("repeated candidate", doubled["inputs"][EPITOPES]["refused"])

    def test_a_repeat_written_with_an_equivalent_number_is_not_a_conflict(self):
        # 72 and 72.0 are one measurement written two ways. Helios compares the numbers, not the text.
        same = edited(0, {"Median MT IC50 Score": "72.0"})[0][0]
        out = processed.reconcile({**FILES, EPITOPES: report([*BODY, same])})
        self.assertEqual(len(out["candidates"]), len(self.base["candidates"]))


class MalformedValues(unittest.TestCase):
    """A non-blank value a field cannot read refuses its row and names the field."""

    def setUp(self):
        self.base = processed.reconcile(dict(FILES))
        self.target = {c["row"]: c for c in self.base["candidates"]}[3]["candidate_id"]

    def assert_row_three_refused(self, fields):
        out = processed.reconcile({**FILES, EPITOPES: report(*edited(1, fields))})
        self.assertIn(3, refused_rows(out), f"row 3 was accepted for {fields}")
        kept = [c for c in out["candidates"] if c["candidate_id"] == self.target]
        self.assertFalse(kept, f"the row survived with {fields}: {kept}")
        # Only that row goes. Every other candidate is still there, unchanged.
        self.assertEqual({c["candidate_id"] for c in out["candidates"]},
                         {c["candidate_id"] for c in self.base["candidates"]} - {self.target})
        return out

    def test_unreadable_numbers_refuse_their_row(self):
        for fields in ({"Tumor RNA Depth": "-2", "Tumor RNA VAF": "NA"},
                       {"Tumor RNA Depth": "1.5", "Tumor RNA VAF": "0.2"},
                       {"Tumor RNA Depth": "hi", "Tumor RNA VAF": "NA"},
                       {"Tumor RNA Depth": "40", "Tumor RNA VAF": "oops"},
                       {"Tumor RNA Depth": "40", "Tumor RNA VAF": "1.2"},
                       {"Median MT Percentile": "oops"},
                       {"Gene Expression": "oops"}):
            with self.subTest(**fields):
                self.assert_row_three_refused(fields)

    def test_a_non_finite_number_is_not_a_measurement(self):
        for field in ("Tumor RNA Depth", "Median MT IC50 Score", "Gene Expression"):
            for text in ("Infinity", "-Infinity", "NaN"):
                with self.subTest(field=field, value=text):
                    self.assert_row_three_refused({field: text})

    def test_a_percentile_sits_between_zero_and_one_hundred_inclusive(self):
        for good in ("0", "100", "50.5"):
            with self.subTest(value=good):
                out = processed.reconcile({**FILES, EPITOPES: report(*edited(1, {"Median MT Percentile": good}))})
                self.assertNotIn(3, refused_rows(out))
                held = [c for c in out["candidates"] if c["candidate_id"] == self.target]
                self.assertEqual(Decimal(held[0]["predicted_percentile"]), Decimal(good))
        for bad in ("100.1", "-0.1", "101"):
            with self.subTest(value=bad):
                self.assert_row_three_refused({"Median MT Percentile": bad})

    def test_an_affinity_of_zero_or_less_is_refused_not_shown_as_the_strongest(self):
        for bad in ("0", "-5"):
            with self.subTest(value=bad):
                self.assert_row_three_refused({"Median MT IC50 Score": bad})

    def test_a_fraction_without_depth_behind_it_is_refused(self):
        self.assert_row_three_refused({"Tumor RNA Depth": "0", "Tumor RNA VAF": "0.2"})
        self.assert_row_three_refused({"Tumor RNA Depth": "NA", "Tumor RNA VAF": "0.2"})


class FiveSeparateStates(unittest.TestCase):
    """Zero, unknown, withheld, conflicting and negative are not one state."""

    def setUp(self):
        self.base = processed.reconcile(dict(FILES))
        self.target = {c["row"]: c for c in self.base["candidates"]}[3]["candidate_id"]

    def read(self, fields):
        out = processed.reconcile({**FILES, EPITOPES: report(*edited(1, fields))})
        held = [c for c in out["candidates"] if c["candidate_id"] == self.target]
        return out, (held[0] if held else None)

    def test_a_measured_zero_depth_is_kept_as_zero(self):
        _out, row = self.read({"Tumor RNA Depth": "0", "Tumor RNA VAF": "NA"})
        self.assertIsNotNone(row)
        self.assertEqual(Decimal(row["variant_rna_depth"]), 0)
        self.assertIsNone(row["variant_rna_fraction"])

    def test_every_supported_missing_marker_reads_as_unknown_and_none_as_zero(self):
        for marker in sorted(processed.MISSING):
            with self.subTest(marker=marker or "(blank)"):
                _out, row = self.read({"Tumor RNA Depth": marker, "Tumor RNA VAF": marker})
                self.assertIsNotNone(row, f"{marker!r} refused the row")
                self.assertIsNone(row["variant_rna_depth"])
                self.assertIsNone(row["variant_rna_fraction"])

    def test_a_marker_this_profile_does_not_know_is_not_silently_unknown(self):
        # '?' is not in the vocabulary. Guessing it means unknown would make any typo a missing value.
        out, row = self.read({"Tumor RNA Depth": "?"})
        self.assertIsNone(row)
        self.assertIn(3, refused_rows(out))

    def test_a_conflict_between_two_files_is_shown_as_a_conflict_not_resolved(self):
        rows, columns = edited(1, {"Gene Expression": "7"})
        out = processed.reconcile({**FILES, EPITOPES: report(rows, columns)})
        held = [c for c in out["candidates"] if c["candidate_id"] == self.target][0]
        self.assertTrue(held["conflicts"])
        clash = held["conflicts"][0]
        # Both numbers survive, each named by the file it came from. Neither is overwritten.
        self.assertEqual(clash["in_report"], "7")
        self.assertEqual(clash["in_rna_table"], "42")
        self.assertEqual(held["gene_expression"], "42")

    def test_a_negative_number_is_refused_rather_than_clamped_to_zero(self):
        out, row = self.read({"Gene Expression": "-1"})
        self.assertIsNone(row)
        self.assertIn(3, refused_rows(out))


class UntrustedText(unittest.TestCase):
    """A value a file wrote never becomes markup, a formula or a label of its own choosing."""

    def test_markup_and_formulas_in_an_identifier_are_refused_at_the_gate(self):
        for field, value in (("Gene Name", "<img src=x onerror=alert(1)>"),
                             ("Gene Name", "=cmd|'/c calc'!A1"),
                             ("MT Epitope Seq", "<b>SIINFEKL</b>"),
                             ("Transcript", "@SUM(1+1)"),
                             ("Ensembl Gene ID", "'); DROP TABLE--")):
            with self.subTest(field=field):
                out = processed.reconcile({**FILES, EPITOPES: report(*edited(1, {field: value}))})
                self.assertIn(3, refused_rows(out), f"{value!r} was accepted into {field}")
                for candidate in out["candidates"]:
                    self.assertNotIn("<", json.dumps(candidate))

    def test_a_cell_bound_for_a_spreadsheet_cannot_start_a_formula(self):
        import sample_map                                                        # noqa: PLC0415
        for dangerous in ("=1+1", "+1", "-1", "@SUM(A1)", "\tx", "\rx"):
            self.assertTrue(sample_map._safe(dangerous).startswith("'"), dangerous)
        for ordinary in ("ENSG00000141510", "42", "0.25", "HLA-A*02:01", ""):
            self.assertFalse(sample_map._safe(ordinary).startswith("'"), ordinary)


class TheTumorRnaTable(unittest.TestCase):
    """Units are read as written, and a table that mixes them is not rescaled into one."""

    def rna(self, old, new):
        text = FILES[RNA].decode()
        self.assertIn(old, text)
        return {**FILES, RNA: text.replace(old, new, 1).encode()}

    def test_two_units_in_one_table_stop_the_import(self):
        for unit in ("FPKM", "bananas"):
            with self.subTest(unit=unit):
                with self.assertRaises(processed.ProfileError) as caught:
                    processed.reconcile(self.rna(",42,TPM,", f",42,{unit},"))
                self.assertIn(unit, str(caught.exception))

    def test_a_number_with_no_unit_is_not_a_measurement(self):
        out = processed.reconcile(self.rna(",42,TPM,", ",42,,"))
        self.assertIn("no unit", out["inputs"][RNA]["refused"])

    def test_an_unreadable_expression_refuses_its_row(self):
        for bad in ("-42", "Infinity", "NaN", "lots"):
            with self.subTest(value=bad):
                out = processed.reconcile(self.rna(",42,TPM,", f",{bad},TPM,"))
                self.assertIn("unreadable expression value", out["inputs"][RNA]["refused"])

    def test_an_expression_of_zero_keeps_its_own_call(self):
        out = processed.reconcile(self.rna(",42,TPM,", ",0,TPM,"))
        self.assertNotIn("unreadable expression value", out["inputs"][RNA]["refused"])
        zero = [g for g in out["genes"] if g["expression"] is not None and Decimal(g["expression"]) == 0]
        self.assertTrue(zero)
        self.assertEqual(zero[0]["call"], "yes")


class TheSomaticVcf(unittest.TestCase):
    """Read counts are whole, non-negative numbers, and a refused row takes its evidence with it."""

    def vcf(self, old, new):
        text = FILES[VCF].decode()
        self.assertIn(old, text)
        return {**FILES, VCF: text.replace(old, new, 1).encode()}

    def test_zero_alternate_reads_is_a_measurement_and_is_kept(self):
        out = processed.reconcile(self.vcf("25,16", "25,0"))
        self.assertNotIn("unreadable allele depths", out["inputs"][VCF]["refused"])
        self.assertTrue(any(v["tumor_dna_alt_reads"] == 0 for v in out["variants"]))

    def test_a_count_that_is_negative_fractional_or_not_a_number_refuses_its_row(self):
        for bad in ("25,-1", "25,1.5", "25,many", "25,1e3"):
            with self.subTest(value=bad):
                out = processed.reconcile(self.vcf("25,16", bad))
                self.assertIn("unreadable allele depths", out["inputs"][VCF]["refused"])

    def test_refusing_a_variant_row_withdraws_the_candidates_that_depended_on_it(self):
        # Nothing invents a replacement count, and no candidate is left pointing at a row that went.
        out = processed.reconcile(self.vcf("25,16", "25,-1"))
        self.assertIn("unreadable allele depths", out["inputs"][VCF]["refused"])
        self.assertIn("no matching variant", out["inputs"][EPITOPES]["refused"])
        positions = {v["position"] for v in out["variants"]}
        for candidate in out["candidates"]:
            self.assertIn(candidate["position"], positions)

    def test_a_repeated_column_name_stops_the_file_being_read(self):
        text = FILES[EPITOPES].decode("utf-8-sig")
        head, rest = text.split("\n", 1)
        doubled = head + "\tMedian MT IC50 Score\n" + "\n".join(
            line + "\t999" for line in rest.splitlines() if line.strip())
        with self.assertRaises(processed.ProfileError) as caught:
            processed.reconcile({**FILES, EPITOPES: doubled.encode()})
        self.assertIn("Median MT IC50 Score", str(caught.exception))


class AConflictLeavesTheWorkspaceAlone(PathCase):
    """A refused import changes nothing that was already in the workspace."""

    def opened(self, files=None, **changes):
        answers = manifest(**changes)
        self.ok("POST", "/api/vaccine-cases/processed-inspect",
                {"files": files or shipped(), "data_origin": "synthetic"})
        return self.ok("POST", "/api/vaccine-cases/processed-import", {
            "files": files or shipped(), "roles": ROLES, "manifest": answers,
            "data_origin": "synthetic", "title": "Integrity case"})

    def conflicting_files(self):
        rows = [edited(0, {"Median MT IC50 Score": "4200"})[0][0], *BODY]
        files = []
        for item in shipped():
            if item["name"] == "results.all_epitopes.tsv":
                files.append({"name": item["name"], "text": report(rows).decode()})
            else:
                files.append(item)
        return files

    def test_a_conflicting_import_is_refused_and_the_earlier_case_is_untouched(self):
        self.opened()
        listed = self.ok("GET", "/api/vaccine-cases")["cases"]
        self.assertEqual(len(listed), 1)
        key = listed[0]["case_id"]
        before = json.dumps(self.ok("GET", f"/api/vaccine-cases/{key}/ledger"), sort_keys=True, default=str)

        status, body = self.k.handle("POST", "/api/vaccine-cases/processed-import", {
            "files": self.conflicting_files(), "roles": ROLES, "manifest": manifest(),
            "data_origin": "synthetic", "revise": key})
        self.assertIn(status, (400, 409), json.dumps(body, default=str)[:300])

        after = self.ok("GET", "/api/vaccine-cases")["cases"]
        self.assertEqual(len(after), 1)
        self.assertEqual(after[0]["revisions"], 1, "a refused import created a revision")
        self.assertEqual(json.dumps(self.ok("GET", f"/api/vaccine-cases/{key}/ledger"),
                                    sort_keys=True, default=str), before)

    def test_the_stored_ledger_records_the_rules_that_read_it(self):
        self.opened()
        key = self.ok("GET", "/api/vaccine-cases")["cases"][0]["case_id"]
        seen = self.ok("GET", f"/api/vaccine-cases/{key}/ledger")
        self.assertEqual(seen["ledger"]["rules"], processed.RULES)
        self.assertTrue(seen["revalidation"]["read_under_current_rules"])
        self.assertIsNone(seen["revalidation"]["warning"])

    def test_a_case_survives_a_restart_with_its_rules_and_verdict_intact(self):
        self.opened()
        key = self.ok("GET", "/api/vaccine-cases")["cases"][0]["case_id"]
        saved = self.ok("POST", "/api/project/save", {})
        before = json.dumps(self.ok("GET", f"/api/vaccine-cases/{key}/ledger"), sort_keys=True, default=str)

        fresh = type(self.k)(self.dir / "restarted")
        self.assertEqual(fresh.handle("POST", "/api/project/open", saved)[0], 200)
        status, reopened = fresh.handle("GET", f"/api/vaccine-cases/{key}/ledger")
        self.assertEqual(status, 200, json.dumps(reopened, default=str)[:300])
        self.assertEqual(json.dumps(reopened, sort_keys=True, default=str), before)
        self.assertEqual(reopened["ledger"]["rules"], processed.RULES)


class RevalidatingAnEarlierCase(unittest.TestCase):
    """A revision read under earlier rules says so, names the rows, and is not rewritten."""

    def test_a_ledger_from_the_current_rules_needs_no_rechecking(self):
        risk = processed.ambiguity_risk(processed.reconcile(dict(FILES)))
        self.assertTrue(risk["read_under_current_rules"])
        self.assertIsNone(risk["warning"])
        self.assertEqual(risk["repeated_keys"], {})

    def test_a_ledger_with_no_rules_and_a_repeat_is_reported_with_its_rows(self):
        stored = processed.reconcile({**FILES, EPITOPES: report([BODY[0], *BODY])})
        self.assertIn("repeated candidate", stored["inputs"][EPITOPES]["refused"])
        aged = {k: v for k, v in stored.items() if k != "rules"}        # as written before this rule set

        risk = processed.ambiguity_risk(aged)
        self.assertFalse(risk["read_under_current_rules"])
        self.assertIsNone(risk["rules"])
        self.assertEqual(risk["current_rules"], processed.RULES)
        self.assertTrue(risk["warning"])
        self.assertIn("first row was kept", risk["warning"])
        self.assertTrue(risk["rows_to_check"])
        self.assertTrue(any("repeated candidate" in name for name in risk["repeated_keys"]))

    def test_a_ledger_from_earlier_rules_with_no_repeat_raises_nothing(self):
        aged = {k: v for k, v in processed.reconcile(dict(FILES)).items() if k != "rules"}
        risk = processed.ambiguity_risk(aged)
        self.assertFalse(risk["read_under_current_rules"])
        self.assertIsNone(risk["warning"], "a case with no repeated key needs no re-checking")

    def test_the_check_reads_the_record_and_never_the_files(self):
        # It is given a record alone. If it needed the files it could not answer at all.
        stored = processed.reconcile({**FILES, EPITOPES: report([BODY[0], *BODY])})
        record = json.loads(json.dumps({k: v for k, v in stored.items() if k != "rules"}, default=str))
        self.assertTrue(processed.ambiguity_risk(record)["warning"])
        self.assertEqual(processed.ambiguity_risk({})["warning"], None)
        self.assertEqual(processed.ambiguity_risk(None)["current_rules"], processed.RULES)


if __name__ == "__main__":
    unittest.main(verbosity=1)
