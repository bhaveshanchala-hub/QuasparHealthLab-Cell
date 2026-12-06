#!/usr/bin/env python3
"""Tests for the workspace's gene-response view, on synthetic coded data. No network, no patient data.

The view must read a coded sample manifest, a gene-expression table and an optional candidate table; show the
measured baseline and follow-up value, the unit, the signed change, the cell counts and the source; label a missing
follow-up "follow-up unavailable"; keep the population's share of the sample apart from RNA inside the population;
link a candidate to an RNA observation only when it was the one candidate delivered; and never predict or fit.
"""

import http.client
import json
import sys
import tempfile
import threading
import unittest
from contextlib import contextmanager
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import gene_response as gr  # noqa: E402

UNIT = "log2(1 + counts per 10,000)"
HEADER = "measurement_id,patient_id,intervention,time_point,baseline,cell_population,cells,sample_id,sample_cells,unit,source"
# P01: one documented candidate, two follow-up time points. P02: a documented combination; the plasma share rises while
# RNA inside the population stays put. P03: baseline only. P04: no plasma cells at follow-up; few B cells.
ROWS = [
    ("M01", "P01", "vaccine V", "before", "yes", "tumor B", 400, "S01", 1000),
    ("M02", "P01", "vaccine V", "week 12", "no", "tumor B", 300, "S02", 1000),
    ("M03", "P01", "vaccine V", "week 24", "no", "tumor B", 200, "S03", 800),
    ("M04", "P02", "vaccine V", "before", "yes", "tumor plasma", 100, "S04", 1000),
    ("M05", "P02", "vaccine V", "week 12", "no", "tumor plasma", 400, "S05", 1000),
    ("M06", "P02", "vaccine V", "before", "yes", "tumor B", 500, "S04", 1000),
    ("M07", "P02", "vaccine V", "week 12", "no", "tumor B", 450, "S05", 1000),
    ("M08", "P03", "vaccine V", "before", "yes", "tumor B", 250, "S06", 900),
    ("M09", "P04", "vaccine V", "before", "yes", "tumor plasma", 60, "S07", 600),
    ("M10", "P04", "vaccine V", "week 12", "no", "tumor plasma", 0, "S08", 700),
    ("M11", "P04", "vaccine V", "before", "yes", "tumor B", 12, "S07", 600),
    ("M12", "P04", "vaccine V", "week 12", "no", "tumor B", 90, "S08", 700),
]
EXPRESSION = {                       # gene -> value per measurement
    "GENE1": [2.0, 3.5, 1.0, 1.25, 1.25, 0.5, 0.75, 4.0, 2.0, 9.9, 1.0, 0.5],
    "gene2": [0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 0.5, 0.1, 9.9, 0.2, 0.3],
}


def manifest(rows=ROWS, header=HEADER, unit=UNIT):
    lines = [header]
    for r in rows:
        lines.append(",".join([*map(str, r), f'"{unit}"', f"synthetic sample {r[7]}"]))
    return ("\n".join(lines) + "\n").encode()


def expression(table=EXPRESSION, ids=None, extra=()):
    ids = ids or [r[0] for r in ROWS]
    lines = ["gene," + ",".join(ids)]
    for gene, values in table.items():
        lines.append(gene + "," + ",".join(str(v) for v in values[:len(ids)]))
    lines += list(extra)
    return ("\n".join(lines) + "\n").encode()


# Four synthetic candidate files. LEGACY has no status column, as files written before statuses existed.
LEGACY_HEADER = ("candidate_id,intervention,source_gene_or_alteration,patient_id,recognition_assay,recognition_result,"
                 "recognition_source\n")
LEGACY = (LEGACY_HEADER +
          "C1,vaccine V,GENEA p.V600E,P01,IFN-gamma ELISpot,positive (synthetic),lab record R1\n"
          "C2A,vaccine V,GENEB frameshift,P02,IFN-gamma ELISpot,negative (synthetic),lab record R2\n"
          "C2B,vaccine V,GENEC fusion,P02,,,\n"
          "C3,vaccine V,GENED p.G12D,P03,,,\n").encode()
STATUS_HEADER = ("candidate_id,intervention,source_gene_or_alteration,patient_id,status,administration_source,"
                 "recognition_assay,recognition_result,recognition_source\n")
ONE_PROPOSED = (STATUS_HEADER + "N1,vaccine V,GENEA p.V600E,P01,proposed,,,,\n").encode()
TEN_PROPOSED = (STATUS_HEADER + "".join(f"N{i},vaccine V,GENE{i} variant,P01,proposed,,,,\n" for i in range(1, 11))).encode()
# P01: one documented candidate. P02: two documented together and one only proposed. P03: documented, baseline only.
CANDIDATES = (
    STATUS_HEADER +
    "C1,vaccine V,GENEA p.V600E,P01,documented as administered,dosing log D1 (synthetic),IFN-gamma ELISpot,positive (synthetic),lab record R1\n"
    "C2A,vaccine V,GENEB frameshift,P02,documented as administered,dosing log D2 (synthetic),IFN-gamma ELISpot,negative (synthetic),lab record R2\n"
    "C2B,vaccine V,GENEC fusion,P02,Documented_as_Administered,pharmacy record D3 (synthetic),,,\n"
    "C2C,vaccine V,GENEE splice,P02,proposed,,,,\n"
    "C3,vaccine V,GENED p.G12D,P03,documented as administered,dosing log D4 (synthetic),,,\n").encode()
NO_CONTROL = ("A before/after difference without a control arm does not show that the intervention caused it: time, "
              "sampling and handling change RNA too.")
NOT_INFERRED = "Helios does not infer administration from the number of rows uploaded."


def loaded(candidates=CANDIDATES):
    data = gr.GeneResponseData()
    data.set_manifest(manifest(), "manifest.csv")
    data.set_expression(expression(), "expression.csv")
    if candidates:
        data.set_candidates(candidates, "candidates.csv")
    return data


class Uploads(unittest.TestCase):
    def refused(self, text, action):
        with self.assertRaises(gr.GeneResponseRefused) as caught:
            action()
        self.assertIn(text, str(caught.exception))

    def test_a_manifest_and_an_expression_file_are_read_and_described(self):
        state = loaded().state()
        self.assertTrue(state["ready"])
        self.assertEqual(state["unit"], UNIT)
        self.assertEqual(state["patients"], ["P01", "P02", "P03", "P04"])
        self.assertEqual(state["patients_with_follow_up"], ["P01", "P02", "P04"])
        self.assertEqual(state["patients_baseline_only"], ["P03"])
        self.assertEqual(state["follow_up_time_points"], {"vaccine V": ["week 12", "week 24"]})
        self.assertEqual(state["cell_populations"], ["tumor B", "tumor plasma"])
        self.assertEqual((state["measurements"], state["genes"], state["candidates"]), (12, 2, 5))
        self.assertEqual(state["candidate_statuses"],
                         {"proposed": 1, "documented as administered": 4, "unknown": 0})

    def test_a_tab_separated_file_and_a_byte_order_mark_are_read(self):
        data = gr.GeneResponseData()
        data.set_manifest(b"\xef\xbb\xbf" + manifest().replace(b",", b"\t").replace(b"10\t000", b"10,000"))
        self.assertEqual(len(data.manifest), 12)

    def test_identifying_columns_names_and_dates_are_refused(self):
        self.refused("unexpected column(s) patient_name",
                     lambda: gr.parse_manifest(manifest(header=HEADER + ",patient_name")))
        self.refused("identifying", lambda: gr.parse_manifest(manifest(header=HEADER + ",date_of_birth")))
        named = [("M01", "Jane Doe", *ROWS[0][2:])]
        self.refused("is not a coded ID", lambda: gr.parse_manifest(manifest(named)))
        dated = [(*ROWS[0][:3], "2024-03-01", *ROWS[0][4:])]
        self.refused("looks like a calendar date", lambda: gr.parse_manifest(manifest(dated)))
        dated = [(*ROWS[0][:3], "03/01/2024", *ROWS[0][4:])]
        self.refused("looks like a calendar date", lambda: gr.parse_manifest(manifest(dated)))

    def test_a_manifest_that_cannot_give_one_pair_per_choice_is_refused(self):
        self.refused("missing column(s) cells", lambda: gr.parse_manifest(manifest(header=HEADER.replace(",cells,", ",n,"))))
        self.refused("appears twice", lambda: gr.parse_manifest(manifest([ROWS[0], ROWS[0]])))
        same_slot = [ROWS[0], ("M99", *ROWS[0][1:])]
        self.refused("One measurement each", lambda: gr.parse_manifest(manifest(same_slot)))
        two_baselines = [ROWS[0], ("M99", "P01", "vaccine V", "screening", "yes", "tumor B", 10, "S09", 100)]
        self.refused("two baseline measurements", lambda: gr.parse_manifest(manifest(two_baselines)))
        self.refused("baseline must be yes or no",
                     lambda: gr.parse_manifest(manifest([(*ROWS[0][:4], "maybe", *ROWS[0][5:])])))
        self.refused("cells is larger than sample_cells",
                     lambda: gr.parse_manifest(manifest([(*ROWS[0][:6], 2000, "S01", 1000)])))
        self.refused("not a whole number", lambda: gr.parse_manifest(manifest([(*ROWS[0][:6], "many", "S01", 1000)])))
        self.refused("no data rows", lambda: gr.parse_manifest(HEADER.encode()))

    def test_two_units_in_one_upload_are_refused(self):
        text = manifest().decode().splitlines()
        text[2] = text[2].replace(UNIT, "TPM")
        self.refused("one unit per upload", lambda: gr.parse_manifest("\n".join(text).encode()))

    def test_the_expression_file_must_match_the_manifest(self):
        data = gr.GeneResponseData()
        self.refused("Upload the sample manifest first", lambda: data.set_expression(expression()))
        data.set_manifest(manifest())
        self.refused("not measurement_ids of the manifest",
                     lambda: data.set_expression(expression(ids=["M01", "PATIENT_X"])))
        self.refused("is not a number", lambda: data.set_expression(expression(extra=["GENE3,high"])))
        self.refused("not finite", lambda: data.set_expression(expression(extra=["GENE3,inf"])))
        self.refused("no measurement columns", lambda: data.set_expression(b"gene\nGENE1\n"))
        self.assertFalse(data.state()["ready"])

    def test_a_measurement_without_an_expression_column_is_reported_and_shown_without_a_value(self):
        data = gr.GeneResponseData()
        data.set_manifest(manifest())
        data.set_expression(expression(ids=[r[0] for r in ROWS[:1]] + [r[0] for r in ROWS[2:]]))
        self.assertEqual(data.state()["measurements_without_an_expression_column"], ["M02"])
        pair = data.view(patient="P01", population="tumor B", gene="GENE1")["pairs"][0]
        self.assertIsNone(pair["rna"]["follow_up"]["value"])
        self.assertEqual(pair["rna"]["follow_up_status"], "no expression value for this gene and measurement")
        self.assertIsNone(pair["rna"]["signed_change"])
        self.assertEqual(pair["rna"]["follow_up"]["cells"], 300)

    def test_a_repeated_gene_name_is_kept_as_its_own_row(self):
        data = gr.GeneResponseData()
        data.set_manifest(manifest())
        data.set_expression(expression(extra=["GENE1," + ",".join(["7"] * 12)]))
        self.assertEqual(data.expression["genes"], ["GENE1", "gene2", "GENE1 [2]"])
        self.assertEqual(data.state()["repeated_gene_names"]["count"], 1)
        self.assertEqual(data.view(patient="P01", gene="GENE1 [2]")["pairs"][0]["rna"]["baseline"]["value"], 7.0)

    def test_a_new_manifest_drops_the_files_that_belonged_to_the_old_one(self):
        data = loaded()
        data.set_manifest(manifest(ROWS[:2]))
        self.assertIsNone(data.expression)
        self.assertIsNone(data.candidates)
        self.assertEqual(list(data.files), ["manifest"])
        data.clear()
        self.assertFalse(data.state()["ready"])
        self.assertNotIn("patients", data.state())


class View(unittest.TestCase):
    def test_a_pair_shows_values_unit_signed_change_cells_and_source(self):
        view = loaded().view(patient="P01", intervention="vaccine V", time_point="week 12", population="tumor B",
                             gene="GENE1")
        self.assertEqual(view["unit"], UNIT)
        self.assertEqual(view["selection"], {"patient": "P01", "intervention": "vaccine V", "time_point": "week 12",
                                             "cell_population": "tumor B", "gene": "GENE1", "scope": "one"})
        self.assertEqual(len(view["pairs"]), 1)
        rna = view["pairs"][0]["rna"]
        self.assertEqual((rna["baseline"]["value"], rna["follow_up"]["value"]), (2.0, 3.5))
        self.assertEqual((rna["signed_change"], rna["direction"]), (1.5, "up"))
        self.assertEqual((rna["baseline"]["cells"], rna["follow_up"]["cells"]), (400, 300))
        self.assertEqual((rna["baseline"]["sample_id"], rna["follow_up"]["sample_id"]), ("S01", "S02"))
        self.assertEqual(rna["baseline"]["source"], "synthetic sample S01")
        self.assertEqual((rna["baseline"]["measurement_id"], rna["follow_up"]["measurement_id"]), ("M01", "M02"))
        self.assertEqual(rna["follow_up_status"], "measured")
        self.assertFalse(rna["few_cells"])

    def test_the_change_is_follow_up_minus_baseline_with_its_sign(self):
        view = loaded().view(patient="P01", time_point="week 24", population="tumor B", gene="GENE1")
        rna = view["pairs"][0]["rna"]
        self.assertEqual((rna["follow_up"]["time_point"], rna["signed_change"], rna["direction"]), ("week 24", -1.0, "down"))
        flat = loaded().view(patient="P01", time_point="week 12", population="tumor B", gene="gene2")["pairs"][0]["rna"]
        self.assertEqual((flat["signed_change"], flat["direction"]), (0.0, "no change"))

    def test_the_view_is_measured_only_and_makes_no_prediction(self):
        view = loaded().view(patient="P01", gene="GENE1")
        self.assertEqual(view["kind"], "measured")
        self.assertIsNone(view["prediction"])
        self.assertIn("no prediction", view["statement"])
        self.assertIn("no treatment recommendation", view["statement"])
        self.assertIn("does not show that the intervention caused it", view["caution"])

    def test_a_baseline_only_patient_still_shows_the_measured_baseline(self):
        view = loaded().view(patient="P03", population="tumor B", gene="GENE1")
        rna = view["pairs"][0]["rna"]
        self.assertEqual(rna["baseline"]["value"], 4.0)
        self.assertEqual(rna["baseline"]["cells"], 250)
        self.assertIsNone(rna["follow_up"])
        self.assertEqual(rna["follow_up_status"], "follow-up unavailable")
        self.assertEqual(gr.UNAVAILABLE, "follow-up unavailable")
        self.assertIsNone(rna["signed_change"])
        self.assertIsNone(rna["direction"])
        composition = view["pairs"][0]["composition"]
        self.assertEqual(composition["baseline_percent"], 27.78)
        self.assertIsNone(composition["follow_up_percent"])
        self.assertIsNone(composition["change_points"])

    def test_a_baseline_only_upload_is_shown_in_full(self):
        data = gr.GeneResponseData()
        only = [r for r in ROWS if r[4] == "yes"]
        data.set_manifest(manifest(only))
        data.set_expression(expression({"GENE1": [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]}, ids=[r[0] for r in only]))
        state = data.state()
        self.assertEqual(state["patients_with_follow_up"], [])
        self.assertEqual(state["follow_up_time_points"], {"vaccine V": []})
        view = data.view(population="tumor B", gene="GENE1", scope="all")
        self.assertIsNone(view["selection"]["time_point"])
        self.assertEqual([p["rna"]["baseline"]["value"] for p in view["pairs"]], [1.0, 3.0, 4.0, 6.0])
        self.assertTrue(all(p["rna"]["follow_up_status"] == "follow-up unavailable" for p in view["pairs"]))
        self.assertEqual(view["summary"]["patients_with_both_values"], 0)
        self.assertIsNone(view["summary"]["median_signed_change"])

    def test_a_population_with_no_cells_has_no_value_even_if_the_file_holds_a_number(self):
        rna = loaded().view(patient="P04", population="tumor plasma", gene="GENE1")["pairs"][0]["rna"]
        self.assertIsNone(rna["follow_up"]["value"])                    # the file says 9.9 for M10
        self.assertEqual(rna["follow_up_status"], "no cells of this population in the sample")
        self.assertEqual(rna["follow_up"]["cells"], 0)
        self.assertIsNone(rna["signed_change"])
        self.assertEqual(rna["baseline"]["value"], 2.0)

    def test_few_cells_are_flagged_and_the_value_still_shown(self):
        rna = loaded().view(patient="P04", population="tumor B", gene="GENE1")["pairs"][0]["rna"]
        self.assertTrue(rna["few_cells"])
        self.assertTrue(rna["baseline"]["few_cells"])
        self.assertFalse(rna["follow_up"]["few_cells"])
        self.assertEqual(rna["signed_change"], -0.5)

    def test_composition_change_is_kept_apart_from_rna_change(self):
        """P02's plasma cells go from 10% to 40% of the sample while GENE1 inside them does not move."""
        view = loaded().view(patient="P02", population="tumor plasma", gene="GENE1")
        pair = view["pairs"][0]
        self.assertEqual(pair["rna"]["signed_change"], 0.0)
        self.assertEqual(pair["composition"], {"baseline_percent": 10.0, "follow_up_percent": 40.0, "change_points": 30.0,
                                               "baseline_cells": [100, 1000], "follow_up_cells": [400, 1000]})
        self.assertNotIn("signed_change", pair["composition"])
        self.assertNotIn("change_points", pair["rna"])
        self.assertIn("counted from cells, not RNA", view["composition_note"])

    def test_composition_is_blank_without_a_sample_size(self):
        data = gr.GeneResponseData()
        header = HEADER.replace(",sample_id,sample_cells", "")
        lines = [header] + [",".join([*map(str, r[:7]), f'"{UNIT}"', "src"]) for r in ROWS[:2]]
        data.set_manifest("\n".join(lines).encode())
        data.set_expression(expression(ids=["M01", "M02"]))
        pair = data.view(gene="GENE1")["pairs"][0]
        self.assertEqual(pair["rna"]["signed_change"], 1.5)
        self.assertIsNone(pair["composition"]["baseline_percent"])
        self.assertIsNone(pair["composition"]["change_points"])

    def test_all_patients_lists_everyone_and_counts_each_once(self):
        view = loaded().view(population="tumor B", gene="GENE1", time_point="week 12", scope="all")
        self.assertEqual([p["patient_id"] for p in view["pairs"]], ["P01", "P02", "P03", "P04"])
        summary = view["summary"]
        self.assertEqual((summary["patients_listed"], summary["patients_with_both_values"]), (4, 3))
        self.assertEqual(summary["patients_with_both_values_and_enough_cells"], 2)       # P04 has 12 baseline cells
        self.assertEqual((summary["up"], summary["down"]), (2, 1))                       # +1.5, +0.25, -0.5
        self.assertEqual(summary["median_signed_change"], 0.25)
        self.assertEqual(summary["follow_up_unavailable"], ["P03"])
        self.assertNotIn("p_value", json.dumps(view))

    def test_a_patient_without_the_population_is_left_out_of_the_list(self):
        view = loaded().view(population="tumor plasma", gene="GENE1", scope="all")
        self.assertEqual([p["patient_id"] for p in view["pairs"]], ["P02", "P04"])
        self.assertEqual(loaded().view(patient="P01", population="tumor plasma", gene="GENE1")["pairs"], [])

    def test_gene_lookup_ignores_case_and_refuses_an_unknown_gene(self):
        data = loaded()
        self.assertEqual(data.view(gene="gene1")["selection"]["gene"], "GENE1")
        self.assertEqual(data.genes("GENE"), ["GENE1", "gene2"])
        self.assertEqual(data.genes("2"), ["gene2"])
        self.assertEqual(data.genes("zzz"), [])
        for bad in ({"gene": "NOPE"}, {"patient": "P99"}, {"population": "T cells"}, {"intervention": "drug Z"},
                    {"time_point": "week 99"}):
            with self.assertRaises(gr.GeneResponseRefused):
                data.view(**bad)
        with self.assertRaises(gr.GeneResponseRefused):
            gr.GeneResponseData().view()


class Candidates(unittest.TestCase):
    """A candidate is proposed, documented as administered, or unknown. Only the recorded status decides what an RNA
    observation is attached to; the number of rows in the file decides nothing."""

    def view(self, candidates, patient="P01", population="tumor B", **more):
        return loaded(candidates).view(patient=patient, population=population, gene="GENE1", **more)["candidates"]

    # -- case 1: one proposed candidate -----------------------------------------------------------------------
    def test_one_proposed_candidate_is_not_treated_as_administered(self):
        data = loaded(ONE_PROPOSED)
        self.assertEqual(data.state()["candidate_statuses"], {"proposed": 1, "documented as administered": 0, "unknown": 0})
        c = self.view(ONE_PROPOSED)
        self.assertEqual(c["status_counts"], {"proposed": 1, "documented as administered": 0, "unknown": 0})
        self.assertEqual(c["attached_to"], "the intervention")
        self.assertNotIn("linked_candidate", c)
        self.assertEqual(c["administrations"], [])
        self.assertEqual(c["statement"], (
            "1 candidate is listed for this patient and intervention: 1 proposed. It is not documented as "
            f"administered. {NOT_INFERRED} The RNA observation belongs to the intervention as named in the manifest "
            "and is not attached to this candidate."))
        row = c["rows"][0]
        self.assertEqual((row["candidate_id"], row["status"], row["administration_source"]), ("N1", "proposed", None))
        self.assertEqual(row["link"], "not attached: proposed, not documented as administered")

    # -- case 2: ten proposed candidates -----------------------------------------------------------------------
    def test_ten_proposed_candidates_load_and_none_is_treated_as_administered(self):
        data = loaded(TEN_PROPOSED)
        self.assertEqual(data.state()["candidates"], 10)
        self.assertEqual(data.state()["candidate_statuses"], {"proposed": 10, "documented as administered": 0, "unknown": 0})
        c = self.view(TEN_PROPOSED)
        self.assertEqual([r["candidate_id"] for r in c["rows"]], [f"N{i}" for i in range(1, 11)])
        self.assertEqual({r["status"] for r in c["rows"]}, {"proposed"})
        self.assertEqual({r["link"] for r in c["rows"]}, {"not attached: proposed, not documented as administered"})
        self.assertEqual(c["attached_to"], "the intervention")
        self.assertNotIn("linked_candidate", c)
        self.assertEqual(c["administrations"], [])
        self.assertEqual(c["statement"], (
            "10 candidates are listed for this patient and intervention: 10 proposed. None is documented as "
            f"administered. {NOT_INFERRED} The RNA observation belongs to the intervention as named in the manifest "
            "and is not attached to any candidate."))
        everyone = self.view(TEN_PROPOSED, scope="all")
        self.assertEqual(everyone["administrations"], [])
        self.assertEqual(everyone["statement"], (
            "10 candidates are listed for this intervention: 10 proposed. Across patients the RNA observations "
            "describe the intervention as given, not any one candidate. No candidate is documented as administered. "
            + NOT_INFERRED))

    # -- case 3: a legacy file, written before statuses existed -----------------------------------------------
    def test_a_legacy_file_without_a_status_loads_as_unknown(self):
        data = loaded(LEGACY)
        self.assertEqual({c["status"] for c in data.candidates}, {"unknown"})
        self.assertEqual(data.state()["candidate_statuses"], {"proposed": 0, "documented as administered": 0, "unknown": 4})
        one = self.view(LEGACY)                                # one row for P01: still not "the delivered candidate"
        self.assertFalse(one["status_recorded_in_file"])
        self.assertEqual(one["attached_to"], "the intervention")
        self.assertNotIn("linked_candidate", one)
        self.assertEqual(one["administrations"], [])
        self.assertEqual(one["statement"], (
            "1 candidate is listed for this patient and intervention: 1 unknown. It is not documented as "
            f"administered. {NOT_INFERRED} The RNA observation belongs to the intervention as named in the manifest "
            "and is not attached to this candidate. No status is recorded in this file, so every candidate loads as "
            "unknown."))
        self.assertEqual(one["rows"][0]["link"], "not attached: administration status unknown")
        self.assertEqual(one["rows"][0]["recognition_result"], "positive (synthetic)")      # the evidence is kept
        two = self.view(LEGACY, patient="P02", population="tumor plasma")   # two rows: not "given together" either
        self.assertEqual([r["status"] for r in two["rows"]], ["unknown", "unknown"])
        self.assertEqual(two["attached_to"], "the intervention")
        self.assertEqual(two["administrations"], [])
        self.assertNotIn("together", two["statement"])
        self.assertEqual(two["statement"], (
            "2 candidates are listed for this patient and intervention: 2 unknown. None is documented as "
            f"administered. {NOT_INFERRED} The RNA observation belongs to the intervention as named in the manifest "
            "and is not attached to any candidate. No status is recorded in this file, so every candidate loads as "
            "unknown."))

    def test_an_empty_status_cell_is_unknown_and_the_three_statuses_are_the_only_ones(self):
        blank = (STATUS_HEADER + "B1,vaccine V,GENEA p.V600E,P01,,,,,\nB2,vaccine V,GENEB variant,P01,UNKNOWN,,,,\n").encode()
        c = self.view(blank)
        self.assertEqual([r["status"] for r in c["rows"]], ["unknown", "unknown"])
        self.assertTrue(c["status_recorded_in_file"])
        self.assertNotIn("No status is recorded", c["statement"])
        self.assertEqual(gr.CANDIDATE_STATUSES, ("proposed", "documented as administered", "unknown"))
        self.assertEqual(list(loaded().state()["columns"]["candidate_statuses"]), list(gr.CANDIDATE_STATUSES))
        for word in ("given", "administered", "yes", "planned"):
            with self.assertRaises(gr.GeneResponseRefused) as caught:
                loaded((STATUS_HEADER + f"B1,vaccine V,GENEA p.V600E,P01,{word},,,,\n").encode())
            self.assertIn("is not one of: proposed, documented as administered, unknown", str(caught.exception))

    # -- case 4: a documented combination ----------------------------------------------------------------------
    def test_a_documented_combination_shows_the_gene_change_for_the_regimen_as_a_whole(self):
        c = self.view(CANDIDATES, patient="P02", population="tumor plasma")
        self.assertEqual([(r["candidate_id"], r["status"]) for r in c["rows"]],
                         [("C2A", "documented as administered"), ("C2B", "documented as administered"), ("C2C", "proposed")])
        self.assertEqual(c["attached_to"], "the regimen as a whole")
        self.assertNotIn("linked_candidate", c)
        self.assertEqual(c["statement"], (
            "3 candidates are listed for this patient and intervention: 1 proposed, 2 documented as administered. "
            "C2A and C2B are documented as administered together under this intervention. The experiment cannot "
            "tell their effects apart, so the observed gene change is shown for the regimen as a whole and is not "
            "linked to any single candidate. The 1 proposed candidate is not part of it. " + NO_CONTROL))
        self.assertEqual([r["administration_source"] for r in c["rows"]],
                         ["dosing log D2 (synthetic)", "pharmacy record D3 (synthetic)", None])
        self.assertEqual([r["link"] for r in c["rows"]],
                         ["part of the regimen as a whole; not linked individually"] * 2
                         + ["not attached: proposed, not documented as administered"])
        self.assertEqual(len(c["administrations"]), 1)
        a = c["administrations"][0]
        self.assertEqual((a["patient_id"], a["candidates"], a["regimen"]), ("P02", ["C2A", "C2B"], "C2A + C2B"))
        self.assertEqual(a["kind"], "regimen of 2 candidates administered together")
        self.assertEqual(a["observed_for"], "the regimen as a whole (C2A + C2B)")
        self.assertEqual([(x["candidate_id"], x["administration_source"]) for x in a["sources"]],
                         [("C2A", "dosing log D2 (synthetic)"), ("C2B", "pharmacy record D3 (synthetic)")])
        o = a["observed"]
        self.assertEqual((o["gene"], o["cell_population"], o["unit"]), ("GENE1", "tumor plasma", UNIT))
        self.assertEqual((o["baseline_time_point"], o["baseline"], o["follow_up_time_point"], o["follow_up"]),
                         ("before", 1.25, "week 12", 1.25))
        self.assertEqual((o["signed_change"], o["direction"], o["follow_up_status"]), (0.0, "no change", "measured"))
        other = loaded(CANDIDATES).view(patient="P02", population="tumor B", gene="gene2")["candidates"]
        self.assertEqual(other["administrations"][0]["observed"]["signed_change"], 0.0)
        self.assertEqual(other["administrations"][0]["observed"]["gene"], "gene2")

    def test_one_documented_candidate_is_linked_with_its_source_and_recognition_evidence(self):
        c = self.view(CANDIDATES)
        self.assertTrue(c["supplied"])
        self.assertEqual(c["linked_candidate"], "C1")
        self.assertEqual(c["attached_to"], "the one candidate documented as administered")
        self.assertEqual(c["statement"], (
            "1 candidate is listed for this patient and intervention: 1 documented as administered. C1 is documented "
            "as administered (source: dosing log D1 (synthetic)). The RNA observation is attached to that documented "
            "administration. " + NO_CONTROL))
        row = c["rows"][0]
        self.assertEqual((row["candidate_id"], row["source_gene_or_alteration"]), ("C1", "GENEA p.V600E"))
        self.assertEqual((row["status"], row["administration_source"]),
                         ("documented as administered", "dosing log D1 (synthetic)"))
        self.assertEqual((row["recognition_assay"], row["recognition_result"], row["recognition_source"]),
                         ("IFN-gamma ELISpot", "positive (synthetic)", "lab record R1"))
        self.assertEqual(row["recognition"], "measured (as supplied by the lab)")
        self.assertEqual(row["link"], "attached: the one candidate documented as administered")
        a = c["administrations"][0]
        self.assertEqual((a["kind"], a["observed_for"]), ("one candidate", "the documented administration of C1"))
        self.assertEqual((a["observed"]["baseline"], a["observed"]["follow_up"], a["observed"]["signed_change"]),
                         (2.0, 3.5, 1.5))

    def test_a_documented_candidate_beside_unknown_ones_is_not_linked_individually(self):
        mixed = CANDIDATES + b"C1X,vaccine V,GENEF variant,P01,unknown,,,,\nC1Y,vaccine V,GENEG variant,P01,,,,,\n"
        c = self.view(mixed)
        self.assertEqual(c["attached_to"], "the intervention")
        self.assertNotIn("linked_candidate", c)
        self.assertEqual(c["statement"], (
            "3 candidates are listed for this patient and intervention: 1 documented as administered, 2 unknown. C1 "
            "is documented as administered (source: dosing log D1 (synthetic)). 2 other candidates have unknown "
            "status, so Helios cannot tell whether C1 was given alone and does not link the RNA observation to it "
            "individually. " + NO_CONTROL))
        self.assertEqual([r["link"] for r in c["rows"]],
                         ["documented as administered; not linked individually"]
                         + ["not attached: administration status unknown"] * 2)
        self.assertEqual(c["administrations"][0]["candidates"], ["C1"])      # the documented one is still shown

    def test_a_documented_administration_needs_a_source_and_a_source_needs_that_status(self):
        with self.assertRaises(gr.GeneResponseRefused) as caught:
            loaded((STATUS_HEADER + "B1,vaccine V,GENEA p.V600E,P01,documented as administered,,,,\n").encode())
        self.assertIn("has status 'documented as administered' but administration_source is empty", str(caught.exception))
        for status in ("proposed", "unknown", ""):
            with self.assertRaises(gr.GeneResponseRefused) as caught:
                loaded((STATUS_HEADER + f"B1,vaccine V,GENEA p.V600E,P01,{status},dosing log,,,\n").encode())
            self.assertIn("A source belongs to a documented administration", str(caught.exception))

    def test_across_patients_each_documented_regimen_is_shown_as_a_whole(self):
        c = self.view(CANDIDATES, scope="all")
        self.assertEqual(c["attached_to"], "the intervention as a whole")
        self.assertNotIn("linked_candidate", c)
        self.assertEqual(len(c["rows"]), 5)
        self.assertEqual(c["statement"], (
            "5 candidates are listed for this intervention: 1 proposed, 4 documented as administered. Across patients "
            "the RNA observations describe the intervention as given, not any one candidate. At least one patient "
            "has several candidates documented as administered together; the observed gene change is shown for each "
            "patient's regimen as a whole."))
        self.assertEqual([(a["patient_id"], a["regimen"]) for a in c["administrations"]],
                         [("P01", "C1"), ("P02", "C2A + C2B"), ("P03", "C3")])
        self.assertEqual([a["observed"]["signed_change"] for a in c["administrations"]], [1.5, 0.25, None])
        self.assertEqual(c["administrations"][2]["observed"]["follow_up_status"], "follow-up unavailable")
        self.assertEqual({r["link"] for r in c["rows"] if r["status"] != "proposed"},
                         {"documented as administered; not linked individually"})

    def test_without_a_follow_up_there_is_no_response_to_attach(self):
        c = self.view(CANDIDATES, patient="P03")
        self.assertEqual([r["candidate_id"] for r in c["rows"]], ["C3"])
        self.assertNotIn("linked_candidate", c)
        self.assertEqual(c["attached_to"], "nothing yet")
        self.assertEqual(c["rows"][0]["link"], "nothing to attach: no follow-up measurement")
        self.assertEqual(c["rows"][0]["administration_source"], "dosing log D4 (synthetic)")
        self.assertIsNone(c["administrations"][0]["observed"]["signed_change"])
        self.assertIn("No follow-up measurement is available", c["statement"])

    def test_a_documented_candidate_for_every_patient_joins_the_patients_own_regimen(self):
        shared = CANDIDATES + b"C0,vaccine V,shared adjuvant antigen,,documented as administered,protocol P (synthetic),,,\n"
        c = self.view(shared)
        self.assertEqual([r["candidate_id"] for r in c["rows"]], ["C1", "C0"])
        self.assertEqual(c["attached_to"], "the regimen as a whole")
        self.assertNotIn("linked_candidate", c)
        self.assertEqual(c["administrations"][0]["regimen"], "C1 + C0")
        proposed = CANDIDATES + b"C0,vaccine V,shared adjuvant antigen,,proposed,,,,\n"
        c = self.view(proposed)                                # a proposed row beside it changes nothing
        self.assertEqual((c["linked_candidate"], c["administrations"][0]["regimen"]), ("C1", "C1"))
        self.assertIn("The 1 proposed candidate is not part of it.", c["statement"])

    def test_the_row_count_never_decides_administration(self):
        for n in range(1, 11):
            for status in ("proposed", "unknown", ""):
                rows = "".join(f"K{i},vaccine V,GENE{i} variant,P01,{status},,,,\n" for i in range(n))
                c = self.view((STATUS_HEADER + rows).encode())
                self.assertEqual((len(c["rows"]), c["attached_to"], c["administrations"]), (n, "the intervention", []))
                self.assertNotIn("linked_candidate", c)
                self.assertFalse(any(r["link"].startswith("attached:") or "regimen" in r["link"] for r in c["rows"]))

    def test_no_table_and_no_candidate_for_the_patient(self):
        c = loaded(None).view(patient="P01", gene="GENE1")["candidates"]
        self.assertFalse(c["supplied"])
        c = self.view(CANDIDATES, patient="P04")
        self.assertEqual((c["rows"], c["attached_to"], c["administrations"]), ([], "the intervention", []))
        self.assertEqual(c["statement"], "No candidate is listed for this patient and intervention.")

    def test_more_than_ten_candidates_and_unknown_interventions_are_refused(self):
        eleven = TEN_PROPOSED + b"N11,vaccine V,GENE11 variant,P01,proposed,,,,\n"
        with self.assertRaises(gr.GeneResponseRefused) as caught:
            loaded(eleven)
        self.assertIn("up to 10", str(caught.exception))
        self.assertEqual(gr.MAX_CANDIDATES, 10)
        with self.assertRaises(gr.GeneResponseRefused) as caught:
            loaded((STATUS_HEADER + "C9,another vaccine,GENEZ variant,P01,proposed,,,,\n").encode())
        self.assertIn("not in the manifest", str(caught.exception))
        with self.assertRaises(gr.GeneResponseRefused):
            loaded((LEGACY_HEADER + "C9,vaccine V,GENEZ variant,P01,,,\nC9,vaccine V,GENEY variant,P01,,,\n").encode())


class PublicExample(unittest.TestCase):
    """The committed GSE243545 aggregates: real public data, no cell-level rows."""

    @classmethod
    def setUpClass(cls):
        cls.data = gr.GeneResponseData()
        cls.data.load_example()
        cls.trace = json.loads((ROOT / "experiments" / "helios-response-1" / "trace.json").read_text())

    def test_the_example_loads_with_nine_patients_and_one_baseline_only(self):
        state = self.data.state()
        self.assertTrue(state["ready"])
        self.assertEqual(len(state["patients"]), 9)
        self.assertEqual(len(state["patients_with_follow_up"]), 8)
        self.assertEqual(state["patients_baseline_only"], ["LPL-006"])
        self.assertEqual(state["candidates"], 9)
        self.assertEqual(state["example"]["title"].split(":")[0], "Public example")
        self.assertIn("not synthetic", state["example"]["note"])
        self.assertEqual({f["name"] for f in state["example_files"]}, {"manifest.csv", "expression.csv", "candidates.csv"})

    def test_a_shown_value_is_the_traced_value_of_the_study_record(self):
        rows = self.trace["rows"] if isinstance(self.trace, dict) and "rows" in self.trace else self.trace
        text = json.dumps(rows)
        view = self.data.view(patient="LPL-001", population="tumor mature B", gene="FOS")
        rna = view["pairs"][0]["rna"]
        self.assertEqual((rna["baseline"]["value"], rna["follow_up"]["value"], rna["signed_change"]),
                         (3.7046, 1.8096, -1.895))
        self.assertEqual((rna["baseline"]["cells"], rna["follow_up"]["cells"]), (706, 460))
        self.assertEqual((rna["baseline"]["sample_id"], rna["follow_up"]["sample_id"]), ("GSM7790714", "GSM7790713"))
        for token in ("3.7046", "1.8096", "GSM7790714", "GSM7790713", "FOS"):
            self.assertIn(token, text)

    def test_the_baseline_only_patient_is_labelled_follow_up_unavailable(self):
        view = self.data.view(patient="LPL-006", population="tumor mature B", gene="FOS")
        rna = view["pairs"][0]["rna"]
        self.assertIsNotNone(rna["baseline"]["value"])
        self.assertEqual(rna["follow_up_status"], "follow-up unavailable")
        everyone = self.data.view(population="tumor mature B", gene="FOS", scope="all")
        self.assertEqual(everyone["summary"]["follow_up_unavailable"], ["LPL-006"])
        self.assertEqual(everyone["summary"]["patients_listed"], 9)

    def test_each_patient_has_one_candidate_so_across_patients_nothing_is_linked(self):
        self.assertEqual(self.data.state()["candidate_statuses"],
                         {"proposed": 0, "documented as administered": 9, "unknown": 0})
        one = self.data.view(patient="LPL-003", population="tumor plasma-like", gene="IGF1")["candidates"]
        self.assertEqual(one["linked_candidate"], "IDIOTYPE-LPL-003")
        self.assertEqual(one["attached_to"], "the one candidate documented as administered")
        self.assertIn("PMID 39128904", one["rows"][0]["administration_source"])
        self.assertIn("NCT01209871", one["rows"][0]["administration_source"])
        everyone = self.data.view(population="tumor plasma-like", gene="IGF1", scope="all")["candidates"]
        self.assertNotIn("linked_candidate", everyone)
        self.assertIn("Each documented administration is of a different candidate", everyone["statement"])
        self.assertEqual(len(everyone["administrations"]), 9)

    def test_the_held_out_test_is_reported_as_lost_and_exploratory(self):
        held = self.data.state()["held_out_test"]
        self.assertIn("EXPLORATORY", held["status"])
        self.assertIn("makes no prediction", held["statement"])
        for test in held["tests"]:
            self.assertEqual(test["lowest_error"], "predicting zero change")
            self.assertFalse(test["personal_model_beats_both_baselines"])

    def test_the_committed_example_holds_aggregates_only(self):
        folder = gr.EXAMPLE_DIR
        self.assertEqual(sorted(p.name for p in folder.iterdir()), ["candidates.csv", "expression.csv", "manifest.csv"])
        self.assertLess((folder / "expression.csv").stat().st_size, 2_000_000)
        text = (folder / "manifest.csv").read_text() + (folder / "expression.csv").read_text()[:20000]
        self.assertNotRegex(text, r"[ACGT]{16}-1")                       # no cell barcodes
        self.assertEqual(len(self.data.manifest), 51)


class NeverFits(unittest.TestCase):
    def test_the_module_reads_and_subtracts_and_does_nothing_else(self):
        source = (ROOT / "src" / "gene_response.py").read_text()
        for banned in ("import requests", "urllib", "http.client", "socket", "sklearn", "scipy", "import helios_study",
                       "lstsq", ".fit(", "np.savez", "subprocess"):
            self.assertNotIn(banned, source, banned)

    def test_the_page_has_the_tab_and_keeps_its_rules(self):
        page = (ROOT / "src" / "workspace.html").read_text()
        for needed in ('id="tab-generesponse"', 'id="panel-generesponse"', 'id="gr-manifest"', 'id="gr-expression"',
                       'id="gr-candidates"', 'id="gr-scope-all"', "/api/gene-response/view"):
            self.assertIn(needed, page)
        self.assertNotIn("innerHTML", page)
        self.assertIn("no treatment recommendation", page)


@contextmanager
def serving(work):
    import workspace as ws
    models = ws.load_models("synthetic-demo", work_dir=work)
    server = ws.make_server(models, "127.0.0.1", 0, work_dir=work)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield server
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=10)


def call(server, method, path, body=b"", headers=None, raw=False):
    port = server.server_address[1]
    c = http.client.HTTPConnection("127.0.0.1", port, timeout=60)
    try:
        send = {"Host": f"127.0.0.1:{port}", "X-QHL-Workspace": "1", "Content-Length": str(len(body))}
        send.update(headers or {})
        c.request(method, path, body=body, headers={k: v for k, v in send.items() if v is not None})
        r = c.getresponse()
        data = r.read()
        return r.status, (data if raw else json.loads(data.decode("utf-8")))
    finally:
        c.close()


class Routes(unittest.TestCase):
    def test_uploads_views_refusals_and_a_new_session(self):
        with tempfile.TemporaryDirectory() as tmp, serving(Path(tmp)) as server:
            status, state = call(server, "GET", "/api/gene-response/state")
            self.assertEqual((status, state["ready"]), (200, False))
            self.assertIn("columns", state)

            status, refused = call(server, "POST", "/api/gene-response/upload?kind=expression&name=e.csv", expression())
            self.assertEqual(status, 409)
            self.assertIn("manifest first", refused["error"])
            status, refused = call(server, "POST", "/api/gene-response/upload?kind=manifest&name=m.csv",
                                   manifest(header=HEADER + ",patient_name"))
            self.assertEqual(status, 409)
            self.assertIn("unexpected column", refused["error"])
            self.assertEqual(call(server, "POST", "/api/gene-response/upload?kind=notes&name=x.csv", b"a,b\n1,2\n")[0], 409)
            self.assertEqual(call(server, "POST", "/api/gene-response/upload?kind=manifest&name=m.csv", b"")[0], 409)
            self.assertEqual(call(server, "GET", "/api/gene-response/view?gene=GENE1")[0], 409)

            status, state = call(server, "POST", "/api/gene-response/upload?kind=manifest&name=m.csv", manifest())
            self.assertEqual((status, state["ready"], state["measurements"]), (200, False, 12))
            status, state = call(server, "POST", "/api/gene-response/upload?kind=expression&name=e.csv", expression())
            self.assertEqual((status, state["ready"], state["genes"]), (200, True, 2))
            status, state = call(server, "POST", "/api/gene-response/upload?kind=candidates&name=c.csv", CANDIDATES)
            self.assertEqual((status, state["candidates"]), (200, 5))
            stored = Path(state["files"]["manifest"]["stored"])           # the upload stays under the work directory
            self.assertTrue(stored.exists())
            self.assertIn(Path(tmp).resolve(), stored.resolve().parents)
            self.assertEqual(stored.read_bytes(), manifest())
            self.assertEqual(len(list(stored.parent.iterdir())), 3)       # the refused uploads were not kept

            status, view = call(server, "GET", "/api/gene-response/view?patient=P01&intervention=vaccine%20V"
                                               "&time_point=week%2012&population=tumor%20B&gene=GENE1&scope=one")
            self.assertEqual(status, 200)
            self.assertEqual(view, json.loads(json.dumps(loaded().view(
                patient="P01", intervention="vaccine V", time_point="week 12", population="tumor B", gene="GENE1"))))
            status, view = call(server, "GET", "/api/gene-response/view?patient=P03&population=tumor%20B&gene=GENE1")
            self.assertEqual(view["pairs"][0]["rna"]["follow_up_status"], "follow-up unavailable")
            status, view = call(server, "GET", "/api/gene-response/view?population=tumor%20B&gene=GENE1&scope=all")
            self.assertEqual(view["summary"]["patients_listed"], 4)
            status, refused = call(server, "GET", "/api/gene-response/view?gene=NOPE")
            self.assertEqual(status, 409)
            self.assertIn("not in the uploaded expression file", refused["error"])
            self.assertEqual(call(server, "GET", "/api/gene-response/genes?q=gene")[1], {"genes": ["GENE1", "gene2"]})

            status, _ = call(server, "POST", "/api/gene-response/clear", headers={"X-QHL-Workspace": None})
            self.assertEqual(status, 403)                                 # a cross-site form cannot post
            self.assertTrue(call(server, "GET", "/api/gene-response/state")[1]["ready"])

            log = json.dumps(call(server, "GET", "/api/state")[1]["log"])  # the log names files, not their contents
            self.assertIn("Gene response: manifest file m.csv read.", log)
            self.assertNotIn("GENEA", log)

            status, state = call(server, "POST", "/api/reset", b"{}")     # a new session starts without the uploads
            self.assertEqual(status, 200)
            self.assertFalse(call(server, "GET", "/api/gene-response/state")[1]["ready"])

    def test_the_public_example_loads_and_its_files_can_be_downloaded(self):
        with tempfile.TemporaryDirectory() as tmp, serving(Path(tmp)) as server:
            status, state = call(server, "POST", "/api/gene-response/example", b"{}")
            self.assertEqual((status, state["ready"], len(state["patients"])), (200, True, 9))
            self.assertEqual(state["suggested"], {"patient": "LPL-003", "population": "tumor plasma-like", "gene": "IGF1"})
            status, view = call(server, "GET", "/api/gene-response/view?patient=LPL-001&population=tumor%20mature%20B&gene=FOS")
            self.assertEqual(view["pairs"][0]["rna"]["signed_change"], -1.895)
            for name in ("manifest.csv", "expression.csv", "candidates.csv"):
                status, data = call(server, "GET", f"/gene-response/example/{name}", raw=True)
                self.assertEqual(status, 200)
                self.assertEqual(data, (gr.EXAMPLE_DIR / name).read_bytes())
            self.assertEqual(call(server, "GET", "/gene-response/example/..%2F..%2Fsrc%2Fworkspace.py")[0], 404)
            status, state = call(server, "POST", "/api/gene-response/clear", b"{}")
            self.assertEqual((status, state["ready"]), (200, False))


if __name__ == "__main__":
    unittest.main()
