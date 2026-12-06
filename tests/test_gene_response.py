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
# P01: one candidate, two follow-up time points. P02: two candidates given together; the plasma share rises while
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


CANDIDATES = (
    "candidate_id,intervention,source_gene_or_alteration,patient_id,recognition_assay,recognition_result,recognition_source\n"
    "C1,vaccine V,GENEA p.V600E,P01,IFN-gamma ELISpot,positive (synthetic),lab record R1\n"
    "C2A,vaccine V,GENEB frameshift,P02,IFN-gamma ELISpot,negative (synthetic),lab record R2\n"
    "C2B,vaccine V,GENEC fusion,P02,,,\n"
    "C3,vaccine V,GENED p.G12D,P03,,,\n").encode()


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
        self.assertEqual((state["measurements"], state["genes"], state["candidates"]), (12, 2, 4))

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
    def test_one_delivered_candidate_is_linked_with_its_recognition_evidence(self):
        c = loaded().view(patient="P01", gene="GENE1")["candidates"]
        self.assertTrue(c["supplied"])
        self.assertEqual(c["linked_candidate"], "C1")
        self.assertEqual(c["attached_to"], "the one candidate this intervention delivered")
        self.assertIn("does not show that the intervention caused it", c["statement"])
        row = c["rows"][0]
        self.assertEqual((row["candidate_id"], row["source_gene_or_alteration"]), ("C1", "GENEA p.V600E"))
        self.assertEqual((row["recognition_assay"], row["recognition_result"], row["recognition_source"]),
                         ("IFN-gamma ELISpot", "positive (synthetic)", "lab record R1"))
        self.assertEqual(row["recognition"], "measured (as supplied by the lab)")

    def test_candidates_given_together_attach_the_observation_to_the_vaccine_as_a_whole(self):
        c = loaded().view(patient="P02", population="tumor plasma", gene="GENE1")["candidates"]
        self.assertEqual([r["candidate_id"] for r in c["rows"]], ["C2A", "C2B"])
        self.assertEqual(c["attached_to"], "the vaccine as a whole")
        self.assertNotIn("linked_candidate", c)
        self.assertIn("cannot tell their effects apart", c["statement"])
        self.assertEqual(c["rows"][1]["recognition"], "none supplied")
        self.assertIsNone(c["rows"][1]["recognition_result"])

    def test_across_patients_nothing_is_linked_to_a_single_candidate(self):
        c = loaded().view(population="tumor B", gene="GENE1", scope="all")["candidates"]
        self.assertEqual(c["attached_to"], "the vaccine as a whole")
        self.assertNotIn("linked_candidate", c)
        self.assertEqual(len(c["rows"]), 4)
        self.assertIn("Several candidates were given together", c["statement"])

    def test_without_a_follow_up_there_is_no_response_to_attach(self):
        c = loaded().view(patient="P03", population="tumor B", gene="GENE1")["candidates"]
        self.assertEqual([r["candidate_id"] for r in c["rows"]], ["C3"])
        self.assertNotIn("linked_candidate", c)
        self.assertEqual(c["attached_to"], "nothing yet")

    def test_a_candidate_for_every_patient_counts_as_given_with_the_patients_own(self):
        shared = CANDIDATES + b"C0,vaccine V,shared adjuvant antigen,,,,\n"
        c = loaded(shared).view(patient="P01", gene="GENE1")["candidates"]
        self.assertEqual([r["candidate_id"] for r in c["rows"]], ["C1", "C0"])
        self.assertEqual(c["attached_to"], "the vaccine as a whole")
        self.assertNotIn("linked_candidate", c)

    def test_no_table_and_no_candidate_for_the_patient(self):
        c = loaded(None).view(patient="P01", gene="GENE1")["candidates"]
        self.assertFalse(c["supplied"])
        c = loaded().view(patient="P04", population="tumor B", gene="GENE1")["candidates"]
        self.assertEqual((c["rows"], c["attached_to"]), ([], "the intervention"))

    def test_more_than_ten_candidates_and_unknown_interventions_are_refused(self):
        header = CANDIDATES.split(b"\n")[0]
        eleven = header + b"\n" + b"".join(f"K{i},vaccine V,GENE{i} variant,P01,,,\n".encode() for i in range(11))
        with self.assertRaises(gr.GeneResponseRefused) as caught:
            loaded(eleven)
        self.assertIn("up to 10", str(caught.exception))
        self.assertEqual(gr.MAX_CANDIDATES, 10)
        ten = header + b"\n" + b"".join(f"K{i},vaccine V,GENE{i} variant,P01,,,\n".encode() for i in range(10))
        self.assertEqual(loaded(ten).state()["candidates"], 10)
        with self.assertRaises(gr.GeneResponseRefused) as caught:
            loaded(header + b"\nC9,another vaccine,GENEZ variant,P01,,,\n")
        self.assertIn("not in the manifest", str(caught.exception))
        with self.assertRaises(gr.GeneResponseRefused):
            loaded(header + b"\nC9,vaccine V,GENEZ variant,P01,,,\nC9,vaccine V,GENEY variant,P01,,,\n")
        with self.assertRaises(gr.GeneResponseRefused):
            loaded(header.replace(b"recognition_source", b"clinician_name") + b"\nC9,vaccine V,GENEZ,P01,,,x\n")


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
        one = self.data.view(patient="LPL-003", population="tumor plasma-like", gene="IGF1")["candidates"]
        self.assertEqual(one["linked_candidate"], "IDIOTYPE-LPL-003")
        everyone = self.data.view(population="tumor plasma-like", gene="IGF1", scope="all")["candidates"]
        self.assertNotIn("linked_candidate", everyone)
        self.assertIn("Each patient received a different candidate", everyone["statement"])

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
            self.assertEqual((status, state["candidates"]), (200, 4))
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
