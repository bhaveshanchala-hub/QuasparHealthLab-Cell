"""Checks for the published experiment (src/published_example.py and "Load published experiment").

The experiment is real, public GDSC2 release 8.5 data committed under
``examples/published``. These checks run on a fresh clone: no research weights,
no raw file, no saved labels and no network. They show that the committed
readings give the committed numbers by two independent computations, that the
workspace shows those numbers and labels every prediction "unavailable" without
the frozen weights (never the synthetic demonstration model), that 1536-well
plates are read, that the published session is marked not blinded while new
sessions stay blinded, and that the walkthrough states what explains the pair
and what does not. Checks against the source file, the saved labels and the
frozen checkpoints run in ``python src/published_example.py check`` when those
files are on the machine.
"""

import csv
import http.client
import json
import math
import sys
import tempfile
import threading
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import published_example as pe  # noqa: E402
import workspace as ws  # noqa: E402
import workspace_intake as wi  # noqa: E402

TMP = None
SYNTHETIC = None
RECORD = None


def setUpModule():
    global TMP, SYNTHETIC, RECORD
    TMP = tempfile.TemporaryDirectory()
    SYNTHETIC = ws.load_models("synthetic-demo", work_dir=Path(TMP.name) / "work")
    RECORD = pe.load_experiment(pe.EXAMPLE_DIR)


def tearDownModule():
    TMP.cleanup()


def session(name):
    return ws.load_published(SYNTHETIC, Path(TMP.name) / "sessions" / name)


class CommittedFiles(unittest.TestCase):
    def test_record_lists_every_file_with_its_hash_and_refuses_an_edited_file(self):
        self.assertEqual(RECORD["format"], pe.EXPERIMENT_FORMAT)
        self.assertEqual({e["name"] for e in RECORD["files"].values()},
                         {"talazoparib.smi", "samples.csv", "plate-map.csv", "outcomes.csv"})
        with tempfile.TemporaryDirectory() as tmp:
            for path in pe.EXAMPLE_DIR.iterdir():
                (Path(tmp) / path.name).write_bytes(path.read_bytes())
            (Path(tmp) / "outcomes.csv").write_text((pe.EXAMPLE_DIR / "outcomes.csv").read_text().replace(
                "40329", "40330"), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "outcomes.csv differs"):
                pe.load_experiment(tmp)

    def test_selection_came_first_and_names_the_same_pair_drug_and_dose(self):
        selection = json.loads(pe.SELECTION_PATH.read_text(encoding="utf-8"))
        self.assertEqual(RECORD["selection"]["sha256"], pe.kb.sha256_file(pe.SELECTION_PATH))
        self.assertIn("before any outcome or prediction", selection["status"])
        self.assertEqual([c["name"] for c in RECORD["cells"]],
                         [selection["chosen_pair"]["high_biomarker"]["cell_line_name"],
                          selection["chosen_pair"]["low_biomarker"]["cell_line_name"]])
        self.assertEqual(RECORD["dose"]["concentration_as_released"], selection["step3_dose"]["gdsc_conc_text"])
        self.assertEqual(RECORD["compound"]["prism_broad_id"], selection["compound"]["prism_broad_id"])
        self.assertNotIn("CTRP", json.dumps(RECORD["study"]["registry_id"]))

    def test_only_the_pair_drug_wells_and_their_plates_controls_are_committed(self):
        with open(pe.EXAMPLE_DIR / "plate-map.csv", newline="", encoding="utf-8") as handle:
            layout = list(csv.DictReader(handle))
        drug = [r for r in layout if not r["control"]]
        self.assertEqual(len(drug), 5)
        self.assertEqual({r["compound"] for r in drug}, {"talazoparib"})
        self.assertEqual({r["control"] for r in layout}, {"", "vehicle", "blank"})
        per_plate = {p["barcode"]: p["controls"] for p in RECORD["plates"]}
        for barcode, controls in per_plate.items():
            rows = [r for r in layout if r["plate"] == barcode]
            self.assertEqual(sum(r["control"] == "vehicle" for r in rows), controls["vehicle_wells"])
            self.assertEqual(sum(r["control"] == "blank" for r in rows), controls["blank_wells"])
        self.assertTrue(all(r["notes"].startswith("GDSC2 8.5 POSITION ") for r in layout))

    def test_independent_recompute_gives_the_recorded_numbers(self):
        plates, _layout, _values = pe._read_committed(pe.EXAMPLE_DIR, RECORD)
        measured = pe.measure_plates(plates, RECORD["rule"]["floor_log2"])
        recorded = {p["barcode"]: p for p in RECORD["plates"]}
        for plate, m in zip(plates, measured):
            self.assertAlmostEqual(m["log2"], recorded[plate["barcode"]]["log2"], places=12)
        for cell in RECORD["cells"]:
            values = [m for p, m in zip(plates, measured) if p["sample"] == cell["name"]]
            self.assertAlmostEqual(pe.collapse(values)["log2"], cell["expected"]["log2"], places=12)
        a, b = RECORD["cells"]
        self.assertAlmostEqual(a["expected"]["log2"] - b["expected"]["log2"], RECORD["expected"]["A_minus_B"]["log2"],
                               places=12)

    def test_source_positions_map_to_1536_well_names(self):
        self.assertEqual([pe.well_of_position(p) for p in (1, 48, 49, 608, 1249, 1536)],
                         ["A01", "A48", "B01", "M32", "AA01", "AF48"])
        with self.assertRaises(ValueError):
            pe.well_of_position(1537)

    def test_two_plates_take_the_mean_of_their_log2_values_as_the_median(self):
        self.assertAlmostEqual(pe.collapse([{"log2": -0.5}, {"log2": -0.1}])["log2"], -0.3)
        self.assertAlmostEqual(pe.collapse([{"log2": -0.5}, {"log2": -0.1}, {"log2": 0.2}])["log2"], -0.1)


class PlateFormats(unittest.TestCase):
    def test_1536_well_plates_are_read_and_drawn_with_32_rows_and_48_columns(self):
        plates = wi.parse_plate_map(pe.EXAMPLE_DIR / "plate-map.csv")
        self.assertEqual(len(plates), 5)
        self.assertTrue(all((p["format"], p["rows"], p["columns"]) == (1536, 32, 48) for p in plates))
        self.assertEqual(wi.parse_well("af48")[2], "AF48")
        self.assertEqual(wi.parse_well("Q1")[:2], (16, 0))
        for bad in ("AG01", "A49", "B A1", "BA1"):
            self.assertIsNone(wi.parse_well(bad), bad)


class PublishedSession(unittest.TestCase):
    def test_without_weights_measurements_are_shown_and_every_prediction_is_unavailable(self):
        state = session("no-weights").state()
        self.assertEqual(state["models"]["kind"], "unavailable")
        self.assertFalse(state["models"]["synthetic"])
        self.assertEqual(state["drugs"][0]["status"], "weights_unavailable")
        for condition in state["conditions"]:
            self.assertEqual({p["status"] for p in condition["predicted"].values()}, {"unavailable"})
            self.assertTrue(all(p["checkpoint"] is None for p in condition["predicted"].values()))
        shown = {c["sample"]: c["measured"]["viability"] for c in state["conditions"]}
        for cell in RECORD["cells"]:
            self.assertAlmostEqual(shown[cell["name"]]["value"], cell["expected"]["log2"], places=12)
            self.assertAlmostEqual(shown[cell["name"]]["percent_of_vehicle"], cell["expected"]["percent_of_vehicle"],
                                   places=9)
            self.assertEqual(shown[cell["name"]]["n_plates"], len(cell["plates"]))
        self.assertEqual(state["measurement_rule"]["id"], ws.RULE_REGISTERED)
        rows = ws.prediction_rows(session("rows").compute())
        self.assertTrue(rows and all(r["status"] == "unavailable" and r["prediction"] is None for r in rows))

    def test_the_synthetic_model_is_never_used_for_real_data(self):
        self.assertTrue(SYNTHETIC.synthetic)
        published = session("not-synthetic")
        self.assertIsInstance(published.models, ws.UnavailableModels)
        self.assertNotIn("SYNTHETIC", json.dumps(published.state()["models"]))

    def test_published_session_is_not_blinded_and_its_inputs_are_locked(self):
        s = session("locked")
        self.assertFalse(s.blinded)
        self.assertFalse(s.acceptance["sealed_before_outcomes"])
        with self.assertRaises(ws.WorkspaceRefused):
            s.set_mode(True)
        with self.assertRaises(ws.WorkspaceRefused):
            s.set_samples(b"sample_code,sample_type,tissue,donor_code\nX,cell line,Lung,D\n", "x.csv")
        self.assertIn("Not blinded", s.state()["published"]["blinding"])

    def test_walkthrough_answers_the_four_questions(self):
        walk = session("walk").state()["published"]
        a, b = RECORD["cells"]
        self.assertEqual([c["name"] for c in walk["q1"]["cells"]], [a["name"], b["name"]])
        self.assertEqual(walk["q1"]["study"]["url"], pe.RAW_URL)
        self.assertIn("SIDM00652", walk["q1"]["cells"][0]["links"]["cell_model_passports"])
        q2 = walk["q2"]
        self.assertAlmostEqual(q2["difference"]["log2"], RECORD["expected"]["A_minus_B"]["log2"], places=12)
        self.assertAlmostEqual(q2["difference"]["percentage_points"],
                               a["expected"]["percent_of_vehicle"] - b["expected"]["percent_of_vehicle"], places=9)
        self.assertEqual(q2["sentence"], "At 10 nM talazoparib for 4 days, NCI-H146 kept 74% of its DMSO-control "
                                         "signal and NCI-H1105 kept 93%, so NCI-H146 was inhibited more, by 18.8 "
                                         "percentage points.")
        for text in ("NC-1", "blank", "NC-0"):
            self.assertIn(text, q2["controls"])
        self.assertIn("median across plates", q2["replicates"])
        self.assertIn("nothing here is a collapsed value", q2["collapsed"])
        q3 = walk["q3"]
        self.assertFalse(q3["available"])
        self.assertIn("Load synthetic example", q3["unavailable_note"])
        self.assertTrue(any("not_in_prism_split" in t for t in q3["training"]))
        self.assertTrue(any("466 GDSC2 development donors" in t for t in q3["training"]))
        q4 = walk["q4"]
        self.assertEqual(q4["association"]["id"], "B05")
        self.assertEqual(q4["association"]["gene"], "SLFN11")
        self.assertFalse(q4["explains_pair"])
        self.assertTrue(q4["explanation"][0].startswith("No."))
        self.assertIsNone(q4["model_use"])
        self.assertIn("not installed", q4["model_use_note"])
        self.assertEqual(q4["published_for_pair"]["rows"]["NCI-H1105"]["ic50_nM"], 6.54)
        self.assertEqual(q4["published_for_pair"]["lower_ic50"], "NCI-H1105")

    def test_verdict_follows_the_data_not_a_fixed_sentence(self):
        state = session("flip").state()
        flipped = json.loads(json.dumps(state))
        for condition in flipped["conditions"]:       # pretend the high-SLFN11 line was the more inhibited one
            v = condition["measured"]["viability"]
            v["value"], v["percent_of_vehicle"] = -v["value"], 100.0 * 2.0 ** -v["value"]
        walk = pe.walkthrough(RECORD, flipped)
        self.assertTrue(walk["q4"]["explains_pair"])
        self.assertFalse(walk["q4"]["explanation"][0].startswith("No."))
        self.assertTrue(walk["q2"]["sentence"].startswith("At 10 nM talazoparib for 4 days, NCI-H1105 kept"))

    def test_registered_rule_needs_ten_control_wells(self):
        s = ws.Session(ws.UnavailableModels(), Path(TMP.name) / "sessions" / "few", blinded=False)
        s.measurement_rule = ws.RULE_REGISTERED
        s.set_samples(b"sample_code,sample_type,tissue,donor_code\nS1,cell line,Lung,D1\n", "s.csv")
        plate = ["plate,well,sample,compound,concentration,unit,exposure,control,replicate",
                 "P1,A01,S1,X,1,uM,72,,1"] + [f"P1,B{c:02d},S1,DMSO,,,72,vehicle," for c in range(1, 10)] + \
                [f"P1,C{c:02d},,,,,72,blank," for c in range(1, 12)]
        s.set_plate(("\n".join(plate) + "\n").encode(), "p.csv")
        outcomes = ["plate,well,value,readout,unit", "P1,A01,500,viability,RLU"] + \
                   [f"P1,B{c:02d},1000,viability,RLU" for c in range(1, 10)] + \
                   [f"P1,C{c:02d},10,viability,RLU" for c in range(1, 12)]
        s.set_outcomes(("\n".join(outcomes) + "\n").encode(), "o.csv")
        measured = s.compute()["conditions"][0]["measured"]
        self.assertIsNone(measured["viability"])
        self.assertIn("no usable well", measured["viability_note"])
        well = s.state()["plates"][0]["wells"][0]["measurements"][0]
        self.assertIn("fewer than 10", well["method"])


class Server(unittest.TestCase):
    def call(self, server, method, path, body=None):
        port = server.server_address[1]
        connection = http.client.HTTPConnection("127.0.0.1", port, timeout=60)
        try:
            data = json.dumps(body or {}).encode() if method == "POST" else b""
            connection.request(method, path, body=data, headers={"Host": f"127.0.0.1:{port}", "X-QHL-Workspace": "1"})
            response = connection.getresponse()
            payload = response.read()
            return response.status, payload
        finally:
            connection.close()

    def test_load_published_then_new_session_is_blinded_and_the_synthetic_example_is_separate(self):
        server = ws.make_server(SYNTHETIC, "127.0.0.1", 0, work_dir=Path(TMP.name) / "server", blinded=True)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            status, payload = self.call(server, "POST", "/api/published")
            state = json.loads(payload)
            self.assertEqual(status, 200)
            self.assertEqual((state["models"]["kind"], state["mode"]["blinded"]), ("unavailable", False))
            self.assertIsNotNone(state["published"])
            status, payload = self.call(server, "POST", "/api/reset")
            state = json.loads(payload)
            self.assertEqual((state["mode"]["blinded"], state["published"], state["models"]["kind"]),
                             (True, None, "synthetic-demo"))
            self.call(server, "POST", "/api/published")
            status, payload = self.call(server, "POST", "/api/example", {"variant": "complete"})
            state = json.loads(payload)
            self.assertTrue(state["mode"]["blinded"] and state["mode"]["acceptance"]["sealed_before_outcomes"])
            self.assertIsNone(state["published"])
            status, payload = self.call(server, "GET", "/api/examples")
            listing = json.loads(payload)
            names = [f["name"] for f in listing["published"]]
            self.assertEqual(set(names), {"talazoparib.smi", "samples.csv", "plate-map.csv", "outcomes.csv",
                                          "experiment.json"})
            for name in names:
                status, data = self.call(server, "GET", f"/published/{name}")
                self.assertEqual((status, data), (200, (pe.EXAMPLE_DIR / name).read_bytes()))
            self.assertEqual(self.call(server, "GET", "/published/..%2Fworkspace%2Fsamples.csv")[0], 404)
        finally:
            server.shutdown()
            server.server_close()
            thread.join(timeout=10)


class CommandLine(unittest.TestCase):
    def test_workspace_published_command_writes_the_page_numbers(self):
        import io
        from contextlib import redirect_stdout
        out = Path(TMP.name) / "cli"
        with redirect_stdout(io.StringIO()):
            code = ws.main(["--models", "synthetic-demo", "--work-dir", str(Path(TMP.name) / "work"), "published",
                            "--out", str(out)])
        self.assertEqual(code, 0)
        walk = json.loads((out / "walkthrough.json").read_text(encoding="utf-8"))
        self.assertAlmostEqual(walk["q2"]["a"]["measured"]["value"], RECORD["cells"][0]["expected"]["log2"],
                               places=12)
        with open(out / "predictions.csv", newline="", encoding="utf-8") as handle:
            self.assertEqual({r["status"] for r in csv.DictReader(handle)}, {"unavailable"})

    def test_check_passes_its_first_step_and_reports_missing_inputs_as_not_run(self):
        import io
        from contextlib import redirect_stdout
        from unittest import mock
        buffer = io.StringIO()
        with mock.patch.object(pe, "LABELS_PATH", Path(TMP.name) / "absent-labels.csv.gz"), \
                mock.patch.object(ws, "frozen_paths", lambda *a, **k: None), redirect_stdout(buffer):
            code = pe.main(["check", "--raw", str(Path(TMP.name) / "absent.zip")])
        report = json.loads(buffer.getvalue())
        self.assertEqual(code, 0)
        results = [v["result"] for v in report.values()]
        self.assertEqual(results, ["passed", "not run", "not run", "not run"])
        self.assertTrue(math.isfinite(report["1. committed readings give the committed numbers"]["detail"][
            "A_minus_B_log2"]))


if __name__ == "__main__":
    unittest.main(verbosity=1)
