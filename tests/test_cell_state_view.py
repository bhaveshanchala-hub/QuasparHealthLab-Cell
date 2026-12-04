#!/usr/bin/env python3
"""Synthetic tests for the workspace's cell-state view: no Tahoe files, no network.

The view must show measured and predicted change side by side with their labels, count the cells and the
independently treated wells behind every number, refuse conditions that are not eligible, fall back to the
committed example in a fresh clone, and never fit anything.
"""

import gzip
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

import cell_state_view as cv  # noqa: E402

BINS = 40


def block(n, s, g2m, und=0):
    hist = [0] * BINS
    hist[10] = n
    return {"n": n, "G1": n - s - g2m - und, "S": s, "G2M": g2m, "Undecided": und,
            "hist_s": list(hist), "hist_g2m": list(hist)}


def synthetic(directory):
    """Two plates; drug X at 1 µM on line L1 (supported) and on L2 (not supported); vehicle wells on both."""
    rows = []
    for plate, vwells in (("plate1", ["v1a", "v1b"]), ("plate2", ["v2a"])):
        for line in ("L1", "L2"):
            for w in vwells:
                rows.append({"sample": w, "plate": plate, "drug": "DMSO_TF", "dose_uM": 0.0, "vehicle": True,
                             "cell_line": line, **block(200, 50, 50)})
    rows += [
        {"sample": "t1", "plate": "plate1", "drug": "X", "dose_uM": 1.0, "vehicle": False, "cell_line": "L1",
         **block(300, 15, 15)},
        {"sample": "t2", "plate": "plate2", "drug": "X", "dose_uM": 1.0, "vehicle": False, "cell_line": "L1",
         **block(150, 15, 0)},
        {"sample": "t1", "plate": "plate1", "drug": "X", "dose_uM": 1.0, "vehicle": False, "cell_line": "L2",
         **block(120, 30, 30)},
        {"sample": "t3", "plate": "plate2", "drug": "X", "dose_uM": 1.0, "vehicle": False, "cell_line": "L1",
         **block(3, 1, 0)},                                  # too few cells: not an eligible condition
        {"sample": "t3", "plate": "plate2", "drug": "X", "dose_uM": 1.0, "vehicle": False, "cell_line": "L2",
         **block(40, 4, 4)},
    ]
    preds = [
        {"sample": "t1", "plate": "plate1", "drug": "X", "dose_uM": 1.0, "cell_line": "L1", "n_treated": 300,
         "n_vehicle": 800, "measured_delta_pp": -40.0, "covered": True, "training_conditions": 12,
         "training_wells": 9, "training_plates": 1, "training_cell_lines": 12, "target_line_in_training": False,
         "baseline": 0.5, "replicate_delta_pp": -40.0, "M0_no_change": 0.0, "M1_drug_dose": -30.0,
         "M2_drug_dose_composition": -35.0, "M2b_slope": -33.0},
        {"sample": "t2", "plate": "plate2", "drug": "X", "dose_uM": 1.0, "cell_line": "L1", "n_treated": 150,
         "n_vehicle": 400, "measured_delta_pp": -40.0, "covered": True, "training_conditions": 12,
         "baseline": 0.5, "replicate_delta_pp": -40.0, "M0_no_change": 0.0, "M1_drug_dose": -28.0,
         "M2_drug_dose_composition": -31.0, "M2b_slope": -30.0},
        {"sample": "t1", "plate": "plate1", "drug": "X", "dose_uM": 1.0, "cell_line": "L2", "n_treated": 120,
         "n_vehicle": 800, "measured_delta_pp": -6.0, "covered": False, "training_conditions": 2,
         "baseline": None, "replicate_delta_pp": None, "M0_no_change": None, "M1_drug_dose": None,
         "M2_drug_dose_composition": None, "M2b_slope": None},
    ]
    with gzip.open(directory / "conditions.json.gz", "wt") as f:
        json.dump({"meta": {}, "rows": rows}, f)
    with gzip.open(directory / "predictions.json.gz", "wt") as f:
        json.dump(preds, f)
    result = {"primary": {"decision": "synthetic", **{m: {"value": 1.0, "interval_95": [0.5, 1.5]} for m in cv.MODELS}},
              "counts": {"covered_conditions": 2}, "profiles": {"analyzed": 1234}}
    (directory / "result.json").write_text(json.dumps(result))
    return directory


def example_file(directory):
    """A committed-example file of the shape `cell_state.py example` writes."""
    ex = {"drug": "X", "dose_uM": 1.0, "cell_line": "L1", "cell_name": "Line one",
          "histogram_edges": [round(-0.6 + 0.05 * i, 10) for i in range(BINS + 1)],
          "experiments": [
              {"plate": "plate1", "treated_well": "t1", "vehicle_wells": ["v1a", "v1b"],
               "treated": block(300, 15, 15), "vehicle": block(400, 100, 100),
               "held_out_prediction": {"measured_delta_pp": -40.0, "covered": True, "training_conditions": 12,
                                       "baseline": 0.5, "replicate_delta_pp": -40.0, "M0_no_change": 0.0,
                                       "M1_drug_dose": -30.0, "M2_drug_dose_composition": -35.0,
                                       "M2b_slope": -33.0}}]}
    path = directory / "example.json"
    path.write_text(json.dumps(ex))
    return path


class LocalData(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = synthetic(Path(cls.tmp.name))
        cls.data = cv.CellStateData(d / "conditions.json.gz", d / "predictions.json.gz", d / "none.json",
                                    d / "result.json")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_options_list_conditions_and_which_are_supported(self):
        o = self.data.options()
        self.assertEqual(o["source"], "local")
        self.assertEqual(o["import_commands"], [])
        by_line = {c["cell_line"]: c for c in o["conditions"]}
        self.assertEqual(set(by_line), {"L1", "L2"})
        self.assertTrue(by_line["L1"]["supported"])
        self.assertFalse(by_line["L2"]["supported"])
        self.assertEqual((by_line["L1"]["treated_wells"], by_line["L1"]["plates"], by_line["L1"]["treated_cells"]),
                         (2, 2, 450))
        self.assertEqual((o["n_conditions"], o["n_supported"]), (2, 1))
        self.assertEqual(o["benchmark"]["profiles_analyzed"], 1234)
        self.assertIn("RNA-derived state estimate", o["state_label"])

    def test_view_counts_cells_and_wells_and_keeps_measured_apart_from_predicted(self):
        v = self.data.view("X", "1", "L1")
        s = v["summary"]
        self.assertEqual((s["treated_wells"], s["plates"], s["vehicle_wells"]), (2, 2, 3))
        self.assertEqual((s["treated_cells"], s["vehicle_cells"]), (450, 400 + 200))
        e1, e2 = v["experiments"]
        self.assertEqual(e1["vehicle_wells"], ["v1a", "v1b"])
        self.assertAlmostEqual(e1["cycling_vehicle"], 0.5)
        self.assertAlmostEqual(e1["cycling_treated"], 0.1)
        self.assertEqual(e1["measured_delta_pp"], -40.0)
        self.assertEqual(e1["predicted_delta_pp"]["M2_drug_dose_composition"], -35.0)
        self.assertAlmostEqual(e1["absolute_error_pp"]["M2_drug_dose_composition"], 5.0)
        self.assertAlmostEqual(e1["absolute_error_pp"]["M0_no_change"], 40.0)
        self.assertEqual((e1["training"]["wells"], e1["training"]["plates"]), (9, 1))
        self.assertFalse(e1["training"]["target_line_in_training"])
        self.assertAlmostEqual(s["absolute_error_pp_mean"]["M1_drug_dose"], 11.0)
        self.assertIn("parallel vehicle controls", v["vehicle_label"])
        self.assertIn("not in training", v["training_status"]["condition"])
        self.assertIn("in training: 12 conditions", e1["training_status"]["compound_and_dose"])
        self.assertEqual(e1["prediction_status"]["M2_drug_dose_composition"], "held-out prediction")
        self.assertEqual(e2["vehicle"]["n"], 200)
        self.assertAlmostEqual(s["predicted_delta_pp_mean"]["M2_drug_dose_composition"], -33.0)
        self.assertAlmostEqual(s["measured_delta_pp_mean"], -40.0)
        self.assertEqual(len(v["histogram_edges"]), BINS + 1)
        self.assertEqual(len(e1["treated"]["hist_s"]), BINS)
        self.assertIn("349e2a55f5538a3e73b32a06c6bdd8e9e87011e8", v["release_link"])

    def test_condition_without_held_out_support_shows_measurements_only(self):
        v = self.data.view("X", 1.0, "L2")
        self.assertFalse(v["supported"])
        self.assertTrue(all(p is None for p in v["summary"]["predicted_delta_pp_mean"].values()))
        e = v["experiments"][0]
        self.assertEqual(e["treated"]["n"], 120)
        # no change needs no training: shown with its error, labelled as outside the benchmark
        self.assertEqual(e["predicted_delta_pp"]["M0_no_change"], 0.0)
        self.assertAlmostEqual(e["absolute_error_pp"]["M0_no_change"], 6.0)
        self.assertIn("outside the registered benchmark", e["prediction_status"]["M0_no_change"])
        for m in ("M1_drug_dose", "M2_drug_dose_composition", "M2b_slope"):
            self.assertIsNone(e["predicted_delta_pp"][m])
            self.assertIsNone(e["absolute_error_pp"][m])
            self.assertIn("withheld: 2 training condition(s)", e["prediction_status"][m])
        self.assertIn("in training: 2 conditions", e["training_status"]["compound_and_dose"])   # below the five needed
        self.assertIsNone(v["summary"]["absolute_error_pp_mean"]["M0_no_change"])   # benchmark means: covered only

    def test_treated_wells_that_are_not_eligible_are_listed_with_the_reason(self):
        v = self.data.view("X", "1", "L1")
        self.assertEqual(v["summary"]["not_eligible_treated_wells"], 1)
        (n,) = v["not_eligible"]
        self.assertEqual((n["plate"], n["treated_well"], n["treated_cells"]), ("plate2", "t3", 3))
        self.assertEqual((n["well_profiles_all_lines"], n["well_cell_lines"]), (43, 2))
        self.assertEqual((n["vehicle_wells"], n["vehicle_cells"]), (["v2a"], 200))
        self.assertIn("3 treated profile(s) of this line in the well (at least 100 needed)", n["reason"])
        self.assertNotIn("t3", [e["treated_well"] for e in v["experiments"]])

    def test_command_line_prints_the_tab_json(self):
        import contextlib
        import io
        saved = cv.CellStateData.__init__.__defaults__
        d = Path(self.tmp.name)
        cv.CellStateData.__init__.__defaults__ = (d / "conditions.json.gz", d / "predictions.json.gz",
                                                  d / "none.json", d / "result.json")
        try:
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                code = cv.main(["--drug", "X", "--dose", "1", "--line", "L2"])
            v = json.loads(out.getvalue())
            self.assertEqual(code, 0)
            self.assertEqual(v["experiments"][0]["predicted_delta_pp"]["M0_no_change"], 0.0)
            self.assertNotIn("hist_s", v["experiments"][0]["treated"])
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                code = cv.main(["--drug", "X", "--dose", "9", "--line", "L1"])
            self.assertEqual(code, 2)
            self.assertIn("refused", json.loads(out.getvalue()))
        finally:
            cv.CellStateData.__init__.__defaults__ = saved

    def test_ineligible_condition_and_bad_dose_are_refused(self):
        with self.assertRaises(cv.ViewRefused):
            self.data.view("X", "2", "L1")
        with self.assertRaises(cv.ViewRefused):
            self.data.view("Y", "1", "L1")
        with self.assertRaises(cv.ViewRefused):
            self.data.view("X", "one", "L1")


class FreshClone(unittest.TestCase):
    def test_example_fallback_rebuilds_the_committed_example(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            data = cv.CellStateData(d / "missing.gz", d / "missing2.gz", example_file(d), d / "no-result.json")
            o = data.options()
            self.assertEqual(o["source"], "example")
            self.assertEqual(o["import_commands"], cv.IMPORT_COMMANDS)
            self.assertIsNone(o["benchmark"])
            self.assertEqual([(c["drug"], c["cell_line"], c["supported"]) for c in o["conditions"]],
                             [("X", "L1", True)])
            v = data.view("X", "1.0", "L1")
            self.assertEqual(v["cell_name"], "Line one")
            self.assertEqual(v["experiments"][0]["vehicle_wells"], ["v1a", "v1b"])
            self.assertEqual(v["summary"]["vehicle_cells"], 400)
            self.assertEqual(v["experiments"][0]["predicted_delta_pp"]["M1_drug_dose"], -30.0)

    def test_no_data_is_reported_not_invented(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            data = cv.CellStateData(d / "a", d / "b", d / "c", d / "d")
            o = data.options()
            self.assertEqual((o["source"], o["conditions"]), ("none", []))
            with self.assertRaises(cv.ViewRefused):
                data.view("X", "1", "L1")


class Page(unittest.TestCase):
    def test_page_has_the_cell_state_tab_and_builds_charts_without_outside_requests(self):
        html = (ROOT / "src" / "workspace.html").read_text()
        for needle in ('id="tab-cellstate"', 'id="panel-cellstate"', "/api/cell-state/options",
                       "/api/cell-state/view", 'createElementNS("http://www.w3.org/2000/svg"'):
            self.assertIn(needle, html)
        self.assertNotIn("innerHTML", html)
        for needle in ("https://cdn", "<script src=", "fetch(\"http", "fetch('http"):
            self.assertNotIn(needle, html)


@contextmanager
def serving(data, work):
    import workspace as ws
    models = ws.load_models("synthetic-demo", work_dir=work)
    server = ws.make_server(models, "127.0.0.1", 0, work_dir=work)
    server.workspace.cell_state = data
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield server
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=10)


def get(server, path):
    port = server.server_address[1]
    c = http.client.HTTPConnection("127.0.0.1", port, timeout=60)
    try:
        c.request("GET", path, headers={"Host": f"127.0.0.1:{port}", "X-QHL-Workspace": "1"})
        r = c.getresponse()
        return r.status, json.loads(r.read().decode("utf-8"))
    finally:
        c.close()


class Routes(unittest.TestCase):
    def test_routes_serve_options_and_views_and_refuse_ineligible_conditions(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = synthetic(Path(tmp))
            data = cv.CellStateData(d / "conditions.json.gz", d / "predictions.json.gz", d / "x.json",
                                    d / "result.json")
            with serving(data, Path(tmp) / "work") as server:
                status, o = get(server, "/api/cell-state/options")
                self.assertEqual((status, o["n_conditions"]), (200, 2))
                status, v = get(server, "/api/cell-state/view?drug=X&dose=1&line=L1")
                self.assertEqual((status, v["summary"]["treated_wells"]), (200, 2))
                status, refused = get(server, "/api/cell-state/view?drug=X&dose=5&line=L1")
                self.assertEqual(status, 404)
                self.assertIn("not an eligible condition", refused["error"])
                status, _ = get(server, "/api/cell-state/view?drug=X&dose=&line=L1")
                self.assertEqual(status, 404)


if __name__ == "__main__":
    unittest.main()
