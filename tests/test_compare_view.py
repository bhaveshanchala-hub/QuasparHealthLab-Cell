"""Tests for the workspace's Compare tab (src/compare_view.py) and its routes and command line.

Everything here runs in a fresh clone: the synthetic demonstration checkpoint, the synthetic example files, the
committed published-experiment layout (no reading) and the committed two-line Tahoe example. Local caches are
pointed at empty paths so that a machine with the Tahoe import or the literature corpus gives the same results.
"""

from __future__ import annotations

import http.client
import json
import os
import subprocess
import sys
import tempfile
import threading
import unittest
import unittest.mock
import urllib.parse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import cell_state_view as csv_view  # noqa: E402
import compare_example as cx  # noqa: E402
import compare_view as cv  # noqa: E402
import literature_view as lit_view  # noqa: E402
import workspace as ws  # noqa: E402

TOPOTECAN = "topotecan (hydrochloride)"
TMP = MODELS = EXAMPLE = WORK = None


def setUpModule():
    global TMP, MODELS, EXAMPLE, WORK
    TMP = tempfile.TemporaryDirectory()
    WORK = Path(TMP.name) / "work"
    MODELS = ws.load_models("synthetic-demo", work_dir=WORK)
    EXAMPLE = Path(TMP.name) / "example"
    ws.write_example(MODELS, EXAMPLE)


def tearDownModule():
    TMP.cleanup()


def fresh_views():
    """The cell-state and literature views as a fresh clone has them: committed examples, no local import."""
    empty = Path(tempfile.mkdtemp(dir=TMP.name))
    return (csv_view.CellStateData(empty / "conditions.json.gz", empty / "predictions.json.gz"),
            lit_view.LiteratureData(index_path=empty / "index.json.gz", predictions_path=empty / "predictions.json.gz"))


def session(kind="none"):
    directory = Path(tempfile.mkdtemp(dir=TMP.name))
    if kind == "published":
        return ws.load_published(MODELS, directory, work_dir=WORK)
    s = ws.Session(MODELS, directory, True)
    if kind == "synthetic":
        ws.load_example(s, EXAMPLE, "complete")
    return s


def models_of(side):
    return [p["model"] for p in side["predictions"]]


class FreshClone(unittest.TestCase):
    def test_an_empty_session_opens_on_the_committed_two_line_example(self):
        cs, lit = fresh_views()
        o = cv.options(session().state(), cs, lit)
        self.assertEqual(o["default"], TOPOTECAN)
        self.assertEqual(o["cell_state"]["source"], "example")
        self.assertIn("examples/compare/tahoe-topotecan-bt474-sw480.json", o["cell_state"]["examples"])
        drugs = {d["id"]: d for d in o["drugs"]}
        self.assertTrue(drugs[TOPOTECAN]["comparable"])
        self.assertEqual([e["endpoint"] for e in drugs[TOPOTECAN]["endpoints"]], ["cycling"])
        # the single-line committed example is listed, and marked as one cell model only
        self.assertFalse(drugs["abemaciclib"]["comparable"])

    def test_the_committed_pair_matches_its_stored_phase_counts(self):
        cs, lit = fresh_views()
        v = cv.view(session().state(), cs, lit, TOPOTECAN)
        self.assertEqual(v["selection"]["endpoint"], "cycling")
        self.assertEqual((v["selection"]["a"], v["selection"]["b"]), ("CVCL_0179", "CVCL_0546"))
        self.assertEqual(v["selection"]["dose"], "0.5")
        example = json.loads(cx.OUT_PATH.read_text())
        self.assertTrue(cx.check()["ok"])
        recomputed = {}
        for r in cx.recompute(example):
            recomputed.setdefault(r["cell_line"], []).append(r["recomputed"])
        A, B = v["cells"]
        for side in (A, B):
            values = recomputed[side["id"]]
            self.assertAlmostEqual(side["measured"]["value"], sum(values) / len(values), places=9)
            self.assertEqual(sorted(p["measured"] for p in side["measured"]["plates"]), sorted(values))
        self.assertAlmostEqual(v["difference"]["measured"], A["measured"]["value"] - B["measured"]["value"], places=9)
        self.assertAlmostEqual(A["measured"]["value"], -0.858343, places=5)
        self.assertAlmostEqual(B["measured"]["value"], 11.698671, places=5)

    def test_the_cycling_view_shows_only_cell_state_models_in_percentage_points(self):
        cs, lit = fresh_views()
        v = cv.view(session().state(), cs, lit, TOPOTECAN)
        self.assertTrue(v["endpoint"]["measured_unit"].startswith("percentage points"))
        for side in v["cells"]:
            self.assertEqual(models_of(side), list(cv.CELL_MODELS))
            self.assertEqual(side["predictions"][0]["status"], "reference")   # M0 predicts no change; no training
            self.assertEqual(side["predictions"][0]["value"], 0.0)
            self.assertTrue(all(p["status"] == "predicted" for p in side["predictions"][1:]))
        self.assertFalse(set(v["difference"]["predictions"]) & set(cv.VIABILITY_MODELS))
        self.assertIn("never placed on one axis", v["separation"])

    def test_the_cycling_view_warns_of_plate_spread_and_shared_wells(self):
        cs, lit = fresh_views()
        cautions = " ".join(cv.view(session().state(), cs, lit, TOPOTECAN)["cautions"])
        self.assertIn("SW480 (CVCL_0546): its 2 plates differ by", cautions)
        self.assertIn("plate-repeatability.json", cautions)
        self.assertIn("same treated well", cautions)

    def test_the_source_and_literature_are_linked(self):
        cs, lit = fresh_views()
        v = cv.view(session().state(), cs, lit, TOPOTECAN)
        self.assertIn("Tahoe-100M", v["source"]["dataset"])
        self.assertTrue(any("349e2a55f5538a3e73b32a06c6bdd8e9e87011e8" in link["href"] for link in v["source"]["links"]))
        self.assertGreater(v["literature"]["counts"]["records"], 0)
        self.assertTrue(v["literature"]["records"])
        self.assertTrue(v["reproduce"])

    def test_the_published_experiment_before_import_shows_no_reading(self):
        cs, lit = fresh_views()
        state = session("published").state()
        o = cv.options(state, cs, lit)
        self.assertEqual(o["default"], "talazoparib")
        v = cv.view(state, cs, lit, "talazoparib")
        self.assertEqual((v["selection"]["a"], v["selection"]["b"]), ("NCI-H1105", "NCI-H146"))
        for side in v["cells"]:
            self.assertEqual(side["measured"]["status"], "import_needed")
            self.assertIsNone(side["measured"].get("value"))
        self.assertIsNone(v["difference"]["measured"])
        self.assertIn("Genomics of Drug Sensitivity in Cancer", v["source"]["dataset"])
        self.assertIn("Genome Research Limited", json.dumps(v["source"]))
        self.assertNotIn("vehicle_mean", json.dumps(v))
        self.assertFalse(v["synthetic"]["inputs"])


class SyntheticExample(unittest.TestCase):
    def setUp(self):
        self.cs, self.lit = fresh_views()
        self.state = session("synthetic").state()

    def test_the_synthetic_session_is_flagged_in_options_and_view(self):
        o = cv.options(self.state, self.cs, self.lit)
        self.assertEqual(o["default"], "cmpd a")
        self.assertTrue(o["session"]["synthetic_inputs"])
        self.assertTrue(o["session"]["synthetic_model"])
        self.assertTrue(all(d["synthetic"] for d in o["drugs"] if d.get("session")))
        v = cv.view(self.state, self.cs, self.lit, "cmpd a")
        self.assertEqual(dict(v["synthetic"]), {"inputs": True, "model": True})
        self.assertTrue(any(n.startswith("SYNTHETIC EXAMPLE") for n in v["notices"]))
        self.assertTrue(any(n.startswith("SYNTHETIC MODEL") for n in v["notices"]))
        self.assertIn("SYNTHETIC", v["source"]["dataset"])

    def test_the_viability_view_shows_only_viability_models_in_log2(self):
        v = cv.view(self.state, self.cs, self.lit, "cmpd a")
        self.assertEqual(v["endpoint"]["measured_unit"], "log2(viability / vehicle) on the same plate")
        for side in v["cells"]:
            self.assertEqual(models_of(side), list(cv.VIABILITY_MODELS))
            self.assertEqual(side["measured"]["status"], "measured")
        self.assertFalse(set(v["difference"]["predictions"]) & set(cv.CELL_MODELS))
        a, b = v["cells"]
        self.assertAlmostEqual(v["difference"]["measured"], a["measured"]["value"] - b["measured"]["value"], places=12)

    def test_an_unfamiliar_structure_shows_its_measurement_and_withholds_every_prediction(self):
        v = cv.view(self.state, self.cs, self.lit, "cmpd x")
        for side in v["cells"]:
            self.assertEqual(side["measured"]["status"], "measured")
            self.assertIsNotNone(side["measured"]["value"])
            for p in side["predictions"]:
                self.assertEqual(p["status"], "withheld")
                self.assertIn("no helios model for this structure", p["reason"].casefold())
        self.assertIsNotNone(v["difference"]["measured"])
        self.assertTrue(all(d is None for d in v["difference"]["predictions"].values()))

    def test_a_tumor_derived_sample_shows_its_measurement_and_explains_the_withheld_prediction(self):
        v = cv.view(self.state, self.cs, self.lit, "cmpd a", a="PT-01", b="CL-01")
        tumor, line = v["cells"]
        self.assertEqual(tumor["evidence"]["sample_type"], "tumor-derived")
        self.assertFalse(tumor["evidence"]["in_supported_domain"])
        self.assertIsNotNone(tumor["measured"]["value"])
        for p in tumor["predictions"]:
            self.assertEqual(p["status"], "withheld")
            self.assertIn("cancer cell lines only", p["reason"])
        self.assertTrue(all(p["status"] == "predicted" for p in line["predictions"]))
        self.assertTrue(all(d is None for d in v["difference"]["predictions"].values()))
        self.assertIn("different types", " ".join(v["cautions"]))

    def test_an_endpoint_a_drug_does_not_have_is_refused(self):
        with self.assertRaisesRegex(cv.CompareRefused, "no RNA-defined cycling fraction data"):
            cv.view(self.state, self.cs, self.lit, "cmpd a", endpoint="cycling")
        with self.assertRaisesRegex(cv.CompareRefused, "no Viability data"):
            cv.view(self.state, self.cs, self.lit, TOPOTECAN, endpoint="viability")
        with self.assertRaises(cv.CompareRefused):
            cv.view(self.state, self.cs, self.lit, "no-such-drug")

    def test_a_cell_model_that_is_not_there_is_refused_not_replaced(self):
        with self.assertRaisesRegex(cv.CompareRefused, "Cell model A 'CL-99'"):
            cv.view(self.state, self.cs, self.lit, "cmpd a", a="CL-99", b="CL-01")
        with self.assertRaisesRegex(cv.CompareRefused, "the same"):
            cv.view(self.state, self.cs, self.lit, "cmpd a", a="CL-01", b="cl-01")
        v = cv.view(self.state, self.cs, self.lit, "cmpd a", a="pt-01")       # any case
        self.assertEqual(v["selection"]["a"], "PT-01")
        self.assertNotEqual(v["selection"]["b"], "PT-01")


class ResearchWeightsWithoutStructures(unittest.TestCase):
    """Weights installed, PRISM treatment table absent: say so; never cache that state."""

    def checkpoint(self, root):
        e2 = root / "E2"
        e2.mkdir(parents=True)
        (e2 / "manifest.json").write_text(json.dumps({"compounds": [{"broad_id": "BRD-T0001"}],
                                                      "arrays_sha256": "ab" * 32}))
        return {ws.E2: e2}

    def test_an_identity_without_the_treatment_table_is_not_cached_and_a_stale_one_is_rebuilt(self):
        root = Path(tempfile.mkdtemp(dir=TMP.name))
        paths, work, table = self.checkpoint(root), root / "work", root / "treatment-info.csv"
        absent = ws.frozen_identity(paths, work, treatments=table)
        self.assertEqual(absent["BRD-T0001"]["structure_status"], "treatment_table_absent")
        self.assertEqual(list(work.glob("identity-*.json")), [])
        # a cache written by an earlier version without the table must not outlive the table's arrival
        work.mkdir(parents=True, exist_ok=True)
        (work / f"identity-{'ab' * 8}.json").write_text(json.dumps(absent))
        table.write_text("broad_id,screen_id,name,moa,target,smiles\nBRD-T0001,HTS002,ethanol,none,,CCO\n")
        rebuilt = ws.frozen_identity(paths, work, treatments=table)
        self.assertEqual(rebuilt["BRD-T0001"]["structure_status"], "resolved")
        self.assertEqual(json.loads((work / f"identity-{'ab' * 8}.json").read_text()), rebuilt)

    def test_an_unmatched_structure_says_the_table_is_missing_rather_than_that_no_model_exists(self):
        cs, lit = fresh_views()
        with unittest.mock.patch.object(MODELS, "structures_missing", True):
            state = session("synthetic").state()
        v = cv.view(state, cs, lit, "cmpd x")
        self.assertEqual(v["drug_evidence"]["status"], "structures_unavailable")
        self.assertIn("PRISM 19Q4 treatment table", v["drug_evidence"]["status_text"])
        for side in v["cells"]:
            for p in side["predictions"]:
                self.assertEqual(p["status"], "withheld")
                self.assertIn("python src/prism_loader.py load", p["reason"])
                self.assertNotIn("No Helios model for this structure", p["reason"])


class Routes(unittest.TestCase):
    def setUp(self):
        self.server = ws.make_server(MODELS, "127.0.0.1", 0, work_dir=WORK)
        self.server.workspace.cell_state, self.server.workspace.literature = fresh_views()
        self.thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        self.thread.start()

    def tearDown(self):
        self.server.shutdown()
        self.server.server_close()
        self.thread.join(timeout=10)

    def get(self, path):
        conn = http.client.HTTPConnection("127.0.0.1", self.server.server_address[1], timeout=60)
        try:
            conn.request("GET", path)
            response = conn.getresponse()
            return response.status, json.loads(response.read())
        finally:
            conn.close()

    def test_options_and_view_answer_and_unknown_drugs_are_refused(self):
        status, o = self.get("/api/compare/options")
        self.assertEqual(status, 200)
        self.assertEqual(o["default"], TOPOTECAN)
        status, v = self.get("/api/compare/view?" + urllib.parse.urlencode({"drug": TOPOTECAN}))
        self.assertEqual(status, 200)
        self.assertEqual(v["selection"]["b"], "CVCL_0546")
        status, error = self.get("/api/compare/view?drug=not-a-drug")
        self.assertEqual(status, 404)
        self.assertIn("error", error)
        status, error = self.get("/api/compare/view?" + urllib.parse.urlencode({"drug": TOPOTECAN, "a": "CVCL_9999"}))
        self.assertEqual(status, 404)


class CommandLine(unittest.TestCase):
    def test_the_command_line_prints_what_the_page_shows(self):
        env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}
        work = Path(tempfile.mkdtemp(dir=TMP.name))
        out = subprocess.run([sys.executable, str(ROOT / "src" / "workspace.py"), "--models", "synthetic-demo",
                              "--work-dir", str(work), "compare", "--load", "synthetic", "--drug", "cmpd a",
                              "--a", "PT-01", "--b", "CL-01"], capture_output=True, text=True, env=env, check=True)
        printed = json.loads(out.stdout)
        cs, lit = fresh_views()
        v = cv.view(session("synthetic").state(), cs, lit, "cmpd a", a="PT-01", b="CL-01")
        self.assertEqual(printed["selection"], json.loads(json.dumps(v["selection"])))
        for mine, theirs in zip(printed["cells"], v["cells"]):
            self.assertAlmostEqual(mine["measured"]["value"], theirs["measured"]["value"], places=12)
            self.assertEqual([(p["model"], p["status"], p.get("value")) for p in mine["predictions"]],
                             [(p["model"], p["status"], p.get("value")) for p in theirs["predictions"]])
        self.assertTrue(printed["synthetic"]["inputs"])
        self.assertIn("session_directory", printed)


if __name__ == "__main__":
    unittest.main(verbosity=2)
