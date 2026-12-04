#!/usr/bin/env python3
"""Synthetic tests for the Cell state tab's "What the literature measured" section: no network, no real data."""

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

import literature_view as lv  # noqa: E402


def rec(rid, etype, **kw):
    base = dict(record_id=rid, channel="fulltext_table", evidence_type=etype, compound_name_in_source="Drugx",
                source_pmid="100", source_pmcid="PMC1", source_doi="10.1/x", chembl_doc_id=None,
                chembl_activity_ids=[], locator="Table 2, row 'Drugx 1 uM'", quote="Drugx increased G1 cells.",
                cell_model="LINE-1", cellosaurus_id="CVCL_L1", tissue="Lung", cell_context="sentence",
                species="Homo sapiens", dose_uM=1.0, dose_text=["1 uM"], exposure_h=24.0, exposure_text=["24 h"],
                assay="flow cytometry (DNA content)", endpoint_class="cycling_fraction_dna",
                control="stated in source", phase_deltas_pp={"G1": 12.0}, treated_value={"G1": 72.0},
                control_value={"G1": 60.0}, units="% of cells", effect_pp=-12.0, effect_rule="-dG1",
                direction=-1, direction_reason="G1 increased", replicates=None, uncertainty="SD 2.1",
                potency_uM=None, potency_type=None, links=[], duplicate_of=None)
    base.update(kw)
    return base


def synthetic(d):
    """Compound K1 (drug 'Drugx') with one comparable measurement, one other-context record that conflicts, one
    mechanism record, and one record without a direction; two plates of one condition."""
    records = [
        rec("rA", "A"),
        rec("rB", "B", channel="abstract_sentence", cellosaurus_id="CVCL_L9", cell_model="LINE-9", dose_uM=50.0,
            effect_pp=None, phase_deltas_pp=None, control_value=None, treated_value=None, direction=1,
            endpoint_class="qualitative_cell_cycle", locator="abstract", source_pmcid=None),
        rec("rC", "C", channel="chembl_mechanism", source_pmid=None, source_pmcid=None, source_doi=None,
            cell_model=None, cellosaurus_id=None, dose_uM=None, effect_pp=None, direction=-1,
            endpoint_class="mechanism", locator="ChEMBL 37 drug_mechanism mec_id 7"),
        rec("rN", None, channel="chembl_cell_cycle", direction=None, effect_pp=None,
            locator="ChEMBL 37 document CHEMBL999, activities 1, 2", source_pmcid=None),
    ]
    index = {"K1": {"names": ["Drugx"], "chembl": "CHEMBL1", "records": records,
                    "potency": {"n": 3, "median_uM": 2.0, "examples": []},
                    "rejected": {"COMBINATION": 4, "NOT_A_MEASUREMENT": 2}}}

    def pred(plate, sample, measured, wB):
        return dict(sample=sample, plate=plate, drug="Drugx", dose_uM=1.0, cell_line="CVCL_L1", compound_key="K1",
                    measured_delta_pp=measured, covered=True, M0=0.0, M1=-3.0, L0=-2.5, L1=-6.0, L1_swap=-2.4,
                    contributions=dict(b=0.1, w0=0.8, wA=0.4, wB=wB, wC=0.0, m=-3.0, EA=-12.0, EB=0.33, EC=-0.33),
                    features=dict(EA=-12.0, EB=0.33, EC=-0.33, a=0.33, A_same_line=True, studied=True),
                    reasons=dict(EA_reason="median of 1 directly compatible measurement(s) in this cell line",
                                 EB_reason="1 source(s) with a direction", EC_reason="mechanism direction -1.00",
                                 a_reason="a(dose) = 1 / (1 + 2)"),
                    A_ids=["rA"], B_ids=["rB"], C_ids=["rC"])
    preds = [pred("plate1", "w1", -8.0, 0.0), pred("plate2", "w2", -6.0, 0.5)]
    with gzip.open(d / "index.json.gz", "wt") as f:
        json.dump(index, f)
    with gzip.open(d / "preds.json.gz", "wt") as f:
        json.dump(preds, f)
    result = {"status": "Development result.", "decision": {"verdict": "not demonstrated", "value": -0.01,
                                                            "interval_95": [-0.05, 0.03]},
              "populations": {"covered (primary)": {"conditions": 10, "M0": {"value": 4.0}, "M1": {"value": 4.4},
                                                    "L0": {"value": 4.0}, "L1": {"value": 3.99},
                                                    "L1_swap": {"value": 4.0},
                                                    "L1 minus L1_swap": {"value": -0.01}}},
              "repeatability_ceiling": {"no_change_mae_pp": 3.97, "ceiling_mae_pp": 3.16, "room_pp": 0.81}}
    (d / "result.json").write_text(json.dumps(result))
    return d


def data(d, **kw):
    paths = dict(index_path=d / "index.json.gz", predictions_path=d / "preds.json.gz", example_path=d / "x.json",
                 result_path=d / "result.json", corpus_path=d / "corpus.json", audit_path=d / "audit.json")
    paths.update(kw)
    return lv.LiteratureData(**paths)


class View(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = synthetic(Path(self.tmp.name))
        self.v = data(self.d).view("Drugx", "1", "CVCL_L1")
        self.by = {r["record_id"]: r for r in self.v["records"]}

    def tearDown(self):
        self.tmp.cleanup()

    def test_published_measurement_is_labelled_and_kept_apart_from_tahoe_and_predictions(self):
        a = self.by["rA"]
        self.assertTrue(a["published_measurement"])
        self.assertEqual(a["label"], "Previously published measurement")
        self.assertFalse(self.by["rB"]["published_measurement"])
        self.assertEqual(self.v["tahoe"]["measured_delta_pp_mean"], -7.0)
        self.assertTrue(a["same_cell_line"] and a["dose_within_window"])
        self.assertIn("same cell line", a["matches_condition"])
        self.assertIn("outside 10-fold", self.by["rB"]["matches_condition"])
        self.assertEqual([s["kind"] for s in a["source_links"]], ["PubMed", "PMC", "DOI"])
        self.assertEqual(self.by["rN"]["source_links"][-1]["label"], "CHEMBL999")

    def test_agreement_and_conflict_with_tahoe_and_between_papers(self):
        self.assertEqual(self.by["rA"]["agreement_with_tahoe"], "agrees")
        self.assertEqual(self.by["rB"]["agreement_with_tahoe"], "conflicts")
        self.assertEqual(self.by["rN"]["agreement_with_tahoe"], "no direction")
        self.assertIn("disagree", self.v["literature_conflict"])
        self.assertEqual((self.v["counts"]["agree"], self.v["counts"]["conflict"]), (2, 1))

    def test_influence_follows_fold_weights(self):
        self.assertEqual(self.by["rA"]["influence"]["status"], "influenced this prediction")
        self.assertEqual(self.by["rA"]["influence"]["plates"], "2 of 2")
        self.assertAlmostEqual(self.by["rA"]["influence"]["feature_contribution_pp"], -4.8)
        self.assertEqual(self.by["rB"]["influence"]["plates"], "1 of 2")          # weight 0 on plate1
        self.assertEqual(self.by["rC"]["influence"]["status"], "considered, weight 0")
        self.assertEqual(self.by["rN"]["influence"]["status"], "not used")
        self.assertIn("no direction", self.by["rN"]["influence"]["detail"])
        self.assertEqual(self.v["records"][0]["influence"]["status"], "influenced this prediction")

    def test_prediction_arithmetic_and_fallbacks(self):
        p = self.v["predictions"][0]
        total = sum(p["contributions"].values())
        self.assertTrue(p["arithmetic"].endswith(f"= {total:+.3f} pp"))
        self.assertAlmostEqual(p["contributions"]["comparable_measurements"], -4.8)
        self.assertEqual(p["fallbacks"], [])
        self.assertEqual(p["absolute_error_pp"]["L1"], 2.0)

    def test_missing_evidence_uses_the_prespecified_fallback_and_says_why(self):
        idx = json.loads(gzip.open(self.d / "preds.json.gz", "rt").read())
        for p in idx:
            p["features"]["EA"] = None
            p["reasons"]["EA_reason"] = "no directly compatible measurement of this compound"
        with gzip.open(self.d / "preds.json.gz", "wt") as f:
            json.dump(idx, f)
        p = data(self.d).view("Drugx", 1.0, "CVCL_L1")["predictions"][0]
        self.assertEqual(p["fallbacks"][0]["evidence"], "A")
        self.assertIn("no directly compatible", p["fallbacks"][0]["why"])

    def test_view_is_kept_when_the_model_does_not_improve(self):
        self.assertEqual(self.v["benchmark"]["verdict"], "not demonstrated")
        self.assertTrue(self.v["available"])
        self.assertEqual(len(self.v["records"]), 4)
        self.assertIn("never a cycling shift", self.v["potency"]["role"])
        self.assertEqual(self.v["rejected"]["COMBINATION"], 4)

    def test_bad_dose_is_refused_and_missing_data_is_reported_not_invented(self):
        with self.assertRaises(lv.LiteratureRefused):
            data(self.d).view("Drugx", "abc", "CVCL_L1")
        none = data(self.d, index_path=self.d / "no.gz", predictions_path=self.d / "no2.gz").view("Drugx", 1, "L")
        self.assertEqual((none["source"], none["available"]), ("none", False))
        self.assertEqual(none["reproduce"], lv.COMMANDS)

    def test_committed_example_is_rebuilt_in_a_fresh_clone(self):
        ex = {"worked": {"drug": "Drugx", "dose_uM": 1.0, "cell_line": "CVCL_L1", "plate": "plate1", "sample": "w1",
                         "compound_key": "K1", "measured_delta_pp": -8.0, "covered": True,
                         "predictions": {"M0": 0.0, "M1": -3.0, "L0": -2.5, "L1": -6.0, "L1_swap": -2.4},
                         "fold_weights": {"b": 0.1, "w_m": 0.8, "w_EA": 0.4, "w_EB": 0.0, "w_EC": 0.0},
                         "features": {"m": -3.0, "E_A": -12.0, "E_B": None, "E_C": None, "a_dose": 0.5},
                         "reasons": {"m": "", "E_A": "x", "E_B": "none", "E_C": "none", "a_dose": "fallback"},
                         "evidence_for": ["rA"], "evidence_against": [], "evidence_neutral": [],
                         "A_ids": ["rA"], "B_ids": [], "C_ids": [],
                         "all_records_of_compound": [rec("rA", "A")], "potency_records": 0,
                         "potency_median_uM": None}}
        (self.d / "x.json").write_text(json.dumps(ex))
        v = data(self.d, index_path=self.d / "no.gz").view("Drugx", 1, "CVCL_L1")
        self.assertEqual(v["source"], "example")
        self.assertEqual(v["records"][0]["influence"]["status"], "influenced this prediction")
        self.assertEqual([f["evidence"] for f in v["predictions"][0]["fallbacks"]], ["B", "C"])
        other = data(self.d, index_path=self.d / "no.gz").view("Other", 1, "CVCL_L1")
        self.assertFalse(other["available"])
        self.assertIn("fresh clone", other["note"])

    def test_page_has_the_section_and_makes_no_outside_request(self):
        html = (ROOT / "src" / "workspace.html").read_text()
        for needle in ("What the literature measured", "/api/cell-state/literature",
                       "Previously published measurement", "lit-filter"):
            self.assertIn(needle, html)
        self.assertNotIn("innerHTML", html)
        for needle in ("https://cdn", "<script src=", "fetch(\"http", "fetch('http"):
            self.assertNotIn(needle, html)


@contextmanager
def serving(lit, work):
    import workspace as ws
    models = ws.load_models("synthetic-demo", work_dir=work)
    server = ws.make_server(models, "127.0.0.1", 0, work_dir=work)
    server.workspace.literature = lit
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


class Route(unittest.TestCase):
    def test_route_serves_the_section_and_refuses_a_bad_dose(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = synthetic(Path(tmp))
            with serving(data(d), Path(tmp) / "work") as server:
                status, v = get(server, "/api/cell-state/literature?drug=Drugx&dose=1&line=CVCL_L1")
                self.assertEqual((status, v["counts"]["records"]), (200, 4))
                status, refused = get(server, "/api/cell-state/literature?drug=Drugx&dose=x&line=CVCL_L1")
                self.assertEqual(status, 404)
                self.assertIn("dose", refused["error"])


if __name__ == "__main__":
    unittest.main()
