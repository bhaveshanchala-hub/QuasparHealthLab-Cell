"""Synthetic tests for the known-drug model bundle.

No PRISM or DepMap download is needed. Two synthetic drugs with opposite gene
effects are fit with the same ``DrugSpecificModel`` the known-drug test uses,
saved as a bundle, reloaded (also in a fresh process), and queried through the
label-free prediction path. Missing genes, unknown drugs and unsupported doses
are tested explicitly, as are the blinding guards.
"""

import csv
import datetime as dt
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

SRC = Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC))
import donor_signal_diagnostic as dsd  # noqa: E402
import known_drug_bundle as kdb  # noqa: E402

DOSES = 10.0 / 4.0 ** np.arange(8)
N_CELLS = 120
N_TRAIN = 90
IDENTITIES = [
    {"name": "drug-up", "broad_id": "BRD-K00000001-001-01-1", "broad_compound_prefix": "BRD-K00000001",
     "smiles": "C", "inchikey": "AAAAAAAAAAAAAA-BBBBBBBBBB-N", "inchikey_largest_fragment": "AAAAAAAAAAAAAA-BBBBBBBBBB-N",
     "moa": None, "target": None, "identity_source": "synthetic"},
    {"name": "drug-down", "broad_id": "BRD-K00000002-341-01-2", "broad_compound_prefix": "BRD-K00000002",
     "smiles": "CC", "inchikey": "CCCCCCCCCCCCCC-DDDDDDDDDD-N", "inchikey_largest_fragment": "EEEEEEEEEEEEEE-DDDDDDDDDD-N",
     "moa": None, "target": None, "identity_source": "synthetic"},
]


def _data(seed=0):
    rng = np.random.default_rng(seed)
    matrix = rng.standard_normal((N_CELLS, 6))
    rows = []
    for drug, sign in ((0, 1.0), (1, -1.0)):
        for cell in range(N_CELLS):
            for code, dose in enumerate(DOSES):
                strength = (8 - code) / 8.0
                y = -0.5 * strength + sign * strength * matrix[cell, 0] + 0.1 * rng.standard_normal()
                rows.append((drug, cell, code, dose, y))
    rows = np.array(rows)
    data = {
        "compound_index": rows[:, 0].astype(np.int64), "cell_index": rows[:, 1].astype(np.int64),
        "codes": rows[:, 2].astype(np.int64), "doses": rows[:, 3], "responses": rows[:, 4],
        "matrix": matrix, "gene_ids": [f"G{i} ({1000 + i})" for i in range(6)], "n_compounds": 2,
        "cell_tissue": np.array(["Lung" if c % 3 else "Breast" for c in range(N_CELLS)], dtype=object),
    }
    data["cell_tissue"][-1] = "Ampulla of Vater"  # a lineage no training cell has
    donor_of_cell = [f"donor{c // 2}" for c in range(N_CELLS)]
    return data, donor_of_cell


def _fit(data, drug):
    rows = np.flatnonzero((data["compound_index"] == drug) & (data["cell_index"] < N_TRAIN))
    models = {"compound_dose_median": dsd.DrugSpecificModel("compound_dose_median").fit(data, rows)}
    for kind, alpha in (("drug_tissue", 1.0), ("biomarker", 10.0), ("bounded_expression", 10.0)):
        model = dsd.DrugSpecificModel(kind, gene_cols=np.array([0]), n_genes=3).fit(data, rows)
        model.selected_alpha = alpha
        models[kind] = model
    return {"models": models, "selection": {k: {"alpha": getattr(m, "selected_alpha", None)}
                                            for k, m in models.items()},
            "example": f"synthetic_{drug}", "genes": ["G0"], "expected_corr_sign": 1 if drug == 0 else -1}


def _write_bundle(path, data, donor_of_cell):
    compounds, arrays, fitted = [], {}, []
    for drug in (0, 1):
        item = _fit(data, drug)
        entry, entry_arrays = kdb.compound_entry_from_fitted(drug, IDENTITIES[drug], item, data,
                                                             data["gene_ids"], donor_of_cell)
        compounds.append(entry)
        arrays.update(entry_arrays)
        fitted.append(item["models"])
    manifest = kdb.build_manifest(compounds, arrays, {"created_utc": kdb.utc_now()})
    kdb.write_bundle(path, manifest, arrays)
    return fitted, manifest, arrays


def _write_inputs(folder, data, donor_of_cell, requests, gene_headers=None, drop_cells=(), lineages=None):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    kdb.write_csv(folder / "requests.csv", requests, kdb.REQUEST_COLUMNS)
    cells = sorted({int(r["cell_model_id"][4:]) for r in requests if r["cell_model_id"].startswith("cell")})
    lineages = lineages or {}
    kdb.write_csv(folder / "cells.csv", [{"cell_model_id": f"cell{c}", "donor_group_id": donor_of_cell[c],
                                          "oncotree_lineage": lineages.get(c, data["cell_tissue"][c])}
                                         for c in cells], kdb.CELL_COLUMNS)
    headers = gene_headers or list(data["gene_ids"])
    keep = [i for i, h in enumerate(headers) if h is not None]
    with open(folder / "expression.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["cell_model_id"] + [headers[i] for i in keep])
        for c in cells:
            if c in drop_cells:
                continue
            writer.writerow([f"cell{c}"] + [repr(float(data["matrix"][c, i])) for i in keep])
    return folder


def _request(rid, cell, compound_id, concentration, unit="uM", name="x"):
    return {"request_id": rid, "cell_model_id": f"cell{cell}", "compound_name": name, "compound_id": compound_id,
            "concentration": concentration, "concentration_unit": unit, "exposure_time_h": "120"}


def _predict(bundle_path, folder, gene_key="entrez", out_name="out"):
    _record, rows = kdb.run_predict(bundle_path, folder / "requests.csv", folder / "cells.csv",
                                    folder / "expression.csv", folder / out_name, gene_key)
    return {r["request_id"]: r for r in rows}


class BundleTestCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.data, self.donor_of_cell = _data()
        self.bundle_path = self.root / "bundle"
        self.fitted, self.manifest, self.arrays = _write_bundle(self.bundle_path, self.data, self.donor_of_cell)

    def tearDown(self):
        self.tmp.cleanup()

    def eval_requests(self):
        requests = []
        for drug in (0, 1):
            for cell in range(N_TRAIN, N_CELLS):
                for code, dose in enumerate(DOSES):
                    requests.append(_request(f"r{drug}-{cell}-{code}", cell, IDENTITIES[drug]["broad_id"], dose))
        return requests


class ReloadTest(BundleTestCase):
    def test_reloaded_bundle_reproduces_the_fitted_models(self):
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, self.eval_requests())
        rows = _predict(self.bundle_path, folder)
        for drug in (0, 1):
            ev = np.flatnonzero((self.data["compound_index"] == drug) & (self.data["cell_index"] >= N_TRAIN))
            for kind, model in self.fitted[drug].items():
                expected = model.predict(self.data, ev, alpha=getattr(model, "selected_alpha", None))
                got = np.array([rows[f"r{drug}-{self.data['cell_index'][r]}-{self.data['codes'][r]}"][f"pred_{kind}"]
                                for r in ev])
                self.assertLessEqual(float(np.max(np.abs(got - expected))), 1e-12, kind)
        # opposite gene effects survive the round trip
        coef = [self.arrays[f"c{d}__biomarker__coef"][0] for d in (0, 1)]
        self.assertGreater(coef[0], 0)
        self.assertLess(coef[1], 0)

    def test_a_fresh_process_gives_identical_predictions(self):
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, self.eval_requests())
        here = _predict(self.bundle_path, folder)
        out = folder / "fresh"
        done = subprocess.run([sys.executable, str(SRC / "known_drug_bundle.py"), "predict", "--bundle",
                               str(self.bundle_path), "--requests", str(folder / "requests.csv"), "--cells",
                               str(folder / "cells.csv"), "--expression", str(folder / "expression.csv"),
                               "--out", str(out)], capture_output=True, text=True, check=False)
        self.assertEqual(done.returncode, 0, done.stderr)
        with open(out / "predictions.csv", newline="", encoding="utf-8") as handle:
            fresh = {r["request_id"]: r for r in csv.DictReader(handle)}
        for rid, row in here.items():
            for kind in kdb.MODEL_KINDS:
                self.assertEqual(float(fresh[rid][f"pred_{kind}"]), row[f"pred_{kind}"])
        record = json.loads((out / "prediction_record.json").read_text())
        self.assertFalse(record["labels_read"])
        self.assertEqual(record["outputs"]["predictions"]["sha256"], kdb.sha256_file(out / "predictions.csv"))

    def test_tampered_arrays_or_manifest_are_refused(self):
        archive = dict(np.load(self.bundle_path / "arrays.npz"))
        archive["c0__bounded_expression__coef"] = archive["c0__bounded_expression__coef"] + 1e-9
        np.savez(self.bundle_path / "arrays.npz", **archive)
        with self.assertRaisesRegex(kdb.BundleError, "SHA-256"):
            kdb.load_bundle(self.bundle_path)
        _write_bundle(self.root / "b2", self.data, self.donor_of_cell)
        manifest = json.loads((self.root / "b2" / "manifest.json").read_text())
        manifest["content"]["compounds"][0]["supported_doses"][0]["tested_concentration_uM"] = 20.0
        (self.root / "b2" / "manifest.json").write_text(json.dumps(manifest))
        with self.assertRaisesRegex(kdb.BundleError, "Manifest content"):
            kdb.load_bundle(self.root / "b2")

    def test_a_version_holds_one_content(self):
        result = kdb.write_bundle(self.bundle_path, self.manifest, self.arrays)
        self.assertEqual(result["status"], "unchanged")
        other = dict(self.arrays)
        other["c0__dose_median"] = other["c0__dose_median"] + 1.0
        changed = kdb.build_manifest(self.manifest["content"]["compounds"], other)
        with self.assertRaisesRegex(kdb.BundleError, "new bundle version"):
            kdb.write_bundle(self.bundle_path, changed, other)


class MissingGeneTest(BundleTestCase):
    def test_absent_gene_column_withholds_only_models_that_read_it(self):
        headers = list(self.data["gene_ids"])
        headers[0] = None  # the biomarker gene is not in the partner file
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, self.eval_requests(), headers)
        rows = _predict(self.bundle_path, folder)
        for row in rows.values():
            self.assertEqual(row["status_biomarker"], "missing_genes")
            self.assertIn("G0 (1000)", row["detail_biomarker"])
            self.assertIsNone(row["pred_biomarker"])
            self.assertEqual(row["status_bounded_expression"], "missing_genes")  # gene 0 is screened in
            self.assertEqual(row["status_compound_dose_median"], "ok")
            self.assertEqual(row["status_drug_tissue"], "ok")

    def test_non_finite_value_withholds_that_cell_only(self):
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, self.eval_requests())
        text = (folder / "expression.csv").read_text().splitlines()
        cells = [line.split(",")[0] for line in text[1:]]
        target = cells.index("cell95") + 1
        parts = text[target].split(",")
        parts[1] = "NA"
        text[target] = ",".join(parts)
        (folder / "expression.csv").write_text("\n".join(text) + "\n")
        rows = _predict(self.bundle_path, folder)
        for rid, row in rows.items():
            expect = "missing_genes" if row["cell_model_id"] == "cell95" else "ok"
            self.assertEqual(row["status_biomarker"], expect, rid)

    def test_cell_without_expression_and_unknown_cell(self):
        requests = self.eval_requests()[:16] + [_request("ghost", 999, IDENTITIES[0]["broad_id"], 10.0)]
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, requests[:-1], drop_cells={90})
        kdb.write_csv(folder / "requests.csv", requests, kdb.REQUEST_COLUMNS)
        rows = _predict(self.bundle_path, folder)
        self.assertEqual(rows["r0-90-0"]["status_biomarker"], "missing_expression")
        self.assertEqual(rows["r0-90-0"]["status_drug_tissue"], "ok")
        self.assertTrue(all(rows["ghost"][f"status_{k}"] == "unknown_cell_model" for k in kdb.MODEL_KINDS))

    def test_gene_key_symbol_is_explicit(self):
        headers = [kdb.parse_gene_header(h)[0] for h in self.data["gene_ids"]]  # bare symbols
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, self.eval_requests()[:8], headers)
        by_entrez = _predict(self.bundle_path, folder, "entrez", "a")
        by_symbol = _predict(self.bundle_path, folder, "symbol", "b")
        self.assertTrue(all(r["status_biomarker"] == "missing_genes" for r in by_entrez.values()))
        self.assertTrue(all(r["status_biomarker"] == "ok" for r in by_symbol.values()))

    def test_check_reports_missing_genes_from_identifiers_alone(self):
        bundle = kdb.load_bundle(self.bundle_path)
        requests = self.eval_requests()[:8]
        cells = [{"cell_model_id": "cell90", "donor_group_id": "d", "oncotree_lineage": "Lung"}]
        report = kdb.check_metadata(bundle, requests, cells, gene_headers=self.data["gene_ids"][1:])
        self.assertEqual(report["required_genes_missing"], ["G0 (1000)"])
        self.assertEqual(report["requests"][0]["biomarker_missing_genes"], ["G0 (1000)"])


class UnknownDrugTest(BundleTestCase):
    def test_identifiers_that_do_not_name_a_bundle_compound(self):
        cases = {
            "other-broad": ("BRD-K99999999-001-01-1", "not_in_bundle"),
            "other-key": ("ZZZZZZZZZZZZZZ-BBBBBBBBBB-N", "not_in_bundle"),
            "stereo-variant": ("AAAAAAAAAAAAAA-XXXXXXXXXX-N", "inchikey_connectivity_only_refused"),
            "name-only": ("", "compound_id_missing"),
            "free-text": ("paclitaxel", "unrecognized_identifier"),
        }
        requests = [_request(rid, 95, cid, 10.0, name="drug-up") for rid, (cid, _how) in cases.items()]
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, requests)
        rows = _predict(self.bundle_path, folder)
        for rid, (_cid, how) in cases.items():
            self.assertEqual(rows[rid]["compound_match"], how)
            for kind in kdb.MODEL_KINDS:
                self.assertEqual(rows[rid][f"status_{kind}"], "unknown_compound")
                self.assertIsNone(rows[rid][f"pred_{kind}"])

    def test_accepted_identifiers(self):
        cases = {
            "full": ("BRD-K00000002-341-01-2", "broad_id"),
            "prefix": ("BRD-K00000002", "broad_compound_prefix"),
            "batch": ("BRD-K00000002-001-05-9", "broad_compound_prefix_other_batch"),
            "key": ("CCCCCCCCCCCCCC-DDDDDDDDDD-N", "inchikey"),
            "parent-key": ("EEEEEEEEEEEEEE-DDDDDDDDDD-N", "inchikey"),
        }
        requests = [_request(rid, 95, cid, 10.0) for rid, (cid, _how) in cases.items()]
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, requests)
        rows = _predict(self.bundle_path, folder)
        values = set()
        for rid, (_cid, how) in cases.items():
            self.assertEqual(rows[rid]["compound_match"], how)
            self.assertEqual(rows[rid]["bundle_compound"], "drug-down")
            values.add(rows[rid]["pred_bounded_expression"])
        self.assertEqual(len(values), 1)


class UnsupportedDoseTest(BundleTestCase):
    def test_doses_outside_the_tested_concentrations_are_refused(self):
        drug = IDENTITIES[0]["broad_id"]
        cases = {
            "top": (10.0, "uM", "ok", 0),
            "within-10pct": (10.9, "uM", "ok", 0),
            "nanomolar": (2500, "nM", "ok", 1),
            "formatting": (0.00061034, "uM", "ok", 7),
            "between-bins": (5.0, "uM", "unsupported_dose", None),
            "above-top": (40.0, "uM", "unsupported_dose", None),
            "below-bottom": (0.0001, "uM", "unsupported_dose", None),
            "just-outside": (11.2, "uM", "unsupported_dose", None),
            "mass-unit": (1.0, "ug/mL", "invalid_concentration", None),
            "zero": (0.0, "uM", "invalid_concentration", None),
            "text": ("high", "uM", "invalid_concentration", None),
        }
        requests = [_request(rid, 95, drug, value, unit) for rid, (value, unit, _s, _k) in cases.items()]
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, requests)
        rows = _predict(self.bundle_path, folder)
        for rid, (_value, _unit, status, dose_index) in cases.items():
            for kind in kdb.MODEL_KINDS:
                self.assertEqual(rows[rid][f"status_{kind}"], status, (rid, kind))
            if status == "ok":
                self.assertEqual(rows[rid]["dose_index"], dose_index)
            else:
                self.assertIsNone(rows[rid]["pred_bounded_expression"])
        # a matched request is predicted at the tested concentration, not the nominal one
        self.assertEqual(rows["within-10pct"]["pred_bounded_expression"], rows["top"]["pred_bounded_expression"])


class LineageTest(BundleTestCase):
    def test_unseen_blank_and_case_variant_lineages(self):
        drug = IDENTITIES[0]["broad_id"]
        requests = [_request(f"c{c}", c, drug, 10.0) for c in (91, 92, 93, N_CELLS - 1)]
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, requests,
                               lineages={91: "LUNG", 92: "", 93: "Lung"})
        rows = _predict(self.bundle_path, folder)
        self.assertEqual(rows["c91"]["pred_drug_tissue"], rows["c93"]["pred_drug_tissue"])
        self.assertTrue(rows["c91"]["lineage_seen_in_training"])
        self.assertEqual(rows["c92"]["status_drug_tissue"], "missing_lineage")
        unseen = rows[f"c{N_CELLS - 1}"]
        self.assertFalse(unseen["lineage_seen_in_training"])
        self.assertEqual(unseen["pred_drug_tissue"], unseen["pred_compound_dose_median"])


class BlindingTest(BundleTestCase):
    def test_label_columns_cannot_travel_with_requests(self):
        folder = self.root / "in"
        folder.mkdir()
        rows = [{**_request("a", 95, IDENTITIES[0]["broad_id"], 10.0), "log2_fold_change": "-1.0"}]
        kdb.write_csv(folder / "requests.csv", rows, kdb.REQUEST_COLUMNS + ("log2_fold_change",))
        with self.assertRaisesRegex(kdb.BundleError, "unexpected column"):
            kdb.read_csv(folder / "requests.csv", kdb.REQUEST_COLUMNS, kdb.REQUEST_OPTIONAL, "requests file")

    def _scored_setup(self):
        requests = self.eval_requests()
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, requests)
        record, _rows = kdb.run_predict(self.bundle_path, folder / "requests.csv", folder / "cells.csv",
                                        folder / "expression.csv", folder / "pred")
        labels = []
        for r in requests:
            drug = 0 if r["compound_id"] == IDENTITIES[0]["broad_id"] else 1
            _, cell, code = r["request_id"].split("-")
            row = np.flatnonzero((self.data["compound_index"] == drug) & (self.data["cell_index"] == int(cell))
                                 & (self.data["codes"] == int(code)))[0]
            labels.append({"request_id": r["request_id"], "log2_fold_change": float(self.data["responses"][row])})
        kdb.write_csv(folder / "labels.csv", labels, kdb.LABEL_COLUMNS)
        return folder, record

    def test_score_needs_labels_released_after_the_record(self):
        folder, record = self._scored_setup()
        created = kdb.parse_utc(record["created_utc"])
        with self.assertRaisesRegex(kdb.BundleError, "not be blinded"):
            kdb.run_score(folder / "pred", folder / "labels.csv", folder / "cells.csv", created.isoformat(), n_boot=10)
        later = (created + dt.timedelta(seconds=1)).isoformat()
        result = kdb.run_score(folder / "pred", folder / "labels.csv", folder / "cells.csv", later, n_boot=50)
        self.assertEqual(result["n_rows"], len(self.eval_requests()))
        self.assertIn("bounded_expression_minus_drug_tissue", result["differences_cell_effect_mae"])
        # the partner-side metric equals the training-side definition
        preds = []
        with open(folder / "pred" / "predictions.csv", newline="") as handle:
            for row in csv.DictReader(handle):
                preds.append(row)
        y = np.array([float(r["log2_fold_change"]) for r in kdb.read_csv(folder / "labels.csv", kdb.LABEL_COLUMNS)])
        pred = np.array([float(r["pred_bounded_expression"]) for r in preds])
        comp = np.array([0 if r["bundle_broad_id"] == IDENTITIES[0]["broad_id"] else 1 for r in preds])
        dose = np.array([int(r["dose_index"]) for r in preds])
        cell = np.array([int(r["cell_model_id"][4:]) for r in preds])
        self.assertAlmostEqual(result["point"]["bounded_expression"]["cell_effect_mae_compound_macro"],
                               dsd._cell_effect_mae(y, pred, comp, dose, cell)[0], places=12)

    def test_altered_predictions_or_cells_are_refused(self):
        folder, record = self._scored_setup()
        later = (kdb.parse_utc(record["created_utc"]) + dt.timedelta(seconds=1)).isoformat()
        cells = (folder / "cells.csv").read_text()
        (folder / "cells.csv").write_text(cells.replace("donor45", "donor46", 1))
        with self.assertRaisesRegex(kdb.BundleError, "cells file differs"):
            kdb.run_score(folder / "pred", folder / "labels.csv", folder / "cells.csv", later, n_boot=10)
        (folder / "cells.csv").write_text(cells)
        with open(folder / "pred" / "predictions.csv", "a", encoding="utf-8") as handle:
            handle.write("\n")
        with self.assertRaisesRegex(kdb.BundleError, "differs from the file recorded"):
            kdb.run_score(folder / "pred", folder / "labels.csv", folder / "cells.csv", later, n_boot=10)

    def test_cells_overlapping_training_lines_are_not_scored(self):
        folder, _record = self._scored_setup()
        labels = kdb.read_csv(folder / "labels.csv", kdb.LABEL_COLUMNS)
        cells = kdb.read_csv(folder / "cells.csv", kdb.CELL_COLUMNS, kdb.CELL_OPTIONAL)
        for row in cells:
            row["overlaps_training_cell_lines"] = "yes" if row["cell_model_id"] == "cell90" else "no"
        with open(folder / "pred" / "predictions.csv", newline="") as handle:
            preds = list(csv.DictReader(handle))
        result = kdb.score_rows(preds, labels, cells, n_boot=0)
        self.assertEqual(result["excluded"], {"overlaps_training_cell_lines": 16})
        self.assertEqual(result["n_rows"], len(preds) - 16)

    def test_predictions_are_write_once(self):
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, self.eval_requests()[:4])
        _predict(self.bundle_path, folder, out_name="once")
        with self.assertRaisesRegex(kdb.BundleError, "write-once"):
            _predict(self.bundle_path, folder, out_name="once")


if __name__ == "__main__":
    unittest.main()
