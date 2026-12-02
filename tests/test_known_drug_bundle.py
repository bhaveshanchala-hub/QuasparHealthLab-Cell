"""Synthetic tests for the known-drug model bundle.

No PRISM or DepMap download is needed. Two synthetic drugs with opposite gene
effects are fit with the same ``DrugSpecificModel`` the known-drug test uses,
saved as a bundle, reloaded (also in a fresh process), and queried through the
label-free prediction path. Missing genes, unknown drugs and unsupported doses
are tested explicitly, as are label matching, exposure normalization, donor
overlap, the partner receipt, "insufficient evidence", and a SYNTHETIC
end-to-end rehearsal through the command line.
"""

import csv
import datetime as dt
import json
import subprocess
import sys
import tempfile
import time
import unittest
from collections import defaultdict
from unittest import mock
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


def _write_inputs(folder, data, donor_of_cell, requests, gene_headers=None, drop_cells=(), lineages=None,
                  overlap=None, overlap_column="overlaps_training_donors"):
    """Partner files. Every cell states overlap "no" unless ``overlap`` says otherwise;
    ``overlap_column=None`` leaves the column out."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    kdb.write_csv(folder / "requests.csv", requests, kdb.REQUEST_COLUMNS)
    cells = sorted({int(r["cell_model_id"][4:]) for r in requests if r["cell_model_id"].startswith("cell")})
    lineages = lineages or {}
    overlap = overlap or {}
    columns = kdb.CELL_COLUMNS + ((overlap_column,) if overlap_column else ())
    kdb.write_csv(folder / "cells.csv", [{"cell_model_id": f"cell{c}", "donor_group_id": donor_of_cell[c],
                                          "oncotree_lineage": lineages.get(c, data["cell_tissue"][c]),
                                          overlap_column: overlap.get(c, "no")}
                                         for c in cells], columns)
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


def _request(rid, cell, compound_id, concentration, unit="uM", name="x", exposure="120"):
    return {"request_id": rid, "cell_model_id": f"cell{cell}", "compound_name": name, "compound_id": compound_id,
            "concentration": concentration, "concentration_unit": unit, "exposure_time_h": exposure}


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


def _label_rows(data, requests):
    """Labels for the ``r{drug}-{cell}-{code}`` requests: the synthetic responses."""
    labels = []
    for r in requests:
        drug, cell, code = r["request_id"][1:].split("-")
        row = np.flatnonzero((data["compound_index"] == int(drug)) & (data["cell_index"] == int(cell))
                             & (data["codes"] == int(code)))[0]
        labels.append({"request_id": r["request_id"], "log2_fold_change": float(data["responses"][row])})
    return labels


class HandoffTestCase(BundleTestCase):
    """Predict, acknowledge, release labels, score: the partner rehearsal in miniature."""

    def cohort(self, requests=None, labels=None, overlap=None, overlap_column="overlaps_training_donors",
               protocol=kdb.SCORING_PROTOCOL, cohort_label="SYNTHETIC test"):
        requests = requests if requests is not None else self.eval_requests()
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, requests, overlap=overlap,
                               overlap_column=overlap_column)
        record, _rows = kdb.run_predict(self.bundle_path, folder / "requests.csv", folder / "cells.csv",
                                        folder / "expression.csv", folder / "pred", cohort_label=cohort_label,
                                        protocol=protocol)
        labels = labels if labels is not None else _label_rows(self.data, requests)
        kdb.write_csv(folder / "labels.csv", labels, kdb.LABEL_COLUMNS)
        self.created = kdb.parse_utc(record["created_utc"])
        self.now = self.created + dt.timedelta(seconds=60)
        return folder, record

    def at(self, seconds):
        return (self.created + dt.timedelta(seconds=seconds)).isoformat()

    def receipt(self, folder, ack=1, commit_labels=True):
        receipt = kdb.make_receipt(folder / "pred" / "prediction_record.json", self.at(ack),
                                   folder / "labels.csv" if commit_labels else None, now=self.now)
        (folder / "receipt.json").write_text(json.dumps(receipt), encoding="utf-8")
        return receipt

    def score(self, folder, released=2, n_boot=50, make_receipt=True, **kwargs):
        if make_receipt:
            self.receipt(folder)
        kwargs.setdefault("bundle_path", self.bundle_path)
        return kdb.run_score(folder / "pred", folder / "labels.csv", folder / "cells.csv", folder / "receipt.json",
                             self.at(released), n_boot=n_boot, now=self.now, **kwargs)

    def prediction_rows(self, folder):
        with open(folder / "pred" / "predictions.csv", newline="", encoding="utf-8") as handle:
            return list(csv.DictReader(handle))


class LabelMatchingTest(HandoffTestCase):
    def test_label_columns_cannot_travel_with_requests(self):
        folder = self.root / "req"
        folder.mkdir()
        rows = [{**_request("a", 95, IDENTITIES[0]["broad_id"], 10.0), "log2_fold_change": "-1.0"}]
        kdb.write_csv(folder / "requests.csv", rows, kdb.REQUEST_COLUMNS + ("log2_fold_change",))
        with self.assertRaisesRegex(kdb.BundleError, "unexpected column"):
            kdb.read_csv(folder / "requests.csv", kdb.REQUEST_COLUMNS, kdb.REQUEST_OPTIONAL, "requests file")

    def test_duplicate_labels_are_refused(self):
        labels = _label_rows(self.data, self.eval_requests())
        folder, _ = self.cohort(labels=labels + [dict(labels[7], log2_fold_change=0.0)])
        with self.assertRaisesRegex(kdb.BundleError, "repeats request_id.*r0-90-7"):
            self.score(folder)

    def test_unexpected_or_blank_label_ids_are_refused(self):
        labels = _label_rows(self.data, self.eval_requests())
        folder, _ = self.cohort(labels=labels + [{"request_id": "never-asked", "log2_fold_change": -1.0}])
        with self.assertRaisesRegex(kdb.BundleError, "never predicted: never-asked"):
            self.score(folder)
        rows = self.prediction_rows(folder)
        with self.assertRaisesRegex(kdb.BundleError, "blank request_id"):
            kdb.score_rows(rows, labels + [{"request_id": " ", "log2_fold_change": 0.0}], [], n_boot=0)

    def test_every_request_is_reconciled(self):
        requests = self.eval_requests() + [
            _request("unknown-drug", 95, "BRD-K99999999", 10.0),
            _request("between-doses", 95, IDENTITIES[0]["broad_id"], 5.0)]
        labels = _label_rows(self.data, requests[:-2])
        dropped = {labels[3]["request_id"], labels[40]["request_id"], labels[300]["request_id"]}
        labels = [r for r in labels if r["request_id"] not in dropped]
        labels[10]["log2_fold_change"] = "NA"
        labels += [{"request_id": "unknown-drug", "log2_fold_change": -0.2},
                   {"request_id": "between-doses", "log2_fold_change": -0.3}]
        folder, _ = self.cohort(requests=requests, labels=labels)
        result = self.score(folder)
        rec = result["reconciliation"]
        self.assertEqual(rec["n_requests"], len(requests))
        self.assertEqual(rec["n_labels_matched"], len(requests) - 3)
        self.assertEqual(rec["status_counts"]["prediction_withheld"], 2)
        self.assertEqual(rec["status_counts"]["label_missing"], 3)
        self.assertEqual(rec["status_counts"]["label_not_finite"], 1)
        self.assertEqual(rec["status_counts"]["eligible"], len(requests) - 6)
        self.assertEqual(sum(rec["status_counts"].values()), len(requests))
        self.assertTrue(rec["accounted"])
        self.assertEqual(rec["withheld_predictions_by_model"]["bounded_expression"],
                         {"unknown_compound": 1, "unsupported_dose": 1})
        out = kdb.write_score(result, self.root / "score")
        with open(out / "reconciliation.csv", newline="", encoding="utf-8") as handle:
            table = list(csv.DictReader(handle))
        self.assertEqual(sorted(r["request_id"] for r in table), sorted(r["request_id"] for r in requests))
        status = {r["request_id"]: r["status"] for r in table}
        self.assertEqual({status[i] for i in dropped}, {"label_missing"})
        self.assertEqual(status["unknown-drug"], "prediction_withheld")
        with self.assertRaisesRegex(kdb.BundleError, "exists"):
            kdb.write_score(self.score(folder, make_receipt=False), out)

    def test_partner_metric_equals_the_training_definition(self):
        folder, _ = self.cohort()
        result = self.score(folder)
        rows = self.prediction_rows(folder)
        labels = {r["request_id"]: float(r["log2_fold_change"]) for r in _label_rows(self.data, self.eval_requests())}
        y = np.array([labels[r["request_id"]] for r in rows])
        pred = np.array([float(r["pred_bounded_expression"]) for r in rows])
        comp = np.array([0 if r["bundle_broad_id"] == IDENTITIES[0]["broad_id"] else 1 for r in rows])
        dose = np.array([int(r["dose_index"]) for r in rows])
        cell = np.array([int(r["cell_model_id"][4:]) for r in rows])
        self.assertAlmostEqual(result["point"]["bounded_expression"]["cell_effect_mae_compound_macro"],
                               dsd._cell_effect_mae(y, pred, comp, dose, cell)[0], places=12)


class ExposureTest(HandoffTestCase):
    def test_equivalent_spellings_are_one_exposure(self):
        for given, expected in (("24", "24"), ("24.0", "24"), (" 24.00 ", "24"), ("2.4e1", "24"), ("72.5", "72.5"),
                                ("", "unknown"), ("unknown", "unknown"), ("NA", "unknown"), ("Not recorded", "unknown")):
            self.assertEqual(kdb.normalize_exposure(given), (expected, None), given)
        for given in ("-5", "0", "inf", "nan h", "24h", "one day"):
            self.assertIsNone(kdb.normalize_exposure(given)[0], given)

    def _scored_with_exposure(self, folder, exposure_of_cell):
        rows = self.prediction_rows(folder)
        for row in rows:
            row["exposure_time_h"] = exposure_of_cell(int(row["cell_model_id"][4:]))
        labels = kdb.read_csv(folder / "labels.csv", kdb.LABEL_COLUMNS)
        cells = kdb.read_csv(folder / "cells.csv", kdb.CELL_COLUMNS, kdb.CELL_OPTIONAL)
        return kdb.score_rows(rows, labels, cells, n_boot=20)

    def test_24_and_24_0_score_identically(self):
        folder, _ = self.cohort()
        plain = self._scored_with_exposure(folder, lambda c: "24")
        mixed = self._scored_with_exposure(folder, lambda c: "24.0" if c % 2 else "24")
        self.assertEqual(plain["point"], mixed["point"])
        self.assertEqual(plain["differences_cell_effect_mae"], mixed["differences_cell_effect_mae"])
        self.assertEqual({r["exposure_normalized"] for r in mixed["_reconciliation_rows"]}, {"24"})
        # a real difference in exposure does split the groups
        split = self._scored_with_exposure(folder, lambda c: "48" if c % 2 else "24")
        self.assertNotEqual(plain["point"], split["point"])

    def test_unknown_exposure_stays_unknown_and_invalid_is_excluded(self):
        folder, _ = self.cohort()
        result = self._scored_with_exposure(folder, lambda c: {90: "unknown", 91: "", 92: "-3"}.get(c, "24"))
        by_cell = defaultdict(set)
        for rec in result["_reconciliation_rows"]:
            by_cell[rec["cell_model_id"]].add((rec["exposure_normalized"], rec["status"]))
        self.assertEqual(by_cell["cell90"], {("unknown", "eligible")})
        self.assertEqual(by_cell["cell91"], {("unknown", "eligible")})
        self.assertEqual(by_cell["cell92"], {("", "exposure_invalid")})
        self.assertEqual(by_cell["cell93"], {("24", "eligible")})
        self.assertEqual(result["reconciliation"]["status_counts"]["exposure_invalid"], 16)
        # cells 90 and 91 share the unknown-exposure groups, not the 24 h groups
        unknown_rows = [r for r in result["_reconciliation_rows"] if r["exposure_normalized"] == "unknown"]
        self.assertEqual(len(unknown_rows), 32)
        self.assertTrue(all(r["in_primary_comparison"] == "yes" for r in unknown_rows))


class DonorOverlapTest(HandoffTestCase):
    def test_overlap_must_be_stated(self):
        cases = [({"overlaps_training_donors": "no"}, ("no", None)),
                 ({"overlaps_training_donors": "YES"}, ("yes", None)),
                 ({"overlaps_training_donors": ""}, ("unknown", "overlap_not_stated")),
                 ({"overlaps_training_donors": "unknown"}, ("unknown", "overlap_not_stated")),
                 ({"overlaps_training_donors": "probably not"}, ("unknown", "overlap_value_not_yes_no_unknown")),
                 ({}, ("unknown", "overlap_column_absent")),
                 ({"overlaps_training_cell_lines": "no"}, ("no", None)),
                 ({"overlaps_training_donors": "no", "overlaps_training_cell_lines": "yes"},
                  ("unknown", "overlap_columns_disagree")),
                 ({"overlaps_training_donors": "no", "overlaps_training_cell_lines": ""}, ("no", None))]
        for row, expected in cases:
            self.assertEqual(kdb.donor_overlap_status(row), expected, row)

    def test_unknown_or_overlapping_donors_are_excluded_and_reported(self):
        folder, _ = self.cohort(overlap={90: "yes", 91: "yes", 94: "", 95: "maybe"})
        result = self.score(folder)
        counts = result["reconciliation"]["status_counts"]
        self.assertEqual(counts["donor_overlaps_training"], 2 * 16)
        self.assertEqual(counts["donor_overlap_unknown"], 2 * 16)
        for drug in result["per_compound"].values():
            # donors 45 (cells 90, 91) and 47 (cells 94, 95) drop out; 13 of 15 remain
            self.assertEqual(drug["n_independent_donor_groups"], 13)
            self.assertEqual(drug["n_independent_donor_groups_contributing"], 13)
        self.assertEqual(result["reconciliation"]["n_independent_donor_groups_in_comparison"], 13)

    def test_cells_file_without_overlap_column_gives_insufficient_evidence(self):
        folder, _ = self.cohort(overlap_column=None)
        result = self.score(folder)
        self.assertEqual(result["reconciliation"]["status_counts"]["donor_overlap_unknown"],
                         len(self.eval_requests()))
        self.assertEqual(result["answer"]["answer"], "insufficient evidence")
        report = kdb.check_metadata(kdb.load_bundle(self.bundle_path),
                                    kdb.read_csv(folder / "requests.csv", kdb.REQUEST_COLUMNS),
                                    kdb.read_csv(folder / "cells.csv", kdb.CELL_COLUMNS, kdb.CELL_OPTIONAL))
        self.assertTrue(any("no overlaps_training_donors column" in n for n in report["notes"]))
        self.assertEqual(report["independent_donor_groups_by_drug"]["drug-up"], {"n": 0, "enough": False})

    def test_donors_are_counted_per_drug(self):
        # drug-down is requested on 8 donors only (cells 90-105), drug-up on all 15
        requests = [r for r in self.eval_requests() if r["request_id"].startswith("r0")
                    or int(r["request_id"].split("-")[1]) < 106]
        folder, _ = self.cohort(requests=requests)
        result = self.score(folder, n_boot=kdb.PLAN_N_BOOT)
        drugs = {v["name"]: v for v in result["per_compound"].values()}
        self.assertEqual(drugs["drug-up"]["n_independent_donor_groups"], 15)
        self.assertEqual(drugs["drug-up"]["status"], "evaluated")
        self.assertEqual(drugs["drug-down"]["n_independent_donor_groups"], 8)
        self.assertEqual(drugs["drug-down"]["status"], "insufficient evidence")
        self.assertEqual(result["compounds_in_comparison"], ["drug-up"])
        notes = {r["comparison_note"] for r in result["_reconciliation_rows"] if r["bundle_compound"] == "drug-down"}
        self.assertEqual(notes, {"drug has too few independent donor groups"})
        report = kdb.check_metadata(kdb.load_bundle(self.bundle_path),
                                    kdb.read_csv(folder / "requests.csv", kdb.REQUEST_COLUMNS),
                                    kdb.read_csv(folder / "cells.csv", kdb.CELL_COLUMNS, kdb.CELL_OPTIONAL))
        self.assertEqual(report["independent_donor_groups_by_drug"],
                         {"drug-up": {"n": 15, "enough": True}, "drug-down": {"n": 8, "enough": False}})


class EvidenceTest(HandoffTestCase):
    def test_expression_that_carries_signal_is_found(self):
        folder, _ = self.cohort()
        result = self.score(folder, n_boot=kdb.PLAN_N_BOOT)
        self.assertEqual(result["answer"]["answer"], "expression helps")
        self.assertEqual(result["cohort_label"], "SYNTHETIC test")
        for m, b in kdb.COMPARISONS:
            self.assertEqual(result["differences_cell_effect_mae"][f"{m}_minus_{b}"]["verdict"], "expression better")

    def test_too_few_donors_says_insufficient_evidence(self):
        # 6 of the 15 donors overlap the training lines: 9 independent donors remain for each drug
        folder, _ = self.cohort(overlap={c: "yes" for c in range(90, 102)})
        result = self.score(folder, n_boot=kdb.PLAN_N_BOOT)
        self.assertEqual(result["answer"]["answer"], "insufficient evidence")
        self.assertEqual(result["compounds_in_comparison"], [])
        for drug in result["per_compound"].values():
            self.assertEqual(drug["status"], "insufficient evidence")
            self.assertEqual(drug["n_independent_donor_groups"], 9)
        for entry in result["differences_cell_effect_mae"].values():
            self.assertEqual(entry["verdict"], "insufficient evidence")
            self.assertNotIn("not demonstrated", json.dumps(entry))

    def test_too_few_draws_or_no_labels_is_insufficient_evidence(self):
        folder, _ = self.cohort()
        result = self.score(folder, n_boot=50)
        self.assertEqual(result["answer"]["answer"], "insufficient evidence")
        self.assertIn("50 resampling draws", result["answer"]["because"][0])
        rows = self.prediction_rows(folder)
        cells = kdb.read_csv(folder / "cells.csv", kdb.CELL_COLUMNS, kdb.CELL_OPTIONAL)
        empty = kdb.score_rows(rows, [], cells, n_boot=kdb.PLAN_N_BOOT)
        self.assertEqual(empty["answer"]["answer"], "insufficient evidence")
        self.assertEqual(empty["reconciliation"]["status_counts"]["label_missing"], len(rows))

    def test_one_undecided_comparison_is_not_read_as_negative(self):
        def answer(*verdicts):
            differences = {f"{m}_minus_{b}": {"verdict": v} for (m, b), v in zip(kdb.COMPARISONS, verdicts)}
            return kdb._answer(differences, [])["answer"]
        self.assertEqual(answer("not demonstrated", "insufficient evidence", "not demonstrated", "not demonstrated"),
                         "insufficient evidence")
        self.assertEqual(answer("not demonstrated", "not demonstrated", "not demonstrated", "not demonstrated"),
                         "not demonstrated")
        self.assertEqual(answer("expression better", "insufficient evidence", "expression better",
                                "expression better"), "expression helps")
        self.assertEqual(answer("expression better", "not demonstrated", "not demonstrated", "expression better"),
                         "not demonstrated")


class ReceiptTest(HandoffTestCase):
    def test_successful_handoff_reports_what_was_verified(self):
        folder, record = self.cohort()
        result = self.score(folder)
        handoff = result["handoff"]
        self.assertEqual(handoff["prediction_record_sha256"], record["record_sha256"])
        self.assertTrue(handoff["labels_committed_in_receipt"])
        self.assertIn("partner receipt digest equals the frozen record's SHA-256", handoff["verified_by_software"])
        self.assertIn("labels file equals the one committed in the receipt", handoff["verified_by_software"])
        self.assertTrue(any("independent timestamp" in item for item in handoff["depends_on_partner"]))

    def test_receipt_must_follow_the_record_and_precede_the_labels(self):
        folder, _ = self.cohort()
        record_path = folder / "pred" / "prediction_record.json"
        with self.assertRaisesRegex(kdb.BundleError, "cannot precede"):
            kdb.make_receipt(record_path, self.at(-1), now=self.now)
        with self.assertRaisesRegex(kdb.BundleError, "future"):
            kdb.make_receipt(record_path, self.at(120), now=self.now)
        self.receipt(folder, ack=5)
        for released in (5, 4):
            with self.assertRaisesRegex(kdb.BundleError, "not be blinded"):
                self.score(folder, released=released, make_receipt=False)
        with self.assertRaisesRegex(kdb.BundleError, "future"):
            self.score(folder, released=61, make_receipt=False)
        receipt = json.loads((folder / "receipt.json").read_text())
        (folder / "receipt.json").write_text(json.dumps(dict(receipt, acknowledged_utc=self.at(-10))))
        with self.assertRaisesRegex(kdb.BundleError, "precedes the prediction record"):
            self.score(folder, released=6, make_receipt=False)
        (folder / "receipt.json").write_text(json.dumps(dict(receipt, receipt_format="something else")))
        with self.assertRaisesRegex(kdb.BundleError, "receipt format"):
            self.score(folder, released=6, make_receipt=False)

    def test_altered_prediction_record_is_refused(self):
        folder, record = self.cohort()
        self.receipt(folder)
        record_path = folder / "pred" / "prediction_record.json"
        original = record_path.read_text()
        # an edit that leaves the record's own hash stale
        record_path.write_text(original.replace(record["created_utc"], self.at(-3600)))
        with self.assertRaisesRegex(kdb.BundleError, "has been altered"):
            self.score(folder, make_receipt=False)
        # a consistent re-hash still disagrees with the digest the partner kept
        body = dict(record, created_utc=self.at(-3600))
        body.pop("record_sha256")
        body["record_sha256"] = kdb.sha256_bytes(kdb.canonical_json(body).encode("utf-8"))
        record_path.write_text(json.dumps(body))
        with self.assertRaisesRegex(kdb.BundleError, "receipt does not match"):
            self.score(folder, make_receipt=False)
        record_path.write_text(original)
        self.assertIn("answer", self.score(folder, make_receipt=False))

    def test_altered_predictions_cells_or_labels_are_refused(self):
        folder, _ = self.cohort()
        self.receipt(folder)
        cells = (folder / "cells.csv").read_text()
        (folder / "cells.csv").write_text(cells.replace("donor45", "donor46", 1))
        with self.assertRaisesRegex(kdb.BundleError, "cells file differs"):
            self.score(folder, make_receipt=False)
        (folder / "cells.csv").write_text(cells)
        labels = (folder / "labels.csv").read_text()
        (folder / "labels.csv").write_text(labels.replace("r0-90-0,", "r0-90-0,1", 1))
        with self.assertRaisesRegex(kdb.BundleError, "committed to in the receipt"):
            self.score(folder, make_receipt=False)
        (folder / "labels.csv").write_text(labels)
        with open(folder / "pred" / "predictions.csv", "a", encoding="utf-8") as handle:
            handle.write("\n")
        with self.assertRaisesRegex(kdb.BundleError, "differs from the file recorded"):
            self.score(folder, make_receipt=False)

    def test_receipt_without_label_commitment_is_reported(self):
        folder, _ = self.cohort()
        self.receipt(folder, commit_labels=False)
        result = self.score(folder, make_receipt=False)
        self.assertFalse(result["handoff"]["labels_committed_in_receipt"])
        self.assertNotIn("labels file equals the one committed in the receipt",
                         result["handoff"]["verified_by_software"])

    def test_record_fixes_the_scoring_protocol(self):
        folder, record = self.cohort()
        body = dict(record, scoring_protocol={"version": "qhl-known-drug-scoring/1", "sha256": "0" * 64})
        body.pop("record_sha256")
        body["record_sha256"] = kdb.sha256_bytes(kdb.canonical_json(body).encode("utf-8"))
        (folder / "pred" / "prediction_record.json").write_text(json.dumps(body))
        with self.assertRaisesRegex(kdb.BundleError, "fixed scoring protocol"):
            self.score(folder)

    def test_predictions_are_write_once(self):
        folder = _write_inputs(self.root / "in", self.data, self.donor_of_cell, self.eval_requests()[:4])
        _predict(self.bundle_path, folder, out_name="once")
        with self.assertRaisesRegex(kdb.BundleError, "write-once"):
            _predict(self.bundle_path, folder, out_name="once")


class Protocol3Test(HandoffTestCase):
    """Scoring protocol 3 on SYNTHETIC files: donor clearance, exact counts, the bundle, versions."""

    PROTOCOL_2_SHA256 = "7180077f54812c8386f7dec2ff23ac73eb429c8c76a8fad777ff140a743c58b9"

    def fresh(self):
        import shutil
        shutil.rmtree(self.root / "in", ignore_errors=True)

    def test_contradictory_donor_statements_exclude_the_whole_donor(self):
        # donor45 = cells 90 (no) and 91 (yes); donor46 = cells 92 (no) and 93 (blank)
        overlap = {90: "no", 91: "yes", 92: "no", 93: ""}
        folder, _ = self.cohort(overlap=overlap)
        result = self.score(folder)
        counts = result["reconciliation"]["status_counts"]
        self.assertEqual(counts["donor_overlap_contradictory"], 4 * 16)
        self.assertEqual(counts["donor_overlaps_training"] + counts["donor_overlap_unknown"], 0)
        self.assertEqual(set(result["reconciliation"]["contradictory_donor_groups"]), {"donor45", "donor46"})
        self.assertIn("cell90=no", result["reconciliation"]["contradictory_donor_groups"]["donor45"])
        for drug in result["per_compound"].values():
            self.assertEqual(drug["n_independent_donor_groups"], 13)
        report = kdb.check_metadata(kdb.load_bundle(self.bundle_path),
                                    kdb.read_csv(folder / "requests.csv", kdb.REQUEST_COLUMNS),
                                    kdb.read_csv(folder / "cells.csv", kdb.CELL_COLUMNS, kdb.CELL_OPTIONAL))
        self.assertEqual(report["donor_clearance"], {"cleared": 13, "contradictory": 2})
        self.assertEqual(report["independent_donor_groups_by_drug"]["drug-up"]["n"], 13)
        # a protocol 2 record keeps its original, per-cell meaning: cells 90 and 92 were scored
        self.fresh()
        folder, _ = self.cohort(overlap=overlap, protocol=kdb.SCORING_PROTOCOL_V2)
        legacy = self.score(folder, bundle_path=None)
        self.assertEqual(legacy["scoring_protocol"], kdb.SCORING_PROTOCOL_V2)
        self.assertNotIn("donor_overlap_contradictory", legacy["reconciliation"]["status_counts"])
        for drug in legacy["per_compound"].values():
            self.assertEqual(drug["n_independent_donor_groups"], 15)

    def test_same_donor_cells_that_all_say_no_are_cleared(self):
        folder, _ = self.cohort()
        result = self.score(folder)
        self.assertEqual(result["reconciliation"]["donor_clearance"], {"cleared": 15})
        self.assertEqual(result["reconciliation"]["contradictory_donor_groups"], {})

    def test_per_drug_counts_add_up_to_the_reconciliation(self):
        requests = [r for r in self.eval_requests() if r["request_id"].startswith("r0")
                    or int(r["request_id"].split("-")[1]) < 106]
        folder, _ = self.cohort(requests=requests)
        result = self.score(folder, n_boot=kdb.PLAN_N_BOOT)
        drugs = {v["name"]: v for v in result["per_compound"].values()}
        self.assertEqual(drugs["drug-down"]["status"], "insufficient evidence")
        self.assertEqual(drugs["drug-down"]["n_rows_in_comparison"], 0)
        self.assertEqual(drugs["drug-down"]["n_rows_contributing"], 16 * 8)
        out = kdb.write_score(result, folder / "score")
        with open(out / "reconciliation.csv", newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        self.assertIn("bundle_broad_id", rows[0])
        self.assertIn("assay_batch", rows[0])
        marked = defaultdict(int)
        for row in rows:
            marked[row["bundle_broad_id"]] += row["in_primary_comparison"] == "yes"
        for broad, drug in result["per_compound"].items():
            self.assertEqual(drug["n_rows_in_comparison"], marked[broad])
        self.assertEqual(sum(marked.values()), result["reconciliation"]["n_rows_in_primary_comparison"])
        # the check itself stops scoring on a mismatch
        bad = {b: dict(v) for b, v in result["per_compound"].items()}
        first = next(iter(bad))
        bad[first]["n_rows_in_comparison"] += 1
        with self.assertRaisesRegex(kdb.BundleError, "marked yes"):
            kdb.check_comparison_counts(bad, rows, result["reconciliation"])
        # protocol 2 counted contributing rows of a drug that was not compared
        self.fresh()
        folder, _ = self.cohort(requests=requests, protocol=kdb.SCORING_PROTOCOL_V2)
        legacy = self.score(folder, n_boot=kdb.PLAN_N_BOOT, bundle_path=None)
        legacy_drugs = {v["name"]: v for v in legacy["per_compound"].values()}
        self.assertEqual(legacy_drugs["drug-down"]["n_rows_in_comparison"], 16 * 8)

    def test_a_partner_study_verdict_needs_the_registered_frozen_bundle(self):
        folder, record = self.cohort(cohort_label="partner pilot")
        with self.assertRaisesRegex(kdb.BundleError, "needs the bundle"):
            self.score(folder, bundle_path=None)
        result = self.score(folder, make_receipt=False)
        self.assertEqual(result["verdict_scope"]["scope"], "rehearsal only: no partner-study verdict")
        self.assertEqual(result["verdict_scope"]["reasons"], ["bundle is not registered as frozen for the partner study"])
        self.assertEqual(result["answer"]["scope"], "rehearsal only: no partner-study verdict")
        content = record["bundle"]["content_sha256"]
        with mock.patch.dict(kdb.FROZEN_PARTNER_BUNDLES, {content: "synthetic test bundle"}):
            result = self.score(folder, make_receipt=False)
        self.assertEqual(result["verdict_scope"]["scope"], "partner study")
        self.assertTrue(result["verdict_scope"]["partner_study_verdict"])
        self.fresh()
        folder, record = self.cohort()  # labelled SYNTHETIC
        with mock.patch.dict(kdb.FROZEN_PARTNER_BUNDLES, {content: "synthetic test bundle"}):
            result = self.score(folder)
        self.assertFalse(result["verdict_scope"]["partner_study_verdict"])
        self.assertIn("cohort labelled 'SYNTHETIC test'", result["verdict_scope"]["reasons"])
        self.assertIn("1429a972c134447bb849806ae7e82530c1e545b00821a6460e712a9f924d02ec", kdb.FROZEN_PARTNER_BUNDLES)

    def test_protocol_versions_and_receipts_keep_their_meaning(self):
        self.assertEqual(kdb.protocol_sha256(kdb.SCORING_PROTOCOL_V2), self.PROTOCOL_2_SHA256)
        self.assertNotEqual(kdb.protocol_sha256(kdb.SCORING_PROTOCOL_V3), self.PROTOCOL_2_SHA256)
        folder, record = self.cohort(protocol=kdb.SCORING_PROTOCOL_V2)
        self.assertEqual(record["scoring_protocol"], {"version": kdb.SCORING_PROTOCOL_V2,
                                                      "sha256": self.PROTOCOL_2_SHA256})
        # a receipt written before protocol 3 (format 1, no protocol field) is still accepted
        receipt = self.receipt(folder)
        legacy_receipt = {k: v for k, v in receipt.items() if k != "scoring_protocol"}
        legacy_receipt["receipt_format"] = kdb.RECEIPT_FORMAT_V1
        (folder / "receipt.json").write_text(json.dumps(legacy_receipt), encoding="utf-8")
        result = self.score(folder, make_receipt=False, bundle_path=None)
        self.assertEqual(result["scoring_protocol"], kdb.SCORING_PROTOCOL_V2)
        self.assertIsNone(result["verdict_scope"]["partner_study_verdict"])
        # a format-2 receipt must name the record's protocol
        receipt["scoring_protocol"] = {"version": kdb.SCORING_PROTOCOL_V3, "sha256": kdb.protocol_sha256()}
        (folder / "receipt.json").write_text(json.dumps(receipt), encoding="utf-8")
        with self.assertRaisesRegex(kdb.BundleError, "different scoring protocol"):
            self.score(folder, make_receipt=False, bundle_path=None)
        # a record whose protocol text this scorer does not hold is refused, even if re-hashed
        path = folder / "pred" / "prediction_record.json"
        forged = json.loads(path.read_text(encoding="utf-8"))
        forged["scoring_protocol"] = {"version": kdb.SCORING_PROTOCOL_V2, "sha256": "0" * 64}
        body = {k: v for k, v in forged.items() if k != "record_sha256"}
        forged["record_sha256"] = kdb.sha256_bytes(kdb.canonical_json(body).encode("utf-8"))
        path.write_text(json.dumps(forged), encoding="utf-8")
        with self.assertRaisesRegex(kdb.BundleError, "does not hold"):
            self.score(folder, bundle_path=None)
        with self.assertRaises(kdb.BundleError):
            kdb.scoring_protocol("qhl-known-drug-scoring/9")


class RehearsalTest(BundleTestCase):
    """The partner commands in separate processes, on SYNTHETIC files only."""

    def run_cli(self, *args, ok=True):
        done = subprocess.run([sys.executable, str(SRC / "known_drug_bundle.py"), *map(str, args)],
                              capture_output=True, text=True, timeout=120)
        if ok:
            self.assertEqual(done.returncode, 0, done.stderr)
            return json.loads(done.stdout)
        self.assertNotEqual(done.returncode, 0)
        return done.stderr

    def test_synthetic_rehearsal_end_to_end(self):
        cohort, pred, partner, out = (self.root / n for n in ("cohort", "pred", "partner", "score"))
        summary = self.run_cli("synthetic-cohort", "--bundle", self.bundle_path, "--out", cohort, "--n-donors", 14)
        self.assertTrue(summary["SYNTHETIC"])
        self.assertIn("not empty", self.run_cli("synthetic-cohort", "--bundle", self.bundle_path, "--out", cohort,
                                                ok=False))
        check = self.run_cli("check", "--bundle", self.bundle_path, "--requests", cohort / "requests.csv",
                             "--cells", cohort / "cells.csv", "--genes", cohort / "genes.txt")
        self.assertEqual(check["status_counts"], {"supported": 2 * 17 * 8, "unknown_compound": 1,
                                                  "unsupported_dose": 1})
        self.assertEqual(check["donor_overlap"], {"no": 15, "yes": 1, "unknown": 1})
        record = self.run_cli("predict", "--bundle", self.bundle_path, "--requests", cohort / "requests.csv",
                              "--cells", cohort / "cells.csv", "--expression", cohort / "expression.csv",
                              "--cohort-label", "SYNTHETIC rehearsal", "--out", pred)
        receipt = self.run_cli("receipt", "--record", pred / "prediction_record.json", "--labels",
                               cohort / "labels.csv", "--acknowledged-utc", record["created_utc"],
                               "--out", partner / "receipt.json")
        self.assertEqual(receipt["prediction_record_sha256"], record["record_sha256"])
        released = kdb.parse_utc(record["created_utc"]) + dt.timedelta(seconds=1)
        while dt.datetime.now(dt.timezone.utc) < released:
            time.sleep(0.05)
        args = ("score", "--predictions", pred, "--labels", cohort / "labels.csv", "--cells", cohort / "cells.csv",
                "--receipt", partner / "receipt.json", "--labels-released-utc", released.isoformat(),
                "--bundle", self.bundle_path, "--out", out)
        summary = self.run_cli(*args)
        self.assertEqual(summary["cohort_label"], "SYNTHETIC rehearsal")
        rec = summary["reconciliation"]
        self.assertTrue(rec["accounted"])
        self.assertEqual(rec["n_requests"], 2 * 17 * 8 + 2)
        self.assertEqual(rec["status_counts"]["prediction_withheld"], 2)
        self.assertEqual(rec["status_counts"]["label_missing"], 3)
        self.assertEqual(rec["status_counts"]["label_not_finite"], 1)
        self.assertEqual(rec["reason_counts_any"]["donor_overlaps_training"], 2 * 8)
        self.assertEqual(rec["reason_counts_any"]["donor_overlap_unknown"], 2 * 8)
        for drug in summary["drugs"].values():
            # 14 donors: one overlaps, one unstated; the unknown-exposure donor has no partner cell
            self.assertEqual(drug["n_independent_donor_groups"], 12)
            self.assertEqual(drug["n_independent_donor_groups_contributing"], 11)
            self.assertEqual(drug["status"], "evaluated")
        with open(out / "reconciliation.csv", newline="", encoding="utf-8") as handle:
            table = list(csv.DictReader(handle))
        self.assertEqual(len(table), rec["n_requests"])
        self.assertEqual({r["exposure_normalized"] for r in table}, {"72", "unknown"})
        self.assertIn("exists", self.run_cli(*args, ok=False))


if __name__ == "__main__":
    unittest.main()
