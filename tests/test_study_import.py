"""Synthetic checks for the traceable study importer.

No PRISM, DepMap or GDSC download is needed. Every file here is SYNTHETIC.
The checks show that endpoint kinds stay distinct, that only numbers become
labels, that only pretreatment measurements can be predictors, that reserved
outcome columns are never read (GDSC2 raw INTENSITY and fitted LN_IC50, AUC,
RMSE, Z_SCORE), that the same experiment is recognised across releases even
when its metadata was corrected, and that a study used to choose an equation
can no longer give independent confirmation.
"""

import csv
import gzip
import io
import json
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

SRC = Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC))
import study_import as si  # noqa: E402

SECRET = "SECRET-OUTCOME-7731"
MANIFESTS = Path(__file__).resolve().parents[1] / "experiments" / "data-manifests"


def _obs(**overrides):
    fields = dict(study="SYN", release="1", source_file="f.csv", source_sha256="0" * 64, assay="synthetic",
                  endpoint_kind="viability", endpoint_name="log2 ratio", endpoint_unit="log2", timing="post_treatment",
                  drug_source_id="D1", cell_source_id="C1", dose_original="100", dose_unit_original="nM",
                  exposure_original="3", exposure_unit_original="days", value_original="-0.5")
    fields.update(overrides)
    return si.observation(**fields)


def _write_xlsx(path, header, rows):
    """A minimal SYNTHETIC xlsx: shared strings for text, numbers inline."""
    strings, index = [], {}

    def sid(text):
        if text not in index:
            index[text] = len(strings)
            strings.append(text)
        return index[text]

    def cell(ref, value):
        if isinstance(value, str):
            return f'<c r="{ref}" t="s"><v>{sid(value)}</v></c>'
        return f'<c r="{ref}"><v>{value}</v></c>'

    lines = []
    for r, values in enumerate([header] + rows, start=1):
        cells = "".join(cell(f"{si._letters_for(c)}{r}", v) for c, v in enumerate(values))
        lines.append(f'<row r="{r}">{cells}</row>')
    ns = 'xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"'
    rel = 'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"'
    sheet = f'<?xml version="1.0"?><worksheet {ns}><sheetData>{"".join(lines)}</sheetData></worksheet>'
    shared = (f'<?xml version="1.0"?><sst {ns}>' + "".join(f"<si><t>{s}</t></si>" for s in strings) + "</sst>")
    workbook = f'<?xml version="1.0"?><workbook {ns} {rel}><sheets><sheet name="S" sheetId="1" r:id="rId1"/></sheets></workbook>'
    rels = ('<?xml version="1.0"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="worksheet" Target="worksheets/sheet1.xml"/></Relationships>')
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("xl/workbook.xml", workbook)
        z.writestr("xl/_rels/workbook.xml.rels", rels)
        z.writestr("xl/sharedStrings.xml", shared)
        z.writestr("xl/worksheets/sheet1.xml", sheet)


class LabelTest(unittest.TestCase):
    def test_only_finite_numbers_are_labels(self):
        self.assertEqual(si.numeric_label(" -0.25 "), (-0.25, "numeric", None))
        for text in ("reduced viability", ">10", "<0.01", "sensitive", "inf", "nan?"):
            value, status, note = si.numeric_label(text)
            self.assertIsNone(value)
            self.assertEqual(status, "text_not_a_label")
            self.assertEqual(note, text)
        for text in ("", "NA", "nan", None, "  "):
            self.assertEqual(si.numeric_label(text)[1], "missing")

    def test_text_becomes_an_evidence_note_not_a_value(self):
        record = _obs(value_original="cells rounded up")
        self.assertIsNone(record["value"])
        self.assertEqual(record["value_status"], "text_not_a_label")
        self.assertIn("cells rounded up", record["evidence_note"])

    def test_units_are_converted_and_originals_kept(self):
        record = _obs()
        self.assertAlmostEqual(record["dose_uM"], 0.1)
        self.assertEqual(record["exposure_h"], 72.0)
        self.assertEqual((record["dose_original"], record["dose_unit_original"]), ("100", "nM"))
        unknown = _obs(dose_unit_original="mg/ml", exposure_unit_original=None, exposure_original="4")
        self.assertIsNone(unknown["dose_uM"])
        self.assertIsNone(unknown["exposure_h"])
        self.assertEqual(unknown["exposure_original"], "4")


class EndpointTest(unittest.TestCase):
    def test_kinds_and_timing_are_checked(self):
        with self.assertRaises(ValueError):
            _obs(endpoint_kind="viability_or_ic50")
        with self.assertRaises(ValueError):
            _obs(timing="pretreatment")  # a viability readout is a response to treatment
        with self.assertRaises(ValueError):
            _obs(unexpected_field=1)

    def test_endpoints_never_mix_in_one_label_set(self):
        viability = _obs()
        ic50 = _obs(endpoint_kind="ic50", endpoint_name="LN_IC50", endpoint_unit="ln(uM)", value_original="1.2")
        auc = _obs(endpoint_kind="auc", endpoint_name="AUC", endpoint_unit="fraction", value_original="0.8")
        with self.assertRaises(ValueError):
            si.assert_one_endpoint([viability, ic50])
        with self.assertRaises(ValueError):
            si.numeric_labels([ic50, auc])
        labels, counts = si.numeric_labels([viability, _obs(value_original="reduced"), _obs(value_original="NA")])
        self.assertEqual(len(labels), 1)
        self.assertEqual(counts, {"numeric": 1, "text_not_a_label": 1, "missing": 1})

    def test_only_pretreatment_measurements_are_predictors(self):
        before = _obs(endpoint_kind="rna", endpoint_name="TP53", endpoint_unit="log2(TPM+1)", timing="pretreatment",
                      value_original="5.1")
        after = _obs(endpoint_kind="rna", endpoint_name="TP53", endpoint_unit="log2(TPM+1)", timing="post_treatment",
                     value_original="4.0")
        self.assertTrue(si.assert_predictors([before]))
        with self.assertRaises(ValueError):
            si.assert_predictors([before, after])
        with self.assertRaises(ValueError):
            si.assert_predictors([_obs()])


class LongTableTest(unittest.TestCase):
    def _morphology_file(self, directory):
        path = Path(directory) / "synthetic_morphology.csv"
        with open(path, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["compound", "model", "donor", "conc", "unit", "hours", "feature", "value", "plate"])
            writer.writerow(["D1", "M1", "P1", "1", "uM", "48", "nuclear_area", "212.5", "PL1"])
            writer.writerow(["D1", "M2", "P1", "1000", "nM", "48", "nuclear_area", "rounded, detached", "PL1"])
            writer.writerow(["D1", "M3", "P2", "1", "uM", "48", "nuclear_area", SECRET, "PL2"])
        return path

    def _spec(self, reserved=False):
        return {"study": "SYN-morphology", "release": "1", "assay": "synthetic imaging", "endpoint_kind": "morphology",
                "timing": "post_treatment", "reserved": reserved,
                "columns": {"drug_source_id": "compound", "cell_source_id": "model", "donor_source_id": "donor",
                            "dose_original": "conc", "dose_unit_original": "unit", "exposure_original": "hours",
                            "endpoint_name": "feature", "value_original": "value", "replicate_link": "plate"},
                "fixed": {"exposure_unit_original": "h", "endpoint_unit": "um^2", "control": "DMSO"}}

    def test_morphology_is_its_own_endpoint_with_text_kept_as_evidence(self):
        with tempfile.TemporaryDirectory() as d:
            records = si.import_long_table(self._morphology_file(d), self._spec())
        self.assertEqual({r["endpoint_kind"] for r in records}, {"morphology"})
        self.assertEqual(records[0]["value"], 212.5)
        self.assertAlmostEqual(records[1]["dose_uM"], 1.0)
        self.assertEqual(records[1]["value_status"], "text_not_a_label")
        self.assertIn("rounded", records[1]["evidence_note"])
        self.assertEqual(records[0]["source_locator"], "line 2")
        self.assertEqual(len(records[0]["source_sha256"]), 64)

    def test_reserved_outcomes_are_not_read(self):
        with tempfile.TemporaryDirectory() as d:
            records = si.import_long_table(self._morphology_file(d), self._spec(reserved=True))
        self.assertTrue(all(r["value_status"] == "reserved" and r["value_original"] is None for r in records))
        self.assertNotIn(SECRET, json.dumps(records))
        with self.assertRaises(ValueError):  # a reserved value must not even be passed in
            si.observation(reserved=True, study="S", release="1", assay="a", endpoint_kind="viability",
                           timing="post_treatment", value_original="1.0")


class ReleaseTest(unittest.TestCase):
    def test_same_experiment_with_corrected_metadata_is_one_experiment(self):
        old = [{"DATASET": "G", "MODEL": "M1", "DRUG": "1", "MAX_CONC": "10", "CURVE": "11"},
               {"DATASET": "G", "MODEL": "M2", "DRUG": "1", "MAX_CONC": "10", "CURVE": "12"},
               {"DATASET": "G", "MODEL": "M3", "DRUG": "2", "MAX_CONC": "1", "CURVE": "13"}]
        new = [{"DATASET": "G", "MODEL": "M1", "DRUG": "1", "MAX_CONC": "10.0", "CURVE": "91"},
               {"DATASET": "G", "MODEL": "M2", "DRUG": "1", "MAX_CONC": "5", "CURVE": "92"},
               {"DATASET": "G", "MODEL": "M4", "DRUG": "2", "MAX_CONC": "1", "CURVE": "93"}]
        report = si.compare_releases(old, new, ("DATASET", "MODEL", "DRUG"), ("MAX_CONC", "CURVE"), "a", "b")
        self.assertEqual(report["n_same_experiment_in_both"], 2)
        self.assertEqual(report["n_same_experiment_metadata_changed_by_field"], {"MAX_CONC": 1, "CURVE": 2})
        self.assertEqual((report["n_only_in_a"], report["n_only_in_b"]), (1, 1))
        with self.assertRaises(ValueError):
            si.compare_releases(old + old[:1], new, ("DATASET", "MODEL", "DRUG"), ("MAX_CONC",))

    def test_fingerprint_ignores_order_and_formatting(self):
        a = si.experiment_fingerprint("S", "M1", "D1", [10, 2.5, 0.625])
        b = si.experiment_fingerprint("S", "M1", "D1", [0.625, 2.50001, 10.0])
        c = si.experiment_fingerprint("S", "M1", "D1", [10, 2.5])
        self.assertEqual(a, b)
        self.assertNotEqual(a, c)
        report = si.find_duplicates([("r1", a), ("r2", b), ("r2", c)])
        self.assertEqual(report["n_experiments"], 2)
        self.assertEqual(report["n_in_more_than_one_release"], 1)

    def test_dose_matching_needs_ten_percent(self):
        self.assertEqual(si.grid_matches([2.6, 3.16, 10.0, 0.0]), [10.0, 2.5])
        self.assertEqual(si.grid_matches([2.8]), [])


class ReservedReaderTest(unittest.TestCase):
    def test_xlsx_reader_never_reads_reserved_cells(self):
        header = ["DRUG_ID", "SANGER_MODEL_ID", "MAX_CONC", "LN_IC50", "AUC"]
        rows = [["1003", "SIDM1", 10, SECRET, 0.5], ["1004", "SIDM2", 2, 1.5, SECRET]]
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "fitted.xlsx"
            _write_xlsx(path, header, rows)
            seen = []
            real = si._cell_text

            def spy(cell, shared):
                text = real(cell, shared)
                seen.append(text)
                return text
            with mock.patch.object(si, "_cell_text", spy):
                head, out = si.read_xlsx_columns(path, ["DRUG_ID", "SANGER_MODEL_ID", "MAX_CONC"], ["LN_IC50", "AUC"])
            self.assertEqual(head, header)
            self.assertEqual(out, [{"DRUG_ID": "1003", "SANGER_MODEL_ID": "SIDM1", "MAX_CONC": "10"},
                                   {"DRUG_ID": "1004", "SANGER_MODEL_ID": "SIDM2", "MAX_CONC": "2"}])
            self.assertNotIn(SECRET, seen)
            self.assertNotIn("1.5", seen)
            with self.assertRaises(ValueError):
                si.read_xlsx_columns(path, ["DRUG_ID"], ["Z_SCORE"])
            with self.assertRaises(ValueError):
                si.read_xlsx_columns(path, ["AUC"], ["AUC"])

    def test_raw_reader_cuts_intensity_before_parsing(self):
        header = ",".join(si.GDSC_RAW_COLUMNS + si.GDSC_RAW_RESERVED)

        def line(model, tag, drug, conc, barcode="B1"):
            values = {"RESEARCH_PROJECT": "P", "BARCODE": barcode, "SCAN_ID": "1", "DATE_CREATED": "d",
                      "SCAN_DATE": "d", "CELL_ID": "1", "MASTER_CELL_ID": "1", "COSMIC_ID": "9", "CELL_LINE_NAME": "X",
                      "SANGER_MODEL_ID": model, "SEEDING_DENSITY": "100", "DRUGSET_ID": "7", "ASSAY": "Glo",
                      "DURATION": "4", "POSITION": "1", "TAG": tag, "DRUG_ID": drug, "CONC": conc}
            return ",".join(values[c] for c in si.GDSC_RAW_COLUMNS) + "," + SECRET
        text = "\n".join([header, line("M1", "NC-1", "NA", "NA"), line("M1", "B", "NA", "NA"),
                          line("M1", "L1-D1-S", "1003", "10"), line("M1", "L1-D2-S", "1003", "2.5"),
                          line("M2", "L1-D1-S", "1003", "10", barcode="B2")]) + "\n"
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "raw.csv.zip"
            with zipfile.ZipFile(path, "w") as z:
                z.writestr("raw.csv", text)
            with mock.patch.object(si.csv, "reader", side_effect=AssertionError("csv parser used")):
                out = si.scan_gdsc_raw(path)
            self.assertNotIn(SECRET, json.dumps(out))
            self.assertEqual(out["n_lines"], 5)
            self.assertEqual(out["pairs"]["M1|1003"]["conc"], ["10", "2.5"])
            self.assertEqual(out["pairs"]["M1|1003"]["n_plates"], 1)
            self.assertEqual(out["fields"]["DURATION"], {"4": 5})
            bad = Path(d) / "bad.csv.zip"
            with zipfile.ZipFile(bad, "w") as z:
                z.writestr("raw.csv", header.replace("INTENSITY", "VALUE") + "\n")
            with self.assertRaises(ValueError):
                si.scan_gdsc_raw(bad)
        self.assertEqual(si._metadata_line("a,b,c," + SECRET), ["a", "b", "c"])


class CorrectionTest(unittest.TestCase):
    """Exposure units and control wells, as the release's own raw-data dictionary defines them."""

    def test_controls_are_recognized_by_tag_not_by_an_empty_drug_id(self):
        header = ",".join(si.GDSC_RAW_COLUMNS + si.GDSC_RAW_RESERVED)

        def line(position, tag, drug, conc):
            values = {"RESEARCH_PROJECT": "P", "BARCODE": "B1", "SCAN_ID": "1", "DATE_CREATED": "d",
                      "SCAN_DATE": "d", "CELL_ID": "1", "MASTER_CELL_ID": "1", "COSMIC_ID": "9", "CELL_LINE_NAME": "X",
                      "SANGER_MODEL_ID": "M1", "SEEDING_DENSITY": "100", "DRUGSET_ID": "7", "ASSAY": "Glo",
                      "DURATION": "4", "POSITION": str(position), "TAG": tag, "DRUG_ID": drug, "CONC": conc}
            return ",".join(values[c] for c in si.GDSC_RAW_COLUMNS) + "," + SECRET
        rows = [line(1, "NC-1", "4000", "NA"), line(2, "NC-1", "4000", "NA"), line(3, "NC-0", "NA", "NA"),
                line(4, "B", "NA", "NA"), line(5, "L1-D1-S", "1003", "10"), line(5, "DMSO", "4000", "NA"),
                line(6, "UN-USED", "NA", "NA"), line(7, "PC1-D1-S", "1862", "10")]
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "raw.csv.zip"
            with zipfile.ZipFile(path, "w") as z:
                z.writestr("raw.csv", "\n".join([header] + rows) + "\n")
            out = si.scan_gdsc_raw(path)
        # DMSO (drug id 4000) is not a drug; the positive-control titration is one, as in the fitted-curve file
        self.assertEqual(set(out["pairs"]), {"M1|1003", "M1|1862"})
        self.assertEqual(out["pairs"]["M1|1003"]["n_wells"], 1)
        wells = out["plates"]["control_wells_per_plate"]
        self.assertEqual(wells["NC-1"]["median"], 2)
        self.assertEqual(wells["NC-0"]["median"], 1)
        self.assertEqual(wells["B"]["median"], 1)
        self.assertNotIn(SECRET, json.dumps(out))

    def test_gdsc2_duration_is_in_days(self):
        self.assertEqual(si.exposure_hours("4", "days"), 96.0)
        self.assertIn("in days", si.GDSC_DICTIONARY["DURATION"])
        self.assertIn("single cell line", si.GDSC_DICTIONARY["plate"])
        self.assertEqual(si.GDSC_DICTIONARY["tags"]["NC-1"], "negative control, treated with DMSO")
        manifest = json.loads((MANIFESTS / "GDSC2-8.5-v2.json").read_text(encoding="utf-8"))
        self.assertTrue(si.verify_manifest(manifest))
        exposure = manifest["assay"]["exposure"]
        self.assertEqual(exposure["exposure_h"], 96.0)
        self.assertEqual(exposure["values"], [{"original": "4", "original_unit": "days", "exposure_h": 96.0}])
        self.assertEqual(len(exposure["unit_source"]["sha256"]), 64)
        self.assertEqual((manifest["role"], manifest["outcomes_read"]), ("reserved_confirmation", False))
        self.assertGreaterEqual(manifest["assay"]["plates"]["control_wells_per_plate"]["NC-1"]["min"], 10)

    def test_prism_published_protocol_is_kept_apart_from_the_missing_row_field(self):
        self.assertEqual((si.PRISM_PUBLISHED_EXPOSURE["exposure_days"], si.PRISM_PUBLISHED_EXPOSURE["exposure_h"]),
                         (5, 120.0))
        manifest = json.loads((MANIFESTS / "PRISM_Repurposing_secondary-19Q4_HTS002-v2.json").read_text(
            encoding="utf-8"))
        self.assertTrue(si.verify_manifest(manifest))
        exposure = manifest["assay"]["exposure"]
        self.assertIsNone(exposure["row_level"]["exposure_h"])
        self.assertEqual(exposure["published_protocol"]["exposure_h"], 120.0)
        self.assertIn("not a per-row field", exposure["published_protocol"]["scope"])

    def test_committed_registry_lists_both_manifest_versions_and_keeps_the_reservation(self):
        registry = si.load_registry(MANIFESTS / "study-registry.json")
        for key, name in (("GDSC2@8.5", "GDSC2-8.5"), ("PRISM_Repurposing_secondary@19Q4_HTS002",
                                                        "PRISM_Repurposing_secondary-19Q4_HTS002")):
            listed = {m["manifest_version"]: m["manifest_sha256"] for m in registry["releases"][key]["manifests"]}
            self.assertEqual(sorted(listed), [1, 2])
            for version, digest in listed.items():
                manifest = json.loads((MANIFESTS / f"{name}-v{version}.json").read_text(encoding="utf-8"))
                self.assertEqual(manifest["manifest_sha256"], digest)
        entry = registry["releases"]["GDSC2@8.5"]
        events = [e["event"] for e in entry["events"]]
        if entry["role"] == "development":
            # Development use is allowed only after the one confirmation: the reservation was kept until then.
            self.assertEqual(events.count("confirmation"), 1)
            first_use = min(i for i, e in enumerate(events) if e in ("fitting", "tuning", "equation_selection"))
            self.assertLess(events.index("confirmation"), first_use)
        else:
            self.assertIn(entry["role"], ("reserved_confirmation", "confirmation_opened"))


class RegistryTest(unittest.TestCase):
    def _manifest(self, role="reserved_confirmation", version=1):
        return si.finalize_manifest({
            "format": si.STUDY_MANIFEST_FORMAT, "study": "SYN", "release": "2", "manifest_version": version,
            "role": role, "files": [], "outcomes_read": False,
            "endpoints": [{"kind": "viability", "name": "v", "unit": "log2", "timing": "post_treatment"}]})

    def test_manifest_hash_catches_edits(self):
        manifest = self._manifest()
        self.assertTrue(si.verify_manifest(manifest))
        manifest["role"] = "development"
        with self.assertRaises(ValueError):
            si.verify_manifest(manifest)
        with self.assertRaises(ValueError):
            si.finalize_manifest({**self._manifest(), "endpoints": [{"kind": "mixed"}]})

    def test_selection_turns_a_study_into_development_data_for_good(self):
        registry = {"format": si.REGISTRY_FORMAT, "releases": {}}
        si.register_release(registry, self._manifest(), when="t0")
        self.assertTrue(si.confirmation_allowed(registry, "SYN", "2"))
        si.record_use(registry, "SYN", "2", "equation_selection", when="t1")
        self.assertFalse(si.confirmation_allowed(registry, "SYN", "2"))
        with self.assertRaises(ValueError):
            si.record_use(registry, "SYN", "2", "confirmation", checkpoint_sha256="a" * 64)
        entry = si.register_release(registry, self._manifest(version=2), when="t2")  # a new manifest asks again
        self.assertEqual(entry["role"], "development")
        self.assertEqual(len(entry["manifests"]), 2)

    def test_confirmation_needs_a_frozen_checkpoint_and_happens_once(self):
        registry = {"format": si.REGISTRY_FORMAT, "releases": {}}
        si.register_release(registry, self._manifest(), when="t0")
        with self.assertRaises(ValueError):
            si.record_use(registry, "SYN", "2", "confirmation")
        si.record_use(registry, "SYN", "2", "confirmation", checkpoint_sha256="b" * 64, when="t1")
        self.assertEqual(registry["releases"]["SYN@2"]["role"], "confirmation_opened")
        with self.assertRaises(ValueError):
            si.record_use(registry, "SYN", "2", "confirmation", checkpoint_sha256="c" * 64)
        with self.assertRaises(KeyError):
            si.record_use(registry, "SYN", "9", "fitting")


class CoverageTest(unittest.TestCase):
    def test_matching_mapping_and_coverage_counts(self):
        prism = {"compounds": {"BRD-A": {"names": ["docetaxel"], "doses_uM": [10, 2.5]},
                               "BRD-B": {"names": ["fluorouracil"], "doses_uM": [10]},
                               "BRD-C": {"names": ["unmatched-x"], "doses_uM": [10]}}}
        drugs = {"1": {"name": "Docetaxel", "synonyms": ""}, "2": {"name": "5-FU", "synonyms": "Fluorouracil, 5FU"}}
        self.assertEqual(si.match_drugs(prism["compounds"], drugs), {"BRD-A": ["1"], "BRD-B": ["2"]})
        cmp_models = {"S1": {"broad_ids": ["ACH-1"], "patient_id": "P1"}, "S2": {"broad_ids": ["ACH-2"], "patient_id": "P1"},
                      "S3": {"broad_ids": ["ACH-3", "ACH-4"], "patient_id": "P3"}, "S4": {"broad_ids": [], "patient_id": "P4"}}
        mapping, conflicts = si.model_mapping(["S1", "S2", "S3", "S4", "S5"], cmp_models,
                                              {"ACH-1": "G1", "ACH-2": "G2"}, {"ACH-1", "ACH-2"})
        self.assertEqual(mapping["S1"]["status"], "mapped")
        self.assertEqual(mapping["S3"]["status"], "ambiguous_depmap_id")
        self.assertEqual(mapping["S4"]["status"], "no_depmap_id")
        self.assertEqual(mapping["S5"]["status"], "not_in_cell_model_passports")
        self.assertEqual(conflicts, [{"patient_id": "P1", "models": ["S1", "S2"], "qhl_donor_groups": ["G1", "G2"]}])

        with tempfile.TemporaryDirectory() as d:
            cmp_path = Path(d) / "models.csv.gz"
            with gzip.open(cmp_path, "wt", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["model_id", "BROAD_ID", "patient_id", "tissue", "cancer_type", "model_name"])
                writer.writerow(["S1", "ACH-1", "P1", "Lung", "x", "a"])
                writer.writerow(["S2", "ACH-2", "P2", "Lung", "x", "b"])
                writer.writerow(["S3", "ACH-3", "P3", "Skin", "x", "c"])
            gdsc = {"drugs": drugs, "paths": {"cmp": cmp_path},
                    "raw": {"models": {"S1": {}, "S2": {}, "S3": {}}, "fields": {"DURATION": {"4": 9}},
                            "pairs": {"S1|1": {"conc": ["10", "2.6", "0.8"]}, "S2|1": {"conc": ["10"]},
                                      "S3|1": {"conc": ["10"]}, "S1|2": {"conc": ["3.2"]}}}}
            rows, summary = si.coverage_table(
                prism, {"BRD-A": {"ACH-1"}}, gdsc, {"ACH-1": "G1", "ACH-2": "G2", "ACH-3": "G3"},
                {"ACH-1", "ACH-2", "ACH-3"}, {"G1": "train", "G2": "frozen_holdout"}, benchmark_drugs=["BRD-A"])
        row = {r["prism_broad_id"]: r for r in rows}["BRD-A"]
        self.assertEqual(row["gdsc_models_with_depmap_expression"], 3)
        self.assertEqual((row["donors_in_prism_train"], row["donors_in_prism_frozen_holdout"],
                          row["donors_outside_prism_split"]), (1, 1, 1))
        self.assertEqual(row["cell_lines_measured_in_both"], 1)
        self.assertEqual(row["matched_doses_uM"], "10;2.5")
        self.assertEqual({r["prism_broad_id"]: r for r in rows}["BRD-B"]["prism_grid_doses_matched_within_10pct"], 0)
        self.assertEqual(summary["benchmark_drugs_with_gdsc2_name_match"], 1)


if __name__ == "__main__":
    unittest.main()
