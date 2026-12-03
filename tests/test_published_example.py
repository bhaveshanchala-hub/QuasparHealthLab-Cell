"""Checks for the published experiment (src/published_example.py and "Load published experiment").

No GDSC2 reading is committed. The repository holds the study record, the drug,
the two cell lines and the plate layout; each user imports the official GDSC2
8.5 archive, which is checked by size and SHA-256 before the recorded wells are
extracted on that machine. These checks run on a fresh clone with no archive,
no research weights and no network: they use a small synthetic archive in the
GDSC2 raw format, written here, with a copy of the record whose checksums are
those of the synthetic file. Its readings are made up and never committed.

They show that a fresh clone shows the study, its sources and the import step
but no reading or result; that anything other than the recorded archive is
refused and leaves nothing behind; that an import extracts exactly the recorded
wells and that the page's numbers equal an independent recompute; that the page
states the exposure, the signal and the model orderings as agreed; that the
published session is not blinded while new sessions are; and that the
synthetic model is never used for real data. The checks against the real
archive, the saved labels and the frozen checkpoints run in
``python src/published_example.py check`` and in the browser walkthrough.
"""

import copy
import csv
import hashlib
import http.client
import io
import json
import math
import shutil
import sys
import tempfile
import threading
import unittest
import zipfile
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import published_example as pe  # noqa: E402
import workspace as ws  # noqa: E402
import workspace_intake as wi  # noqa: E402

TMP = None
SYNTHETIC = None
RECORD = None
LAYOUT = None
FIXTURE = None        # synthetic archive, its values, and a record folder whose checksums are those of that archive

EXPOSURE_AS_AGREED = ("These plates record four days from treatment to readout. Sanger’s general GDSC2 protocol "
                      "specifies 72 hours after dosing. The exact exposure for these plates is unresolved.")
COMMITTED = {"experiment.json", "talazoparib.smi", "samples.csv", "plate-map.csv"}
# Made-up readings for the synthetic archive: the talazoparib well of each plate, then DMSO and blank wells.
DRUG_READING = {"54357": 15000, "54358": 17500, "54359": 19000, "44226": 9000, "45340": 12000}


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def note(row):
    position, tag = pe.NOTE_PATTERN.match(row["notes"]).groups()
    return position, tag


def synthetic_rows(mutate=None):
    """Raw GDSC2 rows (as dictionaries) for a decoy plate and the five recorded plates, with made-up readings."""
    cells = {c["name"]: c for c in RECORD["cells"]}
    columns = pe.xt.RAW_COLUMNS + (pe.xt.RAW_RESERVED,)
    rows = []

    def raw(plate, cell, position, tag, drug_id="", conc="", intensity=""):
        return {"RESEARCH_PROJECT": plate["research_project"], "BARCODE": plate["barcode"],
                "SCAN_ID": plate["scan_id"], "DATE_CREATED": plate["date_created"], "SCAN_DATE": plate["scan_date"],
                "CELL_ID": plate["cell_id"], "MASTER_CELL_ID": "1", "COSMIC_ID": cell["cosmic_id"],
                "CELL_LINE_NAME": cell["name"], "SANGER_MODEL_ID": cell["sanger_model_id"],
                "SEEDING_DENSITY": plate["seeding_density"], "DRUGSET_ID": plate["drugset_id"],
                "ASSAY": RECORD["assay"]["as_released"], "DURATION": plate["duration"], "POSITION": str(position),
                "TAG": tag, "DRUG_ID": drug_id, "CONC": conc, "INTENSITY": str(intensity)}

    decoy = dict(RECORD["plates"][0], barcode="99999", scan_id="1")
    rows += [raw(decoy, cells["NCI-H1105"], 1, "NC-1", intensity=1), raw(decoy, cells["NCI-H1105"], 2, "B",
                                                                         intensity=1)]
    drug_id, conc = RECORD["compound"]["gdsc_drug_id"], RECORD["dose"]["concentration_as_released"]
    for plate in RECORD["plates"]:
        cell = cells[plate["cell"]]
        vehicle = blank = 0
        for row in (r for r in LAYOUT if r["plate"] == plate["barcode"]):
            position, tag = note(row)
            if row["control"] == "vehicle":
                rows.append(raw(plate, cell, position, tag, intensity=20000 + 37 * vehicle))
                vehicle += 1
            elif row["control"] == "blank":
                rows.append(raw(plate, cell, position, tag, intensity=800 + 11 * blank))
                blank += 1
            else:
                rows.append(raw(plate, cell, position, tag, drug_id, conc, DRUG_READING[plate["barcode"]]))
        # Wells the plate map does not use: another dose of the same drug and an untreated well.
        rows.append(raw(plate, cell, 609, "L108-D6-S", drug_id, "0.03", 14000))
        rows.append(raw(plate, cell, 1500, "NC-0", intensity=21000))
    if mutate is not None:
        rows = [r for r in (mutate(dict(r)) for r in rows) if r is not None]
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=columns, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()


def write_archive(path, text):
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as bundle:
        bundle.writestr("GDSC2_public_raw_data_27Oct23.csv", text)
    return Path(path)


def values_of(text):
    """(plate, well) -> reading, read from the synthetic raw text by plate-map position and tag."""
    by_position = {}
    for row in csv.DictReader(io.StringIO(text)):
        by_position.setdefault((row["BARCODE"], row["POSITION"], row["TAG"]), row["INTENSITY"])
    return {(r["plate"], r["well"]): by_position[(r["plate"],) + note(r)] for r in LAYOUT}


def expected_extract(values):
    lines = ["plate,well,value,readout,unit"] + [f"{r['plate']},{r['well']},{values[(r['plate'], r['well'])]},"
                                                 "CellTiter-Glo,intensity" for r in LAYOUT]
    return "\n".join(lines) + "\n"


def write_record(folder, archive, extract_text, numbers=None):
    """A copy of the committed record whose archive and extract checksums are those of the synthetic files."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    for name in COMMITTED - {"experiment.json"}:
        shutil.copyfile(pe.EXAMPLE_DIR / name, folder / name)
    record = copy.deepcopy(RECORD)
    data = Path(archive).read_bytes()
    record["study"]["file_bytes"], record["study"]["file_sha256"] = len(data), sha256_bytes(data)
    record["extract"]["sha256"] = sha256_bytes(extract_text.encode("utf-8"))
    if numbers is not None:        # the synthetic record's "registered" values are those of its made-up readings
        for cell in record["cells"]:
            cell["expected"] = numbers["cells"][cell["name"]]
        record["expected"]["A_minus_B"] = numbers["A_minus_B"]
    (folder / pe.EXPERIMENT_FILE).write_text(json.dumps(record, indent=1, ensure_ascii=False) + "\n",
                                             encoding="utf-8")
    return folder


def setUpModule():
    global TMP, SYNTHETIC, RECORD, LAYOUT, FIXTURE
    TMP = tempfile.TemporaryDirectory()
    SYNTHETIC = ws.load_models("synthetic-demo", work_dir=Path(TMP.name) / "work")
    RECORD = pe.load_experiment(pe.EXAMPLE_DIR)
    LAYOUT = pe.read_layout(pe.EXAMPLE_DIR)
    base = Path(TMP.name) / "fixture"
    text = synthetic_rows()
    (base / "archive").mkdir(parents=True)
    archive = write_archive(base / "archive" / "GDSC2_public_raw_data_27Oct23.csv.zip", text)
    values = values_of(text)
    extract = expected_extract(values)
    numbers = pe.independent_numbers(RECORD, LAYOUT, values)
    FIXTURE = {"archive": archive, "values": values, "extract": extract, "numbers": numbers,
               "dir": write_record(base / "record", archive, extract, numbers)}


def tearDownModule():
    TMP.cleanup()


def fresh(name):
    return Path(TMP.name) / name


def session(name, work_dir=None, directory=None):
    return ws.load_published(SYNTHETIC, fresh("sessions") / name, directory or FIXTURE["dir"],
                             work_dir=work_dir or fresh("work-" + name))


def imported_session(name):
    work = fresh("work-" + name)
    return ws.import_published_archive(SYNTHETIC, FIXTURE["archive"], fresh("sessions") / name, work,
                                       FIXTURE["dir"]), work


def files_under(folder):
    return sorted(str(p.relative_to(folder)) for p in Path(folder).rglob("*") if p.is_file())


class Repository(unittest.TestCase):
    def test_no_reading_is_committed(self):
        self.assertEqual({p.name for p in pe.EXAMPLE_DIR.iterdir()}, COMMITTED)
        self.assertNotIn("value", LAYOUT[0])
        self.assertEqual(set(pe.FILES), {"drug", "samples", "plate"})
        self.assertFalse(RECORD["extract"]["committed"])

        def keys(node):
            if isinstance(node, dict):
                return set(node) | set().union(*(keys(v) for v in node.values()))
            if isinstance(node, list):
                return set().union(*(keys(v) for v in node)) if node else set()
            return set()
        self.assertFalse({"intensity", "vehicle_mean", "blank_mean", "reading", "viability", "log2_by_plate",
                          "controls"} & keys(RECORD["plates"]))
        self.assertFalse((ROOT / "tests" / "fixtures" / "published").exists())

    def test_record_lists_every_file_with_its_hash_and_refuses_an_edited_file(self):
        self.assertEqual(RECORD["format"], pe.EXPERIMENT_FORMAT)
        self.assertEqual({e["name"] for e in RECORD["files"].values()}, COMMITTED - {"experiment.json"})
        with tempfile.TemporaryDirectory() as tmp:
            for path in pe.EXAMPLE_DIR.iterdir():
                (Path(tmp) / path.name).write_bytes(path.read_bytes())
            (Path(tmp) / "plate-map.csv").write_text((pe.EXAMPLE_DIR / "plate-map.csv").read_text().replace(
                "POSITION 608", "POSITION 609", 1), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "plate-map.csv differs"):
                pe.load_experiment(tmp)

    def test_record_names_the_official_archive_and_its_checksum(self):
        study = RECORD["study"]
        self.assertEqual((study["file"], study["file_bytes"], study["file_sha256"]),
                         ("GDSC2_public_raw_data_27Oct23.csv.zip", 122676850,
                          "7bc484eb0e859d58bfca30f72121cd353b26d35b28d18549464d496f3fc1bfc6"))
        self.assertEqual(study["url"], pe.RAW_URL)
        self.assertEqual((RECORD["extract"]["wells"], RECORD["extract"]["plates"]), (775, 5))
        self.assertEqual(RECORD["extract"]["sha256"],
                         "f296221bdbfe3821d6ea655fa21851ab207bd040dd029de08664c1611bd6b76a")

    def test_original_registered_results_are_unchanged(self):
        a, b = RECORD["cells"]
        self.assertEqual((a["name"], a["expected"]["log2"], a["expected"]["percent_of_vehicle"]),
                         ("NCI-H1105", -0.1070480487693904, 92.8485928689525))
        self.assertEqual((b["name"], b["expected"]["log2"], b["expected"]["percent_of_vehicle"]),
                         ("NCI-H146", -0.43266744232271814, 74.08906630840009))
        self.assertEqual(RECORD["expected"]["A_minus_B"],
                         {"log2": 0.32561939355332775, "percentage_points": 18.759526560552402})
        self.assertEqual(RECORD["expected"]["cross_plate_pairs_with_B_lower"], "5 of 6")
        self.assertEqual(RECORD["assay"]["registered_exposure_h"], 96.0)

    def test_record_credits_genome_research_limited_and_states_the_exposure_as_agreed(self):
        attribution = RECORD["attribution"]
        self.assertEqual(attribution["credit"], "Genome Research Limited")
        self.assertIn("Genome Research Limited", attribution["text"])
        self.assertEqual(attribution["policy_url"], "https://depmap.sanger.ac.uk/documentation/data-usage-policy/")
        self.assertIn("CC BY-NC-ND 4.0", attribution["policy"])
        exposure = RECORD["assay"]["exposure"]
        self.assertEqual(exposure["statement"], EXPOSURE_AS_AGREED)
        self.assertEqual(pe.EXPOSURE_STATEMENT, EXPOSURE_AS_AGREED)
        self.assertEqual(exposure["recorded"]["url"], pe.DICTIONARY_URL)
        self.assertEqual(exposure["protocol"]["url"],
                         "https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/#GDSC2")
        self.assertIn("after 72 hours", exposure["protocol"]["text"])
        self.assertIn("4 days apart on all 5 plates", RECORD["assay"]["plate_dates"])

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

    def test_layout_holds_the_pair_drug_wells_and_their_plates_controls_with_source_positions(self):
        drug = [r for r in LAYOUT if not r["control"]]
        self.assertEqual(len(LAYOUT), 775)
        self.assertEqual(len(drug), 5)
        self.assertEqual({r["compound"] for r in drug}, {"talazoparib"})
        self.assertEqual({r["control"] for r in LAYOUT}, {"", "vehicle", "blank"})
        for plate in RECORD["plates"]:
            rows = [r for r in LAYOUT if r["plate"] == plate["barcode"]]
            self.assertEqual(sum(r["control"] == "vehicle" for r in rows), plate["control_wells"]["vehicle"])
            self.assertEqual(sum(r["control"] == "blank" for r in rows), plate["control_wells"]["blank"])
        for row in LAYOUT:
            position, _tag = note(row)
            self.assertEqual(pe.well_of_position(position), row["well"])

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


class BeforeImport(unittest.TestCase):
    def test_a_fresh_clone_shows_the_study_its_sources_and_the_import_step_but_no_reading(self):
        state = ws.load_published(SYNTHETIC, fresh("sessions") / "committed", work_dir=fresh("work-committed")).state()
        view = state["published"]
        self.assertFalse(view["imported"])
        self.assertNotIn("q2", view)
        self.assertNotIn("q3", view)
        self.assertFalse(state["mode"]["outcomes_loaded"])
        self.assertTrue(all(not w["measurements"] for p in state["plates"] for w in p["wells"]))
        self.assertNotIn("vehicle_mean", json.dumps(state))
        q1 = view["q1"]
        self.assertEqual(q1["study"]["url"], pe.RAW_URL)
        self.assertEqual(q1["study"]["dictionary_url"], pe.DICTIONARY_URL)
        self.assertEqual(q1["assay"]["exposure"]["statement"], EXPOSURE_AS_AGREED)
        self.assertEqual(q1["attribution"]["policy_url"], pe.POLICY_URL)
        self.assertIn("Genome Research Limited", q1["attribution"]["text"])
        self.assertIn("SIDM00652", q1["cells"][0]["links"]["cell_model_passports"])
        self.assertTrue(all("expected" not in c for c in q1["cells"]))
        steps = view["import"]
        self.assertEqual((steps["file"], steps["sha256"], steps["wells"]),
                         (RECORD["study"]["file"], RECORD["study"]["file_sha256"], 775))
        self.assertTrue(steps["where"].startswith(str(fresh("work-committed"))))
        self.assertEqual(state["models"]["kind"], "unavailable")
        self.assertFalse(state["mode"]["blinded"])


class Import(unittest.TestCase):
    def refused(self, archive, directory, pattern):
        work = Path(tempfile.mkdtemp(dir=TMP.name))
        with self.assertRaisesRegex(pe.ImportRefused, pattern):
            pe.import_archive(archive, work, directory)
        self.assertEqual(files_under(work), [])

    def test_anything_but_the_recorded_archive_is_refused_and_nothing_is_written(self):
        folder = fresh("refusals")
        folder.mkdir()
        small = folder / "small.zip"
        small.write_bytes(b"not the GDSC2 archive")
        self.refused(small, FIXTURE["dir"], "has 21 bytes; the official GDSC2_public_raw_data_27Oct23.csv.zip has")
        same_size = folder / "same-size.zip"
        data = bytearray(FIXTURE["archive"].read_bytes())
        data[-30] ^= 0xFF
        same_size.write_bytes(bytes(data))
        self.refused(same_size, FIXTURE["dir"], "is not that of the official")

        def tag_changed(r):
            if r["BARCODE"] == "54358" and r["TAG"] == "NC-1" and r["POSITION"] == note(next(
                    x for x in LAYOUT if x["plate"] == "54358" and x["control"] == "vehicle"))[0]:
                r["TAG"] = "NC-0"
            return r

        def other_cell(r):
            if r["BARCODE"] == "44226":
                r["SANGER_MODEL_ID"] = "SIDM00001"
            return r

        def other_dose(r):
            if r["BARCODE"] == "45340" and r["TAG"] == "L108-D7-S":
                r["CONC"] = "0.03"
            return r

        def no_reading(r):
            if r["BARCODE"] == "54357" and r["TAG"] == "L108-D7-S":
                r["INTENSITY"] = "NA"
            return r

        def edited_reading(r):
            if r["BARCODE"] == "54359" and r["TAG"] == "B":
                r["INTENSITY"] = str(int(r["INTENSITY"]) + 1)
            return r

        cases = [("tag", tag_changed, "expected tag NC-1"), ("cell", other_cell, "SANGER_MODEL_ID"),
                 ("dose", other_dose, "not drug 1259 at 0.0100052698506632"), ("reading", no_reading, "no reading"),
                 ("plate", lambda r: None if r["BARCODE"] == "45340" else r, "Plates not in the raw file"),
                 ("edited", edited_reading, "differ from the recorded extract")]
        for name, mutate, pattern in cases:
            with self.subTest(name):
                # The record carries this archive's size and SHA-256, so only the well checks can refuse it.
                archive = write_archive(folder / f"{name}.zip", synthetic_rows(mutate))
                directory = write_record(folder / f"record-{name}", archive, FIXTURE["extract"])
                self.refused(archive, directory, pattern)

    def test_import_extracts_exactly_the_recorded_wells_and_keeps_only_them(self):
        work = fresh("work-import")
        before = FIXTURE["archive"].read_bytes()
        receipt = pe.import_archive(FIXTURE["archive"], work, FIXTURE["dir"], name="GDSC2 download.zip")
        folder = work / "published" / RECORD["experiment_id"]
        self.assertEqual(files_under(work), [f"published/{RECORD['experiment_id']}/import.json",
                                             f"published/{RECORD['experiment_id']}/outcomes.csv"])
        self.assertEqual((folder / "outcomes.csv").read_text(encoding="utf-8"), FIXTURE["extract"])
        self.assertEqual(FIXTURE["archive"].read_bytes(), before)
        self.assertEqual((receipt["wells"], receipt["plates"], receipt["archive_name"]), (775, 5, "GDSC2 download.zip"))
        self.assertEqual(receipt["archive_sha256"], sha256_bytes(before))
        self.assertEqual(json.loads((folder / "import.json").read_text(encoding="utf-8")), receipt)
        self.assertEqual(pe.local_extract(pe.load_experiment(FIXTURE["dir"]), work)["path"], folder / "outcomes.csv")
        (folder / "outcomes.csv").write_text(FIXTURE["extract"].replace(",15000,", ",15001,"), encoding="utf-8")
        self.assertIsNone(pe.local_extract(pe.load_experiment(FIXTURE["dir"]), work))

    def test_imported_page_shows_every_well_and_the_numbers_of_an_independent_recompute(self):
        s, _work = imported_session("numbers")
        state = s.state()
        shown = {(p["plate"], w["well"]): w["measurements"][0]["value_as_uploaded"]
                 for p in state["plates"] for w in p["wells"] if w["measurements"]}
        self.assertEqual(len(shown), 775)
        self.assertEqual({k: str(v) for k, v in shown.items()}, FIXTURE["values"])
        walk, numbers = state["published"], FIXTURE["numbers"]
        self.assertTrue(walk["imported"])
        a, b = RECORD["cells"]
        for key, cell in (("a", a), ("b", b)):
            self.assertAlmostEqual(walk["q2"][key]["measured"]["value"], numbers["cells"][cell["name"]]["log2"],
                                   places=12)
        self.assertAlmostEqual(walk["q2"]["difference"]["log2"], numbers["A_minus_B"]["log2"], places=12)
        self.assertAlmostEqual(walk["q2"]["difference"]["percentage_points"], numbers["A_minus_B"]["percentage_points"],
                               places=9)
        for plate in walk["q2"]["plates"]:
            self.assertAlmostEqual(plate["log2"], numbers["plates"][plate["barcode"]]["log2"], places=12)
            self.assertAlmostEqual(plate["controls"]["vehicle_mean"],
                                   numbers["plates"][plate["barcode"]]["vehicle_mean"], places=9)
            self.assertEqual(plate["drug_well"]["intensity"], str(DRUG_READING[plate["barcode"]]))
        self.assertEqual(walk["q2"]["registered"]["A_minus_B"], numbers["A_minus_B"])
        self.assertEqual(state["measurement_rule"]["id"], ws.RULE_REGISTERED)

    def test_page_describes_the_measured_signal_directly(self):
        s, _work = imported_session("signal")
        q2 = s.state()["published"]["q2"]
        pct = {c["name"]: FIXTURE["numbers"]["cells"][c["name"]]["percent_of_vehicle"] for c in RECORD["cells"]}
        points = FIXTURE["numbers"]["A_minus_B"]["percentage_points"]
        self.assertEqual(q2["sentence"], f"At 10 nM talazoparib, NCI-H146 wells gave {pct['NCI-H146']:.0f}% of the "
                                         "CellTiter-Glo signal of their own plates' DMSO wells and NCI-H1105 wells gave "
                                         f"{pct['NCI-H1105']:.0f}%: the signal was {points:.1f} percentage points lower "
                                         "for NCI-H146.")
        for word in ("inhibited", "kept", "for 4 days"):
            self.assertNotIn(word, q2["sentence"])
        self.assertIn("does not distinguish slower growth from cell death", q2["signal_note"])
        for text in ("NC-1", "blank", "NC-0"):
            self.assertIn(text, q2["controls"])
        self.assertIn("median across plates", q2["replicates"])

    def test_with_the_registered_values_the_sentence_reads_as_agreed(self):
        s, _work = imported_session("registered")
        state = json.loads(json.dumps(s.state()))
        expected = {c["name"]: c["expected"] for c in RECORD["cells"]}
        for condition in state["conditions"]:
            v = condition["measured"]["viability"]
            v["value"] = expected[condition["sample"]]["log2"]
            v["percent_of_vehicle"] = expected[condition["sample"]]["percent_of_vehicle"]
        walk = pe.walkthrough(RECORD, state)
        self.assertEqual(walk["q2"]["sentence"], "At 10 nM talazoparib, NCI-H146 wells gave 74% of the CellTiter-Glo "
                                                 "signal of their own plates' DMSO wells and NCI-H1105 wells gave 93%: "
                                                 "the signal was 18.8 percentage points lower for NCI-H146.")
        self.assertEqual(walk["q3"]["statements"][0], "Measured: NCI-H146 gave the lower signal (74.1% against 92.8% "
                                                      "of DMSO; A − B = +0.326 log2).")
        self.assertEqual(walk["q2"]["registered"]["A_minus_B"], RECORD["expected"]["A_minus_B"])

    def test_e2_wrong_order_and_the_e1_tissue_tie_are_stated_directly(self):
        s, _work = imported_session("orderings")
        state = json.loads(json.dumps(s.state()))
        frozen = {"E0_dose_median": (-0.614, -0.614), "E1_tissue": (-0.642, -0.642),
                  "E2_expression": (-1.043, -0.981), "E2_scaled": (-1.026, -0.999)}
        a, b = (c["name"] for c in RECORD["cells"])
        for condition in state["conditions"]:
            for model, pair in frozen.items():
                condition["predicted"][model] = {"status": "predicted", "checkpoint": model,
                                                 "value": pair[0 if condition["sample"] == a else 1]}
        q3 = pe.walkthrough(RECORD, state)["q3"]
        self.assertTrue(q3["available"])
        self.assertEqual(q3["statements"][1], "E2 predicted the opposite order: a lower value for NCI-H1105 (−1.043) "
                                              "than for NCI-H146 (−0.981). The measured signal was lower for "
                                              "NCI-H146, so E2's ordering of this pair is wrong.")
        self.assertIn("Scaled E2 multiplies the E2 difference by λ, so it keeps E2's order (−0.027): wrong",
                      q3["statements"][2])
        self.assertEqual(q3["statements"][3], "E1 gives both lines −0.642 because they share the same tissue (lung): "
                                              "E1 uses only the drug, the dose and the tissue, so it cannot order two "
                                              "lines from one tissue.")
        rows = {p["model"]: p for p in q3["predictions"]}
        self.assertEqual((rows["E2_expression"]["ordering"], rows["E2_expression"]["predicted_lower"]),
                         ("wrong", "NCI-H1105"))
        self.assertEqual(rows["E2_scaled"]["ordering"], "wrong")
        self.assertIn("both lines are lung tissue", rows["E1_tissue"]["ordering"])
        self.assertIsNone(rows["E1_tissue"]["predicted_lower"])
        self.assertIn("only the drug and the dose", rows["E0_dose_median"]["ordering"])

    def test_without_weights_measurements_are_shown_and_every_prediction_is_unavailable(self):
        s, _work = imported_session("no-weights")
        state = s.state()
        self.assertEqual(state["models"]["kind"], "unavailable")
        self.assertFalse(state["models"]["synthetic"])
        self.assertEqual(state["drugs"][0]["status"], "weights_unavailable")
        for condition in state["conditions"]:
            self.assertEqual({p["status"] for p in condition["predicted"].values()}, {"unavailable"})
            self.assertTrue(all(p["checkpoint"] is None for p in condition["predicted"].values()))
        q3 = state["published"]["q3"]
        self.assertFalse(q3["available"])
        self.assertIn("Load synthetic example", q3["unavailable_note"])
        self.assertIn("both lines are lung", q3["statements"][-1])
        self.assertTrue(any("not_in_prism_split" in t for t in q3["training"]))
        self.assertTrue(any("466 GDSC2 development donors" in t for t in q3["training"]))
        rows = ws.prediction_rows(s.compute())
        self.assertTrue(rows and all(r["status"] == "unavailable" and r["prediction"] is None for r in rows))

    def test_question_four_states_the_exposure_as_agreed_and_what_the_association_explains(self):
        s, _work = imported_session("q4")
        q4 = s.state()["published"]["q4"]
        self.assertEqual((q4["association"]["id"], q4["association"]["gene"]), ("B05", "SLFN11"))
        self.assertFalse(q4["explains_pair"])
        self.assertTrue(q4["explanation"][0].startswith("No."))
        self.assertIn("NCI-H146 gave the lower signal", q4["explanation"][0])
        self.assertIn(EXPOSURE_AS_AGREED, q4["explanation"][1])
        self.assertIsNone(q4["model_use"])
        self.assertEqual(q4["published_for_pair"]["rows"]["NCI-H1105"]["ic50_nM"], 6.54)
        self.assertEqual(q4["published_for_pair"]["lower_ic50"], "NCI-H1105")

    def test_verdict_follows_the_data_not_a_fixed_sentence(self):
        s, _work = imported_session("flip")
        flipped = json.loads(json.dumps(s.state()))
        for condition in flipped["conditions"]:       # pretend the high-SLFN11 line gave the lower signal
            v = condition["measured"]["viability"]
            v["value"], v["percent_of_vehicle"] = -v["value"], 100.0 * 2.0 ** -v["value"]
        walk = pe.walkthrough(RECORD, flipped)
        self.assertTrue(walk["q4"]["explains_pair"])
        self.assertFalse(walk["q4"]["explanation"][0].startswith("No."))
        self.assertTrue(walk["q2"]["sentence"].startswith("At 10 nM talazoparib, NCI-H1105 wells gave"))

    def test_the_synthetic_model_is_never_used_for_real_data(self):
        self.assertTrue(SYNTHETIC.synthetic)
        s, _work = imported_session("not-synthetic")
        self.assertIsInstance(s.models, ws.UnavailableModels)
        self.assertNotIn("SYNTHETIC", json.dumps(s.state()["models"]))

    def test_published_session_is_not_blinded_and_its_inputs_are_locked(self):
        s, _work = imported_session("locked")
        self.assertFalse(s.blinded)
        self.assertFalse(s.acceptance["sealed_before_outcomes"])
        with self.assertRaises(ws.WorkspaceRefused):
            s.set_mode(True)
        with self.assertRaises(ws.WorkspaceRefused):
            s.set_samples(b"sample_code,sample_type,tissue,donor_code\nX,cell line,Lung,D\n", "x.csv")
        self.assertIn("Not blinded", s.state()["published"]["blinding"])

    def test_registered_rule_needs_ten_control_wells(self):
        s = ws.Session(ws.UnavailableModels(), fresh("sessions") / "few", blinded=False)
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
    def call(self, server, method, path, body=None, raw=None):
        port = server.server_address[1]
        connection = http.client.HTTPConnection("127.0.0.1", port, timeout=60)
        headers = {"Host": f"127.0.0.1:{port}", "X-QHL-Workspace": "1"}
        try:
            if raw is not None:
                headers["Content-Type"] = "application/zip"
                data = raw
            else:
                data = json.dumps(body or {}).encode() if method == "POST" else b""
            connection.request(method, path, body=data, headers=headers)
            response = connection.getresponse()
            return response.status, response.read()
        finally:
            connection.close()

    def serve(self, work):
        server = ws.make_server(SYNTHETIC, "127.0.0.1", 0, work_dir=work, blinded=True)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()

        def stop():
            server.shutdown()
            server.server_close()
            thread.join(timeout=10)
        self.addCleanup(stop)
        return server

    def test_fresh_clone_offers_the_study_and_the_committed_files_but_no_reading(self):
        server = self.serve(fresh("server-fresh"))
        status, payload = self.call(server, "POST", "/api/published")
        state = json.loads(payload)
        self.assertEqual(status, 200)
        self.assertEqual((state["models"]["kind"], state["mode"]["blinded"], state["published"]["imported"]),
                         ("unavailable", False, False))
        listing = json.loads(self.call(server, "GET", "/api/examples")[1])
        names = [f["name"] for f in listing["published"]]
        self.assertEqual(set(names), COMMITTED)
        for name in names:
            self.assertEqual(self.call(server, "GET", f"/published/{name}"), (200, (pe.EXAMPLE_DIR / name).read_bytes()))
        self.assertEqual(self.call(server, "GET", "/published/outcomes.csv")[0], 404)
        self.assertEqual(self.call(server, "GET", "/published/..%2Fworkspace%2Fsamples.csv")[0], 404)

    def test_import_then_new_session_is_blinded_and_the_synthetic_example_is_separate(self):
        work = fresh("server-import")
        server = self.serve(work)
        with mock.patch.object(ws, "PUBLISHED_DIR", FIXTURE["dir"]):
            status, payload = self.call(server, "POST", "/api/published/import?name=wrong.zip", raw=b"PK not it")
            self.assertEqual(status, 409)
            self.assertIn("official", json.loads(payload)["error"])
            self.assertEqual(files_under(work / "published") if (work / "published").exists() else [], [])
            status, payload = self.call(server, "POST", "/api/published/import?name=GDSC2.zip",
                                        raw=FIXTURE["archive"].read_bytes())
            state = json.loads(payload)
            self.assertEqual(status, 200)
            self.assertTrue(state["published"]["imported"])
            self.assertEqual(state["published"]["import"]["archive_name"], "GDSC2.zip")
            self.assertAlmostEqual(state["published"]["q2"]["difference"]["log2"],
                                   FIXTURE["numbers"]["A_minus_B"]["log2"], places=12)
            self.assertEqual(files_under(work / "published"), [f"{RECORD['experiment_id']}/import.json",
                                                               f"{RECORD['experiment_id']}/outcomes.csv"])
            status, payload = self.call(server, "POST", "/api/published")
            self.assertTrue(json.loads(payload)["published"]["imported"])
            state = json.loads(self.call(server, "POST", "/api/reset")[1])
            self.assertEqual((state["mode"]["blinded"], state["published"], state["models"]["kind"]),
                             (True, None, "synthetic-demo"))
            self.call(server, "POST", "/api/published")
            state = json.loads(self.call(server, "POST", "/api/example", {"variant": "complete"})[1])
            self.assertTrue(state["mode"]["blinded"] and state["mode"]["acceptance"]["sealed_before_outcomes"])
            self.assertIsNone(state["published"])


class CommandLine(unittest.TestCase):
    def run_main(self, main, argv):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            code = main(argv)
        return code, out.getvalue(), err.getvalue()

    def test_workspace_published_command_before_and_after_import(self):
        out, work = fresh("cli-before"), fresh("cli-work")
        code, text, _ = self.run_main(ws.main, ["--models", "synthetic-demo", "--work-dir", str(work), "published",
                                                "--out", str(out)])
        self.assertEqual(code, 0)
        self.assertFalse(json.loads(text)["imported"])
        self.assertFalse(json.loads((out / "walkthrough.json").read_text(encoding="utf-8"))["imported"])
        with mock.patch.object(ws, "PUBLISHED_DIR", FIXTURE["dir"]):
            out = fresh("cli-after")
            code, text, _ = self.run_main(ws.main, ["--models", "synthetic-demo", "--work-dir", str(work),
                                                    "published", "--out", str(out), "--archive",
                                                    str(FIXTURE["archive"])])
        self.assertEqual(code, 0)
        walk = json.loads((out / "walkthrough.json").read_text(encoding="utf-8"))
        self.assertAlmostEqual(walk["q2"]["difference"]["log2"], FIXTURE["numbers"]["A_minus_B"]["log2"], places=12)
        with open(out / "predictions.csv", newline="", encoding="utf-8") as handle:
            self.assertEqual({r["status"] for r in csv.DictReader(handle)}, {"unavailable"})

    def test_import_command_refuses_another_file_with_exit_code_two(self):
        import subprocess
        other = fresh("other.zip")
        other.write_bytes(b"zip")
        done = subprocess.run([sys.executable, str(ROOT / "src" / "published_example.py"), "import", "--archive",
                               str(other), "--work-dir", str(fresh("cli-refused"))], capture_output=True, text=True,
                              timeout=300)
        self.assertEqual(done.returncode, 2)
        self.assertIn("Refused: This file has 3 bytes; the official GDSC2_public_raw_data_27Oct23.csv.zip has "
                      "122,676,850", done.stderr)
        self.assertFalse(fresh("cli-refused").exists() and files_under(fresh("cli-refused")))
        with mock.patch.object(pe, "EXAMPLE_DIR", FIXTURE["dir"]):
            code, text, _ = self.run_main(pe.main, ["import", "--archive", str(FIXTURE["archive"]), "--work-dir",
                                                    str(fresh("cli-import"))])
        self.assertEqual((code, json.loads(text)["wells"]), (0, 775))

    def check(self, archive, directory):
        with mock.patch.object(pe, "LABELS_PATH", fresh("absent-labels.csv.gz")), \
                mock.patch.object(ws, "frozen_paths", lambda *a, **k: None):
            code, text, _ = self.run_main(pe.main, ["check", "--archive", str(archive), "--dir", str(directory)])
        return code, json.loads(text)

    def test_check_on_a_fresh_clone_passes_step_one_and_reports_the_rest_as_not_run(self):
        code, report = self.check(fresh("absent.zip"), pe.EXAMPLE_DIR)
        self.assertEqual(code, 0)
        self.assertEqual([v["result"] for v in report.values()], ["passed", "not run", "not run", "not run"])
        first = next(iter(report.values()))["detail"]
        self.assertEqual(first["committed_files"], sorted(COMMITTED))
        self.assertEqual(first["wells_in_layout"], 775)

    def test_check_compares_every_imported_well_and_the_signed_difference_with_the_source(self):
        code, report = self.check(FIXTURE["archive"], FIXTURE["dir"])
        self.assertEqual(code, 0)
        self.assertEqual([v["result"] for v in report.values()], ["passed", "passed", "not run", "not run"])
        detail = list(report.values())[1]["detail"]
        self.assertEqual((detail["wells_compared_source_extract_page"], detail["mismatches"]), (775, []))
        self.assertTrue(detail["sha256_matches_record"])
        signed = detail["signed_difference_A_minus_B"]
        self.assertAlmostEqual(signed["independent_from_source"]["log2"], signed["page"]["log2"], places=12)
        self.assertTrue(math.isfinite(signed["independent_from_source"]["percentage_points"]))
        # A record whose registered difference is not what the source gives fails the check.
        numbers = copy.deepcopy(FIXTURE["numbers"])
        numbers["A_minus_B"]["log2"] += 1e-6
        directory = write_record(fresh("record-wrong-registered"), FIXTURE["archive"], FIXTURE["extract"], numbers)
        code, report = self.check(FIXTURE["archive"], directory)
        self.assertEqual(code, 1)
        self.assertEqual(list(report.values())[1]["result"], "FAILED")


if __name__ == "__main__":
    unittest.main(verbosity=1)
