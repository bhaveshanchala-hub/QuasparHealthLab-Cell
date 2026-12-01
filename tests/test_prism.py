import csv
import hashlib
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import prism_loader


SMILES = r"CC\C(c1ccccc1)=C(/c1ccccc1)c1ccc(OCCN(C)C)cc1"
TAM_SMILES = ", ".join([SMILES] * 5)
TAM_LOW = "BRD-K93754473-048-20-2::0.00061034::HTS002"
TAM_HIGH = "BRD-K93754473-048-20-2::10::HTS002"
EX_HTS = "BRD-EX::1.0::HTS002"
EX_MTS = "BRD-EX::1.0::MTS010::PLATE1"
DRIFT = "BRD-DRIFT::0.10::HTS002"
EXTRA = "BRD-EXTRA::1::HTS002"
ORPHAN = "BRD-ORPHAN::1::HTS002"
README = """\
secondary screen fixture
Calculate log2-fold-change for data relative to negative-control wells.
Replicate collapsed logfold change values relative to DMSO.
dose - dose of drug(uM)
The design is an 8-step, 4-fold dilution, starting from 10uM, dated 11/22/2019.
"""


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerows(rows)


def write_fixture(directory):
    directory.mkdir(parents=True, exist_ok=True)
    readme = directory / "readme.txt"
    readme.write_text(README, encoding="utf-8")
    cell = directory / "cells.csv"
    treatment = directory / "treatments.csv"
    matrix = directory / "matrix.csv"
    write_csv(cell, [
        prism_loader.CELL_COLUMNS,
        ["ACH-000019", "ACH-000019", "MCF7_BREAST", "breast", "ERpos", "", "TRUE"],
        ["ACH-000681", "ACH-000681", "A549_LUNG", "lung", "lung_NSC", "lung_adenocarcinoma", "TRUE"],
        ["ACH-000777", "ACH-000777", "NULLCELL_TEST", "lung", "", "", "TRUE"],
        ["ACH-000070", "ACH-000070", "MCF70_BREAST", "breast", "", "", "TRUE"],
        ["ACH-000900", "ACH-000900", "TT_OESOPHAGUS", "esophagus", "", "", "TRUE"],
        ["ACH-000901", "ACH-000901", "TT_THYROID", "thyroid", "", "", "TRUE"],
        ["CONTROL_BARCODE_1", "NA", "NA", "NA", "NA", "NA", "NA"],
        ["ACH-000511", "NA", "NA", "lung", "lung_NSC", "lung_squamous", "FALSE"],
        ["ACH-000460", "NA", "NA", "ovary", "ovary_adenocarcinoma", "", "FALSE"],
    ])
    shared = ["SERM", "ESR1", "oncology", "breast cancer", TAM_SMILES, "Launched"]
    write_csv(treatment, [
        prism_loader.TREATMENT_COLUMNS,
        [TAM_LOW, "BRD-K93754473-048-20-2", "0.00061034", "HTS002", "PREP034", "tamoxifen", *shared],
        [TAM_HIGH, "BRD-K93754473-048-20-2", "10.0", "HTS002", "PREP034", "tamoxifen", *shared],
        [EX_HTS, "BRD-EX", "1.0", "HTS002", "PREP002", "example", "NA", "NA", "NA", "NA", "CCO, CCC", "Preclinical"],
        [EX_MTS, "BRD-EX", "1.0", "MTS010", "PLATE1", "example", "NA", "NA", "NA", "NA", "CCO", "Preclinical"],
        [DRIFT, "BRD-DRIFT", "0.1001", "HTS002", "PREP001", "drift", "NA", "NA", "NA", "NA", "C", "Preclinical"],
        [EXTRA, "BRD-EXTRA", "1", "HTS002", "PREP009", "not-in-matrix", "NA", "NA", "NA", "NA", "C", "Preclinical"],
    ])
    write_csv(matrix, [
        ["", TAM_LOW, TAM_HIGH, EX_HTS, EX_MTS, DRIFT, ORPHAN],
        ["ACH-000019", "NA", "0.5", "1.5", "2.5", "1.25", "3"],
        ["ACH-000681", "-0.25", "0.0", "4", "5", "NA", "6"],
        ["ACH-000777", "NA", "NA", "NA", "NA", "NA", "NA"],
        ["ACH-000511_FAILED_STR", "9", "9", "9", "9", "9", "9"],
    ])
    return {
        "readme": readme,
        "cell_line": cell,
        "treatment": treatment,
        "logfold_change": matrix,
    }


class ProtocolTests(unittest.TestCase):
    def test_units_come_from_documented_phrases(self):
        protocol = prism_loader.protocol_from_readme(README)
        self.assertEqual(protocol["concentration_unit"], "uM")
        self.assertEqual(protocol["response_unit"], "log2 fold change relative to DMSO")
        self.assertEqual(protocol["control"], "DMSO")
        self.assertIsNone(protocol["exposure_time"])

    def test_exposure_when_one_duration_is_documented(self):
        protocol = prism_loader.protocol_from_readme(README + "\nCells were treated for 5 days.\n")
        self.assertEqual(protocol["exposure_time"], "5")
        self.assertEqual(protocol["exposure_time_unit"], "day")

    def test_conflicting_exposure_is_rejected(self):
        text = README + "\n5 days\n24 hours\n"
        with self.assertRaises(ValueError):
            prism_loader.protocol_from_readme(text)

    def test_missing_phrase_is_rejected(self):
        with self.assertRaises(ValueError):
            prism_loader.protocol_from_readme("dose of drug(uM)")


class ManifestTests(unittest.TestCase):
    def manifest(self):
        return {
            "version": 4,
            "doi": prism_loader.FIGSHARE_DOI,
            "files": [
                {
                    "id": item["file_id"],
                    "name": item["name"],
                    "size": item["size"],
                    "supplied_md5": item["md5"],
                    "computed_md5": item["md5"],
                    "download_url": f"https://ndownloader.figshare.com/files/{item['file_id']}",
                }
                for item in prism_loader.FILES
            ] + [{
                "id": 1,
                "name": "primary-screen-readme.txt",
                "size": 10,
                "supplied_md5": "aaaa",
                "computed_md5": "bbbb",
                "download_url": "https://example.invalid/primary",
            }],
        }

    def test_pins_are_version_4_secondary_screen_files(self):
        roles = [item["role"] for item in prism_loader.FILES]
        self.assertEqual(roles, ["readme", "cell_line", "treatment", "logfold_change"])
        matrix = prism_loader.FILES[-1]
        self.assertEqual(matrix["file_id"], 20237757)
        self.assertEqual(matrix["md5"], "3d53c46ea6476eaadb4615a266f77110")
        self.assertEqual(matrix["size"], 91620551)

    def test_published_checksums_must_match_the_pin(self):
        prism_loader.verify_published_manifest(self.manifest())
        broken = self.manifest()
        broken["files"][0]["computed_md5"] = "0" * 32
        with self.assertRaisesRegex(ValueError, "checksum"):
            prism_loader.verify_published_manifest(broken)

    def test_file_checksum(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "blob.txt"
            path.write_bytes(b"abc")
            digest = hashlib.md5(b"abc").hexdigest()
            self.assertEqual(prism_loader.require_md5(path, digest), digest)
            with self.assertRaises(ValueError):
                prism_loader.require_md5(path, "0" * 32)


class WarehouseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        root = Path(cls.tmp.name)
        cls.paths = write_fixture(root / "source")
        cls.warehouse = root / "warehouse"
        cls.report = prism_loader.build_warehouse(cls.paths, cls.warehouse, sources=[])
        cls.con = prism_loader.connect(cls.warehouse)

    @classmethod
    def tearDownClass(cls):
        cls.con.close()
        cls.tmp.cleanup()

    def responses(self, compound, cell):
        return prism_loader.compound_cell_responses(
            self.warehouse, compound, cell, connection=self.con
        )

    def test_join_preserves_doses_responses_and_missing_values(self):
        rows = self.responses("tamoxifen", "MCF7")
        self.assertEqual(
            [(row["concentration"], row["response"]) for row in rows],
            [("0.00061034", None), ("10.0", "0.5")],
        )
        self.assertEqual(rows[1]["column_name"], TAM_HIGH)
        self.assertEqual(rows[0]["smiles"], TAM_SMILES)
        self.assertEqual(rows[0]["ccle_name"], "MCF7_BREAST")
        self.assertEqual(rows[0]["cell_row_name"], "ACH-000019")
        self.assertEqual(rows[0]["depmap_id"], "ACH-000019")
        self.assertEqual(rows[0]["passed_str_profiling"], "TRUE")
        self.assertEqual(rows[0]["primary_tissue"], "breast")
        self.assertIsNone(rows[0]["tertiary_tissue"])
        self.assertEqual(rows[0]["concentration_unit"], "uM")
        self.assertEqual(rows[0]["control"], "DMSO")
        self.assertIn("log2 fold change", rows[0]["response_unit"])
        self.assertIsNone(rows[0]["exposure_time"])
        self.assertEqual(rows[0]["assay_id"], prism_loader.PRISM_ASSAY_ID)
        self.assertEqual(rows[0]["disease_area"], "oncology")
        a549 = self.responses("tamoxifen", "A549_LUNG")
        self.assertEqual(a549[1]["response"], "0.0")
        self.assertEqual(a549[0]["response"], "-0.25")
        same = self.responses("tamoxifen", "ACH-000019")
        self.assertEqual(same[1]["response"], "0.5")

    def test_prefix_does_not_collapse_distinct_models_or_screens(self):
        self.assertEqual(self.responses("tamoxifen", "MCF7")[0]["ccle_name"], "MCF7_BREAST")
        with self.assertRaisesRegex(ValueError, "multiple CCLE"):
            self.responses("tamoxifen", "TT")
        example = self.responses("example", "MCF7")
        self.assertEqual(
            [(row["screen_id"], row["concentration"], row["response"], row["moa"]) for row in example],
            [("HTS002", "1.0", "1.5", None), ("MTS010", "1.0", "2.5", None)],
        )
        self.assertEqual(example[0]["smiles"], "CCO, CCC")
        drift = self.responses("drift", "MCF7")
        self.assertEqual(drift[0]["concentration"], "0.1001")
        self.assertEqual(drift[0]["response"], "1.25")

    def test_missing_series_stays_present_and_failed_str_stays_unjoined(self):
        empty = self.responses("tamoxifen", "NULLCELL_TEST")
        self.assertEqual([row["response"] for row in empty], [None, None])
        with self.assertRaisesRegex(ValueError, "ACH-000511_FAILED_STR"):
            self.responses("tamoxifen", "ACH-000511")
        with self.assertRaisesRegex(ValueError, "not-in-matrix"):
            self.responses("not-in-matrix", "MCF7")
        with self.assertRaisesRegex(ValueError, "No cell model matches"):
            self.responses("tamoxifen", "ZZ")
        with self.assertRaisesRegex(ValueError, "No .* treatment is named"):
            self.responses("missing-compound", "MCF7")

    def test_liver_assay_is_not_mixed_into_prism_measurements(self):
        liver = self.con.execute("""
            SELECT measurements_loaded, exposure_time, response_unit
            FROM assay WHERE assay_id = 'gse191092'
        """).fetchone()
        self.assertEqual(liver, (False, "24", prism_loader.LIVER_RESPONSE_UNIT))
        self.assertIn(
            prism_loader.LIVER_RESPONSE_UNIT,
            (ROOT / "src" / "build.py").read_text(encoding="utf-8"),
        )
        assays = self.con.execute("SELECT DISTINCT assay_id FROM measurement").fetchall()
        self.assertEqual(assays, [(prism_loader.PRISM_ASSAY_ID,)])
        self.assertIn("prism_repurposing_secondary_19q4", prism_loader.QUERY_SQL)
        self.assertNotIn("gse191092", prism_loader.QUERY_SQL)

    def test_coverage_reports_unmatched_ids_without_imputing(self):
        report = self.report
        self.assertEqual(report, prism_loader.coverage(self.warehouse))
        self.assertEqual(report["matrix_rows"], 4)
        self.assertEqual(report["matrix_columns"], 6)
        self.assertEqual(report["cells"], 24)
        self.assertEqual(report["response_missing"], 8)
        self.assertEqual(report["response_observed"], 16)
        self.assertEqual(report["matched_matrix_rows"], 3)
        self.assertEqual(report["matched_matrix_columns"], 5)
        self.assertEqual(report["unmatched_matrix_column_ids"], [ORPHAN])
        self.assertEqual(report["unmatched_treatment_column_names"], [EXTRA])
        self.assertEqual(report["unmatched_matrix_rows"], [{
            "matrix_row_id": "ACH-000511_FAILED_STR",
            "cell_line_row_name_with_same_stem": "ACH-000511",
            "passed_str_profiling": "FALSE",
            "joined": False,
        }])
        self.assertEqual(
            [row["row_name"] for row in report["unmatched_cell_lines"]["control_barcode"]],
            ["CONTROL_BARCODE_1"],
        )
        self.assertIsNone(report["unmatched_cell_lines"]["control_barcode"][0]["ccle_name"])
        self.assertEqual(
            [row["row_name"] for row in report["unmatched_cell_lines"]["failed_str_profile"]],
            ["ACH-000460", "ACH-000511"],
        )
        self.assertEqual(report["failed_str_profiles_without_matrix_row"], ["ACH-000460"])
        self.assertEqual(
            [row["ccle_name"] for row in report["unmatched_cell_lines"]["not_in_this_matrix"]],
            ["MCF70_BREAST", "TT_OESOPHAGUS", "TT_THYROID"],
        )
        self.assertEqual(report["dose_token_text_differences"], 2)
        self.assertEqual(report["dose_token_value_differences"], [{
            "column_name": DRIFT,
            "column_token": "0.10",
            "dose": "0.1001",
            "name": "drift",
            "broad_id": "BRD-DRIFT",
            "screen_id": "HTS002",
        }])
        self.assertEqual(report["smiles_fields_with_distinct_structures"], 1)
        self.assertIsNone(report["exposure_time"])
        self.assertFalse(report["liver_measurements_loaded"])
        self.assertFalse(report["api_verified"])

    def test_non_numeric_response_is_rejected(self):
        root = Path(self.tmp.name) / "bad"
        paths = write_fixture(root)
        matrix = paths["logfold_change"].read_text(encoding="utf-8").replace("0.5", "not-a-number", 1)
        paths["logfold_change"].write_text(matrix, encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Non-numeric"):
            prism_loader.build_warehouse(paths, root / "warehouse", sources=[])

    def test_cli_prints_exact_tokens(self):
        completed = subprocess.run(
            [
                sys.executable, str(ROOT / "src" / "prism_loader.py"),
                "query", "tamoxifen", "MCF7", "--warehouse", str(self.warehouse),
            ],
            check=True, capture_output=True, text=True,
        )
        self.assertIn("0.00061034\tnull", completed.stdout)
        self.assertIn("10.0\t0.5", completed.stdout)

    def test_bulk_cache_is_gitignored(self):
        self.assertIn(".data-cache/", (ROOT / ".gitignore").read_text(encoding="utf-8"))


TAM_MCF7 = [
    ("0.00061034", "0.268007974452"),
    ("0.0024414", "0.63061055131"),
    ("0.00976562", "-0.152016829006"),
    ("0.0390625", "0.424805758529"),
    ("0.15625", "-0.0481485161445"),
    ("0.625", "-0.224036800976"),
    ("2.5", "0.818056333336"),
    ("10.0", "0.287744867571"),
]
TAM_A549 = [
    ("0.00061034", "0.503112735502"),
    ("0.0024414", "0.257327737668"),
    ("0.00976562", "0.153860034008"),
    ("0.0390625", "0.399557972396"),
    ("0.15625", "0.524802638815"),
    ("0.625", "-0.00410809914527"),
    ("2.5", "0.572156349419"),
    ("10.0", "0.233634080391"),
]
FAILED_MATRIX_ROWS = [
    "ACH-000010_FAILED_STR",
    "ACH-000028_FAILED_STR",
    "ACH-000409_FAILED_STR",
    "ACH-000511_FAILED_STR",
    "ACH-000539_FAILED_STR",
    "ACH-000807_FAILED_STR",
    "ACH-000925_FAILED_STR",
    "ACH-001078_FAILED_STR",
]


def published_response_pairs(matrix_path, treatment_path, row_name):
    doses = {}
    with treatment_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["name"] == "tamoxifen":
                doses[row["column_name"]] = row["dose"]
    with matrix_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        index = {name: position for position, name in enumerate(header)}
        for row in reader:
            if row[0] != row_name:
                continue
            pairs = []
            for column_name, dose in doses.items():
                token = row[index[column_name]]
                pairs.append((dose, None if token == "NA" else token))
            return sorted(pairs, key=lambda item: float(item[0]))
    raise AssertionError(f"{row_name} missing from the matrix")


class PrismIntegrationTests(unittest.TestCase):
    cache = ROOT / ".data-cache" / "prism-19q4"
    matrix = cache / "secondary-screen-replicate-collapsed-logfold-change.csv"

    @classmethod
    def setUpClass(cls):
        if not cls.matrix.exists():
            raise unittest.SkipTest("PRISM matrix cache is not present")
        cls.warehouse = ROOT / ".data-cache" / "warehouse"
        cls.report = prism_loader.load(cls.cache, cls.warehouse, check_api=True)

    def test_tamoxifen_eight_concentrations_in_mcf7_and_a549(self):
        treatment = self.cache / "secondary-screen-replicate-collapsed-treatment-info.csv"
        self.assertEqual(published_response_pairs(self.matrix, treatment, "ACH-000019"), TAM_MCF7)
        self.assertEqual(published_response_pairs(self.matrix, treatment, "ACH-000681"), TAM_A549)
        for cell, expected in (("MCF7", TAM_MCF7), ("A549", TAM_A549)):
            rows = prism_loader.compound_cell_responses(self.warehouse, "tamoxifen", cell)
            self.assertEqual([(row["concentration"], row["response"]) for row in rows], expected)
            self.assertEqual(len(rows), 8)
            self.assertTrue(all(row["screen_id"] == "HTS002" for row in rows))
            self.assertTrue(all(row["broad_id"] == "BRD-K93754473-048-20-2" for row in rows))
            self.assertTrue(all(row["compound_plate"] == "PREP034" for row in rows))
            self.assertTrue(all(row["smiles"] == TAM_SMILES for row in rows))
            self.assertTrue(all(row["phase"] == "Launched" for row in rows))
            self.assertTrue(all(row["indication"] == "breast cancer" for row in rows))
            self.assertTrue(all(row["exposure_time"] is None for row in rows))
            self.assertTrue(all(row["response_unit"] == prism_loader.PRISM_RESPONSE_UNIT for row in rows))
            self.assertTrue(all(row["assay_id"] == prism_loader.PRISM_ASSAY_ID for row in rows))
        mcf7 = prism_loader.compound_cell_responses(self.warehouse, "tamoxifen", "MCF7")
        a549 = prism_loader.compound_cell_responses(self.warehouse, "tamoxifen", "A549")
        self.assertEqual(mcf7[0]["ccle_name"], "MCF7_BREAST")
        self.assertEqual(a549[0]["ccle_name"], "A549_LUNG")
        ten = mcf7[-1]
        self.assertEqual(ten["concentration"], "10.0")
        self.assertIn("::10::HTS002", ten["column_name"])

    def test_real_join_coverage(self):
        report = self.report
        self.assertTrue(report["api_verified"])
        self.assertEqual(report["matrix_rows"], 489)
        self.assertEqual(report["matrix_columns"], 13008)
        self.assertEqual(report["cells"], 6360912)
        self.assertEqual(report["response_observed"], 5874229)
        self.assertEqual(report["response_missing"], 486683)
        self.assertEqual(report["matched_matrix_rows"], 481)
        self.assertEqual(report["matched_matrix_columns"], 13008)
        self.assertEqual(report["unmatched_matrix_column_ids"], [])
        self.assertEqual(report["unmatched_treatment_column_names"], [])
        self.assertEqual(
            [row["matrix_row_id"] for row in report["unmatched_matrix_rows"]],
            FAILED_MATRIX_ROWS,
        )
        self.assertTrue(all(not row["joined"] for row in report["unmatched_matrix_rows"]))
        self.assertEqual(
            report["failed_str_profiles_without_matrix_row"],
            ["ACH-000460", "ACH-000992"],
        )
        self.assertEqual(len(report["unmatched_cell_lines"]["control_barcode"]), 10)
        self.assertEqual(len(report["unmatched_cell_lines"]["failed_str_profile"]), 10)
        self.assertEqual(len(report["unmatched_cell_lines"]["not_in_this_matrix"]), 87)
        self.assertEqual(report["dose_token_text_differences"], 1488)
        self.assertEqual(len(report["dose_token_value_differences"]), 4)
        self.assertEqual(
            sorted(row["name"] for row in report["dose_token_value_differences"]),
            ["sevelamer", "sevelamer", "tyloxapol", "tyloxapol"],
        )
        self.assertEqual(report["smiles_fields_with_distinct_structures"], 312)
        self.assertEqual(report["compound_names"], 1448)
        self.assertIsNone(report["exposure_time"])
        self.assertFalse(report["liver_measurements_loaded"])
        again = prism_loader.coverage(self.warehouse)
        self.assertEqual(again["response_missing"], report["response_missing"])
        self.assertEqual(again["unmatched_matrix_rows"], report["unmatched_matrix_rows"])
        verified = {item["name"]: item["verified_md5"] for item in report["files"]}
        self.assertEqual(
            verified["secondary-screen-replicate-collapsed-logfold-change.csv"],
            "3d53c46ea6476eaadb4615a266f77110",
        )


if __name__ == "__main__":
    unittest.main()
