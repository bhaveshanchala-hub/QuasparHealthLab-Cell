"""Synthetic checks for QHL external test 1 (PRISM-trained equations on GDSC2 8.5).

No GDSC2, PRISM, DepMap or PubChem download is read here and no real outcome
is opened: every raw file, structure lookup, cell model, prediction and
outcome below is SYNTHETIC. The only real files read are label-free ones
committed with the experiment (the analysis plan, the cohort tables, the
predictions and the receipt).

The checks show that the metadata pass never parses INTENSITY, that compound
and cell-model identity fall back to unknown, that donors are excluded on
every identifier, that doses are derived and off-grid ones dropped, that plate
controls, duplicate tags, replicates, missing controls and nonpositive values
are handled as the plan says, that the scoring path finds a planted signal and
not noise, and that the outcomes can be opened once, for the receipt's
predictions only.
"""

import json
import math
import random
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import external_test as xt  # noqa: E402
import study_import as si  # noqa: E402

SECRET = "SECRET-OUTCOME-4417"

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
ASPIRIN_SODIUM = "CC(=O)Oc1ccccc1C(=O)[O-].[Na+]"
L_ALANINE = "C[C@H](N)C(=O)O"
D_ALANINE = "C[C@@H](N)C(=O)O"
CAFFEINE = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
THEOBROMINE = "Cn1cnc2c1c(=O)[nH]c(=O)n2C"
PARACETAMOL = "CC(=O)Nc1ccc(O)cc1"
IBUPROFEN = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"
BENZAMIDE = "NC(=O)c1ccccc1"
NICOTINAMIDE = "NC(=O)c1cccnc1"


def raw_line(barcode, model, position, tag, drug="NA", conc="NA", intensity="NA", assay="Glo", duration="4",
             scan=None, cosmic="NA"):
    values = {"RESEARCH_PROJECT": "SYNTHETIC", "BARCODE": barcode, "SCAN_ID": scan or barcode, "DATE_CREATED": "d",
              "SCAN_DATE": "d", "CELL_ID": "1", "MASTER_CELL_ID": "1", "COSMIC_ID": cosmic,
              "CELL_LINE_NAME": "line-" + model, "SANGER_MODEL_ID": model, "SEEDING_DENSITY": "100",
              "DRUGSET_ID": "7", "ASSAY": assay, "DURATION": duration, "POSITION": str(position), "TAG": tag,
              "DRUG_ID": str(drug), "CONC": str(conc)}
    return ",".join(values[c] for c in xt.RAW_COLUMNS) + "," + str(intensity)


def write_raw(path, lines, header=None):
    header = header or ",".join(xt.RAW_COLUMNS + (xt.RAW_RESERVED,))
    Path(path).write_text("\n".join([header] + lines) + "\n", encoding="utf-8")
    return Path(path)


def plate(barcode, model, drug_wells, negative=(1000.0,) * 10, blank=(100.0,) * 10, **kw):
    """Lines of one SYNTHETIC plate: NC-1 wells, blanks, then one library-drug well per ``(drug, conc, value)``."""
    lines, position = [], 0
    for value in negative:
        position += 1
        lines.append(raw_line(barcode, model, position, "NC-1", "4000", "NA", value, **kw))
    for value in blank:
        position += 1
        lines.append(raw_line(barcode, model, position, "B", "NA", "NA", value, **kw))
    for drug, conc, value in drug_wells:
        position += 1
        lines.append(raw_line(barcode, model, position, f"L1-D{position}-S", drug, conc, value, **kw))
    return lines


def cohort_row(drug, conc, model, broad="BRD-A", code=0, donor=None, lineage_seen="yes",
               role="not_in_prism_split"):
    conc = repr(float(conc))
    return {"row_id": f"SYN|{drug}|{conc}|{model}", "prism_broad_id": broad, "gdsc_drug_id": str(drug),
            "gdsc_drug_name": "synthetic", "gdsc_conc_uM": conc, "dose_code": str(code),
            "prism_tested_conc_uM": conc, "dose_fold_difference": "1.0000", "sanger_model_id": model,
            "depmap_id": "ACH-" + model, "cell_line_name": "line-" + model, "donor_group": donor or "donor:" + model,
            "depmap_patient_id": "PT-" + model, "prism_role_of_donor": role, "oncotree_lineage": "Lung",
            "lineage_seen_by_tissue_model": lineage_seen, "assay": "Glo", "duration_days": "4", "exposure_h": "96",
            "n_plates": "1", "n_wells": "1"}


def synthetic_study(n_compounds=40, n_cells=220, seed=3, signal=True, concentrations=(10.0,)):
    """SYNTHETIC cohort, predictions and outcomes. E2 carries half of the true cell effect when ``signal``."""
    rng = random.Random(seed)
    rows, predictions, labels = [], [], {}
    for c in range(n_compounds):
        for code, conc in enumerate(concentrations):
            level = -3.0 * rng.random()
            for m in range(n_cells):
                row = cohort_row(c + 1, conc, f"M{m}", broad=f"BRD-{c:03d}", code=code,
                                 role="frozen_holdout" if m % 4 == 0 else "not_in_prism_split",
                                 lineage_seen="yes" if m % 3 else "no")
                effect = rng.gauss(0, 1)
                labels[row["row_id"]] = level + (effect if signal else rng.gauss(0, 1)) + rng.gauss(0, 0.5)
                predictions.append({
                    "row_id": row["row_id"], "E0_dose_median": repr(level),
                    "E1_tissue": repr(level + 0.05 * rng.gauss(0, 1)),
                    "E2_expression": repr(level + 0.5 * effect + 0.05 * rng.gauss(0, 1)),
                    "E3a_full_without_dose_expression": repr(level + 0.25 * effect)})
                rows.append(row)
    return rows, predictions, labels


class RawReaderTest(unittest.TestCase):
    def test_metadata_pass_never_parses_intensity(self):
        lines = plate("P1", "M1", [("1003", "10", SECRET), ("1003", "2.5", SECRET)], negative=(SECRET,) * 10,
                      blank=(SECRET,) * 10)
        lines.append(raw_line("P1", "M1", 21, "DMSO", "4000", "NA", SECRET))      # back-fill at a drug position
        with tempfile.TemporaryDirectory() as d:
            path = write_raw(Path(d) / "raw.csv", lines)
            with mock.patch.object(xt, "_intensity", side_effect=AssertionError("intensity parsed")):
                plates = list(xt.iter_plates(path))
                experiments, plate_table, scan = xt.scan_wells(path, {"1003"})
            self.assertEqual(len(plates), 1)
            rows = [r for wells in plates[0][2].values() for r in wells]
            self.assertEqual(len(rows), 23)
            self.assertTrue(all(r[3] is None for r in rows))
            dumped = json.dumps([{"|".join(k): v for k, v in experiments.items()}, plate_table, scan])
            self.assertNotIn(SECRET, dumped)
            self.assertEqual(experiments[("M1", "1003", "10", "Glo", "4")]["n_wells"], 1)
            self.assertEqual(plate_table["P1"]["negative_control"], 10)
            self.assertEqual(plate_table["P1"]["blank"], 10)
            opened = [r for _b, _p, wells in xt.iter_plates(path, read_intensity=True)
                      for rows in wells.values() for r in rows]
            self.assertTrue(all(r[3] == SECRET for r in opened))
            packed = Path(d) / "raw.csv.zip"
            with zipfile.ZipFile(packed, "w") as archive:
                archive.writestr("raw.csv", path.read_text(encoding="utf-8"))
            self.assertEqual(len(list(xt.iter_plates(packed))), 1)

    def test_header_and_plate_order_are_checked(self):
        with tempfile.TemporaryDirectory() as d:
            bad = write_raw(Path(d) / "bad.csv", [], header=",".join(xt.RAW_COLUMNS + ("VALUE",)))
            with self.assertRaises(ValueError):
                list(xt.iter_plates(bad))
            split = write_raw(Path(d) / "split.csv", [raw_line("P1", "M1", 1, "B"), raw_line("P2", "M2", 1, "B"),
                                                      raw_line("P1", "M1", 2, "B")])
            with self.assertRaises(ValueError):
                list(xt.iter_plates(split))
            short = write_raw(Path(d) / "short.csv", ["a,b,c"])
            with self.assertRaises(ValueError):
                list(xt.iter_plates(short))

    def test_well_classification(self):
        drug = ("L3-D2-S", "1003", "10", None)
        backfill = ("DMSO", "4000", "NA", None)
        self.assertEqual(xt.classify_well([drug]), ("drug", drug))
        self.assertEqual(xt.classify_well([backfill, drug, backfill]), ("drug", drug))
        self.assertEqual(xt.classify_well([("NC-1", "4000", "NA", None)])[0], "negative_control")
        self.assertEqual(xt.classify_well([("B", "NA", "NA", None)])[0], "blank")
        self.assertEqual(xt.classify_well([backfill])[0], "backfill_only")
        self.assertEqual(xt.classify_well([backfill, backfill])[0], "backfill_only")
        for tag in ("NC-0", "UN-USED", "R1-D1-S", "PC1-D1-S", "PC-1", "T1-S", "L1-D1-C", ""):
            self.assertEqual(xt.classify_well([(tag, "1003", "10", None)]), ("other_tag", None), tag)
        self.assertEqual(xt.classify_well([drug, ("L4-D1-S", "1005", "1", None)])[0], "several_drug_rows")
        self.assertEqual(xt.classify_well([drug, drug])[0], "several_drug_rows")          # a repeated row
        self.assertEqual(xt.classify_well([("NC-1", "4000", "NA", None), backfill])[0], "control_with_other_rows")
        self.assertEqual(xt.classify_well([("B", "NA", "NA", None), drug])[0], "control_with_other_rows")
        self.assertEqual(xt.classify_well([drug, ("R1-D1-S", "1003", "10", None)])[0], "other_tag")

    def test_scan_drops_plates_without_controls_and_unusable_wells(self):
        lines = plate("P1", "M1", [("1003", "10", 1), ("1003", "10", 1), ("1003", "NA", 1), ("1003", "0", 1),
                                   ("77", "10", 1)])
        lines += [raw_line("P1", "M1", 30, "L1-D1-S", "1003", "10"), raw_line("P1", "M1", 30, "L2-D1-S", "1005", "1"),
                  raw_line("P1", "M1", 31, "R1-D1-S", "1003", "10")]
        lines += plate("P2", "M2", [("1003", "10", 1)], negative=(1,) * 9)           # nine NC-1 wells
        lines += plate("P3", "M3", [("1003", "10", 1)]) + [raw_line("P3", "M9", 40, "B")]   # two models on a plate
        with tempfile.TemporaryDirectory() as d:
            experiments, plate_table, scan = xt.scan_wells(write_raw(Path(d) / "raw.csv", lines), {"1003"})
        self.assertEqual(set(experiments), {("M1", "1003", "10", "Glo", "4")})
        self.assertEqual(experiments[("M1", "1003", "10", "Glo", "4")]["n_wells"], 2)
        self.assertEqual(plate_table["P2"]["problem"], "too_few_control_wells")
        self.assertEqual(plate_table["P3"]["problem"], "several_sanger_model_id_values")
        self.assertEqual(scan["tally"]["drug_wells_without_a_positive_concentration"], 2)
        self.assertEqual(scan["tally"]["drug_wells_on_excluded_plates"], 2)
        self.assertEqual(scan["rows_of_cohort_drugs_in_unused_wells"],
                         {"other_tag|R#-D#-S": 1, "several_drug_rows|L#-D#-S": 1})


def pubchem(*smiles):
    return {"retrieved_utc": "t", "records": [{"cid": i + 1, "inchikey": None, "smiles": s, "title": "x"}
                                              for i, s in enumerate(smiles)]}


def prism_entry(name, smiles, targets=()):
    parent = xt.parent_structure(smiles)
    return {"names": [name], "targets": sorted(targets), "moa": [], "smiles": [smiles], "status": "resolved",
            "inchikey": parent["inchikey"], "salt_or_mixture": parent["n_fragments"] > 1}


def gdsc_drug(name, synonyms=(), target=""):
    return {"name": name, "synonyms": list(synonyms), "target": target, "pathway": ""}


class IdentityTest(unittest.TestCase):
    def identity(self, drugs, cache, prism, portal=None, drug_ids=None):
        rows = xt.compound_identity(sorted(prism), drug_ids or sorted(drugs), drugs, cache, prism=prism,
                                    portal=portal or {})
        return {(r["gdsc_drug_id"], r["prism_broad_id"]): r for r in rows}, rows

    def test_parent_structure_ignores_counter_ions_only(self):
        self.assertEqual(xt.parent_structure(ASPIRIN)["inchikey"], xt.parent_structure(ASPIRIN_SODIUM)["inchikey"])
        self.assertEqual(xt.parent_structure(ASPIRIN_SODIUM)["n_fragments"], 2)
        left, right = xt.parent_structure(L_ALANINE)["inchikey"], xt.parent_structure(D_ALANINE)["inchikey"]
        self.assertEqual(left[:14], right[:14])
        self.assertNotEqual(left, right)
        self.assertIsNone(xt.parent_structure("not a structure"))
        self.assertIsNone(xt.parent_structure(""))

    def test_a_name_match_alone_is_unknown(self):
        prism = {"BRD-K00000001-001-01-1": prism_entry("namedrug", ASPIRIN)}
        by, _ = self.identity({"1": gdsc_drug("Namedrug")}, {"Namedrug": pubchem()}, prism)
        row = by[("1", "BRD-K00000001-001-01-1")]
        self.assertEqual((row["identity"], row["name_match"]), ("unknown", "yes"))
        self.assertEqual(row["reason"], "gdsc_structure_no_pubchem_record")
        by, _ = self.identity({"1": gdsc_drug("Namedrug")}, {}, prism)            # never looked up
        self.assertEqual(by[("1", "BRD-K00000001-001-01-1")]["identity"], "unknown")

    def test_the_same_parent_structure_is_verified(self):
        broad = "BRD-K00000002-236-01-1"
        prism = {broad: prism_entry("acetylsalicylate", ASPIRIN_SODIUM, targets=("PTGS1",))}
        drugs = {"7": gdsc_drug("Aspirin", synonyms=("ASA",), target="PTGS1, PTGS2")}
        cache = {"Aspirin": pubchem(ASPIRIN), "ASA": pubchem(ASPIRIN)}
        by, rows = self.identity(drugs, cache, prism)
        row = by[("7", broad)]
        self.assertEqual((row["identity"], row["reason"]), ("verified", "structure"))
        self.assertEqual((row["structure_match"], row["name_match"]), ("full_inchikey", "no"))
        self.assertEqual((row["target_overlap"], row["prism_salt_or_mixture"]), ("shared_gene_symbol", "yes"))
        self.assertEqual(xt.verified_pairs(rows), {"7": broad})
        portal = {"7": [{"compound_id": "DPC-1", "name": "ASPIRIN", "broad_cores": [broad[:13]],
                         "pubchem_cid": None, "smiles": None}]}
        by, _ = self.identity(drugs, cache, prism, portal=portal)
        self.assertEqual(by[("7", broad)]["reason"], "structure_and_depmap_crossref")

    def test_synonyms_can_stand_in_for_a_name_only_when_unanimous(self):
        broad = "BRD-K00000003-001-01-1"
        prism = {broad: prism_entry("compound-x", PARACETAMOL)}
        drugs = {"3": gdsc_drug("Codename-17", synonyms=("Paracetamol", "Acetaminophen"))}
        cache = {"Codename-17": pubchem(), "Paracetamol": pubchem(PARACETAMOL), "Acetaminophen": pubchem(PARACETAMOL)}
        by, _ = self.identity(drugs, cache, prism)
        self.assertEqual(by[("3", broad)]["identity"], "verified")
        self.assertEqual(by[("3", broad)]["gdsc_structure_source"], "synonyms")
        cache["Acetaminophen"] = pubchem(IBUPROFEN)
        _, rows = self.identity(drugs, cache, prism)
        self.assertEqual([r["identity"] for r in rows], ["unknown"])

    def test_stereochemistry_conflicting_synonyms_and_mixtures_are_unknown(self):
        prism = {"BRD-A00000004-001-01-1": prism_entry("alanine", D_ALANINE),
                 "BRD-K00000005-001-01-1": prism_entry("caffeine", CAFFEINE),
                 "BRD-K00000006-001-01-1": prism_entry("benzamide", BENZAMIDE)}
        drugs = {"4": gdsc_drug("Alanine"), "5": gdsc_drug("Caffeine", synonyms=("Theo",)),
                 "6": gdsc_drug("Benzamide")}
        cache = {"Alanine": pubchem(L_ALANINE), "Caffeine": pubchem(CAFFEINE), "Theo": pubchem(THEOBROMINE),
                 "Benzamide": pubchem(BENZAMIDE, NICOTINAMIDE)}
        by, rows = self.identity(drugs, cache, prism)
        self.assertEqual(by[("4", "BRD-A00000004-001-01-1")]["reason"], "stereochemistry_or_isotope_layer_differs")
        self.assertEqual(by[("4", "BRD-A00000004-001-01-1")]["structure_match"], "skeleton_only")
        self.assertEqual(by[("5", "BRD-K00000005-001-01-1")]["reason"], "gdsc_structure_synonym_conflict")
        self.assertEqual(by[("5", "BRD-K00000005-001-01-1")]["synonyms_conflicting"], "Theo")
        self.assertEqual(by[("6", "BRD-K00000006-001-01-1")]["reason"], "gdsc_structure_several_structures")
        self.assertTrue(all(r["identity"] == "unknown" for r in rows))
        self.assertEqual(xt.verified_pairs(rows), {})

    def test_cross_reference_conflicts_shared_structures_and_missing_annotation_are_unknown(self):
        first, second = "BRD-K00000007-001-01-1", "BRD-K00000008-001-01-1"
        drugs = {"8": gdsc_drug("Paracetamol"), "9": gdsc_drug("Ibuprofen")}
        cache = {"Paracetamol": pubchem(PARACETAMOL), "Ibuprofen": pubchem(IBUPROFEN)}
        prism = {first: prism_entry("paracetamol", PARACETAMOL), second: prism_entry("ibuprofen", IBUPROFEN)}
        portal = {"8": [{"compound_id": "DPC-9", "name": "OTHER", "broad_cores": ["BRD-K99999999"],
                         "pubchem_cid": None, "smiles": IBUPROFEN}]}
        by, rows = self.identity(drugs, cache, prism, portal=portal, drug_ids=["8", "9", "4000"])
        self.assertEqual(by[("8", first)]["depmap_crossref"], "different_structure")
        self.assertEqual(by[("8", first)]["reason"], "depmap_crossref_points_to_a_different_structure")
        self.assertEqual(by[("9", second)]["identity"], "verified")
        self.assertEqual(by[("4000", "")]["reason"], "drug_id_not_in_screened_compounds_file")
        twin = dict(prism, **{"BRD-K00000009-001-01-1": prism_entry("ibuprofen lysine", IBUPROFEN)})
        by, _ = self.identity(drugs, cache, twin)
        self.assertEqual(by[("9", second)]["reason"], "several_prism_compounds_share_this_structure")
        nothing = {"10": gdsc_drug("Caffeine")}
        by, _ = self.identity(nothing, {"Caffeine": pubchem(CAFFEINE)}, prism)
        self.assertEqual(by[("10", "")]["reason"], "no_prism_compound_with_this_structure_or_name")

    def test_one_drug_id_is_never_verified_against_two_compounds(self):
        rows = [{"gdsc_drug_id": "1", "identity": "verified", "prism_broad_id": "BRD-A"},
                {"gdsc_drug_id": "2", "identity": "verified", "prism_broad_id": "BRD-A"},
                {"gdsc_drug_id": "3", "identity": "unknown", "prism_broad_id": "BRD-B"}]
        self.assertEqual(xt.verified_pairs(rows), {"1": "BRD-A", "2": "BRD-A"})
        with self.assertRaises(ValueError):
            xt.verified_pairs(rows + [{"gdsc_drug_id": "1", "identity": "verified", "prism_broad_id": "BRD-C"}])


class Universe:
    """SYNTHETIC cell models: Cell Model Passports rows, DepMap rows and catalog rows."""

    def __init__(self):
        self.cmp, self.depmap, self.catalog, self.expression = {}, {}, {}, set()

    def add(self, model, ach, patient=None, sanger_patient=None, group=None, lineage="Lung", cosmic="1", rrid=None,
            expression=True, depmap_points_to=None, depmap_cosmic=None, depmap_rrid=None, in_depmap=True):
        self.cmp[model] = {"broad_ids": [ach] if isinstance(ach, str) else list(ach or []),
                           "patient_id": sanger_patient, "cosmic": cosmic, "rrid": rrid, "name": model}
        if isinstance(ach, str) and in_depmap:
            self.depmap[ach] = {"patient_id": patient, "sanger": depmap_points_to or model,
                                "cosmic": depmap_cosmic or cosmic, "rrid": depmap_rrid or rrid, "lineage": lineage,
                                "name": model}
            if group:
                self.catalog[ach] = {"donor_group": group, "lineage": lineage}
            if expression:
                self.expression.add(ach)
        return self

    def dev(self, groups):
        return xt.development_donor_keys(groups, self.catalog, self.depmap, self.cmp)

    def status(self, model, dev, raw_cosmic=None):
        return xt.model_identity(model, raw_cosmic, self.cmp, self.depmap, self.catalog, self.expression,
                                 dev)["status"]


class ModelIdentityTest(unittest.TestCase):
    def setUp(self):
        u = Universe()
        u.add("SIDM-DEV", "ACH-DEV", "PT-DEV", "SP-DEV", group="G-DEV")
        u.add("SIDM-OK", "ACH-OK", "PT-OK", "SP-OK", rrid="CVCL_1")
        u.add("SIDM-SAMEPT", "ACH-SAMEPT", "PT-DEV", "SP-OTHER")            # DepMap says: the refit donor's patient
        u.add("SIDM-SAMESP", "ACH-SAMESP", "PT-NEW", "SP-DEV")              # only Sanger says so
        u.add("SIDM-SAMEGRP", "ACH-SAMEGRP", "PT-NEW2", "SP-NEW2", group="G-DEV")   # a second cell of the refit group
        u.add("SIDM-NOEXPR", "ACH-NOEXPR", "PT-A", "SP-A", expression=False)
        u.add("SIDM-NOACH", None)
        u.add("SIDM-TWOACH", ["ACH-X", "ACH-Y"])
        u.add("SIDM-GONE", "ACH-GONE", in_depmap=False)
        u.add("SIDM-BACK", "ACH-BACK", "PT-B", "SP-B", depmap_points_to="SIDM-ELSE")
        u.add("SIDM-COSMIC", "ACH-COSMIC", "PT-C", "SP-C", cosmic="5", depmap_cosmic="6")
        u.add("SIDM-RRID", "ACH-RRID", "PT-D", "SP-D", rrid="CVCL_2", depmap_rrid="CVCL_3")
        u.add("SIDM-NOPT", "ACH-NOPT", None, "SP-E")
        u.add("SIDM-NOLIN", "ACH-NOLIN", "PT-F", "SP-F", lineage=None)
        self.u, self.dev = u, u.dev({"G-DEV"})

    def test_only_a_model_checked_on_every_identifier_is_eligible(self):
        expected = {
            "SIDM-OK": "eligible",
            "SIDM-DEV": "refit_donor:cell+catalog_group+depmap_patient+sanger_patient+sanger_model",
            "SIDM-SAMEPT": "refit_donor:depmap_patient", "SIDM-SAMESP": "refit_donor:sanger_patient",
            "SIDM-SAMEGRP": "refit_donor:cell+catalog_group+depmap_patient+sanger_patient+sanger_model",
            "SIDM-NOEXPR": "no_pretreatment_expression_in_depmap_24q4",
            "SIDM-NOACH": "unknown:no_depmap_id_in_cell_model_passports",
            "SIDM-TWOACH": "unknown:several_depmap_ids_in_cell_model_passports",
            "SIDM-GONE": "unknown:depmap_id_not_in_depmap_24q4_model_table",
            "SIDM-BACK": "unknown:depmap_does_not_point_back_to_this_sanger_model",
            "SIDM-COSMIC": "unknown:cosmic_ids_conflict", "SIDM-RRID": "unknown:rrid_conflict",
            "SIDM-NOPT": "unknown:no_depmap_patient_id", "SIDM-NOLIN": "unknown:no_lineage",
            "SIDM-NEVER": "unknown:not_in_cell_model_passports"}
        for model, status in expected.items():
            self.assertEqual(self.u.status(model, self.dev), status, model)
        self.assertEqual(self.u.status("SIDM-OK", self.dev, raw_cosmic="2"), "unknown:cosmic_ids_conflict")
        self.assertEqual(self.u.status("SIDM-OK", self.dev, raw_cosmic="1"), "eligible")

    def test_refit_donors_must_all_be_identifiable(self):
        self.assertTrue(self.dev["complete"])
        self.assertEqual(self.dev["cells"], {"ACH-DEV", "ACH-SAMEGRP"})
        self.assertEqual(self.dev["sanger_patients"], {"SP-DEV", "SP-NEW2"})
        self.assertFalse(self.u.dev({"G-DEV", "G-MISSING"})["complete"])
        u = Universe().add("SIDM-1", "ACH-1", None, "SP-1", group="G-1")
        self.assertFalse(u.dev({"G-1"})["complete"])

    def test_donor_groups_join_models_of_one_patient(self):
        models = {"A": {"depmap_patient": "PT-1", "sanger_patient": "SP-1", "catalog_group": None},
                  "B": {"depmap_patient": "PT-2", "sanger_patient": "SP-1", "catalog_group": None},
                  "C": {"depmap_patient": "PT-3", "sanger_patient": None, "catalog_group": "G-9"},
                  "D": {"depmap_patient": "PT-4", "sanger_patient": "SP-4", "catalog_group": "G-9"},
                  "E": {"depmap_patient": "PT-5", "sanger_patient": "SP-5", "catalog_group": None}}
        donors = xt.donor_components(models)
        self.assertEqual(donors["A"], donors["B"])
        self.assertEqual(donors["C"], donors["D"])
        self.assertEqual(len(set(donors.values())), 3)
        self.assertEqual(donors["E"], "donor:PT-5")


class CohortTest(unittest.TestCase):
    def build(self):
        u = Universe()
        u.add("SIDM-DEV", "ACH-DEV", "PT-DEV", "SP-DEV", group="G-DEV")
        for i in range(1, 5):
            u.add(f"SIDM-{i}", f"ACH-{i}", f"PT-{i}", f"SP-{i}", group=f"G-{i}" if i == 1 else None,
                  lineage="Lung" if i < 4 else "Skin")
        u.add("SIDM-5", "ACH-5", "PT-5", "SP-4")                      # same Sanger patient as SIDM-4
        u.add("SIDM-NOEXPR", "ACH-NOEXPR", "PT-N", "SP-N", expression=False)
        u.add("SIDM-NOACH", None)
        models = ["SIDM-DEV", "SIDM-1", "SIDM-2", "SIDM-3", "SIDM-4", "SIDM-5", "SIDM-NOEXPR", "SIDM-NOACH"]
        experiments, plate_table = {}, {}
        for k, model in enumerate(models):
            plate_table[f"P{k}"] = {"model": model, "negative_control": 12, "blank": 12, "problem": None,
                                    "cosmic": ["1"], "cell_line": ["line"]}
            for conc in ("10", "0.01", "2.5"):                        # 2.5 uM was never tested in PRISM
                experiments[(model, "1", conc, "Glo", "4")] = {"n_plates": 1, "n_wells": 2, "drugsets": [],
                                                               "projects": [], "plates": [f"P{k}"]}
        identity = [{"gdsc_drug_id": "1", "identity": "verified", "prism_broad_id": "BRD-A", "reason": "structure"},
                    {"gdsc_drug_id": "2", "identity": "unknown", "prism_broad_id": "BRD-B",
                     "reason": "stereochemistry_or_isotope_layer_differs"}]
        rows, detail = xt.build_cohort(identity, experiments, plate_table, {"BRD-A": {0: 10.0, 5: 0.0098}},
                                       {"BRD-A": {"Lung"}}, {"1": gdsc_drug("Drug A")}, u.cmp, u.depmap, u.catalog,
                                       u.expression, u.dev({"G-DEV"}), {"G-1": "frozen_holdout"})
        return rows, detail, identity, experiments

    def test_rows_need_a_verified_drug_a_tested_dose_and_an_unseen_donor(self):
        rows, detail, _identity, _experiments = self.build()
        self.assertEqual(len(rows), 10)
        self.assertEqual({r["sanger_model_id"] for r in rows}, {f"SIDM-{i}" for i in range(1, 6)})
        self.assertEqual({(r["gdsc_conc_uM"], r["dose_code"], r["prism_tested_conc_uM"]) for r in rows},
                         {("10.0", 0, "10.0"), ("0.01", 5, "0.0098")})
        self.assertEqual({r["exposure_h"] for r in rows}, {96})
        self.assertEqual(detail["dose_tally"], {"experiments_off_grid": 8})
        self.assertEqual(detail["experiments_on_models_not_eligible"],
                         {"refit_donor:cell+catalog_group+depmap_patient+sanger_patient+sanger_model": 2,
                          "no_pretreatment_expression_in_depmap_24q4": 2,
                          "unknown:no_depmap_id_in_cell_model_passports": 2})
        by_model = {r["sanger_model_id"]: r for r in rows}
        self.assertEqual(by_model["SIDM-4"]["donor_group"], by_model["SIDM-5"]["donor_group"])
        self.assertEqual(by_model["SIDM-1"]["prism_role_of_donor"], "frozen_holdout")
        self.assertEqual(by_model["SIDM-2"]["prism_role_of_donor"], "not_in_prism_split")
        self.assertEqual(by_model["SIDM-4"]["lineage_seen_by_tissue_model"], "no")
        self.assertEqual(len({r["row_id"] for r in rows}), len(rows))

    def test_counts_are_per_drug_and_dose_with_unique_donors(self):
        rows, detail, identity, experiments = self.build()
        with mock.patch.object(xt, "MIN_GROUP_CELLS", 5), mock.patch.object(xt, "MIN_GROUP_DONORS", 4):
            summary, per_group, kept = xt.cohort_counts(rows, detail, identity, experiments, 2, 8)
            self.assertEqual([(g["gdsc_conc_uM"], g["eligible_cell_models"], g["eligible_donor_groups"],
                               g["meets_minimum"]) for g in per_group], [("10.0", 5, 4, True), ("0.01", 5, 4, True)])
            self.assertEqual(summary["cohort"]["unique_donor_groups"], 4)
            self.assertEqual(summary["cohort"]["cell_models"], 5)
            self.assertEqual(summary["cohort"]["donor_groups_by_prism_role"],
                             {"frozen_holdout": 1, "not_in_prism_split": 3})
            self.assertEqual(summary["compound_identity"],
                             {"verified": 1, "unknown:stereochemistry_or_isotope_layer_differs": 1})
            self.assertEqual(len(kept), 10)
        with mock.patch.object(xt, "MIN_GROUP_CELLS", 5), mock.patch.object(xt, "MIN_GROUP_DONORS", 5):
            summary, per_group, kept = xt.cohort_counts(rows, detail, identity, experiments, 2, 8)
            self.assertEqual((len(kept), summary["cohort"]["drug_dose_groups"]), (0, 0))   # five cells, four donors


class LabelTest(unittest.TestCase):
    def setUp(self):
        self.plan = xt.load_plan()[0]

    def labels(self, lines, rows, floors=(-5,)):
        with tempfile.TemporaryDirectory() as d:
            return xt.build_labels(write_raw(Path(d) / "raw.csv", lines), rows, self.plan, list(floors))

    def test_plate_normalization_replicates_and_floor(self):
        rows = [cohort_row(1, 10, "M1"), cohort_row(1, 10, "M2"), cohort_row(1, 10, "M3")]
        lines = plate("P1", "M1", [("1", "10", 550.0), ("1", "10", 325.0), ("1", "10", 1000.0),
                                   ("2", "10", 100.0), ("1", "5", 100.0)])          # another drug, another dose
        lines += plate("P2", "M1", [("1", "10", 212.5)])
        lines += plate("P3", "M2", [("1", "10", 100.0), ("1", "10", 50.0), ("1", "10", 1900.0)])
        lines += plate("P4", "M3", [("1", "10", 2800.0)], negative=(3000.0,) * 10, blank=(1000.0,) * 10)
        lines += plate("P5", "M7", [("1", "10", 1.0)])                               # a model outside the cohort
        labels, report = self.labels(lines, rows)
        primary = labels[-10]
        self.assertEqual(set(primary), {r["row_id"] for r in rows})
        # P1: 0.5, 0.25 and 1.0 of control -> median of -1, -2, 0 is -1; P2: 0.125 -> -3; across plates -> -2
        self.assertAlmostEqual(primary[rows[0]["row_id"]], -2.0, places=12)
        # P3: zero and below zero are floored at 2^-10, one well at twice the control is kept
        self.assertAlmostEqual(primary[rows[1]["row_id"]], -10.0, places=12)
        self.assertAlmostEqual(labels[-5][rows[1]["row_id"]], -5.0, places=12)
        self.assertAlmostEqual(primary[rows[2]["row_id"]], math.log2(0.9), places=12)
        self.assertEqual(labels[-5][rows[0]["row_id"]], primary[rows[0]["row_id"]])
        self.assertEqual((report["wells_nonpositive"], report["wells_floored_at_primary_floor"],
                          report["wells_above_one"]), (2, 2, 1))
        self.assertEqual(report["plates_per_row"], {1: 2, 2: 1})
        self.assertEqual(report["tally"]["drug_wells_used"], 8)
        self.assertEqual(report["rows_without_a_usable_well"], 0)

    def test_plates_without_usable_controls_are_excluded(self):
        rows = [cohort_row(1, 10, f"M{i}") for i in range(1, 7)]
        lines = plate("P1", "M1", [("1", "10", 550.0)], negative=(1000.0,) * 9)                 # nine NC-1 wells
        lines += plate("P2", "M2", [("1", "10", 550.0)], blank=(100.0,) * 9 + ("NA",))          # nine readable blanks
        lines += plate("P3", "M3", [("1", "10", 550.0)], negative=(100.0,) * 10, blank=(100.0,) * 10)
        lines += plate("P4", "M4", [("1", "10", 550.0)]) + [raw_line("P4", "M4", 99, "B", assay="Other")]
        lines += plate("P5", "M5", [("1", "10", 550.0)], negative=(1000.0,) * 10 + ("NA", "nan", "inf", ""))
        lines += plate("P6", "M6", [("1", "10", 550.0)])
        lines += [raw_line("P6", "M6", 1, "DMSO", "4000", "NA", 1000.0)]        # an NC-1 position with a second row
        labels, report = self.labels(lines, rows)
        self.assertEqual(set(labels[-10]), {rows[4]["row_id"]})
        self.assertAlmostEqual(labels[-10][rows[4]["row_id"]], -1.0, places=12)
        tally = report["tally"]
        self.assertEqual(tally["plates_excluded:too_few_control_wells"], 3)       # P1, P2 and P6
        self.assertEqual(tally["plates_excluded:negative_control_not_above_blank"], 1)
        self.assertEqual(tally["plates_excluded:inconsistent_plate_metadata"], 1)
        self.assertEqual(tally["control_wells_without_intensity"], 4)             # NA, nan and empty
        self.assertEqual(tally["control_wells_with_unreadable_intensity"], 1)     # inf
        self.assertEqual(report["rows_without_a_usable_well"], 5)

    def test_only_plain_numbers_are_readings(self):
        for text, value in (("550", 550.0), (" 5.5e2 ", 550.0), ("-3", -3.0), ("0", 0.0), (".5", 0.5), ("7.", 7.0)):
            self.assertEqual(xt._intensity(text), value, text)
        for text in (None, "", "NA", "nan", "inf", "-inf", '"550"', "0x10", "1_000", "1,5", "abc", "1e999"):
            self.assertIsNone(xt._intensity(text), text)
        self.assertEqual([xt._reading_problem(t) for t in (None, "", "NA", '"550"', "inf")],
                         ["without_intensity"] * 3 + ["with_unreadable_intensity"] * 2)
        rows = [cohort_row(1, 10, "M1")]
        lines = plate("P1", "M1", [("1", "10", '"550"'), ("1", "10", "1_000"), ("1", "10", 550.0)])
        labels, report = self.labels(lines, rows)
        self.assertAlmostEqual(labels[-10][rows[0]["row_id"]], -1.0, places=12)
        self.assertEqual(report["tally"]["drug_wells_with_unreadable_intensity"], 2)
        self.assertEqual(report["negative_control_to_blank_ratio"],
                         {"min": 10.0, "median": 10.0, "max": 10.0, "plates": 1})
        lines = plate("P2", "M1", [("1", "10", 550.0)], blank=(0.0,) * 10)       # a blank mean of zero
        report = self.labels(lines, rows)[1]
        self.assertIsNone(report["negative_control_to_blank_ratio"])
        self.assertEqual(report["tally"]["plates_with_nonpositive_blank_mean"], 1)
        json.dumps(report, allow_nan=False)

    def test_duplicate_and_conflicting_wells_are_not_used(self):
        rows = [cohort_row(1, 10, "M1")]
        lines = plate("P1", "M1", [])
        lines += [raw_line("P1", "M1", 30, "L1-D1-S", "1", "10", 550.0),
                  raw_line("P1", "M1", 30, "DMSO", "4000", "NA", 550.0),         # back-fill, same reading: used
                  raw_line("P1", "M1", 31, "L1-D1-S", "1", "10", 325.0),
                  raw_line("P1", "M1", 31, "DMSO", "4000", "NA", "NA"),          # back-fill without a reading: used
                  raw_line("P1", "M1", 32, "L1-D1-S", "1", "10", 900.0),
                  raw_line("P1", "M1", 32, "DMSO", "4000", "NA", 400.0),         # two different readings: not used
                  raw_line("P1", "M1", 33, "L1-D1-S", "1", "10", 900.0),
                  raw_line("P1", "M1", 33, "L2-D1-S", "5", "1", 900.0),          # two library drugs: not used
                  raw_line("P1", "M1", 34, "L1-D1-S", "1", "10", 900.0),
                  raw_line("P1", "M1", 34, "L1-D1-S", "1", "10", 900.0),         # the same row twice: not used
                  raw_line("P1", "M1", 35, "R1-D1-S", "1", "10", 900.0),         # reference compound: not used
                  raw_line("P1", "M1", 36, "L1-D1-S", "1", "10", "NA"),          # no reading: dropped
                  raw_line("P1", "M1", 37, "NC-0", "NA", "NA", 5000.0),
                  raw_line("P1", "M1", 38, "PC1-D1-S", "1862", "10", 0.0),
                  raw_line("P1", "M1", 39, "UN-USED", "NA", "NA", 0.0)]
        labels, report = self.labels(lines, rows)
        # used wells: 0.5 and 0.25 of control -> median of -1 and -2
        self.assertAlmostEqual(labels[-10][rows[0]["row_id"]], -1.5, places=12)
        self.assertEqual(report["tally"]["drug_wells_used"], 2)
        self.assertEqual(report["tally"]["drug_wells_with_conflicting_backfill_intensity"], 1)
        self.assertEqual(report["tally"]["drug_wells_without_intensity"], 1)

    def test_synthetic_raw_file_gives_back_its_invented_outcomes(self):
        rows = [cohort_row(d, c, f"M{m}", broad=f"BRD-{d}") for d in (1, 2) for c in (10, 0.01) for m in range(4)]
        truth = {r["row_id"]: -0.5 * (i % 7) for i, r in enumerate(rows)}
        truth[rows[0]["row_id"]] = -14.0                                       # below the floor
        with tempfile.TemporaryDirectory() as d:
            raw = xt.write_synthetic_raw(Path(d) / "raw.csv.zip", rows, truth, seed=2, noise=0.001)
            labels, report = xt.build_labels(raw, rows, self.plan, [-5])
        self.assertEqual(set(labels[-10]), set(truth))
        for row_id, value in truth.items():
            self.assertAlmostEqual(labels[-10][row_id], max(value, -10.0), delta=0.02)
        self.assertEqual(report["tally"]["drug_wells_used"], 2 * len(rows))
        self.assertEqual(report["tally"]["drug_wells_without_intensity"], 4)    # one planted per plate


class ScoringTest(unittest.TestCase):
    def setUp(self):
        self.plan = xt.load_plan()[0]

    def test_metric_matches_a_hand_computation(self):
        rows = [cohort_row(1, 10, f"M{i}", broad="BRD-A") for i in range(3)]
        rows += [cohort_row(2, 10, f"M{i}", broad="BRD-B") for i in range(2)]
        rows += [cohort_row(2, 2.5, f"M{i}", broad="BRD-B", code=1) for i in range(2)]
        y = [0.0, -1.0, -2.0, 0.0, 2.0, 0.0, 4.0]
        e2 = [0.5, 0.0, -0.5, 0.0, 2.0, 7.0, 7.0]
        labels = {r["row_id"]: v for r, v in zip(rows, y)}
        predictions = [{"row_id": r["row_id"], "E0_dose_median": "3.0", "E1_tissue": "3.0", "E2_expression": repr(v),
                        "E3a_full_without_dose_expression": "3.0"} for r, v in zip(rows, e2)]
        scored = xt.Scored(rows, predictions, labels, 2, 2)
        out = xt._compare(scored, [("E2_expression", "E1_tissue")], n_boot=20, seed=1, per_compound=True)
        # compound A: deviations (1, 0, -1) against (0.5, 0, -0.5) -> 1/3; a constant prediction -> 2/3
        # compound B: group one exact (0); group two constant against (-2, 2) -> 2; compound mean 1 (constant: 1.5)
        self.assertAlmostEqual(out["cell_effect_mae"]["E2_expression"], (1 / 3 + 1.0) / 2, places=12)
        self.assertAlmostEqual(out["cell_effect_mae"]["E1_tissue"], (2 / 3 + 1.5) / 2, places=12)
        self.assertEqual((out["rows"], out["compounds"], out["groups"], out["donor_groups"]), (7, 2, 3, 3))
        difference = out["comparisons"]["E2_expression_minus_E1_tissue"]["difference"]
        self.assertAlmostEqual(difference, -(1 / 3 + 0.5) / 2, places=12)
        table = {t["prism_broad_id"]: t["difference"] for t in out["per_compound"]["rows"]}
        self.assertAlmostEqual(table["BRD-A"], -1 / 3, places=12)
        self.assertAlmostEqual(table["BRD-B"], -0.5, places=12)

    def test_rank_difference_uses_the_groups_where_both_models_have_one(self):
        rows = [cohort_row(1, 10, f"M{i}") for i in range(4)] + [cohort_row(1, 2.5, f"M{i}", code=1) for i in range(4)]
        y = [1.0, 2.0, 3.0, 4.0, 1.0, 2.0, 3.0, 4.0]
        e1 = [1.0, 2.0, 3.0, 4.0, 5.0, 5.0, 5.0, 5.0]           # no cell effect in the second group
        e2 = [1.0, 2.0, 3.0, 4.0, 4.0, 3.0, 2.0, 1.0]           # right in the first group, reversed in the second
        labels = {r["row_id"]: v for r, v in zip(rows, y)}
        predictions = [{"row_id": r["row_id"], "E0_dose_median": "0.0", "E1_tissue": repr(a), "E2_expression": repr(b),
                        "E3a_full_without_dose_expression": repr(b)} for r, a, b in zip(rows, e1, e2)]
        scored = xt.Scored(rows, predictions, labels, 2, 2)
        rank = xt._rank_metric(scored)
        self.assertEqual(rank["per_model"], [None, 1.0, 0.0, 0.0])
        self.assertEqual(rank["groups"], [0, 1, 2, 2])
        self.assertEqual((rank["paired_difference"], rank["paired_groups"]), (0.0, 1))   # not 0.0 - 1.0
        out = xt._compare(scored, [("E2_expression", "E1_tissue")], n_boot=20, seed=1, rank=True)
        pair = out["within_group_spearman"]["E2_expression_minus_E1_tissue"]
        self.assertEqual((pair["difference"], pair["groups"]), (0.0, 1))
        self.assertEqual(out["within_group_spearman"]["groups_with_a_defined_value"]["E1_tissue"], 1)

    def test_groups_separate_exposure_and_assay(self):
        rows = [cohort_row(1, 10, f"M{i}") for i in range(4)]
        for row in rows[2:]:
            row["duration_days"] = "3"
        labels = {r["row_id"]: float(i) for i, r in enumerate(rows)}
        predictions = [{"row_id": r["row_id"], **{eq: "0.0" for eq in xt.EQUATIONS}} for r in rows]
        self.assertEqual(len(xt.Scored(rows, predictions, labels, 2, 2).group_keys), 2)
        self.assertEqual(xt.Scored(rows, predictions, labels, 3, 3).n, 0)

    def test_rank_correlation_handles_ties_and_constant_predictions(self):
        self.assertEqual(xt._average_ranks(np.array([5.0, 5.0, 9.0])).tolist(), [1.5, 1.5, 3.0])
        self.assertAlmostEqual(xt._spearman(np.array([1.0, 2.0, 3.0]), np.array([10.0, 20.0, 30.0])), 1.0)
        self.assertAlmostEqual(xt._spearman(np.array([1.0, 2.0, 3.0]), np.array([3.0, 2.0, 1.0])), -1.0)
        self.assertIsNone(xt._spearman(np.array([1.0, 2.0, 3.0]), np.array([4.0, 4.0, 4.0])))
        self.assertIsNone(xt._spearman(np.array([1.0, 2.0]), np.array([1.0, 2.0])))

    def test_a_planted_signal_is_found(self):
        rows, predictions, labels = synthetic_study()
        result = xt.score_cohort(rows, predictions, {-10: labels, -5: labels}, self.plan, n_boot=60)
        self.assertEqual(result["verdict"], "E2 improves on E1")
        primary = result["primary"]
        self.assertEqual((primary["rows"], primary["compounds"], primary["donor_groups"]), (8800, 40, 220))
        interval = primary["comparisons"]["E2_expression_minus_E1_tissue"]["interval_95"]
        self.assertLess(interval[1], 0)
        self.assertLess(primary["cell_effect_mae"]["E2_expression"],
                        primary["cell_effect_mae"]["E3a_full_without_dose_expression"])
        rank = primary["within_group_spearman"]
        self.assertIsNone(rank["E0_dose_median"])                                    # constant within a group
        self.assertEqual(rank["groups_with_a_defined_value"],
                         {"E0_dose_median": 0, "E1_tissue": 40, "E2_expression": 40,
                          "E3a_full_without_dose_expression": 40})
        self.assertGreater(rank["E2_expression"], 0.5)
        self.assertEqual(rank["E2_expression_minus_E1_tissue"]["groups"], 40)
        self.assertAlmostEqual(rank["E2_expression_minus_E1_tissue"]["difference"],
                               rank["E2_expression"] - rank["E1_tissue"], places=12)
        self.assertGreater(rank["E2_expression_minus_E1_tissue"]["interval_95"][0], 0)
        self.assertEqual(set(primary["comparisons"]),
                         {"E2_expression_minus_E1_tissue", "E2_expression_minus_E0_dose_median",
                          "E1_tissue_minus_E0_dose_median", "E3a_full_without_dose_expression_minus_E1_tissue",
                          "E3a_full_without_dose_expression_minus_E0_dose_median",
                          "E2_expression_minus_E3a_full_without_dose_expression"})
        self.assertEqual(result["subsets"]["donors_in_prism_frozen_holdout"]["donor_groups"], 55)
        self.assertEqual(result["subsets"]["donors_outside_prism_split"]["donor_groups"], 165)
        self.assertEqual(result["subsets"]["dose_code_0"]["rows"], 8800)
        self.assertIsNone(result["subsets"]["other_dose_codes"])                     # one dose per compound here
        self.assertEqual(result["sensitivity"]["floor_log2_-5"]["rows"], 8800)
        self.assertEqual(primary["per_compound"]["point_below_zero"], 40)

    def test_noise_is_not_an_improvement(self):
        rows, predictions, labels = synthetic_study(signal=False, seed=4)
        result = xt.score_cohort(rows, predictions, {-10: labels}, self.plan, n_boot=60)
        # predicted effects that are not there cost absolute error: the plan reads this as 'worse', not as a tie
        self.assertEqual(result["verdict"], "E2 is worse than E1")
        rank = result["primary"]["within_group_spearman"]["E2_expression_minus_E1_tissue"]["interval_95"]
        self.assertTrue(rank[0] < 0 < rank[1])

    def test_too_little_evidence_is_reported_whatever_the_interval(self):
        rows, predictions, labels = synthetic_study(n_compounds=29, n_cells=220, seed=5)
        result = xt.score_cohort(rows, predictions, {-10: labels}, self.plan, n_boot=30)
        self.assertEqual(result["verdict"], "insufficient evidence")
        self.assertIn("29 compounds", result["verdict_reasons"][0])
        rows, predictions, labels = synthetic_study(n_compounds=30, n_cells=199, seed=6)
        result = xt.score_cohort(rows, predictions, {-10: labels}, self.plan, n_boot=30)
        self.assertEqual(result["verdict"], "insufficient evidence")
        self.assertIn("199 donor groups", result["verdict_reasons"][0])
        rows, predictions, labels = synthetic_study(n_compounds=30, n_cells=260, seed=7)
        kept = {r["row_id"]: labels[r["row_id"]] for r in rows if int(r["sanger_model_id"][1:]) < 205}
        result = xt.score_cohort(rows, predictions, {-10: kept}, self.plan, n_boot=30)
        self.assertEqual(result["verdict"], "insufficient evidence")              # 205 of 260 cells: 79% of rows
        self.assertIn("6150 of 7800 cohort rows", result["verdict_reasons"][0])
        self.assertEqual(xt.score_cohort(rows, predictions, {-10: {}}, self.plan, n_boot=5)["verdict"],
                         "insufficient evidence")

    def test_every_model_is_scored_on_the_same_rows_and_small_groups_are_dropped(self):
        rows, predictions, labels = synthetic_study(n_compounds=3, n_cells=12, seed=8, concentrations=(10.0, 2.5))
        for row in rows:                                   # compound 2 keeps nine labelled cells at its second dose
            if row["prism_broad_id"] == "BRD-001" and row["dose_code"] == "1" and row["sanger_model_id"] in (
                    "M0", "M1", "M2"):
                del labels[row["row_id"]]
        result = xt.score_cohort(rows, predictions[:-1], {-10: labels}, self.plan, n_boot=10)
        self.assertEqual(result["groups_below_scoring_minimum"], 1)
        self.assertEqual(result["primary"]["groups"], 5)
        self.assertEqual(result["primary"]["rows"], 59)     # 72 rows, 12 in the dropped group, 1 without predictions
        shared = xt.Scored(rows, predictions[:-1], labels, 10, 10)
        self.assertTrue(all(p.size == shared.n == 59 for p in shared.preds))
        both = xt.Scored(rows, predictions, labels, 10, 10)
        both.donor_labels[0] = both.donor_labels[1]         # two cells of one donor: nine donors in that group
        self.assertEqual(xt.Scored([dict(r, donor_group="donor:M1") if r["sanger_model_id"] == "M0" else r
                                    for r in rows], predictions, labels, 10, 12).n, 0)

    def test_verdict_rule(self):
        def primary(interval, compounds=40, donors=300, rows=900):
            return {"compounds": compounds, "donor_groups": donors, "rows": rows,
                    "comparisons": {"E2_expression_minus_E1_tissue": {"interval_95": interval}}}
        self.assertEqual(xt.verdict_of(primary([-0.2, -0.1]), 1000, self.plan)[0], "E2 improves on E1")
        self.assertEqual(xt.verdict_of(primary([0.1, 0.2]), 1000, self.plan)[0], "E2 is worse than E1")
        self.assertEqual(xt.verdict_of(primary([-0.1, 0.1]), 1000, self.plan)[0], "improvement not demonstrated")
        self.assertEqual(xt.verdict_of(primary([-0.1, 0.0]), 1000, self.plan)[0], "improvement not demonstrated")
        self.assertEqual(xt.verdict_of(primary([-0.2, -0.1], compounds=29), 1000, self.plan)[0],
                         "insufficient evidence")
        self.assertEqual(xt.verdict_of(primary([-0.2, -0.1], donors=199), 1000, self.plan)[0],
                         "insufficient evidence")
        self.assertEqual(xt.verdict_of(primary([-0.2, -0.1], rows=799), 1000, self.plan)[0], "insufficient evidence")
        self.assertEqual(xt.verdict_of(primary([-0.2, -0.1], rows=800), 1000, self.plan)[0], "E2 improves on E1")
        self.assertEqual(xt.verdict_of(primary(None), 1000, self.plan)[0], "insufficient evidence")
        self.assertEqual(xt.verdict_of(None, 1000, self.plan)[0], "insufficient evidence")


class OneTimeScoringTest(unittest.TestCase):
    """The guard around the only step that reads outcomes, on SYNTHETIC files."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = Path(self.tmp.name)
        rows, predictions, _labels = synthetic_study(n_compounds=3, n_cells=12, seed=9)
        truth = xt.synthetic_truth(rows, predictions, "E2_expression", seed=1)
        self.paths = {"plan_path": d / "plan.json", "cohort_path": d / "cohort.csv.gz",
                      "predictions_path": d / "predictions.csv.gz", "raw_path": d / "raw.csv",
                      "receipt_path": d / "receipt.json", "registry_path": d / "registry.json",
                      "result_path": d / "out" / "result.json"}
        self.paths["plan_path"].write_bytes(xt.PLAN_PATH.read_bytes())
        xt.write_table(rows, xt.COHORT_FIELDS, self.paths["cohort_path"])
        xt.write_table(predictions, xt.PREDICTION_FIELDS, self.paths["predictions_path"])
        xt.write_synthetic_raw(self.paths["raw_path"], rows, truth, seed=3)
        registry = {"format": si.REGISTRY_FORMAT, "releases": {}}
        si.register_release(registry, si.finalize_manifest({
            "format": si.STUDY_MANIFEST_FORMAT, "study": "GDSC2", "release": "8.5", "manifest_version": 1,
            "role": "reserved_confirmation", "files": [], "outcomes_read": False,
            "endpoints": [{"kind": "viability", "name": "v", "unit": "log2", "timing": "post_treatment"}]}), when="t0")
        si.save_registry(registry, self.paths["registry_path"])
        self.write_receipt()

    def tearDown(self):
        self.tmp.cleanup()

    def write_receipt(self, **changes):
        p = self.paths
        body = {"format": xt.RECEIPT_FORMAT, "experiment_id": "SYNTHETIC",
                "plan": {"sha256": xt.sha256_file(p["plan_path"])},
                "cohort": {"sha256": xt.sha256_file(p["cohort_path"])},
                "predictions": {"sha256": xt.sha256_file(p["predictions_path"])},
                "sources": {"gdsc2_raw": {"sha256": xt.sha256_file(p["raw_path"])}},
                "checkpoints": {}, "code": {name: xt.sha256_file(ROOT / name) for name in xt.CODE_FILES}}
        body.update(changes)
        body["receipt_sha256"] = xt.canonical_sha256(body)
        p["receipt_path"].write_text(json.dumps(body), encoding="utf-8")
        return body

    def score(self, confirm=xt.OPEN_PHRASE, **kw):
        return xt.run_score(confirm, n_boot=10, synthetic=True, log=lambda *_: None, **self.paths, **kw)

    def role(self):
        return si.load_registry(self.paths["registry_path"])["releases"]["GDSC2@8.5"]["role"]

    def refused(self, **kw):
        with mock.patch.object(xt, "iter_plates", side_effect=AssertionError("outcomes were read")):
            with self.assertRaises(SystemExit) as caught:
                self.score(**kw)
        self.assertEqual(self.role(), "reserved_confirmation")
        self.assertFalse(self.paths["result_path"].exists())
        return str(caught.exception)

    def test_nothing_is_read_without_the_exact_phrase(self):
        self.assertIn(xt.OPEN_PHRASE, self.refused(confirm=""))
        self.refused(confirm="yes")

    def test_a_missing_raw_file_is_refused_before_the_opening(self):
        self.paths["raw_path"] = None
        self.assertIn("no raw file was given", self.refused())
        self.paths["raw_path"] = Path(self.tmp.name) / "absent.csv"
        self.assertIn("GDSC2 raw data file is missing", self.refused())

    def test_changed_files_are_refused_before_any_read(self):
        original = self.paths["predictions_path"].read_bytes()
        rows = xt.read_table(self.paths["predictions_path"])
        rows[0]["E2_expression"] = "0.0"
        xt.write_table(rows, xt.PREDICTION_FIELDS, self.paths["predictions_path"])
        self.assertIn("predictions differs from the receipt", self.refused())
        self.paths["predictions_path"].write_bytes(original)
        plan = json.loads(self.paths["plan_path"].read_text(encoding="utf-8"))
        plan["scoring"]["uncertainty"]["seed"] = 7
        self.paths["plan_path"].write_text(json.dumps(plan), encoding="utf-8")
        self.assertIn("plan differs from the receipt", self.refused())
        self.paths["plan_path"].write_bytes(xt.PLAN_PATH.read_bytes())
        with open(self.paths["raw_path"], "a", encoding="utf-8") as handle:
            handle.write("\n")
        self.assertIn("GDSC2 raw data differs from the receipt", self.refused())

    def test_an_edited_receipt_is_refused(self):
        receipt = json.loads(self.paths["receipt_path"].read_text(encoding="utf-8"))
        receipt["predictions"]["sha256"] = "0" * 64
        self.paths["receipt_path"].write_text(json.dumps(receipt), encoding="utf-8")
        self.assertIn("receipt does not match its own SHA-256", self.refused())

    def test_changed_code_needs_a_stated_reason(self):
        code = {name: xt.sha256_file(ROOT / name) for name in xt.CODE_FILES}
        code["src/external_test.py"] = "0" * 64
        self.write_receipt(code=code)
        self.assertIn("code differs from the receipt (src/external_test.py)", self.refused())
        result = self.score(code_deviation="SYNTHETIC reason")
        self.assertEqual(result["code_changed_since_receipt"], ["src/external_test.py"])
        self.assertEqual(result["code_deviation"], "SYNTHETIC reason")

    def test_a_release_used_for_development_cannot_be_scored(self):
        registry = si.load_registry(self.paths["registry_path"])
        si.record_use(registry, "GDSC2", "8.5", "tuning")
        si.save_registry(registry, self.paths["registry_path"])
        with mock.patch.object(xt, "iter_plates", side_effect=AssertionError("outcomes were read")):
            with self.assertRaises(SystemExit) as caught:
                self.score()
        self.assertIn("is development, not reserved_confirmation", str(caught.exception))

    def test_outcomes_open_once_for_the_receipt(self):
        receipt = json.loads(self.paths["receipt_path"].read_text(encoding="utf-8"))
        result = self.score(labels_path=Path(self.tmp.name) / "labels.csv.gz")
        self.assertEqual(self.role(), "confirmation_opened")
        event = si.load_registry(self.paths["registry_path"])["releases"]["GDSC2@8.5"]["events"][-1]
        self.assertEqual((event["event"], event["checkpoint_sha256"]), ("confirmation", receipt["receipt_sha256"]))
        self.assertEqual(event["utc"], result["outcomes_opened_utc"])
        saved = json.loads(self.paths["result_path"].read_text(encoding="utf-8"))
        self.assertEqual(saved["receipt_sha256"], receipt["receipt_sha256"])
        self.assertTrue(saved["synthetic"])
        self.assertEqual(saved["verdict"], "insufficient evidence")              # three compounds, twelve donors
        self.assertEqual(saved["primary"]["rows"], 36)
        self.assertLess(saved["primary"]["comparisons"]["E2_expression_minus_E1_tissue"]["difference"], 0)
        self.assertEqual(len(xt.read_table(Path(self.tmp.name) / "labels.csv.gz")), 36)
        json.loads(self.paths["result_path"].read_text(encoding="utf-8"),
                   parse_constant=lambda text: self.fail(f"{text} in the result"))

        def again():
            with mock.patch.object(xt, "iter_plates", side_effect=AssertionError("outcomes were read")):
                with self.assertRaises(SystemExit) as caught:
                    self.score()
            return str(caught.exception)
        self.assertIn("a result already exists", again())
        kept = self.paths["result_path"].read_bytes()
        self.paths["result_path"].unlink()
        self.assertIn("already happened", again())                               # the registry alone refuses
        self.paths["result_path"].write_bytes(kept)
        registry = si.load_registry(self.paths["registry_path"])                # the registry file put back
        registry["releases"]["GDSC2@8.5"].update(role="reserved_confirmation")
        si.save_registry(registry, self.paths["registry_path"])
        self.assertIn("a result already exists", again())                        # the result alone refuses
        self.assertEqual(self.paths["result_path"].read_bytes(), kept)

    def test_an_interrupted_run_still_counts_as_the_opening(self):
        labels_path = Path(self.tmp.name) / "local" / "labels.csv.gz"
        with mock.patch.object(xt, "build_labels", side_effect=RuntimeError("stopped")):
            with self.assertRaises(RuntimeError):
                self.score(labels_path=labels_path)
        self.assertEqual(self.role(), "confirmation_opened")                      # recorded before the first read
        with self.assertRaises(SystemExit):
            self.score(labels_path=labels_path)
        with self.assertRaises(SystemExit) as caught:                             # no labels were saved: no second read
            self.score(labels_path=labels_path, resume=True)
        self.assertIn("not read a second time", str(caught.exception))

    def test_a_run_that_stops_after_its_labels_is_finished_without_a_second_read(self):
        labels_path = Path(self.tmp.name) / "local" / "labels.csv.gz"
        with self.assertRaises(SystemExit) as caught:                             # nothing to finish yet
            self.score(labels_path=labels_path, resume=True)
        self.assertIn("no opened run for this receipt", str(caught.exception))
        self.assertEqual(self.role(), "reserved_confirmation")
        with mock.patch.object(xt, "score_cohort", side_effect=MemoryError("stopped")):
            with self.assertRaises(MemoryError):
                self.score(labels_path=labels_path)
        self.assertEqual(self.role(), "confirmation_opened")
        self.assertFalse(self.paths["result_path"].exists())
        saved, report = xt.load_labels(labels_path)
        self.assertEqual((sorted(saved), len(saved[-10]), report["rows_with_a_label"]), ([-10, -5], 36, 36))
        self.paths["raw_path"].unlink()                                           # the raw file is not needed again
        with mock.patch.object(xt, "iter_plates", side_effect=AssertionError("outcomes were read")):
            result = self.score(labels_path=labels_path, resume=True)
        self.assertTrue(result["finished_from_saved_labels"])
        self.assertEqual(result["primary"]["rows"], 36)
        event = si.load_registry(self.paths["registry_path"])["releases"]["GDSC2@8.5"]["events"][-1]
        self.assertEqual(result["outcomes_opened_utc"], event["utc"])
        plan = xt.load_plan(self.paths["plan_path"])[0]
        direct = xt.score_cohort(xt.read_table(self.paths["cohort_path"]),
                                 xt.read_table(self.paths["predictions_path"]), saved, plan, n_boot=10)
        self.assertEqual(result["primary"]["comparisons"], direct["primary"]["comparisons"])

    def test_saved_labels_finish_only_the_run_of_their_own_receipt(self):
        labels_path = Path(self.tmp.name) / "local" / "labels.csv.gz"
        with mock.patch.object(xt, "score_cohort", side_effect=MemoryError("stopped")):
            with self.assertRaises(MemoryError):
                self.score(labels_path=labels_path)
        self.write_receipt(experiment_id="ANOTHER SYNTHETIC RECEIPT")
        with self.assertRaises(SystemExit) as caught:
            self.score(labels_path=labels_path, resume=True)
        self.assertIn("no opened run for this receipt", str(caught.exception))
        self.assertFalse(self.paths["result_path"].exists())


class FrozenFilesTest(unittest.TestCase):
    """The label-free files committed with the experiment agree with each other."""

    def test_plan_matches_the_code(self):
        plan, _digest = xt.load_plan()
        self.assertEqual(plan["scoring"]["primary_comparison"], ["E2_expression", "E1_tissue"])
        self.assertEqual(plan["scoring"]["uncertainty"]["draws"], 1000)
        self.assertEqual(plan["labels"]["floor_log2"], -10)
        with tempfile.TemporaryDirectory() as d:
            for change in (lambda p: p["labels"].update(min_control_wells=3),
                           lambda p: p["cohort"]["group_minimum"].update(cell_models=5),
                           lambda p: p["scoring"].update(primary_comparison=["E2_expression", "E0_dose_median"]),
                           lambda p: p.update(format="other")):
                other = json.loads(xt.PLAN_PATH.read_text(encoding="utf-8"))
                change(other)
                (Path(d) / "plan.json").write_text(json.dumps(other), encoding="utf-8")
                with self.assertRaises(ValueError):
                    xt.load_plan(Path(d) / "plan.json")

    def test_cohort_tables_agree_with_the_counts(self):
        counts = json.loads(xt.COUNTS_JSON.read_text(encoding="utf-8"))
        cohort = xt.read_table(xt.COHORT_CSV)
        identity = xt.read_identity(xt.IDENTITY_CSV)
        groups = xt.read_table(xt.GROUPS_CSV)
        models = {r["sanger_model_id"]: r for r in xt.read_table(xt.MODEL_CSV)}
        for path in (xt.COHORT_CSV, xt.IDENTITY_CSV, xt.GROUPS_CSV, xt.MODEL_CSV):
            self.assertEqual(xt.sha256_file(path), counts["files"][path.name], path.name)
        self.assertEqual(len(cohort), counts["cohort"]["rows"])
        self.assertEqual(len({r["row_id"] for r in cohort}), len(cohort))
        self.assertEqual(len({(r["gdsc_drug_id"], r["gdsc_conc_uM"], r["sanger_model_id"], r["assay"],
                               r["duration_days"]) for r in cohort}), len(cohort))
        self.assertEqual(len({r["donor_group"] for r in cohort}), counts["cohort"]["unique_donor_groups"])
        self.assertEqual({(r["assay"], r["duration_days"], r["exposure_h"]) for r in cohort}, {("Glo", "4", "96")})
        self.assertTrue(all(1.0 <= float(r["dose_fold_difference"]) <= 1.10 for r in cohort))
        pairs = xt.verified_pairs(identity)
        self.assertEqual(len(pairs), counts["verified_gdsc_drug_ids"])
        verified = {r["gdsc_drug_id"]: r for r in identity if r["identity"] == "verified"}
        self.assertTrue(all(r["structure_match"] == "full_inchikey" and r["gdsc_parent_inchikey"] ==
                            r["prism_parent_inchikey"] != "" for r in verified.values()))
        self.assertTrue(all(pairs[r["gdsc_drug_id"]] == r["prism_broad_id"] for r in cohort))
        self.assertTrue(all(models[r["sanger_model_id"]]["status"] == "eligible" and
                            models[r["sanger_model_id"]]["depmap_id"] == r["depmap_id"] for r in cohort))
        per_group = {}
        for row in cohort:
            entry = per_group.setdefault((row["gdsc_drug_id"], row["gdsc_conc_uM"]), (set(), set()))
            entry[0].add(row["sanger_model_id"])
            entry[1].add(row["donor_group"])
        self.assertEqual(len(per_group), counts["cohort"]["drug_dose_groups"])
        self.assertTrue(all(len(cells) >= 10 and len(donors) >= 10 for cells, donors in per_group.values()))
        listed = {(g["gdsc_drug_id"], g["gdsc_conc_uM"]): g for g in groups}
        for key, (cells, donors) in per_group.items():
            self.assertEqual((int(listed[key]["eligible_cell_models"]), int(listed[key]["eligible_donor_groups"])),
                             (len(cells), len(donors)))


class ReceiptTest(unittest.TestCase):
    """The committed receipt freezes the committed plan, cohort, predictions and code."""

    def setUp(self):
        self.receipt, self.problems, self.code_changes = xt.verify_receipt(raw_path=None)
        self.registry = si.load_registry(xt.REGISTRY_COMMITTED)

    def test_receipt_matches_the_committed_plan_cohort_and_predictions(self):
        self.assertEqual(self.problems, [])
        self.assertEqual(self.receipt["experiment_id"], xt.EXPERIMENT_ID)
        self.assertIn(xt.OPEN_PHRASE, self.receipt["scoring_command"])
        counts = json.loads(xt.COUNTS_JSON.read_text(encoding="utf-8"))
        for name, digest in self.receipt["evidence"].items():
            self.assertEqual(xt.sha256_file(xt.EXP_DIR / name), digest, name)
        self.assertEqual(self.receipt["cohort"]["rows"], counts["cohort"]["rows"])
        self.assertEqual(self.receipt["cohort"]["unique_donor_groups"], counts["cohort"]["unique_donor_groups"])

    def test_code_is_unchanged_while_the_outcomes_are_unopened(self):
        if self.registry["releases"]["GDSC2@8.5"]["role"] != "reserved_confirmation":
            self.skipTest("GDSC2 8.5 has been opened; the result records the code it was scored with")
        self.assertEqual(self.code_changes, [], "these files differ from the prediction receipt: write a new receipt "
                         "before the outcomes are opened, or score with --code-deviation and the reason")

    def test_predictions_cover_the_cohort_once_for_all_four_models(self):
        cohort, predictions = xt.read_table(xt.COHORT_CSV), xt.read_table(xt.PREDICTIONS_CSV)
        self.assertEqual([r["row_id"] for r in cohort], [r["row_id"] for r in predictions])
        self.assertEqual(self.receipt["predictions"]["rows"], len(predictions))
        groups = {}
        for row in predictions:
            values = [float(row[eq]) for eq in xt.EQUATIONS]
            self.assertTrue(all(math.isfinite(v) for v in values), row["row_id"])
            groups.setdefault((row["gdsc_drug_id"], row["gdsc_conc_uM"]), set()).add(row["E0_dose_median"])
        self.assertTrue(all(len(v) == 1 for v in groups.values()))       # the reference predicts no cell effect
        check = self.receipt["predictions"]["recomputed_from_the_checkpoints"]
        self.assertEqual(check["values"], 4 * len(predictions))
        self.assertLessEqual(check["max_abs_difference"], check["tolerance"])

    def test_four_checkpoints_share_one_development_fit(self):
        checkpoints = self.receipt["checkpoints"]
        self.assertEqual(set(checkpoints), set(xt.EQUATIONS))
        self.assertTrue(all(self.receipt["same_development_fit"].values()))
        for key in ("development_donor_groups_sha256", "split_manifest_sha256", "eligible_frame_npz_sha256",
                    "n_development_donor_groups", "n_compounds", "n_development_rows"):
            self.assertEqual(len({json.dumps(c[key]) for c in checkpoints.values()}), 1, key)
        self.assertEqual(checkpoints["E2_expression"]["n_development_donor_groups"], 329)
        self.assertTrue(all(c["fresh_process_check"]["passed"] for c in checkpoints.values()))
        self.assertIn("post hoc", checkpoints["E2_expression"]["selection"])
        self.assertEqual(len({c["arrays_sha256"] for c in checkpoints.values()}), 4)

    def test_receipt_was_written_with_the_outcomes_unopened(self):
        self.assertEqual(self.receipt["outcome_access"]["gdsc2_8.5_registry_role"], "reserved_confirmation")
        self.assertEqual(self.receipt["outcome_access"]["columns_never_read"],
                         {"raw": ["INTENSITY"], "fitted": ["LN_IC50", "AUC", "RMSE", "Z_SCORE"]})
        for key, listed in self.receipt["study_manifests"].items():
            self.assertIn(listed, self.registry["releases"][key]["manifests"], key)
        events = self.registry["releases"]["GDSC2@8.5"]["events"]
        opened = [e for e in events if e["event"] == "confirmation"]
        self.assertLessEqual(len(opened), 1)
        for event in opened:                                # once opened, only for this receipt, and after it
            self.assertEqual(event["checkpoint_sha256"], self.receipt["receipt_sha256"])
            self.assertGreater(event["utc"], self.receipt["created_utc"])


if __name__ == "__main__":
    unittest.main()
