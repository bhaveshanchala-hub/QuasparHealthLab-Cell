"""Synthetic checks for the local experiment workspace (src/workspace.py, workspace_intake.py, workspace.html).

Everything here is SYNTHETIC. The models are the workspace's own demonstration
checkpoint (random weights from a fixed seed, fitted to no data), built in a
temporary directory; the uploads are coded example files with made-up numbers.
No frozen checkpoint, no screening outcome and no network is used: the only
sockets opened are loopback connections to the server under test.

The checks show that each kind of upload is read as described, that a drug is
identified by structure equality alone, that nothing an upload does changes a
checkpoint, that the server binds to loopback and refuses other hosts, that
outcomes are refused until predictions are sealed in blinded mode, that scaled
E2 is never shown for a sample centred on itself, that measured values are
shown where predictions are withheld, and that the page's API, the command
line and ``equation_benchmark.predict_requests`` give the same numbers.
"""

import csv
import http.client
import io
import json
import math
import os
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import unittest
from contextlib import contextmanager
from pathlib import Path
from unittest import mock

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import equation_benchmark as eb  # noqa: E402
import external_test as xt  # noqa: E402
import known_drug_bundle as kb  # noqa: E402
import workspace as ws  # noqa: E402
import workspace_intake as wi  # noqa: E402

E0, E1, E2, SCALED = ws.E0, ws.E1, ws.E2, ws.SCALED
DRUG_A, DRUG_B = (c["id"] for c in ws.DEMO_COMPOUNDS)
SMILES_A = ws.DEMO_COMPOUNDS[0]["smiles"]
PLATE_HEADER = "plate,well,sample,compound,concentration,unit,exposure,control,replicate\n"
OUTCOME_HEADER = "plate,well,value,readout,unit\n"
SAMPLE_HEADER = "sample_code,sample_type,tissue,donor_code,expression_normalization\n"

TMP = None
WORK = None
MODELS = None
EXAMPLE = None
FILES_BEFORE = None


def setUpModule():
    global TMP, WORK, MODELS, EXAMPLE, FILES_BEFORE
    TMP = tempfile.TemporaryDirectory()
    WORK = Path(TMP.name) / "work"
    MODELS = ws.load_models("synthetic-demo", work_dir=WORK)
    EXAMPLE = Path(TMP.name) / "example"
    ws.write_example(MODELS, EXAMPLE)
    FILES_BEFORE = MODELS.files()


def tearDownModule():
    TMP.cleanup()


def read_rows(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def expression_text(samples, genes=None, value=None):
    """A log2-scale expression table around the demonstration model's own centre."""
    genes = list(genes or ws.DEMO_GENES)
    rng = np.random.default_rng(7)
    lines = ["sample_code," + ",".join(genes)]
    for sample in samples:
        row = [value(sample, g) if value else round(float(rng.uniform(2.0, 6.0)), 4) for g in genes]
        lines.append(sample + "," + ",".join(repr(v) for v in row))
    return "\n".join(lines) + "\n"


def samples_text(rows):
    return SAMPLE_HEADER + "".join(",".join(r) + "\n" for r in rows)


def plate_text(rows):
    return PLATE_HEADER + "".join(",".join(r) + "\n" for r in rows)


class Case(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp(dir=TMP.name))

    def write(self, name, text):
        path = self.dir / name
        path.write_text(text, encoding="utf-8")
        return path

    def session(self, blinded=True):
        return ws.Session(MODELS, Path(tempfile.mkdtemp(dir=self.dir)), blinded)

    def example(self, variant="complete", blinded=True):
        return ws.load_example(self.session(blinded), EXAMPLE, variant)

    def small(self, samples, plate, expression=None, drug=True, blinded=False):
        """A session from short texts: ``samples`` rows, ``plate`` rows, optional expression text."""
        session = self.session(blinded)
        if drug:
            session.add_drug_file(f"{SMILES_A}\tCMPD-A\n".encode(), "cmpd-a.smi")
        session.set_samples(samples_text(samples).encode(), "samples.csv")
        text = expression if expression is not None else expression_text([r[0] for r in samples])
        session.set_expression(text.encode(), "expression.csv")
        session.set_plate(plate_text(plate).encode(), "plate.csv")
        return session

    @staticmethod
    def condition(state_or_computed, sample, compound="CMPD-A", dose=None):
        found = [c for c in state_or_computed["conditions"] if c["sample"] == sample and c["compound"] == compound
                 and (dose is None or c["concentration_uM"] == dose)]
        if not found:
            raise AssertionError(f"no condition for {sample} {compound} {dose}")
        return found[0]


# ---------------------------------------------------------------------------
# Drug
# ---------------------------------------------------------------------------
class DrugIntake(Case):
    def test_smiles_file_gives_label_identity_and_drawing(self):
        path = self.write("a.smi", f"# the lab's compound\n{SMILES_A}\tCMPD-A\n")
        record = wi.parse_drug_file(path)
        self.assertEqual(record["format"], "SMILES")
        self.assertEqual(record["label"], "CMPD-A")
        self.assertEqual(record["smiles_as_uploaded"], SMILES_A)
        structure = record["structure"]
        self.assertTrue(structure["readable"])
        self.assertEqual(structure["parent_inchikey"], xt.parent_structure(SMILES_A)["inchikey"])
        self.assertTrue(structure["svg"].startswith("<svg"))
        self.assertNotIn("<script", structure["svg"])
        self.assertIsNone(record["problem"])

    def test_single_compound_sdf_is_read_and_two_compounds_are_not_matched(self):
        record = wi.parse_drug_file(EXAMPLE / "unfamiliar-compound.sdf")
        self.assertEqual((record["format"], record["label"], record["n_compounds"]), ("SDF", "CMPD-X", 1))
        self.assertEqual(record["structure"]["parent_inchikey"],
                         xt.parent_structure(ws.UNFAMILIAR_SMILES)["inchikey"])
        from rdkit import Chem
        block = Chem.MolToMolBlock(Chem.MolFromSmiles(SMILES_A))
        two = self.write("two.sdf", "A\n" + block.split("\n", 1)[1] + "$$$$\n" + "B\n" + block.split("\n", 1)[1]
                         + "$$$$\n")
        session = self.session()
        added = session.add_drug_file(two.read_bytes(), "two.sdf")
        self.assertEqual(added["status"], "several_compounds")
        self.assertEqual(added["matches"], [])                 # the first compound is A's structure, yet unmatched
        self.assertIn("2 compounds", added["problem"])
        self.assertTrue(added["structure"]["readable"])        # still drawn for inspection

    def test_exact_identity_match_lists_models_and_doses(self):
        session = self.session()
        record = session.add_drug_file(f"{SMILES_A} CMPD-A\n".encode(), "a.smi")
        self.assertEqual(record["status"], "matched")
        self.assertEqual(record["matches"], [DRUG_A])
        self.assertIn("InChIKey equality", record["match_kind"])
        support = record["catalog"][0]["support"]
        self.assertEqual(set(support), {E0, E1, E2, SCALED})
        expected = [10.0 / 4 ** k for k in range(8)]
        for model in (E0, E1, E2, SCALED):
            self.assertEqual(sorted(support[model]["tested_concentrations_uM"], reverse=True), expected)
            self.assertTrue(support[model]["checkpoint"])

    def test_a_salt_form_matches_the_same_parent_structure(self):
        session = self.session()
        record = session.add_drug_file(f"{SMILES_A}.Cl salt-form\n".encode(), "salt.smi")
        self.assertEqual(record["matches"], [DRUG_A])
        self.assertEqual(record["structure"]["n_fragments"], 2)

    def test_unfamiliar_and_unreadable_structures_still_open(self):
        session = self.session()
        unfamiliar = session.add_drug_file((EXAMPLE / "unfamiliar-compound.sdf").read_bytes(), "x.sdf")
        self.assertEqual((unfamiliar["status"], unfamiliar["matches"]), ("no_model", []))
        self.assertTrue(unfamiliar["structure"]["svg"])
        self.assertTrue(unfamiliar["structure"]["parent_inchikey"])
        broken = session.add_drug_file(b"this-is-not-a-molecule((( BAD-1\n", "bad.smi")
        self.assertEqual(broken["status"], "unreadable")
        self.assertIn("this-is-not-a-molecule", broken["text"])
        self.assertTrue(broken["problem"])
        state = session.state()                                 # the page still gets both records
        self.assertEqual([d["label"] for d in state["drugs"]], ["CMPD-X", "BAD-1"])

    def test_catalog_identifier_by_id_and_name_and_an_unknown_one(self):
        session = self.session()
        by_id = session.add_drug_identifier(DRUG_B)
        self.assertEqual((by_id["status"], by_id["matches"]), ("matched", [DRUG_B]))
        self.assertTrue(by_id["structure"]["svg"])              # drawn from the catalog's own SMILES
        by_name = session.add_drug_identifier("demo compound a (SYNTHETIC)")
        self.assertEqual(by_name["matches"], [DRUG_A])
        self.assertIn("exact compound name", by_name["match_kind"])
        unknown = session.add_drug_identifier("NOT-IN-CATALOG-7")
        self.assertEqual((unknown["status"], unknown["matches"]), ("not_in_catalog", []))
        with self.assertRaises(ws.WorkspaceRefused):
            session.add_drug_identifier("  ")


# ---------------------------------------------------------------------------
# Samples and expression
# ---------------------------------------------------------------------------
class SampleIntake(Case):
    def test_sample_types_are_recognised_and_unknown_ones_are_kept_as_written(self):
        path = self.write("s.csv", samples_text([
            ["S1", "Cell Line", "Lung", "D1", "log2(TPM+1)"], ["S2", "primary cells", "Skin", "D2", ""],
            ["S3", "tumour", "Breast", "D3", "TPM"], ["S4", "PDO", "Bowel", "D4", "vst"],
            ["S5", "xenograft", "Lung", "", ""]]))
        rows = wi.parse_samples(path)
        self.assertEqual([r["sample_type"] for r in rows],
                         ["cell line", "primary human cells", "tumor-derived", "organoid", None])
        self.assertEqual(rows[4]["sample_type_as_uploaded"], "xenograft")
        self.assertTrue(any("xenograft" in p for p in rows[4]["problems"]))
        self.assertTrue(any("donor code is blank" in p for p in rows[4]["problems"]))
        self.assertEqual([r["normalization_declared"] for r in rows], ["log2(TPM+1)", None, "TPM", "vst", None])
        self.assertEqual([r["normalization_recognised"] for r in rows], [True, True, True, False, True])

    def test_sample_metadata_refuses_extra_columns_and_repeats(self):
        extra = self.write("extra.csv", "sample_code,sample_type,tissue,donor_code,patient_name\n"
                           "S1,cell line,Lung,D1,x\n")
        with self.assertRaisesRegex(wi.IntakeError, "unexpected column"):
            wi.parse_samples(extra)
        repeat = self.write("repeat.csv", samples_text([["S1", "cell line", "Lung", "D1", ""],
                                                        ["S1", "cell line", "Lung", "D2", ""]]))
        with self.assertRaisesRegex(wi.IntakeError, "repeats sample code"):
            wi.parse_samples(repeat)
        missing = self.write("missing.csv", "sample_code,sample_type\nS1,cell line\n")
        with self.assertRaisesRegex(wi.IntakeError, "missing column"):
            wi.parse_samples(missing)

    def test_gene_identifier_formats(self):
        self.assertEqual(wi.gene_id_format("TP53 (7157)"), "depmap")
        self.assertEqual(wi.gene_id_format("7157"), "entrez")
        self.assertEqual(wi.gene_id_format("ENSG00000141510"), "ensembl")
        self.assertEqual(wi.gene_id_format("ENSG00000141510.17"), "ensembl")
        self.assertEqual(wi.gene_id_format("TP53"), "symbol")

    def test_expression_orientation_delimiter_and_values_are_read_without_transform(self):
        wide = self.write("wide.csv", "sample_code,DEMOG01 (9000001),DEMOG02 (9000002)\nS1,1.5,2.25\nS2,NA,4\n")
        parsed = wi.parse_expression(wide, sample_codes=["S1", "S2"])
        self.assertEqual(parsed["orientation"], "genes in columns, one row per sample")
        self.assertEqual(parsed["orientation_decided_by"], "sample codes of the metadata file")
        self.assertEqual((parsed["gene_id_format"], parsed["delimiter"], parsed["n_genes"], parsed["n_samples"]),
                         ("depmap", "comma", 2, 2))
        self.assertEqual(parsed["cells_missing"], 1)
        np.testing.assert_array_equal(parsed["matrix"], np.array([[1.5, 2.25], [np.nan, 4.0]]))
        long = self.write("long.tsv", "gene\tS1\tS2\nENSG00000000001\t1.5\t2\nENSG00000000002\t3\t4\n"
                                      "ENSG00000000003\t5\t6.5\n")
        parsed = wi.parse_expression(long, sample_codes=["S1", "S2"])
        self.assertEqual(parsed["orientation"], "genes in rows, one column per sample")
        self.assertEqual((parsed["gene_id_format"], parsed["delimiter"]), ("ensembl", "tab"))
        self.assertEqual(parsed["samples"], ["S1", "S2"])
        np.testing.assert_array_equal(parsed["matrix"], np.array([[1.5, 3.0, 5.0], [2.0, 4.0, 6.5]]))
        blind = wi.parse_expression(long)                       # without metadata the gene ids decide
        self.assertEqual(blind["orientation"], "genes in rows, one column per sample")
        self.assertEqual(blind["orientation_decided_by"], "where the gene identifiers are")

    def test_normalization_detection(self):
        verdict = lambda values: wi.detect_normalization(np.array(values, dtype=float))  # noqa: E731
        self.assertEqual(verdict([0.0, 3.2, 11.7])["verdict"], "log_scale_range")
        self.assertTrue(verdict([0.0, 3.2, 11.7])["compatible"])
        self.assertEqual(verdict([0, 12, 5321, 88])["verdict"], "looks_like_counts")
        self.assertEqual(verdict([0.5, 12.25, 880.4])["verdict"], "looks_unlogged")
        self.assertEqual(verdict([-1.2, 0.3, 2.0])["verdict"], "negative_values")
        self.assertEqual(verdict([np.nan])["verdict"], "no_numbers")
        for values in ([0, 12, 5321, 88], [0.5, 12.25, 880.4], [-1.2, 0.3, 2.0]):
            self.assertFalse(verdict(values)["compatible"])

    def test_expression_that_is_not_log2_tpm_withholds_only_the_expression_model(self):
        samples = [[f"S{i}", "cell line", "Lung", f"D{i}", ""] for i in range(1, 4)]
        plate = [["P1", f"A0{i}", f"S{i}", "CMPD-A", "2.5", "uM", "120", "", "1"] for i in range(1, 4)]
        counts = expression_text([r[0] for r in samples], value=lambda s, g: float((int(s[1:]) * 389 + int(g[5:7]) * 977) % 4000))
        computed = self.small(samples, plate, counts).compute()
        for condition in computed["conditions"]:
            self.assertEqual(condition["predicted"][E2]["reason_code"], "normalization")
            self.assertIn("raw read counts", condition["predicted"][E2]["reason"])
            self.assertEqual(condition["predicted"][E0]["status"], "predicted")
            self.assertEqual(condition["predicted"][E1]["status"], "predicted")
            self.assertEqual(condition["predicted"][SCALED]["reason_code"], "no_e2")
        declared = [[r[0], r[1], r[2], r[3], "TPM"] for r in samples]
        computed = self.small(declared, plate).compute()        # log-like numbers, but declared as TPM
        for condition in computed["conditions"]:
            self.assertEqual(condition["predicted"][E2]["reason_code"], "normalization")
            self.assertIn("declares the expression as TPM", condition["predicted"][E2]["reason"])

    def test_undeclared_normalization_is_flagged_not_hidden(self):
        samples = [[f"S{i}", "cell line", "Lung", f"D{i}", ""] for i in range(1, 3)]
        plate = [["P1", f"A0{i}", f"S{i}", "CMPD-A", "2.5", "uM", "120", "", "1"] for i in range(1, 3)]
        condition = self.small(samples, plate).compute()["conditions"][0]
        self.assertEqual(condition["predicted"][E2]["status"], "predicted")
        self.assertTrue(any("normalization not declared" in f for f in condition["predicted"][E2]["flags"]))

    def test_missing_genes_are_counted_named_and_withhold_the_expression_model(self):
        session = self.example("missing-genes")
        state = session.state()
        required = MODELS.required_genes(DRUG_A)
        cover = [c for c in state["coverage"] if c["compound_id"] == DRUG_A][0]
        self.assertEqual((cover["n_required"], cover["n_found"]), (8, 5))
        self.assertEqual(cover["missing"], required[:3])
        cell = self.condition(state, "CL-01", dose=2.5)
        e2 = cell["predicted"][E2]
        self.assertEqual((e2["status"], e2["reason_code"]), ("withheld", "missing_genes"))
        self.assertIn("3 of the 8 genes", e2["reason"])
        for gene in required[:3]:
            self.assertIn(gene, e2["reason"])
        self.assertEqual(e2["checkpoint"], MODELS.checkpoint_id(E2))
        self.assertEqual(e2["supported_domain"], ws.SUPPORTED_DOMAIN)
        self.assertNotIn("value", e2)
        self.assertEqual(cell["predicted"][E0]["status"], "predicted")   # the other models do not need the genes
        self.assertEqual(cell["predicted"][E1]["status"], "predicted")
        self.assertEqual(cell["predicted"][SCALED]["reason_code"], "no_e2")
        self.assertIsNotNone(cell["measured"]["viability"])

    def test_missing_gene_refusal_is_the_one_predict_requests_makes(self):
        session = self.example("missing-genes")
        frame, _headers, _renamed = session._frame()
        answer = eb.predict_requests(MODELS.paths[E2], [{"cell_id": "CL-01", "compound_id": DRUG_A,
                                                         "concentration": "2.5", "unit": "uM"}], frame, {})[0]
        self.assertEqual(answer["problem"], "missing_genes")
        self.assertIsNone(answer["prediction"])

    def test_gene_symbols_are_matched_only_when_asked(self):
        samples = [[f"S{i}", "cell line", "Lung", f"D{i}", "log2(TPM+1)"] for i in range(1, 4)]
        plate = [["P1", f"A0{i}", f"S{i}", "CMPD-A", "2.5", "uM", "120", "", "1"] for i in range(1, 4)]
        names = [r[0] for r in samples]
        full = self.small(samples, plate, expression_text(names)).compute()
        symbols = [g.split(" ")[0] for g in ws.DEMO_GENES]
        session = self.small(samples, plate, expression_text(names, genes=symbols))
        self.assertEqual(session.expression["gene_id_format"], "symbol")
        first = session.compute()["conditions"][0]
        self.assertEqual(first["predicted"][E2]["reason_code"], "missing_genes")
        self.assertIn("8 of the 8 genes", first["predicted"][E2]["reason"])
        session.set_gene_key("symbol")
        matched = session.compute()
        self.assertEqual(matched["symbols_renamed"], 12)
        for a, b in zip(full["conditions"], matched["conditions"]):
            self.assertEqual(a["predicted"][E2]["value"], b["predicted"][E2]["value"])
            self.assertTrue(any("exact symbol" in f for f in b["predicted"][E2]["flags"]))
        with self.assertRaises(ws.WorkspaceRefused):
            session.set_gene_key("fuzzy")

    def test_ensembl_identifiers_are_not_guessed(self):
        samples = [["S1", "cell line", "Lung", "D1", "log2(TPM+1)"], ["S2", "cell line", "Skin", "D2", "log2(TPM+1)"]]
        plate = [["P1", "A01", "S1", "CMPD-A", "2.5", "uM", "120", "", "1"],
                 ["P1", "A02", "S2", "CMPD-A", "2.5", "uM", "120", "", "1"]]
        genes = [f"ENSG{i:011d}" for i in range(1, 13)]
        session = self.small(samples, plate, expression_text(["S1", "S2"], genes=genes))
        state = session.state()
        self.assertEqual(state["expression"]["gene_id_format"], "ensembl")
        self.assertIn("Ensembl ids cannot be matched", state["expression"]["identifier_note"])
        self.assertEqual(state["conditions"][0]["predicted"][E2]["reason_code"], "missing_genes")

    def test_dna_only_file_is_kept_and_explained(self):
        self.assertEqual(wi.detect_dna("variants.vcf", (EXAMPLE / "dna-only.vcf").read_text())["format"], "VCF")
        maf = "Hugo_Symbol\tVariant_Classification\tTumor_Sample_Barcode\nTP53\tMissense_Mutation\tPT-01\n"
        self.assertEqual(wi.detect_dna("calls.txt", maf)["format"], "MAF")
        table = "sample,chrom,pos,ref,alt\nPT-01,1,100,A,G\n"
        self.assertEqual(wi.detect_dna("calls.csv", table)["format"], "mutation table")
        self.assertIsNone(wi.detect_dna("expression.csv", (EXAMPLE / "expression.csv").read_text()))
        session = self.example("dna-only")
        state = session.state()
        self.assertEqual(state["expression"]["kind"], "dna")
        self.assertIn("measured pretreatment RNA", state["expression"]["explanation"])
        self.assertNotIn("matrix", state["expression"])
        self.assertEqual(state["uploads"]["expression"]["name"], "dna-only.vcf")     # kept and listed
        cell = self.condition(state, "CL-01", dose=2.5)
        self.assertEqual(cell["predicted"][E2]["reason_code"], "dna_only")
        self.assertIn("pretreatment RNA", cell["predicted"][E2]["reason"])
        self.assertEqual(cell["predicted"][E0]["status"], "predicted")
        self.assertEqual(cell["predicted"][E1]["status"], "predicted")
        self.assertIsNotNone(cell["measured"]["viability"])


# ---------------------------------------------------------------------------
# Plate map and outcomes
# ---------------------------------------------------------------------------
class PlateIntake(Case):
    def test_example_plate_is_two_96_well_plates_with_every_well_described(self):
        plates = wi.parse_plate_map(EXAMPLE / "plate-map.csv")
        self.assertEqual([(p["plate"], p["format"], p["rows"], p["columns"]) for p in plates],
                         [("P1", 96, 8, 12), ("P2", 96, 8, 12)])
        well = [w for w in plates[0]["wells"] if w["well"] == "A03"][0]
        self.assertEqual((well["sample"], well["compound"], well["concentration_uM"], well["unit"],
                          well["exposure_h"], well["control"], well["replicate"]),
                         ("CL-01", "CMPD-A", 2.5, "uM", "120", "", "1"))
        self.assertEqual([w["control"] for w in plates[0]["wells"] if w["well"] in ("A01", "H09")],
                         ["vehicle", "blank"])

    def test_a_384_well_plate_is_recognised_from_its_wells(self):
        rows = [["Q1", "a3", "S1", "CMPD-A", "2.5", "uM", "120", "", "1"],
                ["Q1", "P24", "S1", "CMPD-A", "625", "nM", "5 d", "", "1"],
                ["Q1", "I13", "S1", "DMSO", "", "", "120", "vehicle", "1"]]
        plate = wi.parse_plate_map(self.write("p384.csv", plate_text(rows)))[0]
        self.assertEqual((plate["format"], plate["rows"], plate["columns"]), (384, 16, 24))
        self.assertEqual([w["well"] for w in plate["wells"]], ["A03", "I13", "P24"])
        last = plate["wells"][-1]
        self.assertEqual((last["row"], last["column"], last["concentration_uM"], last["exposure_h"]),
                         (15, 23, 0.625, "120"))
        tsv = self.write("p384.tsv", plate_text(rows).replace(",", "\t"))
        self.assertEqual(wi.parse_plate_map(tsv)[0]["format"], 384)

    def test_exposure_is_hours_with_or_without_a_unit(self):
        self.assertEqual(wi.parse_exposure("120"), ("120", None))
        self.assertEqual(wi.parse_exposure("120.0"), ("120", None))
        self.assertEqual(wi.parse_exposure("72 h"), ("72", None))
        self.assertEqual(wi.parse_exposure("5d"), ("120", None))
        self.assertEqual(wi.parse_exposure("5 days"), ("120", None))
        self.assertEqual(wi.parse_exposure("overnight"), (None, "exposure_not_a_number"))
        self.assertEqual(wi.parse_exposure("0"), (None, "exposure_not_positive"))
        row = ["P1", "A01", "S1", "CMPD-A", "2.5", "uM", "overnight", "", "1"]
        well = wi.parse_plate_map(self.write("odd.csv", plate_text([row])))[0]["wells"][0]
        self.assertEqual((well["exposure_h"], well["exposure_as_uploaded"]), (None, "overnight"))
        self.assertIn("exposure not a number", well["problems"])

    def test_plate_map_refuses_outcome_columns_bad_wells_and_repeats(self):
        with_values = self.write("with-values.csv", PLATE_HEADER.strip() + ",value\n"
                                 "P1,A01,S1,CMPD-A,2.5,uM,120,,1,0.42\n")
        with self.assertRaisesRegex(wi.IntakeError, "unexpected column.*value"):
            wi.parse_plate_map(with_values)
        for well in ("AG01", "A49", "A0", "7", "BA1", "ZZ12"):
            bad = self.write("bad.csv", plate_text([["P1", well, "S1", "CMPD-A", "2.5", "uM", "120", "", "1"]]))
            with self.assertRaisesRegex(wi.IntakeError, "is not a well"):
                wi.parse_plate_map(bad)
        twice = self.write("twice.csv", plate_text([["P1", "A1", "S1", "CMPD-A", "2.5", "uM", "120", "", "1"],
                                                    ["P1", "A01", "S2", "CMPD-A", "2.5", "uM", "120", "", "1"]]))
        with self.assertRaisesRegex(wi.IntakeError, "repeats well A01"):
            wi.parse_plate_map(twice)

    def test_outcomes_file_readouts_and_units(self):
        path = self.write("o.csv", OUTCOME_HEADER + "P1,a3,5120,CTG,RLU\nP1,A04,55,viability,% of vehicle\n"
                          "P1,A05,-0.7,RNA change,log2fc\nP1,A06,n/a,viability,RLU\n")
        rows = wi.parse_outcomes(path)
        self.assertEqual([(r["well"], r["readout"], r["unit_kind"], r["value"]) for r in rows],
                         [("A03", "viability", "raw", 5120.0), ("A04", "viability", "percent_of_vehicle", 55.0),
                          ("A05", "rna", "log2_fold_change", -0.7), ("A06", "viability", "raw", None)])
        extra = self.write("extra.csv", "plate,well,value,readout,unit,sample\nP1,A01,1,viability,RLU,S1\n")
        with self.assertRaisesRegex(wi.IntakeError, "unexpected column"):
            wi.parse_outcomes(extra)

    def test_state_carries_what_a_clicked_well_shows(self):
        session = self.session()
        for name in ("supported-drug.smi", "unfamiliar-compound.sdf"):
            session.add_drug_file((EXAMPLE / name).read_bytes(), name)
        session.set_samples((EXAMPLE / "samples.csv").read_bytes(), "samples.csv")
        session.set_expression((EXAMPLE / "expression.csv").read_bytes(), "expression.csv")
        session.set_plate((EXAMPLE / "plate-map.csv").read_bytes(), "plate-map.csv")
        before = session.state()
        well = [w for w in before["plates"][0]["wells"] if w["well"] == "A03"][0]
        self.assertIsNone(well["measurements"])                   # no outcomes file yet
        self.assertTrue(well["condition_id"])
        session.seal_predictions()
        session.set_outcomes((EXAMPLE / "outcomes.csv").read_bytes(), "outcomes.csv")
        after = session.state()
        self.assertEqual(sum(len(p["wells"]) for p in after["plates"]), 2 * 4 + 13 * 10)
        well = [w for w in after["plates"][0]["wells"] if w["well"] == "A03"][0]
        self.assertEqual((well["sample"], well["compound"], well["concentration"], well["unit"]),
                         ("CL-01", "CMPD-A", "2.5", "uM"))
        measured = well["measurements"][0]
        self.assertEqual((measured["label"], measured["unit"], measured["source"]), ("measured", "RLU", "outcomes.csv"))
        self.assertTrue(math.isfinite(measured["log2_vs_vehicle"]))
        condition = [c for c in after["conditions"] if c["condition_id"] == well["condition_id"]][0]
        self.assertEqual((condition["sample"], condition["concentration_uM"]), ("CL-01", 2.5))
        vehicle = [w for w in after["plates"][0]["wells"] if w["well"] == "A01"][0]
        self.assertIsNone(vehicle["condition_id"])                # a control well has no prediction
        self.assertAlmostEqual(vehicle["measurements"][0]["log2_vs_vehicle"], 0.0, delta=0.2)


# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------
class Results(Case):
    def test_example_counts_and_reasons(self):
        rows = ws.prediction_rows(self.example().compute())
        self.assertEqual(len(rows), 52 * 4)                       # 13 samples x (3 doses + 1 unfamiliar) x 4 models
        self.assertEqual(sum(1 for r in rows if r["status"] == "predicted"), 12 * 3 * 4)
        codes = {}
        for row in rows:
            if row["status"] == "withheld":
                codes[row["reason_code"]] = codes.get(row["reason_code"], 0) + 1
                self.assertTrue(row["reason"] and row["checkpoint"])
                self.assertIsNone(row["prediction"])
        self.assertEqual(codes, {"no_model": 13 * 3, "unsupported_sample_type": 3 * 3, "no_e2": 13 + 3})

    def test_measured_and_predicted_are_labelled_with_units_and_sources(self):
        state = self.example().state()
        cell = self.condition(state, "CL-01", dose=2.5)
        for model in (E0, E1, E2, SCALED):
            predicted = cell["predicted"][model]
            self.assertEqual((predicted["label"], predicted["unit"]), ("predicted", ws.PREDICTED_UNIT))
            self.assertEqual(predicted["checkpoint"], MODELS.checkpoint_id(model))
        measured = cell["measured"]
        self.assertEqual((measured["label"], measured["source"]), ("measured", "outcomes.csv"))
        self.assertEqual(measured["viability"]["unit"], ws.MEASURED_UNIT)
        self.assertEqual(measured["viability"]["unit_as_uploaded"], ["RLU"])
        self.assertEqual(measured["viability"]["n_wells"], 2)
        self.assertNotEqual(ws.MEASURED_UNIT, ws.PREDICTED_UNIT)
        self.assertEqual(state["models"]["notice"], ws.DEMO_NOTICE)

    def test_raw_viability_is_normalized_to_vehicle_and_blank_wells_of_the_same_plate(self):
        state = self.example().state()
        plate = {(r["plate"], r["well"]): r for r in read_rows(EXAMPLE / "plate-map.csv")}
        value = {(r["plate"], r["well"]): float(r["value"]) for r in read_rows(EXAMPLE / "outcomes.csv")}
        for sample, plate_name in (("CL-01", "P1"), ("PT-01", "P2")):
            blank = float(np.median([value[k] for k, w in plate.items() if k[0] == plate_name
                                     and w["control"] == "blank"]))
            vehicle = float(np.median([value[k] for k, w in plate.items() if k[0] == plate_name
                                       and w["control"] == "vehicle" and w["sample"] == sample]))
            wells = [k for k, w in plate.items() if w["sample"] == sample and w["compound"] == "CMPD-A"
                     and w["concentration"] == "2.5"]
            self.assertEqual(len(wells), 2)
            expected = float(np.mean([math.log2((value[k] - blank) / (vehicle - blank)) for k in wells]))
            shown = self.condition(state, sample, dose=2.5)["measured"]["viability"]["value"]
            self.assertAlmostEqual(shown, expected, delta=1e-12)

    def test_other_units_and_readouts(self):
        samples = [["S1", "cell line", "Lung", "D1", ""], ["S2", "cell line", "Skin", "D2", ""]]
        plate = [["P1", "A01", "S1", "CMPD-A", "2.5", "uM", "120", "", "1"],
                 ["P1", "A02", "S1", "CMPD-A", "0.625", "uM", "120", "", "1"],
                 ["P1", "A03", "S2", "CMPD-A", "2.5", "uM", "120", "", "1"],
                 ["P1", "A04", "S2", "CMPD-A", "0.625", "uM", "120", "", "1"]]
        session = self.small(samples, plate)
        session.set_outcomes((OUTCOME_HEADER + "P1,A01,50,viability,percent_of_vehicle\n"
                              "P1,A02,0.25,viability,fraction of vehicle\nP1,A03,-0.8,RNA change,log2fc\n"
                              "P1,A03,7,morphology,score\nP1,A04,4100,viability,RLU\n").encode(), "o.csv")
        computed = session.compute()
        self.assertAlmostEqual(self.condition(computed, "S1", dose=2.5)["measured"]["viability"]["value"], -1.0)
        self.assertAlmostEqual(self.condition(computed, "S1", dose=0.625)["measured"]["viability"]["value"], -2.0)
        other = self.condition(computed, "S2", dose=2.5)["measured"]
        self.assertIsNone(other["viability"])                     # an RNA change is never read as viability
        self.assertEqual([(o["readout"], o["mean"]) for o in other["other_readouts"]],
                         [("morphology", 7.0), ("rna", -0.8)])
        self.assertTrue(all("never compared" in o["note"] for o in other["other_readouts"]))
        raw = self.condition(computed, "S2", dose=0.625)["measured"]
        self.assertIsNone(raw["viability"])                       # raw signal without a vehicle well: no ratio
        self.assertIn("no measured vehicle well", raw["viability_note"])

    def test_non_cell_line_samples_show_measurements_and_withhold_every_prediction(self):
        state = self.example().state()
        tumor = self.condition(state, "PT-01", dose=2.5)
        self.assertEqual(tumor["sample_type"], "tumor-derived")
        for model in (E0, E1, E2, SCALED):
            withheld = tumor["predicted"][model]
            self.assertEqual(withheld["status"], "withheld")
            self.assertNotIn("value", withheld)
            self.assertEqual(withheld["checkpoint"], MODELS.checkpoint_id(model))
            self.assertEqual(withheld["supported_domain"], ws.SUPPORTED_DOMAIN)
            self.assertIn("tumor-derived", withheld["reason"])
        self.assertEqual(tumor["predicted"][E2]["reason_code"], "unsupported_sample_type")
        self.assertIn("no compatible reference", tumor["predicted"][SCALED]["reason"])
        self.assertTrue(math.isfinite(tumor["measured"]["viability"]["value"]))
        shown = [s for s in state["samples"] if s["sample_code"] == "PT-01"][0]
        self.assertEqual((shown["model_evidence"], shown["has_expression"], shown["tissue"], shown["donor_code"]),
                         ("none", True, "Lung", "D-13"))
        self.assertIn("Everything uploaded for this sample is shown", shown["model_evidence_note"])

    def test_every_non_cell_line_type_is_imported_and_withheld(self):
        samples = [["S1", "primary human cells", "Lung", "D1", ""], ["S2", "organoid", "Skin", "D2", ""],
                   ["S3", "tumor-derived", "Bowel", "D3", ""], ["S4", "xenograft", "Lung", "D4", ""],
                   ["S5", "cell line", "Lung", "D5", ""]]
        plate = [["P1", f"A0{i}", f"S{i}", "CMPD-A", "2.5", "uM", "120", "", "1"] for i in range(1, 6)] \
            + [["P1", f"B0{i}", f"S{i}", "DMSO", "", "", "120", "vehicle", "1"] for i in range(1, 6)]
        session = self.small(samples, plate)
        session.set_outcomes((OUTCOME_HEADER + "".join(f"P1,A0{i},2000,viability,RLU\nP1,B0{i},8000,viability,RLU\n"
                                                       for i in range(1, 6))).encode(), "o.csv")
        state = session.state()
        self.assertEqual([s["sample_type"] for s in state["samples"]],
                         ["primary human cells", "organoid", "tumor-derived", None, "cell line"])
        for code in ("S1", "S2", "S3", "S4"):
            condition = self.condition(state, code)
            self.assertEqual({condition["predicted"][m]["status"] for m in (E0, E1, E2, SCALED)}, {"withheld"})
            self.assertEqual(condition["predicted"][E0]["reason_code"], "unsupported_sample_type")
            self.assertAlmostEqual(condition["measured"]["viability"]["value"], -2.0)   # measured, still shown
        self.assertIn("'xenograft'", self.condition(state, "S4")["predicted"][E0]["reason"])
        cell = self.condition(state, "S5")
        self.assertEqual(cell["predicted"][E2]["status"], "predicted")
        self.assertEqual(cell["predicted"][SCALED]["reason_code"], "lone_sample")   # four neighbours, no reference

    def test_unfamiliar_compound_is_shown_measured_and_never_predicted(self):
        state = self.example().state()
        record = [d for d in state["drugs"] if d["label"] == "CMPD-X"][0]
        self.assertEqual(record["status"], "no_model")
        condition = self.condition(state, "CL-01", compound="CMPD-X")
        for model in (E0, E1, E2):
            self.assertEqual(condition["predicted"][model]["reason_code"], "no_model")
            self.assertIn("nothing here predicts an unseen molecule", condition["predicted"][model]["reason"])
            self.assertTrue(condition["predicted"][model]["checkpoint"])
        self.assertTrue(math.isfinite(condition["measured"]["viability"]["value"]))

    def test_compound_named_only_in_the_plate_map(self):
        samples = [["S1", "cell line", "Lung", "D1", ""], ["S2", "cell line", "Skin", "D2", ""]]
        plate = [["P1", "A01", "S1", "CMPD-Z", "2.5", "uM", "120", "", "1"],
                 ["P1", "A02", "S1", DRUG_B, "2.5", "uM", "120", "", "1"],
                 ["P1", "A03", "S2", DRUG_B, "2.5", "uM", "120", "", "1"],
                 ["P1", "A04", "S3", DRUG_B, "2.5", "uM", "120", "", "1"]]
        computed = self.small(samples, plate, drug=False).compute()
        unnamed = self.condition(computed, "S1", compound="CMPD-Z")
        self.assertEqual(unnamed["predicted"][E0]["reason_code"], "no_model")
        self.assertIn("no uploaded structure", unnamed["predicted"][E0]["reason"])
        self.assertEqual(self.condition(computed, "S1", compound=DRUG_B)["predicted"][E2]["status"], "predicted")
        stranger = self.condition(computed, "S3", compound=DRUG_B)["predicted"][E0]
        self.assertEqual(stranger["reason_code"], "unknown_sample")

    def test_dose_off_the_trained_grid_and_unknown_unit_are_withheld_with_the_reason(self):
        samples = [["S1", "cell line", "Lung", "D1", ""], ["S2", "cell line", "Skin", "D2", ""]]
        plate = [["P1", "A01", "S1", "CMPD-A", "1.0", "uM", "120", "", "1"],
                 ["P1", "A02", "S1", "CMPD-A", "2.6", "uM", "120", "", "1"],
                 ["P1", "A03", "S1", "CMPD-A", "2.5", "mg/mL", "120", "", "1"],
                 ["P1", "A04", "S1", "CMPD-A", "2500", "nM", "72", "", "1"]]
        computed = self.small(samples, plate).compute()
        by_text = {(c["concentration"], c["unit"]): c for c in computed["conditions"]}
        off = by_text[("1.0", "uM")]["predicted"]
        for model in (E0, E1, E2):
            self.assertEqual(off[model]["reason_code"], "off_grid")
            self.assertIn("not interpolated", off[model]["reason"])
        near = by_text[("2.6", "uM")]                             # within 1.10-fold of the trained 2.5 uM
        self.assertEqual(near["predicted"][E0]["status"], "predicted")
        self.assertEqual(near["tested_concentration_uM"], 2.5)
        self.assertEqual(by_text[("2.5", "mg/mL")]["predicted"][E0]["reason_code"], "unit_not_accepted")
        nanomolar = by_text[("2500", "nM")]
        self.assertEqual(nanomolar["predicted"][E0]["value"], near["predicted"][E0]["value"])
        self.assertTrue(any("72 h differs" in f for f in nanomolar["predicted"][E0]["flags"]))

    def test_expression_term_far_outside_what_the_model_produced_is_withheld(self):
        samples = [[f"S{i}", "cell line", "Lung", f"D{i}", "log2(TPM+1)"] for i in range(1, 4)]
        plate = [["P1", f"A0{i}", f"S{i}", "CMPD-A", "2.5", "uM", "120", "", "1"] for i in range(1, 4)]
        usual = self.small(samples, plate).compute()
        terms = [c["predicted"][E2]["value"] - c["predicted"][E0]["value"] for c in usual["conditions"]]
        self.assertTrue(all(abs(t) <= ws.MAX_EXPRESSION_TERM for t in terms))
        bound = sorted(abs(t) for t in terms)[1]                 # a bound that exactly one sample exceeds
        with mock.patch.object(ws, "MAX_EXPRESSION_TERM", bound):
            guarded = self.small(samples, plate).compute()
        held = [c for c in guarded["conditions"] if c["predicted"][E2]["status"] == "withheld"]
        self.assertEqual(len(held), 1)
        self.assertEqual(held[0]["predicted"][E2]["reason_code"], "outside_training_range")
        self.assertEqual(held[0]["predicted"][E0]["status"], "predicted")
        self.assertEqual(held[0]["predicted"][SCALED]["reason_code"], "no_e2")
        reference = guarded["groups"][0]["scaled_reference"]     # a withheld E2 is not in the reference mean
        self.assertEqual(reference["n_cell_models"], 2)
        self.assertNotIn(held[0]["sample"], [s["sample"] for s in reference["samples"]])


class ScaledReference(Case):
    def test_reference_is_the_listed_samples_and_the_value_follows_the_formula(self):
        state = self.example().state()
        group = [g for g in state["groups"] if g["compound"] == "CMPD-A" and g["concentration_uM"] == 2.5][0]
        reference = group["scaled_reference"]
        self.assertEqual([s["sample"] for s in reference["samples"]], [f"CL-{i:02d}" for i in range(1, 13)])
        self.assertEqual((reference["n_cell_models"], reference["n_donors"]), (12, 12))
        self.assertTrue(reference["usable"] and reference["in_evaluated_domain"])
        self.assertIsNone(reference["caution"])
        candidate = json.loads(ws.CANDIDATE_PATH.read_text(encoding="utf-8"))
        self.assertEqual(reference["lambda"], candidate["lambda"])
        self.assertEqual(state["models"]["scaled_e2"]["status"], candidate["status"])
        values = [s["E2"] for s in reference["samples"]]
        mean = sum(values) / len(values)
        self.assertAlmostEqual(reference["mean_E2"], mean, delta=1e-12)
        for entry in reference["samples"]:
            condition = self.condition(state, entry["sample"], dose=2.5)
            self.assertEqual(condition["predicted"][E2]["value"], entry["E2"])
            self.assertEqual(condition["donor_code"], entry["donor_code"])
            expected = mean + candidate["lambda"] * (entry["E2"] - mean)
            self.assertAlmostEqual(condition["predicted"][SCALED]["value"], expected, delta=1e-12)
            self.assertTrue(condition["predicted"][SCALED]["in_evaluated_domain"])
        self.assertNotIn("PT-01", [s["sample"] for s in reference["samples"]])
        self.assertEqual(len(group["members"]), 13)               # the tumor is in the group, not in the mean

    def test_lone_sample_gets_an_explanation_and_never_a_zero(self):
        samples = [["S1", "cell line", "Lung", "D1", "log2(TPM+1)"]]
        plate = [["P1", "A01", "S1", "CMPD-A", "2.5", "uM", "120", "", "1"]]
        condition = self.small(samples, plate).compute()["conditions"][0]
        self.assertEqual(condition["predicted"][E2]["status"], "predicted")
        scaled = condition["predicted"][SCALED]
        self.assertEqual((scaled["status"], scaled["reason_code"]), ("withheld", "lone_sample"))
        self.assertNotIn("value", scaled)
        self.assertIn("centred on itself", scaled["reason"])
        self.assertIn("is not shown", scaled["reason"])
        self.assertEqual(scaled["checkpoint"], MODELS.checkpoint_id(SCALED))
        rows = ws.prediction_rows({"conditions": [condition]})
        self.assertIsNone([r for r in rows if r["model"] == SCALED][0]["prediction"])

    def test_two_cell_models_of_one_donor_are_still_a_lone_sample(self):
        samples = [["S1", "cell line", "Lung", "D1", ""], ["S2", "cell line", "Lung", "D1", ""]]
        plate = [["P1", "A01", "S1", "CMPD-A", "2.5", "uM", "120", "", "1"],
                 ["P1", "A02", "S2", "CMPD-A", "2.5", "uM", "120", "", "1"]]
        computed = self.small(samples, plate).compute()
        self.assertEqual({c["predicted"][SCALED].get("reason_code") for c in computed["conditions"]}, {"lone_sample"})
        self.assertFalse(computed["groups"][0]["scaled_reference"]["usable"])

    def test_small_reference_is_shown_with_a_caution(self):
        samples = [[f"S{i}", "cell line", "Lung", f"D{i}", ""] for i in range(1, 4)]
        plate = [["P1", f"A0{i}", f"S{i}", "CMPD-A", "2.5", "uM", "120", "", "1"] for i in range(1, 4)]
        computed = self.small(samples, plate).compute()
        reference = computed["groups"][0]["scaled_reference"]
        self.assertTrue(reference["usable"])
        self.assertFalse(reference["in_evaluated_domain"])
        self.assertIn("3 cell models from 3 donors", reference["caution"])
        for condition in computed["conditions"]:
            scaled = condition["predicted"][SCALED]
            self.assertEqual(scaled["status"], "predicted")
            self.assertFalse(scaled["in_evaluated_domain"])
            self.assertIn(reference["caution"], scaled["flags"])

    def test_a_lone_tumor_has_measured_results_and_an_explanation(self):
        samples = [["PT-9", "tumor-derived", "Lung", "D9", "log2(TPM+1)"]]
        plate = [["P1", "A01", "PT-9", "CMPD-A", "2.5", "uM", "120", "", "1"],
                 ["P1", "A02", "PT-9", "DMSO", "", "", "120", "vehicle", "1"]]
        session = self.small(samples, plate)
        session.set_outcomes((OUTCOME_HEADER + "P1,A01,1000,viability,RLU\nP1,A02,4000,viability,RLU\n").encode(),
                             "o.csv")
        computed = session.compute()
        condition = computed["conditions"][0]
        self.assertAlmostEqual(condition["measured"]["viability"]["value"], -2.0)
        scaled = condition["predicted"][SCALED]
        self.assertEqual((scaled["status"], scaled["reason_code"]), ("withheld", "no_e2"))
        self.assertIn("no compatible reference", scaled["reason"])
        reference = computed["groups"][0]["scaled_reference"]
        self.assertEqual((reference["samples"], reference["mean_E2"], reference["usable"]), ([], None, False))


# ---------------------------------------------------------------------------
# Sealing, the server and locality
# ---------------------------------------------------------------------------
@contextmanager
def serving(blinded=True):
    server = ws.make_server(MODELS, "127.0.0.1", 0, work_dir=WORK, blinded=blinded)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield server
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=10)


def call(server, method, path, body=None, headers=None, host=None, raw=False):
    port = server.server_address[1]
    connection = http.client.HTTPConnection("127.0.0.1", port, timeout=60)
    try:
        data = b"" if body is None else (body if isinstance(body, bytes) else json.dumps(body).encode("utf-8"))
        connection.putrequest(method, path, skip_host=True)
        connection.putheader("Host", host or f"127.0.0.1:{port}")
        for key, value in (headers if headers is not None else {"X-QHL-Workspace": "1"}).items():
            connection.putheader(key, value)
        connection.putheader("Content-Length", str(len(data)))
        connection.endheaders()
        connection.send(data)
        response = connection.getresponse()
        payload = response.read()
        if raw:
            return response.status, dict(response.getheaders()), payload
        return response.status, json.loads(payload.decode("utf-8"))
    finally:
        connection.close()


def upload(server, kind, path, name=None):
    return call(server, "POST", f"/api/upload?kind={kind}&name={name or Path(path).name}", Path(path).read_bytes())


class Sealing(Case):
    def inputs(self, server):
        for kind, name in (("drug", "supported-drug.smi"), ("drug", "unfamiliar-compound.sdf"),
                           ("samples", "samples.csv"), ("expression", "expression.csv"), ("plate", "plate-map.csv")):
            status, _state = upload(server, kind, EXAMPLE / name)
            self.assertEqual(status, 200)

    def test_blinded_server_refuses_outcomes_until_predictions_are_sealed(self):
        with serving(blinded=True) as server:
            self.inputs(server)
            status, body = upload(server, "outcomes", EXAMPLE / "outcomes.csv")
            self.assertEqual(status, 409)
            self.assertIn("seal the predictions before loading outcomes", body["error"])
            self.assertFalse(body["state"]["mode"]["outcomes_loaded"])
            self.assertIsNone(body["state"]["uploads"]["outcomes"])
            self.assertTrue(all(c["measured"] is None for c in body["state"]["conditions"]))

            status, sealed = call(server, "POST", "/api/seal", {})
            self.assertEqual(status, 200)
            seal = sealed["seal"]
            self.assertEqual(seal["n_rows"], 52 * 4)
            self.assertEqual(seal["checkpoints"], {m: MODELS.checkpoint_id(m) for m in ws.MODELS})
            self.assertRegex(seal["created_utc"], r"^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d")
            directory = Path(sealed["session_directory"])
            record, digest = kb.read_record(directory / "prediction_record.json")
            self.assertEqual(digest, seal["prediction_record_sha256"])
            self.assertEqual(record["models"]["files"], FILES_BEFORE)
            self.assertEqual(kb.sha256_file(directory / "sealed_predictions.json"), seal["predictions_sha256"])
            self.assertEqual(record["outputs"]["predictions"]["sha256"], seal["predictions_sha256"])

            # an input that changes after the seal makes the seal stale
            status, changed = call(server, "POST", "/api/drug-id", {"identifier": DRUG_B})
            self.assertEqual(status, 200)
            self.assertFalse(changed["mode"]["seal_current"])
            status, body = upload(server, "outcomes", EXAMPLE / "outcomes.csv")
            self.assertEqual(status, 409)
            self.assertIn("Seal again", body["error"])
            status, resealed = call(server, "POST", "/api/seal", {})
            self.assertEqual(status, 200)
            self.assertNotEqual(resealed["seal"]["prediction_record_sha256"], seal["prediction_record_sha256"])

            status, accepted = upload(server, "outcomes", EXAMPLE / "outcomes.csv")
            self.assertEqual(status, 200)
            acceptance = accepted["mode"]["acceptance"]
            self.assertTrue(acceptance["sealed_before_outcomes"])
            self.assertEqual(acceptance["prediction_record_sha256"], resealed["seal"]["prediction_record_sha256"])
            self.assertEqual(acceptance["outcomes_sha256"], kb.sha256_file(EXAMPLE / "outcomes.csv"))
            self.assertGreaterEqual(acceptance["accepted_utc"], resealed["seal"]["created_utc"])
            sealed_rows = json.loads((directory / "sealed_predictions.json").read_text(encoding="utf-8"))
            self.assertEqual(sealed_rows, json.loads(kb.canonical_json(ws.prediction_rows(accepted))))

            # after outcomes: no new seal, no changed input, no change of mode
            for path, payload in (("/api/seal", {}), ("/api/mode", {"blinded": False}),
                                  ("/api/drug-id", {"identifier": DRUG_A}), ("/api/gene-key", {"gene_key": "symbol"})):
                status, body = call(server, "POST", path, payload)
                self.assertEqual(status, 409, path)
            self.assertIn("cannot be sealed after the fact", call(server, "POST", "/api/seal", {})[1]["error"])
            status, body = upload(server, "plate", EXAMPLE / "plate-map.csv")
            self.assertEqual(status, 409)
            status, body = upload(server, "outcomes", EXAMPLE / "outcomes.csv")
            self.assertEqual(status, 409)
            self.assertEqual(kb.read_record(directory / "prediction_record.json")[1],
                             resealed["seal"]["prediction_record_sha256"])

    def test_seal_needs_a_plate_and_a_tampered_record_is_refused(self):
        session = self.session(blinded=True)
        with self.assertRaisesRegex(ws.WorkspaceRefused, "nothing to seal"):
            session.seal_predictions()
        for name in ("supported-drug.smi",):
            session.add_drug_file((EXAMPLE / name).read_bytes(), name)
        session.set_samples((EXAMPLE / "samples.csv").read_bytes(), "samples.csv")
        session.set_expression((EXAMPLE / "expression.csv").read_bytes(), "expression.csv")
        session.set_plate((EXAMPLE / "plate-map.csv").read_bytes(), "plate-map.csv")
        session.seal_predictions()
        record_path = session.directory / "prediction_record.json"
        record = json.loads(record_path.read_text(encoding="utf-8"))
        record["outputs"]["predictions"]["n_predicted"] += 1
        record_path.write_text(json.dumps(record), encoding="utf-8")
        with self.assertRaises((ws.WorkspaceRefused, kb.BundleError)):
            session.set_outcomes((EXAMPLE / "outcomes.csv").read_bytes(), "outcomes.csv")
        self.assertIsNone(session.outcomes)

    def test_open_mode_accepts_outcomes_and_says_there_was_no_seal(self):
        session = self.example(blinded=False)
        self.assertIsNone(session.seal)
        self.assertEqual(session.acceptance["sealed_before_outcomes"], False)
        self.assertIsNone(session.acceptance["prediction_record_sha256"])
        state = session.state()
        self.assertEqual((state["mode"]["blinded"], state["mode"]["sealed"]), (False, False))

    def test_sealed_predictions_do_not_move_when_outcomes_arrive(self):
        session = self.session(blinded=True)
        for name in ("supported-drug.smi", "unfamiliar-compound.sdf"):
            session.add_drug_file((EXAMPLE / name).read_bytes(), name)
        session.set_samples((EXAMPLE / "samples.csv").read_bytes(), "samples.csv")
        session.set_expression((EXAMPLE / "expression.csv").read_bytes(), "expression.csv")
        session.set_plate((EXAMPLE / "plate-map.csv").read_bytes(), "plate-map.csv")
        before = ws.prediction_rows(session.compute())
        session.seal_predictions()
        session.set_outcomes((EXAMPLE / "outcomes.csv").read_bytes(), "outcomes.csv")
        self.assertEqual(ws.prediction_rows(session.compute()), before)


class Locality(Case):
    def test_only_loopback_can_be_bound(self):
        for host in ("0.0.0.0", "192.168.1.20", "example.org", ""):
            with self.assertRaisesRegex(ws.WorkspaceRefused, "loopback only"):
                ws.make_server(MODELS, host, 0, work_dir=WORK)
        with serving() as server:
            self.assertEqual(server.server_address[0], "127.0.0.1")
        # Binding looks up no host name: socket.getfqdn stalled 35 s per launch on a macOS runner.
        with mock.patch("socket.getfqdn", side_effect=AssertionError("host-name lookup")):
            server = ws.make_server(MODELS, "127.0.0.1", 0, work_dir=WORK)
            self.assertEqual(server.server_name, "127.0.0.1")
            server.server_close()
        with mock.patch("sys.stderr", new=io.StringIO()) as stderr:
            code = ws.main(["--models", "synthetic-demo", "--work-dir", str(WORK), "serve", "--host", "0.0.0.0",
                            "--port", "0"])
        self.assertEqual(code, 2)
        self.assertIn("loopback only", stderr.getvalue())

    def test_other_hosts_origins_and_headerless_writes_are_refused(self):
        with serving() as server:
            status, headers, page = call(server, "GET", "/", raw=True)
            self.assertEqual(status, 200)
            policy = headers["Content-Security-Policy"]
            for part in ("default-src 'none'", "connect-src 'self'", "frame-ancestors 'none'", "form-action 'none'"):
                self.assertIn(part, policy)
            self.assertNotIn("unsafe-eval", policy)
            self.assertNotIn(b"__NONCE__", page)
            self.assertIn(b"Load synthetic example", page)
            self.assertIn(b"Load published experiment", page)
            for host in ("evil.example", "evil.example:8765", "127.0.0.1.evil.example", "10.0.0.5:8765"):
                self.assertEqual(call(server, "GET", "/", host=host, raw=True)[0], 403, host)
                self.assertEqual(call(server, "GET", "/api/state", host=host, raw=True)[0], 403, host)
            self.assertEqual(call(server, "GET", "/api/state", host="localhost:1", raw=True)[0], 200)
            self.assertEqual(call(server, "POST", "/api/reset", {}, headers={})[0], 403)
            self.assertEqual(call(server, "POST", "/api/reset", {}, headers={
                "X-QHL-Workspace": "1", "Origin": "https://evil.example"})[0], 403)
            port = server.server_address[1]
            self.assertEqual(call(server, "POST", "/api/reset", {}, headers={
                "X-QHL-Workspace": "1", "Origin": f"http://127.0.0.1:{port}"})[0], 200)
            self.assertEqual(call(server, "GET", "/examples/../workspace.py", raw=True)[0], 404)
            self.assertEqual(call(server, "POST", "/api/upload?kind=weights&name=x", b"1")[0], 409)

    def test_example_files_download_as_the_bytes_on_disk(self):
        with serving() as server:
            status, listing = call(server, "GET", "/api/examples")
            self.assertEqual(status, 200)
            self.assertEqual([f["name"] for f in listing["files"]], list(ws.EXAMPLE_FILES))
            directory = ws.example_dir(MODELS, WORK)
            for item in listing["files"]:
                status, headers, data = call(server, "GET", item["href"], raw=True)
                self.assertEqual(status, 200)
                self.assertIn("attachment", headers["Content-Disposition"])
                self.assertEqual(data, (directory / item["name"]).read_bytes())

    def test_the_page_and_modules_reach_nothing_outside(self):
        page = (ROOT / "src" / "workspace.html").read_text(encoding="utf-8")
        import re
        self.assertEqual(re.findall(r"""(?:src|href)\s*=\s*["'](?:https?:)?//""", page), [])
        self.assertEqual([u for u in re.findall(r"https?://[^\s\"'<>)]+", page) if "www.w3.org" not in u], [])
        self.assertNotIn("@import", page)
        self.assertIn("no treatment recommendation", page)
        for module in ("workspace.py", "workspace_intake.py"):
            source = (ROOT / "src" / module).read_text(encoding="utf-8")
            for banned in ("urllib.request", "import requests", "http.client", "urlopen", "webbrowser"):
                self.assertNotIn(banned, source, f"{module} mentions {banned}")

    def test_a_whole_session_runs_with_outbound_connections_forbidden(self):
        def forbidden(*_args, **_kwargs):
            raise AssertionError("the workspace tried to open a network connection")

        with mock.patch.object(socket.socket, "connect", forbidden), \
                mock.patch.object(socket, "create_connection", forbidden), \
                mock.patch.object(socket, "getaddrinfo", forbidden):
            state = self.example().state()
        self.assertEqual(len(state["conditions"]), 52)

    def test_uploads_are_stored_only_in_the_session_directory(self):
        session = self.example()
        stored = sorted(p.name for p in (session.directory / "uploads").iterdir())
        self.assertEqual(len(stored), 6)
        for upload_record in [session.samples["file"], session.expression["file"], session.plate["file"],
                              session.outcomes["file"]]:
            self.assertTrue(Path(upload_record["stored"]).is_relative_to(session.directory))
        self.assertEqual(ws.WORK_DIR, ROOT / ".data-cache" / "workspace")
        ignored = (ROOT / ".gitignore").read_text(encoding="utf-8").split()
        self.assertIn(".data-cache/", ignored)


class NothingIsFitted(Case):
    def test_checkpoint_files_are_unchanged_after_sessions_uploads_seals_and_outcomes(self):
        def listing():
            return sorted(str(p.relative_to(WORK)) for p in (WORK / "synthetic-demo-checkpoint").rglob("*"))

        files_then = listing()
        with serving(blinded=True) as server:
            for variant in ("complete", "missing-genes", "dna-only"):
                status, _state = call(server, "POST", "/api/example", {"variant": variant})
                self.assertEqual(status, 200)
            call(server, "POST", "/api/gene-key", {"gene_key": "symbol"})
        self.example(blinded=False)
        self.assertEqual(MODELS.files(), FILES_BEFORE)
        self.assertEqual(listing(), files_then)
        for model in (E0, E1, E2):
            manifest, _arrays = eb.load_checkpoint(MODELS.paths[model])      # still passes its own hash check
            self.assertEqual(manifest["arrays_sha256"], FILES_BEFORE[f"{MODELS.paths[model].name}/arrays.npz"])

    def test_the_same_upload_gives_the_same_numbers_whatever_was_uploaded_before(self):
        first = ws.prediction_rows(self.example().compute())
        other = self.session(blinded=False)
        other.add_drug_identifier(DRUG_B)
        other.set_samples(samples_text([["Z1", "cell line", "Skin", "DZ", ""]]).encode(), "z.csv")
        other.set_expression(expression_text(["Z1"]).encode(), "z-expression.csv")
        other.set_plate(plate_text([["P1", "A01", "Z1", DRUG_B, "10", "uM", "120", "", "1"]]).encode(), "z-plate.csv")
        other.compute()
        self.assertEqual(ws.prediction_rows(self.example().compute()), first)

    def test_the_workspace_has_no_way_to_fit(self):
        source = (ROOT / "src" / "workspace.py").read_text(encoding="utf-8") \
            + (ROOT / "src" / "workspace_intake.py").read_text(encoding="utf-8")
        import re
        called = set(re.findall(r"\beb\.(\w+)", source))
        self.assertEqual(called, {"predict_requests", "ExpressionFrame", "load_checkpoint", "checkpoint_dose_table",
                                  "shared_entrez_ids", "gene_identifier", "file_sha256", "InferenceRefused",
                                  "CHECKPOINT_FORMAT", "DOSE_MATCH_FACTOR", "UNITS_TO_MICROMOLAR"})
        self.assertNotIn("np.savez", source.split("def build_demo_checkpoints")[0])
        self.assertEqual(source.count("np.savez"), 2)            # only the synthetic demo builder writes arrays

    def test_demo_checkpoint_is_labelled_synthetic_and_rebuilds_identically(self):
        description = MODELS.describe()
        self.assertTrue(description["synthetic"])
        self.assertEqual(description["notice"], ws.DEMO_NOTICE)
        for entry in description["checkpoints"]:
            self.assertIn("SYNTHETIC", entry["checkpoint"])
        again = ws.build_demo_checkpoints(self.dir / "again")
        for model in (E0, E1, E2):
            first, _ = eb.load_checkpoint(MODELS.paths[model])
            second, arrays = eb.load_checkpoint(again[model])
            self.assertIn("SYNTHETIC", second["status"])
            _manifest, original = eb.load_checkpoint(MODELS.paths[model])
            self.assertEqual(first["arrays_sha256"], second["arrays_sha256"])
            self.assertEqual(sorted(arrays), sorted(original))
            for key in arrays:
                np.testing.assert_array_equal(arrays[key], original[key])


# ---------------------------------------------------------------------------
# The page's API, the command line and predict_requests agree
# ---------------------------------------------------------------------------
class AppMatchesCommandLine(Case):
    def run_cli(self, *arguments):
        environment = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        return subprocess.run([sys.executable, str(ROOT / "src" / "workspace.py"), "--models", "synthetic-demo",
                               "--work-dir", str(WORK), *arguments], capture_output=True, text=True,
                              env=environment, timeout=600)

    def test_app_api_command_line_and_predict_requests_give_the_same_numbers(self):
        directory = ws.example_dir(MODELS, WORK)
        # 1. the page's API
        with serving(blinded=True) as server:
            status, state = call(server, "POST", "/api/example", {"variant": "complete"})
            self.assertEqual(status, 200)
        app = {(c["sample"], c["compound"], c["concentration"], model): c["predicted"][model]
               for c in state["conditions"] for model in ws.MODELS}
        # 2. the command line, in a fresh process
        out = self.dir / "cli"
        done = self.run_cli("predict", "--drug", str(directory / "supported-drug.smi"),
                            "--drug", str(directory / "unfamiliar-compound.sdf"),
                            "--samples", str(directory / "samples.csv"),
                            "--expression", str(directory / "expression.csv"),
                            "--plate", str(directory / "plate-map.csv"),
                            "--outcomes", str(directory / "outcomes.csv"), "--out", str(out))
        self.assertEqual(done.returncode, 0, done.stderr)
        summary = json.loads(done.stdout)
        self.assertEqual((summary["n_conditions"], summary["n_predicted"], summary["n_withheld"]), (52, 144, 64))
        cli = {(r["sample"], r["compound"], r["concentration"], r["model"]): r
               for r in read_rows(out / "predictions.csv")}
        self.assertEqual(set(cli), set(app))
        compared = 0
        for key, shown in app.items():
            row = cli[key]
            self.assertEqual(row["status"], shown["status"], key)
            self.assertEqual(row["checkpoint"], shown["checkpoint"], key)
            if shown["status"] == "predicted":
                self.assertEqual(float(row["prediction"]), shown["value"], key)     # exact, not approximate
                compared += 1
            else:
                self.assertEqual((row["prediction"], row["reason_code"], row["reason"]),
                                 ("", shown["reason_code"], shown["reason"]), key)
        self.assertEqual(compared, 144)
        cli_state = json.loads((out / "state.json").read_text(encoding="utf-8"))
        self.assertEqual(cli_state["conditions"], state["conditions"])
        self.assertEqual(cli_state["groups"], state["groups"])
        # 3. predict_requests called directly on the same files, read here with the csv module
        table = list(csv.reader(io.StringIO((directory / "expression.csv").read_text(encoding="utf-8"))))
        frame = eb.ExpressionFrame(table[0][1:], {r[0]: np.array(r[1:], dtype=np.float64) for r in table[1:]})
        samples = read_rows(directory / "samples.csv")
        lineage_of = {r["sample_code"]: r["tissue"] for r in samples}
        lines = [r["sample_code"] for r in samples if r["sample_type"] == "cell line"]
        doses = sorted({r["concentration"] for r in read_rows(directory / "plate-map.csv")
                        if r["compound"] == "CMPD-A"})
        self.assertEqual((len(lines), len(doses)), (12, 3))
        requests = [{"cell_id": cell, "compound_id": DRUG_A, "concentration": dose, "unit": "uM"}
                    for cell in lines for dose in doses]
        direct = {}
        for model in (E0, E1, E2):
            answers = eb.predict_requests(MODELS.paths[model], requests, frame, lineage_of)
            for request, answer in zip(requests, answers):
                self.assertIsNone(answer["problem"])
                key = (request["cell_id"], "CMPD-A", request["concentration"], model)
                direct[key] = float(answer["prediction"])
                self.assertEqual(app[key]["value"], direct[key], key)                # exact
                self.assertEqual(float(cli[key]["prediction"]), direct[key], key)
        self.assertEqual(len(direct), 108)
        scale = json.loads(ws.CANDIDATE_PATH.read_text(encoding="utf-8"))["lambda"]
        for dose in doses:
            mean = float(np.mean([direct[(cell, "CMPD-A", dose, E2)] for cell in lines]))
            for cell in lines:
                expected = mean + scale * (direct[(cell, "CMPD-A", dose, E2)] - mean)
                self.assertEqual(app[(cell, "CMPD-A", dose, SCALED)]["value"], expected)
        self.assertTrue(any(app[(lines[0], "CMPD-A", doses[0], E2)]["value"] != app[(cell, "CMPD-A", doses[0], E2)]
                            ["value"] for cell in lines[1:]))            # E2 differs between cells: a real comparison

    def test_command_line_example_and_refusals(self):
        out = self.dir / "example"
        done = self.run_cli("example", "--out", str(out))
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertEqual(sorted(p.name for p in out.iterdir()), sorted(ws.EXAMPLE_FILES))
        for name in ws.EXAMPLE_FILES:
            self.assertEqual((out / name).read_bytes(), (EXAMPLE / name).read_bytes(), name)
        with_values = self.write("plate-with-values.csv", PLATE_HEADER.strip() + ",value\n"
                                 "P1,A01,CL-01,CMPD-A,2.5,uM,120,,1,0.4\n")
        done = self.run_cli("predict", "--plate", str(with_values), "--out", str(self.dir / "refused"))
        self.assertEqual(done.returncode, 2)
        self.assertIn("unexpected column", done.stderr)
        done = self.run_cli("serve", "--host", "0.0.0.0")
        self.assertEqual(done.returncode, 2)
        self.assertIn("loopback only", done.stderr)


class CommittedExample(Case):
    """The files under examples/workspace are the synthetic example a fresh clone serves."""

    def test_committed_files_are_the_generated_synthetic_example(self):
        committed = ROOT / "examples" / "workspace"
        self.assertEqual(sorted(p.name for p in committed.iterdir() if p.suffix != ".md"), sorted(ws.EXAMPLE_FILES))
        for name in ws.EXAMPLE_FILES:
            if name.endswith(".sdf"):                               # 2D coordinates may differ by RDKit version
                self.assertEqual(wi.parse_drug_file(committed / name)["structure"]["parent_inchikey"],
                                 wi.parse_drug_file(EXAMPLE / name)["structure"]["parent_inchikey"])
            else:
                self.assertEqual((committed / name).read_bytes(), (EXAMPLE / name).read_bytes(), name)
        self.assertEqual(ws.example_dir(MODELS, WORK), committed)

    def test_committed_example_uses_coded_identifiers_and_opens_on_the_first_try(self):
        committed = ROOT / "examples" / "workspace"
        codes = [r["sample_code"] for r in read_rows(committed / "samples.csv")]
        self.assertEqual(codes, [f"CL-{i:02d}" for i in range(1, 13)] + ["PT-01"])
        self.assertTrue(all(r["donor_code"].startswith("D-") for r in read_rows(committed / "samples.csv")))
        header = (committed / "expression.csv").read_text(encoding="utf-8").splitlines()[0].split(",")[1:]
        self.assertTrue(all(g.startswith("DEMOG") for g in header))     # no real gene, no real model's gene list
        session = ws.load_example(self.session(), committed)
        rows = ws.prediction_rows(session.compute())
        self.assertEqual(sum(1 for r in rows if r["status"] == "predicted"), 144)
        self.assertTrue(session.acceptance["sealed_before_outcomes"])
        total = sum((committed / name).stat().st_size for name in ws.EXAMPLE_FILES)
        self.assertLess(total, 40_000)


class DisplayRecognitionApi(Case):
    """The six reproduced display-recognition defects, exercised through the real HTTP API with the same
    synthetic fixtures the module, CLI and browser walkthrough use."""

    DEFECTS = ROOT / "experiments" / "display-recognition-1" / "fixtures" / "defects"

    def _import(self, server, name):
        status, body = call(server, "POST", "/api/helios/display-recognition/import",
                            (self.DEFECTS / f"{name}.json").read_bytes())
        self.assertEqual(status, 200, body)
        return body

    @staticmethod
    def _states(matrix, column):
        return {row["candidate_id"]: row[column]["state"] for row in matrix["rows"]}

    def test_missing_null_and_wrongly_typed_fields(self):
        with serving() as server:
            m = self._import(server, "null_and_missing_fields")
            rna, disp = self._states(m, "rna"), self._states(m, "hla_display")
            for cid in ("G_NULL_m", "G_MISSING_m"):
                self.assertEqual((rna[cid], disp[cid]), ("unknown", "unknown"))
            self.assertEqual((rna["G_FALSE_m"], disp["G_FALSE_m"]), ("tested_not_detected", "tested_not_detected"))
            self.assertEqual((rna["G_TRUE_m"], disp["G_TRUE_m"]), ("detected", "detected"))
            m = self._import(server, "string_boolean")
            self.assertNotEqual(self._states(m, "hla_display").get("G_STR_m"), "detected")
            self.assertNotEqual(self._states(m, "hla_display").get("G_NUM_m"), "detected")
            rejected = {(r["candidate_id"], r["field"]) for r in m["rejected_records"]
                        if r["reason"] == "invalid_field_type"}
            self.assertLessEqual({("G_STR_m", "displayed"), ("G_STR_m", "gene_expressed"), ("G_NUM_m", "displayed"),
                                  ("G_OK_m", "autologous_recognition.mfi")}, rejected)

    def test_reading_needs_a_documented_interpretation(self):
        with serving() as server:
            m = self._import(server, "mfi_vs_reference")
            st = self._states(m, "autologous_recognition")
            for cid in ("R_ZERO_m", "R_EQUAL_m", "R_BELOW_m", "R_ABOVE_m"):
                self.assertEqual(st[cid], "measured_uninterpreted", cid)
            self.assertEqual(st["R_CALLED_m"], "detected")
            self.assertEqual(st["R_CONTRA_m"], "conflict")

    def test_upload_never_inherits_source_or_verification(self):
        with serving() as server:
            m = self._import(server, "no_source")
            self.assertFalse(m["source_declared"])
            self.assertIsNone(m["source"])
            for leak in ("Kalaora", "10.1158", "30209080", "Oncotarget"):
                self.assertNotIn(leak, json.dumps(m))
            m = self._import(server, "uploaded_12T_lookalike")
            self.assertEqual((m["case_id"], m["origin"]), ("12T", "upload"))
            self.assertIsNone(m["verified_against_reference"])
            self.assertIsNone(m["headline"])
            self.assertIn("id_collision_note", m)
            self.assertNotIn("Kalaora", json.dumps(m))
            status, bundled = call(server, "GET", "/api/helios/display-recognition")
            self.assertEqual(status, 200)
            self.assertEqual((bundled["origin"], bundled["verified_against_reference"]),
                             ("bundled_published_case", True))
            kinds = bundled["verification_summary"]["by_kind"]
            self.assertLessEqual({"state", "measurement", "source", "specimen", "attribution"}, set(kinds))
            self.assertEqual(bundled["verification_summary"]["disagreements"], 0)

    def test_published_case_index_and_unknown_case(self):
        with serving() as server:
            status, index = call(server, "GET", "/api/helios/display-recognition/cases")
            self.assertEqual(status, 200)
            keys = [c["key"] for c in index["cases"]]
            self.assertIn("12T", keys)
            for key in keys:
                status, m = call(server, "GET", f"/api/helios/display-recognition?case={key}")
                self.assertEqual(status, 200, key)
                self.assertTrue(m["verified_against_reference"], key)
            status, _ = call(server, "GET", "/api/helios/display-recognition?case=NOPE")
            self.assertEqual(status, 404)

    def test_further_published_cases_show_the_independent_comparison_not_a_hand_made_check(self):
        with serving() as server:
            status, index = call(server, "GET", "/api/helios/display-recognition/cases")
            keys = [c["key"] for c in index["cases"]]
            self.assertLessEqual({"12T", "4095", "4136", "Mel15"}, set(keys))
            status, first = call(server, "GET", "/api/helios/display-recognition?case=12T")
            self.assertEqual((first["reference_kind"], first["independent_comparison"]), ("hand_made", None))
            want = {"4095": (5, 5, 0), "4136": (20, 20, 2), "Mel15": (35, 35, 1)}
            for key, (agree, compared, differences) in want.items():
                status, m = call(server, "GET", f"/api/helios/display-recognition?case={key}")
                self.assertEqual(status, 200, key)
                self.assertEqual(m["reference_kind"], "regression_lock", key)
                ic = m["independent_comparison"]
                self.assertEqual((ic["cells_agree"], ic["cells_compared"], len(ic["discrepancies"])),
                                 (agree, compared, differences), key)
                self.assertIn("not predictive validation", ic["caveat"])
                self.assertIn("not expert review", ic["caveat"])
                for d in ic["discrepancies"]:
                    self.assertTrue(d["ruling"] and d["note"], (key, d))
            # untested recognition of the patient's own tumour stays unknown through the API
            rows = {r["candidate_id"]: r for r in m["rows"]}
            self.assertEqual(rows["AKAP6_M1482I"]["autologous_recognition"]["state"], "unknown")
            self.assertEqual(rows["SYTL4_S363F"]["autologous_recognition"]["state"], "detected")
            self.assertEqual(ic["first_pass"], {"cells_compared": 30, "cells_agree": 25, "discrepancies": 8})
            self.assertEqual(ic["corrected_after_first_pass"], 5)

    def test_malformed_upload_is_refused_not_crashed(self):
        with serving() as server:
            for body in (b"[1, 2]", b'{"case_id": "X", "patient": "P", "display": "oops"}',
                         b'{"case_id": "X", "patient": "P", "display": {"records": "oops"}}', b"{not json"):
                status, payload = call(server, "POST", "/api/helios/display-recognition/import", body)
                self.assertEqual(status, 400, body)
                self.assertIn("error", payload)


class EvidenceLibraryApi(Case):
    """The evidence library through the real HTTP API: sourced answers, plain abstention, refused bad input."""

    def test_overview_counts_and_evaluation(self):
        with serving() as server:
            status, o = call(server, "GET", "/api/helios/evidence")
            self.assertEqual(status, 200, o)
            lib = json.loads((ROOT / "experiments" / "evidence-library-1" / "library.json").read_text())
            self.assertEqual(o["counts"]["claims_added_and_verified"], len(lib["claims"]))
            self.assertEqual(sum(d["n"] for d in o["domains"]), len(lib["claims"]))
            self.assertIn("not evidence of predictive value", o["evaluation"]["caveat"])
            self.assertIn("NOT", o["prospective_benchmark_audit"]["headline"])
            # the held-out findings travel with the table, including the unflattering ones
            bench = json.loads((ROOT / "experiments" / "evidence-library-1" / "benchmark.json").read_text())
            row = next(r for r in o["evaluation"]["table"] if r["in_use"])
            used = next(m for m, v in bench["test"]["methods"].items() if v["label"] == row["method"])
            self.assertEqual(row["correct"], bench["test"]["methods"][used]["correct"])
            self.assertEqual(len(o["evaluation"]["table"]), len(bench["test"]["methods"]))
            self.assertTrue(any("showed an entry anyway" in f for f in o["evaluation"]["findings"]))
            self.assertTrue(any("scored twice" in f for f in o["evaluation"]["findings"]))

    def test_search_declines_and_says_why_when_the_question_names_something_the_entry_lacks(self):
        with serving() as server:
            status, r = call(server, "POST", "/api/helios/evidence/search",
                             json.dumps({"query": "Does loss of STK11 cause lung adenocarcinomas to resist PD-1 blockade?"}).encode())
            self.assertEqual(status, 200, r)
            self.assertTrue(r["abstained"])
            self.assertIn("STK11", r["reason"])
            self.assertIn("Nothing is inferred", r["reason"])
            for c in r["results"]:
                self.assertIn("statement_check", c)

    def test_search_answers_with_a_source_and_abstains_without_one(self):
        lib = json.loads((ROOT / "experiments" / "evidence-library-1" / "library.json").read_text())
        claim = next(c for c in lib["claims"] if c["source"]["database"] == "PubMed")
        with serving() as server:
            status, r = call(server, "POST", "/api/helios/evidence/search",
                             json.dumps({"query": claim["statement"]}).encode())
            self.assertEqual(status, 200, r)
            self.assertFalse(r["abstained"])
            top = r["results"][0]
            self.assertEqual(top["id"], claim["id"])
            self.assertEqual(top["pmid"], claim["source"]["pmid"])
            self.assertTrue(top["url"].endswith(claim["source"]["doi"]))
            self.assertTrue(top["limitations"] and top["quote"] and top["study_population"])
            status, r = call(server, "POST", "/api/helios/evidence/search",
                             json.dumps({"query": "What is the boiling point of tungsten carbide in a vacuum furnace?"}).encode())
            self.assertEqual(status, 200, r)
            self.assertTrue(r["abstained"])
            self.assertIn("Nothing is inferred", r["reason"])
            status, r = call(server, "POST", "/api/helios/evidence/search",
                             json.dumps({"query": claim["statement"], "domain": claim["domain"], "primary_only": True}).encode())
            self.assertEqual(status, 200, r)
            self.assertTrue(all(c["domain"] == claim["domain"] and c["is_primary_research"] for c in r["results"]))

    def test_bad_search_requests_are_refused(self):
        with serving() as server:
            for body in (b"{}", b'{"query": ""}', b'{"query": 7}', b"not json", b'["a"]',
                         json.dumps({"query": "x" * 601}).encode(),
                         json.dumps({"query": "tumor heterogeneity", "domain": "astrology"}).encode()):
                status, r = call(server, "POST", "/api/helios/evidence/search", body)
                self.assertEqual(status, 400, (body[:40], r))
                self.assertIn("error", r)


class ExpertReviewApi(Case):
    """Independent expert review page and routes (src/helios_review.py) on a synthetic benchmark."""

    def setUp(self):
        super().setUp()
        sys.path.insert(0, str(ROOT / "tests"))
        import helios_review as hrev
        import test_helios_review as tr
        self.hrev = hrev
        self.tmp_review = Path(tempfile.mkdtemp())
        self.review, _ = tr.synthetic_review(self.tmp_review)
        self.person = tr.PERSON
        self.supported = tr.SUPPORTED

    def tearDown(self):
        shutil.rmtree(self.tmp_review, ignore_errors=True)
        super().tearDown()

    def test_review_page_reaches_nothing_outside(self):
        import re
        page = (ROOT / "src" / "review.html").read_text(encoding="utf-8")
        self.assertEqual(re.findall(r"https?://", page), [])
        self.assertNotIn("@import", page)
        source = (ROOT / "src" / "helios_review.py").read_text(encoding="utf-8")
        for banned in ("urllib.request", "import requests", "http.client", "urlopen", "webbrowser"):
            self.assertNotIn(banned, source)
        with serving() as server:
            status, headers, body = call(server, "GET", "/review", raw=True)
            self.assertEqual(status, 200)
            self.assertIn("script-src 'nonce-", headers["Content-Security-Policy"])
            self.assertIn(b"Independent scientific review", body)

    def test_review_routes_blind_and_record(self):
        def auth(rid, code):
            return {"X-QHL-Workspace": "1", "X-QHL-Reviewer": rid, "X-QHL-Access-Code": code}
        with serving() as server:
            server.review = self.review
            q = self.review.packets.order[0]
            body = dict(self.person, reviewer_id="rev-a")
            self.assertEqual(call(server, "POST", "/api/review/register", body, headers={})[0], 403)
            status, reg = call(server, "POST", "/api/review/register", body)
            self.assertEqual(status, 200)
            code_a = reg["registered"]["access_code"]
            self.assertEqual(call(server, "POST", "/api/review/register", body)[0], 409)          # duplicate id
            self.review.verify_reviewer("rev-a", "Coordinator", "checked")
            status, st = call(server, "GET", "/api/review/state", headers=auth("rev-a", code_a))
            self.assertEqual(status, 200)
            self.assertTrue(st["me"]["verified"])
            self.assertNotIn("access_code_sha256", json.dumps(st))
            self.assertEqual(st["queue"][0], q)
            # without the access code: no identity, no packet, no recording
            self.assertIsNone(call(server, "GET", "/api/review/state?reviewer=rev-a")[1]["me"])
            self.assertEqual(call(server, "GET", f"/api/review/packet?reviewer=rev-a&qid={q}")[0], 401)
            self.assertEqual(call(server, "GET", f"/api/review/packet?qid={q}", headers=auth("rev-a", "guess"))[0], 401)
            self.assertEqual(call(server, "POST", "/api/review/submit",
                                  dict(self.supported, reviewer="rev-a", qid=q))[0], 401)
            status, view = call(server, "GET", f"/api/review/packet?qid={q}", headers=auth("rev-a", code_a))
            self.assertEqual(status, 200)
            self.assertNotIn("verdict", json.dumps(view["packet"]))
            status, rec = call(server, "POST", "/api/review/submit", dict(self.supported, qid=q),
                               headers=auth("rev-a", code_a))
            self.assertEqual(status, 200, rec)
            again = call(server, "POST", "/api/review/submit", dict(self.supported, qid=q, verdict="insufficient",
                                                                    directness=None, missing="x"),
                         headers=auth("rev-a", code_a))
            self.assertEqual(again[0], 409)                                                    # original is kept
            _, reg_b = call(server, "POST", "/api/review/register", dict(self.person, reviewer_id="rev-b"))
            code_b = reg_b["registered"]["access_code"]
            status, other = call(server, "GET", f"/api/review/packet?qid={q}", headers=auth("rev-b", code_b))
            self.assertIsNone(other["own_review"])                                               # independence
            self.assertNotIn("rev-a", json.dumps(other))
            self.assertEqual(call(server, "GET", "/api/review/disagreements", headers=auth("rev-b", code_b))[1],
                             {"disagreements": []})
            status, hist = call(server, "GET", "/api/review/history")
            self.assertTrue(hist["chain"]["ok"])
            self.assertIn(rec["recorded"], [e["hash"] for e in hist["events"]])
            self.assertNotIn("rev-a", json.dumps(hist))                                         # roles only
            status, ag = call(server, "GET", "/api/review/agreement")
            self.assertEqual(status, 200)
            self.assertTrue(ag["withheld"])                                                     # too few units
            self.assertEqual(call(server, "GET", "/api/review/keys")[0], 404)                  # no automated keys
            self.assertEqual(call(server, "POST", "/api/review/assign", {"qid": q})[0], 404)   # coordinator: CLI only

    def test_review_reports_missing_material(self):
        import functools
        with serving() as server:
            server.review = self.hrev.Review(self.tmp_review / "other")
            real = self.hrev.hi.Ctx
            with mock.patch.object(self.hrev.hi, "Ctx", functools.partial(real, build=self.tmp_review / "missing")):
                status, payload = call(server, "GET", "/api/review/state")
            self.assertEqual(status, 503, payload)
            self.assertIn("consistent judging inputs", payload["error"])


class EvidenceLibrary2(unittest.TestCase):
    """Biology tab: interpret a question for a selected specimen (src/helios_evidence2.py)."""

    LIB2 = ROOT / "experiments" / "evidence-library-2"

    def setUp(self):
        if not (self.LIB2 / "model.json").exists():
            self.skipTest("evidence library 2 has no trained model in this checkout")

    def _tumour_claim(self):
        lib = json.loads((self.LIB2 / "library.json").read_text())
        return next(c for c in lib["claims"] if c["split"] == "dev" and c["source"]["database"] == "PubMed"
                    and c["context"]["specimen"] == "tumor_tissue" and c["context"]["evidence_system"] == "human_patients")

    def test_overview_reports_library_status_and_rule(self):
        with serving() as server:
            status, o = call(server, "GET", "/api/helios/evidence2")
            self.assertEqual(status, 200, o)
            self.assertGreaterEqual(o["counts"]["claims"], 1000)
            self.assertIn("reason", o["status"])
            self.assertTrue(any(sp["value"] == "blood_cells" for sp in o["specimens"]))
            if o["status"]["verdict_method"] is None:
                self.assertIn("verdict", o["status"]["reason"])

    def test_answer_lays_out_evidence_sources_and_missing_information(self):
        claim = self._tumour_claim()
        with serving() as server:
            status, r = call(server, "POST", "/api/helios/evidence2/interpret",
                             json.dumps({"question": claim["statement"], "specimen": "tumor_tissue"}).encode())
            self.assertEqual(status, 200, r)
            for key in ("plain_answer", "supporting", "contradicting", "related_other_context", "missing_information",
                        "measured_or_inferred", "research_use_only", "verdict_status"):
                self.assertIn(key, r)
            for card in r["supporting"] + r["related_other_context"]:
                self.assertTrue(card["url"].startswith("https://"))
                self.assertTrue(card["quote"] and card["study_population"] and card["limitations"])

    def test_tumour_evidence_never_answers_a_blood_question(self):
        claim = self._tumour_claim()
        with serving() as server:
            status, r = call(server, "POST", "/api/helios/evidence2/interpret",
                             json.dumps({"question": claim["statement"], "specimen": "blood_cells"}).encode())
            self.assertEqual(status, 200, r)
            used = {c.get("id") for c in r["supporting"]}
            self.assertNotIn(claim["id"], used)
            for c in r["supporting"]:
                self.assertTrue(c["applies"], c["id"])
                self.assertNotEqual(c["context"]["specimen"], "tumor_tissue", c["id"])
            for c in r["related_other_context"]:
                self.assertFalse(c["applies"])
                self.assertTrue(c["applicability"])

    def test_bad_interpret_requests_are_refused(self):
        with serving() as server:
            for body in (b"{}", b'{"question": ""}', b'{"question": 7}', b"not json", b'["a"]',
                         json.dumps({"question": "x" * 601}).encode(),
                         json.dumps({"question": "PD-1 on T cells", "specimen": "saliva"}).encode(),
                         json.dumps({"question": "PD-1 on T cells", "conclusion": 5}).encode()):
                status, r = call(server, "POST", "/api/helios/evidence2/interpret", body)
                self.assertEqual(status, 400, (body[:40], r))
                self.assertIn("error", r)


class EvidenceLibrary2Retrieve(unittest.TestCase):
    """Biology tab: model-free structured literature retrieval (Part 7). Unlike interpret, this must work in a
    clean checkout with no trained model, so these tests never skip."""

    def test_retrieve_returns_structured_sourced_cards_without_a_trained_model(self):
        with serving() as server:
            status, r = call(server, "POST", "/api/helios/evidence2/retrieve",
                             json.dumps({"question": "neoantigen T-cell recognition in melanoma",
                                         "specimen": "tumor_tissue", "k": 6}).encode())
            self.assertEqual(status, 200, r)
            for key in ("applicable_evidence", "related_other_context", "cohort_overlap",
                        "response_phenomena_key", "ranking_separation", "no_verdict_note", "research_use_only"):
                self.assertIn(key, r)
            self.assertFalse(r["ranking_separation"]["literature_in_ranking"])
            cards = r["applicable_evidence"] + r["related_other_context"]
            self.assertTrue(cards)
            for card in cards:
                self.assertNotIn("verdict", card)       # retrieval + display only, no supported/contradicted claim
                self.assertTrue(card["url"].startswith("https://"))
                s = card["science"]
                for f in ("cancer_type", "study_population", "n_patients", "endpoint_or_assay",
                          "quantitative_finding", "limitations", "response_phenomena"):
                    self.assertIn(f, s)

    def test_retrieve_separates_applicable_from_other_context(self):
        with serving() as server:
            status, r = call(server, "POST", "/api/helios/evidence2/retrieve",
                             json.dumps({"question": "peripheral blood T-cell responses after vaccination",
                                         "specimen": "blood_cells", "k": 6}).encode())
            self.assertEqual(status, 200, r)
            for c in r["applicable_evidence"]:
                self.assertTrue(c["applies"], c.get("id"))
            for c in r["related_other_context"]:
                self.assertFalse(c["applies"])
                self.assertTrue(c["applicability"])

    def test_bad_retrieve_requests_are_refused(self):
        with serving() as server:
            for body in (b"{}", b'{"question": ""}', b'{"question": 7}', b"not json", b'["a"]',
                         json.dumps({"question": "x" * 601}).encode(),
                         json.dumps({"question": "PD-1 on T cells", "specimen": "saliva"}).encode(),
                         json.dumps({"question": "PD-1 on T cells", "k": 0}).encode(),
                         json.dumps({"question": "PD-1 on T cells", "k": 99}).encode()):
                status, r = call(server, "POST", "/api/helios/evidence2/retrieve", body)
                self.assertEqual(status, 400, (body[:40], r))
                self.assertIn("error", r)


if __name__ == "__main__":
    unittest.main(verbosity=1)
