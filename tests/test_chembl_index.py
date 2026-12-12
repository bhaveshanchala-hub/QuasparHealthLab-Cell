#!/usr/bin/env python3
"""Synthetic tests for the ChEMBL compound index: no real ChEMBL file, no network."""

import json
import sqlite3
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import chembl_index as ci  # noqa: E402

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
CAFFEINE = "Cn1c(=O)c2c(ncn2C)n(C)c1=O"
IBUPROFEN = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"


def fake_chembl(path):
    """A miniature ChEMBL with three parents: one measured and supported, one measured only, one catalog only."""
    db = sqlite3.connect(path)
    db.executescript("""
      CREATE TABLE version (name TEXT, creation_date TEXT, comments TEXT);
      CREATE TABLE molecule_dictionary (molregno INTEGER PRIMARY KEY, pref_name TEXT, chembl_id TEXT, max_phase REAL,
                                        molecule_type TEXT);
      CREATE TABLE compound_structures (molregno INTEGER, standard_inchi_key TEXT, canonical_smiles TEXT);
      CREATE TABLE molecule_hierarchy (molregno INTEGER, parent_molregno INTEGER, active_molregno INTEGER);
      CREATE TABLE molecule_synonyms (molregno INTEGER, syn_type TEXT, molsyn_id INTEGER, synonyms TEXT);
      CREATE TABLE assays (assay_id INTEGER, tid INTEGER, cell_id INTEGER, assay_type TEXT);
      CREATE TABLE activities (activity_id INTEGER, assay_id INTEGER, doc_id INTEGER, molregno INTEGER,
                               pchembl_value REAL, data_validity_comment TEXT);
      CREATE TABLE target_dictionary (tid INTEGER, target_type TEXT, organism TEXT);
      CREATE TABLE docs (doc_id INTEGER, doc_type TEXT);
      CREATE TABLE cell_dictionary (cell_id INTEGER, cell_source_organism TEXT);
      CREATE TABLE drug_mechanism (molregno INTEGER, mechanism_of_action TEXT);
    """)
    keys = {s: ci.parent_inchikey(s) for s in (ASPIRIN, CAFFEINE, IBUPROFEN)}
    db.execute("INSERT INTO version VALUES ('ChEMBL_TEST', '2026-01-01', '')")
    rows = [(1, "ASPIRIN", "CHEMBL25", 4, ASPIRIN), (2, "CAFFEINE", "CHEMBL113", 4, CAFFEINE),
            (3, "IBUPROFEN", "CHEMBL521", 4, IBUPROFEN), (4, "ASPIRIN SODIUM", "CHEMBL9999", 4, ASPIRIN)]
    for m, name, cid, phase, smi in rows:
        db.execute("INSERT INTO molecule_dictionary VALUES (?,?,?,?, 'Small molecule')", (m, name, cid, phase))
        db.execute("INSERT INTO compound_structures VALUES (?,?,?)", (m, keys[smi], smi))
    db.execute("INSERT INTO molecule_hierarchy VALUES (4, 1, 1)")          # the salt's parent is aspirin
    db.execute("INSERT INTO molecule_synonyms VALUES (1, 'INN', 1, 'acetylsalicylic acid')")
    db.executemany("INSERT INTO target_dictionary VALUES (?,?,?)",
                   [(10, "SINGLE PROTEIN", "Homo sapiens"), (11, "CELL-LINE", "Homo sapiens")])
    db.executemany("INSERT INTO docs VALUES (?,?)", [(100, "PUBLICATION"), (101, "DATASET")])
    db.executemany("INSERT INTO cell_dictionary VALUES (?,?)", [(7, "Homo sapiens")])
    db.executemany("INSERT INTO assays VALUES (?,?,?,?)", [(1000, 10, None, "B"), (1001, 11, 7, "F")])
    db.executemany("INSERT INTO activities VALUES (?,?,?,?,?,?)", [
        (1, 1000, 100, 1, 6.5, None),          # aspirin: published potency on a human protein
        (2, 1001, 101, 4, None, None),         # aspirin salt: a human cell-line activity (rolls up to the parent)
        (3, 1000, 100, 2, 5.0, "Outside typical range"),   # caffeine: flagged, ignored
        (4, 1001, 101, 3, None, None)])        # ibuprofen: cell-line activity only
    db.execute("INSERT INTO drug_mechanism VALUES (1, 'Cyclooxygenase inhibitor')")
    db.commit()
    db.close()
    return keys


class IndexTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        tmp = Path(cls.tmp.name)
        cls.keys = keys = fake_chembl(tmp / "src.db")
        cls._measured, cls._support = ci.qhl_measured, ci.qhl_support
        ci.qhl_measured = lambda root=None: {
            keys[ASPIRIN][:14]: [("RELEASE A", "A:1", "aspirin", keys[ASPIRIN])],
            keys[CAFFEINE][:14]: [("RELEASE A", "A:2", "caffeine", keys[CAFFEINE])]}
        ci.qhl_support = lambda root=None: {keys[ASPIRIN][:14]: [("model X", "A:1; doses (uM): 1, 10")]}
        cls.index = tmp / "index.sqlite"
        ci.build(source=tmp / "src.db", target=cls.index, log=lambda *a: None)
        cls.db = ci.connect(cls.index)

    @classmethod
    def tearDownClass(cls):
        ci.qhl_measured, ci.qhl_support = cls._measured, cls._support
        cls.db.close()
        cls.tmp.cleanup()

    def test_three_kinds_of_support_stay_apart(self):
        r = ci.lookup("aspirin", db=self.db)
        self.assertEqual(r["query_kind"], "name")
        self.assertTrue(r["summary"]["published_target_or_mechanism_evidence"])
        self.assertTrue(r["summary"]["human_cell_measurements_published_in_chembl"])   # via the salt
        self.assertTrue(r["summary"]["human_cell_measurements_in_qhl_releases"])
        self.assertTrue(r["summary"]["qhl_prediction_support"])
        self.assertIsNotNone(r["qhl_prediction_support"]["prediction"])

    def test_measured_without_training_earns_no_prediction(self):
        r = ci.lookup("CHEMBL113", db=self.db)
        self.assertTrue(r["summary"]["human_cell_measurements_in_qhl_releases"])
        self.assertFalse(r["summary"]["qhl_prediction_support"])
        self.assertFalse(r["summary"]["published_target_or_mechanism_evidence"])   # flagged activity ignored
        self.assertIsNone(r["qhl_prediction_support"]["prediction"])
        self.assertEqual(r["qhl_prediction_support"]["reason"], ci.NO_PREDICTION)

    def test_catalog_entry_alone_earns_no_prediction(self):
        r = ci.lookup(IBUPROFEN, db=self.db)                       # by structure
        self.assertEqual(r["query_kind"], "structure")
        self.assertEqual(r["chembl_matches"][0]["chembl_id"], "CHEMBL521")
        self.assertTrue(r["summary"]["human_cell_measurements_published_in_chembl"])
        self.assertFalse(r["summary"]["human_cell_measurements_in_qhl_releases"])
        self.assertIsNone(r["qhl_prediction_support"]["prediction"])

    def test_identifiers_resolve(self):
        self.assertEqual(ci.lookup(self.keys[ASPIRIN], db=self.db)["query_kind"], "inchikey")
        self.assertEqual(ci.lookup(self.keys[ASPIRIN][:14], db=self.db)["query_kind"], "connectivity")
        self.assertEqual(ci.lookup("A:2", db=self.db)["query_kind"], "qhl_source_id")
        self.assertEqual(ci.lookup("no such thing", db=self.db)["chembl_match_count"], 0)

    def test_coverage_intersection(self):
        cov = ci.coverage(db=self.db)
        self.assertEqual(cov["searchable"]["molecules"], 4)
        self.assertEqual(cov["searchable"]["distinct_parent_connectivity_blocks"], 3)
        cells = {(r["published_target_or_mechanism_evidence"], r["human_cell_measurements_in_qhl_releases"],
                  r["qhl_prediction_support"]): r["parent_connectivity_blocks"] for r in cov["intersection"]}
        self.assertEqual(cells[(True, True, True)], 1)       # aspirin
        self.assertEqual(cells[(False, True, False)], 1)     # caffeine
        self.assertEqual(cells[(False, False, False)], 1)    # ibuprofen
        self.assertEqual(sum(cells.values()), 3)

    def test_support_without_measurement_is_refused(self):
        self.db.close()
        db = sqlite3.connect(self.index)
        db.execute("INSERT INTO support VALUES ('ZZZZZZZZZZZZZZ', 'model Y', 'x')")
        db.commit()
        try:
            with self.assertRaises(AssertionError):
                ci.coverage(db=db)
        finally:
            db.execute("DELETE FROM support WHERE connectivity = 'ZZZZZZZZZZZZZZ'")
            db.commit()
            db.close()
            type(self).db = ci.connect(self.index)

    def test_refresh_rewrites_only_the_qhl_tables(self):
        before = self.db.execute("SELECT COUNT(*) FROM molecules").fetchone()[0]
        self.db.close()
        saved = ci.qhl_support
        ci.qhl_support = lambda root=None: {}
        try:
            self.assertEqual(ci.refresh_qhl(self.index, log=lambda *a: None), {"measured": 2, "support": 0})
            db = ci.connect(self.index)
            self.assertEqual(db.execute("SELECT COUNT(*) FROM molecules").fetchone()[0], before)
            self.assertIsNone(ci.lookup("aspirin", db=db)["qhl_prediction_support"]["prediction"])
            db.close()
        finally:
            ci.qhl_support = saved
            ci.refresh_qhl(self.index, log=lambda *a: None)
            type(self).db = ci.connect(self.index)

    def test_cell_state_support_follows_the_coverage_rule(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "experiments" / "tahoe-cell-state-1").mkdir(parents=True)
            (root / "experiments" / "tahoe-cell-state-1" / "frozen-checkpoint.json").write_text(json.dumps({
                "treatments": [{"drug": "Aspirin", "dose_uM": 5.0, "conditions": 40},
                               {"drug": "Caffeine", "dose_uM": 5.0, "conditions": 4}],
                "cell_lines": [{"cell_line": "L1"}, {"cell_line": "L2"}]}))
            import tahoe_release as tr
            meta = root / "meta"
            meta.mkdir()
            import pyarrow as pa
            import pyarrow.parquet as pq
            pq.write_table(pa.table({"drug": ["Aspirin", "Caffeine "], "canonical_smiles": [ASPIRIN, CAFFEINE]}),
                           meta / "drug_metadata.parquet")
            saved = tr.META_DIR
            tr.META_DIR = meta
            try:
                support = type(self)._support(root)
            finally:
                tr.META_DIR = saved
            self.assertEqual(set(support), {self.keys[ASPIRIN][:14]})
            model, detail = support[self.keys[ASPIRIN][:14]][0]
            self.assertIn("cell-state checkpoint 1", model)
            self.assertIn("doses (uM): 5", detail)
            self.assertIn("2 Tahoe-100M lines", detail)

    def test_fetch_keeps_the_database_only_when_the_archive_checksum_matches(self):
        import hashlib
        import io
        import tarfile
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w:gz") as tar:
            for name, data in (("chembl_37/chembl_37_sqlite/chembl_37.db", b"database"),
                               ("chembl_37/chembl_37_sqlite/INSTALL", b"notes")):
                info = tarfile.TarInfo(name)
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
        blob = buf.getvalue()
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "chembl_37.db"
            saved = ci.ARCHIVE_SHA256
            try:
                ci.ARCHIVE_SHA256 = hashlib.sha256(blob).hexdigest()
                ci.fetch(target, url="x", opener=lambda u: io.BytesIO(blob), log=lambda *a: None)
                self.assertEqual(target.read_bytes(), b"database")
                target.unlink()
                ci.ARCHIVE_SHA256 = "0" * 64
                with self.assertRaises(ValueError):
                    ci.fetch(target, url="x", opener=lambda u: io.BytesIO(blob), log=lambda *a: None)
                self.assertFalse(target.exists())
                self.assertFalse(Path(str(target) + ".part").exists())
            finally:
                ci.ARCHIVE_SHA256 = saved

    def test_ambiguous_smiles_is_not_a_structure(self):
        self.assertIsNone(ci.parent_inchikey(ASPIRIN + ", " + CAFFEINE))
        self.assertEqual(ci.parent_inchikey(ASPIRIN + ", " + ASPIRIN), self.keys[ASPIRIN])
        self.assertEqual(ci.parent_inchikey("[Na+].CC(=O)Oc1ccccc1C(=O)[O-]")[:14], self.keys[ASPIRIN][:14])


if __name__ == "__main__":
    unittest.main()
