#!/usr/bin/env python3
"""A local, searchable ChEMBL compound index that keeps three kinds of support apart.

    python src/chembl_index.py fetch              # ChEMBL 37 SQLite release, archive sha256 verified (~30 GB)
    python src/chembl_index.py build              # the local index (about 0.8 GB)
    python src/chembl_index.py lookup "abemaciclib"
    python src/chembl_index.py lookup CHEMBL3301610
    python src/chembl_index.py lookup "CC(C)n1c(C)nc2cc(F)cc(-c3nc(Nc4ccc(CN5CCN(CC)CC5)cn4)ncc3F)c21"
    python src/chembl_index.py coverage           # the intersection table (aggregate counts only)
    python src/chembl_index.py refresh-qhl        # after a new QHL checkpoint: rewrite only the QHL tables

For every structure a lookup reports, separately:

1. Published evidence in ChEMBL: activities, assays and documents; potency
   measurements (pChEMBL) against protein targets; curated mechanisms; and
   ChEMBL assays run in human cell lines. This is what others have measured
   and published. It is evidence about the compound, not a QHL measurement.
2. Matching human-cell measurements in QHL's releases: whether the same
   structure (parent connectivity) was measured in PRISM Repurposing 19Q4,
   GDSC2 8.5 or Tahoe-100M, with the source identifiers.
3. QHL prediction support: whether a frozen QHL model was trained on this
   compound (viability checkpoints 0.3.0 on PRISM; the cell-state checkpoint
   on Tahoe-100M) and at which doses.

A catalog entry alone never earns a cell-response prediction: without
measured QHL training data for that compound, ``prediction`` is null and
the reason says so. Lookups run locally; a query (a name, an identifier or
a structure) is never sent to an outside service.

ChEMBL is CC BY-SA 3.0 (EMBL-EBI); cite Mendez et al., Nucleic Acids Res.
2019;47:D930-D940, keep ChEMBL IDs and show the release (ChEMBL 37). The
index stays in .data-cache/chembl-37; only aggregate counts are committed.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sqlite3
import sys
from collections import Counter, OrderedDict, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / ".data-cache" / "chembl-37"
SOURCE_DB = CACHE / "chembl_37.db"
INDEX_DB = CACHE / "qhl-chembl-37-index.sqlite"
EXP_DIR = ROOT / "experiments" / "chembl-index-1"
COVERAGE_PATH = EXP_DIR / "coverage.json"
RELEASE = "ChEMBL 37"
RELEASE_URL = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/"
ARCHIVE = "chembl_37_sqlite.tar.gz"
ARCHIVE_SHA256 = "33c203740555f96067710cdfc1c3c55d890660e5908ec5cbf5817492c290d281"
LICENSE = "CC BY-SA 3.0"
CITATION = ("Mendez D, et al. ChEMBL: towards direct deposition of bioassay data. Nucleic Acids Res. "
            "2019;47(D1):D930-D940. doi:10.1093/nar/gky1075")
INDEX_FORMAT = "qhl-chembl-index/1"
PROTEIN_TARGETS = ("SINGLE PROTEIN", "PROTEIN COMPLEX", "PROTEIN FAMILY", "PROTEIN-PROTEIN INTERACTION",
                   "CHIMERIC PROTEIN", "SELECTIVITY GROUP", "PROTEIN COMPLEX GROUP", "PROTEIN NUCLEIC-ACID COMPLEX")
INCHIKEY = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
CONNECTIVITY = re.compile(r"^[A-Z]{14}$")
CHEMBL_ID = re.compile(r"^CHEMBL\d+$", re.I)
NO_PREDICTION = ("no QHL model was trained on measurements of this compound; a catalog entry alone does not "
                 "earn a cell-response prediction")


def utc_now():
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


# --------------------------------------------------------------------------- structures

def parent_inchikey(smiles: str):
    """Standard InChIKey of the largest organic fragment of a SMILES (salts and solvents removed).

    A release may list several SMILES for one identifier, comma-separated. They count as one structure
    only when they give the same parent key; otherwise the identifier is ambiguous and this returns None."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem.MolStandardize import rdMolStandardize
    RDLogger.DisableLog("rdApp.*")
    keys = set()
    for part in [s.strip() for s in (smiles or "").split(",") if s.strip()]:
        mol = Chem.MolFromSmiles(part)
        if mol is None:
            return None
        mol = rdMolStandardize.LargestFragmentChooser(preferOrganic=True).choose(mol)
        key = Chem.MolToInchiKey(mol)
        if not (key and INCHIKEY.match(key)):
            return None
        keys.add(key)
    return keys.pop() if len(keys) == 1 else None


# --------------------------------------------------------------------------- QHL releases (measured and supported)

def qhl_measured(root=ROOT):
    """Compounds measured in human cells in QHL's releases: {connectivity: [(release, source id, name, key)]}."""
    out = defaultdict(list)
    # PRISM Repurposing secondary 19Q4: every screen in the treatment file (HTS002, the frozen viability models'
    # training screen, and the smaller MTS005, MTS006 and MTS010 screens). The dataset coverage report counts
    # HTS002 alone, so its PRISM compound count is smaller.
    path = root / ".data-cache" / "prism-19q4" / "secondary-screen-replicate-collapsed-treatment-info.csv"
    if path.exists():
        seen, screens = {}, defaultdict(set)
        with open(path, newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                screens[r["broad_id"]].add(r.get("screen_id") or "")
                if r["broad_id"] not in seen:
                    seen[r["broad_id"]] = (r["name"], r["smiles"])
        label = "PRISM Repurposing 19Q4 secondary (" + ", ".join(sorted({x for v in screens.values() for x in v
                                                                          if x})) + ")"
        for broad, (name, smiles) in seen.items():
            key = parent_inchikey(smiles)
            if key:
                out[key[:14]].append((label, broad, f"{name} [{', '.join(sorted(screens[broad]))}]", key))
    # GDSC2 8.5: the release has names only; structures were resolved from PubChem by name and synonyms
    # (experiments/gdsc2-external-test-1/compound-identity.csv). Only single, non-conflicting structures count.
    path = root / "experiments" / "gdsc2-external-test-1" / "compound-identity.csv"
    if path.exists():
        with open(path, newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                key = r.get("gdsc_parent_inchikey") or ""
                if r.get("gdsc_structure_status") == "resolved" and INCHIKEY.match(key):
                    out[key[:14]].append(("GDSC2 8.5", "GDSC:" + r["gdsc_drug_id"], r["gdsc_name"], key))
    # Tahoe-100M (drug_metadata canonical SMILES)
    sys.path.insert(0, str(root / "src"))
    import tahoe_release as tr
    path = tr.META_DIR / "drug_metadata.parquet"
    if path.exists():
        import pyarrow.parquet as pq
        for r in pq.read_table(path).to_pylist():
            key = parent_inchikey(r.get("canonical_smiles") or "")
            if key:
                out[key[:14]].append(("Tahoe-100M", "Tahoe:" + r["drug"].strip(), r["drug"].strip(), key))
    return out


MIN_CELL_STATE_CONDITIONS = 5     # experiments/tahoe-cell-state-1/plan.json, eligibility.minimum_training_conditions


def qhl_support(root=ROOT):
    """Compounds a frozen QHL model was trained on: {connectivity: [(model, detail)]}."""
    out = defaultdict(list)
    sys.path.insert(0, str(root / "src"))
    prism_keys = {}
    path = root / ".data-cache" / "prism-19q4" / "secondary-screen-replicate-collapsed-treatment-info.csv"
    doses = defaultdict(set)
    if path.exists():
        with open(path, newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                prism_keys.setdefault(r["broad_id"], r["smiles"])
                try:
                    doses[r["broad_id"]].add(float(r["dose"]))
                except ValueError:
                    pass
    manifest = root / ".data-cache" / "checkpoints" / "qhl-hts002-equation-candidate-0.3.0-E2_expression" / "manifest.json"
    if manifest.exists():
        for c in json.loads(manifest.read_text(encoding="utf-8"))["compounds"]:
            key = parent_inchikey(prism_keys.get(c["broad_id"], ""))
            if key:
                out[key[:14]].append(("viability checkpoints 0.3.0 (E0, E1, E2, E3a; PRISM-trained)",
                                      f"{c['broad_id']}; PRISM doses (uM): "
                                      + ", ".join(f"{d:g}" for d in sorted(doses.get(c["broad_id"], ())))))
    ck = root / "experiments" / "tahoe-cell-state-1" / "frozen-checkpoint.json"
    if ck.exists():
        import pyarrow.parquet as pq
        import tahoe_release as tr
        smiles = {r["drug"].strip(): r.get("canonical_smiles") or ""
                  for r in pq.read_table(tr.META_DIR / "drug_metadata.parquet").to_pylist()}
        frozen = json.loads(ck.read_text(encoding="utf-8"))
        by_drug = defaultdict(list)
        for t in frozen["treatments"]:
            if t["conditions"] >= MIN_CELL_STATE_CONDITIONS:      # the plan's coverage rule for a prediction
                by_drug[t["drug"]].append(t["dose_uM"])
        n_lines = len(frozen.get("cell_lines", ()))
        verdict = _cell_state_verdict(root)
        for drug, ds in by_drug.items():
            key = parent_inchikey(smiles.get(drug, ""))
            if key:
                out[key[:14]].append(("cell-state checkpoint 1 (M1, M2; Tahoe-100M-trained)",
                                      f"Tahoe:{drug}; doses (uM): " + ", ".join(f"{d:g}" for d in sorted(ds))
                                      + f"; cycling-fraction change in the checkpoint's {n_lines} Tahoe-100M lines"
                                      + verdict))
    return out


def _cell_state_verdict(root=ROOT):
    """The held-out benchmark next to the support, so support is never read as accuracy."""
    path = root / "experiments" / "tahoe-cell-state-1" / "result.json"
    if not path.exists():
        return ""
    p = json.loads(path.read_text(encoding="utf-8")).get("primary", {})
    mae = {m: (p.get(m) or {}).get("value") for m in ("M0_no_change", "M1_drug_dose", "M2_drug_dose_composition")}
    if None in mae.values():
        return ""
    best = min(mae["M0_no_change"], mae["M1_drug_dose"])
    beats = mae["M2_drug_dose_composition"] < best
    return (f"; held-out benchmark (development): M2 {mae['M2_drug_dose_composition']:.2f} pp, drug and dose "
            f"{mae['M1_drug_dose']:.2f} pp, no change {mae['M0_no_change']:.2f} pp mean absolute error; "
            + ("M2 beats both baselines" if beats else "the models do not beat the no-change baseline"))


# --------------------------------------------------------------------------- build

EVIDENCE_SQL = """
WITH fam AS (SELECT molregno, COALESCE(parent_molregno, molregno) AS parent FROM molecule_hierarchy),
act AS (
  SELECT COALESCE(f.parent, a.molregno) AS parent, a.activity_id, a.assay_id, a.doc_id, a.pchembl_value,
         s.tid, t.target_type, t.organism, d.doc_type, s.cell_id, c.cell_source_organism, s.assay_type
  FROM activities a
  JOIN assays s ON s.assay_id = a.assay_id
  LEFT JOIN target_dictionary t ON t.tid = s.tid
  LEFT JOIN docs d ON d.doc_id = a.doc_id
  LEFT JOIN cell_dictionary c ON c.cell_id = s.cell_id
  LEFT JOIN fam f ON f.molregno = a.molregno
  WHERE a.data_validity_comment IS NULL OR a.data_validity_comment = 'Manually validated'
)
SELECT parent,
  COUNT(*) AS n_activities,
  COUNT(DISTINCT assay_id) AS n_assays,
  COUNT(DISTINCT doc_id) AS n_documents,
  SUM(doc_type = 'PUBLICATION') AS n_published_activities,
  SUM(pchembl_value IS NOT NULL AND target_type IN ({protein})) AS n_target_potency,
  SUM(pchembl_value IS NOT NULL AND target_type IN ({protein}) AND doc_type = 'PUBLICATION') AS n_published_target_potency,
  COUNT(DISTINCT CASE WHEN pchembl_value IS NOT NULL AND target_type IN ({protein}) THEN tid END) AS n_targets,
  COUNT(DISTINCT CASE WHEN pchembl_value IS NOT NULL AND target_type IN ({protein}) AND organism = 'Homo sapiens'
                      THEN tid END) AS n_human_targets,
  SUM((cell_source_organism = 'Homo sapiens') OR (target_type = 'CELL-LINE' AND organism = 'Homo sapiens'))
      AS n_human_cell_activities,
  COUNT(DISTINCT CASE WHEN cell_source_organism = 'Homo sapiens' THEN cell_id
                      WHEN target_type = 'CELL-LINE' AND organism = 'Homo sapiens' THEN -tid END) AS n_human_cell_lines
FROM act GROUP BY parent
"""


def build(source=SOURCE_DB, target=INDEX_DB, log=print):
    if not Path(source).exists():
        raise FileNotFoundError(f"{source}: fetch {RELEASE_URL}{ARCHIVE} (sha256 {ARCHIVE_SHA256}) first")
    src = sqlite3.connect(f"file:{source}?mode=ro", uri=True)
    src.execute("PRAGMA cache_size = -1000000")          # 1 GB page cache for the activity scan
    src.execute("PRAGMA temp_store = FILE")
    tmp = Path(str(target) + ".tmp")
    if tmp.exists():
        tmp.unlink()
    out = sqlite3.connect(tmp)
    out.executescript("""
      CREATE TABLE molecules (chembl_id TEXT PRIMARY KEY, molregno INTEGER, parent_molregno INTEGER,
        parent_chembl_id TEXT, inchikey TEXT, connectivity TEXT, smiles TEXT, pref_name TEXT, max_phase REAL,
        molecule_type TEXT);
      CREATE TABLE evidence (parent_molregno INTEGER PRIMARY KEY, n_activities INTEGER, n_assays INTEGER,
        n_documents INTEGER, n_published_activities INTEGER, n_target_potency INTEGER,
        n_published_target_potency INTEGER, n_targets INTEGER, n_human_targets INTEGER,
        n_human_cell_activities INTEGER, n_human_cell_lines INTEGER, n_mechanisms INTEGER, mechanisms TEXT);
      CREATE TABLE names (name TEXT, chembl_id TEXT);
      CREATE TABLE measured (connectivity TEXT, release TEXT, source_id TEXT, source_name TEXT, inchikey TEXT);
      CREATE TABLE support (connectivity TEXT, model TEXT, detail TEXT);
      CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
    """)
    log("molecules ...")
    rows = src.execute("""
      SELECT m.chembl_id, m.molregno, COALESCE(h.parent_molregno, m.molregno), p.chembl_id, s.standard_inchi_key,
             s.canonical_smiles, m.pref_name, m.max_phase, m.molecule_type
      FROM molecule_dictionary m
      LEFT JOIN compound_structures s ON s.molregno = m.molregno
      LEFT JOIN molecule_hierarchy h ON h.molregno = m.molregno
      LEFT JOIN molecule_dictionary p ON p.molregno = COALESCE(h.parent_molregno, m.molregno)""")
    out.executemany("INSERT INTO molecules VALUES (?,?,?,?,?,?,?,?,?,?)",
                    ((r[0], r[1], r[2], r[3], r[4], r[4][:14] if r[4] else None, r[5], r[6], r[7], r[8]) for r in rows))
    log("names ...")
    out.executemany("INSERT INTO names VALUES (?,?)", ((n.lower(), c) for n, c in src.execute(
        "SELECT pref_name, chembl_id FROM molecule_dictionary WHERE pref_name IS NOT NULL")))
    out.executemany("INSERT INTO names VALUES (?,?)", ((n.lower(), c) for n, c in src.execute(
        "SELECT DISTINCT s.synonyms, m.chembl_id FROM molecule_synonyms s "
        "JOIN molecule_dictionary m ON m.molregno = s.molregno WHERE s.synonyms IS NOT NULL")))
    log("evidence (activities; a few minutes) ...")
    protein = ",".join(f"'{t}'" for t in PROTEIN_TARGETS)
    out.executemany("INSERT INTO evidence VALUES (?,?,?,?,?,?,?,?,?,?,?,0,NULL)",
                    src.execute(EVIDENCE_SQL.format(protein=protein)))
    mech = defaultdict(set)
    for parent, moa in src.execute("""
        SELECT COALESCE(h.parent_molregno, d.molregno), d.mechanism_of_action FROM drug_mechanism d
        LEFT JOIN molecule_hierarchy h ON h.molregno = d.molregno WHERE d.mechanism_of_action IS NOT NULL"""):
        mech[parent].add(moa)
    for parent, moas in mech.items():
        cur = out.execute("UPDATE evidence SET n_mechanisms = ?, mechanisms = ? WHERE parent_molregno = ?",
                          (len(moas), "; ".join(sorted(moas)), parent))
        if cur.rowcount == 0:
            out.execute("INSERT INTO evidence VALUES (?,0,0,0,0,0,0,0,0,0,0,?,?)", (parent, len(moas),
                                                                                "; ".join(sorted(moas))))
    log("QHL measured and supported compounds ...")
    _fill_qhl(out)
    out.executescript("""
      CREATE INDEX m_key ON molecules(inchikey); CREATE INDEX m_conn ON molecules(connectivity);
      CREATE INDEX m_parent ON molecules(parent_molregno); CREATE INDEX n_name ON names(name);
      CREATE INDEX q_conn ON measured(connectivity); CREATE INDEX s_conn ON support(connectivity);
    """)
    version = src.execute("SELECT name, creation_date FROM version").fetchall()
    meta = {"format": INDEX_FORMAT, "release": RELEASE, "release_url": RELEASE_URL, "archive": ARCHIVE,
            "archive_sha256": ARCHIVE_SHA256, "license": LICENSE, "citation": CITATION, "built_utc": utc_now(),
            "source_version": json.dumps(version, default=str)}
    out.executemany("INSERT INTO meta VALUES (?,?)", meta.items())
    out.commit()
    out.close()
    tmp.replace(target)
    return target


def _fill_qhl(out):
    out.execute("DELETE FROM measured")
    out.execute("DELETE FROM support")
    for conn, hits in qhl_measured().items():
        out.executemany("INSERT INTO measured VALUES (?,?,?,?,?)", [(conn, *h) for h in hits])
    for conn, hits in qhl_support().items():
        out.executemany("INSERT INTO support VALUES (?,?,?)", [(conn, *h) for h in hits])


def refresh_qhl(target=INDEX_DB, log=print):
    """Rewrite only the QHL tables (measured, support) of a built index, e.g. after a new checkpoint is frozen.

    The ChEMBL tables are untouched, so the 30 GB source database is not needed."""
    db = sqlite3.connect(target)
    try:
        _fill_qhl(db)
        db.execute("INSERT OR REPLACE INTO meta VALUES ('qhl_refreshed_utc', ?)", (utc_now(),))
        db.commit()
        counts = {t: db.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0] for t in ("measured", "support")}
    finally:
        db.close()
    log(json.dumps(counts))
    return counts


# --------------------------------------------------------------------------- lookup

def connect(path=INDEX_DB):
    if not Path(path).exists():
        raise FileNotFoundError(f"{path}: run python src/chembl_index.py build")
    return sqlite3.connect(f"file:{path}?mode=ro", uri=True)


def resolve(db, query: str):
    """The query as (kind, matched ChEMBL rows): ChEMBL ID, InChIKey, connectivity block, name or SMILES."""
    q = query.strip()
    cols = "chembl_id, molregno, parent_molregno, parent_chembl_id, inchikey, connectivity, smiles, pref_name, max_phase"
    if CHEMBL_ID.match(q):
        return "chembl_id", None, db.execute(f"SELECT {cols} FROM molecules WHERE chembl_id = ?", (q.upper(),)).fetchall()
    if INCHIKEY.match(q):
        return "inchikey", q, db.execute(f"SELECT {cols} FROM molecules WHERE inchikey = ?", (q,)).fetchall()
    if CONNECTIVITY.match(q):
        return "connectivity", q, db.execute(f"SELECT {cols} FROM molecules WHERE connectivity = ?", (q,)).fetchall()
    hit = db.execute("SELECT connectivity FROM measured WHERE source_id = ? OR source_id = ?",
                     (q, "GDSC:" + q)).fetchone()
    if hit:
        return "qhl_source_id", hit[0], db.execute(f"SELECT {cols} FROM molecules WHERE connectivity = ?",
                                                   (hit[0],)).fetchall()
    rows = db.execute(f"SELECT {cols} FROM molecules WHERE chembl_id IN (SELECT chembl_id FROM names WHERE name = ?)",
                      (q.lower(),)).fetchall()
    if rows:
        return "name", None, rows
    hit = db.execute("SELECT connectivity FROM measured WHERE lower(source_name) = ?", (q.lower(),)).fetchone()
    if hit:
        return "qhl_source_name", hit[0], db.execute(f"SELECT {cols} FROM molecules WHERE connectivity = ?",
                                                     (hit[0],)).fetchall()
    key = parent_inchikey(q)
    if key:
        rows = db.execute(f"SELECT {cols} FROM molecules WHERE inchikey = ?", (key,)).fetchall()
        if not rows:
            rows = db.execute(f"SELECT {cols} FROM molecules WHERE connectivity = ?", (key[:14],)).fetchall()
        return "structure", key, rows
    return "unrecognized", None, []


def lookup(query: str, db=None):
    db = db or connect()
    kind, key, rows = resolve(db, query)
    names = ("chembl_id", "molregno", "parent_molregno", "parent_chembl_id", "inchikey", "connectivity", "smiles",
             "pref_name", "max_phase")
    matches = [dict(zip(names, r)) for r in rows]
    conns = sorted({m["connectivity"] for m in matches if m["connectivity"]} | ({key[:14]} if key else set()))
    parents = sorted({m["parent_molregno"] for m in matches})
    ev_cols = ("n_activities", "n_assays", "n_documents", "n_published_activities", "n_target_potency",
               "n_published_target_potency", "n_targets", "n_human_targets", "n_human_cell_activities",
               "n_human_cell_lines", "n_mechanisms", "mechanisms")
    evidence = []
    for p in parents:
        r = db.execute(f"SELECT {', '.join(ev_cols)} FROM evidence WHERE parent_molregno = ?", (p,)).fetchone()
        pid = db.execute("SELECT chembl_id FROM molecules WHERE molregno = ?", (p,)).fetchone()
        evidence.append({"parent_chembl_id": pid[0] if pid else None,
                         **(dict(zip(ev_cols, r)) if r else {c: 0 for c in ev_cols})})
    measured = [dict(zip(("connectivity", "release", "source_id", "source_name", "inchikey"), r)) for c in conns
                for r in db.execute("SELECT * FROM measured WHERE connectivity = ?", (c,))]
    support = [dict(zip(("connectivity", "model", "detail"), r)) for c in conns
               for r in db.execute("SELECT * FROM support WHERE connectivity = ?", (c,))]
    target_cols = ("n_activities", "n_assays", "n_documents", "n_published_activities", "n_target_potency",
                   "n_published_target_potency", "n_targets", "n_human_targets", "n_mechanisms", "mechanisms")
    published = [{"parent_chembl_id": e["parent_chembl_id"], **{c: e[c] for c in target_cols}} for e in evidence]
    chembl_cells = [{"parent_chembl_id": e["parent_chembl_id"], "n_human_cell_line_activities":
                     e["n_human_cell_activities"], "n_human_cell_lines": e["n_human_cell_lines"]} for e in evidence]
    has_published = any((e["n_published_target_potency"] or 0) > 0 or (e["n_mechanisms"] or 0) > 0
                        for e in evidence)
    has_chembl_cells = any((e["n_human_cell_activities"] or 0) > 0 for e in evidence)
    return OrderedDict(
        query=query, query_kind=kind, structure_key=key, release=RELEASE, license=LICENSE,
        chembl_matches=matches[:25], chembl_match_count=len(matches),
        summary=OrderedDict(
            published_target_or_mechanism_evidence=has_published,
            human_cell_measurements_published_in_chembl=has_chembl_cells,
            human_cell_measurements_in_qhl_releases=bool(measured),
            qhl_prediction_support=bool(support)),
        published_target_or_assay_evidence={
            "present": has_published, "per_parent": published,
            "meaning": "potency against protein targets (pChEMBL) in published documents and curated mechanisms, "
                       "as deposited in ChEMBL; evidence about the compound, not a QHL measurement"},
        human_cell_measurements={
            "published_in_chembl": {"present": has_chembl_cells, "per_parent": chembl_cells,
                                    "meaning": "ChEMBL activities from assays in human cell lines (any endpoint)"},
            "qhl_releases": {"present": bool(measured), "records": measured,
                             "meaning": "the same parent structure was measured in human cells in a release QHL "
                                        "has imported (identifiers from that release)",
                             "match_basis": "parent structure connectivity (first InChIKey block)"}},
        qhl_prediction_support={"present": bool(support), "models": support,
                                "prediction": "available from the listed model(s) at the listed doses" if support
                                else None, "reason": None if support else NO_PREDICTION})


# --------------------------------------------------------------------------- coverage

def coverage(db=None):
    """Aggregate counts and the evidence intersection, one row per parent-structure connectivity block.

    The unit is the first InChIKey block of the parent (the same key QHL uses to match releases), so
    stereoisomers and salt forms that ChEMBL keeps as separate parents count once; a block has evidence
    when any of its ChEMBL parents has it."""
    db = db or connect()
    one = lambda sql: db.execute(sql).fetchone()[0]  # noqa: E731
    structures = one("SELECT COUNT(DISTINCT inchikey) FROM molecules WHERE inchikey IS NOT NULL")
    fam = db.execute("""SELECT DISTINCT m.parent_molregno, p.connectivity FROM molecules m
                        JOIN molecules p ON p.molregno = m.parent_molregno WHERE p.connectivity IS NOT NULL""").fetchall()
    ev = {r[0]: r[1:] for r in db.execute("""SELECT parent_molregno, n_published_target_potency + n_mechanisms,
        n_activities, n_human_cell_activities FROM evidence""")}
    flags = defaultdict(lambda: [False, False, False])       # connectivity -> [published, any activity, human cells]
    for parent, conn in fam:
        e = ev.get(parent, (0, 0, 0))
        f = flags[conn]
        f[0] |= (e[0] or 0) > 0
        f[1] |= (e[1] or 0) > 0
        f[2] |= (e[2] or 0) > 0
    measured = defaultdict(set)
    for c, rel in db.execute("SELECT connectivity, release FROM measured"):
        measured[c].add(rel)
    supported = {c for (c,) in db.execute("SELECT DISTINCT connectivity FROM support")}
    cells = Counter()
    for conn in set(flags) | set(measured) | supported:
        f = flags.get(conn, (False, False, False))
        cells[(conn in flags, f[0], f[2], conn in measured, conn in supported)] += 1
    table = [{"in_chembl_37": i, "published_target_or_mechanism_evidence": a,
              "human_cell_measurements_published_in_chembl": h, "human_cell_measurements_in_qhl_releases": b,
              "qhl_prediction_support": c, "parent_connectivity_blocks": n}
             for (i, a, h, b, c), n in sorted(cells.items(), reverse=True)]
    bad = [r for r in table if r["qhl_prediction_support"] and not r["human_cell_measurements_in_qhl_releases"]]
    if bad:
        raise AssertionError("prediction support without a QHL human-cell measurement: " + json.dumps(bad))
    by_release = OrderedDict()
    for rel in sorted({r for v in measured.values() for r in v}):
        conns = [c for c, v in measured.items() if rel in v]
        by_release[rel] = OrderedDict(
            measured=len(conns), in_chembl_37=sum(1 for c in conns if c in flags),
            with_published_target_or_mechanism_evidence=sum(1 for c in conns if flags.get(c, [0])[0]),
            with_prediction_support=sum(1 for c in conns if c in supported))
    meta = dict(db.execute("SELECT key, value FROM meta").fetchall())
    support_models = Counter(m for (m,) in db.execute("SELECT model FROM support"))
    return OrderedDict(
        format="qhl-chembl-coverage/2", release=RELEASE, release_url=RELEASE_URL, archive_sha256=ARCHIVE_SHA256,
        license=LICENSE, citation=CITATION, built_utc=meta.get("built_utc"),
        unit="parent-structure connectivity block (first InChIKey block)",
        searchable=OrderedDict(
            molecules=one("SELECT COUNT(*) FROM molecules"),
            distinct_structures_standard_inchikey=structures,
            distinct_parent_connectivity_blocks=len(flags),
            chembl_parent_records=len(fam), names_and_synonyms=one("SELECT COUNT(DISTINCT name) FROM names")),
        evidence=OrderedDict(
            with_any_activity=sum(1 for f in flags.values() if f[1]),
            with_published_target_potency_or_curated_mechanism=sum(1 for f in flags.values() if f[0]),
            with_human_cell_line_activities=sum(1 for f in flags.values() if f[2])),
        qhl=OrderedDict(
            measured_by_release=by_release, measured_in_any_release=len(measured),
            measured_not_in_chembl_37=sum(1 for c in measured if c not in flags),
            prediction_supported=len(supported),
            prediction_supported_not_in_chembl_37=sum(1 for c in supported if c not in flags),
            prediction_support_records_by_model=dict(sorted(support_models.items()))),
        intersection=table,
        rule="A catalog entry alone never earns a cell-response prediction: prediction support requires measured "
             "QHL training data for the compound.")


class _Hashing:
    """A read-through stream that hashes what it passes on."""

    def __init__(self, raw):
        self.raw, self.sha, self.bytes = raw, hashlib.sha256(), 0

    def read(self, n=-1):
        b = self.raw.read(n)
        self.sha.update(b)
        self.bytes += len(b)
        return b


def fetch(target=SOURCE_DB, url=None, opener=None, log=print):
    """Stream the release archive, keep only chembl_37.db, and accept it only if the archive's sha256 matches.

    The 5.8 GB archive is never stored: it is hashed while the database member is extracted to a temporary
    file, the rest is read to finish the hash, and the file is renamed into place only on a match."""
    import tarfile
    import urllib.request
    url = url or RELEASE_URL + ARCHIVE
    target = Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(target) + ".part")
    with (opener or urllib.request.urlopen)(url) as response:
        stream = _Hashing(response)
        found = False
        with tarfile.open(fileobj=stream, mode="r|gz") as archive:
            for member in archive:
                if member.isfile() and Path(member.name).name == target.name:
                    with archive.extractfile(member) as src, open(tmp, "wb") as dst:
                        while chunk := src.read(1 << 24):
                            dst.write(chunk)
                    found = True
                    log(f"extracted {member.name} ({member.size:,} bytes)")
        while stream.read(1 << 24):
            pass
    digest = stream.sha.hexdigest()
    if digest != ARCHIVE_SHA256 or not found:
        tmp.unlink(missing_ok=True)
        raise ValueError(f"archive sha256 {digest} (expected {ARCHIVE_SHA256}); database found: {found}")
    tmp.replace(target)
    log(f"sha256 {digest} matches; wrote {target}")
    return target


def command_fetch(args):
    fetch()
    return 0


def command_build(args):
    path = build()
    print(json.dumps({"index": str(path), "bytes": path.stat().st_size}, indent=1))
    return 0


def command_lookup(args):
    print(json.dumps(lookup(args.query), indent=1, default=str))
    return 0


def command_coverage(args):
    out = coverage()
    EXP_DIR.mkdir(parents=True, exist_ok=True)
    COVERAGE_PATH.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=1))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("fetch", help="download ChEMBL 37 (SQLite), verify the archive sha256, keep the database only")
    sub.add_parser("build")
    s = sub.add_parser("lookup")
    s.add_argument("query")
    sub.add_parser("coverage")
    sub.add_parser("refresh-qhl", help="rewrite only the QHL measured and support tables of the built index")
    args = ap.parse_args(argv)
    return {"fetch": command_fetch, "build": command_build, "lookup": command_lookup, "coverage": command_coverage,
            "refresh-qhl": lambda a: (refresh_qhl(), 0)[1]}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
