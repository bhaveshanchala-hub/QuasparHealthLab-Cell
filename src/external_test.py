#!/usr/bin/env python3
"""QHL external test 1: PRISM-trained known-drug equations scored once on GDSC2 8.5.

A cross-assay transfer test. Four equations fitted on the same 329 PRISM
development donor groups (E0 dose median, E1 tissue, E2 expression, E3a) predict
GDSC2 wells for verified drugs, at concentrations PRISM tested, in cell models
whose donors those fits never saw. Every step before ``score`` reads GDSC2
metadata only: the last field of each raw line (``INTENSITY``) is cut off
before the line is parsed, and the fitted-curve file is not opened.

Steps (each writes local files under ``.data-cache/external-test-1`` and, where
noted, committed summaries under ``experiments/gdsc2-external-test-1``):

  identity   compound identity evidence (PRISM structure vs PubChem structure
             of each GDSC2 drug name, DepMap cross-reference)       needs RDKit, PubChem
  cohort     one row per drug, dose, cell model, donor and assay condition
  predict    label-free predictions from the four checkpoints
  receipt    hashes of cohort, sources, checkpoints, predictions, code and plan
  verify     compare the receipt with the files on disk (reads no outcome)
  rehearse   score the frozen predictions against INVENTED outcomes
  score      the one-time scoring run; the only step that reads INTENSITY
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import io
import json
import math
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))

EXPERIMENT_ID = "qhl-external-test-1-gdsc2-8.5"
EXP_DIR = ROOT / "experiments" / "gdsc2-external-test-1"
PLAN_PATH = EXP_DIR / "analysis-plan.json"
RECEIPT_PATH = EXP_DIR / "prediction-receipt.json"
LOCAL_DIR = ROOT / ".data-cache" / "external-test-1"
IDENTITY_DIR = ROOT / ".data-cache" / "studies" / "identity"
GDSC_DIR = ROOT / ".data-cache" / "studies" / "gdsc" / "downloads"
RAW_ZIP = GDSC_DIR / "GDSC_release8.5" / "GDSC2_public_raw_data_27Oct23.csv.zip"
SCREENED = GDSC_DIR / "GDSC_release8.5" / "screened_compounds_rel_8.5.csv"
RAW_DICTIONARY = GDSC_DIR / "GDSC_release8.5" / "GDSC_Raw_Data_Description.pdf"
CMP_MODELS = GDSC_DIR / "cmp" / "model_list_latest.csv.gz"
DEPMAP_DIR = ROOT / ".data-cache" / "depmap-24q4"
DEPMAP_MODEL = DEPMAP_DIR / "model" / "Model.csv"
PORTAL_COMPOUNDS = IDENTITY_DIR / "depmap" / "PortalCompounds.csv"
PRISM_TREATMENTS = ROOT / ".data-cache" / "prism-19q4" / "secondary-screen-replicate-collapsed-treatment-info.csv"
CATALOG = ROOT / "catalog" / "QHL_Cell_Model_Coverage.csv"
CHECKPOINT_ROOT = ROOT / ".data-cache" / "checkpoints"

# The comparison, fixed before any outcome is read.
ROLES = {
    "E2_expression": "primary candidate (selected post hoc on PRISM, amendment 1)",
    "E1_tissue": "primary comparator",
    "E0_dose_median": "reference",
    "E3a_full_without_dose_expression": "prespecified secondary candidate (registered rule of plan 0.3.0)",
}
EQUATIONS = ("E0_dose_median", "E1_tissue", "E2_expression", "E3a_full_without_dose_expression")
CHECKPOINT_VERSION = "qhl-hts002-equation-candidate-0.3.0-{equation}"

RAW_COLUMNS = ("RESEARCH_PROJECT", "BARCODE", "SCAN_ID", "DATE_CREATED", "SCAN_DATE", "CELL_ID",
               "MASTER_CELL_ID", "COSMIC_ID", "CELL_LINE_NAME", "SANGER_MODEL_ID", "SEEDING_DENSITY",
               "DRUGSET_ID", "ASSAY", "DURATION", "POSITION", "TAG", "DRUG_ID", "CONC")
RAW_RESERVED = "INTENSITY"
MISSING = {"", "NA", "NaN", "nan", "NULL", "null"}

PUBCHEM_NAME_URL = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/"
                    "InChIKey,IsomericSMILES,MolecularFormula,Title/JSON")
PUBCHEM_CACHE = IDENTITY_DIR / "pubchem" / "name-lookups.json"


def sha256_file(path, chunk=1 << 20):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_sha256(payload):
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()


def now_utc():
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()


def normalize_name(name):
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


# ---------------------------------------------------------------------------
# Compound identity
# ---------------------------------------------------------------------------

def parent_structure(smiles):
    """Largest fragment, neutralized: the molecule without counter-ions.

    Returns ``{"inchikey", "n_fragments", "charged_input"}`` or ``None`` when the
    SMILES cannot be read. Both sides of every comparison go through this.
    """
    from rdkit import Chem, RDLogger
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.*")
    text = str(smiles).strip()
    if not text:
        return None
    mol = Chem.MolFromSmiles(text)
    if mol is None or mol.GetNumAtoms() == 0:
        return None
    n_fragments = len(Chem.GetMolFrags(mol))
    try:
        parent = rdMolStandardize.LargestFragmentChooser(preferOrganic=True).choose(mol)
        parent = rdMolStandardize.Uncharger().uncharge(parent)
        key = Chem.MolToInchiKey(parent)
    except Exception:  # noqa: BLE001 - an unreadable structure is recorded as unresolved
        return None
    if not key:
        return None
    return {"inchikey": key, "n_fragments": n_fragments}


def prism_structures(broad_ids, path=PRISM_TREATMENTS):
    """Names, targets and the parent structure of each PRISM HTS002 compound, from its own SMILES."""
    wanted = set(broad_ids)
    raw = defaultdict(lambda: {"names": set(), "smiles": set(), "targets": set(), "moa": set()})
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["screen_id"] != "HTS002" or row["broad_id"] not in wanted:
                continue
            entry = raw[row["broad_id"]]
            entry["names"].add(row["name"])
            entry["moa"].add(row["moa"])
            entry["targets"].update(t.strip().upper() for t in row["target"].split(",") if t.strip())
            entry["smiles"].update(s.strip() for s in row["smiles"].split(",") if s.strip())
    out = {}
    for broad in sorted(wanted):
        entry = raw.get(broad)
        if entry is None:
            out[broad] = {"names": [], "targets": [], "status": "not_in_treatment_table", "inchikey": None}
            continue
        parents = [parent_structure(s) for s in sorted(entry["smiles"])]
        keys = {p["inchikey"] for p in parents if p}
        if not entry["smiles"]:
            status, key = "no_smiles", None
        elif any(p is None for p in parents):
            status, key = "unreadable_smiles", None
        elif len(keys) != 1:
            status, key = "several_structures", None
        else:
            status, key = "resolved", next(iter(keys))
        out[broad] = {"names": sorted(entry["names"]), "targets": sorted(entry["targets"]),
                      "moa": sorted(entry["moa"]), "smiles": sorted(entry["smiles"]), "status": status,
                      "inchikey": key, "salt_or_mixture": any(p and p["n_fragments"] > 1 for p in parents)}
    return out


def read_screened(path=SCREENED):
    with open(path, newline="", encoding="utf-8") as handle:
        return {row["DRUG_ID"]: {"name": row["DRUG_NAME"].strip(),
                                 "synonyms": [s.strip() for s in (row.get("SYNONYMS") or "").split(",") if s.strip()],
                                 "target": (row.get("TARGET") or "").strip(),
                                 "pathway": (row.get("TARGET_PATHWAY") or "").strip()}
                for row in csv.DictReader(handle)}


def pubchem_name(name, cache, pause=0.25, opener=None):
    """PubChem compounds registered under ``name`` (cached). ``[]`` when PubChem has no such name."""
    key = name.strip()
    if key in cache:
        return cache[key]
    url = PUBCHEM_NAME_URL.format(name=urllib.parse.quote(key, safe=""))
    request = urllib.request.Request(url, headers={"User-Agent": "qhl-identity-check"})
    for attempt in range(4):
        try:
            with (opener or urllib.request.urlopen)(request, timeout=60) as response:
                payload = json.loads(response.read().decode("utf-8"))
            records = [{"cid": p.get("CID"), "inchikey": p.get("InChIKey"),
                        "smiles": p.get("IsomericSMILES") or p.get("SMILES"), "title": p.get("Title")}
                       for p in payload.get("PropertyTable", {}).get("Properties", [])]
            break
        except urllib.error.HTTPError as error:
            if error.code == 404:
                records = []
                break
            if attempt == 3:
                raise
            time.sleep(2.0 * (attempt + 1))
        except (urllib.error.URLError, TimeoutError):
            if attempt == 3:
                raise
            time.sleep(2.0 * (attempt + 1))
    cache[key] = {"retrieved_utc": now_utc(), "records": records}
    time.sleep(pause)
    return cache[key]


def fetch_pubchem(drugs, cache_path=PUBCHEM_CACHE, log=print):
    cache_path = Path(cache_path)
    cache = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {}
    names = []
    for info in drugs.values():
        names.extend([info["name"]] + info["synonyms"])
    names = sorted({n for n in names if n})
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    for i, name in enumerate(names):
        fresh = name not in cache
        pubchem_name(name, cache)
        if fresh and (i % 50 == 0 or i == len(names) - 1):
            cache_path.write_text(json.dumps(cache, sort_keys=True), encoding="utf-8")
            log(f"PubChem names {i + 1}/{len(names)}")
    cache_path.write_text(json.dumps(cache, sort_keys=True), encoding="utf-8")
    return cache


def resolve_name(name, cache):
    """Parent structures PubChem lists under one name: ``(status, key, cids)``."""
    entry = cache.get(name.strip())
    if entry is None:
        return "not_looked_up", None, []
    records = entry["records"]
    if not records:
        return "no_pubchem_record", None, []
    parents = [parent_structure(r["smiles"]) if r.get("smiles") else None for r in records]
    keys = {p["inchikey"] for p in parents if p}
    cids = [r["cid"] for r in records]
    if not keys:
        return "unreadable_structure", None, cids
    if len(keys) > 1:
        return "several_structures", None, cids
    return "resolved", next(iter(keys)), cids


def portal_crossref(path=PORTAL_COMPOUNDS):
    """DepMap portal compound table: GDSC2 drug id -> records listing it (Broad ids, DepMap's own structure)."""
    out = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            ids = [s.strip() for s in (row.get("SampleIDs") or "").split(";") if s.strip()]
            gdsc = [i.split(":", 1)[1] for i in ids if i.startswith("GDSC2:")]
            if not gdsc:
                continue
            record = {"compound_id": row["CompoundID"], "name": row["CompoundName"],
                      "broad_cores": sorted({i.split(":", 1)[1][:13] for i in ids if i.startswith("BRD:")}),
                      "pubchem_cid": row.get("PubChemCID") or None, "smiles": row.get("SMILES") or None}
            for drug in gdsc:
                out[drug].append(record)
    return dict(out)


IDENTITY_FIELDS = (
    "gdsc_drug_id", "gdsc_name", "gdsc_synonyms", "gdsc_target", "gdsc_structure_status", "gdsc_structure_source",
    "gdsc_parent_inchikey", "gdsc_pubchem_cids", "synonyms_resolved", "synonyms_agreeing", "synonyms_conflicting",
    "prism_broad_id", "prism_names", "prism_parent_inchikey", "prism_salt_or_mixture", "prism_targets",
    "name_match", "structure_match", "depmap_crossref", "depmap_compound_ids", "target_overlap",
    "identity", "reason")


def gdsc_structure(info, cache):
    """The structure a GDSC drug's own names resolve to, or why it stays unresolved."""
    status, key, cids = resolve_name(info["name"], cache)
    resolved, agree, conflict = [], [], []
    for synonym in info["synonyms"]:
        s_status, s_key, _ = resolve_name(synonym, cache)
        if s_status == "resolved":
            resolved.append((synonym, s_key))
    source = "drug_name"
    if status != "resolved":
        keys = {k for _s, k in resolved}
        if status == "no_pubchem_record" and len(keys) == 1:
            key, source, status = next(iter(keys)), "synonyms", "resolved"
            cids = []
        else:
            source = None
    if status == "resolved":
        for synonym, s_key in resolved:
            (agree if s_key[:14] == key[:14] else conflict).append(synonym)
        if conflict:
            status = "synonym_conflict"
    return {"status": status, "key": key if status == "resolved" else None, "seen_key": key, "source": source,
            "cids": cids, "n_resolved": len(resolved), "agree": agree, "conflict": conflict}


def compound_identity(checkpoint_broads, gdsc_drug_ids, drugs, cache, prism=None, portal=None):
    """Evidence rows for every GDSC2 drug: verified against one PRISM compound, or unknown with the reason.

    Verified needs all of: the GDSC drug's own name (or, failing that, its
    synonyms unanimously) resolves in PubChem to one parent structure, no
    synonym resolves to a different skeleton, a PRISM compound's own SMILES
    gives the identical full InChIKey (skeleton, stereochemistry, isotopes),
    and DepMap's cross-reference does not point to a different structure.
    Anything short of that is ``unknown`` and excluded.
    """
    prism = prism if prism is not None else prism_structures(checkpoint_broads)
    portal = portal if portal is not None else {}
    by_key, by_skeleton, by_name = defaultdict(list), defaultdict(list), defaultdict(set)
    for broad, entry in prism.items():
        if entry["inchikey"]:
            by_key[entry["inchikey"]].append(broad)
            by_skeleton[entry["inchikey"][:14]].append(broad)
        for name in entry["names"]:
            if len(normalize_name(name)) >= 4:
                by_name[normalize_name(name)].add(broad)
    rows = []
    for drug_id in sorted(gdsc_drug_ids, key=lambda x: (not x.isdigit(), int(x) if x.isdigit() else 0, x)):
        info = drugs.get(drug_id)
        row = {f: "" for f in IDENTITY_FIELDS}
        row["gdsc_drug_id"] = drug_id
        if info is None:
            row.update(identity="unknown", reason="drug_id_not_in_screened_compounds_file",
                       gdsc_structure_status="no_annotation")
            rows.append(row)
            continue
        structure = gdsc_structure(info, cache)
        named = set()
        for name in [info["name"]] + info["synonyms"]:
            named |= by_name.get(normalize_name(name), set())
        row.update(gdsc_name=info["name"], gdsc_synonyms="; ".join(info["synonyms"]), gdsc_target=info["target"],
                   gdsc_structure_status=structure["status"], gdsc_structure_source=structure["source"] or "",
                   gdsc_parent_inchikey=structure["seen_key"] or "",
                   gdsc_pubchem_cids=";".join(str(c) for c in structure["cids"]),
                   synonyms_resolved=structure["n_resolved"], synonyms_agreeing=len(structure["agree"]),
                   synonyms_conflicting="; ".join(structure["conflict"]))
        key = structure["key"]
        full = sorted(by_key.get(key, [])) if key else []
        skeleton = sorted(by_skeleton.get(structure["seen_key"][:14], [])) if structure["seen_key"] else []
        candidates = full or skeleton or sorted(named)
        records = portal.get(drug_id, [])
        portal_keys = set()
        for record in records:
            parent = parent_structure(record["smiles"]) if record.get("smiles") else None
            if parent:
                portal_keys.add(parent["inchikey"])
        row["depmap_compound_ids"] = ";".join(r["compound_id"] for r in records)
        if not candidates:
            row.update(identity="unknown", name_match="no", structure_match="none",
                       reason="no_prism_compound_with_this_structure_or_name"
                       if structure["status"] == "resolved" else f"gdsc_structure_{structure['status']}",
                       depmap_crossref="not_listed" if not records else "listed")
            rows.append(row)
            continue
        for broad in candidates:
            entry = prism[broad]
            out = dict(row)
            if structure["seen_key"] and entry["inchikey"] == structure["seen_key"]:
                match = "full_inchikey"
            elif structure["seen_key"] and entry["inchikey"] and entry["inchikey"][:14] == structure["seen_key"][:14]:
                match = "skeleton_only"
            elif entry["inchikey"] and structure["seen_key"]:
                match = "different"
            else:
                match = "not_comparable"
            cores = {c for r in records for c in r["broad_cores"]}
            if not records:
                crossref = "not_listed"
            elif portal_keys and entry["inchikey"] and all(k[:14] != entry["inchikey"][:14] for k in portal_keys):
                crossref = "different_structure"
            elif broad[:13] in cores:
                crossref = "same_record"
            elif entry["inchikey"] in portal_keys:
                crossref = "same_structure"
            elif cores:
                crossref = "listed_with_other_broad_ids"
            else:
                crossref = "listed_without_broad_id_or_structure"
            gdsc_targets = {t.strip().upper() for t in re.split(r"[,;/]", info["target"]) if t.strip()}
            if not gdsc_targets or not entry["targets"]:
                overlap = "not_comparable"
            else:
                overlap = "shared_gene_symbol" if gdsc_targets & set(entry["targets"]) else "no_shared_gene_symbol"
            if structure["status"] != "resolved":
                identity, reason = "unknown", f"gdsc_structure_{structure['status']}"
            elif entry["status"] != "resolved":
                identity, reason = "unknown", f"prism_structure_{entry['status']}"
            elif match == "skeleton_only":
                identity, reason = "unknown", "stereochemistry_or_isotope_layer_differs"
            elif key is None or match != "full_inchikey":
                identity, reason = "unknown", "structures_differ"
            elif crossref in ("different_structure", "listed_with_other_broad_ids"):
                identity, reason = "unknown", "depmap_crossref_points_to_a_different_structure"
            elif len(full) > 1:
                identity, reason = "unknown", "several_prism_compounds_share_this_structure"
            else:
                identity, reason = "verified", ("structure_and_depmap_crossref" if crossref in (
                    "same_record", "same_structure") else "structure")
            out.update(prism_broad_id=broad, prism_names="; ".join(entry["names"]),
                       prism_parent_inchikey=entry["inchikey"] or "",
                       prism_salt_or_mixture="yes" if entry.get("salt_or_mixture") else "no",
                       prism_targets="; ".join(entry["targets"]), name_match="yes" if broad in named else "no",
                       structure_match=match, depmap_crossref=crossref, target_overlap=overlap,
                       identity=identity, reason=reason)
            rows.append(out)
    return rows


def write_identity(rows, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=IDENTITY_FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


def read_identity(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def verified_pairs(rows):
    """GDSC drug id -> PRISM Broad id for verified identities; a drug id verified against one compound only."""
    out = {}
    for row in rows:
        if row["identity"] == "verified":
            if row["gdsc_drug_id"] in out:
                raise ValueError(f"GDSC drug {row['gdsc_drug_id']} verified against two PRISM compounds")
            out[row["gdsc_drug_id"]] = row["prism_broad_id"]
    return out


# ---------------------------------------------------------------------------
# Raw GDSC2 plates (shared by the metadata scan and the scorer)
# ---------------------------------------------------------------------------

DRUG_TAG = re.compile(r"^L\d+-D\d+-S$")       # library drug, single agent (raw-data dictionary)
BACKFILL_TAG = "DMSO"                          # back-fill row at the same position as a drug row
NEGATIVE_CONTROL_TAG = "NC-1"                  # negative control, treated with DMSO
BLANK_TAG = "B"                                # no drug, no cells, media only
MIN_CONTROL_WELLS = 10


def _open_raw(path):
    path = Path(path)
    if path.suffix == ".zip":
        archive = zipfile.ZipFile(path)
        names = [n for n in archive.namelist() if n.endswith(".csv")]
        if len(names) != 1:
            raise ValueError(f"{path.name} should hold one CSV, found {names}")
        return io.TextIOWrapper(archive.open(names[0]), encoding="utf-8", newline="")
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return open(path, "r", encoding="utf-8", newline="")


def iter_plates(path, read_intensity=False):
    """Yield ``(barcode, plate, wells)`` for each plate of a raw GDSC2 file.

    ``plate`` holds the sets of values seen for the plate-level columns and
    ``wells`` maps a POSITION to its rows ``(tag, drug_id, conc, intensity)``.
    Unless ``read_intensity`` is true, the last field of every line is cut off
    before the line is parsed and ``intensity`` is ``None``. Plates must be
    contiguous in the file.
    """
    with _open_raw(path) as text:
        header = text.readline().rstrip("\r\n").split(",")
        if tuple(header) != RAW_COLUMNS + (RAW_RESERVED,):
            raise ValueError(f"Unexpected GDSC2 raw header {header}")
        ix = {name: i for i, name in enumerate(RAW_COLUMNS)}
        i_bar, i_pos, i_tag, i_drug, i_conc = (ix[k] for k in ("BARCODE", "POSITION", "TAG", "DRUG_ID", "CONC"))
        plate_keys = [(k, ix[k]) for k in ("SANGER_MODEL_ID", "COSMIC_ID", "CELL_LINE_NAME", "ASSAY", "DURATION",
                                           "DRUGSET_ID", "SCAN_ID", "RESEARCH_PROJECT")]
        n_fields = len(RAW_COLUMNS)
        seen, current, plate, wells = set(), None, None, None
        for line in text:
            line = line.rstrip("\r\n")
            if not line:
                continue
            cut = line.rfind(",")
            head = line[:cut]
            fields = head.split(",")
            if len(fields) != n_fields:
                fields = next(csv.reader([head]))
                if len(fields) != n_fields:
                    raise ValueError(f"Malformed raw line with {len(fields) + 1} fields")
            barcode = fields[i_bar]
            if barcode != current:
                if current is not None:
                    yield current, plate, wells
                if barcode in seen:
                    raise ValueError(f"Plate {barcode} is not contiguous in the raw file")
                seen.add(barcode)
                current, wells = barcode, {}
                plate = {k: set() for k, _ in plate_keys}
            for key, index in plate_keys:
                plate[key].add(fields[index])
            intensity = line[cut + 1:] if read_intensity else None
            wells.setdefault(fields[i_pos], []).append((fields[i_tag], fields[i_drug], fields[i_conc], intensity))
        if current is not None:
            yield current, plate, wells


def plate_problem(plate):
    """Why a plate cannot be used, from its plate-level metadata, or ``None``."""
    for key in ("SANGER_MODEL_ID", "ASSAY", "DURATION", "SCAN_ID"):
        if len(plate[key]) != 1:
            return f"several_{key.lower()}_values"
    if next(iter(plate["SANGER_MODEL_ID"])) in MISSING:
        return "no_model_id"
    return None


def classify_well(rows):
    """``(kind, row)`` for one well position; ``row`` is the drug row ``(tag, drug_id, conc, intensity)``.

    ``drug``: exactly one library single-agent row, alone or with DMSO back-fill
    rows. ``negative_control`` / ``blank``: exactly one row with that tag and
    nothing else. Every other position gets a reason and is not used.
    """
    if len(rows) == 1:
        tag = rows[0][0]
        if tag == NEGATIVE_CONTROL_TAG:
            return "negative_control", rows[0]
        if tag == BLANK_TAG:
            return "blank", rows[0]
        if DRUG_TAG.match(tag):
            return "drug", rows[0]
        if tag == BACKFILL_TAG:
            return "backfill_only", None
        return "other_tag", None
    rest = [r for r in rows if r[0] != BACKFILL_TAG]
    if len(rest) == 1 and DRUG_TAG.match(rest[0][0]):
        return "drug", rest[0]
    if not rest:
        return "backfill_only", None
    tags = {r[0] for r in rest}
    if tags & {NEGATIVE_CONTROL_TAG, BLANK_TAG}:
        return "control_with_other_rows", None
    if all(DRUG_TAG.match(t) for t in tags):
        return "several_drug_rows", None
    return "other_tag", None


def parse_conc(text):
    """Micromolar concentration (the dictionary states CONC is micromolar), or ``None``."""
    if text in MISSING:
        return None
    try:
        value = float(text)
    except ValueError:
        return None
    return value if math.isfinite(value) and value > 0 else None


def scan_wells(path, drug_ids):
    """Metadata-only well scan for ``drug_ids``: usable drug wells per (model, drug, CONC, ASSAY, DURATION).

    INTENSITY is never parsed. Returns the experiments, a per-plate table of
    control-well counts and a tally of every exclusion.
    """
    drug_ids = set(drug_ids)
    experiments = defaultdict(lambda: {"plates": set(), "wells": 0, "drugsets": set(), "projects": set()})
    tally, plate_table = Counter(), {}
    other_tags = Counter()
    for barcode, plate, wells in iter_plates(path, read_intensity=False):
        tally["plates"] += 1
        problem = plate_problem(plate)
        kinds = Counter()
        drug_rows = []
        for position, rows in wells.items():
            kind, row = classify_well(rows)
            kinds[kind] += 1
            if kind == "drug" and row[1] in drug_ids:
                drug_rows.append((row[1], row[2]))
            elif kind in ("other_tag", "several_drug_rows", "control_with_other_rows"):
                for row in rows:
                    if row[1] in drug_ids and row[0] != BACKFILL_TAG:
                        other_tags[(kind, re.sub(r"\d+", "#", row[0]))] += 1
        if problem is None and (kinds["negative_control"] < MIN_CONTROL_WELLS or kinds["blank"] < MIN_CONTROL_WELLS):
            problem = "too_few_control_wells"
        model = next(iter(plate["SANGER_MODEL_ID"])) if len(plate["SANGER_MODEL_ID"]) == 1 else None
        plate_table[barcode] = {"model": model, "negative_control": kinds["negative_control"],
                                "blank": kinds["blank"], "problem": problem,
                                "cosmic": sorted(plate["COSMIC_ID"]), "cell_line": sorted(plate["CELL_LINE_NAME"])}
        if problem is not None:
            tally[f"plate_excluded:{problem}"] += 1
            tally["drug_wells_on_excluded_plates"] += len(drug_rows)
            continue
        assay, duration = next(iter(plate["ASSAY"])), next(iter(plate["DURATION"]))
        for drug, conc_text in drug_rows:
            if parse_conc(conc_text) is None:
                tally["drug_wells_without_a_positive_concentration"] += 1
                continue
            entry = experiments[(model, drug, conc_text, assay, duration)]
            entry["plates"].add(barcode)
            entry["wells"] += 1
            entry["drugsets"] |= plate["DRUGSET_ID"]
            entry["projects"] |= plate["RESEARCH_PROJECT"]
            tally["usable_drug_wells"] += 1
    return ({key: {"n_plates": len(v["plates"]), "n_wells": v["wells"], "drugsets": sorted(v["drugsets"]),
                   "projects": sorted(v["projects"]), "plates": sorted(v["plates"])}
             for key, v in experiments.items()},
            plate_table, {"tally": dict(tally),
                          "rows_of_cohort_drugs_in_unused_wells": {f"{k}|{t}": n for (k, t), n in
                                                                    sorted(other_tags.items())}})


# ---------------------------------------------------------------------------
# Cell model and donor identity
# ---------------------------------------------------------------------------

def _clean(value):
    value = (value or "").strip()
    if value.endswith(".0") and value[:-2].isdigit():
        value = value[:-2]
    return None if value in MISSING else value


def read_cmp(path=CMP_MODELS):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        return {row["model_id"]: {"broad_ids": sorted({b.strip() for b in (row.get("BROAD_ID") or "").split(";")
                                                       if b.strip()}),
                                  "patient_id": _clean(row.get("patient_id")), "cosmic": _clean(row.get("COSMIC_ID")),
                                  "rrid": _clean(row.get("RRID")), "name": row.get("model_name")}
                for row in csv.DictReader(handle)}


def read_depmap_models(path=DEPMAP_MODEL):
    with open(path, newline="", encoding="utf-8") as handle:
        return {row["ModelID"]: {"patient_id": _clean(row.get("PatientID")), "sanger": _clean(row.get("SangerModelID")),
                                 "cosmic": _clean(row.get("COSMICID")), "rrid": _clean(row.get("RRID")),
                                 "lineage": _clean(row.get("OncotreeLineage")), "name": row.get("StrippedCellLineName")}
                for row in csv.DictReader(handle)}


def read_catalog(path=CATALOG):
    with open(path, newline="", encoding="utf-8") as handle:
        return {row["depmap_id_exact"]: {"donor_group": row.get("same_donor_split_group") or None,
                                         "lineage": row.get("oncotree_lineage") or None}
                for row in csv.DictReader(handle) if row.get("depmap_id_exact")}


def development_donor_keys(dev_groups, catalog, depmap, cmp_models):
    """Every identifier of the refit donors: cells, catalog groups, DepMap patients and Sanger patients."""
    dev_groups = set(dev_groups)
    cells = sorted(c for c, v in catalog.items() if v["donor_group"] in dev_groups)
    by_sanger = defaultdict(list)
    for model_id, info in cmp_models.items():
        for broad in info["broad_ids"]:
            by_sanger[broad].append(model_id)
    keys = {"cells": set(cells), "groups": dev_groups, "depmap_patients": set(), "sanger_patients": set(),
            "sanger_models": set()}
    without_patient = []
    for cell in cells:
        patient = depmap.get(cell, {}).get("patient_id")
        if patient:
            keys["depmap_patients"].add(patient)
        else:
            without_patient.append(cell)
        linked = set(by_sanger.get(cell, []))
        if depmap.get(cell, {}).get("sanger"):
            linked.add(depmap[cell]["sanger"])
        for model_id in linked:
            keys["sanger_models"].add(model_id)
            patient = cmp_models.get(model_id, {}).get("patient_id")
            if patient:
                keys["sanger_patients"].add(patient)
    groups_with_cells = {catalog[c]["donor_group"] for c in cells}
    keys["complete"] = not without_patient and groups_with_cells == dev_groups
    keys["cells_without_depmap_patient"] = without_patient
    keys["groups_without_catalog_cells"] = sorted(dev_groups - groups_with_cells)
    return keys


def model_identity(model_id, raw_cosmic, cmp_models, depmap, catalog, expression_ids, dev):
    """Status of one GDSC2 model: ``eligible`` or the first reason it is not, with every identifier checked."""
    out = {"sanger_model_id": model_id, "depmap_id": None, "status": None}
    info = cmp_models.get(model_id)
    if info is None:
        return {**out, "status": "unknown:not_in_cell_model_passports"}
    if not info["broad_ids"]:
        return {**out, "status": "unknown:no_depmap_id_in_cell_model_passports"}
    if len(info["broad_ids"]) > 1:
        return {**out, "status": "unknown:several_depmap_ids_in_cell_model_passports"}
    ach = info["broad_ids"][0]
    out["depmap_id"] = ach
    model = depmap.get(ach)
    if model is None:
        return {**out, "status": "unknown:depmap_id_not_in_depmap_24q4_model_table"}
    if model["sanger"] != model_id:
        return {**out, "status": "unknown:depmap_does_not_point_back_to_this_sanger_model"}
    cosmic = {c for c in (raw_cosmic, info["cosmic"], model["cosmic"]) if c}
    if len(cosmic) > 1:
        return {**out, "status": "unknown:cosmic_ids_conflict"}
    if info["rrid"] and model["rrid"] and info["rrid"] != model["rrid"]:
        return {**out, "status": "unknown:rrid_conflict"}
    if not model["patient_id"]:
        return {**out, "status": "unknown:no_depmap_patient_id"}
    out.update(depmap_patient=model["patient_id"], sanger_patient=info["patient_id"],
               catalog_group=catalog.get(ach, {}).get("donor_group"), lineage=model["lineage"],
               n_identifiers_agreeing=1 + len(cosmic) + int(bool(info["rrid"] and model["rrid"])))
    lineage_catalog = catalog.get(ach, {}).get("lineage")
    if lineage_catalog and lineage_catalog != model["lineage"]:
        return {**out, "status": "unknown:lineage_conflict_between_catalog_and_depmap"}
    overlap = []
    if ach in dev["cells"]:
        overlap.append("cell")
    if out["catalog_group"] in dev["groups"]:
        overlap.append("catalog_group")
    if model["patient_id"] in dev["depmap_patients"]:
        overlap.append("depmap_patient")
    if info["patient_id"] and info["patient_id"] in dev["sanger_patients"]:
        overlap.append("sanger_patient")
    if model_id in dev["sanger_models"]:
        overlap.append("sanger_model")
    if overlap:
        return {**out, "status": "refit_donor:" + "+".join(overlap)}
    if ach not in expression_ids:
        return {**out, "status": "no_pretreatment_expression_in_depmap_24q4"}
    if not model["lineage"]:
        return {**out, "status": "unknown:no_lineage"}
    return {**out, "status": "eligible"}


def donor_components(models):
    """Donor group per model: connected components over DepMap patient, Sanger patient and catalog group."""
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for model_id, info in models.items():
        keys = [("depmap", info["depmap_patient"])]
        if info.get("sanger_patient"):
            keys.append(("sanger", info["sanger_patient"]))
        if info.get("catalog_group"):
            keys.append(("catalog", info["catalog_group"]))
        root = find(keys[0])
        for key in keys[1:]:
            parent[find(key)] = root
            root = find(root)
    members = defaultdict(list)
    for model_id, info in models.items():
        members[find(("depmap", info["depmap_patient"]))].append(model_id)
    out = {}
    for group in members.values():
        patients = sorted({models[m]["depmap_patient"] for m in group})
        for model_id in group:
            out[model_id] = "donor:" + patients[0]
    return out


# ---------------------------------------------------------------------------
# The four checkpoints
# ---------------------------------------------------------------------------

def checkpoint_paths(root=CHECKPOINT_ROOT):
    return {eq: Path(root) / CHECKPOINT_VERSION.format(equation=eq) for eq in EQUATIONS}


def checkpoint_record(path):
    """Hashes and provenance of one checkpoint, re-computed from its files."""
    path = Path(path)
    manifest = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
    record = {
        "version": manifest["version"], "equation": manifest["equation"], "created_utc": manifest["created_utc"],
        "code_commit": manifest["code_commit"], "selection": manifest.get("selection"),
        "manifest_sha256": sha256_file(path / "manifest.json"), "arrays_sha256": sha256_file(path / "arrays.npz"),
        "reference_predictions_sha256": sha256_file(path / "reference_predictions.npz"),
        "plan_sha256": manifest["plan_sha256"], "split_manifest_sha256": manifest["split"]["split_manifest_sha256"],
        "fit_masks": manifest["split"]["fit_masks"],
        "n_development_donor_groups": manifest["split"]["n_development_donor_groups"],
        "development_donor_groups_sha256": manifest["split"]["development_donor_groups_sha256"],
        "eligible_frame_npz_sha256": manifest["data"]["eligible_frame_npz_sha256"],
        "n_compounds": len(manifest["compounds"]), "n_development_cells": len(manifest["cells"]),
        "n_development_rows": sum(c["n_rows"] for c in manifest["compounds"]),
    }
    if record["arrays_sha256"] != manifest["arrays_sha256"]:
        raise ValueError(f"{path.name}: arrays differ from the manifest")
    if record["reference_predictions_sha256"] != manifest["reference_predictions_sha256"]:
        raise ValueError(f"{path.name}: reference predictions differ from the manifest")
    check = path / "fresh_process_check.json"
    if check.exists():
        record["fresh_process_check"] = json.loads(check.read_text(encoding="utf-8"))
    return record, manifest


def same_development_fit(manifests, dose_tables):
    """Check that the four checkpoints were fitted on the same donors, cells, drugs, rows and doses."""
    names = list(manifests)
    first = manifests[names[0]]
    checks = {}
    for key, value in (
            ("development_donor_groups", lambda m: m["split"]["development_donor_groups_sha256"]),
            ("split", lambda m: m["split"]["split_manifest_sha256"]),
            ("fit_masks", lambda m: m["split"]["fit_masks"]),
            ("training_frame", lambda m: m["data"]["eligible_frame_npz_sha256"]),
            ("expression_manifest", lambda m: m["data"]["expression_manifest_sha256"]),
            ("development_cells_and_lineages", lambda m: m["cells"]),
            ("gene_columns", lambda m: m["features"]["gene_ids"]),
            ("compounds_cells_rows", lambda m: [(c["broad_id"], c["n_rows"], c["n_cells"], c["n_donor_groups"])
                                                for c in m["compounds"]])):
        checks[key] = all(value(manifests[n]) == value(first) for n in names)
    checks["tested_doses"] = all(dose_tables[n] == dose_tables[names[0]] for n in names)
    return checks


def development_groups(manifest, catalog):
    """The refit donor groups, rebuilt from the checkpoint's cells and checked against its recorded hash."""
    groups = sorted({catalog[c]["donor_group"] for c in manifest["cells"]})
    digest = hashlib.sha256("\n".join(groups).encode()).hexdigest()
    if digest != manifest["split"]["development_donor_groups_sha256"] or \
            len(groups) != manifest["split"]["n_development_donor_groups"]:
        raise ValueError("The refit donor groups rebuilt from the catalog differ from the checkpoint's record")
    return groups


# ---------------------------------------------------------------------------
# Cohort
# ---------------------------------------------------------------------------

COHORT_FIELDS = (
    "row_id", "prism_broad_id", "gdsc_drug_id", "gdsc_drug_name", "gdsc_conc_uM", "dose_code",
    "prism_tested_conc_uM", "dose_fold_difference", "sanger_model_id", "depmap_id", "cell_line_name",
    "donor_group", "depmap_patient_id", "prism_role_of_donor", "oncotree_lineage",
    "lineage_seen_by_tissue_model", "assay", "duration_days", "exposure_h", "n_plates", "n_wells")
EARLIER_ESTIMATE = {"benchmark_drugs_with_a_name_match_and_a_grid_dose": 68, "never_seen_donor_groups": 471,
                    "source": "experiments/results/study-coverage-0.3.0-summary.json (PR #10)"}
MIN_GROUP_CELLS = 10
MIN_GROUP_DONORS = 10


def match_doses(experiments, pairs, dose_table):
    """Derive each experiment's PRISM dose code from its compound and concentration; tally what does not match."""
    import equation_benchmark as eb

    matched, tally = {}, Counter()
    per_drug = defaultdict(lambda: {"matched": set(), "off_grid": set()})
    for (model, drug, conc_text, assay, duration), info in experiments.items():
        broad = pairs[drug]
        conc = parse_conc(conc_text)
        code, tested, problem = eb.resolve_dose(dose_table[broad], conc, "uM")
        if problem is not None:
            tally["experiments_" + problem.split(":")[0]] += 1
            per_drug[drug]["off_grid"].add(conc)
            continue
        per_drug[drug]["matched"].add(conc)
        key = (model, drug, conc, assay, duration)
        if key in matched:
            raise ValueError(f"Two CONC spellings give one concentration for {key}")
        matched[key] = {**info, "dose_code": code, "tested": tested}
    return matched, tally, per_drug


def build_cohort(identity_rows, experiments, plate_table, dose_table, tissue_levels, drugs, cmp_models, depmap,
                 catalog, expression_ids, dev, donor_role):
    """One row per verified drug, PRISM-tested dose, eligible cell model, donor and assay condition."""
    pairs = verified_pairs(identity_rows)
    raw_models = {}
    for info in plate_table.values():
        if info["model"]:
            raw_models.setdefault(info["model"], {"cosmic": set(), "names": set()})
            raw_models[info["model"]]["cosmic"].update(c for c in info["cosmic"] if c not in MISSING)
            raw_models[info["model"]]["names"].update(info["cell_line"])
    models = {}
    for model_id, raw in sorted(raw_models.items()):
        cosmic = sorted(raw["cosmic"])
        if len(cosmic) > 1:
            models[model_id] = {"sanger_model_id": model_id, "depmap_id": None,
                                "status": "unknown:several_cosmic_ids_in_raw_data"}
            continue
        models[model_id] = model_identity(model_id, cosmic[0] if cosmic else None, cmp_models, depmap, catalog,
                                          expression_ids, dev)
        models[model_id]["name"] = sorted(raw["names"])[0] if raw["names"] else ""
    eligible = {m: v for m, v in models.items() if v["status"] == "eligible"}
    by_ach = Counter(v["depmap_id"] for v in eligible.values())
    for model_id, info in list(eligible.items()):
        if by_ach[info["depmap_id"]] > 1:
            models[model_id]["status"] = "unknown:two_sanger_models_share_a_depmap_id"
            del eligible[model_id]
    donors = donor_components(eligible)
    matched, dose_tally, per_drug = match_doses(experiments, pairs, dose_table)
    rows = []
    not_eligible = Counter()
    for (model, drug, conc, assay, duration), info in sorted(matched.items(), key=lambda kv: (
            int(kv[0][1]), -kv[0][2], kv[0][0])):
        if model not in eligible:
            not_eligible[models.get(model, {"status": "unknown:model_without_valid_plate"})["status"]] += 1
            continue
        if duration != "4":
            raise ValueError(f"Unexpected DURATION {duration}")
        entry, broad = eligible[model], pairs[drug]
        group = entry.get("catalog_group")
        rows.append({
            "row_id": f"GDSC2-8.5|{drug}|{conc!r}|{model}|{assay}|{duration}d",
            "prism_broad_id": broad, "gdsc_drug_id": drug, "gdsc_drug_name": drugs[drug]["name"],
            "gdsc_conc_uM": repr(conc), "dose_code": info["dose_code"], "prism_tested_conc_uM": repr(info["tested"]),
            "dose_fold_difference": f"{10 ** abs(math.log10(conc) - math.log10(info['tested'])):.4f}",
            "sanger_model_id": model, "depmap_id": entry["depmap_id"], "cell_line_name": entry["name"],
            "donor_group": donors[model], "depmap_patient_id": entry["depmap_patient"],
            "prism_role_of_donor": donor_role.get(group, "not_in_prism_split") if group else "not_in_prism_split",
            "oncotree_lineage": entry["lineage"],
            "lineage_seen_by_tissue_model": "yes" if entry["lineage"] in tissue_levels[broad] else "no",
            "assay": assay, "duration_days": duration, "exposure_h": 24 * int(duration),
            "n_plates": info["n_plates"], "n_wells": info["n_wells"]})
    return rows, {"models": models, "pairs": pairs, "dose_tally": dict(dose_tally),
                  "per_drug_doses": {d: {k: sorted(v) for k, v in e.items()} for d, e in per_drug.items()},
                  "experiments_on_models_not_eligible": dict(not_eligible)}


def cohort_counts(rows, detail, identity_rows, experiments, n_raw_drugs, n_raw_models):
    """Counts for the report: the waterfall from GDSC2 to the cohort, and donors per drug and dose."""
    pairs = detail["pairs"]
    status = Counter(v["status"] for v in detail["models"].values())
    identity = Counter()
    seen = set()
    for row in identity_rows:
        if row["identity"] == "verified":
            identity["verified"] += 1
            seen.add(row["gdsc_drug_id"])
    reasons = defaultdict(set)
    for row in identity_rows:
        if row["gdsc_drug_id"] not in seen:
            reasons[row["gdsc_drug_id"]].add(row["reason"])
    order = ("gdsc_structure_synonym_conflict", "gdsc_structure_several_structures",
             "stereochemistry_or_isotope_layer_differs", "structures_differ",
             "depmap_crossref_points_to_a_different_structure", "several_prism_compounds_share_this_structure",
             "prism_structure_several_structures", "gdsc_structure_no_pubchem_record",
             "no_prism_compound_with_this_structure_or_name", "drug_id_not_in_screened_compounds_file")
    for drug, why in reasons.items():
        pick = next((r for r in order if r in why), sorted(why)[0])
        identity["unknown:" + pick] += 1
    groups = defaultdict(lambda: {"models": set(), "donors": set(), "lineages": set(), "wells": 0})
    for row in rows:
        g = groups[(row["prism_broad_id"], row["gdsc_drug_id"], row["gdsc_drug_name"], row["gdsc_conc_uM"],
                    row["dose_code"], row["prism_tested_conc_uM"])]
        g["models"].add(row["sanger_model_id"])
        g["donors"].add(row["donor_group"])
        g["wells"] += int(row["n_wells"])
    per_group = []
    for (broad, drug, name, conc, code, tested), g in sorted(groups.items(), key=lambda kv: (int(kv[0][1]),
                                                                                           -float(kv[0][3]))):
        per_group.append({"prism_broad_id": broad, "gdsc_drug_id": drug, "gdsc_drug_name": name,
                          "gdsc_conc_uM": conc, "dose_code": code, "prism_tested_conc_uM": tested,
                          "eligible_cell_models": len(g["models"]), "eligible_donor_groups": len(g["donors"]),
                          "wells": g["wells"],
                          "meets_minimum": len(g["models"]) >= MIN_GROUP_CELLS and len(g["donors"]) >= MIN_GROUP_DONORS})
    kept = [g for g in per_group if g["meets_minimum"]]
    kept_keys = {(g["gdsc_drug_id"], g["gdsc_conc_uM"]) for g in kept}
    kept_rows = [r for r in rows if (r["gdsc_drug_id"], r["gdsc_conc_uM"]) in kept_keys]
    roles = Counter()
    for donor, role in {(r["donor_group"], r["prism_role_of_donor"]) for r in kept_rows}:
        roles[role] += 1
    drugs_with_wells = {k[1] for k in experiments}
    summary = {
        "gdsc2_drug_ids_in_raw_data": n_raw_drugs, "gdsc2_models_in_raw_data": n_raw_models,
        "compound_identity": dict(sorted(identity.items())),
        "verified_gdsc_drug_ids": len(pairs), "verified_prism_compounds": len(set(pairs.values())),
        "verified_drug_ids_with_usable_single_agent_wells": len(drugs_with_wells),
        "verified_drug_ids_with_a_prism_tested_dose": len({d for d, e in detail["per_drug_doses"].items()
                                                            if e["matched"]}),
        "verified_drug_ids_without_a_prism_tested_dose": sorted(
            (d for d, e in detail["per_drug_doses"].items() if not e["matched"]), key=int),
        "dose_matching": detail["dose_tally"],
        "model_identity": dict(sorted(status.items())),
        "experiments_dropped_because_the_model_is_not_eligible": detail["experiments_on_models_not_eligible"],
        "cohort_before_group_minimum": {
            "rows": len(rows), "drug_dose_groups": len(per_group),
            "gdsc_drug_ids": len({r["gdsc_drug_id"] for r in rows}),
            "prism_compounds": len({r["prism_broad_id"] for r in rows}),
            "cell_models": len({r["sanger_model_id"] for r in rows}),
            "donor_groups": len({r["donor_group"] for r in rows})},
        "group_minimum": {"cell_models": MIN_GROUP_CELLS, "donor_groups": MIN_GROUP_DONORS},
        "cohort": {
            "rows": len(kept_rows), "drug_dose_groups": len(kept),
            "gdsc_drug_ids": len({r["gdsc_drug_id"] for r in kept_rows}),
            "prism_compounds": len({r["prism_broad_id"] for r in kept_rows}),
            "cell_models": len({r["sanger_model_id"] for r in kept_rows}),
            "unique_donor_groups": len({r["donor_group"] for r in kept_rows}),
            "donor_groups_by_prism_role": dict(sorted(roles.items())),
            "wells": sum(int(r["n_wells"]) for r in kept_rows),
            "rows_with_lineage_seen_by_tissue_model": sum(r["lineage_seen_by_tissue_model"] == "yes"
                                                          for r in kept_rows),
            "doses_per_compound": dict(sorted(Counter(Counter(
                g["prism_broad_id"] for g in kept).values()).items())),
            "dose_codes": dict(sorted(Counter(g["dose_code"] for g in kept).items()))},
        "earlier_estimate": EARLIER_ESTIMATE,
    }
    return summary, per_group, kept_rows


EARLIER_COVERAGE = ROOT / "experiments" / "results" / "study-coverage-0.3.0.csv"


def reconcile_with_earlier(kept_rows, identity_rows, detail, experiments, dose_table, catalog, expression_ids, roles,
                           coverage_path=EARLIER_COVERAGE):
    """Why the cohort differs from the earlier estimates (68 name-matched drugs with a grid dose, 471 donors)."""
    import study_import as si

    cohort_broads = {r["prism_broad_id"] for r in kept_rows}
    cohort_models = {r["sanger_model_id"] for r in kept_rows}
    by_broad = defaultdict(list)
    for row in identity_rows:
        if row["prism_broad_id"]:
            by_broad[row["prism_broad_id"]].append(row)
    earlier = []
    with open(coverage_path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["in_0_3_0_benchmark"] == "True" and int(row["prism_grid_doses_matched_within_10pct"] or 0) > 0:
                earlier.append(row)
    fate, lost = Counter(), []
    for row in earlier:
        broad = row["prism_broad_id"]
        if broad in cohort_broads:
            fate["in_cohort"] += 1
            continue
        evidence = by_broad.get(broad, [])
        if any(e["identity"] == "verified" for e in evidence):
            reason = "no_gdsc_concentration_within_1.10_fold_of_a_concentration_prism_tested"
        elif evidence:
            reason = "identity_unknown:" + sorted({e["reason"] for e in evidence})[0]
        else:
            reason = "identity_unknown:name_matched_gdsc_drug_resolves_to_no_or_another_structure"
        fate[reason] += 1
        lost.append({"prism_broad_id": broad, "prism_name": row["prism_name"], "gdsc_drug_ids": row["gdsc_drug_ids"],
                     "reason": reason})
    earlier_broads = {r["prism_broad_id"] for r in earlier}
    gained = []
    for broad in sorted(cohort_broads - earlier_broads):
        evidence = [e for e in by_broad[broad] if e["identity"] == "verified"]
        names = sorted({e["name_match"] for e in evidence})
        gained.append({"prism_broad_id": broad, "prism_names": evidence[0]["prism_names"],
                       "gdsc_drug_ids": ";".join(e["gdsc_drug_id"] for e in evidence),
                       "why_absent_before": "found by structure, names differ" if names == ["no"] else
                       "its GDSC2 concentrations match a concentration PRISM tested, not the nominal 10/4^k grid"})
    cmp_old = si.read_cmp_models(CMP_MODELS)
    catalog_donor = {c: v["donor_group"] for c, v in catalog.items() if v["donor_group"]}
    mapping, _conflicts = si.model_mapping(list(detail["models"]), cmp_old, catalog_donor, expression_ids)
    earlier_models = {m for m, e in mapping.items() if e.get("has_expression_24q4")
                      and roles.get(e.get("donor_group"), "not_in_prism_split") not in ("train", "val_donor")}
    model_fate = Counter()
    for model in earlier_models:
        if model in cohort_models:
            model_fate["in_cohort"] += 1
        else:
            status = detail["models"][model]["status"]
            model_fate["eligible_but_no_cohort_experiment" if status == "eligible" else status] += 1
    return {
        "drugs": {"earlier_estimate": len(earlier),
                  "earlier_rule": "benchmark drug with a GDSC name or synonym match and a GDSC2 concentration within "
                                  "10% of the nominal PRISM grid; structures unverified",
                  "of_those": dict(sorted(fate.items())), "no_longer_included": lost,
                  "cohort_compounds": len(cohort_broads), "cohort_compounds_not_in_the_earlier_estimate": gained},
        "donors": {"earlier_estimate": len(earlier_models),
                   "earlier_rule": "GDSC2 model with one DepMap id in Cell Model Passports and 24Q4 expression whose "
                                   "catalog donor group is not a refit donor; no patient-level or reciprocal check",
                   "of_those": dict(sorted(model_fate.items())),
                   "cohort_donor_groups": len({r["donor_group"] for r in kept_rows}),
                   "cohort_models_not_in_the_earlier_estimate": len(cohort_models - earlier_models)},
    }


def write_table(rows, fields, path):
    """Write a table deterministically (gzip with no timestamp when the name ends in .gz)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    data = buffer.getvalue().encode("utf-8")
    if path.suffix == ".gz":
        with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
            handle.write(data)
    else:
        path.write_bytes(data)
    return path


def read_table(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


# ---------------------------------------------------------------------------
# Steps
# ---------------------------------------------------------------------------

IDENTITY_CSV = EXP_DIR / "compound-identity.csv"
MODEL_CSV = EXP_DIR / "cell-model-identity.csv"
GROUPS_CSV = EXP_DIR / "cohort-donors-per-drug-and-dose.csv"
COUNTS_JSON = EXP_DIR / "cohort-counts.json"
COHORT_CSV = EXP_DIR / "cohort.csv.gz"
PREDICTIONS_CSV = EXP_DIR / "predictions.csv.gz"
SCAN_CACHE = LOCAL_DIR / "well-scan.json"


def load_checkpoints(root=CHECKPOINT_ROOT):
    import equation_benchmark as eb

    records, manifests, doses = {}, {}, {}
    for equation, path in checkpoint_paths(root).items():
        records[equation], manifests[equation] = checkpoint_record(path)
        doses[equation] = eb.checkpoint_dose_table(path, manifests[equation])
    checks = same_development_fit(manifests, doses)
    if not all(checks.values()):
        raise ValueError(f"The four checkpoints were not fitted on the same development data: {checks}")
    return records, manifests, doses[EQUATIONS[0]], checks


def run_identity(fetch=True, log=print):
    """Compound identity evidence for every GDSC2 drug id in the raw data (needs RDKit; PubChem unless cached)."""
    _records, manifests, _doses, _checks = load_checkpoints()
    broads = [c["broad_id"] for c in manifests[EQUATIONS[0]]["compounds"]]
    drugs = read_screened()
    drug_ids = set()
    for _barcode, _plate, wells in iter_plates(RAW_ZIP):
        for rows in wells.values():
            drug_ids.update(r[1] for r in rows if r[1] not in MISSING)
    known = {d: drugs[d] for d in drug_ids if d in drugs}
    if fetch:
        cache = fetch_pubchem(known, log=log)
    else:
        cache = json.loads(PUBCHEM_CACHE.read_text(encoding="utf-8"))
    rows = compound_identity(broads, drug_ids, drugs, cache, portal=portal_crossref())
    write_identity(rows, IDENTITY_CSV)
    stamps = sorted(v["retrieved_utc"] for v in cache.values())
    sources = {
        "prism_structures": {"file": PRISM_TREATMENTS.name, "sha256": sha256_file(PRISM_TREATMENTS),
                             "column": "smiles"},
        "gdsc_names": {"file": SCREENED.name, "sha256": sha256_file(SCREENED), "columns": ["DRUG_NAME", "SYNONYMS"]},
        "pubchem": {"service": "PUG REST compound/name/<name>/property/InChIKey,IsomericSMILES",
                    "names_looked_up": len(cache), "retrieved_utc": [stamps[0], stamps[-1]] if stamps else None,
                    "local_cache_sha256": sha256_file(PUBCHEM_CACHE)},
        "depmap_crossref": {"file": "PortalCompounds.csv (DepMap Public 24Q4)", "sha256": sha256_file(PORTAL_COMPOUNDS),
                            "url": "https://ndownloader.figshare.com/files/51065762"},
        "gdsc_own_structure_annotation": "not available: release 8.5 files carry names, synonyms and targets only, "
                                         "and www.cancerrxgene.org answered HTTP 410 (retired) on 2026-12-02",
        "standardization": "RDKit largest fragment, uncharged; standard InChIKey of that parent",
    }
    import rdkit

    sources["rdkit_version"] = rdkit.__version__
    return rows, sources


def scan_cached(drug_ids, log=print):
    """The well scan for the verified drug ids, cached by raw-file hash and drug-id set."""
    LOCAL_DIR.mkdir(parents=True, exist_ok=True)
    key = canonical_sha256({"raw": sha256_file(RAW_ZIP), "drugs": sorted(drug_ids), "min": MIN_CONTROL_WELLS,
                            "version": 2})
    if SCAN_CACHE.exists():
        saved = json.loads(SCAN_CACHE.read_text(encoding="utf-8"))
        if saved.get("key") == key:
            experiments = {tuple(k.split("|")): v for k, v in saved["experiments"].items()}
            return experiments, saved["plates"], saved["scan"]
    log("Scanning raw GDSC2 well metadata (INTENSITY is cut off before parsing)")
    experiments, plates, scan = scan_wells(RAW_ZIP, drug_ids)
    SCAN_CACHE.write_text(json.dumps({"key": key, "experiments": {"|".join(k): v for k, v in experiments.items()},
                                      "plates": plates, "scan": scan}), encoding="utf-8")
    return experiments, plates, scan


def split_roles(groups_from_checkpoint):
    """Catalog donor group -> train / val_donor / frozen_holdout, from the locked split."""
    import donor_signal_diagnostic as dsd

    _config, _frame, partition = dsd.load_frame_and_partition()
    roles = {}
    for donor in partition["train_donors"]:
        roles[donor] = "train"
    for donor in partition["val_donors"]:
        roles[donor] = "val_donor"
    for donor in partition["frozen_test_donors"]:
        roles[donor] = "frozen_holdout"
    refit = {d for d, r in roles.items() if r in ("train", "val_donor")}
    if refit != set(groups_from_checkpoint):
        raise ValueError("The locked split's train and val_donor groups differ from the checkpoint's refit donors")
    return roles, partition["manifest_sha256"]


def check_expression(cell_ids, max_cells=None):
    """Compare the cached expression rows of the cohort cells with the published CSV, gene header by gene header."""
    import numpy as np

    source = DEPMAP_DIR / "OmicsExpressionProteinCodingGenesTPMLogp1.csv"
    ids = json.loads((DEPMAP_DIR / "expression_ids.json").read_text(encoding="utf-8"))
    genes = json.loads((DEPMAP_DIR / "expression_genes.json").read_text(encoding="utf-8"))
    matrix = np.load(DEPMAP_DIR / "expression.npy", mmap_mode="r")
    row_of = {c: i for i, c in enumerate(ids)}
    wanted = set(cell_ids)
    checked, worst, nonfinite = 0, 0.0, 0
    with open(source, newline="", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\r\n").split(",")
        if header[1:] != genes:
            raise ValueError("Cached expression gene headers differ from the published CSV")
        for line in handle:
            cell, _, rest = line.partition(",")
            if cell not in wanted:
                continue
            values = np.array(rest.rstrip("\r\n").split(","), dtype=np.float64)
            cached = np.asarray(matrix[row_of[cell]], dtype=np.float64)
            nonfinite += int((~np.isfinite(cached)).sum())
            worst = max(worst, float(np.nanmax(np.abs(values.astype(np.float32) - cached))))
            checked += 1
            if max_cells and checked >= max_cells:
                break
    return {"source_file": source.name, "source_md5_recorded": json.loads(
                (DEPMAP_DIR / "expression_manifest.json").read_text(encoding="utf-8")).get("source_md5"),
            "cells_checked": checked, "cells_expected": len(wanted), "max_abs_difference_float32": worst,
            "nonfinite_values": nonfinite, "gene_columns": len(genes)}


def run_cohort(log=print):
    """Build the cohort from metadata and write the committed tables and counts."""
    import equation_benchmark as eb

    records, manifests, dose_table, checks = load_checkpoints()
    identity_rows = read_identity(IDENTITY_CSV)
    pairs = verified_pairs(identity_rows)
    experiments, plate_table, scan = scan_cached(set(pairs), log=log)
    catalog, depmap, cmp_models = read_catalog(), read_depmap_models(), read_cmp()
    first = manifests[EQUATIONS[0]]
    groups = development_groups(first, catalog)
    roles, split_sha = split_roles(groups)
    dev = development_donor_keys(groups, catalog, depmap, cmp_models)
    if not dev["complete"]:
        raise ValueError(f"Refit donors cannot all be identified: {dev['cells_without_depmap_patient']} "
                         f"{dev['groups_without_catalog_cells']}")
    lineage_conflicts = [c for c, v in first["cells"].items() if depmap.get(c, {}).get("lineage") != v["lineage"]]
    expression_ids = set(json.loads((DEPMAP_DIR / "expression_ids.json").read_text(encoding="utf-8")))
    genes = json.loads((DEPMAP_DIR / "expression_genes.json").read_text(encoding="utf-8"))
    if genes != first["features"]["gene_ids"]:
        raise ValueError("Expression gene headers differ from the checkpoints' gene columns")
    tissue = {c["broad_id"]: set(c["levels"]) for c in manifests["E1_tissue"]["compounds"]}
    drugs = read_screened()
    rows, detail = build_cohort(identity_rows, experiments, plate_table, dose_table, tissue, drugs, cmp_models,
                                depmap, catalog, expression_ids, dev, roles)
    n_raw_drugs = len({r["gdsc_drug_id"] for r in identity_rows})
    summary, per_group, kept = cohort_counts(rows, detail, identity_rows, experiments, n_raw_drugs,
                                             len(detail["models"]))
    expression = check_expression({r["depmap_id"] for r in kept})
    summary["versus_earlier_estimate"] = reconcile_with_earlier(kept, identity_rows, detail, experiments, dose_table,
                                                                catalog, expression_ids, roles)
    shared = eb.shared_entrez_ids(genes)
    summary.update({
        "experiment_id": EXPERIMENT_ID, "created_utc": now_utc(),
        "raw_scan": scan, "plates": {"n": len(plate_table),
                                     "negative_control_wells_per_plate": _min_median_max(
                                         [p["negative_control"] for p in plate_table.values()]),
                                     "blank_wells_per_plate": _min_median_max(
                                         [p["blank"] for p in plate_table.values()])},
        "refit_donors": {"groups": len(groups), "cells_in_those_groups": len(dev["cells"]),
                         "depmap_patient_ids": len(dev["depmap_patients"]),
                         "sanger_patient_ids": len(dev["sanger_patients"]), "split_manifest_sha256": split_sha,
                         "development_donor_groups_sha256": first["split"]["development_donor_groups_sha256"],
                         "checkpoint_lineages_differing_from_depmap_model_table": len(lineage_conflicts)},
        "expression": {**expression, "gene_identifier": "symbol and Entrez id from the column header",
                       "entrez_ids_on_two_columns": len(shared),
                       "columns_identical_to_checkpoint_gene_columns": True},
        "same_development_fit": checks,
    })
    write_table(kept, COHORT_FIELDS, COHORT_CSV)
    write_table(per_group, list(per_group[0]) if per_group else ["gdsc_drug_id"], GROUPS_CSV)
    model_rows = [{"sanger_model_id": m, "depmap_id": v.get("depmap_id") or "", "status": v["status"],
                   "depmap_patient_id": v.get("depmap_patient") or "", "sanger_patient_id": v.get("sanger_patient") or "",
                   "catalog_donor_group": v.get("catalog_group") or "", "oncotree_lineage": v.get("lineage") or "",
                   "identifiers_agreeing": v.get("n_identifiers_agreeing", "")}
                  for m, v in sorted(detail["models"].items())]
    write_table(model_rows, list(model_rows[0]), MODEL_CSV)
    summary["files"] = {p.name: sha256_file(p) for p in (IDENTITY_CSV, MODEL_CSV, GROUPS_CSV, COHORT_CSV)}
    COUNTS_JSON.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return summary


def _min_median_max(values):
    values = sorted(values)
    return {"min": values[0], "median": values[len(values) // 2], "max": values[-1]} if values else None


# ---------------------------------------------------------------------------
# Plan, predictions and receipt (label-free)
# ---------------------------------------------------------------------------

PLAN_FORMAT = "qhl-external-test-plan/1"
RECEIPT_FORMAT = "qhl-external-test-receipt/1"
RESULT_FORMAT = "qhl-external-test-result/1"
REGISTRY_COMMITTED = ROOT / "experiments" / "data-manifests" / "study-registry.json"
RESULT_PATH = EXP_DIR / "result.json"
OPEN_PHRASE = "open GDSC2 8.5 outcomes once"
CODE_FILES = ("src/external_test.py", "src/equation_benchmark.py", "src/study_import.py")
PREDICTION_FIELDS = ("row_id", "prism_broad_id", "gdsc_drug_id", "gdsc_conc_uM", "dose_code", "sanger_model_id",
                     "depmap_id", "donor_group") + EQUATIONS
NEVER_READ = {"raw": [RAW_RESERVED], "fitted": ["LN_IC50", "AUC", "RMSE", "Z_SCORE"]}


def load_plan(path=PLAN_PATH):
    path = Path(path)
    plan = json.loads(path.read_text(encoding="utf-8"))
    if plan.get("format") != PLAN_FORMAT:
        raise ValueError("Not an external-test analysis plan")
    if plan["labels"]["min_control_wells"] != MIN_CONTROL_WELLS or \
            plan["cohort"]["group_minimum"] != {"cell_models": MIN_GROUP_CELLS, "donor_groups": MIN_GROUP_DONORS}:
        raise ValueError("The plan's minimums differ from the ones the cohort was built with")
    if tuple(plan["scoring"]["primary_comparison"]) != ("E2_expression", "E1_tissue") or \
            set(plan["models"]) - {"fit"} != set(EQUATIONS):
        raise ValueError("The plan's models differ from the four frozen checkpoints")
    return plan, sha256_file(path)


def compute_predictions(log=print):
    """Label-free predictions of the four checkpoints for every cohort row: ``(cohort, prediction rows)``."""
    import numpy as np

    import equation_benchmark as eb

    _records, _manifests, _doses, _checks = load_checkpoints()
    cohort = read_table(COHORT_CSV)
    genes = json.loads((DEPMAP_DIR / "expression_genes.json").read_text(encoding="utf-8"))
    ids = json.loads((DEPMAP_DIR / "expression_ids.json").read_text(encoding="utf-8"))
    matrix = np.load(DEPMAP_DIR / "expression.npy", mmap_mode="r")
    row_of = {c: i for i, c in enumerate(ids)}
    cells = sorted({r["depmap_id"] for r in cohort})
    frame = eb.ExpressionFrame(genes, {c: np.asarray(matrix[row_of[c]], dtype=np.float32).astype(np.float64)
                                       for c in cells})
    lineage = {r["depmap_id"]: r["oncotree_lineage"] for r in cohort}
    requests = [{"cell_id": r["depmap_id"], "compound_id": r["prism_broad_id"], "concentration": r["gdsc_conc_uM"],
                 "unit": "uM", "dose_code": r["dose_code"]} for r in cohort]
    columns = {}
    for equation, path in checkpoint_paths().items():
        log(f"Predicting {len(requests)} rows with {equation}")
        records = eb.predict_requests(path, requests, frame, lineage, strict=True)
        for row, record in zip(cohort, records):
            if record["dose_code"] != int(row["dose_code"]) or \
                    repr(record["tested_concentration_uM"]) != row["prism_tested_conc_uM"]:
                raise ValueError(f"Dose of {row['row_id']} differs between cohort and inference")
            if equation == "E1_tissue" and record["lineage_seen"] != (row["lineage_seen_by_tissue_model"] == "yes"):
                raise ValueError(f"Lineage coverage of {row['row_id']} differs between cohort and inference")
        columns[equation] = [record["prediction"] for record in records]
    rows = []
    for i, row in enumerate(cohort):
        out = {k: row[k] for k in PREDICTION_FIELDS if k in row}
        for equation in EQUATIONS:
            value = columns[equation][i]
            if value is None or not math.isfinite(value):
                raise ValueError(f"No finite {equation} prediction for {row['row_id']}")
            out[equation] = repr(value)
        rows.append(out)
    return cohort, rows


def run_predict(log=print):
    """Write the label-free predictions. Run with one BLAS thread: more threads change last bits."""
    cohort, rows = compute_predictions(log=log)
    write_table(rows, PREDICTION_FIELDS, PREDICTIONS_CSV)
    return prediction_summary(cohort, rows)


def regeneration_check(predictions):
    """Recompute the predictions from the checkpoints and compare them with the frozen table."""
    import os
    import platform

    import numpy as np

    _cohort, fresh = compute_predictions(log=lambda *_: None)
    if [r["row_id"] for r in fresh] != [r["row_id"] for r in predictions]:
        raise ValueError("Recomputed predictions list other rows than the frozen table")
    differing, largest = 0, 0.0
    for old, new in zip(predictions, fresh):
        for equation in EQUATIONS:
            if old[equation] != new[equation]:
                differing += 1
                largest = max(largest, abs(float(old[equation]) - float(new[equation])))
    if largest > 1e-12:
        raise ValueError(f"The frozen predictions differ from the checkpoints' by {largest}")
    return {"values": len(fresh) * len(EQUATIONS), "values_not_bit_identical": differing,
            "max_abs_difference": largest, "tolerance": 1e-12,
            "environment": {"python": platform.python_version(), "numpy": np.__version__,
                            "machine": platform.machine(),
                            "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS")},
            "note": "The table was written with one BLAS thread. Other thread counts change last bits only "
                    "(largest difference seen 1.3e-15), so scoring uses the frozen table and does not recompute it."}


def prediction_summary(cohort, predictions):
    """Label-free description of the predictions: size of each model's predicted cell effects."""
    import numpy as np

    group = defaultdict(list)
    for i, row in enumerate(cohort):
        group[group_key(row)].append(i)
    out = {"rows": len(predictions), "inference": None, "models": {}}
    import equation_benchmark as eb

    out["inference"] = eb.INFERENCE_VERSION
    for equation in EQUATIONS:
        values = np.array([float(r[equation]) for r in predictions])
        deviation = np.empty_like(values)
        for members in group.values():
            deviation[members] = values[members] - values[members].mean()
        out["models"][equation] = {"mean_prediction": float(values.mean()),
                                   "mean_absolute_predicted_cell_effect": float(np.abs(deviation).mean()),
                                   "sd_predicted_cell_effect": float(deviation.std())}
    return out


def git_head():
    import subprocess

    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                              check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def source_hashes():
    """SHA-256 of every source file the cohort and predictions were built from."""
    files = {
        "gdsc2_raw": RAW_ZIP, "gdsc_screened_compounds": SCREENED, "gdsc_raw_data_dictionary": RAW_DICTIONARY,
        "cell_model_passports_model_list": CMP_MODELS, "depmap_24q4_model_table": DEPMAP_MODEL,
        "depmap_24q4_portal_compounds": PORTAL_COMPOUNDS, "prism_19q4_treatment_info": PRISM_TREATMENTS,
        "qhl_cell_catalog": CATALOG, "depmap_24q4_expression_matrix_cache": DEPMAP_DIR / "expression.npy",
        "depmap_24q4_expression_gene_headers": DEPMAP_DIR / "expression_genes.json",
        "depmap_24q4_expression_cell_ids": DEPMAP_DIR / "expression_ids.json",
        "pubchem_name_lookups_cache": PUBCHEM_CACHE,
    }
    out = {name: {"file": path.name, "bytes": path.stat().st_size, "sha256": sha256_file(path)}
           for name, path in files.items()}
    out["gdsc2_raw"]["source_url"] = ("https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/"
                                      "GDSC2_public_raw_data_27Oct23.csv.zip")
    out["gdsc2_raw"]["release"] = "GDSC2 8.5 (27Oct23)"
    out["depmap_24q4_expression_matrix_cache"]["published_csv_md5"] = json.loads(
        (DEPMAP_DIR / "expression_manifest.json").read_text(encoding="utf-8")).get("source_md5")
    return out


def build_receipt(prediction_stats=None):
    """Hashes of everything the scoring run depends on. Written before any outcome is read."""
    import study_import as si

    plan, plan_sha = load_plan()
    records, _manifests, _doses, checks = load_checkpoints()
    counts = json.loads(COUNTS_JSON.read_text(encoding="utf-8"))
    cohort = read_table(COHORT_CSV)
    predictions = read_table(PREDICTIONS_CSV)
    if [r["row_id"] for r in cohort] != [r["row_id"] for r in predictions]:
        raise ValueError("Cohort and predictions do not list the same rows in the same order")
    registry = si.load_registry(REGISTRY_COMMITTED)
    release = registry["releases"]["GDSC2@8.5"]
    if release["role"] != "reserved_confirmation":
        raise ValueError(f"GDSC2 8.5 is {release['role']}; a receipt needs unopened outcomes")
    body = {
        "format": RECEIPT_FORMAT, "experiment_id": EXPERIMENT_ID, "created_utc": now_utc(),
        "git_head_when_written": git_head(),
        "plan": {"path": str(PLAN_PATH.relative_to(ROOT)), "sha256": plan_sha},
        "cohort": {"path": str(COHORT_CSV.relative_to(ROOT)), "sha256": sha256_file(COHORT_CSV), "rows": len(cohort),
                   **{k: counts["cohort"][k] for k in ("drug_dose_groups", "gdsc_drug_ids", "prism_compounds",
                                                       "cell_models", "unique_donor_groups")}},
        "evidence": {p.name: sha256_file(p) for p in (IDENTITY_CSV, MODEL_CSV, GROUPS_CSV, COUNTS_JSON,
                                                      EXP_DIR / "compound-identity-sources.json")},
        "predictions": {"path": str(PREDICTIONS_CSV.relative_to(ROOT)), "sha256": sha256_file(PREDICTIONS_CSV),
                        "rows": len(predictions), "columns": list(PREDICTION_FIELDS),
                        **(prediction_stats or prediction_summary(cohort, predictions)),
                        "recomputed_from_the_checkpoints": regeneration_check(predictions)},
        "checkpoints": {eq: {**records[eq], "role": ROLES[eq]} for eq in EQUATIONS},
        "same_development_fit": checks,
        "sources": source_hashes(),
        "study_manifests": {key: entry["manifests"][-1] for key, entry in sorted(registry["releases"].items())},
        "code": {name: sha256_file(ROOT / name) for name in CODE_FILES},
        "outcome_access": {
            "gdsc2_8.5_registry_role": release["role"],
            "columns_never_read": NEVER_READ,
            "statement": "No GDSC2 response value was read to build the cohort, the plan, the predictions or this "
                         "receipt: INTENSITY is cut off every raw line before parsing and the fitted-curve columns "
                         "were never loaded."},
        "scoring_command": f'python src/external_test.py score --confirm "{OPEN_PHRASE}"',
    }
    body["receipt_sha256"] = canonical_sha256(body)
    RECEIPT_PATH.write_text(json.dumps(body, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return body


def verify_receipt(receipt_path=RECEIPT_PATH, plan_path=PLAN_PATH, cohort_path=COHORT_CSV,
                   predictions_path=PREDICTIONS_CSV, raw_path=RAW_ZIP, code_root=ROOT, checkpoints=None):
    """Compare the receipt with the files on disk. Returns ``(receipt, problems, code_changes)``.

    ``raw_path=None`` leaves the raw file unchecked (it is not in Git); scoring always checks it.
    """
    receipt = json.loads(Path(receipt_path).read_text(encoding="utf-8"))
    problems, code_changes = [], []
    body = {k: v for k, v in receipt.items() if k != "receipt_sha256"}
    if receipt.get("format") != RECEIPT_FORMAT or canonical_sha256(body) != receipt.get("receipt_sha256"):
        problems.append("receipt does not match its own SHA-256")
    checks = [("plan", plan_path, receipt["plan"]["sha256"]), ("cohort", cohort_path, receipt["cohort"]["sha256"]),
              ("predictions", predictions_path, receipt["predictions"]["sha256"])]
    if raw_path is not None:
        checks.append(("GDSC2 raw data", raw_path, receipt["sources"]["gdsc2_raw"]["sha256"]))
    for label, path, recorded in checks:
        if not Path(path).exists():
            problems.append(f"{label} file is missing")
        elif sha256_file(path) != recorded:
            problems.append(f"{label} differs from the receipt")
    for name, recorded in receipt["code"].items():
        path = Path(code_root) / name
        if not path.exists() or sha256_file(path) != recorded:
            code_changes.append(name)
    for equation, path in (checkpoints or {}).items():
        if Path(path).exists():
            record, _ = checkpoint_record(path)
            for key in ("manifest_sha256", "arrays_sha256", "reference_predictions_sha256"):
                if record[key] != receipt["checkpoints"][equation][key]:
                    problems.append(f"checkpoint {equation} {key} differs from the receipt")
    return receipt, problems, code_changes


# ---------------------------------------------------------------------------
# Scoring (the only code that reads INTENSITY)
# ---------------------------------------------------------------------------

_NUMBER = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$")


def _intensity(text):
    """A finite reading, or ``None``. Only plain decimal or exponent notation counts as a number."""
    if text is None:
        return None
    text = text.strip()
    if text in MISSING or not _NUMBER.match(text):
        return None
    value = float(text)
    return value if math.isfinite(value) else None


def _reading_problem(text):
    """Why a reading is not used: it is missing, or it is text that is not a finite number."""
    missing = text is None or text.strip() in MISSING
    return "without_intensity" if missing else "with_unreadable_intensity"


def group_key(row):
    """The scoring group of a cohort row: drug id, concentration, exposure and assay."""
    return (row["gdsc_drug_id"], row["gdsc_conc_uM"], row["duration_days"], row["assay"])


def _median(values):
    values = sorted(values)
    n = len(values)
    return values[n // 2] if n % 2 else 0.5 * (values[n // 2 - 1] + values[n // 2])


def build_labels(raw_path, cohort_rows, plan, floors=None):
    """Labels for the cohort rows from raw intensities, by the plan's rules.

    Returns ``({floor_log2: {row_id: label}}, report)``. Intensities are read
    for the cohort's drug wells and for the control wells of their plates; no
    other value is used.
    """
    rules = plan["labels"]
    floors = [rules["floor_log2"]] + [f for f in (floors or []) if f != rules["floor_log2"]]
    min_wells = rules["min_control_wells"]
    wanted = {(r["sanger_model_id"], r["gdsc_drug_id"], float(r["gdsc_conc_uM"]), r["assay"], r["duration_days"]):
              r["row_id"] for r in cohort_rows}
    drug_ids = {r["gdsc_drug_id"] for r in cohort_rows}
    models = {r["sanger_model_id"] for r in cohort_rows}
    plate_values = defaultdict(list)          # row_id -> per-plate lists of normalized well values
    tally, ratios = Counter(), []
    for barcode, plate, wells in iter_plates(raw_path, read_intensity=True):
        tally["plates"] += 1
        if plate_problem(plate) is not None:
            tally["plates_excluded:inconsistent_plate_metadata"] += 1
            continue
        model = next(iter(plate["SANGER_MODEL_ID"]))
        if model not in models:
            continue
        assay, duration = next(iter(plate["ASSAY"])), next(iter(plate["DURATION"]))
        negative, blank, drug_wells = [], [], []
        for rows in wells.values():
            kind, row = classify_well(rows)
            if kind in ("negative_control", "blank"):
                value = _intensity(row[3])
                if value is None:
                    tally["control_wells_" + _reading_problem(row[3])] += 1
                else:
                    (negative if kind == "negative_control" else blank).append(value)
            elif kind == "drug" and row[1] in drug_ids:
                conc = parse_conc(row[2])
                key = (model, row[1], conc, assay, duration)
                if conc is None or key not in wanted:
                    continue
                value = _intensity(row[3])
                if value is None:
                    tally["drug_wells_" + _reading_problem(row[3])] += 1
                    continue
                others = {_intensity(r[3]) for r in rows if r is not row}
                if any(o is not None and o != value for o in others):
                    tally["drug_wells_with_conflicting_backfill_intensity"] += 1
                    continue
                drug_wells.append((wanted[key], value))
        if not drug_wells:
            continue
        tally["plates_with_cohort_wells"] += 1
        if len(negative) < min_wells or len(blank) < min_wells:
            tally["plates_excluded:too_few_control_wells"] += 1
            tally["drug_wells_on_excluded_plates"] += len(drug_wells)
            continue
        negative_mean, blank_mean = sum(negative) / len(negative), sum(blank) / len(blank)
        if not negative_mean > blank_mean:
            tally["plates_excluded:negative_control_not_above_blank"] += 1
            tally["drug_wells_on_excluded_plates"] += len(drug_wells)
            continue
        if blank_mean > 0:
            ratios.append(negative_mean / blank_mean)
        else:
            tally["plates_with_nonpositive_blank_mean"] += 1
        span = negative_mean - blank_mean
        on_plate = defaultdict(list)
        for row_id, value in drug_wells:
            on_plate[row_id].append((value - blank_mean) / span)
            tally["drug_wells_used"] += 1
        for row_id, values in on_plate.items():
            plate_values[row_id].append(values)
    labels = {}
    for floor_log2 in floors:
        floor = 2.0 ** floor_log2
        out = {}
        for row_id, plates in plate_values.items():
            out[row_id] = _median([_median([math.log2(max(v, floor)) for v in values]) for values in plates])
        labels[floor_log2] = out
    all_values = [v for plates in plate_values.values() for values in plates for v in values]
    primary_floor = 2.0 ** rules["floor_log2"]
    ratios.sort()
    report = {
        "tally": dict(sorted(tally.items())),
        "cohort_rows": len(wanted), "rows_with_a_label": len(plate_values),
        "rows_without_a_usable_well": len(wanted) - len(plate_values),
        "wells_nonpositive": sum(v <= 0 for v in all_values),
        "wells_floored_at_primary_floor": sum(v < primary_floor for v in all_values),
        "wells_above_one": sum(v > 1 for v in all_values),
        "plates_per_row": dict(sorted(Counter(len(p) for p in plate_values.values()).items())),
        "negative_control_to_blank_ratio": ({"min": ratios[0], "median": ratios[len(ratios) // 2], "max": ratios[-1],
                                             "plates": len(ratios)} if ratios else None),
    }
    return labels, report


def _average_ranks(values):
    import numpy as np

    _unique, inverse, counts = np.unique(values, return_inverse=True, return_counts=True)
    upper = np.cumsum(counts)
    return (upper - (counts - 1) / 2.0)[inverse]


def _spearman(a, b):
    """Spearman correlation with average ranks; ``None`` under three points or when either side is constant."""
    import numpy as np

    if a.size < 3:
        return None
    ra, rb = _average_ranks(a), _average_ranks(b)
    ra, rb = ra - ra.mean(), rb - rb.mean()
    denominator = math.sqrt(float(ra @ ra) * float(rb @ rb))
    return float(ra @ rb) / denominator if denominator > 0 else None


class Scored:
    """The scored rows as arrays, with the plan's group minimum applied."""

    def __init__(self, rows, predictions, labels, minimum_cells, minimum_donors):
        import numpy as np

        import equation_benchmark as eb

        by_id = {r["row_id"]: r for r in predictions}
        rows = [r for r in rows if r["row_id"] in labels and r["row_id"] in by_id]
        groups = defaultdict(list)
        for r in rows:
            groups[group_key(r)].append(r)
        kept = {k for k, members in groups.items()
                if len({m["sanger_model_id"] for m in members}) >= minimum_cells
                and len({m["donor_group"] for m in members}) >= minimum_donors}
        self.groups_below_minimum = len(groups) - len(kept)
        self.rows = [r for r in rows if group_key(r) in kept]
        self.n = len(self.rows)
        self.compounds = sorted({r["prism_broad_id"] for r in self.rows})
        self.group_keys = sorted(kept, key=lambda k: (int(k[0]), -float(k[1]), k[2], k[3]))
        self.donors = sorted({r["donor_group"] for r in self.rows})
        if not self.n:
            return
        compound_of = {c: i for i, c in enumerate(self.compounds)}
        group_of = {g: i for i, g in enumerate(self.group_keys)}
        cells = sorted({r["sanger_model_id"] for r in self.rows})
        cell_of = {c: i for i, c in enumerate(cells)}
        self.n_cells = len(cells)
        self.y = np.array([labels[r["row_id"]] for r in self.rows])
        self.compound = np.array([compound_of[r["prism_broad_id"]] for r in self.rows])
        self.group = np.array([group_of[group_key(r)] for r in self.rows])
        self.cell = np.array([cell_of[r["sanger_model_id"]] for r in self.rows])
        self.donor_labels = [r["donor_group"] for r in self.rows]
        self.preds = [np.array([float(by_id[r["row_id"]][eq]) for r in self.rows]) for eq in EQUATIONS]
        self.scorer = eb.PairedScorer(self.y, self.compound, self.group, self.cell, self.donor_labels)

    def subset(self, keep, predictions, labels, minimum_cells, minimum_donors):
        return Scored([r for r in self.rows if keep(r)], predictions, labels, minimum_cells, minimum_donors)


RANK_PAIR = ("E2_expression", "E1_tissue")


def _rank_metric(scored, counts=None):
    """Compound-macro within-group Spearman, for donor multiplicities ``counts`` (``None`` = all one).

    A model's value averages the groups where its correlation is defined (a
    constant prediction has none). The E2 - E1 difference uses only the groups
    where both are defined, so the two are compared on the same groups.
    """
    import numpy as np

    donor_of = {d: i for i, d in enumerate(scored.donors)}
    row_donor = np.array([donor_of[d] for d in scored.donor_labels])
    order = np.argsort(scored.group, kind="stable")
    starts = np.flatnonzero(np.r_[True, np.diff(scored.group[order]) != 0])
    ends = np.r_[starts[1:], order.size]
    first, second = (EQUATIONS.index(name) for name in RANK_PAIR)
    per_compound = [defaultdict(list) for _ in EQUATIONS]
    paired = defaultdict(list)
    for start, end in zip(starts, ends):
        members = order[start:end]
        if counts is not None:
            members = np.repeat(members, counts[row_donor[members]])
        if members.size < 3:
            continue
        y = scored.y[members]
        compound = int(scored.compound[members[0]])
        values = [_spearman(y, pred[members]) for pred in scored.preds]
        for k, value in enumerate(values):
            if value is not None:
                per_compound[k][compound].append(value)
        if values[first] is not None and values[second] is not None:
            paired[compound].append(values[first] - values[second])

    def macro(by_compound):
        return float(np.mean([np.mean(v) for v in by_compound.values()])) if by_compound else None

    return {"per_model": [macro(v) for v in per_compound],
            "groups": [sum(len(v) for v in by.values()) for by in per_compound],
            "paired_difference": macro(paired), "paired_groups": sum(len(v) for v in paired.values())}


def _compare(scored, comparisons, n_boot, seed, per_compound=False, rank=False):
    """Point estimates and paired donor-bootstrap intervals for a ``Scored`` set."""
    import numpy as np

    import equation_benchmark as eb

    if scored.n == 0 or len(scored.donors) < 2:
        return None
    index = {eq: i for i, eq in enumerate(EQUATIONS)}
    aggregated = [scored.scorer.aggregate(p) for p in scored.preds]
    per, macro = scored.scorer.cell_effect(aggregated)
    labelled = {f"{a}_minus_{b}": (a, b) for a, b in comparisons}
    draws, drug_draws = eb.paired_bootstrap(scored.scorer, scored.preds, EQUATIONS, labelled, n_boot=n_boot,
                                            seed=seed, per_drug=per_compound)
    out = {"rows": scored.n, "compounds": len(scored.compounds), "groups": len(scored.group_keys),
           "donor_groups": len(scored.donors), "cell_models": scored.n_cells,
           "cell_effect_mae": {eq: float(macro[index[eq]]) for eq in EQUATIONS}, "comparisons": {}}
    for label, (a, b) in labelled.items():
        out["comparisons"][label] = {
            "first": a, "second": b, "difference": float(macro[index[a]] - macro[index[b]]),
            "interval_95": eb.percentile_interval(draws[label]["cell_effect"], 95.0)}
    if per_compound:
        primary = next(iter(labelled))
        a, b = labelled[primary]
        table = []
        for position in range(len(scored.compounds)):
            interval = eb.percentile_interval(drug_draws[primary][:, position], 95.0)
            table.append({"prism_broad_id": scored.compounds[position],
                          "difference": float(per[index[a], position] - per[index[b], position]),
                          "interval_95": interval})
        out["per_compound"] = {"comparison": primary, "rows": table,
                               "interval_below_zero": sum(1 for t in table if t["interval_95"] and
                                                          t["interval_95"][1] < 0),
                               "interval_above_zero": sum(1 for t in table if t["interval_95"] and
                                                          t["interval_95"][0] > 0),
                               "point_below_zero": sum(1 for t in table if t["difference"] < 0)}
    if rank:
        point = _rank_metric(scored)
        rng = np.random.default_rng(seed)
        n_donors = len(scored.donors)
        differences = []
        for _ in range(int(n_boot)):
            counts = np.bincount(rng.integers(0, n_donors, size=n_donors), minlength=n_donors)
            value = _rank_metric(scored, counts)["paired_difference"]
            if value is not None:
                differences.append(value)
        out["within_group_spearman"] = {
            **{eq: point["per_model"][index[eq]] for eq in EQUATIONS},
            "groups_with_a_defined_value": {eq: point["groups"][index[eq]] for eq in EQUATIONS},
            "_minus_".join(RANK_PAIR): {
                "difference": point["paired_difference"], "groups": point["paired_groups"],
                "basis": "groups where both correlations are defined",
                "interval_95": eb.percentile_interval(differences, 95.0)}}
    return out


def verdict_of(primary, cohort_rows, plan):
    """The plan's decision rule applied to the primary comparison."""
    rule = plan["decision"]
    if primary is None:
        return "insufficient evidence", ["no scorable rows"]
    reasons = []
    if primary["compounds"] < rule["minimum_compounds"]:
        reasons.append(f"{primary['compounds']} compounds scored, fewer than {rule['minimum_compounds']}")
    if primary["donor_groups"] < rule["minimum_donor_groups"]:
        reasons.append(f"{primary['donor_groups']} donor groups scored, fewer than {rule['minimum_donor_groups']}")
    if primary["rows"] < rule["minimum_fraction_of_cohort_rows"] * cohort_rows:
        reasons.append(f"{primary['rows']} of {cohort_rows} cohort rows scored, fewer than "
                       f"{rule['minimum_fraction_of_cohort_rows']:.0%}")
    a, b = plan["scoring"]["primary_comparison"]
    interval = primary["comparisons"][f"{a}_minus_{b}"]["interval_95"]
    if reasons or interval is None:
        return "insufficient evidence", reasons or ["no bootstrap interval"]
    if interval[1] < 0:
        return "E2 improves on E1", [f"95% interval {interval[0]:+.5f} to {interval[1]:+.5f} lies below zero"]
    if interval[0] > 0:
        return "E2 is worse than E1", [f"95% interval {interval[0]:+.5f} to {interval[1]:+.5f} lies above zero"]
    return "improvement not demonstrated", [f"95% interval {interval[0]:+.5f} to {interval[1]:+.5f} includes zero"]


def score_cohort(cohort_rows, predictions, labels_by_floor, plan, n_boot=None, seed=None):
    """Every analysis of the plan on the given labels. Pure: reads no file."""
    scoring, minimum = plan["scoring"], plan["cohort"]["group_minimum"]
    n_boot = scoring["uncertainty"]["draws"] if n_boot is None else n_boot
    seed = scoring["uncertainty"]["seed"] if seed is None else seed
    cells, donors = minimum["cell_models"], minimum["donor_groups"]
    primary_floor = plan["labels"]["floor_log2"]
    primary_pair = [tuple(scoring["primary_comparison"])]
    others = [tuple(c) for c in plan["secondary_descriptive"]["comparisons"]]
    main = Scored(cohort_rows, predictions, labels_by_floor[primary_floor], cells, donors)
    primary = _compare(main, primary_pair + others, n_boot, seed, per_compound=True, rank=True)
    verdict, reasons = verdict_of(primary, len(cohort_rows), plan)
    result = {"verdict": verdict, "verdict_reasons": reasons, "primary": primary,
              "groups_below_scoring_minimum": main.groups_below_minimum, "subsets": {}, "sensitivity": {}}
    if main.n:
        subsets = {
            "lineage_seen_by_tissue_model": lambda r: r["lineage_seen_by_tissue_model"] == "yes",
            "donors_in_prism_frozen_holdout": lambda r: r["prism_role_of_donor"] == "frozen_holdout",
            "donors_outside_prism_split": lambda r: r["prism_role_of_donor"] == "not_in_prism_split",
            "dose_code_0": lambda r: int(r["dose_code"]) == 0,
            "other_dose_codes": lambda r: int(r["dose_code"]) != 0,
        }
        for name, keep in subsets.items():
            part = main.subset(keep, predictions, labels_by_floor[primary_floor], cells, donors)
            result["subsets"][name] = _compare(part, primary_pair, n_boot, seed)
    for entry in plan["secondary_descriptive"]["sensitivity"]:
        floor = entry["floor_log2"]
        if floor in labels_by_floor:
            part = Scored(cohort_rows, predictions, labels_by_floor[floor], cells, donors)
            result["sensitivity"][f"floor_log2_{floor}"] = _compare(part, primary_pair, n_boot, seed)
    return result


def label_report_path(labels_path):
    return Path(str(labels_path) + ".report.json")


def save_labels(labels, report, labels_path):
    """Keep the labels locally (never in Git), so a run that stops later need not read the outcomes again."""
    floors = sorted(labels)
    row_ids = sorted(labels[floors[0]])
    fields = ["row_id"] + [f"log2_viability_floor_{f}" for f in floors]
    write_table([{"row_id": k, **{f"log2_viability_floor_{f}": repr(labels[f][k]) for f in floors}} for k in row_ids],
                fields, labels_path)
    label_report_path(labels_path).write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def load_labels(labels_path):
    rows = read_table(labels_path)
    floors = [int(name.rsplit("_", 1)[1]) for name in (rows[0] if rows else {}) if name != "row_id"]
    labels = {f: {r["row_id"]: float(r[f"log2_viability_floor_{f}"]) for r in rows} for f in floors}
    return labels, json.loads(label_report_path(labels_path).read_text(encoding="utf-8"))


def _refuse(why):
    raise SystemExit("Scoring refused; nothing was read: " + why)


def _json_safe(value):
    """The same structure with non-finite numbers as ``None``, so the result is strict JSON."""
    if isinstance(value, dict):
        return {str(k): _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(v) for v in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def run_score(confirm, receipt_path=RECEIPT_PATH, plan_path=PLAN_PATH, cohort_path=COHORT_CSV,
              predictions_path=PREDICTIONS_CSV, raw_path=RAW_ZIP, registry_path=REGISTRY_COMMITTED,
              result_path=RESULT_PATH, labels_path=None, code_deviation=None, code_root=ROOT, n_boot=None,
              synthetic=False, resume=False, log=print):
    """The one-time scoring run. Opens the GDSC2 8.5 outcomes and records that it did.

    Every check and every label-free step that can fail runs before the
    opening is recorded; the labels are saved as soon as they exist. With
    ``resume`` a run that stopped after that point is finished from the saved
    labels, for the same receipt, without reading the raw file again.
    """
    import study_import as si

    if confirm != OPEN_PHRASE:
        raise SystemExit(f'Scoring opens the reserved outcomes once. Pass --confirm "{OPEN_PHRASE}" to proceed.')
    if raw_path is None and not resume:
        _refuse("no raw file was given")
    plan, plan_sha = load_plan(plan_path)
    receipt, problems, code_changes = verify_receipt(receipt_path, plan_path, cohort_path, predictions_path,
                                                     None if resume else raw_path, code_root)
    if problems:
        _refuse("; ".join(problems))
    if code_changes and not code_deviation:
        _refuse("code differs from the receipt (" + ", ".join(code_changes) +
                "). Pass --code-deviation with the reason to proceed.")
    if Path(result_path).exists():
        _refuse(f"a result already exists at {result_path}")
    registry = si.load_registry(registry_path)
    entry = registry["releases"].get("GDSC2@8.5", {})
    local = None
    if Path(registry_path) == REGISTRY_COMMITTED and Path(si.REGISTRY_PATH).exists():
        local = si.load_registry(si.REGISTRY_PATH)          # the importer's working copy must agree
    cohort, predictions = read_table(cohort_path), read_table(predictions_path)
    floors = [e["floor_log2"] for e in plan["secondary_descriptive"]["sensitivity"]]
    Path(result_path).parent.mkdir(parents=True, exist_ok=True)
    if labels_path:
        Path(labels_path).parent.mkdir(parents=True, exist_ok=True)
    if resume:
        events = [e for e in entry.get("events", []) if e["event"] == "confirmation"]
        if entry.get("role") != "confirmation_opened" or len(events) != 1 or \
                events[0].get("checkpoint_sha256") != receipt["receipt_sha256"]:
            _refuse("there is no opened run for this receipt to finish")
        if not labels_path or not Path(labels_path).exists() or not label_report_path(labels_path).exists():
            _refuse("the labels of the opened run were not saved; the outcomes are not read a second time")
        opened = events[0]["utc"]
        labels, label_report = load_labels(labels_path)
        log("Finishing the opened run from its saved labels; the raw file is not read")
    else:
        if not si.confirmation_allowed(registry, "GDSC2", "8.5"):
            _refuse(f"GDSC2 8.5 is {entry.get('role')}, not reserved_confirmation. The one-time run has already "
                    "happened or the release was used for development.")
        if local is not None and not si.confirmation_allowed(local, "GDSC2", "8.5"):
            role = local["releases"].get("GDSC2@8.5", {}).get("role")
            _refuse(f"the importer's local registry says GDSC2 8.5 is {role}, not reserved_confirmation")
        opened = now_utc()
        si.record_use(registry, "GDSC2", "8.5", "confirmation", checkpoint_sha256=receipt["receipt_sha256"],
                      when=opened)
        si.save_registry(registry, registry_path)
        if local is not None:
            si.record_use(local, "GDSC2", "8.5", "confirmation", checkpoint_sha256=receipt["receipt_sha256"],
                          when=opened)
            si.save_registry(local, si.REGISTRY_PATH)
        log("GDSC2 8.5 recorded as confirmation_opened; reading INTENSITY")
        labels, label_report = build_labels(raw_path, cohort, plan, floors)
        if labels_path:
            save_labels(labels, label_report, labels_path)
    result = score_cohort(cohort, predictions, labels, plan, n_boot=n_boot)
    result = {"format": RESULT_FORMAT, "experiment_id": EXPERIMENT_ID, "synthetic": bool(synthetic),
              "outcomes_opened_utc": opened, "scored_utc": now_utc(), "receipt_sha256": receipt["receipt_sha256"],
              "plan_sha256": plan_sha, "code_changed_since_receipt": code_changes, "code_deviation": code_deviation,
              "git_head_at_scoring": git_head(), "finished_from_saved_labels": bool(resume),
              "labels": label_report, **result}
    result = _json_safe(result)
    Path(result_path).write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
                                 encoding="utf-8")
    return result


# ---------------------------------------------------------------------------
# Synthetic outcomes (rehearsal and tests)
# ---------------------------------------------------------------------------

def write_synthetic_raw(path, cohort_rows, log2_viability, seed=0, replicates=2, noise=0.02, controls=12,
                        distractors=True):
    """A raw file in the GDSC2 layout for ``cohort_rows`` with invented intensities.

    ``log2_viability`` maps a row id to the true log2 viability of its wells.
    One plate per cell model, with DMSO controls, blanks, the cohort wells
    (some with a back-fill row) and, when asked, rows the scorer must ignore.
    """
    import random

    rng = random.Random(seed)
    header = ",".join(RAW_COLUMNS + (RAW_RESERVED,))
    by_model = defaultdict(list)
    for row in cohort_rows:
        by_model[row["sanger_model_id"]].append(row)
    lines = [header]
    for plate_number, (model, rows) in enumerate(sorted(by_model.items())):
        blank_level = 800.0 + 400.0 * rng.random()
        negative_level = blank_level + 40000.0 * (0.5 + rng.random())
        position = [0]

        def line(tag, drug, conc, intensity, at=None):
            if at is None:
                position[0] += 1
                at = position[0]
            fields = {"RESEARCH_PROJECT": "SYNTHETIC", "BARCODE": f"S{plate_number}", "SCAN_ID": str(plate_number),
                      "DATE_CREATED": "2000-01-01", "SCAN_DATE": "2000-01-05", "CELL_ID": "1", "MASTER_CELL_ID": "1",
                      "COSMIC_ID": "NA", "CELL_LINE_NAME": rows[0].get("cell_line_name", "x") or "x",
                      "SANGER_MODEL_ID": model, "SEEDING_DENSITY": "100", "DRUGSET_ID": "1",
                      "ASSAY": rows[0]["assay"], "DURATION": rows[0]["duration_days"], "POSITION": str(at),
                      "TAG": tag, "DRUG_ID": drug, "CONC": conc}
            lines.append(",".join(fields[c] for c in RAW_COLUMNS) + "," + intensity)
            return at

        for _ in range(controls):
            line(NEGATIVE_CONTROL_TAG, "4000", "NA", repr(negative_level * (1 + noise * rng.gauss(0, 1))))
            line(BLANK_TAG, "NA", "NA", repr(blank_level * (1 + noise * rng.gauss(0, 1))))
        for k, row in enumerate(rows):
            truth = 2.0 ** log2_viability[row["row_id"]]
            for replicate in range(replicates):
                value = blank_level + (negative_level - blank_level) * truth * (1 + noise * rng.gauss(0, 1))
                at = line(f"L{1 + k % 9}-D{1 + replicate}-S", row["gdsc_drug_id"], row["gdsc_conc_uM"], repr(value))
                if (k + replicate) % 3 == 0:
                    line(BACKFILL_TAG, "4000", "NA", repr(value), at=at)
        if distractors and rows:
            first = rows[0]
            line("NC-0", "NA", "NA", repr(negative_level * 1.3))
            line("UN-USED", "NA", "NA", "NA")
            line("R1-D1-S", first["gdsc_drug_id"], first["gdsc_conc_uM"], repr(blank_level))
            at = line("L1-D1-S", first["gdsc_drug_id"], first["gdsc_conc_uM"], repr(blank_level))
            line("L2-D1-S", "999999", "1", repr(blank_level), at=at)
            line("L3-D1-S", first["gdsc_drug_id"], first["gdsc_conc_uM"], "NA")
    text = "\n".join(lines) + "\n"
    path = Path(path)
    if path.suffix == ".zip":
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
            archive.writestr("synthetic_raw.csv", text)
    else:
        path.write_text(text, encoding="utf-8")
    return path


def synthetic_truth(cohort_rows, predictions, scenario, seed=0, spread=1.0, signal=1.0):
    """Invented log2 viabilities: a group level, cell noise and, when planted, a model's predicted cell effect."""
    import random

    rng = random.Random(seed)
    by_id = {r["row_id"]: r for r in predictions}
    groups = defaultdict(list)
    for row in cohort_rows:
        groups[group_key(row)].append(row)
    truth = {}
    for members in groups.values():
        level = -3.0 * rng.random()
        planted = None
        if scenario != "null":
            values = [float(by_id[m["row_id"]][scenario]) for m in members]
            mean = sum(values) / len(values)
            planted = [v - mean for v in values]
        for k, member in enumerate(members):
            effect = spread * rng.gauss(0, 1)
            if planted is not None:
                effect += signal * planted[k]
            truth[member["row_id"]] = level + effect
    return truth


def run_rehearsal(out_dir=None, n_boot=200, log=print):
    """Score the frozen predictions against INVENTED outcomes. Reads no GDSC2 response value."""
    plan, plan_sha = load_plan()
    cohort, predictions = read_table(COHORT_CSV), read_table(PREDICTIONS_CSV)
    out_dir = Path(out_dir or LOCAL_DIR / "rehearsal")
    out_dir.mkdir(parents=True, exist_ok=True)
    floors = [e["floor_log2"] for e in plan["secondary_descriptive"]["sensitivity"]]
    report = {"synthetic": True, "note": "INVENTED outcomes; a rehearsal of the scoring path, not a result",
              "plan_sha256": plan_sha, "bootstrap_draws": n_boot, "scenarios": {}}
    for scenario in ("null", "E2_expression", "E1_tissue"):
        log(f"Rehearsal with invented outcomes: {scenario}")
        truth = synthetic_truth(cohort, predictions, scenario, seed=11)
        raw = write_synthetic_raw(out_dir / f"synthetic-{scenario}.csv", cohort, truth, seed=5)
        labels, label_report = build_labels(raw, cohort, plan, floors)
        primary = labels[plan["labels"]["floor_log2"]]
        worst = max(abs(primary[k] - max(truth[k], plan["labels"]["floor_log2"])) for k in primary)
        result = score_cohort(cohort, predictions, labels, plan, n_boot=n_boot)
        pair = "E2_expression_minus_E1_tissue"
        report["scenarios"][scenario] = {
            "planted": "none (cell noise only)" if scenario == "null" else f"the cell effect {scenario} predicts",
            "verdict": result["verdict"], "difference": result["primary"]["comparisons"][pair]["difference"],
            "interval_95": result["primary"]["comparisons"][pair]["interval_95"],
            "rows_scored": result["primary"]["rows"], "labels": label_report,
            "largest_label_error_against_the_invented_truth": worst,
            "within_group_spearman": result["primary"]["within_group_spearman"]}
        raw.unlink()
    (out_dir / "rehearsal.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("identity", help="compound identity evidence (RDKit; PubChem unless --cached)")
    p.add_argument("--cached", action="store_true", help="use the local PubChem cache, no network")
    sub.add_parser("cohort", help="build the cohort from metadata")
    sub.add_parser("predict", help="label-free predictions of the four checkpoints")
    sub.add_parser("receipt", help="write the prediction receipt")
    p = sub.add_parser("verify", help="compare the receipt with the files on disk; reads no outcome")
    p.add_argument("--raw", type=Path, default=RAW_ZIP, help="the raw file to hash, if it is on this machine")
    p = sub.add_parser("rehearse", help="score the frozen predictions against invented outcomes")
    p.add_argument("--n-boot", type=int, default=200)
    p = sub.add_parser("score", help="the one-time scoring run: opens the GDSC2 8.5 outcomes")
    p.add_argument("--confirm", default="")
    p.add_argument("--raw", type=Path, default=RAW_ZIP,
                   help="GDSC2_public_raw_data_27Oct23.csv.zip (checked against the receipt's SHA-256)")
    p.add_argument("--code-deviation", help="why the code differs from the receipt, if it does")
    p.add_argument("--resume", action="store_true",
                   help="finish a run that stopped after its labels were saved; reads no raw file")
    args = parser.parse_args(argv)
    if args.command == "identity":
        rows, sources = run_identity(fetch=not args.cached)
        (EXP_DIR / "compound-identity-sources.json").write_text(json.dumps(sources, indent=2, sort_keys=True) + "\n",
                                                                encoding="utf-8")
        result = {"rows": len(rows), "identity": dict(Counter(r["identity"] for r in rows))}
    elif args.command == "cohort":
        summary = run_cohort()
        result = {k: summary[k] for k in ("compound_identity", "model_identity", "cohort", "versus_earlier_estimate")}
    elif args.command == "predict":
        result = run_predict()
    elif args.command == "receipt":
        receipt = build_receipt()
        result = {k: receipt[k] for k in ("receipt_sha256", "created_utc", "plan", "cohort", "scoring_command")}
        result["predictions_sha256"] = receipt["predictions"]["sha256"]
    elif args.command == "verify":
        raw = args.raw if args.raw.exists() else None
        receipt, problems, code_changes = verify_receipt(raw_path=raw, checkpoints=checkpoint_paths())
        result = {"receipt_sha256": receipt["receipt_sha256"], "problems": problems, "code_changed": code_changes,
                  "raw_file": "checked" if raw else f"not found at {args.raw}; not checked",
                  "checkpoints": "checked" if all(p.exists() for p in checkpoint_paths().values())
                  else "not on this machine; not checked",
                  "matches": not problems and not code_changes}
    elif args.command == "rehearse":
        report = run_rehearsal(n_boot=args.n_boot)
        result = {"synthetic": True, "scenarios": {k: {"verdict": v["verdict"], "difference": v["difference"],
                                                      "interval_95": v["interval_95"]}
                                                   for k, v in report["scenarios"].items()}}
    else:
        outcome = run_score(args.confirm, raw_path=args.raw, code_deviation=args.code_deviation,
                            labels_path=LOCAL_DIR / "labels.csv.gz", resume=args.resume)
        result = {k: outcome[k] for k in ("verdict", "verdict_reasons", "outcomes_opened_utc")}
        result["primary"] = outcome["primary"]["comparisons"] if outcome["primary"] else None
    print(json.dumps(result, indent=2, sort_keys=True, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
