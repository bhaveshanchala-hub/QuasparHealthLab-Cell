#!/usr/bin/env python3
"""Traceable study import for QHL: observations, study manifests, duplicates, coverage.

Every imported value keeps where it came from: study, release, file checksum,
assay, endpoint, drug and cell identifiers, donor, original dose and unit,
exposure, control and replicate links. Unknowns stay unknown (``None`` next to
the original text) and original values are kept beside any conversion.

Rules this module enforces:

* Endpoint kinds stay distinct. Viability, morphology, RNA, IC50 and AUC are
  separate kinds; one label set may not mix them (``assert_one_endpoint``).
* Only numbers are labels. A phrase such as "reduced viability" or a censored
  value such as ">10" becomes an evidence note, never a numeric label.
* Only measurements taken before treatment can be predictors
  (``assert_predictors``).
* An external study that could serve as a blinded test is read for metadata
  only. Its outcome columns are reserved: the GDSC2 raw reader cuts the last
  field (``INTENSITY``) off each line before parsing, and the xlsx reader
  never reads cells in reserved columns.
* Each accepted study release gets a versioned manifest with checksums and a
  role. A study used to choose an equation becomes development data for good;
  independent confirmation needs a release whose outcomes are still unopened.

Standard library only (numpy is used only by the CLI to read the locked split).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import re
import sys
import zipfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
STUDY_ROOT = ROOT / ".data-cache" / "studies"
GDSC_DOWNLOADS = STUDY_ROOT / "gdsc" / "downloads"
MANIFEST_DIR = STUDY_ROOT / "manifests"
CACHE_DIR = STUDY_ROOT / "metadata-cache"
COVERAGE_DIR = STUDY_ROOT / "coverage"
REGISTRY_PATH = STUDY_ROOT / "registry.json"
PRISM_CACHE = ROOT / ".data-cache" / "prism-19q4"
PRISM_REPLICATE_CACHE = ROOT / ".data-cache" / "prism-19q4-replicate"
DEPMAP_CACHE = ROOT / ".data-cache" / "depmap-24q4"
CATALOG = ROOT / "catalog" / "QHL_Cell_Model_Coverage.csv"

OBSERVATION_FORMAT = "qhl-observation/1"
STUDY_MANIFEST_FORMAT = "qhl-study-manifest/1"
REGISTRY_FORMAT = "qhl-study-registry/1"
COVERAGE_FORMAT = "qhl-study-coverage/1"

ENDPOINT_KINDS = {
    "viability": "numeric readout of living cells after treatment (log2 ratio to vehicle, or a raw signal with a "
                 "documented conversion)",
    "morphology": "published quantitative image features measured after treatment",
    "rna": "transcript abundance (a predictor only when measured before treatment)",
    "ic50": "fitted concentration at half effect, derived from a dose-response curve",
    "auc": "fitted area under a dose-response curve, derived",
}
TIMINGS = ("pretreatment", "post_treatment")
VALUE_STATUSES = ("numeric", "missing", "text_not_a_label", "reserved")
ROLES = {
    "development": "used to fit or choose models; results on it are development results",
    "reserved_confirmation": "outcomes unopened; may confirm a checkpoint frozen before the outcomes are opened",
    "confirmation_opened": "outcomes opened once to score a frozen checkpoint; no longer untouched",
    "superseded_duplicate": "the same experiments are carried by a later release; counted once, under that release",
    "predictor_source": "pretreatment measurements used as inputs, not as labels",
}
MISSING_TOKENS = {"", "na", "nan", "n/a", "none", "null", "-"}
DOSE_TO_UM = {"m": 1e6, "mm": 1e3, "um": 1.0, "µm": 1.0, "μm": 1.0, "nm": 1e-3, "pm": 1e-6}
EXPOSURE_TO_H = {"h": 1.0, "hr": 1.0, "hrs": 1.0, "hour": 1.0, "hours": 1.0, "d": 24.0, "day": 24.0, "days": 24.0}
PRISM_GRID_UM = tuple(10.0 / 4 ** k for k in range(8))
DOSE_TOLERANCE = 0.10

VIABILITY_CONVERSIONS = {
    "prism_log2fc": "published replicate-collapsed log2(treated / DMSO) per cell line, compound and dose; used as "
                    "published (ComBat-corrected by the publishers)",
    "gdsc_raw_intensity": "not executed while GDSC2 outcomes are reserved. When opened, by the one-time scorer of "
                          "experiments/gdsc2-external-test-1/analysis-plan.json only: per plate, "
                          "v = (I - mean(I of wells tagged B)) / (mean(I of wells tagged NC-1) - mean(I of B)), "
                          "label = log2(max(v, 2**-10)), median over replicate wells within a plate and then over "
                          "plates of the same model, drug and concentration. NC-1 is the negative control treated "
                          "with DMSO and B is media without cells (release 8.5 raw-data dictionary).",
}

OBSERVATION_FIELDS = (
    "study", "release", "source_file", "source_sha256", "source_locator", "assay",
    "endpoint_kind", "endpoint_name", "endpoint_unit", "timing",
    "drug_source_id", "drug_name", "cell_source_id", "cell_name", "donor_source_id",
    "dose_original", "dose_unit_original", "dose_uM",
    "exposure_original", "exposure_unit_original", "exposure_h",
    "control", "replicate_link", "value", "value_original", "value_status", "conversion", "evidence_note",
)


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def sha256_file(path, chunk=1 << 20):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_sha256(payload):
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def now_utc():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _missing(text):
    return text is None or str(text).strip().lower() in MISSING_TOKENS


def numeric_label(text):
    """(value, status, note). Only a finite number is a label; any other text is an evidence note."""
    if _missing(text):
        return None, "missing", None
    raw = str(text).strip()
    try:
        value = float(raw)
    except ValueError:
        return None, "text_not_a_label", raw
    if not math.isfinite(value):
        return None, "text_not_a_label", raw
    return value, "numeric", None


def to_micromolar(value, unit):
    """Dose in µM, or None when the value or unit is missing or unrecognized (the original is kept)."""
    number, status, _ = numeric_label(value)
    if status != "numeric" or unit is None:
        return None
    factor = DOSE_TO_UM.get(str(unit).strip().lower().replace("micromolar", "um"))
    return None if factor is None else number * factor


def exposure_hours(value, unit):
    """Exposure in hours, or None when the value or unit is missing or not a time unit."""
    number, status, _ = numeric_label(value)
    if status != "numeric" or unit is None:
        return None
    factor = EXPOSURE_TO_H.get(str(unit).strip().lower())
    return None if factor is None else number * factor


def normalize_name(name):
    return re.sub(r"[^a-z0-9]", "", str(name or "").lower())


def grid_matches(doses_um, grid=PRISM_GRID_UM, tolerance=DOSE_TOLERANCE):
    """Grid points that some dose matches within ``tolerance`` (relative). No interpolation."""
    matched = set()
    for dose in doses_um:
        if dose is None or not dose > 0:
            continue
        for point in grid:
            if abs(dose - point) <= tolerance * point:
                matched.add(point)
    return sorted(matched, reverse=True)


# ---------------------------------------------------------------------------
# Observations
# ---------------------------------------------------------------------------

def observation(reserved=False, **fields):
    """One traceable observation. Unknown fields are refused; the original values are kept."""
    unknown = set(fields) - set(OBSERVATION_FIELDS)
    if unknown:
        raise ValueError(f"Unknown observation fields: {sorted(unknown)}")
    record = {name: fields.get(name) for name in OBSERVATION_FIELDS}
    record["format"] = OBSERVATION_FORMAT
    if record["endpoint_kind"] not in ENDPOINT_KINDS:
        raise ValueError(f"endpoint_kind must be one of {sorted(ENDPOINT_KINDS)}, got {record['endpoint_kind']!r}")
    if record["timing"] not in TIMINGS:
        raise ValueError(f"timing must be one of {TIMINGS}, got {record['timing']!r}")
    if record["endpoint_kind"] != "rna" and record["timing"] != "post_treatment":
        raise ValueError(f"A {record['endpoint_kind']} readout is a response to treatment; timing must be post_treatment")
    record["dose_uM"] = to_micromolar(record["dose_original"], record["dose_unit_original"])
    record["exposure_h"] = exposure_hours(record["exposure_original"], record["exposure_unit_original"])
    if reserved:
        if record["value_original"] is not None:
            raise ValueError("A reserved outcome must not be read; pass no value_original")
        record["value"], record["value_status"] = None, "reserved"
    else:
        value, status, note = numeric_label(record["value_original"])
        record["value"], record["value_status"] = value, status
        if note is not None:
            record["evidence_note"] = "; ".join(x for x in (record.get("evidence_note"), note) if x)
    return record


def endpoint_key(record):
    return (record["endpoint_kind"], record["endpoint_name"], record["endpoint_unit"], record["timing"])


def assert_one_endpoint(records):
    """A label set must be one endpoint: viability, morphology, RNA, IC50 and AUC never mix."""
    keys = {endpoint_key(r) for r in records}
    if len(keys) > 1:
        raise ValueError(f"Labels mix endpoints {sorted(keys, key=str)}; keep each endpoint separate")
    return keys.pop() if keys else None


def numeric_labels(records):
    """The numeric labels of one endpoint, with text and reserved values counted but never used."""
    assert_one_endpoint(records)
    counts = Counter(r["value_status"] for r in records)
    labels = [r for r in records if r["value_status"] == "numeric"]
    return labels, dict(counts)


def assert_predictors(records):
    """Predictors must be measured before treatment."""
    late = [r for r in records if r["timing"] != "pretreatment"]
    if late:
        kinds = sorted({r["endpoint_kind"] for r in late})
        raise ValueError(f"{len(late)} predictor values were measured after treatment ({kinds}); "
                         "only pretreatment measurements may be predictors")
    return True


LONG_TABLE_KEYS = ("drug_source_id", "drug_name", "cell_source_id", "cell_name", "donor_source_id",
                   "dose_original", "dose_unit_original", "exposure_original", "exposure_unit_original",
                   "control", "replicate_link", "endpoint_name", "endpoint_unit", "value_original")


def import_long_table(path, spec):
    """Import a long CSV (one value per row) into observations.

    ``spec`` names the study, release, assay, endpoint kind, timing, whether outcomes are reserved,
    and maps observation fields to columns (``columns``) or to fixed values (``fixed``).
    With ``reserved`` the value column is not read.
    """
    path = Path(path)
    digest = sha256_file(path)
    columns, fixed = spec.get("columns", {}), spec.get("fixed", {})
    unknown = (set(columns) | set(fixed)) - set(LONG_TABLE_KEYS)
    if unknown:
        raise ValueError(f"Unknown long-table fields: {sorted(unknown)}")
    reserved = bool(spec.get("reserved"))
    records = []
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        missing = sorted(set(columns.values()) - set(reader.fieldnames or ()))
        if missing:
            raise ValueError(f"{path.name} lacks columns {missing}")
        for line, row in enumerate(reader, start=2):
            fields = dict(fixed)
            for key, column in columns.items():
                if reserved and key == "value_original":
                    continue
                fields[key] = row[column]
            records.append(observation(
                reserved=reserved, study=spec["study"], release=spec["release"], source_file=path.name,
                source_sha256=digest, source_locator=f"line {line}", assay=spec["assay"],
                endpoint_kind=spec["endpoint_kind"], timing=spec["timing"],
                conversion=spec.get("conversion"), **fields))
    return records


# ---------------------------------------------------------------------------
# Same experiment in several releases or papers
# ---------------------------------------------------------------------------

def _round_sig(value, digits=4):
    return float(f"{float(value):.{digits}g}")


def experiment_fingerprint(family, cell_id, drug_id, doses_um, exposure=None, assay=None):
    """Identity of one experiment (cell model x drug x dose series x conditions), independent of release."""
    doses = sorted({_round_sig(d) for d in doses_um if d is not None})
    return canonical_sha256([str(family), str(cell_id), str(drug_id), doses,
                             None if exposure is None else str(exposure), None if assay is None else str(assay)])


def compare_releases(old_rows, new_rows, identity, metadata, old_label="old", new_label="new"):
    """Same experiment across two releases: identical ``identity`` fields.

    Reports experiments carried by both, those whose ``metadata`` changed (for example a corrected
    concentration), and those in only one release. Changed metadata is a conflict resolved in favour
    of the newer release and is listed, not hidden.
    """
    def keyed(rows):
        out = {}
        for row in rows:
            key = tuple(str(row[f]) for f in identity)
            if key in out:
                raise ValueError(f"Identity {identity} is not unique within a release: {key}")
            out[key] = row
        return out
    old, new = keyed(old_rows), keyed(new_rows)
    shared = old.keys() & new.keys()
    changed = Counter()
    examples = defaultdict(list)
    for key in sorted(shared):
        for field in metadata:
            a, b = old[key].get(field), new[key].get(field)
            if not (a == b or _close(a, b)):
                changed[field] += 1
                if len(examples[field]) < 3:
                    examples[field].append({"identity": list(key), old_label: a, new_label: b})
    unchanged = sum(1 for key in shared if all(
        old[key].get(f) == new[key].get(f) or _close(old[key].get(f), new[key].get(f)) for f in metadata))
    return {
        "identity": list(identity), "compared_metadata": list(metadata),
        f"n_{old_label}": len(old), f"n_{new_label}": len(new), "n_same_experiment_in_both": len(shared),
        "n_same_experiment_metadata_identical": unchanged,
        "n_same_experiment_metadata_changed_by_field": dict(changed), "examples_of_changes": dict(examples),
        f"n_only_in_{old_label}": len(old.keys() - new.keys()), f"n_only_in_{new_label}": len(new.keys() - old.keys()),
        "rule": f"an experiment in both releases is counted once, under {new_label}; changed metadata is taken "
                f"from {new_label} and listed here",
    }


def _close_rel(a, b, tolerance):
    return abs(a - b) <= tolerance * max(abs(a), abs(b))


def _close(a, b):
    try:
        return math.isclose(float(a), float(b), rel_tol=1e-9)
    except (TypeError, ValueError):
        return False


def find_duplicates(entries):
    """``entries``: iterable of (release, fingerprint). Report fingerprints carried by more than one release."""
    releases = defaultdict(set)
    for release, fingerprint in entries:
        releases[fingerprint].add(str(release))
    per_release = Counter()
    for owners in releases.values():
        for release in owners:
            per_release[release] += 1
    shared = Counter(tuple(sorted(owners)) for owners in releases.values() if len(owners) > 1)
    return {
        "n_experiments": len(releases),
        "n_in_more_than_one_release": sum(1 for owners in releases.values() if len(owners) > 1),
        "per_release": dict(sorted(per_release.items())),
        "shared_by": {" & ".join(k): v for k, v in sorted(shared.items())},
        "rule": "an experiment carried by several releases is counted once, under the latest release",
    }


# ---------------------------------------------------------------------------
# Column-selective xlsx reader (stdlib)
# ---------------------------------------------------------------------------

_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
_REL_NS = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def _column_letters(ref):
    return ref.rstrip("0123456789")


def _letters_for(index):
    letters = ""
    index += 1
    while index:
        index, rem = divmod(index - 1, 26)
        letters = chr(65 + rem) + letters
    return letters


def _shared_strings(archive):
    if "xl/sharedStrings.xml" not in archive.namelist():
        return []
    out = []
    with archive.open("xl/sharedStrings.xml") as handle:
        for _, element in ET.iterparse(handle, events=("end",)):
            if element.tag == _NS + "si":
                out.append("".join(t.text or "" for t in element.iter(_NS + "t")))
                element.clear()
    return out


def _first_sheet(archive):
    workbook = ET.fromstring(archive.read("xl/workbook.xml"))
    sheet = workbook.find(f"{_NS}sheets/{_NS}sheet")
    rel_id = sheet.get(_REL_NS + "id")
    rels = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
    for rel in rels:
        if rel.get("Id") == rel_id:
            target = rel.get("Target").lstrip("/")
            return target if target.startswith("xl/") else "xl/" + target
    raise ValueError("First worksheet not found")


def _cell_text(cell, shared):
    kind = cell.get("t")
    if kind == "inlineStr":
        return "".join(t.text or "" for t in cell.iter(_NS + "t"))
    value = cell.find(_NS + "v")
    if value is None or value.text is None:
        return None
    if kind == "s":
        return shared[int(value.text)]
    return value.text


def read_xlsx_columns(path, keep, reserved=()):
    """Header check, then the kept columns of the first sheet, row by row.

    Returns ``(header, rows)``. Cells outside ``keep`` are skipped without reading their value;
    ``reserved`` columns must be present (so the file is the expected one) and are never read.
    """
    keep, reserved = list(keep), list(reserved)
    overlap = set(keep) & set(reserved)
    if overlap:
        raise ValueError(f"Columns {sorted(overlap)} are both kept and reserved")
    rows = []
    with zipfile.ZipFile(path) as archive:
        shared = _shared_strings(archive)
        with archive.open(_first_sheet(archive)) as handle:
            header, wanted = None, None
            for _, element in ET.iterparse(handle, events=("end",)):
                if element.tag != _NS + "row":
                    continue
                values = {}
                for position, cell in enumerate(element.iter(_NS + "c")):
                    ref = cell.get("r")
                    letters = _column_letters(ref) if ref else _letters_for(position)
                    if wanted is not None and letters not in wanted:
                        continue
                    values[letters] = _cell_text(cell, shared)
                if header is None:
                    header = [values[k] for k in sorted(values, key=lambda x: (len(x), x))]
                    by_name = {v: k for k, v in values.items()}
                    missing = [c for c in keep + reserved if c not in by_name]
                    if missing:
                        raise ValueError(f"{Path(path).name} lacks columns {missing}")
                    wanted = {by_name[c]: c for c in keep}
                else:
                    rows.append({wanted[k]: v for k, v in values.items()})
                element.clear()
    return header, rows


# ---------------------------------------------------------------------------
# Manifests and the study registry
# ---------------------------------------------------------------------------

def file_entry(path, root=ROOT, source_url=None, columns_read=None, columns_reserved=None, sha256=None):
    path = Path(path)
    try:
        shown = str(path.resolve().relative_to(root))
    except ValueError:
        shown = path.name
    entry = {"path": shown, "bytes": path.stat().st_size, "sha256": sha256 or sha256_file(path)}
    if source_url:
        entry["source_url"] = source_url
    if columns_read is not None:
        entry["columns_read"] = list(columns_read)
    if columns_reserved is not None:
        entry["columns_reserved_unread"] = list(columns_reserved)
    return entry


def finalize_manifest(manifest):
    body = {k: v for k, v in manifest.items() if k != "manifest_sha256"}
    for key in ("format", "study", "release", "manifest_version", "role", "files", "endpoints", "outcomes_read"):
        if key not in body:
            raise ValueError(f"Study manifest lacks {key!r}")
    if body["role"] not in ROLES:
        raise ValueError(f"Unknown role {body['role']!r}")
    for endpoint in body["endpoints"]:
        if endpoint["kind"] not in ENDPOINT_KINDS:
            raise ValueError(f"Unknown endpoint kind {endpoint['kind']!r}")
    body["manifest_sha256"] = canonical_sha256(body)
    return body


def verify_manifest(manifest):
    body = {k: v for k, v in manifest.items() if k != "manifest_sha256"}
    if canonical_sha256(body) != manifest.get("manifest_sha256"):
        raise ValueError(f"Manifest {manifest.get('study')} {manifest.get('release')} does not match its SHA-256")
    return True


def write_manifest(manifest, directory=MANIFEST_DIR):
    manifest = finalize_manifest(manifest)
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    name = f"{manifest['study']}-{manifest['release']}-v{manifest['manifest_version']}.json"
    path = directory / re.sub(r"[^A-Za-z0-9_.-]", "_", name)
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path, manifest


def load_registry(path=REGISTRY_PATH):
    path = Path(path)
    if not path.exists():
        return {"format": REGISTRY_FORMAT, "releases": {}}
    registry = json.loads(path.read_text(encoding="utf-8"))
    if registry.get("format") != REGISTRY_FORMAT:
        raise ValueError(f"Unexpected registry format {registry.get('format')!r}")
    return registry


def save_registry(registry, path=REGISTRY_PATH):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(registry, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def release_key(study, release):
    return f"{study}@{release}"


def register_release(registry, manifest, when=None):
    """Record a release. A release keeps the role it has earned: a later manifest cannot reset it."""
    verify_manifest(manifest)
    key = release_key(manifest["study"], manifest["release"])
    entry = registry["releases"].get(key)
    when = when or now_utc()
    if entry is None:
        entry = {"study": manifest["study"], "release": manifest["release"], "role": manifest["role"],
                 "manifests": [], "events": [{"utc": when, "event": "registered", "role": manifest["role"]}]}
        registry["releases"][key] = entry
    elif entry["role"] != manifest["role"]:
        if entry["role"] in ("development", "confirmation_opened"):
            manifest_role = manifest["role"]
            entry["events"].append({"utc": when, "event": "role_kept",
                                    "detail": f"manifest asked for {manifest_role}; kept {entry['role']}"})
        else:
            entry["events"].append({"utc": when, "event": "role_changed", "from": entry["role"],
                                    "to": manifest["role"]})
            entry["role"] = manifest["role"]
    versions = {m["manifest_sha256"] for m in entry["manifests"]}
    if manifest["manifest_sha256"] not in versions:
        entry["manifests"].append({"manifest_version": manifest["manifest_version"],
                                   "manifest_sha256": manifest["manifest_sha256"], "utc": when})
    return entry


def record_use(registry, study, release, purpose, checkpoint_sha256=None, when=None):
    """Record what a release's outcomes were used for.

    ``equation_selection`` (or any fitting) makes the release development data for good.
    ``confirmation`` is allowed once, on a reserved release, for a checkpoint frozen beforehand.
    """
    key = release_key(study, release)
    entry = registry["releases"].get(key)
    if entry is None:
        raise KeyError(f"{key} is not registered")
    when = when or now_utc()
    if purpose in ("equation_selection", "fitting", "tuning"):
        entry["events"].append({"utc": when, "event": purpose, "from": entry["role"], "to": "development"})
        entry["role"] = "development"
    elif purpose == "confirmation":
        if entry["role"] != "reserved_confirmation":
            raise ValueError(f"{key} is {entry['role']}; independent confirmation needs an unopened release")
        if not checkpoint_sha256:
            raise ValueError("Confirmation needs the SHA-256 of a checkpoint frozen before the outcomes are opened")
        entry["events"].append({"utc": when, "event": "confirmation", "checkpoint_sha256": checkpoint_sha256,
                                "from": entry["role"], "to": "confirmation_opened"})
        entry["role"] = "confirmation_opened"
    else:
        raise ValueError(f"Unknown purpose {purpose!r}")
    return entry


def confirmation_allowed(registry, study, release):
    entry = registry["releases"].get(release_key(study, release))
    return bool(entry) and entry["role"] == "reserved_confirmation"


# ---------------------------------------------------------------------------
# PRISM HTS002 and DepMap 24Q4 (development and predictor sources)
# ---------------------------------------------------------------------------

PRISM_FIGSHARE = "https://figshare.com/articles/dataset/PRISM_Repurposing_19Q4_Dataset/9393293/4"
# The published protocol, kept apart from the row-level field (which the release files do not have).
PRISM_PUBLISHED_EXPOSURE = {
    "exposure_days": 5, "exposure_h": exposure_hours(5, "days"),
    "scope": "the screen as published; not a per-row field of the release files",
    "source": "Corsello et al., Nature Cancer 1, 235-248 (2020), Methods, PRISM screening: 'After a five-day "
              "incubation, cells were lysed.' Figure 1b: 'Pools are lysed 5 days after perturbation'",
    "source_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC7328899/",
}


def prism_hts002_metadata(cache=PRISM_CACHE, replicate_cache=PRISM_REPLICATE_CACHE):
    """HTS002 treatments, names and doses from the treatment table; the response matrix is not read here."""
    info = Path(cache) / "secondary-screen-replicate-collapsed-treatment-info.csv"
    compounds = defaultdict(lambda: {"names": set(), "doses_uM": set(), "columns": 0, "plates": set()})
    with open(info, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["screen_id"] != "HTS002":
                continue
            entry = compounds[row["broad_id"]]
            entry["names"].add(row["name"])
            entry["doses_uM"].add(float(row["dose"]))
            entry["columns"] += 1
            entry["plates"].add(row["compound_plate"])
    cells = []
    with open(Path(cache) / "secondary-screen-cell-line-info.csv", newline="", encoding="utf-8") as handle:
        cells = [row["depmap_id"] for row in csv.DictReader(handle)]
    duration_tokens = Counter()
    replicate_info = Path(replicate_cache) / "secondary-screen-replicate-treatment-info.csv"
    if replicate_info.exists():
        with open(replicate_info, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                token = re.search(r"_(\d+)H_", row["detection_plate"])
                duration_tokens[(row["screen_id"], token.group(1) + "H" if token else None)] += 1
    return {
        "compounds": {k: {"names": sorted(v["names"]), "doses_uM": sorted(v["doses_uM"], reverse=True),
                          "n_treatment_columns": v["columns"], "compound_plates": sorted(v["plates"])}
                      for k, v in sorted(compounds.items())},
        "n_cell_lines_in_release": len(cells),
        "detection_plate_duration_tokens": {f"{s}:{t}": n for (s, t), n in sorted(duration_tokens.items(),
                                                                                    key=str)},
    }


def prism_manifests(cache=PRISM_CACHE, replicate_cache=PRISM_REPLICATE_CACHE, depmap=DEPMAP_CACHE):
    meta = prism_hts002_metadata(cache, replicate_cache)
    files = [file_entry(Path(cache) / name, source_url=PRISM_FIGSHARE) for name in (
        "secondary-screen-replicate-collapsed-logfold-change.csv",
        "secondary-screen-replicate-collapsed-treatment-info.csv",
        "secondary-screen-cell-line-info.csv", "secondary-screen-readme.txt")]
    replicate_files = [file_entry(Path(replicate_cache) / name, source_url=PRISM_FIGSHARE) for name in (
        "secondary-screen-replicate-treatment-info.csv",) if (Path(replicate_cache) / name).exists()]
    tokens = meta["detection_plate_duration_tokens"]
    hts002_tokens = {k: v for k, v in tokens.items() if k.startswith("HTS002:")}
    prism = {
        "format": STUDY_MANIFEST_FORMAT, "study": "PRISM_Repurposing_secondary", "release": "19Q4_HTS002",
        "manifest_version": 2, "role": "development",
        "role_reason": "fit and inspected by every earlier QHL experiment and by the 0.3.0 equation benchmark",
        "corrections": ["version 2 records the published five-day protocol next to the missing row-level duration; "
                        "version 1 recorded only that no duration is given per row"],
        "doi": "10.6084/m9.figshare.9393293.v4",
        "assay": {"technology": "PRISM pooled barcoded cell lines, Luminex MFI readout",
                  "screen_id": "HTS002", "control": "DMSO vehicle wells",
                  "replicate_links": "replicate-level treatment table (detection plates, wells) in the replicate "
                                     "release; the collapsed values are medians over replicates",
                  "exposure": {"row_level": {"exposure_h": None,
                                             "status": "not recorded per row in the release files",
                                             "evidence": f"HTS002 detection-plate names carry no duration token "
                                                         f"({hts002_tokens}); MTS010 plate names carry '120H'"},
                               "published_protocol": PRISM_PUBLISHED_EXPOSURE},
                  "dose_unit": "uM", "dose_grid_uM": list(PRISM_GRID_UM),
                  "batch": "published values are ComBat-corrected"},
        "endpoints": [{"kind": "viability", "name": "log2 fold change relative to DMSO", "unit": "log2 ratio",
                       "timing": "post_treatment", "conversion": VIABILITY_CONVERSIONS["prism_log2fc"]}],
        "identifiers": {"drug": "Broad ID (BRD-...)", "cell": "DepMap ID (ACH-...)",
                        "donor": "same_donor_split_group in catalog/QHL_Cell_Model_Coverage.csv"},
        "counts": {"hts002_compounds": len(meta["compounds"]),
                   "hts002_treatment_columns": sum(v["n_treatment_columns"] for v in meta["compounds"].values()),
                   "cell_lines_in_release": meta["n_cell_lines_in_release"]},
        "files": files + replicate_files, "outcomes_read": True,
    }
    expression_meta = json.loads((Path(depmap) / "expression_manifest.json").read_text(encoding="utf-8"))
    depmap_manifest = {
        "format": STUDY_MANIFEST_FORMAT, "study": "DepMap_expression", "release": "24Q4",
        "manifest_version": 1, "role": "predictor_source",
        "role_reason": "untreated-cell RNA-seq; used only as a pretreatment predictor",
        "doi": expression_meta.get("doi"),
        "assay": {"technology": "bulk RNA-seq of untreated cell lines", "transform": expression_meta.get("transform"),
                  "publisher_md5": expression_meta.get("source_md5")},
        "endpoints": [{"kind": "rna", "name": "protein-coding gene expression", "unit": "log2(TPM+1)",
                       "timing": "pretreatment", "conversion": "none; published values"}],
        "counts": {"cell_lines": expression_meta.get("n_rows"), "genes": expression_meta.get("n_genes")},
        "files": [file_entry(Path(depmap) / name) for name in ("expression.npy", "expression_ids.json",
                                                               "expression_genes.json", "expression_manifest.json")],
        "outcomes_read": False,
    }
    return meta, prism, depmap_manifest


# ---------------------------------------------------------------------------
# GDSC2 metadata (outcomes reserved)
# ---------------------------------------------------------------------------

GDSC_URL = "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release{release}/{name}"
CMP_URL = "https://cog.sanger.ac.uk/cmp/download/model_list_latest.csv.gz"
GDSC_RAW_COLUMNS = ("RESEARCH_PROJECT", "BARCODE", "SCAN_ID", "DATE_CREATED", "SCAN_DATE", "CELL_ID",
                    "MASTER_CELL_ID", "COSMIC_ID", "CELL_LINE_NAME", "SANGER_MODEL_ID", "SEEDING_DENSITY",
                    "DRUGSET_ID", "ASSAY", "DURATION", "POSITION", "TAG", "DRUG_ID", "CONC")
GDSC_RAW_RESERVED = ("INTENSITY",)
GDSC_FITTED_KEEP = ("DATASET", "NLME_RESULT_ID", "NLME_CURVE_ID", "COSMIC_ID", "CELL_LINE_NAME", "SANGER_MODEL_ID",
                    "TCGA_DESC", "DRUG_ID", "DRUG_NAME", "PUTATIVE_TARGET", "PATHWAY_NAME", "COMPANY_ID",
                    "WEBRELEASE", "MIN_CONC", "MAX_CONC")
GDSC_FITTED_RESERVED = ("LN_IC50", "AUC", "RMSE", "Z_SCORE")
# Tags that are not drug treatments. NC-1 wells and DMSO back-fill rows carry the DMSO drug id (4000), so
# controls are recognized by tag, not by an empty DRUG_ID. Positive-control titrations (PC#-D#-S) stay
# (model, drug) pairs: the release fits curves for them.
GDSC_CONTROL_TAGS = ("NC-0", "NC-1", "B", "UN-USED", "DMSO")
GDSC_DICTIONARY = {
    "name": "GDSC_Raw_Data_Description.pdf",
    "DURATION": "Duration of the assay in days from cell line drug treatment to end point measurement",
    "plate": "Each plate is plated with a single cell line",
    "CONC": "micromolar",
    "tags": {"NC-0": "negative control, no treatment", "NC-1": "negative control, treated with DMSO",
             "B": "blank: no drug, no cells, media only", "L#-D#-S": "library drug, single agent (D1 is the highest "
             "concentration)", "DMSO": "back-fill row at the position of a drug row", "UN-USED": "no cells"},
}


def _metadata_line(line):
    """The metadata fields of one raw GDSC2 line. The last field (INTENSITY) is cut off before parsing."""
    head = line[:line.rfind(",")]
    fields = head.split(",")
    if len(fields) != len(GDSC_RAW_COLUMNS):
        fields = next(csv.reader([head]))
    return fields


def scan_gdsc_raw(path):
    """Per (model, drug) and per plate metadata from the raw GDSC2 file, never reading INTENSITY."""
    path = Path(path)
    with zipfile.ZipFile(path) as archive:
        names = [n for n in archive.namelist() if n.endswith(".csv")]
        if len(names) != 1:
            raise ValueError(f"{path.name} should hold one CSV, found {names}")
        with archive.open(names[0]) as raw:
            text = io.TextIOWrapper(raw, encoding="utf-8", newline="")
            header = text.readline().rstrip("\r\n").split(",")
            if tuple(header) != GDSC_RAW_COLUMNS + GDSC_RAW_RESERVED:
                raise ValueError(f"Unexpected GDSC2 raw header {header}")
            ix = {name: i for i, name in enumerate(GDSC_RAW_COLUMNS)}
            pairs = defaultdict(lambda: {"conc": set(), "plates": set(), "wells": 0, "tags": set()})
            plates = defaultdict(Counter)
            plate_model = {}
            models = {}
            fields_seen = defaultdict(Counter)
            n_lines = malformed = 0
            for line in text:
                n_lines += 1
                f = _metadata_line(line.rstrip("\r\n"))
                if len(f) != len(GDSC_RAW_COLUMNS):
                    malformed += 1
                    continue
                model, barcode, tag, drug = f[ix["SANGER_MODEL_ID"]], f[ix["BARCODE"]], f[ix["TAG"]], f[ix["DRUG_ID"]]
                plate_model[barcode] = model
                if model not in models:
                    models[model] = {"COSMIC_ID": f[ix["COSMIC_ID"]], "CELL_LINE_NAME": f[ix["CELL_LINE_NAME"]]}
                for key in ("RESEARCH_PROJECT", "ASSAY", "DURATION", "DRUGSET_ID"):
                    fields_seen[key][f[ix[key]]] += 1
                kind = tag.split("-")[0] if tag else "NA"
                if tag in GDSC_CONTROL_TAGS or kind in ("NC", "PC") or _missing(drug):
                    plates[barcode][kind if kind in ("NC", "B", "PC", "UN") else tag] += 1
                    if kind == "NC":
                        plates[barcode][tag] += 1
                    continue
                entry = pairs[(model, drug)]
                entry["conc"].add(f[ix["CONC"]])
                entry["plates"].add(barcode)
                entry["wells"] += 1
                entry["tags"].add(tag.rsplit("-", 1)[-1] if "-" in tag else tag)
                plates[barcode]["treated"] += 1
    return {
        "n_lines": n_lines, "malformed_lines": malformed, "models": models,
        "pairs": {f"{m}|{d}": {"conc": sorted(v["conc"], key=lambda x: float(x) if not _missing(x) else -1,
                                              reverse=True),
                               "n_plates": len(v["plates"]), "n_wells": v["wells"], "tag_suffixes": sorted(v["tags"])}
                  for (m, d), v in pairs.items()},
        "plates": {"n": len(plates),
                   "control_wells_per_plate": {k: _quantiles([p.get(k, 0) for p in plates.values()])
                                               for k in ("NC", "NC-0", "NC-1", "B", "PC", "treated")}},
        "fields": {k: dict(v.most_common(20)) for k, v in fields_seen.items()},
    }


def _quantiles(values):
    values = sorted(values)
    if not values:
        return None
    pick = lambda q: values[min(len(values) - 1, int(round(q * (len(values) - 1))))]  # noqa: E731
    return {"min": values[0], "median": pick(0.5), "max": values[-1]}


def read_screened_compounds(path):
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    return {row["DRUG_ID"]: {"name": row["DRUG_NAME"], "synonyms": row.get("SYNONYMS") or "",
                             "target": row.get("TARGET"), "pathway": row.get("TARGET_PATHWAY"),
                             "site": row.get("SCREENING_SITE")} for row in rows}


def read_cmp_models(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    out = {}
    for row in rows:
        broad = sorted({b.strip() for b in (row.get("BROAD_ID") or "").split(";") if b.strip()})
        out[row["model_id"]] = {"broad_ids": broad, "patient_id": row.get("patient_id") or None,
                                "tissue": row.get("tissue"), "cancer_type": row.get("cancer_type"),
                                "model_name": row.get("model_name")}
    return out


def _cached(name, digest, build):
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    path = CACHE_DIR / f"{name}-{digest[:16]}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    payload = build()
    path.write_text(json.dumps(payload, sort_keys=True), encoding="utf-8")
    return payload


def gdsc2_fitted_ids(path, digest):
    def build():
        header, rows = read_xlsx_columns(path, GDSC_FITTED_KEEP, GDSC_FITTED_RESERVED)
        return {"header": header, "rows": rows}
    return _cached(f"gdsc2-fitted-ids-{Path(path).stem}", digest, build)


def gdsc2_import(downloads=GDSC_DOWNLOADS):
    """Metadata-only import of GDSC2 releases 8.5 (raw and fitted) and 8.4 (fitted), with duplicate detection."""
    downloads = Path(downloads)
    rel85, rel84 = downloads / "GDSC_release8.5", downloads / "GDSC_release8.4"
    raw_path = rel85 / "GDSC2_public_raw_data_27Oct23.csv.zip"
    fitted85, fitted84 = rel85 / "GDSC2_fitted_dose_response_27Oct23.xlsx", rel84 / "GDSC2_fitted_dose_response_24Jul22.xlsx"
    compounds85, compounds84 = rel85 / "screened_compounds_rel_8.5.csv", rel84 / "screened_compounds_rel_8.4.csv"
    cmp_path = downloads / "cmp" / "model_list_latest.csv.gz"
    digests = {p: sha256_file(p) for p in (raw_path, fitted85, fitted84, compounds85, compounds84, cmp_path)}
    raw = _cached("gdsc2-raw-metadata-v2", digests[raw_path], lambda: scan_gdsc_raw(raw_path))
    fit85 = gdsc2_fitted_ids(fitted85, digests[fitted85])
    fit84 = gdsc2_fitted_ids(fitted84, digests[fitted84])
    drugs85, drugs84 = read_screened_compounds(compounds85), read_screened_compounds(compounds84)
    models = read_cmp_models(cmp_path)

    duplicates = compare_releases(
        fit84["rows"], fit85["rows"], identity=("DATASET", "SANGER_MODEL_ID", "DRUG_ID"),
        metadata=("MIN_CONC", "MAX_CONC", "DRUG_NAME", "CELL_LINE_NAME", "COSMIC_ID", "NLME_CURVE_ID",
                  "NLME_RESULT_ID"), old_label="8.4", new_label="8.5")
    duplicates["note"] = ("NLME curve and result ids are release-specific numbers; a change there alone is a "
                          "renumbering, not a new experiment")
    pairs85 = {(r["SANGER_MODEL_ID"], r["DRUG_ID"]) for r in fit85["rows"]}
    raw_pairs = {tuple(k.split("|")) for k in raw["pairs"]}
    max_conc_check = Counter()
    for r in fit85["rows"]:
        info = raw["pairs"].get(f"{r['SANGER_MODEL_ID']}|{r['DRUG_ID']}")
        if info is None:
            max_conc_check["no_raw_wells"] += 1
            continue
        raw_max = max(float(c) for c in info["conc"] if not _missing(c))
        max_conc_check["matches_raw" if _close_rel(raw_max, float(r["MAX_CONC"]), 0.01) else "differs_from_raw"] += 1
    names_by_id = Counter(normalize_name(v["name"]) for v in drugs85.values())
    shared_names = sorted(n for n, c in names_by_id.items() if c > 1)
    consistency = {
        "fitted_8.5_curves": len(fit85["rows"]), "fitted_8.5_model_drug_pairs": len(pairs85),
        "raw_8.5_model_drug_pairs": len(raw_pairs),
        "fitted_pairs_without_raw_wells": len(pairs85 - raw_pairs),
        "raw_pairs_without_fitted_curve": len(raw_pairs - pairs85),
        "screened_compound_files_identical": digests[compounds85] == digests[compounds84],
        "drug_names_with_several_drug_ids": len(shared_names),
        "drug_names_with_several_drug_ids_examples": shared_names[:10],
        "fitted_8.5_max_conc_vs_raw_8.5_wells": dict(max_conc_check),
    }
    return {"digests": {str(k.relative_to(downloads)): v for k, v in digests.items()}, "raw": raw,
            "fitted85": fit85, "fitted84_n": len(fit84["rows"]), "drugs": drugs85, "models": models,
            "duplicates": duplicates, "consistency": consistency,
            "paths": {"raw": raw_path, "fitted85": fitted85, "fitted84": fitted84, "compounds85": compounds85,
                      "compounds84": compounds84, "cmp": cmp_path, "dictionary": rel85 / GDSC_DICTIONARY["name"]}}


def gdsc2_manifests(gdsc):
    paths = gdsc["paths"]
    rel = lambda p: str(p.relative_to(GDSC_DOWNLOADS))  # noqa: E731
    dig = gdsc["digests"]
    raw_fields = gdsc["raw"]["fields"]
    duration = sorted(raw_fields.get("DURATION", {}))
    assay = sorted(raw_fields.get("ASSAY", {}))
    exposure = [{"original": d, "original_unit": "days", "exposure_h": exposure_hours(d, "days")} for d in duration]
    dictionary = paths["dictionary"]
    common = {
        "format": STUDY_MANIFEST_FORMAT, "study": "GDSC2", "manifest_version": 1, "outcomes_read": False,
        "identifiers": {"drug": "GDSC DRUG_ID (names and synonyms only; no structure in the release)",
                        "cell": "SANGER_MODEL_ID, mapped to DepMap ACH ids through Cell Model Passports BROAD_ID",
                        "donor": "Cell Model Passports patient_id; QHL donor group through the DepMap id"},
    }
    m85 = dict(common)
    m85.update({
        "release": "8.5", "role": "reserved_confirmation", "manifest_version": 2,
        "corrections": [
            "version 2 reads DURATION in days, as the release's raw-data dictionary defines it (4 days = 96 h); "
            "version 1 left the unit unstated",
            "version 2 counts control wells by TAG: every plate has NC-1 (DMSO) wells, which version 1 reported as 0 "
            "because NC-1 rows carry the DMSO drug id (4000); negative-control, blank, unused and back-fill rows are "
            "no longer counted as (model, drug) pairs. The positive-control titration (PC#-D#-S, drug id 1862) still "
            "is, because the release fits a curve for it"],
        "role_reason": "metadata inspected, outcomes unopened; usable to confirm a checkpoint frozen before opening, "
                       "on donors that the checkpoint never saw. Public data: unopened by QHL, not blinded to the field.",
        "assay": {"technology": "GDSC2 cell viability screen, luminescence readout", "ASSAY_values": assay,
                  "DURATION_values": duration,
                  "exposure": {"exposure_h": exposure[0]["exposure_h"] if len(exposure) == 1 else None,
                               "values": exposure,
                               "unit_source": {"file": dictionary.name, "sha256": sha256_file(dictionary),
                                               "definition": GDSC_DICTIONARY["DURATION"]},
                               "status": "from treatment to end-point measurement, per the raw-data dictionary"},
                  "control": "per plate: NC-1 negative control treated with DMSO, NC-0 untreated negative control, "
                             "B blank (media, no cells)",
                  "plate": GDSC_DICTIONARY["plate"], "tags": GDSC_DICTIONARY["tags"],
                  "replicate_links": "BARCODE (plate), POSITION (well), SCAN_ID",
                  "dose_unit": "uM (CONC column)", "plates": gdsc["raw"]["plates"]},
        "endpoints": [
            {"kind": "viability", "name": "raw luminescence INTENSITY", "unit": "arbitrary luminescence units",
             "timing": "post_treatment", "status": "reserved, not read",
             "conversion": VIABILITY_CONVERSIONS["gdsc_raw_intensity"]},
            {"kind": "ic50", "name": "LN_IC50 (fitted)", "unit": "ln(uM)", "timing": "post_treatment",
             "status": "reserved, not read", "conversion": "not a viability label; kept as its own endpoint"},
            {"kind": "auc", "name": "AUC (fitted)", "unit": "fraction", "timing": "post_treatment",
             "status": "reserved, not read", "conversion": "not a viability label; kept as its own endpoint"},
        ],
        "counts": {"raw_lines": gdsc["raw"]["n_lines"], "raw_malformed_lines": gdsc["raw"]["malformed_lines"],
                   "raw_models": len(gdsc["raw"]["models"]), "raw_model_drug_pairs": len(gdsc["raw"]["pairs"]),
                   "screened_compounds": len(gdsc["drugs"]), **gdsc["consistency"]},
        "duplicates_with_other_releases": gdsc["duplicates"],
        "files": [
            file_entry(paths["raw"], source_url=GDSC_URL.format(release="8.5", name=paths["raw"].name),
                       columns_read=GDSC_RAW_COLUMNS, columns_reserved=GDSC_RAW_RESERVED, sha256=dig[rel(paths["raw"])]),
            file_entry(paths["fitted85"], source_url=GDSC_URL.format(release="8.5", name=paths["fitted85"].name),
                       columns_read=GDSC_FITTED_KEEP, columns_reserved=GDSC_FITTED_RESERVED,
                       sha256=dig[rel(paths["fitted85"])]),
            file_entry(paths["compounds85"], source_url=GDSC_URL.format(release="8.5", name=paths["compounds85"].name),
                       sha256=dig[rel(paths["compounds85"])]),
            file_entry(paths["cmp"], source_url=CMP_URL, sha256=dig[rel(paths["cmp"])]),
            file_entry(dictionary, source_url=GDSC_URL.format(release="8.5", name=dictionary.name)),
        ],
    })
    m84 = dict(common)
    m84.update({
        "release": "8.4", "role": "superseded_duplicate",
        "role_reason": "its fitted curves are carried again by release 8.5 (see duplicates); counted once, under 8.5",
        "assay": {"technology": "GDSC2 fitted dose-response curves only"},
        "endpoints": [
            {"kind": "ic50", "name": "LN_IC50 (fitted)", "unit": "ln(uM)", "timing": "post_treatment",
             "status": "reserved, not read", "conversion": "none"},
            {"kind": "auc", "name": "AUC (fitted)", "unit": "fraction", "timing": "post_treatment",
             "status": "reserved, not read", "conversion": "none"},
        ],
        "counts": {"fitted_curves": gdsc["fitted84_n"]},
        "duplicates_with_other_releases": gdsc["duplicates"],
        "files": [
            file_entry(paths["fitted84"], source_url=GDSC_URL.format(release="8.4", name=paths["fitted84"].name),
                       columns_read=GDSC_FITTED_KEEP, columns_reserved=GDSC_FITTED_RESERVED,
                       sha256=dig[rel(paths["fitted84"])]),
            file_entry(paths["compounds84"], source_url=GDSC_URL.format(release="8.4", name=paths["compounds84"].name),
                       sha256=dig[rel(paths["compounds84"])]),
        ],
    })
    return m85, m84


# ---------------------------------------------------------------------------
# Cross-study coverage
# ---------------------------------------------------------------------------

def match_drugs(prism_compounds, gdsc_drugs):
    """PRISM Broad ID -> GDSC drug ids sharing a normalized name or synonym. Names only: structures unverified."""
    index = defaultdict(set)
    for drug_id, info in gdsc_drugs.items():
        for name in [info["name"]] + [s for s in info["synonyms"].split(",") if s.strip()]:
            key = normalize_name(name)
            if len(key) >= 4:
                index[key].add(drug_id)
    matches = {}
    for broad, info in prism_compounds.items():
        hits = set()
        for name in info["names"]:
            hits |= index.get(normalize_name(name), set())
        if hits:
            matches[broad] = sorted(hits, key=lambda x: int(x) if x.isdigit() else x)
    return matches


def model_mapping(gdsc_models, cmp_models, catalog_donor, expression_ids):
    """GDSC model -> DepMap id, QHL donor group and expression availability, with reasons when unmapped."""
    out = {}
    patients = defaultdict(set)
    for model in gdsc_models:
        info = cmp_models.get(model)
        if info is None:
            out[model] = {"status": "not_in_cell_model_passports"}
            continue
        broad = info["broad_ids"]
        if not broad:
            out[model] = {"status": "no_depmap_id", "patient_id": info["patient_id"]}
        elif len(broad) > 1:
            out[model] = {"status": "ambiguous_depmap_id", "depmap_ids": broad, "patient_id": info["patient_id"]}
        else:
            ach = broad[0]
            out[model] = {"status": "mapped", "depmap_id": ach, "patient_id": info["patient_id"],
                          "donor_group": catalog_donor.get(ach), "has_expression_24q4": ach in expression_ids}
        if info["patient_id"]:
            patients[info["patient_id"]].add(model)
    conflicts = []
    for patient, members in patients.items():
        groups = {out[m].get("donor_group") for m in members if out[m].get("donor_group")}
        if len(groups) > 1:
            conflicts.append({"patient_id": patient, "models": sorted(members), "qhl_donor_groups": sorted(groups)})
    return out, conflicts


def donor_of(mapping_entry, model):
    if mapping_entry.get("donor_group"):
        return "qhl:" + mapping_entry["donor_group"]
    if mapping_entry.get("patient_id"):
        return "cmp:" + mapping_entry["patient_id"]
    return "model:" + model


def coverage_table(prism_meta, prism_cells_by_drug, gdsc, catalog_donor, expression_ids, donor_role,
                   benchmark_drugs=()):
    """One row per PRISM HTS002 drug with a name match in GDSC2: drugs, doses, donors and endpoints that match."""
    matches = match_drugs(prism_meta["compounds"], gdsc["drugs"])
    pairs_by_drug = defaultdict(list)
    for key, info in gdsc["raw"]["pairs"].items():
        model, drug = key.split("|")
        pairs_by_drug[drug].append((model, info))
    mapping, conflicts = model_mapping(gdsc["raw"]["models"], read_cmp_models(gdsc["paths"]["cmp"]),
                                       catalog_donor, expression_ids)
    benchmark_drugs = set(benchmark_drugs)
    rows = []
    for broad, drug_ids in sorted(matches.items()):
        prism = prism_meta["compounds"][broad]
        models, concs = set(), set()
        for drug in drug_ids:
            for model, info in pairs_by_drug.get(drug, []):
                models.add(model)
                concs |= {float(c) for c in info["conc"] if not _missing(c)}
        mapped = {m: mapping.get(m, {"status": "unknown"}) for m in models}
        with_expr = [m for m, e in mapped.items() if e.get("has_expression_24q4")]
        donors = {donor_of(mapped[m], m) for m in models}
        expr_donors = {donor_of(mapped[m], m) for m in with_expr}
        roles = Counter()
        for donor in expr_donors:
            group = donor[4:] if donor.startswith("qhl:") else None
            roles[donor_role.get(group, "not_in_prism_split") if group else "not_in_prism_split"] += 1
        prism_cells = prism_cells_by_drug.get(broad, set())
        shared_cells = {mapped[m]["depmap_id"] for m in with_expr if mapped[m]["depmap_id"] in prism_cells}
        matched_grid = grid_matches(sorted(concs))
        rows.append({
            "prism_broad_id": broad, "prism_name": "; ".join(prism["names"]),
            "in_0_3_0_benchmark": broad in benchmark_drugs,
            "gdsc_drug_ids": ";".join(drug_ids),
            "gdsc_names": "; ".join(sorted({gdsc["drugs"][d]["name"] for d in drug_ids})),
            "match_basis": "name or synonym; structure not verified",
            "gdsc_models": len(models), "gdsc_models_with_depmap_expression": len(with_expr),
            "gdsc_donor_groups": len(donors), "gdsc_donor_groups_with_expression": len(expr_donors),
            "donors_in_prism_train": roles.get("train", 0), "donors_in_prism_val_donor": roles.get("val_donor", 0),
            "donors_in_prism_frozen_holdout": roles.get("frozen_holdout", 0),
            "donors_outside_prism_split": roles.get("not_in_prism_split", 0),
            "cell_lines_measured_in_both": len(shared_cells),
            "gdsc_concentrations": len(concs),
            "gdsc_max_conc_uM": max(concs) if concs else None,
            "prism_grid_doses_matched_within_10pct": len(matched_grid),
            "matched_doses_uM": ";".join(f"{d:g}" for d in matched_grid),
            "prism_exposure": "published protocol 5 days (120 h); not recorded per row",
            "gdsc_exposure": "DURATION " + "/".join(sorted(gdsc["raw"]["fields"].get("DURATION", {}))) + " days",
            "prism_endpoint": "viability: log2 FC vs DMSO",
            "gdsc_endpoints": "viability: raw luminescence (reserved); ic50, auc (reserved, separate endpoints)",
        })
    status = Counter(e["status"] for e in mapping.values())
    summary = {
        "prism_hts002_compounds": len(prism_meta["compounds"]),
        "gdsc2_screened_compounds": len(gdsc["drugs"]),
        "prism_compounds_with_gdsc2_name_match": len(rows),
        "benchmark_drugs": len(benchmark_drugs),
        "benchmark_drugs_with_gdsc2_name_match": sum(r["in_0_3_0_benchmark"] for r in rows),
        "benchmark_drugs_with_match_and_a_dose_within_10pct": sum(
            r["in_0_3_0_benchmark"] and r["prism_grid_doses_matched_within_10pct"] > 0 for r in rows),
        "gdsc2_models_in_raw": len(gdsc["raw"]["models"]), "gdsc2_model_mapping": dict(status),
        "gdsc2_models_with_depmap_expression": sum(1 for e in mapping.values() if e.get("has_expression_24q4")),
        "gdsc2_expression_donor_groups_by_prism_role": dict(Counter(
            donor_role.get(e.get("donor_group"), "not_in_prism_split") for e in
            {donor_of(e, m): e for m, e in mapping.items() if e.get("has_expression_24q4")}.values())),
        "patient_donor_conflicts": conflicts,
        "exposure_match": "different: PRISM's published protocol is five days (120 h, not recorded per row) and "
                          "GDSC2 DURATION is 4 days (96 h); a comparison is a cross-assay transfer",
        "endpoint_match": "both are post-treatment viability, measured differently (pooled barcode abundance vs "
                          "per-well luminescence); fitted IC50 and AUC are different endpoints and are never mixed "
                          "with viability",
    }
    return rows, summary


def write_coverage(rows, summary, directory=COVERAGE_DIR):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    payload = {"format": COVERAGE_FORMAT, "created_utc": now_utc(), "summary": summary, "rows": rows}
    (directory / "coverage.json").write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if rows:
        with open(directory / "coverage.csv", "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    return directory / "coverage.json"


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _catalog_donors():
    with open(CATALOG, newline="", encoding="utf-8") as handle:
        return {r["depmap_id_exact"]: r["same_donor_split_group"] for r in csv.DictReader(handle)
                if r.get("depmap_id_exact") and r.get("same_donor_split_group")}


def _locked_split_roles():
    """Donor group -> train / val_donor / frozen_holdout from the locked split, plus PRISM cells per drug."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import donor_signal_diagnostic as dsd  # noqa: E402
    import numpy as np  # noqa: E402

    _, frame, partition = dsd.load_frame_and_partition()
    roles = {}
    for donor in partition["train_donors"]:
        roles[donor] = "train"
    for donor in partition["val_donors"]:
        roles[donor] = "val_donor"
    for donor in partition["frozen_test_donors"]:
        roles[donor] = "frozen_holdout"
    finite = np.isfinite(np.asarray(frame["responses"], dtype=float))
    cells_by_drug = defaultdict(set)
    labels_c, labels_d = frame["cell_labels"], frame["compound_labels"]
    for c, d in set(zip(np.asarray(frame["cell_index"])[finite].tolist(),
                        np.asarray(frame["compound_index"])[finite].tolist())):
        cells_by_drug[labels_d[d]].add(labels_c[c])
    return roles, cells_by_drug, partition["manifest_sha256"]


def _benchmark_drugs(path):
    if not path or not Path(path).exists():
        return []
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    rows = payload if isinstance(payload, list) else (payload.get("per_drug") or payload.get("rows") or [])
    return [r.get("broad_id") for r in rows if r.get("broad_id")]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("prism", help="write PRISM HTS002 and DepMap 24Q4 manifests and register them")
    sub.add_parser("gdsc2", help="metadata-only GDSC2 import (8.5 raw and fitted, 8.4 fitted) and manifests")
    cov = sub.add_parser("coverage", help="cross-study coverage table (needs the prism and gdsc2 steps)")
    cov.add_argument("--benchmark-per-drug", default=str(ROOT / ".data-cache" / "equation-benchmark" / "per_drug.json"))
    sub.add_parser("registry", help="print the study registry")
    args = parser.parse_args(argv)

    if args.command == "prism":
        registry = load_registry()
        _, prism, depmap = prism_manifests()
        for manifest in (prism, depmap):
            path, final = write_manifest(manifest)
            register_release(registry, final)
            print(json.dumps({"manifest": str(path.relative_to(ROOT)), "sha256": final["manifest_sha256"],
                              "role": final["role"], "counts": final["counts"]}, sort_keys=True))
        save_registry(registry)
    elif args.command == "gdsc2":
        registry = load_registry()
        gdsc = gdsc2_import()
        for manifest in gdsc2_manifests(gdsc):
            path, final = write_manifest(manifest)
            register_release(registry, final)
            print(json.dumps({"manifest": str(path.relative_to(ROOT)), "sha256": final["manifest_sha256"],
                              "role": final["role"], "counts": final["counts"]}, sort_keys=True))
        print(json.dumps({"duplicates": gdsc["duplicates"]}, sort_keys=True))
        save_registry(registry)
    elif args.command == "coverage":
        prism_meta = prism_hts002_metadata()
        gdsc = gdsc2_import()
        roles, cells_by_drug, split_sha = _locked_split_roles()
        expression_ids = set(json.loads((DEPMAP_CACHE / "expression_ids.json").read_text(encoding="utf-8")))
        rows, summary = coverage_table(prism_meta, cells_by_drug, gdsc, _catalog_donors(), expression_ids, roles,
                                       _benchmark_drugs(args.benchmark_per_drug))
        summary["split_manifest_sha256"] = split_sha
        path = write_coverage(rows, summary)
        print(json.dumps({"coverage": str(path.relative_to(ROOT)), "summary": summary}, indent=2, sort_keys=True))
    elif args.command == "registry":
        print(json.dumps(load_registry(), indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
