"""Load the PRISM Repurposing 19Q4 secondary screen into a local warehouse.

The warehouse is Parquet queried with DuckDB. Downloads and Parquet stay in
.data-cache and are not committed. GSE191092 remains a separate assay.
"""

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import sys
import time
import urllib.error
import urllib.request
from decimal import Decimal, InvalidOperation
from pathlib import Path

import duckdb


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CACHE = ROOT / ".data-cache" / "prism-19q4"
DEFAULT_WAREHOUSE = ROOT / ".data-cache" / "warehouse"
FIGSHARE_ARTICLE = 9393293
FIGSHARE_VERSION = 4
FIGSHARE_DOI = "10.6084/m9.figshare.9393293.v4"
API_URL = (
    "https://api.figshare.com/v2/articles/"
    f"{FIGSHARE_ARTICLE}/versions/{FIGSHARE_VERSION}"
)
USER_AGENT = "QuasparHealthLab-Cell prism-loader"
PRISM_ASSAY_ID = "prism_repurposing_secondary_19q4"
LIVER_ASSAY_ID = "gse191092"
LIVER_RESPONSE_UNIT = "difference in published variance-stabilized expression"
PRISM_RESPONSE_UNIT = "log2 fold change relative to DMSO"
PRISM_CONTROL = "DMSO"
PRISM_CONCENTRATION_UNIT = "uM"
PRISM_CITATION = (
    "DepMap, Broad; Corsello, Steven; Kocak, Mustafa; Golub, Todd (2019). "
    "PRISM Repurposing 19Q4 Dataset. figshare. Dataset. "
    "https://doi.org/10.6084/m9.figshare.9393293.v4"
)
PRISM_NOTES = (
    "Rows of the replicate-collapsed matrix join to cell_line.row_name. "
    "Columns join to treatment.column_name in "
    "secondary-screen-replicate-collapsed-treatment-info.csv. "
    "The secondary-screen README text points at the primary-screen treatment "
    "table; the published column ids match the secondary treatment table. "
    "Matrix row ids ending in _FAILED_STR are left unmatched to the stem id. "
    "The README describes an 8-step, 4-fold dilution starting from 10uM. "
    "Stored concentrations are the published dose values, not nominal targets. "
    "NA and blank responses stay null. Exposure duration is not documented "
    "in the README or the treatment table. The README recommends screen_id "
    "MTS010 when a technical redo exists; every screen is kept."
)
FAILED_STR_SUFFIX = "_FAILED_STR"
QUERY_SQL = Path(__file__).with_name("compound_cell_response.sql").read_text(encoding="utf-8")
_EXPOSURE = re.compile(r"\b(\d+(?:\.\d+)?)\s*(hours?|days?)\b", re.IGNORECASE)

# Checksums below are the MD5 values Figshare publishes for version 4
# (supplied_md5 and computed_md5 are identical on that release).
FILES = (
    {
        "role": "readme",
        "name": "secondary-screen-readme.txt",
        "file_id": 20238123,
        "md5": "421d0bbadec381adc0d7981ee7e16bd7",
        "size": 7647,
    },
    {
        "role": "cell_line",
        "name": "secondary-screen-cell-line-info.csv",
        "file_id": 20237769,
        "md5": "6737b4aa9fd85404fd2f0cf825b037e4",
        "size": 40979,
    },
    {
        "role": "treatment",
        "name": "secondary-screen-replicate-collapsed-treatment-info.csv",
        "file_id": 20237763,
        "md5": "54765b3639f91cede751378d694e3583",
        "size": 3788355,
    },
    {
        "role": "logfold_change",
        "name": "secondary-screen-replicate-collapsed-logfold-change.csv",
        "file_id": 20237757,
        "md5": "3d53c46ea6476eaadb4615a266f77110",
        "size": 91620551,
    },
)
CELL_COLUMNS = [
    "row_name", "depmap_id", "ccle_name", "primary_tissue", "secondary_tissue",
    "tertiary_tissue", "passed_str_profiling",
]
TREATMENT_COLUMNS = [
    "column_name", "broad_id", "dose", "screen_id", "compound_plate", "name",
    "moa", "target", "disease.area", "indication", "smiles", "phase",
]
PARQUET_TABLES = (
    "assay", "cell_line", "treatment", "measurement", "unmatched",
    "source_file", "build_meta",
)


def sql_literal(value):
    return "'" + str(value).replace("'", "''") + "'"


def sql_ident(name):
    return '"' + name.replace('"', '""') + '"'


def read_csv_sql(path):
    return (
        f"read_csv({sql_literal(path)}, header=true, all_varchar=true, nullstr='')"
    )


def file_md5(path):
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def require_md5(path, expected):
    digest = file_md5(path)
    if digest != expected:
        raise ValueError(f"Checksum mismatch for {path.name}: {digest}")
    return digest


def protocol_from_readme(text):
    required = ("log2-fold-change", "relative to DMSO", "dose of drug(uM)")
    missing = [phrase for phrase in required if phrase not in text]
    if missing:
        raise ValueError(
            "Secondary-screen README is missing documented fields: "
            + ", ".join(missing)
        )
    found = set()
    for match in _EXPOSURE.finditer(text):
        unit = match.group(2).lower()
        if unit.endswith("s"):
            unit = unit[:-1]
        found.add((match.group(1), unit))
    if len(found) > 1:
        raise ValueError(f"README documents conflicting exposure times: {sorted(found)}")
    exposure_time, exposure_unit = next(iter(found)) if found else (None, None)
    return {
        "response_unit": PRISM_RESPONSE_UNIT,
        "control": PRISM_CONTROL,
        "concentration_unit": PRISM_CONCENTRATION_UNIT,
        "exposure_time": exposure_time,
        "exposure_time_unit": exposure_unit,
    }


def verify_published_manifest(payload):
    """Check version 4's published file ids, sizes, and both MD5 fields."""
    if payload.get("version") != FIGSHARE_VERSION:
        raise ValueError(f"Expected Figshare version {FIGSHARE_VERSION}")
    if payload.get("doi") != FIGSHARE_DOI:
        raise ValueError(f"Expected DOI {FIGSHARE_DOI}, found {payload.get('doi')}")
    published = {item["name"]: item for item in payload.get("files", [])}
    for pin in FILES:
        item = published.get(pin["name"])
        if item is None:
            raise ValueError(f"Published version is missing {pin['name']}")
        if item.get("id") != pin["file_id"] or item.get("size") != pin["size"]:
            raise ValueError(f"Published id or size changed for {pin['name']}")
        supplied = item.get("supplied_md5")
        computed = item.get("computed_md5")
        if not supplied or supplied != computed or supplied != pin["md5"]:
            raise ValueError(
                f"Published checksums for {pin['name']} do not match the pinned "
                f"MD5 {pin['md5']} (supplied {supplied}, computed {computed})"
            )
        if not item.get("download_url"):
            raise ValueError(f"Published file {pin['name']} has no download URL")


def published_manifest():
    request = urllib.request.Request(API_URL, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=60) as response:
        return json.load(response)


def download(url, dest):
    partial = dest.with_suffix(dest.suffix + ".partial")
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(request, timeout=120) as response, partial.open("wb") as output:
            while True:
                chunk = response.read(1 << 20)
                if not chunk:
                    break
                output.write(chunk)
        os.replace(partial, dest)
    except Exception:
        partial.unlink(missing_ok=True)
        raise


def fetch_sources(cache, check_api=True):
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    manifest = None
    if check_api:
        manifest = published_manifest()
        verify_published_manifest(manifest)
    published = {}
    if manifest:
        published = {item["name"]: item for item in manifest["files"]}
    paths = {}
    sources = []
    for pin in FILES:
        dest = cache / pin["name"]
        fresh = (
            dest.exists()
            and dest.stat().st_size == pin["size"]
            and file_md5(dest) == pin["md5"]
        )
        if not fresh:
            url = (
                published[pin["name"]]["download_url"]
                if published
                else f"https://ndownloader.figshare.com/files/{pin['file_id']}"
            )
            print(f"Downloading {pin['name']}", file=sys.stderr)
            delay = 2
            last = None
            for _ in range(3):
                try:
                    download(url, dest)
                    last = None
                    break
                except (urllib.error.URLError, TimeoutError) as exc:
                    last = exc
                    time.sleep(delay)
                    delay *= 2
            if last is not None:
                raise ValueError(f"Download failed for {pin['name']}") from last
        digest = require_md5(dest, pin["md5"])
        if dest.stat().st_size != pin["size"]:
            dest.unlink(missing_ok=True)
            raise ValueError(f"Size mismatch for {pin['name']}")
        paths[pin["role"]] = dest
        sources.append({
            "role": pin["role"],
            "name": pin["name"],
            "figshare_file_id": pin["file_id"],
            "size": pin["size"],
            "supplied_md5": pin["md5"],
            "computed_md5": pin["md5"],
            "verified_md5": digest,
        })
    return paths, sources, manifest is not None


def require_header(path, expected):
    with path.open(newline="", encoding="utf-8") as handle:
        header = next(csv.reader(handle))
    if header != expected:
        raise ValueError(f"{path.name} columns are {header}, expected {expected}")


def matrix_column_ids(path):
    with path.open(newline="", encoding="utf-8") as handle:
        header = next(csv.reader(handle))
    if not header or header[0] != "":
        raise ValueError("The log-fold-change matrix needs a blank row-id header")
    column_ids = header[1:]
    if any(not column for column in column_ids):
        raise ValueError("Blank column id in the log-fold-change matrix")
    if len(column_ids) != len(set(column_ids)):
        raise ValueError("Duplicate column id in the log-fold-change matrix")
    return column_ids


def records(con, sql, params=None):
    cursor = con.execute(sql, params) if params is not None else con.execute(sql)
    names = [item[0] for item in cursor.description]
    return [dict(zip(names, row)) for row in cursor.fetchall()]


def create_reference_tables(con, paths, sources, protocol, api_verified):
    con.execute(f"""
        CREATE TABLE cell_line AS
        SELECT
            row_name,
            NULLIF(NULLIF(depmap_id, 'NA'), '') AS depmap_id,
            NULLIF(NULLIF(ccle_name, 'NA'), '') AS ccle_name,
            NULLIF(NULLIF(primary_tissue, 'NA'), '') AS primary_tissue,
            NULLIF(NULLIF(secondary_tissue, 'NA'), '') AS secondary_tissue,
            NULLIF(NULLIF(tertiary_tissue, 'NA'), '') AS tertiary_tissue,
            NULLIF(NULLIF(passed_str_profiling, 'NA'), '') AS passed_str_profiling
        FROM {read_csv_sql(paths['cell_line'])}
    """)
    con.execute(f"""
        CREATE TABLE treatment AS
        SELECT
            column_name,
            broad_id,
            dose,
            screen_id,
            NULLIF(compound_plate, '') AS compound_plate,
            name,
            NULLIF(NULLIF(moa, 'NA'), '') AS moa,
            NULLIF(NULLIF(target, 'NA'), '') AS target,
            NULLIF(NULLIF("disease.area", 'NA'), '') AS "disease.area",
            NULLIF(NULLIF(indication, 'NA'), '') AS indication,
            smiles,
            NULLIF(NULLIF(phase, 'NA'), '') AS phase
        FROM {read_csv_sql(paths['treatment'])}
    """)
    con.execute("""
        CREATE TABLE assay (
            assay_id VARCHAR,
            name VARCHAR,
            source VARCHAR,
            doi VARCHAR,
            citation VARCHAR,
            license VARCHAR,
            readout VARCHAR,
            response_unit VARCHAR,
            control VARCHAR,
            concentration_unit VARCHAR,
            exposure_time VARCHAR,
            exposure_time_unit VARCHAR,
            measurements_loaded BOOLEAN,
            notes VARCHAR
        )
    """)
    con.executemany(
        "INSERT INTO assay VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                LIVER_ASSAY_ID,
                "Primary human hepatocyte bulk RNA-seq",
                "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191092",
                None,
                "Medina lab GEO GSE191092",
                None,
                "bulk RNA-seq",
                LIVER_RESPONSE_UNIT,
                "donor-matched untreated sample",
                "nM",
                "24",
                "hour",
                False,
                "Separate from the PRISM viability measurements. "
                "Paired donor RNA differences stay in the liver-cell viewer.",
            ),
            (
                PRISM_ASSAY_ID,
                "PRISM Repurposing secondary screen",
                "https://doi.org/" + FIGSHARE_DOI,
                FIGSHARE_DOI,
                PRISM_CITATION,
                "CC BY 4.0",
                "pooled cell-line viability",
                protocol["response_unit"],
                protocol["control"],
                protocol["concentration_unit"],
                protocol["exposure_time"],
                protocol["exposure_time_unit"],
                True,
                PRISM_NOTES,
            ),
        ],
    )
    con.execute("""
        CREATE TABLE source_file (
            role VARCHAR,
            name VARCHAR,
            figshare_file_id BIGINT,
            size BIGINT,
            supplied_md5 VARCHAR,
            computed_md5 VARCHAR,
            verified_md5 VARCHAR
        )
    """)
    if sources:
        con.executemany(
            "INSERT INTO source_file VALUES (?,?,?,?,?,?,?)",
            [
                (
                    item["role"], item["name"], item["figshare_file_id"], item["size"],
                    item["supplied_md5"], item["computed_md5"], item["verified_md5"],
                )
                for item in sources
            ],
        )
    con.execute("CREATE TABLE build_meta (api_verified BOOLEAN)")
    con.execute("INSERT INTO build_meta VALUES (?)", [bool(api_verified)])


def validate_reference_tables(con):
    duplicate_rows = con.execute("""
        SELECT row_name FROM cell_line GROUP BY row_name HAVING COUNT(*) > 1
    """).fetchall()
    duplicate_columns = con.execute("""
        SELECT column_name FROM treatment GROUP BY column_name HAVING COUNT(*) > 1
    """).fetchall()
    if duplicate_rows or duplicate_columns:
        raise ValueError(
            f"Duplicate published ids: rows {duplicate_rows[:3]}, "
            f"columns {duplicate_columns[:3]}"
        )
    broken_ids = con.execute("""
        SELECT column_name, broad_id, screen_id, compound_plate
        FROM treatment
        WHERE split_part(column_name, '::', 1) <> broad_id
           OR split_part(column_name, '::', 3) <> screen_id
           OR (
                (length(column_name) - length(replace(column_name, '::', ''))) / 2 = 3
                AND split_part(column_name, '::', 4) <> compound_plate
              )
           OR (length(column_name) - length(replace(column_name, '::', ''))) / 2 NOT IN (2, 3)
    """).fetchall()
    if broken_ids:
        raise ValueError(f"Treatment column_name does not match its fields: {broken_ids[:3]}")
    bad_doses = con.execute("""
        SELECT column_name, dose FROM treatment
        WHERE dose IS NULL OR TRY_CAST(dose AS DOUBLE) IS NULL
           OR NOT isfinite(TRY_CAST(dose AS DOUBLE))
    """).fetchall()
    if bad_doses:
        raise ValueError(f"Treatment dose is not a finite number: {bad_doses[:3]}")


def load_matrix(con, path, column_ids):
    print("Reading the log-fold-change matrix", file=sys.stderr)
    con.execute(f"""
        CREATE TABLE wide AS
        SELECT * FROM {read_csv_sql(path)}
    """)
    described = [row[0] for row in con.execute("DESCRIBE wide").fetchall()]
    if described[1:] != column_ids:
        mismatch = next(
            (
                (index, got, expected)
                for index, (got, expected) in enumerate(zip(described[1:], column_ids))
                if got != expected
            ),
            None,
        )
        raise ValueError(
            "Matrix headers do not match the published column ids "
            f"({mismatch}, duckdb {len(described) - 1}, file {len(column_ids)})"
        )
    row_column = described[0]
    duplicates = con.execute(f"""
        SELECT {sql_ident(row_column)}
        FROM wide
        GROUP BY 1
        HAVING COUNT(*) > 1
    """).fetchall()
    blank_rows = con.execute(f"""
        SELECT COUNT(*) FROM wide
        WHERE {sql_ident(row_column)} IS NULL OR {sql_ident(row_column)} = ''
    """).fetchone()[0]
    if duplicates or blank_rows:
        raise ValueError("Matrix row ids are duplicated or blank")
    return row_column


def unpivot(con, row_column, column_ids):
    con.execute("""
        CREATE TABLE measurement (
            assay_id VARCHAR,
            matrix_row_id VARCHAR,
            matrix_column_id VARCHAR,
            response_text VARCHAR
        )
    """)
    row_ident = sql_ident(row_column)
    assay = sql_literal(PRISM_ASSAY_ID)
    batch = 100
    total = len(column_ids)
    for start in range(0, total, batch):
        selects = []
        for name in column_ids[start:start + batch]:
            value = f"NULLIF(NULLIF({sql_ident(name)}, 'NA'), '')"
            selects.append(
                f"SELECT {assay}, {row_ident}, {sql_literal(name)}, {value} FROM wide"
            )
        con.execute("INSERT INTO measurement\n" + "\nUNION ALL\n".join(selects))
        done = min(start + batch, total)
        if done == total or done % 1000 == 0:
            print(f"Unpivoted {done}/{total} treatments", file=sys.stderr)


def validate_responses(con):
    bad = con.execute("""
        SELECT matrix_row_id, matrix_column_id, response_text
        FROM measurement
        WHERE response_text IS NOT NULL AND (
            TRY_CAST(response_text AS DOUBLE) IS NULL
            OR NOT isfinite(TRY_CAST(response_text AS DOUBLE))
        )
        LIMIT 5
    """).fetchall()
    if bad:
        raise ValueError(f"Non-numeric log-fold change: {bad}")


def assemble_report(con):
    counts = con.execute("""
        SELECT
            COUNT(*),
            COUNT(response_text),
            COUNT(DISTINCT matrix_row_id),
            COUNT(DISTINCT matrix_column_id)
        FROM measurement
    """).fetchone()
    cells, observed, matrix_rows, matrix_columns = counts
    missing = cells - observed
    matrix_row_ids = {
        row[0] for row in con.execute(
            "SELECT DISTINCT matrix_row_id FROM measurement"
        ).fetchall()
    }
    matrix_column_ids = {
        row[0] for row in con.execute(
            "SELECT DISTINCT matrix_column_id FROM measurement"
        ).fetchall()
    }
    cell_rows = records(
        con,
        """
        SELECT row_name, ccle_name, passed_str_profiling
        FROM cell_line
        ORDER BY row_name
        """,
    )
    cell_by_id = {row["row_name"]: row for row in cell_rows}
    treatments = records(
        con,
        """
        SELECT column_name, broad_id, name, dose, screen_id, smiles
        FROM treatment
        """,
    )
    treatment_ids = {row["column_name"] for row in treatments}
    if not (matrix_row_ids & set(cell_by_id)) or not (matrix_column_ids & treatment_ids):
        raise ValueError(
            "Published matrix ids do not overlap the metadata. "
            "The join was not transposed or fuzzy-matched."
        )
    unmatched_matrix_rows = []
    for matrix_id in sorted(matrix_row_ids - set(cell_by_id)):
        # The collapsed matrix labels failed STR lines with a suffix. The
        # cell-line table keeps the unsuffixed row_name, so the published ids
        # differ and stay unmatched.
        stem = None
        passed = None
        if matrix_id.endswith(FAILED_STR_SUFFIX):
            base = matrix_id[: -len(FAILED_STR_SUFFIX)]
            if base in cell_by_id:
                stem = base
                passed = cell_by_id[base]["passed_str_profiling"]
        unmatched_matrix_rows.append({
            "matrix_row_id": matrix_id,
            "cell_line_row_name_with_same_stem": stem,
            "passed_str_profiling": passed,
            "joined": False,
        })
    groups = {
        "control_barcode": [],
        "failed_str_profile": [],
        "not_in_this_matrix": [],
    }
    for row_name in sorted(set(cell_by_id) - matrix_row_ids):
        cell = cell_by_id[row_name]
        if row_name.startswith("CONTROL_BARCODE_"):
            key = "control_barcode"
        elif cell["passed_str_profiling"] == "FALSE":
            key = "failed_str_profile"
        else:
            key = "not_in_this_matrix"
        groups[key].append({
            "row_name": row_name,
            "ccle_name": cell["ccle_name"],
            "passed_str_profiling": cell["passed_str_profiling"],
        })
    stems = {
        item["cell_line_row_name_with_same_stem"]
        for item in unmatched_matrix_rows
        if item["cell_line_row_name_with_same_stem"]
    }
    failed_without_matrix = [
        row["row_name"]
        for row in groups["failed_str_profile"]
        if row["row_name"] not in stems
    ]
    text_differences = 0
    value_differences = []
    for row in treatments:
        token = row["column_name"].split("::")[1]
        if token == row["dose"]:
            continue
        text_differences += 1
        try:
            differs = Decimal(token) != Decimal(row["dose"])
        except InvalidOperation:
            differs = True
        if differs:
            value_differences.append({
                "column_name": row["column_name"],
                "column_token": token,
                "dose": row["dose"],
                "name": row["name"],
                "broad_id": row["broad_id"],
                "screen_id": row["screen_id"],
            })
    value_differences.sort(key=lambda item: item["column_name"])
    distinct_smiles = 0
    for row in treatments:
        if not row["smiles"]:
            continue
        parts = [part.strip() for part in row["smiles"].split(",")]
        if len(set(parts)) > 1:
            distinct_smiles += 1
    screen_counts = {
        screen: count
        for screen, count in con.execute(
            "SELECT screen_id, COUNT(*) FROM treatment GROUP BY 1 ORDER BY 1"
        ).fetchall()
    }
    protocol = con.execute("""
        SELECT response_unit, control, concentration_unit, exposure_time, exposure_time_unit
        FROM assay WHERE assay_id = ?
    """, [PRISM_ASSAY_ID]).fetchone()
    liver_loaded = con.execute(
        "SELECT COUNT(*) FROM measurement WHERE assay_id = ?",
        [LIVER_ASSAY_ID],
    ).fetchone()[0]
    liver_flag = con.execute(
        "SELECT measurements_loaded FROM assay WHERE assay_id = ?",
        [LIVER_ASSAY_ID],
    ).fetchone()[0]
    files = records(
        con,
        """
        SELECT role, name, figshare_file_id, size, supplied_md5, computed_md5, verified_md5
        FROM source_file
        ORDER BY role
        """,
    )
    api_verified = con.execute("SELECT api_verified FROM build_meta").fetchone()[0]
    matched_rows = len(matrix_row_ids & set(cell_by_id))
    matched_columns = len(matrix_column_ids & treatment_ids)
    report = {
        "api_verified": api_verified,
        "files": files,
        "matrix_rows": matrix_rows,
        "matrix_columns": matrix_columns,
        "cells": cells,
        "response_observed": observed,
        "response_missing": missing,
        "matched_matrix_rows": matched_rows,
        "matched_matrix_columns": matched_columns,
        "unmatched_matrix_rows": unmatched_matrix_rows,
        "unmatched_matrix_column_ids": sorted(matrix_column_ids - treatment_ids),
        "unmatched_treatment_column_names": sorted(treatment_ids - matrix_column_ids),
        "unmatched_cell_lines": groups,
        "failed_str_profiles_without_matrix_row": failed_without_matrix,
        "dose_token_text_differences": text_differences,
        "dose_token_value_differences": value_differences,
        "smiles_fields_with_distinct_structures": distinct_smiles,
        "compound_names": con.execute("SELECT COUNT(DISTINCT name) FROM treatment").fetchone()[0],
        "broad_ids": con.execute("SELECT COUNT(DISTINCT broad_id) FROM treatment").fetchone()[0],
        "screen_counts": screen_counts,
        "response_unit": protocol[0],
        "control": protocol[1],
        "concentration_unit": protocol[2],
        "exposure_time": protocol[3],
        "exposure_time_unit": protocol[4],
        "liver_assay_id": LIVER_ASSAY_ID,
        "liver_measurements_loaded": liver_loaded != 0 or bool(liver_flag),
    }
    absent_cells = sum(len(rows) for rows in groups.values())
    treatment_count = con.execute("SELECT COUNT(*) FROM treatment").fetchone()[0]
    cell_count = con.execute("SELECT COUNT(*) FROM cell_line").fetchone()[0]
    if liver_loaded:
        raise ValueError("The liver RNA study was loaded into the PRISM measurement table")
    if observed + missing != cells:
        raise ValueError("Response coverage does not add up")
    if matched_rows + len(unmatched_matrix_rows) != matrix_rows:
        raise ValueError("Matrix row coverage does not add up")
    if matched_columns + len(report["unmatched_matrix_column_ids"]) != matrix_columns:
        raise ValueError("Matrix column coverage does not add up")
    if matched_columns + len(report["unmatched_treatment_column_names"]) != treatment_count:
        raise ValueError("Treatment coverage does not add up")
    if matched_rows + absent_cells != cell_count:
        raise ValueError("Cell-line coverage does not add up")
    if liver_flag:
        raise ValueError("The liver RNA study was loaded into the PRISM measurement table")
    return report


def write_parquet(con, staging, report):
    copies = {
        "assay": "SELECT * FROM assay ORDER BY assay_id",
        "cell_line": "SELECT * FROM cell_line ORDER BY row_name",
        "treatment": "SELECT * FROM treatment ORDER BY column_name",
        "measurement": """
            SELECT assay_id, matrix_row_id, matrix_column_id, response_text
            FROM measurement
            ORDER BY matrix_row_id, matrix_column_id
        """,
        "source_file": "SELECT * FROM source_file ORDER BY role",
        "build_meta": "SELECT * FROM build_meta",
    }
    for name, query in copies.items():
        destination = staging / f"{name}.parquet"
        con.execute(
            f"COPY ({query}) TO {sql_literal(destination)} (FORMAT PARQUET)"
        )
    unmatched_sql = """
        SELECT reason, id_kind, published_id FROM (
            SELECT
                'matrix_row_absent_from_cell_line_info' AS reason,
                'row_name' AS id_kind,
                matrix_row_id AS published_id
            FROM (SELECT DISTINCT matrix_row_id FROM measurement) AS matrix_rows
            WHERE NOT EXISTS (
                SELECT 1 FROM cell_line
                WHERE cell_line.row_name = matrix_rows.matrix_row_id
            )
            UNION ALL
            SELECT
                'matrix_column_absent_from_treatment_info',
                'column_name',
                matrix_column_id
            FROM (SELECT DISTINCT matrix_column_id FROM measurement) AS matrix_columns
            WHERE NOT EXISTS (
                SELECT 1 FROM treatment
                WHERE treatment.column_name = matrix_columns.matrix_column_id
            )
            UNION ALL
            SELECT 'cell_line_row_absent_from_matrix', 'row_name', cell_line.row_name
            FROM cell_line
            WHERE NOT EXISTS (
                SELECT 1 FROM measurement
                WHERE measurement.matrix_row_id = cell_line.row_name
            )
            UNION ALL
            SELECT
                'treatment_column_absent_from_matrix',
                'column_name',
                treatment.column_name
            FROM treatment
            WHERE NOT EXISTS (
                SELECT 1 FROM measurement
                WHERE measurement.matrix_column_id = treatment.column_name
            )
        )
        ORDER BY reason, published_id
    """
    destination = staging / "unmatched.parquet"
    con.execute(f"COPY ({unmatched_sql}) TO {sql_literal(destination)} (FORMAT PARQUET)")
    (staging / "coverage.json").write_text(
        json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def promote(staging, warehouse):
    backup = warehouse.with_name(warehouse.name + ".previous")
    if backup.exists():
        shutil.rmtree(backup)
    moved = False
    if warehouse.exists():
        warehouse.rename(backup)
        moved = True
    try:
        staging.rename(warehouse)
    except Exception:
        if moved and backup.exists() and not warehouse.exists():
            backup.rename(warehouse)
        raise
    if backup.exists():
        shutil.rmtree(backup)


def build_warehouse(paths, warehouse, sources=None, api_verified=False):
    warehouse = Path(warehouse).resolve()
    warehouse.parent.mkdir(parents=True, exist_ok=True)
    paths = {role: Path(path) for role, path in paths.items()}
    require_header(paths["cell_line"], CELL_COLUMNS)
    require_header(paths["treatment"], TREATMENT_COLUMNS)
    column_ids = matrix_column_ids(paths["logfold_change"])
    readme = paths["readme"].read_text(encoding="utf-8")
    protocol = protocol_from_readme(readme)
    staging = warehouse.parent / f".{warehouse.name}.staging"
    if staging.exists():
        shutil.rmtree(staging)
    staging.mkdir()
    promoted = False
    database = staging / "_build.duckdb"
    con = duckdb.connect(str(database))
    try:
        con.execute("PRAGMA threads=4")
        create_reference_tables(
            con, paths, sources or [], protocol, api_verified
        )
        validate_reference_tables(con)
        row_column = load_matrix(con, paths["logfold_change"], column_ids)
        unpivot(con, row_column, column_ids)
        validate_responses(con)
        con.execute("DROP TABLE wide")
        report = assemble_report(con)
        print("Writing Parquet", file=sys.stderr)
        write_parquet(con, staging, report)
        con.close()
        con = None
        for leftover in staging.glob("_build.duckdb*"):
            leftover.unlink()
        promote(staging, warehouse)
        promoted = True
        return report
    finally:
        if con is not None:
            con.close()
        if not promoted and staging.exists():
            shutil.rmtree(staging, ignore_errors=True)


def load(cache=DEFAULT_CACHE, warehouse=DEFAULT_WAREHOUSE, check_api=True):
    paths, sources, api_verified = fetch_sources(cache, check_api=check_api)
    report = build_warehouse(
        paths, warehouse, sources=sources, api_verified=api_verified
    )
    connection = connect(warehouse, persistent=True)
    connection.close()
    return report


def connect(warehouse, persistent=False):
    """Open DuckDB views over the warehouse Parquet.

    Queries use a memory database so a long-lived connection does not lock
    the optional measurements.duckdb file. Pass persistent=True to refresh
    that file for an interactive session.
    """
    warehouse = Path(warehouse).resolve()
    missing = [
        name for name in PARQUET_TABLES
        if not (warehouse / f"{name}.parquet").exists()
    ]
    if missing:
        raise FileNotFoundError(
            f"Warehouse {warehouse} is missing {missing}. Run the loader first."
        )
    target = str(warehouse / "measurements.duckdb") if persistent else ":memory:"
    con = duckdb.connect(target)
    for name in PARQUET_TABLES:
        path = warehouse / f"{name}.parquet"
        con.execute(
            f"CREATE OR REPLACE VIEW {name} AS "
            f"SELECT * FROM read_parquet({sql_literal(path)})"
        )
    return con


def like_prefix(cell):
    escaped = cell.replace("\\", "\\\\").replace("%", r"\%").replace("_", r"\_")
    return escaped + r"\_%"


def resolve_cell(con, cell):
    exact = records(
        con,
        """
        SELECT row_name, depmap_id, ccle_name
        FROM cell_line
        WHERE row_name = $cell OR depmap_id = $cell OR ccle_name = $cell
        ORDER BY row_name
        """,
        {"cell": cell},
    )
    if len(exact) > 1:
        names = ", ".join(row["row_name"] for row in exact)
        raise ValueError(f"Cell model {cell!r} matches multiple records: {names}")
    if len(exact) == 1:
        return exact[0]
    prefix = records(
        con,
        """
        SELECT row_name, depmap_id, ccle_name
        FROM cell_line
        WHERE ccle_name LIKE $pattern ESCAPE '\\'
        ORDER BY row_name
        """,
        {"pattern": like_prefix(cell)},
    )
    if len(prefix) > 1:
        names = ", ".join(row["ccle_name"] for row in prefix)
        raise ValueError(f"Cell model {cell!r} matches multiple CCLE names: {names}")
    if not prefix:
        raise ValueError(
            f"No cell model matches {cell!r}. Use a published row_name, "
            "depmap_id, ccle_name, or a unique CCLE prefix."
        )
    return prefix[0]


def compound_cell_responses(warehouse, compound, cell, connection=None):
    owns = connection is None
    con = connection if connection is not None else connect(warehouse)
    try:
        resolved = resolve_cell(con, cell)
        rows = records(
            con,
            QUERY_SQL,
            {"compound": compound, "cell_row": resolved["row_name"]},
        )
        if rows:
            return rows
        known = con.execute(
            "SELECT COUNT(*) FROM treatment WHERE name = ?",
            [compound],
        ).fetchone()[0]
        if not known:
            raise ValueError(
                f"No {PRISM_ASSAY_ID} treatment is named {compound!r}."
            )
        stem = resolved["row_name"] + FAILED_STR_SUFFIX
        found = con.execute(
            "SELECT COUNT(*) FROM measurement WHERE matrix_row_id = ?",
            [stem],
        ).fetchone()[0]
        hint = ""
        if found:
            hint = (
                f" The matrix stores this model as {stem}, and that row id "
                "is not joined to the cell-line record."
            )
        label = resolved["row_name"]
        if resolved["ccle_name"]:
            label += f" ({resolved['ccle_name']})"
        raise ValueError(
            f"No {PRISM_ASSAY_ID} measurements for {compound!r} in {label}."
            + hint
        )
    finally:
        if owns:
            con.close()


def coverage(warehouse):
    con = connect(warehouse)
    try:
        return assemble_report(con)
    finally:
        con.close()


def format_value(value):
    if value is None:
        return "null"
    return str(value)


def render(rows):
    lines = []
    preamble = [
        "assay_id", "source", "doi", "compound_name", "cell_row_name", "depmap_id",
        "ccle_name", "concentration_unit", "exposure_time", "exposure_time_unit",
        "control", "response_unit", "smiles",
    ]
    varied = set()
    for key in preamble:
        distinct = []
        for row in rows:
            if row[key] not in distinct:
                distinct.append(row[key])
        if len(distinct) == 1:
            lines.append(f"{key}\t{format_value(distinct[0])}")
        else:
            varied.add(key)
            lines.append(f"{key}\tmultiple")
    columns = [
        "concentration", "response", "screen_id", "broad_id",
        "compound_plate", "column_name",
    ]
    if "smiles" in varied:
        columns.append("smiles")
    lines.append("\t".join(columns))
    for row in rows:
        lines.append("\t".join(format_value(row[column]) for column in columns))
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    load_parser = sub.add_parser("load", help="download, verify, and build the warehouse")
    load_parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    load_parser.add_argument("--warehouse", type=Path, default=DEFAULT_WAREHOUSE)
    load_parser.add_argument(
        "--skip-api",
        action="store_true",
        help="check cached bytes against the pinned Figshare MD5 without calling the API",
    )
    query_parser = sub.add_parser("query", help="concentrations and responses")
    query_parser.add_argument("compound")
    query_parser.add_argument("cell")
    query_parser.add_argument("--warehouse", type=Path, default=DEFAULT_WAREHOUSE)
    coverage_parser = sub.add_parser("coverage", help="recompute join coverage")
    coverage_parser.add_argument("--warehouse", type=Path, default=DEFAULT_WAREHOUSE)
    args = parser.parse_args(argv)
    if args.command == "load":
        report = load(args.cache, args.warehouse, check_api=not args.skip_api)
        print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))
        return
    if args.command == "query":
        print(render(compound_cell_responses(args.warehouse, args.compound, args.cell)))
        return
    print(json.dumps(coverage(args.warehouse), indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
