"""Hosted intake checks that run before the engine sees an upload.

The engine (``qhl_studio``) remains the authority on what a valid case is. This layer adds what a shared
service needs on top: size limits, every problem reported with its file, row and field, and refusal of the
obvious forms of material the hosted workspace must not hold (raw sequences, direct identifiers, reports,
outcome columns in a candidate table).

A pattern check can find obvious mistakes. It cannot establish that a file is de-identified, and nothing here
claims that it does.
"""
import csv
import io
import json
import math
import re

from .engine import qhl_studio as qs
from .engine import T_CELL_SOURCES

MAX_ISSUES = 100
UNITS = {"tpm", "ntpm", "fpkm", "rpkm", "cpm", "counts", "normalized counts", "log2(tpm+1)", "log2 tpm",
         "z-score"}
SEQUENCE_FIELDS = {"sequence", "peptide_sequence", "mutant_peptide", "wildtype_peptide", "wt_peptide",
                   "mt_peptide", "mutant_sequence", "protein_sequence", "cdr3", "tcr", "nucleotide",
                   "dna", "rna_sequence", "epitope", "epitope_sequence", "mutation"}
IDENTITY_FIELDS = {"name", "patient_name", "first_name", "last_name", "surname", "dob", "date_of_birth",
                   "birth_date", "mrn", "medical_record", "ssn", "nhs_number", "email", "phone", "address",
                   "zip", "postcode", "initials", "age", "sex", "gender", "hospital", "physician"}
OUTCOME_FIELDS = {"responder", "response", "outcome", "result_state", "post_vaccination", "induced",
                  "induced_after", "elispot_post", "clinical_response", "survival", "recist", "pfs", "os"}
REPORT_FIELDS = {"report", "notes", "note", "comment", "comments", "pathology", "history", "diagnosis",
                 "free_text", "description", "summary"}
PEPTIDE = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]{8,}")
NUCLEOTIDE = re.compile(r"[ACGTUN]{12,}", re.I)
EMAIL = re.compile(r"[^\s@]+@[^\s@]+\.[A-Za-z]{2,}")
DATE = re.compile(r"\b(?:(?:19|20)\d\d[-/.](?:0?[1-9]|1[0-2])[-/.](?:0?[1-9]|[12]\d|3[01])"
                  r"|(?:0?[1-9]|[12]\d|3[01])[-/.](?:0?[1-9]|1[0-2])[-/.](?:19|20)\d\d)\b")
PHONE = re.compile(r"(?:\+?\d[\s().-]?){10,}")
KEYWORD = re.compile(r"(?i)\b(?:dob|mrn|ssn|patient name|medical record|date of birth|nhs number)\b")
NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9 ._()-]{0,120}\.(?:csv|json)", re.I)
PREDICTOR = re.compile(r"[A-Za-z0-9][A-Za-z0-9 ._+/-]{0,47}")
SCAN_NOTE = "This check finds obvious patterns only. It cannot establish that a file is de-identified."


class IntakeRefused(Exception):
    """The whole upload is refused. ``issues`` lists each problem with its file, row and field."""

    def __init__(self, message, issues=(), truncated=False):
        super().__init__(message)
        self.issues, self.truncated = list(issues), truncated


def allowed_fields(kind):
    """The engine's field allowlist per table, mirrored so problems can be reported per field. A test checks
    it against the engine itself."""
    fields = set(qs.COMMON)
    if kind in ("candidates", "features"):
        fields |= qs.NUMBERS | qs.EXTRA | {"pretreatment"}
    if kind in ("candidates", "tcell"):
        fields |= qs.RECOGNITION
    if kind == "candidates":
        fields |= {"mhc_allele", "peptide", *qs.CALLS.values()}
        for extra in qs.DETAILS.values():
            fields |= extra
    elif kind in qs.CALLS:
        fields |= {qs.CALLS[kind]} | qs.DETAILS[kind]
    return fields


def _why_unsupported(field):
    key = field.lower()
    if key in SEQUENCE_FIELDS or "sequence" in key:
        return "raw sequences are not accepted; use a coded target id"
    if key in IDENTITY_FIELDS:
        return "direct identifiers are not accepted"
    if key in OUTCOME_FIELDS:
        return "outcomes are attached separately, after an order is frozen"
    if key in REPORT_FIELDS:
        return "reports and free-text notes are not accepted"
    return "this field is not part of the supported format"


def scan_value(value):
    """A reason this cell must not be stored, or None."""
    text = str(value).strip()
    if not text:
        return None
    if PEPTIDE.fullmatch(text) or NUCLEOTIDE.fullmatch(text):
        return "looks like a raw sequence; use a coded id instead"
    if EMAIL.search(text):
        return "looks like an email address"
    if DATE.search(text):
        return "looks like a calendar date; use a relative time point or a code"
    if KEYWORD.search(text):
        return "names a direct identifier"
    if PHONE.fullmatch(text):
        return "looks like a phone or record number"
    return None


class _Collector:
    def __init__(self):
        self.items, self.truncated = [], False

    def add(self, file, row, field, message):
        if len(self.items) >= MAX_ISSUES:
            self.truncated = True
            return
        self.items.append({"file": file, "row": row, "field": field, "message": message})


def _unique(pairs):
    obj = {}
    for key, val in pairs:
        if key in obj:
            raise ValueError("duplicate field " + str(key))
        obj[key] = val
    return obj


def _parse(file, kind_name, out):
    """(kind, header, rows, row_numbers) for one uploaded file, or None after recording why it cannot be read."""
    name, text = file["name"], file["text"].lstrip("\ufeff")
    header, rows, numbers = {}, [], []
    if name.lower().endswith(".json"):
        try:
            obj = json.loads(text, object_pairs_hook=_unique)
        except (ValueError, RecursionError) as exc:
            reason = "has a duplicated field" if "duplicate field" in str(exc) else "is not valid JSON"
            out.add(kind_name, None, None, f"The file {reason}.")
            return None
        if isinstance(obj, list):
            obj = {"records": obj}
        if not isinstance(obj, dict) or ("records" in obj) == ("candidates" in obj):
            out.add(kind_name, None, None, "Provide one records list.")
            return None
        rows = obj.pop("records", None) if "records" in obj else obj.pop("candidates", None)
        header = obj
        if not isinstance(rows, list) or not rows or not all(isinstance(r, dict) for r in rows):
            out.add(kind_name, None, None, "The records list needs at least one object.")
            return None
        numbers = list(range(1, len(rows) + 1))
        for key in sorted(set(header) - {"patient", "specimen", "source"}):
            out.add(kind_name, None, key, "Unsupported field: " + _why_unsupported(key) + ".")
        src = header.get("source")
        if src is not None:
            if not isinstance(src, dict):
                out.add(kind_name, None, "source", "source must be an object with a citation.")
            else:
                for key in sorted(set(src) - {"citation", "method", "doi", "location", "doi_url"}):
                    out.add(kind_name, None, "source." + key, "Unsupported source field.")
                for key, value in src.items():
                    bad = scan_value(value) if isinstance(value, (str, int)) else "must be short text"
                    if bad:
                        out.add(kind_name, None, "source." + key, "This value " + bad + ".")
    else:
        try:
            reader = csv.reader(io.StringIO(text, newline=""), strict=True)
            cols = [c.strip().lower() for c in next(reader, [])]
            if not cols or "" in cols:
                out.add(kind_name, 1, None, "The first row must name every column.")
                return None
            for col in sorted({c for c in cols if cols.count(c) > 1}):
                out.add(kind_name, 1, col, "Duplicate column. Keep one column per field.")
            if len(set(cols)) != len(cols):
                return None
            for line in reader:
                if not line:
                    continue
                if len(line) != len(cols):
                    out.add(kind_name, reader.line_num, None,
                            f"This row has {len(line)} cells; the header has {len(cols)}.")
                    continue
                rows.append(dict(zip(cols, (cell.strip() for cell in line))))
                numbers.append(reader.line_num)
        except csv.Error:
            out.add(kind_name, None, None, "The file is not readable CSV.")
            return None
        if not rows and not out.items:
            out.add(kind_name, None, None, "The file has no data rows.")
            return None
    return header, rows, numbers


def _check_number(key, value):
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        return "must be a number or blank"
    if isinstance(value, bool) or not math.isfinite(number) or number < 0:
        return "must be a non-negative number or blank"
    if key == "predicted_binding_rank" and number > 100:
        return "is a percentile and cannot exceed 100"
    if key == "frac_hydrophobic" and number > 1:
        return "is a fraction and cannot exceed 1"
    if key == "number_predicting" and not number.is_integer():
        return "must be a whole number"
    return None


CALL_WORDS = {"", "unknown", "not_tested", "not tested", "na", "n/a", "yes", "true", "positive", "no", "false",
              "negative", "tested_negative"}


def check(payload, settings, synthetic_only=False):
    """Validate a Studio upload. Returns the payload to hand to the engine, with files renamed to their table
    kind so original file names are never stored. Raises IntakeRefused listing every problem found."""
    out = _Collector()
    if not isinstance(payload, dict) or not isinstance(payload.get("files"), list) or not payload["files"]:
        raise IntakeRefused("Attach a coded candidate table.")
    files = payload["files"]
    if len(files) > len(qs.KINDS):
        raise IntakeRefused("Attach one candidate table and up to four supporting tables.")
    total = 0
    for f in files:
        if not isinstance(f, dict) or not isinstance(f.get("name"), str) or not isinstance(f.get("text"), str):
            raise IntakeRefused("Each upload needs a file name and text content.")
        total += len(f["text"].encode("utf-8", "replace"))
    if total > settings.max_upload_bytes:
        raise IntakeRefused(f"The upload is larger than the {settings.max_upload_bytes // 1024} KB limit for "
                            "this workspace.")
    for key, limit in (("title", 100), ("tumour_type", 100), ("patient", 64), ("specimen", 64)):
        value = payload.get(key)
        if value in (None, ""):
            continue
        if not isinstance(value, str) or len(value) > limit or not value.isprintable():
            out.add("case details", None, key, f"Use at most {limit} printable characters.")
        elif scan_value(value):
            out.add("case details", None, key, "This value " + scan_value(value) + ".")
    for key in ("synthetic",):
        if payload.get(key) not in (None, True, False):
            out.add("case details", None, key, "Must be true or false.")
    # The page also says in words where the records came from. It is checked and then set aside: what is
    # stored is decided below from the workspace's own rules, never from this statement.
    stated = payload.get("data_origin")
    if stated not in (None, "", qs.ORIGIN_SYNTHETIC, qs.ORIGIN_RESEARCH):
        out.add("case details", None, "data_origin", "Must be synthetic or research.")
    elif stated and payload.get("synthetic") in (True, False) and (stated == qs.ORIGIN_SYNTHETIC) != payload["synthetic"]:
        out.add("case details", None, "data_origin", "This does not agree with the synthetic-data declaration.")
    unknown = sorted(set(payload) - {"files", "title", "tumour_type", "patient", "specimen", "synthetic",
                                     "study_mode", "data_origin"})
    for key in unknown:
        out.add("case details", None, key, "Unsupported field.")

    tables, seen_kinds = {}, set()
    for f in files:
        name = f["name"]
        if not NAME.fullmatch(name) or "/" in name or "\\" in name:
            raise IntakeRefused("Use a coded CSV or JSON table with a plain file name. Raw sequencing files, "
                                "scans and reports are not supported.")
        stem = name.rsplit(".", 1)[0].lower()
        kind = f.get("kind") or (stem if stem in qs.KINDS else "candidates")
        if kind not in qs.KINDS:
            raise IntakeRefused("Unsupported table kind.")
        if kind in seen_kinds:
            raise IntakeRefused(f"Use only one {kind} table. Name separate tables features, rna, display or "
                                "tcell.")
        seen_kinds.add(kind)
        label = kind + (".json" if name.lower().endswith(".json") else ".csv")
        parsed = _parse(f, label, out)
        if parsed:
            tables[kind] = (label, f, *parsed)
    if "candidates" not in seen_kinds:
        raise IntakeRefused("Attach a candidates table.")

    codes = {"patient": set(), "specimen": set()}
    for key in codes:
        if isinstance(payload.get(key), str) and payload[key].strip():
            codes[key].add(payload[key].strip())
    registry, n_candidates, any_synthetic, all_synthetic = set(), 0, False, True
    for kind in ["candidates"] + sorted(k for k in tables if k != "candidates"):
        if kind not in tables:
            continue
        label, _, header, rows, numbers = tables[kind]
        fields = allowed_fields(kind)
        if kind == "candidates":
            n_candidates = len(rows)
            if len(rows) > settings.max_targets:
                raise IntakeRefused(f"This table has {len(rows)} targets. The hosted workspace accepts at most "
                                    f"{settings.max_targets} per case.")
        for key in ("patient", "specimen"):
            if header.get(key) not in (None, ""):
                codes[key].add(str(header[key]).strip())
        seen = {}
        reported = set()
        for row, number in zip(rows, numbers):
            for field in row:
                if field not in fields and field not in reported:
                    reported.add(field)
                    out.add(label, number if label.endswith(".json") else 1, field,
                            "Unsupported field: " + _why_unsupported(field) + ".")
            cid = row.get("candidate_id", row.get("candidate"))
            cid = "" if cid is None else str(cid).strip()
            if "candidate" in row and "candidate_id" in row:
                out.add(label, number, "candidate_id", "Use a single candidate_id column.")
            if not qs.CODE.fullmatch(cid):
                out.add(label, number, "candidate_id",
                        "Use a coded id of 1 to 64 letters, digits, dots, dashes or underscores.")
            elif PEPTIDE.fullmatch(cid) or NUCLEOTIDE.fullmatch(cid):
                out.add(label, number, "candidate_id", "This id looks like a raw sequence; use a coded id.")
            elif cid in seen:
                out.add(label, number, "candidate_id", f"Duplicate id (first used on row {seen[cid]}).")
            else:
                seen[cid] = number
                if kind == "candidates":
                    registry.add(cid)
                    is_syn = cid.upper().startswith("SYNTHETIC-")
                    any_synthetic, all_synthetic = any_synthetic or is_syn, all_synthetic and is_syn
                elif cid not in registry:
                    out.add(label, number, "candidate_id", "This id is not in the candidates table.")
            for key in ("patient", "specimen"):
                value = row.get(key)
                if value in (None, ""):
                    continue
                value = str(value).strip()
                if not qs.CODE.fullmatch(value):
                    out.add(label, number, key, "Use a code of 1 to 64 letters, digits, dots, dashes or "
                                                "underscores.")
                elif codes[key] and value not in codes[key]:
                    out.add(label, number, key, "Every row and file must name the same " + key + ".")
                else:
                    codes[key].add(value)
            sources = [row]
            nested = row.get("pretreatment")
            if nested is not None:
                if not isinstance(nested, dict):
                    out.add(label, number, "pretreatment", "Must be an object of measurements.")
                else:
                    for field in sorted(set(nested) - (qs.NUMBERS | qs.EXTRA)):
                        out.add(label, number, "pretreatment." + field, "Unsupported field.")
                    sources.append(nested)
            for src in sources:
                for key in qs.NUMBERS:
                    if src.get(key) not in (None, ""):
                        bad = _check_number(key, src[key])
                        if bad:
                            out.add(label, number, key, "This value " + bad + ".")
                units = src.get("tumor_expression_units")
                if units not in (None, "") and str(units).strip().lower() not in UNITS:
                    out.add(label, number, "tumor_expression_units",
                            "Unsupported unit. Use one of: " + ", ".join(sorted(UNITS)) + ".")
                predictor = src.get("predicted_binding_predictor")
                if predictor not in (None, "") and not PREDICTOR.fullmatch(str(predictor).strip()):
                    out.add(label, number, "predicted_binding_predictor", "Use a short tool name.")
            origin = row.get("t_cell_source")
            if origin not in (None, "") and str(origin).strip() not in T_CELL_SOURCES:
                out.add(label, number, "t_cell_source", "Use one of: " + ", ".join(T_CELL_SOURCES) + ", or leave "
                                                        "the cell blank.")
            for key in set(qs.CALLS.values()) | {"tumor_recognition"}:
                if key in row and str(row[key] if row[key] is not None else "").strip().lower() not in CALL_WORDS:
                    out.add(label, number, key, "Use yes, no or leave the cell blank.")
            tag = row.get("peptide")
            if tag not in (None, "") and not re.fullmatch(r"(?i)(?:peptide|pep|tag|p)[_-]?[0-9]+", str(tag).strip()):
                out.add(label, number, "peptide", "Only a coded tag such as PEP_12 is accepted here, never a "
                                                  "sequence.")
            for field, value in row.items():
                if field in ("candidate_id", "candidate", "peptide", "pretreatment") or field not in fields:
                    continue
                if isinstance(value, (str, int, float)) and not isinstance(value, bool):
                    bad = scan_value(value)
                    if bad:
                        out.add(label, number, field, "This value " + bad + ".")
    for key in ("patient", "specimen"):
        if not codes[key] and not any(i["field"] == key for i in out.items):
            out.add("case details", None, key, f"Provide one coded {key}, in the file or in Case details.")
    declared = payload.get("synthetic") is True
    if synthetic_only and not out.items and not (declared or all_synthetic):
        raise IntakeRefused(
            "This workspace accepts synthetic data only. Mark the case as synthetic and give every target an id "
            "beginning with SYNTHETIC-, or use a workspace that has been authorised for real coded data.")
    if synthetic_only and not out.items and not all_synthetic:
        out.add("candidates", None, "candidate_id",
                "In a synthetic-only workspace every target id must begin with SYNTHETIC-.")
    # A workspace authorised for real coded records takes a researcher's own records and nothing else. An
    # example is a demonstration of the application, so it is never accepted as a contribution of research
    # data - not when its codes carry the example marker, and not when the upload declares it is one.
    examples = qs.example_codes([("patient", c) for c in sorted(codes["patient"])] +
                                [("specimen", c) for c in sorted(codes["specimen"])] +
                                [("candidate_id", c) for c in sorted(registry)])
    if not synthetic_only and not out.items and (declared or examples):
        named = ", ".join(sorted({c for _, c in examples})[:4])
        raise IntakeRefused(
            "This workspace accepts a researcher's own coded records. "
            + (f"These files carry the example codes {named}, so they are one of the Helios examples."
               if named else "This upload declares itself as synthetic example data.")
            + " An example is never accepted as a contribution of research data. Nothing was saved.")
    if out.items:
        n = len(out.items)
        raise IntakeRefused(f"The upload was not imported. {n}{'+' if out.truncated else ''} problem"
                            f"{'s' if n != 1 else ''} to fix. Nothing was saved. " + SCAN_NOTE,
                            out.items, out.truncated)
    clean = {k: payload[k] for k in ("title", "tumour_type", "patient", "specimen") if payload.get(k)}
    clean["synthetic"] = bool(declared or any_synthetic)
    # Say which it is rather than leaving the engine to work it out: the checks above have just
    # established it, and an upload that reaches the engine undeclared is recorded as unknown.
    clean["data_origin"] = qs.ORIGIN_SYNTHETIC if clean["synthetic"] else qs.ORIGIN_RESEARCH
    clean["study_mode"] = payload.get("study_mode", "blinded")
    clean["files"] = [{"name": tables[k][0], "text": tables[k][1]["text"], "kind": k} for k in tables]
    return clean, n_candidates
