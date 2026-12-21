"""Look at coded research tables before a case is made from them.

Nothing here stores or interprets a result. ``inspect`` reads up to five CSV or JSON tables, proposes which
column is which field, and lists every problem it can find with the file, the row and the field. ``mapped``
then rewrites the tables with the confirmed field names so that ``qhl_studio.ingest`` (the importer the
desktop product uses) is the only thing that ever builds a case. A file the importer would refuse is never
repaired, and a missing value is never filled in.
"""
import csv
import hashlib
import io
import json
import math
import re
from collections import OrderedDict

import qhl_studio as studio

MAX_FILES = len(studio.KINDS)
MAX_BYTES = 20_000_000
MAX_ISSUES = 60
LEAVE_OUT = ""

KIND_TITLES = OrderedDict([
    ("candidates", "Candidate registry"), ("features", "Calculated features"), ("rna", "Tumor RNA calls"),
    ("display", "Surface-display calls"), ("tcell", "T-cell assay records"),
])
CALL_TITLES = OrderedDict([("gene_expressed", "Tumor RNA"), ("displayed", "Surface display"),
                           ("peptide_ifn_gamma", "T-cell recognition"), ("tumor_recognition", "Tumor recognition")])

# What each field means, in the words shown next to the template.
FIELDS = OrderedDict([
    ("candidate_id", ("Target code", "Your own coded ID for one candidate target, such as T014. Required.")),
    ("patient", ("Case code", "One coded case ID for the whole file. Not a name or record number.")),
    ("specimen", ("Specimen code", "One coded specimen ID for the whole file.")),
    ("mhc_allele", ("HLA label", "The HLA the target is presented on, such as HLA-A*02:01.")),
    ("predicted_binding_nm", ("Predicted binding (nM)", "Predicted affinity in nM. Lower is stronger.")),
    ("predicted_binding_rank", ("Predicted binding (%Rank)", "Predicted percentile rank, 0 to 100. Lower is stronger.")),
    ("predicted_binding_predictor", ("Binding predictor", "The tool that produced the binding value.")),
    ("tumor_expression", ("Tumor expression", "Expression level of the source gene, as a number.")),
    ("tumor_expression_units", ("Expression units", "The unit of tumor_expression, such as TPM.")),
    ("measured_affinity", ("Measured affinity (nM)", "A measured binding affinity in nM, if one exists.")),
    ("binding_stability", ("Binding stability", "A stability value for the peptide-HLA complex.")),
    ("frac_hydrophobic", ("Hydrophobic fraction", "Fraction of hydrophobic residues, 0 to 1.")),
    ("agretopicity", ("Agretopicity", "Mutant-to-wild-type binding ratio.")),
    ("foreignness", ("Foreignness", "A dissimilarity-to-self score.")),
    ("number_predicting", ("Predictors agreeing", "A whole number of predictors that flag the target.")),
    ("mutation_class", ("Mutation class", "A short label such as SNV or frameshift.")),
    ("gene_expressed", ("Tumor RNA call", "yes, no or blank: was the source gene expressed in this specimen?")),
    ("displayed", ("Surface-display call", "yes, no or blank: was the peptide measured on HLA in this specimen?")),
    ("hla_class", ("HLA class", "I or II, for a surface-display record.")),
    ("assay", ("Display assay", "A short coded reference to the display assay or run.")),
    ("peptide_ifn_gamma", ("T-cell call", "yes, no or blank: did T cells respond to the peptide before vaccination?")),
    ("t_cell_source", ("T-cell source", "Where the T cells came from: tumor_infiltrating, peripheral_blood, "
                                         "lymph_node, engineered_or_expanded, healthy_donor or not_stated.")),
    ("peptide_assay", ("T-cell assay", "A short coded reference to the T-cell assay.")),
    ("tumor_recognition", ("Tumor-recognition call", "yes, no or blank: direct recognition of autologous tumor.")),
    ("tumor_recognition_source", ("Tumor-recognition reference", "The coded assay reference that documents the call. "
                                                               "Required when a call is given.")),
    ("peptide", ("Peptide tag", "A coded tag such as P07. Sequences are not accepted.")),
])

# Headers people commonly use. A match here is only a suggestion: the researcher has to confirm it.
ALIASES = {
    "candidate_id": ("target", "target_id", "target_code", "neoantigen", "neoantigen_id", "candidate_code",
                     "peptide_id", "mutation_id", "id"),
    "patient": ("patient_id", "patient_code", "case", "case_id", "case_code", "subject", "subject_id", "donor"),
    "specimen": ("specimen_id", "specimen_code", "sample", "sample_id", "sample_code", "tumor_sample",
                 "tumour_sample", "biopsy"),
    "mhc_allele": ("hla", "hla_allele", "allele", "mhc", "restriction", "hla_restriction"),
    "predicted_binding_nm": ("binding_nm", "ic50", "ic50_nm", "affinity", "affinity_nm", "binding_affinity",
                             "binding_affinity_nm", "predicted_ic50", "predicted_affinity_nm"),
    "predicted_binding_rank": ("rank", "binding_rank", "percentile_rank", "pct_rank", "percent_rank", "el_rank",
                               "ba_rank", "rank_pct", "predicted_rank"),
    "predicted_binding_predictor": ("predictor", "binding_predictor", "tool"),
    "tumor_expression": ("expression", "tpm", "rna_tpm", "gene_tpm", "tumor_tpm", "rna_expression",
                         "tumour_expression", "expression_level"),
    "tumor_expression_units": ("expression_units", "expression_unit", "units", "unit", "tumour_expression_units"),
    "measured_affinity": ("measured_affinity_nm", "measured_ic50", "measured_binding"),
    "binding_stability": ("stability", "pmhc_stability"),
    "frac_hydrophobic": ("hydrophobic_fraction", "fraction_hydrophobic", "hydrophobicity"),
    "number_predicting": ("n_predicting", "predictors", "n_predictors"),
    "mutation_class": ("mutation_type", "variant_class", "variant_type"),
    "gene_expressed": ("expressed", "rna_detected", "rna_call", "rna", "expression_call", "rna_expressed"),
    "displayed": ("presented", "display", "surface_display", "ms_detected", "immunopeptidomics", "ligand_detected",
                  "hla_ligand", "display_call"),
    "peptide_ifn_gamma": ("ifn_gamma", "ifng", "elispot", "t_cell", "tcell", "t_cell_response",
                          "t_cell_recognition", "recognized", "t_cell_call"),
    "t_cell_source": ("tcell_source", "t_cell_origin"),
    "peptide_assay": ("t_cell_assay", "tcell_assay"),
    "assay": ("display_assay", "ms_run"),
    "tumor_recognition": ("tumour_recognition", "autologous_recognition"),
    "tumor_recognition_source": ("tumour_recognition_source", "recognition_source", "recognition_reference"),
    "peptide": ("peptide_tag",),
}
_ALIAS_OF = {alias: field for field, names in ALIASES.items() for alias in names}

# File types people try to open, with the reason each is not read here.
NOT_READ = OrderedDict([
    (("fastq", "fq", "fasta", "fa", "bam", "sam", "cram", "vcf", "bcf", "maf", "gz", "bgz", "bed"),
     "raw sequencing or variant files"),
    (("dcm", "dicom", "nii", "svs", "tif", "tiff", "png", "jpg", "jpeg", "czi"), "scans and images"),
    (("xlsx", "xls", "xlsm", "ods", "numbers"), "spreadsheet workbooks (save the sheet as CSV first)"),
    (("pdf", "doc", "docx", "rtf", "txt", "hl7", "xml"), "documents and clinical records"),
    (("tsv", "tab"), "tab-separated tables (save as comma-separated CSV first)"),
    (("zip", "tar", "7z", "rar"), "archives (open the archive and choose the CSV or JSON inside)"),
])
EXPRESSION_UNITS = ("tpm", "fpkm", "rpkm", "cpm", "counts", "log2(tpm+1)", "log2 tpm", "z-score", "tpm (synthetic)")
SEQUENCE = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]{8,}")
BLANK_CALLS = ("", "unknown", "not_tested", "not tested", "na", "n/a")
YES_CALLS, NO_CALLS = ("yes", "true", "positive"), ("no", "false", "negative", "tested_negative")


def allowed_fields(kind):
    """The fields the desktop importer accepts in one kind of table."""
    fields = set(studio.COMMON)
    if kind in ("candidates", "features"):
        fields |= studio.NUMBERS | studio.EXTRA
    if kind in ("candidates", "tcell"):
        fields |= studio.RECOGNITION
    if kind == "candidates":
        fields |= {"mhc_allele", "peptide", *studio.CALLS.values()}
        for extra in studio.DETAILS.values():
            fields |= extra
    elif kind in studio.CALLS:
        fields |= {studio.CALLS[kind]} | studio.DETAILS[kind]
    return fields - {"candidate"}


def _normal(header):
    return re.sub(r"_+", "_", re.sub(r"[\s\-./()]+", "_", str(header).strip().lower())).strip("_")


def _issue(issues, message, file=None, row=None, field=None, level="error"):
    issues.append(OrderedDict([("level", level), ("file", file), ("row", row), ("field", field),
                               ("message", message)]))


def _kind_of(name, declared=None):
    if declared in studio.KINDS:
        return declared, "chosen"
    stem = name.rsplit(".", 1)[0].lower()
    if stem in studio.KINDS:
        return stem, "file name"
    for kind in studio.KINDS:
        if re.search(rf"(^|[^a-z]){kind}([^a-z]|$)", stem):
            return kind, "file name"
    return "candidates", "default"


def _table(name, text, issues):
    """Header and records of one file with the row each record came from. Never raises."""
    raw = text.lstrip("\ufeff")
    lower = name.lower()
    if lower.endswith(".json"):
        try:
            obj = json.loads(raw)
        except ValueError:
            _issue(issues, "This is not valid JSON.", name)
            return None
        head = {}
        if isinstance(obj, dict):
            lists = [k for k in ("records", "candidates") if k in obj]
            if len(lists) != 1 or not isinstance(obj[lists[0]], list):
                _issue(issues, "A JSON table needs one list named records.", name)
                return None
            head = {k: v for k, v in obj.items() if k not in lists}
            obj = obj[lists[0]]
        if not isinstance(obj, list) or any(not isinstance(r, dict) for r in obj):
            _issue(issues, "A JSON table needs a list of records.", name)
            return None
        headers = []
        for record in obj:
            for key in record:
                if key not in headers:
                    headers.append(key)
        return {"format": "json", "headers": headers, "head": head,
                "rows": [(i, dict(r)) for i, r in enumerate(obj, 1)], "unit": "record"}
    reader = csv.reader(io.StringIO(raw, newline=""))
    try:
        headers = next(reader)
    except (StopIteration, csv.Error):
        _issue(issues, "The file is empty.", name)
        return None
    headers = [h.strip() for h in headers]
    if not all(headers):
        _issue(issues, "The header row has an empty column name.", name, 1)
        return None
    if len({h.lower() for h in headers}) != len(headers):
        seen = set()
        twice = next(h for h in headers if h.lower() in seen or seen.add(h.lower()))
        _issue(issues, f"The header row lists {twice} twice. Keep one column per field.", name, 1, twice)
        return None
    rows = []
    try:
        for values in reader:
            if not any(v.strip() for v in values):
                continue
            if len(values) != len(headers):
                _issue(issues, f"This row has {len(values)} values and the header has {len(headers)} columns.",
                       name, reader.line_num)
                continue
            rows.append((reader.line_num, dict(zip(headers, (v.strip() for v in values)))))
    except csv.Error:
        _issue(issues, "The file could not be read as CSV after this row. Check the quoting.", name,
               reader.line_num)
        return None
    return {"format": "csv", "headers": headers, "head": {}, "rows": rows, "unit": "row"}


def _columns(kind, headers, chosen):
    """One entry per header: the proposed field, how sure the proposal is, and what else it could be."""
    allowed = allowed_fields(kind)
    choices = [f for f in FIELDS if f in allowed]
    out = []
    for header in headers:
        plain, normal = header.strip().lower(), _normal(header)
        if header in chosen:
            field = chosen[header]
            status = "left out" if field == LEAVE_OUT else "confirmed"
        elif plain in allowed or (plain == "candidate" and "candidate_id" in allowed):
            field, status = ("candidate_id" if plain == "candidate" else plain), "exact"
        elif normal in allowed:
            field, status = normal, "exact"
        elif _ALIAS_OF.get(normal) in allowed:
            field, status = _ALIAS_OF[normal], "suggested"
        elif plain == "pretreatment":
            field, status = "pretreatment", "exact"
        else:
            field, status = None, "unknown"
        out.append(OrderedDict([("header", header), ("field", field), ("status", status),
                                ("choices", choices)]))
    return out


def _number_problem(key, value):
    try:
        number = float(value)
    except (ValueError, TypeError, OverflowError):
        return "is not a number"
    if isinstance(value, bool) or not math.isfinite(number):
        return "is not a finite number"
    if number < 0:
        return "is negative"
    if key == "predicted_binding_rank" and number > 100:
        return "is above 100; a percentile rank runs from 0 to 100"
    if key == "frac_hydrophobic" and number > 1:
        return "is above 1; a fraction runs from 0 to 1"
    if key == "number_predicting" and not number.is_integer():
        return "is not a whole number"
    return None


def _call_of(value):
    word = "" if value is None else str(value).lower().strip()
    return None if word in BLANK_CALLS else True if word in YES_CALLS else False if word in NO_CALLS else "invalid"


def inspect(files, mapping=None, declared=None):
    """Preview an import. Returns what was recognized and every problem found; changes nothing."""
    mapping = mapping if isinstance(mapping, dict) else {}
    declared = declared if isinstance(declared, dict) else {}
    issues, tables, shown = [], OrderedDict(), []
    if not isinstance(files, list) or not files:
        _issue(issues, "Choose a candidate registry (CSV or JSON) and up to four supporting tables.")
        return _result([], issues, {}, {})
    if len(files) > MAX_FILES:
        _issue(issues, f"Open at most {MAX_FILES} files at once: one registry and up to four supporting tables.")
        return _result([], issues, {}, {})
    names = set()
    for item in files:
        name = item.get("name") if isinstance(item, dict) else None
        text = item.get("text") if isinstance(item, dict) else None
        if not isinstance(name, str) or not isinstance(text, str):
            _issue(issues, "Each file needs a name and text content.")
            continue
        name = name.replace("\\", "/").rsplit("/", 1)[-1].strip()
        ext = name.rsplit(".", 1)[-1].lower() if "." in name else ""
        entry = OrderedDict([("name", name), ("kind", None), ("kind_title", None), ("kind_source", None),
                             ("format", ext), ("rows", 0), ("columns", []),
                             ("sha256", hashlib.sha256(text.encode("utf-8")).hexdigest())])
        shown.append(entry)
        if name.lower() in names:
            _issue(issues, "Two files have this name. Give each file its own name.", name)
            continue
        names.add(name.lower())
        if ext not in ("csv", "json"):
            what = next((label for exts, label in NOT_READ.items() if ext in exts), None)
            _issue(issues, "Helios reads coded CSV or JSON tables only. "
                           + (f"This looks like one of the {what}, which are not read here."
                              if what else "This file type is not read here."), name)
            continue
        if len(text.encode("utf-8")) > MAX_BYTES:
            _issue(issues, "This file is larger than 20 MB.", name)
            continue
        if len(name) > 200 or not name.isprintable():
            _issue(issues, "Use a short, plain file name.", name)
            continue
        table = _table(name, text, issues)
        if table is None:
            continue
        kind, source = _kind_of(name, item.get("kind") or (declared.get("kinds") or {}).get(name))
        entry.update(kind=kind, kind_title=KIND_TITLES[kind], kind_source=source, format=table["format"],
                     rows=len(table["rows"]))
        if kind in tables:
            _issue(issues, f"Two files were read as the {KIND_TITLES[kind].lower()}. Name supporting tables "
                           "features, rna, display or tcell, or choose what each file is.", name)
            continue
        entry["columns"] = _columns(kind, table["headers"], mapping.get(name) or {})
        table.update(name=name, kind=kind, entry=entry)
        tables[kind] = table
    if "candidates" not in tables and not any(i["level"] == "error" for i in issues):
        _issue(issues, "No candidate registry was found. One file has to list every target; name it candidates "
                       "or choose which file it is.")
    case, where = {"patient": OrderedDict(), "specimen": OrderedDict()}, {}
    for key in ("patient", "specimen"):
        value = declared.get(key)
        if value not in (None, ""):
            case[key][str(value).strip()] = ("the import form", None)
    registry, counts, supplied = OrderedDict(), OrderedDict((k, 0) for k in CALL_TITLES), {}
    for kind in ["candidates"] + [k for k in tables if k != "candidates"]:
        if kind in tables:
            _check(tables[kind], tables, registry, case, where, counts, supplied, issues)
    for key, label in (("patient", "case"), ("specimen", "specimen")):
        if len(case[key]) > 1:
            listed = "; ".join(f"{code} ({src}{', ' + unit if unit else ''})" for code, (src, unit) in case[key].items())
            _issue(issues, f"The files name more than one {label} code: {listed}. One import is one {label}.",
                   field=key)
        elif not case[key] and "candidates" in tables and not any(i["field"] == key for i in issues):
            # Quiet when the registry already said something about this field: a file covering several
            # specimens has been explained once, and "no specimen code was found" would contradict it.
            _issue(issues, f"No {label} code was found. Add a {key} column or enter the code before opening.",
                   field=key)
    # Which codes carry the marker the shipped examples use. This never decides where the records came
    # from - the researcher declares that - but it is shown before anything opens, and an undeclared
    # import of files that carry it is refused rather than quietly treated as research.
    marked = studio.example_codes(
        [(key, code) for key in ("patient", "specimen") for code in case[key]] +
        [("candidate_id", cid) for cid in registry])
    pending = [c for t in tables.values() for c in t["entry"]["columns"] if c["status"] in ("suggested", "unknown")]
    errors = [i for i in issues if i["level"] == "error"]
    if not errors and not pending:
        # The desktop importer has the last word. Anything it refuses is shown as it words it.
        try:
            studio._prepare({"files": mapped(files, mapping, declared)["files"],
                             "patient": declared.get("patient"), "specimen": declared.get("specimen")})
        except Exception as exc:  # CaseError, or anything unexpected: never open a case on a failed check
            _issue(issues, str(exc) if exc.__class__.__name__ == "CaseError" else
                   "These files could not be checked. Nothing was opened.")
    return _result(shown, issues, case, where, registry, counts, supplied, tables, pending, marked)


def _check(table, tables, registry, case, where, counts, supplied, issues):
    name, kind, unit = table["name"], table["kind"], table["unit"]
    columns = table["entry"]["columns"]
    field_of = {c["header"]: c["field"] for c in columns if c["field"] not in (None, LEAVE_OUT)}
    taken = {}
    for header, field in field_of.items():
        if field in taken:
            _issue(issues, f"Columns {taken[field]} and {header} are both used as {field}. Keep one.", name, 1, field)
        taken[field] = header
    if "candidate_id" not in taken:
        _issue(issues, "No column holds the target code. Choose which column is candidate_id.", name, 1,
               "candidate_id")
        return
    header_of = {field: header for header, field in field_of.items()}
    for key in ("patient", "specimen"):
        value = table["head"].get(key)
        if value not in (None, ""):
            case[key].setdefault(str(value).strip(), (name, "file header"))
    # A case is one specimen. A registry covering several of them is a different shape of table, not a file
    # full of duplicate targets, and saying so once is the only useful answer: the same target legitimately
    # appears under each specimen, so the duplicate messages below would name every row and explain nothing.
    if kind == "candidates" and "specimen" in header_of:
        apart = list(dict.fromkeys(
            str(row.get(header_of["specimen"]) or "").strip() for _, row in table["rows"]))
        apart = [s for s in apart if s]
        if len(apart) > 1:
            shown_codes = ", ".join(apart[:4]) + (", …" if len(apart) > 4 else "")
            _issue(issues, f"This file reports {len(apart)} specimens ({shown_codes}). A case holds one "
                           "specimen, so open one specimen at a time; to compare specimens with each other, "
                           "use the Sample Map.", name, 1, "specimen")
            if "patient" in header_of:       # the case code is still read, so it is not asked for again
                for _, row in table["rows"]:
                    code = str(row.get(header_of["patient"]) or "").strip()
                    if code and studio.CODE.fullmatch(code):
                        case["patient"].setdefault(code, (name, None))
            return
    seen, units, scales = {}, OrderedDict(), set()
    reported = 0
    for number, row in table["rows"]:
        place = f"{unit} {number}"
        cid = row.get(header_of["candidate_id"])
        cid = "" if cid is None else str(cid).strip()
        if not cid:
            _issue(issues, "The target code is blank.", name, number, "candidate_id")
            continue
        if not studio.CODE.fullmatch(cid) or len(cid) > 64:
            _issue(issues, "The target code has to be 1 to 64 letters, digits, dots, dashes or underscores.", name,
                   number, "candidate_id")
            continue
        if cid in seen:
            _issue(issues, f"Target {cid} appears twice in this file ({unit}s {seen[cid]} and {number}). "
                           "Keep one record per target.", name, number, "candidate_id")
            continue
        seen[cid] = number
        if kind == "candidates":
            registry[cid] = number
        elif cid not in registry and "candidates" in tables:
            _issue(issues, f"Target {cid} is not in the candidate registry ({tables['candidates']['name']}).", name,
                   number, "candidate_id")
            continue
        spot = where.setdefault(cid, {})
        for key in ("patient", "specimen"):
            value = row.get(header_of.get(key, ""), "") if key in header_of else ""
            value = "" if value is None else str(value).strip()
            if value:
                if not studio.CODE.fullmatch(value):
                    _issue(issues, f"The {key} code has to be 1 to 64 letters, digits, dots, dashes or underscores.",
                           name, number, key)
                elif value not in case[key]:
                    case[key][value] = (name, place)
        for field, header in header_of.items():
            if field in ("candidate_id", "patient", "specimen", "pretreatment"):
                continue
            value = row.get(header)
            text = "" if value is None else str(value).strip()
            if text == "":
                continue
            if field in studio.NUMBERS:
                problem = _number_problem(field, value)
                if problem:
                    _issue(issues, f"The {field} value {problem}. Correct it or leave the cell blank.", name, number,
                           field)
                    continue
                if field in spot and spot[field]["file"] != name:
                    _issue(issues, f"Target {cid} has {field} in two files ({spot[field]['file']} {unit} "
                                   f"{spot[field]['row']} and here). Supply each value once.", name, number, field)
                    continue
                if field in ("predicted_binding_nm", "predicted_binding_rank"):
                    scales.add(field)
                reported += kind == "features"
            elif field in CALL_TITLES:
                call = _call_of(value)
                if call == "invalid":
                    _issue(issues, f"The {field} cell has to be yes, no or blank.", name, number, field)
                    continue
                if call is None:
                    continue
                if field in spot and spot[field]["file"] != name:
                    _issue(issues, f"Target {cid} has a {CALL_TITLES[field]} call in two files "
                                   f"({spot[field]['file']} {unit} {spot[field]['row']} and here). Report it once.",
                           name, number, field)
                    continue
                counts[field] += 1
                supplied.setdefault(field, name)
                reported += 1
                if field == "tumor_recognition":
                    ref = str(row.get(header_of.get("tumor_recognition_source", ""), "") or "").strip()
                    if not ref or not re.search("[A-Za-z]", ref):
                        _issue(issues, "A tumor-recognition call needs its assay reference in "
                                       "tumor_recognition_source. Add the reference or leave the call blank.", name,
                               number, "tumor_recognition_source")
            elif field == "peptide":
                if SEQUENCE.search(text.upper()) or not re.fullmatch(r"(?i)(?:peptide|pep|tag|p)[_-]?[0-9]+", text):
                    _issue(issues, "The peptide column accepts a coded tag such as P07. Sequences are not read. "
                                   "Remove the column or use tags.", name, number, field)
                    continue
            elif field == "t_cell_source":
                import helios_display_recognition as dr
                if text not in dr.T_CELL_SOURCES:
                    _issue(issues, "t_cell_source has to be one of " + ", ".join(dr.T_CELL_SOURCES) + ", or blank.",
                           name, number, field)
                    continue
            elif field == "tumor_expression_units":
                units.setdefault(text, number)
            elif len(text) > 120 or not text.isprintable():
                _issue(issues, f"The {field} value has to be a short single-line text.", name, number, field)
                continue
            spot[field] = {"file": name, "row": number, "column": header, "unit": unit}
        spot.setdefault("candidate_id", {"file": name, "row": number, "column": header_of["candidate_id"],
                                        "unit": unit})
    if not table["rows"]:
        _issue(issues, "The file has a header and no records.", name)
    elif kind != "candidates" and not reported and not any(i["file"] == name for i in issues):
        _issue(issues, "This table reports no values. Leave empty tables out.", name)
    if len(units) > 1:
        _issue(issues, "Rows use different expression units (" + ", ".join(units) + "). Values are shown as "
                       "written and are never converted.", name, list(units.values())[1],
               "tumor_expression_units", "warning")
    for label, number in units.items():
        if label.lower() not in EXPRESSION_UNITS:
            _issue(issues, f"The expression unit {label} is not one Helios recognizes. It is shown as written.",
                   name, number, "tumor_expression_units", "warning")
    if "tumor_expression" in header_of and "tumor_expression_units" not in header_of and any(
            str(r.get(header_of["tumor_expression"]) or "").strip() for _, r in table["rows"]):
        _issue(issues, "Expression values have no unit column. Add tumor_expression_units to state the unit.",
               name, 1, "tumor_expression_units", "warning")


def _result(shown, issues, case, where, registry=(), counts=None, supplied=None, tables=None, pending=(),
            marked=()):
    errors = [i for i in issues if i["level"] == "error"]
    targets = len(registry)
    gaps = []
    if tables and "candidates" in tables and not errors:
        for field, title in CALL_TITLES.items():
            n = (counts or {}).get(field, 0)
            if not n:
                gaps.append(f"No {title} calls were supplied. {title} stays unknown for every target.")
            elif n < targets:
                gaps.append(f"{title}: reported for {n} of {targets} targets. The others stay unknown.")
        with_binding = sum(1 for spot in where.values()
                           if "predicted_binding_nm" in spot or "predicted_binding_rank" in spot)
        if not with_binding:
            gaps.append("No predicted binding was supplied, so targets keep the order of your file.")
        elif with_binding < targets:
            gaps.append(f"Predicted binding: supplied for {with_binding} of {targets} targets.")
        if not any("mhc_allele" in spot for spot in where.values()):
            gaps.append("No HLA labels were supplied. Specimens cannot be linked in the Sample Map without them.")
    return OrderedDict([
        ("ok", not errors and not pending),
        ("needs_confirmation", bool(pending) and not errors),
        ("files", [OrderedDict((k, v) for k, v in f.items()) for f in shown]),
        ("case", OrderedDict((k, list(v)) for k, v in case.items()) if case else {}),
        ("targets", targets),
        ("counts", OrderedDict((CALL_TITLES[k], v) for k, v in (counts or {}).items())),
        ("gaps", gaps),
        ("issues", issues[:MAX_ISSUES]),
        ("more_issues", max(0, len(issues) - MAX_ISSUES)),
        ("errors", len(errors)),
        ("warnings", len(issues) - len(errors)),
        ("example_codes", [OrderedDict([("field", field), ("code", code)]) for field, code in marked]),
        ("where", where),
    ])


def mapped(files, mapping=None, declared=None):
    """The same tables under the confirmed field names, ready for the desktop importer. Columns the researcher
    left out are dropped; no value is altered. Raises ValueError when a column is still undecided."""
    mapping = mapping if isinstance(mapping, dict) else {}
    declared = declared if isinstance(declared, dict) else {}
    out, record = [], []
    for item in files:
        name = item["name"].replace("\\", "/").rsplit("/", 1)[-1].strip()
        issues = []
        table = _table(name, item["text"], issues)
        if table is None or issues:
            raise ValueError("A file could not be read.")
        kind, _ = _kind_of(name, item.get("kind") or (declared.get("kinds") or {}).get(name))
        columns = _columns(kind, table["headers"], mapping.get(name) or {})
        if any(c["status"] in ("suggested", "unknown") for c in columns):
            raise ValueError("Confirm what each column is before opening the files.")
        keep = OrderedDict((c["header"], c["field"]) for c in columns if c["field"] not in (None, LEAVE_OUT))
        record.append(OrderedDict([
            ("name", name), ("kind", kind), ("sha256", hashlib.sha256(item["text"].encode("utf-8")).hexdigest()),
            ("rows", len(table["rows"])),
            ("columns", [OrderedDict([("header", c["header"]), ("field", c["field"] or None),
                                      ("status", c["status"])]) for c in columns])]))
        if table["format"] == "json":
            body = dict(table["head"])
            body["records"] = [{keep[k]: v for k, v in row.items() if k in keep} for _, row in table["rows"]]
            text = json.dumps(body)
        else:
            buffer = io.StringIO()
            writer = csv.writer(buffer, lineterminator="\n")
            writer.writerow(list(keep.values()))
            for _, row in table["rows"]:
                writer.writerow([row[h] for h in keep])
            text = buffer.getvalue()
        out.append({"name": name, "text": text, "kind": kind})
    return {"files": out, "record": record}


# ---------------------------------------------------------------------------------------------------
# Templates
# ---------------------------------------------------------------------------------------------------
TEMPLATE_COLUMNS = ("candidate_id", "patient", "specimen", "mhc_allele", "predicted_binding_nm",
                    "predicted_binding_rank", "tumor_expression", "tumor_expression_units", "gene_expressed",
                    "displayed", "peptide_ifn_gamma", "t_cell_source")
# An annotated example. Every value is invented; the codes follow no real scheme.
EXAMPLE_ROWS = (
    ("T001", "CASE-A", "SP-1", "HLA-A*02:01", "38", "", "41.5", "TPM", "yes", "yes", "yes", "tumor_infiltrating"),
    ("T002", "CASE-A", "SP-1", "HLA-A*02:01", "120", "", "12.0", "TPM", "yes", "no", "no", "tumor_infiltrating"),
    ("T003", "CASE-A", "SP-1", "HLA-B*07:02", "460", "", "3.2", "TPM", "yes", "", "", ""),
    ("T004", "CASE-A", "SP-1", "HLA-B*07:02", "", "", "", "", "no", "", "", ""),
)
EXAMPLE_NOTES = (
    "T001: every measurement reported for this specimen.",
    "T002: display and T-cell recognition were tested and negative. A reported no is different from a blank.",
    "T003: display and T cells were not tested. Blank cells stay unknown; they are never read as negative.",
    "T004: listed in the registry with no binding value. It is kept and shown as missing binding.",
)


def templates():
    blank = ",".join(TEMPLATE_COLUMNS) + "\r\n"
    example = blank + "".join(",".join(row) + "\r\n" for row in EXAMPLE_ROWS)
    return OrderedDict([
        ("blank", OrderedDict([("filename", "candidates.csv"), ("text", blank)])),
        ("example", OrderedDict([("filename", "candidates-example.csv"), ("text", example),
                                 ("notes", list(EXAMPLE_NOTES))])),
        ("fields", [OrderedDict([("field", f), ("title", FIELDS[f][0]), ("meaning", FIELDS[f][1]),
                                 ("required", f == "candidate_id"),
                                 ("tables", [KIND_TITLES[k] for k in KIND_TITLES if f in allowed_fields(k)])])
                    for f in FIELDS]),
        ("tables", [OrderedDict([("kind", k), ("title", t), ("file", f"{k}.csv"),
                                 ("columns", [f for f in FIELDS if f in allowed_fields(k)])])
                    for k, t in KIND_TITLES.items()]),
        ("supported", "Coded CSV or JSON tables: one candidate registry per case and specimen, with optional "
                      "tables of calculated features, tumor RNA calls, surface-display calls and T-cell assay "
                      "records. Up to five files and 20 MB each."),
        ("not_supported", "Raw sequencing files, scans, spreadsheets that are not saved as CSV, clinical "
                          "records, names, record numbers and free-text notes are not read."),
    ])
