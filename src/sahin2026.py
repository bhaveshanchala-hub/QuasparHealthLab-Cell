"""Reproducible importer for the Sahin et al., Nature 2026 post-vaccination T-cell response table.

Source: Sahin et al., Nature 2026, DOI 10.1038/s41586-025-10004-2, Supplementary Data 1, sheet
"n=251 targets" (workbook SHA-256 87af2b42deb0d3728d988ad87273744dcbaee2e82dfa10ebf492abeb4eea15d2).

Real layout (confirmed against the workbook): one row per vaccinated target (patient x gene x amino-acid
substitution). The EX VIVO response category is a column ("Ex-vivo response": "de novo response" /
"amplified response" / "no response"). The POST-IVS readouts are SEPARATE columns (CD4 / CD8 / best) and are
never folded into the ex vivo call. Patient id is "Patient ID in paper"; HLA restriction and the minimal
epitope are present only for some CD8 responses.

This module turns that sheet into a Helios vaccine CASE a researcher can open at /vaccine-cases: one coded
candidate list plus a paired pre/post record set whose induced_call carries the AUTHORS' ex vivo category
with the source and the exact PHYSICAL worksheet row, so each candidate's result traces back to the
publication. It NEVER invents the data: the licensed workbook is not bundled and not reachable from CI; the
import runs only against a LOCAL copy the researcher places at the documented path below (git-ignored), and it
REFUSES to emit a case unless the ex vivo totals reconcile to the published figures (14 patients, 251 targets,
41 de novo, 2 amplified, 208 no response). A clearly-SYNTHETIC fixture with those totals exercises the whole
pipeline in CI with no licensed data.

CPU-only, stdlib. Run:
    python src/sahin2026.py reconcile                               # against the documented local workbook
    python src/sahin2026.py reconcile --patient P5                  # per-patient counts
    python src/sahin2026.py import --authentic --work-dir <wd>      # build + open the authentic P5 case
    python src/sahin2026.py fixture  --work-dir <wd>                # SYNTHETIC demonstration case
    python src/sahin2026.py data-request
"""
import argparse
import csv
import hashlib
import json
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from collections import OrderedDict, Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

SOURCE = OrderedDict([
    ("citation", "Sahin et al., Nature 2026"),
    ("doi", "10.1038/s41586-025-10004-2"),
    ("location", "Supplementary Data 1, sheet 'n=251 targets'"),
])
SHEET_NAME = "n=251 targets"

# The documented, NON developer-specific place to put the licensed workbook (relative to the repo root,
# git-ignored). A researcher drops the file here and the app / CLI finds it with no path to memorise.
CANONICAL_XLSX = ROOT / ".data-cache" / "vaccine-induced-1" / "sahin2026-suppl-data-1.xlsx"
EXPECTED_SHA256 = "87af2b42deb0d3728d988ad87273744dcbaee2e82dfa10ebf492abeb4eea15d2"

# The published ex vivo reconciliation the import must reproduce before a case is emitted.
EXPECTED = OrderedDict([
    ("patients", 14), ("targets", 251),
    ("ex_vivo", OrderedDict([("newly_detected", 41), ("amplified", 2), ("no_response", 208)])),
])
# The openable authentic example and its published per-patient figures (used to verify the opened case).
AUTHENTIC_KEY = "sahin2026-P5"
AUTHENTIC_PATIENT = "P5"
EXPECTED_PATIENT = OrderedDict([
    ("P5", OrderedDict([("targets", 20), ("newly_detected", 2), ("amplified", 1), ("no_response", 17)])),
])

# Real worksheet headers -> logical fields. Override with a --colmap JSON if a future revision renames them.
DEFAULT_COLMAP = OrderedDict([
    ("patient", "Patient ID in paper"),
    ("gene", "gene"),
    ("substitution", "substitution"),
    ("ex_vivo", "Ex-vivo response"),
    ("cell_type", "Type of Cells"),
    ("spot_count", "Mean Spot Count"),
    ("hla", "HLA-restriction for CD8 responses"),
    ("peptide", "Minimal epitope"),
    ("post_ivs_cd4", "Post-IVS\nCD4 response"),
    ("post_ivs_cd8", "Post-IVS\nCD8 response"),
    ("post_ivs_best", "Post-IVS \nbest response"),
])
REQUIRED_LOGICAL = ("patient", "gene", "substitution", "ex_vivo")
POST_IVS_LOGICAL = ("post_ivs_cd4", "post_ivs_cd8", "post_ivs_best")

# Author wording -> our ex vivo induced_call category (newly detected / amplified / no response stay distinct).
CATEGORY_MAP = {
    "de novo response": "newly_detected", "de novo": "newly_detected", "de-novo response": "newly_detected",
    "newly detected": "newly_detected", "newly-detected": "newly_detected", "new": "newly_detected",
    "amplified response": "amplified", "amplified": "amplified", "boosted": "amplified",
    "increased": "amplified", "pre-existing amplified": "amplified",
    "no response": "no_response", "no-response": "no_response", "none": "no_response",
    "not detected": "no_response", "negative": "no_response", "no": "no_response",
}
# Post-IVS cell-level values that mean "nothing measured / no response" (kept separate from the ex vivo call).
_POST_IVS_NULL = {"", "n.e.", "n.a.", "n.d.", "nan", "none", "no response", "no-response", "not evaluated"}


class ImportError_(ValueError):
    pass


class WorkbookUnavailable(Exception):
    """Raised when the authentic workbook is not present/verified. Carries the on-screen 'pending' payload."""
    def __init__(self, payload):
        super().__init__(payload.get("reason", "workbook unavailable"))
        self.payload = payload


# --------------------------------------------------------------------------- reading
def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _read_named_xlsx(path, sheet_name):
    """Dependency-free reader for ONE named worksheet of an xlsx. Returns header-keyed row dicts, each carrying
    its PHYSICAL worksheet row number under '_source_row' (header = row 1). Resolves the sheet by its display
    name via xl/workbook.xml + its rels, so sheet ORDER does not matter."""
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    rns = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
    with zipfile.ZipFile(path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(f"{ns}si"):
                shared.append("".join(t.text or "" for t in si.iter(f"{ns}t")))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {r.get("Id"): r.get("Target") for r in rels}
        target, names = None, []
        for s in wb.find(f"{ns}sheets"):
            names.append(s.get("name"))
            if s.get("name") == sheet_name:
                tgt = rid_to_target.get(s.get(f"{rns}id"), "")
                target = "xl/" + tgt.lstrip("/") if not tgt.startswith("xl/") else tgt
        if target is None:
            raise ImportError_(f"sheet {sheet_name!r} not found; sheets present: {names}")
        ws = ET.fromstring(z.read(target))

        def cell_value(c):
            t = c.get("t")
            if t == "inlineStr":
                istr = c.find(f"{ns}is")
                return "".join(tt.text or "" for tt in istr.iter(f"{ns}t")) if istr is not None else ""
            v = c.find(f"{ns}v")
            if v is None:
                return ""
            return shared[int(v.text)] if t == "s" else (v.text or "")

        def col_num(ref):
            letters = re.match(r"([A-Z]+)", ref or "A").group(1)
            n = 0
            for ch in letters:
                n = n * 26 + (ord(ch) - 64)
            return n - 1

        grid = []  # (physical_row, [cells])
        for r in ws.iter(f"{ns}row"):
            ri = int(r.get("r"))
            cells, maxc = {}, -1
            for c in r.findall(f"{ns}c"):
                ci = col_num(c.get("r"))
                cells[ci] = cell_value(c)
                maxc = max(maxc, ci)
            grid.append((ri, [cells.get(i, "") for i in range(maxc + 1)]))
    if not grid:
        return []
    header = [h.strip() for h in grid[0][1]]
    out = []
    for ri, row in grid[1:]:
        if not any(str(x).strip() for x in row):
            continue
        d = {header[i]: (row[i] if i < len(row) else "") for i in range(len(header))}
        d["_source_row"] = ri                       # the TRUE worksheet row, robust to any skipped blanks
        out.append(d)
    return out


def _read_delimited(path):
    with open(path, newline="", encoding="utf-8") as f:
        sample = f.read(4096)
        f.seek(0)
        delim = "\t" if "\t" in sample.splitlines()[0] else ","
        rows = list(csv.DictReader(f, delimiter=delim))
    for i, r in enumerate(rows, start=2):           # row 1 is the header
        r["_source_row"] = i
    return rows


def read_rows(path, sheet_name=SHEET_NAME):
    path = Path(path)
    sha = _sha256_file(path)
    ext = path.suffix.lower()
    if ext in (".xlsx", ".xlsm"):
        rows, ftype = _read_named_xlsx(path, sheet_name), "xlsx"
    elif ext in (".tsv", ".csv", ".txt"):
        rows, ftype = _read_delimited(path), "tsv/csv"
    else:
        raise ImportError_(f"unsupported file type {ext!r}; use .xlsx, .tsv or .csv")
    return rows, sha, ftype


# --------------------------------------------------------------------------- classify + reconcile
def _norm(s):
    return re.sub(r"\s+", " ", str(s or "").strip().lower())


def _category(val):
    return CATEGORY_MAP.get(_norm(val))


def _post_ivs_real(val):
    """A post-IVS cell value that reports an actual measured response (not blank / not-evaluated)."""
    return _norm(val) not in _POST_IVS_NULL


def _get(row, colmap, logical):
    col = colmap[logical]
    if col is None:
        raise ImportError_(f"no column mapped for required field {logical!r}")
    if col not in row:
        raise ImportError_(f"required column {col!r} (for {logical!r}) is missing; headers present: "
                           f"{sorted(k for k in row if not k.startswith('_'))}")
    return row[col]


def _opt(row, colmap, logical):
    col = colmap.get(logical)
    if not col or col not in row:
        return ""
    return row[col]


def _target_id(row, colmap):
    gene = str(_get(row, colmap, "gene")).strip()
    sub = str(_get(row, colmap, "substitution")).strip()
    return f"{gene} {sub}".strip()


def _candidate_id(patient, gene, sub):
    slug = re.sub(r"[^A-Za-z0-9]+", "-", f"{gene}-{sub}").strip("-")
    return f"SAHIN2026-{patient}-{slug}"


def _is_target_row(row, colmap):
    """A real target row has a patient id and a mappable ex vivo category."""
    pat = str(_get(row, colmap, "patient")).strip()
    cat = _category(_get(row, colmap, "ex_vivo"))
    return bool(pat) and cat is not None


def reconcile(rows, colmap=DEFAULT_COLMAP, patient=None):
    """Reconcile the ex vivo totals against the published figures (optionally for one patient). Post-IVS
    readouts are counted SEPARATELY and never added to the 251 ex vivo targets."""
    for logical in REQUIRED_LOGICAL:
        if colmap.get(logical) is None:
            raise ImportError_(f"no column mapped for required field {logical!r}")
    all_patients, ex_patients = set(), set()
    ex_counts, post_ivs_rows, uncategorized, blank = Counter(), 0, [], 0
    for r in rows:
        pat = str(_get(r, colmap, "patient")).strip()
        ev = str(_get(r, colmap, "ex_vivo")).strip()
        if not pat and not ev:
            blank += 1
            continue
        if patient is not None and pat != patient:
            continue
        all_patients.add(pat)
        cat = _category(ev)
        if cat is None:
            uncategorized.append(r.get("_source_row"))
            continue
        ex_patients.add(pat)
        ex_counts[cat] += 1
        if any(_post_ivs_real(_opt(r, colmap, c)) for c in POST_IVS_LOGICAL):
            post_ivs_rows += 1
    ex = OrderedDict([(k, ex_counts.get(k, 0)) for k in ("newly_detected", "amplified", "no_response")])
    report = OrderedDict([
        ("scope", patient or "all patients"),
        ("ex_vivo_patients", len(ex_patients)),
        ("ex_vivo_targets", sum(ex.values())),
        ("ex_vivo", ex),
        ("post_ivs_readout_rows", post_ivs_rows),      # separate assay; informational, not part of the 251
        ("all_rows_patients", len(all_patients)),
        ("uncategorized_rows", uncategorized),
        ("blank_rows", blank),
    ])
    exp = EXPECTED_PATIENT.get(patient) if patient is not None else None
    disc = []
    if patient is None:
        if report["ex_vivo_patients"] != EXPECTED["patients"]:
            disc.append(f"ex_vivo patients {report['ex_vivo_patients']} != {EXPECTED['patients']}")
        if report["ex_vivo_targets"] != EXPECTED["targets"]:
            disc.append(f"ex_vivo targets {report['ex_vivo_targets']} != {EXPECTED['targets']}")
        for k, v in EXPECTED["ex_vivo"].items():
            if ex[k] != v:
                disc.append(f"ex_vivo.{k} {ex[k]} != {v}")
        report["expected"] = EXPECTED
    elif exp is not None:
        if report["ex_vivo_targets"] != exp["targets"]:
            disc.append(f"{patient} targets {report['ex_vivo_targets']} != {exp['targets']}")
        for k in ("newly_detected", "amplified", "no_response"):
            if ex[k] != exp[k]:
                disc.append(f"{patient}.{k} {ex[k]} != {exp[k]}")
        report["expected"] = exp
    report["discrepancies"] = disc
    report["matches_expected"] = not disc
    return report


# --------------------------------------------------------------------------- build an openable case
def build_case_inputs(rows, colmap=DEFAULT_COLMAP, patient=None):
    """Build (candidates, prepost) for ONE patient (busiest if not named). Each ex vivo prepost record carries
    the authors' category as induced_call with the source and the exact PHYSICAL worksheet row. Post-IVS
    readouts are kept in a SEPARATE list and never folded into the ex vivo induced call."""
    byp = OrderedDict()
    for r in rows:
        if not _is_target_row(r, colmap):
            continue
        byp.setdefault(str(_get(r, colmap, "patient")).strip(), []).append(r)
    if patient is None:
        patient = max(byp, key=lambda p: len(byp[p]))
    pr = byp.get(patient, [])
    candidates, prepost, post_ivs = [], [], []
    for r in pr:
        gene = str(_get(r, colmap, "gene")).strip()
        sub = str(_get(r, colmap, "substitution")).strip()
        tid = _target_id(r, colmap)
        cid = _candidate_id(patient, gene, sub)
        cat = _category(_get(r, colmap, "ex_vivo"))
        hla = str(_opt(r, colmap, "hla")).strip()
        pep = str(_opt(r, colmap, "peptide")).strip()
        cell = str(_opt(r, colmap, "cell_type")).strip()
        cand = OrderedDict([("candidate_id", cid), ("patient", patient), ("target", tid),
                            ("gene", gene), ("substitution", sub)])
        if hla:
            cand["mhc_allele"] = hla
        if pep:
            cand["peptide"] = pep
        if cell:
            cand["cell_type"] = cell
        candidates.append(cand)
        src = OrderedDict(SOURCE)
        src["source_row"] = r.get("_source_row")
        meas = OrderedDict()
        spot = str(_opt(r, colmap, "spot_count")).strip()
        if spot:
            meas["mean_spot_count"] = spot
        if cell:
            meas["cell_type"] = cell
        prepost.append(OrderedDict([
            ("candidate_id", cid), ("patient", patient),
            ("assay", "ex vivo IFN-γ ELISpot T-cell response (Sahin 2026)"),
            ("induced_call", cat), ("measurements", meas), ("source", src)]))
        # post-IVS readouts: a SEPARATE assay, kept out of the ex vivo induced call
        pivs = OrderedDict([(k, str(_opt(r, colmap, f"post_ivs_{k}")).strip())
                            for k in ("cd4", "cd8", "best")])
        if any(_post_ivs_real(v) for v in pivs.values()):
            post_ivs.append(OrderedDict([("candidate_id", cid), ("patient", patient),
                                         ("assay_kind", "post_ivs"), ("responses", pivs),
                                         ("source", dict(src))]))
    cand_obj = OrderedDict([("patient", patient), ("source", OrderedDict(SOURCE)), ("records", candidates)])
    prepost_obj = OrderedDict([("patient", patient), ("source", OrderedDict(SOURCE)),
                               ("assay_note", "ex vivo (direct) T-cell responses only; post-IVS kept separate"),
                               ("records", prepost), ("post_ivs_records", post_ivs)])
    return patient, cand_obj, prepost_obj


# --------------------------------------------------------------------------- emit / open a case
def _emit_case(rows, sha, ftype, work_dir, synthetic, patient=None, title=None):
    import vaccine_case as vcase
    report = reconcile(rows)
    if not report["matches_expected"]:
        return None, report
    pat, cand_obj, prepost_obj = build_case_inputs(rows, patient=patient)
    store = vcase.VaccineCaseStore(Path(work_dir) / "vaccine-cases")
    if synthetic:
        title = title or "SYNTHETIC Sahin-2026-shaped case"
        case_id = f"SYNTHETIC-{vcase._slug(pat)}"
        if not (store._case_dir(case_id) / "meta.json").exists():
            store.create(title=title, patient=pat, tumour_type="breast cancer (vaccinated)",
                         specimen=f"{pat} PBMC", specimen_type="PBMC", synthetic=True,
                         source=OrderedDict(SOURCE))
        case = store.open(case_id)
    else:
        case = store.open_authentic_sahin(pat, source=OrderedDict(SOURCE),
                                          title=title or f"Sahin et al., Nature 2026 — patient {pat}")
    case.import_json("candidates", cand_obj)
    case.import_json("prepost", prepost_obj)
    return case, report


def workbook_status(path=CANONICAL_XLSX):
    """Is the licensed workbook present at the documented path, and does its SHA-256 match the pinned value?"""
    p = Path(path)
    if not p.exists():
        return OrderedDict([("present", False), ("verified", False), ("sha256", None)])
    sha = _sha256_file(p)
    return OrderedDict([("present", True), ("verified", sha == EXPECTED_SHA256), ("sha256", sha)])


def authentic_descriptor():
    st = workbook_status()
    return OrderedDict([
        ("key", AUTHENTIC_KEY), ("patient", AUTHENTIC_PATIENT),
        ("label", "Sahin et al., Nature 2026 — breast-cancer vaccine, patient P5 (post-vaccination)"),
        ("cancer_type", "breast cancer (vaccinated)"),
        ("source", OrderedDict(SOURCE)),
        ("workbook_path", str(CANONICAL_XLSX.relative_to(ROOT))),
        ("expected_sha256", EXPECTED_SHA256),
        ("workbook_present", st["present"]), ("workbook_verified", st["verified"]),
    ])


def pending_payload():
    return OrderedDict([
        ("available", False),
        ("key", AUTHENTIC_KEY), ("patient", AUTHENTIC_PATIENT),
        ("on_screen", "authentic published case pending — licensed workbook not present"),
        ("reason", "The authentic Sahin et al., 2026 example needs the licensed Supplementary Data 1 "
                   "workbook, which is not bundled and not reachable from this environment."),
        ("steps", [
            f"Download Supplementary Data 1 from the publisher (DOI {SOURCE['doi']}).",
            f"Save it (sheet '{SHEET_NAME}') at this exact repo path: {CANONICAL_XLSX.relative_to(ROOT)} "
            "(this folder is git-ignored; nothing is committed).",
            f"Its SHA-256 must be {EXPECTED_SHA256}.",
            "Reopen the authentic example on /vaccine-cases (or run: python src/sahin2026.py import "
            "--authentic --work-dir <wd>).",
        ]),
        ("data_request", missing_data_request()),
        ("source", OrderedDict(SOURCE)),
    ])


def open_authentic(store, patient=AUTHENTIC_PATIENT, work_dir=None):
    """Open (or re-open) the authentic Sahin example through the store. Verifies the workbook at the documented
    path; raises WorkbookUnavailable (with the on-screen pending payload) if it is absent or its hash differs."""
    import vaccine_case as vcase
    st = workbook_status()
    if not st["verified"]:
        payload = pending_payload()
        payload["workbook_present"] = st["present"]
        payload["found_sha256"] = st["sha256"]
        raise WorkbookUnavailable(payload)
    rows, sha, ftype = read_rows(CANONICAL_XLSX)
    report = reconcile(rows)
    if not report["matches_expected"]:
        raise ImportError_(f"workbook present but ex vivo totals do not reconcile: {report['discrepancies']}")
    wd = Path(work_dir) if work_dir is not None else Path(store.root).parent
    case, _ = _emit_case(rows, sha, ftype, wd, synthetic=False, patient=patient)
    return case, report


# --------------------------------------------------------------------------- CLI
def _load_colmap(path):
    if not path:
        return DEFAULT_COLMAP
    cm = json.loads(Path(path).read_text())
    return OrderedDict([(k, cm.get(k, DEFAULT_COLMAP.get(k))) for k in DEFAULT_COLMAP])


def _guard_local(path):
    rp = str(Path(path).resolve())
    return rp.startswith(str((ROOT / ".data-cache").resolve())) or ".data-cache" in str(path)


def cmd_reconcile(args):
    if not args.fixture and not _guard_local(args.xlsx):
        print("refusing: the licensed supplement must live under .data-cache/ (git-ignored).")
        return 2
    if args.fixture:
        rows, sha, ftype = _fixture_rows(), "SYNTHETIC-FIXTURE", "synthetic"
    else:
        if not Path(args.xlsx).exists():
            print(f"not found: {args.xlsx}\n{missing_data_request()}")
            return 2
        rows, sha, ftype = read_rows(args.xlsx)
    report = reconcile(rows, _load_colmap(args.colmap), patient=args.patient)
    out = OrderedDict([("source", SOURCE), ("file_type", ftype), ("workbook_sha256", sha), ("report", report)])
    print(json.dumps(out, indent=1, default=str))
    return 0 if report["matches_expected"] else 3


def cmd_import(args):
    import vaccine_case as vcase
    if args.authentic:
        store = vcase.VaccineCaseStore(Path(args.work_dir) / "vaccine-cases")
        try:
            case, report = open_authentic(store, patient=args.patient or AUTHENTIC_PATIENT,
                                          work_dir=args.work_dir)
        except WorkbookUnavailable as exc:
            print(json.dumps(exc.payload, indent=1, default=str))
            return 2
        print(json.dumps(OrderedDict([
            ("imported_case", case.case_id), ("patient", case.meta["patient"]),
            ("workbook_sha256", EXPECTED_SHA256), ("reconciliation", report),
            ("open", f"python src/vaccine_case.py --work-dir {args.work_dir} open {case.case_id} --what view"),
        ]), indent=1, default=str))
        return 0
    if not _guard_local(args.xlsx):
        print("refusing: the licensed supplement must live under .data-cache/ (git-ignored).")
        return 2
    if not Path(args.xlsx).exists():
        print(f"not found: {args.xlsx}\n{missing_data_request()}")
        return 2
    rows, sha, ftype = read_rows(args.xlsx)
    case, report = _emit_case(rows, sha, ftype, args.work_dir, synthetic=False, patient=args.patient)
    if case is None:
        print("refusing: ex vivo totals do not reconcile to the published figures; no case written.")
        print(json.dumps(report, indent=1, default=str))
        return 3
    print(json.dumps(OrderedDict([
        ("imported_case", case.case_id), ("patient", case.meta["patient"]),
        ("workbook_sha256", sha), ("reconciliation", report),
        ("open", f"python src/vaccine_case.py --work-dir {args.work_dir} open {case.case_id} --what view"),
    ]), indent=1, default=str))
    return 0


def cmd_fixture(args):
    rows = _fixture_rows()
    case, report = _emit_case(rows, "SYNTHETIC-FIXTURE", "synthetic", args.work_dir, synthetic=True)
    if case is None:
        print("refusing: fixture does not reconcile.")
        print(json.dumps(report, indent=1, default=str))
        return 3
    print(json.dumps(OrderedDict([
        ("imported_case", case.case_id), ("patient", case.meta["patient"]), ("reconciliation", report),
        ("note", "SYNTHETIC fixture with the published ex vivo totals; exercises the import pipeline with no "
                 "licensed data."),
    ]), indent=1, default=str))
    return 0


def missing_data_request():
    return (
        "ranking comparison unavailable / published case pending: the Sahin et al. 2026 Supplementary Data 1 "
        "workbook (sheet 'n=251 targets') is not present and its host is not reachable from this environment.\n"
        "Smallest data request to unlock the published case:\n"
        f"  - Supplementary Data 1, sheet '{SHEET_NAME}' (xlsx or a TSV export), placed at\n"
        f"    {CANONICAL_XLSX.relative_to(ROOT)}  (SHA-256 {EXPECTED_SHA256})\n"
        "  - columns needed (confirm/override header names with --colmap JSON): patient id "
        "('Patient ID in paper'); gene; amino-acid substitution; ex vivo response category "
        "('de novo response' / 'amplified response' / 'no response').\n"
        "  - optional for display: Type of Cells, Mean Spot Count, HLA restriction, Minimal epitope; the "
        "Post-IVS columns are kept as a separate assay.\n"
        "Then: python src/sahin2026.py import --authentic --work-dir <wd>")


# --------------------------------------------------------------------------- SYNTHETIC fixture
def _fixture_rows(seed=20260101):
    """A clearly-synthetic 'n=251 targets'-shaped table with the EXACT published ex vivo totals: 14 patients,
    251 ex vivo targets (41 de novo, 2 amplified, 208 no response), mirroring the REAL columnar schema (one
    row per target, ex vivo category in a column, post-IVS in separate columns). Invented ids/peptides; it
    proves the import + reconciliation + case-building, not the data. Patient ids BC01..BC14 (not P1..P14) so
    it is never confused with the authentic cohort."""
    import random
    rng = random.Random(seed)
    cats = (["de novo response"] * 41) + (["amplified response"] * 2) + (["no response"] * 208)
    rng.shuffle(cats)
    aas = "ACDEFGHIKLMNPQRSTVWY"
    pats = [f"BC{i:02d}" for i in range(1, 15)]
    assign = [pats[i % 14] for i in range(251)]
    rng.shuffle(assign)
    rows = []
    for i, cat in enumerate(cats):
        pat = assign[i]
        # a few targets carry a (separate) post-IVS readout to exercise that column path
        post = "amplified response" if (i % 25 == 0) else "n.e."
        rows.append(OrderedDict([
            ("Patient ID in paper", pat), ("gene", f"GENE{rng.randint(1, 400):03d}"),
            ("substitution", f"{rng.choice(aas)}{rng.randint(10, 900)}{rng.choice(aas)}"),
            ("Type of Cells", "Bulk PBMC"), ("Mean Spot Count", f"{rng.randint(10, 300)}.0"),
            ("Ex-vivo response", cat), ("Post-IVS\nCD4 response", "n.e."),
            ("Post-IVS\nCD8 response", post), ("Post-IVS \nbest response", post),
            ("HLA-restriction for CD8 responses", ""), ("Minimal epitope", ""),
        ]))
    for i, r in enumerate(rows, start=2):
        r["_source_row"] = i
    return rows


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    rc = sub.add_parser("reconcile")
    rc.add_argument("--xlsx", default=str(CANONICAL_XLSX))
    rc.add_argument("--colmap", default=None)
    rc.add_argument("--patient", default=None)
    rc.add_argument("--fixture", action="store_true")
    im = sub.add_parser("import")
    im.add_argument("--xlsx", default=str(CANONICAL_XLSX))
    im.add_argument("--work-dir", dest="work_dir", required=True)
    im.add_argument("--colmap", default=None)
    im.add_argument("--patient", default=None)
    im.add_argument("--authentic", action="store_true",
                    help="open the authentic P5 example from the documented workbook path (no path needed)")
    fx = sub.add_parser("fixture")
    fx.add_argument("--work-dir", dest="work_dir", required=True)
    sub.add_parser("data-request")
    sub.add_parser("status")
    args = p.parse_args(argv)
    if args.command == "reconcile":
        return cmd_reconcile(args)
    if args.command == "import":
        return cmd_import(args)
    if args.command == "fixture":
        return cmd_fixture(args)
    if args.command == "data-request":
        print(missing_data_request())
        return 0
    if args.command == "status":
        print(json.dumps(authentic_descriptor(), indent=1, default=str))
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
