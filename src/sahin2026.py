"""Reproducible importer for the Sahin et al., Nature 2026 post-vaccination T-cell response table.

Source (to confirm against the paper): Sahin et al., Nature 2026, DOI 10.1038/s41586-025-10004-2,
Supplementary Data 1, sheet "n=251 targets". That sheet lists, per patient and per vaccinated target, the
assay (ex vivo vs post-IVS) and the response category the authors assigned. This module turns that sheet into
a Helios vaccine CASE a researcher can open at /vaccine-cases: one coded candidate list plus a paired pre/post
record set whose induced_call carries the AUTHORS' category (newly detected / amplified / no response) with
the source and the exact source row, so each candidate's result traces back to the publication.

What this module does NOT do: it never invents the data. The licensed/publisher supplement is not bundled and
is not reachable from the CI network; a fresh clone has no Sahin data. The import runs only against a LOCAL
file the researcher places under .data-cache/ (git-ignored), and it REFUSES to emit a case unless the ex vivo
totals reconcile to the published figures (14 patients, 251 targets, 41 newly detected, 2 amplified, 208 no
response). A clearly-SYNTHETIC fixture with those exact totals exercises the whole pipeline in CI without any
licensed data. The post-IVS assay is kept separate from the ex vivo induced call, never pooled into it.

CPU-only, stdlib. Run:
    python src/sahin2026.py reconcile --xlsx .data-cache/vaccine-induced-1/sahin2026-suppl-data-1.xlsx
    python src/sahin2026.py import   --xlsx <local xlsx> --work-dir <wd>    # builds the openable case
    python src/sahin2026.py fixture  --work-dir <wd>                        # SYNTHETIC demonstration case
"""
import argparse
import csv
import hashlib
import json
import os
import random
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

# The published ex vivo reconciliation the import must reproduce before a case is emitted.
EXPECTED = OrderedDict([
    ("patients", 14), ("targets", 251),
    ("ex_vivo", OrderedDict([("newly_detected", 41), ("amplified", 2), ("no_response", 208)])),
])

# Column names in the supplement sheet (BEST-GUESS defaults; confirm against the real sheet, or pass
# --colmap a JSON file mapping these logical names to the real headers). The importer fails loudly, naming the
# missing column, if a required header is absent — it never guesses a value.
DEFAULT_COLMAP = OrderedDict([
    ("patient", "Patient"),
    ("target", "Target"),
    ("assay", "Assay"),
    ("category", "Response"),
    ("gene", "Gene"),
    ("hla", "HLA"),
    ("peptide", "Peptide"),
])
REQUIRED_LOGICAL = ("patient", "target", "assay", "category")

# Author wording -> our induced_call category (newly detected / amplified / no response stay distinct).
CATEGORY_MAP = {
    "newly detected": "newly_detected", "newly-detected": "newly_detected", "de novo": "newly_detected",
    "de-novo": "newly_detected", "new": "newly_detected",
    "amplified": "amplified", "boosted": "amplified", "increased": "amplified", "pre-existing amplified": "amplified",
    "no response": "no_response", "no-response": "no_response", "none": "no_response",
    "not detected": "no_response", "negative": "no_response", "no": "no_response",
}
EX_VIVO = {"ex vivo", "ex-vivo", "exvivo", "direct ex vivo", "direct"}
POST_IVS = {"post-ivs", "post ivs", "ivs", "after ivs", "post ivs expansion", "in vitro stimulation"}


class ImportError_(ValueError):
    pass


# --------------------------------------------------------------------------- reading
def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _read_named_xlsx(path, sheet_name):
    """Dependency-free reader for ONE named worksheet of an xlsx. Returns a list of header-keyed row dicts
    (first row = header). Resolves the sheet by its display name via xl/workbook.xml + its rels."""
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
        target = None
        names = []
        for s in wb.find(f"{ns}sheets"):
            names.append(s.get("name"))
            if s.get("name") == sheet_name:
                rid = s.get(f"{rns}id")
                tgt = rid_to_target.get(rid, "")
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

        grid = []
        for r in ws.iter(f"{ns}row"):
            cells, maxc = {}, -1
            for c in r.findall(f"{ns}c"):
                ci = col_num(c.get("r"))
                cells[ci] = cell_value(c)
                maxc = max(maxc, ci)
            grid.append([cells.get(i, "") for i in range(maxc + 1)])
    if not grid:
        return []
    header = [h.strip() for h in grid[0]]
    out = []
    for row in grid[1:]:
        if not any(str(x).strip() for x in row):
            continue
        out.append({header[i]: (row[i] if i < len(row) else "") for i in range(len(header))})
    return out


def _read_delimited(path):
    with open(path, newline="", encoding="utf-8") as f:
        sample = f.read(4096)
        f.seek(0)
        delim = "\t" if "\t" in sample.splitlines()[0] else ","
        return list(csv.DictReader(f, delimiter=delim))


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
    # keep the 1-based row index within the data region for source-row provenance
    for i, r in enumerate(rows, start=2):   # row 1 is the header
        r["_source_row"] = i
    return rows, sha, ftype


# --------------------------------------------------------------------------- classify + reconcile
def _norm(s):
    return re.sub(r"\s+", " ", str(s or "").strip().lower())


def _assay_kind(val):
    v = _norm(val)
    if v in EX_VIVO or v.startswith("ex vivo") or v.startswith("ex-vivo") or v == "direct":
        return "ex_vivo"
    if v in POST_IVS or "ivs" in v or "in vitro" in v:
        return "post_ivs"
    return "other"


def _category(val):
    v = _norm(val)
    if v in CATEGORY_MAP:
        return CATEGORY_MAP[v]
    for k, mapped in CATEGORY_MAP.items():
        if v == k:
            return mapped
    return None


def _get(row, colmap, logical):
    col = colmap[logical]
    if col not in row:
        raise ImportError_(f"required column {col!r} (for {logical!r}) is missing; headers present: "
                           f"{sorted(k for k in row if not k.startswith('_'))}")
    return row[col]


def reconcile(rows, colmap=DEFAULT_COLMAP):
    """Reconcile the ex vivo totals against the published figures. Returns a report; sets matches_expected."""
    for logical in REQUIRED_LOGICAL:
        if colmap.get(logical) is None:
            raise ImportError_(f"no column mapped for required field {logical!r}")
    all_patients, ex_patients = set(), set()
    ex_counts, post_ivs, other, uncategorized = Counter(), 0, 0, []
    for r in rows:
        pat = str(_get(r, colmap, "patient")).strip()
        if not pat:
            continue
        all_patients.add(pat)
        kind = _assay_kind(_get(r, colmap, "assay"))
        cat = _category(_get(r, colmap, "category"))
        if kind == "ex_vivo":
            ex_patients.add(pat)
            if cat is None:
                uncategorized.append(r.get("_source_row"))
            else:
                ex_counts[cat] += 1
        elif kind == "post_ivs":
            post_ivs += 1
        else:
            other += 1
    ex = OrderedDict([(k, ex_counts.get(k, 0)) for k in ("newly_detected", "amplified", "no_response")])
    report = OrderedDict([
        # the "n=251 targets" reconciliation is over the EX VIVO assay only; post-IVS is kept separate.
        ("ex_vivo_patients", len(ex_patients)),
        ("ex_vivo_targets", sum(ex.values())),
        ("ex_vivo", ex),
        ("post_ivs_targets", post_ivs),
        ("other_assay_targets", other),
        ("all_rows_patients", len(all_patients)),
        ("uncategorized_ex_vivo_rows", uncategorized),
    ])
    disc = []
    if report["ex_vivo_patients"] != EXPECTED["patients"]:
        disc.append(f"ex_vivo patients {report['ex_vivo_patients']} != {EXPECTED['patients']}")
    if report["ex_vivo_targets"] != EXPECTED["targets"]:
        disc.append(f"ex_vivo targets {report['ex_vivo_targets']} != {EXPECTED['targets']}")
    for k, v in EXPECTED["ex_vivo"].items():
        if ex[k] != v:
            disc.append(f"ex_vivo.{k} {ex[k]} != {v}")
    report["expected"] = EXPECTED
    report["discrepancies"] = disc
    report["matches_expected"] = not disc
    return report


# --------------------------------------------------------------------------- build an openable case
def build_case_inputs(rows, colmap=DEFAULT_COLMAP, patient=None):
    """Build (candidates.json, prepost.json) for ONE patient (the busiest if not named). Each prepost record
    carries the authors' category as induced_call with the source and the exact source row; post-IVS rows are
    returned SEPARATELY and never folded into the ex vivo induced call."""
    byp = {}
    for r in rows:
        byp.setdefault(str(_get(r, colmap, "patient")).strip(), []).append(r)
    if patient is None:
        patient = max(byp, key=lambda p: len(byp[p]))
    pr = byp.get(patient, [])
    candidates, prepost, post_ivs = [], [], []
    for r in pr:
        tid = str(_get(r, colmap, "target")).strip()
        cid = f"SAHIN2026-{patient}-{tid}"
        kind = _assay_kind(_get(r, colmap, "assay"))
        cand = OrderedDict([("candidate_id", cid), ("patient", patient), ("target", tid)])
        for logical in ("gene", "hla", "peptide"):
            col = colmap.get(logical)
            if col and col in r and str(r[col]).strip():
                cand[logical if logical != "hla" else "mhc_allele"] = str(r[col]).strip()
        candidates.append(cand)
        src = OrderedDict(SOURCE)
        src["source_row"] = r.get("_source_row")
        rec = OrderedDict([("candidate_id", cid), ("patient", patient),
                           ("assay", f"{_get(r, colmap, 'assay')} T-cell response (Sahin 2026)"),
                           ("source", src)])
        if kind == "ex_vivo":
            cat = _category(_get(r, colmap, "category"))
            if cat is not None:
                rec["induced_call"] = cat
            prepost.append(rec)
        elif kind == "post_ivs":
            rec["assay_kind"] = "post_ivs"
            rec["category"] = _get(r, colmap, "category")
            post_ivs.append(rec)
    cand_obj = OrderedDict([("patient", patient), ("source", OrderedDict(SOURCE)), ("records", candidates)])
    prepost_obj = OrderedDict([("patient", patient), ("source", OrderedDict(SOURCE)),
                               ("assay_note", "ex vivo (direct) T-cell responses only; post-IVS kept separate"),
                               ("records", prepost), ("post_ivs_records", post_ivs)])
    return patient, cand_obj, prepost_obj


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
        rows = _fixture_rows()
        sha, ftype = "SYNTHETIC-FIXTURE", "synthetic"
    else:
        if not Path(args.xlsx).exists():
            print(f"not found: {args.xlsx}\n{missing_data_request()}")
            return 2
        rows, sha, ftype = read_rows(args.xlsx)
    report = reconcile(rows, _load_colmap(args.colmap))
    out = OrderedDict([("source", SOURCE), ("file_type", ftype), ("workbook_sha256", sha), ("report", report)])
    print(json.dumps(out, indent=1, default=str))
    return 0 if report["matches_expected"] else 3


def _emit_case(rows, sha, ftype, work_dir, synthetic, patient=None):
    import vaccine_case as vcase
    report = reconcile(rows)
    if not report["matches_expected"]:
        print("refusing: ex vivo totals do not reconcile to the published figures; no case written.")
        print(json.dumps(report, indent=1, default=str))
        return None, report
    pat, cand_obj, prepost_obj = build_case_inputs(rows, patient=patient)
    store = vcase.VaccineCaseStore(Path(work_dir) / "vaccine-cases")
    title = ("SYNTHETIC Sahin-2026-shaped case" if synthetic else "Sahin et al., Nature 2026 (post-vaccination)")
    try:
        case = store.create(title=title, patient=pat, tumour_type="breast cancer (vaccinated)",
                            specimen=f"{pat} PBMC", specimen_type="PBMC", synthetic=synthetic,
                            source=OrderedDict(SOURCE))
    except vcase.CaseError:
        case = store.open(f"{'SYNTHETIC-' if synthetic else ''}{vcase._slug(pat)}")
    case.import_json("candidates", cand_obj)
    case.import_json("prepost", prepost_obj)
    return case, report


def cmd_import(args):
    if not _guard_local(args.xlsx):
        print("refusing: the licensed supplement must live under .data-cache/ (git-ignored).")
        return 2
    if not Path(args.xlsx).exists():
        print(f"not found: {args.xlsx}\n{missing_data_request()}")
        return 2
    rows, sha, ftype = read_rows(args.xlsx)
    case, report = _emit_case(rows, sha, ftype, args.work_dir, synthetic=False, patient=args.patient)
    if case is None:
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
        return 3
    print(json.dumps(OrderedDict([
        ("imported_case", case.case_id), ("patient", case.meta["patient"]),
        ("reconciliation", report),
        ("note", "SYNTHETIC fixture with the published ex vivo totals; exercises the import pipeline with no "
                 "licensed data."),
    ]), indent=1, default=str))
    return 0


def missing_data_request():
    return (
        "ranking comparison unavailable / published case pending: the Sahin et al. 2026 Supplementary Data 1 "
        "workbook (sheet 'n=251 targets') is not present and its host is not reachable from this environment.\n"
        "Smallest data request to unlock the published case:\n"
        "  - Supplementary Data 1, sheet 'n=251 targets' (xlsx or a TSV export), placed at\n"
        "    .data-cache/vaccine-induced-1/sahin2026-suppl-data-1.xlsx\n"
        "  - columns needed (confirm/override header names with --colmap JSON): patient id; vaccinated target "
        "id; assay (ex vivo vs post-IVS); response category (newly detected / amplified / no response).\n"
        "  - optional for display: gene, HLA allele, peptide.\n"
        "Then: python src/sahin2026.py import --xlsx <that file> --work-dir <wd>")


# --------------------------------------------------------------------------- SYNTHETIC fixture
def _fixture_rows(seed=20260101):
    """A clearly-synthetic 'n=251 targets'-shaped table with the EXACT published ex vivo totals: 14 patients,
    251 ex vivo targets (41 newly detected, 2 amplified, 208 no response), plus a few separate post-IVS rows.
    Invented ids/peptides; it proves the import + reconciliation + case-building, not the data."""
    rng = random.Random(seed)
    cats = (["newly_detected"] * 41) + (["amplified"] * 2) + (["no_response"] * 208)
    rng.shuffle(cats)
    label = {"newly_detected": "newly detected", "amplified": "amplified", "no_response": "no response"}
    aas = "ACDEFGHIKLMNPQRSTVWY"
    # 14 patients; distribute 251 targets as evenly as possible
    pats = [f"BC{i:02d}" for i in range(1, 15)]
    assign = [pats[i % 14] for i in range(251)]
    rng.shuffle(assign)
    rows = []
    for i, cat in enumerate(cats):
        pat = assign[i]
        rows.append(OrderedDict([
            ("Patient", pat), ("Target", f"T{i:03d}"), ("Assay", "ex vivo"),
            ("Response", label[cat]), ("Gene", f"GENE{rng.randint(1, 400):03d}"),
            ("HLA", rng.choice(["HLA-A*02:01", "HLA-B*07:02", "HLA-A*01:01", "HLA-B*44:02"])),
            ("Peptide", "".join(rng.choice(aas) for _ in range(rng.choice([9, 10])))),
        ]))
    # a few post-IVS rows (kept separate; must not change the ex vivo reconciliation)
    for j in range(6):
        pat = pats[j]
        rows.append(OrderedDict([
            ("Patient", pat), ("Target", f"IVS{j:02d}"), ("Assay", "post-IVS"),
            ("Response", "newly detected"), ("Gene", f"GENE{rng.randint(1, 400):03d}"),
            ("HLA", "HLA-A*02:01"), ("Peptide", "".join(rng.choice(aas) for _ in range(9))),
        ]))
    for i, r in enumerate(rows, start=2):
        r["_source_row"] = i
    return rows


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    rc = sub.add_parser("reconcile")
    rc.add_argument("--xlsx", default=str(ROOT / ".data-cache" / "vaccine-induced-1" / "sahin2026-suppl-data-1.xlsx"))
    rc.add_argument("--colmap", default=None)
    rc.add_argument("--fixture", action="store_true")
    im = sub.add_parser("import")
    im.add_argument("--xlsx", required=True)
    im.add_argument("--work-dir", dest="work_dir", required=True)
    im.add_argument("--colmap", default=None)
    im.add_argument("--patient", default=None)
    fx = sub.add_parser("fixture")
    fx.add_argument("--work-dir", dest="work_dir", required=True)
    rq = sub.add_parser("data-request")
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
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
