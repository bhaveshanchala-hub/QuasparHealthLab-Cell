#!/usr/bin/env python3
"""Was the mechanism evidence behind PR 16's uncovered-condition gain public before the cutoff, and does it add
anything beyond dose and potency?

    python src/mechanism_check.py extract    # stream the pinned ChEMBL 35 MySQL dump; keep the few rows needed
    python src/mechanism_check.py verify     # mechanism_verification.json and potency_verification.json
    python src/mechanism_check.py run        # M0, DP, DPM, shuffled labels, strata, variants -> result.json, .md

Rules: experiments/mechanism-check-1/plan.json (post hoc, committed before any comparison was computed). Every
number is development evidence on Tahoe-100M conditions that PR 16 already used; nothing here is an independent
test. PR 16's registered files under experiments/literature-evidence-1/ are read, never written. sci-Plex 3 and
CTRP v2 are not touched.

ChEMBL is CC BY-SA 3.0 (EMBL-EBI). The ChEMBL 35 extract and all row-level outputs stay in .data-cache/;
committed files hold public ChEMBL identifiers, mechanism strings and aggregates.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import re
import sqlite3
import sys
import tarfile
from collections import Counter, OrderedDict, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import cell_state as cs  # noqa: E402
import literature_corpus as lc  # noqa: E402

EXP = ROOT / "experiments" / "mechanism-check-1"
PLAN_PATH = EXP / "plan.json"
MECH_PATH = EXP / "mechanism_verification.json"
POT_PATH = EXP / "potency_verification.json"
RESULT_PATH = EXP / "result.json"
RESULT_MD = EXP / "result.md"
LOCAL = ROOT / ".data-cache" / "mechanism-check-1"
C35 = ROOT / ".data-cache" / "chembl-35"
ARCHIVE35 = C35 / "chembl_35_mysql.tar.gz"
SHA35 = "263a5c2dad163dc64d99fe3febd5b89b2641645ff49089c8b279887c22cbca8b"
EXTRACT35 = C35 / "extract.json.gz"
DB37 = ROOT / ".data-cache" / "chembl-37" / "chembl_37.db"
SEED = 20261204
N_BOOT = 2000
N_PERM = 500
A_FALLBACK = 0.5
MIN_GAIN_PP = 0.10
STATUS = ("Development evidence (post hoc follow-up to PR 16). Conditions, folds and metric are cell-state task 1's; "
          "mechanism and potency are restricted to what ChEMBL 35 (prepared 2024-12-01) documented. Not an "
          "independent test.")

# --------------------------------------------------------------------------- MySQL dump reading

FULL_TABLES = ("version", "drug_mechanism", "mechanism_refs", "target_dictionary", "docs")
_SPECIAL = re.compile(r"[\\']")
_BARE = re.compile(r"[^,)]*")
_ESC = {"0": "\0", "n": "\n", "r": "\r", "t": "\t", "Z": "\x1a", "b": "\b"}
_TUPLE_START = re.compile(rb"(?:VALUES |,)\((\d+),")
_HIER = re.compile(rb"\((\d+),(\d+|NULL),(\d+|NULL)\)")
_CHEMBL_ID = re.compile(rb"'(CHEMBL\d+)'")


def _bare(tok):
    if tok == "NULL":
        return None
    try:
        return int(tok)
    except ValueError:
        try:
            return float(tok)
        except ValueError:
            return tok


def parse_tuple(s: str, i: int):
    """Parse one MySQL VALUES tuple starting at s[i] == '('. Returns (values, index after ')')."""
    if s[i] != "(":
        raise ValueError(f"expected '(' at {i}")
    i += 1
    vals = []
    while True:
        if s[i] == "'":
            i += 1
            buf = []
            while True:
                m = _SPECIAL.search(s, i)
                if m is None:
                    raise ValueError("unterminated string")
                k = m.start()
                buf.append(s[i:k])
                if s[k] == "\\":
                    nx = s[k + 1]
                    buf.append(_ESC.get(nx, nx))
                    i = k + 2
                elif k + 1 < len(s) and s[k + 1] == "'":
                    buf.append("'")
                    i = k + 2
                else:
                    i = k + 1
                    break
            vals.append("".join(buf))
        else:
            m = _BARE.match(s, i)
            vals.append(_bare(m.group(0)))
            i = m.end()
        if s[i] == ",":
            i += 1
        elif s[i] == ")":
            return vals, i + 1
        else:
            raise ValueError(f"unexpected {s[i]!r} at {i}")


def parse_insert(s: str):
    """All tuples of one 'INSERT INTO `t` VALUES (...),(...);' line."""
    i = s.index("VALUES ") + 7
    out = []
    while True:
        vals, i = parse_tuple(s, i)
        out.append(vals)
        if i >= len(s) or s[i] != ",":
            return out
        i += 1


def _tuple_at(line: bytes, pos: int, col: int = 2):
    """The tuple whose column col holds the quoted value starting at byte offset pos: back up through candidate
    '(' positions (a string may itself contain '),(') until one parses with that value in that column."""
    want = parse_tuple("(" + line[pos:line.index(b"'", pos + 1) + 1].decode("utf-8", "replace") + ")", 0)[0][0]
    start = pos
    while start > 0:
        a = line.rfind(b"),(", 0, start)
        b_ = line.rfind(b"VALUES (", 0, start)
        k = max(a + 2 if a >= 0 else -1, b_ + 7 if b_ >= 0 else -1)
        if k < 0:
            return None
        try:
            vals, _ = parse_tuple(line[k:].decode("utf-8", "replace"), 0)
            if len(vals) > col and vals[col] == want:
                return vals
        except (ValueError, IndexError):
            pass
        start = k - 1
    return None


def sha256_file(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                return h.hexdigest()
            h.update(b)


def family_chembl_ids(entries):
    """ChEMBL 37 molecule IDs of each compound's parent and salt family (identifiers.json molregnos)."""
    db = sqlite3.connect(f"file:{DB37}?mode=ro", uri=True)
    out = {}
    for e in entries:
        p = e.get("chembl_primary")
        if not p:
            continue
        q = ",".join(map(str, p["family_molregnos"]))
        out[e["compound_key"]] = sorted(r[0] for r in db.execute(
            f"select chembl_id from molecule_dictionary where molregno in ({q})"))
    return out


def potency_activity_ids(records):
    return {r["chembl_activity_ids"][0] for r in records
            if r["channel"] == "chembl_potency" and r["accepted"] and not r.get("duplicate_of")}


def command_extract(args, log=print):
    import literature_extract as le
    if not ARCHIVE35.exists():
        raise SystemExit(f"{ARCHIVE35} is missing: download chembl_35_mysql.tar.gz from the EBI FTP release directory")
    got = sha256_file(ARCHIVE35)
    if got != SHA35:
        raise SystemExit(f"sha256 mismatch for {ARCHIVE35.name}: {got} (expected {SHA35})")
    log(f"{ARCHIVE35.name}: sha256 verified")
    ids = lc.load_identifiers()
    fam = family_chembl_ids(ids["entries"])
    want_ids = {c for v in fam.values() for c in v}
    want_act = potency_activity_ids(le.read_records())
    log(f"looking for {len(want_ids)} molecule IDs and {len(want_act)} potency activities")
    cols, rows = {}, defaultdict(list)
    mol_rows, hier_rows, act_rows = [], [], []
    member_info = None
    current, in_create, table = None, False, None
    with tarfile.open(ARCHIVE35, mode="r|gz") as tf:
        for member in tf:
            if not member.name.endswith(".dmp"):
                continue
            member_info = {"name": member.name, "size": member.size,
                           "mtime_utc": datetime.fromtimestamp(member.mtime, timezone.utc).isoformat()}
            f = tf.extractfile(member)
            n = 0
            for line in f:
                n += 1
                if line.startswith(b"CREATE TABLE `"):
                    current, in_create = line.split(b"`")[1].decode(), True
                    cols[current] = []
                    continue
                if in_create:
                    if line.startswith(b"  `"):
                        cols[current].append(line.split(b"`")[1].decode())
                    elif line.startswith(b")"):
                        in_create = False
                    continue
                if not line.startswith(b"INSERT INTO `"):
                    continue
                table = line[13:line.index(b"`", 13)].decode()
                if table in FULL_TABLES:
                    rows[table].extend(parse_insert(line.decode("utf-8", "replace")))
                elif table == "activities":
                    for m in _TUPLE_START.finditer(line):
                        aid = int(m.group(1))
                        if aid in want_act:
                            vals, _ = parse_tuple(line[m.start(1) - 1:].decode("utf-8", "replace"), 0)
                            if vals[0] == aid:
                                act_rows.append(vals)
                elif table == "molecule_dictionary":
                    for m in _CHEMBL_ID.finditer(line):
                        if m.group(1).decode() in want_ids:
                            vals = _tuple_at(line, m.start(), col=2)
                            if vals:
                                mol_rows.append(vals)
                elif table == "molecule_hierarchy":
                    for m in _HIER.finditer(line):
                        hier_rows.append([int(g) if g != b"NULL" else None for g in m.groups()])
                if n % 2000 == 0:
                    log(f"  {n:,} lines; at table {table}")
    if member_info is None:
        raise SystemExit("no .dmp member in the archive")
    cols = {k: v for k, v in cols.items() if not k.endswith("#done")}
    molregnos = {r[0] for r in mol_rows}
    hier_keep = [r for r in hier_rows if r[0] in molregnos or r[1] in molregnos]
    out = OrderedDict(
        format="qhl-chembl-35-extract/1", archive=ARCHIVE35.name, archive_sha256=got, member=member_info,
        columns={t: cols.get(t) for t in FULL_TABLES + ("activities", "molecule_dictionary", "molecule_hierarchy")},
        tables=OrderedDict((t, rows[t]) for t in FULL_TABLES),
        molecule_dictionary=mol_rows, molecule_hierarchy=hier_keep, activities=act_rows)
    with gzip.open(EXTRACT35, "wt") as fh:
        json.dump(out, fh)
    log(f"wrote {EXTRACT35}: {len(mol_rows)} molecules, {len(hier_keep)} hierarchy rows, {len(act_rows)} activities, "
        + ", ".join(f"{t} {len(rows[t])}" for t in FULL_TABLES))
    return out


def load_extract():
    with gzip.open(EXTRACT35, "rt") as fh:
        x = json.load(fh)

    def table(name, data):
        c = x["columns"][name]
        return [dict(zip(c, r)) for r in data]
    x["T"] = {t: table(t, x["tables"][t]) for t in FULL_TABLES}
    x["T"]["molecule_dictionary"] = table("molecule_dictionary", x["molecule_dictionary"])
    x["T"]["molecule_hierarchy"] = table("molecule_hierarchy", x["molecule_hierarchy"])
    x["T"]["activities"] = table("activities", x["activities"])
    return x


# --------------------------------------------------------------------------- verification

def norm_text(s):
    return re.sub(r"\s+", " ", (s or "").strip()).lower()


MECH_CLASSES = [
    ("CDK4/6", ("cyclin-dependent kinase 4 inhibitor", "cyclin-dependent kinase 6 inhibitor")),
    ("ERBB", ("epidermal growth factor receptor erbb1 inhibitor", "receptor protein-tyrosine kinase erbb-2 inhibitor",
              "receptor protein-tyrosine kinase erbb-4 inhibitor")),
    ("KRAS", ("gtpase kras inhibitor",)),
    ("mTOR", ("fk506-binding protein 1a inhibitor", "serine/threonine-protein kinase mtor inhibitor")),
    ("ABL", ("tyrosine-protein kinase abl inhibitor", "bcr/abl fusion protein inhibitor")),
    ("RET", ("tyrosine-protein kinase receptor ret inhibitor",)),
    ("TRK", ("neurotrophic tyrosine kinase receptor inhibitor",)),
    ("FGFR", ("fibroblast growth factor receptor 1 inhibitor", "fibroblast growth factor receptor 2 inhibitor")),
    ("retinoid", ("retinoic acid receptor agonist", "retinoid receptor agonist")),
    ("glucocorticoid", ("glucocorticoid receptor agonist",)),
    ("HDAC", ("histone deacetylase inhibitor",)),
    ("protein synthesis", ("protein synthesis inhibitor",)),
    ("smoothened", ("smoothened homolog antagonist",)),
    ("tubulin", ("tubulin stabiliser", "tubulin inhibitor", "tubulin polymerisation inhibitor")),
    ("TOP1", ("dna topoisomerase i inhibitor",)),
    ("TOP2", ("dna topoisomerase ii inhibitor",)),
    ("DNA", ("dna inhibitor",)),
    ("DNA polymerase", ("dna polymerase (alpha/delta/epsilon) inhibitor",)),
    ("thymidylate synthase", ("thymidylate synthase inhibitor",)),
    ("DHFR", ("dihydrofolate reductase inhibitor",)),
    ("PARP", ("parp 1, 2 and 3 inhibitor",)),
]


def mech_class(moa):
    s = norm_text(moa)
    for name, members in MECH_CLASSES:
        if s in members:
            return name
    if "tyrosine-protein kinase receptor ret" in s:
        return "RET"
    return None


def classify_rows(rows37, rows35, direction):
    """rows37 / rows35: dicts with mec_id, molecule, moa, action, target. Returns (per-37-row status, 35 rows without
    a ChEMBL 37 counterpart). A ChEMBL 35 row is used at most once."""
    used = set()
    out = []
    for r in rows37:
        key = (norm_text(r["moa"]), norm_text(r["action"]), r["target"])
        exact = [j for j, q in enumerate(rows35) if j not in used
                 and (norm_text(q["moa"]), norm_text(q["action"]), q["target"]) == key]
        exact.sort(key=lambda j: (rows35[j]["mec_id"] != r["mec_id"], rows35[j]["molecule"] != r["molecule"]))
        if exact:
            j = exact[0]
            used.add(j)
            out.append(dict(r, status="verified", chembl35=rows35[j], direction35=direction(rows35[j]["moa"])))
            continue
        near = [j for j, q in enumerate(rows35) if j not in used
                and (q["mec_id"] == r["mec_id"] or q["target"] == r["target"])]
        near.sort(key=lambda j: rows35[j]["mec_id"] != r["mec_id"])
        if near:
            j = near[0]
            used.add(j)
            out.append(dict(r, status="changed", chembl35=rows35[j], direction35=direction(rows35[j]["moa"])))
            continue
        out.append(dict(r, status="unverified", chembl35=None, direction35=None))
    removed = [dict(q, direction35=direction(q["moa"])) for j, q in enumerate(rows35) if j not in used]
    return out, removed


def compound_direction(rows, removed=(), strict=False):
    """Mean mapped non-zero direction over the rows documented before the cutoff (plan.json
    mechanism_verification.verified_mechanism_feature)."""
    dirs, classes = [], set()
    for r in rows:
        if r["status"] in ("verified", "verified_by_dated_source"):
            d, moa = r["direction37"], r["moa"]
        elif r["status"] == "changed" and not strict:
            d, moa = r["direction35"], r["chembl35"]["moa"]
        else:
            continue
        if d:
            dirs.append(d)
            c = mech_class(moa)
            if c:
                classes.add(c)
    return (float(np.mean(dirs)) if dirs else 0.0), sorted(classes)


def target_terms(db, target_chembl_id):
    """Names a source may use for a ChEMBL 37 target: its preferred name, component gene symbols and synonyms."""
    rows = db.execute(
        "select td.pref_name, cs.component_synonym from target_dictionary td "
        "left join target_components tc on tc.tid=td.tid "
        "left join component_synonyms cs on cs.component_id=tc.component_id "
        "where td.chembl_id=?", (target_chembl_id,)).fetchall()
    terms = set()
    for a, b in rows:
        for s in (a, b):
            if s and len(s) >= 3:
                terms.add(s)
    return sorted(terms)


def mentions(text, terms):
    t = text.lower()
    for s in terms:
        if re.search(r"(?<![a-z0-9])" + re.escape(s.lower()) + r"(?![a-z0-9])", t):
            return s
    return None


def pubmed_articles(pmids):
    """PMID -> {date, title, abstract} from NCBI efetch (public identifiers only)."""
    import xml.etree.ElementTree as ET
    out = {}
    pmids = sorted(set(pmids))
    for i in range(0, len(pmids), 100):
        chunk = pmids[i:i + 100]
        xml = lc.http(f"{lc.EUTILS}/efetch.fcgi", data={"db": "pubmed", "id": ",".join(chunk), "retmode": "xml"})
        for art in ET.fromstring(xml).iter("PubmedArticle"):
            pmid = art.findtext(".//MedlineCitation/PMID")
            title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
            abstract = " ".join("".join(a.itertext()) for a in art.iter("AbstractText"))
            dates = []
            for d in art.iter("PubMedPubDate"):
                y, m, dd = d.findtext("Year"), d.findtext("Month"), d.findtext("Day")
                if y and m and dd and m.isdigit():
                    dates.append(f"{int(y):04d}-{int(m):02d}-{int(dd):02d}")
            out[pmid] = {"date": min(dates) if dates else None, "title": title, "abstract": abstract}
    return out


def dated_source(row, aliases, terms, articles):
    """A PubMed reference of the row dated on or before the cutoff whose title or abstract names the compound and
    the target (plan.json mechanism_verification.status.verified_by_dated_source). Regulatory labels are dated
    from their FDA path year but their text is not read here, so they do not qualify on their own."""
    for ref in row["refs"]:
        if ref["type"] != "PubMed" or not ref["id"]:
            continue
        a = articles.get(str(ref["id"]))
        if not a or not a["date"] or a["date"] > lc.CUTOFF:
            continue
        text = f"{a['title']} {a['abstract']}"
        c, t = mentions(text, aliases), mentions(text, terms)
        if c and t:
            return OrderedDict(pmid=str(ref["id"]), date=a["date"], title=a["title"], compound_term=c, target_term=t)
    return None


def mechanism_rows37(db, fam_ids):
    q = ",".join(f"'{c}'" for c in fam_ids)
    rows = db.execute(
        f"select dm.mec_id, md.chembl_id, dm.mechanism_of_action, dm.action_type, td.chembl_id, td.pref_name "
        f"from drug_mechanism dm join molecule_dictionary md on md.molregno=dm.molregno "
        f"left join target_dictionary td on td.tid=dm.tid where md.chembl_id in ({q}) order by dm.mec_id").fetchall()
    out = []
    for mec, mol, moa, act, tgt, tname in rows:
        refs = db.execute("select ref_type, ref_id, ref_url from mechanism_refs where mec_id=? order by mecref_id",
                          (mec,)).fetchall()
        out.append(OrderedDict(mec_id=mec, molecule=mol, moa=moa, action=act, target=tgt, target_name=tname,
                               refs=[OrderedDict(type=a, id=b, url=c) for a, b, c in refs]))
    return out


def mechanism_rows35(x, fam_ids):
    mols = {r["chembl_id"]: r["molregno"] for r in x["T"]["molecule_dictionary"]}
    regs = {mols[c] for c in fam_ids if c in mols}
    for h in x["T"]["molecule_hierarchy"]:
        if h["molregno"] in regs and h["parent_molregno"]:
            regs.add(h["parent_molregno"])
    for h in x["T"]["molecule_hierarchy"]:
        if h["parent_molregno"] in regs:
            regs.add(h["molregno"])
    chembl_of = {v: k for k, v in mols.items()}
    tgt = {t["tid"]: t for t in x["T"]["target_dictionary"]}
    refs = defaultdict(list)
    for r in x["T"]["mechanism_refs"]:
        refs[r["mec_id"]].append(OrderedDict(type=r["ref_type"], id=r["ref_id"], url=r["ref_url"]))
    out = []
    for m in x["T"]["drug_mechanism"]:
        if m["molregno"] in regs:
            t = tgt.get(m["tid"]) or {}
            out.append(OrderedDict(mec_id=m["mec_id"], molecule=chembl_of.get(m["molregno"], f"molregno {m['molregno']}"),
                                   moa=m["mechanism_of_action"], action=m["action_type"], target=t.get("chembl_id"),
                                   target_name=t.get("pref_name"), refs=refs.get(m["mec_id"], [])))
    return sorted(out, key=lambda r: r["mec_id"])


def task_compounds():
    import literature_benchmark as lb
    ids = lc.load_identifiers()
    comp = lb.compound_of(ids)
    C, preds, covered, _ = lb.tahoe_inputs()
    keys = sorted({comp[C.treatments[t][0]] for t in range(len(C.treatments))})
    return ids, comp, C, covered, keys


def command_verify(args, log=print):
    import literature_extract as le
    plan16 = lc.load_plan()
    direction = lambda moa: le.mechanism_direction(moa, plan16)  # noqa: E731
    x = load_extract()
    version = {r["name"]: r for r in x["T"]["version"]}
    ids, comp, C, covered, keys = task_compounds()
    byk = {e["compound_key"]: e for e in ids["entries"]}
    fam = family_chembl_ids([byk[k] for k in keys])
    db = sqlite3.connect(f"file:{DB37}?mode=ro", uri=True)
    unc_keys = {comp[C.treatments[t][0]] for t in set(C.t[~covered].tolist())}
    comps, counts = [], Counter()
    staged = []
    for k in keys:
        f = fam.get(k, [])
        r37 = mechanism_rows37(db, f) if f else []
        for r in r37:
            r["direction37"] = direction(r["moa"])
        r35 = mechanism_rows35(x, f) if f else []
        staged.append((k, f) + classify_rows(r37, r35, direction))
    pmids = [str(ref["id"]) for _, _, rows, _ in staged for r in rows if r["status"] == "unverified"
             for ref in r["refs"] if ref["type"] == "PubMed" and ref["id"]]
    articles = pubmed_articles(pmids) if pmids else {}
    log(f"{len(pmids)} PubMed references checked for rows absent from ChEMBL 35")
    for k, f, rows, removed in staged:
        e = byk[k]
        aliases = sorted({a["alias"] for a in e.get("aliases", [])} | set(e["tahoe_names"]) |
                         {lc.strip_parenthesized(n) for n in e["tahoe_names"]})
        for r in rows:
            r["dated_source"] = None
            if r["status"] == "unverified" and r["target"]:
                src = dated_source(r, aliases, target_terms(db, r["target"]), articles)
                if src:
                    r["status"], r["dated_source"] = "verified_by_dated_source", src
        for r in rows:
            counts[r["status"]] += 1
            counts[("nonzero", r["status"])] += bool(r["direction37"])
        counts["removed_after_cutoff"] += len(removed)
        d, cls = compound_direction(rows, removed)
        d_strict, _ = compound_direction(rows, removed, strict=True)
        d37 = [r["direction37"] for r in rows if r["direction37"]]
        comps.append(OrderedDict(
            compound_key=k, name=e["tahoe_names"][0], chembl_id=(e.get("chembl_primary") or {}).get("chembl_id"),
            family=f, in_uncovered_population=k in unc_keys,
            direction_chembl37=float(np.mean(d37)) if d37 else 0.0, direction_verified=d,
            direction_verified_strict=d_strict, classes_verified=cls,
            rows=[OrderedDict(mec_id=r["mec_id"], molecule=r["molecule"], mechanism_of_action=r["moa"],
                              action_type=r["action"], target=r["target"], target_name=r["target_name"],
                              direction=r["direction37"], status=r["status"],
                              chembl35=None if not r["chembl35"] else OrderedDict(
                                  mec_id=r["chembl35"]["mec_id"], molecule=r["chembl35"]["molecule"],
                                  mechanism_of_action=r["chembl35"]["moa"], action_type=r["chembl35"]["action"],
                                  target=r["chembl35"]["target"], direction=r["direction35"]),
                              dated_source=r["dated_source"], chembl37_refs=r["refs"]) for r in rows],
            removed_after_cutoff=[OrderedDict(mec_id=q["mec_id"], molecule=q["molecule"], mechanism_of_action=q["moa"],
                                              action_type=q["action"], target=q["target"], direction=q["direction35"])
                                  for q in removed]))
    changed_dir = [(c["name"], r["mec_id"]) for c in comps for r in c["rows"]
                   if r["status"] == "changed" and r["direction"] != r["chembl35"]["direction"]]
    out = OrderedDict(
        format="qhl-mechanism-verification/1", created_utc=lc.utc_now(),
        cutoff=lc.CUTOFF, plan_sha256=lc.sha256_text(PLAN_PATH.read_text()),
        pinned_release=OrderedDict(
            release="ChEMBL 35", archive=x["archive"], archive_sha256=x["archive_sha256"],
            source="https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_35/",
            dump_member=x["member"], version_table=version.get("ChEMBL_35"),
            release_notes="prepared on 01/12/2024 (chembl_35_release_notes.txt)",
            ftp_file_dates="2024-12-11 (EBI FTP directory listing)"),
        compared_with="ChEMBL 37 (the release PR 16 read)",
        mapping="literature-evidence-1 plan.json evidence_types.mechanism_map, unchanged",
        summary=OrderedDict(
            compounds=len(keys), compounds_in_uncovered_population=len(unc_keys),
            chembl37_rows=sum(len(c["rows"]) for c in comps),
            verified=counts["verified"], changed=counts["changed"],
            verified_by_dated_source=counts["verified_by_dated_source"], unverified=counts["unverified"],
            removed_after_cutoff=counts["removed_after_cutoff"],
            rows_with_nonzero_direction=OrderedDict(
                (s, counts[("nonzero", s)]) for s in ("verified", "changed", "verified_by_dated_source", "unverified")),
            changed_rows_whose_direction_differs=changed_dir,
            compounds_with_nonzero_verified_direction=sum(1 for c in comps if c["direction_verified"]),
            compounds_with_nonzero_chembl37_direction=sum(1 for c in comps if c["direction_chembl37"]),
            compounds_whose_direction_differs=[c["name"] for c in comps
                                               if abs(c["direction_verified"] - c["direction_chembl37"]) > 1e-12]),
        compounds=comps)
    MECH_PATH.write_text(json.dumps(out, indent=1) + "\n")
    log(f"wrote {MECH_PATH.relative_to(ROOT)}: " + json.dumps(out["summary"], default=str)[:600])
    pot = verify_potency(x, keys, byk, unc_keys, log)
    return out, pot


def verify_potency(x, keys, byk, unc_keys, log=print):
    import literature_extract as le
    recs = [r for r in le.read_records() if r["channel"] == "chembl_potency" and r["accepted"]
            and not r.get("duplicate_of") and r["compound_key"] in set(keys)]
    acts = {a["activity_id"]: a for a in x["T"]["activities"]}
    per = OrderedDict()
    reasons = Counter()
    for k in keys:
        rs = [r for r in recs if r["compound_key"] == k]
        kept, v37 = [], []
        for r in rs:
            v37.append(r["potency_uM"])
            a = acts.get(r["chembl_activity_ids"][0])
            if a is None:
                reasons["activity absent from ChEMBL 35"] += 1
                continue
            same = (a["standard_type"] == r["potency_type"] and a["standard_relation"] == "=" and
                    a["standard_units"] == "nM" and a["standard_value"] is not None and
                    abs(float(a["standard_value"]) / 1000.0 - r["potency_uM"]) <= 1e-9 * max(1.0, r["potency_uM"]) and
                    a["doc_id"] == r["chembl_doc_id"] and not a.get("data_validity_comment") and
                    not a.get("potential_duplicate"))
            if not same:
                reasons["activity differs in ChEMBL 35"] += 1
                continue
            reasons["verified"] += 1
            kept.append(r["potency_uM"])
        if rs:
            per[k] = OrderedDict(name=byk[k]["tahoe_names"][0], records_chembl37=len(rs), verified_in_chembl35=len(kept),
                                 median_uM_chembl37=float(np.median(v37)),
                                 median_uM_verified=float(np.median(kept)) if kept else None,
                                 in_uncovered_population=k in unc_keys)
    out = OrderedDict(
        format="qhl-potency-verification/1", created_utc=lc.utc_now(),
        rule=json.loads(PLAN_PATH.read_text())["potency_verification"]["rule"],
        records=sum(v["records_chembl37"] for v in per.values()), outcome=dict(reasons),
        compounds_with_potency_chembl37=len(per),
        compounds_with_verified_potency=sum(1 for v in per.values() if v["verified_in_chembl35"]),
        compounds_whose_median_changed=[v["name"] for v in per.values()
                                        if v["median_uM_verified"] is None or
                                        abs(v["median_uM_verified"] - v["median_uM_chembl37"]) > 1e-12],
        compounds=per)
    POT_PATH.write_text(json.dumps(out, indent=1) + "\n")
    log(f"wrote {POT_PATH.relative_to(ROOT)}: {out['outcome']}; compounds with potency {out['compounds_with_potency_chembl37']}"
        f" -> {out['compounds_with_verified_potency']}")
    return out


# --------------------------------------------------------------------------- models

def lad(X, y, w, nonneg):
    """Weighted least absolute deviations with a free intercept, solved exactly with HiGHS. nonneg[j] constrains
    slope j to be >= 0; other slopes are free. A column that is zero in every row gets slope 0.

    Solved through its dual, max y'd s.t. 1'd = 0, X_j'd = 0 (free j), X_j'd <= 0 (j >= 0), |d_i| <= w_i, whose
    k + 1 constraints make dual simplex fast; the intercept and slopes are the constraints' multipliers. Strong
    duality is checked against the primal objective; on any doubt the primal LP is solved instead."""
    from scipy.optimize import linprog
    n, k = X.shape
    live = [bool(np.any(X[:, j] != 0)) for j in range(k)]
    eq = [np.ones(n)] + [X[:, j] for j in range(k) if live[j] and not nonneg[j]]
    ub = [X[:, j] for j in range(k) if live[j] and nonneg[j]]
    res = linprog(-y, A_eq=np.vstack(eq), b_eq=np.zeros(len(eq)),
                  A_ub=np.vstack(ub) if ub else None, b_ub=np.zeros(len(ub)) if ub else None,
                  bounds=np.column_stack([-w, w]), method="highs-ds")
    if res.status == 0:
        me = -np.asarray(res.eqlin.marginals)
        mu = -np.asarray(res.ineqlin.marginals) if ub else np.array([])
        beta, ie, iu = np.zeros(k), 1, 0
        for j in range(k):
            if not live[j]:
                continue
            if nonneg[j]:
                beta[j], iu = max(float(mu[iu]), 0.0), iu + 1
            else:
                beta[j], ie = float(me[ie]), ie + 1
        b = float(me[0])
        primal = float(np.sum(w * np.abs(y - b - X @ beta)))
        if abs(primal + res.fun) <= 1e-7 * max(1.0, abs(res.fun)):
            return b, beta
    return _lad_primal(X, y, w, nonneg)


def _lad_primal(X, y, w, nonneg):
    from scipy import sparse
    from scipy.optimize import linprog
    n, k = X.shape
    A = sparse.hstack([sparse.csr_matrix(np.ones((n, 1))), sparse.csr_matrix(X), sparse.identity(n, format="csr"),
                       -sparse.identity(n, format="csr")]).tocsc()
    c = np.concatenate([[0.0], np.zeros(k), w, w])
    bounds = [(None, None)]
    for j in range(k):
        if not np.any(X[:, j] != 0):
            bounds.append((0, 0))
        else:
            bounds.append((0, None) if nonneg[j] else (None, None))
    bounds += [(0, None)] * (2 * n)
    res = linprog(c, A_eq=A, b_eq=y, bounds=bounds, method="highs-ipm")
    if res.status != 0:
        raise RuntimeError(f"HiGHS did not solve the LAD fit: {res.message}")
    beta = res.x[1:k + 1].copy()
    for j in range(k):
        if nonneg[j]:
            beta[j] = max(beta[j], 0.0)
    return float(res.x[0]), beta


DP_COLS = ("a", "x_dose", "no_potency")
MODELS = OrderedDict([("DP", (DP_COLS, (False, False, False))),
                      ("DPM", (DP_COLS + ("EC",), (False, False, False, True)))])


def design(F, idx, cols, ec=None):
    return np.column_stack([(ec if (c == "EC" and ec is not None) else F[c])[idx] for c in cols])


_G = {}


def _fit_job(job):
    """job: (key, train index array, target index array, which) -> predictions for the targets."""
    key, train, targets, which, ec_name = job
    F, y, t = _G["F"], _G["y"], _G["t"]
    cnt = Counter(t[train].tolist())
    w = np.array([1.0 / cnt[v] for v in t[train]])
    out = {}
    for m in which:
        cols, nn = MODELS[m]
        ec = _G["EC"][ec_name] if ec_name else None
        b, beta = lad(design(F, train, cols, ec), y[train], w, nn)
        out[m] = (b, beta.tolist(), (b + design(F, targets, cols, ec) @ beta).tolist())
    return key, out


def _perm_job(p):
    """Shuffled-label DPM for every fold of one permutation."""
    ec = _G["EC_perm"][p]
    F, y, t = _G["F"], _G["y"], _G["t"]
    preds = []
    cols, nn = MODELS["DPM"]
    for train, targets in _G["std_jobs"]:
        cnt = Counter(t[train].tolist())
        w = np.array([1.0 / cnt[v] for v in t[train]])
        b, beta = lad(design(F, train, cols, ec), y[train], w, nn)
        preds.append((targets, b + design(F, targets, cols, ec) @ beta))
    return p, preds


class ClusterBoot:
    """Paired two-way cluster bootstrap of a treatment-macro MAE, resampling the given clusters (compounds or
    treatments) and cell lines present in the population."""

    def __init__(self, t, g_of_t, l, mask, draws, seed):
        rng = np.random.default_rng(seed)
        self.t, self.l, self.g_of_t = t, l, g_of_t
        gs = sorted({g_of_t[v] for v in set(t[mask].tolist())})
        ls = sorted(set(l[mask].tolist()))
        n_g, n_l = max(g_of_t) + 1, int(l.max()) + 1
        self.wg = np.zeros((draws, n_g))
        self.wl = np.zeros((draws, n_l))
        for b in range(draws):
            self.wg[b] = np.bincount(np.array(gs)[rng.integers(0, len(gs), len(gs))], minlength=n_g)
            self.wl[b] = np.bincount(np.array(ls)[rng.integers(0, len(ls), len(ls))], minlength=n_l)
        self.n_t = len(g_of_t)

    def point(self, err, mask):
        num = np.bincount(self.t[mask], weights=err[mask], minlength=self.n_t)
        den = np.bincount(self.t[mask], minlength=self.n_t)
        have = den > 0
        return float(np.mean(num[have] / den[have]))

    def draws(self, err, mask):
        t, l, e = self.t[mask], self.l[mask], err[mask]
        out = np.empty(len(self.wg))
        for b in range(len(self.wg)):
            w = self.wl[b][l]
            num = np.bincount(t, weights=w * e, minlength=self.n_t)
            den = np.bincount(t, weights=w, minlength=self.n_t)
            wt = self.wg[b][self.g_of_t]
            have = (den > 0) & (wt > 0)
            out[b] = np.sum(wt[have] * num[have] / den[have]) / np.sum(wt[have]) if have.any() else np.nan
        return out

    def summary(self, err, mask):
        d = self.draws(err, mask)
        d = d[~np.isnan(d)]
        return OrderedDict(value=self.point(err, mask),
                           interval_95=[float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))])


def shares(diff, mask, t, group_of_condition):
    """Each group's share of the treatment-macro gain sum_t d_t, and the treatment-macro difference without it.
    A treatment split across groups contributes to each in proportion to its conditions there."""
    idx = np.where(mask)[0]
    by_t = defaultdict(list)
    for i in idx:
        by_t[t[i]].append(i)
    d_t = {tt: float(np.mean(diff[v])) for tt, v in by_t.items()}
    total = sum(d_t.values())
    contrib = defaultdict(float)
    for tt, v in by_t.items():
        gs = Counter(group_of_condition[i] for i in v)
        for g, n in gs.items():
            contrib[g] += d_t[tt] * n / len(v)
    out = OrderedDict()
    for g in sorted(contrib, key=lambda g: contrib[g]):
        rest = mask & (np.array([group_of_condition[i] != g for i in range(len(diff))]))
        out[g] = OrderedDict(share_of_gain=contrib[g] / total if total else None,
                             contribution_pp=contrib[g] / len(d_t),
                             difference_without=float(cs_point(diff, rest, t)) if rest.any() else None,
                             conditions=int(sum(1 for i in idx if group_of_condition[i] == g)))
    return out, total / len(d_t)


def cs_point(err, mask, t):
    tt, e = t[mask], err[mask]
    n = int(t.max()) + 1
    num = np.bincount(tt, weights=e, minlength=n)
    den = np.bincount(tt, minlength=n)
    have = den > 0
    return float(np.mean(num[have] / den[have]))


def build(C, comp, keys, mech, pot):
    """Features per condition: a(dose), log10 dose, no-potency flag, and E_C for each direction source."""
    N = len(C.delta)
    ck = [comp[C.treatments[t][0]] for t in C.t]
    dose = np.array([C.treatments[t][1] for t in C.t], float)
    P = {k: (pot["compounds"].get(k) or {}).get("median_uM_verified") for k in keys}
    a = np.array([dose[i] / (dose[i] + P[ck[i]]) if P[ck[i]] else A_FALLBACK for i in range(N)])
    F = OrderedDict(a=a, x_dose=np.log10(dose / 0.5), no_potency=np.array([0.0 if P[k] else 1.0 for k in ck]))
    mc = {c["compound_key"]: c for c in mech["compounds"]}
    dirs = OrderedDict(verified=np.array([mc[k]["direction_verified"] for k in keys]),
                       verified_strict=np.array([mc[k]["direction_verified_strict"] for k in keys]),
                       chembl37=np.array([mc[k]["direction_chembl37"] for k in keys]))
    kidx = {k: j for j, k in enumerate(keys)}
    ci = np.array([kidx[k] for k in ck])
    EC = OrderedDict((name, a * d[ci]) for name, d in dirs.items())
    return F, EC, ci, dirs, P, mc, dose, ck


def command_run(args, log=print):
    import multiprocessing as mp
    plan = json.loads(PLAN_PATH.read_text())
    mech = json.loads(MECH_PATH.read_text())
    pot = json.loads(POT_PATH.read_text())
    ids, comp, C, covered, keys = task_compounds()
    N = len(C.delta)
    F, EC, ci, dirs, P, mc, dose, ck = build(C, comp, keys, mech, pot)
    unc = ~covered
    targets_all = np.where(unc)[0]
    log(f"{N:,} eligible; {len(targets_all):,} uncovered targets")
    classes = {k: tuple(mc[k]["classes_verified"]) for k in keys}
    cls_of = np.array([" + ".join(classes[k]) or "none" for k in ck], dtype=object)
    # strata
    stratum = np.empty(N, dtype=object)
    for i in targets_all:
        tr = (C.p != C.p[i]) & (C.l != C.l[i])
        same_c = tr & (ci == ci[i])
        if not same_c.any():
            stratum[i] = "compound held out entirely"
        elif (same_c & (dose == dose[i])).any():
            stratum[i] = "known compound: same dose under another Tahoe name"
        else:
            stratum[i] = "known compound: untested dose"
    # jobs
    _G.update(F=F, y=C.delta.astype(float), t=C.t, EC=EC)
    folds = defaultdict(list)
    for i in targets_all:
        folds[(int(C.p[i]), int(C.l[i]))].append(i)
    base = {key: ((C.p != key[0]) & (C.l != key[1])) for key in folds}
    jobs = []
    for key, tg in sorted(folds.items()):
        tg = np.array(tg)
        tr = np.where(base[key])[0]
        jobs.append((("standard", "verified") + key, tr, tg, ("DP", "DPM"), "verified"))
        jobs.append((("standard", "verified_strict") + key, tr, tg, ("DPM",), "verified_strict"))
        jobs.append((("standard", "chembl37") + key, tr, tg, ("DPM",), "chembl37"))
        for c in sorted(set(ci[tg].tolist())):
            sub = tg[ci[tg] == c]
            if (base[key] & (ci == c)).any():
                trc = np.where(base[key] & (ci != c))[0]
                jobs.append((("compound_held_out", "verified") + key + (c,), trc, sub, ("DP", "DPM"), "verified"))
            cl = set(classes[keys[c]])
            if cl:
                drop = np.array([bool(cl & set(classes[keys[j]])) for j in range(len(keys))])
                trc = np.where(base[key] & ~drop[ci])[0]
                jobs.append((("class_held_out", "verified") + key + (c,), trc, sub, ("DP", "DPM"), "verified"))
    log(f"{len(folds)} folds; {len(jobs)} fits")
    ctx = mp.get_context("fork")
    fits = {}
    with ctx.Pool(args.workers) as pool:
        for n, (key, out) in enumerate(pool.imap_unordered(_fit_job, jobs, chunksize=2)):
            fits[key] = out
            if n % 50 == 0:
                log(f"  {n}/{len(jobs)} fits")
    pred = defaultdict(lambda: np.full(N, np.nan))
    wC = defaultdict(list)
    for (key, tr, tg, which, ec_name) in jobs:
        out = fits[key]
        variant, src = key[0], key[1]
        for m, (b, beta, pr) in out.items():
            name = f"{variant}:{m}" if m == "DP" else f"{variant}:{m}:{src}"
            pred[name][tg] = pr
            if m == "DPM":
                wC[name].append(beta[-1])
    # standard predictions are the default for targets a variant did not refit
    for variant in ("compound_held_out", "class_held_out"):
        for m in ("DP", "DPM:verified"):
            name = f"{variant}:{m}"
            std = pred[f"standard:{m}"]
            pred[name] = np.where(np.isnan(pred[name]), std, pred[name])
    pred["M0"] = np.zeros(N)
    err = {k: np.abs(v - C.delta) for k, v in pred.items()}
    for k in err:
        assert not np.isnan(err[k][unc]).any(), k
    # bootstraps
    ncomp = len(keys)
    g_comp = np.array([ci[np.where(C.t == tt)[0][0]] for tt in range(len(C.treatments))])
    bootC = ClusterBoot(C.t, g_comp, C.l, unc, N_BOOT, SEED)
    bootT = cs.Boot(C.t, C.l, len(C.treatments), len(C.lines), N_BOOT, SEED)
    dpm, dp = "standard:DPM:verified", "standard:DP"
    diff = err[dpm] - err[dp]

    def pair(a, b, mask):
        d = err[a] - err[b]
        return OrderedDict(primary_compound_x_line=bootC.summary(d, mask),
                           secondary_treatment_x_line=cs.summary(bootT, d, mask))

    def counts(mask):
        tt = set(C.t[mask].tolist())
        ks = {ck[i] for i in np.where(mask)[0]}
        cl = Counter()
        for k in ks:
            for c in classes[k]:
                cl[c] += 1
        return OrderedDict(conditions=int(mask.sum()), treatments=len(tt), compounds=len(ks),
                           compounds_with_nonzero_verified_direction=sum(1 for k in ks if mc[k]["direction_verified"]),
                           mechanism_classes=len(cl), classes=sorted(cl),
                           plates=sorted({C.plates[p] for p in set(C.p[mask].tolist())}),
                           cell_lines=len(set(C.l[mask].tolist())))
    has_mech = np.array([bool(mc[k]["direction_verified"]) for k in ck])
    pops = OrderedDict([
        ("uncovered (all 2,152)", unc),
        ("uncovered, compound has a non-zero verified direction", unc & has_mech),
        ("uncovered, compound has no verified direction", unc & ~has_mech),
    ])
    for s in ("compound held out entirely", "known compound: untested dose",
              "known compound: same dose under another Tahoe name"):
        pops[f"uncovered, {s}"] = unc & (stratum == s)
    res_pops = OrderedDict()
    for name, mask in pops.items():
        if not mask.any():
            res_pops[name] = {"conditions": 0}
            continue
        e = OrderedDict(counts=counts(mask))
        for m in ("M0", dp, dpm):
            e[m.replace("standard:", "")] = bootC.summary(err[m], mask)
        e["DPM minus DP"] = pair(dpm, dp, mask)
        e["DPM minus M0"] = pair(dpm, "M0", mask)
        e["DP minus M0"] = pair(dp, "M0", mask)
        res_pops[name] = e
    # training variants
    variants = OrderedDict()
    for v in ("compound_held_out", "class_held_out"):
        e = OrderedDict()
        for name, mask in (("uncovered (all 2,152)", unc), ("uncovered, compound has a non-zero verified direction",
                                                           unc & has_mech)):
            e[name] = OrderedDict(DP=bootC.summary(err[f"{v}:DP"], mask), DPM=bootC.summary(err[f"{v}:DPM:verified"], mask),
                                  **{"DPM minus DP": pair(f"{v}:DPM:verified", f"{v}:DP", mask)})
        e["refitted_targets"] = int(sum(len(j[2]) for j in jobs if j[0][0] == v))
        variants[v] = e
    sens = OrderedDict(
        verified_rows_only=pair("standard:DPM:verified_strict", dp, unc),
        pr16_chembl37_directions_unverified=pair("standard:DPM:chembl37", dp, unc))
    # influence
    comp_name = {k: (mc[k]["name"]) for k in keys}
    by_comp, tot = shares(diff, unc, C.t, np.array([comp_name[k] for k in ck], dtype=object))
    by_class, _ = shares(diff, unc, C.t, cls_of)
    plate_name = np.array([C.plates[p] for p in C.p], dtype=object)
    by_plate, _ = shares(diff, unc, C.t, plate_name)
    # amendment 1: one row per plate, and the plate-concentration note
    plate_rows = OrderedDict()
    for P in sorted(set(plate_name[unc].tolist())):
        m = unc & (plate_name == P)
        ks = {ck[i] for i in np.where(m)[0]}
        plate_rows[P] = OrderedDict(
            conditions=int(m.sum()), compounds=len(ks),
            compounds_with_verified_direction=sum(1 for k in ks if mc[k]["direction_verified"]),
            DP_mae_pp=bootC.point(err[dp], m), DPM_mae_pp=bootC.point(err[dpm], m),
            DPM_minus_DP_pp=bootC.summary(diff, m), share_of_total_gain=by_plate[P]["share_of_gain"])
    per_plate = OrderedDict(
        rows=plate_rows,
        both_plates_improved=bool(all(v["DPM_minus_DP_pp"]["value"] < 0 for v in plate_rows.values())),
        note=json.loads((EXP / "amendment-1.json").read_text())["added"]["plate_concentration_note"])
    # amendment 1: the unknown-drug population and the held-out parents that carry a verified direction
    ho = unc & (stratum == "compound held out entirely")
    ho_keys = sorted({ck[i] for i in np.where(ho)[0]}, key=lambda k: comp_name[k].lower())
    unknown_drug = OrderedDict(
        population="uncovered, compound held out entirely",
        held_out_parent_compounds=len(ho_keys),
        held_out_parents_with_verified_direction=sum(1 for k in ho_keys if mc[k]["direction_verified"]),
        parents_with_verified_direction=[OrderedDict(name=comp_name[k], direction=mc[k]["direction_verified"],
                                                     classes=list(classes[k]),
                                                     conditions=int(np.sum(ho & (ci == keys.index(k)))))
                                         for k in ho_keys if mc[k]["direction_verified"]],
        parents_without=[comp_name[k] for k in ho_keys if not mc[k]["direction_verified"]])
    # shuffled labels
    rng = np.random.default_rng(SEED)
    perms = [rng.permutation(ncomp) for _ in range(args.permutations)]
    _G["EC_perm"] = [F["a"] * dirs["verified"][pm][ci] for pm in perms]
    _G["std_jobs"] = [(j[1], j[2]) for j in jobs if j[0][0] == "standard" and j[0][1] == "verified"]
    perm_pop = {name: np.full(args.permutations, np.nan) for name, mask in pops.items() if mask.any()}
    log(f"{args.permutations} shuffled-label permutations x {len(_G['std_jobs'])} folds")
    with ctx.Pool(args.workers) as pool:
        for n, (p, preds) in enumerate(pool.imap_unordered(_perm_job, range(args.permutations))):
            pr = np.full(N, np.nan)
            for tg, v in preds:
                pr[tg] = v
            d_perm = np.abs(pr - C.delta) - err[dp]
            for name in perm_pop:
                perm_pop[name][p] = cs_point(d_perm, pops[name], C.t)
            if n % 25 == 0:
                log(f"  {n}/{args.permutations} permutations")
    perm_vals = perm_pop["uncovered (all 2,152)"]
    obs = cs_point(diff, unc, C.t)
    p_perm = (1 + int(np.sum(perm_vals <= obs + 1e-15))) / (1 + len(perm_vals))
    for name, vals in perm_pop.items():
        o = cs_point(diff, pops[name], C.t)
        res_pops[name]["shuffled_labels"] = OrderedDict(
            observed_DPM_minus_DP=o, shuffled_mean=float(np.mean(vals)),
            shuffled_95_range=[float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))],
            p_one_sided=(1 + int(np.sum(vals <= o + 1e-15))) / (1 + len(vals)))
    shuffled = OrderedDict(
        permutations=len(perm_vals), rule=plan["models"]["DPM_shuffled"],
        observed_DPM_minus_DP=obs, shuffled_mean=float(np.mean(perm_vals)),
        shuffled_95_range=[float(np.percentile(perm_vals, 2.5)), float(np.percentile(perm_vals, 97.5))],
        shuffled_min=float(np.min(perm_vals)), p_one_sided=p_perm)
    LOCAL.mkdir(parents=True, exist_ok=True)
    np.save(LOCAL / "shuffled_DPM_minus_DP.npy", perm_vals)
    # weights
    wsum = OrderedDict((k, OrderedDict(median=float(np.median(v)), min=float(np.min(v)), max=float(np.max(v)),
                                       fits=len(v), fits_nonzero=int(np.sum(np.array(v) > 1e-9))))
                       for k, v in wC.items())
    # decision
    main = res_pops["uncovered (all 2,152)"]["DPM minus DP"]["primary_compound_x_line"]
    top_c = next(iter(by_comp.items()))
    top_cl = next(iter(by_class.items()))
    top_p = next(iter(by_plate.items()))
    n_cls = res_pops["uncovered, compound has a non-zero verified direction"]["counts"]["mechanism_classes"] \
        if res_pops["uncovered, compound has a non-zero verified direction"].get("counts") else 0
    clsv = variants["class_held_out"]["uncovered (all 2,152)"]["DPM minus DP"]["primary_compound_x_line"]["value"]
    crit = OrderedDict([
        ("1_gain_at_least_0.10_pp_and_interval_below_0",
         OrderedDict(passed=bool(main["value"] <= -MIN_GAIN_PP and main["interval_95"][1] < 0),
                     value=main["value"], interval_95=main["interval_95"])),
        ("2_beats_shuffled_labels_p_below_0.05", OrderedDict(passed=bool(p_perm < 0.05), p=p_perm)),
        ("3_at_least_3_mechanism_classes", OrderedDict(passed=bool(n_cls >= 3), classes=n_cls)),
        ("4_no_single_compound_class_or_plate_supplies_over_half",
         OrderedDict(passed=bool(all(v[1]["share_of_gain"] is not None and v[1]["share_of_gain"] <= 0.5 and
                                     v[1]["difference_without"] is not None and v[1]["difference_without"] < 0
                                     for v in (top_c, top_cl, top_p))),
                     largest_compound={"name": top_c[0], **top_c[1]}, largest_class={"name": top_cl[0], **top_cl[1]},
                     largest_plate={"name": top_p[0], **top_p[1]})),
        ("5_gain_survives_class_held_out_training", OrderedDict(passed=bool(clsv < 0), value=clsv)),
    ])
    ok = all(v["passed"] for v in crit.values())
    decision = OrderedDict(
        verdict="justifies an independent test" if ok else "does not justify an independent test now",
        failed=[k for k, v in crit.items() if not v["passed"]], criteria=crit, rule=plan["decision"])
    result = OrderedDict(
        format="qhl-mechanism-check-result/1", status=STATUS, created_utc=lc.utc_now(),
        plan_sha256=lc.sha256_text(PLAN_PATH.read_text()),
        amendment_1_sha256=lc.sha256_text((EXP / "amendment-1.json").read_text()),
        mechanism_verification_sha256=lc.sha256_text(MECH_PATH.read_text()),
        potency_verification_sha256=lc.sha256_text(POT_PATH.read_text()),
        question=plan["question"],
        verification=OrderedDict(mechanism=mech["summary"], potency=OrderedDict(
            (k, pot[k]) for k in ("records", "outcome", "compounds_with_potency_chembl37",
                                  "compounds_with_verified_potency", "compounds_whose_median_changed"))),
        decision=decision, populations=res_pops, per_plate=per_plate, unknown_drug_goal=unknown_drug,
        training_variants=variants, sensitivity=sens, shuffled_labels=shuffled,
        influence=OrderedDict(total_gain_pp=tot, by_compound=by_comp, by_mechanism_class=by_class, by_plate=by_plate,
                              reading="share_of_gain: the group's part of the treatment-macro DPM minus DP difference "
                                      "(negative = it worked against the gain); difference_without: DPM minus DP "
                                      "with the group's conditions removed (no refit)"),
        mechanism_weight_w_C=wsum,
        folds=len(folds), fits=len(jobs))
    RESULT_PATH.write_text(json.dumps(result, indent=1, default=float) + "\n")
    RESULT_MD.write_text(markdown(result))
    write_local(C, pred, unc, stratum, ck, comp_name)
    log(f"decision: {decision['verdict']}; DPM-DP {main['value']:+.3f} ({main['interval_95'][0]:+.3f} to "
        f"{main['interval_95'][1]:+.3f}); shuffle p {p_perm:.3f}; failed {decision['failed']}")
    return result


def write_local(C, pred, unc, stratum, ck, comp_name):
    rows = []
    for i in np.where(unc)[0]:
        rows.append(OrderedDict(i=int(i), drug=C.treatments[C.t[i]][0], dose_uM=C.treatments[C.t[i]][1],
                                compound=comp_name[ck[i]], plate=C.plates[C.p[i]], line=C.lines[C.l[i]],
                                stratum=stratum[i], measured=float(C.delta[i]),
                                **{k: float(v[i]) for k, v in pred.items()}))
    LOCAL.mkdir(parents=True, exist_ok=True)
    with gzip.open(LOCAL / "predictions.json.gz", "wt") as fh:
        json.dump(rows, fh)


# --------------------------------------------------------------------------- report

def _iv(s, d=3):
    lo, hi = s["interval_95"]
    return f"{s['value']:+.{d}f} ({lo:+.{d}f} to {hi:+.{d}f})"


def markdown(r):
    L = []
    v = r["verification"]["mechanism"]
    pv = r["verification"]["potency"]
    dec = r["decision"]
    L.append("# Mechanism check: does verified mechanism add to dose and potency?\n")
    L.append(f"_{r['status']}_\n")
    L.append(f"**Decision: {dec['verdict']}.**" + (f" Failed: {', '.join(dec['failed'])}." if dec["failed"] else "")
             + "\n")
    L.append("## Verification against ChEMBL 35 (prepared 2024-12-01)\n")
    L.append(f"ChEMBL 37 mechanism rows for the {v['compounds']} task compounds: {v['chembl37_rows']}. "
             f"Verified {v['verified']}, changed {v['changed']}, verified by a dated source "
             f"{v['verified_by_dated_source']}, unverified {v['unverified']}; ChEMBL 35 rows dropped later: "
             f"{v['removed_after_cutoff']}.\n")
    nz = v["rows_with_nonzero_direction"]
    L.append(f"Rows with a non-zero mapped direction: " + ", ".join(f"{k} {n}" for k, n in nz.items()) + ".\n")
    L.append(f"Potency: {pv['records']} IC50/GI50 records; " + ", ".join(f"{k} {n}" for k, n in pv["outcome"].items())
             + f". Compounds with potency {pv['compounds_with_potency_chembl37']} -> "
               f"{pv['compounds_with_verified_potency']}.\n")
    L.append("## The 2,152 conditions without drug-and-dose training support\n")
    L.append("Treatment-macro MAE in pp; intervals resample compounds and cell lines (primary).\n")
    L.append("| Population | Conditions | Compounds | Classes | Plates | M0 | DP | DPM | DPM - DP | DPM - DP (treatment x line) |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for name, e in r["populations"].items():
        if not e.get("counts"):
            continue
        c = e["counts"]
        L.append(f"| {name} | {c['conditions']:,} | {c['compounds']} | {c['mechanism_classes']} | {len(c['plates'])} | "
                 f"{e['M0']['value']:.3f} | {e['DP']['value']:.3f} | {e['DPM:verified']['value']:.3f} | "
                 f"{_iv(e['DPM minus DP']['primary_compound_x_line'])} | "
                 f"{_iv(e['DPM minus DP']['secondary_treatment_x_line'])} |")
    s = r["shuffled_labels"]
    L.append(f"\nShuffled mechanism labels ({s['permutations']} permutations): DPM - DP {s['observed_DPM_minus_DP']:+.3f} "
             f"observed vs {s['shuffled_mean']:+.3f} mean shuffled (95% range {s['shuffled_95_range'][0]:+.3f} to "
             f"{s['shuffled_95_range'][1]:+.3f}); one-sided p = {s['p_one_sided']:.3f}.\n")
    L.append("Shuffled labels within each population (same permutations; descriptive, amendment 1):\n")
    L.append("| Population | Observed DPM - DP | Shuffled mean | Shuffled 95% range | p |")
    L.append("|---|---|---|---|---|")
    for name, e in r["populations"].items():
        sl = e.get("shuffled_labels")
        if sl:
            L.append(f"| {name} | {sl['observed_DPM_minus_DP']:+.3f} | {sl['shuffled_mean']:+.3f} | "
                     f"{sl['shuffled_95_range'][0]:+.3f} to {sl['shuffled_95_range'][1]:+.3f} | {sl['p_one_sided']:.3f} |")
    u = r["unknown_drug_goal"]
    e = r["populations"].get("uncovered, " + "compound held out entirely", {})
    L.append("\n## Unknown drugs: the conditions whose parent compound was absent from training\n")
    if e.get("counts"):
        c = e["counts"]
        L.append(f"{c['conditions']:,} conditions, {u['held_out_parent_compounds']} held-out parent compounds, "
                 f"{len(c['plates'])} plate(s), {c['cell_lines']} cell lines. Of the held-out parents, "
                 f"**{u['held_out_parents_with_verified_direction']}** carry a non-zero verified mechanism direction"
                 + (": " + "; ".join(f"{p['name']} ({', '.join(p['classes']) or 'no class'}, direction "
                                     f"{p['direction']:+g}, {p['conditions']} conditions)"
                                     for p in u["parents_with_verified_direction"]) if u["parents_with_verified_direction"]
                    else "") + ".\n")
        L.append(f"- M0 {e['M0']['value']:.3f}; DP {e['DP']['value']:.3f}; DPM {e['DPM:verified']['value']:.3f} pp")
        L.append(f"- DPM - DP {_iv(e['DPM minus DP']['primary_compound_x_line'])} (compounds x lines); "
                 f"{_iv(e['DPM minus DP']['secondary_treatment_x_line'])} (treatments x lines)")
        L.append(f"- DPM - M0 {_iv(e['DPM minus M0']['primary_compound_x_line'])}; "
                 f"DP - M0 {_iv(e['DP minus M0']['primary_compound_x_line'])}")
        sl = e.get("shuffled_labels")
        if sl:
            L.append(f"- shuffled labels: p = {sl['p_one_sided']:.3f}")
        L.append("")
    L.append("Known parent compounds are reported apart: 'known compound: untested dose' (known parent, new dose) and "
             "'known compound: same dose under another Tahoe name' (known parent, same dose) in the table above.\n")
    pp = r["per_plate"]
    L.append("## One row per plate\n")
    L.append("| Plate | Conditions | Compounds | With verified direction | DP MAE | DPM MAE | DPM - DP (pp) | "
             "Share of total gain (unrounded) |")
    L.append("|---|---|---|---|---|---|---|---|")
    for P, row in pp["rows"].items():
        sh = row["share_of_total_gain"]
        L.append(f"| {P} | {row['conditions']:,} | {row['compounds']} | {row['compounds_with_verified_direction']} | "
                 f"{row['DP_mae_pp']:.3f} | {row['DPM_mae_pp']:.3f} | {_iv(row['DPM_minus_DP_pp'])} | "
                 f"{'—' if sh is None else repr(sh)} |")
    c4 = r["decision"]["criteria"]["4_no_single_compound_class_or_plate_supplies_over_half"]
    L.append(f"\n{pp['note']}\n")
    L.append(f"- Both plates improved separately: **{'yes' if pp['both_plates_improved'] else 'no'}**")
    L.append(f"- Criterion 4 (no compound, class or plate over half of the gain): "
             f"**{'pass' if c4['passed'] else 'fail'}**\n")
    L.append("## Where the gain comes from\n")
    for kind in ("by_compound", "by_mechanism_class", "by_plate"):
        L.append(f"**{kind.replace('_', ' ')}**\n")
        L.append("| Group | Conditions | Share of gain | DPM - DP without it |")
        L.append("|---|---|---|---|")
        for g, e in list(r["influence"][kind].items())[:8]:
            sh = "—" if e["share_of_gain"] is None else f"{e['share_of_gain']:.0%}"
            dw = "—" if e["difference_without"] is None else f"{e['difference_without']:+.3f}"
            L.append(f"| {g} | {e['conditions']:,} | {sh} | {dw} |")
        L.append("")
    L.append("## Training variants\n")
    for vname, e in r["training_variants"].items():
        a = e["uncovered (all 2,152)"]["DPM minus DP"]["primary_compound_x_line"]
        b = e["uncovered, compound has a non-zero verified direction"]["DPM minus DP"]["primary_compound_x_line"]
        L.append(f"- {vname.replace('_', ' ')} ({e['refitted_targets']:,} targets refitted): DPM - DP {_iv(a)} on all "
                 f"2,152; {_iv(b)} where the compound has a verified direction")
    sn = r["sensitivity"]
    L.append(f"- verified rows only: {_iv(sn['verified_rows_only']['primary_compound_x_line'])}")
    L.append(f"- PR 16's ChEMBL 37 directions (unverified): "
             f"{_iv(sn['pr16_chembl37_directions_unverified']['primary_compound_x_line'])}\n")
    L.append("## Decision criteria (plan.json)\n")
    for k, c in dec["criteria"].items():
        L.append(f"- {'pass' if c['passed'] else 'FAIL'}: {k.replace('_', ' ')}")
    L.append("")
    return "\n".join(L) + "\n"


POSTHOC_PATH = EXP / "posthoc-held-out-split.json"


def command_held_out_split(args, log=print):
    """Post-run, descriptive (not in plan.json or amendment 1): the 1,874 held-out-parent conditions split by
    whether the parent carries a verified mechanism direction, from the registered run's local predictions."""
    ids, comp, C, covered, keys = task_compounds()
    mech = json.loads(MECH_PATH.read_text())
    has_dir = {c["compound_key"]: bool(c["direction_verified"]) for c in mech["compounds"]}
    with gzip.open(LOCAL / "predictions.json.gz", "rt") as fh:
        rows = json.load(fh)
    N = len(C.delta)
    dp, dpm, held = np.full(N, np.nan), np.full(N, np.nan), np.zeros(N, bool)
    for r in rows:
        dp[r["i"]], dpm[r["i"]] = r["standard:DP"], r["standard:DPM:verified"]
        held[r["i"]] = r["stratum"] == "compound held out entirely"
    unc = ~covered
    ck = [comp[C.treatments[t][0]] for t in C.t]
    kidx = {k: j for j, k in enumerate(keys)}
    ci = np.array([kidx[k] for k in ck])
    g = np.array([ci[np.where(C.t == tt)[0][0]] for tt in range(len(C.treatments))])
    boot = ClusterBoot(C.t, g, C.l, unc, N_BOOT, SEED)
    d = np.where(unc, np.abs(dpm - C.delta) - np.abs(dp - C.delta), 0.0)
    hd = np.array([has_dir[k] for k in ck])
    out = OrderedDict(
        status="Post-run descriptive: computed after the registered run from its saved predictions; not part of "
               "plan.json or amendment 1 and not used by the decision.",
        result_sha256=lc.sha256_text(RESULT_PATH.read_text()), groups=OrderedDict())
    for label, m in (("held-out parent with a verified direction", unc & held & hd),
                     ("held-out parent without a verified direction", unc & held & ~hd)):
        out["groups"][label] = OrderedDict(
            conditions=int(m.sum()), treatments=len(set(C.t[m].tolist())), compounds=len({ck[i] for i in np.where(m)[0]}),
            M0=boot.point(np.abs(C.delta), m), DP=boot.point(np.abs(dp - C.delta), m),
            DPM=boot.point(np.abs(dpm - C.delta), m), DPM_minus_DP=boot.summary(d, m))
    POSTHOC_PATH.write_text(json.dumps(out, indent=1, default=float) + "\n")
    for k, v in out["groups"].items():
        s = v["DPM_minus_DP"]
        log(f"{k}: {v['conditions']} conditions, {v['compounds']} compounds; DPM - DP {s['value']:+.3f} "
            f"({s['interval_95'][0]:+.3f} to {s['interval_95'][1]:+.3f})")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("extract")
    sub.add_parser("verify")
    sub.add_parser("held-out-split")
    r = sub.add_parser("run")
    r.add_argument("--workers", type=int, default=4)
    r.add_argument("--permutations", type=int, default=N_PERM)
    args = ap.parse_args(argv)
    {"extract": command_extract, "verify": command_verify, "run": command_run,
     "held-out-split": command_held_out_split}[args.cmd](args)


if __name__ == "__main__":
    main()
