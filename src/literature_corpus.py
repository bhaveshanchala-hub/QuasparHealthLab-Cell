#!/usr/bin/env python3
"""Literature corpus for the 131 Tahoe cell-state compounds: identifiers, search, freeze and full texts.

    python src/literature_corpus.py identifiers     # Tahoe structures -> ChEMBL parents, salt families, aliases
    python src/literature_corpus.py search          # PubMed + Europe PMC queries, ChEMBL document links (network)
    python src/literature_corpus.py freeze          # dates, exclusions, open access; the frozen eligible corpus
    python src/literature_corpus.py fulltext        # Europe PMC open-access XML for the prespecified subset

Rules come from experiments/literature-evidence-1/plan.json, committed before any search. The corpus is
frozen at Tahoe-100M's first public release: a record is eligible only if every source dates it on or before
2025-02-19. Records that reuse Tahoe measurements, the reserved sci-Plex 3 study and the CTRP papers are
excluded and never read.

Committed (public identifiers and aggregates): ``identifiers.json`` and ``corpus.json`` in
experiments/literature-evidence-1/. Local only (.data-cache/literature-evidence-1/): raw search responses,
abstracts and full-text XML.

Searches send compound names and aliases to NCBI and EMBL-EBI. They never send uploaded or private data.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import sqlite3
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, OrderedDict, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

EXP_DIR = ROOT / "experiments" / "literature-evidence-1"
PLAN_PATH = EXP_DIR / "plan.json"
IDENTIFIERS_PATH = EXP_DIR / "identifiers.json"
CORPUS_PATH = EXP_DIR / "corpus.json"
LOCAL = ROOT / ".data-cache" / "literature-evidence-1"
RAW_DIR = LOCAL / "search"
FULLTEXT_PATH = EXP_DIR / "fulltext_selection.json"
CORPUS_LOCAL = LOCAL / "corpus.jsonl.gz"
FULLTEXT_DIR = LOCAL / "fulltext"
CHECKPOINT = ROOT / "experiments" / "tahoe-cell-state-1" / "frozen-checkpoint.json"

CUTOFF = "2025-02-19"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
USER_AGENT = "qhl-literature-corpus/1 (research use)"
SYN_TYPES = ("INN", "USAN", "BAN", "JAN", "FDA", "RESEARCH_CODE", "OTHER")      # amendment 1: no TRADE_NAME
OUTSIDE_SALT_WORDS = ("sodium", "hydrochloride", "sulfate", "dimesylate", "diammonium")
RESERVED_PMIDS = {"31806696": "RESERVED_SCIPLEX", "23993096": "RESERVED_CTRP", "26482930": "RESERVED_CTRP",
                  "26656090": "RESERVED_CTRP"}
TAHOE_PATTERN = re.compile(r"tahoe[- ]?100m|tahoe therapeutics|vevo therapeutics|2025\.02\.20\.639398", re.I)
SCIPLEX_PATTERN = re.compile(r"sci-?plex", re.I)
CTRP_PATTERN = re.compile(r"(?i:cancer therapeutics response portal)|\bCTRP(?:v2)?\b")
REVIEW_TYPES = ("review", "systematic review", "meta-analysis", "systematic-review")
NOT_ORIGINAL_TYPES = ("editorial", "comment", "news", "erratum", "published erratum", "retraction of publication",
                      "retraction notice", "guideline", "practice guideline", "clinical trial protocol",
                      "biography", "historical article", "interview", "lecture", "portrait")
RETRACTED_TYPES = ("retracted publication",)
FULLTEXT_PER_COMPOUND = 8
FULLTEXT_TERMS = re.compile(r"flow cytometr|propidium iodide|\bPI[- ]stain|\bEdU\b|\bBrdU\b|cell[- ]cycle distribution",
                            re.I)


def utc_now():
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def load_plan(path=PLAN_PATH):
    plan = json.loads(Path(path).read_text())
    assert plan["format"] == "qhl-literature-evidence-plan/1", plan.get("format")
    assert plan["cutoff"]["eligible_if_available_on_or_before"] == CUTOFF
    return plan


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


# --------------------------------------------------------------------------- identifiers

def tahoe_drugs(path=CHECKPOINT):
    return sorted({t["drug"] for t in json.loads(Path(path).read_text())["treatments"]})


def strip_parenthesized(name: str) -> str:
    """Drop a trailing parenthesized salt or hydrate group ('Docetaxel (trihydrate)'); keep leading
    descriptors such as '(R)-' (amendment 1)."""
    return re.sub(r"\s+", " ", re.sub(r"\s*\([^)]*\)\s*$", "", name)).strip()


def name_variants(name: str):
    """The Tahoe name without parenthesized salt/hydrate words, and without a trailing salt word."""
    base = strip_parenthesized(name)
    out = [base]
    words = base.split()
    if len(words) > 1 and words[-1].lower() in OUTSIDE_SALT_WORDS:
        out.append(" ".join(words[:-1]))
    if len(words) > 1 and words[0].lower() in OUTSIDE_SALT_WORDS and words[0].lower() != "sodium":
        out.append(" ".join(words[1:]))
    return out


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", (s or "").lower())


def keep_alias(alias: str, ambiguity) -> bool:
    a = (alias or "").strip()
    if not a or len(a) > 60 or re.search(r"[\[\]{}(),;]", a):
        return False
    if a.lower() in ambiguity or norm(a) in {norm(x) for x in ambiguity}:
        return False
    if " component of " in f" {a.lower()} ":
        return False
    if len(a) < 5 and not (re.search(r"\d", a) and re.search(r"[A-Za-z]", a)):
        return False
    if re.fullmatch(r"[\d\s.-]+", a):
        return False
    return True


def choose_primary(tahoe_key, names, parents, synonyms):
    """Primary ChEMBL parent (amendment 1). parents: dicts with molregno, chembl_id, pref_name, inchikey, docs;
    synonyms: molregno -> normalized synonyms of the parent's family. Rules in order:
    (a) a named parent whose preferred name matches a Tahoe name; (b) a named parent with the Tahoe structure's
    full InChIKey; (c) a named parent with a Tahoe name among its synonyms; (d) the named parent with the most
    ChEMBL documents; (e) the parent with the most documents."""
    wanted = {norm(n) for n in names}
    named = [p for p in parents if p["pref_name"]]
    for rule, pool, test in (
            ("preferred name match", named, lambda p: norm(p["pref_name"]) in wanted),
            ("full InChIKey match", named, lambda p: p["inchikey"] == tahoe_key),
            ("synonym match", named, lambda p: bool(wanted & synonyms.get(p["molregno"], set()))),
            ("named parent with most ChEMBL documents", named, None),
            ("parent with most ChEMBL documents", parents, None)):
        cands = pool if test is None else [p for p in pool if test(p)]
        if cands:
            best = sorted(cands, key=lambda p: (-p["docs"], p["molregno"]))[0]
            return best, rule
    return None, "no ChEMBL parent"


def evidence_family(primary, parents):
    """The primary parent's salt family, plus unnamed registrations of the same connectivity whose stereo layer
    is undefined (amendment 1). Named stereoisomers are excluded."""
    fam = set(primary["family"])
    for p in parents:
        if p is not primary and not p["pref_name"] and (p["inchikey"] or "")[15:25] == "UHFFFAOYSA":
            fam |= set(p["family"])
    return sorted(fam)


def build_identifiers(log=print):
    import chembl_index as ci
    import pyarrow.parquet as pq
    import tahoe_release as tr
    plan = load_plan()
    amendment = json.loads((EXP_DIR / "amendment-1.json").read_text())
    ambiguity = {a.lower() for a in plan["compounds"]["ambiguity_list"]}
    ambiguity |= {a.lower() for a in amendment["changes"]["ambiguity_additions"]["terms"]}
    drugs = tahoe_drugs()
    meta = {r["drug"].strip(): r for r in pq.read_table(tr.META_DIR / "drug_metadata.parquet").to_pylist()}
    idx = sqlite3.connect(f"file:{ci.INDEX_DB}?mode=ro", uri=True)
    db = sqlite3.connect(f"file:{ci.SOURCE_DB}?mode=ro", uri=True)
    compounds = OrderedDict()
    for d in drugs:
        m = meta[d]
        key = ci.parent_inchikey(m.get("canonical_smiles") or "")
        conn = key[:14] if key else None
        entry = compounds.setdefault(conn or f"NOSTRUCT:{d}", OrderedDict(
            compound_key=conn or f"NOSTRUCT:{d}", tahoe_names=[], tahoe_inchikey=key, pubchem_cid=m.get("pubchem_cid"),
            canonical_smiles=m.get("canonical_smiles")))
        entry["tahoe_names"].append(d)
    for conn, entry in compounds.items():
        names = [v for n in entry["tahoe_names"] for v in name_variants(n)]
        parents = []
        if not conn.startswith("NOSTRUCT:"):
            for pm, pc in idx.execute("select distinct parent_molregno, parent_chembl_id from molecules "
                                      "where connectivity=? and parent_molregno is not null", (conn,)):
                pref = db.execute("select pref_name from molecule_dictionary where molregno=?", (pm,)).fetchone()
                ik = db.execute("select standard_inchi_key from compound_structures where molregno=?", (pm,)).fetchone()
                fam = [r[0] for r in db.execute("select molregno from molecule_hierarchy where parent_molregno=?", (pm,))]
                fam = sorted(set(fam) | {pm})
                q = ",".join(map(str, fam))
                docs = db.execute(f"select count(distinct doc_id) from activities where molregno in ({q})").fetchone()[0]
                parents.append(dict(molregno=pm, chembl_id=pc, pref_name=pref[0] if pref else None,
                                    inchikey=ik[0] if ik else None, family=fam, docs=docs))
        synonyms = {}
        for p in parents:
            q = ",".join(map(str, p["family"]))
            synonyms[p["molregno"]] = {norm(r[0]) for r in db.execute(
                f"select synonyms from molecule_synonyms where molregno in ({q})")}
        primary, rule = choose_primary(entry["tahoe_inchikey"], names, parents, synonyms)
        if primary:
            primary = dict(primary, family=evidence_family(primary, parents))
        aliases, dropped = OrderedDict(), []
        for n in names:
            if keep_alias(n, ambiguity):
                aliases.setdefault(n.lower(), ("TAHOE_NAME", n))
        mech = []
        if primary:
            if primary["pref_name"] and keep_alias(primary["pref_name"], ambiguity):
                aliases.setdefault(primary["pref_name"].lower(), ("PREF_NAME", primary["pref_name"].title()))
            q = ",".join(map(str, primary["family"]))
            for syn, typ in db.execute(f"select distinct synonyms, syn_type from molecule_synonyms where molregno in ({q}) "
                                       "order by syn_type, synonyms"):
                if typ not in SYN_TYPES:
                    continue
                if keep_alias(syn, ambiguity):
                    aliases.setdefault(syn.lower(), (typ, syn))
                else:
                    dropped.append([typ, syn])
            for moa, act, tname, ttype, mref in db.execute(
                    f"select dm.mechanism_of_action, dm.action_type, td.pref_name, td.target_type, dm.mec_id "
                    f"from drug_mechanism dm left join target_dictionary td on td.tid=dm.tid "
                    f"where dm.molregno in ({q}) order by dm.mec_id"):
                mech.append(OrderedDict(mechanism_of_action=moa, action_type=act, target=tname, target_type=ttype,
                                        mec_id=mref))
        entry["chembl_primary"] = None if not primary else OrderedDict(
            molregno=primary["molregno"], chembl_id=primary["chembl_id"], pref_name=primary["pref_name"],
            standard_inchikey=primary["inchikey"], family_molregnos=primary["family"], documents=primary["docs"],
            rule=rule)
        entry["chembl_other_parents"] = [OrderedDict(chembl_id=p["chembl_id"], pref_name=p["pref_name"],
                                                     standard_inchikey=p["inchikey"], documents=p["docs"])
                                         for p in parents if not primary or p["molregno"] != primary["molregno"]]
        entry["aliases"] = [OrderedDict(alias=v[1], type=v[0]) for v in aliases.values()]
        entry["aliases_dropped"] = dropped
        entry["mechanisms"] = mech
        log(f"{conn}  {entry['tahoe_names'][0]:<40} {rule:<24} {len(aliases):>3} aliases")
    out = OrderedDict(
        format="qhl-literature-identifiers/1", created=utc_now(),
        source="Tahoe-100M drug_metadata.parquet (canonical SMILES, PubChem CID) at revision "
               "349e2a55f5538a3e73b32a06c6bdd8e9e87011e8; ChEMBL 37 (CC BY-SA 3.0) molecule_hierarchy, "
               "compound_structures, molecule_synonyms, drug_mechanism",
        rules=plan["compounds"], drugs=len(drugs), compounds=len(compounds),
        compounds_without_chembl_parent=[e["tahoe_names"] for e in compounds.values() if not e["chembl_primary"]],
        entries=list(compounds.values()))
    IDENTIFIERS_PATH.write_text(json.dumps(out, indent=1) + "\n")
    log(f"wrote {IDENTIFIERS_PATH.relative_to(ROOT)}: {len(drugs)} drugs, {len(compounds)} compounds")
    return out


def load_identifiers(path=IDENTIFIERS_PATH):
    return json.loads(Path(path).read_text())


# --------------------------------------------------------------------------- network

def http(url, data=None, tries=6, timeout=120):
    body = urllib.parse.urlencode(data).encode() if data is not None else None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=body, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            code = getattr(e, "code", None)
            if code == 404:
                raise
            if i == tries - 1:
                raise
            time.sleep(min(60, 2 ** i * 2))


def cell_cycle_terms(plan):
    return plan["search"]["cell_cycle_terms"]


def quote(s):
    return '"' + s.replace('"', " ") + '"'


def epmc_query(aliases, terms):
    a = " OR ".join(f"TITLE:{quote(x)} OR ABSTRACT:{quote(x)} OR KW:{quote(x)}" for x in aliases)
    t = " OR ".join(f"TITLE:{quote(x)} OR ABSTRACT:{quote(x)} OR KW:{quote(x)}" for x in terms)
    return (f"({a}) AND ({t}) AND FIRST_PDATE:[1800-01-01 TO {CUTOFF}] AND (SRC:MED OR SRC:PMC OR SRC:PPR)")


def pubmed_query(aliases, terms):
    a = " OR ".join(f"{quote(x)}[tiab]" for x in aliases)
    t = " OR ".join(f"{quote(x)}[tiab]" for x in terms) + ' OR "Cell Cycle"[mh]'
    return f'({a}) AND ({t}) AND ("1800/01/01"[edat] : "{CUTOFF.replace("-", "/")}"[edat])'


KEEP_FIELDS = ("id", "source", "pmid", "pmcid", "doi", "title", "abstractText", "pubYear", "pubTypeList",
               "firstPublicationDate", "electronicPublicationDate", "firstIndexDate", "isOpenAccess", "inEPMC",
               "keywordList", "fullTextIdList")


def slim(r):
    out = {k: r[k] for k in KEEP_FIELDS if k in r}
    j = (r.get("journalInfo") or {}).get("journal", {})
    out["journalInfo"] = {"journal": {"title": j.get("title")}} if j else None
    return out


def epmc_search(query, page_size=1000, log=None):
    out, cursor, hits = [], "*", None
    while True:
        raw = http(f"{EPMC}/searchPOST", data={"query": query, "format": "json", "resultType": "core",
                                               "pageSize": page_size, "cursorMark": cursor})
        r = json.loads(raw)
        hits = r.get("hitCount", 0)
        res = r.get("resultList", {}).get("result", [])
        out.extend(slim(x) for x in res)
        nxt = r.get("nextCursorMark")
        if not res or not nxt or nxt == cursor or len(out) >= hits:
            break
        cursor = nxt
        time.sleep(0.2)
    return hits, out


def pubmed_search(query):
    r = json.loads(http(f"{EUTILS}/esearch.fcgi", data={"db": "pubmed", "term": query, "retmode": "json",
                                                       "retmax": 0, "usehistory": "y"}))["esearchresult"]
    count = int(r["count"])
    ids = []
    for start in range(0, count, 9999):
        rr = json.loads(http(f"{EUTILS}/esearch.fcgi", data={
            "db": "pubmed", "retmode": "json", "retmax": 9999, "retstart": start, "WebEnv": r["webenv"],
            "query_key": r["querykey"], "term": query}))["esearchresult"]
        ids.extend(rr.get("idlist", []))
        time.sleep(0.4)
    return count, sorted(set(ids), key=int)


def pubmed_summaries(pmids, log=print):
    out = {}
    pmids = sorted(set(pmids), key=int)
    for i in range(0, len(pmids), 300):
        chunk = pmids[i:i + 300]
        r = json.loads(http(f"{EUTILS}/esummary.fcgi", data={"db": "pubmed", "id": ",".join(chunk),
                                                            "retmode": "json"}))["result"]
        for p in chunk:
            s = r.get(p)
            if not s or "error" in s:
                out[p] = None
                continue
            hist = {h["pubstatus"]: h["date"][:10].replace("/", "-") for h in s.get("history", [])}
            out[p] = {"entrez": hist.get("entrez"), "pubmed": hist.get("pubmed"), "pubdate": s.get("pubdate"),
                      "epubdate": s.get("epubdate"), "pubtype": s.get("pubtype", []),
                      "title": s.get("title"), "doi": next((a["value"] for a in s.get("articleids", [])
                                                           if a["idtype"] == "doi"), None),
                      "pmcid": next((a["value"] for a in s.get("articleids", []) if a["idtype"] == "pmc"), None)}
        if log and (i // 300) % 20 == 0:
            log(f"  esummary {i + len(chunk):,}/{len(pmids):,}")
        time.sleep(0.35)
    return out


def epmc_by_pmid(pmids):
    """Europe PMC core records for PMIDs (batches of 100)."""
    out = {}
    pmids = sorted(set(pmids), key=int)
    for i in range(0, len(pmids), 100):
        chunk = pmids[i:i + 100]
        q = "SRC:MED AND (" + " OR ".join(f"EXT_ID:{p}" for p in chunk) + ")"
        _, res = epmc_search(q, page_size=100)
        for r in res:
            if r.get("pmid"):
                out[r["pmid"]] = r
        time.sleep(0.2)
    return out


def chembl_documents(entry):
    """ChEMBL documents with an activity of the primary parent family (doc id, PMID, DOI, year, type, src)."""
    import chembl_index as ci
    p = entry.get("chembl_primary")
    if not p:
        return []
    db = sqlite3.connect(f"file:{ci.SOURCE_DB}?mode=ro", uri=True)
    q = ",".join(map(str, p["family_molregnos"]))
    rows = db.execute(f"""select d.doc_id, d.chembl_id, d.pubmed_id, d.doi, d.year, d.doc_type, d.src_id, d.title,
                                 d.journal, count(*)
                          from activities a join docs d on d.doc_id=a.doc_id
                          where a.molregno in ({q}) group by d.doc_id order by d.doc_id""").fetchall()
    return [OrderedDict(doc_id=r[0], chembl_id=r[1], pmid=str(r[2]) if r[2] else None, doi=r[3], year=r[4],
                        doc_type=r[5], src_id=r[6], title=r[7], journal=r[8], activities=r[9]) for r in rows]


def command_search(args, log=print):
    plan = load_plan()
    ids = load_identifiers()
    terms = cell_cycle_terms(plan)
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    runs = []
    for e in ids["entries"]:
        key = e["compound_key"]
        path = RAW_DIR / f"{key.replace(':', '_').replace(' ', '_')}.json.gz"
        if path.exists() and not args.force:
            runs.append(json.loads(gzip.decompress(path.read_bytes()))["run"])
            continue
        aliases = [a["alias"] for a in e["aliases"]]
        if not aliases:
            log(f"{key}: no alias, skipped")
            continue
        qe, qp = epmc_query(aliases, terms), pubmed_query(aliases, terms)
        t0 = utc_now()
        eh, er = epmc_search(qe)
        t1 = utc_now()
        ph, pids = pubmed_search(qp)
        docs = chembl_documents(e)
        run = OrderedDict(compound_key=key, name=e["tahoe_names"][0], europe_pmc=dict(query=qe, run_utc=t0, hits=eh,
                                                                                     records=len(er)),
                          pubmed=dict(query=qp, run_utc=t1, hits=ph, records=len(pids)),
                          chembl_documents=dict(release="ChEMBL 37", records=len(docs)))
        path.write_bytes(gzip.compress(json.dumps({"run": run, "europe_pmc": er, "pubmed": pids,
                                                   "chembl_documents": docs}).encode()))
        runs.append(run)
        log(f"{key} {e['tahoe_names'][0]:<38} EPMC {eh:>6,}  PubMed {ph:>6,}  ChEMBL docs {len(docs):>5,}")
    return runs


# --------------------------------------------------------------------------- freeze

def _types(r):
    t = r.get("pubTypeList", {}).get("pubType", [])
    return [x.lower() for x in (t if isinstance(t, list) else [t])]


def classify(rec):
    """Exclusion code (or None) for a merged record. rec holds dates, types, title, abstract, source."""
    text = " ".join(filter(None, [rec.get("title"), rec.get("abstract"), rec.get("chembl_title")]))
    dates = [d for d in (rec.get("epmc_first_pdate"), rec.get("pubmed_entrez")) if d]
    if rec.get("pmid") in RESERVED_PMIDS:
        return RESERVED_PMIDS[rec["pmid"]]
    if SCIPLEX_PATTERN.search(text):
        return "RESERVED_SCIPLEX"
    if CTRP_PATTERN.search(text):
        return "RESERVED_CTRP"
    if TAHOE_PATTERN.search(text):
        return "TAHOE_REUSE"
    if rec.get("epmc_source") and rec["epmc_source"] not in ("MED", "PMC", "PPR"):
        return "OUT_OF_SCOPE_SOURCE"
    if dates:
        if max(dates) > CUTOFF:
            return "AFTER_CUTOFF"
    else:
        y = rec.get("chembl_year")
        if not (y and int(y) <= 2024):
            return "NO_DATE" if not y or int(y) < 2025 else "AFTER_CUTOFF"
    types = [t.lower() for t in rec.get("types", [])]
    if any(t in RETRACTED_TYPES for t in types):
        return "RETRACTED"
    if any(t in REVIEW_TYPES for t in types):
        return "REVIEW"
    research = any(t in ("research-article", "journal article", "preprint") for t in types)
    if not research and any(t in NOT_ORIGINAL_TYPES for t in types):
        return "NOT_ORIGINAL"
    return None


def record_key(rec):
    if rec.get("pmid"):
        return f"PMID:{rec['pmid']}"
    if rec.get("doi"):
        return f"DOI:{rec['doi'].lower()}"
    if rec.get("epmc_id"):
        return f"EPMC:{rec['epmc_source']}:{rec['epmc_id']}"
    return f"CHEMBL_DOC:{rec['chembl_doc_id']}"


def from_epmc(r):
    return OrderedDict(
        pmid=r.get("pmid"), pmcid=r.get("pmcid"), doi=(r.get("doi") or None), epmc_id=r.get("id"),
        epmc_source=r.get("source"), title=r.get("title"), abstract=r.get("abstractText"),
        epmc_first_pdate=r.get("firstPublicationDate"), types=_types(r),
        open_access=r.get("isOpenAccess") == "Y", in_epmc=r.get("inEPMC") == "Y",
        journal=(r.get("journalInfo") or {}).get("journal", {}).get("title") if r.get("journalInfo") else
        (r.get("bookOrReportDetails") or {}).get("publisher"),
        year=r.get("pubYear"))


def merge(a, b):
    for k, v in b.items():
        if k in ("found_by", "compounds"):
            a[k] = sorted(set(a.get(k, [])) | set(v))
        elif a.get(k) in (None, "", [], False) and v not in (None, ""):
            a[k] = v
        elif k == "types":
            a[k] = sorted(set(a.get(k) or []) | set(v or []))
    return a


def command_freeze(args, log=print):
    plan = load_plan()
    ids = load_identifiers()
    records = OrderedDict()
    runs, chembl_links = [], defaultdict(list)
    pubmed_only = defaultdict(set)
    for e in ids["entries"]:
        key = e["compound_key"]
        path = RAW_DIR / f"{key.replace(':', '_').replace(' ', '_')}.json.gz"
        if not path.exists():
            continue
        raw = json.loads(gzip.decompress(path.read_bytes()))
        runs.append(raw["run"])
        epmc_pmids = set()
        for r in raw["europe_pmc"]:
            rec = from_epmc(r)
            rec["found_by"], rec["compounds"] = ["europe_pmc"], [key]
            k = record_key(rec)
            records[k] = merge(records.get(k, OrderedDict()), rec)
            if rec["pmid"]:
                epmc_pmids.add(rec["pmid"])
        for p in raw["pubmed"]:
            k = f"PMID:{p}"
            rec = OrderedDict(pmid=p, found_by=["pubmed"], compounds=[key])
            records[k] = merge(records.get(k, OrderedDict()), rec)
            if p not in epmc_pmids:
                pubmed_only[p].add(key)
        for d in raw["chembl_documents"]:
            rec = OrderedDict(pmid=d["pmid"], doi=d["doi"], chembl_doc_id=d["doc_id"], chembl_id=d["chembl_id"],
                              chembl_year=d["year"], chembl_doc_type=d["doc_type"], chembl_src_id=d["src_id"],
                              chembl_title=d["title"], found_by=["chembl_documents"], compounds=[key])
            if not d["pmid"] and d["doi"]:
                rec["doi"] = d["doi"]
            k = record_key(rec)
            records[k] = merge(records.get(k, OrderedDict()), rec)
            chembl_links[key].append(d["doc_id"])
    log(f"{len(records):,} unique records before dating")
    need_epmc = [r["pmid"] for r in records.values() if r.get("pmid") and not r.get("epmc_id")]
    cache = LOCAL / "epmc_by_pmid.json.gz"
    got = json.loads(gzip.decompress(cache.read_bytes())) if cache.exists() else {}
    todo = sorted(set(p for p in need_epmc if p not in got), key=int)
    if todo:
        log(f"fetching {len(todo):,} Europe PMC records by PMID")
    for i in range(0, len(todo), 2000):              # checkpointed: an interrupted freeze resumes here
        block = todo[i:i + 2000]
        got.update(epmc_by_pmid(block))
        for p in block:
            got.setdefault(p, None)
        cache.write_bytes(gzip.compress(json.dumps(got).encode()))
        log(f"  Europe PMC by PMID {i + len(block):,}/{len(todo):,}")
    for k, rec in records.items():
        r = got.get(rec.get("pmid")) if rec.get("pmid") and not rec.get("epmc_id") else None
        if r:
            e = from_epmc(r)
            e.pop("found_by", None)
            merge(rec, e)
    # DOI-only ChEMBL documents: look up in Europe PMC by DOI
    doi_cache = LOCAL / "epmc_by_doi.json.gz"
    by_doi = json.loads(gzip.decompress(doi_cache.read_bytes())) if doi_cache.exists() else {}
    dois = [r["doi"] for r in records.values() if r.get("doi") and not r.get("pmid") and not r.get("epmc_id")]
    todo = [d for d in dois if d not in by_doi]
    for i in range(0, len(todo), 50):
        chunk = todo[i:i + 50]
        q = " OR ".join(f'DOI:"{d}"' for d in chunk)
        _, res = epmc_search(q, page_size=100)
        for r in res:
            if r.get("doi"):
                by_doi[r["doi"].lower()] = r
        for d in chunk:
            by_doi.setdefault(d.lower(), None)
    if todo:
        doi_cache.write_bytes(gzip.compress(json.dumps(by_doi).encode()))
    for rec in records.values():
        if rec.get("doi") and not rec.get("pmid") and not rec.get("epmc_id"):
            r = by_doi.get(rec["doi"].lower())
            if r:
                merge(rec, from_epmc(r))
    pm_cache = LOCAL / "pubmed_summaries.json.gz"
    summ = json.loads(gzip.decompress(pm_cache.read_bytes())) if pm_cache.exists() else {}
    todo = sorted(set(r["pmid"] for r in records.values() if r.get("pmid") and r["pmid"] not in summ), key=int)
    if todo:
        log(f"fetching {len(todo):,} PubMed summaries")
    for i in range(0, len(todo), 3000):              # checkpointed
        summ.update(pubmed_summaries(todo[i:i + 3000], log=None))
        pm_cache.write_bytes(gzip.compress(json.dumps(summ).encode()))
        log(f"  PubMed summaries {min(i + 3000, len(todo)):,}/{len(todo):,}")
    for rec in records.values():
        s = summ.get(rec.get("pmid")) if rec.get("pmid") else None
        if s:
            rec["pubmed_entrez"] = s["entrez"]
            rec["types"] = sorted(set(rec.get("types") or []) | {t.lower() for t in s["pubtype"]})
            for f, v in (("doi", s["doi"]), ("pmcid", s["pmcid"]), ("title", s["title"])):
                if not rec.get(f) and v:
                    rec[f] = v
    # re-key after enrichment (a DOI-only record may have gained a PMID)
    final = OrderedDict()
    for rec in records.values():
        k = record_key(rec)
        final[k] = merge(final.get(k, OrderedDict()), rec)
    for k, rec in final.items():
        rec["record_key"] = k
        rec["exclusion"] = classify(rec)
        rec["fulltext_accessible"] = bool(rec.get("open_access") and rec.get("in_epmc") and rec.get("pmcid"))
    eligible = [r for r in final.values() if r["exclusion"] is None]
    log(f"{len(final):,} records; {len(eligible):,} eligible")
    canonical = "\n".join(sorted(r["record_key"] for r in eligible))
    digest = sha256_text(canonical)
    LOCAL.mkdir(parents=True, exist_ok=True)
    with gzip.open(CORPUS_LOCAL, "wt") as f:
        for r in sorted(final.values(), key=lambda r: r["record_key"]):
            f.write(json.dumps(r) + "\n")
    per_compound = OrderedDict()
    for e in ids["entries"]:
        key = e["compound_key"]
        mine = [r for r in final.values() if key in r.get("compounds", [])]
        el = [r for r in mine if r["exclusion"] is None]
        per_compound[key] = OrderedDict(
            names=e["tahoe_names"], records=len(mine), eligible=len(el),
            eligible_cell_cycle_search=sum(1 for r in el if set(r["found_by"]) & {"pubmed", "europe_pmc"}),
            eligible_chembl_documents=sum(1 for r in el if "chembl_documents" in r["found_by"]),
            fulltext_accessible=sum(1 for r in el if r["fulltext_accessible"]),
            excluded=dict(Counter(r["exclusion"] for r in mine if r["exclusion"])))
    found = Counter()
    for r in eligible:
        found[" + ".join(sorted(r["found_by"]))] += 1
    rows = [[r["record_key"], r.get("pmid"), r.get("pmcid"), r.get("doi"), r.get("chembl_doc_id"),
             r.get("epmc_first_pdate"), r.get("pubmed_entrez"), r.get("chembl_year"),
             "".join(s[0] for s in sorted(r["found_by"])), int(r["fulltext_accessible"]), r["exclusion"],
             sorted(r.get("compounds", []))] for r in sorted(final.values(), key=lambda r: r["record_key"])]
    out = OrderedDict(
        format="qhl-literature-corpus/1", frozen_utc=utc_now(), cutoff=CUTOFF,
        plan_sha256=sha256_text(PLAN_PATH.read_text()), identifiers_sha256=sha256_text(IDENTIFIERS_PATH.read_text()),
        eligible_sha256=digest, eligible_sha256_of="the eligible record keys, sorted, newline-joined",
        counts=OrderedDict(records=len(final), eligible=len(eligible),
                           excluded=dict(Counter(r["exclusion"] for r in final.values() if r["exclusion"])),
                           eligible_by_source=dict(found),
                           eligible_fulltext_accessible=sum(r["fulltext_accessible"] for r in eligible),
                           compounds=len(ids["entries"]),
                           compounds_with_eligible_record=sum(1 for v in per_compound.values() if v["eligible"])),
        searches=runs, per_compound=per_compound,
        record_columns=["record_key", "pmid", "pmcid", "doi", "chembl_doc_id", "europe_pmc_first_pdate",
                        "pubmed_entrez_date", "chembl_year", "found_by (c ChEMBL documents, e Europe PMC, p PubMed)",
                        "fulltext_accessible", "exclusion", "compound_keys"],
        records=rows)
    CORPUS_PATH.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    log(f"wrote {CORPUS_PATH.relative_to(ROOT)} ({CORPUS_PATH.stat().st_size / 1e6:.1f} MB); eligible sha256 {digest[:16]}")
    return out


def read_corpus(path=CORPUS_LOCAL):
    with gzip.open(path, "rt") as f:
        return [json.loads(line) for line in f]


def verify_frozen(records, corpus_json=CORPUS_PATH):
    c = json.loads(Path(corpus_json).read_text())
    keys = sorted(r["record_key"] for r in records if r["exclusion"] is None)
    assert sha256_text("\n".join(keys)) == c["eligible_sha256"], "local corpus differs from the frozen corpus"
    return c


# --------------------------------------------------------------------------- full texts

def human_cell_names():
    import chembl_index as ci
    db = sqlite3.connect(f"file:{ci.SOURCE_DB}?mode=ro", uri=True)
    rows = db.execute("select cell_name, cellosaurus_id, cell_source_tissue from cell_dictionary "
                      "where cell_source_organism='Homo sapiens'").fetchall()
    return [(n, c, t) for n, c, t in rows if n and len(n) >= 3]


def cell_name_pattern(names):
    alts = sorted({re.escape(n) for n, _, _ in names}, key=len, reverse=True)
    return re.compile(r"(?<![A-Za-z0-9-])(" + "|".join(alts) + r")(?![A-Za-z0-9])")


def fulltext_rank(rec, aliases_lower, cells_re):
    title = (rec.get("title") or "").lower()
    abstract = rec.get("abstract") or ""
    s = 0
    s += 2 if any(a in title for a in aliases_lower) else 0
    s += 1 if re.search(r"cell[- ]cycle|g0/g1|g1|g2/m|s[- ]phase|arrest", title) else 0
    s += 1 if FULLTEXT_TERMS.search(abstract) else 0
    s += 1 if cells_re.search(abstract) else 0
    return s


def select_fulltexts(records, ids, chembl_cc_docs, cells_re):
    """Per compound: the top FULLTEXT_PER_COMPOUND open-access eligible records, plus ChEMBL-linked documents
    with a cell-cycle activity of the compound. Returns {pmcid: {record_key, compounds, reasons}}."""
    sel = OrderedDict()
    for e in ids["entries"]:
        key = e["compound_key"]
        al = [a["alias"].lower() for a in e["aliases"]]
        el = [r for r in records if r["exclusion"] is None and r["fulltext_accessible"] and key in r["compounds"]
              and set(r["found_by"]) & {"pubmed", "europe_pmc"}]
        ranked = sorted(el, key=lambda r: (-fulltext_rank(r, al, cells_re), int(r.get("pmid") or 10 ** 12),
                                           r.get("epmc_id") or ""))
        for r in ranked[:FULLTEXT_PER_COMPOUND]:
            s = sel.setdefault(r["pmcid"], {"record_key": r["record_key"], "compounds": [], "reasons": []})
            s["compounds"].append(key)
            s["reasons"].append("top-ranked")
        for r in records:
            if (r["exclusion"] is None and r["fulltext_accessible"] and r.get("chembl_doc_id") in chembl_cc_docs.get(key, ())):
                s = sel.setdefault(r["pmcid"], {"record_key": r["record_key"], "compounds": [], "reasons": []})
                s["compounds"].append(key)
                s["reasons"].append("chembl cell-cycle document")
    for s in sel.values():
        s["compounds"] = sorted(set(s["compounds"]))
        s["reasons"] = sorted(set(s["reasons"]))
    return sel


def chembl_cell_cycle_docs(ids):
    import chembl_index as ci
    db = sqlite3.connect(f"file:{ci.SOURCE_DB}?mode=ro", uri=True)
    out = {}
    for e in ids["entries"]:
        p = e.get("chembl_primary")
        if not p:
            continue
        q = ",".join(map(str, p["family_molregnos"]))
        out[e["compound_key"]] = {r[0] for r in db.execute(
            f"select distinct a.doc_id from activities a join assays s on s.assay_id=a.assay_id "
            f"where a.molregno in ({q}) and ({CELL_CYCLE_SQL})")}
    return out


CELL_CYCLE_SQL = " or ".join(f"s.description like '%{t}%'" for t in (
    "cell cycle", "G0/G1", "G2/M", "S phase", "G1 phase", "S-phase", "sub-G1", "G2 phase", "G1 arrest", "G2 arrest",
    "mitotic arrest", "G0-G1", "G2-M"))


_EPMC_FAILS = [0]


def fetch_fulltext(pmcid):
    """JATS XML for one PMCID. Europe PMC fullTextXML first (one short attempt); when it times out or fails, the
    same PMCID from NCBI PMC efetch (amendment 4). Returns (bytes or None, transport or reason)."""
    if _EPMC_FAILS[0] < 5:                               # after 5 consecutive failures, go straight to NCBI PMC
        try:
            xml = http(f"{EPMC}/{pmcid}/fullTextXML", tries=1, timeout=20)
            _EPMC_FAILS[0] = 0
            return xml, "europe_pmc"
        except Exception:                                # timeout, 404 or connection error: try NCBI PMC
            _EPMC_FAILS[0] += 1
    try:
        xml = http(f"{EUTILS}/efetch.fcgi", data={"db": "pmc", "id": pmcid[3:]}, tries=4, timeout=60)
    except Exception as e:                               # noqa: BLE001
        return None, f"both sources failed: {type(e).__name__}"
    if b"<body" not in xml:
        return None, "NCBI PMC returned no body (not in the open-access subset)"
    return xml, "ncbi_pmc"


def command_fulltext(args, log=print):
    ids = load_identifiers()
    records = read_corpus()
    verify_frozen(records)
    cells_re = cell_name_pattern(human_cell_names())
    sel = select_fulltexts(records, ids, chembl_cell_cycle_docs(ids), cells_re)
    FULLTEXT_DIR.mkdir(parents=True, exist_ok=True)
    status = Counter()
    for i, (pmcid, s) in enumerate(sel.items()):
        path = FULLTEXT_DIR / f"{pmcid}.xml.gz"
        if path.exists():
            status["cached"] += 1
            continue
        xml, via = fetch_fulltext(pmcid)
        if xml is not None:
            path.write_bytes(gzip.compress(xml))
            (FULLTEXT_DIR / f"{pmcid}.via").write_text(via)
            status[f"fetched ({via})"] += 1
        else:
            status["unavailable"] += 1
            (FULLTEXT_DIR / f"{pmcid}.missing").write_text(via)
        if i % 50 == 0:
            log(f"  {i:,}/{len(sel):,} {dict(status)}")
        time.sleep(0.15)
    (LOCAL / "fulltext_selection.json").write_text(json.dumps(sel, indent=1))
    for pmcid, s in sel.items():
        via = FULLTEXT_DIR / f"{pmcid}.via"
        s["status"] = ("fetched" if (FULLTEXT_DIR / f"{pmcid}.xml.gz").exists() else
                       "unavailable: " + (FULLTEXT_DIR / f"{pmcid}.missing").read_text()
                       if (FULLTEXT_DIR / f"{pmcid}.missing").exists() else "not fetched")
        if s["status"] == "fetched":
            s["via"] = via.read_text() if via.exists() else "europe_pmc"
    eligible_oa = {r["pmcid"] for r in records if r["exclusion"] is None and r["fulltext_accessible"]}
    out = OrderedDict(
        format="qhl-literature-fulltext/1", created_utc=utc_now(), source=f"{EPMC}/<PMCID>/fullTextXML",
        rule=load_plan()["full_text"]["fetched"],
        counts=OrderedDict(eligible_accessible=len(eligible_oa), selected=len(sel),
                           fetched=sum(1 for s in sel.values() if s["status"] == "fetched"),
                           fetched_via=dict(Counter(s.get("via") for s in sel.values() if s["status"] == "fetched")),
                           unavailable=sum(1 for s in sel.values() if s["status"].startswith("unavailable")),
                           accessible_not_fetched=len(eligible_oa - set(sel)),
                           compounds_with_fetched_text=len({k for s in sel.values() if s["status"] == "fetched"
                                                            for k in s["compounds"]})),
        selected=sel)
    FULLTEXT_PATH.write_text(json.dumps(out, indent=1) + "\n")
    log(f"{len(sel):,} full texts selected: {dict(status)}")
    return sel, status


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("identifiers")
    s = sub.add_parser("search")
    s.add_argument("--force", action="store_true")
    sub.add_parser("freeze")
    sub.add_parser("fulltext")
    args = ap.parse_args(argv)
    if args.cmd == "identifiers":
        build_identifiers()
    elif args.cmd == "search":
        command_search(args)
    elif args.cmd == "freeze":
        command_freeze(args)
    elif args.cmd == "fulltext":
        command_fulltext(args)


if __name__ == "__main__":
    main()
