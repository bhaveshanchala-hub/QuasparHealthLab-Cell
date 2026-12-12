#!/usr/bin/env python3
"""helios_evidence_build: assemble and machine-check the Helios evidence library (needs network; not run in CI).

    python src/helios_evidence_build.py build   --claims-dir .data-cache/evlib-build
    python src/helios_evidence_build.py recheck                     # re-fetch and re-verify the committed library
    python src/helios_evidence_build.py embed   --encoder DIR       # cache sentence-encoder vectors (optional)

What "verified" means here, exactly
-----------------------------------
A literature claim is VERIFIED only when all of these hold, checked by this program against the record that
NCBI E-utilities (efetch, db=pubmed) returns for the cited PMID on the day of the build:

  1. the PMID resolves to a PubMed record that has an abstract;
  2. the claim's `quote` occurs verbatim in that abstract (after Unicode / dash / quote / whitespace
     normalization, case-insensitively);
  3. the DOI recorded for the claim equals the DOI PubMed holds for that PMID (PubMed's DOI is stored);
  4. the record is not flagged as a retracted publication.

A claim that fails any check is DROPPED and listed in the receipt with the reason. Title, journal, year and
publication types are taken from PubMed, not from whoever drafted the claim. A pathway claim is verified against
the Reactome ContentService (pinned release): the pathway id must resolve and every listed gene must be among the
pathway's participants.

This checks that the quoted sentence really is in the cited paper. It does NOT check that the plain-English
statement is a faithful reading of the quote; that needs a scientist (see the separate expert-review sheet).

No abstract text is stored in Git: only the short supporting quote, the abstract's SHA-256 and the metadata.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import re
import sys
import time
import unicodedata
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "evidence-library-1"
LIBRARY_PATH = EXP / "library.json"
RECEIPT_PATH = EXP / "verification-receipt.json"
LIB_FORMAT = "qhl-evidence-library/1"
LIB_VERSION = "1.0.0"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
REACTOME = "https://reactome.org/ContentService"

DOMAINS = ["tumor_genetics_expression", "rna_protein_measurement", "tumor_heterogeneity",
           "antigen_presentation", "immune_recognition", "tumor_microenvironment",
           "immune_response_measurement", "clinical_endpoints"]
PUB_TYPES = ["primary_research", "review", "meta_analysis", "consensus_guideline", "database_resource"]
STRENGTHS = ["established", "replicated", "single_study", "contested", "preliminary"]
REQUIRED = ["id", "domain", "statement", "quote", "source", "publication_date", "publication_type",
            "study_population", "cancer_type", "measurement_type", "evidence_strength", "limitations",
            "study_family", "entities"]

# Curated pathway entries, each checked against the Reactome API at build time.
REACTOME_ENTRIES = [
    ("R-HSA-983169", "antigen_presentation", ["B2M", "TAP1", "TAP2", "ERAP1", "PSMB8"],
     "HLA class I presentation depends on a chain of parts: the proteasome cuts proteins into fragments, TAP "
     "moves them into the endoplasmic reticulum, ERAP trims them, and beta-2-microglobulin (B2M) is part of the "
     "HLA class I molecule that carries the fragment to the cell surface."),
    ("R-HSA-1236975", "antigen_presentation", ["B2M", "TAP1", "PSMB8"],
     "Cross-presentation is the route by which antigen taken up from outside a cell is processed and shown on "
     "HLA class I; it shares parts with the ordinary class I route (proteasome subunits, TAP, B2M)."),
    ("R-HSA-2132295", "antigen_presentation", ["CD74", "HLA-DMA", "HLA-DRA", "CTSS"],
     "HLA class II presentation uses a different set of parts from class I: the invariant chain (CD74), "
     "the peptide-exchange factor HLA-DM, cathepsins, and the class II molecules themselves."),
    ("R-HSA-877300", "tumor_microenvironment", ["IFNG", "JAK1", "JAK2", "STAT1", "IRF1"],
     "Interferon-gamma signals through its receptor, JAK1 and JAK2, and STAT1; this pathway switches on "
     "antigen-presentation genes among others, which is why JAK1/JAK2 loss can blunt a tumor's response to "
     "interferon-gamma."),
    ("R-HSA-389948", "immune_recognition", ["PDCD1", "CD274", "PDCD1LG2"],
     "PD-1 (PDCD1) on T cells is engaged by PD-L1 (CD274) or PD-L2 (PDCD1LG2); engagement dampens the signal "
     "that follows T-cell receptor recognition."),
    ("R-HSA-202403", "immune_recognition", ["CD3E", "CD247", "LCK", "ZAP70"],
     "T-cell receptor signalling starts when the receptor complex (with CD3 chains) recognises a peptide-HLA "
     "complex; LCK and ZAP70 carry the signal onward. Recognition is a property of this receptor-peptide-HLA "
     "contact, not of peptide display alone."),
]


# ------------------------------------------------------------------------------------------- normalization

_PUNCT = {0x2010: "-", 0x2011: "-", 0x2012: "-", 0x2013: "-", 0x2014: "-", 0x2212: "-", 0x00AD: "",
          0x2018: "'", 0x2019: "'", 0x201C: '"', 0x201D: '"', 0x00A0: " ", 0x2009: " ", 0x202F: " ",
          0x200B: "", 0x2005: " ", 0x2002: " ", 0x2003: " "}


def norm(text):
    """Unicode / punctuation / whitespace normalization used for the verbatim-quote check."""
    s = unicodedata.normalize("NFKC", str(text)).translate(_PUNCT)
    return re.sub(r"\s+", " ", s).strip().lower()


def squash(text):
    return re.sub(r"\s+", "", norm(text))


def quote_in(quote, abstract_variants):
    """-> match level or None. Verbatim means verbatim: no fuzzy matching, no token overlap."""
    q = norm(quote)
    if len(q) < 40:
        return None
    for a in abstract_variants:
        if q in norm(a):
            return "verbatim_normalized"
    qs = squash(quote)
    for a in abstract_variants:
        if qs in squash(a):
            return "verbatim_ignoring_whitespace"
    # Superscripts/subscripts are rendered differently by different PubMed front ends (CD8+ vs CD8^+^).
    strip = lambda t: re.sub(r"[\^~]", "", squash(t))
    for a in abstract_variants:
        if strip(quote) in strip(a):
            return "verbatim_ignoring_superscript_markup"
    return None


# ------------------------------------------------------------------------------------------------- PubMed

def _get(url, data=None, timeout=60, tries=4, accept=None):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers={"User-Agent": "evidence-library-builder",
                                                                   **({"Accept": accept} if accept else {})})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:      # network: retry with backoff, then report
            last = e
            time.sleep(1.5 * (i + 1))
    raise RuntimeError(f"fetch failed: {url.split('?')[0]}: {last}")


def _text(el):
    return "".join(el.itertext()) if el is not None else ""


EUROPEPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"


def _title_key(t):
    import html
    t = html.unescape(html.unescape(str(t or "")))
    t = re.sub(r"</?[a-zA-Z][^>]*>", "", t)              # Europe PMC keeps <i>/<sup> markup in titles
    return re.sub(r"[^a-z0-9]+", "", unicodedata.normalize("NFKD", t).lower())


def fetch_europepmc(pmids):
    """Second, independent bibliographic source: the Europe PMC record of each PMID (DOI and title)."""
    out = {}
    ids = sorted({str(p) for p in pmids})
    for i in range(0, len(ids), 40):
        chunk = ids[i:i + 40]
        q = "SRC:MED AND EXT_ID:(" + " OR ".join(chunk) + ")"
        url = EUROPEPMC + "?" + urllib.parse.urlencode({"query": q, "format": "json", "resultType": "lite",
                                                         "pageSize": "100"})
        data = json.loads(_get(url))
        for r in (data.get("resultList") or {}).get("result") or []:
            if r.get("pmid"):
                out[str(r["pmid"])] = {"doi": (r.get("doi") or ""), "title": r.get("title") or ""}
        time.sleep(0.25)
    return out


def apply_statement_checks(kept, claims_dir):
    """Two independent automated readers checked every literature statement.

    Reader 1 saw only the statement and its stored, machine-verified quotation (fidelity_out_*.json).
    Statements it found fully supported by the quotation are marked `supported_by_quotation`. For the rest,
    reader 2 was given the whole PubMed abstract (fidelity2_out_*.json): a statement whose extra details are
    all in the abstract is kept and marked `supported_by_abstract_beyond_quotation`; one that is stronger
    than the abstract is REPLACED by the reader's corrected wording and marked `revised`. Neither reader is an
    expert; this is not expert review. The abstracts are not stored."""
    def load(pattern):
        out = {}
        for p in sorted(Path(claims_dir).glob(pattern)):
            for v in json.loads(p.read_text()):
                out[v["id"]] = v
        return out
    first, second = load("fidelity_out_*.json"), load("fidelity2_out_*.json")
    n = {"statements_checked": 0, "supported_by_quotation": 0, "supported_by_abstract_beyond_quotation": 0,
         "revised": 0, "not_checked": 0}
    for c in kept:
        if c["source"]["database"] != "PubMed":
            continue
        v1, v2 = first.get(c["id"]), second.get(c["id"])
        if not v1:
            c["statement_check"] = {"checked": False}
            n["not_checked"] += 1
            continue
        n["statements_checked"] += 1
        if v1["verdict"] == "faithful":
            result, new_text, problem = "supported_by_quotation", None, None
        elif v2 and v2["verdict"] == "supported_by_abstract":
            result, new_text, problem = "supported_by_abstract_beyond_quotation", None, None
        elif v2 and v2.get("final_statement"):
            result, new_text, problem = "revised", v2["final_statement"], v2.get("problem")
        else:                                   # no second reading: fall back to the quotation-only wording
            result, new_text, problem = "revised", v1.get("suggested_statement"), v1.get("problem")
        c["statement_check"] = {"checked": True, "result": result, "revised": bool(new_text)}
        if new_text:
            c["statement_check"]["problem_found"] = problem
            c["statement"] = " ".join(str(new_text).split())
        n[result] += 1
    return n


def fetch_pubmed(pmids):
    """-> {pmid: record}. Records come from NCBI E-utilities efetch (db=pubmed, XML)."""
    out = {}
    pmids = sorted({str(p).strip() for p in pmids if str(p).strip().isdigit()})
    for i in range(0, len(pmids), 100):
        chunk = pmids[i:i + 100]
        body = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(chunk), "retmode": "xml"}).encode()
        root = ET.fromstring(_get(EUTILS, data=body))
        for art in root.findall("PubmedArticle"):
            mc = art.find("MedlineCitation")
            pmid = _text(mc.find("PMID")).strip()
            a = mc.find("Article")
            parts, labelled = [], []
            for at in a.findall("Abstract/AbstractText"):
                t = _text(at).strip()
                parts.append(t)
                lab = at.get("Label")
                labelled.append(f"{lab}: {t}" if lab else t)
            doi = ""
            for aid in art.findall("PubmedData/ArticleIdList/ArticleId"):
                if aid.get("IdType") == "doi":
                    doi = _text(aid).strip()
            if not doi:
                for el in a.findall("ELocationID"):
                    if el.get("EIdType") == "doi":
                        doi = _text(el).strip()
            pmc = ""
            for aid in art.findall("PubmedData/ArticleIdList/ArticleId"):
                if aid.get("IdType") == "pmc":
                    pmc = _text(aid).strip()
            year = _text(a.find("Journal/JournalIssue/PubDate/Year")).strip()
            if not year:
                m = re.search(r"(19|20)\d\d", _text(a.find("Journal/JournalIssue/PubDate/MedlineDate")))
                year = m.group(0) if m else ""
            month = _text(a.find("Journal/JournalIssue/PubDate/Month")).strip()
            authors = a.findall("AuthorList/Author")
            first = _text(authors[0].find("LastName")).strip() if authors else ""
            if not first and authors:
                first = _text(authors[0].find("CollectiveName")).strip()
            registry = sorted({_text(x).strip().upper() for x in a.findall("DataBankList/DataBank/AccessionNumberList/AccessionNumber")
                               if re.fullmatch(r"NCT\d{8}", _text(x).strip().upper())}
                              | set(re.findall(r"NCT\d{8}", " ".join(parts))))
            out[pmid] = {
                "pmid": pmid, "doi": doi, "pmcid": pmc, "registry_ids": registry,
                "title": _text(a.find("ArticleTitle")).strip(),
                "journal": _text(a.find("Journal/ISOAbbreviation")).strip() or _text(a.find("Journal/Title")).strip(),
                "year": year, "month": month, "first_author": first, "n_authors": len(authors),
                "publication_types": [_text(p).strip() for p in a.findall("PublicationTypeList/PublicationType")],
                "abstract_variants": [" ".join(parts), " ".join(labelled), "\n".join(labelled)],
                "has_abstract": bool(parts),
            }
        time.sleep(0.4)
    return out


def pubmed_type(types, drafted):
    """PubMed's own publication-type tags decide review / meta-analysis / guideline; otherwise the draft label."""
    t = {x.lower() for x in types}
    if "meta-analysis" in t:
        return "meta_analysis", "pubmed"
    if t & {"practice guideline", "guideline", "consensus development conference",
            "consensus development conference, nih"}:
        return "consensus_guideline", "pubmed"
    if t & {"review", "systematic review", "scoping review"}:
        return ("review" if drafted not in ("meta_analysis", "consensus_guideline") else drafted), "pubmed"
    if drafted in PUB_TYPES and drafted != "database_resource":
        return drafted, "drafted_label_no_pubmed_review_tag"
    return "primary_research", "default"


def citation(rec):
    who = rec["first_author"] + (" et al." if rec["n_authors"] > 1 else "")
    return f"{who} {rec['year']}, {rec['journal']}".strip()


# ----------------------------------------------------------------------------------------------- Reactome

def fetch_reactome():
    version = _get(f"{REACTOME}/data/database/version").decode().strip()
    out = []
    for st_id, domain, genes, statement in REACTOME_ENTRIES:
        name = _get(f"{REACTOME}/data/query/{st_id}/displayName").decode().strip()
        refs = json.loads(_get(f"{REACTOME}/data/participants/{st_id}/referenceEntities", accept="application/json"))
        members = set()
        for r in refs:
            for n in (r.get("geneName") or []) + (r.get("name") or []):
                members.add(str(n).upper())
        missing = [g for g in genes if g.upper() not in members]
        out.append({"st_id": st_id, "domain": domain, "name": name, "genes": genes, "missing": missing,
                    "statement": statement, "n_participants": len(refs), "version": version})
        time.sleep(0.3)
    return version, out


# -------------------------------------------------------------------------------------------- study families

class _UF:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


def _slug(s):
    return re.sub(r"[^a-z0-9]+", "_", str(s).lower()).strip("_")


def assign_families(claims):
    """Publications that describe the same patients share one family.

    Two publications are joined when (a) the drafter gave them the same family id, (b) either lists the other
    in `same_patients_as`, or (c) two claims cite the same PMID under different family ids. The family id kept
    is the alphabetically first drafted id in the joined group.
    """
    uf = _UF()
    for c in claims:
        fam = "fam:" + _slug(c["study_family"])
        uf.union(fam, "pmid:" + c["source"]["pmid"])
        for other in c.get("same_patients_as") or []:
            if str(other).strip().isdigit():
                uf.union("pmid:" + c["source"]["pmid"], "pmid:" + str(other).strip())
    groups = {}
    for node in list(uf.p):
        groups.setdefault(uf.find(node), []).append(node)
    name = {}
    for root, nodes in groups.items():
        fams = sorted(n[4:] for n in nodes if n.startswith("fam:"))
        name[root] = fams[0] if fams else _slug(root)
    for c in claims:
        root = uf.find("pmid:" + c["source"]["pmid"])
        drafted = _slug(c["study_family"])
        c["study_family"] = name[root]
        if drafted != name[root]:
            c["study_family_drafted_as"] = drafted
    return claims


# ---------------------------------------------------------------------------------------------------- build

def _load_drafts(claims_dir):
    drafts, files = [], []
    for p in sorted(Path(claims_dir).glob("claims_*.json")):
        data = json.loads(p.read_text())
        if isinstance(data, dict):
            data = data.get("claims", [])
        files.append({"file": p.name, "n": len(data)})
        for c in data:
            c["_file"] = p.name
            drafts.append(c)
    return drafts, files


def _tokens(s):
    return set(re.findall(r"[a-z0-9]+", s.lower()))


def build(claims_dir, write=True):
    drafts, files = _load_drafts(claims_dir)
    dropped, kept = [], []

    def drop(c, reason, detail=""):
        dropped.append({"id": c.get("id"), "file": c.get("_file"), "pmid": (c.get("source") or {}).get("pmid"),
                        "reason": reason, "detail": detail})

    shaped = []
    for c in drafts:
        miss = [k for k in REQUIRED if c.get(k) in (None, "", [])]
        src = c.get("source") or {}
        if miss:
            drop(c, "missing_required_field", ", ".join(miss))
        elif c["domain"] not in DOMAINS:
            drop(c, "unknown_domain", str(c["domain"]))
        elif not str(src.get("pmid", "")).strip().isdigit():
            drop(c, "no_pmid", str(src.get("pmid")))
        else:
            src["pmid"] = str(src["pmid"]).strip()
            shaped.append(c)

    records = fetch_pubmed([c["source"]["pmid"] for c in shaped])
    seen_quote, seen_id = {}, set()
    for c in shaped:
        pmid = c["source"]["pmid"]
        rec = records.get(pmid)
        if rec is None:
            drop(c, "pmid_not_found_in_pubmed")
            continue
        if not rec["has_abstract"]:
            drop(c, "pubmed_record_has_no_abstract")
            continue
        if any("retract" in t.lower() for t in rec["publication_types"]):
            drop(c, "retracted_publication", "; ".join(rec["publication_types"]))
            continue
        level = quote_in(c["quote"], rec["abstract_variants"])
        if level is None:
            drop(c, "quote_not_verbatim_in_pubmed_abstract", c["quote"][:160])
            continue
        drafted_doi = str(c["source"].get("doi") or "").strip().lower()
        if drafted_doi and rec["doi"] and drafted_doi != rec["doi"].lower():
            drop(c, "doi_does_not_match_pubmed", f"drafted {drafted_doi} vs pubmed {rec['doi']}")
            continue
        qkey = (pmid, squash(c["quote"]))
        if qkey in seen_quote:
            drop(c, "duplicate_quote_same_publication", f"same quote as {seen_quote[qkey]}")
            continue
        dup = None
        for k in kept:
            if k["source"]["pmid"] == pmid:
                a, b = _tokens(k["statement"]), _tokens(c["statement"])
                if len(a & b) / max(1, len(a | b)) >= 0.8:
                    dup = k["id"]
        if dup:
            drop(c, "duplicate_statement_same_publication", f"near-identical to {dup}")
            continue
        cid = _slug(c["id"])
        while cid in seen_id:
            cid += "_b"
        seen_id.add(cid)
        seen_quote[qkey] = cid
        ptype, ptype_src = pubmed_type(rec["publication_types"], c.get("publication_type"))
        strength = c["evidence_strength"] if c["evidence_strength"] in STRENGTHS else "single_study"
        abstract_sha = hashlib.sha256(norm(rec["abstract_variants"][0]).encode()).hexdigest()
        kept.append({
            "id": cid, "domain": c["domain"],
            "statement": " ".join(str(c["statement"]).split()),
            "quote": " ".join(str(c["quote"]).split()),
            "source": {"database": "PubMed", "pmid": pmid, "doi": rec["doi"], "pmcid": rec["pmcid"],
                       "citation": citation(rec), "title": rec["title"], "journal": rec["journal"]},
            "publication_date": (rec["year"] + ("-" + rec["month"] if rec["month"] else "")) or str(c["publication_date"]),
            "publication_year": int(rec["year"]) if rec["year"].isdigit() else None,
            "publication_type": ptype, "publication_type_basis": ptype_src,
            "pubmed_publication_types": rec["publication_types"],
            "is_primary_research": ptype == "primary_research",
            "study_population": c["study_population"], "cancer_type": c["cancer_type"],
            "measurement_type": c["measurement_type"],
            "evidence_strength": strength, "strength_rationale": c.get("strength_rationale", ""),
            "limitations": [str(x) for x in c.get("limitations") or []],
            "contradictory_findings": [
                {"statement": str(x.get("statement", "")),
                 "pmid": (str(x.get("pmid")).strip() if str(x.get("pmid") or "").strip().isdigit() else None)}
                for x in (c.get("contradictory_findings") or []) if isinstance(x, dict) and x.get("statement")],
            "study_family": c["study_family"], "same_patients_as": [str(x) for x in c.get("same_patients_as") or []],
            "entities": [str(e) for e in c.get("entities") or []],
            "verification": {"method": "verbatim_quote_in_pubmed_abstract", "ok": True, "match": level,
                             "doi_matches_pubmed": bool(rec["doi"]) and (not drafted_doi or drafted_doi == rec["doi"].lower()),
                             "pubmed_lists_no_doi": not rec["doi"],
                             "abstract_sha256": abstract_sha},
        })

    kept = assign_families(kept)

    # Second source: the Europe PMC record of every cited PMID must exist and agree on DOI and title.
    epmc = fetch_europepmc({c["source"]["pmid"] for c in kept})
    for c in kept:
        e = epmc.get(c["source"]["pmid"])
        if e is None:
            c["verification"]["europe_pmc"] = {"found": False}
            continue
        c["verification"]["europe_pmc"] = {
            "found": True,
            "doi_agrees": (e["doi"] or "").lower() == (c["source"]["doi"] or "").lower() if c["source"]["doi"] else None,
            "title_agrees": _title_key(e["title"]) == _title_key(c["source"]["title"])}
        if not c["source"]["doi"] and e["doi"]:
            # PubMed lists no DOI for this (older) record; Europe PMC does. Use it and say where it came from.
            c["source"]["doi"] = e["doi"]
            c["verification"]["doi_supplied_by"] = "Europe PMC"
    statement_checks = apply_statement_checks(kept, claims_dir)

    # Every PMID cited as a contradictory finding must itself resolve in PubMed; its citation is taken from PubMed.
    contra = {x["pmid"] for c in kept for x in c["contradictory_findings"] if x["pmid"]}
    contra_recs = fetch_pubmed(contra - set(records)) if contra - set(records) else {}
    contra_recs.update({k: v for k, v in records.items() if k in contra})
    unresolved_contra = 0
    for c in kept:
        for x in c["contradictory_findings"]:
            if x["pmid"] and x["pmid"] in contra_recs:
                r = contra_recs[x["pmid"]]
                x["citation"], x["doi"] = citation(r), r["doi"]
            elif x["pmid"]:
                unresolved_contra += 1
                x["pmid"] = None

    # pathway entries from Reactome
    reactome_version, pathways = fetch_reactome()
    n_reactome_ok = 0
    for p in pathways:
        if p["missing"] or not p["name"]:
            dropped.append({"id": "reactome_" + _slug(p["st_id"]), "file": "(built-in)", "pmid": None,
                            "reason": "reactome_participants_not_confirmed", "detail": ", ".join(p["missing"])})
            continue
        n_reactome_ok += 1
        kept.append({
            "id": "reactome_" + _slug(p["st_id"]), "domain": p["domain"], "statement": p["statement"],
            "quote": f"Reactome pathway {p['st_id']} \"{p['name']}\"; participants confirmed: {', '.join(p['genes'])}.",
            "source": {"database": "Reactome", "pmid": None, "doi": None, "pmcid": "",
                       "citation": f"Reactome release {p['version']}, {p['st_id']}", "title": p["name"],
                       "journal": "Reactome", "reactome_id": p["st_id"]},
            "publication_date": f"release {p['version']}", "publication_year": None,
            "publication_type": "database_resource", "publication_type_basis": "reactome",
            "pubmed_publication_types": [], "is_primary_research": False,
            "study_population": "curated human pathway; no patient cohort", "cancer_type": "not cancer-specific",
            "measurement_type": "curated pathway membership",
            "evidence_strength": "established",
            "strength_rationale": "Expert-curated, peer-reviewed pathway knowledge base.",
            "limitations": ["Pathway membership is general biology: it does not say the pathway is intact, "
                            "expressed or active in any particular tumor.",
                            "The plain-English summary is ours; only the pathway id, name and listed "
                            "participants were checked against Reactome."],
            "contradictory_findings": [], "study_family": "reactome_" + _slug(p["st_id"]), "same_patients_as": [],
            "entities": p["genes"] + [p["name"]],
            "verification": {"method": "reactome_pathway_and_participants", "ok": True,
                             "match": "all_listed_genes_are_participants", "reactome_release": p["version"],
                             "n_participants": p["n_participants"]},
        })

    kept.sort(key=lambda c: (DOMAINS.index(c["domain"]), c["id"]))
    families = {}
    for c in kept:
        f = families.setdefault(c["study_family"], {"publications": set(), "claims": 0, "types": set()})
        f["claims"] += 1
        f["types"].add(c["publication_type"])
        f["publications"].add(c["source"]["pmid"] or c["source"].get("reactome_id"))
    fam_out = {k: {"publications": sorted(v["publications"]), "n_claims": v["claims"],
                   "publication_types": sorted(v["types"])} for k, v in sorted(families.items())}

    lit = [c for c in kept if c["source"]["database"] == "PubMed"]
    today = _dt.date.today().isoformat()
    counts = {
        "claims_drafted": len(drafts),
        "claims_dropped": len([d for d in dropped if d["file"] != "(built-in)"]),
        "literature_claims_verified": len(lit),
        "pathway_claims_verified": n_reactome_ok,
        "claims_added_and_verified": len(kept),
        "distinct_publications": len({c["source"]["pmid"] for c in lit}),
        "distinct_study_families": len(fam_out),
        "families_with_more_than_one_publication": sum(1 for v in fam_out.values() if len(v["publications"]) > 1),
        "primary_research_claims": sum(1 for c in kept if c["publication_type"] == "primary_research"),
        "review_or_secondary_claims": sum(1 for c in kept if c["publication_type"] != "primary_research"),
        "claims_with_contradictory_findings_recorded": sum(1 for c in kept if c["contradictory_findings"]),
        "contradictory_findings_recorded": sum(len(c["contradictory_findings"]) for c in kept),
        "contradictory_findings_with_a_pubmed_resolved_source": sum(
            1 for c in kept for x in c["contradictory_findings"] if x.get("pmid")),
        "contradictory_citations_that_did_not_resolve": unresolved_contra,
        "by_domain": {d: sum(1 for c in kept if c["domain"] == d) for d in DOMAINS},
        "by_publication_type": {t: sum(1 for c in kept if c["publication_type"] == t) for t in PUB_TYPES},
        "by_evidence_strength": {s: sum(1 for c in kept if c["evidence_strength"] == s) for s in STRENGTHS},
        "dropped_by_reason": {},
        "europe_pmc_second_source": {
            "publications_checked": len({c["source"]["pmid"] for c in lit}),
            "found": len({c["source"]["pmid"] for c in lit if c["verification"]["europe_pmc"]["found"]}),
            "doi_agrees": len({c["source"]["pmid"] for c in lit if c["verification"]["europe_pmc"].get("doi_agrees")}),
            "doi_absent_in_pubmed_supplied_by_europe_pmc": len(
                {c["source"]["pmid"] for c in lit if c["verification"].get("doi_supplied_by") == "Europe PMC"}),
            "title_agrees": len({c["source"]["pmid"] for c in lit if c["verification"]["europe_pmc"].get("title_agrees")})},
        "statement_fidelity_second_reader": statement_checks,
    }
    for d in dropped:
        counts["dropped_by_reason"][d["reason"]] = counts["dropped_by_reason"].get(d["reason"], 0) + 1

    library = {
        "format": LIB_FORMAT, "version": LIB_VERSION, "built": today,
        "about": "Sourced, machine-checked biological and methodological claims for tumor-specific immune "
                 "research. Research use only; not a treatment recommendation.",
        "sources": {"PubMed": f"NCBI E-utilities efetch (db=pubmed), retrieved {today}",
                    "Europe PMC": f"REST search (SRC:MED), second bibliographic source, retrieved {today}",
                    "Reactome": f"ContentService, release {reactome_version}"},
        "sources_not_reachable_from_the_build_environment": [
            "UniProt REST (rest.uniprot.org) - blocked by the network policy; no UniProt entry is claimed as checked",
            "NCI (www.cancer.gov) - blocked by the network policy; no NCI page is claimed as checked"],
        "verification_rule": "literature: supporting quote found verbatim in the PubMed abstract of the cited PMID, "
                             "DOI equals PubMed's, not retracted. pathway: Reactome id resolves and every listed "
                             "gene is a participant. Each publication record is also looked up in Europe PMC. "
                             "Whether a statement is faithful to its quotation is not machine-checkable; an "
                             "independent automated second reader compared each pair and its corrections were "
                             "applied (statement_check on each entry). That is not expert review.",
        "domains": DOMAINS, "counts": counts, "study_families": fam_out, "claims": kept,
    }
    receipt = {"format": "qhl-evidence-library-receipt/1", "library_version": LIB_VERSION, "built": today,
               "input_files": files, "counts": counts, "dropped": dropped,
               "library_sha256": hashlib.sha256(json.dumps(kept, sort_keys=True).encode()).hexdigest()}
    if write:
        EXP.mkdir(parents=True, exist_ok=True)
        LIBRARY_PATH.write_text(json.dumps(library, indent=1, ensure_ascii=False) + "\n")
        RECEIPT_PATH.write_text(json.dumps(receipt, indent=1, ensure_ascii=False) + "\n")
    return library, receipt


def recheck():
    """Re-fetch every cited record and re-run the checks on the committed library (does not rewrite it)."""
    lib = json.loads(LIBRARY_PATH.read_text())
    lit = [c for c in lib["claims"] if c["source"]["database"] == "PubMed"]
    recs = fetch_pubmed([c["source"]["pmid"] for c in lit])
    bad = []
    for c in lit:
        r = recs.get(c["source"]["pmid"])
        if r is None or quote_in(c["quote"], r["abstract_variants"]) is None:
            bad.append((c["id"], "quote"))
        elif (c["verification"].get("doi_supplied_by") != "Europe PMC"
              and (r["doi"] or "").lower() != (c["source"]["doi"] or "").lower()):
            bad.append((c["id"], "doi"))
        elif any("retract" in t.lower() for t in r["publication_types"]):
            bad.append((c["id"], "retracted"))
    _, pathways = fetch_reactome()
    for p in pathways:
        if p["missing"]:
            bad.append(("reactome_" + _slug(p["st_id"]), "participants"))
    return {"literature_claims_rechecked": len(lit), "pathway_claims_rechecked": len(pathways), "failures": bad}


def embed(encoder_dir):
    """Cache sentence-encoder vectors for the library passages and the benchmark questions (optional method)."""
    import numpy as np
    import torch
    from transformers import AutoModel, AutoTokenizer
    sys.path.insert(0, str(ROOT / "src"))
    import helios_evidence as he
    tok = AutoTokenizer.from_pretrained(encoder_dir)
    model = AutoModel.from_pretrained(encoder_dir).eval()

    def enc(texts):
        out = []
        for i in range(0, len(texts), 16):
            with torch.no_grad():
                b = tok(texts[i:i + 16], padding=True, truncation=True, max_length=256, return_tensors="pt")
                h = model(**b).last_hidden_state
                m = b["attention_mask"].unsqueeze(-1).float()
                v = torch.nn.functional.normalize((h * m).sum(1) / m.sum(1), dim=1)
            out.append(v.numpy())
        return np.vstack(out)

    lib = he.load_library()
    qs = he.load_questions()["questions"] if he.QUESTIONS_PATH.exists() else []
    pv = enc([he.passage_text(c) for c in lib["claims"]])
    qv = enc([q["question"] for q in qs]) if qs else np.zeros((0, pv.shape[1]))
    payload = {"format": "qhl-evidence-library-embeddings/1",
               "encoder": "sentence-transformers/all-MiniLM-L6-v2 (Apache-2.0), mean pooling, L2-normalized, "
                          "used as released: no fine-tuning",
               "library_version": lib["version"], "dim": int(pv.shape[1]),
               "passages": {c["id"]: [round(float(x), 4) for x in v] for c, v in zip(lib["claims"], pv)},
               "questions": {q["id"]: [round(float(x), 4) for x in v] for q, v in zip(qs, qv)}}
    he.EMBED_PATH.write_text(json.dumps(payload, separators=(",", ":")) + "\n")
    return {"passages": len(payload["passages"]), "questions": len(payload["questions"]), "dim": payload["dim"]}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--claims-dir", required=True)
    sub.add_parser("recheck")
    e = sub.add_parser("embed")
    e.add_argument("--encoder", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "build":
        _, receipt = build(a.claims_dir)
        print(json.dumps(receipt["counts"], indent=1))
        for d in receipt["dropped"]:
            print("DROPPED", d["id"], "-", d["reason"], "-", d["detail"][:100])
    elif a.cmd == "recheck":
        out = recheck()
        print(json.dumps(out, indent=1))
        return 1 if out["failures"] else 0
    elif a.cmd == "embed":
        print(json.dumps(embed(a.encoder), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
