#!/usr/bin/env python3
"""helios_evidence2_build: assemble and machine-check evidence library 2 (needs network; not run in CI).

    python src/helios_evidence2_build.py harvest --out .data-cache/evlib2      # find and fetch candidate abstracts
    python src/helios_evidence2_build.py check   DRAFT.json ABSTRACTS.txt      # check one drafted batch locally
    python src/helios_evidence2_build.py build   --claims-dir .data-cache/evlib2
    python src/helios_evidence2_build.py recheck                               # re-verify the committed library
    python src/helios_evidence2_build.py embed   --encoder DIR                 # cache sentence-encoder vectors

Library 2 keeps every entry of library 1 and adds publications found by the topical PubMed searches listed in
experiments/evidence-library-2/topic-queries.json. The verification rule is the one library 1 used (see
helios_evidence_build): a literature claim is kept only when its PMID resolves to a PubMed record with an
abstract, its quotation occurs verbatim in that abstract, its DOI is PubMed's, the record is not retracted, and
an independent reader has compared the plain-English statement with the abstract. In addition every claim now
carries a structured biological `context` (helios_context) that must pass vocabulary and consistency checks.

Abstracts are fetched into a git-ignored directory and are never committed: only the short supporting quote,
the abstract's SHA-256 and the metadata are stored.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
import time
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helios_context as hc            # noqa: E402
import helios_evidence_build as heb    # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EXP1 = ROOT / "experiments" / "evidence-library-1"
EXP = ROOT / "experiments" / "evidence-library-2"
QUERIES_PATH = EXP / "topic-queries.json"
LIBRARY_PATH = EXP / "library.json"
RECEIPT_PATH = EXP / "verification-receipt.json"
LIB_FORMAT = "qhl-evidence-library/2"
LIB_VERSION = "2.0.0"
ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
BATCH = 62

DOMAINS = ["cancer_biology", "tumor_genetics_expression", "transcription_regulation", "protein_biology",
           "rna_protein_measurement", "tumor_heterogeneity", "antigen_presentation", "immune_recognition",
           "immunology", "tumor_microenvironment", "immune_response_measurement", "clinical_endpoints"]
REQUIRED = ["id", "domain", "statement", "quote", "source", "publication_type", "study_population",
            "evidence_strength", "strength_rationale", "limitations", "contradictory_findings", "cohort_keys",
            "entities", "context"]


def harvest(out_dir):
    """Run every topical search, fetch the candidate abstracts and write them in drafting batches."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    spec = json.loads(QUERIES_PATH.read_text())
    lib1 = json.loads((EXP1 / "library.json").read_text())
    used = {c["source"].get("pmid") for c in lib1["claims"] if c["source"].get("pmid")}
    journals = " OR ".join(f'"{j}"[jour]' for j in spec["journals"])
    found, log = {}, []
    def run(term):
        body = urllib.parse.urlencode({"db": "pubmed", "term": term, "retmax": spec["per_query"], "sort": "relevance",
                                       "retmode": "json"}).encode()
        time.sleep(0.4)
        res = json.loads(heb._get(ESEARCH, data=body))["esearchresult"]
        return res.get("idlist", []), int(res.get("count", 0))

    for domain, q in spec["queries"]:
        ids, total = run(f"({q}) AND ({spec['filters']}) AND ({journals})")
        used_form = "as_written"
        alt = spec.get("relaxed", {}).get(q)
        if total < 6 and alt:
            more, total = run(f"({alt}) AND ({spec['filters']}) AND ({journals})")
            ids, used_form = ids + [i for i in more if i not in ids], "relaxed"
            if total < 6:
                more, total = run(f"({alt}) AND ({spec['filters']})")
                ids, used_form = ids + [i for i in more if i not in ids], "relaxed_any_journal"
        new = 0
        for pmid in ids:
            if pmid in used or pmid in found:
                continue
            found[pmid] = {"domain": domain, "query": q}
            new += 1
        log.append({"domain": domain, "query": q, "form": used_form, "total_hits": total, "taken": len(ids), "new": new})
    recs = heb.fetch_pubmed(found)
    keep = []
    for pmid, meta in found.items():
        r = recs.get(pmid)
        if not r or not r["has_abstract"] or len(r["abstract_variants"][0]) < 400:
            continue
        if {t.lower() for t in r["publication_types"]} & {"retracted publication", "retraction of publication",
                                                          "published erratum", "comment", "editorial", "news"}:
            continue
        keep.append((meta["domain"], pmid))
    order = {d: i for i, d in enumerate(DOMAINS)}
    keep.sort(key=lambda t: (order[t[0]], hashlib.sha256(t[1].encode()).hexdigest()))
    batches = [keep[i:i + BATCH] for i in range(0, len(keep), BATCH)]
    index = {}
    for b, rows in enumerate(batches):
        lines = []
        for domain, pmid in rows:
            r = recs[pmid]
            index[pmid] = b
            lines += [f"=== PMID {pmid}", f"DOI: {r['doi']}", f"TITLE: {r['title']}", f"JOURNAL: {r['journal']}",
                      f"YEAR: {r['year']}", f"PUBMED_TYPES: {'; '.join(r['publication_types'])}",
                      f"REGISTRY_IDS: {', '.join(r['registry_ids'])}", f"SEARCH_DOMAIN: {domain}",
                      f"ABSTRACT: {r['abstract_variants'][1]}", ""]
        (out / f"abstracts_{b:02d}.txt").write_text("\n".join(lines))
    (out / "harvest_log.json").write_text(json.dumps({"queries": log, "candidates": len(keep), "batches": len(batches),
                                                      "batch_of_pmid": index}, indent=1))
    print(f"{len(spec['queries'])} searches -> {len(found)} new PMIDs -> {len(keep)} usable abstracts in {len(batches)} batches")
    return 0


def read_abstracts(path):
    """-> {pmid: {"doi":..., "abstract":..., "registry":[...]}} from a harvested batch file."""
    out = {}
    for block in Path(path).read_text().split("=== PMID ")[1:]:
        pmid = block.split("\n", 1)[0].strip()
        m = re.search(r"\nABSTRACT: (.*)", block, re.S)
        d = re.search(r"\nDOI: (.*)", block)
        g = re.search(r"\nREGISTRY_IDS: (.*)", block)
        out[pmid] = {"abstract": m.group(1).strip() if m else "", "doi": d.group(1).strip() if d else "",
                     "registry": [x.strip() for x in (g.group(1) if g else "").split(",") if x.strip()]}
    return out


def draft_problems(c, abstracts, seen_quotes=None, seen_ids=None):
    """Problems with one drafted claim, checked against a local abstract file (no network)."""
    probs = []
    miss = [k for k in REQUIRED if k not in c]
    if miss:
        return ["missing " + ",".join(miss)]
    pmid = str(c["source"].get("pmid", "")).strip()
    if pmid not in abstracts:
        probs.append("pmid is not in this batch's abstracts file")
    else:
        if not heb.quote_in(c["quote"], [abstracts[pmid]["abstract"]]):
            probs.append("QUOTE NOT VERBATIM in the abstract")
        if (c["source"].get("doi") or "").lower() != abstracts[pmid]["doi"].lower():
            probs.append(f"doi must be {abstracts[pmid]['doi']!r}")
    if c["domain"] not in DOMAINS:
        probs.append("unknown domain")
    if c["publication_type"] not in heb.PUB_TYPES:
        probs.append("unknown publication_type")
    if c["evidence_strength"] not in heb.STRENGTHS:
        probs.append("unknown evidence_strength")
    if not re.fullmatch(r"[a-z0-9_]{6,70}", str(c["id"])):
        probs.append("id must be 6-70 chars of a-z 0-9 _")
    if not (40 <= len(c["statement"]) <= 520):
        probs.append("statement must be 40-520 characters")
    if not (60 <= len(c["quote"]) <= 700):
        probs.append("quote must be 60-700 characters (one or two full sentences)")
    if not isinstance(c["limitations"], list) or not c["limitations"]:
        probs.append("limitations must be a non-empty list")
    if not isinstance(c["entities"], list) or not (4 <= len(c["entities"]) <= 12):
        probs.append("entities must list 4-12 keywords")
    if not isinstance(c["cohort_keys"], list):
        probs.append("cohort_keys must be a list (may be empty)")
    if not isinstance(c["contradictory_findings"], list):
        probs.append("contradictory_findings must be a list (may be empty)")
    probs += ["context: " + p for p in hc.validate(c["context"])]
    if seen_quotes is not None:
        if c["quote"] in seen_quotes:
            probs.append("duplicate quote")
        seen_quotes.add(c["quote"])
    if seen_ids is not None:
        if pmid in seen_ids:
            probs.append("second claim for the same PMID (one claim per publication)")
        seen_ids.add(pmid)
    return probs


def check(draft_path, abstracts_path):
    claims = json.loads(Path(draft_path).read_text())
    abstracts = read_abstracts(abstracts_path)
    bad, sq, si = 0, set(), set()
    for c in claims:
        probs = draft_problems(c, abstracts, sq, si)
        if probs:
            bad += 1
            print(c.get("id"), "->", "; ".join(probs))
    from collections import Counter
    print(f"{len(claims)} claims; {bad} with problems")
    for dim in ("evidence_system", "finding_direction", "evidence_design"):
        print(" ", dim, dict(Counter(c.get("context", {}).get(dim) for c in claims)))
    return 1 if bad else 0


REVIEW_VERDICTS = ("supported", "revise", "unsupported")


def apply_review(claim, review):
    """Apply one independent review to one drafted claim. -> (claim or None, record of what was done)."""
    rec = {"checked": True, "result": None, "revised": False, "problem_found": review.get("problem"),
           "context_corrected": sorted((review.get("context_corrections") or {}).keys())}
    v = review["statement_verdict"]
    if v == "unsupported":
        rec["result"] = "not_supported"
        return None, rec
    c = dict(claim)
    if v == "revise":
        c["statement_drafted"] = claim["statement"]
        c["statement"] = review["revised_statement"].strip()
        rec["result"], rec["revised"] = "revised_by_independent_check", True
    else:
        rec["result"] = "supported_by_abstract"
    ctx = dict(claim["context"])
    ctx.update(review.get("context_corrections") or {})
    c["context"] = ctx
    if review.get("limitations_ok") is False and review.get("limitations"):
        c["limitations"] = list(review["limitations"])
    return c, rec


def review_problems(claims, reviews):
    probs = []
    if [c["id"] for c in claims] != [r.get("id") for r in reviews]:
        return ["review must hold one object per claim, same ids, same order"]
    for c, r in zip(claims, reviews):
        v = r.get("statement_verdict")
        if v not in REVIEW_VERDICTS:
            probs.append(f"{c['id']}: unknown statement_verdict {v!r}")
            continue
        if v == "revise":
            rs = r.get("revised_statement")
            if not isinstance(rs, str) or not (40 <= len(rs.strip()) <= 520):
                probs.append(f"{c['id']}: revise needs revised_statement of 40-520 characters")
        if v != "supported" and not r.get("problem"):
            probs.append(f"{c['id']}: say what the problem was")
        cc = r.get("context_corrections")
        if not isinstance(cc, dict):
            probs.append(f"{c['id']}: context_corrections must be an object")
            continue
        if v != "unsupported":
            ctx = dict(c["context"])
            ctx.update(cc)
            probs += [f"{c['id']}: corrected context: {p}" for p in hc.validate(ctx)]
        if r.get("limitations_ok") is False and not (isinstance(r.get("limitations"), list) and r["limitations"]):
            probs.append(f"{c['id']}: limitations_ok false needs a corrected limitations list")
    return probs


def check_review(draft_path, review_path):
    claims = json.loads(Path(draft_path).read_text())
    reviews = json.loads(Path(review_path).read_text())
    probs = review_problems(claims, reviews)
    for p in probs:
        print(p)
    from collections import Counter
    print(dict(Counter(r.get("statement_verdict") for r in reviews)),
          "context corrected:", sum(1 for r in reviews if r.get("context_corrections")))
    print(f"{len(probs)} problems")
    return 1 if probs else 0


def check_context(in_path, ctx_path):
    items = json.loads(Path(in_path).read_text())
    ctxs = json.loads(Path(ctx_path).read_text())
    probs = []
    if [i["id"] for i in items] != [c.get("id") for c in ctxs]:
        probs.append("one object per claim, same ids, same order")
    else:
        for c in ctxs:
            probs += [f"{c['id']}: {p}" for p in hc.validate(c.get("context"))]
            if not isinstance(c.get("cohort_keys"), list):
                probs.append(f"{c['id']}: cohort_keys must be a list")
    for p in probs:
        print(p)
    print(f"{len(probs)} problems")
    return 1 if probs else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    h = sub.add_parser("harvest"); h.add_argument("--out", required=True)
    c = sub.add_parser("check"); c.add_argument("draft"); c.add_argument("abstracts")
    r = sub.add_parser("check-review"); r.add_argument("draft"); r.add_argument("review")
    x = sub.add_parser("check-context"); x.add_argument("items"); x.add_argument("contexts")
    a = ap.parse_args(argv)
    if a.cmd == "harvest":
        return harvest(a.out)
    if a.cmd == "check":
        return check(a.draft, a.abstracts)
    if a.cmd == "check-review":
        return check_review(a.draft, a.review)
    if a.cmd == "check-context":
        return check_context(a.items, a.contexts)
    return 2


if __name__ == "__main__":
    sys.exit(main())
