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
    spec = json.loads(QUERIES_PATH.read_text(encoding="utf-8"))
    lib1 = json.loads((EXP1 / "library.json").read_text(encoding="utf-8"))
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
        (out / f"abstracts_{b:02d}.txt").write_text("\n".join(lines), encoding="utf-8")
    (out / "harvest_log.json").write_text(json.dumps({"queries": log, "candidates": len(keep), "batches": len(batches),
                                                      "batch_of_pmid": index}, indent=1))
    print(f"{len(spec['queries'])} searches -> {len(found)} new PMIDs -> {len(keep)} usable abstracts in {len(batches)} batches")
    return 0


def read_abstracts(path):
    """-> {pmid: {"doi":..., "abstract":..., "registry":[...]}} from a harvested batch file."""
    out = {}
    for block in Path(path).read_text(encoding="utf-8").split("=== PMID ")[1:]:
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
    claims = json.loads(Path(draft_path).read_text(encoding="utf-8"))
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
    claims = json.loads(Path(draft_path).read_text(encoding="utf-8"))
    reviews = json.loads(Path(review_path).read_text(encoding="utf-8"))
    probs = review_problems(claims, reviews)
    for p in probs:
        print(p)
    from collections import Counter
    print(dict(Counter(r.get("statement_verdict") for r in reviews)),
          "context corrected:", sum(1 for r in reviews if r.get("context_corrections")))
    print(f"{len(probs)} problems")
    return 1 if probs else 0


def check_context(in_path, ctx_path):
    items = json.loads(Path(in_path).read_text(encoding="utf-8"))
    ctxs = json.loads(Path(ctx_path).read_text(encoding="utf-8"))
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


# ------------------------------------------------------------------------------------------- Reactome (v2)
# (stable id, domain, genes that must be listed participants, plain-English summary written by us). The id, the
# release's display name and every listed gene are checked against Reactome at build time; an entry that does
# not check out is dropped and recorded.
REACTOME_ENTRIES_V2 = [
    ("R-HSA-877300", "immunology", ["IFNG", "IFNGR1", "IFNGR2", "JAK1", "JAK2", "STAT1", "IRF1", "CIITA"],
     "Interferon-gamma acts through its two-chain receptor (IFNGR1/IFNGR2), the kinases JAK1 and JAK2 and the "
     "transcription factor STAT1; target genes include IRF1 and CIITA, which in turn raise HLA expression."),
    ("R-HSA-909733", "immunology", ["IFNAR1", "IFNAR2", "JAK1", "TYK2", "STAT1", "STAT2", "IRF9"],
     "Type I interferons (alpha/beta) signal through the IFNAR1/IFNAR2 receptor, the kinases JAK1 and TYK2, and "
     "a STAT1-STAT2-IRF9 complex that switches on interferon-stimulated genes."),
    ("R-HSA-389948", "immune_recognition", ["PDCD1", "CD274", "PDCD1LG2", "PTPN11", "CD247"],
     "PD-1 (PDCD1) on T cells binds PD-L1 (CD274) or PD-L2 (PDCD1LG2); the receptor recruits the phosphatase "
     "SHP-2 (PTPN11), which damps signalling from the T-cell receptor complex."),
    ("R-HSA-388841", "immune_recognition", ["CD28", "CD80", "CD86", "CTLA4", "PDCD1", "ICOS", "BTLA"],
     "The CD28 family regulates T-cell activation: CD28 binding CD80/CD86 co-stimulates, while CTLA-4, PD-1 and "
     "BTLA are inhibitory members; ICOS is a further co-stimulatory member."),
    ("R-HSA-202403", "immune_recognition", ["CD3E", "CD247", "LCK", "ZAP70", "LAT", "PLCG1"],
     "T-cell receptor signalling starts when the kinase LCK phosphorylates the CD3 chains; ZAP70 is recruited and "
     "phosphorylates the adaptor LAT, which assembles downstream signalling proteins such as PLC-gamma-1."),
    ("R-HSA-2132295", "antigen_presentation", ["CD74", "HLA-DRA", "HLA-DRB1", "HLA-DMA", "HLA-DMB", "CTSS"],
     "HLA class II presentation: the invariant chain (CD74) guides class II molecules to endosomes, where it is cut "
     "down by proteases such as cathepsin S and HLA-DM exchanges the leftover fragment for a peptide from "
     "ingested proteins."),
    ("R-HSA-983168", "antigen_presentation", ["UBA1", "UBE2D1", "CUL1", "SKP1", "PSMA1", "PSMB1", "PSMD1"],
     "Proteins that end up as HLA class I peptides are first tagged with ubiquitin (activating enzyme UBA1, "
     "conjugating enzymes such as UBE2D1, ligases such as the SKP1-CUL1 complex) and then degraded by the "
     "proteasome (core subunits such as PSMA1 and PSMB1 and regulatory subunits such as PSMD1)."),
    ("R-HSA-1236974", "antigen_presentation", ["B2M", "TAP1", "TAP2", "CALR", "PDIA3", "HLA-A"],
     "In the ER-phagosome cross-presentation route, peptides from internalised antigen are loaded onto HLA class I "
     "with the help of TAP, calreticulin and ERp57 (PDIA3); B2M is part of the class I molecule."),
    ("R-HSA-198933", "immune_recognition", ["KLRK1", "MICA", "MICB", "ULBP1", "NCR1", "KIR2DL1"],
     "Lymphoid cells read non-lymphoid cells through paired receptors and ligands: for example the activating "
     "receptor NKG2D (KLRK1) binds stress ligands MICA, MICB and ULBPs, and killer-cell immunoglobulin-like "
     "receptors such as KIR2DL1 read HLA class I."),
    ("R-HSA-380108", "tumor_microenvironment", ["CXCL9", "CXCL10", "CXCR3", "CCL19", "CCL21", "CCR7"],
     "Chemokines guide immune-cell movement by binding specific receptors; for example CXCL9 and CXCL10 bind CXCR3, "
     "and CCL19 and CCL21 bind CCR7."),
    ("R-HSA-451927", "immunology", ["IL2", "IL2RA", "IL2RB", "IL2RG", "IL15", "IL21", "JAK1", "JAK3"],
     "Interleukin-2 family cytokines (IL-2, IL-15, IL-21 and others) share the common gamma chain (IL2RG) and "
     "signal through JAK1 and JAK3; IL-2's high-affinity receptor also includes IL2RA (CD25) and IL2RB."),
    ("R-HSA-447115", "immunology", ["IL12A", "IL12B", "IL12RB1", "IL12RB2", "IL23A", "IL23R", "STAT4", "IFNG"],
     "Interleukin-12 family cytokines include IL-12 (IL12A/IL12B) and IL-23 (IL23A/IL12B); IL-12 signals through "
     "IL12RB1/IL12RB2 and STAT4 and drives interferon-gamma production."),
    ("R-HSA-1059683", "immunology", ["IL6", "IL6R", "IL6ST", "JAK1", "STAT3", "SOCS3"],
     "Interleukin-6 binds IL6R and the shared signalling chain gp130 (IL6ST), activating JAK1 and STAT3; SOCS3 is "
     "a feedback inhibitor of this signal."),
    ("R-HSA-168898", "immunology", ["TLR4", "TLR3", "TLR9", "MYD88", "TICAM1", "IRAK4", "TRAF6"],
     "Toll-like receptors such as TLR3, TLR4 and TLR9 recognise microbial or danger molecules and signal through "
     "adaptors MYD88 and TRIF (TICAM1) and kinases such as IRAK4, leading to inflammatory gene expression."),
    ("R-HSA-5358508", "tumor_genetics_expression", ["MLH1", "MSH2", "MSH6", "PMS2", "EXO1"],
     "DNA mismatch repair removes replication errors: MSH2 with MSH6 (or MSH3) recognises mismatches and MLH1 with "
     "PMS2 directs their excision; loss of these genes is the cause of mismatch-repair-deficient tumours."),
    ("R-HSA-5693532", "tumor_genetics_expression", ["BRCA1", "BRCA2", "ATM", "RAD51", "PALB2", "XRCC5", "XRCC6"],
     "DNA double-strand breaks are repaired by homologous recombination (BRCA1, BRCA2, PALB2, RAD51) or by "
     "non-homologous end joining (KU70/KU80, XRCC6/XRCC5); ATM senses the break."),
    ("R-HSA-3700989", "transcription_regulation", ["TP53", "MDM2", "CDKN1A", "BAX", "BBC3", "GADD45A"],
     "TP53 is a transcription factor whose targets include cell-cycle arrest genes such as CDKN1A (p21) and "
     "GADD45A and cell-death genes such as BAX and PUMA (BBC3); MDM2 is a target that in turn restrains TP53."),
    ("R-HSA-5633007", "transcription_regulation", ["TP53", "MDM2", "MDM4", "ATM", "CHEK2", "USP7"],
     "TP53 activity is controlled by its inhibitors MDM2 and MDM4, by the deubiquitinase USP7, and by DNA-damage "
     "kinases such as ATM and CHEK2 that phosphorylate and stabilise it."),
    ("R-HSA-72172", "transcription_regulation", ["SF3B1", "U2AF1", "SRSF2", "SNRNP70", "PRPF8"],
     "Messenger RNA splicing is carried out by the spliceosome; SF3B1, U2AF1 and SRSF2, which are recurrently "
     "mutated in some cancers, are among its components, together with core proteins such as PRPF8."),
    ("R-HSA-927802", "protein_biology", ["UPF1", "UPF2", "UPF3B", "SMG1", "EIF4A3", "MAGOH"],
     "Nonsense-mediated decay degrades messenger RNAs that carry a premature stop codon; UPF1, its kinase SMG1 and "
     "exon-junction-complex proteins (EIF4A3, MAGOH) take part. Frameshift-derived transcripts can be removed this "
     "way before any protein is made."),
    ("R-HSA-177929", "cancer_biology", ["EGFR", "EGF", "GRB2", "SOS1", "KRAS", "CBL"],
     "EGFR is a receptor tyrosine kinase activated by ligands such as EGF; it signals through GRB2 and SOS1 to RAS "
     "proteins such as KRAS, and is switched off in part by the ubiquitin ligase CBL."),
    ("R-HSA-6802957", "cancer_biology", ["BRAF", "KRAS", "NRAS", "MAP2K1", "MAPK1", "MAPK3"],
     "Oncogenic MAPK signalling: activating mutations in RAS (KRAS, NRAS) or BRAF drive constitutive signalling "
     "through MEK (MAP2K1) to ERK (MAPK1, MAPK3)."),
    ("R-HSA-2219528", "cancer_biology", ["PIK3CA", "PIK3R1", "PTEN", "AKT1", "MTOR"],
     "PI3K/AKT signalling in cancer: activating PIK3CA or PIK3R1 alterations, or loss of the phosphatase PTEN, "
     "increase signalling through AKT and downstream mTOR."),
    ("R-HSA-109581", "cancer_biology", ["CASP3", "CASP8", "CASP9", "BCL2", "BAX", "APAF1"],
     "Apoptosis is executed by caspases (initiators CASP8 and CASP9, executioner CASP3); the BCL-2 family (pro-"
     "survival BCL2 and pro-death BAX) controls the mitochondrial route that activates APAF1 and CASP9."),
    ("R-HSA-69620", "cancer_biology", ["ATM", "ATR", "CHEK1", "CHEK2", "TP53", "MAD2L1", "BUB1B"],
     "Cell-cycle checkpoints halt division after DNA damage (ATM, ATR, CHEK1, CHEK2, TP53) or until chromosomes are "
     "properly attached to the spindle (MAD2L1, BUB1B)."),
]


def reactome_context():
    return {"cancer_type": "not_cancer_specific", "evidence_system": "curated_knowledge", "species": "human",
            "specimen": "not_applicable", "collection_context": "not_applicable", "tumor_site": "not_applicable",
            "immune_cell_source": "not_applicable", "measurement_classes": ["other_measurement"],
            "timing": "not_applicable", "observation_level": "not_applicable",
            "evidence_design": "curated_knowledge", "finding_direction": "positive",
            "context_note": "curated pathway membership; says nothing about any particular tumour"}


# -------------------------------------------------------------------------------------------- families/splits
SEED = "helios-evidence-2"
TEST_SHARE = 0.4
LARGE_FAMILY = 8
V1_LIBRARY = ROOT / "experiments" / "evidence-library-1" / "library.json"


def cohort_key(k):
    """Normalise a cohort / trial / resource name so 'CheckMate 067' and 'CHECKMATE-067' meet."""
    return re.sub(r"[^A-Z0-9]+", "", str(k).upper())


def assign_families_v2(claims):
    """Claims share a study family when they cite the same PMID, share a library-1 family, or rest on the same
    named patients / trial / data resource (cohort_keys, including PubMed's trial registry ids). Joining on data
    resources is deliberately conservative: two papers that re-analyse TCGA are in one family."""
    uf = heb._UF()
    for c in claims:
        node = "pmid:" + str(c["source"]["pmid"] or c["source"].get("reactome_id"))
        uf.find(node)
        if c.get("study_family_v1"):
            uf.union(node, "v1:" + c["study_family_v1"])
        for k in c.get("cohort_keys") or []:
            if cohort_key(k):
                uf.union(node, "cohort:" + cohort_key(k))
    groups = {}
    for c in claims:
        root = uf.find("pmid:" + str(c["source"]["pmid"] or c["source"].get("reactome_id")))
        groups.setdefault(root, []).append(c)
    for members in groups.values():
        v1 = sorted({m["study_family_v1"] for m in members if m.get("study_family_v1")})
        if v1:
            name = v1[0]
        else:
            first = min(members, key=lambda m: str(m["source"]["pmid"] or m["source"].get("reactome_id")))
            name = "pmid_" + str(first["source"]["pmid"]) if first["source"]["pmid"] else first["id"]
        for m in members:
            m["study_family"] = name
    return claims


def split_of(family, members):
    """dev: every family that holds a library-1 claim (those were used to build and tune earlier methods), every
    family larger than LARGE_FAMILY claims, and curated pathway entries. Remaining families are reserved for the
    fresh test by a fixed hash of the family name (about TEST_SHARE of them). Whole families move together."""
    if any(m.get("origin") == "library-1" for m in members):
        return "dev", "family holds a library-1 claim"
    if any(m["source"]["database"] != "PubMed" for m in members):
        return "dev", "curated pathway entry"
    if len(members) > LARGE_FAMILY:
        return "dev", f"family has more than {LARGE_FAMILY} claims"
    h = int(hashlib.sha256((SEED + ":" + family).encode()).hexdigest()[:8], 16) / 0xFFFFFFFF
    return ("test", "hash-reserved") if h < TEST_SHARE else ("dev", "hash")


def _context_text(ctx):
    cancer = hc.label(ctx.get("cancer_type", "")) + (f" ({ctx['cancer_subtype']})" if ctx.get("cancer_subtype") else "")
    meas = "; ".join(hc.label(m) for m in ctx.get("measurement_classes") or [])
    return cancer, meas


def _load_v1_contexts(claims_dir):
    out = {}
    for p in sorted(Path(claims_dir).glob("v1ctx_*.json")):
        for c in json.loads(p.read_text(encoding="utf-8")):
            out[c["id"]] = c
    return out


def build(claims_dir, write=True):
    import datetime as _dt
    claims_dir = Path(claims_dir)
    dropped, staged = [], []

    def drop(c, reason, detail=""):
        dropped.append({"id": c.get("id"), "file": c.get("_file"), "pmid": str((c.get("source") or {}).get("pmid") or ""),
                        "reason": reason, "detail": detail})

    # 1. library-1 claims (all development data), with the biological context annotated for this release
    v1 = json.loads(V1_LIBRARY.read_text(encoding="utf-8"))
    v1ctx = _load_v1_contexts(claims_dir)
    v1_literature = 0
    for c in v1["claims"]:
        if c["source"]["database"] != "PubMed":
            continue                                  # library-1 Reactome entries are rebuilt below
        a = v1ctx.get(c["id"])
        if a is None or hc.validate(a["context"]):
            drop(dict(c, _file="library-1"), "library1_claim_without_valid_context")
            continue
        n = dict(c)
        n["context"] = a["context"]
        n["cohort_keys"] = list(a.get("cohort_keys") or [])
        n["study_family_v1"] = c["study_family"]
        n["origin"] = "library-1"
        n["context_basis"] = "annotated from the cited abstract by a separate automated reader for library 2"
        n["_file"] = "library-1"
        staged.append(n)
        v1_literature += 1

    # 2. new drafted claims, each with an independent review
    drafted, reviewed_files, review_stats = 0, [], {"supported": 0, "revise": 0, "unsupported": 0,
                                                     "context_corrected": 0, "limitations_corrected": 0}
    for p in sorted(claims_dir.glob("claims_*.json")):
        nn = p.stem.split("_")[1]
        drafts = json.loads(p.read_text(encoding="utf-8"))
        drafted += len(drafts)
        rp = claims_dir / f"review_{nn}.json"
        if not rp.exists():
            for c in drafts:
                drop(dict(c, _file=p.name), "not_independently_reviewed")
            reviewed_files.append({"file": p.name, "n": len(drafts), "review": None})
            continue
        reviews = json.loads(rp.read_text(encoding="utf-8"))
        probs = review_problems(drafts, reviews)
        if probs:
            raise SystemExit(f"{rp.name}: {probs[:3]}")
        reviewed_files.append({"file": p.name, "n": len(drafts), "review": rp.name})
        for c, r in zip(drafts, reviews):
            review_stats[r["statement_verdict"]] += 1
            review_stats["context_corrected"] += bool(r.get("context_corrections"))
            review_stats["limitations_corrected"] += r.get("limitations_ok") is False
            c = dict(c, _file=p.name)
            kept_c, rec = apply_review(c, r)
            if kept_c is None:
                drop(c, "independent_reviewer_found_statement_unsupported", r.get("problem") or "")
                continue
            kept_c["statement_check"] = rec
            kept_c["origin"] = "library-2"
            staged.append(kept_c)

    # 3. PubMed: every cited record re-fetched; quote verbatim, DOI, abstract present, not retracted
    records = heb.fetch_pubmed([c["source"]["pmid"] for c in staged])
    kept, seen_pmid_new, seen_id = [], set(), set()
    for c in staged:
        pmid = str(c["source"]["pmid"]).strip()
        rec = records.get(pmid)
        if rec is None:
            drop(c, "pmid_not_found_in_pubmed"); continue
        if not rec["has_abstract"]:
            drop(c, "pubmed_record_has_no_abstract"); continue
        if any("retract" in t.lower() for t in rec["publication_types"]):
            drop(c, "retracted_publication", "; ".join(rec["publication_types"])); continue
        level = heb.quote_in(c["quote"], rec["abstract_variants"])
        if level is None:
            drop(c, "quote_not_verbatim_in_pubmed_abstract", c["quote"][:160]); continue
        drafted_doi = str(c["source"].get("doi") or "").strip().lower()
        if c["origin"] == "library-2" and drafted_doi and rec["doi"] and drafted_doi != rec["doi"].lower():
            drop(c, "doi_does_not_match_pubmed", f"drafted {drafted_doi} vs pubmed {rec['doi']}"); continue
        if c["origin"] == "library-2":
            if pmid in seen_pmid_new:
                drop(c, "second_claim_for_publication"); continue
            seen_pmid_new.add(pmid)
        cid = heb._slug(c["id"])
        while cid in seen_id:
            cid += "_b"
        seen_id.add(cid)
        keys = sorted({str(k).strip() for k in (c.get("cohort_keys") or []) if str(k).strip()} | set(rec["registry_ids"]))
        if c["origin"] == "library-1":
            out = {k: v for k, v in c.items() if not k.startswith("_")}
            out["cohort_keys"] = keys
            out["verification"] = dict(c["verification"], match=level,
                                       abstract_sha256=hashlib.sha256(heb.norm(rec["abstract_variants"][0]).encode()).hexdigest())
            kept.append(out)
            continue
        ptype, basis = heb.pubmed_type(rec["publication_types"], c.get("publication_type"))
        cancer, meas = _context_text(c["context"])
        kept.append({
            "id": cid, "domain": c["domain"], "statement": " ".join(str(c["statement"]).split()),
            **({"statement_drafted": c["statement_drafted"]} if c.get("statement_drafted") else {}),
            "quote": " ".join(str(c["quote"]).split()),
            "source": {"database": "PubMed", "pmid": pmid, "doi": rec["doi"], "pmcid": rec["pmcid"],
                       "citation": heb.citation(rec), "title": rec["title"], "journal": rec["journal"]},
            "publication_date": rec["year"] + ("-" + rec["month"] if rec["month"] else ""),
            "publication_year": int(rec["year"]) if rec["year"].isdigit() else None,
            "publication_type": ptype, "publication_type_basis": basis,
            "pubmed_publication_types": rec["publication_types"], "is_primary_research": ptype == "primary_research",
            "study_population": c["study_population"], "cancer_type": cancer, "measurement_type": meas,
            "evidence_strength": c["evidence_strength"] if c["evidence_strength"] in heb.STRENGTHS else "single_study",
            "strength_rationale": c.get("strength_rationale", ""),
            "limitations": [str(x) for x in c.get("limitations") or []],
            "contradictory_findings": [
                {"statement": str(x.get("statement", "")),
                 "pmid": (str(x.get("pmid")).strip() if str(x.get("pmid") or "").strip().isdigit() else None)}
                for x in (c.get("contradictory_findings") or []) if isinstance(x, dict) and x.get("statement")],
            "cohort_keys": keys, "entities": [str(e) for e in c.get("entities") or []],
            "context": c["context"], "origin": "library-2",
            "context_basis": "drafted from the cited abstract and checked by an independent automated reader",
            "statement_check": c["statement_check"],
            "verification": {"method": "verbatim_quote_in_pubmed_abstract", "ok": True, "match": level,
                             "doi_matches_pubmed": bool(rec["doi"]) and (not drafted_doi or drafted_doi == rec["doi"].lower()),
                             "pubmed_lists_no_doi": not rec["doi"],
                             "abstract_sha256": hashlib.sha256(heb.norm(rec["abstract_variants"][0]).encode()).hexdigest()},
        })

    # 4. second bibliographic source
    epmc = heb.fetch_europepmc({c["source"]["pmid"] for c in kept})
    for c in kept:
        e = epmc.get(c["source"]["pmid"])
        if e is None:
            c["verification"]["europe_pmc"] = {"found": False}
            continue
        c["verification"]["europe_pmc"] = {
            "found": True,
            "doi_agrees": (e["doi"] or "").lower() == (c["source"]["doi"] or "").lower() if c["source"]["doi"] else None,
            "title_agrees": heb._title_key(e["title"]) == heb._title_key(c["source"]["title"])}
        if not c["source"]["doi"] and e["doi"]:
            c["source"]["doi"] = e["doi"]
            c["verification"]["doi_supplied_by"] = "Europe PMC"

    # 5. contradictory findings cited by PMID must resolve in PubMed
    contra = {x["pmid"] for c in kept for x in c["contradictory_findings"] if x.get("pmid")}
    missing = contra - set(records)
    crecs = heb.fetch_pubmed(missing) if missing else {}
    crecs.update({k: v for k, v in records.items() if k in contra})
    unresolved = 0
    for c in kept:
        for x in c["contradictory_findings"]:
            if x.get("pmid") and x["pmid"] in crecs:
                x["citation"], x["doi"] = heb.citation(crecs[x["pmid"]]), crecs[x["pmid"]]["doi"]
            elif x.get("pmid"):
                unresolved += 1
                x["pmid"] = None

    # 6. Reactome: library-1 entries and the entries added for library 2
    version = heb._get(f"{heb.REACTOME}/data/database/version").decode().strip()
    n_reactome = 0
    v1_ids = {e[0] for e in heb.REACTOME_ENTRIES}
    for st_id, domain, genes, statement in list(heb.REACTOME_ENTRIES) + REACTOME_ENTRIES_V2:
        if (st_id, domain, genes, statement) not in heb.REACTOME_ENTRIES and st_id in v1_ids:
            continue  # library 1 already holds a summary of this pathway; keep one entry per pathway
        name = heb._get(f"{heb.REACTOME}/data/query/{st_id}/displayName").decode().strip()
        refs = json.loads(heb._get(f"{heb.REACTOME}/data/participants/{st_id}/referenceEntities",
                                   accept="application/json"))
        members = {str(n).upper() for r in refs for n in (r.get("geneName") or []) + (r.get("name") or [])}
        miss = [g for g in genes if g.upper() not in members]
        time.sleep(0.3)
        rid = "reactome_" + heb._slug(st_id)
        if miss or not name:
            dropped.append({"id": rid, "file": "(built-in)", "pmid": "", "reason": "reactome_participants_not_confirmed",
                            "detail": ", ".join(miss)})
            continue
        n_reactome += 1
        kept.append({
            "id": rid, "domain": domain if domain in DOMAINS else "protein_biology", "statement": statement,
            "quote": f"Reactome pathway {st_id} \"{name}\"; participants confirmed: {', '.join(genes)}.",
            "source": {"database": "Reactome", "pmid": None, "doi": None, "pmcid": "",
                       "citation": f"Reactome release {version}, {st_id}", "title": name, "journal": "Reactome",
                       "reactome_id": st_id},
            "publication_date": f"release {version}", "publication_year": None,
            "publication_type": "database_resource", "publication_type_basis": "reactome",
            "pubmed_publication_types": [], "is_primary_research": False,
            "study_population": "curated human pathway; no patient cohort", "cancer_type": "not cancer-specific",
            "measurement_type": "curated pathway membership", "evidence_strength": "established",
            "strength_rationale": "Expert-curated, peer-reviewed pathway knowledge base.",
            "limitations": ["Pathway membership is general biology: it does not say the pathway is intact, expressed "
                            "or active in any particular tumour.",
                            "The plain-English summary is ours; only the pathway id, name and listed participants were "
                            "checked against Reactome."],
            "contradictory_findings": [], "cohort_keys": [], "entities": list(genes) + [name],
            "context": reactome_context(), "origin": "library-1" if (st_id, domain, genes, statement) in heb.REACTOME_ENTRIES else "library-2",
            "context_basis": "fixed: curated pathway knowledge",
            "verification": {"method": "reactome_pathway_and_participants", "ok": True,
                             "match": "all_listed_genes_are_participants", "reactome_release": version,
                             "n_participants": len(refs)},
        })

    # 7. families and the development / reserved-test split
    # Vocabulary rule applied uniformly (reviewers differed): `clinical_outcome` means outcomes in patients; in
    # laboratory or animal systems the same readout (tumour growth, survival of mice) is a functional readout.
    normalised = 0
    for c in kept:
        mc = c["context"]["measurement_classes"]
        if c["context"]["evidence_system"] in hc.MODEL_SYSTEMS and "clinical_outcome" in mc:
            c["context"] = dict(c["context"], measurement_classes=sorted(
                {m for m in mc if m != "clinical_outcome"} | {"functional_perturbation"}))
            normalised += 1

    kept = assign_families_v2(kept)
    fams = {}
    for c in kept:
        fams.setdefault(c["study_family"], []).append(c)
    fam_out = {}
    for f, members in sorted(fams.items()):
        split, why = split_of(f, members)
        for m in members:
            m["split"] = split
            m.pop("study_family_v1", None)
        fam_out[f] = {"publications": sorted({str(m["source"]["pmid"] or m["source"].get("reactome_id")) for m in members}),
                      "n_claims": len(members), "split": split, "split_reason": why,
                      "cohort_keys": sorted({k for m in members for k in m.get("cohort_keys") or []})}
    kept.sort(key=lambda c: (DOMAINS.index(c["domain"]) if c["domain"] in DOMAINS else 99, c["id"]))
    for c in kept:
        bad = hc.validate(c["context"])
        if bad:
            raise SystemExit(f"{c['id']}: context {bad}")

    from collections import Counter
    lit = [c for c in kept if c["source"]["database"] == "PubMed"]
    today = _dt.date.today().isoformat()
    counts = {
        "library1_literature_claims_carried_over": sum(1 for c in lit if c["origin"] == "library-1"),
        "new_claims_drafted": drafted,
        "new_claims_independent_review": review_stats,
        "new_literature_claims_verified": sum(1 for c in lit if c["origin"] == "library-2"),
        "pathway_claims_verified": n_reactome,
        "claims_total": len(kept),
        "distinct_publications": len({c["source"]["pmid"] for c in lit}),
        "distinct_study_families": len(fam_out),
        "by_split": dict(Counter(c["split"] for c in kept)),
        "families_by_split": dict(Counter(v["split"] for v in fam_out.values())),
        "by_domain": {d: sum(1 for c in kept if c["domain"] == d) for d in DOMAINS},
        "by_publication_type": dict(Counter(c["publication_type"] for c in kept)),
        "by_evidence_strength": dict(Counter(c["evidence_strength"] for c in kept)),
        "by_context": {d: dict(Counter(c["context"][d] for c in kept)) for d in
                       ("cancer_type", "evidence_system", "species", "specimen", "tumor_site", "immune_cell_source",
                        "observation_level", "evidence_design", "finding_direction")},
        "measurement_classes": dict(Counter(m for c in kept for m in c["context"]["measurement_classes"])),
        "model_system_outcomes_relabelled_functional": normalised,
        "negative_or_inconclusive_findings":sum(1 for c in kept if c["context"]["finding_direction"] != "positive"),
        "claims_with_contradictory_findings_recorded": sum(1 for c in kept if c["contradictory_findings"]),
        "contradictory_citations_that_did_not_resolve": unresolved,
        "europe_pmc_second_source": {
            "publications_checked": len({c["source"]["pmid"] for c in lit}),
            "found": len({c["source"]["pmid"] for c in lit if c["verification"]["europe_pmc"]["found"]}),
            "doi_agrees": len({c["source"]["pmid"] for c in lit if c["verification"]["europe_pmc"].get("doi_agrees")}),
            "title_agrees": len({c["source"]["pmid"] for c in lit if c["verification"]["europe_pmc"].get("title_agrees")})},
        "dropped_by_reason": dict(Counter(d["reason"] for d in dropped)),
    }
    library = {
        "format": LIB_FORMAT, "version": LIB_VERSION, "built": today,
        "about": "Sourced, machine-checked biological claims for tumour-specific immune research, each with its "
                 "biological context. Research use only; not a treatment recommendation.",
        "sources": {"PubMed": f"NCBI E-utilities efetch (db=pubmed), retrieved {today}",
                    "Europe PMC": f"REST search (SRC:MED), second bibliographic source, retrieved {today}",
                    "Reactome": f"ContentService, release {version}"},
        "sources_not_reachable_from_the_build_environment": [
            "UniProt REST (rest.uniprot.org) - blocked by the network policy; no UniProt entry is claimed as checked",
            "NCI (www.cancer.gov, api.gdc.cancer.gov) - blocked by the network policy; nothing from NCI is claimed as checked"],
        "verification_rule": "literature: supporting quote found verbatim in the PubMed abstract of the cited PMID, DOI "
                             "equals PubMed's, record has an abstract and is not retracted; the Europe PMC record is "
                             "looked up as a second source. Statement and context were drafted by one automated reader "
                             "and checked against the full abstract by a separate automated reader whose corrections "
                             "were applied; claims it judged unsupported were dropped. That is not expert review. "
                             "pathway: Reactome id resolves and every listed gene is a participant.",
        "split_rule": {"seed": SEED, "test_share_of_eligible_families": TEST_SHARE, "large_family": LARGE_FAMILY,
                       "rule": split_of.__doc__.strip()},
        "context_format": hc.FORMAT, "domains": DOMAINS, "counts": counts, "study_families": fam_out,
        "claims": kept,
    }
    receipt = {"format": "qhl-evidence-library-receipt/2", "library_version": LIB_VERSION, "built": today,
               "input_files": reviewed_files, "counts": counts, "dropped": dropped,
               "library_sha256": hashlib.sha256(json.dumps(kept, sort_keys=True).encode()).hexdigest()}
    if write:
        EXP.mkdir(parents=True, exist_ok=True)
        LIBRARY_PATH.write_text(json.dumps(library, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        RECEIPT_PATH.write_text(json.dumps(receipt, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return library, receipt


def recheck():
    """Re-fetch every cited PubMed record and re-run the literature checks on the committed library."""
    lib = json.loads(LIBRARY_PATH.read_text(encoding="utf-8"))
    lit = [c for c in lib["claims"] if c["source"]["database"] == "PubMed"]
    recs = heb.fetch_pubmed([c["source"]["pmid"] for c in lit])
    bad = []
    for c in lit:
        r = recs.get(c["source"]["pmid"])
        if r is None or heb.quote_in(c["quote"], r["abstract_variants"]) is None:
            bad.append((c["id"], "quote"))
        elif any("retract" in t.lower() for t in r["publication_types"]):
            bad.append((c["id"], "retracted"))
        elif (c["verification"].get("doi_supplied_by") != "Europe PMC"
              and (r["doi"] or "").lower() != (c["source"]["doi"] or "").lower()):
            bad.append((c["id"], "doi"))
    return {"literature_claims_rechecked": len(lit), "failures": bad}


EMBED_PATH = EXP / "embeddings.npz"


def embed():
    """Cache sentence-encoder vectors (float16) for every library passage, using the NumPy encoder."""
    import numpy as np
    import helios_encoder
    import helios_evidence2 as he2
    enc = helios_encoder.get()
    if enc is None:
        raise SystemExit("encoder not installed: python src/helios_encoder.py fetch")
    lib = json.loads(LIBRARY_PATH.read_text(encoding="utf-8"))
    ids = [c["id"] for c in lib["claims"]]
    vec = enc.encode([he2.passage_text(c) for c in lib["claims"]])
    np.savez_compressed(EMBED_PATH, ids=np.array(ids), vectors=vec.astype(np.float16),
                        library_sha256=np.array(hashlib.sha256(json.dumps(lib["claims"], sort_keys=True).encode()).hexdigest()))
    return {"passages": len(ids), "dim": int(vec.shape[1])}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    h = sub.add_parser("harvest"); h.add_argument("--out", required=True)
    c = sub.add_parser("check"); c.add_argument("draft"); c.add_argument("abstracts")
    r = sub.add_parser("check-review"); r.add_argument("draft"); r.add_argument("review")
    x = sub.add_parser("check-context"); x.add_argument("items"); x.add_argument("contexts")
    b = sub.add_parser("build"); b.add_argument("--claims-dir", default=str(ROOT / ".data-cache" / "evlib2"))
    sub.add_parser("recheck")
    sub.add_parser("embed")
    a = ap.parse_args(argv)
    if a.cmd == "build":
        lib, rec = build(a.claims_dir)
        print(json.dumps({k: v for k, v in lib["counts"].items() if k not in ("by_context", "measurement_classes")}, indent=1))
        return 0
    if a.cmd == "recheck":
        out = recheck()
        print(json.dumps(out, indent=1))
        return 1 if out["failures"] else 0
    if a.cmd == "embed":
        print(embed())
        return 0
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
