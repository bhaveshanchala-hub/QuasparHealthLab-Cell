#!/usr/bin/env python3
"""Experiment records from the frozen literature corpus, and the blinded extraction audit.

    python src/literature_extract.py extract          # every channel -> local records.jsonl.gz + summary
    python src/literature_extract.py audit-sample     # the blinded audit packets (before any fit)
    python src/literature_extract.py audit-score      # compare auditor answers with the extraction

Rules: experiments/literature-evidence-1/plan.json with amendments 1 and 2. One record per experiment
(compound, cell model, dose, exposure, endpoint, control). Missing quantities stay missing. Null and
conflicting findings are kept. Database copies (ChEMBL) are linked back to the original paper by PMID/DOI.

Channels: chembl_cell_cycle, chembl_potency, chembl_mechanism (ChEMBL 37); fulltext_table and
fulltext_sentence (Europe PMC open-access XML of the prespecified subset); abstract_sentence (every
eligible abstract). Records stay local (.data-cache/literature-evidence-1/records.jsonl.gz); the committed
summary holds counts only.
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
import xml.etree.ElementTree as ET
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import literature_corpus as lc  # noqa: E402

RECORDS_PATH = lc.LOCAL / "records.jsonl.gz"
EXTRACTION_SUMMARY = lc.EXP_DIR / "extraction.json"
AUDIT_DIR = lc.LOCAL / "audit"
AUDIT_KEY = AUDIT_DIR / "key.json"
AUDIT_PATH = lc.EXP_DIR / "audit.json"
SEED = 20261204
JUDGEMENT_CHANNELS = ("chembl_cell_cycle", "fulltext_table", "fulltext_sentence", "abstract_sentence")

# --------------------------------------------------------------------------- vocabulary

G1 = r"(?:G0\s*/\s*G1|G1\s*/\s*G0|G0\s*-\s*G1|G0/1|G[01](?:\s*/\s*S)?|G1)"
S = r"(?:\bS[- ]?phase|\bS\b(?=\s*(?:and|or|,|/)\s*G2)|(?<=and )\bS\b|\bS\s+(?:population|fraction|cells))"
G2M = r"(?:G2\s*/\s*M|G2\s*-\s*M|G2M\b|G2\b|mitotic|M[- ]phase|mitosis|prometaphase|metaphase)"
SUBG1 = r"(?:sub-?\s*G[01]|subG[01]|pre-?G1)"
PHASE_ANY = re.compile(rf"{SUBG1}|{G1}|{S}|{G2M}|cell[- ]cycle", re.I)
PHASE_TERM = re.compile(rf"{SUBG1}|{G1}|{S}|{G2M}|cell[- ]cycle|phase distribution|DNA content|cycling cells", re.I)
UP = r"(?:arrest\w*|accumulat\w*|block\w*|halt\w*|stall\w*|delay\w*|enrich\w*|increas\w*|elevat\w*|rise|rose|raised|higher|more|gain\w*|trap\w*|stuck)"
DOWN = r"(?:decreas\w*|reduc\w*|lower\w*|diminish\w*|declin\w*|deplet\w*|fewer|loss|lost|drop\w*|fell|fall\w*)"
GAP = r"(?:[\w%().,±/-]+\s+){0,8}?"
GAP_NODIR = rf"(?:(?!(?:{UP}|{DOWN})\b)[\w%().,±/-]+\s+){{0,8}}?"
NULL_PAT = re.compile(r"(?:did not|does not|do not|didn't|failed to|without|no|not|neither|nor)\s+(?:\w+\s+){0,4}?"
                      r"(?:affect|alter|change|influence|induce|modif|perturb|effect|impact|shift|disturb)\w*\s+"
                      r"(?:\w+\s+){0,5}?(?:cell[- ]cycle|phase distribution|cell[- ]cycle distribution|"
                      r"cell[- ]cycle progression|cell[- ]cycle arrest|cell[- ]cycle profile)", re.I)
ENTRY_BLOCK = re.compile(r"(?:inhibit\w*|block\w*|prevent\w*|suppress\w*|impair\w*|delay\w*)\s+(?:the\s+)?"
                         r"(?:G1\s*/\s*S\s+transition|G1-S\s+transition|S[- ]phase\s+entry|entry\s+into\s+S[- ]?phase|"
                         r"G1\s+progression|G1\s*-?\s*to\s*-?\s*S)", re.I)
MITOSIS_BLOCK = re.compile(r"(?:inhibit\w*|block\w*|prevent\w*)\s+(?:the\s+)?(?:entry\s+into\s+mitosis|mitotic\s+entry|"
                           r"G2\s*/\s*M\s+transition)|"
                           # audit fix 9: "were prevented from reaching mitosis"
                           r"(?:inhibit\w*|block\w*|prevent\w*|stopp?\w*)\s+from\s+(?:reaching|entering|progressing\s+"
                           r"(?:in)?to)\s+mitosis", re.I)
# audit fix 7: a transient change followed by the opposite change gives no direction
TRANSIENT = re.compile(r"\b(?:transient\w*|temporar\w*)\b[^.;]*\bfollowed by\b", re.I)
PRE_S = re.compile(r"\b(?:before|prior to)\s+(?:the\s+)?(?:entry\s+into\s+)?(?:the\s+)?$", re.I)
HEDGE = re.compile(r"\b(?:has|have|had) been (?:reported|shown|demonstrated|described|found|suggested)|"
                   r"\bprevious(?:ly)?\s+(?:report|stud|show|demonstrat|describ|found)|\bis known to\b|\bare known to\b|"
                   r"\b(?:was|were) reported\b|\breported to\b|\bknown to\b|\bmay\b|\bmight\b|\bhypothes|"
                   r"\bwe (?:aimed|sought|asked|investigated whether|examined whether|tested whether|wondered)|"
                   r"\bto (?:investigate|determine|examine|evaluate|explore|assess|test whether|clarify)\b|"
                   r"\bet al\b|\bsuch as\b|\bincluding\b|"
                   # audit fix 6: model and proposal statements
                   r"\bmodel (?:whereby|in which)\b|\bwe propose\b|\bsupport for (?:a|the) (?:model|hypothesis)\b", re.I)
COMBO = re.compile(r"\bcombin\w*|\btogether with\b|\bco-?treat\w*|\bco-?administ\w*|\bco-?incubat\w*|\bplus\b|"
                   r"\bsynerg\w*|\s\+\s*[A-Za-z]|\bin the presence of\b|\bpre-?treat\w*|"
                   # audit fix 4: with or without another agent; a genetic perturbation alongside the compound
                   r"\bwith or without\b|\bknock-?down\b|\bknock-?out\b|\bsilenc\w*|\boverexpress\w*|\bsi-?RNAs?\b|"
                   r"\bsh-?RNAs?\b", re.I)
# audit fix 4: another agent modifies the compound's effect ("X potentiated docetaxel-induced arrest", "augmented the
# ability of ATRA to", "DTX-induced arrest was attenuated by ...")
MOD_VERB = (r"(?:potentiat|augment|enhanc|attenuat|sensiti[sz]|abrogat|revers|rescu|abolish|exacerbat|amplif|"
            r"antagoni[sz]|counteract|impair|diminish|prevent|block|inhibit|suppress|reduc)\w*")
# audit fix 3: "mammalian target of rapamycin", "target-of-rapamycin" and "FKBP12-rapamycin" name proteins, not the
# compound; a cis prefix ("13-cis-retinoic acid", "9-cis-RA") names another isomer. (A first version rejected any
# hyphenated prefix; it also rejected the compound itself, e.g. S-adenosylmethionine, trans-resveratrol, and was
# narrowed before the rescore: amendment-5.json.)
COLLISION_BEFORE = re.compile(r"(?:\btargets?\s+of\s+|\btargets?-of-|\bFKBP\d*-)$", re.I)
ISOMER_PREFIX = re.compile(r"(?<![A-Za-z])(?:\d+-)?cis-$", re.I)
ALONE = re.compile(r"\balone\b|single[- ]agent|monotherap|by itself|\bindividual(?:ly)?\b", re.I)
DERIV = re.compile(r"derivativ|\banalog(?:ue)?s?\b|conjugat|hybrid|nanoparticl|nano-?(?:formulat|carrier|particle|drug)|"
                   r"liposom|-loaded\b|\bloaded\b|micell|metabolite|prodrug|encapsulat|\bcomplex(?:es)? of\b|"
                   r"-based (?:compound|drug|agent)s?|\bnanos|exosom|dendrimer|nanocomposit|\bsalt of\b", re.I)
COLLISION_AFTER = re.compile(r"^\s*(?:5'?-?)?(?:tri|di|mono)?phosph|^\s*(?:di)?nucleotide|^\s*deaminase|^\s*kinase|"
                             r"^\s*receptor|^[- ]activated|^\s*analog|^\s*derivativ|^\s*transporter|^\s*synth|"
                             r"^\s*-?(?:binding|responsive|response element|signal)", re.I)
FIG_REF = re.compile(r"\bFig(?:ure)?s?\.?\s*S?\d|\bTable\s*S?\d|\bSupplementary\b|\bwe\b|\bour\b|\bhere\b|"
                     r"\bthis study\b|\bin the present study\b", re.I)
CITATION = "[cit]"
NONHUMAN = re.compile(r"\b(?:mouse|mice|murine|rat|rats|hamster|canine|dog|dogs|bovine|porcine|pig|zebrafish|drosophila|"
                      r"yeast|xenopus|chick|chicken|monkey|primate|elegans|arabidopsis|plant|plants|bacteria|bacterial|"
                      r"plasmodium|parasite|trypanosom|leishmania|fungal|fungi|candida|oocyte|embryo|embryos|"
                      r"xenograft|in vivo|tumou?r-bearing|rabbit|sheep|fish)\b", re.I)
METHOD_DNA = re.compile(r"flow cytometr|propidium|\bPI\b|\bPI[- ]stain|DNA content|\bFACS\b|DAPI|Hoechst|7-AAD|DRAQ5|"
                        r"cell[- ]cycle (?:distribution|analysis|profile)", re.I)
METHOD_LABEL = re.compile(r"\bEdU\b|\bBrdU\b|bromodeoxyuridine|ethynyl-?2'?-?deoxyuridine|thymidine incorporation", re.I)
METHOD_RNA = re.compile(r"single[- ]cell RNA|scRNA-?seq|transcriptom\w* cell[- ]cycle scor", re.I)
VIABILITY = re.compile(r"viab|cytotox|growth|prolifer|\bMTT\b|\bMTS\b|\bSRB\b|sulforhodamine|CellTiter|\bATP\b|clonogen|"
                       r"colony|survival|\bXTT\b|\bWST|CCK-?8|resazurin|alamar|antitumou?r activity|cell death|killing",
                       re.I)
DOSE = re.compile(r"(\d+(?:[.,]\d+)?)\s*(?:-|–|to)?\s*(?:(\d+(?:\.\d+)?)\s*)?(nM|nmol/l|µM|μM|uM|umol/l|µmol/l|μmol/l|mM|"
                  r"mmol/l|pM|ng/ml|µg/ml|μg/ml|ug/ml|mg/ml)\b", re.I)
TIME = re.compile(r"(\d+(?:\.\d+)?)\s*(?:-|–)?\s*(h|hr|hrs|hour|hours|d|day|days)\b", re.I)
FROM_TO = re.compile(r"from\s+(\d+(?:\.\d+)?)\s*%?\s*(?:\([^)]*\)\s*)?(?:±\s*[\d.]+\s*%?\s*)?to\s+(\d+(?:\.\d+)?)\s*%", re.I)
UNIT_UM = {"nm": 1e-3, "nmol/l": 1e-3, "µm": 1.0, "μm": 1.0, "um": 1.0, "umol/l": 1.0, "µmol/l": 1.0, "μmol/l": 1.0,
           "mm": 1e3, "mmol/l": 1e3, "pm": 1e-6}
MASS_UNIT = {"ng/ml": 1e-3, "µg/ml": 1.0, "μg/ml": 1.0, "ug/ml": 1.0, "mg/ml": 1e3}     # -> ug/ml
GENERIC_CELL_WORDS = {"astrocyte", "erythrocyte", "fibroblast", "hepatocyte", "keratinocyte", "lymphocyte", "macrophage",
                      "melanocyte", "monocyte", "myoblast", "neutrophil", "osteoclast", "platelet", "nsclc", "ovcar",
                      "kelly", "becker", "toledo", "pfeiffer", "manca", "mino", "granta", "nakajima", "farage"}
# audit fix 5: dictionary names made only of generic words ("Cell line", "B cell") are not cell models
GENERIC_CELL_TOKENS = {"cell", "cells", "line", "lines", "b", "t", "nk", "tumor", "tumour", "cancer", "normal", "human",
                       "primary", "stem", "epithelial", "culture", "cultured", "clone", "type", "wild", "wt", "control",
                       "parental", "resistant", "sensitive", "mixed", "unknown", "other", "derived"}
# audit fix 8: a sentence about several cell lines takes no single line from its paragraph
MULTI_CELL = re.compile(r"\bcell[- ]lines\b|\bboth\s+(?:\w+\s+){0,2}?cells\b", re.I)
CONTROL_ROW = re.compile(r"\b(?:control|ctrl|cont|DMSO|vehicle|untreated|mock|NC|blank|none|0\s*(?:µM|μM|uM|nM))\b|^\s*-\s*$|"
                         r"^\s*0\s*$", re.I)


def rid(*parts):
    return hashlib.sha1("|".join(str(p) for p in parts).encode()).hexdigest()[:16]


def phase_of(text):
    t = text.strip()
    if re.fullmatch(SUBG1, t, re.I) or re.match(SUBG1, t, re.I):
        return "subG1"
    if re.match(r"G0\s*/\s*G1|G1\s*/\s*G0|G0\s*-\s*G1|G0/1|G1(?!\s*/\s*M)|G0", t, re.I):
        return "G1"
    if re.match(G2M, t, re.I):
        return "G2M"
    if re.match(r"S\b|S[- ]?phase", t, re.I):
        return "S"
    return None


# --------------------------------------------------------------------------- text helpers

ABBREV = re.compile(r"\b(?:et al|e\.g|i\.e|Fig|Figs|vs|approx|ca|cf|resp|No|Ref|Refs|Eq|Dr|Inc|Ltd|Co|St|Suppl|al)\.$")


def sentences(text):
    text = re.sub(r"\s+", " ", text or "").strip()
    out, start = [], 0
    for m in re.finditer(r"[.!?](?=\s+(?:[A-Z(\[]|\d))", text):
        cand = text[start:m.end()]
        if ABBREV.search(cand) or re.search(r"\b[A-Z]\.$", cand):
            continue
        out.append(cand.strip())
        start = m.end()
    if start < len(text):
        out.append(text[start:].strip())
    return [s for s in out if s]


class CellMatcher:
    """Human cell-line names from ChEMBL cell_dictionary (and Tahoe's 50 lines), tolerant of hyphens/spaces."""

    def __init__(self, rows):
        self.info = {}
        alts = []
        for name, cvcl, tissue in rows:
            n = name.strip()
            letters = re.sub(r"[^A-Za-z]", "", n)
            if re.fullmatch(r"[\d\s.-]+", n) or n.lower() in GENERIC_CELL_WORDS:
                continue
            if all(t.lower() in GENERIC_CELL_TOKENS for t in re.split(r"[^A-Za-z0-9]+", n) if t):
                continue
            mixed = len(letters) == 4 and re.search(r"[a-z]", n) and re.search(r"[A-Z]", n)
            if not ((re.search(r"\d", n) and len(re.sub(r"[^A-Za-z0-9]", "", n)) >= 4) or len(letters) >= 5 or mixed):
                continue
            key = re.sub(r"[^a-z0-9]", "", n.lower())
            self.info.setdefault(key, (n, cvcl, tissue))
            tokens = [t for t in re.split(r"[^A-Za-z0-9]+", n) if t]
            parts = []
            for t in tokens:
                parts.append(re.sub(r"(?<=[A-Za-z])(?=\d)|(?<=\d)(?=[A-Za-z])", "[- ]?", re.escape(t)))
            alts.append("[- .]?".join(parts))
        alts = sorted(set(alts), key=len, reverse=True)
        self.re = re.compile(r"(?<![A-Za-z0-9-])(" + "|".join(alts) + r")(?![A-Za-z0-9])", re.I) if alts else None

    def find(self, text):
        if not self.re or not text:
            return []
        out = OrderedDict()
        for m in self.re.finditer(text):
            key = re.sub(r"[^a-z0-9]", "", m.group(1).lower())
            if key in self.info:
                out[key] = self.info[key]
        return list(out.values())


def cell_matcher(identity_rows=None):
    import pyarrow.parquet as pq
    import tahoe_release as tr
    rows = lc.human_cell_names() if identity_rows is None else identity_rows
    if identity_rows is None:
        for r in pq.read_table(tr.META_DIR / "cell_line_metadata.parquet").to_pylist():
            rows.append((r["cell_name"], r["Cell_ID_Cellosaur"], r["Organ"]))
    return CellMatcher(rows)


def alias_pattern(aliases):
    alts = sorted({re.escape(a) for a in aliases}, key=len, reverse=True)
    return re.compile(r"(?<![A-Za-z0-9])(" + "|".join(alts) + r")(?![A-Za-z0-9])", re.I)


def parse_doses(text, mw=None):
    out = []
    for m in DOSE.finditer(text or ""):
        a = float(m.group(1).replace(",", "."))
        b = float(m.group(2)) if m.group(2) else None
        u = m.group(3).lower().replace("μ", "µ")
        if u in UNIT_UM or u.replace("µ", "μ") in UNIT_UM:
            f = UNIT_UM.get(u, UNIT_UM.get(u.replace("µ", "μ")))
            vals = [a * f] + ([b * f] if b is not None else [])
        elif u in MASS_UNIT or u.replace("µ", "μ") in MASS_UNIT:
            if not mw:
                continue
            f = MASS_UNIT.get(u, MASS_UNIT.get(u.replace("µ", "μ")))
            vals = [a * f * 1000.0 / mw] + ([b * f * 1000.0 / mw] if b is not None else [])
        else:
            continue
        out.append({"text": m.group(0), "uM": vals})
    return out


def parse_times(text):
    out = []
    for m in TIME.finditer(text or ""):
        v = float(m.group(1))
        u = m.group(2).lower()
        h = v * 24 if u.startswith("d") else v
        if 0 < h <= 24 * 30:
            out.append({"text": m.group(0), "h": h})
    return out


def single(values):
    vals = sorted({round(v, 6) for v in values})
    return vals[0] if len(vals) == 1 else None


# --------------------------------------------------------------------------- direction

def phase_direction_hits(sentence):
    """(phase, sense) pairs: sense +1 for arrest/accumulation/increase, -1 for decrease."""
    hits = []
    for ph_name, ph in (("subG1", SUBG1), ("G1", G1), ("S", r"(?:\bS[- ]?phase|\bS\b)"), ("G2M", G2M)):
        for m in re.finditer(rf"(?P<ph>{ph})\s*(?:phase|-phase)?\s*(?:cell[- ]cycle\s*)?(?:cells?\s*)?"
                             rf"(?:population|fraction|proportion|percentage|content|peak|cells)?\s*"
                             rf"(?:was|were|is|are|had|has|showed|became)?\s*(?:significantly|markedly|strongly|"
                             rf"slightly|dramatically|clearly|substantially|notably)?\s*(?P<w>{UP}|{DOWN})", sentence, re.I):
            if ph_name == "S" and not re.match(r"S[- ]?phase|S\b", m.group("ph")):
                continue
            hits.append((ph_name, -1 if re.fullmatch(DOWN, m.group("w"), re.I) else 1, m.start()))
        # Audit fix 7: each direction word is tried in turn (overlapping), and the words between it and the phase may
        # not hold another direction word, so "decreased viability and increased the cells in G2/M" reads +1 for G2/M.
        tail = re.compile(rf"(?P<w>{UP}|{DOWN})\s+{GAP_NODIR}(?:in|at|of|into|to|within|before|prior to)\s+"
                          rf"(?:the\s+)?(?:(?!{UP}\b|{DOWN}\b)\w+\s+){{0,2}}?(?P<ph>{ph})(?:\s*(?:phase|-phase))?", re.I)
        for wm in re.finditer(rf"\b(?:{UP}|{DOWN})", sentence, re.I):
            m = tail.match(sentence, wm.start())
            if not m:
                continue
            ph_text = m.group("ph")
            if ph_name == "S" and PRE_S.search(sentence[m.start():m.start("ph")]):
                # "arrested the cells before S phase" is a G1 arrest
                hits.append(("G1", -1 if re.fullmatch(DOWN, m.group("w"), re.I) else 1, m.start()))
                continue
            if ph_name == "S" and not re.fullmatch(r"S[- ]?phase|S", ph_text.strip(), re.I):
                continue
            if ph_name == "S" and ph_text.strip() == "S" and not re.match(r"\s*(?:phase|-phase|and|/|,)",
                                                                         sentence[m.end():m.end() + 7], re.I):
                continue
            hits.append((ph_name, -1 if re.fullmatch(DOWN, m.group("w"), re.I) else 1, m.start()))
    return hits


def direction_of(sentence):
    """Direction of the change in the S+G2/M fraction stated by a sentence: (+1, -1, 0 or None, reason)."""
    if NULL_PAT.search(sentence):
        return 0, "explicit no effect on the cell cycle"
    if TRANSIENT.search(sentence):
        return None, "transient change followed by another"
    signs = set()
    for ph, sense, _ in phase_direction_hits(sentence):
        if ph == "subG1":
            continue
        signs.add(-sense if ph == "G1" else sense)
    if ENTRY_BLOCK.search(sentence):
        signs.add(-1)
    if MITOSIS_BLOCK.search(sentence):
        signs.add(1)
    if not signs:
        if re.search(SUBG1, sentence, re.I):
            return None, "sub-G1 or apoptosis only"
        return None, "no phase-specific direction"
    if len(signs) > 1:
        return None, "conflicting directions in one sentence"
    return signs.pop(), "stated"


def from_to_values(sentence):
    """Quantitative 'from X% to Y%' statements, each tied to the nearest preceding phase term."""
    out = []
    for m in FROM_TO.finditer(sentence):
        before = sentence[:m.start()]
        terms = list(re.finditer(rf"{SUBG1}|{G1}|\bS[- ]?phase|\bS\b(?=\s*(?:phase|and|,|/))|{G2M}", before, re.I))
        if not terms:
            continue
        ph = phase_of(terms[-1].group(0))
        if ph:
            out.append({"phase": ph, "control": float(m.group(1)), "treated": float(m.group(2))})
    return out


def shift_from_phases(deltas):
    """S+G2/M shift (pp) from per-phase changes (plan.json evidence_types A): the S plus G2/M change when both are
    reported, otherwise minus the G0/G1 change. (Audit fix 1: the first run preferred minus the G0/G1 change.)"""
    if deltas.get("S") is not None and deltas.get("G2M") is not None:
        return deltas["S"] + deltas["G2M"], "change in S plus change in G2/M"
    if "G1" in deltas and deltas["G1"] is not None:
        return -deltas["G1"], "minus the change in G0/G1"
    return None, None


def direction_from_deltas(deltas, threshold=2.0):
    shift, _ = shift_from_phases(deltas)
    if shift is not None:
        return 0 if abs(shift) < threshold else (1 if shift > 0 else -1)
    for ph in ("G2M", "S"):
        if deltas.get(ph) is not None:
            d = deltas[ph]
            return 0 if abs(d) < threshold else (1 if d > 0 else -1)
    return None


# --------------------------------------------------------------------------- sentence records

def judge_sentence(sentence, alias_re, aliases_in, paragraph=None, from_fulltext=False):
    """Accept or reject a candidate sentence. Returns (accepted, code, direction, reason)."""
    m = alias_re.search(sentence)
    if not m:
        return False, "NOT_A_MEASUREMENT", None, "alias not in sentence"
    for mm in alias_re.finditer(sentence):
        if COLLISION_AFTER.search(sentence[mm.end():mm.end() + 25]) or \
                COLLISION_BEFORE.search(sentence[max(0, mm.start() - 25):mm.start()]):
            return False, "NOT_A_MEASUREMENT", None, f"'{mm.group(0)}' is part of another entity name"
        if ISOMER_PREFIX.search(sentence[max(0, mm.start() - 10):mm.start()]):
            return False, "DERIVATIVE_OR_FORMULATION", None, f"'{mm.group(0)}' has a prefix naming another isomer"
    alias_alt = alias_re.pattern
    if re.search(rf"{MOD_VERB}\s+(?:the\s+)?(?:ability|capacity|effects?|potency|action|activity)\s+of\s+{alias_alt}",
                 sentence, re.I) or \
            re.search(rf"{MOD_VERB}\s+(?:\S+\s+){{0,2}}?{alias_alt}[- ](?:induced|mediated|triggered|caused|evoked)",
                      sentence, re.I) or \
            re.search(rf"{alias_alt}[- ](?:induced|mediated|triggered|caused|evoked)\b[^.;]{{0,120}}?\b(?:was|were|is|are)"
                      rf"\s+(?:\w+\s+)?{MOD_VERB}\s+by\b", sentence, re.I):
        return False, "COMBINATION", None, "another agent modifies the compound's effect"
    if re.search(r"\([^()]*,[^()]*\)", sentence):
        for par in re.finditer(r"\(([^()]*)\)", sentence):
            if alias_re.search(par.group(1)) and par.group(1).count(",") >= 1:
                return False, "NOT_A_MEASUREMENT", None, "compound inside a list of agents"
    if DERIV.search(sentence):
        return False, "DERIVATIVE_OR_FORMULATION", None, "derivative, analogue, metabolite or formulation"
    if COMBO.search(sentence) and not ALONE.search(sentence):
        return False, "COMBINATION", None, "combined with another agent"
    hedge = HEDGE.search(sentence)
    if hedge:
        return False, "NOT_A_MEASUREMENT", None, f"background or hedged ('{hedge.group(0)}')"
    if from_fulltext and CITATION in sentence and not FIG_REF.search(sentence):
        return False, "NOT_A_MEASUREMENT", None, "cites other work without a figure or table of this study"
    d, reason = direction_of(sentence)
    if d is None:
        code = "UNPARSEABLE" if reason in ("conflicting directions in one sentence",
                                           "transient change followed by another") or \
            re.search(r"arrest|accumulat|distribution|block", sentence, re.I) else "NO_CELL_CYCLE_ENDPOINT"
        if reason == "sub-G1 or apoptosis only":
            code = "NO_CELL_CYCLE_ENDPOINT"
        return False, code, None, reason
    return True, None, d, reason


def sentence_record(e, channel, src, locator, sentence, paragraph, cells, mw, accepted, code, direction, reason,
                    alias_re=None):
    found = cells.find(sentence)
    context = "sentence"
    if not found and paragraph and not MULTI_CELL.search(sentence):
        pf = cells.find(paragraph)
        if len(pf) == 1:
            found, context = pf, "paragraph context"
    nonhuman = bool(NONHUMAN.search(sentence)) and not found
    doses = parse_doses(sentence, mw)
    times = parse_times(sentence)
    quant = from_to_values(sentence) if accepted else []
    deltas = {q["phase"]: round(q["treated"] - q["control"], 4) for q in quant if q["phase"] != "subG1"}
    shift, shift_rule = shift_from_phases(deltas)
    if re.search(METHOD_RNA.pattern, sentence + " " + (paragraph or ""), re.I):
        endpoint = "cycling_fraction_rna"
    elif quant and METHOD_DNA.search(sentence + " " + (paragraph or "")):
        endpoint = "cycling_fraction_dna"
    elif METHOD_LABEL.search(sentence) and not METHOD_DNA.search(sentence):
        endpoint = "s_phase_labelling"
    else:
        endpoint = "qualitative_cell_cycle"
    cell = found[0] if len(found) == 1 else None
    return OrderedDict(
        record_id=rid(channel, src.get("record_key"), locator, e["compound_key"]), compound_key=e["compound_key"],
        compound_name_in_source=(alias_re.search(sentence).group(0) if alias_re and alias_re.search(sentence)
                                 else alias_hit(sentence, e)), channel=channel,
        source_pmid=src.get("pmid"), source_pmcid=src.get("pmcid"), source_doi=src.get("doi"),
        source_record_key=src.get("record_key"), chembl_doc_id=src.get("chembl_doc_id"), chembl_activity_ids=[],
        locator=locator, quote=sentence[:400],
        cell_model=cell[0] if cell else ("; ".join(c[0] for c in found) if found else None),
        cellosaurus_id=cell[1] if cell else None, tissue=cell[2] if cell else None,
        cell_context=context if found else None,
        species="non-human or in vivo" if nonhuman else ("Homo sapiens" if found else None),
        dose_text=[d["text"] for d in doses], dose_uM=single([v for d in doses for v in d["uM"]]) if doses else None,
        exposure_h=single([t["h"] for t in times]) if times else None, exposure_text=[t["text"] for t in times],
        assay="flow cytometry (DNA content)" if METHOD_DNA.search(sentence) else (
            "EdU/BrdU labelling" if METHOD_LABEL.search(sentence) else None),
        endpoint_class=endpoint, phase=sorted(deltas) or None, control="stated in source" if quant else None,
        treated_value={q["phase"]: q["treated"] for q in quant} or None,
        control_value={q["phase"]: q["control"] for q in quant} or None,
        phase_deltas_pp=deltas or None, effect_pp=None if shift is None else round(shift, 4), effect_rule=shift_rule,
        direction=direction, direction_reason=reason, units="% of cells" if quant else None, replicates=None,
        uncertainty=None, accepted=accepted, rejection_code=code, evidence_type=None, links=[])


def alias_hit(text, e):
    m = alias_pattern([a["alias"] for a in e["aliases"]]).search(text or "")
    return m.group(0) if m else None


ABBR_STOP = re.compile(r"(?:nM|uM|µM|mM|IC50|GI50|EC50|h|hr|hrs|Fig|Figure|Table|DMSO|PI|FDA|CI|SD|SEM|NS|ns|vs)$", re.I)


def local_abbreviations(text, aliases):
    """Abbreviations a source defines for the compound, e.g. 'abemaciclib (Abe)' (amendment 3)."""
    out = set()
    for a in aliases:
        for m in re.finditer(rf"(?<![A-Za-z0-9]){re.escape(a)}\s*\(([A-Za-z][A-Za-z0-9-]{{1,9}})[;,)]", text or "", re.I):
            ab = m.group(1)
            before = (text or "")[max(0, m.start() - 25):m.start()]
            if COLLISION_BEFORE.search(before) or ISOMER_PREFIX.search(before[-10:]):
                continue      # audit fix 3: "mammalian target of rapamycin (mTOR)" defines mTOR, not rapamycin
            if ab.lower() != a.lower() and re.search(r"[A-Z]", ab) and not ABBR_STOP.match(ab):
                out.add(ab)
    return sorted(out)


def doc_alias_pattern(aliases, text):
    """Search pattern for one source: the compound's aliases (any case) plus abbreviations the source defines
    (case kept)."""
    abbr = local_abbreviations(text, aliases)
    alts = "|".join(sorted({re.escape(a) for a in aliases}, key=len, reverse=True))
    extra = "|".join(re.escape(a) for a in sorted(abbr, key=len, reverse=True))
    pat = rf"(?<![A-Za-z0-9])((?i:{alts})" + (rf"|{extra}" if extra else "") + r")(?![A-Za-z0-9])"
    return re.compile(pat), abbr


def candidate_sentences(text, alias_re):
    for i, s in enumerate(sentences(text)):
        if alias_re.search(s) and PHASE_TERM.search(s):
            yield i, s


# --------------------------------------------------------------------------- full-text XML

def _text(el):
    if el is None:
        return ""
    parts = []

    def walk(node):
        if node.tag == "xref" and node.get("ref-type") == "bibr":
            parts.append(CITATION)
            if node.tail:
                parts.append(node.tail)
            return
        if node.tag in ("table-wrap", "fig", "disp-formula", "supplementary-material"):
            if node.tail:
                parts.append(node.tail)
            return
        if node.text:
            parts.append(node.text)
        for c in node:
            walk(c)
        if node.tail and node is not el:
            parts.append(node.tail)

    walk(el)
    return re.sub(r"\s+", " ", "".join(parts)).strip()


def results_sections(root):
    body = root.find(".//body")
    if body is None:
        return []
    out = []

    def visit(sec, inside):
        title = _text(sec.find("title"))
        st = (sec.get("sec-type") or "").lower()
        here = inside or ("result" in st) or bool(re.search(r"\bresults?\b", title, re.I))
        if re.search(r"method|material|experimental procedure|introduction|background", title, re.I) and \
                not re.search(r"result", title, re.I):
            here = False
        for i, p in enumerate(sec.findall("p")):
            if here:
                out.append((title, i, _text(p)))
        for child in sec.findall("sec"):
            visit(child, here)

    for sec in body.findall("sec"):
        visit(sec, False)
    return out


def captions(root):
    out = []
    for kind in ("fig", "table-wrap"):
        for el in root.iter(kind):
            label = _text(el.find("label")) or el.get("id") or kind
            cap = el.find("caption")
            if cap is not None:
                out.append((kind, label, _text(cap)))
    return out


def table_grid(tw):
    rows = []
    for tr in tw.iter("tr"):
        cells = []
        for c in tr:
            if c.tag in ("td", "th"):
                span = int(c.get("colspan") or 1)
                cells.extend([_text(c)] + [""] * (span - 1))
        rows.append((tr, cells))
    return rows


NUM = re.compile(r"^\s*(-?\d+(?:\.\d+)?)\s*(?:%\s*)?(?:(?:±|\+/-|\+-)\s*(\d+(?:\.\d+)?))?")


def parse_table(tw, alias_re, e, cells, mw):
    """Phase-distribution table -> list of (row_index, label, record dict). Header needs >=2 phase columns."""
    label = _text(tw.find("label")) or tw.get("id") or "table"
    caption = _text(tw.find("caption"))
    grid = table_grid(tw)
    header_i, cols = None, {}
    for i, (_, cells_) in enumerate(grid[:4]):
        found = {}
        for j, c in enumerate(cells_):
            ph = phase_of(c) if len(c) <= 25 else None
            if ph and ph not in found.values():
                found[j] = ph
        if len(set(found.values()) - {"subG1"}) >= 2:
            header_i, cols = i, found
            break
    if header_i is None:
        return []
    out, group, last_control = [], [], None
    for i, (_, row) in enumerate(grid[header_i + 1:], start=header_i + 1):
        if not row:
            continue
        name = row[0]
        vals = {}
        for j, ph in cols.items():
            if j < len(row):
                m = NUM.match(row[j])
                if m:
                    vals[ph] = (float(m.group(1)), float(m.group(2)) if m.group(2) else None)
        if not vals:
            if name.strip():
                group = [name]
                last_control = None
            continue
        ctx = " ".join(group + [name])
        if CONTROL_ROW.search(name) and not alias_re.search(name):
            last_control = (i, name, vals)
            continue
        out.append((i, name, ctx, vals, last_control))
    recs = []
    cap_alias = bool(alias_re.search(caption))
    # Audit fixes 3 and 4 for rows that rely on the caption to name the treatment: the caption's compound carries a
    # prefix naming another molecule ("18α-GL"), or is given with another agent ("treated with X and TGF-β1").
    cap_code = None
    if cap_alias:
        m0 = alias_re.search(caption)
        if ISOMER_PREFIX.search(caption[max(0, m0.start() - 10):m0.start()]) or \
                COLLISION_BEFORE.search(caption[max(0, m0.start() - 25):m0.start()]):
            cap_code = "DERIVATIVE_OR_FORMULATION"
        elif (COMBO.search(caption) and not ALONE.search(caption)) or \
                re.search(rf"{alias_re.pattern}\s*(?:\([^)]*\)\s*)?(?:and|with|\+)\s+(?!(?:DMSO|PBS|Control|Vehicle|Untreated)\b)(?:[A-Z]|\d+[A-Za-z])", caption) or \
                re.search(rf"(?:with|and)\s+[A-Z][\w-]*(?:\s*\([^)]*\))?\s+and\s+{alias_re.pattern}", caption):
            cap_code = "COMBINATION"
    for i, name, ctx, vals, ctl in out:
        named = bool(alias_re.search(name))
        dose_only = bool(re.fullmatch(r"\s*[\d.,]+\s*(?:nM|µM|μM|uM|mM|ng/ml|µg/ml|μg/ml)?\s*(?:,?\s*\d+\s*h)?\s*",
                                      name, re.I))
        locator = f"{label}, row {i}: {name[:80]}"
        quote = f"{label} {caption[:200]} | row: {name} | " + "; ".join(
            f"{k} {v[0]}" + (f"±{v[1]}" if v[1] is not None else "") for k, v in vals.items())
        if ctl:
            quote += " | control row: " + ctl[1] + " " + "; ".join(f"{k} {v[0]}" for k, v in ctl[2].items())
        code = None
        if not (named or (cap_alias and (dose_only or re.search(r"treat", name, re.I)))):
            code = "NOT_A_MEASUREMENT"
        elif COMBO.search(name) or "+" in name:
            code = "COMBINATION"
        elif DERIV.search(name):
            code = "DERIVATIVE_OR_FORMULATION"
        elif not named and cap_code:
            code = cap_code
        elif ctl is None:
            code = "UNPARSEABLE"
        deltas = {}
        if ctl:
            for ph in ("G1", "S", "G2M", "subG1"):
                if ph in vals and ph in ctl[2]:
                    deltas[ph] = round(vals[ph][0] - ctl[2][ph][0], 4)
        dl = {k: v for k, v in deltas.items() if k != "subG1"}
        shift, rule = shift_from_phases(dl)
        direction = direction_from_deltas(dl) if code is None else None
        if code is None and direction is None:
            code = "UNPARSEABLE"
        found = cells.find(ctx) or cells.find(caption)
        doses = parse_doses(name, mw) or parse_doses(ctx, mw)
        bare = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*", name)
        if not doses and bare:
            # Audit fix 2: a row labelled with a bare number takes that number, with the unit named in the caption or
            # the header row; never the caption's own dose. No unit -> dose missing.
            unit = re.search(r"(nM|µM|μM|uM|mM|ng/ml|µg/ml|μg/ml)", caption + " " + " ".join(grid[header_i][1]), re.I)
            doses = parse_doses(f"{bare.group(1)} {unit.group(1)}", mw) if unit else []
        elif not doses and not dose_only and cap_alias:
            doses = parse_doses(caption, mw)
        times = parse_times(ctx) or parse_times(caption)
        sds = [v[1] for v in vals.values() if v[1] is not None]
        recs.append(OrderedDict(
            row=i, locator=locator, quote=quote[:400], accepted=code is None, rejection_code=code,
            cell_model=found[0][0] if len(found) == 1 else ("; ".join(f[0] for f in found) if found else None),
            cellosaurus_id=found[0][1] if len(found) == 1 else None, tissue=found[0][2] if len(found) == 1 else None,
            species=("non-human or in vivo" if NONHUMAN.search(caption) and not found else
                     ("Homo sapiens" if found else None)),
            dose_text=[d["text"] for d in doses], dose_uM=single([v for d in doses for v in d["uM"]]) if doses else None,
            exposure_h=single([t["h"] for t in times]) if times else None, exposure_text=[t["text"] for t in times],
            assay="flow cytometry (DNA content)" if METHOD_DNA.search(caption) else "phase-distribution table",
            endpoint_class="cycling_fraction_rna" if METHOD_RNA.search(caption) else "cycling_fraction_dna",
            phase=sorted(dl) or None, control=ctl[1] if ctl else None,
            treated_value={k: v[0] for k, v in vals.items()}, control_value={k: v[0] for k, v in ctl[2].items()} if ctl
            else None, phase_deltas_pp=deltas or None, effect_pp=None if shift is None else round(shift, 4),
            effect_rule=rule, direction=direction, direction_reason="from table values" if direction is not None else None,
            units="% of cells", replicates=None, uncertainty=("SD or SEM as reported: " + ", ".join(map(str, sds)))
            if sds else None))
    return recs


def fulltext_records(xml_bytes, src, entries, cells, mws):
    root = ET.fromstring(xml_bytes)
    paras = results_sections(root)
    caps = captions(root)
    out = []
    for e in entries:
        al = [a["alias"] for a in e["aliases"]]
        if not al:
            continue
        doc_text = " ".join(p for _, _, p in paras) + " " + " ".join(c for _, _, c in caps) + " " + \
            _text(root.find(".//abstract"))
        are, abbr = doc_alias_pattern(al, doc_text)
        mw = mws.get(e["compound_key"])
        for title, pi, ptext in paras:
            for si, s in candidate_sentences(ptext, are):
                acc, code, d, reason = judge_sentence(s, are, al, ptext, from_fulltext=True)
                out.append(sentence_record(e, "fulltext_sentence", src, f"Results: '{title[:60]}', paragraph {pi + 1}, "
                                           f"sentence {si + 1}", s, ptext, cells, mw, acc, code, d, reason, are))
        for kind, label, cap in caps:
            for si, s in candidate_sentences(cap, are):
                acc, code, d, reason = judge_sentence(s, are, al, cap, from_fulltext=True)
                if not acc and code == "NOT_A_MEASUREMENT" and reason.startswith("cites other work"):
                    acc, code, d, reason = judge_sentence(s.replace(CITATION, ""), are, al, cap)
                out.append(sentence_record(e, "fulltext_sentence", src, f"{label} caption, sentence {si + 1}", s, cap,
                                           cells, mw, acc, code, d, reason, are))
        for tw in root.iter("table-wrap"):
            for r in parse_table(tw, are, e, cells, mw):
                rec = OrderedDict(
                    record_id=rid("fulltext_table", src.get("record_key"), r["locator"], e["compound_key"]),
                    compound_key=e["compound_key"], compound_name_in_source=alias_hit(r["quote"], e),
                    channel="fulltext_table", source_pmid=src.get("pmid"), source_pmcid=src.get("pmcid"),
                    source_doi=src.get("doi"), source_record_key=src.get("record_key"),
                    chembl_doc_id=src.get("chembl_doc_id"), chembl_activity_ids=[])
                rec.update((k, v) for k, v in r.items() if k != "row")
                rec["cell_context"] = "table" if rec["cell_model"] else None
                rec["evidence_type"] = None
                rec["links"] = []
                out.append(rec)
    return out


# --------------------------------------------------------------------------- ChEMBL channels

CC_PHASE = [("subG1", re.compile(SUBG1, re.I)), ("G1", re.compile(r"G0\s*/\s*G1|G1\s*/\s*G0|G0-G1|G1 phase|G0/1|\bG1\b",
                                                                re.I)),
            ("G2M", re.compile(r"G2\s*/\s*M|G2-M|G2 phase|\bG2\b|mitotic|M phase", re.I)),
            ("S", re.compile(r"\bS[- ]phase\b|\bS\b phase", re.I))]
RVB = re.compile(r"Rvb\s*=\s*(-?\d+(?:\.\d+)?)\s*(?:\+/-|±)?\s*(\d+(?:\.\d+)?)?\s*(%|No_unit|uM|nM)?", re.I)


def chembl_phase(desc):
    m = re.search(r"assessed as (.*?)(?: at [\d.]+ ?[un]M| at IC50| after | by |\(Rvb|$)", desc, re.I)
    focus = m.group(1) if m else desc
    found = [name for name, rx in CC_PHASE if rx.search(focus)]
    if not found:
        found = [name for name, rx in CC_PHASE if rx.search(desc)]
    return found


def chembl_cell_cycle(e, db, eligible_docs, cells, mw, doc_meta):
    p = e.get("chembl_primary")
    if not p:
        return []
    q = ",".join(map(str, p["family_molregnos"]))
    rows = db.execute(f"""
        select a.activity_id, a.assay_id, a.doc_id, s.description, a.standard_type, a.standard_relation,
               a.standard_value, a.standard_units, a.activity_comment, a.data_validity_comment, s.assay_organism,
               cd.cell_name, cd.cellosaurus_id, cd.cell_source_tissue, cd.cell_source_organism, s.assay_cell_type
        from activities a join assays s on s.assay_id=a.assay_id left join cell_dictionary cd on cd.cell_id=s.cell_id
        where a.molregno in ({q}) and ({lc.CELL_CYCLE_SQL}) order by a.doc_id, a.assay_id, a.activity_id""").fetchall()
    groups = OrderedDict()
    for r in rows:
        (act, assay, doc, desc, stype, rel, val, units, comment, validity, org, cname, cvcl, tissue, corg,
         ctype) = r
        desc = desc or ""
        phases = chembl_phase(desc)
        doses = parse_doses(desc.replace(" uM", " µM"), mw)
        dose = single([v for d in doses for v in d["uM"]]) if doses else None
        times = parse_times(desc)
        expo = single([t["h"] for t in times]) if times else None
        method = ("cycling_fraction_dna" if METHOD_DNA.search(desc) else "s_phase_labelling" if METHOD_LABEL.search(desc)
                  else "cycling_fraction_dna" if (units == "%" and phases) else "qualitative_cell_cycle")
        cell = cname or ctype or (cells.find(desc)[0][0] if cells.find(desc) else None)
        key = (doc, cell, dose, expo, method)
        g = groups.setdefault(key, {"rows": [], "phases": {}, "desc": [], "meta": (org, cname, cvcl, tissue, corg, ctype)})
        g["rows"].append(act)
        g["desc"].append(desc)
        rv = RVB.search(desc)
        control = float(rv.group(1)) if rv else None
        sd = float(rv.group(2)) if rv and rv.group(2) else None
        ph = phases[0] if len(phases) == 1 else None
        quant_ok = (ph and units == "%" and rel in ("=", None) and val is not None and control is not None
                    and (not rv.group(3) or rv.group(3) == "%"))
        word = (1 if re.search(r"accumulat|arrest|increase|induc", desc, re.I) else
                -1 if re.search(r"decreas|reduc|inhibit", desc, re.I) else None)
        g["phases"].setdefault(ph or "+".join(phases) or "unspecified", []).append(
            dict(activity_id=act, treated=val if units == "%" else None, control=control, sd=sd, quant=bool(quant_ok),
                 word=word, comment=comment, validity=validity, stype=stype, units=units, relation=rel))
    out = []
    for (doc, cell, dose, expo, method), g in groups.items():
        org, cname, cvcl, tissue, corg, ctype = g["meta"]
        species = corg or org
        deltas, treated, control, uncertainty = {}, {}, {}, []
        word_dirs = []
        for ph, items in g["phases"].items():
            for it in items:
                if it["validity"]:
                    continue
                if it["quant"] and ph in ("G1", "S", "G2M", "subG1"):
                    deltas[ph] = round(it["treated"] - it["control"], 4)
                    treated[ph], control[ph] = it["treated"], it["control"]
                    if it["sd"] is not None:
                        uncertainty.append(f"control {ph} SD {it['sd']}")
                elif it["word"] is not None and ph in ("G1", "S", "G2M"):
                    word_dirs.append(-it["word"] if ph == "G1" else it["word"])
        dl = {k: v for k, v in deltas.items() if k != "subG1"}
        shift, rule = shift_from_phases(dl)
        direction = direction_from_deltas(dl)
        reason = "from ChEMBL values against the Rvb control" if direction is not None else None
        if direction is None and word_dirs and len(set(word_dirs)) == 1:
            direction, reason = word_dirs[0], "from the ChEMBL assay description (no control value)"
        code = None
        if doc not in eligible_docs:
            code = "EXCLUDED_SOURCE"
        elif all(it["validity"] for items in g["phases"].values() for it in items):
            code = "UNPARSEABLE"
        elif direction is None:
            code = "UNPARSEABLE" if g["phases"] else "NO_CELL_CYCLE_ENDPOINT"
        dm = doc_meta.get(doc, {})
        locator = f"ChEMBL 37 document {dm.get('chembl_id', doc)}, activities " + ", ".join(map(str, g["rows"][:12]))
        out.append(OrderedDict(
            record_id=rid("chembl_cell_cycle", doc, cell, dose, expo, method, e["compound_key"]),
            compound_key=e["compound_key"], compound_name_in_source=p["pref_name"], channel="chembl_cell_cycle",
            source_pmid=dm.get("pmid"), source_pmcid=dm.get("pmcid"), source_doi=dm.get("doi"),
            source_record_key=dm.get("record_key"), chembl_doc_id=doc, chembl_activity_ids=g["rows"], locator=locator,
            quote=" || ".join(dict.fromkeys(g["desc"]))[:400], cell_model=cell, cellosaurus_id=cvcl, tissue=tissue,
            cell_context="ChEMBL cell_dictionary" if cname else ("assay description" if cell else None),
            species=species, dose_text=[], dose_uM=dose, exposure_h=expo, exposure_text=[],
            assay="flow cytometry (DNA content)" if METHOD_DNA.search(" ".join(g["desc"])) else (
                "EdU/BrdU labelling" if METHOD_LABEL.search(" ".join(g["desc"])) else None),
            endpoint_class=method, phase=sorted(g["phases"]), control="Rvb (ChEMBL reference value)" if control else None,
            treated_value=treated or None, control_value=control or None, phase_deltas_pp=deltas or None,
            effect_pp=None if shift is None else round(shift, 4), effect_rule=rule, direction=direction,
            direction_reason=reason, units="% of cells" if treated else None, replicates=None,
            uncertainty="; ".join(uncertainty) or None, accepted=code is None, rejection_code=code, evidence_type=None,
            links=[]))
    return out


def chembl_potency(e, db, eligible_docs, doc_meta):
    p = e.get("chembl_primary")
    if not p:
        return []
    q = ",".join(map(str, p["family_molregnos"]))
    rows = db.execute(f"""
        select a.activity_id, a.doc_id, a.standard_type, a.standard_relation, a.standard_value, a.standard_units,
               a.data_validity_comment, a.potential_duplicate, s.description, cd.cell_name, cd.cellosaurus_id,
               cd.cell_source_tissue, cd.cell_source_organism
        from activities a join assays s on s.assay_id=a.assay_id join cell_dictionary cd on cd.cell_id=s.cell_id
        where a.molregno in ({q}) and a.standard_type in ('IC50','GI50')
        order by a.activity_id""").fetchall()
    out = []
    for act, doc, stype, rel, val, units, validity, dup, desc, cname, cvcl, tissue, org in rows:
        code = None
        if doc not in eligible_docs:
            code = "EXCLUDED_SOURCE"
        elif org != "Homo sapiens":
            code = "NOT_A_MEASUREMENT"
        elif not VIABILITY.search(desc or ""):
            code = "NO_CELL_CYCLE_ENDPOINT"
        elif rel != "=" or units != "nM" or not val or val <= 0 or validity or dup:
            code = "UNPARSEABLE"
        dm = doc_meta.get(doc, {})
        out.append(OrderedDict(
            record_id=rid("chembl_potency", act), compound_key=e["compound_key"], compound_name_in_source=p["pref_name"],
            channel="chembl_potency", source_pmid=dm.get("pmid"), source_pmcid=dm.get("pmcid"), source_doi=dm.get("doi"),
            source_record_key=dm.get("record_key"), chembl_doc_id=doc, chembl_activity_ids=[act],
            locator=f"ChEMBL 37 activity {act}", quote=f"{stype} {rel} {val} {units} | {desc}"[:400], cell_model=cname,
            cellosaurus_id=cvcl, tissue=tissue, cell_context="ChEMBL cell_dictionary", species=org, dose_text=[],
            dose_uM=None, exposure_h=None, exposure_text=[], assay=(desc or "")[:120], endpoint_class="potency",
            phase=None, control=None, treated_value=None, control_value=None, phase_deltas_pp=None,
            effect_pp=None, effect_rule=None, direction=None, direction_reason=None,
            potency_uM=(val / 1000.0) if (code is None) else None, potency_type=stype, units="uM",
            replicates=None, uncertainty=f"relation {rel}; validity {validity}" if (rel != "=" or validity) else None,
            accepted=code is None, rejection_code=code, evidence_type=None, links=[]))
    return out


def mechanism_direction(moa, plan):
    m = plan["evidence_types"]["mechanism_map"]
    s = (moa or "").strip().lower()
    for d, names in (("-1", m["-1"]), ("+1", m["+1"])):
        if s in {n.lower() for n in names}:
            return int(d)
    if "tyrosine-protein kinase receptor ret" in s:
        return -1
    return 0


def chembl_mechanism(e, plan):
    out = []
    for i, m in enumerate(e.get("mechanisms", [])):
        d = mechanism_direction(m["mechanism_of_action"], plan)
        out.append(OrderedDict(
            record_id=rid("chembl_mechanism", e["compound_key"], m["mec_id"]), compound_key=e["compound_key"],
            compound_name_in_source=(e.get("chembl_primary") or {}).get("pref_name"), channel="chembl_mechanism",
            source_pmid=None, source_pmcid=None, source_doi=None, source_record_key=None, chembl_doc_id=None,
            chembl_activity_ids=[], locator=f"ChEMBL 37 drug_mechanism mec_id {m['mec_id']}",
            quote=f"{m['mechanism_of_action']} | action {m['action_type']} | target {m['target']} ({m['target_type']})",
            cell_model=None, cellosaurus_id=None, tissue=None, cell_context=None, species=None, dose_text=[],
            dose_uM=None, exposure_h=None, exposure_text=[], assay="curated mechanism", endpoint_class="mechanism",
            phase=None, control=None, treated_value=None, control_value=None, phase_deltas_pp=None, effect_pp=None,
            effect_rule=None, direction=d if d != 0 else None,
            direction_reason="prespecified mechanism map" if d != 0 else "mechanism not in the prespecified map",
            units=None, replicates=None, uncertainty=None, accepted=True, rejection_code=None, evidence_type=None,
            links=[]))
    return out


# --------------------------------------------------------------------------- types and links

def evidence_type(r):
    """A, B or C per plan.json evidence_types (None when the record carries no direction)."""
    if not r["accepted"]:
        return None
    if r["channel"] == "chembl_mechanism":
        return "C" if r["direction"] is not None else None
    if r["channel"] == "chembl_potency":
        return None
    if r["direction"] is None:
        return None
    compatible = (r["endpoint_class"] in ("cycling_fraction_dna", "cycling_fraction_rna")
                  and r.get("effect_pp") is not None and r.get("species") == "Homo sapiens"
                  and r.get("exposure_h") is not None and 12 <= r["exposure_h"] <= 48 and r.get("dose_uM") is not None
                  and r.get("control_value"))
    return "A" if compatible else "B"


def link_duplicates(records):
    """A ChEMBL record and a full-text table record of the same PMID, compound, cell, dose and exposure are one
    experiment: the ChEMBL record is marked duplicate and linked."""
    ft = defaultdict(list)
    for r in records:
        if r["channel"] == "fulltext_table" and r["accepted"]:
            ft[(r["source_pmid"], r["compound_key"], (r["cell_model"] or "").lower(), r["dose_uM"],
                r["exposure_h"])].append(r)
    n = 0
    for r in records:
        if r["channel"] == "chembl_cell_cycle" and r["accepted"]:
            k = (r["source_pmid"], r["compound_key"], (r["cell_model"] or "").lower(), r["dose_uM"], r["exposure_h"])
            if r["source_pmid"] and k in ft:
                keep = ft[k][0]
                keep["links"].append({"channel": r["channel"], "locator": r["locator"], "record_id": r["record_id"]})
                keep["chembl_activity_ids"] = sorted(set(keep["chembl_activity_ids"]) | set(r["chembl_activity_ids"]))
                r["duplicate_of"] = keep["record_id"]
                r["evidence_type"] = None
                n += 1
    return n


# --------------------------------------------------------------------------- command

def doc_metadata(records):
    meta = {}
    for r in records:
        if r.get("chembl_doc_id"):
            meta[r["chembl_doc_id"]] = {"pmid": r.get("pmid"), "pmcid": r.get("pmcid"), "doi": r.get("doi"),
                                        "record_key": r["record_key"], "chembl_id": r.get("chembl_id"),
                                        "exclusion": r["exclusion"]}
    return meta


def molecular_weights(ids, db):
    out = {}
    for e in ids["entries"]:
        p = e.get("chembl_primary")
        if p:
            r = db.execute("select full_mwt, mw_freebase from compound_properties where molregno=?",
                           (p["molregno"],)).fetchone()
            out[e["compound_key"]] = (r[1] or r[0]) if r else None
    return out


def command_extract(args, log=print):
    import chembl_index as ci
    plan = lc.load_plan()
    ids = lc.load_identifiers()
    corpus = lc.read_corpus()
    lc.verify_frozen(corpus)
    db = sqlite3.connect(f"file:{ci.SOURCE_DB}?mode=ro", uri=True)
    cells = cell_matcher()
    mws = molecular_weights(ids, db)
    doc_meta = doc_metadata(corpus)
    eligible_docs = {d for d, m in doc_meta.items() if m["exclusion"] is None}
    by_key = {e["compound_key"]: e for e in ids["entries"]}
    records = []
    for e in ids["entries"]:
        mw = mws.get(e["compound_key"])
        cc = chembl_cell_cycle(e, db, eligible_docs, cells, mw, doc_meta)
        po = chembl_potency(e, db, eligible_docs, doc_meta)
        me = chembl_mechanism(e, plan)
        records += cc + po + me
        log(f"{e['compound_key']} {e['tahoe_names'][0][:30]:<30} cell-cycle {len(cc):>4} potency {len(po):>5} "
            f"mechanism {len(me)}")
    n_abs = 0
    for rec in corpus:
        if rec["exclusion"] is not None or not rec.get("abstract"):
            continue
        for key in rec.get("compounds", []):
            e = by_key[key]
            al = [a["alias"] for a in e["aliases"]]
            if not al:
                continue
            text = re.sub(r"<[^>]+>", " ", rec["abstract"])
            are, _ = doc_alias_pattern(al, (rec.get("title") or "") + " " + text)
            for si, s in candidate_sentences(text, are):
                acc, code, d, reason = judge_sentence(s, are, al, text)
                records.append(sentence_record(e, "abstract_sentence", rec, f"abstract, sentence {si + 1}", s, text,
                                               cells, mws.get(key), acc, code, d, reason, are))
                n_abs += 1
    log(f"{n_abs:,} abstract candidate sentences")
    sel = json.loads((lc.LOCAL / "fulltext_selection.json").read_text())
    by_rk = {r["record_key"]: r for r in corpus}
    n_ft = 0
    for pmcid, s in sel.items():
        path = lc.FULLTEXT_DIR / f"{pmcid}.xml.gz"
        if not path.exists():
            continue
        src = by_rk[s["record_key"]]
        try:
            recs = fulltext_records(gzip.decompress(path.read_bytes()), src, [by_key[k] for k in s["compounds"]], cells,
                                    mws)
        except ET.ParseError as err:
            log(f"  {pmcid}: XML parse error {err}")
            continue
        records += recs
        n_ft += 1
    log(f"{n_ft:,} full texts read")
    for r in records:
        r["evidence_type"] = evidence_type(r)
    dups = link_duplicates(records)
    seen = set()
    uniq = []
    for r in records:
        if r["record_id"] in seen:
            continue
        seen.add(r["record_id"])
        uniq.append(r)
    with gzip.open(RECORDS_PATH, "wt") as f:
        for r in uniq:
            f.write(json.dumps(r) + "\n")
    summary = extraction_summary(uniq, ids, dups)
    EXTRACTION_SUMMARY.write_text(json.dumps(summary, indent=1) + "\n")
    log(json.dumps(summary["totals"], indent=1))
    return uniq


def extraction_summary(records, ids, dups):
    tot = OrderedDict()
    for ch in ("chembl_cell_cycle", "chembl_potency", "chembl_mechanism", "fulltext_table", "fulltext_sentence",
               "abstract_sentence"):
        rs = [r for r in records if r["channel"] == ch]
        tot[ch] = OrderedDict(candidates=len(rs), accepted=sum(r["accepted"] for r in rs),
                              rejected=dict(Counter(r["rejection_code"] for r in rs if not r["accepted"])),
                              evidence_type=dict(Counter(r["evidence_type"] for r in rs if r["evidence_type"])),
                              directions=dict(Counter(str(r["direction"]) for r in rs
                                                      if r["accepted"] and r["direction"] is not None)),
                              endpoint_class=dict(Counter(r["endpoint_class"] for r in rs if r["accepted"])))
    per = OrderedDict()
    for e in ids["entries"]:
        rs = [r for r in records if r["compound_key"] == e["compound_key"] and r["accepted"]]
        per[e["compound_key"]] = OrderedDict(
            names=e["tahoe_names"], A=sum(r["evidence_type"] == "A" for r in rs),
            B=sum(r["evidence_type"] == "B" for r in rs), C=sum(r["evidence_type"] == "C" for r in rs),
            potency=sum(r["channel"] == "chembl_potency" for r in rs),
            papers_with_direction=len({r["source_record_key"] for r in rs if r["evidence_type"] in ("A", "B")}),
            null_records=sum(r["direction"] == 0 for r in rs if r["evidence_type"] in ("A", "B")),
            conflicting=len({r["direction"] for r in rs if r["evidence_type"] in ("A", "B") and r["direction"]}) > 1)
    return OrderedDict(
        format="qhl-literature-extraction/1", created=lc.utc_now(), records=len(records),
        duplicates_linked=dups, totals=tot,
        compounds_with=OrderedDict(A=sum(v["A"] > 0 for v in per.values()), B=sum(v["B"] > 0 for v in per.values()),
                                   C=sum(v["C"] > 0 for v in per.values()),
                                   potency=sum(v["potency"] > 0 for v in per.values()),
                                   conflicting_directions=sum(v["conflicting"] for v in per.values()),
                                   any_direction=sum((v["A"] + v["B"]) > 0 for v in per.values())),
        per_compound=per)


def read_records(path=RECORDS_PATH):
    with gzip.open(path, "rt") as f:
        return [json.loads(line) for line in f]


# --------------------------------------------------------------------------- blinded audit

def audit_allocation(counts, total, fixed, min_each=3):
    """Proportional allocation of `total` over channels (min_each when available), with `fixed` preset."""
    alloc = dict(fixed)
    pool = {c: n for c, n in counts.items() if c not in fixed and n > 0}
    left = total - sum(fixed.values())
    for c, n in pool.items():
        alloc[c] = min(n, min_each)
    left -= sum(alloc[c] for c in pool)
    tot = sum(pool.values())
    shares = {c: (pool[c] / tot) * left if tot else 0 for c in pool}
    for c in pool:
        add = min(int(math.floor(shares[c])), pool[c] - alloc[c])
        alloc[c] += add
    rest = total - sum(alloc.values())
    for c in sorted(pool, key=lambda c: -(shares[c] - math.floor(shares[c]))):
        if rest <= 0:
            break
        if alloc[c] < pool[c]:
            alloc[c] += 1
            rest -= 1
    return alloc


def draw_audit(records, seed=SEED):
    import numpy as np
    rng = np.random.default_rng(seed)
    out = []
    for accepted, total, fixed in ((True, 40, {"chembl_potency": 3, "chembl_mechanism": 3}),
                                   (False, 40, {"chembl_potency": 3})):
        frame = {c: sorted([r for r in records if r["channel"] == c and r["accepted"] == accepted
                            and not r.get("duplicate_of")], key=lambda r: r["record_id"])
                 for c in ("chembl_potency", "chembl_mechanism") + JUDGEMENT_CHANNELS}
        fixed = {c: min(n, len(frame[c])) for c, n in fixed.items()}
        alloc = audit_allocation({c: len(frame[c]) for c in JUDGEMENT_CHANNELS}, total, fixed)
        for c in ("chembl_potency", "chembl_mechanism") + JUDGEMENT_CHANNELS:
            k = alloc.get(c, 0)
            if k and frame[c]:
                idx = rng.choice(len(frame[c]), size=min(k, len(frame[c])), replace=False)
                out += [frame[c][i] for i in sorted(idx)]
    return out


def source_text(r, corpus_by_key):
    """What the auditor reads: the source passage with its context, never the extracted fields."""
    if r["channel"] in ("chembl_cell_cycle", "chembl_potency"):
        return {"kind": "ChEMBL 37 activity records", "text": r["quote"], "activity_ids": r["chembl_activity_ids"]}
    if r["channel"] == "chembl_mechanism":
        return {"kind": "ChEMBL 37 drug_mechanism row", "text": r["quote"]}
    if r["channel"] == "abstract_sentence":
        rec = corpus_by_key.get(r["source_record_key"], {})
        return {"kind": "abstract", "title": rec.get("title"), "text": re.sub(r"<[^>]+>", " ", rec.get("abstract") or ""),
                "target": r["locator"], "excerpt": r["quote"]}
    path = lc.FULLTEXT_DIR / f"{r['source_pmcid']}.xml.gz"
    return {"kind": "open-access full text (JATS XML)", "file": str(path), "target": r["locator"],
            "excerpt": r["quote"] if r["channel"] == "fulltext_sentence" else None}


def command_audit_sample(args, log=print):
    records = read_records()
    corpus = {r["record_key"]: r for r in lc.read_corpus()}
    ids = {e["compound_key"]: e for e in lc.load_identifiers()["entries"]}
    sample = draw_audit(records)
    import numpy as np
    order = np.random.default_rng(SEED + 1).permutation(len(sample))
    AUDIT_DIR.mkdir(parents=True, exist_ok=True)
    packets, key = [], []
    for n, i in enumerate(order):
        r = sample[i]
        e = ids[r["compound_key"]]
        aid = f"AUD{n + 1:03d}"
        packets.append(OrderedDict(audit_id=aid, compound=e["tahoe_names"][0],
                                   aliases=[a["alias"] for a in e["aliases"]][:25],
                                   source={"pmid": r["source_pmid"], "pmcid": r["source_pmcid"], "doi": r["source_doi"],
                                           "locator": r["locator"]},
                                   source_text=source_text(r, corpus)))
        key.append({"audit_id": aid, "record_id": r["record_id"]})
    (AUDIT_DIR / "packets.json").write_text(json.dumps(packets, indent=1))
    AUDIT_KEY.write_text(json.dumps(key, indent=1))
    log(f"{len(packets)} audit packets: {dict(Counter((r['channel'], r['accepted']) for r in sample))}")
    return packets


def wilson(k, n, z=1.96):
    if n == 0:
        return None
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return [max(0.0, round((c - h) / d, 4)), min(1.0, round((c + h) / d, 4))]


def compare(rec, ans):
    """Field-by-field agreement between an extraction record and a blinded auditor answer."""
    out = OrderedDict()
    out["accept"] = bool(ans.get("accept")) == bool(rec["accepted"])
    if rec["accepted"] and ans.get("accept"):
        if rec["endpoint_class"] is not None and ans.get("endpoint_class"):
            out["endpoint_class"] = ans["endpoint_class"] == rec["endpoint_class"]
        if rec["channel"] not in ("chembl_potency",) and ("direction" in ans):
            out["direction"] = ans.get("direction") == rec["direction"]
        if ans.get("cell_model") or rec.get("cell_model"):
            a = re.sub(r"[^a-z0-9]", "", (ans.get("cell_model") or "").lower())
            b = re.sub(r"[^a-z0-9]", "", (rec.get("cell_model") or "").lower())
            out["cell_model"] = a == b
        if ans.get("dose_uM") is not None or rec.get("dose_uM") is not None:
            a, b = ans.get("dose_uM"), rec.get("dose_uM")
            out["dose"] = (a is not None and b is not None and abs(a - b) <= 0.01 * max(abs(a), abs(b), 1e-9))
        if ans.get("exposure_h") is not None or rec.get("exposure_h") is not None:
            out["exposure"] = ans.get("exposure_h") == rec.get("exposure_h")
        if ans.get("effect_pp") is not None and rec.get("effect_pp") is not None:
            out["effect_pp"] = abs(ans["effect_pp"] - rec["effect_pp"]) <= 1.0
    return out


VERDICTS = ("extractor", "auditor", "ambiguous", "missing_by_rule")


def not_a_candidate(rid_):
    """Stand-in for an audited record that the fixed extractor no longer produces (its sentence is no longer a
    candidate): scored as a rejection."""
    return dict(record_id=rid_, accepted=False, rejection_code="NOT_A_CANDIDATE", channel="(not produced)",
                locator=None, source_pmid=None, direction=None, endpoint_class=None, cell_model=None, dose_uM=None,
                exposure_h=None, effect_pp=None)


def command_audit_score(args, log=print):
    """Score the blinded answers against one set of extraction records (the first run or the run after fixes).
    Verdicts after adjudication against the source: extractor (the extracted value is wrong), auditor (the auditor's
    value is wrong), ambiguous (the source supports both), missing_by_rule (the extractor left a value missing under
    the pre-registered rule that values come from the sentence or row itself, while the auditor read it from
    elsewhere in the source)."""
    records_path = Path(getattr(args, "records", None) or RECORDS_PATH)
    records = {r["record_id"]: r for r in read_records(records_path)}
    key = {k["audit_id"]: k["record_id"] for k in json.loads(AUDIT_KEY.read_text())}
    answers = {}
    for p in sorted(AUDIT_DIR.glob("answers-*.json")):
        for a in json.loads(p.read_text()):
            answers[a["audit_id"]] = a
    adjud = {}
    adj_path = Path(getattr(args, "adjudication", None) or (AUDIT_DIR / "adjudication.json"))
    if adj_path.exists():
        adjud = {a["audit_id"]: a for a in json.loads(adj_path.read_text())}
    fields = Counter()
    agree = Counter()
    disagreements = []
    by_group = defaultdict(Counter)
    missing = []
    for aid, rid_ in key.items():
        if aid not in answers:
            continue
        rec = records.get(rid_)
        if rec is None:
            missing.append(aid)
            rec = not_a_candidate(rid_)
        cmp_ = compare(rec, answers[aid])
        grp = ("accepted" if rec["accepted"] else "rejected", rec["channel"])
        for f, ok in cmp_.items():
            fields[f] += 1
            agree[f] += ok
            by_group[grp][f + "_n"] += 1
            by_group[grp][f + "_agree"] += ok
            if not ok:
                adj = adjud.get(aid, {})
                disagreements.append(OrderedDict(
                    audit_id=aid, field=f, channel=rec["channel"], accepted=rec["accepted"], locator=rec["locator"],
                    source_pmid=rec["source_pmid"], extracted={"accepted": rec["accepted"],
                                                               "rejection_code": rec["rejection_code"],
                                                               "direction": rec["direction"],
                                                               "endpoint_class": rec["endpoint_class"],
                                                               "cell_model": rec["cell_model"], "dose_uM": rec["dose_uM"],
                                                               "exposure_h": rec["exposure_h"],
                                                               "effect_pp": rec.get("effect_pp")},
                    auditor={k: answers[aid].get(k) for k in ("accept", "reason", "direction", "endpoint_class",
                                                              "cell_model", "dose_uM", "exposure_h", "effect_pp")},
                    adjudication=adj.get(f), adjudication_note=(adj.get("notes") or {}).get(f)))
    verdicts = Counter(d["adjudication"] or "not adjudicated" for d in disagreements)
    by_field = defaultdict(Counter)
    for d in disagreements:
        by_field[d["field"]][d["adjudication"] or "not adjudicated"] += 1
    # Extractor error rate per field: disagreements adjudicated as extractor errors over items compared.
    errors = OrderedDict((f, {"n": fields[f], "extractor_errors": by_field[f]["extractor"],
                              "rate": round(by_field[f]["extractor"] / fields[f], 4),
                              "wilson_95": wilson(by_field[f]["extractor"], fields[f])}) for f in fields)
    res = OrderedDict(
        records=records_path.name, records_sha256=hashlib.sha256(records_path.read_bytes()).hexdigest(),
        scored_utc=lc.utc_now(), audited=len([a for a in key if a in answers]), sample=len(key),
        records_not_produced=missing,
        agreement=OrderedDict((f, {"n": fields[f], "agree": agree[f], "rate": round(agree[f] / fields[f], 4),
                                   "wilson_95": wilson(agree[f], fields[f])}) for f in fields),
        extractor_error_rate=errors,
        verdicts=dict(verdicts), verdicts_by_field={f: dict(v) for f, v in sorted(by_field.items())},
        by_group={f"{g[0]}:{g[1]}": dict(v) for g, v in sorted(by_group.items())},
        disagreements=disagreements)
    return res


def write_audit(stage, res, path=AUDIT_PATH):
    """audit.json holds both stages: the first run (as extracted) and the rescore after the logged fixes."""
    doc = json.loads(path.read_text()) if path.exists() else OrderedDict()
    doc = OrderedDict(doc)
    doc["format"] = "qhl-literature-audit/2"
    doc["blinding"] = lc.load_plan()["audit"]["blinding"]
    doc["verdicts"] = {"extractor": "the extracted value is wrong", "auditor": "the auditor's value is wrong",
                       "ambiguous": "the source supports both readings",
                       "missing_by_rule": "the extractor left the value missing under the pre-registered rule that "
                                          "values come from the sentence or table row itself; the auditor read it "
                                          "from elsewhere in the source"}
    doc["fixes"] = "amendment-5.json"
    doc[stage] = res
    path.write_text(json.dumps(doc, indent=1) + "\n")
    return doc


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("extract")
    sub.add_parser("audit-sample")
    s = sub.add_parser("audit-score")
    s.add_argument("--stage", choices=("first_run", "after_fixes"), default="after_fixes")
    s.add_argument("--records", help="extraction records to score (default: the current records)")
    s.add_argument("--adjudication", help="adjudication file (default: audit/adjudication.json)")
    s.add_argument("--out", default=str(AUDIT_PATH))
    args = ap.parse_args(argv)
    if args.cmd == "extract":
        command_extract(args)
    elif args.cmd == "audit-sample":
        command_audit_sample(args)
    elif args.cmd == "audit-score":
        res = command_audit_score(args)
        write_audit(args.stage, res, Path(args.out))
        print(json.dumps({"agreement": res["agreement"], "verdicts": res["verdicts"]}, indent=1))


if __name__ == "__main__":
    main()
