#!/usr/bin/env python3
"""helios_evidence: a versioned, searchable evidence library and a test of whether Helios reads it correctly.

    python src/helios_evidence.py library                 # validate + summarize the library (offline)
    python src/helios_evidence.py search "<question>"     # answer from the library, or say it has no answer
    python src/helios_evidence.py split                   # which study families are reserved for evaluation
    python src/helios_evidence.py train                   # fit everything that is fitted, on development questions only
    python src/helios_evidence.py benchmark [--split dev] # compare the retrieval methods (test split needs the freeze)
    python src/helios_evidence.py review-sheet            # write the (unfilled) expert-review sheet

The library (experiments/evidence-library-1/library.json) is built and machine-checked by
src/helios_evidence_build.py. Each claim carries its source, publication date and type (primary research is kept
apart from reviews), study population, measurement type, evidence strength, limitations, contradictory findings
and a study family (publications describing the same patients share one family).

The evaluation asks one thing: given a scientific question, does Helios put the right sourced claim in front of the
researcher, cite the right paper, and say "the library does not answer this" when it does not? Complete study
families are reserved for the test split: nothing that is fitted (the latent-semantic basis, the trained re-ranker,
the graph weights, the abstention thresholds) ever sees a question about a reserved family, and the latent basis
never sees their text. Automated scoring is kept apart from expert review (review-sheet.json is written unfilled).

Research use only. Retrieval accuracy on literature questions is NOT evidence that Helios can predict anything
about a patient.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import helios_biology as hb          # noqa: E402  (the existing trained re-ranker and its feature code)

EXP = ROOT / "experiments" / "evidence-library-1"
LIBRARY_PATH = EXP / "library.json"
RECEIPT_PATH = EXP / "verification-receipt.json"
QUESTIONS_PATH = EXP / "questions.json"
MODEL_PATH = EXP / "model.json"
BENCHMARK_PATH = EXP / "benchmark.json"
EMBED_PATH = EXP / "embeddings.json"
REVIEW_PATH = EXP / "review-sheet.json"
FIRST_RUN_PATH = EXP / "first-run.json"
AUDIT_PATH = ROOT / "experiments" / "benchmark-audit-1" / "audit.json"

LIB_FORMAT = "qhl-evidence-library/1"
Q_FORMAT = "qhl-evidence-library-questions/1"
SEED = "helios-evidence-1"
HELD_OUT_FRACTION = 0.40
CATEGORIES = ["direct", "missing_evidence", "contradictory_measurements", "different_specimens",
              "ambiguous_terminology", "unsupported_causal"]
METHODS = OrderedDict([
    ("keyword", "Keyword search (BM25)"),
    ("semantic_lsa", "Semantic search, latent-semantic (fitted on development-family text only)"),
    ("semantic_neural", "Semantic search, neural sentence encoder (used as released, cached vectors)"),
    ("trained_existing", "Existing trained re-ranker (weights frozen from the vaccine knowledge base)"),
    ("kg_assisted", "Knowledge-graph-assisted search (entities, contradictions, study families)"),
    ("trained_library", "Re-ranker trained on this library's development questions"),
    ("kg_guarded", "Knowledge-graph-assisted search with a consistency check (declines when the question names "
                   "a marker or cancer type the best entry does not cover)"),
])

# Fixed synonym groups for entity linking. Domain knowledge written down before any question was scored; not
# learned from the question -> answer labels.
ALIASES = [
    ["pd-l1", "pdl1", "cd274", "programmed death ligand 1", "programmed death-ligand 1"],
    ["pd-1", "pd1", "pdcd1", "programmed death 1", "programmed cell death 1"],
    ["b2m", "beta-2-microglobulin", "beta2-microglobulin", "beta 2 microglobulin", "b2-microglobulin"],
    ["hla", "mhc", "human leukocyte antigen", "major histocompatibility complex"],
    ["hla class i", "mhc class i", "hla-i", "mhc-i", "class i hla"],
    ["hla class ii", "mhc class ii", "hla-ii", "mhc-ii", "class ii hla"],
    ["tmb", "tumor mutational burden", "tumour mutational burden", "tumor mutation burden", "mutational load",
     "mutation burden", "mutational burden"],
    ["loh", "loss of heterozygosity"],
    ["til", "tils", "tumor-infiltrating lymphocytes", "tumour-infiltrating lymphocytes",
     "tumor infiltrating lymphocytes"],
    ["tcr", "t-cell receptor", "t cell receptor"],
    ["os", "overall survival"],
    ["pfs", "progression-free survival", "progression free survival"],
    ["orr", "objective response rate", "overall response rate"],
    ["recist", "response evaluation criteria in solid tumors", "response evaluation criteria"],
    ["ctdna", "circulating tumor dna", "circulating tumour dna", "cell-free dna"],
    ["mrna", "messenger rna", "transcript", "transcripts"],
    ["rna-seq", "rna sequencing", "rnaseq", "transcriptome sequencing"],
    ["wes", "whole-exome sequencing", "whole exome sequencing", "exome sequencing"],
    ["immunopeptidomics", "hla peptidomics", "immunopeptidome", "hla ligandome", "ligandome"],
    ["mass spectrometry", "ms/ms", "lc-ms/ms", "mass-spectrometry"],
    ["elispot", "ifn-gamma elispot", "interferon-gamma elispot"],
    ["multimer", "tetramer", "pmhc multimer", "pmhc tetramer", "dextramer"],
    ["neoantigen", "neoantigens", "neoepitope", "neoepitopes", "mutated antigen", "mutation-derived antigen"],
    ["ifn-gamma", "ifng", "interferon-gamma", "interferon gamma", "ifn-g"],
    ["treg", "tregs", "regulatory t cells", "regulatory t cell"],
    ["tls", "tertiary lymphoid structures", "tertiary lymphoid structure"],
    ["msi", "microsatellite instability", "mismatch repair deficiency", "mismatch-repair deficiency", "dmmr"],
    ["ici", "immune checkpoint inhibitor", "immune checkpoint blockade", "checkpoint blockade",
     "checkpoint inhibitor", "checkpoint inhibitors"],
    ["nsclc", "non-small cell lung cancer", "non-small-cell lung cancer"],
    ["crc", "colorectal cancer", "colorectal"],
    ["ihc", "immunohistochemistry"],
    ["heterogeneity", "intratumor heterogeneity", "intratumour heterogeneity", "intratumoral heterogeneity",
     "subclonal", "subclone", "subclones", "clonal"],
    ["surrogate endpoint", "surrogate end point", "surrogate endpoints", "surrogate"],
]


# ---------------------------------------------------------------------------------------------- loading

def load_library(path=LIBRARY_PATH):
    lib = json.loads(Path(path).read_text())
    if lib.get("format") != LIB_FORMAT:
        raise ValueError(f"unexpected library format {lib.get('format')!r}")
    return lib


def load_questions(path=QUESTIONS_PATH):
    q = json.loads(Path(path).read_text())
    if q.get("format") != Q_FORMAT:
        raise ValueError(f"unexpected question format {q.get('format')!r}")
    return q


REQUIRED_CLAIM = ["id", "domain", "statement", "quote", "source", "publication_date", "publication_type",
                  "is_primary_research", "study_population", "cancer_type", "measurement_type",
                  "evidence_strength", "limitations", "contradictory_findings", "study_family", "entities",
                  "verification"]


def validate_library(lib):
    """Offline structural checks (the network checks live in helios_evidence_build). -> list of problems."""
    problems, seen = [], set()
    for c in lib["claims"]:
        cid = c.get("id")
        for k in REQUIRED_CLAIM:
            if k not in c:
                problems.append(f"{cid}: missing {k}")
        if cid in seen:
            problems.append(f"{cid}: duplicate id")
        seen.add(cid)
        if c.get("domain") not in lib["domains"]:
            problems.append(f"{cid}: unknown domain")
        if not (c.get("verification") or {}).get("ok"):
            problems.append(f"{cid}: not verified")
        src = c.get("source") or {}
        if src.get("database") == "PubMed":
            # A DOI is required unless PubMed itself lists none for the record (older articles); that case
            # is recorded by the builder and the entry then links to its PubMed record.
            no_doi_ok = (c.get("verification") or {}).get("pubmed_lists_no_doi") is True
            if not str(src.get("pmid") or "").isdigit() or not (src.get("doi") or no_doi_ok):
                problems.append(f"{cid}: literature claim without pmid+doi")
        if c.get("is_primary_research") != (c.get("publication_type") == "primary_research"):
            problems.append(f"{cid}: primary-research flag disagrees with publication type")
        if c.get("study_family") not in lib["study_families"]:
            problems.append(f"{cid}: study family not registered")
    for fam, info in lib["study_families"].items():
        if info["n_claims"] != sum(1 for c in lib["claims"] if c["study_family"] == fam):
            problems.append(f"family {fam}: claim count mismatch")
    pmid_family = {}
    for c in lib["claims"]:
        key = c["source"].get("pmid") or c["source"].get("reactome_id")
        if pmid_family.setdefault(key, c["study_family"]) != c["study_family"]:
            problems.append(f"{c['id']}: one publication in two study families")
    if lib["counts"]["claims_added_and_verified"] != len(lib["claims"]):
        problems.append("counts.claims_added_and_verified does not equal the number of claims")
    return problems


def source_key(claim):
    return claim["source"].get("pmid") or claim["source"].get("reactome_id")


def doi_url(claim):
    doi = claim["source"].get("doi")
    if doi:
        return "https://doi.org/" + doi
    rid = claim["source"].get("reactome_id")
    if rid:
        return "https://reactome.org/content/detail/" + rid
    pmid = str(claim["source"].get("pmid") or "")
    return ("https://pubmed.ncbi.nlm.nih.gov/" + pmid + "/") if pmid.isdigit() else None


# ------------------------------------------------------------------------------- held-out study families

def split_families(lib, fraction=HELD_OUT_FRACTION):
    """Reserve COMPLETE study families for evaluation, deterministically, per domain.

    Within each domain the literature families are ordered by sha256(SEED + family) and the first `fraction` are
    reserved. A family is reserved as a whole (all of its publications and claims), so no publication about the
    same patients is ever on both sides. Pathway (database) entries stay in development.
    """
    by_domain = defaultdict(set)
    for c in lib["claims"]:
        if c["source"]["database"] == "PubMed":
            by_domain[c["domain"]].add(c["study_family"])
    held = set()
    for domain in lib["domains"]:
        fams = sorted(by_domain[domain] - held, key=lambda f: hashlib.sha256((SEED + f).encode()).hexdigest())
        already = len(by_domain[domain] & held)
        want = max(0, round(fraction * len(by_domain[domain])) - already)
        held.update(fams[:want])
    return held


def claim_split(lib, held=None):
    held = split_families(lib) if held is None else held
    return {c["id"]: ("test" if c["study_family"] in held else "dev") for c in lib["claims"]}


def question_split(q, csplit):
    """A question is a TEST question if any acceptable claim belongs to a reserved family. A question with no
    acceptable claim (the library has no answer) is assigned by a hash of its id, so abstention is tuned on some
    and tested on others."""
    gold = q.get("gold_claims") or []
    if gold:
        return "test" if any(csplit.get(g) == "test" for g in gold) else "dev"
    h = int(hashlib.sha256((SEED + q["id"]).encode()).hexdigest(), 16)
    return "test" if h % 2 else "dev"


# ------------------------------------------------------------------------------------------- index text

def passage_text(c):
    """What is searched: the statement, the supporting quote, the keywords, the measurement and cancer type and
    the stated limitations. The citation is not part of the match text."""
    parts = [c["statement"], c["quote"], "; ".join(c.get("entities") or []), c.get("measurement_type", ""),
             c.get("cancer_type", ""), " ".join(c.get("limitations") or [])]
    return "  ".join(p for p in parts if p)


def _norm_phrase(s):
    return re.sub(r"\s+", " ", re.sub(r"[^a-z0-9+/ -]", " ", str(s).lower())).strip()


_ALIAS_GROUP = {}
for _i, _grp in enumerate(ALIASES):
    for _a in _grp:
        _ALIAS_GROUP[_norm_phrase(_a)] = f"alias:{_i}"


def entity_key(phrase):
    p = _norm_phrase(phrase)
    return _ALIAS_GROUP.get(p, "ent:" + p)


def link_entities(text, vocabulary):
    """Entity keys whose surface form occurs in `text` as whole words. `vocabulary` maps surface -> key."""
    low = " " + _norm_phrase(text) + " "
    found = set()
    for surface, key in vocabulary.items():
        if len(surface) >= 2 and (" " + surface + " ") in low:
            found.add(key)
    return found


class Index:
    """Everything the retrieval methods need, built once from the library."""

    def __init__(self, lib, held=None, embeddings=None):
        self.lib = lib
        self.claims = lib["claims"]
        self.ids = [c["id"] for c in self.claims]
        self.pos = {cid: i for i, cid in enumerate(self.ids)}
        self.N = len(self.claims)
        self.held = split_families(lib) if held is None else held
        self.is_dev = [c["study_family"] not in self.held for c in self.claims]
        self.texts = [passage_text(c) for c in self.claims]
        self.toks = [hb.tokenize(t) for t in self.texts]
        df = Counter()
        for t in self.toks:
            df.update(set(t))
        self.df = df
        self.idf = {t: math.log((self.N - n + 0.5) / (n + 0.5) + 1.0) for t, n in df.items()}
        self.max_idf = max(self.idf.values()) if self.idf else 1.0
        self.avgdl = sum(len(t) for t in self.toks) / max(1, self.N)
        self.cos_idf = {t: math.log((self.N + 1) / (n + 1)) + 1.0 for t, n in df.items()}
        self.vecs = [self._tfidf(t) for t in self.toks]
        self._build_graph()
        self._lsa = None
        self.embeddings = embeddings
        self._legacy = None

    # ---- lexical
    def _tfidf(self, toks, idf=None):
        idf = self.cos_idf if idf is None else idf
        tf = Counter(toks)
        v = {t: (1 + math.log(f)) * idf.get(t, 0.0) for t, f in tf.items()}
        n = math.sqrt(sum(x * x for x in v.values())) or 1.0
        return {t: x / n for t, x in v.items()}

    def bm25(self, query, k1=1.5, b=0.75):
        q = hb.tokenize(query)
        out = []
        for toks in self.toks:
            tf = Counter(toks)
            s = 0.0
            for t in q:
                if t in tf:
                    s += self.idf[t] * (tf[t] * (k1 + 1)) / (tf[t] + k1 * (1 - b + b * len(toks) / self.avgdl))
            out.append(s)
        return out

    def query_idf_mass(self, query):
        """Total idf of the query terms; a term the library has never seen counts at the maximum idf, so a
        question about something absent from the library has a large unmatched mass."""
        return sum(self.idf.get(t, self.max_idf) for t in set(hb.tokenize(query))) or 1.0

    def cosine(self, query):
        qv = self._tfidf(hb.tokenize(query))
        return [sum(x * v.get(t, 0.0) for t, x in qv.items()) for v in self.vecs]

    # ---- latent semantic space, fitted on development-family passages only
    def lsa(self, k):
        import numpy as np
        if self._lsa is None or self._lsa["k"] != k:
            vocab = sorted({t for toks, dev in zip(self.toks, self.is_dev) if dev for t in toks})
            col = {t: j for j, t in enumerate(vocab)}
            dev_rows = [i for i in range(self.N) if self.is_dev[i]]
            # Word weights come from development passages only, so no reserved passage influences the basis.
            ddf = Counter()
            for i in dev_rows:
                ddf.update(set(self.toks[i]))
            didf = {t: math.log((len(dev_rows) + 1) / (n + 1)) + 1.0 for t, n in ddf.items()}
            A = np.zeros((len(dev_rows), len(vocab)))
            for r, i in enumerate(dev_rows):
                for t, x in self._tfidf(self.toks[i], didf).items():
                    A[r, col[t]] = x
            _, _, vt = np.linalg.svd(A, full_matrices=False)
            basis = vt[:min(k, vt.shape[0])].T                      # vocab x k
            D = np.zeros((self.N, len(vocab)))
            for i in range(self.N):                                 # reserved passages are FOLDED IN, not fitted
                for t, x in self._tfidf(self.toks[i], didf).items():
                    j = col.get(t)
                    if j is not None:
                        D[i, j] = x
            P = D @ basis
            P /= (np.linalg.norm(P, axis=1, keepdims=True) + 1e-12)
            self._lsa = {"k": k, "col": col, "basis": basis, "P": P, "idf": didf}
        return self._lsa

    def lsa_scores(self, query, k):
        import numpy as np
        m = self.lsa(k)
        qv = np.zeros(len(m["col"]))
        for t, x in self._tfidf(hb.tokenize(query), m["idf"]).items():
            j = m["col"].get(t)
            if j is not None:
                qv[j] = x
        p = qv @ m["basis"]
        n = np.linalg.norm(p)
        return [0.0] * self.N if n < 1e-12 else [float(x) for x in (m["P"] @ (p / n))]

    # ---- neural sentence-encoder vectors: saved vectors for benchmark questions; any other text is encoded on
    # the spot when the optional local encoder is installed (helios_encoder), and is unavailable otherwise.
    def neural_scores(self, question_id=None, text=None):
        e = self.embeddings
        if not e:
            return None
        qv = e.get("questions", {}).get(question_id) if question_id else None
        if qv is None and text:
            import helios_encoder
            enc = helios_encoder.get()
            if enc is None:
                return None
            qv = [float(x) for x in enc.encode([text])[0]]
        if qv is None:
            return None
        return [sum(a * b for a, b in zip(qv, e["passages"][cid])) if cid in e["passages"] else 0.0
                for cid in self.ids]

    # ---- knowledge graph: claims, entities, contradictions, study families
    def _build_graph(self):
        self.ent = []                       # per claim: set of entity keys
        surfaces = {}
        for c in self.claims:
            keys = set()
            for e in c.get("entities") or []:
                k = entity_key(e)
                keys.add(k)
                surfaces[_norm_phrase(e)] = k
            self.ent.append(keys)
        for grp_i, grp in enumerate(ALIASES):
            key = f"alias:{grp_i}"
            if any(key in ks for ks in self.ent):
                for a in grp:
                    surfaces[_norm_phrase(a)] = key
        self.surfaces = surfaces
        ent_df = Counter(k for ks in self.ent for k in ks)
        self.ent_idf = {k: math.log((self.N + 1) / (n + 0.5)) for k, n in ent_df.items()}
        by_pmid = defaultdict(list)
        for i, c in enumerate(self.claims):
            by_pmid[source_key(c)].append(i)
        self.contradicts = [set() for _ in range(self.N)]
        for i, c in enumerate(self.claims):
            for cf in c.get("contradictory_findings") or []:
                for j in by_pmid.get(cf.get("pmid") or "", []):
                    if j != i:
                        self.contradicts[i].add(j)
                        self.contradicts[j].add(i)
        fam = defaultdict(list)
        for i, c in enumerate(self.claims):
            fam[c["study_family"]].append(i)
        self.family_members = [set(fam[c["study_family"]]) - {i} for i, c in enumerate(self.claims)]
        self.neighbors = []
        for i in range(self.N):
            nb = {}
            for j in range(self.N):
                if j == i:
                    continue
                inter = self.ent[i] & self.ent[j]
                w = sum(self.ent_idf[k] for k in inter) / (sum(self.ent_idf[k] for k in self.ent[i] | self.ent[j]) or 1)
                if j in self.contradicts[i]:
                    w += 0.5
                if j in self.family_members[i]:
                    w += 0.5
                if w > 0.05:
                    nb[j] = w
            self.neighbors.append(nb)

    def entity_overlap(self, query):
        linked = link_entities(query, self.surfaces)
        mass = sum(self.ent_idf.get(k, 0.0) for k in linked) or 0.0
        if not mass:
            return [0.0] * self.N, linked
        return [sum(self.ent_idf[k] for k in linked & self.ent[i]) / mass for i in range(self.N)], linked

    def propagate(self, base):
        """One step of smoothing over the claim graph: a claim inherits part of its neighbours' lexical score."""
        out = []
        for i in range(self.N):
            nb = self.neighbors[i]
            tot = sum(nb.values())
            out.append(sum(w * base[j] for j, w in nb.items()) / tot if tot else 0.0)
        return out

    # ---- adapter for the existing (vaccine knowledge base) re-ranker
    def legacy_corpus(self):
        """Present this library to helios_biology's feature code. Fields the old knowledge base had and this
        library does not (endpoint tag, polarity, topic) are derived with the old module's own cue lexicons."""
        if self._legacy is None:
            claims = []
            for c in self.claims:
                text = c["statement"] + " " + c["quote"]
                neg = hb._has(c["statement"], hb.NEG_CUES)
                claims.append({"id": c["id"], "statement": c["statement"],
                               "passage": {"quote": c["quote"]}, "exceptions": list(c.get("limitations") or []),
                               "topic": c["domain"], "endpoint_relevance": hb.question_endpoint(text) or "general",
                               "polarity": "negative" if neg else "positive"})
            self._legacy = hb.Corpus({"claims": claims})
        return self._legacy


def _minmax(xs):
    lo, hi = min(xs), max(xs)
    return [0.0] * len(xs) if hi - lo < 1e-12 else [(x - lo) / (hi - lo) for x in xs]


# ------------------------------------------------------------------------------------------------ methods

TL_FEATURES = ["bm25", "tfidf_cosine", "lsa_cosine", "entity_overlap", "graph_neighbours", "query_coverage"]


def tl_features(index, query, k):
    bm = index.bm25(query)
    ent, _ = index.entity_overlap(query)
    bmn = _minmax(bm)
    cov = [b / index.query_idf_mass(query) for b in bm]
    return [list(r) for r in zip(bmn, index.cosine(query), index.lsa_scores(query, k), ent,
                                 index.propagate(bmn), cov)]


# Paired comparisons reported for every split. Listed before the test questions were scored.
COMPARISONS = [("trained_library", "keyword"), ("trained_library", "semantic_neural"),
               ("trained_library", "kg_assisted"), ("trained_existing", "keyword"),
               ("semantic_neural", "keyword"), ("kg_assisted", "keyword"),
               ("kg_guarded", "kg_assisted"), ("kg_guarded", "trained_library"), ("kg_guarded", "keyword")]

# Consistency check used by the guarded graph method. Fixed rules written from domain knowledge; which of the
# rule variants is switched on is chosen on development questions only (see train()).
CANCER_GROUPS = OrderedDict([
    ("lung", ["lung", "nsclc", "non-small"]), ("melanoma", ["melanoma"]),
    ("colorectal", ["colorectal", "colon", "rectal", "crc"]), ("breast", ["breast"]),
    ("kidney", ["renal", "kidney", "rcc"]), ("bladder", ["bladder", "urothelial"]),
    ("liver", ["hepatocellular", "liver cancer", "hcc"]), ("brain", ["glioblastoma", "glioma", "gbm"]),
    ("ovarian", ["ovarian", "ovary"]), ("pancreatic", ["pancreatic", "pancreas"]), ("prostate", ["prostate"]),
    ("gastric", ["gastric", "stomach"]), ("head and neck", ["head and neck", "head-and-neck"]),
    ("bile duct", ["cholangiocarcinoma", "bile duct"]), ("leukaemia", ["leukemia", "leukaemia"]),
    ("lymphoma", ["lymphoma"]), ("myeloma", ["myeloma"]), ("sarcoma", ["sarcoma"]), ("cervical", ["cervical"]),
    ("endometrial", ["endometrial"]), ("oesophageal", ["esophageal", "oesophageal"]), ("thyroid", ["thyroid"]),
    ("mesothelioma", ["mesothelioma"]), ("neuroblastoma", ["neuroblastoma"]),
])
GENERIC_CANCER = ("pan-cancer", "pancancer", "solid tum", "not cancer-specific", "multiple cancer",
                  "multiple tum", "various", "across cancer", "cancer types", "tumour types", "tumor types")
GUARD_MODES = ["none", "markers", "cancer_type", "markers_and_cancer_type"]


def _cancer_groups(text):
    t = text.lower()
    return {g for g, words in CANCER_GROUPS.items() if any(re.search(r"\b" + re.escape(w), t) for w in words)}


def _markers(text):
    """Symbol-like tokens in a question: gene and marker names (letters with a digit, e.g. STK11, CD103, PD-1)
    and capitalised tool or criteria names of five letters or more (e.g. CIBERSORT, iRECIST)."""
    out = []
    for tok in re.findall(r"[A-Za-z0-9][A-Za-z0-9\-]*", text):
        t = tok.replace("-", "")
        if len(t) < 3 or not t[0].isalpha():
            continue
        caps = sum(ch.isupper() for ch in t)
        if (any(ch.isdigit() for ch in t) and caps >= 2) or (t.isalpha() and len(t) >= 5 and caps >= len(t) - 1):
            if t.upper() not in out:
                out.append(t.upper())
    return out


def consistency_problem(index, text, i, mode):
    """Why the best entry (position i) does not cover what the question names, or None. Never changes the ranking;
    it only lets the method decline to answer."""
    if mode in (None, "none"):
        return None
    c = index.claims[i]
    body = " ".join([index.texts[i], c.get("study_population", ""), c["source"].get("title", "")])
    if mode in ("markers", "markers_and_cancer_type"):
        flat = re.sub(r"[\s\-]", "", body.upper())
        spelled = body.lower()
        for m in _markers(text):
            if m in flat:
                continue
            group = next((g for g in ALIASES if m.lower() in [re.sub(r"[\s\-]", "", a) for a in g]), None)
            if group and any(a in spelled for a in group):
                continue
            return f"the question names {m}, which the closest entry does not mention"
    if mode in ("cancer_type", "markers_and_cancer_type"):
        asked = _cancer_groups(text)
        if asked:
            ctx = " ".join([c.get("cancer_type", ""), c["statement"], c["quote"], c.get("study_population", "")])
            have = _cancer_groups(ctx)
            generic = any(g in ctx.lower() for g in GENERIC_CANCER) or not have
            if not generic and not (asked & have):
                return (f"the question is about {' / '.join(sorted(asked))} cancer; the closest entry is about "
                        f"{' / '.join(sorted(have))}")
    return None


def scores_for(method, index, question, model, eligible=None):
    """-> (per-claim scores, confidence used for the answer/abstain decision) or (None, None) if unavailable."""
    def maximum(scores):
        if eligible is None:
            return max(scores)
        return max((scores[i] for i in eligible), default=0.0)

    text = question["question"]
    if method == "keyword":
        s = index.bm25(text)
        return s, maximum(s) / index.query_idf_mass(text)
    if method == "semantic_lsa":
        s = index.lsa_scores(text, model["lsa_k"])
        return s, maximum(s)
    if method == "semantic_neural":
        s = index.neural_scores(question.get("id"), text)
        return (s, maximum(s)) if s is not None else (None, None)
    if method == "trained_existing":
        corpus = index.legacy_corpus()
        s = hb.rank_scores("trained", corpus, text, model["existing_weights"])
        return s, maximum(s)
    if method in ("kg_assisted", "kg_guarded"):
        bmn = _minmax(index.bm25(text))
        ent, _ = index.entity_overlap(text)
        prop = index.propagate(bmn)
        lam, mu = model["kg"]["lambda"], model["kg"]["mu"]
        s = [b + lam * e + mu * p for b, e, p in zip(bmn, ent, prop)]
        cov = maximum(index.bm25(text)) / index.query_idf_mass(text)
        return s, cov + lam * maximum(ent)
    if method == "trained_library":
        rows = tl_features(index, text, model["lsa_k"])
        w = model["trained_library"]["weights"]
        s = [sum(a * b for a, b in zip(w, r)) for r in rows]
        return s, maximum(s)
    raise ValueError(method)


def answer(method, index, question, model, k=3):
    s, conf = scores_for(method, index, question, model)
    if s is None:
        return None
    order = sorted(range(index.N), key=lambda i: (-s[i], index.ids[i]))
    thr = model["thresholds"].get(method)
    abstain = thr is not None and conf < thr
    top = order[:k]
    guard = None
    if method == "kg_guarded" and top:
        guard = consistency_problem(index, question["question"], top[0], model["kg"].get("guard"))
        abstain = abstain or guard is not None
    both_sides = False
    if method in ("kg_assisted", "kg_guarded") and top:
        both_sides = bool(index.contradicts[top[0]])
    return {"ranked": [index.ids[i] for i in top], "confidence": conf, "abstain": abstain, "guard": guard,
            "linked_contradictions": [index.ids[j] for j in sorted(index.contradicts[top[0]])] if top else [],
            "uses_graph_links": both_sides}


# ------------------------------------------------------------------------------------------------ training

def _listwise_fit(examples, n_feat, l2=0.05, iters=400, lr=0.5):
    """Listwise softmax re-ranker, full-batch gradient ascent, zero init (deterministic). numpy."""
    import numpy as np
    w = np.zeros(n_feat)
    for _ in range(iters):
        g = np.zeros(n_feat)
        for X, gold in examples:
            z = X @ w
            p = np.exp(z - z.max())
            p /= p.sum()
            t = np.zeros(len(z))
            t[gold] = 1.0 / len(gold)
            g += X.T @ (t - p)
        w += lr * (g / max(1, len(examples)) - l2 * w)
    return [round(float(x), 6) for x in w]


def _best_threshold(confs_correct_if_answered, should_abstain):
    """Pick the abstention threshold that maximizes correct decisions on DEVELOPMENT questions."""
    cands = sorted({c for c, _ in confs_correct_if_answered})
    # Candidate thresholds sit midway between neighbouring observed confidences (rounded), so the stored value
    # does not depend on the last floating-point digits of any one score and reproduces across platforms.
    mids = [round((a + b) / 2, 9) for a, b in zip(cands, cands[1:])] + ([round(cands[-1] + 1e-6, 9)] if cands else [])
    best = (None, -1)
    for thr in [None] + mids:
        ok = 0
        for (conf, right), absn in zip(confs_correct_if_answered, should_abstain):
            abstained = thr is not None and conf < thr
            ok += (abstained and absn) or (not abstained and not absn and right)
        if ok > best[1]:
            best = (thr, ok)
    return best[0]


def train(lib=None, questions=None, embeddings=None, write=True):
    """Fit everything that is fitted, using development questions only. Returns the model record."""
    import numpy as np
    lib = lib or load_library()
    questions = questions or load_questions()
    held = split_families(lib)
    index = Index(lib, held, embeddings if embeddings is not None else load_embeddings())
    csplit = claim_split(lib, held)
    dev = [q for q in questions["questions"] if question_split(q, csplit) == "dev"]
    dev_ans = [q for q in dev if q.get("gold_claims")]
    existing = json.loads(hb.WEIGHTS_PATH.read_text())
    model = {"format": "qhl-evidence-library-model/1", "library_version": lib["version"], "seed": SEED,
             "fitted_on": {"split": "dev", "n_questions": len(dev), "n_answerable": len(dev_ans),
                           "question_ids": [q["id"] for q in dev]},
             "held_out_families": sorted(held),
             "existing_weights": existing["weights"],
             "existing_weights_source": "experiments/vaccine-kb-1/ranker-weights.json (unchanged)",
             "thresholds": {}}

    def hit1(scores, q):
        top = max(range(index.N), key=lambda i: (scores[i], -i))
        return index.ids[top] in q["gold_claims"]

    # latent dimension: best development hit@1
    best = (-1, None)
    for k in (24, 48, 96):
        acc = sum(hit1(index.lsa_scores(q["question"], k), q) for q in dev_ans)
        if acc > best[0]:
            best = (acc, k)
    model["lsa_k"] = best[1]
    # graph weights: grid on development hit@1
    best = (-1, None)
    for lam in (0.0, 0.25, 0.5, 1.0):
        for mu in (0.0, 0.15, 0.3):
            model["kg"] = {"lambda": lam, "mu": mu}
            acc = sum(hit1(scores_for("kg_assisted", index, q, model)[0], q) for q in dev_ans)
            if acc > best[0]:
                best = (acc, (lam, mu))
    model["kg"] = {"lambda": best[1][0], "mu": best[1][1]}
    # re-ranker trained on this library's development questions
    ex = []
    for q in dev_ans:
        X = np.array(tl_features(index, q["question"], model["lsa_k"]))
        ex.append((X, [index.pos[g] for g in q["gold_claims"] if g in index.pos]))
    model["trained_library"] = {"features": TL_FEATURES, "weights": _listwise_fit(ex, len(TL_FEATURES)),
                                "l2": 0.05, "iters": 400, "lr": 0.5}
    # consistency check for the guarded graph method: variant and threshold chosen together on development
    # questions (most correct decisions; ties go to the simpler variant listed first)
    best = (-1, None, None)
    for mode in GUARD_MODES:
        rows, absn, guarded = [], [], []
        for q in dev:
            s, conf = scores_for("kg_guarded", index, q, model)
            top = max(range(index.N), key=lambda i: (s[i], -i))
            guarded.append(consistency_problem(index, q["question"], top, mode) is not None)
            rows.append((conf, bool(q.get("gold_claims")) and hit1(s, q)))
            absn.append(not q.get("gold_claims"))
        free = [(r, a) for r, a, g in zip(rows, absn, guarded) if not g]
        thr = _best_threshold([r for r, _ in free], [a for _, a in free])
        ok = sum(a for a, g in zip(absn, guarded) if g)
        ok += sum((thr is not None and c < thr and a) or (not (thr is not None and c < thr) and not a and right)
                  for (c, right), a in free)
        if ok > best[0]:
            best = (ok, mode, thr)
    model["kg"]["guard"] = best[1]
    model["kg"]["guard_development_correct"] = best[0]
    # abstention thresholds, per method, on development questions
    for method in METHODS:
        if method == "kg_guarded":
            model["thresholds"][method] = best[2]
            continue
        rows, absn = [], []
        for q in dev:
            s, conf = scores_for(method, index, q, model)
            if s is None:
                rows = None
                break
            rows.append((conf, bool(q.get("gold_claims")) and hit1(s, q)))
            absn.append(not q.get("gold_claims"))
        if rows is not None:
            model["thresholds"][method] = _best_threshold(rows, absn)
    model["sha256"] = hashlib.sha256(json.dumps(model, sort_keys=True).encode()).hexdigest()
    if write:
        MODEL_PATH.write_text(json.dumps(model, indent=1) + "\n")
    return model


def load_model():
    return json.loads(MODEL_PATH.read_text())


def load_embeddings():
    return json.loads(EMBED_PATH.read_text()) if EMBED_PATH.exists() else None


# ---------------------------------------------------------------------------------------------- benchmark

def _wilson(k, n, z=1.96):
    if not n:
        return [None, None]
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [round(max(0.0, c - h), 3), round(min(1.0, c + h), 3)]


def _mcnemar_exact(b, c):
    """Two-sided exact McNemar p-value from the discordant counts."""
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    p = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n
    return round(min(1.0, 2 * p), 4)


def score_method(method, index, qs, model):
    """Per-question outcomes for one method. Definitions (all automated; no expert judgement):

    correct                 answerable question: not abstained AND the top claim is an acceptable claim;
                            no-answer question: abstained.
    citation_correct        an answer was given and the cited publication is one of the acceptable publications.
    unsupported_conclusion  an answer was given that the acceptable evidence does not back: either the library has
                            no answer and Helios answered anyway, or the top claim is not an acceptable claim.
    """
    out = []
    by_id = {c["id"]: c for c in index.claims}
    for q in qs:
        a = answer(method, index, q, model)
        if a is None:
            return None
        gold = set(q.get("gold_claims") or [])
        gold_src = {source_key(by_id[g]) for g in gold if g in by_id}
        answerable = bool(gold)
        top = a["ranked"][0]
        hit1 = top in gold
        answered = not a["abstain"]
        other_side = set(a["ranked"][:3]) | (set(a["linked_contradictions"])
                                             if method in ("kg_assisted", "kg_guarded") else set())
        out.append({
            "id": q["id"], "category": q["category"], "answerable": answerable, "answered": answered,
            "top": top, "hit1": hit1, "hit3": bool(gold & set(a["ranked"][:3])),
            "correct": (answered and hit1) if answerable else (not answered),
            "citation_correct": answered and source_key(by_id[top]) in gold_src,
            "unsupported_conclusion": answered and not hit1,
            "answered_without_evidence": answered and not answerable,
            # the top claim was never shown to a judge for this question (it is then scored as not acceptable)
            "top_never_judged": ("judged_claims" in q) and top not in set(q["judged_claims"]),
            "both_sides_shown": (len(gold & other_side) >= 2) if q["category"] == "contradictory_measurements" and len(gold) >= 2 else None,
        })
    return out


def summarize(rows):
    n = len(rows)
    ans = [r for r in rows if r["answerable"]]
    noans = [r for r in rows if not r["answerable"]]
    given = [r for r in rows if r["answered"]]
    abst = [r for r in rows if not r["answered"]]
    k = sum(r["correct"] for r in rows)
    both = [r["both_sides_shown"] for r in rows if r["both_sides_shown"] is not None]

    def rate(a, b):
        return round(a / b, 3) if b else None
    return OrderedDict([
        ("n_questions", n), ("n_answerable", len(ans)), ("n_library_has_no_answer", len(noans)),
        ("correct", k), ("correct_rate", rate(k, n)), ("correct_rate_ci95", _wilson(k, n)),
        ("retrieval_hit_at_1", rate(sum(r["hit1"] for r in ans), len(ans))),
        ("retrieval_hit_at_3", rate(sum(r["hit3"] for r in ans), len(ans))),
        ("answers_given", len(given)),
        ("citation_accuracy", rate(sum(r["citation_correct"] for r in given), len(given))),
        ("unsupported_conclusions", sum(r["unsupported_conclusion"] for r in rows)),
        ("unsupported_conclusion_rate", rate(sum(r["unsupported_conclusion"] for r in rows), n)),
        ("answered_when_library_has_no_answer", sum(r["answered_without_evidence"] for r in rows)),
        ("abstentions", len(abst)),
        ("abstention_precision", rate(sum(not r["answerable"] for r in abst), len(abst))),
        ("abstention_recall", rate(sum(not r["answered"] for r in noans), len(noans))),
        ("contradiction_questions_with_both_sides_shown", f"{sum(both)}/{len(both)}" if both else None),
        ("answers_whose_top_claim_was_never_judged", sum(bool(r.get("top_never_judged")) and r["answered"]
                                                         for r in rows)),
    ])


def run_benchmark(split="dev", lib=None, questions=None, model=None, embeddings=None):
    lib = lib or load_library()
    questions = questions or load_questions()
    model = model or load_model()
    held = set(model["held_out_families"])
    if held != split_families(lib):
        raise RuntimeError("the frozen model's reserved families do not match the library's split")
    index = Index(lib, held, embeddings if embeddings is not None else load_embeddings())
    csplit = claim_split(lib, held)
    qs = [q for q in questions["questions"] if question_split(q, csplit) == split]
    out = OrderedDict([("split", split), ("n_questions", len(qs)),
                       ("by_category_n", dict(Counter(q["category"] for q in qs))), ("methods", OrderedDict())])
    per = {}
    for method, label in METHODS.items():
        rows = score_method(method, index, qs, model)
        if rows is None:
            out["methods"][method] = {"label": label, "available": False,
                                      "reason": "cached sentence-encoder vectors not present"}
            continue
        per[method] = rows
        s = summarize(rows)
        s["label"] = label
        s["abstention_threshold"] = model["thresholds"].get(method)
        s["by_category"] = OrderedDict(
            (cat, {"n": len(rs), "correct": sum(r["correct"] for r in rs)})
            for cat in CATEGORIES for rs in [[r for r in rows if r["category"] == cat]] if rs)
        out["methods"][method] = s
    base = per.get("keyword")
    for method, rows in per.items():
        if method == "keyword" or base is None:
            continue
        b = sum(1 for x, y in zip(rows, base) if x["correct"] and not y["correct"])
        c = sum(1 for x, y in zip(rows, base) if y["correct"] and not x["correct"])
        out["methods"][method]["versus_keyword"] = {"better_on": b, "worse_on": c,
                                                    "mcnemar_exact_p": _mcnemar_exact(b, c)}
    out["comparisons"] = []
    for a, b in COMPARISONS:
        if a in per and b in per:
            x = sum(1 for r, t in zip(per[a], per[b]) if r["correct"] and not t["correct"])
            y = sum(1 for r, t in zip(per[a], per[b]) if t["correct"] and not r["correct"])
            out["comparisons"].append(OrderedDict([
                ("method", a), ("compared_with", b), ("method_right_other_wrong", x),
                ("other_right_method_wrong", y), ("mcnemar_exact_p", _mcnemar_exact(x, y))]))
    out["per_question"] = {m: [{k: r[k] for k in ("id", "category", "answerable", "answered", "top", "correct")}
                               for r in rows] for m, rows in per.items()}
    return out


def benchmark_all(write=True):
    lib, questions, model = load_library(), load_questions(), load_model()
    res = OrderedDict([("format", "qhl-evidence-library-benchmark/1"), ("library_version", lib["version"]),
                       ("model_sha256", model["sha256"]),
                       ("note", "dev = questions used to fit thresholds/weights; test = questions about study "
                                "families reserved for evaluation, plus half of the no-answer questions."),
                       ("dev", run_benchmark("dev", lib, questions, model)),
                       ("test", run_benchmark("test", lib, questions, model))])
    if FIRST_RUN_PATH.exists():
        res["earlier_run"] = json.loads(FIRST_RUN_PATH.read_text())
    if write:
        BENCHMARK_PATH.write_text(json.dumps(res, indent=1) + "\n")
    return res


# -------------------------------------------------------------------------------------- product: search

PRODUCT_METHOD_ORDER = ["kg_guarded", "trained_library", "kg_assisted", "keyword"]


def product_method(model, benchmark=None):
    """The method the workspace uses: the best on DEVELOPMENT questions among those that work on free text."""
    if benchmark:
        best = max(PRODUCT_METHOD_ORDER, key=lambda m: (benchmark["dev"]["methods"][m]["correct_rate"] or 0,
                                                        -PRODUCT_METHOD_ORDER.index(m)))
        return best
    return "keyword"


_STATE = {}


def _state():
    if not _STATE:
        lib = load_library()
        model = load_model() if MODEL_PATH.exists() else None
        bench = json.loads(BENCHMARK_PATH.read_text()) if BENCHMARK_PATH.exists() else None
        held = set(model["held_out_families"]) if model else None
        _STATE.update(lib=lib, model=model, bench=bench, index=Index(lib, held, None))
    return _STATE


STATEMENT_CHECK_TEXT = {
    "supported_by_quotation": "The plain-language statement is supported by the quotation shown.",
    "supported_by_abstract_beyond_quotation": "The plain-language statement is supported by the abstract; part of "
                                              "it rests on sentences outside the quotation shown.",
    "revised": "The plain-language statement was reworded after an automated reading found the draft said more "
               "than the abstract.",
}


def _statement_check_text(c):
    """One sentence on the automated wording check (not expert review); None for database entries."""
    sc = c.get("statement_check") or {}
    return STATEMENT_CHECK_TEXT.get(sc.get("result")) if sc.get("checked") else None


def _claim_card(c, index):
    i = index.pos[c["id"]]
    return OrderedDict([
        ("id", c["id"]), ("domain", c["domain"]), ("statement", c["statement"]), ("quote", c["quote"]),
        ("citation", c["source"]["citation"]), ("title", c["source"]["title"]),
        ("pmid", c["source"].get("pmid")), ("doi", c["source"].get("doi")), ("url", doi_url(c)),
        ("database", c["source"]["database"]),
        ("publication_date", c["publication_date"]), ("publication_type", c["publication_type"]),
        ("is_primary_research", c["is_primary_research"]),
        ("study_population", c["study_population"]), ("cancer_type", c["cancer_type"]),
        ("measurement_type", c["measurement_type"]),
        ("evidence_strength", c["evidence_strength"]), ("strength_rationale", c.get("strength_rationale", "")),
        ("limitations", c["limitations"]),
        ("contradictory_findings", c["contradictory_findings"]),
        ("contradicting_claims_in_library", [index.ids[j] for j in sorted(index.contradicts[i])]),
        ("study_family", c["study_family"]),
        ("other_claims_from_same_patients", [index.ids[j] for j in sorted(index.family_members[i])]),
        ("verification", c["verification"]["method"]),
        ("statement_check", _statement_check_text(c)),
    ])


_OMITTED_QUOTE_TERMS = object()


def _normalized_quote_terms(terms):
    if terms is _OMITTED_QUOTE_TERMS:
        return []
    if not isinstance(terms, list) or len(terms) > 2:
        raise ValueError("quote_terms must be a list of at most two phrases.")
    for term in terms:
        if not isinstance(term, str) or not term.strip() or len(term) > 150:
            raise ValueError("Each quote_terms phrase must be a nonblank string of at most 150 characters.")
    return [" ".join(term.split()) for term in terms]


def _matches_quotation(quote, patterns):
    text = " ".join(quote.split())
    return all(pattern.search(text) for pattern in patterns)


def search(query, k=5, domain=None, primary_only=False, quote_terms=_OMITTED_QUOTE_TERMS):
    """Answer a free-text question from the library, or say plainly that the library has no answer."""
    terms = _normalized_quote_terms(quote_terms)
    st = _state()
    lib, index, model = st["lib"], st["index"], st["model"]
    query = " ".join(str(query or "").split())
    base = OrderedDict([("query", query), ("quote_terms", terms), ("library_version", lib["version"]),
                        ("research_use_only", "Research use only. This shows what published sources report; it "
                                              "is not a treatment recommendation and not a prediction about a "
                                              "patient.")])
    if len(hb.tokenize(query)) < 2:
        base.update(abstained=True, reason="Ask a full question (at least two meaningful words).", results=[])
        return base
    method = product_method(model, st["bench"]) if model else "keyword"
    q = {"id": None, "question": query}
    eligible = None
    if domain or primary_only or terms:
        patterns = [re.compile(r"(?<!\w)" + re.escape(term) + r"(?!\w)", re.IGNORECASE) for term in terms]
        eligible = {i for i, c in enumerate(index.claims) if (not domain or c["domain"] == domain)
                    and (not primary_only or c["is_primary_research"])
                    and (not patterns or _matches_quotation(c["quote"], patterns))}
    if model:
        s, conf = scores_for(method, index, q, model, eligible)
        thr = model["thresholds"].get(method)
    else:
        s, conf, thr = index.bm25(query), None, None
    order = sorted(range(index.N), key=lambda i: (-s[i], index.ids[i]))
    keep = [i for i in order if s[i] > 0 and (eligible is None or i in eligible)][:max(0, k)]
    abstained = (thr is not None and conf is not None and conf < thr) or not keep
    # Out-of-scope floor (workspace only): if too little of the question's wording appears in any entry, decline,
    # whatever the method in use. The floor is the keyword method's development-fitted threshold.
    floor = (model or {}).get("thresholds", {}).get("keyword")
    out_of_scope = bool(model) and floor is not None and scores_for("keyword", index, q, model, eligible)[1] < floor
    abstained = abstained or out_of_scope
    guard = None
    if model and method == "kg_guarded" and keep:
        guard = consistency_problem(index, query, keep[0], model["kg"].get("guard"))
        abstained = abstained or guard is not None
    reason = None
    if eligible is not None and not keep and k > 0:
        reason = "No matching sources satisfy the selected filters."
    elif keep and eligible is not None and order[0] != keep[0]:
        # The decision rule was fitted for the top source. Lower-ranked alternatives are context only.
        reason = "The highest-ranked source is outside the selected filters. The remaining sources are for reference only."
    elif abstained:
        reason = ("The library has no claim that answers this confidently"
                  + (f": {guard}" if guard else "") + ". Nothing is inferred. The closest "
                  "entries are listed for reference only.")
    cards, seen_family = [], {}
    for i in keep:
        card = _claim_card(index.claims[i], index)
        fam = card["study_family"]
        card["same_patients_as_result"] = seen_family.get(fam)
        seen_family.setdefault(fam, card["id"])
        cards.append(card)
    base.update(
        method=method, method_label=METHODS[method], abstained=reason is not None, reason=reason,
        results=cards, independent_study_families=len(seen_family),
        note_on_independence="Results that come from the same patients are marked; they are not independent "
                             "confirmation of each other.")
    return base


def overview():
    st = _state()
    lib = st["lib"]
    out = OrderedDict([("format", "qhl-evidence-library-overview/1"), ("version", lib["version"]),
                       ("built", lib["built"]), ("about", lib["about"]), ("sources", lib["sources"]),
                       ("not_reachable", lib["sources_not_reachable_from_the_build_environment"]),
                       ("verification_rule", lib["verification_rule"]), ("counts", lib["counts"]),
                       ("domains", [{"id": d, "label": d.replace("_", " "), "n": lib["counts"]["by_domain"][d]}
                                    for d in lib["domains"]])])
    if st["bench"] and st["model"]:
        method = product_method(st["model"], st["bench"])
        t, d = st["bench"]["test"]["methods"], st["bench"]["dev"]["methods"]
        use, kw = t[method], t["keyword"]
        n = st["bench"]["test"]["n_questions"]
        n_ans, n_no = use["n_answerable"], use["n_library_has_no_answer"]
        first = round(use["retrieval_hit_at_1"] * n_ans)
        declined = n_no - use["answered_when_library_has_no_answer"]

        def verdict(m):
            x = t[m]["correct"]
            return (f"{x} of {n}, " + ("more than" if x > kw["correct"] else "fewer than" if x < kw["correct"]
                                        else "the same as") + f" keyword search ({kw['correct']} of {n})")
        pvals = {c["method"]: c["mcnemar_exact_p"] for c in st["bench"]["test"].get("comparisons", [])
                 if c["compared_with"] == "keyword" and c["method"] in ("trained_library", "trained_existing")}
        helped = (t["trained_library"]["correct"] > kw["correct"] and pvals.get("trained_library", 1) < 0.05)
        findings = [
            f"When the library holds the answer, the method in use put an acceptable entry first for {first} of "
            f"{n_ans} held-out questions.",
            f"When the library holds no answer, it declined for {declined} of {n_no} held-out questions and "
            f"showed an entry anyway for the other {n_no - declined}. Read every result against its stated "
            f"cancer type, specimen and measurement.",
            ("Training improved results on held-out studies" if helped else
             "Training did not show a benefit on held-out studies")
            + f": the re-ranker trained on this library's questions scored {verdict('trained_library')}; the "
              f"existing trained re-ranker scored {verdict('trained_existing')}. "
            + ("Neither difference from keyword search is statistically distinguishable at this sample size."
               if all(p >= 0.05 for p in pvals.values()) else
               "Exact paired p-values against keyword search: "
               + ", ".join(f"{METHODS[m].split(' (')[0]} {p}" for m, p in pvals.items()) + "."),
            f"The method in use was chosen and tuned on development questions, where it scored "
            f"{d[method]['correct']} of {d[method]['n_questions']}; on held-out questions it scored "
            f"{use['correct']} of {n}. The held-out figure is the one to rely on.",
        ]
        if st["bench"].get("earlier_run"):
            findings.append("The held-out questions were scored twice: a leak test found a flaw in one method "
                            "after the first scoring; it was fixed and everything refitted before the second. "
                            "Both runs are in the benchmark file.")
        out["evaluation"] = OrderedDict([
            ("method_in_use", METHODS[method]),
            ("test_questions", n), ("test_questions_library_can_answer", n_ans),
            ("test_questions_library_cannot_answer", n_no),
            ("held_out_families", len(st["model"]["held_out_families"])),
            ("findings", findings),
            ("table", [OrderedDict([("method", t[m]["label"]), ("in_use", m == method),
                                    ("correct", t[m].get("correct")), ("n", t[m].get("n_questions")),
                                    ("correct_rate", t[m].get("correct_rate")),
                                    ("correct_rate_ci95", t[m].get("correct_rate_ci95")),
                                    ("right_entry_first_when_answer_exists", t[m].get("retrieval_hit_at_1")),
                                    ("citation_accuracy", t[m].get("citation_accuracy")),
                                    ("unsupported_conclusion_rate", t[m].get("unsupported_conclusion_rate")),
                                    ("abstention_recall", t[m].get("abstention_recall")),
                                    ("development_correct_rate", d[m].get("correct_rate"))])
                       for m in METHODS if t.get(m, {}).get("available", True) and "correct_rate" in t.get(m, {})]),
            ("caveat", "Automated scoring on questions about study families held out from all fitting. This "
                       "measures finding and citing the right published claim, and declining when there is "
                       "none. Questions, answer key and scoring are automated; it is not expert review and it "
                       "is not evidence of predictive value for any patient."),
        ])
    replay_path = EXP / "served-published-test.json"
    if replay_path.exists() and st["bench"] and st["model"]:
        replay = json.loads(replay_path.read_text(encoding="utf-8"))
        if (replay["model_sha256"] == st["model"]["sha256"]
                and replay["library_version"] == lib["version"] and replay["served_method"] == method):
            out["served_test_replay"] = replay
    if AUDIT_PATH.exists():
        a = json.loads(AUDIT_PATH.read_text())
        out["prospective_benchmark_audit"] = OrderedDict([
            ("headline", a["verdict"]["headline"]), ("n_sources_audited", len(a["sources"])),
            ("what_is_missing", a["verdict"]["exactly_what_is_missing"])])
    return out


# -------------------------------------------------------------------------------------- expert review sheet

def review_sheet(write=True):
    """An UNFILLED sheet for a scientist. Automated scores are deliberately not copied into it."""
    lib, questions = load_library(), load_questions()
    held = split_families(lib)
    csplit = claim_split(lib, held)
    by_id = {c["id"]: c for c in lib["claims"]}
    items = []
    for q in questions["questions"]:
        if question_split(q, csplit) != "test":
            continue
        items.append(OrderedDict([
            ("question_id", q["id"]), ("category", q["category"]), ("question", q["question"]),
            ("answer_key_claims", [{"id": g, "statement": by_id[g]["statement"],
                                    "citation": by_id[g]["source"]["citation"]} for g in q.get("gold_claims") or []]),
            ("reviewer_is_the_answer_key_scientifically_right", None),
            ("reviewer_is_the_statement_faithful_to_the_source", None),
            ("reviewer_would_the_shown_limitations_prevent_overinterpretation", None),
            ("reviewer_comment", None)]))
    sheet = OrderedDict([("format", "qhl-evidence-library-review-sheet/1"), ("status", "UNFILLED"),
                         ("for", "A domain scientist. Kept separate from the automated benchmark: no automated "
                                 "score appears here and nothing here feeds the automated benchmark."),
                         ("reviewer", None), ("date", None), ("items", items)])
    if write:
        REVIEW_PATH.write_text(json.dumps(sheet, indent=1, ensure_ascii=False) + "\n")
    return sheet


# ------------------------------------------------------------------------------------------------------ CLI

# ---------------------------------------------------------------------- a post-hoc hypothesis, kept as one

POSTHOC_PATH = EXP / "posthoc-combined-abstention.json"


def posthoc_combined_abstention(write=True):
    """Recompute, from the SAVED per-question records only, a rule that was found after the held-out results
    had been inspected: keep kg_guarded's ranking, but decline whenever kg_guarded OR semantic_neural declines.

    It is recorded as a hypothesis. It was chosen by looking at the held-out questions, so its held-out number
    is not a test of it, and it is not the method in use. It is tested, once, on new questions in
    experiments/evidence-library-2.
    """
    bench = json.loads(BENCHMARK_PATH.read_text())
    out = {"format": "qhl-evidence-library-posthoc/1", "status": "post-hoc hypothesis; not promoted",
           "rule": "Use the kg_guarded ranking. Decline when kg_guarded declines or when semantic_neural declines.",
           "why_it_is_not_evidence": (
               "The rule was proposed after the held-out results of evidence library 1 had been read. A rule picked "
               "by looking at a test set will look good on that test set whether or not it is better. The numbers "
               "below reproduce the observation exactly; they do not validate it."),
           "how_it_is_tested": "Registered as a hypothesis for the fresh evaluation in experiments/evidence-library-2, "
                               "scored once on questions written after this record.",
           "source_records": "experiments/evidence-library-1/benchmark.json (per_question)",
           "model_sha256": bench["model_sha256"], "splits": {}}
    for split in ("dev", "test"):
        pq = bench[split]["per_question"]
        kg = {r["id"]: r for r in pq["kg_guarded"]}
        nn = {r["id"]: r for r in pq["semantic_neural"]}
        rows, gained, lost = [], [], []
        for qid, r in kg.items():
            answered = bool(r["answered"] and nn[qid]["answered"])
            correct = bool(answered and r["correct"]) if r["answerable"] else (not answered)
            rows.append({"id": qid, "category": r["category"], "answerable": r["answerable"],
                         "answered": answered, "top": r["top"] if answered else None, "correct": correct})
            if correct and not r["correct"]:
                gained.append(qid)
            if r["correct"] and not correct:
                lost.append(qid)
        n = len(rows)
        base = sum(bool(r["correct"]) for r in kg.values())
        comb = sum(r["correct"] for r in rows)
        ans = [r for r in rows if r["answerable"]]
        noans = [r for r in rows if not r["answerable"]]
        out["splits"][split] = {
            "n_questions": n, "kg_guarded_correct": base, "combined_correct": comb,
            "questions_gained": sorted(gained), "questions_lost": sorted(lost),
            "mcnemar_exact_p": _mcnemar_exact(len(gained), len(lost)),
            "combined_correct_ci95": _wilson(comb, n),
            "declined_when_no_answer": [sum(not r["answered"] for r in noans), len(noans)],
            "declined_when_an_answer_exists": [sum(not r["answered"] for r in ans), len(ans)],
            "unsupported_conclusions": sum(r["answered"] and not r["correct"] for r in rows),
            "by_category": {c: [sum(r["correct"] for r in rows if r["category"] == c),
                                sum(1 for r in rows if r["category"] == c)]
                            for c in sorted({r["category"] for r in rows})},
            "per_question": rows}
    if write:
        POSTHOC_PATH.write_text(json.dumps(out, indent=1) + "\n")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("library")
    s = sub.add_parser("search")
    s.add_argument("query")
    s.add_argument("--k", type=int, default=3)
    s.add_argument("--domain")
    s.add_argument("--primary-only", action="store_true")
    s.add_argument("--json", action="store_true")
    sub.add_parser("split")
    sub.add_parser("train")
    b = sub.add_parser("benchmark")
    b.add_argument("--split", choices=["dev", "test", "all"], default="dev")
    sub.add_parser("review-sheet")
    sub.add_parser("posthoc")
    a = ap.parse_args(argv)

    if a.cmd == "posthoc":
        r = posthoc_combined_abstention()
        print(r["status"])
        for sp, v in r["splits"].items():
            print(f"  {sp}: kg_guarded {v['kg_guarded_correct']}/{v['n_questions']} -> combined "
                  f"{v['combined_correct']}/{v['n_questions']} (gained {len(v['questions_gained'])}, "
                  f"lost {len(v['questions_lost'])}, exact p={v['mcnemar_exact_p']:.4f})")
        return 0

    if a.cmd == "library":
        lib = load_library()
        problems = validate_library(lib)
        print(f"Evidence library {lib['version']} (built {lib['built']})")
        for k, v in lib["counts"].items():
            print(f"  {k}: {v}")
        print("  problems:", problems or "none")
        return 1 if problems else 0
    if a.cmd == "search":
        r = search(a.query, k=a.k, domain=a.domain, primary_only=a.primary_only)
        if a.json:
            print(json.dumps(r, indent=1, ensure_ascii=False))
            return 0
        print(f"Q: {r['query']}")
        if r["abstained"]:
            print("  " + (r.get("reason") or ""))
        for c in r["results"]:
            kind = "primary research" if c["is_primary_research"] else c["publication_type"].replace("_", " ")
            print(f"- [{c['evidence_strength']}; {kind}] {c['statement']}")
            print(f"    source: {c['citation']}  {c['url'] or ''}")
            if c["limitations"]:
                print(f"    limitation: {c['limitations'][0]}")
            if c["same_patients_as_result"]:
                print(f"    (same patients as result {c['same_patients_as_result']}: not independent)")
        return 0
    if a.cmd == "split":
        lib = load_library()
        held = split_families(lib)
        cs = claim_split(lib, held)
        print(json.dumps({"reserved_families": sorted(held), "n_reserved_families": len(held),
                          "n_families": len(lib["study_families"]),
                          "claims": dict(Counter(cs.values()))}, indent=1))
        return 0
    if a.cmd == "train":
        m = train()
        print(json.dumps({k: m[k] for k in ("lsa_k", "kg", "trained_library", "thresholds", "sha256")}, indent=1))
        return 0
    if a.cmd == "benchmark":
        if a.split == "all":
            res = benchmark_all()
            for sp in ("dev", "test"):
                print(sp, {m: v.get("correct_rate") for m, v in res[sp]["methods"].items()})
        else:
            res = run_benchmark(a.split)
            res.pop("per_question")
            print(json.dumps(res, indent=1))
        return 0
    if a.cmd == "review-sheet":
        print(len(review_sheet()["items"]), "items written, unfilled")
        return 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
