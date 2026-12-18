#!/usr/bin/env python3
"""helios_evidence2: evidence library 2 - context-aware evidence decisions and the fresh benchmark.

    python src/helios_evidence2.py pools dev|test      # write blinded judging inputs (git-ignored build dir)
    python src/helios_evidence2.py ingest dev|test     # read judgments into questions.json (answer keys)
    python src/helios_evidence2.py train               # fit everything on development questions only
    python src/helios_evidence2.py cv                  # family-grouped cross-validation on development questions
    python src/helios_evidence2.py score               # score the frozen methods once on the reserved test set
    python src/helios_evidence2.py ask "question" ["proposed conclusion"]

Seven ways of deciding what the library says about a question are compared:

  keyword           BM25 over the library passages; declines below a development-fitted confidence
  graph             library-1's guarded knowledge-graph method (entities, contradictions, study families,
                    consistency check), refitted on development questions
  neural            the released sentence encoder (all-MiniLM-L6-v2, NumPy runtime), cosine similarity
  graph_neural      graph ranking; declines whenever graph OR neural declines (the post-hoc rule from library 1)
  relevance         a logistic relevance classifier over the scores above, trained on judged development pairs
  context           the relevance classifier plus biological-context agreement features (species, system,
                    specimen, cell source, measurement, cancer type, tumour site, design, observation level)
  ensemble          context relevance + a trained stance classifier; returns supported / contradicted /
                    insufficient and declines when applicable evidence disagrees

Every method gives an evidence decision (cite an entry, or decline). Verdicts for methods 1-6 come from the same
stance classifier applied to the entry they cite, so the comparison isolates what each component adds.

Research use only. These are retrieval and interpretation benchmarks on published literature; they are not
patient-level predictions and say nothing about treatment.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helios_biology as hb           # noqa: E402
import helios_context as hc           # noqa: E402
import helios_evidence as he          # noqa: E402
import helios_evidence2_integrity as hi  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "evidence-library-2"
LIBRARY_PATH = EXP / "library.json"
EMBED_PATH = EXP / "embeddings.npz"
QUESTIONS_PATH = EXP / "questions.json"
QVEC_PATH = EXP / "question-vectors.npz"
MODEL_PATH = EXP / "model.json"
CV_PATH = EXP / "development-cv.json"
PREREG_PATH = EXP / "preregistration.json"
BENCH_PATH = EXP / "benchmark.json"
REVIEW_PATH = EXP / "expert-review-sheet.json"
BUILD = ROOT / ".data-cache" / "evlib2"
V1_QUESTIONS = ROOT / "experiments" / "evidence-library-1" / "questions.json"

SEED = "helios-evidence-2"
POOL = 30                 # candidates each method looks at
JUDGE_TOP = 3             # top entries of every method that go to the blinded judge
VERDICTS = ("supported", "contradicted", "insufficient")
METHODS = ["keyword", "graph", "neural", "graph_neural", "relevance", "context", "ensemble"]
METHOD_LABELS = {
    "keyword": "Keyword search (BM25)",
    "graph": "Knowledge graph with consistency check (library 1's product method)",
    "neural": "Neural sentence encoder",
    "graph_neural": "Graph ranking, declines if graph or neural declines (post-hoc rule)",
    "relevance": "Trained evidence-relevance classifier",
    "context": "Context-aware evidence classifier",
    "ensemble": "Context-aware ensemble with supported / contradicted / insufficient verdicts",
}


def _np():
    import numpy as np
    return np


def sha(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()


def load_library(path=LIBRARY_PATH):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def passage_text(c):
    return he.passage_text(c)


# --------------------------------------------------------------------------------------------- the index

class Index:
    """Lexical, entity-graph and neural views of the library, vectorised with NumPy."""

    def __init__(self, lib, vectors=None):
        np = _np()
        self.lib = lib
        self.claims = lib["claims"]
        self.ids = [c["id"] for c in self.claims]
        self.pos = {cid: i for i, cid in enumerate(self.ids)}
        self.N = len(self.claims)
        self.texts = [passage_text(c) for c in self.claims]
        toks = [hb.tokenize(t) for t in self.texts]
        self.toks = toks
        df = Counter()
        for t in toks:
            df.update(set(t))
        self.idf = {t: math.log((self.N - n + 0.5) / (n + 0.5) + 1.0) for t, n in df.items()}
        self.max_idf = max(self.idf.values()) if self.idf else 1.0
        self.dl = np.array([len(t) for t in toks], dtype=float)
        self.avgdl = float(self.dl.mean()) if self.N else 1.0
        self.inv = defaultdict(list)
        for i, t in enumerate(toks):
            for term, f in Counter(t).items():
                self.inv[term].append((i, f))
        cos_idf = {t: math.log((self.N + 1) / (n + 1)) + 1.0 for t, n in df.items()}
        self.cos_idf = cos_idf
        self.cinv = defaultdict(list)
        for i, t in enumerate(toks):
            v = {term: (1 + math.log(f)) * cos_idf[term] for term, f in Counter(t).items()}
            n = math.sqrt(sum(x * x for x in v.values())) or 1.0
            for term, x in v.items():
                self.cinv[term].append((i, x / n))
        self._graph()
        self.V = None
        if vectors is not None:
            ids, mat = vectors
            row = {cid: j for j, cid in enumerate(ids)}
            self.V = np.zeros((self.N, mat.shape[1]), dtype=np.float32)
            for i, cid in enumerate(self.ids):
                if cid in row:
                    self.V[i] = mat[row[cid]]
        self.body = [" ".join([self.texts[i], c.get("study_population", ""), c["source"].get("title", "")])
                     for i, c in enumerate(self.claims)]
        self.claim_cancers = [he._cancer_groups(" ".join([c.get("cancer_type", ""), c["statement"], c["quote"],
                                                          c.get("study_population", "")])) for c in self.claims]
        self.claim_generic = [any(g in " ".join([c.get("cancer_type", ""), c["statement"], c["quote"],
                                                 c.get("study_population", "")]).lower() for g in he.GENERIC_CANCER)
                              or not self.claim_cancers[i] for i, c in enumerate(self.claims)]
        self.flat_body = [re.sub(r"[\s\-]", "", b.upper()) for b in self.body]

    # lexical
    def bm25(self, text, k1=1.5, b=0.75):
        np = _np()
        s = np.zeros(self.N)
        norm = k1 * (1 - b + b * self.dl / self.avgdl)
        for t in hb.tokenize(text):
            for i, f in self.inv.get(t, ()):
                s[i] += self.idf[t] * f * (k1 + 1) / (f + norm[i])
        return s

    def idf_mass(self, text):
        return sum(self.idf.get(t, self.max_idf) for t in set(hb.tokenize(text))) or 1.0

    def cosine(self, text):
        np = _np()
        tf = Counter(hb.tokenize(text))
        q = {t: (1 + math.log(f)) * self.cos_idf.get(t, 0.0) for t, f in tf.items()}
        n = math.sqrt(sum(x * x for x in q.values())) or 1.0
        s = np.zeros(self.N)
        for t, x in q.items():
            for i, y in self.cinv.get(t, ()):
                s[i] += x / n * y
        return s

    # entity graph (same construction as library 1, vectorised)
    def _graph(self):
        np = _np()
        surfaces, ent = {}, []
        for c in self.claims:
            keys = set()
            for e in c.get("entities") or []:
                k = he.entity_key(e)
                keys.add(k)
                surfaces[he._norm_phrase(e)] = k
            ent.append(keys)
        for gi, grp in enumerate(he.ALIASES):
            key = f"alias:{gi}"
            if any(key in ks for ks in ent):
                for a in grp:
                    surfaces[he._norm_phrase(a)] = key
        self.surfaces, self.ent = surfaces, ent
        edf = Counter(k for ks in ent for k in ks)
        self.ent_idf = {k: math.log((self.N + 1) / (n + 0.5)) for k, n in edf.items()}
        keys = sorted(edf)
        col = {k: j for j, k in enumerate(keys)}
        B = np.zeros((self.N, len(keys)), dtype=np.float32)
        w = np.array([self.ent_idf[k] for k in keys], dtype=np.float32)
        for i, ks in enumerate(ent):
            for k in ks:
                B[i, col[k]] = 1.0
        inter = (B * w) @ B.T
        tot = (B * w).sum(1)
        union = tot[:, None] + tot[None, :] - inter
        W = np.where(union > 0, inter / np.maximum(union, 1e-9), 0.0)
        by_src = defaultdict(list)
        for i, c in enumerate(self.claims):
            by_src[he.source_key(c)].append(i)
        self.contradicts = [set() for _ in range(self.N)]
        for i, c in enumerate(self.claims):
            for cf in c.get("contradictory_findings") or []:
                for j in by_src.get(cf.get("pmid") or "", []):
                    if j != i:
                        self.contradicts[i].add(j)
                        self.contradicts[j].add(i)
        fam = defaultdict(list)
        for i, c in enumerate(self.claims):
            fam[c["study_family"]].append(i)
        for i in range(self.N):
            for j in self.contradicts[i]:
                W[i, j] += 0.5
            for j in fam[self.claims[i]["study_family"]]:
                if j != i:
                    W[i, j] += 0.5
        np.fill_diagonal(W, 0.0)
        W[W <= 0.05] = 0.0
        rs = W.sum(1, keepdims=True)
        self.Wn = np.where(rs > 0, W / np.maximum(rs, 1e-12), 0.0).astype(np.float32)

    def entity_overlap(self, text):
        np = _np()
        linked = he.link_entities(text, self.surfaces)
        mass = sum(self.ent_idf.get(k, 0.0) for k in linked)
        if not mass:
            return np.zeros(self.N)
        return np.array([sum(self.ent_idf[k] for k in linked & self.ent[i]) / mass for i in range(self.N)])

    def propagate(self, x):
        return self.Wn @ x

    def neural(self, qv):
        if self.V is None or qv is None:
            return None
        return self.V @ qv

    # consistency check of library 1 (markers and cancer type named in the question)
    def guard(self, text, i, mode):
        if mode in (None, "none"):
            return None
        if mode in ("markers", "markers_and_cancer_type"):
            spelled = self.body[i].lower()
            for m in he._markers(text):
                if m in self.flat_body[i]:
                    continue
                group = next((g for g in he.ALIASES if m.lower() in [re.sub(r"[\s\-]", "", a) for a in g]), None)
                if group and any(a in spelled for a in group):
                    continue
                return f"the question names {m}, which this entry does not mention"
        if mode in ("cancer_type", "markers_and_cancer_type"):
            asked = he._cancer_groups(text)
            if asked and not self.claim_generic[i] and not (asked & self.claim_cancers[i]):
                return (f"the question is about {' / '.join(sorted(asked))} cancer; this entry is about "
                        f"{' / '.join(sorted(self.claim_cancers[i]))}")
        return None


def _minmax(x):
    np = _np()
    lo, hi = float(x.min()), float(x.max())
    return np.zeros_like(x) if hi - lo < 1e-12 else (x - lo) / (hi - lo)


def load_vectors(path=EMBED_PATH):
    np = _np()
    if not Path(path).exists():
        return None
    z = np.load(path)
    return [str(x) for x in z["ids"]], z["vectors"].astype(np.float32)


_QCACHE = {}


def question_vector(text):
    """Saved vector for benchmark questions; any other text is encoded when the optional encoder is installed."""
    np = _np()
    if not _QCACHE and QVEC_PATH.exists():
        z = np.load(QVEC_PATH)
        for t, v in zip(z["texts"], z["vectors"]):
            _QCACHE[str(t)] = v.astype(np.float32)
    if text in _QCACHE:
        return _QCACHE[text]
    import helios_encoder
    enc = helios_encoder.get()
    if enc is None:
        return None
    v = enc.encode([text])[0].astype(np.float32)
    _QCACHE[text] = v
    return v


# ------------------------------------------------------------------------------------- per-question view

QUESTION_CONTEXT_DIMS = ["cancer_type", "species", "evidence_system", "specimen", "tumor_site",
                         "immune_cell_source", "measurement_classes"]
CAUSAL_CUES = re.compile(r"\b(caus\w*|drive[sn]?|driving|lead[s]? to|result[s]? in|block\w*|inhibit\w*|knock\w*|"
                         r"would (?:it|blocking|removing)|if we|therapeutic\w*|target\w*|abolish\w*|prevent\w*|"
                         r"mechanis\w*|necessary|sufficient)\b", re.I)
SINGLE_PATIENT_CUES = re.compile(r"\b(this patient|our patient|a single patient|individual patient|for one patient|"
                                 r"in (?:my|our|this) (?:patient|case)|this specific (?:patient|tumou?r))\b", re.I)


class View:
    """Everything the methods compute for one question, computed once."""

    def __init__(self, index, text, conclusion=None):
        np = _np()
        self.text = text
        self.conclusion = conclusion
        full = text if not conclusion else text + " " + conclusion
        self.full = full
        bm = index.bm25(full)
        self.bm = bm
        self.bmn = _minmax(bm)
        self.cov = bm / index.idf_mass(full)
        self.cos = index.cosine(full)
        self.ent = index.entity_overlap(full)
        self.prop = index.propagate(self.bmn)
        qv = question_vector(full)
        nn = index.neural(qv)
        self.nn = nn if nn is not None else np.zeros(index.N)
        self.has_neural = nn is not None
        self.qctx = hc.read_question(full)
        self.causal_q = bool(CAUSAL_CUES.search(full))
        self.single_q = bool(SINGLE_PATIENT_CUES.search(full))
        self.markers = he._markers(full)
        self.asked_cancers = he._cancer_groups(full)

    def kg(self, model):
        lam, mu = model["graph"]["lambda"], model["graph"]["mu"]
        return self.bmn + lam * self.ent + mu * self.prop

    def kg_conf(self, model):
        return float(self.cov.max()) + model["graph"]["lambda"] * float(self.ent.max())


def _order(scores, ids):
    np = _np()
    return list(np.lexsort((np.array(ids), -scores)))


# ---------------------------------------------------------------------------------- classifier features

REL_FEATURES = ["bm25_norm", "bm25_coverage", "tfidf_cosine", "neural_cosine", "neural_gap", "entity_overlap",
                "graph_propagation", "rr_keyword", "rr_neural", "rr_graph", "marker_coverage", "cancer_conflict",
                "max_coverage", "max_neural", "bias"]
CTX_FEATURES = ["mm_" + d for d in QUESTION_CONTEXT_DIMS] + [
    "n_matches", "n_hard_mismatches", "causal_question_observational_entry", "single_patient_question_pooled_entry",
    "entry_model_system", "entry_curated", "entry_negative_or_inconclusive", "entry_review"]


def candidates(index, view, model):
    """Pool of entries the classifiers score: the top POOL of keyword, neural and graph."""
    pool = set(_order(view.bm, index.ids)[:POOL]) | set(_order(view.kg(model), index.ids)[:POOL])
    if view.has_neural:
        pool |= set(_order(view.nn, index.ids)[:POOL])
    return sorted(pool, key=lambda i: index.ids[i])


def _rr(order):
    return {i: 1.0 / (r + 1) for r, i in enumerate(order[:POOL])}


def features(index, view, model, cands, with_context):
    rk, rg = _rr(_order(view.bm, index.ids)), _rr(_order(view.kg(model), index.ids))
    rn = _rr(_order(view.nn, index.ids)) if view.has_neural else {}
    mx_cov, mx_nn = float(view.cov.max()), float(view.nn.max())
    rows = []
    for i in cands:
        if view.markers:
            hit = sum(1 for m in view.markers if m in index.flat_body[i])
            mcov = hit / len(view.markers)
        else:
            mcov = 1.0
        conflict = float(bool(view.asked_cancers) and not index.claim_generic[i]
                         and not (view.asked_cancers & index.claim_cancers[i]))
        r = [view.bmn[i], view.cov[i], view.cos[i], view.nn[i], view.nn[i] - mx_nn, view.ent[i], view.prop[i],
             rk.get(i, 0.0), rn.get(i, 0.0), rg.get(i, 0.0), mcov, conflict, mx_cov, mx_nn, 1.0]
        if with_context:
            c = index.claims[i]
            cmp = hc.compare(view.qctx, c["context"])["by_dimension"]
            r += [float(cmp[d] == "mismatch") for d in QUESTION_CONTEXT_DIMS]
            r += [float(sum(v == "match" for v in cmp.values())),
                  float(sum(cmp[d] == "mismatch" for d in hc.HARD)),
                  float(view.causal_q and not hc.is_causal(c["context"])),
                  float(view.single_q and c["context"]["observation_level"] not in ("single_patient",)),
                  float(c["context"]["evidence_system"] in hc.MODEL_SYSTEMS),
                  float(c["context"]["evidence_system"] == "curated_knowledge"),
                  float(c["context"]["finding_direction"] != "positive"),
                  float(c["publication_type"] != "primary_research")]
        rows.append([float(x) for x in r])
    return rows


# ---------------------------------------------------------------------------------------------- stance

NEG = re.compile(r"\b(no|not|never|neither|nor|without|lack\w*|absen\w*|fail\w*|unaffected|unchanged|"
                 r"independent of|did not|does not|do not|cannot|insufficient|no longer|unrelated|nonsignificant|"
                 r"non-significant|not significant\w*)\b", re.I)
UP = re.compile(r"\b(increas\w*|higher|high|elevat\w*|enhanc\w*|promot\w*|improv\w*|greater|more|upregulat\w*|"
                r"up-regulat\w*|boost\w*|expand\w*|gain\w*|induc\w*|activat\w*|longer|better|stronger|enrich\w*)\b",
                re.I)
DOWN = re.compile(r"\b(decreas\w*|lower|low|reduc\w*|diminish\w*|suppress\w*|inhibit\w*|impair\w*|less|fewer|"
                  r"downregulat\w*|down-regulat\w*|loss|lost|los(?:e|es|ing)|declin\w*|shorter|worse|weaker|"
                  r"depl\w*|attenuat\w*|block\w*|abrogat\w*|prevent\w*)\b", re.I)
STANCE_FEATURES = ["entry_negative", "entry_inconclusive", "conclusion_negated", "entry_negated",
                   "negation_disagrees", "conclusion_up", "conclusion_down", "entry_up", "entry_down",
                   "direction_agrees", "direction_disagrees", "neural_conclusion_statement", "lexical_overlap", "bias"]


def _dir(text):
    u, d = len(UP.findall(text)), len(DOWN.findall(text))
    return float(u > d), float(d > u)


def stance_features(index, i, conclusion, cvec=None):
    np = _np()
    c = index.claims[i]
    st = c["statement"]
    cn, en = float(bool(NEG.search(conclusion))), float(bool(NEG.search(st)))
    cu, cd = _dir(conclusion)
    eu, ed = _dir(st)
    nnc = float(index.V[i] @ cvec) if (cvec is not None and index.V is not None) else 0.0
    a, b = set(hb.tokenize(conclusion)), set(hb.tokenize(st))
    lex = len(a & b) / max(1, len(a | b))
    return [float(c["context"]["finding_direction"] == "negative"),
            float(c["context"]["finding_direction"] == "inconclusive"), cn, en, float(cn != en), cu, cd, eu, ed,
            float((cu and eu) or (cd and ed)), float((cu and ed) or (cd and eu)), nnc, lex, 1.0]


# ------------------------------------------------------------------------------------- logistic regression

def fit_logistic(X, y, l2=1.0, iters=300, w0=None):
    """L2-regularised logistic regression by Newton's method; standardised inside, deterministic. numpy only."""
    np = _np()
    X, y = np.asarray(X, float), np.asarray(y, float)
    mu = X.mean(0)
    sd = X.std(0)
    sd[sd < 1e-9] = 1.0
    bias_cols = [j for j in range(X.shape[1]) if np.all(X[:, j] == 1.0)]
    mu[bias_cols], sd[bias_cols] = 0.0, 1.0
    Z = (X - mu) / sd
    w = np.zeros(X.shape[1]) if w0 is None else np.asarray(w0, float)
    R = l2 * np.eye(X.shape[1])
    for j in bias_cols:
        R[j, j] = 1e-6
    for _ in range(iters):
        p = 1 / (1 + np.exp(-(Z @ w)))
        g = Z.T @ (p - y) + R @ w
        H = (Z * (p * (1 - p))[:, None]).T @ Z + R
        step = np.linalg.solve(H, g)
        w -= step
        if np.abs(step).max() < 1e-8:
            break
    return {"w": [round(float(x), 8) for x in w], "mu": [round(float(x), 8) for x in mu],
            "sd": [round(float(x), 8) for x in sd]}


def predict_logistic(m, X):
    np = _np()
    X = np.asarray(X, float)
    if X.ndim == 1:
        X = X[None, :]
    z = ((X - np.array(m["mu"])) / np.array(m["sd"])) @ np.array(m["w"])
    return 1 / (1 + np.exp(-z))


# ------------------------------------------------------------------------------------------------ methods

def decide(method, index, view, model):
    """-> {"cited": [entry ids], "decline": bool, "reason": str|None, "verdict": str, "confidence": float,
           "scores": {...}}. `verdict` is insufficient whenever the method declines."""
    np = _np()
    out = {"method": method, "cited": [], "decline": True, "reason": None, "verdict": "insufficient",
           "confidence": 0.0}
    thr = model["thresholds"]
    if method == "keyword":
        order = _order(view.bm, index.ids)
        conf = float(view.cov.max())
        out.update(cited=[index.ids[i] for i in order[:3]], confidence=conf,
                   decline=thr["keyword"] is not None and conf < thr["keyword"])
    elif method == "neural":
        if not view.has_neural:
            out["reason"] = "neural encoder not installed"
            return out
        order = _order(view.nn, index.ids)
        conf = float(view.nn.max())
        out.update(cited=[index.ids[i] for i in order[:3]], confidence=conf,
                   decline=thr["neural"] is not None and conf < thr["neural"])
    elif method in ("graph", "graph_neural"):
        s = view.kg(model)
        order = _order(s, index.ids)
        conf = view.kg_conf(model)
        guard = index.guard(view.full, order[0], model["graph"]["guard"])
        dec = (thr["graph"] is not None and conf < thr["graph"]) or guard is not None
        out.update(cited=[index.ids[i] for i in order[:3]], confidence=conf, decline=dec, reason=guard)
        if method == "graph_neural":
            if not view.has_neural:
                out.update(decline=True, reason="neural encoder not installed")
                return out
            if thr["neural"] is not None and float(view.nn.max()) < thr["neural"]:
                out.update(decline=True, reason=out["reason"] or "the neural encoder finds nothing close enough")
    elif method in ("relevance", "context", "ensemble"):
        key = "relevance" if method == "relevance" else "context"
        cands = candidates(index, view, model)
        P = predict_logistic(model[key], features(index, view, model, cands, key == "context"))
        order = sorted(range(len(cands)), key=lambda k: (-P[k], index.ids[cands[k]]))
        ranked = [(cands[k], float(P[k])) for k in order]
        conf = ranked[0][1]
        out["probabilities"] = {index.ids[i]: round(p, 4) for i, p in ranked[:5]}
        out.update(cited=[index.ids[i] for i, _ in ranked[:3]], confidence=conf, decline=conf < thr[key])
        if method == "ensemble":
            return _ensemble(index, view, model, ranked, out)
    if out["decline"]:
        out["verdict"] = "insufficient"
        if out["reason"] is None:
            out["reason"] = "no entry is close enough to the question"
        return out
    out["verdict"] = stance_verdict(index, index.pos[out["cited"][0]], view, model)[0]
    return out


def stance_verdict(index, i, view, model):
    np = _np()
    if not view.conclusion:
        return "supported", 1.0
    cvec = question_vector(view.conclusion) if index.V is not None else None
    p = float(predict_logistic(model["stance"], stance_features(index, i, view.conclusion, cvec))[0])
    return ("supported" if p >= 0.5 else "contradicted"), p


def _ensemble(index, view, model, ranked, out):
    e = model["ensemble"]
    rel = [(i, p) for i, p in ranked[:e["max_entries"]] if p >= e["relevance_threshold"]]
    if not rel:
        out.update(decline=True, verdict="insufficient", reason="no applicable entry is close enough")
        return out
    support, total, per = 0.0, 0.0, []
    for i, p in rel:
        v, ps = stance_verdict(index, i, view, model)
        per.append({"entry": index.ids[i], "relevance": round(p, 4), "p_supports": round(ps, 4)})
        support += p * (2 * ps - 1)
        total += p
    agreement = support / total
    out["evidence"] = per
    out["cited"] = [index.ids[i] for i, _ in rel]
    if view.conclusion and abs(agreement) < e["agreement_margin"]:
        out.update(decline=True, verdict="insufficient",
                   reason="the applicable entries point in different directions")
        return out
    out.update(decline=False, verdict=("supported" if agreement >= 0 or not view.conclusion else "contradicted"),
               agreement=round(agreement, 4))
    return out


# -------------------------------------------------------------------------------------------- questions

def load_questions(path=QUESTIONS_PATH):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def key_relevant(q):
    """Relevance (separate from stance and from sufficiency): every entry the key marks applicable, i.e.
    supporting or contradicting, whatever the overall verdict. Applicable entries that disagree stay relevant
    even when the verdict is withheld as insufficient."""
    k = q["key"]
    return set(k["supports"]) | set(k["contradicts"])


def key_conflict(q):
    """Applicable entries that disagree with each other (both stances present)."""
    k = q["key"]
    return bool(k["supports"]) and bool(k["contradicts"])


def correct_decision(q, d):
    """Evidence decision (retrieval): cite an entry the key marks applicable - supporting or contradicting, also
    when the evidence conflicts - or decline when it has none. Whether a verdict is warranted is scored
    separately (correct_verdict)."""
    rel = key_relevant(q)
    if not rel:
        return d["decline"]
    return (not d["decline"]) and d["cited"][0] in rel


def correct_verdict(q, d):
    if q.get("conclusion") is None:
        return correct_decision(q, d)
    return d["verdict"] == q["key"]["verdict"]


# ------------------------------------------------------------------------------------------------ training

def _views(index, qs):
    return {q["id"]: View(index, q["question"], q.get("conclusion")) for q in qs}


def _best_threshold(rows):
    """rows: (confidence, correct_if_answered, should_decline). Most correct decisions; ties to lowest threshold."""
    cands = sorted({c for c, _, _ in rows})
    mids = [round((a + b) / 2, 9) for a, b in zip(cands, cands[1:])] + ([round(cands[-1] + 1e-6, 9)] if cands else [])
    best = (None, -1)
    for thr in [None] + mids:
        ok = sum((thr is not None and c < thr and dn) or (not (thr is not None and c < thr) and not dn and r)
                 for c, r, dn in rows)
        if ok > best[1]:
            best = (thr, ok)
    return best[0]


def fit(index, qs, views=None, base=None):
    """Fit every fitted part on the given (development) questions. Deterministic."""
    np = _np()
    views = views or _views(index, qs)
    model = {"format": "qhl-evidence-model/2", "seed": SEED, "thresholds": {}}
    base = base or json.loads((ROOT / "experiments" / "evidence-library-1" / "model.json").read_text(encoding="utf-8"))
    ans = [q for q in qs if key_relevant(q)]

    def hit(scores, q):
        return index.ids[_order(scores, index.ids)[0]] in key_relevant(q)

    # graph weights and guard (grid on development hit@1, then guard + threshold for correct decisions)
    best = (-1, None)
    for lam in (0.0, 0.25, 0.5, 1.0):
        for mu in (0.0, 0.15, 0.3):
            model["graph"] = {"lambda": lam, "mu": mu}
            acc = sum(hit(views[q["id"]].kg(model), q) for q in ans)
            if acc > best[0]:
                best = (acc, (lam, mu))
    model["graph"] = {"lambda": best[1][0], "mu": best[1][1]}
    best = (-1, None, None)
    for mode in he.GUARD_MODES:
        rows, ok_guarded = [], 0
        for q in qs:
            v = views[q["id"]]
            s = v.kg(model)
            top = _order(s, index.ids)[0]
            if index.guard(v.full, top, mode) is not None:
                ok_guarded += not key_relevant(q)
                continue
            rows.append((v.kg_conf(model), bool(key_relevant(q)) and hit(s, q), not key_relevant(q)))
        thr = _best_threshold(rows)
        ok = ok_guarded + sum((thr is not None and c < thr and dn) or (not (thr is not None and c < thr) and not dn and r)
                              for c, r, dn in rows)
        if ok > best[0]:
            best = (ok, mode, thr)
    model["graph"]["guard"] = best[1]
    model["thresholds"]["graph"] = best[2]
    for name, sc, cf in (("keyword", lambda v: v.bm, lambda v: float(v.cov.max())),
                         ("neural", lambda v: v.nn, lambda v: float(v.nn.max()))):
        rows = [(cf(views[q["id"]]), bool(key_relevant(q)) and hit(sc(views[q["id"]]), q), not key_relevant(q))
                for q in qs]
        model["thresholds"][name] = _best_threshold(rows)

    # relevance classifiers: judged development pairs, judged non-relevant entries are the (hard) negatives
    for key, ctx in (("relevance", False), ("context", True)):
        X, y = [], []
        for q in qs:
            judged = set(q["key"]["judged"])
            if not judged:
                continue
            v = views[q["id"]]
            cands = [i for i in candidates(index, v, model) if index.ids[i] in judged]
            extra = [index.pos[c] for c in judged if c in index.pos and index.pos[c] not in cands]
            cands = sorted(set(cands) | set(extra))
            rows = features(index, v, model, cands, ctx)
            rel = key_relevant(q)
            for i, r in zip(cands, rows):
                X.append(r)
                y.append(float(index.ids[i] in rel))
        model[key] = fit_logistic(X, y)
        model[key]["features"] = REL_FEATURES + (CTX_FEATURES if ctx else [])
        model[key]["n_pairs"], model[key]["n_positive"] = len(y), int(sum(y))
        rows = []
        for q in qs:
            v = views[q["id"]]
            cands = candidates(index, v, model)
            P = predict_logistic(model[key], features(index, v, model, cands, ctx))
            k = int(np.argmax(P))
            rows.append((float(P[k]), bool(key_relevant(q)) and index.ids[cands[k]] in key_relevant(q),
                         not key_relevant(q)))
        model["thresholds"][key] = _best_threshold(rows) or 0.0

    # stance: (conclusion, entry) pairs the key labelled supports (1) or contradicts (0)
    X, y = [], []
    for q in qs:
        if not q.get("conclusion"):
            continue
        cvec = question_vector(q["conclusion"]) if index.V is not None else None
        for lab, val in (("supports", 1.0), ("contradicts", 0.0)):
            for cid in q["key"][lab]:
                if cid in index.pos:
                    X.append(stance_features(index, index.pos[cid], q["conclusion"], cvec))
                    y.append(val)
    model["stance"] = fit_logistic(X, y)
    model["stance"].update(features=STANCE_FEATURES, n_pairs=len(y), n_supports=int(sum(y)))

    # ensemble: relevance threshold, number of entries, agreement margin - most correct verdicts on development
    best = (-1, None)
    cache = {}
    for q in qs:
        v = views[q["id"]]
        cands = candidates(index, v, model)
        P = predict_logistic(model["context"], features(index, v, model, cands, True))
        order = sorted(range(len(cands)), key=lambda k: (-P[k], index.ids[cands[k]]))
        ranked = [(cands[k], float(P[k])) for k in order[:5]]
        st = {i: stance_verdict(index, i, v, model)[1] for i, _ in ranked}
        cache[q["id"]] = (ranked, st)
    for rt in sorted({0.2, 0.3, 0.4, 0.5, 0.6, 0.7, round(model["thresholds"]["context"], 4)}):
        for k in (1, 2, 3):
            for margin in (0.0, 0.2, 0.4, 0.6):
                ok = 0
                for q in qs:
                    ranked, st = cache[q["id"]]
                    rel = [(i, p) for i, p in ranked[:k] if p >= rt]
                    if not rel:
                        verdict, cited = "insufficient", None
                    else:
                        a = sum(p * (2 * st[i] - 1) for i, p in rel) / sum(p for _, p in rel)
                        cited = index.ids[rel[0][0]]
                        if q.get("conclusion") and abs(a) < margin:
                            verdict = "insufficient"
                        else:
                            verdict = "supported" if a >= 0 or not q.get("conclusion") else "contradicted"
                    if q.get("conclusion"):
                        ok += verdict == q["key"]["verdict"]
                    else:
                        ok += (cited is None) if not key_relevant(q) else (cited in key_relevant(q))
                if ok > best[0]:
                    best = (ok, {"relevance_threshold": rt, "max_entries": k, "agreement_margin": margin})
    model["ensemble"] = best[1]
    model["fitted_on"] = {"n_questions": len(qs), "question_ids_sha256": sha(sorted(q["id"] for q in qs))}
    return model


# ------------------------------------------------------------------------------------------------- scoring

def run_methods(index, qs, model, views=None):
    views = views or _views(index, qs)
    return {q["id"]: {m: decide(m, index, views[q["id"]], model) for m in METHODS} for q in qs}


def _wilson(k, n, z=1.96):
    if n == 0:
        return [None, None]
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [round(c - h, 4), round(c + h, 4)]


def metrics(qs, out, method):
    n = len(qs)
    rows = [(q, out[q["id"]][method]) for q in qs]
    has_ev = [(q, d) for q, d in rows if key_relevant(q)]
    no_ev = [(q, d) for q, d in rows if not key_relevant(q)]
    conflict = [(q, d) for q, d in rows if key_conflict(q)]
    delivered = [(q, d) for q, d in rows if not d["decline"]]
    ok_dec = sum(correct_decision(q, d) for q, d in rows)
    ok_ver = sum(correct_verdict(q, d) for q, d in rows)
    deliv_ok = sum(correct_verdict(q, d) for q, d in delivered)
    unsupported = sum(1 for q, d in delivered if not correct_verdict(q, d))
    cite_ok = sum(1 for q, d in delivered if d["cited"] and d["cited"][0] in key_relevant(q))
    hit1 = sum(1 for q, d in has_ev if d["cited"][:1] and d["cited"][0] in key_relevant(q))
    hit3 = sum(1 for q, d in has_ev if set(d["cited"][:3]) & key_relevant(q))

    def rate(k, m):
        return {"k": k, "n": m, "rate": round(k / m, 4) if m else None, "ci95": _wilson(k, m)}
    return {
        "evidence_retrieval_top1": rate(hit1, len(has_ev)),
        "evidence_retrieval_top3": rate(hit3, len(has_ev)),
        "evidence_decision_accuracy": rate(ok_dec, n),
        "verdict_accuracy": rate(ok_ver, n),
        "accuracy_among_delivered_answers": rate(deliv_ok, len(delivered)),
        "unsupported_conclusion_rate_among_delivered": rate(unsupported, len(delivered)),
        "unsupported_conclusions_per_question": rate(unsupported, n),
        "correct_abstention_rate": rate(sum(d["decline"] for _, d in no_ev), len(no_ev)),
        "incorrect_abstention_rate": rate(sum(d["decline"] for _, d in has_ev), len(has_ev)),
        "citation_accuracy_among_delivered": rate(cite_ok, len(delivered)),
        "answers_delivered": len(delivered),
        "questions_with_conflicting_evidence": {
            "n": len(conflict),
            "note": "applicable entries disagree; correct behaviour is to show them and withhold a verdict unless "
                    "the key reaches one",
            "evidence_shown": rate(sum(1 for q, d in conflict if not d["decline"]
                                       and set(d["cited"][:3]) & key_relevant(q)), len(conflict)),
            "verdict_accuracy": rate(sum(correct_verdict(q, d) for q, d in conflict), len(conflict))},
    }


def paired(qs, out, a, b, fn, n_boot=2000):
    """Paired difference a - b in the share of questions right under fn, bootstrap CI and exact McNemar."""
    ra = [fn(q, out[q["id"]][a]) for q in qs]
    rb = [fn(q, out[q["id"]][b]) for q in qs]
    n = len(qs)
    diff = (sum(ra) - sum(rb)) / n if n else 0.0
    rng = random.Random(SEED + a + b)
    boots = []
    for _ in range(n_boot):
        idx = [rng.randrange(n) for _ in range(n)]
        boots.append(sum(ra[i] - rb[i] for i in idx) / n)
    boots.sort()
    gain = sum(1 for x, y in zip(ra, rb) if x and not y)
    loss = sum(1 for x, y in zip(ra, rb) if y and not x)
    return {"a": a, "b": b, "difference": round(diff, 4),
            "ci95": [round(boots[int(0.025 * n_boot)], 4), round(boots[int(0.975 * n_boot) - 1], 4)],
            "a_right_b_wrong": gain, "b_right_a_wrong": loss, "mcnemar_exact_p": round(he._mcnemar_exact(gain, loss), 6)}


# ------------------------------------------------------------------------------------------- state / ask

_STATE = {}


def state():
    if "index" not in _STATE:
        lib = load_library()
        _STATE["lib"] = lib
        _STATE["index"] = Index(lib, load_vectors())
        _STATE["model"] = json.loads(MODEL_PATH.read_text(encoding="utf-8")) if MODEL_PATH.exists() else None
    return _STATE


def ask(question, conclusion=None, method=None, specimen_context=None):
    """Answer one free-text question with the chosen (default: registered product) method."""
    st = state()
    index, model = st["index"], st["model"]
    if model is None:
        raise SystemExit("no trained model: python src/helios_evidence2.py train")
    st_ = product_status()
    method = method or st_["verdict_method"] or st_["evidence_method"]
    v = View(index, question, conclusion)
    d = decide(method, index, v, model)
    return {"question": question, "conclusion": conclusion, "decision": d, "question_context": v.qctx,
            "neural_available": v.has_neural}


# --------------------------------------------------------------------------------- researcher-facing answer

SPECIMEN_CHOICES = {
    "": {}, "tumor_tissue": {"specimen": ["tumor_tissue"]},
    "tumor_metastasis": {"specimen": ["tumor_tissue"], "tumor_site": ["metastasis"]},
    "tumor_primary": {"specimen": ["tumor_tissue"], "tumor_site": ["primary"]},
    "blood_cells": {"specimen": ["blood_cells"], "immune_cell_source": ["peripheral_blood"]},
    "plasma_or_serum": {"specimen": ["plasma_or_serum"]},
    "tumor_infiltrating": {"specimen": ["tumor_tissue"], "immune_cell_source": ["tumor_infiltrating"]},
    "lymph_node": {"specimen": ["lymph_node"]},
    "cultured_cells": {"specimen": ["cultured_cells"]},
}
VERDICT_TEXT = {
    "supported": "The library's applicable evidence supports this conclusion.",
    "contradicted": "The library's applicable evidence goes against this conclusion.",
    "insufficient": "The library does not hold applicable evidence that settles this question.",
}


def _card(index, i):
    c = index.claims[i]
    s = c["source"]
    url = f"https://doi.org/{s['doi']}" if s.get("doi") else (
        f"https://pubmed.ncbi.nlm.nih.gov/{s['pmid']}/" if s.get("pmid") else
        f"https://reactome.org/content/detail/{s.get('reactome_id')}")
    return {"id": c["id"], "statement": c["statement"], "quote": c["quote"], "citation": s["citation"],
            "title": s.get("title"), "database": s["database"], "pmid": s.get("pmid"), "doi": s.get("doi"), "url": url,
            "publication_type": c["publication_type"], "evidence_strength": c["evidence_strength"],
            "study_population": c["study_population"], "limitations": c["limitations"],
            "context": c["context"], "context_line": hc.summary_line(c["context"]),
            "causal_design": hc.is_causal(c["context"]), "study_family": c["study_family"],
            "contradictory_findings": c.get("contradictory_findings") or [],
            "verification": c["verification"].get("method"), "split": c.get("split")}


def product_status():
    """What the Biology tab may show, decided by the pre-registered rule and the one-time test result."""
    if not PREREG_PATH.exists():
        return {"verdict_method": None, "evidence_method": "context",
                "reason": "The verdict method has not been pre-registered and tested yet; evidence is shown without a verdict."}
    if not BENCH_PATH.exists():
        return {"verdict_method": None, "evidence_method": "context",
                "reason": "The verdict method is pre-registered but has not been scored on the reserved questions yet; "
                          "evidence is shown without a verdict."}
    req = json.loads(BENCH_PATH.read_text(encoding="utf-8"))["registered_requirements"]
    if req["all_passed"]:
        return {"verdict_method": "ensemble", "evidence_method": "ensemble",
                "reason": "The ensemble passed every pre-registered requirement on reserved test questions.",
                "requirements": req["items"]}
    failed = [x["id"] for x in req["items"] if not x["passed"]]
    return {"verdict_method": None, "evidence_method": "context",
            "reason": "No verdict is given: the ensemble did not pass its pre-registered requirements on reserved "
                      f"test questions ({', '.join(failed)}). Evidence is ranked by the context-aware classifier and "
                      "shown with its applicability, for you to judge.",
            "requirements": req["items"]}


# --------------------------------------------------------------------------- Part 7: scientifically useful RAG
# The five vaccine-relevant immune-response phenomena the milestone asks to be kept distinct, plus how a
# library claim's measurement classes / timing map onto them. A claim can touch more than one. This is a
# COARSE tag over a broad cancer-biology library, stated as such — it is not a per-candidate response call.
RESPONSE_PHENOMENA = [
    ("pre_existing_recognition", "Pre-existing T-cell recognition (before vaccination / at baseline)"),
    ("post_vaccination_reactivity", "Post-vaccination T-cell reactivity (on/after treatment, longitudinal)"),
    ("newly_detected", "A response newly detected after vaccination (absent at baseline)"),
    ("amplified", "An existing response amplified / increased after vaccination"),
    ("clinical_outcome", "A clinical outcome (survival, response, progression)"),
]
_PHENOM_LABELS = dict(RESPONSE_PHENOMENA)


def response_phenomena(claim):
    """Which of the five immune-response phenomena a claim speaks to, from its measurement classes, timing and
    wording. Returns a list of keys (possibly empty). Coarse by design; the quotation is authoritative.

    The four vaccine-specific recognition/reactivity labels (pre-existing, post-vaccination, newly detected,
    amplified) require EXPLICIT source support and are withheld when the support is ambiguous:

      * They are assigned only when the claim's measurement classes include an assay that actually measures
        antigen recognition or T-cell function (``immune_cell_function`` or ``hla_presented_peptides``).
        ``immune_cell_profile`` — bulk immune-cell abundance / deconvolution — does NOT establish that any
        T cell recognised an antigen, so on its own it licenses none of these labels. A genomics or expression
        study (mutation load, neoantigen load, RNA) is therefore never tagged with a T-cell recognition label
        just because it mentions the word "baseline" or a cohort that received immunotherapy.
      * ``post_vaccination_reactivity`` / ``newly_detected`` / ``amplified`` additionally require explicit
        vaccination / induction wording — not merely longitudinal timing or a generic "increased"/"expanded",
        which also describe clonal or transcriptional change unrelated to a vaccine.

    (This fixes the extraction defect where a nivolumab mutation/neoantigen-load study — PMID 29033130, whose
    only immune measurement is a cell profile — was tagged pre_existing_recognition + post_vaccination_reactivity.)"""
    ctx = claim.get("context") or {}
    mclasses = set(ctx.get("measurement_classes") or [])
    timing = ctx.get("timing")
    text = " ".join([claim.get("statement", ""), claim.get("quote", "")]).lower()
    tags = []
    # Clinical outcome is not a vaccine-specific recognition label and keeps its broader trigger.
    if "clinical_outcome" in mclasses or any(w in text for w in
                                             ("overall survival", "progression-free", "objective response",
                                              "recurrence", "survival")):
        tags.append("clinical_outcome")
    # A recognition/reactivity assay must be present for ANY of the four vaccine-specific labels.
    recognition_assay = bool(mclasses & {"immune_cell_function", "hla_presented_peptides"})
    vaccine_ctx = any(w in text for w in ("vaccin", "immunisation", "immunization", "immunised", "immunized"))
    if recognition_assay:
        if timing == "baseline" or any(w in text for w in ("pre-existing", "preexisting", "pre-vaccination",
                                                            "prevaccination", "spontaneous", "at baseline",
                                                            "before vaccination")):
            tags.append("pre_existing_recognition")
        post_explicit = any(w in text for w in ("post-vaccination", "postvaccination", "after vaccination",
                                                "vaccine-induced", "vaccine induced", "following vaccination",
                                                "after immunisation", "after immunization"))
        if post_explicit or (vaccine_ctx and (timing in ("post_treatment", "longitudinal", "on_treatment")
                             or any(w in text for w in ("induced", "boosted", "expanded", "increased", "reactivity")))):
            tags.append("post_vaccination_reactivity")
        if (vaccine_ctx and any(w in text for w in ("de novo", "newly detected", "newly induced",
                                                    "not detected at baseline", "absent at baseline"))):
            tags.append("newly_detected")
        if any(w in text for w in ("amplified", "augmented")) or (
                vaccine_ctx and any(w in text for w in ("boosted", "expanded", "increased"))):
            tags.append("amplified")
    return list(dict.fromkeys(tags))


_INT_GROUP = r"\d{1,3}(?:,\d{3})+|\d{1,7}"  # 150,000 stays one token, not '000'
# Head nouns that denote a specimen / observation, NOT a distinct patient. A number quantifying one of these
# is a sample count, even when a word like "patient" sits in front of it as an adjective ("patient samples").
_SPECIMEN_UNIT = r"(?:tumou?rs?|tissues?|samples?|specimens?|biopsies|biopsy|lesions?|sequences?|reads?|wells?)"


def _study_counts(claim):
    """Distinct counts parsed from the study_population text, attributed to the unit each number actually
    quantifies. '150,000 patient tumour samples' is 150000 SAMPLES, not patients — 'patient' there is an
    adjective and 'samples' is the head noun. Never fabricated; a kind that is not stated is None. Thousands
    separators are kept whole so '150,000' is 150000, never 0."""
    txt = claim.get("study_population") or ""
    out = {"patients": None, "samples": None, "specimens": None, "observations": None,
           "cell_lines": None, "models": None}

    def grab(pat):
        m = re.search(pat, txt, re.I)
        if not m:
            return None
        n = int(m.group(1).replace(",", ""))
        return n if n > 0 else None

    adj = r"(?:[a-z][a-z-]*\s+){0,3}?"  # up to three adjectives before the head noun
    out["samples"] = grab(rf"\b({_INT_GROUP})\s+{adj}(?:samples?|wells?)\b")
    out["specimens"] = grab(rf"\b({_INT_GROUP})\s+{adj}(?:specimens?|biopsies|biopsy|lesions?)\b")
    out["observations"] = grab(rf"\b({_INT_GROUP})\s+{adj}(?:observations?|measurements?|data\s*points?)\b")
    out["cell_lines"] = grab(rf"\b({_INT_GROUP})\s+{adj}cell\s*lines?\b")
    out["models"] = grab(rf"\b({_INT_GROUP})\s+{adj}(?:xenografts?|organoids?|pdx\s*models?|mouse\s*models?)\b")
    # Patients: a number before a person noun, but only when that noun is the HEAD — i.e. it is not itself
    # an adjective in front of a specimen unit ("150,000 patient tumour samples" must NOT count as patients).
    out["patients"] = grab(rf"\b({_INT_GROUP})\s+(?:patients?|subjects?|individuals?|cases?|donors?|participants?)\b"
                           rf"(?!\s+{_SPECIMEN_UNIT})")
    if out["patients"] is None:  # a bare cohort size n=… is patients, unless a specimen unit follows it
        m = re.search(rf"\bn\s*=\s*({_INT_GROUP})\b", txt, re.I)
        if m and not re.search(rf"^\s*{_SPECIMEN_UNIT}", txt[m.end():], re.I):
            n = int(m.group(1).replace(",", ""))
            out["patients"] = n if n > 0 else None
    return out


def _n_patients(claim):
    """The distinct-patient count parsed from study_population, or None. A specimen/sample count is never
    reported here (see :func:`_study_counts`), so '150,000 patient tumour samples' yields None, not 150000."""
    return _study_counts(claim)["patients"]


def _science_fields(claim):
    """The structured scientific fields the milestone asks for, per evidence card."""
    ctx = claim.get("context") or {}
    return {
        "cancer_type": claim.get("cancer_type") or ctx.get("cancer_type"),
        "study_population": claim.get("study_population"),
        "n_patients": _n_patients(claim),
        "study_counts": {k: v for k, v in _study_counts(claim).items() if v is not None},
        "endpoint_or_assay": [hc.label(m) if hasattr(hc, "label") else m
                              for m in (ctx.get("measurement_classes") or [])] or [claim.get("measurement_type")],
        "quantitative_finding": claim.get("quote"),
        "limitations": claim.get("limitations"),
        "response_phenomena": [{"key": k, "label": _PHENOM_LABELS[k]} for k in response_phenomena(claim)],
    }


def cohort_overlap(cards, index):
    """Flag retrieved publications that draw on an OVERLAPPING patient cohort (same registered cohort key, e.g.
    a trial id or a shared dataset like TCGA). Returns a list of {cohort, cohort_label, publications:[…]} where
    more than one distinct publication in the answer shares the cohort — so a researcher does not count the same
    patients twice as if they were independent replications."""
    by_cohort = defaultdict(list)
    seen = set()
    for card in cards:
        cid = card.get("id")
        if cid is None or cid in seen:
            continue
        seen.add(cid)
        i = index.pos.get(cid)
        if i is None:
            continue
        claim = index.claims[i]
        pub = claim["source"].get("pmid") or claim["source"].get("doi") or claim["source"].get("citation")
        for key in (claim.get("cohort_keys") or []):
            by_cohort[key].append({"id": cid, "publication": pub,
                                   "citation": claim["source"].get("citation")})
    out = []
    for key, members in by_cohort.items():
        pubs = {m["publication"] for m in members}
        if len(pubs) > 1:
            out.append({"cohort": key, "cohort_label": hc.label(key) if hasattr(hc, "label") else key,
                        "n_publications": len(pubs), "publications": members,
                        "caution": "These publications report on an overlapping patient cohort; treat them as "
                                   "related evidence, not independent replications."})
    out.sort(key=lambda d: -d["n_publications"])
    return out


def _ranking_separation():
    """The explicit statement that retrieved literature is kept OUT of the numerical candidate ranking until an
    incremental predictive contribution is demonstrated on independent data. Cites the committed development
    result (the RAG comparison on the TESLA recognition benchmark)."""
    return {
        "literature_in_ranking": False,
        "statement": "Retrieved literature is shown as evidence only. It is NOT a feature in the numerical "
                     "candidate ranking. Adding retrieval on top of the shared-input recognition model showed no "
                     "incremental ranking gain on independent development data, so retrieval stays an evidence "
                     "display until such a gain is demonstrated.",
        "development_result": "vaccine_benchmark.py rag — shared-input model 5/6 vs binding 4/6 at coverage@3; "
                              "adding retrieval changed no shortlist (reported separately as development evidence).",
    }


def interpret(question, conclusion=None, specimen="", method=None):
    """Answer a free-text question with the registered method and lay out, for the researcher: the conclusion
    in plain words, supporting and contradicting evidence, whether each entry applies to the selected specimen,
    related evidence from other contexts that was NOT used, what is missing, the exact sources, and whether the
    conclusion was measured directly or needs inference."""
    st = state()
    index, model = st["index"], st["model"]
    if model is None:
        raise SystemExit("no trained model: python src/helios_evidence2.py train")
    if specimen not in SPECIMEN_CHOICES:
        raise ValueError(f"unknown specimen choice {specimen!r}")
    status = product_status()
    withhold = method is None and status["verdict_method"] is None
    method = method or status["verdict_method"] or status["evidence_method"]
    v = View(index, question, conclusion)
    for dim, vals in SPECIMEN_CHOICES[specimen].items():
        v.qctx[dim] = vals                      # the researcher's selected specimen overrides wording cues
    d = decide(method, index, v, model)
    asked = v.qctx
    support, against, other_context = [], [], []
    cand = candidates(index, v, model)
    P = predict_logistic(model["context"], features(index, v, model, cand, True))
    near = [cand[k] for k in sorted(range(len(cand)), key=lambda k: (-P[k], index.ids[cand[k]]))[:8]]
    cited = [index.pos[c] for c in d["cited"]] if not d["decline"] else []
    for i in dict.fromkeys(cited + near):
        cmp = hc.compare(asked, index.claims[i]["context"])
        card = _card(index, i)
        card["applies"] = cmp["applies"]
        card["applicability"] = [hc.describe_mismatch(dim, asked, index.claims[i]["context"]) for dim in cmp["mismatches"]]
        card["matches"] = cmp["matches"]
        card["science"] = _science_fields(index.claims[i])
        if not cmp["applies"]:
            if len(other_context) < 4:
                other_context.append(card)
            continue
        if i not in cited:
            continue
        verdict, p = stance_verdict(index, i, v, model)
        card["p_supports"] = round(p, 3)
        (support if verdict == "supported" else against).append(card)
    for card in support + against:
        for cf in card["contradictory_findings"]:
            against.append({"recorded_contradiction_of": card["id"], "statement": cf["statement"],
                            "citation": cf.get("citation"), "pmid": cf.get("pmid"), "doi": cf.get("doi"),
                            "url": (f"https://doi.org/{cf['doi']}" if cf.get("doi") else
                                    f"https://pubmed.ncbi.nlm.nih.gov/{cf['pmid']}/" if cf.get("pmid") else None)})
    for i in cited:
        for j in sorted(index.contradicts[i]):
            if j not in cited:
                c = _card(index, j)
                c["linked_as_contradicting"] = index.ids[i]
                against.append(c)
    missing = []
    if d["decline"]:
        missing.append(d.get("reason") or "no applicable entry")
    for card in other_context[:3]:
        if card["applicability"]:
            missing.append(f"Evidence on this topic exists but from another context ({card['applicability'][0]}).")
    if v.causal_q and not any(c["causal_design"] for c in support + against if "context" in c):
        missing.append("The question asks about cause; the applicable evidence is observational association.")
    if v.single_q:
        missing.append("The evidence describes groups of patients or models; it does not measure this patient.")
    basis = None
    if not d["decline"] and (support or against):
        lead = (support or against)[0]
        asked_meas = set(asked.get("measurement_classes") or [])
        direct = (not asked_meas or asked_meas & set(lead["context"]["measurement_classes"])) and \
            (not v.causal_q or lead["causal_design"]) and not v.single_q
        basis = "measured" if direct else "inferred"
    verdict = d["verdict"] if (support or against or d["decline"]) else "insufficient"
    if verdict != "insufficient" and conclusion is None:
        verdict = "supported"
    plain = VERDICT_TEXT[verdict]
    if withhold:
        verdict, plain = None, status["reason"]
    return {"question": question, "conclusion": conclusion, "specimen": specimen, "method": method,
            "method_label": METHOD_LABELS[method], "verdict": verdict, "plain_answer": plain,
            "verdict_status": status,
            "stance_note": "Whether an entry supports or goes against the conclusion is an automated reading of the "
                           "statement; check the quotation and source.",
            "declined": d["decline"], "reason": d.get("reason"), "measured_or_inferred": basis,
            "question_context": {k: hc.label(v_) for k, v_ in asked.items()},
            "supporting": support, "contradicting": against, "related_other_context": other_context,
            "cohort_overlap": cohort_overlap(support + against, index),
            "response_phenomena_key": [{"key": k, "label": lab} for k, lab in RESPONSE_PHENOMENA],
            "ranking_separation": _ranking_separation(),
            "missing_information": list(dict.fromkeys(missing)), "neural_available": v.has_neural,
            "research_use_only": "Research use only. Literature evidence, not a patient-level prediction or a "
                                 "treatment recommendation. Answer keys and checks are automated; no expert has "
                                 "reviewed them."}


def retrieve(question, specimen="", k=8):
    """Model-free structured literature retrieval for one research question (Part 7). Unlike interpret(), this
    does NOT require the trained decision model, so it works in a clean checkout: it ranks claims by lexical
    (BM25) and, where embeddings are present, neural similarity, then lays out each retrieved publication with
    the fields a reviewer needs — cancer type, study population and patient count, endpoint/assay, the
    quantitative finding (verbatim quote), limitations, which immune-response phenomenon it speaks to, and its
    DOI/PMID. It separates evidence that APPLIES to the selected specimen from related other-context evidence,
    maps overlapping patient cohorts across the retrieved publications, and states that this literature is kept
    OUT of the numerical candidate ranking. It makes no supported/contradicted verdict (that needs the tested
    model); it is retrieval + structured display only."""
    st = state()
    index = st["index"]
    if specimen not in SPECIMEN_CHOICES:
        raise ValueError(f"unknown specimen choice {specimen!r}")
    v = View(index, question)
    for dim, vals in SPECIMEN_CHOICES[specimen].items():
        v.qctx[dim] = vals
    bm, bmn = v.bm, v.bmn
    order = [i for i in range(len(index.claims)) if bm[i] > 0]
    if v.has_neural:
        order.sort(key=lambda i: (-(0.5 * float(bmn[i]) + 0.5 * float(v.nn[i])), index.ids[i]))
    else:
        order.sort(key=lambda i: (-float(bm[i]), index.ids[i]))
    order = order[:max(k * 3, 24)]
    applies, other = [], []
    for i in order:
        cmp = hc.compare(v.qctx, index.claims[i]["context"])
        card = _card(index, i)
        card["applies"] = cmp["applies"]
        card["applicability"] = [hc.describe_mismatch(dim, v.qctx, index.claims[i]["context"])
                                 for dim in cmp["mismatches"]]
        card["matches"] = cmp["matches"]
        card["science"] = _science_fields(index.claims[i])
        (applies if cmp["applies"] else other).append(card)
        if len(applies) >= k and len(other) >= 4:
            break
    applies, other = applies[:k], other[:4]
    return {
        "question": question, "specimen": specimen,
        "specimen_label": SPECIMEN_LABELS.get(specimen, specimen),
        "question_context": {kk: hc.label(vv) for kk, vv in v.qctx.items()},
        "retrieval_method": "lexical BM25" + (" + neural sentence similarity" if v.has_neural else ""),
        "neural_available": v.has_neural,
        "n_retrieved": len(applies) + len(other),
        "applicable_evidence": applies,
        "related_other_context": other,
        "cohort_overlap": cohort_overlap(applies + other, index),
        "response_phenomena_key": [{"key": kk, "label": lab} for kk, lab in RESPONSE_PHENOMENA],
        "ranking_separation": _ranking_separation(),
        "no_verdict_note": "This is retrieval and structured display only. A supported/contradicted verdict "
                           "needs the context-aware model, which is gated behind the expert-review key policy "
                           "and is not loaded here.",
        "research_use_only": "Research use only. Literature evidence, not a patient-level prediction or a "
                             "treatment recommendation.",
    }


SPECIMEN_LABELS = {"": "Not specified", "tumor_tissue": "Tumour tissue", "tumor_primary": "Primary tumour tissue",
                   "tumor_metastasis": "Metastasis tissue", "tumor_infiltrating": "Tumour-infiltrating immune cells",
                   "blood_cells": "Peripheral blood cells", "plasma_or_serum": "Plasma or serum",
                   "lymph_node": "Lymph node", "cultured_cells": "Cultured cells or cell lines"}


def _table_row(name, m):
    return {"method": name, "label": METHOD_LABELS[name],
            **{k: m[k] for k in ("verdict_accuracy", "evidence_decision_accuracy", "accuracy_among_delivered_answers",
                                 "unsupported_conclusion_rate_among_delivered", "correct_abstention_rate",
                                 "incorrect_abstention_rate", "citation_accuracy_among_delivered")},
            "answers_delivered": m["answers_delivered"]}


def overview():
    """Everything the Biology tab shows about library 2 and how its methods were tested."""
    lib = load_library()
    c = lib["counts"]
    out = {"format": lib["format"], "version": lib["version"], "counts": {
               "claims": len(lib["claims"]), "new_literature_claims": c.get("new_literature_claims_verified"),
               "publications": c.get("distinct_publications"), "study_families": c.get("distinct_study_families"),
               "reserved_test_claims": c.get("by_split", {}).get("test"),
               "negative_or_inconclusive": c.get("negative_or_inconclusive_findings"),
               "with_contradictions_recorded": c.get("claims_with_contradictory_findings_recorded"),
               "by_context": c.get("by_context")},
           "verification_rule": lib["verification_rule"],
           "not_reachable": lib.get("sources_not_reachable_from_the_build_environment"),
           "specimens": [{"value": k, "label": v} for k, v in SPECIMEN_LABELS.items()],
           "status": product_status(), "methods": METHOD_LABELS,
           "interpret_available": MODEL_PATH.exists(), "retrieval_available": True}
    audit = EXP / "claim-audit.json"
    if audit.exists():
        a = json.loads(audit.read_text(encoding="utf-8"))
        out["claim_audit"] = {k: a[k] for k in ("what", "sample", "material_statement_error_rate",
                                                "material_context_error_rate", "statement_verdicts")}
    if CV_PATH.exists():
        cv = json.loads(CV_PATH.read_text(encoding="utf-8"))
        out["development_cv"] = {"n": cv["n_written"], "rows": [_table_row(m, cv["written_questions_with_a_conclusion"][m])
                                                                for m in METHODS]}
    if BENCH_PATH.exists():
        b = json.loads(BENCH_PATH.read_text(encoding="utf-8"))
        out["test"] = {"n": b["n_test_questions"], "key_verdicts": b["key_verdicts"],
                       "rows": [_table_row(m, b["scientific_interpretation_and_retrieval"][m]) for m in METHODS],
                       "paired": b["paired"], "requirements": b["registered_requirements"],
                       "unseen_study_families": {"n": b["unseen_study_families"]["n"],
                                                 "rows": [_table_row(m, b["unseen_study_families"]["methods"][m])
                                                          for m in METHODS]},
                       "by_cancer_type": b["by_cancer_type"], "by_specimen": b["by_specimen"]}
    if PREREG_PATH.exists():
        pr = json.loads(PREREG_PATH.read_text(encoding="utf-8"))
        out["preregistration"] = {"created": pr["created"], "requirements": pr["requirements"],
                                  "product_rule": pr["product_rule"], "comparator": pr["comparator"]}
    return out


# ------------------------------------------------------------------------------- question pipeline (build)

WRITE_TARGET = {"dev": 360, "test": 400}
WRITE_FILES = 4
JUDGE_CHUNK = 45


def export_writer_inputs(lib=None):
    """Entries handed to the question writers. Test writers only ever see reserved-test entries; development
    writers only development entries (library-2 additions; library-1 entries already have questions)."""
    lib = lib or load_library()
    out = {}
    for split in ("dev", "test"):
        pool = [c for c in lib["claims"] if c["split"] == split and c["origin"] == "library-2"
                and c["source"]["database"] == "PubMed"]
        rng = random.Random(f"{SEED}:writer:{split}")
        pool = sorted(pool, key=lambda c: c["id"])
        rng.shuffle(pool)
        pool = pool[:WRITE_TARGET[split]]
        for n in range(WRITE_FILES):
            part = pool[n::WRITE_FILES]
            items = [{"id": c["id"], "statement": c["statement"], "study_population": c["study_population"],
                      "context": c["context"], "limitations": c["limitations"]} for c in part]
            p = BUILD / f"write_in_{split}_{n}.json"
            p.write_text(json.dumps(items, indent=1, ensure_ascii=False), encoding="utf-8")
            out[p.name] = len(items)
    return out


def _family_of(index, q):
    if q.get("seed") and q["seed"] in index.pos:
        return index.claims[index.pos[q["seed"]]]["study_family"]
    for g in q.get("v1_gold") or []:
        if g in index.pos:
            return index.claims[index.pos[g]]["study_family"]
    return "q:" + q["id"]


def collect_questions(index):
    """All questions without keys: library-1 benchmark questions (development) + written questions."""
    qs = []
    for q in json.loads(V1_QUESTIONS.read_text(encoding="utf-8"))["questions"]:
        qs.append({"id": "v1_" + q["id"], "set": "dev", "origin": "library-1 benchmark", "question": q["question"],
                   "conclusion": None, "seed": None, "intended": None, "shift": None,
                   "category": q.get("category"), "v1_gold": list(q.get("gold_claims") or [])})
    for split in ("dev", "test"):
        for p in sorted(BUILD.glob(f"questions_{split}_*.json")):
            for w in json.loads(p.read_text(encoding="utf-8")):
                if not w.get("question") or w.get("seed") not in index.pos:
                    continue
                if index.claims[index.pos[w["seed"]]]["split"] != split:
                    raise SystemExit(f"{w['qid']}: seed is not a {split} entry")
                qs.append({"id": w["qid"], "set": split, "origin": "written from one library entry",
                           "question": " ".join(w["question"].split()), "conclusion": " ".join(w["conclusion"].split()),
                           "seed": w["seed"], "intended": w["intended"], "shift": w.get("shift"), "category": None})
    for q in qs:
        q["family"] = _family_of(index, q)
    return qs


def cache_question_vectors(texts):
    """Encode and save question / conclusion vectors so the benchmark reproduces without the encoder."""
    np = _np()
    import helios_encoder
    enc = helios_encoder.get()
    if enc is None:
        raise SystemExit("encoder not installed: python src/helios_encoder.py fetch")
    texts = sorted(set(texts))
    vec = enc.encode(texts)
    np.savez_compressed(QVEC_PATH, texts=np.array(texts), vectors=vec.astype(np.float16))
    _QCACHE.clear()
    return len(texts)


def pooling_model():
    """For development pools before anything is trained: library-1's graph settings."""
    m1 = json.loads((ROOT / "experiments" / "evidence-library-1" / "model.json").read_text(encoding="utf-8"))
    return {"graph": {"lambda": m1["kg"]["lambda"], "mu": m1["kg"]["mu"], "guard": m1["kg"].get("guard")},
            "thresholds": {"keyword": None, "neural": None, "graph": None, "relevance": 0.0, "context": 0.0}}


def write_pools(split, model=None):
    """Blinded judging inputs: for every question, the top entries of every method (+ the writer's seed entry,
    + library-1 gold entries) in random order under neutral labels. The mapping stays in the build directory."""
    if split == "test":
        # the reserved test stays sealed until the frozen model is pre-registered and committed
        if model is None or not PREREG_PATH.exists():
            raise SystemExit("test pools need the frozen model and its pre-registration")
        ctx = hi.Ctx()
        hi.library_digests(ctx)
        m_sha = hi.model_digest(ctx, model)
        if ctx.problems or json.loads(PREREG_PATH.read_text(encoding="utf-8"))["frozen_model_sha256"] != m_sha:
            raise SystemExit("test pools: the model is not the pre-registered frozen model " + "; ".join(ctx.problems))
    hi.require("questions")
    st = state()
    index = st["index"]
    qs = [q for q in collect_questions(index) if q["set"] == split]
    trained = model is not None
    model = model or pooling_model()
    items, mapping = [], {}
    for q in qs:
        v = View(index, q["question"], q["conclusion"])
        pool = []
        if trained:
            for m in METHODS:
                pool += decide(m, index, v, model)["cited"][:JUDGE_TOP]
        else:
            for s in (v.bm, v.kg(model), v.nn if v.has_neural else None):
                if s is not None:
                    pool += [index.ids[i] for i in _order(s, index.ids)[:4]]
        pool += [q["seed"]] if q["seed"] else []
        pool += [g for g in q.get("v1_gold") or [] if g in index.pos]
        pool = sorted(set(pool))
        rng = random.Random(f"{SEED}:pool:{q['id']}")
        rng.shuffle(pool)
        labels = {f"C{k + 1}": cid for k, cid in enumerate(pool)}
        mapping[q["id"]] = labels
        cands = []
        for lab, cid in labels.items():
            c = index.claims[index.pos[cid]]
            cands.append({"label": lab, "statement": c["statement"], "quotation": c["quote"],
                          "study_population": c["study_population"], "context": hc.summary_line(c["context"]),
                          "cancer": c.get("cancer_type", ""), "limitations": c["limitations"]})
        items.append({"qid": q["id"], "question": q["question"], "conclusion": q["conclusion"], "candidates": cands})
    rng = random.Random(f"{SEED}:chunks:{split}")
    rng.shuffle(items)
    for old in BUILD.glob(f"judge_in_{split}_*.json"):
        old.unlink()
    for n in range(0, len(items), JUDGE_CHUNK):
        (BUILD / f"judge_in_{split}_{n // JUDGE_CHUNK}.json").write_text(
            json.dumps(items[n:n + JUDGE_CHUNK], indent=1, ensure_ascii=False), encoding="utf-8")
    (BUILD / f"judge_map_{split}.json").write_text(json.dumps(mapping, indent=1), encoding="utf-8")
    return {"questions": len(items), "files": (len(items) + JUDGE_CHUNK - 1) // JUDGE_CHUNK,
            "mean_candidates": round(sum(len(i["candidates"]) for i in items) / max(1, len(items)), 2)}


LABELS = ("supports", "contradicts", "related_not_applicable", "irrelevant")


judge_problems = hi.judge_problems   # one definition, shared with the integrity checks


def derive_keys(split):
    """Answer keys re-derived from the judging map and the completed key files (nothing else)."""
    mapping = json.loads((BUILD / f"judge_map_{split}.json").read_text(encoding="utf-8"))
    keys = {}
    for p in sorted(BUILD.glob(f"judge_in_{split}_*.json")):
        jp = BUILD / p.name.replace("judge_in_", "judge_")
        items = json.loads(p.read_text(encoding="utf-8"))
        if not jp.exists():
            raise SystemExit(f"missing {jp.name}")
        judged = json.loads(jp.read_text(encoding="utf-8"))
        probs = judge_problems(items, judged)
        if probs:
            raise SystemExit(f"{jp.name}: {probs[:5]}")
        for j in judged:
            m = mapping[j["qid"]]
            # 1. relevance and 2. stance: kept exactly as labelled, whatever the verdict
            k = {lab: sorted(m[c] for c, v in j["labels"].items() if v == lab) for lab in LABELS}
            k["applicable"] = sorted(k["supports"] + k["contradicts"])
            k["stance_conflict"] = bool(k["supports"]) and bool(k["contradicts"])
            # 3. sufficiency: the verdict; "insufficient" withholds a conclusion but never hides applicable entries
            k.update(verdict=j["verdict"], directness=j.get("directness"), missing=j.get("missing"),
                     judged=sorted(m.values()))
            keys[j["qid"]] = k
    return keys


def _stored_keys_match(split):
    """Keys in questions.json must equal keys re-derived from the frozen files; hand edits stop evaluation."""
    derived = derive_keys(split)
    stored = {q["id"]: q["key"] for q in load_questions()["questions"] if q["set"] == split}
    if stored != derived:
        diff = sorted(set(stored) ^ set(derived)) + sorted(k for k in set(stored) & set(derived)
                                                           if stored[k] != derived[k])
        raise SystemExit(f"answer keys in {QUESTIONS_PATH.name} differ from the frozen {split} key files "
                         f"({len(diff)} questions, e.g. {diff[:3]}); evaluation stopped")
    return len(stored)


KEY_BASIS = {
    hi.AUTOMATED: "automated: a separate judge saw the question, the proposed conclusion and the pooled entries in "
                  "random order under neutral labels, without the writer's intended answer; not expert review",
    hi.HUMAN: "independent expert review: two verified reviewers agreed, or a third adjudicated, blinded to the "
              "writer's intended answer and to automated assessments (see the review history)",
}


def ingest(split):
    """Turn the judge's labels into answer keys. Requires complete, valid keys that correspond exactly to the
    questions, judging inputs and map, under the effective key policy. Relevance, stance and sufficiency are kept
    separately: applicable entries stay applicable (and are positive retrieval examples) when the verdict is
    insufficient, including when they conflict."""
    r = hi.require(f"keys:{split}")
    pools = r["info"][f"key_sources_{split}"]["pools"]
    pool_of = {it["qid"]: p.stem.replace("judge_in_", "") for p in BUILD.glob(f"judge_in_{split}_*.json")
               for it in json.loads(p.read_text(encoding="utf-8"))}
    st = state()
    index = st["index"]
    keys = derive_keys(split)
    qs_all = collect_questions(index)
    old = {q["id"]: q for q in load_questions()["questions"]} if QUESTIONS_PATH.exists() else {}
    out = []
    for q in qs_all:
        if q["set"] == split:
            if q["id"] not in keys:
                continue
            q["key"] = keys[q["id"]]
            q["key_basis"] = KEY_BASIS[pools[pool_of[q["id"]]]]
            out.append(q)
        elif q["id"] in old:
            out.append(old[q["id"]])
    out.sort(key=lambda q: (q["set"], q["id"]))
    payload = {"format": "qhl-evidence-questions/3", "library_sha256": sha(load_library()["claims"]),
               "roles": {"question_writers": "separate automated writers; test writers saw only reserved-test entries",
                         "answer_keys": "per question, see key_basis (automated judges or independent expert review)",
                         "evaluation": "this module's deterministic scoring code"},
               "key_sources": {split: r["info"][f"key_sources_{split}"]["questions_by_source"]},
               "questions": out}
    QUESTIONS_PATH.write_text(json.dumps(payload, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return dict(Counter(q["key"]["verdict"] for q in out if q["set"] == split))


# ----------------------------------------------------------------------------------- train / cv / score

def dev_questions():
    return [q for q in load_questions()["questions"] if q["set"] == "dev" and "key" in q]


def train(write=True):
    hi.require("train")
    _stored_keys_match("dev")
    st = state()
    index = st["index"]
    qs = dev_questions()
    model = fit(index, qs)
    model["library_sha256"] = sha(st["lib"]["claims"])
    model["sha256"] = sha({k: v for k, v in model.items() if k != "sha256"})
    if write:
        MODEL_PATH.write_text(json.dumps(model, indent=1) + "\n", encoding="utf-8")
    _STATE["model"] = model
    return model


def cross_validate(folds=5, write=True):
    """Family-grouped cross-validation on development questions: every method refitted on 4/5 of the families
    and scored on the rest. This is the development estimate of what each component adds."""
    hi.require("train")
    _stored_keys_match("dev")
    st = state()
    index = st["index"]
    qs = dev_questions()
    views = _views(index, qs)
    fams = sorted({q["family"] for q in qs})
    rng = random.Random(SEED + ":cv")
    rng.shuffle(fams)
    fold_of = {f: k % folds for k, f in enumerate(fams)}
    out = {}
    for k in range(folds):
        train_q = [q for q in qs if fold_of[q["family"]] != k]
        test_q = [q for q in qs if fold_of[q["family"]] == k]
        m = fit(index, train_q, views)
        out.update(run_methods(index, test_q, m, views))
    written = [q for q in qs if q.get("conclusion")]
    res = {"format": "qhl-evidence-dev-cv/2", "folds": folds, "grouping": "study family of the question's seed entry",
           "n_questions": len(qs), "n_written": len(written),
           "all_development_questions": {m: metrics(qs, out, m) for m in METHODS},
           "written_questions_with_a_conclusion": {m: metrics(written, out, m) for m in METHODS},
           "paired": [paired(written, out, a, b, correct_verdict) for a, b in COMPARISONS]}
    if write:
        CV_PATH.write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    return res


COMPARISONS = [("ensemble", "graph"), ("ensemble", "graph_neural"), ("ensemble", "context"),
               ("context", "relevance"), ("relevance", "graph"), ("graph_neural", "graph"), ("graph", "keyword"),
               ("neural", "keyword")]


def _breakdown(qs, out, method, keyfn):
    groups = defaultdict(list)
    for q in qs:
        groups[keyfn(q)].append(q)
    return {g: {"n": len(v), "verdict_accuracy": round(sum(correct_verdict(q, out[q["id"]][method]) for q in v) / len(v), 4),
                "unsupported_conclusions": sum(1 for q in v if not out[q["id"]][method]["decline"]
                                               and not correct_verdict(q, out[q["id"]][method]))}
            for g, v in sorted(groups.items(), key=lambda kv: -len(kv[1]))}


def score(write=True):
    """Score the frozen methods once on the reserved test questions. Refuses unless the model is the one the
    pre-registration names; a second run must reproduce the stored result exactly."""
    gate = hi.require("score")
    _stored_keys_match("test")
    st = state()
    index, model = st["index"], st["model"]
    prereg = json.loads(PREREG_PATH.read_text(encoding="utf-8"))
    if prereg["frozen_model_sha256"] != model["sha256"]:
        raise SystemExit("model differs from the pre-registered frozen model; refusing to score")
    if prereg["library_sha256"] != sha(st["lib"]["claims"]):
        raise SystemExit("library differs from the pre-registered library; refusing to score")
    qs = [q for q in load_questions()["questions"] if q["set"] == "test"]
    if sha(sorted((q["id"], q["question"], q["conclusion"]) for q in qs)) != prereg["test_questions_sha256"]:
        raise SystemExit("test questions differ from the pre-registered set; refusing to score")
    if any("key" not in q for q in qs):
        raise SystemExit("every pre-registered test question needs an answer key before scoring")
    out = run_methods(index, qs, model)
    seed_ctx = {q["id"]: index.claims[index.pos[q["seed"]]]["context"] for q in qs}

    def cancer(q):
        asked = hc.read_question(q["question"]).get("cancer_type")
        return asked[0] if asked else seed_ctx[q["id"]]["cancer_type"]

    def specimen(q):
        asked = hc.read_question(q["question"]).get("specimen")
        return asked[0] if asked else seed_ctx[q["id"]]["specimen"]

    unseen = [q for q in qs if all(index.claims[index.pos[c]]["split"] == "test" for c in key_relevant(q))]
    res = {"format": "qhl-evidence-benchmark/2", "frozen_model_sha256": model["sha256"],
           "key_sources": {s_: gate["info"][f"key_sources_{s_}"]["questions_by_source"] for s_ in ("dev", "test")},
           "n_test_questions": len(qs), "key_verdicts": dict(Counter(q["key"]["verdict"] for q in qs)),
           "methods": METHOD_LABELS,
           "scientific_interpretation_and_retrieval": {m: metrics(qs, out, m) for m in METHODS},
           "paired": [paired(qs, out, a, b, correct_verdict) for a, b in COMPARISONS]
           + [paired(qs, out, a, b, correct_decision) | {"measure": "evidence_decision"} for a, b in COMPARISONS[:3]],
           "by_cancer_type": {m: _breakdown(qs, out, m, cancer) for m in ("ensemble", prereg["comparator"])},
           "by_specimen": {m: _breakdown(qs, out, m, specimen) for m in ("ensemble", prereg["comparator"])},
           "by_question_kind_written": {m: _breakdown(qs, out, m, lambda q: q["intended"]) for m in METHODS},
           "unseen_study_families": {"n": len(unseen),
                                     "note": "every test question was written from a study family no method saw "
                                             "during development; this subset is the questions whose key cites "
                                             "only reserved-test entries (or none)",
                                     "methods": {m: metrics(unseen, out, m) for m in METHODS}},
           "answers": out}
    res["registered_requirements"] = evaluate_requirements(prereg, res)
    if write:
        if BENCH_PATH.exists():
            old = json.loads(BENCH_PATH.read_text(encoding="utf-8"))
            if sha(old["answers"]) != sha(json.loads(json.dumps(out))):
                raise SystemExit("a stored test result exists and differs; the test set is scored once")
        BENCH_PATH.write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    return res


def test_question_digest(index=None):
    """Digest of the written reserved-test questions (id, question, conclusion), fixed before any key exists."""
    index = index or state()["index"]
    qs = [q for q in collect_questions(index) if q["set"] == "test"]
    return sha(sorted((q["id"], q["question"], q["conclusion"]) for q in qs)), len(qs)


# Registered before the reserved test questions are pooled, judged or scored. Values were chosen from the
# development cross-validation (development-cv.json) and the product's needs, never from test results.
COMPARATOR = "graph"
REQUIREMENTS = [
    {"id": "R1_better_than_comparator", "kind": "paired_lower_bound", "a": "ensemble", "b": COMPARATOR, "above": 0.0,
     "text": "ensemble verdict accuracy minus the library-1 graph method: lower end of the paired 95% bootstrap "
             "interval above zero"},
    {"id": "R2_few_unsupported_conclusions", "kind": "metric", "method": "ensemble",
     "metric": "unsupported_conclusion_rate_among_delivered", "at_most": 0.20,
     "text": "among answers the ensemble delivers, at most 20% reach a conclusion the answer key does not support"},
    {"id": "R3_cites_the_right_evidence", "kind": "metric", "method": "ensemble",
     "metric": "citation_accuracy_among_delivered", "at_least": 0.75,
     "text": "among delivered answers, at least 75% cite an entry the answer key marks as applicable"},
    {"id": "R4_declines_when_evidence_is_missing", "kind": "metric", "method": "ensemble",
     "metric": "correct_abstention_rate", "at_least": 0.60,
     "text": "on questions the key says the library cannot answer, the ensemble declines at least 60% of the time"},
]


def preregister(write=True):
    """Freeze: model digest, library digest, digest of the written test questions, requirements and the rule for
    what the Biology tab shows. Written and committed before test pooling, judging or scoring."""
    st = state()
    model = st["model"]
    if model is None:
        raise SystemExit("train first")
    if QUESTIONS_PATH.exists() and any(q["set"] == "test" for q in load_questions()["questions"]):
        raise SystemExit("test answer keys already exist; pre-registration must come first")
    if any(BUILD.glob("judge_in_test_*.json")) or any(BUILD.glob("judge_test_*.json")):
        raise SystemExit("test judging files already exist; pre-registration must come first")
    r = hi.require("train", model=model)
    ctx = hi.Ctx()
    hi.library_digests(ctx)
    hi.model_digest(ctx, model)
    if ctx.problems:
        raise SystemExit("; ".join(ctx.problems))
    digest = r["info"]["question_digest"]["test"]
    n = r["info"]["question_counts"]["test_written"]
    cv = json.loads(CV_PATH.read_text(encoding="utf-8")) if CV_PATH.exists() else None
    pr = {"format": "qhl-evidence-preregistration/2",
          "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
          "frozen_model_sha256": model["sha256"], "library_sha256": sha(st["lib"]["claims"]),
          "test_questions_sha256": digest, "n_test_questions": n,
          "development_cv_sha256": sha(cv) if cv else None,
          "development_key_sources": r["info"]["key_sources_dev"]["questions_by_source"],
          "human_keys_required": r["info"]["policy"]["human_keys_required"],
          "methods": METHOD_LABELS, "comparator": COMPARATOR, "candidate_for_the_product": "ensemble",
          "primary_measure": "verdict accuracy on reserved-test questions (supported / contradicted / insufficient)",
          "requirements": REQUIREMENTS,
          "product_rule": "The Biology tab gives a verdict from the ensemble only if every requirement passes. "
                          "Otherwise it gives no verdict: it lists entries ranked by the context-aware classifier with "
                          "their applicability to the selected specimen and the missing information, and says that "
                          "the verdict method did not pass its test.",
          "procedure": ["test questions were written by separate automated writers who saw only reserved-test "
                        "entries; their intended answers are never used for scoring",
                        "after this file is committed: pool the top entries of all seven frozen methods for each "
                        "test question, hand them to separate automated judges blinded to method and intended answer",
                        "score once; a repeated run must reproduce the stored answers exactly",
                        "no method, threshold or library entry is changed after this point"],
          "not_claimed": ["no patient-level predictive validation", "automated answer keys are not expert review",
                          "retrieval and interpretation accuracy say nothing about a patient's outcome"]}
    if write:
        PREREG_PATH.write_text(json.dumps(pr, indent=1) + "\n", encoding="utf-8")
    return pr


def evaluate_requirements(prereg, res):
    out = []
    for r in prereg["requirements"]:
        if r["kind"] == "paired_lower_bound":
            p = next(x for x in res["paired"] if x["a"] == r["a"] and x["b"] == r["b"] and "measure" not in x)
            ok = p["ci95"][0] > r["above"]
            value = p
        else:
            m = res["scientific_interpretation_and_retrieval"][r["method"]][r["metric"]]
            value = m
            ok = (m["rate"] is not None) and (m["rate"] <= r["at_most"] if "at_most" in r else m["rate"] >= r["at_least"])
        out.append({"id": r["id"], "passed": bool(ok), "value": value})
    return {"all_passed": all(x["passed"] for x in out), "items": out}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a1 = sub.add_parser("ask")
    a1.add_argument("question")
    a1.add_argument("conclusion", nargs="?")
    a1.add_argument("--method")
    rt = sub.add_parser("retrieve")
    rt.add_argument("question")
    rt.add_argument("--specimen", default="")
    rt.add_argument("-k", "--k", type=int, default=8)
    sub.add_parser("writer-inputs")
    p = sub.add_parser("pools"); p.add_argument("split", choices=["dev", "test"])
    i = sub.add_parser("ingest"); i.add_argument("split", choices=["dev", "test"])
    sub.add_parser("vectors")
    sub.add_parser("train")
    sub.add_parser("cv")
    sub.add_parser("preregister")
    sub.add_parser("score")
    a = ap.parse_args(argv)
    if a.cmd == "ask":
        print(json.dumps(ask(a.question, a.conclusion, a.method), indent=1))
    elif a.cmd == "retrieve":
        print(json.dumps(retrieve(a.question, a.specimen, a.k), indent=1))
    elif a.cmd == "writer-inputs":
        print(export_writer_inputs())
    elif a.cmd == "pools":
        print(write_pools(a.split, json.loads(MODEL_PATH.read_text(encoding="utf-8")) if a.split == "test" else None))
    elif a.cmd == "ingest":
        print(ingest(a.split))
    elif a.cmd == "vectors":
        qs = collect_questions(state()["index"])
        texts = [q["question"] + (" " + q["conclusion"] if q["conclusion"] else "") for q in qs]
        texts += [q["conclusion"] for q in qs if q["conclusion"]]
        print(cache_question_vectors(texts))
    elif a.cmd == "train":
        m = train()
        print(json.dumps({k: m[k] for k in ("thresholds", "graph", "ensemble", "fitted_on", "sha256")}, indent=1))
    elif a.cmd == "cv":
        r = cross_validate()
        for m in METHODS:
            x = r["written_questions_with_a_conclusion"][m]
            print(f"{m:13s} verdict {x['verdict_accuracy']['rate']}  decision {x['evidence_decision_accuracy']['rate']}  "
                  f"unsupported/delivered {x['unsupported_conclusion_rate_among_delivered']['rate']}")
    elif a.cmd == "preregister":
        r = preregister()
        print(json.dumps({k: r[k] for k in ("frozen_model_sha256", "library_sha256", "test_questions_sha256",
                                            "n_test_questions")}, indent=1))
    elif a.cmd == "score":
        r = score()
        print(json.dumps(r["registered_requirements"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
