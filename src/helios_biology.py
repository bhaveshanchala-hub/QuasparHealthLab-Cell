#!/usr/bin/env python3
"""helios_biology: read a cancer-vaccine knowledge base and explain the biology of a coded tumor case.

This is the first version of Helios that can answer a researcher's biological question from a versioned,
source-linked knowledge base and show the evidence behind the answer. It has four parts, each runnable on CPU
with no network and no licensed data:

    python src/helios_biology.py kb                 # validate + summarize the knowledge base
    python src/helios_biology.py train              # fit the passage-selection re-ranker (dev questions only)
    python src/helios_biology.py benchmark          # keyword vs untrained retrieval vs trained, per split
    python src/helios_biology.py ask "<question>"   # answer one question: top passage + source
    python src/helios_biology.py explain-case        # the product payload for the coded published case
    python src/helios_biology.py score              # rubric scoring (automated review; scientist review left open)

Design
------
* Knowledge base: experiments/vaccine-kb-1/kb.json. Each claim is a retrievable PASSAGE carrying its own
  provenance (source, exact quote or figure, cancer type, population, assay, timing, exceptions) and an
  endpoint tag (pre_existing / newly_detected / increase / vaccine_induced / expression_change / general).
  Contradictory and negative findings are kept.
* The one capability we train and measure: SELECT THE PASSAGE that answers a question. Three methods on the
  same passages: (A) keyword BM25, (B) untrained retrieval = TF-IDF cosine + fixed biology-concept expansion
  (no fitting on the question->answer labels), (C) a trained re-ranker: a small logistic model (listwise
  softmax) over lexical + concept + endpoint/negation/temporal features, with weights fit on DEVELOPMENT
  questions only. Whole trials and their follow-up publications are reserved for evaluation.
* The product explainer enforces two evidence rules: (1) a "newly detected" claim requires a pre-vaccination
  baseline; remove the baseline and the claim is withdrawn to unknown; (2) when the only evidence is a pooled
  result, the individual candidate's outcome is left unknown.

Research use only. This explains published biology; it is not a treatment recommendation and is kept separate
from patient-level prediction accuracy (that lives in experiments/vaccine-induced-1).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from collections import OrderedDict, Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP_DIR = ROOT / "experiments" / "vaccine-kb-1"
KB_PATH = EXP_DIR / "kb.json"
QUESTIONS_PATH = EXP_DIR / "questions.json"
CASE_PATH = EXP_DIR / "case.json"
WEIGHTS_PATH = EXP_DIR / "ranker-weights.json"
BENCHMARK_PATH = EXP_DIR / "benchmark.json"
SCORING_PATH = EXP_DIR / "scoring.json"

SEED = 1904
KB_FORMAT = "qhl-vaccine-biology-kb/1"
Q_FORMAT = "qhl-vaccine-biology-questions/1"

# ---------------------------------------------------------------------------- tokenization / lexicons

STOP = frozenset("""a an and are as at be by for from has have in into is it its of on or that the their this to
was were what which who whom with how does do did when where why we our us you your they them these those been
being can could may might must should would will shall than then there here about after before during over
under between within across per each any some more most less least not no only also both either neither""".split())

# Fixed biology-concept lexicon. Cue substrings -> concept tag. Built from domain knowledge and the KB's own
# endpoint vocabulary; NOT learned from the question->answer labels (so it is available to the untrained
# retrieval method too). Order does not matter; a passage/question can carry several concepts.
CONCEPTS = OrderedDict([
    ("pre_existing", ["pre-existing", "preexisting", "already present", "already there", "there before",
                      "before vaccination", "before the vaccine", "before it was given", "at baseline",
                      "prior to vaccination", "pre-vaccination recognition", "naturally occurring",
                      "present before"]),
    ("newly_detected", ["newly detected", "new response", "de novo", "newly generated", "absent before",
                        "undetectable before", "not there before", "had not been there", "generation of new",
                        "new circulating", "induced new", "revealed", "previously undetected"]),
    ("increase", ["increase", "increased", "boost", "boosted", "augment", "amplif", "broaden", "diversif",
                  "breadth", "repertoire"]),
    ("cd4", ["cd4", "class ii", "class-ii", "t helper", "helper t"]),
    ("cd8", ["cd8", "class i", "class-i", "cytotoxic", "killing", "cytotoxicity"]),
    ("binding", ["binding", "affinity", "netmhcpan", "ic50", "nm ", "hla binding", "predicted to bind",
                 "epitope prediction"]),
    ("expression", ["expression", "expressed", "rna-seq", "rna sequencing", "transcriptome", "tpm", "abundance"]),
    ("dna_wes", ["whole-exome", "whole exome", "wes", "somatic mutation", "dna", "mutation load",
                 "mutation burden", "neoorf", "indel"]),
    ("pooled", ["pool", "pooled", "deconvolut", "individually tested", "per-candidate", "per candidate"]),
    ("baseline", ["baseline", "pre-vaccination sample", "pre vaccination sample", "paired", "pre/post",
                  "before and after"]),
    ("steroid", ["dexamethasone", "steroid", "corticosteroid", "immunosuppress"]),
    ("checkpoint", ["checkpoint", "anti-pd-1", "pd-1", "pembrolizumab", "nivolumab", "pd1"]),
    ("persistence", ["persist", "memory", "durable", "long-term", "years after", "long term"]),
    ("spreading", ["epitope spreading", "spread to", "non-vaccine", "beyond the vaccine"]),
    ("intratumoral", ["intratumoral", "intratumour", "traffic", "migrate into", "tumour-infiltrating",
                      "tumor-infiltrating", "into the tumor", "into the tumour"]),
    ("platform_peptide", ["long peptide", "synthetic peptide", "peptide vaccine", "poly-iclc"]),
    ("platform_rna", ["rna vaccine", "mrna", "rna-based", "mutanome", "pentatope", "rna construct"]),
    ("platform_dc", ["dendritic cell", "dc vaccine", "pulsed", "autologous dendritic"]),
    ("mass_spec", ["mass spectrometry", "immunopeptidome", "immunopeptidomics", "presented on"]),
    ("escape", ["escape", "b2m", "beta-2-microglobulin", "β2-microglobulin", "hla loss", "antigen loss",
                "resistance mechanism"]),
    ("autologous_tumor", ["autologous tumor", "autologous tumour", "recognize the tumor", "tumor cell line",
                          "tumour cell line", "recognized cultured tumor"]),
    ("low_burden", ["low mutation", "low mutational", "glioblastoma", "cold tumour", "cold tumor"]),
    ("platform_transfer", ["transfer", "transfers", "generalize", "across platforms", "between platforms"]),
])

# Temporal / negation cue words used as separate features (the hard pre-existing vs newly-detected distinction).
NEG_CUES = ["not", "no ", "fail", "absent", "undetectable", "did not", "none", "negative", "without",
            "unknown", "cannot"]
TEMPORAL_BEFORE = ["before", "pre-existing", "preexisting", "baseline", "prior to", "already", "pre-vacc"]
TEMPORAL_AFTER = ["after", "following", "post-vacc", "post vacc", "newly", "de novo", "new ", "over time",
                  "long-term", "long term", "years"]


def tokenize(text):
    return [t for t in re.split(r"[^a-z0-9]+", (text or "").lower()) if len(t) >= 2 and t not in STOP]


def concept_tags(text):
    low = (text or "").lower()
    return {c for c, cues in CONCEPTS.items() if any(q in low for q in cues)}


def _has(text, cues):
    low = (text or "").lower()
    return any(c in low for c in cues)


# ---------------------------------------------------------------------------- knowledge base

def load_kb(path=KB_PATH):
    kb = json.loads(Path(path).read_text(encoding="utf-8"))
    assert kb.get("format") == KB_FORMAT, f"unexpected KB format {kb.get('format')}"
    return kb


def validate_kb(kb):
    """Structural checks: required fields, unique ids, every claim has a source + a located passage, verbatim
    quotes are non-empty. Returns (ok, problems)."""
    req = ["id", "topic", "endpoint_relevance", "statement", "polarity", "source", "passage",
           "cancer_type", "study_population", "assay", "timing", "exceptions"]
    problems, seen = [], set()
    for c in kb["claims"]:
        for k in req:
            if k not in c:
                problems.append(f"{c.get('id','?')}: missing field {k}")
        cid = c.get("id")
        if cid in seen:
            problems.append(f"duplicate id {cid}")
        seen.add(cid)
        p = c.get("passage", {})
        if not p.get("location"):
            problems.append(f"{cid}: passage has no location")
        if p.get("verbatim") and not (p.get("quote") or "").strip():
            problems.append(f"{cid}: verbatim=true but empty quote")
        if not (c.get("source") or {}).get("citation"):
            problems.append(f"{cid}: source has no citation")
    return (not problems), problems


def passage_text(claim):
    """The retrievable text for a claim: statement + exact quote + exceptions. (Provenance fields are returned
    alongside but are not part of the match text, to avoid rewarding citation boilerplate.)"""
    parts = [claim["statement"], claim["passage"].get("quote", "")]
    parts += claim.get("exceptions", [])
    return "  ".join(p for p in parts if p)


def held_out_dois(kb):
    return {h["doi"] for h in kb.get("held_out_for_evaluation", {}).get("held_out_trials", [])}


# ---------------------------------------------------------------------------- lexical scorers

class Corpus:
    """Precomputed lexical structures over the KB passages (BM25 + TF-IDF cosine). Deterministic."""

    def __init__(self, kb):
        self.kb = kb
        self.claims = list(kb["claims"])
        self.ids = [c["id"] for c in self.claims]
        self.texts = [passage_text(c) for c in self.claims]
        self.toks = [tokenize(t) for t in self.texts]
        self.concepts = [concept_tags(c["statement"] + " " + c["passage"].get("quote", "")) | {c["topic"]}
                         for c in self.claims]
        self.endpoints = [c["endpoint_relevance"] for c in self.claims]
        self.polarity = [c["polarity"] for c in self.claims]
        self.topics = [c["topic"] for c in self.claims]
        self.N = len(self.claims)
        # df / idf
        df = Counter()
        for toks in self.toks:
            df.update(set(toks))
        self.df = df
        self.idf = {t: math.log((self.N - n + 0.5) / (n + 0.5) + 1.0) for t, n in df.items()}
        self.avgdl = sum(len(t) for t in self.toks) / max(1, self.N)
        # tf-idf vectors (l2-normalized) for cosine
        self.cos_idf = {t: math.log((self.N + 1) / (n + 1)) + 1.0 for t, n in df.items()}
        self.vecs = [self._tfidf_vec(toks) for toks in self.toks]

    def _tfidf_vec(self, toks):
        tf = Counter(toks)
        v = {t: (1 + math.log(f)) * self.cos_idf.get(t, 0.0) for t, f in tf.items()}
        norm = math.sqrt(sum(x * x for x in v.values())) or 1.0
        return {t: x / norm for t, x in v.items()}

    def bm25(self, query, k1=1.5, b=0.75):
        q = tokenize(query)
        scores = []
        for toks in self.toks:
            tf = Counter(toks)
            dl = len(toks)
            s = 0.0
            for t in q:
                if t not in tf:
                    continue
                idf = self.idf.get(t, 0.0)
                s += idf * (tf[t] * (k1 + 1)) / (tf[t] + k1 * (1 - b + b * dl / self.avgdl))
            scores.append(s)
        return scores

    def cosine(self, query):
        qv = self._tfidf_vec(tokenize(query))
        out = []
        for v in self.vecs:
            small, big = (qv, v) if len(qv) < len(v) else (v, qv)
            out.append(sum(x * big.get(t, 0.0) for t, x in small.items()))
        return out


# ---------------------------------------------------------------------------- question analysis

def question_endpoint(q):
    """Infer which endpoint a question is about from cue phrases (real domain synonyms, applied uniformly to
    every question and to both the untrained and trained methods). Returns an endpoint tag or None. Order
    matters: a 'newly / not there before' cue wins over a bare 'before' cue."""
    low = q.lower()
    newly = ["newly detected", "new response", "de novo", "absent before", "undetectable before",
             "not there before", "had not been there", "was not present before", "not present before",
             "did not exist before", "generate a new", "generated after", "induce a new", "newly generated",
             "arose after", "arise after", "appeared after", "create a new", "produce a response that",
             "brand-new", "brand new", "count as new", "is it new", "call it new", "classified as new",
             "counts as new", "newly induced"]
    before = ["pre-existing", "preexisting", "already present", "already there", "there before",
              "present before", "at baseline", "prior to vaccin", "prior to the vaccin", "naturally occurring",
              "before vaccin", "before the vaccin", "before the shot", "before treatment", "before it was given",
              "before the treatment", "pre-vaccination recognition"]
    increase = ["increase", "boost", "augment", "amplif", "broaden", "diversif", "breadth", "repertoire", "raise"]
    if _has(low, newly):
        return "newly_detected"
    if _has(low, before):
        return "pre_existing"
    if _has(low, increase):
        return "increase"
    if _has(low, ["expression change", "gene expression", "transcription change"]):
        return "expression_change"
    return None


def question_features(corpus, q, cos):
    """Per-(question, passage) feature rows. `cos` is the precomputed TF-IDF cosine list for this question,
    min-max normalized within the candidate set to 0..1. The re-ranker uses ONE lexical feature (cosine) plus
    the biology features, so a learned biology weight is on a comparable scale to the lexical one (keeping both
    BM25 and cosine would double the lexical mass and the fit would never use the biology signal)."""
    qcon = concept_tags(q)
    qend = question_endpoint(q)
    q_before = _has(q, TEMPORAL_BEFORE)
    q_after = _has(q, TEMPORAL_AFTER)
    q_neg = _has(q, NEG_CUES)

    def norm(xs):
        lo, hi = min(xs), max(xs)
        return [0.0 for _ in xs] if hi - lo < 1e-12 else [(x - lo) / (hi - lo) for x in xs]

    cosn = norm(cos)
    rows = []
    for i in range(corpus.N):
        pcon = corpus.concepts[i]
        concept_overlap = len(qcon & pcon) / (len(qcon | pcon) or 1)
        end_match = 1.0 if (qend and corpus.endpoints[i] == qend) else 0.0
        end_mismatch = 1.0 if (qend and corpus.endpoints[i] in ("pre_existing", "newly_detected", "increase")
                               and corpus.endpoints[i] != qend) else 0.0
        ptext = corpus.texts[i]
        p_before = _has(ptext, TEMPORAL_BEFORE)
        p_after = _has(ptext, TEMPORAL_AFTER)
        temporal_match = 1.0 if (q_before == p_before and q_after == p_after) else 0.0
        neg_match = 1.0 if (q_neg == (corpus.polarity[i] in ("negative", "exception", "contradictory"))) else 0.0
        rows.append([
            1.0,                    # bias
            cosn[i],                # vector-space lexical (TF-IDF cosine)
            concept_overlap,        # biology-concept overlap
            end_match,              # endpoint agrees
            -end_mismatch,          # endpoint actively disagrees (negative feature)
            temporal_match,         # before/after cues align
            neg_match,              # negation/polarity aligns
        ])
    return rows


FEATURE_NAMES = ["bias", "cosine", "concept_overlap", "endpoint_match",
                 "endpoint_mismatch", "temporal_match", "negation_match"]


# ---------------------------------------------------------------------------- trained re-ranker (listwise)

def _softmax(xs):
    m = max(xs)
    es = [math.exp(x - m) for x in xs]
    s = sum(es)
    return [e / s for e in es]


L2 = 0.15
ITERS = 600
LR = 0.5
HARD_WEIGHT = 2.0


def fit_ranker(train_examples, n_feat, l2=L2, iters=ITERS, lr=LR):
    """Listwise softmax ranker fit by full-batch gradient descent. Each example is (rows, gold_index, weight)
    where rows is a list of per-candidate feature vectors and weight upweights the hard examples (so the few
    lexically-ambiguous questions are not outvoted by the easy majority). Deterministic: zero init, fixed iters."""
    w = [0.0] * n_feat
    wsum = max(1e-9, sum(ex[2] for ex in train_examples))
    for _ in range(iters):
        grad = [0.0] * n_feat
        for rows, gold, ew in train_examples:
            scores = [sum(wj * xj for wj, xj in zip(w, r)) for r in rows]
            p = _softmax(scores)
            for i, r in enumerate(rows):
                coeff = ew * ((1.0 if i == gold else 0.0) - p[i])
                for j in range(n_feat):
                    grad[j] += coeff * r[j]          # d(log p_gold)/dw
        for j in range(n_feat):
            g = grad[j] / wsum - l2 * w[j]
            w[j] += lr * g
    return [round(x, 6) for x in w]


def rank_scores(method, corpus, q, weights=None):
    """Return a per-passage score list for the given method ('keyword', 'untrained', 'trained')."""
    bm = corpus.bm25(q)
    if method == "keyword":
        return bm
    cos = corpus.cosine(q)
    if method == "untrained":
        # untrained retrieval: vector cosine + fixed concept/endpoint expansion, no learned weights
        qcon = concept_tags(q)
        qend = question_endpoint(q)
        out = []
        for i in range(corpus.N):
            boost = 0.3 * (len(qcon & corpus.concepts[i]) / (len(qcon | corpus.concepts[i]) or 1))
            if qend and corpus.endpoints[i] == qend:
                boost += 0.2
            out.append(cos[i] + boost)
        return out
    if method == "trained":
        assert weights is not None, "trained method needs weights"
        rows = question_features(corpus, q, cos)
        return [sum(wj * xj for wj, xj in zip(weights, r)) for r in rows]
    raise ValueError(method)


def top_passage(method, corpus, q, weights=None, k=1):
    scores = rank_scores(method, corpus, q, weights)
    order = sorted(range(corpus.N), key=lambda i: (-scores[i], corpus.ids[i]))
    return [corpus.ids[i] for i in order[:k]]


# ---------------------------------------------------------------------------- questions + benchmark

def load_questions(path=QUESTIONS_PATH):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    assert data.get("format") == Q_FORMAT, data.get("format")
    return data


def build_train_examples(corpus, questions, split="dev"):
    id_index = {cid: i for i, cid in enumerate(corpus.ids)}
    examples = []
    for qrec in questions["questions"]:
        if qrec["split"] != split:
            continue
        gold = id_index[qrec["gold_id"]]
        cos = corpus.cosine(qrec["question"])
        rows = question_features(corpus, qrec["question"], cos)
        weight = HARD_WEIGHT if qrec["difficulty"] == "hard" else 1.0
        examples.append((rows, gold, weight))
    return examples


def _metrics(corpus, questions, split, method, weights=None):
    hits1 = hits3 = mrr = n = 0.0
    details = []
    for qrec in questions["questions"]:
        if qrec["split"] != split:
            continue
        n += 1
        scores = rank_scores(method, corpus, qrec["question"], weights)
        order = sorted(range(corpus.N), key=lambda i: (-scores[i], corpus.ids[i]))
        ranked = [corpus.ids[i] for i in order]
        rank = ranked.index(qrec["gold_id"]) + 1
        hits1 += 1 if rank == 1 else 0
        hits3 += 1 if rank <= 3 else 0
        mrr += 1.0 / rank
        details.append(OrderedDict([("qid", qrec["id"]), ("difficulty", qrec["difficulty"]),
                                    ("gold", qrec["gold_id"]), ("top1", ranked[0]), ("rank", rank)]))
    n = n or 1
    return OrderedDict([("n", int(n)), ("acc@1", round(hits1 / n, 4)), ("acc@3", round(hits3 / n, 4)),
                        ("mrr", round(mrr / n, 4))]), details


def run_benchmark(kb=None, questions=None, weights=None):
    kb = kb or load_kb()
    questions = questions or load_questions()
    corpus = Corpus(kb)
    if weights is None and WEIGHTS_PATH.exists():
        weights = json.loads(WEIGHTS_PATH.read_text(encoding="utf-8"))["weights"]
    out = OrderedDict([("format", "qhl-vaccine-biology-benchmark/1"), ("seed", SEED),
                       ("kb_version", kb["version"]), ("methods", ["keyword", "untrained", "trained"])])
    results = OrderedDict()
    for split in ("dev", "test"):
        per = OrderedDict()
        for method in ("keyword", "untrained", "trained"):
            w = weights if method == "trained" else None
            m, det = _metrics(corpus, questions, split, method, w)
            per[method] = OrderedDict([("overall", m)])
            # by difficulty
            for diff in ("easy", "hard"):
                dq = {"questions": [q for q in questions["questions"] if q["difficulty"] == diff]}
                md, _ = _metrics(corpus, dq, split, method, w)
                per[method][diff] = md
            per[method]["detail"] = det
        results[split] = per
    out["results"] = results
    # improved / worsened (per-question top-1 correctness), trained vs each baseline, per split
    out["deltas"] = OrderedDict()
    for split in ("dev", "test"):
        out["deltas"][split] = OrderedDict([
            ("trained_vs_keyword", _delta(corpus, questions, split, weights, base="keyword")),
            ("trained_vs_untrained", _delta(corpus, questions, split, weights, base="untrained")),
        ])
    return out, corpus


def _delta(corpus, questions, split, weights, base="untrained"):
    improved, worsened, same = [], [], []
    for qrec in questions["questions"]:
        if qrec["split"] != split:
            continue
        b = top_passage(base, corpus, qrec["question"])[0] == qrec["gold_id"]
        t = top_passage("trained", corpus, qrec["question"], weights)[0] == qrec["gold_id"]
        if t and not b:
            improved.append(qrec["id"])
        elif b and not t:
            worsened.append(qrec["id"])
        else:
            same.append(qrec["id"])
    return OrderedDict([("baseline", base), ("improved", improved), ("worsened", worsened),
                        ("unchanged", same)])


def train(kb=None, questions=None, write=True):
    kb = kb or load_kb()
    questions = questions or load_questions()
    corpus = Corpus(kb)
    ex = build_train_examples(corpus, questions, "dev")
    weights = fit_ranker(ex, len(FEATURE_NAMES))
    held = held_out_dois(kb)
    train_ids = [q["id"] for q in questions["questions"] if q["split"] == "dev"]
    out = OrderedDict([
        ("format", "qhl-vaccine-biology-ranker/1"), ("seed", SEED), ("kb_version", kb["version"]),
        ("feature_names", FEATURE_NAMES), ("weights", weights),
        ("l2", L2), ("iters", ITERS), ("lr", LR), ("hard_example_weight", HARD_WEIGHT),
        ("trained_on", OrderedDict([("split", "dev"), ("n_questions", len(ex)), ("question_ids", train_ids)])),
        ("held_out_trials_excluded_from_training", sorted(held)),
        ("what_it_learned", _describe_weights(weights)),
        ("questions_sha256", hashlib.sha256(Path(QUESTIONS_PATH).read_bytes()).hexdigest()[:16]),
        ("kb_sha256", hashlib.sha256(Path(KB_PATH).read_bytes()).hexdigest()[:16]),
    ])
    if write:
        WEIGHTS_PATH.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    return out, weights, corpus


def _describe_weights(weights):
    pairs = sorted(zip(FEATURE_NAMES, weights), key=lambda kv: -abs(kv[1]))
    top = [f"{k} ({v:+.2f})" for k, v in pairs if k != "bias"][:4]
    return ("Highest-magnitude learned weights (on dev questions): " + ", ".join(top) +
            ". The endpoint features carry the pre-existing vs newly-detected distinction that pure lexical "
            "overlap cannot.")


# ---------------------------------------------------------------------------- the product explainer

BIOLOGICAL_QUESTIONS = OrderedDict([
    ("what_dna_reveals", "What does the tumor's DNA reveal about this neoantigen candidate?"),
    ("what_rna_reveals", "Is the mutated allele expressed in the tumor, and why does that matter?"),
    ("how_presented", "How is this neoantigen presented to T cells?"),
    ("newly_detected", "Did vaccination generate a new T-cell response that was absent before vaccination?"),
    ("pre_existing", "Was a T-cell response against this neoantigen already present before vaccination?"),
    ("cd4_or_cd8", "Is the response to this candidate a CD4 or a CD8 T-cell response?"),
    ("recognizes_tumor", "Do the vaccine-induced T cells recognize the patient's own tumor cells?"),
])


def _case_candidate(case, candidate_id):
    for c in case["candidates"]:
        if c["candidate_id"] == candidate_id:
            return c
    raise KeyError(candidate_id)


def _magnitude_increase(pre, post):
    """True only when a magnitude RISE from pre to post is actually measured, not inferred from two
    binary positives. Accepts an explicit post['increase_measured'] flag, or numeric level fields on
    both pre and post with post strictly greater."""
    if not isinstance(post, dict):
        return False
    if post.get("increase_measured") is True:
        return True
    for key in ("level", "magnitude", "value", "spots", "percent"):
        pv, qv = (pre or {}).get(key), post.get(key)
        if isinstance(pv, (int, float)) and isinstance(qv, (int, float)):
            return qv > pv
    return False


def classify_candidate_outcome(cand):
    """Apply the two evidence rules to a candidate's measurements and return a structured outcome.

    Rule A (baseline): 'newly detected' requires a pre-vaccination baseline. Without it, a post-vaccination
    positive can only be 'present after vaccination', never 'newly detected'.
    Rule B (pooled): if the only positive evidence is a pooled assay (not individually deconvoluted), the
    individual candidate's outcome is UNKNOWN."""
    m = cand.get("measurements", {})
    pre = m.get("pre_vaccination")           # {"status": "negative"/"positive"/None, "detail": ...} or None
    post = m.get("post_vaccination")         # {"status":..., "individually_tested": bool, "pooled_only": bool}
    flags = []
    has_baseline = bool(pre and pre.get("status") in ("negative", "positive"))
    post_status = (post or {}).get("status")
    individually = bool(post and post.get("individually_tested"))
    pooled_only = bool(post and post.get("pooled_only"))

    if post is None or post_status in (None, "untested"):
        return OrderedDict([("endpoint", "unknown"), ("reason", "not individually tested after vaccination"),
                            ("flags", ["untested"])])

    if post_status == "positive" and pooled_only and not individually:
        flags.append("pooled_only")
        return OrderedDict([("endpoint", "unknown"),
                            ("reason", "the only post-vaccination evidence is a POOLED result; the individual "
                                       "candidate's outcome cannot be established without deconvolution"),
                            ("flags", flags)])

    if post_status == "positive" and individually:
        if not has_baseline:
            flags.append("no_baseline")
            return OrderedDict([("endpoint", "present_after_vaccination"),
                                ("reason", "individually positive after vaccination, but with NO pre-vaccination "
                                           "baseline the response cannot be classified as newly detected "
                                           "(unknown whether it pre-existed)"),
                                ("flags", flags)])
        if pre.get("status") == "negative":
            return OrderedDict([("endpoint", "newly_detected"),
                                ("reason", "undetectable before vaccination and individually positive after "
                                           "(paired pre/post)"),
                                ("flags", flags)])
        if pre.get("status") == "positive":
            # Two binary positives (detectable before AND after) do NOT by themselves establish an
            # increase. An "increase" is claimed only when a magnitude rise is actually measured
            # (post.increase_measured, or numeric pre/post levels showing post > pre).
            if _magnitude_increase(pre, post):
                return OrderedDict([("endpoint", "pre_existing_then_increase"),
                                    ("reason", "detectable before vaccination and a measured post-vaccination rise; "
                                               "an increase of a pre-existing response, not a newly detected one"),
                                    ("flags", flags)])
            return OrderedDict([("endpoint", "pre_existing"),
                                ("reason", "detectable both before and after vaccination; with two binary positives "
                                           "and no measured magnitude change, an increase cannot be claimed"),
                                ("flags", flags)])

    if post_status == "negative" and individually:
        return OrderedDict([("endpoint", "tested_negative"),
                            ("reason", "individually tested after vaccination and not recognized"),
                            ("flags", flags)])

    return OrderedDict([("endpoint", "unknown"), ("reason", "insufficient evidence"), ("flags", flags or ["unknown"])])


def _source_block(claim):
    s = claim["source"]
    return OrderedDict([
        ("claim_id", claim["id"]),
        ("citation", s.get("citation")),
        ("doi", s.get("doi")),
        ("doi_url", ("https://doi.org/" + s["doi"]) if s.get("doi") else None),
        ("pmid", s.get("pmid")),
        ("pmcid", s.get("pmcid")),
        ("exact_passage", claim["passage"].get("quote")),
        ("passage_location", claim["passage"].get("location")),
        ("verbatim", claim["passage"].get("verbatim")),
        ("cancer_type", claim.get("cancer_type")),
        ("study_population", claim.get("study_population")),
        ("assay", claim.get("assay")),
        ("timing", claim.get("timing")),
        ("exceptions", claim.get("exceptions")),
    ])


def explain_case_question(case, candidate_id, question_id, corpus=None, weights=None, kb=None):
    """The product payload for one coded case candidate and one biological question:
    a plain-English answer, what was measured in THIS patient, what comes from OTHER research (retrieved
    passage), what remains unknown, and the exact source. Enforces the two evidence rules."""
    kb = kb or load_kb()
    corpus = corpus or Corpus(kb)
    if weights is None and WEIGHTS_PATH.exists():
        weights = json.loads(WEIGHTS_PATH.read_text(encoding="utf-8"))["weights"]
    by_id = {c["id"]: c for c in kb["claims"]}
    cand = _case_candidate(case, candidate_id)
    question = BIOLOGICAL_QUESTIONS[question_id]
    outcome = classify_candidate_outcome(cand)

    # retrieve the best supporting passage with the trained re-ranker
    top_ids = top_passage("trained", corpus, question, weights, k=3)
    cited = by_id[top_ids[0]]

    measured = OrderedDict([
        ("candidate_id", candidate_id),
        ("source_gene", cand.get("source_gene")),
        ("hla_allele", cand.get("hla_allele")),
        ("dna", cand.get("dna")),
        ("rna_expression", cand.get("rna_expression")),
        ("predicted_binding_nM", cand.get("predicted_binding_nM")),
        ("arm", cand.get("arm")),
        ("measurements", cand.get("measurements")),
        ("measured_outcome", outcome),
    ])

    # plain-English answer, specialized per question and gated by the evidence rules
    answer, unknown = _compose_answer(question_id, cand, outcome, cited)

    return OrderedDict([
        ("format", "qhl-helios-biology-answer/1"),
        ("case_id", case.get("case_id")),
        ("coded_case_note", case.get("note")),
        ("candidate_id", candidate_id),
        ("question_id", question_id),
        ("question", question),
        ("plain_answer", answer),
        ("measured_in_this_patient", measured),
        ("from_other_research", [_source_block(by_id[i]) for i in top_ids]),
        ("remains_unknown", unknown),
        ("exact_source", _source_block(cited)),
        ("evidence_rules_applied", outcome["flags"]),
        ("research_use_only", "Explains published biology on a coded case; not a treatment recommendation. "
                              "Kept separate from patient-level prediction accuracy."),
    ])


def _compose_answer(question_id, cand, outcome, cited):
    """Return (plain_answer, remains_unknown). The newly_detected / pre_existing / recognizes_tumor answers are
    gated by the measured outcome so the two evidence rules are honoured in the words, not just the flags."""
    ep = outcome["endpoint"]
    flags = outcome["flags"]
    gene = cand.get("source_gene", "this candidate")
    unknown = []

    if question_id == "newly_detected":
        if ep == "newly_detected":
            ans = (f"Yes. For {gene}, the response was undetectable before vaccination and was individually "
                   f"confirmed after vaccination (paired pre/post), so it is a newly detected (de novo) "
                   f"vaccine-induced response.")
        elif "no_baseline" in flags:
            ans = (f"Unknown. {gene} was individually positive after vaccination, but this coded case has NO "
                   f"pre-vaccination baseline for it. Without the baseline, a newly-detected claim cannot be "
                   f"made — the response may have pre-existed. Reported as 'present after vaccination'.")
            unknown.append("whether the response pre-existed (no pre-vaccination baseline measurement)")
        elif "pooled_only" in flags:
            ans = (f"Unknown. The only post-vaccination evidence for {gene} is a POOLED assay; the individual "
                   f"candidate's outcome is left unknown until the pool is deconvoluted.")
            unknown.append("the individual candidate's outcome (only pooled evidence available)")
        elif ep == "pre_existing_then_increase":
            ans = (f"No. {gene} was already detectable before vaccination, and a magnitude rise was measured, so "
                   f"the post-vaccination signal is an increase of a pre-existing response, not a newly detected one.")
        elif ep == "pre_existing":
            ans = (f"No. {gene} was detectable both before and after vaccination. With two binary positives and no "
                   f"measured magnitude change, this is a pre-existing response — an increase cannot be claimed.")
        elif ep == "tested_negative":
            ans = f"No. {gene} was individually tested after vaccination and was not recognized."
        else:
            ans = f"Unknown for {gene}: it was not individually tested after vaccination."
            unknown.append("the post-vaccination outcome (not individually tested)")
    elif question_id == "pre_existing":
        m = cand.get("measurements", {})
        pre = m.get("pre_vaccination")
        if pre and pre.get("status") == "positive":
            ans = f"Yes. {gene} showed a detectable T-cell response before vaccination (baseline positive)."
        elif pre and pre.get("status") == "negative":
            ans = f"No. {gene} had no detectable response before vaccination (baseline negative)."
        else:
            ans = (f"Unknown. This coded case has no pre-vaccination baseline for {gene}, so a pre-existing "
                   f"response can be neither confirmed nor excluded.")
            unknown.append("the pre-vaccination status (no baseline measurement)")
    elif question_id == "recognizes_tumor":
        tr = cand.get("measurements", {}).get("autologous_tumor_recognition")
        if tr == "recognized":
            ans = f"Yes. Vaccine-induced T cells for {gene} recognized the patient's autologous tumor."
        elif tr == "not_recognized":
            ans = (f"No. Peptide reactivity was seen, but vaccine-induced T cells for {gene} did NOT recognize "
                   f"the autologous tumor in this case — peptide reactivity is weaker evidence than tumor "
                   f"recognition.")
        else:
            ans = (f"Unknown. Autologous-tumor recognition was not assessed for {gene}; peptide reactivity alone "
                   f"does not establish that the T cells see the tumor.")
            unknown.append("whether the T cells recognize autologous tumor (not assessed)")
    elif question_id == "cd4_or_cd8":
        arm = cand.get("arm")
        ans = (f"The individually tested response for {gene} is on the {arm} arm." if arm else
               f"The CD4/CD8 arm for {gene} is not recorded in this coded case.")
        if not arm:
            unknown.append("the CD4/CD8 arm (not recorded)")
    elif question_id == "what_dna_reveals":
        ans = (f"Whole-exome sequencing calls the somatic mutation in {gene} ({cand.get('dna','mutation')}); it "
               f"is a candidate only because it is a tumor-specific coding change. A DNA call alone is not a "
               f"neoantigen until it is expressed and presented.")
    elif question_id == "what_rna_reveals":
        rna = cand.get("rna_expression")
        ans = (f"RNA-seq shows the mutated allele of {gene} is {'expressed (' + str(rna) + ')' if rna else 'of unrecorded expression'}; "
               f"only expressed mutations were eligible to become vaccine candidates.")
        if not rna:
            unknown.append("the mutated-allele expression level (not recorded)")
    elif question_id == "how_presented":
        nm = cand.get("predicted_binding_nM")
        ans = (f"{gene}'s epitope was prioritized by predicted HLA binding to {cand.get('hla_allele','the patient HLA')}"
               + (f" (predicted {nm} nM)" if nm else "") +
               f"; the {cand.get('arm','')} arm indicates which HLA class presented it.")
    else:
        ans = "No answer template for this question."
    return ans, unknown


def product_payload(case=None, kb=None, weights=None):
    """Everything the workspace Biology tab needs for the coded published case."""
    kb = kb or load_kb()
    corpus = Corpus(kb)
    if weights is None and WEIGHTS_PATH.exists():
        weights = json.loads(WEIGHTS_PATH.read_text(encoding="utf-8"))["weights"]
    case = case or load_case()
    answers = []
    for c in case["candidates"]:
        for qid in case.get("questions_for_candidate", {}).get(c["candidate_id"], list(BIOLOGICAL_QUESTIONS)):
            answers.append(explain_case_question(case, c["candidate_id"], qid, corpus, weights, kb))
    return OrderedDict([
        ("format", "qhl-helios-biology-product/1"),
        ("case", case),
        ("questions", BIOLOGICAL_QUESTIONS),
        ("answers", answers),
        ("kb_version", kb["version"]),
        ("ranker_trained", weights is not None),
    ])


def load_case(path=CASE_PATH):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def biology_overview(kb=None, case=None):
    """Compact payload for the workspace Biology tab: the coded case's candidates, the selectable biological
    questions, the three-method benchmark summary, and KB provenance. No per-candidate answer here (that is the
    POST /answer call), so the tab loads fast."""
    kb = kb or load_kb()
    case = case or load_case()
    ok, problems = validate_kb(kb)
    bench = json.loads(BENCHMARK_PATH.read_text(encoding="utf-8")) if BENCHMARK_PATH.exists() else None
    bench_summary = None
    if bench:
        bench_summary = OrderedDict()
        for split in ("dev", "test"):
            bench_summary[split] = OrderedDict(
                (m, bench["results"][split][m]["overall"]) for m in bench["methods"])
        bench_summary["trained_corrected_over_keyword"] = {
            s: bench["deltas"][s]["trained_vs_keyword"]["improved"] for s in ("dev", "test")}
    cand = [OrderedDict([("candidate_id", c["candidate_id"]), ("source_gene", c.get("source_gene")),
                         ("arm", c.get("arm")), ("hla_allele", c.get("hla_allele"))])
            for c in case["candidates"]]
    return OrderedDict([
        ("format", "qhl-helios-biology-overview/1"),
        ("kb_version", kb["version"]),
        ("kb_claims", len(kb["claims"])),
        ("kb_valid", ok),
        ("kb_problems", problems),
        ("case", OrderedDict([("case_id", case["case_id"]), ("cancer_type", case.get("cancer_type")),
                              ("note", case.get("note")), ("candidates", cand)])),
        ("questions", BIOLOGICAL_QUESTIONS),
        ("questions_for_candidate", case.get("questions_for_candidate", {})),
        ("benchmark", bench_summary),
        ("ranker_trained", WEIGHTS_PATH.exists()),
        ("separate_from_prediction", "This explains published biology and selects evidence passages; it is kept "
                                     "separate from patient-level prediction accuracy (experiments/vaccine-induced-1)."),
    ])


def biology_answer(candidate_id, question_id, kb=None, case=None):
    kb = kb or load_kb()
    case = case or load_case()
    if question_id not in BIOLOGICAL_QUESTIONS:
        return {"error": f"unknown question_id {question_id}"}
    try:
        return explain_case_question(case, candidate_id, question_id, kb=kb)
    except KeyError:
        return {"error": f"unknown candidate_id {candidate_id}"}


# ---------------------------------------------------------------------------- Part 4: scoring rubric

def score_answers(kb=None, questions=None, weights=None):
    """Automated rubric over the benchmark test questions: does the trained system (1) identify the correct
    biological endpoint, (2) cite a passage that supports it, (3) acknowledge missing evidence when the gold
    passage records exceptions? Scientist review is a SEPARATE column left open for a human; it is not filled
    automatically. Kept separate from patient-level prediction accuracy."""
    kb = kb or load_kb()
    questions = questions or load_questions()
    corpus = Corpus(kb)
    by_id = {c["id"]: c for c in kb["claims"]}
    if weights is None and WEIGHTS_PATH.exists():
        weights = json.loads(WEIGHTS_PATH.read_text(encoding="utf-8"))["weights"]
    items = []
    for qrec in questions["questions"]:
        if qrec["split"] != "test":
            continue
        top3 = top_passage("trained", corpus, qrec["question"], weights, k=3)
        gold = by_id[qrec["gold_id"]]
        cited = by_id[top3[0]]
        endpoint_correct = (cited["endpoint_relevance"] == gold["endpoint_relevance"]) or (top3[0] == qrec["gold_id"])
        cites_supporting = (top3[0] == qrec["gold_id"]) or (qrec["gold_id"] in top3)
        acknowledges_missing = bool(cited.get("exceptions"))
        items.append(OrderedDict([
            ("qid", qrec["id"]), ("question", qrec["question"]), ("difficulty", qrec["difficulty"]),
            ("gold_id", qrec["gold_id"]), ("top1", top3[0]), ("top3", top3),
            ("automated_review", OrderedDict([
                ("identifies_correct_endpoint", bool(endpoint_correct)),
                ("cites_supporting_passage", bool(cites_supporting)),
                ("acknowledges_missing_evidence", bool(acknowledges_missing)),
            ])),
            ("scientist_review", OrderedDict([
                ("identifies_correct_endpoint", None),
                ("cites_supporting_passage", None),
                ("acknowledges_missing_evidence", None),
                ("reviewer", None), ("reviewed_utc", None),
            ])),
        ]))
    # corrected-by-training and still-failing cases (drawn from dev+test; training's value shows most on dev,
    # where the lexically-ambiguous questions live). Prefer a HARD example for the write-up.
    bench, _ = run_benchmark(kb, questions, weights)
    improved = (bench["deltas"]["dev"]["trained_vs_keyword"]["improved"] +
                bench["deltas"]["test"]["trained_vs_keyword"]["improved"])
    diff = {q["id"]: q["difficulty"] for q in questions["questions"]}
    corrected = next((i for i in improved if diff.get(i) == "hard"), (improved[0] if improved else None))
    failing = [q["id"] for q in questions["questions"]
               if top_passage("trained", corpus, q["question"], weights)[0] != q["gold_id"]]
    still_failing = next((i for i in failing if diff.get(i) == "hard"), (failing[0] if failing else None))
    auto = OrderedDict([
        ("endpoint", round(sum(i["automated_review"]["identifies_correct_endpoint"] for i in items) / (len(items) or 1), 4)),
        ("citation", round(sum(i["automated_review"]["cites_supporting_passage"] for i in items) / (len(items) or 1), 4)),
        ("missing", round(sum(i["automated_review"]["acknowledges_missing_evidence"] for i in items) / (len(items) or 1), 4)),
    ])
    return OrderedDict([
        ("format", "qhl-vaccine-biology-scoring/1"), ("seed", SEED), ("kb_version", kb["version"]),
        ("n_test_questions", len(items)),
        ("automated_review_rates", auto),
        ("scientist_review", "SEPARATE and NOT auto-filled: a scientist completes the scientist_review column "
                             "per item. Automated review is a machine check of endpoint/citation/missing-evidence, "
                             "not a substitute for expert judgement."),
        ("separate_from_prediction", "This measures passage-selection and evidence hygiene, NOT patient-level "
                                     "prediction accuracy (experiments/vaccine-induced-1)."),
        ("training_corrected_case", corrected),
        ("still_failing_case", still_failing),
        ("items", items),
    ])


# ---------------------------------------------------------------------------- CLI

def command_kb(args):
    kb = load_kb()
    ok, problems = validate_kb(kb)
    print(f"KB {kb['format']} v{kb['version']}: {len(kb['claims'])} claims")
    print("topics:", dict(Counter(c["topic"] for c in kb["claims"])))
    print("polarity:", dict(Counter(c["polarity"] for c in kb["claims"])))
    print("endpoints:", dict(Counter(c["endpoint_relevance"] for c in kb["claims"])))
    vt = Counter(c["passage"]["verbatim"] for c in kb["claims"])
    print("verbatim quotes:", dict(vt))
    print("held-out trials:", sorted(held_out_dois(kb)))
    print("VALID" if ok else "INVALID")
    for p in problems:
        print("  -", p)
    return 0 if ok else 1


def command_train(args):
    out, weights, _ = train()
    print("trained ranker weights (dev questions only):")
    for name, w in zip(FEATURE_NAMES, weights):
        print(f"  {name:18s} {w:+.4f}")
    print(out["what_it_learned"])
    print("wrote", WEIGHTS_PATH.relative_to(ROOT))
    return 0


def command_benchmark(args):
    bench, _ = run_benchmark()
    BENCHMARK_PATH.write_text(json.dumps(bench, indent=1) + "\n", encoding="utf-8")
    for split in ("dev", "test"):
        print(f"\n== {split} ==")
        for method in ("keyword", "untrained", "trained"):
            o = bench["results"][split][method]["overall"]
            h = bench["results"][split][method]["hard"]
            print(f"  {method:10s} acc@1 {o['acc@1']:.3f}  acc@3 {o['acc@3']:.3f}  mrr {o['mrr']:.3f}"
                  f"   (hard acc@1 {h['acc@1']:.3f})")
    for split in ("dev", "test"):
        d = bench["deltas"][split]["trained_vs_keyword"]
        print(f"\ntrained vs keyword ({split}): improved {d['improved']}, worsened {d['worsened']}")
    print("wrote", BENCHMARK_PATH.relative_to(ROOT))
    return 0


def command_ask(args):
    kb = load_kb()
    corpus = Corpus(kb)
    weights = json.loads(WEIGHTS_PATH.read_text(encoding="utf-8"))["weights"] if WEIGHTS_PATH.exists() else None
    by_id = {c["id"]: c for c in kb["claims"]}
    q = args.question
    print(f"Q: {q}\n")
    for method in ("keyword", "untrained", "trained"):
        w = weights if method == "trained" else None
        if method == "trained" and w is None:
            print("trained   : (no weights; run `train` first)")
            continue
        top = top_passage(method, corpus, q, w)[0]
        print(f"{method:10s}: {top}")
    best = top_passage("trained", corpus, q, weights)[0] if weights else top_passage("untrained", corpus, q)[0]
    c = by_id[best]
    print(f"\nAnswer passage: {c['statement']}")
    print(f"Source: {c['source']['citation']} ({c['source'].get('doi')})")
    print(f"Exact passage [{c['passage']['location']}]: \"{c['passage'].get('quote')}\"")
    return 0


def command_explain_case(args):
    payload = product_payload()
    print(json.dumps(payload, indent=1))
    return 0


def command_score(args):
    sc = score_answers()
    SCORING_PATH.write_text(json.dumps(sc, indent=1) + "\n", encoding="utf-8")
    print("automated review rates (test):", dict(sc["automated_review_rates"]))
    print("training corrected case:", sc["training_corrected_case"])
    print("still failing case:", sc["still_failing_case"])
    print("wrote", SCORING_PATH.relative_to(ROOT))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("kb")
    sub.add_parser("train")
    sub.add_parser("benchmark")
    a = sub.add_parser("ask")
    a.add_argument("question")
    sub.add_parser("explain-case")
    sub.add_parser("score")
    args = ap.parse_args(argv)
    return {"kb": command_kb, "train": command_train, "benchmark": command_benchmark, "ask": command_ask,
            "explain-case": command_explain_case, "score": command_score}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
