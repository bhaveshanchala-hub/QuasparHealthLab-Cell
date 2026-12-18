"""Literature retrieval for Helios Studio.

This module connects the EXISTING evidence library (helios_evidence2, 1,582 verified claims from 1,548
publications) to Studio. It adds no new model and no new corpus.

Three rules hold everywhere in this file:

1. Retrieval NEVER touches the ranking. Studio orders targets by the measured/predicted binding value the
   case supplies, through vaccine_benchmark; nothing here feeds into that. The one evaluation that tested
   retrieval as a ranking feature (experiments/vaccine-benchmark-1/report-rag-1.md) changed 0 of 6
   shortlists, so retrieval stays an evidence display.

2. Nothing is paraphrased into a claim. Every item returned carries the library's own recorded statement,
   quote, citation, DOI/PMID, population, limitations and recorded contradictions. Helios does not write
   sentences about the biology.

3. Helios does not answer the question itself. On the committed held-out retrieval benchmark of the
   EARLIER library (experiments/evidence-library-1/benchmark.json, 63 questions, 42 answerable) lexical
   search put a correct passage first for 95.2% of answerable questions, but the automatic verdict built
   on top of it was right only 63.5% of the time and never abstained: it answered all 21 questions whose
   answer is not in the library. So Studio shows the retrieved passages and the researcher reads them. It
   states how closely each one matches and says plainly when nothing matches.

   That 95.2% is NOT the score of the library searched here. Library 2 has no benchmark scored by people
   (experiments/evidence-library-2/key-policy.json refuses automated keys), so no accuracy figure is
   stated for it anywhere.
"""
import math
import re
import threading
from collections import OrderedDict

LIBRARY_MODULE = "helios_evidence2"

# Lexical coverage below this floor means the library holds nothing close to the question. Calibrated on
# this library: ten plainly on-topic questions scored 0.666-1.460 and ten deliberately off-domain questions
# scored 0.000-0.502, so 0.58 separates them with margin on both sides. 25 further questions built from
# test-split claim entities scored 1.031-1.953 (correct claim ranked first 25/25). The separation is
# re-measured on every run by tests/test_studio_research.py.
COVERAGE_FLOOR = 0.58
MATCH_LIMIT = 6
SNIPPET = 320

QUESTIONS = OrderedDict([
    ("support", {
        "label": "What published evidence supports this?",
        "needs_text": True,
        "scope": "library",
        "blurb": "Verified passages whose wording matches yours. Read them: Helios does not judge support.",
    }),
    ("contradict", {
        "label": "Which studies report the opposite?",
        "needs_text": True,
        "scope": "library",
        "blurb": "Closely matching passages recorded as a negative or inconclusive finding, plus "
                 "contradictions the library records against a closely matching passage.",
    }),
    ("replication", {
        "label": "Has this been reported by more than one group?",
        "needs_text": True,
        "scope": "library",
        "blurb": "Counts distinct study families among the closely matching passages. This counts "
                 "retrieved papers, not a systematic review.",
    }),
    ("gaps", {
        "label": "What measurements are missing for this case?",
        "needs_text": False,
        "scope": "case",
        "blurb": "Read from the case record only. No literature is consulted.",
    }),
])

_STOP = frozenset("""a an and are as at be been by for from has have how in into is it its of on or that the
this to was were what when which who why with does do did not no been being there their them they then than
can could should would may might must will shall about above after again against all also any because before
below between both during each few further here if more most other over same so some such only own too very
study studies show shows shown report reports reported evidence patient patients""".split())


def _words(text):
    return [w for w in re.findall(r"[a-z0-9][a-z0-9\-]*", str(text).lower()) if w not in _STOP and len(w) > 2]


def _lib():
    """Import the evidence library lazily: Studio must start without numpy present."""
    import importlib
    return importlib.import_module(LIBRARY_MODULE)


_CACHE = {}
_INDEX_LOCK = threading.Lock()


def _index():
    """Publish one complete read-only library/index pair per process, retrying failed starts."""
    with _INDEX_LOCK:
        if "pair" not in _CACHE:
            ev = _lib()
            lib = ev.load_library()
            _CACHE["pair"] = (ev.Index(lib, None), lib)
        return _CACHE["pair"]


def warm():
    """Build the index ahead of the first question. Safe to call in a background thread; failures are
    silent because literature is an optional display, never part of ranking a case."""
    try:
        _index()
        return True
    except Exception:                                            # pragma: no cover - optional feature
        return False


def library_status():
    """What the literature side can do right now, with no claim about what it proves."""
    try:
        index, lib = _index()
    except Exception as exc:                                     # pragma: no cover - import/IO failure
        return OrderedDict([("available", False), ("reason", f"The evidence library did not load: {exc}")])
    claims = lib["claims"]
    pubs = {(c["source"] or {}).get("pmid") or (c["source"] or {}).get("doi") for c in claims}
    return OrderedDict([
        ("available", True),
        ("version", lib.get("version")),
        ("format", lib.get("format")),
        ("claims", len(claims)),
        ("publications", len([p for p in pubs if p])),
        ("study_families", len({c.get("study_family") for c in claims if c.get("study_family")})),
        ("method", "BM25 lexical search over verified claim statements"),
        ("method_note", "Lexical search only. The optional sentence encoder and the learned re-ranker are "
                        "not part of a clean installation, so Studio does not depend on them."),
        ("accuracy_measured", False),
        ("benchmark", "This library (version 2) has no accuracy benchmark scored by people, so no accuracy "
                      "figure is given for this search. An earlier, smaller library was scored on 63 "
                      "questions: lexical search put a correct passage first for 95.2% of the 42 answerable "
                      "ones. That figure describes the earlier library, not this one. The automatic verdict "
                      "tried there was correct for 63.5% and never abstained, which is why Helios shows "
                      "passages instead of answering."),
        ("ranking_weight", 0.0),
        ("ranking_note", "Literature has no weight in how targets are ordered."),
    ])


def _source(claim):
    src = claim.get("source") or {}
    return OrderedDict([
        ("citation", src.get("citation")),
        ("title", src.get("title")),
        ("doi", src.get("doi")),
        ("pmid", src.get("pmid")),
        ("pmcid", src.get("pmcid")),
        ("database", src.get("database")),
        ("identifier", "DOI" if src.get("doi") else "PMID" if src.get("pmid") else
                       (f"{src.get('database')} release" if src.get("database") else "none recorded")),
        ("year", claim.get("publication_year")),
    ])


def _match(claim, score, coverage):
    ctx = claim.get("context") or {}
    quote = (claim.get("quote") or "").strip()
    return OrderedDict([
        ("id", claim.get("id")),
        ("statement", claim.get("statement")),
        ("quote", quote[:SNIPPET] + ("…" if len(quote) > SNIPPET else "")),
        ("quote_location", "abstract"),       # library 2 quotes abstracts only; no page/figure locator
        ("source", _source(claim)),
        ("study_population", claim.get("study_population")),
        ("limitations", list(claim.get("limitations") or [])),
        ("contradictory_findings", list(claim.get("contradictory_findings") or [])),
        ("evidence_strength", claim.get("evidence_strength")),
        ("publication_type", claim.get("publication_type")),
        ("is_primary_research", bool(claim.get("is_primary_research"))),
        ("measurement_type", claim.get("measurement_type")),
        ("domain", claim.get("domain")),
        ("study_family", claim.get("study_family")),
        ("assay_context", OrderedDict([
            ("evidence_system", ctx.get("evidence_system")),
            ("species", ctx.get("species")),
            ("specimen", ctx.get("specimen")),
            ("cancer_type", ctx.get("cancer_type") or claim.get("cancer_type")),
            ("tumor_site", ctx.get("tumor_site")),
            ("immune_cell_source", ctx.get("immune_cell_source")),
            ("observation_level", ctx.get("observation_level")),
            ("evidence_design", ctx.get("evidence_design")),
            ("finding_direction", ctx.get("finding_direction")),
        ])),
        ("verified", bool((claim.get("verification") or {}).get("ok"))),
        ("verification_method", (claim.get("verification") or {}).get("method")),
        ("match_strength", round(float(score), 3)),
        ("question_coverage", round(float(coverage), 3)),
    ])


METHODS = ("passage", "legacy")
DIRECTION_WORDS = {"negative": "negative", "inconclusive": "inconclusive", "positive": "positive"}


def search(question, limit=MATCH_LIMIT, direction=None, method="passage"):
    """Retrieve verified claims whose wording matches `question`. Returns passages, never a verdict.

    Two questions are kept apart. `below_floor` says whether the library holds anything close to the
    question at all. Whether an individual passage is close is decided per passage: a passage is listed
    under `matches` only when its own coverage of the question clears the same floor. Passages that share
    some words but do not clear it are returned under `related`, flagged, and never counted. With a
    `direction` filter nothing loosely related is returned: a passage that merely shares a word and happens
    to be recorded as negative is not a study reporting the opposite.

    method="legacy" is the earlier behaviour, kept only so the two can be compared
    (src/studio_scorecard.py direction-filter): it applied the floor to the best passage in the library and
    then listed the top passages of the requested direction whatever their own coverage.
    """
    if method not in METHODS:
        raise ValueError(f"unknown retrieval method: {method}")
    text = (question or "").strip()
    if len(text) < 8 or not _words(text):
        return OrderedDict([("asked", text), ("matches", []), ("related", []), ("below_floor", True),
                            ("abstained", True),
                            ("reason", "Type a few words of the observation you want to look up.")])
    ev = _lib()
    index, _ = _index()
    # Match View's lexical scores exactly. Its other features are unused here and
    # can send arbitrary query text into an optional encoder's process-wide cache.
    bm = index.bm25(text)
    cov = bm / index.idf_mass(text)
    coverage = float(cov.max()) if len(cov) else 0.0
    below = coverage < COVERAGE_FLOOR
    order = ev._order(bm, index.ids)
    picked, related, seen = [], [], set()
    for pos in order:
        claim = index.claims[pos]
        ctx = claim.get("context") or {}
        if direction and ctx.get("finding_direction") not in direction:
            continue
        family = claim.get("study_family")
        if family and family in seen:              # one passage per study family: no padded citation lists
            continue
        own = float(cov[pos])
        close = own >= COVERAGE_FLOOR
        if method == "passage" and not close and (direction or own <= 0.0):
            break                                  # ordered by score, so nothing closer follows
        seen.add(family)
        match = _match(claim, bm[pos], coverage)
        match["passage_coverage"] = round(own, 3)
        match["close_match"] = close
        (picked if close or method == "legacy" else related).append(match)
        if len(picked) + len(related) >= limit:
            break
    if below:
        picked, related = [], []
    out = OrderedDict([
        ("asked", text),
        ("method", "BM25 lexical search over 1,582 verified claims"),
        ("relevance_rule", "each passage must clear the coverage floor on its own" if method == "passage"
                           else "legacy: only the best passage in the library must clear the coverage floor"),
        ("direction", list(direction) if direction else None),
        ("question_coverage", round(coverage, 3)),
        ("coverage_floor", COVERAGE_FLOOR),
        ("below_floor", below),
        ("abstained", not picked),
        ("matches", picked),
        ("related", related),
        ("study_families", len({m["study_family"] for m in picked if m["study_family"]})),
        ("ranking_weight", 0.0),
    ])
    if below:
        out["reason"] = ("Nothing in this library matches those words closely enough to show. The library "
                         "covers part of the field, so this is not evidence that no such study exists.")
    elif not picked and direction:
        kinds = " or ".join(DIRECTION_WORDS.get(d, str(d)) for d in direction)
        out["reason"] = (f"The library holds passages close to these words, but none of them is recorded as "
                         f"a {kinds} finding. That is not evidence that no such study exists: the library "
                         f"covers part of the field.")
    elif not picked:
        out["reason"] = ("No single passage matches those words closely enough to list as a match. The "
                         "library covers part of the field, so this is not evidence that no such study exists.")
    return out


# The five ways a measurement can stand in a case record. Studio shows them apart: a prediction is not a
# measurement, a withheld result is not an absent one, and an absent assay is not a negative result.
STATE_LABELS = OrderedDict([
    ("measured", "Measured"),
    ("predicted", "Predicted"),
    ("conflicting", "Conflicting"),
    ("withheld", "Withheld"),
    ("group", "Reported for a group, not this target"),
    ("unknown", "Not measured"),
])


def question_labels(mx):
    labels = OrderedDict((q["key"], q["label"]) for q in (mx or {}).get("questions") or [])
    labels.setdefault("autologous_recognition", "Recognized the patient's own tumour?")
    labels.setdefault("killing", "Tumour-cell killing shown?")
    return labels


def candidate_evidence(record, labels):
    """Classify one candidate's evidence by how it is known. Reads the case record only."""
    groups = OrderedDict((state, []) for state in STATE_LABELS)
    sources, counts = [], OrderedDict((state, 0) for state in STATE_LABELS)
    for key, label in labels.items():
        cell = record.get(key)
        if not isinstance(cell, dict) or "state" not in cell:
            continue
        state = cell.get("state") if cell.get("state") in STATE_LABELS else "unknown"
        item = OrderedDict([
            ("question", label), ("key", key), ("state", state), ("call", cell.get("call")),
            ("result", cell.get("result")), ("assay", cell.get("assay")),
            ("time_point", cell.get("time_point")), ("specimen", cell.get("specimen")),
            ("t_cell_source", cell.get("t_cell_source")), ("note", cell.get("note")),
        ])
        groups[state].append(item)
        counts[state] += 1
        for ref in cell.get("source_refs") or []:
            if ref.get("citation") and ref not in sources:
                sources.append(ref)
    return OrderedDict([
        ("counts", counts), ("by_state", groups), ("state_labels", STATE_LABELS),
        ("case_sources", sources),
        ("note", "A measurement that is absent was not performed in what was supplied. It is not a negative "
                 "result, and Helios does not fill it in."),
    ])


def _case_rows(case_data):
    mx = (case_data or {}).get("matrix") or {}
    return list(mx.get("candidates") or []), mx


def gaps(case_data, ids=None):
    """Missing measurements, read from the case record alone. No literature, no inference."""
    rows, mx = _case_rows(case_data)
    labels = question_labels(mx)
    wanted = set(ids or [])
    out = []
    for row in rows:
        cid = row.get("candidate_id")
        if wanted and cid not in wanted:
            continue
        ev = candidate_evidence(row, labels)
        pick = lambda state, field: [OrderedDict([("question", i["question"]), (field, i["result"])])
                                     for i in ev["by_state"][state]]
        out.append(OrderedDict([("candidate_id", cid),
                                ("missing", pick("unknown", "why")),
                                ("withheld", pick("withheld", "why")),
                                ("conflicting", pick("conflicting", "detail")),
                                ("group_only", pick("group", "detail")),
                                ("counts", ev["counts"])]))
    return OrderedDict([
        ("grounded_in", "case record"),
        ("candidates", out),
        ("case_conflicts", list(mx.get("conflicts") or [])),
        ("missing_inputs", list(mx.get("missing_inputs") or [])),
        ("note", "Read from the measurements present in this case. A missing measurement is not a negative "
                 "result: it means the assay is absent from what was supplied."),
    ])


def candidate_terms(case_data, candidate_id):
    """A retrieval query for one candidate, built only from fields the case already states."""
    rows, mx = _case_rows(case_data)
    row = next((r for r in rows if r.get("candidate_id") == candidate_id), None)
    if row is None:
        return ""
    bits = []
    for key in ("expressed", "displayed", "recognized_before"):
        cell = row.get(key)
        if isinstance(cell, dict) and cell.get("assay"):
            bits.append(str(cell["assay"]))
    tumour = mx.get("tumour_type")
    if tumour:
        bits.append(str(tumour))
    return " ".join(dict.fromkeys(bits))


def ask(case_data, kind, question=None, ids=None):
    """One answer for one of the four questions in QUESTIONS. Case questions never consult the library."""
    spec = QUESTIONS.get(kind)
    if spec is None:
        return OrderedDict([("ok", False), ("reason", f"Unknown question: {kind}")])
    if spec["scope"] == "case":
        return OrderedDict([("ok", True), ("kind", kind), ("label", spec["label"]),
                            ("blurb", spec["blurb"]), ("answer", gaps(case_data, ids))])
    status = library_status()
    if not status.get("available"):
        return OrderedDict([("ok", False), ("kind", kind), ("reason", status.get("reason"))])
    direction = ("negative", "inconclusive") if kind == "contradict" else None
    found = search(question, direction=direction)
    answer = OrderedDict([("grounded_in", "evidence library"), ("library", status), ("retrieval", found)])
    if kind == "replication" and not found.get("abstained"):
        families = found["study_families"]
        strengths = [m["evidence_strength"] for m in found["matches"]]
        answer["replication"] = OrderedDict([
            ("distinct_study_families", families),
            ("recorded_strengths", strengths),
            ("reading", f"{families} distinct study famil{'y' if families == 1 else 'ies'} among the "
                        f"closely matching passages. The library records each passage's own strength; "
                        f"'replicated' or 'established' is the library's judgement, not Helios's."),
        ])
    if kind == "contradict":
        # Contradictions the library itself records against a passage that closely matches the observation,
        # whatever that passage's own direction. A loosely related passage contributes none.
        close = list(found.get("matches") or [])
        if not found.get("below_floor"):
            close += [m for m in search(question)["matches"] if m["id"] not in {c["id"] for c in close}]
        recorded = []
        for m in close:
            for note in m["contradictory_findings"]:
                recorded.append(OrderedDict([("against", m["statement"]), ("recorded", note),
                                             ("source", m["source"])]))
        answer["recorded_contradictions"] = recorded
    return OrderedDict([("ok", True), ("kind", kind), ("label", spec["label"]),
                        ("blurb", spec["blurb"]), ("answer", answer)])


def menu():
    """The question list Studio renders, without loading the library."""
    return [OrderedDict([("kind", k), ("label", v["label"]), ("needs_text", v["needs_text"]),
                         ("scope", v["scope"]), ("blurb", v["blurb"])]) for k, v in QUESTIONS.items()]
