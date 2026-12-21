"""Helios vaccine case (qhl-vaccine-case-1).

One researcher-facing CASE for a coded tumour-vaccine patient, from intake to an evidence-backed
experimental shortlist. One case history per patient. The case:

  * records the tumour type, specimen, collection time, candidate list and available measurements;
  * imports the patient's tumour-RNA and T-cell-assay evidence (coded; the exact accepted format is
    labelled; a successful upload never implies analysis succeeded);
  * answers FOUR immune questions per candidate, each with its patient / specimen / time point / assay /
    source, in one of four states (measured / predicted / conflicting / unknown):
       1. expressed in this tumour?              (tumour RNA)
       2. displayed on the tumour cell surface?  (immunopeptidomics)
       3. recognized by the patient's T cells BEFORE vaccination?  (pre-vax assay)   -- EXISTING recognition
       4. newly detected OR increased AFTER vaccination?           (paired pre/post)  -- VACCINE-INDUCED
     The two immune questions (3) and (4) are kept distinct; (4) is refused without a paired pre-vax baseline.
  * retrieves published prior-recognition evidence for each candidate (display-only; with its PMID);
  * compares a Helios shortlist with the standard binding shortlist at a budget of three -- but ONLY where the
    per-candidate pretreatment inputs are present, and never as a calibrated probability of patient benefit.

It REUSES, and adds no new scientific claim beyond:
  * helios_display_recognition  -- the per-measurement (patient, specimen, source) evidence matrix and its
    typing/guard rules (expressed / displayed / recognized columns);
  * vaccine_benchmark           -- the recognition ranker (shared model / 2), binding baseline, retrieval card;
  * vaccine_induced / vaccine_benchmark design -- the endpoints, split discipline and lock-before-score.

The numerical model is the frozen recognition ranker. In a clean install (no licensed TESLA table) the
shortlist comparison runs on a frozen DEMONSTRATION model fit only on a clearly-synthetic coded cohort
(qhl-vaccine-case-demo-model/1); every synthetic screen and export says so. The measured development result
is the TESLA recognition benchmark reproduced by `vaccine_benchmark.py rag` (shared_model 5/6 vs binding 4/6),
reported separately as development evidence and never shown as a per-patient probability.

CPU-only, stdlib + numpy. Private case files live under .data-cache/ (git-ignored) and are never committed.
Research use only; not a treatment recommendation.
"""
from __future__ import annotations

import argparse
import csv as _csv
import hashlib
import io as _io
import json
import math
import os
import random
import re
import sys as _sys
from collections import OrderedDict
from pathlib import Path

_sys.path.insert(0, str(Path(__file__).resolve().parent))
import helios_display_recognition as dr

ROOT = Path(__file__).resolve().parents[1]
EXPERIMENT_DIR = ROOT / "experiments" / "vaccine-case-1"
DEMO_MODEL_PATH = EXPERIMENT_DIR / "demo-model.json"
EVIDENCE_INDEX_PATH = EXPERIMENT_DIR / "evidence-index.json"
EXAMPLES_DIR = EXPERIMENT_DIR / "examples"
# The versioned model trained on documented REAL data (TESLA development cohort). git-ignored under
# .data-cache/; absent on a fresh clone. A coded/published case loads THIS, never the synthetic demo model.
REAL_MODEL_FORMAT = "qhl-vaccine-benchmark-model/2"
REAL_MODEL_PATH = ROOT / ".data-cache" / "vaccine-benchmark-1" / "shared-model.json"

FORMAT = "qhl-vaccine-case/1"
BUDGET = 3
SYNTHETIC_PREFIX = "SYNTHETIC"
SEED = 20261212

# ---- study modes (how outcomes may be used; declared before the ranking is frozen) ----
#   retrospective  -- outcomes already exist and are read retrospectively; the comparison is clearly
#                     labelled retrospective and makes NO blinding claim.
#   blinded        -- a prospective blinded evaluation: outcomes stay unavailable (hidden from the matrix
#                     and un-importable) until the ranking AND the evaluation plan are frozen.
#   unspecified    -- no mode was declared (legacy case, or a case created before a mode was set); the app
#                     shows outcomes but states plainly that the original blinding CANNOT be verified.
STUDY_MODE_RETROSPECTIVE = "retrospective"
STUDY_MODE_BLINDED = "blinded"
STUDY_MODE_UNSPECIFIED = "unspecified"
STUDY_MODES = (STUDY_MODE_RETROSPECTIVE, STUDY_MODE_BLINDED)
# The default endpoint recorded in the frozen evaluation plan when the researcher names none.
DEFAULT_ENDPOINT = "vaccine-relevant T-cell responder within the frozen top-k (ex vivo assay)"

# The four immune questions, in display order.
QUESTIONS = [
    OrderedDict([("key", "expressed"), ("label", "Expressed in this tumour?"),
                 ("question", "Is the candidate's gene / altered transcript expressed in this tumour?"),
                 ("assay_kind", "tumour RNA")]),
    OrderedDict([("key", "displayed"), ("label", "Displayed on the cell surface?"),
                 ("question", "Was the peptide measured on the tumour cell surface on HLA?"),
                 ("assay_kind", "immunopeptidomics")]),
    OrderedDict([("key", "recognized_before"), ("label", "Recognized before vaccination?"),
                 ("question", "Did the patient's own T cells recognize the candidate BEFORE vaccination?"),
                 ("assay_kind", "pre-vaccination T-cell assay")]),
    OrderedDict([("key", "induced_after"), ("label", "Induced after vaccination?"),
                 ("question", "Was a candidate-specific T-cell response newly detected OR increased AFTER "
                              "vaccination vs a pre-vaccination baseline?"),
                 ("assay_kind", "paired pre/post T-cell assay")]),
]

# States a question-cell can take, mapped onto the milestone's four plus the pool state.
CELL_STATES = ("measured", "predicted", "conflicting", "unknown", "group")

# Pretreatment inputs the numerical shortlist comparison needs, per candidate.
PRETREATMENT_INPUTS = ("predicted_binding", "tumor_expression", "mutation_class")


class CaseError(ValueError):
    """A case operation that cannot proceed; the message names the file/field and what to do."""


# --------------------------------------------------------------------------- small helpers
def _sha(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"),
                                     default=str).encode()).hexdigest()


def _slug(text) -> str:
    s = re.sub(r"[^A-Za-z0-9._-]+", "-", str(text or "").strip()).strip("-")
    return s[:64] or "case"


def _num_or_none(v):
    return v if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) else None


def _bool_or_none(v):
    return v if isinstance(v, bool) else None


# Bookkeeping keys that are NOT part of an input's meaningful content: a re-import of identical data must be
# recognised as unchanged even though its import timestamp, version counter and audit trail differ.
_VOLATILE_INPUT_KEYS = frozenset({"imported_at", "recorded_at", "frozen_at", "stored_at",
                                  "version", "content_sha256", "audit", "superseded"})


def _content_sha(obj) -> str:
    """Hash the meaningful content of a stored input, ignoring the volatile bookkeeping keys, so two imports
    carrying the same data hash equal regardless of when they happened or which version they became."""
    return _sha({k: v for k, v in obj.items() if k not in _VOLATILE_INPUT_KEYS})


def _atomic_write_text(path, text):
    """Write `text` to `path` crash-safely: write a sibling temp file, flush and fsync it, then os.replace()
    it onto the target. os.replace is an atomic rename on POSIX and Windows, so a reader (or a crash) ever
    sees either the whole previous file or the whole new file, never a half-written or truncated one. On any
    failure the temp file is removed and the previous accepted file is left exactly as it was."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f".{path.name}.tmp-{os.getpid()}-{random.randint(0, 1 << 30)}"
    try:
        with open(tmp, "w", encoding="utf-8") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, path)
    except BaseException:
        try:
            if tmp.exists():
                tmp.unlink()
        except OSError:
            pass
        raise


def _atomic_write_json(path, obj):
    _atomic_write_text(path, json.dumps(obj, indent=1))


# =========================================================================================
#  The four-question evidence matrix
# =========================================================================================
def _norm_dr_cell(cell, assay_kind, time_point):
    """Normalise a display-recognition cell to a vaccine-case question cell with the four states plus group.
    The underlying typing/guard rules (missing != negative, a bare number is not a call, conflicts surface)
    are preserved -- only the state vocabulary is mapped."""
    st = cell.get("state")
    call = None
    if st == "detected":
        state, call = "measured", "positive"
    elif st == "tested_not_detected":
        state, call = "measured", "negative"
    elif st == "unknown":
        state = "unknown"
    elif st == "predicted":
        state = "predicted"
    elif st == "group":
        state, call = "group", "pool_level"
    elif st == "measured_uninterpreted":
        state, call = "measured", "uninterpreted"
    elif st == "conflict":
        state, call = "conflicting", None
    else:
        state = "unknown"
    return OrderedDict([
        ("state", state),
        ("call", call),
        ("result", cell.get("result")),
        ("assay", assay_kind),
        ("time_point", time_point),
        ("t_cell_source", (cell.get("measurements") or {}).get("t_cell_source")),
        ("measurements", cell.get("measurements") or OrderedDict()),
        ("specimen", cell.get("specimen")),
        ("sources", cell.get("sources") or []),
        ("source_refs", cell.get("source_refs") or []),
        ("note", cell.get("note")),
    ])


def data_origin_of(meta):
    """Where one case's records came from: "research", "synthetic" or "unknown".

    A case that declared it carries the answer in its own metadata. The two cases this product opens by
    itself answer for themselves: the demonstration case is synthetic, and a published example is real
    research with a documented citation. Everything else is unknown - never read as a researcher's own
    records, because nobody said so.
    """
    declared = (meta or {}).get("data_origin")
    if declared in ("research", "synthetic", "unknown"):
        return declared
    if (meta or {}).get("origin") == "synthetic_demo" or (meta or {}).get("synthetic"):
        return "synthetic"
    if (meta or {}).get("origin") == "published_real":
        return "research"
    return "unknown"


def _unknown_cell(assay_kind, reason, time_point=None):
    return OrderedDict([
        ("state", "unknown"), ("call", None), ("result", reason), ("assay", assay_kind),
        ("time_point", time_point), ("t_cell_source", None), ("measurements", OrderedDict()),
        ("specimen", None), ("sources", []), ("source_refs", []), ("note", reason),
    ])


# A documented study classification (question 4) -> (call, subtype). Newly-detected, amplified (a pre-existing
# response increased), and tested-with-no-response are kept DISTINCT. Synonyms are accepted and normalised.
_INDUCED_CALL_MAP = {
    "new": ("positive", "newly_detected"),
    "newly_detected": ("positive", "newly_detected"),
    "newly detected": ("positive", "newly_detected"),
    "de_novo": ("positive", "newly_detected"),
    "increase": ("positive", "amplified"),
    "increased": ("positive", "amplified"),
    "amplified": ("positive", "amplified"),
    "boosted": ("positive", "amplified"),
    "none": ("negative", "no_response"),
    "no_response": ("negative", "no_response"),
    "no response": ("negative", "no_response"),
    "tested_no_response": ("negative", "no_response"),
    "negative": ("negative", "no_response"),
}
_INDUCED_SUBTYPE_PHRASE = {"newly_detected": "newly detected", "amplified": "amplified (pre-existing "
                           "response increased)"}


def _induced_cell(rec, recognized_before_call):
    """Vaccine-induced response (question 4): newly detected OR amplified after vaccination vs a paired
    pre-vaccination baseline. An EXPLICIT study classification (induced_call) is honored WITH its source even
    when the authors released categories rather than raw paired values. Otherwise a numeric post>pre call is
    made ONLY when a documented positivity threshold is present; a bare post-vaccination number with no
    documented call and no threshold is 'measured, interpretation unavailable', never an induction claim.
    REFUSED (unknown) without a paired baseline and without an explicit study call. Pooled-only -> group."""
    assay = "paired pre/post T-cell assay"
    if rec is None:
        return _unknown_cell(assay, "Not individually assayed after vaccination.", "post-vaccination")
    if rec.get("pooled_only"):
        c = OrderedDict([
            ("state", "group"), ("call", "pool_level"), ("subtype", "pooled"),
            ("result", "A pooled post-vaccination response was measured; it belongs to the pool until the "
                       "individual candidate is deconvoluted."),
            ("assay", rec.get("assay") or assay), ("time_point", "post-vaccination"),
            ("t_cell_source", rec.get("t_cell_source")), ("measurements", OrderedDict()),
            ("specimen", rec.get("specimen")), ("sources", _rec_sources(rec)),
            ("source_refs", _rec_refs(rec)), ("note", None)])
        return c
    pre = _num_or_none(rec.get("prevax"))
    post = _num_or_none(rec.get("postvax"))
    has_baseline = ("prevax" in rec and rec.get("prevax") is not None)
    has_threshold = ("threshold" in rec and rec.get("threshold") is not None)
    meas = OrderedDict([(k, rec.get(k)) for k in ("prevax", "postvax", "units", "threshold") if k in rec])
    meas["t_cell_source"] = rec.get("t_cell_source")

    # (1) An explicit study classification wins, and is honored with its source even without raw paired values.
    raw_call = rec.get("induced_call")
    if raw_call is not None:
        key = str(raw_call).strip().lower()
        if key not in _INDUCED_CALL_MAP:
            raise CaseError(f"induced_call for candidate {rec.get('candidate_id')!r} must be one of "
                            f"{sorted(set(_INDUCED_CALL_MAP))}/null, got {raw_call!r}.")
        call_val, subtype = _INDUCED_CALL_MAP[key]
        src = " (study classification)" if not (has_baseline and post is not None) else ""
        if call_val == "positive":
            return OrderedDict([
                ("state", "measured"), ("call", "positive"), ("subtype", subtype),
                ("result", f"Vaccine-induced response {_INDUCED_SUBTYPE_PHRASE[subtype]} after "
                           f"vaccination{src}."),
                ("assay", rec.get("assay") or assay),
                ("time_point", "paired pre/post" if (has_baseline and post is not None) else "post-vaccination"),
                ("t_cell_source", rec.get("t_cell_source")), ("measurements", meas),
                ("specimen", rec.get("specimen")), ("sources", _rec_sources(rec)),
                ("source_refs", _rec_refs(rec)), ("note", None)])
        return OrderedDict([
            ("state", "measured"), ("call", "negative"), ("subtype", "no_response"),
            ("result", f"Individually tested after vaccination; no newly detected or amplified response{src}."),
            ("assay", rec.get("assay") or assay),
            ("time_point", "paired pre/post" if (has_baseline and post is not None) else "post-vaccination"),
            ("t_cell_source", rec.get("t_cell_source")), ("measurements", meas),
            ("specimen", rec.get("specimen")), ("sources", _rec_sources(rec)),
            ("source_refs", _rec_refs(rec)), ("note", None)])

    # (2) No explicit call and no paired baseline: a response cannot be called "new" or "amplified".
    if not has_baseline:
        return OrderedDict([
            ("state", "unknown"), ("call", None), ("subtype", None),
            ("result", "No paired pre-vaccination baseline for this candidate/assay, so a newly-detected or "
                       "amplified response cannot be established" + (" (a post-vaccination reading is shown "
                       "but not interpreted)." if post is not None else ".")),
            ("assay", rec.get("assay") or assay), ("time_point", "post-vaccination"),
            ("t_cell_source", rec.get("t_cell_source")), ("measurements", meas),
            ("specimen", rec.get("specimen")), ("sources", _rec_sources(rec)),
            ("source_refs", _rec_refs(rec)),
            ("note", "Missing baseline — induced-response question left unknown.")])

    # (3) Baseline present but either no post reading OR no documented threshold: measured, not interpretable.
    if post is None or not has_threshold:
        reason = ("no post-vaccination reading" if post is None else
                  "no documented positivity threshold or study call")
        return OrderedDict([
            ("state", "measured"), ("call", "uninterpreted"), ("subtype", None),
            ("result", f"Measured, interpretation unavailable: pre/post readings present but {reason}, so a "
                       f"newly-detected or amplified response cannot be established. Both readings are shown."),
            ("assay", rec.get("assay") or assay), ("time_point", "paired pre/post"),
            ("t_cell_source", rec.get("t_cell_source")), ("measurements", meas),
            ("specimen", rec.get("specimen")), ("sources", _rec_sources(rec)),
            ("source_refs", _rec_refs(rec)),
            ("note", "No documented threshold/call — numeric change left uninterpreted.")])

    # (4) Baseline, post reading and a DOCUMENTED threshold: a numeric post>pre+threshold call is defensible.
    thr = _num_or_none(rec.get("threshold"))
    positive = post > pre + thr
    if positive:
        subtype = "newly_detected" if pre == 0 else "amplified"
        return OrderedDict([
            ("state", "measured"), ("call", "positive"), ("subtype", subtype),
            ("result", f"Vaccine-induced response {_INDUCED_SUBTYPE_PHRASE[subtype]} after vaccination vs the "
                       f"pre-vaccination baseline (post {post} > pre {pre} + threshold {thr})."),
            ("assay", rec.get("assay") or assay), ("time_point", "paired pre/post"),
            ("t_cell_source", rec.get("t_cell_source")), ("measurements", meas),
            ("specimen", rec.get("specimen")), ("sources", _rec_sources(rec)),
            ("source_refs", _rec_refs(rec)), ("note", None)])
    return OrderedDict([
        ("state", "measured"), ("call", "negative"), ("subtype", "no_response"),
        ("result", "Individually tested after vaccination; no newly detected or amplified response "
                   f"(post {post} did not exceed pre {pre} + threshold {thr})."),
        ("assay", rec.get("assay") or assay), ("time_point", "paired pre/post"),
        ("t_cell_source", rec.get("t_cell_source")), ("measurements", meas),
        ("specimen", rec.get("specimen")), ("sources", _rec_sources(rec)),
        ("source_refs", _rec_refs(rec)), ("note", None)])


def _rec_sources(rec):
    s = rec.get("source")
    if isinstance(s, dict):
        return [s.get("citation") or s.get("doi")] if (s.get("citation") or s.get("doi")) else []
    return [s] if s else []


def _rec_refs(rec):
    s = rec.get("source")
    if isinstance(s, dict) and (s.get("citation") or s.get("doi") or s.get("location")
                                or s.get("source_row") is not None):
        return [OrderedDict([("citation", s.get("citation")), ("doi", s.get("doi")),
                             ("location", s.get("location")), ("source_row", s.get("source_row"))])]
    return []


def _induced_records_by_candidate(prepost, header_patient, accepted_specimens):
    """Validate and bind post-vaccination records to (patient, specimen). A record for a different patient is
    rejected (patient_mismatch); a record on an undeclared specimen is rejected (specimen_not_in_case)."""
    by_cid, rejected = OrderedDict(), []
    for rec in (prepost or {}).get("records", []):
        cid = rec.get("candidate_id") or rec.get("candidate")
        pat = rec.get("patient")
        spec = rec.get("specimen")
        if pat is not None and header_patient is not None and str(pat) != str(header_patient):
            rejected.append(OrderedDict([("candidate_id", cid), ("reason", "patient_mismatch"),
                                         ("detail", f"record patient {pat!r} != case patient "
                                                    f"{header_patient!r}")]))
            continue
        if spec is not None and accepted_specimens and spec not in accepted_specimens:
            rejected.append(OrderedDict([("candidate_id", cid), ("reason", "specimen_not_in_case"),
                                         ("detail", f"specimen {spec!r} is not declared for this case")]))
            continue
        if cid is None:
            rejected.append(OrderedDict([("candidate_id", None), ("reason", "no_candidate_id"),
                                         ("detail", "post-vaccination record has no candidate_id")]))
            continue
        if cid in by_cid:
            rejected.append(OrderedDict([("candidate_id", cid), ("reason", "duplicate_postvax_record"),
                                         ("detail", "more than one post-vaccination record for this candidate")]))
            continue
        by_cid[cid] = rec
    return by_cid, rejected


def _all_unknown_row(cid, meta):
    """A candidate row with every biological question UNKNOWN. Used for a candidate that is in the validated
    registry (so its identity and count are authoritative) but has no tumour-RNA / immunopeptidomics /
    pre-vaccination assay / post-vaccination record of its own yet. Unknown is never a negative and never a
    hit; it only means 'not measured here'."""
    return OrderedDict([
        ("candidate_id", cid),
        ("expressed", _unknown_cell("tumour RNA", "No tumour-RNA input for this candidate.",
                                    meta.get("collection_time"))),
        ("displayed", _unknown_cell("immunopeptidomics", "No immunopeptidomics input for this candidate.",
                                    meta.get("collection_time"))),
        ("recognized_before", _unknown_cell("pre-vaccination T-cell assay",
                                             "No pre-vaccination T-cell assay for this candidate.",
                                             "pre-vaccination")),
        ("induced_after", _unknown_cell("post-vaccination response", "No paired post-vaccination record for "
                                        "this candidate.", None)),
        ("autologous_recognition", _unknown_cell("autologous tumour recognition",
                                                 "No autologous-recognition input.", "pre-vaccination")),
        ("killing", _unknown_cell("tumour-cell killing", "No killing input.", None)),
    ])


def build_evidence_matrix(meta, dr_matrix, prepost=None, registry_ids=None):
    """Assemble the four-question matrix for a case from a display-recognition matrix (expressed / displayed /
    recognized-before) plus an optional post-vaccination record set (induced). Provenance guards from the
    display-recognition layer are preserved; the induced layer adds patient/specimen binding of its own.

    ``registry_ids`` (when given) is the ordered list of candidate ids from the case's VALIDATED candidate
    registry. The registry is the authoritative source of candidate identity and count: every accepted
    registry candidate gets a row even when all of its biological evidence is still unknown, so the researcher
    always sees — and can rank — the full candidate set they uploaded, not only the candidates that happen to
    carry an assay. Rows already built from an assay input are kept as-is and never duplicated."""
    accepted = {c["specimen"] for c in dr_matrix.get("accepted_specimens", [])} or None
    induced_by_cid, induced_rejected = _induced_records_by_candidate(
        prepost, dr_matrix.get("patient"), accepted)
    rows = []
    pool_results = []
    seen = set()
    for r in dr_matrix.get("rows", []):
        cid = r["candidate_id"]
        seen.add(cid)
        expressed = _norm_dr_cell(r["rna"], "tumour RNA", meta.get("collection_time"))
        displayed = _norm_dr_cell(r["hla_display"], "immunopeptidomics", meta.get("collection_time"))
        recognized_before = _norm_dr_cell(r["peptide_tcell"], "pre-vaccination T-cell assay",
                                          "pre-vaccination")
        induced = _induced_cell(induced_by_cid.get(cid), recognized_before.get("call"))
        if induced["state"] == "group":
            pool_results.append(OrderedDict([("candidate_id", cid), ("where", "induced_after")]))
        rows.append(OrderedDict([
            ("candidate_id", cid),
            ("expressed", expressed),
            ("displayed", displayed),
            ("recognized_before", recognized_before),
            ("induced_after", induced),
            ("autologous_recognition", _norm_dr_cell(r["autologous_recognition"],
                                                     "autologous tumour recognition", "pre-vaccination")),
            ("killing", _norm_dr_cell(r["killing"], "tumour-cell killing", None)),
        ]))
    # Induced-only candidates: a published post-vaccination panel (e.g. Sahin 2026) may carry a per-target
    # response category with NO tumour-RNA / immunopeptidomics / pre-vaccination assay. Such a candidate still
    # gets a row so a researcher can open the patient and inspect each target's result and trace it to its
    # source row; the three display/recognition questions stay UNKNOWN (never silently filled or negated).
    for cid, rec in induced_by_cid.items():
        if cid in seen:
            continue
        seen.add(cid)
        induced = _induced_cell(rec, None)
        if induced["state"] == "group":
            pool_results.append(OrderedDict([("candidate_id", cid), ("where", "induced_after")]))
        rows.append(OrderedDict([
            ("candidate_id", cid),
            ("expressed", _unknown_cell("tumour RNA", "No tumour-RNA input for this candidate.",
                                        meta.get("collection_time"))),
            ("displayed", _unknown_cell("immunopeptidomics", "No immunopeptidomics input for this candidate.",
                                        meta.get("collection_time"))),
            ("recognized_before", _unknown_cell("pre-vaccination T-cell assay",
                                                 "No pre-vaccination T-cell assay for this candidate.",
                                                 "pre-vaccination")),
            ("induced_after", induced),
            ("autologous_recognition", _unknown_cell("autologous tumour recognition",
                                                     "No autologous-recognition input.", "pre-vaccination")),
            ("killing", _unknown_cell("tumour-cell killing", "No killing input.", None)),
        ]))
    # Registry candidates: the validated candidate registry is authoritative for identity and count. Add an
    # all-unknown row for every accepted registry candidate not already represented by an assay input, in the
    # registry's own order, so the full uploaded candidate set is always visible and rankable.
    n_from_assays = len(seen)
    registry_only = []
    for cid in (registry_ids or []):
        if cid in seen:
            continue
        seen.add(cid)
        registry_only.append(cid)
        rows.append(_all_unknown_row(cid, meta))
    inputs_present = list(dr_matrix.get("inputs_present", []))
    if induced_by_cid:
        inputs_present.append("prepost_tcell")
    if registry_ids:
        inputs_present.append("candidate_registry")
    return OrderedDict([
        ("format", FORMAT),
        ("case_id", meta.get("case_id")),
        ("patient", meta.get("patient") or dr_matrix.get("patient")),
        ("tumour_type", meta.get("tumour_type") or dr_matrix.get("cancer_type")),
        ("specimen", meta.get("specimen") or dr_matrix.get("specimen")),
        ("specimen_type", meta.get("specimen_type") or dr_matrix.get("specimen_type")),
        ("collection_time", meta.get("collection_time")),
        ("origin", meta.get("origin")),
        ("synthetic", bool(meta.get("synthetic"))),
        # "research", "synthetic" or "unknown": the answer to where this case's records came from, and
        # the words that say how it was established. A case that never declared one keeps "unknown".
        ("data_origin", data_origin_of(meta)),
        ("origin_basis", meta.get("origin_basis")),
        ("retrospective_reconstruction", bool(dr_matrix.get("retrospective_reconstruction"))),
        ("source", dr_matrix.get("source")),
        ("source_declared", bool(dr_matrix.get("source_declared"))),
        ("questions", QUESTIONS),
        ("candidates", rows),
        ("n_candidates", len(rows)),
        ("candidates_from_assays", n_from_assays),
        ("registry_only_candidates", registry_only),
        ("candidate_identity_source", "validated candidate registry" if registry_ids else
         ("assay inputs" if rows else "none")),
        ("pool_results", pool_results),
        ("rejected_records", list(dr_matrix.get("rejected_records", [])) + induced_rejected),
        ("conflicts", dr_matrix.get("conflicts", [])),
        ("foreign_groups", dr_matrix.get("foreign_groups", [])),
        ("accepted_specimens", dr_matrix.get("accepted_specimens", [])),
        ("inputs_present", inputs_present),
        ("missing_inputs", dr_matrix.get("missing_inputs", [])),
        ("notes", OrderedDict([
            ("two_questions_distinct", "Recognition BEFORE vaccination (question 3) and a response NEWLY "
             "DETECTED OR INCREASED AFTER vaccination (question 4) are different endpoints and are never "
             "merged. Question 4 is left unknown unless a paired pre-vaccination baseline exists."),
            ("untested_is_unknown", "A candidate never individually assayed stays UNKNOWN — never a negative "
             "and never a hit."),
            ("pool", "A pooled positive belongs to the pool until the individual candidate is resolved."),
            ("upload_not_analysis", "A successful file upload does not mean analysis succeeded; each cell "
             "shows what was actually measured, for which specimen, by which assay, at which time point."),
        ])),
        ("research_use_only", "Research use only; not a treatment recommendation. Evidence is shown as "
         "measured, predicted, conflicting or unknown, with its patient, specimen, time point, assay and "
         "source."),
    ])


# =========================================================================================
#  Numerical shortlist comparison (Helios recognition ranker vs the binding baseline)
# =========================================================================================
def _vb():
    """Import vaccine_benchmark lazily (needs numpy); callers degrade gracefully if it is unavailable."""
    import vaccine_benchmark as vb
    return vb


def candidate_feature_rows(candidates, patient):
    """Build vaccine_benchmark candidate dicts from a case's per-candidate pretreatment inputs. Returns
    (rows, missing) where missing lists candidate ids lacking a required input (the comparison is withheld
    if ANY candidate is missing the binding input)."""
    rows, missing = [], []
    for c in candidates:
        feat = c.get("pretreatment") or {}
        binding_nm = _num_or_none(feat.get("predicted_binding_nm"))
        binding_rank = _num_or_none(feat.get("predicted_binding_rank"))
        if binding_nm is None and binding_rank is None:
            missing.append(c.get("candidate_id"))
        rows.append(OrderedDict([
            ("patient", str(patient)),
            ("candidate", c.get("candidate_id")),
            ("mhc_allele", c.get("mhc_allele")),
            ("peptide", (c.get("peptide") or "").upper()),
            ("net_affinity", binding_nm),
            ("net_affinity_rank", binding_rank),
            ("measured_affinity", _num_or_none(feat.get("measured_affinity"))),
            ("tumor_abundance", _num_or_none(feat.get("tumor_expression"))),
            ("binding_stability", _num_or_none(feat.get("binding_stability"))),
            ("frac_hydrophobic", _num_or_none(feat.get("frac_hydrophobic"))),
            ("agretopicity", _num_or_none(feat.get("agretopicity"))),
            ("foreignness", _num_or_none(feat.get("foreignness"))),
            ("number_predicting", _num_or_none(feat.get("number_predicting"))),
            ("recognized", None), ("tested", None),
        ]))
    return rows, missing


#  Binding scales. Predicted affinity in nM and NetMHCpan %Rank are different quantities with different
#  binder thresholds, so one ranking never mixes them (see vaccine_benchmark._is_binder).
BINDING_SCALE_NM = "nM"
BINDING_SCALE_RANK = "%Rank"


def binder_floor(scale):
    """The engine's confident-binder threshold for a binding scale, read from vaccine_benchmark so that no
    second copy of the threshold can drift away from the ranking code. Raises if numpy is unavailable."""
    vb = _vb()
    return {BINDING_SCALE_NM: float(vb.BINDER_FLOOR_NM),
            BINDING_SCALE_RANK: float(vb.BINDER_FLOOR_RANK)}[scale]


def candidate_binding_scale(row):
    """Which binding quantity a single benchmark row supplies, or None. nM wins where both are given,
    matching _is_binder() and binding_scores(), which read nM first."""
    if row.get("net_affinity") is not None:
        return BINDING_SCALE_NM
    if row.get("net_affinity_rank") is not None:
        return BINDING_SCALE_RANK
    return None


def binding_scale_report(rows):
    """(scale, mixed): the single binding scale a candidate list uses, and whether it mixes both. A case that
    states some targets in nM and others as a percentile rank cannot be put in one order, because the two are
    different quantities on different thresholds; callers withhold the ranking instead of comparing them."""
    scales = {s for s in (candidate_binding_scale(r) for r in rows) if s}
    if len(scales) > 1:
        return None, True
    return (scales.pop() if scales else None), False


MIXED_SCALE_REASON = ("This case states binding for some targets in nM and for others as a percentile "
                      "(%Rank). They are different quantities with different binder thresholds, so Helios "
                      "does not place them in one order. Supply one binding scale for every target.")


def load_demo_model():
    """The clearly-SYNTHETIC demonstration ranker. Used only for a synthetic case — never for a coded or a
    published one."""
    if DEMO_MODEL_PATH.exists():
        return json.loads(DEMO_MODEL_PATH.read_text(encoding="utf-8"))
    return None


def real_model_path():
    """The on-disk path of the real model/2 artifact. An optional QHL_REAL_MODEL_PATH env override lets a
    verification harness point every path (in-process AND a CLI subprocess) at the SAME artifact file.
    HELIOS_REAL_MODEL_PATH is the same switch under the current name; the older name wins when both are
    set, so existing harnesses and the records that name it behave exactly as before."""
    override = os.environ.get("QHL_REAL_MODEL_PATH") or os.environ.get("HELIOS_REAL_MODEL_PATH")
    return Path(override) if override else REAL_MODEL_PATH


GENUINE_PROVENANCE_KIND = "genuine"


def model_fingerprint(model):
    """A model's self-recorded content fingerprint: sha256 over the model object with its own `fingerprint`
    field removed, so a model can carry (and later re-verify) its own hash deterministically."""
    payload = OrderedDict((k, v) for k, v in model.items() if k != "fingerprint")
    return _sha(payload)


def stamp_genuine_model(model, training_manifest):
    """Return a copy of a fitted model stamped as GENUINE: a provenance block that names the model's training
    manifest (data source, training-data fingerprint, training patients/candidates, endpoint) plus a
    self-recorded content fingerprint. This is the ONLY way a model is marked loadable as the real recognition
    model; a placeholder/fixture never carries this stamp, so load_real_model() rejects it."""
    out = OrderedDict(model)
    out.pop("fingerprint", None)
    out["provenance"] = OrderedDict([
        ("kind", GENUINE_PROVENANCE_KIND),
        ("training_manifest", OrderedDict(training_manifest)),
    ])
    out["fingerprint"] = model_fingerprint(out)
    return out


def verify_genuine_model(model):
    """(ok, reason). A model file is accepted as the real recognition model ONLY if all hold:
      * it is a shared-model/2 object;
      * it carries a genuine-provenance block (provenance.kind == 'genuine') — this is what REJECTS a
        deterministic placeholder/fixture, including one a previous buggy run wrote to the canonical path;
      * its training manifest names a data source and records a non-zero training-candidate count;
      * it records a fingerprint, and that fingerprint recomputes to the stored value (the content has not
        been altered since the model was fitted and stamped).
    A model that fails any check is not loaded, so a coded case says the ranking is unavailable rather than
    ranking with placeholder weights."""
    if not isinstance(model, dict):
        return False, "model artifact is not a JSON object"
    if model.get("format") != REAL_MODEL_FORMAT:
        return False, f"format {model.get('format')!r} is not {REAL_MODEL_FORMAT!r}"
    prov = model.get("provenance") or {}
    if prov.get("kind") != GENUINE_PROVENANCE_KIND:
        return False, (f"no genuine-provenance stamp (provenance.kind={prov.get('kind')!r}); a deterministic "
                       "placeholder or software-parity fixture is rejected here")
    manifest = prov.get("training_manifest") or {}
    if not manifest.get("source"):
        return False, "training manifest does not name a data source"
    if not (manifest.get("n_train_candidates") or 0) > 0:
        return False, "training manifest records zero training candidates"
    fp = model.get("fingerprint")
    if not fp:
        return False, "no self-recorded fingerprint"
    if model_fingerprint(model) != fp:
        return False, "fingerprint mismatch — the model content was altered after it was fitted and stamped"
    return True, None


def real_model_diagnosis():
    """(model_or_None, status). status is 'verified', 'absent', or 'rejected: <reason>'. Lets a caller tell a
    fresh clone (no artifact) apart from a planted/placeholder/corrupt artifact that was refused."""
    p = real_model_path()
    if not p.exists():
        return None, "absent"
    try:
        m = json.loads(p.read_text(encoding="utf-8"))
    except (ValueError, OSError) as exc:
        return None, f"rejected: unreadable artifact ({exc})"
    ok, reason = verify_genuine_model(m)
    if ok:
        return m, "verified"
    return None, f"rejected: {reason}"


def load_real_model():
    """The versioned recognition model trained on documented REAL data: a shared-model/2 global fit on the
    TESLA development cohort (Wells et al., Cell 2020). Returns None on a fresh clone, where the licensed
    TESLA table and the fitted model are absent (.data-cache is git-ignored). Produce it reproducibly with:
        python src/vaccine_benchmark.py shared-model --tesla .data-cache/vaccine-feasibility-1/tesla-s4.xlsx
    A coded case loads THIS model; it never falls back to the synthetic demo model, and it REJECTS any model
    that does not carry a verified genuine-provenance stamp (manifest + self-recorded fingerprint), so a
    deterministic placeholder — even one written to the canonical path — is never loaded as real."""
    return real_model_diagnosis()[0]


def _model_training_cohort(model):
    return (model.get("training_cohort") or model.get("trained_on")
            or model.get("fit_on") or "unspecified")


def _retro_data_request():
    """The smallest missing-data request for the per-target PRETREATMENT prediction inputs, naming the exact
    fields and the join key. Delegates to sahin2026_retro so there is one source of truth; degrades to a short
    inline message if that module is unavailable."""
    try:
        import sahin2026_retro as retro
        return retro.retro_data_request()
    except Exception:  # pragma: no cover - retro module ships alongside
        return ("ranking comparison unavailable: a fair comparison needs the per-target pretreatment inputs "
                "(predicted MHC binding to the patient's HLA at least, plus tumour RNA abundance), joined by "
                "patient id + target id to the published outcome rows. Observed response categories stay "
                "outcome-side and are read only to score.")


def shortlist_comparison(meta, candidates, model=None, index_rows=None):
    """Compare a Helios shortlist with the standard binding shortlist at budget 3, on identical patient / pool /
    budget. Shown only where every candidate carries the binding input AND a ranking model is available for
    the case's provenance: a SYNTHETIC case uses the synthetic demo model and synthetic evidence index; a
    CODED or published case uses a versioned model trained on documented real data (never the synthetic one)
    and no synthetic evidence. Returns the two shortlists, the moves, the factors, the model version and
    training cohort, frozen model/inputs/evidence fingerprints, and an explicit statement that this is a
    ranking of EXISTING recognition, not a calibrated probability of patient benefit."""
    try:
        vb = _vb()
    except Exception as exc:  # pragma: no cover - numpy always present in the workspace install
        return OrderedDict([("supported", False), ("reason", f"numerical engine unavailable: {exc}")])
    synthetic = bool(meta.get("synthetic"))
    rows, missing = candidate_feature_rows(candidates, meta.get("patient") or meta.get("case_id"))
    if missing:
        return OrderedDict([
            ("supported", False),
            ("reason", "The numerical shortlist comparison needs per-candidate pretreatment inputs "
                       "(predicted MHC binding at least) for every candidate."),
            ("missing_binding_for", missing),
            ("needed_inputs", list(PRETREATMENT_INPUTS)),
            ("note", "Evidence for each candidate (the four questions) is still shown above; only the "
                     "numerical ranking is withheld."),
        ])
    scale, mixed = binding_scale_report(rows)
    if mixed:
        return OrderedDict([
            ("supported", False),
            ("reason", MIXED_SCALE_REASON),
            ("mixed_binding_scales", True),
            ("note", "Evidence for each candidate (the four questions) is still shown above; only the "
                     "numerical ranking is withheld."),
        ])
    # Pick the model by provenance. Synthetic artifacts NEVER reach a coded/published case.
    model_status = None
    if model is None:
        if synthetic:
            model = load_demo_model()
        else:
            model, model_status = real_model_diagnosis()
    if model is None:
        if synthetic:
            return OrderedDict([("supported", False),
                                ("reason", "No fitted synthetic demo ranker is available on this machine.")])
        return OrderedDict([
            ("supported", False),
            ("reason", "No versioned recognition model trained on documented real data is available on this "
                       "machine, so a real case is NOT ranked with the synthetic demonstration model."),
            ("real_model_status", model_status or "absent"),
            ("what_is_missing", OrderedDict([
                ("expected_model_file", str(REAL_MODEL_PATH)),
                ("expected_model_format", REAL_MODEL_FORMAT),
                ("artifact_present_but_rejected", bool(model_status and model_status.startswith("rejected"))),
                ("how_to_produce", "python src/vaccine_benchmark.py shared-model "
                                   "--tesla .data-cache/vaccine-feasibility-1/tesla-s4.xlsx"),
                ("needs", "the licensed TESLA Table S4 workbook under .data-cache/ (git-ignored); the model "
                          "is a global shared-model/2 fit on the TESLA development cohort"),
            ])),
            ("note", "The four-question evidence matrix above is still shown and usable; only the numerical "
                     "ranking is withheld until a real, versioned model is present. A placeholder or fixture "
                     "artifact at the canonical path is rejected, never loaded as real."),
        ])
    # Binding baseline and the Helios model, both restricted to confident binders, same budget.
    binding = vb.binding_scores(rows)
    bscore = {c["candidate"]: binding[(c["patient"], c["candidate"])] for c in rows}
    binding_picks, binding_abstain = vb.ranked_pick(rows, bscore, budget=BUDGET)
    qhl_prob_full = vb.apply_shared_model(model, rows)
    qhl_score = {c["candidate"]: qhl_prob_full[(c["patient"], c["candidate"])] for c in rows}
    qhl_picks, qhl_abstain = vb.ranked_pick(rows, qhl_score, budget=BUDGET)
    binding_ids = [c["candidate"] for c in binding_picks]
    qhl_ids = [c["candidate"] for c in qhl_picks]
    moved_in = [c for c in qhl_ids if c not in binding_ids]
    moved_out = [c for c in binding_ids if c not in qhl_ids]
    # Factors: standardized per-feature contribution to the Helios score, averaged over picked candidates.
    factors = _qhl_factors(vb, model, rows, qhl_ids)
    # Evidence index: synthetic cards only for a synthetic case; a real case shows none unless a real index
    # is explicitly supplied. Retrieval is an EVIDENCE DISPLAY only — it carries zero weight in the ranking.
    if index_rows is None:
        index_rows = load_evidence_index() if synthetic else None
    cards = OrderedDict()
    if index_rows:
        for c in rows:
            cards[c["candidate"]] = vb.retrieval_evidence_card(c, index_rows)
    retrieval_note = ("Retrieval cards are a SYNTHETIC evidence-display fixture (this is a synthetic case); "
                      "they carry zero weight in the ranking." if synthetic and index_rows else
                      ("No real prior-recognition index is loaded for this case; retrieval cards are omitted. "
                       "Retrieval is evidence-display only and carries zero weight in the ranking."
                       if not index_rows else
                       "Retrieval cards are an evidence display and carry zero weight in the ranking."))
    rank_table = []
    for c in rows:
        cid = c["candidate"]
        rank_table.append(OrderedDict([
            ("candidate_id", cid),
            ("is_confident_binder", vb._is_binder(c)),
            ("binding_score", round(bscore[cid], 6)),
            ("qhl_recognition_rank_score", round(qhl_score[cid], 6)),
            ("in_binding_top3", cid in binding_ids),
            ("in_qhl_top3", cid in qhl_ids),
        ]))
    return OrderedDict([
        ("supported", True),
        ("endpoint_predicted", "existing per-candidate T-cell recognition (pMHC). NOT the vaccine-induced "
         "endpoint, and NOT a probability of patient benefit."),
        ("budget", BUDGET),
        ("model_version", model.get("demo_format") or model.get("format")),
        ("model_source", model.get("trained_on")),
        ("training_cohort", _model_training_cohort(model)),
        ("model_is_synthetic", bool(model.get("synthetic"))),
        ("input_measurements_used", list(model.get("features", []))),
        ("binding_baseline_top3", binding_ids),
        ("qhl_top3", qhl_ids),
        ("binding_abstained", binding_abstain),
        ("qhl_abstained", qhl_abstain),
        ("moved_into_top3_under_qhl", moved_in),
        ("moved_out_of_top3_under_qhl", moved_out),
        ("factors_that_changed_the_order", factors),
        ("per_candidate", rank_table),
        ("retrieval_cards", cards),
        ("retrieval_note", retrieval_note),
        # Frozen fingerprints: WHICH model, WHICH inputs and WHICH evidence index produced this shortlist.
        ("fingerprints", OrderedDict([
            ("model_sha256", _sha(model)),
            ("inputs_sha256", _sha(rows)),
            ("evidence_index_sha256", _sha(index_rows) if index_rows else None),
        ])),
        ("calibration_note", "These are RANKINGS of existing recognition, shown as an order, not as a "
         "calibrated probability. A percentage would require calibration on the same endpoint and a stated "
         "evaluation population, which Helios does not have for a patient's vaccine outcome."),
        ("synthetic", synthetic),
    ])


def _qhl_factors(vb, model, rows, picked_ids):
    """Per-feature standardized contribution (weight x standardized value) to the Helios score, averaged over the
    picked candidates, so a researcher can see which inputs pushed them into the top three."""
    import numpy as np
    picked = [c for c in rows if c["candidate"] in picked_ids]
    if not picked:
        return []
    bpct = vb._binding_strength_pct(rows)
    mu = np.array(model["mu"], float)
    sd = np.array(model["sd"], float)
    w = np.array([model["weights"][f] for f in vb.SHARED_FEATURES], float)
    X = vb._shared_matrix(picked, bpct)
    Xs = vb._apply_standardize(X, mu, sd)
    contrib = np.nanmean(Xs * w, axis=0)
    out = []
    for f, val, wi in zip(vb.SHARED_FEATURES, contrib, w):
        out.append(OrderedDict([("feature", f), ("weight", round(float(wi), 6)),
                                ("avg_standardized_contribution", round(float(val), 6))]))
    out.sort(key=lambda d: -abs(d["avg_standardized_contribution"]))
    return out


# =========================================================================================
#  Evidence retrieval index
# =========================================================================================
def load_evidence_index():
    """A small committed, synthetic prior-recognition index for the retrieval card demonstration. Rows carry a
    coded peptide, HLA allele, a recognition flag, a coded donor and a source study + PMID. Synthetic: it
    exercises the retrieval display, it is not a real literature corpus."""
    if EVIDENCE_INDEX_PATH.exists():
        obj = json.loads(EVIDENCE_INDEX_PATH.read_text(encoding="utf-8"))
        return obj.get("rows", [])
    return []


def build_demo_evidence_index(cohort=None, seed=SEED + 1):
    """A small, clearly-synthetic prior-recognition index for the retrieval-card demonstration. It plants
    some of the cohort's peptides/alleles under OTHER synthetic donors and synthetic study ids, so the
    retrieval card has something to show. A software fixture, not a literature corpus."""
    cohort = cohort or synthetic_cohort()
    rng = random.Random(seed)
    rows = []
    donors = [f"SYN-DONOR-{i:02d}" for i in range(1, 9)]
    pools = cohort["eval"] + [cohort["case"]] + cohort["dev"]
    for b in pools:
        for c in b["candidates"]:
            if rng.random() < 0.35:
                rows.append(OrderedDict([
                    ("peptide", (c.get("peptide") or "").upper()),
                    ("mhc_allele", c.get("mhc_allele") or ""),
                    ("recognized", bool(rng.random() < 0.4 + 0.4 * c["pretreatment"]["foreignness"])),
                    ("donor", rng.choice(donors)),
                    ("source_study", f"SYNTHETIC-STUDY-{rng.randint(1, 6)}"),
                    ("source_pmid", str(90000000 + rng.randint(1, 6))),
                ]))
    return OrderedDict([("format", "qhl-vaccine-case-evidence-index/1"), ("synthetic", True),
                        ("note", "Clearly-synthetic prior-recognition index for the retrieval-card "
                                 "demonstration; not a real literature corpus."),
                        ("n_rows", len(rows)), ("rows", rows)])


# =========================================================================================
#  Synthetic demonstration cohort (clearly synthetic; a software fixture, not evidence)
# =========================================================================================
AA = "ACDEFGHIKLMNPQRSTVWY"
DEMO_ALLELES = ["HLA-A*02:01", "HLA-A*01:01", "HLA-B*07:02", "HLA-B*44:02", "HLA-A*03:01"]
DEMO_CLASSES = ["neoORF", "anchor_sSNV", "non_anchor_sSNV", "indel"]


def _demo_peptide(rng):
    return "".join(rng.choice(AA) for _ in range(rng.choice([9, 10])))


def _demo_candidate(rng, pid, j):
    """One synthetic candidate with pretreatment inputs and a seeded recognition + induced outcome. The
    recognition label is a weak function of expression and binding plus noise, so a model CAN learn something
    but no method is guaranteed to win; the induced label is a separate, weakly-correlated outcome."""
    cls = rng.choice(DEMO_CLASSES)
    expr = round(max(0.0, rng.gauss(30, 25)), 2)
    binding_nm = round(math.exp(rng.uniform(math.log(5), math.log(5000))), 1)
    stability = round(rng.uniform(0, 2.5), 3)
    hydro = round(rng.uniform(0.1, 0.9), 3)
    agret = round(math.exp(rng.uniform(math.log(0.05), math.log(5))), 3)
    foreign = round(rng.uniform(0, 1), 3)
    # Recognition depends on binding, expression AND foreignness in comparable measure, plus noise, so a model
    # using all inputs (Helios) can reorder picks vs a binding-only ranking. A software fixture, not evidence.
    s_bind = (math.log10(5000) - math.log10(binding_nm)) / (math.log10(5000) - math.log10(5))  # 0..1
    expr_norm = min(expr / 60.0, 1.2)
    logit = 1.5 * s_bind + 1.7 * expr_norm + 1.5 * foreign - 3.4 + rng.gauss(0, 0.8)
    p = 1.0 / (1.0 + math.exp(-logit))
    tested = rng.random() < 0.9                     # ~10% never individually assayed -> UNKNOWN
    recognized = tested and (rng.random() < p)
    # induced outcome: a separate (weakly recognition-linked) post-vax response, with a pre-vax baseline
    prevax = 0 if rng.random() < 0.7 else round(rng.uniform(1, 20), 1)
    induced_pos = tested and (rng.random() < (0.35 * p + 0.1))
    if not tested:
        postvax = None
        induced_call = None
    elif induced_pos:
        postvax = round(prevax + rng.uniform(20, 120), 1)
        induced_call = "new" if prevax == 0 else "increase"
    else:
        postvax = round(prevax + rng.uniform(-3, 3), 1)
        induced_call = "none"
    cid = f"{SYNTHETIC_PREFIX}-{pid}-C{j:02d}"
    return OrderedDict([
        ("candidate_id", cid),
        ("gene", f"GENE{rng.randint(1, 400):03d}"),
        ("change", f"{rng.choice(AA)}>{rng.choice(AA)}"),
        ("mhc_allele", rng.choice(DEMO_ALLELES)),
        ("peptide", _demo_peptide(rng)),
        ("mutation_class", cls),
        ("pretreatment", OrderedDict([
            ("predicted_binding_nm", binding_nm),
            ("predicted_binding_predictor", "SYNTHETIC-NetMHCpan-like/4.1 (class I)"),
            ("tumor_expression", expr),
            ("tumor_expression_units", "TPM (synthetic)"),
            ("mutation_class", cls),
            ("binding_stability", stability),
            ("frac_hydrophobic", hydro),
            ("agretopicity", agret),
            ("foreignness", foreign),
        ])),
        ("_outcome", OrderedDict([("tested", tested), ("recognized", recognized),
                                  ("prevax", prevax), ("postvax", postvax),
                                  ("induced_call", induced_call)])),
    ])


def synthetic_cohort(n_dev_patients=16, n_eval_patients=16, n_candidates=20, seed=SEED):
    """A deterministic, clearly-synthetic cohort: development patients (to FIT the demo model), a disjoint set
    of held-out EVALUATION patients (to score coverage@3 out of sample), and one CASE patient a researcher
    opens (the first evaluation patient). A software fixture, never evidence."""
    rng = random.Random(seed)
    dev, ev = [], []
    for i in range(n_dev_patients):
        pid = f"DEV{i + 1:02d}"
        dev.append(OrderedDict([("patient", pid),
                                ("candidates", [_demo_candidate(rng, pid, j) for j in range(n_candidates)])]))
    for i in range(n_eval_patients):
        pid = f"EVAL{i + 1:02d}"
        ev.append(OrderedDict([("patient", pid),
                               ("candidates", [_demo_candidate(rng, pid, j) for j in range(n_candidates)])]))
    case = OrderedDict([("patient", "CASE01"),
                        ("candidates", [_demo_candidate(rng, "CASE01", j) for j in range(n_candidates)])])
    return OrderedDict([("dev", dev), ("eval", ev), ("case", case), ("seed", seed)])


def _dev_feature_rows(cohort):
    """Flatten the development cohort into vaccine_benchmark candidate dicts WITH recognition labels (used only
    to FIT the demo model)."""
    rows = []
    for p in cohort["dev"]:
        fr, _ = candidate_feature_rows(p["candidates"], p["patient"])
        for src, c in zip(p["candidates"], fr):
            c = OrderedDict(c)
            out = src["_outcome"]
            c["tested"] = bool(out["tested"])
            c["recognized"] = bool(out["recognized"])
            rows.append(c)
    return rows


def _eval_rows_with_outcomes(patient_block):
    """vaccine_benchmark candidate dicts for one evaluation patient, carrying the held recognition outcome."""
    fr, _ = candidate_feature_rows(patient_block["candidates"], patient_block["patient"])
    rows = []
    for src, c in zip(patient_block["candidates"], fr):
        c = OrderedDict(c)
        out = src["_outcome"]
        c["tested"] = bool(out["tested"])
        c["recognized"] = bool(out["recognized"])
        c["_induced"] = bool(out["induced_call"] in ("new", "increase"))
        rows.append(c)
    return rows


def _coverage_at_3(eval_blocks, score_fn, endpoint="recognized"):
    """coverage@3 for one scoring function over the evaluation patients: the number (and ids) of patients for
    whom the top-3 confident binders include >=1 individually confirmed hit on `endpoint`. An untested
    candidate is UNKNOWN (never a hit, never a confirmed negative). Returns per-patient hit/abstain and the
    rate with numerator/denominator."""
    vb = _vb()
    per = []
    hits = 0
    for b in eval_blocks:
        rows = _eval_rows_with_outcomes(b)
        scores = score_fn(rows)                       # candidate_id -> score (higher = better)
        picks, abstain = vb.ranked_pick(rows, scores, budget=BUDGET)
        picked_ids = {c["candidate"] for c in picks}
        got = any((c["_induced"] if endpoint == "induced" else c["recognized"])
                  and c["tested"] and c["candidate"] in picked_ids for c in rows)
        per.append(OrderedDict([("patient", b["patient"]), ("hit", bool(got)), ("abstained", bool(abstain)),
                                ("picks", [c["candidate"] for c in picks])]))
        hits += 1 if got else 0
    n = len(eval_blocks)
    return OrderedDict([("coverage_at_3", round(hits / n, 4) if n else None),
                        ("numerator", hits), ("denominator", n), ("per_patient", per)])


def synthetic_benchmark(cohort=None, model=None, endpoint="recognized"):
    """The decision the lab cares about, on the clearly-synthetic held-out evaluation patients: for how many
    patients do the 3 picks include >=1 individually confirmed hit? Compares method A (binding), B (Helios
    pretreatment model) and C (B + retrieval), on identical patients / pool / budget. Reports gained/lost
    patients vs the binding comparator. A software fixture that exercises the metric; NOT evidence of benefit.
    The real measured result is the TESLA recognition benchmark (`vaccine_benchmark.py rag`)."""
    vb = _vb()
    cohort = cohort or synthetic_cohort()
    model = model or fit_demo_model(cohort)
    ev = cohort["eval"]
    index_rows = load_evidence_index()

    def binding_fn(rows):
        s = vb.binding_scores(rows)
        return {c["candidate"]: s[(c["patient"], c["candidate"])] for c in rows}

    def qhl_fn(rows):
        s = vb.apply_shared_model(model, rows)
        return {c["candidate"]: s[(c["patient"], c["candidate"])] for c in rows}

    def qhl_plus_retrieval_fn(rows):
        s = vb.apply_shared_model(model, rows)
        base = {c["candidate"]: s[(c["patient"], c["candidate"])] for c in rows}
        if not index_rows:
            return base
        # retrieval enters only as a tiny tie-break display feature; by design it does not change the ranking
        for c in rows:
            card = vb.retrieval_evidence_card(c, index_rows)
            base[c["candidate"]] += 1e-9 * card["retrieved_prior_recognized_exact"]
        return base

    a = _coverage_at_3(ev, binding_fn, endpoint)
    b = _coverage_at_3(ev, qhl_fn, endpoint)
    c = _coverage_at_3(ev, qhl_plus_retrieval_fn, endpoint)
    gained = [pa["patient"] for pa, pb in zip(a["per_patient"], b["per_patient"]) if pb["hit"] and not pa["hit"]]
    lost = [pa["patient"] for pa, pb in zip(a["per_patient"], b["per_patient"]) if pa["hit"] and not pb["hit"]]
    return OrderedDict([
        ("synthetic", True),
        ("note", "Clearly-synthetic software fixture exercising coverage@3; NOT evidence of benefit. The "
                 "measured development result is the TESLA recognition benchmark reproduced by "
                 "`vaccine_benchmark.py rag` (shared_model 5/6 vs binding 4/6; retrieval 0/6 pick changes)."),
        ("endpoint", "existing recognition" if endpoint == "recognized" else "vaccine-induced response"),
        ("budget", BUDGET),
        ("comparator_A_binding", a),
        ("method_B_qhl", b),
        ("method_C_qhl_plus_retrieval", c),
        ("patients_gained_by_B_vs_A", gained),
        ("patients_lost_by_B_vs_A", lost),
        ("model_version", (model.get("demo_format") or model.get("format"))),
    ])


def fit_demo_model(cohort=None):
    """Fit the frozen demonstration recognition ranker on the synthetic DEVELOPMENT patients only. Returns a
    shared-model/2 object (so apply_shared_model works unchanged), retagged as the synthetic demo model."""
    vb = _vb()
    cohort = cohort or synthetic_cohort()
    rows = _dev_feature_rows(cohort)
    model = vb.fit_shared_model(rows, source="qhl-vaccine-case-1 synthetic development cohort")
    model["demo_format"] = "qhl-vaccine-case-demo-model/1"
    model["synthetic"] = True
    model["fit_on"] = "synthetic development patients only (a software fixture, not evidence)"
    model["dev_patients"] = [p["patient"] for p in cohort["dev"]]
    model["seed"] = cohort["seed"]
    return model


# =========================================================================================
#  Case store and case
# =========================================================================================
def _published_dr_matrix(key):
    return dr.product_payload(dr.build_published_matrix(key))


def published_examples():
    """The real published example cases a researcher can open (reused from display-recognition-1): full
    source-linked evidence for questions 1-3; question 4 (vaccine-induced) is UNKNOWN for these cases because
    they carry no paired pre/post vaccination assay."""
    out = []
    for info in dr.published_index():
        out.append(OrderedDict([("key", info["key"]), ("label", info["label"]),
                                ("cancer_type", info["cancer_type"]), ("kind", "published_real")]))
    return out


def authentic_examples():
    """Authentic post-vaccination examples a researcher can open through the normal page. The data is licensed
    (not bundled); each descriptor says whether the workbook is present/verified at its documented path. On a
    clean install the example still lists, and opening it returns the documented 'pending' steps."""
    try:
        import sahin2026 as sh
    except Exception:  # pragma: no cover - sahin2026 is stdlib-only, always importable in the workspace
        return []
    d = sh.authentic_descriptor()
    d["kind"] = "authentic_post_vaccination"
    return [d]


# =========================================================================================
#  Documented import formats (CSV + JSON) and downloadable templates (Part 4)
# =========================================================================================
# Each researcher-facing table has: the columns it accepts (name, meaning, whether required), a tiny worked
# CSV template, and the equivalent JSON object. A researcher downloads one, fills it with CODED ids (never
# patient-identifying text) and imports it. A successful import never means the analysis succeeded.
TEMPLATE_SPECS = OrderedDict([
    ("candidates", OrderedDict([
        ("title", "Candidate assessment table"),
        ("kind", "candidates"),
        ("note", "One row per candidate. The binding column (predicted_binding_nm OR predicted_binding_rank) "
                 "is what the numerical ranking needs; the other feature columns are optional and only add "
                 "model features. Coded ids only — no patient-identifying text."),
        ("columns", [
            ("candidate_id", "stable coded id for this candidate (e.g. C01)", True),
            ("patient", "coded patient id; must match the case patient", False),
            ("specimen", "coded specimen id; must be declared for the case", False),
            ("mhc_allele", "restricting HLA allele (e.g. A*02:01)", False),
            ("peptide", "coded peptide tag or sequence", False),
            ("predicted_binding_nm", "predicted binding affinity in nM (lower = stronger)", False),
            ("predicted_binding_rank", "predicted binding percentile rank (lower = stronger)", False),
            ("tumor_expression", "tumour expression level (TPM or coded units)", False),
            ("measured_affinity", "measured binding affinity in nM, if available", False),
            ("binding_stability", "pMHC stability (e.g. half-life, coded)", False),
            ("frac_hydrophobic", "fraction hydrophobic residues", False),
            ("agretopicity", "agretopicity (mutant vs wild-type binding ratio)", False),
            ("foreignness", "foreignness / dissimilarity-to-self score", False),
            ("number_predicting", "number of predictors flagging this candidate", False),
        ]),
        ("feature_columns", ["predicted_binding_nm", "predicted_binding_rank", "tumor_expression",
                             "measured_affinity", "binding_stability", "frac_hydrophobic", "agretopicity",
                             "foreignness", "number_predicting"]),
    ])),
    ("features", OrderedDict([
        ("title", "Pretreatment measurements table"),
        ("kind", "features"),
        ("note", "Optional separate pretreatment-measurements table, one row per candidate, joined to the "
                 "candidate table ONLY when patient and specimen also agree. Use this when measurements come "
                 "from a different file than the candidate list."),
        ("columns", [
            ("candidate_id", "coded candidate id; must match a candidate row", True),
            ("patient", "coded patient id; must match the case patient", False),
            ("specimen", "coded specimen id; must be declared for the case", False),
            ("predicted_binding_nm", "predicted binding affinity in nM (lower = stronger)", False),
            ("predicted_binding_rank", "predicted binding percentile rank (lower = stronger)", False),
            ("tumor_expression", "tumour expression level (TPM or coded units)", False),
            ("measured_affinity", "measured binding affinity in nM, if available", False),
            ("binding_stability", "pMHC stability (coded)", False),
            ("frac_hydrophobic", "fraction hydrophobic residues", False),
            ("agretopicity", "agretopicity", False),
            ("foreignness", "foreignness score", False),
            ("number_predicting", "number of predictors flagging this candidate", False),
        ]),
        ("feature_columns", []),
    ])),
    ("ranking", OrderedDict([
        ("title", "Your lab's recorded ranking"),
        ("kind", "ranking"),
        ("note", "Your lab's own prioritisation of the candidates, highest priority first. This is recorded "
                 "and frozen BEFORE any outcome is imported, so it can be compared against measured outcomes "
                 "without hindsight. You may rank all candidates or only your top few."),
        ("columns", [
            ("rank", "1 = highest priority, 2 = next, …", True),
            ("candidate_id", "coded candidate id; must be one of this case's candidates", True),
        ]),
        ("feature_columns", []),
    ])),
    ("outcomes", OrderedDict([
        ("title", "Measured outcomes table"),
        ("kind", "outcomes"),
        ("note", "Observed outcome per candidate, imported ONLY after the ranking is frozen. The measured "
                 "outcome is score-only: it is never fed back as a prediction input. Leave 'responder' blank "
                 "for a candidate that was not evaluated."),
        ("columns", [
            ("candidate_id", "coded candidate id; must match a candidate row", True),
            ("patient", "coded patient id; must match the case patient", False),
            ("specimen", "coded specimen id; must be declared for the case", False),
            ("responder", "yes / no — was a vaccine-relevant T-cell response observed for this candidate?", True),
            ("assay", "assay that produced the call (e.g. ex vivo IFN-g ELISPOT)", False),
            ("units", "units of the underlying measurement", False),
            ("source", "citation / accession for the outcome", False),
        ]),
        ("feature_columns", []),
    ])),
])

_TRUE_WORDS = {"yes", "y", "true", "1", "responder", "positive", "pos", "+"}
_FALSE_WORDS = {"no", "n", "false", "0", "non_responder", "non-responder", "negative", "neg", "-"}


# Columns that must stay verbatim text: identifiers (leading zeroes preserved) and free-text provenance.
_NEVER_COERCE = frozenset({"candidate_id", "candidate", "patient", "specimen", "specimen_type",
                           "mhc_allele", "peptide", "responder", "assay", "units", "source"})


def _coerce_num(s):
    """Parse a CSV cell to int/float where it is numeric (so downstream numeric checks see a number, not a
    string), else return the original text. Blank handled by the caller."""
    try:
        f = float(s)
    except (TypeError, ValueError):
        return s
    if not math.isfinite(f):
        return s
    return int(f) if f.is_integer() and "." not in str(s) and "e" not in str(s).lower() else f


_UNKNOWN_CALLS = {"", "na", "n/a", "nd", "not_tested", "not tested", "unknown", "?"}


def _responder_bool(value):
    """Parse a measured-outcome responder cell to True / False / None (not evaluated)."""
    if value is None:
        return None
    s = str(value).strip().lower()
    if s in _UNKNOWN_CALLS:
        return None
    if s in _TRUE_WORDS:
        return True
    if s in _FALSE_WORDS:
        return False
    return None


def template_text(kind, fmt):
    """A downloadable template for one table, as CSV ('csv') or JSON ('json')."""
    spec = TEMPLATE_SPECS.get(kind)
    if spec is None:
        raise CaseError(f"no template for {kind!r}")
    cols = [c[0] for c in spec["columns"]]
    if fmt == "csv":
        buf = _io.StringIO()
        w = _csv.writer(buf)
        w.writerow(cols)
        if kind == "ranking":
            w.writerow(["1", "C01"])
            w.writerow(["2", "C02"])
            w.writerow(["3", "C03"])
        elif kind == "outcomes":
            w.writerow(["C01", "PATIENT", "TUMOUR", "yes", "ex vivo IFN-g ELISPOT", "SFC/1e6", ""])
            w.writerow(["C02", "PATIENT", "TUMOUR", "no", "ex vivo IFN-g ELISPOT", "SFC/1e6", ""])
        else:
            w.writerow(["C01", "PATIENT", "TUMOUR", "A*02:01", "PEPTIDE1", "42", "0.2", "180",
                        "", "", "", "", "", "2"][:len(cols)])
        return buf.getvalue()
    if fmt == "json":
        example = {"patient": "PATIENT", "specimen": "TUMOUR", "source": {"citation": "", "doi": None}}
        if kind == "ranking":
            example = OrderedDict([("case_ranking", ["C01", "C02", "C03"]),
                                   ("note", "highest priority first")])
        elif kind == "candidates":
            example["records"] = [OrderedDict([
                ("candidate_id", "C01"), ("patient", "PATIENT"), ("specimen", "TUMOUR"),
                ("mhc_allele", "A*02:01"), ("peptide", "PEPTIDE1"),
                ("pretreatment", OrderedDict([("predicted_binding_nm", 42), ("tumor_expression", 180)]))])]
        elif kind == "features":
            example["records"] = [OrderedDict([("candidate_id", "C01"), ("patient", "PATIENT"),
                                               ("specimen", "TUMOUR"), ("predicted_binding_nm", 42),
                                               ("tumor_expression", 180)])]
        elif kind == "outcomes":
            example["records"] = [OrderedDict([("candidate_id", "C01"), ("patient", "PATIENT"),
                                               ("specimen", "TUMOUR"), ("responder", "yes"),
                                               ("assay", "ex vivo IFN-g ELISPOT")])]
        return json.dumps(example, indent=1)
    raise CaseError(f"unknown template format {fmt!r}")


def templates_doc():
    """The documented import formats (for the page and for a help/export)."""
    out = []
    for kind, spec in TEMPLATE_SPECS.items():
        out.append(OrderedDict([
            ("kind", kind), ("title", spec["title"]), ("note", spec["note"]),
            ("columns", [OrderedDict([("name", n), ("meaning", m), ("required", req)])
                         for (n, m, req) in spec["columns"]]),
            ("csv_template", template_text(kind, "csv")),
            ("json_template", template_text(kind, "json")),
        ]))
    return out


def csv_to_import(kind, text):
    """Parse an uploaded CSV for one table into the JSON object the importer stores. For candidates, the
    feature columns are nested under 'pretreatment' so the join sees them; numbers are coerced where present
    and blank cells are dropped (never coerced to 0)."""
    spec = TEMPLATE_SPECS.get(kind)
    if spec is None:
        raise CaseError(f"no CSV format for {kind!r}")
    reader = _csv.DictReader(_io.StringIO(text))
    if reader.fieldnames is None:
        raise CaseError("the CSV has no header row")
    known = {c[0] for c in spec["columns"]}
    header = [h.strip() for h in reader.fieldnames]
    if kind == "outcomes":
        # Check the original header before DictReader collapses duplicate columns.
        if len(set(header)) != len(header) or "" in header:
            raise CaseError("Outcome headers must be unique and nonblank.")
        missing = sorted({"candidate_id", "responder"} - set(header))
        if missing:
            raise CaseError("Missing required outcome column(s) " + ", ".join(missing))
    unknown = [h for h in header if h and h not in known]
    if unknown:
        raise CaseError(f"unknown column(s) for {kind!r}: {', '.join(unknown)}; "
                        f"allowed: {', '.join(sorted(known))}")
    feat_cols = set(spec.get("feature_columns") or [])
    if kind == "ranking":
        def _rank_key(rc):
            v = _coerce_num((rc[0] or "").strip()) if rc[0] is not None else None
            return v if isinstance(v, (int, float)) else 1e9
        rows = sorted(((r.get("rank"), (r.get("candidate_id") or "").strip()) for r in reader),
                      key=_rank_key)
        ids = [cid for _, cid in rows if cid]
        return OrderedDict([("case_ranking", ids)])
    records = []
    for raw in reader:
        if kind == "outcomes" and (None in raw or None in raw.values()):
            raise CaseError(f"Outcome CSV row {reader.line_num} has the wrong number of fields.")
        rec, feat = OrderedDict(), OrderedDict()
        for col, val in raw.items():
            col = (col or "").strip()
            if col not in known:
                continue
            v = (val or "").strip()
            if v == "":
                continue
            # Identifier and free-text columns are NEVER numerically coerced: a candidate id like "0042" must
            # stay the string "0042" (leading zero preserved, never collapsed to the integer 42), and assay /
            # units / source / responder text stays text. Only known numeric feature columns are coerced.
            coerce = col not in _NEVER_COERCE
            v2 = _coerce_num(v) if coerce else v
            if col in feat_cols:
                feat[col] = v2
            else:
                rec[col] = v2
        if feat:
            rec["pretreatment"] = feat
        if rec or kind == "outcomes":
            records.append(rec)
    return OrderedDict([("records", records)])


class VaccineCase:
    def __init__(self, directory: Path):
        self.dir = Path(directory)
        self.meta = json.loads((self.dir / "meta.json").read_text(encoding="utf-8"))

    @property
    def case_id(self):
        return self.meta["case_id"]

    # ---- study mode (retrospective vs blinded) ----
    def study_mode(self):
        """The declared study mode. A case with no declared mode (legacy, or not yet set) reports
        'unspecified' — the app then states plainly that the original blinding cannot be verified."""
        m = self.meta.get("study_mode")
        return m if m in STUDY_MODES else STUDY_MODE_UNSPECIFIED

    def outcome_exposed_before_freeze(self):
        """Whether a post-vaccination OUTCOME was ever visible for this case before the ranking was frozen.
        This is a one-way fact: once an endpoint could be seen while a ranking was still open, that run's
        blinding can never be verified afterwards, no matter what study mode is declared later. Persisted on
        the case so it survives restarts, API calls and downloaded records."""
        return bool(self.meta.get("outcome_exposed_before_freeze"))

    def _note_outcome_exposure(self, source):
        """Record — permanently and irreversibly — that a post-vaccination outcome was visible before the
        freeze. Called whenever an outcome-bearing input is imported while it would be DISPLAYED (i.e. the
        ranking is not yet frozen and the case is not withholding outcomes as a blinded run does). Switching
        the case to 'blinded' afterwards cannot undo this."""
        if self.meta.get("outcome_exposed_before_freeze"):
            return
        self.meta["outcome_exposed_before_freeze"] = True
        self.meta["outcome_exposed_detail"] = OrderedDict([
            ("source", source),
            ("study_mode_at_exposure", self.study_mode()),
            ("at", _now()),
            ("note", "A post-vaccination outcome was visible before the ranking was frozen, so this run's "
                     "blinding cannot be verified. The case is kept unverified regardless of any study mode "
                     "declared later."),
        ])
        _atomic_write_json(self.dir / "meta.json", self.meta)

    def blinding_verifiable(self):
        """Only assert app-level masking when tracking was active from case creation."""
        return (self.study_mode() == STUDY_MODE_BLINDED
                and self.meta.get("exposure_tracking_version") == 1
                and not self.outcome_exposed_before_freeze())

    def set_study_mode(self, mode):
        """Declare the study mode. This is part of the evaluation design, so it may only be set BEFORE the
        ranking is frozen; once frozen the mode is fixed and recorded in the frozen record. Declaring
        'blinded' does NOT restore verifiable blinding if an outcome was already exposed before the freeze —
        the returned blinding_verifiable reflects that honestly."""
        if mode not in STUDY_MODES:
            raise CaseError(f"study_mode must be one of {STUDY_MODES}, not {mode!r}")
        if self.ranking_frozen():
            raise CaseError("The ranking is already frozen; the study mode is part of the frozen design and "
                            "cannot be changed. Start a correction case if the design was wrong.")
        # A previously hidden paired file can become visible on a mode change.
        # Mark it before the transition, even if the mode is changed back later.
        self.meta = json.loads((self.dir / "meta.json").read_text(encoding="utf-8"))
        if self._load_input("prepost.json") is not None and (
                mode == STUDY_MODE_RETROSPECTIVE or self.study_mode() != STUDY_MODE_BLINDED):
            self._note_outcome_exposure("paired data available during study mode change")
        self.meta["study_mode"] = mode
        _atomic_write_json(self.dir / "meta.json", self.meta)
        out = OrderedDict([("study_mode", mode), ("blinding_verifiable", self.blinding_verifiable())])
        if mode == STUDY_MODE_BLINDED and self.outcome_exposed_before_freeze():
            out["warning"] = ("A post-vaccination outcome was already visible for this case before any "
                              "freeze, so blinding cannot be verified. This run stays unverified; declaring "
                              "'blinded' now does not change that.")
        elif mode == STUDY_MODE_BLINDED and not self.blinding_verifiable():
            out["warning"] = "This case lacks a complete exposure history. Blinding is unverified."
        return out

    def outcomes_released(self):
        """Whether post-vaccination outcomes may be shown/imported for this case yet.

        * retrospective -> always released (clearly labelled retrospective, no blinding claim);
        * blinded       -> released ONLY once the ranking + evaluation plan are frozen (one freeze captures
                           both), so no endpoint can be seen while any ranking is still open;
        * unspecified   -> released (legacy behaviour), but the app flags that blinding is unverifiable.
        """
        mode = self.study_mode()
        if mode == STUDY_MODE_BLINDED:
            return self.ranking_frozen()
        return True

    # ---- fingerprints of the frozen design inputs (to detect silent post-freeze changes) ----
    def _registry_fingerprint(self):
        """A content hash over the validated candidate registry: the WHOLE joined candidate row for each
        candidate (identity, descriptive fields and joined pretreatment inputs), in registry order. Changing
        the candidate set, a descriptive field or any pretreatment value after the freeze changes this
        fingerprint, which is how a silent change to a frozen design input is caught. A separate per-candidate
        pretreatment fingerprint is also reported so a change can be localised."""
        rows, _ = self.candidates_with_pretreatment_checked()
        ids = [r.get("candidate_id") or r.get("candidate") for r in rows]
        pre_fp = OrderedDict([(r.get("candidate_id") or r.get("candidate"),
                               _sha(r.get("pretreatment") or {})) for r in rows])
        return OrderedDict([("registry_ids", ids), ("n_candidates", len(rows)),
                            ("pretreatment_fingerprints", pre_fp),
                            ("sha256", _sha([OrderedDict(r) for r in rows]))])

    # ---- inputs (private; under the case dir, never committed) ----
    def _input_path(self, name):
        return self.dir / "inputs" / name

    def _load_input(self, name):
        p = self._input_path(name)
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None

    # ---- atomic, idempotent, versioned acceptance of an input file ----
    def _versions_dir(self):
        return self.dir / "inputs" / "versions"

    def _store_versioned_input(self, name, obj, *, reason=None):
        """Accept one input file atomically, idempotently and with full version history.

        * Idempotent — if the new content matches the currently accepted content (ignoring timestamps and
          bookkeeping keys), nothing is written and the existing version and audit trail are kept, so a
          repeated identical import is harmless.
        * Versioned correction — a genuine change archives the exact previous accepted file under
          inputs/versions/<name>.v<N>.json and appends an audit entry carrying the correction reason BEFORE
          the new file is written, so the previous accepted record and the reason it was superseded are
          never lost.
        * Crash-safe — the new file is written with os.replace() (atomic rename), so an interrupted write
          never leaves a half-written accepted file; the previous one stays intact.

        Returns {stored, unchanged, version, content_sha256}."""
        path = self._input_path(name)
        prev = self._load_input(name)
        new_sha = _content_sha(obj)
        if isinstance(prev, dict) and prev.get("content_sha256") == new_sha:
            return OrderedDict([("stored", False), ("unchanged", True),
                                ("version", int(prev.get("version", 1))), ("content_sha256", new_sha)])
        version = 1 if not isinstance(prev, dict) else int(prev.get("version", 1)) + 1
        audit = list(prev.get("audit", [])) if isinstance(prev, dict) else []
        if isinstance(prev, dict):
            self._versions_dir().mkdir(parents=True, exist_ok=True)
            archive = self._versions_dir() / f"{name}.v{int(prev.get('version', 1))}.json"
            _atomic_write_json(archive, prev)
            audit.append(OrderedDict([
                ("event", "corrected"), ("at", _now()),
                ("from_version", int(prev.get("version", 1))), ("to_version", version),
                ("from_content_sha256", prev.get("content_sha256")), ("to_content_sha256", new_sha),
                ("reason", reason or "(no correction reason supplied)"),
                ("archived_previous", str(archive.relative_to(self.dir)))]))
        else:
            audit.append(OrderedDict([("event", "created"), ("at", _now()), ("to_version", version),
                                      ("to_content_sha256", new_sha), ("reason", reason)]))
        stored = OrderedDict(obj)
        stored["version"] = version
        stored["content_sha256"] = new_sha
        stored["stored_at"] = _now()
        stored["audit"] = audit
        _atomic_write_json(path, stored)
        return OrderedDict([("stored", True), ("unchanged", False), ("version", version),
                            ("content_sha256", new_sha)])

    def input_versions(self, name):
        """The accepted version number and audit history for one input file (empty if never imported)."""
        obj = self._load_input(name)
        if not isinstance(obj, dict):
            return OrderedDict([("name", name), ("version", 0), ("audit", [])])
        return OrderedDict([("name", name), ("version", int(obj.get("version", 1))),
                            ("content_sha256", obj.get("content_sha256")), ("audit", obj.get("audit", []))])

    @staticmethod
    def _validate_candidate_table(kind, data):
        """Hard validation of a candidate/feature upload BEFORE it is accepted, so an invalid file is
        rejected and the previous accepted record is left intact. Rejects (CaseError) on a blank/missing
        candidate id (an ambiguous row that cannot be attributed), a duplicate candidate id within the file,
        or a non-numeric value in a numeric feature column. Returns the validated record list."""
        records = data.get("records", data.get("candidates", []))
        if not isinstance(records, list):
            raise CaseError(f"the {kind!r} input must carry a 'records' list")
        numeric_cols = {"predicted_binding_nm", "predicted_binding_rank", "tumor_expression",
                        "measured_affinity", "binding_stability", "frac_hydrophobic", "agretopicity",
                        "foreignness", "number_predicting"}
        seen, dups, bad_num, missing_id = set(), [], [], 0
        for r in records:
            if not isinstance(r, dict):
                raise CaseError(f"each {kind!r} record must be an object")
            cid = r.get("candidate_id") or r.get("candidate")
            cid = str(cid).strip() if cid is not None else ""
            if not cid:
                missing_id += 1
                continue
            if cid in seen:
                dups.append(cid)
            seen.add(cid)
            for src in (r, r.get("pretreatment") if isinstance(r.get("pretreatment"), dict) else {}):
                for col in numeric_cols:
                    if col in src and str(src[col]).strip() != "":
                        try:
                            float(src[col])
                        except (TypeError, ValueError):
                            bad_num.append(f"{cid}.{col}={src[col]!r}")
        problems = []
        if missing_id:
            problems.append(f"{missing_id} row(s) carry no candidate_id (every row needs a candidate id)")
        if dups:
            problems.append("duplicate candidate id(s) in the file: " + ", ".join(sorted(set(dups))))
        if bad_num:
            problems.append("non-numeric value(s) in numeric column(s): " + "; ".join(bad_num[:8]))
        if problems:
            raise CaseError("candidate upload rejected (previous accepted record left unchanged): "
                            + "; ".join(problems))
        return records

    def import_json(self, kind, data, reason=None):
        """Import one coded input file. kind in {rna, display, tcell, prepost, candidates, features}.

        Candidate and feature uploads are hard-validated first (duplicate ids, missing ids, invalid numbers),
        so an invalid file is rejected and the previous accepted record is left intact. The accepted file is
        then stored atomically and idempotently with version history (a repeated identical import is a no-op;
        a genuine change archives the previous version with the correction reason). A successful import never
        implies analysis succeeded — the matrix/shortlist still validate at build time."""
        if kind not in ("rna", "display", "tcell", "prepost", "candidates", "features"):
            raise CaseError(f"unknown input kind {kind!r}")
        if not isinstance(data, dict):
            raise CaseError(f"the {kind!r} input must be a JSON object with a 'records' list")
        # The candidate registry and its pretreatment inputs are part of the frozen design. Once the ranking
        # is frozen they may not be silently changed: a re-import is refused so the frozen fingerprint stays
        # true. (A genuine correction after freeze means a new correction case, not an in-place overwrite.)
        if kind in ("candidates", "features", "rna", "display", "tcell") and self.ranking_frozen():
            raise CaseError(f"the ranking is frozen; the {kind!r} design input can no longer be changed "
                            "(this prevents a silent change to a frozen input). Open a correction case "
                            "instead.")
        if kind in ("candidates", "features"):
            self._validate_candidate_table(kind, data)
        res = self._store_versioned_input(f"{kind}.json", data, reason=reason)
        # A paired pre/post record carries a post-vaccination OUTCOME. If it is imported while the ranking is
        # still open and the case is NOT withholding outcomes (i.e. not a blinded run), that endpoint is
        # visible in the matrix before the freeze — a one-way loss of blinding we record permanently so no
        # later 'blinded' declaration can claim verified blinding (defect 2).
        if kind == "prepost" and not self.ranking_frozen() and self.study_mode() != STUDY_MODE_BLINDED:
            self._note_outcome_exposure("paired pre/post import before freeze")
        n = len(data.get("records", data.get("candidates", [])))
        note = ("Identical to the current accepted version — nothing changed (idempotent re-import)."
                if res["unchanged"] else
                "Imported. A successful upload does NOT mean analysis succeeded — open the evidence matrix "
                "to see what was actually interpretable.")
        return OrderedDict([("imported", kind), ("records", n), ("version", res["version"]),
                            ("unchanged", res["unchanged"]), ("note", note)])

    # ---- evidence matrix ----
    def _dr_matrix(self):
        origin = self.meta.get("origin")
        if origin == "published_real":
            return _published_dr_matrix(self.meta["published_key"])
        # coded / synthetic / upload: assemble from imported inputs
        inputs = OrderedDict()
        for kind, key in (("rna", "rna"), ("display", "hla_display"), ("tcell", "tcell")):
            d = self._load_input(f"{kind}.json")
            if d is not None:
                inputs[key] = d
        if not inputs:
            # empty but valid: an intake-only case
            case = dr.assemble_case(OrderedDict(), expected_patient=self.meta.get("patient"),
                                    expected_specimen=self.meta.get("specimen"))
        else:
            dr._inject_rna_sources(inputs)
            bundle = OrderedDict([(k, self.meta.get(k)) for k in
                                  ("case_id", "patient", "specimen", "specimen_type", "source")])
            bundle["specimen_relationships"] = self.meta.get("specimen_relationships") or []
            case = dr.assemble_case(inputs, expected_patient=self.meta.get("patient"),
                                    expected_specimen=self.meta.get("specimen"), bundle=bundle)
        m = dr.build_matrix(case, origin=dr.ORIGIN_UPLOAD if origin != "published_real" else dr.ORIGIN_BUNDLED)
        m["cancer_type"] = self.meta.get("tumour_type")
        return m

    def evidence_matrix(self):
        prepost = self._load_input("prepost.json")
        # Blinded evaluation: the post-vaccination ("induced after") readout is an OUTCOME, so it must not be
        # visible while the ranking is still open. Until the ranking is frozen we build the matrix WITHOUT the
        # paired post-vaccination record, so the induced-after column reads "unknown" rather than leaking the
        # endpoint. This closes the paired pre/post upload route that could otherwise reveal outcomes early.
        withheld = False
        if self.study_mode() == STUDY_MODE_BLINDED and not self.outcomes_released():
            prepost = None
            withheld = True
        registry_ids = None
        if self.meta.get("origin") not in ("synthetic_demo", "published_real"):
            reg_rows, _ = self.candidates_with_pretreatment_checked()
            registry_ids = [r.get("candidate_id") or r.get("candidate") for r in reg_rows]
        m = build_evidence_matrix(self.meta, self._dr_matrix(), prepost=prepost, registry_ids=registry_ids)
        m["study_mode"] = self.study_mode()
        m["blinding_verifiable"] = self.blinding_verifiable()
        m["post_vaccination_withheld_blinded"] = withheld
        if withheld:
            m["post_vaccination_note"] = ("Blinded evaluation: post-vaccination outcomes are withheld until "
                                          "the ranking and evaluation plan are frozen.")
        if self.outcome_exposed_before_freeze():
            m["outcome_exposed_before_freeze"] = True
            m["blinding_note"] = ("A post-vaccination outcome was visible before any freeze on this case, so "
                                  "its blinding cannot be verified. The case is treated as unverified "
                                  "regardless of the declared study mode.")
        return m

    # ---- candidates with pretreatment inputs (for the shortlist) ----
    def _accepted_specimens(self):
        acc = set()
        if self.meta.get("specimen"):
            acc.add(self.meta.get("specimen"))
        for rel in (self.meta.get("specimen_relationships") or []):
            s = rel.get("specimen") if isinstance(rel, dict) else rel
            if s:
                acc.add(s)
        return acc

    def _provenance_ok(self, rec, kind):
        """Check an uploaded candidate/feature record against the case header BEFORE it is joined. A matching
        candidate id is NOT sufficient: a record for another patient, or on a specimen not declared for this
        case, is rejected and never used. Returns (ok, reason_or_None, detail_or_None)."""
        header_patient = self.meta.get("patient")
        pat = rec.get("patient")
        spec = rec.get("specimen")
        if pat is not None and header_patient is not None and str(pat) != str(header_patient):
            return (False, f"{kind}_patient_mismatch",
                    f"record patient {pat!r} != case patient {header_patient!r}")
        accepted = self._accepted_specimens()
        if spec is not None and accepted and spec not in accepted:
            return (False, f"{kind}_specimen_not_in_case",
                    f"specimen {spec!r} is not declared for this case")
        return (True, None, None)

    def candidates_with_pretreatment(self):
        """Back-compat: the joined candidate rows only (provenance-rejected records dropped)."""
        rows, _ = self.candidates_with_pretreatment_checked()
        return rows

    def candidates_with_pretreatment_checked(self):
        """The candidate list carrying pretreatment inputs, with patient/specimen provenance enforced on BOTH
        the candidate and the feature uploads before joining them. A candidate whose provenance conflicts with
        the case header is dropped; a feature record that conflicts is not joined (so the candidate shows a
        missing binding input and the shortlist is withheld, rather than silently borrowing another patient's
        or specimen's features on a candidate-id match alone). Returns (rows, rejected)."""
        if self.meta.get("origin") == "synthetic_demo":
            cohort = synthetic_cohort()
            return cohort["case"]["candidates"], []
        cands = self._load_input("candidates.json")
        feats = self._load_input("features.json")
        rejected = []
        if cands is None:
            return [], rejected
        # Feature records: keep only those that pass the header provenance checks.
        feat_by_cid, feat_prov = {}, {}
        if feats:
            for r in feats.get("records", []):
                fcid = r.get("candidate_id") or r.get("candidate")
                ok, reason, detail = self._provenance_ok(r, "feature")
                if not ok:
                    rejected.append(OrderedDict([("candidate_id", fcid), ("reason", reason),
                                                 ("detail", detail)]))
                    continue
                feat_by_cid[fcid] = r
                feat_prov[fcid] = (r.get("patient"), r.get("specimen"))
        out = []
        for c in cands.get("records", cands.get("candidates", [])):
            cid = c.get("candidate_id") or c.get("candidate")
            ok, reason, detail = self._provenance_ok(c, "candidate")
            if not ok:
                rejected.append(OrderedDict([("candidate_id", cid), ("reason", reason), ("detail", detail)]))
                continue
            row = OrderedDict(c)
            row["candidate_id"] = cid
            if cid in feat_by_cid and "pretreatment" not in row:
                # Candidate-id match is not enough: the feature's patient/specimen must also agree with the
                # candidate's own declared patient/specimen where both are stated.
                fpat, fspec = feat_prov[cid]
                cpat, cspec = c.get("patient"), c.get("specimen")
                conflict = ((fpat is not None and cpat is not None and str(fpat) != str(cpat)) or
                            (fspec is not None and cspec is not None and fspec != cspec))
                if conflict:
                    rejected.append(OrderedDict([
                        ("candidate_id", cid), ("reason", "feature_candidate_provenance_mismatch"),
                        ("detail", f"feature (patient={fpat!r}, specimen={fspec!r}) does not match candidate "
                                   f"(patient={cpat!r}, specimen={cspec!r})")]))
                else:
                    row["pretreatment"] = feat_by_cid[cid]
            out.append(row)
        return out, rejected

    def shortlist(self):
        cands, rejected = self.candidates_with_pretreatment_checked()
        if not cands:
            out = OrderedDict([("supported", False),
                               ("reason", "This case has no candidate pretreatment-input table.")])
            if rejected:
                out["rejected_candidate_records"] = rejected
            return out
        sc = shortlist_comparison(self.meta, cands)
        if rejected:
            sc["rejected_candidate_records"] = rejected
        return sc

    def coverage_report(self):
        """Per-target eligibility for the numerical ranking comparison, using the SAME provenance-enforced
        patient/specimen feature join the shortlist uses (and the retrospective eligibility check reuses), so
        the join can never silently borrow another patient's or specimen's features. For each candidate it
        reports whether the REQUIRED pretreatment binding input is present (after the verified join) and
        whether an OBSERVED outcome is present, then says how many targets can be compared and why the rest
        are unavailable. Post-vaccination readouts and responder-only annotations are OUTCOME-side: they are
        read only to score a comparison, never as a prediction input, so a candidate with an outcome but no
        pretreatment input is NOT comparable."""
        cands, rejected = self.candidates_with_pretreatment_checked()
        matrix = self.evidence_matrix()
        outcome_by_cid = {}
        for row in matrix.get("candidates", []):
            ind = row.get("induced_after") or {}
            has_out = (ind.get("subtype") in ("newly_detected", "amplified", "no_response")
                       or ind.get("call") in ("positive", "negative"))
            outcome_by_cid[row.get("candidate_id")] = (has_out, ind.get("call"), ind.get("subtype"))
        per, reasons = [], OrderedDict()
        n_comparable = n_with_outcome = n_scorable = 0
        for c in cands:
            cid = c.get("candidate_id") or c.get("candidate")
            feat = c.get("pretreatment") or {}
            has_binding = (_num_or_none(feat.get("predicted_binding_nm")) is not None
                           or _num_or_none(feat.get("predicted_binding_rank")) is not None)
            has_out, call, subtype = outcome_by_cid.get(cid, (False, None, None))
            why = []
            if not has_binding:
                why.append("no pretreatment binding input after the verified patient/specimen join")
            if not has_out:
                why.append("no observed outcome to score against")
            comparable = has_binding                 # ranking needs the pretreatment input, not the outcome
            scorable = has_binding and has_out        # to SCORE the ranking we also need the outcome
            n_comparable += 1 if comparable else 0
            n_with_outcome += 1 if has_out else 0
            n_scorable += 1 if scorable else 0
            if not comparable:
                reasons["missing_pretreatment_binding_input"] = \
                    reasons.get("missing_pretreatment_binding_input", 0) + 1
            per.append(OrderedDict([
                ("candidate_id", cid), ("has_pretreatment_binding_input", has_binding),
                ("has_observed_outcome", has_out), ("observed_outcome_call", call),
                ("observed_outcome_subtype", subtype),
                ("comparable_in_ranking", comparable), ("scorable", scorable),
                ("unavailable_reasons", why)]))
        n = len(cands)
        out = OrderedDict([
            ("n_candidates", n),
            ("n_comparable", n_comparable),
            ("n_not_comparable", n - n_comparable),
            ("n_with_observed_outcome", n_with_outcome),
            ("n_scorable", n_scorable),
            ("all_comparable", n > 0 and n_comparable == n),
            ("unavailable_reason_counts", reasons),
            ("per_candidate", per),
            ("outcome_is_score_only", "Observed response categories and post-vaccination readouts are read "
             "ONLY to score a comparison; they are never a prediction input. A target with an outcome but no "
             "pretreatment input is not comparable."),
        ])
        if rejected:
            out["rejected_records"] = rejected
        if n_comparable < n:
            out["data_request"] = _retro_data_request()
        return out

    # ---- lock (write-once) ----
    def lock_path(self):
        return self.dir / "shortlist-lock.json"

    def lock_shortlist(self):
        """Freeze the shortlist picks (candidate ids only) by content hash. Write-once: a second attempt is
        refused. Locking the picks before any outcome is read is what makes the frozen prediction immovable."""
        sc = self.shortlist()
        if not sc.get("supported"):
            raise CaseError("Cannot lock: the numerical shortlist is not supported for this case "
                            f"({sc.get('reason')}).")
        if self.lock_path().exists():
            existing = json.loads(self.lock_path().read_text(encoding="utf-8"))
            return OrderedDict([("already_locked", True), ("lock", existing)])
        picks = OrderedDict([("binding_baseline_top3", sc["binding_baseline_top3"]),
                             ("qhl_top3", sc["qhl_top3"]), ("budget", BUDGET),
                             ("model_version", sc["model_version"])])
        lock = OrderedDict([
            ("format", "qhl-vaccine-case-lock/1"),
            ("case_id", self.case_id), ("patient", self.meta.get("patient")),
            ("synthetic", bool(self.meta.get("synthetic"))),
            ("picks", picks), ("picks_sha256", _sha(picks)),
            ("model_version", sc["model_version"]),
            ("training_cohort", sc.get("training_cohort")),
            # The exact model, inputs and evidence index behind these picks, frozen with them.
            ("fingerprints", sc.get("fingerprints")),
            ("note", "The saved selection is fixed. This lock alone cannot establish blinding."),
        ])
        _atomic_write_json(self.lock_path(), lock)
        return OrderedDict([("already_locked", False), ("lock", lock)])

    # ---- CSV import (documented formats) ----
    def import_csv(self, kind, text, reason=None):
        """Import one coded table from CSV text. candidates/features go through the normal import; ranking and
        outcomes go through their own recorded/gated paths. `reason` records a correction reason in the
        versioned import audit (candidates/features/outcomes)."""
        if kind == "ranking":
            obj = csv_to_import("ranking", text)
            return self.record_ranking(obj["case_ranking"])
        if kind == "outcomes":
            return self.import_outcomes(csv_to_import("outcomes", text), reason=reason)
        obj = csv_to_import(kind, text)
        return self.import_json(kind, obj, reason=reason)

    # ---- the lab's own recorded ranking (frozen before outcomes) ----
    def _known_candidate_ids(self):
        rows, _ = self.candidates_with_pretreatment_checked()
        return [r.get("candidate_id") or r.get("candidate") for r in rows]

    def ranking_path(self):
        return self._input_path("recorded-ranking.json")

    def ranking_lock_path(self):
        return self.dir / "recorded-ranking-lock.json"

    def recorded_ranking(self):
        """The lab's recorded ranking and its frozen state (None if not yet recorded)."""
        if self.ranking_lock_path().exists():
            return json.loads(self.ranking_lock_path().read_text(encoding="utf-8"))
        p = self.ranking_path()
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None

    def record_ranking(self, ranked_ids, note=None):
        """Record (or revise) the lab's own priority order over this case's candidates. Every id must be one
        of the case's candidates (identity check) and no id may repeat. Editable until frozen; refused after."""
        if self.ranking_lock_path().exists():
            raise CaseError("The ranking is frozen; it cannot be changed. Freeze happens once, before "
                            "outcomes are imported.")
        if not isinstance(ranked_ids, (list, tuple)) or not ranked_ids:
            raise CaseError("Provide a non-empty ordered list of candidate ids.")
        ranked = [str(c).strip() for c in ranked_ids if str(c).strip()]
        known = set(self._known_candidate_ids())
        if not known:
            raise CaseError("Import the candidate table before recording a ranking.")
        unknown = [c for c in ranked if c not in known]
        if unknown:
            raise CaseError(f"ranking references candidate id(s) not in this case: {', '.join(unknown)}")
        if len(set(ranked)) != len(ranked):
            raise CaseError("the ranking lists a candidate more than once")
        (self.dir / "inputs").mkdir(parents=True, exist_ok=True)
        rec = OrderedDict([("format", "qhl-vaccine-case-ranking/1"), ("case_id", self.case_id),
                           ("patient", self.meta.get("patient")), ("case_ranking", ranked),
                           ("note", note), ("recorded_at", _now()), ("frozen", False)])
        _atomic_write_json(self.ranking_path(), rec)
        return OrderedDict([("recorded", True), ("n_ranked", len(ranked)), ("frozen", False)])

    def freeze_ranking(self, endpoint=None, comparators=None):
        """Freeze the recorded ranking AND the full evaluation plan by content hash (write-once). This must
        happen BEFORE any outcome is imported, so the comparison against measured outcomes carries no
        hindsight, and in blinded mode it is the single event that releases outcomes.

        The frozen record captures everything needed to score the stored selections later WITHOUT recomputing
        anything once outcomes are released:
          * study mode (and whether blinding is verifiable);
          * the candidate registry fingerprint and each pretreatment input fingerprint (so a later silent
            change to a frozen design input is detected);
          * the researcher's recorded order;
          * the available comparator selections (the model and binding top-k lists), COMPUTED NOW and stored,
            never recomputed after outcomes are seen;
          * the model version and fingerprint;
          * the evaluation budget and endpoint;
          * a timestamp.
        """
        if self.ranking_lock_path().exists():
            return OrderedDict([("already_frozen", True),
                                ("lock", json.loads(self.ranking_lock_path().read_text(encoding="utf-8")))])
        rec = self.recorded_ranking()
        if rec is None:
            raise CaseError("Record a ranking before freezing it.")
        # Comparator selections are computed HERE, before any outcome exists, and stored in the frozen record.
        sc = self.shortlist()
        comparator_selections = OrderedDict()
        model_version = model_fp = None
        if sc.get("supported"):
            comparator_selections["qhl_recognition_top_k"] = sc.get("qhl_top3") or []
            comparator_selections["binding_baseline_top_k"] = sc.get("binding_baseline_top3") or []
            model_version = sc.get("model_version")
            model_fp = (sc.get("fingerprints") or {}).get("model") or (sc.get("fingerprints") or {}).get(
                "model_sha256")
        else:
            comparator_selections["unavailable_reason"] = sc.get("reason")
        if comparators:  # caller may restrict which comparators are part of the plan
            comparator_selections = OrderedDict(
                [(k, v) for k, v in comparator_selections.items()
                 if k in set(comparators) or k == "unavailable_reason"])
        reg_fp = self._registry_fingerprint()
        payload = OrderedDict([("case_ranking", rec["case_ranking"]), ("budget", BUDGET),
                               ("registry_sha256", reg_fp["sha256"]),
                               ("comparator_selections", comparator_selections),
                               ("endpoint", endpoint or DEFAULT_ENDPOINT),
                               ("study_mode", self.study_mode())])
        lock = OrderedDict([
            ("format", "qhl-vaccine-case-ranking-lock/2"), ("case_id", self.case_id),
            ("patient", self.meta.get("patient")),
            ("study_mode", self.study_mode()), ("blinding_verifiable", self.blinding_verifiable()),
            ("outcome_exposed_before_freeze", self.outcome_exposed_before_freeze()),
            ("case_ranking", rec["case_ranking"]), ("note", rec.get("note")),
            # the full frozen evaluation plan
            ("evaluation_plan", OrderedDict([
                ("budget", BUDGET), ("endpoint", endpoint or DEFAULT_ENDPOINT),
                ("comparator_selections", comparator_selections),
                ("model_version", model_version), ("model_fingerprint", model_fp)])),
            ("candidate_registry_fingerprint", reg_fp),
            ("ranking_sha256", _sha(payload)), ("frozen", True),
            ("recorded_at", rec.get("recorded_at")), ("frozen_at", _now()),
            ("integrity", "The ranking and plan were frozen before accepting the scoring table. "
                          "The saved comparison uses the selections recorded in this lock. "
                          "See blinding_verifiable for the separate assessment of masking."),
        ])
        _atomic_write_json(self.ranking_lock_path(), lock)
        return OrderedDict([("already_frozen", False), ("lock", lock)])

    def ranking_frozen(self):
        return self.ranking_lock_path().exists()

    def frozen_inputs_status(self):
        """Compare the current candidate-registry fingerprint with the one captured at freeze, to catch a
        silent change to a frozen design input. Returns None if not frozen, else a dict with ok/changed."""
        if not self.ranking_frozen():
            return None
        lock = json.loads(self.ranking_lock_path().read_text(encoding="utf-8"))
        frozen = (lock.get("candidate_registry_fingerprint") or {}).get("sha256")
        if frozen is None:
            return OrderedDict([("verifiable", False),
                                ("note", "This freeze predates registry fingerprinting; a post-freeze change "
                                         "to the design inputs cannot be verified for this legacy record.")])
        current = self._registry_fingerprint()["sha256"]
        changed = current != frozen
        return OrderedDict([("verifiable", True), ("changed", changed),
                            ("frozen_sha256", frozen), ("current_sha256", current),
                            ("note", "A frozen design input was changed after the freeze — the frozen record "
                                     "no longer matches the current inputs." if changed else
                                     "Frozen design inputs are unchanged since the freeze.")])

    # ---- measured outcomes (imported ONLY after the ranking is frozen) ----
    def outcomes_path(self):
        return self._input_path("outcomes.json")

    def import_outcomes(self, data, reason=None):
        """Import the measured-outcome table. Refused until the ranking is frozen (freeze-before-outcomes).
        Outcomes are score-only; they are never used as a prediction input.

        Validate all rows before saving. Blank calls remain unknown. A correction reason
        cannot override malformed rows, conflicting calls or provenance errors."""
        if not self.ranking_frozen():
            raise CaseError("Freeze your recorded ranking before importing outcomes "
                            "(outcomes must not be visible while the ranking is still open).")
        if not isinstance(data, dict):
            raise CaseError("the outcomes input must be a JSON object with a 'records' list")
        registry = {str(c).strip() for c in self._known_candidate_ids()}
        if not registry:
            raise CaseError("This case has no validated candidate IDs for scoring.")
        records = data.get("records")
        if not isinstance(records, list) or not records:
            raise CaseError("Provide a nonempty list of outcome records.")
        kept, rejected = [], []
        for number, r in enumerate(records, 1):
            if not isinstance(r, dict):
                raise CaseError(f"Outcome record {number} must be an object.")
            cid = r.get("candidate_id") or r.get("candidate")
            if not isinstance(cid, (str, int)) or isinstance(cid, bool) or not str(cid).strip():
                rejected.append({"candidate_id": f"record {number}", "reason": "missing candidate_id"})
                continue
            call = r.get("responder")
            if (call is not None and _responder_bool(call) is None
                    and str(call).strip().lower() not in _UNKNOWN_CALLS):
                rejected.append({"candidate_id": cid, "reason": "invalid responder value"})
                continue
            ok, why, detail = self._provenance_ok(r, "outcome")
            if not ok:
                rejected.append(OrderedDict([("candidate_id", cid), ("reason", why), ("detail", detail)]))
                continue
            if str(cid).strip() not in registry:
                rejected.append(OrderedDict([
                    ("candidate_id", cid), ("reason", "outcome_unknown_candidate"),
                    ("detail", f"candidate id {cid!r} is not in this case's validated candidate registry")]))
                continue
            kept.append(r)
        # ATOMIC validation. An outcomes upload is accepted ONLY if EVERY row is valid. If ANY row fails
        # provenance (wrong patient / undeclared specimen / missing id) or names a candidate that is not in
        # this case's validated registry, the WHOLE file is refused and the previously accepted record,
        # version, result, lock and audit history are left exactly as they were. A single bad row can
        # therefore never slip a silent change to the other rows past the researcher: the reference build
        # (f8a1950) accepted the four valid rows of outcomes-unknown-id.csv — whose only invalid row was an
        # unregistered id, and which also quietly changed candidate A — and so flipped a saved HIT to MISS.
        if rejected:
            lines = "; ".join(
                "{}: {}".format("(no id)" if x["candidate_id"] is None else x["candidate_id"], x["reason"])
                for x in rejected[:12])
            raise CaseError(
                "outcomes upload refused (previous accepted record, version, result, lock and history left "
                "unchanged): {} of {} row(s) failed validation — {}. Fix every flagged row and re-upload the "
                "complete corrected file; Helios never accepts only part of an outcomes file.".format(
                    len(rejected), len(records), lines))
        # Contradictory rows (same candidate called both yes and no, unresolved) make the whole upload
        # INVALID. We never silently pick a winner — not last-wins and not first-wins — and we never let a
        # contradictory call change a result that was already saved. The upload is refused (naming the
        # conflicted candidates) and any previously accepted outcomes record is left intact; the researcher
        # must resolve the contradiction to one definite call per candidate and re-upload. (A single assay
        # with one call per candidate is assumed for the pilot; genuine multi-assay disagreement is a
        # separate, future feature, not a silent score.)
        by_cid = OrderedDict()
        for r in kept:
            cid = r.get("candidate_id") or r.get("candidate")
            rb = _responder_bool(r.get("responder"))
            if cid is not None and rb is not None:
                by_cid.setdefault(str(cid).strip(), set()).add(rb)
        conflicts = [OrderedDict([("candidate_id", cid),
                                  ("calls", sorted("yes" if c else "no" for c in calls))])
                     for cid, calls in by_cid.items() if len(calls) > 1]
        if conflicts:
            names = ", ".join(c["candidate_id"] for c in conflicts)
            raise CaseError(
                "outcomes upload refused (previous accepted record left unchanged): contradictory responder "
                f"calls for candidate(s) {names} (both yes and no). Resolve the contradiction to one definite "
                "call per candidate and re-upload — the conflicting calls are never silently resolved to one "
                "row, and a contradictory upload is not allowed to change an already-saved result.")
        obj = OrderedDict([("format", "qhl-vaccine-case-outcomes/1"), ("records", kept)])
        # A legitimate CORRECTION to an already-accepted outcomes record must carry an explicit reason, so
        # the audit trail records WHY the measured outcomes changed (e.g. "re-read ELISPOT plate"). The very
        # first import (no prior accepted record) and an identical idempotent re-import need no reason.
        prev = self._load_input("outcomes.json")
        would_change = not (isinstance(prev, dict) and prev.get("content_sha256") == _content_sha(obj))
        if prev is not None and would_change and not (isinstance(reason, str) and reason.strip()):
            raise CaseError(
                "this outcomes file differs from the accepted record, so it is a correction and needs an "
                "explicit reason (what changed and why). Re-upload with a reason — the current accepted "
                "record, version and history are left unchanged until you do.")
        res = self._store_versioned_input("outcomes.json", obj, reason=reason)
        note = ("Identical to the current accepted outcomes — nothing changed (idempotent re-import)."
                if res["unchanged"] else
                "Outcomes stored. They are read only to score the comparison, never as a prediction input.")
        out = OrderedDict([("imported", "outcomes"), ("records", len(kept)),
                           ("version", res["version"]), ("unchanged", res["unchanged"]), ("note", note)])
        if rejected:
            out["rejected"] = rejected
        return out

    def _resolve_outcomes(self):
        """Reduce imported outcome rows to one responder call per candidate, resolving contradictions
        EXPLICITLY rather than by silent last-wins. Returns (measured, conflicts):
          * measured  -- {candidate_id: bool} for candidates with a single consistent definite yes/no;
          * conflicts -- [{candidate_id, calls}] for candidates whose rows give BOTH yes and no — these are
                         EXCLUDED from measured (treated as unknown), not resolved to whichever row came last.
        A candidate with no row, or only blank/unknown responder cells, is absent from both."""
        obj = self._load_input("outcomes.json")
        by_cid = OrderedDict()
        if isinstance(obj, dict):
            for r in obj.get("records", []):
                cid = r.get("candidate_id") or r.get("candidate")
                rb = _responder_bool(r.get("responder"))
                if cid is not None and rb is not None:
                    by_cid.setdefault(str(cid).strip(), set()).add(rb)
        measured, conflicts = OrderedDict(), []
        for cid, calls in by_cid.items():
            if len(calls) == 1:
                measured[cid] = next(iter(calls))
            else:
                conflicts.append(OrderedDict([("candidate_id", cid),
                                              ("calls", sorted("yes" if c else "no" for c in calls))]))
        return measured, conflicts

    def _measured_outcomes(self):
        """{candidate_id: responder_bool} over outcome rows that passed provenance and gave a single
        consistent definite yes/no. Candidates with contradictory rows are EXCLUDED (see _resolve_outcomes);
        candidates with no row or a blank responder cell are simply absent."""
        measured, _ = self._resolve_outcomes()
        return measured

    def outcome_conflicts(self):
        """Candidates whose imported outcome rows contradict each other (excluded from scoring)."""
        _, conflicts = self._resolve_outcomes()
        return conflicts

    @staticmethod
    def _score_ranking(ranked_ids, measured, budget):
        """Score one FROZEN ranking against measured outcomes, without ever reordering it.

        The top-`budget` shortlist is taken from the ranking as recorded — BEFORE any outcome is examined —
        so unmeasured candidates keep their place and are never dropped to pull a later candidate into the
        shortlist. ``measured`` maps candidate id -> True/False only for candidates with a definite measured
        outcome; a candidate absent from it is UNKNOWN (not measured), never a negative.

        Decision over the shortlist:
          * hit            -- at least one MEASURED POSITIVE sits in the top-`budget`;
          * miss           -- the whole top-`budget` is measured and none is a responder;
          * indeterminate  -- no measured positive in the top-`budget`, but at least one of its slots is
                              unmeasured, so a miss cannot be established.
        The rank of the first observed responder is its ORIGINAL position in the frozen ranking (1-based over
        the whole order), so a responder outside the shortlist is reported at its true rank, not renumbered.
        Measured and unmeasured counts are reported separately, for the shortlist and for the whole ranking."""
        top = list(ranked_ids[:budget])
        top_outcomes = []
        for pos, c in enumerate(top, start=1):
            if c in measured:
                state = "positive" if measured[c] else "negative"
            else:
                state = "unknown"
            top_outcomes.append(OrderedDict([("candidate_id", c), ("position", pos), ("outcome", state)]))
        responders_in_top = sum(1 for o in top_outcomes if o["outcome"] == "positive")
        measured_in_top = sum(1 for o in top_outcomes if o["outcome"] in ("positive", "negative"))
        unmeasured_in_top = len(top) - measured_in_top
        if responders_in_top >= 1:
            result = "hit"
        elif unmeasured_in_top == 0 and len(top) > 0:
            result = "miss"
        else:
            result = "indeterminate"
        rank_first = None
        for i, c in enumerate(ranked_ids, start=1):
            if measured.get(c) is True:
                rank_first = i
                break
        n_measured = sum(1 for c in ranked_ids if c in measured)
        return OrderedDict([
            ("top", top),
            ("top_outcomes", top_outcomes),
            ("result", result),
            ("responders_in_top", responders_in_top),
            ("measured_in_top", measured_in_top),
            ("unmeasured_in_top", unmeasured_in_top),
            ("covered", result == "hit"),
            ("rank_of_first_responder", rank_first),
            ("n_ranked", len(ranked_ids)),
            ("n_measured", n_measured),
            ("n_unmeasured", len(ranked_ids) - n_measured),
            ("n_scored", n_measured),  # back-compat alias: candidates with a measured outcome
        ])

    def compare_recorded_vs_measured(self):
        """Compare the lab's FROZEN recorded ranking against the MEASURED outcomes, alongside the model's
        ranking and the binding baseline for context. Retrospective, within one case, score-only; it is not
        independent validation and not a probability of patient benefit."""
        if not self.ranking_frozen():
            return OrderedDict([("supported", False),
                                ("reason", "Record and freeze your ranking first.")])
        measured = self._measured_outcomes()
        if not measured:
            return OrderedDict([("supported", False),
                                ("reason", "Import measured outcomes (after freezing the ranking) to compare.")])
        lock = json.loads(self.ranking_lock_path().read_text(encoding="utf-8"))
        lab = lock["case_ranking"]
        n_responders = sum(1 for v in measured.values() if v)
        n_candidates = len(self._known_candidate_ids())
        lab_score = self._score_ranking(lab, measured, BUDGET)
        methods = [OrderedDict([("method", "your recorded ranking"), ("source", "lab (frozen)"),
                                ("ranking", lab)] + list(lab_score.items()))]
        # Score the comparator selections that were FROZEN at freeze time (before any outcome existed). The
        # comparators are NEVER recomputed here: recomputing after outcomes are released would let the model
        # or baseline silently change in response to the outcomes. A legacy lock (format /1) carried no
        # frozen comparator selections; for it we fall back to the live shortlist and say so.
        plan = lock.get("evaluation_plan") or {}
        frozen_sel = plan.get("comparator_selections") or {}
        comparators_frozen = bool(frozen_sel.get("qhl_recognition_top_k") is not None
                                  or frozen_sel.get("binding_baseline_top_k") is not None)
        model_note = None
        if comparators_frozen:
            for label, key, src in (
                    ("Helios recognition ranking", "qhl_recognition_top_k", plan.get("model_version")),
                    ("binding-only baseline", "binding_baseline_top_k", "binding affinity")):
                order = frozen_sel.get(key)
                if order is None:
                    continue
                methods.append(OrderedDict([("method", label), ("source", src),
                                            ("ranking", order), ("selection", "frozen at freeze time")]
                                           + list(self._score_ranking(order, measured, BUDGET).items())))
        else:
            sc = self.shortlist()
            if sc.get("supported"):
                for label, key, src in (("Helios recognition ranking", "qhl_top3", sc.get("model_version")),
                                        ("binding-only baseline", "binding_baseline_top3", "binding affinity")):
                    order = sc.get(key) or []
                    methods.append(OrderedDict([("method", label), ("source", src), ("ranking", order),
                                                ("selection", "recomputed (legacy lock without frozen "
                                                              "comparators)")]
                                               + list(self._score_ranking(order, measured, BUDGET).items())))
                model_note = ("Legacy frozen record (no stored comparator selections): the model and baseline "
                              "shown here were recomputed from current inputs, not scored from a frozen "
                              "selection. New freezes store the comparator selections and score them directly.")
            else:
                model_note = (f"The model shortlist is not available for this case ({sc.get('reason')}), so "
                              "only your recorded ranking is scored.")
        inputs_status = self.frozen_inputs_status()
        out = OrderedDict([
            ("supported", True),
            ("budget", BUDGET),
            ("study_mode", self.study_mode()),
            ("blinding_verifiable", self.blinding_verifiable()),
            ("outcome_exposed_before_freeze", self.outcome_exposed_before_freeze()),
            ("comparators_scored_from_frozen_selection", comparators_frozen),
            ("frozen_inputs_status", inputs_status),
            ("n_candidates", n_candidates),
            ("n_with_measured_outcome", len(measured)),
            ("n_responders", n_responders),
            # Separate denominators: how many candidates (and how many of the frozen top-`budget`) carry a
            # measured outcome versus are still unmeasured. The two are never mixed into one coverage number.
            ("measured_denominator", len(measured)),
            ("unmeasured_denominator", n_candidates - len(measured)),
            ("your_result", lab_score["result"]),
            ("your_measured_in_top", lab_score["measured_in_top"]),
            ("your_unmeasured_in_top", lab_score["unmeasured_in_top"]),
            ("your_rank_of_first_responder", lab_score["rank_of_first_responder"]),
            ("result_legend", OrderedDict([
                ("hit", "at least one measured responder sits in the frozen top-3"),
                ("miss", "the whole frozen top-3 is measured and none is a responder"),
                ("indeterminate", "no measured responder in the top-3, but at least one top-3 slot is "
                                  "unmeasured, so a miss cannot be established"),
            ])),
            # Existing field describes the score-only import, separate from visibility.
            ("frozen_before_outcomes", True),
            ("frozen_before_outcomes_scope", "Scoring table import only. See blinding_verifiable."),
            ("outcomes_withheld_until_freeze", self.blinding_verifiable()),
            ("frozen_at", lock.get("frozen_at")),
            ("outcomes_stored_at", (self._load_input("outcomes.json") or {}).get("stored_at")),
            ("methods", methods),
            ("interpretation", self._compare_interpretation()),
        ])
        mode = self.study_mode()
        if self.outcome_exposed_before_freeze():
            out["study_mode_note"] = ("An outcome was available before the freeze. "
                                      "Treat this comparison as retrospective.")
        elif mode == STUDY_MODE_BLINDED and not self.blinding_verifiable():
            out["study_mode_note"] = "Incomplete exposure history. Blinding cannot be verified."
        elif mode == STUDY_MODE_RETROSPECTIVE:
            out["study_mode_note"] = ("Retrospective review: outcomes already existed when this case was "
                                      "assembled. This is clearly labelled retrospective and makes no "
                                      "blinding claim.")
        elif mode == STUDY_MODE_BLINDED:
            out["study_mode_note"] = ("Helios withheld outcome values in this case until freeze. "
                                      "It cannot verify access outside the application.")
        else:
            out["study_mode_note"] = ("Study mode was NOT declared for this case, so the original blinding "
                                      "cannot be verified. Treat this comparison as retrospective and make no "
                                      "blinding claim.")
        if isinstance(inputs_status, dict) and inputs_status.get("changed"):
            out["frozen_inputs_tampered"] = True
            out["frozen_inputs_warning"] = inputs_status["note"]
        if model_note:
            out["model_note"] = model_note
        return out

    def _compare_interpretation(self):
        mode = self.study_mode()
        lead = {
            STUDY_MODE_RETROSPECTIVE: "Retrospective review within a single case and score-only",
            STUDY_MODE_BLINDED: "Blinded single-case evaluation, score-only",
        }.get(mode, "Single case, score-only (study mode undeclared — treat as retrospective)")
        if self.outcome_exposed_before_freeze() or (
                mode == STUDY_MODE_BLINDED and not self.blinding_verifiable()):
            lead = "Unverified blinding. Treat this comparison as retrospective"
        return (f"{lead}. Measured outcomes are never fed back as a prediction input, and 'responders in "
                "top-3' is not a probability of patient benefit. The frozen ranking is scored as recorded — "
                "unmeasured candidates keep their place and are never dropped to pull a later candidate into "
                "the top-3 — so a top-3 with unmeasured slots and no measured responder is reported as "
                "INDETERMINATE, not as a miss. With a handful of candidates these counts carry no statistical "
                "weight; they show whether each ranking would have prioritised the responders that were later "
                "measured, nothing more.")

    # ---- page/API view ----
    def view(self):
        """The full payload the page renders: metadata, the four-question matrix, the shortlist (if any) and
        the lock state."""
        return OrderedDict([
            ("meta", self.meta),
            ("matrix", self.evidence_matrix()),
            ("shortlist", self.shortlist()),
            ("coverage", self.coverage_report()),
            ("study_mode", self.study_mode()),
            ("blinding_verifiable", self.blinding_verifiable()),
            ("outcome_exposed_before_freeze", self.outcome_exposed_before_freeze()),
            ("outcomes_released", self.outcomes_released()),
            ("recorded_ranking", self.recorded_ranking()),
            ("ranking_frozen", self.ranking_frozen()),
            ("frozen_inputs_status", self.frozen_inputs_status()),
            ("has_outcomes", bool(self._measured_outcomes())),
            ("recorded_vs_measured", self.compare_recorded_vs_measured()),
            ("locked", self.lock_path().exists()),
            ("lock", json.loads(self.lock_path().read_text(encoding="utf-8")) if self.lock_path().exists() else None),
        ])

    # ---- export ----
    def export_record(self):
        """The case record a researcher can keep: metadata, the four-question matrix, the shortlist (if any),
        the lab's frozen ranking, the recorded-vs-measured comparison and the lock (if any). No private raw
        inputs beyond what the matrix already reconstructs."""
        rec = OrderedDict([
            ("format", "qhl-vaccine-case-record/1"),
            ("meta", self.meta),
            ("evidence_matrix", self.evidence_matrix()),
            ("shortlist", self.shortlist()),
            ("study_mode", self.study_mode()),
            ("blinding_verifiable", self.blinding_verifiable()),
            ("outcome_exposed_before_freeze", self.outcome_exposed_before_freeze()),
            ("recorded_ranking", self.recorded_ranking()),
            ("ranking_frozen", self.ranking_frozen()),
            ("frozen_inputs_status", self.frozen_inputs_status()),
            ("recorded_vs_measured", self.compare_recorded_vs_measured()),
            ("locked", self.lock_path().exists()),
            ("lock", json.loads(self.lock_path().read_text(encoding="utf-8")) if self.lock_path().exists() else None),
            ("research_use_only", "Research use only; not a treatment recommendation."),
        ])
        return rec


class VaccineCaseStore:
    def __init__(self, root):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)

    def _case_dir(self, case_id):
        return self.root / _slug(case_id)

    def list(self):
        out = []
        for d in sorted(self.root.glob("*/meta.json")):
            m = json.loads(d.read_text(encoding="utf-8"))
            out.append(OrderedDict([("case_id", m.get("case_id")), ("patient", m.get("patient")),
                                    ("title", m.get("title")), ("tumour_type", m.get("tumour_type")),
                                    ("origin", m.get("origin")), ("synthetic", bool(m.get("synthetic"))),
                                    ("created", m.get("created"))]))
        return out

    def open(self, case_id):
        d = self._case_dir(case_id)
        if not (d / "meta.json").exists():
            raise CaseError(f"no case {case_id!r}")
        return VaccineCase(d)

    def _write_meta(self, meta):
        d = self._case_dir(meta["case_id"])
        d.mkdir(parents=True, exist_ok=True)
        (d / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
        return VaccineCase(d)

    def create(self, title, patient, tumour_type="", specimen="", specimen_type="",
               collection_time="", description="", synthetic=False, source=None,
               specimen_relationships=None, study_mode=None, data_origin=None, origin_basis=None):
        case_id = f"{'SYNTHETIC-' if synthetic else ''}{_slug(patient or title)}"
        if (self._case_dir(case_id) / "meta.json").exists():
            raise CaseError(f"a case for {case_id!r} already exists (one case history per patient)")
        if study_mode is not None and study_mode not in STUDY_MODES:
            raise CaseError(f"study_mode must be one of {STUDY_MODES}, not {study_mode!r}")
        meta = OrderedDict([
            ("format", FORMAT), ("case_id", case_id), ("patient", patient), ("title", title),
            ("description", description), ("tumour_type", tumour_type), ("specimen", specimen),
            ("specimen_type", specimen_type), ("collection_time", collection_time),
            ("origin", "coded"), ("synthetic", bool(synthetic)), ("source", source),
            # Where the records came from, and how that was established. None means the caller never
            # declared it; it is never read as a researcher's own records.
            ("data_origin", data_origin), ("origin_basis", origin_basis),
            ("specimen_relationships", specimen_relationships or []),
            # Study mode is part of the evaluation design: retrospective (no blinding claim) or blinded
            # (outcomes hidden until the freeze). None here means 'not yet declared' (unspecified).
            ("study_mode", study_mode),
            ("exposure_tracking_version", 1),
            ("created", _now()),
        ])
        return self._write_meta(meta)

    def open_published(self, key):
        """Open (or re-open) a real published example case. One case history per published key."""
        info = {v["key"]: v for v in published_examples()}.get(key)
        if info is None:
            raise CaseError(f"no published example {key!r}")
        case_id = f"published-{_slug(key)}"
        if not (self._case_dir(case_id) / "meta.json").exists():
            m = dr.build_published_matrix(key)
            meta = OrderedDict([
                ("format", FORMAT), ("case_id", case_id), ("patient", m.get("patient")),
                ("title", f"Published example: {info['label']}"), ("description", ""),
                ("tumour_type", info["cancer_type"]), ("specimen", m.get("specimen")),
                ("specimen_type", m.get("specimen_type")), ("collection_time", "not stated (retrospective)"),
                ("origin", "published_real"), ("published_key", key), ("synthetic", False),
                ("study_mode", STUDY_MODE_RETROSPECTIVE),
                ("source", m.get("source")), ("created", _now()),
            ])
            self._write_meta(meta)
        return self.open(case_id)

    def open_authentic_sahin(self, patient, source=None, title=None):
        """Open (or re-open) the authentic Sahin et al., 2026 post-vaccination case for one patient. Coded and
        real (not synthetic). One case history per patient; the caller imports candidates/prepost."""
        case_id = f"sahin2026-{_slug(patient)}"
        if not (self._case_dir(case_id) / "meta.json").exists():
            meta = OrderedDict([
                ("format", FORMAT), ("case_id", case_id), ("patient", patient),
                ("title", title or f"Sahin et al., Nature 2026 — patient {patient}"),
                ("description", "Authentic published post-vaccination case imported from the licensed "
                                "Supplementary Data 1 workbook (git-ignored; never committed)."),
                ("tumour_type", "breast cancer (vaccinated)"), ("specimen", f"{patient} PBMC"),
                ("specimen_type", "PBMC"), ("collection_time", "post-vaccination (see source)"),
                ("origin", "coded"), ("synthetic", False), ("source", source),
                ("study_mode", STUDY_MODE_RETROSPECTIVE),
                ("specimen_relationships", []), ("created", _now()),
            ])
            self._write_meta(meta)
        return self.open(case_id)

    def open_synthetic_demo(self):
        """Open (or create) the clearly-synthetic demonstration case that exercises the full path including
        the numerical shortlist comparison, with no licensed data."""
        case_id = "SYNTHETIC-demo-CASE01"
        if not (self._case_dir(case_id) / "meta.json").exists():
            meta = OrderedDict([
                ("format", FORMAT), ("case_id", case_id), ("patient", "CASE01"),
                ("title", "SYNTHETIC demonstration case (invented data)"),
                ("description", "A clearly-synthetic coded case that exercises the whole path, including the "
                                "numerical shortlist comparison, with no licensed data."),
                ("tumour_type", "synthetic melanoma-like"), ("specimen", "SYNTHETIC-tumour"),
                ("specimen_type", "synthetic"), ("collection_time", "synthetic baseline"),
                ("origin", "synthetic_demo"), ("synthetic", True), ("source", None),
                ("study_mode", STUDY_MODE_RETROSPECTIVE), ("created", _now()),
            ])
            case = self._write_meta(meta)
            # write the synthetic evidence inputs (rna / display / tcell / prepost) so the matrix renders
            _write_synthetic_inputs(case)
        return self.open(case_id)


def _now():
    import datetime
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def synthetic_example_inputs():
    """Build the clearly-synthetic case's rna / display / tcell / prepost / candidates inputs from the
    synthetic cohort (coded ids only), so the four-question matrix and the shortlist both render. Returned as
    a dict of {kind: input_object}; used to populate the demo case and to write committed example files."""
    cohort = synthetic_cohort()
    cands = cohort["case"]["candidates"]
    pid, spec = "CASE01", "SYNTHETIC-tumour"
    src = OrderedDict([("citation", "SYNTHETIC demonstration (invented)"), ("doi", None)])
    rna = {"patient": pid, "specimen": spec, "source": src, "records": []}
    disp = {"patient": pid, "specimen": spec, "source": src, "records": []}
    tcell = {"patient": pid, "specimen": spec, "source": src, "records": []}
    prepost = {"patient": pid, "specimen": spec, "source": src, "records": []}
    for c in cands:
        cid, out = c["candidate_id"], c["_outcome"]
        expr_hi = c["pretreatment"]["tumor_expression"] >= 10
        rna["records"].append({"candidate_id": cid, "patient": pid, "specimen": spec,
                               "gene_expressed": bool(expr_hi)})
        # display: strong binders are displayed in the fixture
        disp["records"].append({"candidate_id": cid, "patient": pid, "specimen": spec,
                                "displayed": bool(c["pretreatment"]["predicted_binding_nm"] <= 500)})
        if out["tested"]:
            tcell["records"].append({"candidate_id": cid, "patient": pid, "specimen": spec,
                                     "peptide_ifn_gamma": "positive" if out["recognized"] else "tested_negative",
                                     "t_cell_source": "peripheral_blood"})
            prepost["records"].append({"candidate_id": cid, "patient": pid, "specimen": spec,
                                       "assay": "ex vivo IFN-g ELISPOT (synthetic)", "units": "SFC/1e6 (synthetic)",
                                       "t_cell_source": "peripheral_blood",
                                       "prevax": out["prevax"], "postvax": out["postvax"],
                                       "induced_call": out["induced_call"]})
        else:
            tcell["records"].append({"candidate_id": cid, "patient": pid, "specimen": spec,
                                     "peptide_ifn_gamma": "not_tested"})
    # candidates with pretreatment inputs (so the shortlist renders) -- strip the hidden outcome
    rec = [OrderedDict([(k, v) for k, v in c.items() if k != "_outcome"]) for c in cands]
    candidates = {"patient": pid, "records": rec}
    return OrderedDict([("rna", rna), ("display", disp), ("tcell", tcell),
                        ("prepost", prepost), ("candidates", candidates)])


def _write_synthetic_inputs(case: VaccineCase):
    """Populate the synthetic demo case with the synthetic example inputs."""
    for kind, obj in synthetic_example_inputs().items():
        case.import_json(kind, obj)


# =========================================================================================
#  CLI
# =========================================================================================
def _default_store_root():
    return ROOT / ".data-cache" / "workspace" / "vaccine-cases"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    sub.add_parser("examples")
    tp = sub.add_parser("templates")
    tp.add_argument("--kind", choices=list(TEMPLATE_SPECS.keys()), default=None)
    tp.add_argument("--format", choices=["csv", "json"], default="csv")
    sub.add_parser("fit-demo-model")
    sub.add_parser("build-evidence-index")
    sub.add_parser("write-examples")
    bm = sub.add_parser("benchmark")
    bm.add_argument("--endpoint", choices=["recognized", "induced"], default="recognized")
    d = sub.add_parser("demo")
    d.add_argument("--what", choices=["matrix", "shortlist", "record"], default="record")
    pub = sub.add_parser("published")
    pub.add_argument("key")
    pub.add_argument("--what", choices=["matrix", "shortlist", "record"], default="matrix")
    op = sub.add_parser("open")
    op.add_argument("case_id")
    op.add_argument("--what", choices=["matrix", "shortlist", "record", "view", "compare"], default="shortlist")
    # Full researcher workflow from the command line (same engine the API and UI use).
    cr = sub.add_parser("create")
    cr.add_argument("--patient", required=True)
    cr.add_argument("--title", default=None)
    cr.add_argument("--specimen", default="")
    cr.add_argument("--tumour-type", default="")
    cr.add_argument("--specimen-type", default="")
    cr.add_argument("--synthetic", action="store_true")
    im = sub.add_parser("import")
    im.add_argument("case_id")
    im.add_argument("--kind", required=True,
                    choices=["rna", "display", "tcell", "prepost", "candidates", "features"])
    im.add_argument("--file", required=True)
    rr = sub.add_parser("record-ranking")
    rr.add_argument("case_id")
    rr.add_argument("--file", required=True, help="ranking CSV (rank,candidate_id) or a comma/space id list")
    fr = sub.add_parser("freeze-ranking")
    fr.add_argument("case_id")
    io_ = sub.add_parser("import-outcomes")
    io_.add_argument("case_id")
    io_.add_argument("--file", required=True)
    p.add_argument("--work-dir", default=None)
    args = p.parse_args(argv)
    root = Path(args.work_dir) / "vaccine-cases" if args.work_dir else _default_store_root()
    store = VaccineCaseStore(root)

    if args.command == "examples":
        print(json.dumps(OrderedDict([("published", published_examples()),
                                      ("synthetic_demo", "open_synthetic_demo()")]), indent=1))
        return 0
    if args.command == "templates":
        if args.kind:
            print(template_text(args.kind, args.format), end="")
        else:
            print(json.dumps(templates_doc(), indent=1))
        return 0
    if args.command == "fit-demo-model":
        model = fit_demo_model()
        EXPERIMENT_DIR.mkdir(parents=True, exist_ok=True)
        DEMO_MODEL_PATH.write_text(json.dumps(model, indent=1), encoding="utf-8")
        print(f"wrote {DEMO_MODEL_PATH} ({DEMO_MODEL_PATH.stat().st_size} bytes)")
        return 0
    if args.command == "build-evidence-index":
        EXPERIMENT_DIR.mkdir(parents=True, exist_ok=True)
        idx = build_demo_evidence_index()
        EVIDENCE_INDEX_PATH.write_text(json.dumps(idx, indent=1), encoding="utf-8")
        print(f"wrote {EVIDENCE_INDEX_PATH} ({idx['n_rows']} rows)")
        return 0
    if args.command == "write-examples":
        EXAMPLES_DIR.mkdir(parents=True, exist_ok=True)
        names = {"rna": "rna.json", "display": "display.json", "tcell": "tcell.json",
                 "prepost": "prepost.json", "candidates": "candidates.json"}
        for kind, obj in synthetic_example_inputs().items():
            (EXAMPLES_DIR / names[kind]).write_text(json.dumps(obj, indent=1), encoding="utf-8")
        print(f"wrote {len(names)} example files to {EXAMPLES_DIR}")
        return 0
    if args.command == "benchmark":
        print(json.dumps(synthetic_benchmark(endpoint=args.endpoint), indent=1, default=str))
        return 0
    if args.command == "demo":
        case = store.open_synthetic_demo()
        out = {"matrix": case.evidence_matrix, "shortlist": case.shortlist,
               "record": case.export_record}[args.what]()
        print(json.dumps(out, indent=1, default=str))
        return 0
    if args.command == "published":
        case = store.open_published(args.key)
        out = {"matrix": case.evidence_matrix, "shortlist": case.shortlist,
               "record": case.export_record}[args.what]()
        print(json.dumps(out, indent=1, default=str))
        return 0
    if args.command == "open":
        case = store.open(args.case_id)
        out = {"matrix": case.evidence_matrix, "shortlist": case.shortlist,
               "record": case.export_record, "view": case.view,
               "compare": case.compare_recorded_vs_measured}[args.what]()
        print(json.dumps(out, indent=1, default=str))
        return 0
    if args.command == "create":
        case = store.create(title=args.title or args.patient, patient=args.patient,
                            tumour_type=args.tumour_type, specimen=args.specimen,
                            specimen_type=args.specimen_type, synthetic=args.synthetic)
        print(json.dumps(OrderedDict([("created", True), ("case_id", case.case_id)]), indent=1))
        return 0
    if args.command == "import":
        case = store.open(args.case_id)
        text = Path(args.file).read_text(encoding="utf-8")
        if args.file.lower().endswith(".json"):
            out = case.import_json(args.kind, json.loads(text))
        else:
            out = case.import_csv(args.kind, text)
        print(json.dumps(out, indent=1, default=str))
        return 0
    if args.command == "record-ranking":
        case = store.open(args.case_id)
        text = Path(args.file).read_text(encoding="utf-8")
        header = text.splitlines()[0].lower() if text.strip() else ""
        if args.file.lower().endswith(".csv") or "candidate_id" in header or "rank" in header:
            out = case.import_csv("ranking", text)
        else:
            ids = [t.strip() for t in text.replace("\n", ",").split(",") if t.strip()]
            out = case.record_ranking(ids)
        print(json.dumps(out, indent=1, default=str))
        return 0
    if args.command == "freeze-ranking":
        case = store.open(args.case_id)
        print(json.dumps(case.freeze_ranking(), indent=1, default=str))
        return 0
    if args.command == "import-outcomes":
        case = store.open(args.case_id)
        text = Path(args.file).read_text(encoding="utf-8")
        data = json.loads(text) if args.file.lower().endswith(".json") else csv_to_import("outcomes", text)
        print(json.dumps(case.import_outcomes(data), indent=1, default=str))
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
