#!/usr/bin/env python3
"""Display-vs-recognition evidence matrix for a published tumor case, with per-measurement provenance.

Answers one question for a coded tumor case: for this patient's tumor, which altered genes were
EXPRESSED, which corresponding peptides were actually DISPLAYED on HLA, and did the patient's own
T cells RECOGNIZE (and kill) the tumor? Display and recognition can disagree.

TRUST MODEL (so a researcher can trace every displayed conclusion to the right patient, specimen and assay):
  * Every measurement and every group result is bound to a coded (patient, specimen, source). A shared
    candidate id ALONE never transfers evidence -- a record is placed in a cell only when its patient and
    specimen match the case (or a specimen linked to it by a DOCUMENTED relationship, e.g. a biopsy and the
    cell line derived from it). Each cell shows which specimen and which source supplied it.
  * Records that do not match the case are REJECTED (not merged) and reported for reconciliation. Two
    records that map to the same (candidate, column) but disagree are a CONFLICT (not silently merged);
    both are reported. A killing group from another patient/specimen is a FOREIGN GROUP and is rejected;
    a group member that is not a candidate of this case is a foreign member and is dropped from the group.
  * Each upload carries its own case id and source; nothing is inherited from another case.

SCIENTIFIC INTERPRETATION:
  * A missing or null measurement stays UNKNOWN. An explicit negative (false) is a TESTED NEGATIVE and is
    kept distinguishable from a missing value. Fields are strictly typed: a boolean must be a JSON boolean
    (the string "false" or the number 1 is REJECTED and reported, never coerced); a reading must be a number;
    a result word must come from the documented vocabulary.
  * A numeric fluorescence reading cannot establish activation, with or without a comparator. The reading
    and any reference value are shown, but 'recognition' is DETECTED only when the record carries an explicit
    call AND its documentation (a stated basis or a figure/source). Otherwise the cell is
    MEASURED-BUT-NOT-INTERPRETED. A documented positive call whose reading does not exceed its own reference
    is flagged as a CONFLICT for reconciliation.
  * Killing measured for a mixed T-cell group is shown once at group level; an individual candidate's share
    is reported as NOT MEASURED unless the study measured it. A candidate's abundance is never a killing share.
  * RNA: whole-gene expression is reported as such. Detecting an ALTERED transcript (the mutant allele is
    present in the transcript) is distinguished from QUANTIFYING altered-copy abundance.
  * An upload is shown with exactly the source and assay descriptions it declares. Nothing (citation, DOI,
    assay wording, verification status) is inherited from a bundled published case, even when ids match.

RETROSPECTIVE RECONSTRUCTION of published measurements. The bundled case is 12T from Kalaora et al. 2018,
Cancer Discovery 8(11):1366-1375, doi:10.1158/2159-8290.CD-17-1418 (PMID 30209080, PMC6453138), with the
altered-transcript RNA evidence for MED15 and TPD52L2 from the earlier 12T study, Kalaora et al. 2016,
Oncotarget 7(5):5110-5117, doi:10.18632/oncotarget.6960 (PMID 26819371, PMC4868674). 12T is a published
cell-line code; gene names, amino-acid changes and assay results are the papers' own public values. Not a
treatment recommendation. Kept separate from patient-level prediction accuracy.

CLI:
  python src/helios_display_recognition.py show
  python -I src/helios_display_recognition.py import --rna R [--display D] [--tcell T] [--patient P] [--specimen S]
  python -I src/helios_display_recognition.py import --bundle B.json
  python src/helios_display_recognition.py verify
  python src/helios_display_recognition.py ablate
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "display-recognition-1"
EXAMPLES = EXP / "examples"
RNA_PATH = EXAMPLES / "rna.json"
DISPLAY_PATH = EXAMPLES / "display.json"
TCELL_PATH = EXAMPLES / "tcell.json"
REFERENCE_PATH = EXP / "reference-table.json"

PUBLISHED_DIR = EXP / "published"

FORMAT = "qhl-display-recognition-matrix/3"
CASE_ID = "12T"
ORIGIN_BUNDLED = "bundled_published_case"
ORIGIN_UPLOAD = "upload"
ORIGIN_LOCAL = "local_import"
SOURCE = OrderedDict([
    ("citation", "Kalaora et al. 2018, Cancer Discovery 8(11):1366-1375"),
    ("doi", "10.1158/2159-8290.CD-17-1418"),
    ("doi_url", "https://doi.org/10.1158/2159-8290.CD-17-1418"),
    ("pmid", "30209080"),
    ("pmcid", "PMC6453138"),
])

COLUMNS = ["rna", "hla_display", "peptide_tcell", "autologous_recognition", "killing"]
COLUMN_LABELS = OrderedDict([
    ("rna", "RNA evidence"),
    ("hla_display", "Measured HLA display"),
    ("peptide_tcell", "Peptide-specific T-cell response"),
    ("autologous_recognition", "Recognition of own tumor"),
    ("killing", "Tumor-cell killing"),
])
# Columns that come from the T-cell input record (peptide + recognition share one record).
_TCELL_COLUMNS = ["peptide_tcell", "autologous_recognition"]
# The states a cell can take.
STATES = ("detected", "tested_not_detected", "unknown", "predicted", "group",
          "measured_uninterpreted", "conflict")


class ImportRefused(ValueError):
    """Raised when an upload cannot be assembled (e.g. no case id / patient to bind to)."""


# ------------------------------------------------------------------- loading
def _load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def load_inputs(rna=None, display=None, tcell=None):
    """Load any subset of the three inputs from paths. Missing inputs are allowed (partial report)."""
    out = OrderedDict()
    if rna is not None:
        out["rna"] = _load(rna)
    if display is not None:
        out["hla_display"] = _load(display)
    if tcell is not None:
        out["tcell"] = _load(tcell)
    return out


def bundled_inputs():
    return load_inputs(RNA_PATH, DISPLAY_PATH, TCELL_PATH)


def inputs_from_bundle(bundle):
    """A single uploaded object may carry its inputs inline under rna / display|hla_display / tcell."""
    out = OrderedDict()
    if bundle.get("rna"):
        out["rna"] = bundle["rna"]
    disp = bundle.get("display") or bundle.get("hla_display")
    if disp:
        out["hla_display"] = disp
    if bundle.get("tcell"):
        out["tcell"] = bundle["tcell"]
    return out


# ---------------------------------------------------------- case header / specimens
def _derive_header(inputs, bundle=None, expected_patient=None, expected_specimen=None):
    """Build the case header (case_id, patient, primary specimen, relationships, source) for this upload.
    Each upload carries its own identity; nothing is inherited from another case."""
    bundle = bundle or {}
    anchor = inputs.get("rna") or inputs.get("hla_display") or inputs.get("tcell") or {}

    def pick(key, default=None):
        if bundle.get(key) not in (None, ""):
            return bundle[key]
        return anchor.get(key, default)

    patient = expected_patient if expected_patient is not None else pick("patient")
    specimen = expected_specimen if expected_specimen is not None else pick("specimen")
    case_id = pick("case_id") or specimen or patient
    header = OrderedDict([
        ("case_id", str(case_id) if case_id is not None else None),
        ("patient", str(patient) if patient is not None else None),
        ("specimen", specimen),
        ("specimen_type", pick("specimen_type")),
        ("specimen_relationships", bundle.get("specimen_relationships")
         or anchor.get("specimen_relationships") or []),
        ("source", bundle.get("source") or anchor.get("source")),
    ])
    return header


def accepted_specimens(header):
    """Map every specimen the case accepts -> how it is accepted. The primary specimen plus any specimen
    linked to it by a DOCUMENTED relationship (e.g. a biopsy and its derived cell line)."""
    primary = header.get("specimen")
    acc = OrderedDict()
    if primary is not None:
        acc[primary] = OrderedDict([("relationship", "primary"), ("note", None), ("linked_to", None),
                                    ("source", None)])
    for rel in header.get("specimen_relationships") or []:
        a, b = rel.get("from"), rel.get("to")
        if primary in (a, b):
            other = b if a == primary else a
            if other is None or other == primary:
                continue
            acc[other] = OrderedDict([
                ("relationship", rel.get("relationship") or "documented_relationship"),
                ("note", rel.get("note")), ("linked_to", primary),
                ("source", rel.get("source"))])
    return acc


# ------------------------------------------------------------- vocabulary / typing
PEPTIDE_POS = ("positive", "positive_mutant_only", "reactive")
PEPTIDE_NEG = ("tested_negative", "negative", "not_detected")
PEPTIDE_NOT_TESTED = ("not_tested",)
# Where the T cells in an assay came from. A result obtained with blood-derived T cells and a result obtained
# with tumour-derived T cells are two observations, not one: they are kept apart, each with its own source.
T_CELL_SOURCES = ("peripheral_blood", "tumor_infiltrating", "lymph_node", "engineered_or_expanded",
                  "healthy_donor", "not_stated")
NON_AUTOLOGOUS_SOURCES = ("healthy_donor",)
T_CELL_SOURCE_LABELS = OrderedDict([
    ("peripheral_blood", "blood-derived T cells"),
    ("tumor_infiltrating", "tumour-derived T cells (tumour-infiltrating lymphocytes)"),
    ("lymph_node", "lymph-node-derived T cells"),
    ("engineered_or_expanded", "engineered T cells"),
    ("healthy_donor", "T cells from a healthy donor (not the patient's own)"),
    ("not_stated", "T cells whose origin the record does not state"),
])
CALL_POS = ("activated", "recognized", "positive")
CALL_NEG = ("not_activated", "negative", "no_recognition")
_BOOL_FIELDS = {"rna": ("gene_expressed", "altered_transcript_detected", "altered_copy_quantified"),
                "hla_display": ("displayed",), "tcell": ()}


def _is_bool_or_none(v):
    return v is None or isinstance(v, bool)


def _is_num_or_none(v):
    return v is None or (isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v))


def _show(v):
    """A short, JSON-style rendering of a rejected value (so "false" and false are told apart)."""
    try:
        return json.dumps(v)[:80]
    except (TypeError, ValueError):
        return repr(v)[:80]


def validate_record(kind, rec):
    """Strict field typing for one uploaded record. Returns a list of problems; an empty list means the
    record may be used. Nothing is coerced: the string "false" is truthy in Python and must never become a
    positive result, so a boolean must be a JSON boolean, a reading must be a number, and a result word must
    come from the documented vocabulary."""
    problems = []

    def bad(field, value, expected, reason="invalid_field_type"):
        problems.append(OrderedDict([("field", field), ("value", _show(value)), ("expected", expected),
                                     ("reason", reason)]))

    if not isinstance(rec, dict):
        bad("record", rec, "a JSON object")
        return problems
    cid = rec.get("candidate_id")
    if not isinstance(cid, str) or not cid.strip():
        bad("candidate_id", cid, "a non-empty string")
    for f in _BOOL_FIELDS.get(kind, ()):
        if not _is_bool_or_none(rec.get(f)):
            bad(f, rec.get(f), "true, false or null (a JSON boolean, not a string or number)")
    if kind == "tcell":
        pv = rec.get("peptide_ifn_gamma")
        if pv is not None and pv not in PEPTIDE_POS + PEPTIDE_NEG + PEPTIDE_NOT_TESTED:
            bad("peptide_ifn_gamma", pv, "one of " + ", ".join(PEPTIDE_POS + PEPTIDE_NEG + PEPTIDE_NOT_TESTED)
                + ", or null", "invalid_field_value")
        if not _is_num_or_none(rec.get("tetramer_pct")):
            bad("tetramer_pct", rec.get("tetramer_pct"), "a number or null")
        ts = rec.get("t_cell_source")
        if ts is not None and ts not in T_CELL_SOURCES:
            bad("t_cell_source", ts, "one of " + ", ".join(T_CELL_SOURCES) + ", or null", "invalid_field_value")
        ar = rec.get("autologous_recognition")
        if ar is not None and not isinstance(ar, dict):
            bad("autologous_recognition", ar, "a JSON object or null")
        elif isinstance(ar, dict):
            for f in ("mfi", "reference_mfi"):
                if not _is_num_or_none(ar.get(f)):
                    bad("autologous_recognition." + f, ar.get(f), "a number or null (not a string)")
            call = ar.get("call")
            if call is not None and call not in CALL_POS + CALL_NEG:
                bad("autologous_recognition.call", call, "one of " + ", ".join(CALL_POS + CALL_NEG) + ", or null",
                    "invalid_field_value")
            if not _is_bool_or_none(ar.get("higher_is_positive")):
                bad("autologous_recognition.higher_is_positive", ar.get("higher_is_positive"),
                    "true, false or null")
            ats = ar.get("t_cell_source")
            if ats is not None and ats not in T_CELL_SOURCES:
                bad("autologous_recognition.t_cell_source", ats, "one of " + ", ".join(T_CELL_SOURCES) + ", or null",
                    "invalid_field_value")
    return problems


# ------------------------------------------------------------- per-record evaluation
def peptide_response_state(value):
    """Map a reported peptide T-cell result to a state. A NEGATIVE peptide test is NEVER reactive; a missing
    or 'not_tested' value is unknown."""
    if value in PEPTIDE_POS:
        return "detected"
    if value in PEPTIDE_NEG:
        return "tested_not_detected"
    return "unknown"


def recognition_eval(ar):
    """Evaluate an autologous-recognition record. Returns (state, fields).

    A fluorescence reading is never interpreted by Helios, with or without a comparator: zero, equal to,
    below or above the reference are all MEASURED-BUT-NOT-INTERPRETED unless the record carries an explicit
    call (activated / not_activated ...) together with its documentation (a stated basis, a figure or an
    interpretation source). A documented positive call whose reading does not exceed its own reference
    contradicts itself and is returned as a CONFLICT."""
    if not isinstance(ar, dict) or not ar:
        return "unknown", OrderedDict()
    mfi, ref_mfi, call = ar.get("mfi"), ar.get("reference_mfi"), ar.get("call")
    documented = any(isinstance(ar.get(k), str) and ar.get(k).strip()
                     for k in ("basis", "source_figure", "interpretation_source"))
    fields = OrderedDict([("mfi", mfi), ("reference", ar.get("reference")), ("reference_mfi", ref_mfi),
                          ("call", call), ("basis", ar.get("basis")), ("assay", ar.get("assay")),
                          ("source_figure", ar.get("source_figure")),
                          ("interpretation_documented", bool(call) and documented), ("problem", None)])
    if call is None:
        return ("unknown" if mfi is None else "measured_uninterpreted"), fields
    if not documented:
        fields["problem"] = ("a call was supplied without a documented basis or source; an undocumented call "
                             "is not accepted as an assay interpretation")
        return ("unknown" if mfi is None else "measured_uninterpreted"), fields
    if call in CALL_POS:
        higher = ar.get("higher_is_positive")
        if (higher is not False and mfi is not None and ref_mfi is not None and mfi <= ref_mfi):
            fields["problem"] = (f"the documented call '{call}' contradicts the supplied values: reading {mfi} "
                                 f"does not exceed the reference {ref_mfi}")
            return "conflict", fields
        return "detected", fields
    if call in CALL_NEG:
        return "tested_not_detected", fields
    return ("unknown" if mfi is None else "measured_uninterpreted"), fields


def _informative(column, rec):
    """Does this record carry a value for this column? A record whose value is missing or null adds no
    evidence: it neither creates a conflict nor turns a cell into a negative."""
    if column == "rna":
        return rec.get("gene_expressed") is not None
    if column == "hla_display":
        return rec.get("displayed") is not None or rec.get("predicted_binding") not in (None, "")
    if column == "peptide_tcell":
        return peptide_response_state(rec.get("peptide_ifn_gamma")) != "unknown"
    if column == "autologous_recognition":
        return recognition_eval(rec.get("autologous_recognition"))[0] != "unknown"
    return False


def _sig(column, rec):
    """A material-value signature used to detect conflicting duplicate records for one (candidate, column).
    Values are compared as reported (true / false / null are three different things)."""
    if column == "rna":
        return ("rna", rec.get("gene_expressed"), rec.get("altered_transcript_detected"))
    if column == "hla_display":
        return ("disp", rec.get("displayed"), rec.get("hla_class") or None,
                rec.get("predicted_binding") or None)
    if column == "peptide_tcell":
        return ("pep", peptide_response_state(rec.get("peptide_ifn_gamma")))
    if column == "autologous_recognition":
        state, f = recognition_eval(rec.get("autologous_recognition"))
        return ("rec", state, f.get("call"), f.get("mfi"), f.get("reference_mfi"))
    return ("?",)


# ----------------------------------------------------------------- assembly
def assemble_case(inputs, expected_patient=None, expected_specimen=None, bundle=None):
    """Join the separable inputs into a case, binding every record to (patient, specimen, source).

    Returns a case object with, per candidate and column, the list of ACCEPTED (record, provenance) pairs,
    plus rejected[] (records that were badly typed or did not match the case) and the killing groups (with
    foreign groups / members removed and reported). Matching is by (patient, specimen) -- a shared candidate
    id alone never transfers evidence across patients or specimens; an undeclared specimen is rejected, not
    merged. The case source is exactly what the upload declares; when it declares none, the source is None."""
    header = _derive_header(inputs, bundle=bundle, expected_patient=expected_patient,
                            expected_specimen=expected_specimen)
    if not header.get("patient"):
        raise ImportRefused("No coded patient to bind measurements to. Every upload must declare 'patient'.")
    if not header.get("case_id"):
        raise ImportRefused("No case id. Every upload must declare its own 'case_id'.")

    acc_spec = accepted_specimens(header)
    present = [k for k in ("rna", "hla_display", "tcell") if k in inputs]
    candidates = OrderedDict()
    rejected = []

    def _rec_patient_specimen(block, rec):
        return (str(rec.get("patient", block.get("patient", header["patient"]))),
                rec.get("specimen", block.get("specimen", header.get("specimen"))))

    def _accept(block, rec, columns, kind):
        problems = validate_record(kind, rec)
        if problems:
            cid = rec.get("candidate_id") if isinstance(rec, dict) else None
            for pr in problems:
                rejected.append(OrderedDict([
                    ("candidate_id", cid if isinstance(cid, str) else None), ("input", kind),
                    ("reason", pr["reason"]), ("field", pr["field"]), ("value", pr["value"]),
                    ("expected", pr["expected"]),
                    ("note", "badly typed or unrecognised value; the record is rejected, nothing is coerced")]))
            return
        rp, rs = _rec_patient_specimen(block, rec)
        cid = rec.get("candidate_id")
        if rp != header["patient"]:
            rejected.append(OrderedDict([("candidate_id", cid), ("input", kind), ("reason", "patient_mismatch"),
                                         ("record_patient", rp), ("case_patient", header["patient"]),
                                         ("specimen", rs)]))
            return
        if rs not in acc_spec:
            rejected.append(OrderedDict([("candidate_id", cid), ("input", kind),
                                         ("reason", "specimen_not_in_case"),
                                         ("record_specimen", rs), ("case_specimen", header.get("specimen")),
                                         ("note", "specimen is not the case specimen and no documented "
                                                  "relationship links it; shared candidate id does not "
                                                  "transfer evidence")]))
            return
        prov = OrderedDict([("specimen", rs), ("relationship", acc_spec[rs]["relationship"]),
                            ("specimen_note", acc_spec[rs].get("note")),
                            ("source", _source_label(block)),
                            ("peptide_assay", block.get("peptide_assay"))])
        slot = candidates.setdefault(cid, OrderedDict((c, []) for c in COLUMNS))
        for col in columns:
            slot[col].append((rec, prov))

    rna = inputs.get("rna")
    if rna:
        for rec in rna.get("records", []):
            _accept(rna, rec, ["rna"], "rna")
    disp = inputs.get("hla_display")
    if disp:
        for rec in disp.get("records", []):
            _accept(disp, rec, ["hla_display"], "hla_display")
    tc = inputs.get("tcell")
    killing_groups, foreign_groups = [], []
    if tc:
        for rec in tc.get("records", []):
            _accept(tc, rec, _TCELL_COLUMNS, "tcell")
        killing_groups, foreign_groups = _bind_killing_groups(tc, header, acc_spec, candidates)

    return OrderedDict([
        ("format", "qhl-display-recognition-case/3"),
        ("case_id", header["case_id"]),
        ("source", header.get("source") or None),      # NEVER a default publication
        ("patient", header["patient"]),
        ("specimen", header.get("specimen")),
        ("specimen_type", header.get("specimen_type")),
        ("accepted_specimens", acc_spec),
        ("inputs_present", present),
        ("candidates", candidates),
        ("killing_groups", killing_groups),
        ("foreign_groups", foreign_groups),
        ("rejected_records", rejected),
    ])


def _source_label(block):
    """Citation of the source an input block DECLARES (all None when it declares none)."""
    src = block.get("source") or {}
    # an rna input keeps its sources under 'sources'; fall back to the first one
    if not src and block.get("sources"):
        src = next(iter(block["sources"].values()))
    return OrderedDict([("citation", src.get("citation")), ("doi", src.get("doi")),
                        ("doi_url", src.get("doi_url")), ("location", src.get("location")),
                        ("method", src.get("method"))])


def _bind_killing_groups(tc, header, acc_spec, candidates):
    """Bind each killing group to (patient, specimen); drop foreign groups and foreign members, report both."""
    kept, foreign = [], []
    for g in tc.get("killing_groups", []):
        gid = g.get("group_id") if isinstance(g, dict) else None
        if (not isinstance(g, dict) or not _is_bool_or_none(g.get("individual_share_measured"))
                or not isinstance(g.get("members", []), list)
                or not all(isinstance(m, str) for m in g.get("members", []))):
            foreign.append(OrderedDict([("group_id", gid), ("reason", "invalid_field_type"),
                                        ("note", "members must be a list of candidate ids and "
                                                 "individual_share_measured a JSON boolean or null")]))
            continue
        gp = str(g.get("patient", tc.get("patient", header["patient"])))
        gs = g.get("specimen", tc.get("specimen", header.get("specimen")))
        if gp != header["patient"] or gs not in acc_spec:
            foreign.append(OrderedDict([("group_id", gid), ("reason", "foreign_group"),
                                        ("group_patient", gp), ("group_specimen", gs),
                                        ("case_patient", header["patient"]),
                                        ("case_specimen", header.get("specimen"))]))
            continue
        members = [m for m in g.get("members", []) if m in candidates]
        foreign_members = [m for m in g.get("members", []) if m not in candidates]
        g2 = OrderedDict(g)
        g2["members"] = members
        g2["specimen"] = gs
        g2["source"] = _source_label(tc)
        if foreign_members:
            g2["foreign_members"] = foreign_members
            foreign.append(OrderedDict([("group_id", gid), ("reason", "foreign_members"),
                                        ("foreign_members", foreign_members)]))
        if members:
            kept.append(g2)
        else:
            foreign.append(OrderedDict([("group_id", gid), ("reason", "no_matching_members"),
                                        ("members", g.get("members", []))]))
    return kept, foreign


# ---------------------------------------------------------------- cell builders
NOT_DECLARED = "method not declared in the upload"


def _cell(state, result, what_tested, sources, provenance=None, note=None, measurements=None,
          source_refs=None):
    assert state in STATES, state
    src_list = [s for s in (sources or []) if s]
    return OrderedDict([
        ("state", state), ("result", result), ("what_tested", what_tested),
        ("note", note),
        ("sources", src_list), ("source", "; ".join(src_list) if src_list else None),
        ("source_refs", [r for r in (source_refs or []) if r and (r.get("doi") or r.get("citation")
                                                                  or r.get("location"))]),
        ("measurements", measurements or OrderedDict()),
        ("specimens", provenance or []),
        ("specimen", provenance[0]["specimen"] if provenance else None),
    ])


def _ref(src, location=None):
    """A machine-comparable source reference {citation, doi, location} from a declared source."""
    src = src or {}
    return OrderedDict([("citation", src.get("citation")), ("doi", src.get("doi")),
                        ("location", location if location is not None else src.get("location"))])


def _prov_specimens(pairs):
    out, seen = [], set()
    for _rec, prov in pairs:
        key = (prov.get("specimen"), prov.get("relationship"))
        if key in seen:
            continue
        seen.add(key)
        out.append(prov)
    return out


def _conflict_cell(column, pairs):
    provenance = _prov_specimens(pairs)
    variants = []
    for rec, prov in pairs:
        variants.append(f"{_describe_value(column, rec)} [{prov.get('specimen')}]")
    return _cell("conflict",
                 "CONFLICTING records for this candidate and column — reconcile before use: "
                 + " vs ".join(dict.fromkeys(variants)),
                 "multiple disagreeing records", [], provenance)


def _tri_word(v, yes, no, missing):
    return yes if v is True else no if v is False else missing


def _describe_value(column, rec):
    if column == "rna":
        return _tri_word(rec.get("gene_expressed"), "expressed", "not expressed", "not reported")
    if column == "hla_display":
        return _tri_word(rec.get("displayed"), "displayed", "not displayed", "not reported")
    if column == "peptide_tcell":
        return {"detected": "reactive", "tested_not_detected": "not reactive",
                "unknown": "unknown"}[peptide_response_state(rec.get("peptide_ifn_gamma"))]
    if column == "autologous_recognition":
        state, f = recognition_eval(rec.get("autologous_recognition"))
        return f"{state} (reading {f.get('mfi')}, reference {f.get('reference_mfi')}, call {f.get('call')})"
    return "?"


def _rna_cell(pairs):
    if not pairs:
        return _cell("unknown", "no RNA measurement provided for this candidate/specimen",
                     "RNA measurement", [])
    rec, _prov = pairs[0]
    provenance = _prov_specimens(pairs)
    ge, at, aq = (rec.get("gene_expressed"), rec.get("altered_transcript_detected"),
                  rec.get("altered_copy_quantified"))
    srcs = rec.get("_sources") or {}
    wg = srcs.get(rec.get("gene_expression_source")) or (_prov.get("source") if not srcs else None)
    ats = srcs.get(rec.get("altered_transcript_source"))
    meas = OrderedDict([("gene_expressed", ge), ("altered_transcript_detected", at),
                        ("altered_copy_quantified", aq)])
    methods = [m for m in ((wg or {}).get("method"), (ats or {}).get("method") if at is not None else None) if m]
    what = "; ".join(methods) if methods else f"RNA measurement ({NOT_DECLARED})"
    if ge is None:
        return _cell("unknown", "an RNA record is present but the gene-expression result was not reported "
                                "(missing or null) — left unknown, not read as a negative",
                     what, [], provenance, note=rec.get("detail"), measurements=meas)
    refs = [_ref(wg)] if wg else []
    sources = [_fmt_src("Whole-gene expression", wg)]
    if ge is False:
        return _cell("tested_not_detected", "gene expression tested: not detected", what, sources,
                     provenance, note=rec.get("detail"), measurements=meas, source_refs=refs)
    if at is True:
        alt = "altered (mutant) transcript detected"
        sources.append(_fmt_src("Altered transcript detected (mutant allele present in transcript)", ats))
        if ats:
            refs.append(_ref(ats))
    elif at is False:
        alt = "altered transcript tested: not detected"
        sources.append(_fmt_src("Altered transcript tested", ats))
        if ats:
            refs.append(_ref(ats))
    else:
        alt = "altered transcript not tested or not reported"
    copy_txt = ("altered-copy abundance quantified" if aq is True else "altered-copy abundance not quantified")
    return _cell("detected", f"gene expressed (whole-gene); {alt}; {copy_txt}", what, sources, provenance,
                 note=rec.get("detail"), measurements=meas, source_refs=refs)


def _fmt_src(lead, src):
    if not src or not (src.get("citation") or src.get("location")):
        return None
    loc = src.get("location")
    cite = src.get("citation") or "source not cited"
    return f"{lead}: {cite}" + (f" [{loc}]" if loc else "")


def _display_cell(pairs):
    if not pairs:
        return _cell("unknown", "no HLA-display result provided for this candidate/specimen",
                     "HLA display measurement", [])
    rec, prov0 = pairs[0]
    provenance = _prov_specimens(pairs)
    src = [_prov_src_line(provenance)]
    refs = [_ref(prov0.get("source"))]
    note = rec.get("detail")
    shown, pred = rec.get("displayed"), rec.get("predicted_binding")
    meas = OrderedDict([("displayed", shown), ("hla_class", rec.get("hla_class")),
                        ("predicted_binding", pred if pred not in ("",) else None)])
    what = rec.get("assay") or (prov0.get("source") or {}).get("method") \
        or f"HLA display measurement ({NOT_DECLARED})"
    if shown is True:
        return _cell("detected", f"displayed on {rec.get('hla_class') or 'HLA (class not declared)'}",
                     what, src, provenance, note=note, measurements=meas, source_refs=refs)
    if shown is False:
        extra = f"; binding was predicted ({pred}), which is not a measured display" if pred else ""
        return _cell("tested_not_detected", "HLA display tested: peptide not found on HLA" + extra,
                     what, src, provenance, note=note, measurements=meas, source_refs=refs)
    if pred:
        return _cell("predicted", f"predicted binder ({pred}); display on HLA was not measured",
                     rec.get("prediction_method") or f"binding prediction ({NOT_DECLARED}); not a measured display",
                     src, provenance, note=note, measurements=meas, source_refs=refs)
    return _cell("unknown", "an HLA-display record is present but no result was reported (missing or null) — "
                            "left unknown, not read as a negative",
                 what, [], provenance, note=note, measurements=meas)


def _prov_src_line(provenance):
    if not provenance:
        return None
    s = provenance[0].get("source") or {}
    line = (s.get("citation") or "") + (f" [{s['location']}]" if s.get("location") else "")
    return line or None


def _t_cell_source(rec):
    return rec.get("t_cell_source") or "not_stated"


def separable_by_t_cell_source(pairs):
    """True when records that disagree were obtained with T cells from different, stated sources and every
    source agrees with itself. Then the disagreement is two observations, not a conflict. Records whose T-cell
    source is not stated can never be separated: a disagreement among them stays a conflict."""
    by = OrderedDict()
    for rec, _prov in pairs:
        by.setdefault(_t_cell_source(rec), set()).add(peptide_response_state(rec.get("peptide_ifn_gamma")))
    return len(by) > 1 and "not_stated" not in by and all(len(v) == 1 for v in by.values())


def _peptide_observations(pairs):
    """One observation per T-cell source, each with its own result, figure, specimen and source reference."""
    out = OrderedDict()
    for rec, prov in pairs:
        st = peptide_response_state(rec.get("peptide_ifn_gamma"))
        if st == "unknown":
            continue
        key = _t_cell_source(rec)
        o = out.setdefault(key, OrderedDict([
            ("t_cell_source", key), ("t_cell_source_label", T_CELL_SOURCE_LABELS[key]),
            ("autologous", key not in NON_AUTOLOGOUS_SOURCES), ("state", st), ("values", []), ("figures", []),
            ("specimens", []), ("source_refs", []), ("details", [])]))
        if st != o["state"]:
            o["state"] = "conflict"
        for field, value in (("values", rec.get("peptide_ifn_gamma")), ("figures", rec.get("peptide_figure")),
                             ("specimens", prov.get("specimen")), ("details", rec.get("detail"))):
            if value and value not in o[field]:
                o[field].append(value)
        ref = _ref(prov.get("source"), rec.get("peptide_figure"))
        if (ref.get("doi") or ref.get("citation") or ref.get("location")) and ref not in o["source_refs"]:
            o["source_refs"].append(ref)
    return list(out.values())


_OBS_WORDS = {"detected": "detected", "tested_not_detected": "tested, not detected", "conflict": "conflicting records"}


def _peptide_cell(pairs):
    if isinstance(pairs, dict):  # tolerate a bare record (used by tests)
        pairs = [(pairs, OrderedDict([("specimen", None)]))]
    if not pairs:
        return _cell("unknown", "peptide T-cell assay not provided", "peptide T-cell assay", [])
    rec, prov0 = pairs[0]
    provenance = _prov_specimens(pairs)
    value = rec.get("peptide_ifn_gamma")
    tet = rec.get("tetramer_pct")
    meas = OrderedDict([("peptide_ifn_gamma", value), ("tetramer_pct", tet)])
    # Where the T cells came from is part of the measurement: a result from this specimen's own
    # lymphocytes says something different from one from blood. It is carried only when every record
    # behind this cell states the same source; records that disagree leave it unstated.
    stated = {r.get("t_cell_source") for r, _ in pairs if r.get("t_cell_source")}
    meas["t_cell_source"] = stated.pop() if len(stated) == 1 else None
    what = rec.get("peptide_assay") or prov0.get("peptide_assay") or f"peptide T-cell assay ({NOT_DECLARED})"
    obs = _peptide_observations(pairs)
    states = {o["state"] for o in obs}
    if len(obs) > 1 and len(states) > 1:
        # Different T-cell sources gave different results: report each, never merge them into one call.
        own = [o for o in obs if o["autologous"]]
        if any(o["state"] == "detected" for o in own):
            st = "detected"
        elif any(o["state"] == "tested_not_detected" for o in own):
            st = "tested_not_detected"
        else:
            st = "unknown"
        parts = [f"{_OBS_WORDS[o['state']]} with {o['t_cell_source_label']}"
                 + (f" ({'; '.join(o['figures'])})" if o["figures"] else "") for o in obs]
        lead = {"detected": "peptide-specific T-cell response ",
                "tested_not_detected": "no peptide-specific response with the patient's own T cells: ",
                "unknown": "not tested with the patient's own T cells: "}[st]
        cell = _cell(st, lead + "; ".join(parts) + ". The result depends on where the T cells came from.",
                     what, [f for o in obs for f in o["figures"]], provenance,
                     note=" ".join(d for o in obs for d in o["details"]) or None, measurements=meas,
                     source_refs=[r for o in obs for r in o["source_refs"]])
        cell["by_t_cell_source"] = obs
        cell["differs_by_t_cell_source"] = True
        return cell
    st = peptide_response_state(value)
    if st == "unknown":
        why = ("reported as not tested" if value in PEPTIDE_NOT_TESTED else
               "no peptide T-cell result reported (missing or null)")
        return _cell("unknown", f"peptide T-cell response unknown — {why}", what, [], provenance,
                     note=rec.get("detail"), measurements=meas)
    fig = rec.get("peptide_figure")
    refs = [_ref(prov0.get("source"), fig)]
    only_donor = bool(obs) and not any(o["autologous"] for o in obs)
    if only_donor:
        # A response seen only with another person's T cells says nothing about this patient's own T cells.
        cell = _cell("unknown", f"not tested with the patient's own T cells; {_OBS_WORDS[obs[0]['state']]} with "
                                f"{obs[0]['t_cell_source_label']}", what, [fig], provenance, note=rec.get("detail"),
                     measurements=meas, source_refs=refs)
    elif st == "detected":
        scope = " (mutant peptide only)" if value == "positive_mutant_only" else ""
        extra = f"; {tet}% multimer/tetramer-positive (abundance)" if tet is not None else ""
        result = f"peptide-specific T-cell response detected{scope}{extra}"
        cell = _cell(st, result, what, [fig], provenance, note=rec.get("detail"), measurements=meas,
                     source_refs=refs)
    else:
        result = "tested; no detectable peptide-specific response (not reactive)"
        cell = _cell(st, result, what, [fig], provenance, note=rec.get("detail"), measurements=meas,
                     source_refs=refs)
    cell["by_t_cell_source"] = obs
    cell["differs_by_t_cell_source"] = False
    return cell


def _recognition_cell(pairs):
    if isinstance(pairs, dict):
        pairs = [(pairs, OrderedDict([("specimen", None)]))]
    if not pairs:
        return _cell("unknown", "autologous-recognition assay not provided",
                     "autologous-tumor recognition assay", [])
    rec, prov0 = pairs[0]
    provenance = _prov_specimens(pairs)
    state, f = recognition_eval(rec.get("autologous_recognition"))
    what = f.get("assay") or f"autologous-tumor recognition assay ({NOT_DECLARED})"
    meas = OrderedDict((k, f.get(k)) for k in ("mfi", "reference", "reference_mfi", "call"))
    refs = [_ref(prov0.get("source"), f.get("source_figure"))]
    reading = f"reading {f.get('mfi')}" if f.get("mfi") is not None else "no reading supplied"
    if f.get("reference_mfi") is not None:
        reading += f" vs {f.get('reference') or 'reference'} {f['reference_mfi']}"
    if state == "detected":
        return _cell("detected", f"recognition of the patient's own tumor — documented call: {f.get('call')} "
                                 f"({reading})", what, [f.get("source_figure")], provenance,
                     note=f.get("basis"), measurements=meas, source_refs=refs)
    if state == "tested_not_detected":
        return _cell("tested_not_detected", f"documented non-recognition — call: {f.get('call')} ({reading})",
                     what, [f.get("source_figure")], provenance, note=f.get("basis"), measurements=meas,
                     source_refs=refs)
    if state == "measured_uninterpreted":
        return _cell("measured_uninterpreted",
                     f"{reading} — measured, but with no documented assay interpretation. Helios does not "
                     f"infer activation from the numbers; recognition is NOT established",
                     what, [f.get("source_figure")], provenance, note=f.get("problem"), measurements=meas,
                     source_refs=refs)
    if state == "conflict":
        return _cell("conflict", f"{f.get('problem')} — reconcile with the assay record; not shown as recognition",
                     what, [f.get("source_figure")], provenance, note=f.get("basis"), measurements=meas,
                     source_refs=refs)
    return _cell("unknown", "autologous-tumor recognition not tested or not reported for this candidate",
                 what, [], provenance, note=f.get("problem"), measurements=meas)


def _killing_cell(cid, killing_groups):
    for g in killing_groups:
        if cid in g.get("members", []):
            share = g.get("individual_share_measured")
            result = (f"member of the '{g.get('group_id')}' group whose tumor-cell killing was measured at "
                      f"GROUP level; ")
            if share is True:
                result += "the upload states that an individual share was measured — see the group result"
            else:
                result += "this candidate's individual share of killing was not measured"
            if g.get("most_abundant_member") == cid:
                result += (". This candidate is the group's most abundant member — abundance, not a "
                           "measured killing share")
            meas = OrderedDict([("group_id", g.get("group_id")), ("members", list(g.get("members", []))),
                                ("most_abundant_member", g.get("most_abundant_member")),
                                ("individual_share_measured", share)])
            return _cell("group", result, g.get("assay") or f"tumor-cell killing assay ({NOT_DECLARED})",
                         [g.get("source_figure")],
                         [OrderedDict([("specimen", g.get("specimen")), ("relationship", "group")])],
                         measurements=meas, source_refs=[_ref(g.get("source"), g.get("source_figure"))])
    return _cell("unknown", "not attributable to this candidate (not a member of a measured killing group)",
                 "tumor-cell killing assay", [])


# ---------------------------------------------------------------- matrix
def _inject_rna_sources(inputs):
    """Attach the rna input's 'sources' map onto each rna record so the cell builder can resolve them."""
    rna = inputs.get("rna")
    if rna and rna.get("sources"):
        for rec in rna.get("records", []):
            if isinstance(rec, dict):
                rec.setdefault("_sources", rna["sources"])


_BUILDERS = OrderedDict([("rna", _rna_cell), ("hla_display", _display_cell),
                         ("peptide_tcell", _peptide_cell), ("autologous_recognition", _recognition_cell)])


def build_matrix(case, conflicts_out=None, origin=ORIGIN_LOCAL):
    """One row per candidate, five evidence columns, each a cell with state / result / what was tested /
    sources / specimens plus machine-comparable measurements and source references. Conflicting records
    surface as a 'conflict' cell and are appended to conflicts_out. `origin` records HOW the matrix was
    built (bundled published case, upload, local import); it is set by the code path, never by the data."""
    conflicts = conflicts_out if conflicts_out is not None else []
    kg = case.get("killing_groups", [])
    rows = []
    for cid, cols in case["candidates"].items():
        row = OrderedDict([("candidate_id", cid)])
        for col, builder in _BUILDERS.items():
            pairs = cols.get(col, [])
            informative = [(rec, p) for rec, p in pairs if _informative(col, rec)]
            sigs = {_sig(col, rec) for rec, _p in informative}
            if len(sigs) > 1 and col == "peptide_tcell" and separable_by_t_cell_source(informative):
                row[col] = _peptide_cell(informative)
                continue
            if len(sigs) > 1:
                conflicts.append(OrderedDict([("candidate_id", cid), ("column", col),
                                              ("values", sorted({_describe_value(col, rec)
                                                                 for rec, _p in informative}))]))
                row[col] = _conflict_cell(col, informative)
                continue
            row[col] = builder(informative or pairs)
            if row[col]["state"] == "conflict":      # a single record that contradicts itself
                conflicts.append(OrderedDict([("candidate_id", cid), ("column", col),
                                              ("values", [row[col]["result"]])]))
        row["killing"] = _killing_cell(cid, kg)
        rows.append(row)
    present = case.get("inputs_present", [])
    partial = sorted(set(("rna", "hla_display", "tcell")) - set(present))
    bundled = origin == ORIGIN_BUNDLED
    source = case.get("source") or None
    return OrderedDict([
        ("format", FORMAT),
        ("origin", origin),
        ("case_id", case["case_id"]),
        ("retrospective_reconstruction", bundled),
        ("source", source),
        ("source_declared", bool(source and (source.get("citation") or source.get("doi")))),
        ("patient", case.get("patient")),
        ("specimen", case.get("specimen")),
        ("specimen_type", case.get("specimen_type")),
        ("accepted_specimens", [OrderedDict([("specimen", k)] + list(v.items()))
                                for k, v in (case.get("accepted_specimens") or {}).items()]),
        ("inputs_present", present),
        ("missing_inputs", partial),
        ("partial", bool(partial)),
        ("columns", [OrderedDict([("key", k), ("label", COLUMN_LABELS[k])]) for k in COLUMNS]),
        ("rows", rows),
        ("killing_groups", kg),
        ("foreign_groups", case.get("foreign_groups", [])),
        ("rejected_records", case.get("rejected_records", [])),
        ("conflicts", conflicts),
        ("notes", OrderedDict([
            ("binding", "Every measurement is bound to a coded (patient, specimen, source). A shared "
                        "candidate id alone never transfers evidence; each cell shows which specimen "
                        "supplied it."),
            ("missing", "A missing or null value stays unknown. An explicit negative is shown as tested — "
                        "not detected. Badly typed values (for example the text \"false\" instead of a "
                        "boolean) are rejected and listed, never coerced."),
            ("rna_level", "Whole-gene expression, detection of an altered (mutant) transcript, and "
                          "quantification of altered-copy abundance are three separate measurements."),
            ("recognition", "A fluorescence reading does not establish activation, with or without a "
                            "reference value; recognition is called only with an explicit, documented assay "
                            "interpretation."),
            ("killing", "Killing measured for a mixed T-cell group is shown at group level. An individual "
                        "candidate's share is not measured unless the study reports it; abundance is not a "
                        "killing share."),
            ("t_cell_source", "Blood-derived and tumour-derived T cells are different observations. When a record "
                              "states where the T cells came from, each source is reported separately with its "
                              "own figure and specimen; a response seen only with a healthy donor's T cells is "
                              "never counted as the patient's own."),
            ("display_vs_recognition", "Display and recognition can disagree: a peptide can be displayed "
                                       "on HLA yet elicit no detectable T-cell response."),
        ])),
        ("research_use_only",
         ("Retrospective reconstruction of published measurements; not a treatment recommendation. Kept "
          "separate from patient-level prediction accuracy.") if bundled else
         ("Uploaded measurements shown as supplied, with the source the upload declares; not verified against "
          "any publication. Research use only; not a treatment recommendation.")),
    ])


# ---------------------------------------------------------------- published cases
def published_cases():
    """The bundled published cases: key -> {label, cancer_type, reference path, loader}. 12T keeps its three
    separable example inputs; further cases live under published/<key>/{bundle,reference-table}.json."""
    out = OrderedDict()
    out[CASE_ID] = OrderedDict([("key", CASE_ID), ("label", "12T — melanoma (Kalaora 2016, 2018)"),
                                ("cancer_type", "melanoma"), ("reference", REFERENCE_PATH), ("bundle", None)])
    if PUBLISHED_DIR.is_dir():
        for bpath in sorted(PUBLISHED_DIR.glob("*/bundle.json")):
            b = _load(bpath)
            key = bpath.parent.name
            out[key] = OrderedDict([("key", key), ("label", b.get("label") or key),
                                    ("cancer_type", b.get("cancer_type")),
                                    ("reference", bpath.parent / "reference-table.json"), ("bundle", bpath)])
    return out


def build_published_matrix(key=CASE_ID):
    cases = published_cases()
    if key not in cases:
        raise ImportRefused(f"No bundled published case named {key!r}.")
    info = cases[key]
    if info["bundle"] is None:
        inputs = bundled_inputs()
        _inject_rna_sources(inputs)
        case = assemble_case(inputs, expected_patient="12", expected_specimen="12T")
        case["source"] = OrderedDict(SOURCE)
    else:
        bundle = _load(info["bundle"])
        inputs = inputs_from_bundle(bundle)
        _inject_rna_sources(inputs)
        case = assemble_case(inputs, bundle=bundle)
    m = build_matrix(case, origin=ORIGIN_BUNDLED)
    m["published_key"] = key
    m["label"] = info["label"]
    m["cancer_type"] = info["cancer_type"]
    return m


def build_bundled_matrix():
    return build_published_matrix(CASE_ID)


def assemble_bundle(bundle):
    """Assemble an uploaded bundle object (its own case_id / patient / specimen / source). The result is
    always origin='upload': whatever the upload says about itself, it is never a bundled published case and
    never verified against a bundled reference."""
    if not isinstance(bundle, dict):
        raise ImportRefused("The upload must be a JSON object.")
    inputs = inputs_from_bundle(bundle)
    if not inputs:
        raise ImportRefused("The upload contains no rna / display / tcell records.")
    for kind, block in inputs.items():
        if not isinstance(block, dict) or not isinstance(block.get("records", []), list):
            raise ImportRefused(f"The '{kind}' input must be an object with a 'records' list.")
    _inject_rna_sources(inputs)
    case = assemble_case(inputs, bundle=bundle)
    m = build_matrix(case, origin=ORIGIN_UPLOAD)
    if m["case_id"] in published_cases():
        m["id_collision_note"] = (f"This upload uses the case id '{m['case_id']}', which is also the id of a "
                                  f"bundled published case. It is treated as a separate, unverified upload; "
                                  f"nothing from the published case is attached to it.")
    return m


# ---------------------------------------------------------------- independent comparison
def independent_reference_path(key):
    return PUBLISHED_DIR / key / "independent-reference.json"


def compare_independent(key, matrix=None):
    """Compare the RENDERED matrix of a published case with a reference table that a separate reader made
    from the publication alone, without seeing the case bundle. Every difference is returned individually:
    a cell whose state differs, a candidate only one side lists, or a headline that differs. Nothing is
    reconciled here; `candidate_id_aliases` (from adjudication.json, written afterwards) only lets a
    spelling difference in a gene symbol be reported as a naming difference instead of two missing rows."""
    path = independent_reference_path(key)
    if not path.exists():
        raise ImportRefused(f"No independent reference for published case {key!r}.")
    ref = _load(path)
    adj_path = PUBLISHED_DIR / key / "adjudication.json"
    adj = _load(adj_path) if adj_path.exists() else {}
    aliases = adj.get("candidate_id_aliases", {})            # independent id -> helios id
    m = matrix or build_published_matrix(key)
    rows = {r["candidate_id"]: r for r in m["rows"]}
    ref_rows = {aliases.get(c["candidate_id"], c["candidate_id"]): c for c in ref["candidates"]}
    items, agree = [], 0
    for c in ref["candidates"]:
        if c["candidate_id"] in aliases:
            items.append(OrderedDict([("kind", "candidate_naming"), ("candidate_id", aliases[c["candidate_id"]]),
                                      ("column", None), ("helios", aliases[c["candidate_id"]]),
                                      ("independent", c["candidate_id"])]))
    for cid in sorted(set(rows) | set(ref_rows)):
        if cid not in ref_rows:
            items.append(OrderedDict([("kind", "candidate_only_in_helios"), ("candidate_id", cid), ("column", None),
                                      ("helios", "listed"), ("independent", "not listed")]))
            continue
        if cid not in rows:
            items.append(OrderedDict([("kind", "candidate_only_in_independent_reference"), ("candidate_id", cid),
                                      ("column", None), ("helios", "not listed"), ("independent", "listed")]))
            continue
        for col in COLUMNS:
            mine, theirs = rows[cid][col]["state"], ref_rows[cid][col]["state"]
            if mine == theirs:
                agree += 1
            else:
                items.append(OrderedDict([("kind", "state"), ("candidate_id", cid), ("column", col),
                                          ("helios", mine), ("independent", theirs),
                                          ("independent_reports", ref_rows[cid][col].get("what_the_paper_reports")),
                                          ("independent_where", ref_rows[cid][col].get("where"))]))
    heads = OrderedDict()
    for name, col, refkey in (("displayed", "hla_display", "headline_displayed_by_mass_spec"),
                              ("peptide_reactive", "peptide_tcell", "headline_peptide_reactive")):
        mine = sorted(cid for cid, r in rows.items() if r[col]["state"] == "detected")
        theirs = sorted(aliases.get(x, x) for x in ref.get(refkey, []))
        heads[name] = OrderedDict([("helios", mine), ("independent", theirs), ("agree", mine == theirs)])
        if mine != theirs:
            items.append(OrderedDict([("kind", "headline"), ("candidate_id", None), ("column", name),
                                      ("helios", mine), ("independent", theirs)]))
    by_source = OrderedDict()
    for cid, r in sorted(rows.items()):
        for o in r["peptide_tcell"].get("by_t_cell_source") or []:
            by_source.setdefault(o["t_cell_source"], OrderedDict([("detected", []), ("tested_not_detected", [])]))
            if o["state"] in ("detected", "tested_not_detected"):
                by_source[o["t_cell_source"]][o["state"]].append(cid)
    heads["peptide_reactive"]["helios_by_t_cell_source"] = by_source
    rulings = {(a.get("kind"), a.get("candidate_id"), a.get("column")): a for a in adj.get("items", [])}
    for it in items:
        r = rulings.get((it["kind"], it["candidate_id"], it["column"]))
        it["ruling"] = r.get("ruling") if r else None
        it["ruling_note"] = r.get("note") if r else None
    shared = sorted(set(rows) & set(ref_rows))
    return OrderedDict([
        ("case", key), ("doi", ref.get("doi")),
        ("candidates_helios", len(rows)), ("candidates_independent", len(ref_rows)),
        ("cells_compared", len(shared) * len(COLUMNS)), ("cells_agree", agree),
        ("headlines", heads), ("discrepancies", items),
        ("reported_but_outside_the_five_columns", ref.get("things_the_paper_reports_that_do_not_fit_the_five_columns", [])),
        ("independent_reader_uncertainties", ref.get("reader_uncertainties", [])),
        ("not_represented", (_load(PUBLISHED_DIR / key / "bundle.json").get("not_represented") or [])),
        ("first_pass", adj.get("first_pass")),
        ("representation_changes", adj.get("representation_changes") or []),
        ("adjudication", adj.get("adjudicated_by")),
    ])


def compare_independent_all():
    return [compare_independent(k) for k in published_cases() if independent_reference_path(k).exists()]


INDEPENDENT_REPORT_PATH = PUBLISHED_DIR / "independent-comparison.json"


def independent_report():
    """The committed record of the independent comparison: the first pass exactly as it came out (before
    any ruling or correction), every ruling, and the comparison as it stands now."""
    final = compare_independent_all()
    first = OrderedDict()
    tf = OrderedDict([("cells_compared", 0), ("cells_agree", 0), ("discrepancies", 0)])
    for c in final:
        adj = _load(PUBLISHED_DIR / c["case"] / "adjudication.json")
        first[c["case"]] = OrderedDict([("summary", adj["first_pass_summary"]), ("discrepancies", adj["first_pass"])])
        for k in tf:
            tf[k] += adj["first_pass_summary"][k]
    tl = OrderedDict([("cells_compared", sum(c["cells_compared"] for c in final)),
                      ("cells_agree", sum(c["cells_agree"] for c in final)),
                      ("discrepancies", sum(len(c["discrepancies"]) for c in final))])
    corrected = sum(1 for v in first.values() for d in v["discrepancies"] if d["ruling"] == "helios_wrong_corrected")
    uncompared = sum(1 for v in first.values() for d in v["discrepancies"]
                     if d["kind"] == "candidate_only_in_helios" and d["ruling"] == "naming_only")
    return OrderedDict([
        ("format", "qhl-display-recognition-independent-comparison/1"),
        ("what_this_is", "Three further published coded cases from different studies and cancer types were "
                         "reconstructed with the display-vs-recognition evidence framework. A separate reader, "
                         "given only the publication, made a reference table for each without seeing the case "
                         "bundle. The rendered matrix was then compared with that table cell by cell."),
        ("what_this_is_not", "Not predictive validation and not expert review. It measures whether Helios "
                             "renders what a publication reports, for cases whose results were already "
                             "published. The reader and the adjudication were automated; a scientist has not "
                             "reviewed them."),
        ("cases", OrderedDict((c["case"], OrderedDict([("doi", c["doi"]),
                                                       ("label", published_cases()[c["case"]]["label"]),
                                                       ("cancer_type", published_cases()[c["case"]]["cancer_type"])]))
                              for c in final)),
        ("totals", OrderedDict([("first_pass", tf), ("final", tl),
                                ("helios_errors_found_and_corrected", corrected + uncompared),
                                ("helios_errors_note",
                                 f"{corrected} cells differed from the independent reader in the first pass because "
                                 f"Helios had entered a tested negative where the paper reports no such test; "
                                 f"{uncompared} more cell with the same error sat in a row that was not compared in "
                                 f"the first pass because of a gene-symbol spelling difference. All were corrected "
                                 f"to unknown.")])),
        ("first_pass", first),
        ("representation_changes", OrderedDict((c["case"], c["representation_changes"]) for c in final
                                               if c["representation_changes"])),
        ("final", final),
    ])


def lock_reference(key):
    """Write published/<key>/reference-table.json FROM the adjudicated matrix. This is a regression lock: it
    makes `verify` fail if the rendering of a published case ever changes silently. It is NOT an independent
    check of the case (the matrix is compared with itself at the time of locking); the independent check is
    `compare-independent`, against a table a separate reader made from the publication alone. The hand-made
    reference of the bundled case can never be overwritten this way."""
    cases = published_cases()
    if key not in cases or cases[key]["bundle"] is None:
        raise ImportRefused(f"{key!r} is not a further published case; its reference is hand-made and is not locked from the matrix.")
    m = build_published_matrix(key)
    if m.get("rejected_records") or m.get("foreign_groups"):
        raise ImportRefused(f"Published case {key!r} has rejected or foreign records; fix the bundle before locking.")
    cands = []
    for row in m["rows"]:
        c = OrderedDict([("candidate_id", row["candidate_id"])])
        for col in COLUMNS:
            cell = row[col]
            c[col] = OrderedDict([("state", cell["state"]), ("result", cell.get("result")),
                                  ("specimen", cell.get("specimen")),
                                  ("sources", [OrderedDict([("doi", r.get("doi")), ("location", r.get("location"))])
                                               for r in (cell.get("source_refs") or [])]),
                                  ("measurements", cell.get("measurements") or OrderedDict())])
        c["peptide_tcell"]["by_t_cell_source"] = _by_source_key(row["peptide_tcell"])
        cands.append(c)
    ref = OrderedDict([
        ("format", "qhl-display-recognition-reference/3"),
        ("purpose", "Regression lock written from the adjudicated matrix of this published case. It makes the "
                    "verifier fail if the rendering changes silently. It is not an independent check: the "
                    "independent check is independent-reference.json, made by a separate reader from the "
                    "publication alone, and every difference found there is listed in adjudication.json."),
        ("kind", "regression_lock_from_adjudicated_matrix"),
        ("case", key), ("source", m.get("source")),
        ("candidates", cands),
        ("headline", OrderedDict([
            ("displayed", sorted(r["candidate_id"] for r in m["rows"] if r["hla_display"]["state"] == "detected")),
            ("peptide_reactive", sorted(r["candidate_id"] for r in m["rows"] if r["peptide_tcell"]["state"] == "detected"))])),
        ("case_expect", OrderedDict([
            ("patient", m.get("patient")), ("specimen", m.get("specimen")), ("specimen_type", m.get("specimen_type")),
            ("accepted_specimens", sorted(a["specimen"] for a in m.get("accepted_specimens", []))),
            ("source_doi", (m.get("source") or {}).get("doi"))])),
    ])
    path = cases[key]["reference"]
    path.write_text(json.dumps(ref, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return path


# ---------------------------------------------------------------- verification
def _by_source_key(cell):
    """The per-source observations of a peptide cell in a comparable form: source, result, figures, specimens."""
    return [[o["t_cell_source"], o["state"], list(o["figures"]), list(o["specimens"])]
            for o in (cell.get("by_t_cell_source") or [])]


def _src_key(refs):
    return sorted((str(r.get("doi") or ""), str(r.get("location") or "")) for r in (refs or []))


def verify(matrix=None, reference=None):
    """Compare a matrix against its hand-made reference table.

    Every cell is compared on five KINDS of content, not only on its categorical state:
      state        the cell's state (detected / tested_not_detected / unknown / group ...);
      measurement  the reported values behind it (booleans, readings, reference values, calls, percentages);
      source       the source references (DOI + figure/table location) the cell cites;
      specimen     which specimen supplied the evidence;
      attribution  for killing, the group, its members, the most abundant member and whether an individual
                   share was measured.
    The case header (patient, specimen, specimen type, source DOI, accepted specimens), both headlines and
    the candidate lists are compared too. Returns (ok, rows, headline, disagreements)."""
    if matrix is None:
        matrix = build_bundled_matrix()
    if reference is None:
        key = matrix.get("published_key") or CASE_ID
        reference = _load(published_cases()[key]["reference"])
    ref_by_id = OrderedDict((c["candidate_id"], c) for c in reference["candidates"])
    rows, disagreements = [], []

    def compare(cid, col, kind, want, got):
        ok = (want == got)
        rows.append(OrderedDict([("candidate_id", cid), ("column", col), ("kind", kind),
                                 ("reference", want), ("matrix", got), ("agree", ok)]))
        if not ok:
            disagreements.append(OrderedDict([("candidate_id", cid), ("column", col), ("kind", kind),
                                              ("reference", want), ("matrix", got)]))

    exp = reference.get("case_expect") or {}
    msrc = matrix.get("source") or {}
    for field, got in (("patient", matrix.get("patient")), ("specimen", matrix.get("specimen")),
                       ("specimen_type", matrix.get("specimen_type"))):
        compare("*", "case:" + field, "specimen", exp.get(field), got)
    compare("*", "case:accepted_specimens", "specimen", sorted(exp.get("accepted_specimens") or []),
            sorted(a["specimen"] for a in matrix.get("accepted_specimens", [])))
    compare("*", "case:source_doi", "source", exp.get("source_doi"), msrc.get("doi"))

    seen = set()
    for row in matrix["rows"]:
        cid = row["candidate_id"]
        seen.add(cid)
        ref = ref_by_id.get(cid)
        if ref is None:
            disagreements.append(OrderedDict([("candidate_id", cid), ("column", "*"), ("kind", "state"),
                                              ("reason", "candidate missing from reference")]))
            continue
        for col in COLUMNS:
            cell, want = row[col], ref[col]
            compare(cid, col, "state", want.get("state"), cell["state"])
            compare(cid, col, "specimen", want.get("specimen"), cell.get("specimen"))
            compare(cid, col, "source", _src_key(want.get("sources")), _src_key(cell.get("source_refs")))
            wm, gm = want.get("measurements") or {}, cell.get("measurements") or {}
            kind = "attribution" if col == "killing" else "measurement"
            for k in sorted(set(wm) | set(gm)):
                compare(cid, f"{col}.{k}", kind, wm.get(k), gm.get(k))
            if col == "peptide_tcell" and "by_t_cell_source" in want:
                # each T-cell source is its own observation: source, result, figure and specimen must all hold
                compare(cid, "peptide_tcell.by_t_cell_source", "t_cell_source", want["by_t_cell_source"],
                        _by_source_key(cell))
    for cid in ref_by_id:
        if cid not in seen:
            disagreements.append(OrderedDict([("candidate_id", cid), ("column", "*"), ("kind", "state"),
                                              ("reason", "reference candidate missing from the matrix")]))

    disp = sorted(r["candidate_id"] for r in matrix["rows"] if r["hla_display"]["state"] == "detected")
    react = sorted(r["candidate_id"] for r in matrix["rows"] if r["peptide_tcell"]["state"] == "detected")
    head = reference.get("headline", {})
    headline = OrderedDict([
        ("displayed", OrderedDict([("reference", sorted(head.get("displayed", []))), ("matrix", disp),
                                   ("agree", sorted(head.get("displayed", [])) == disp)])),
        ("peptide_reactive", OrderedDict([("reference", sorted(head.get("peptide_reactive", []))),
                                          ("matrix", react),
                                          ("agree", sorted(head.get("peptide_reactive", [])) == react)])),
    ])
    for k, v in headline.items():
        if not v["agree"]:
            disagreements.append(OrderedDict([("candidate_id", "*"), ("column", "headline:" + k),
                                              ("kind", "state"),
                                              ("reference", v["reference"]), ("matrix", v["matrix"])]))
    return (len(disagreements) == 0), rows, headline, disagreements


# ---------------------------------------------------------------- ablations
def _case_from(rna=True, display=True, tcell=True, mutate=None):
    inputs = OrderedDict()
    if rna:
        inputs["rna"] = _load(RNA_PATH)
    if display:
        inputs["hla_display"] = _load(DISPLAY_PATH)
    if tcell:
        inputs["tcell"] = _load(TCELL_PATH)
    if mutate:
        mutate(inputs)
    _inject_rna_sources(inputs)
    case = assemble_case(inputs, expected_patient="12", expected_specimen="12T")
    case["source"] = OrderedDict(SOURCE)
    return case


def ablation_no_display():
    m = build_matrix(_case_from(display=False), origin=ORIGIN_BUNDLED)
    bad = [r["candidate_id"] for r in m["rows"] if r["hla_display"]["state"] != "unknown"]
    return OrderedDict([("ablation", "remove_display_evidence"),
                        ("expected", "every HLA-display cell is 'unknown'"),
                        ("withdrawn_ok", not bad), ("offenders", bad)])


def ablation_peptide_only_for_tumor():
    """Drop the documented autologous-recognition interpretation, keeping only the peptide assay.
    Recognition must fall back (unknown or measured-but-not-interpreted); peptide reactivity is unchanged."""
    def mutate(inputs):
        for rec in inputs["tcell"]["records"]:
            rec["autologous_recognition"] = None
    m = build_matrix(_case_from(mutate=mutate))
    rec_states = {r["candidate_id"]: r["autologous_recognition"]["state"] for r in m["rows"]}
    pep_states = {r["candidate_id"]: r["peptide_tcell"]["state"] for r in m["rows"]}
    rec_ok = all(v in ("unknown", "measured_uninterpreted") for v in rec_states.values())
    pep_ok = (pep_states.get("MED15_P>S") == "detected" and pep_states.get("NCAPH2_S>Y") == "detected"
              and pep_states.get("TPD52L2_S>L") == "tested_not_detected")
    return OrderedDict([("ablation", "peptide_only_for_tumor_assay"),
                        ("expected", "autologous-recognition withdrawn; peptide reactivity unchanged"),
                        ("recognition_withdrawn_ok", rec_ok), ("peptide_preserved_ok", pep_ok),
                        ("recognition_states", rec_states), ("peptide_states", pep_states)])


def ablation_mfi_only_no_interpretation():
    """Replace the documented recognition call with a RAW MFI only. Recognition must NOT be 'detected' --
    a fluorescence value alone cannot establish activation."""
    def mutate(inputs):
        for rec in inputs["tcell"]["records"]:
            ar = rec.get("autologous_recognition")
            if ar:
                rec["autologous_recognition"] = {"assay": ar.get("assay"), "mfi": ar.get("mfi")}
    m = build_matrix(_case_from(mutate=mutate))
    states = {r["candidate_id"]: r["autologous_recognition"]["state"] for r in m["rows"]}
    none_detected = all(v != "detected" for v in states.values())
    raw_shown = all((states[c] == "measured_uninterpreted") for c in ("MED15_P>S", "NCAPH2_S>Y"))
    return OrderedDict([("ablation", "mfi_only_no_interpretation"),
                        ("expected", "raw MFI alone is measured-but-not-interpreted, never 'detected'"),
                        ("no_recognition_detected_ok", none_detected),
                        ("raw_value_shown_ok", raw_shown), ("states", states)])


def ablation_mismatched_patient():
    def mutate(inputs):
        inputs["hla_display"] = json.loads(json.dumps(inputs["hla_display"]))
        inputs["hla_display"]["patient"] = "999"
    case = _case_from(mutate=mutate)
    m = build_matrix(case)
    disp_bad = [r["candidate_id"] for r in m["rows"] if r["hla_display"]["state"] != "unknown"]
    dropped = [d for d in case["rejected_records"] if d["reason"] == "patient_mismatch"]
    pep_ok = any(r["peptide_tcell"]["state"] == "detected" for r in m["rows"])
    return OrderedDict([("ablation", "mismatched_patient_id"),
                        ("expected", "mismatched display rejected; display 'unknown'; other evidence intact"),
                        ("display_withdrawn_ok", not disp_bad), ("rejected_count", len(dropped)),
                        ("other_evidence_intact_ok", pep_ok), ("offenders", disp_bad)])


def ablation_foreign_killing_group():
    """A killing group from another specimen must be rejected as foreign, not attributed to this case."""
    def mutate(inputs):
        for g in inputs["tcell"].get("killing_groups", []):
            g["specimen"] = "99X"
    case = _case_from(mutate=mutate)
    m = build_matrix(case)
    no_group_killing = all(r["killing"]["state"] == "unknown" for r in m["rows"])
    foreign = [g for g in case["foreign_groups"] if g.get("reason") == "foreign_group"]
    return OrderedDict([("ablation", "foreign_killing_group"),
                        ("expected", "foreign-specimen killing group rejected; no candidate gets killing"),
                        ("group_rejected_ok", bool(foreign)),
                        ("no_killing_attributed_ok", no_group_killing)])


def run_ablations():
    a1 = ablation_no_display()
    a2 = ablation_peptide_only_for_tumor()
    a3 = ablation_mfi_only_no_interpretation()
    a4 = ablation_mismatched_patient()
    a5 = ablation_foreign_killing_group()
    ok = (a1["withdrawn_ok"] and a2["recognition_withdrawn_ok"] and a2["peptide_preserved_ok"]
          and a3["no_recognition_detected_ok"] and a3["raw_value_shown_ok"]
          and a4["display_withdrawn_ok"] and a4["other_evidence_intact_ok"]
          and a5["group_rejected_ok"] and a5["no_killing_attributed_ok"])
    return OrderedDict([("format", "qhl-display-recognition-ablations/2"), ("all_ok", ok),
                        ("remove_display", a1), ("peptide_only_for_tumor", a2),
                        ("mfi_only_no_interpretation", a3), ("mismatched_patient", a4),
                        ("foreign_killing_group", a5)])


# ---------------------------------------------------------------- product payload
def product_payload(matrix=None):
    """The page/API/CLI payload. Verification status belongs ONLY to a matrix this module built from its own
    bundled published files (origin == bundled_published_case). An upload is never verified, whatever case id
    it declares."""
    matrix = matrix if matrix is not None else build_bundled_matrix()
    verified = headline = summary = None
    if matrix.get("origin") == ORIGIN_BUNDLED:
        verified, vrows, headline, dis = verify(matrix)
        kinds = OrderedDict()
        for r in vrows:
            k = kinds.setdefault(r["kind"], OrderedDict([("compared", 0), ("agree", 0)]))
            k["compared"] += 1
            k["agree"] += 1 if r["agree"] else 0
        summary = OrderedDict([("comparisons", len(vrows)), ("disagreements", len(dis)), ("by_kind", kinds)])
    out = OrderedDict(matrix)
    out["verified_against_reference"] = verified
    out["verification_summary"] = summary
    out["headline"] = headline
    # What the reference IS matters: the first case has a hand-made table; the further cases have a
    # regression lock written from the matrix (not an independent check) plus a comparison with a table a
    # separate reader made from the publication alone.
    out["reference_kind"] = None
    out["independent_comparison"] = None
    key = matrix.get("published_key")
    if matrix.get("origin") == ORIGIN_BUNDLED and key in published_cases():
        info = published_cases()[key]
        locked = info["bundle"] is not None and _load(info["reference"]).get("kind") == "regression_lock_from_adjudicated_matrix"
        out["reference_kind"] = "regression_lock" if locked else "hand_made"
        if independent_reference_path(key).exists():
            c = compare_independent(key, matrix=matrix)
            adj = _load(PUBLISHED_DIR / key / "adjudication.json")
            out["independent_comparison"] = OrderedDict([
                ("cells_compared", c["cells_compared"]), ("cells_agree", c["cells_agree"]),
                ("discrepancies", [OrderedDict([("kind", d["kind"]), ("candidate_id", d["candidate_id"]),
                                                ("column", d["column"]), ("helios", d["helios"]),
                                                ("independent", d["independent"]), ("ruling", d["ruling"]),
                                                ("note", d["ruling_note"])]) for d in c["discrepancies"]]),
                ("first_pass", adj.get("first_pass_summary")),
                ("corrected_after_first_pass", sum(1 for d in adj.get("first_pass", [])
                                                   if d["ruling"] == "helios_wrong_corrected")),
                ("not_represented", c["not_represented"]),
                ("representation_changes", c["representation_changes"]),
                ("caveat", "The independent reader and the adjudication were automated, not expert review. "
                           "This compares a rendering with a publication; it is not predictive validation."),
            ])
    return out


def published_index():
    return [OrderedDict([("key", v["key"]), ("label", v["label"]), ("cancer_type", v["cancer_type"])])
            for v in published_cases().values()]


# ---------------------------------------------------------------- CLI
_SYM = {"detected": "YES", "tested_not_detected": "no (tested)", "unknown": "unknown",
        "predicted": "predicted", "group": "group", "measured_uninterpreted": "measured (uninterpreted)",
        "conflict": "CONFLICT"}


def _print_matrix(m):
    print(f"Case {m['case_id']}  (patient {m['patient']}, specimen {m['specimen']} / {m['specimen_type']})"
          f"  [{m.get('origin')}]")
    src = m.get("source") or {}
    if m.get("source_declared"):
        print(f"Source: {src.get('citation')}  {src.get('doi_url') or src.get('doi') or ''}".rstrip())
    else:
        print("Source: no source declared for this case")
    if m.get("id_collision_note"):
        print("NOTE: " + m["id_collision_note"])
    if m["partial"]:
        print(f"PARTIAL report -- missing inputs: {', '.join(m['missing_inputs'])}")
    print()
    hdr = ["candidate"] + [COLUMN_LABELS[k] for k in COLUMNS]
    print(" | ".join(hdr))
    print("-" * 110)
    for r in m["rows"]:
        cells = []
        for k in COLUMNS:
            c = r[k]
            sp = c.get("specimen")
            cells.append(_SYM[c["state"]] + (f" @{sp}" if sp else ""))
        print(" | ".join([r["candidate_id"]] + cells))
    print()
    for g in m.get("killing_groups", []):
        print(f"Group killing [{g.get('group_id')}] (specimen {g.get('specimen')}): "
              f"members {', '.join(g['members'])}; individual share measured="
              f"{g.get('individual_share_measured')}")
    split = [(r["candidate_id"], r["peptide_tcell"]) for r in m["rows"]
             if len(r["peptide_tcell"].get("by_t_cell_source") or []) > 1]
    if split:
        print("Peptide T-cell results by where the T cells came from (each is a separate observation):")
        for cid, c in split:
            mark = "  DIFFERS BY SOURCE" if c.get("differs_by_t_cell_source") else ""
            print(f"  {cid}{mark}")
            for o in c["by_t_cell_source"]:
                print(f"     - {o['t_cell_source_label']}: {_OBS_WORDS[o['state']]}"
                      f" [{'; '.join(o['figures'])}] specimen {', '.join(o['specimens'])}")
    for k in ("rejected_records", "conflicts", "foreign_groups"):
        if m.get(k):
            print(f"\n{k}: {len(m[k])}")
            for d in m[k]:
                print("  -", json.dumps(d))


def command_show(args):
    _print_matrix(build_published_matrix(args.case))
    return 0


def command_cases(args):
    for c in published_index():
        print(f"{c['key']:10s} {c['label']}")
    return 0


def command_import(args):
    try:
        if args.bundle:
            m = assemble_bundle(_load(args.bundle))
        else:
            inputs = load_inputs(args.rna, args.display, args.tcell)
            if not inputs:
                print("provide at least one of --rna / --display / --tcell, or --bundle")
                return 2
            _inject_rna_sources(inputs)
            case = assemble_case(inputs, expected_patient=args.patient, expected_specimen=args.specimen)
            m = build_matrix(case, origin=ORIGIN_LOCAL)
    except ImportRefused as exc:
        print(f"import refused: {exc}", file=sys.stderr)
        return 2
    if args.json:
        print(json.dumps(product_payload(m), indent=1))
    else:
        _print_matrix(m)
    return 0


def command_verify(args):
    keys = [args.case] if args.case else list(published_cases())
    worst = 0
    for key in keys:
        ok, rows, headline, dis = verify(build_published_matrix(key))
        print(f"== {key}")
        for r in rows:
            if r["kind"] != "state" or r["candidate_id"] == "*":
                continue
            mark = "ok " if r["agree"] else "XX "
            print(f"  {mark}{r['candidate_id']:16s} {r['column']:24s} ref={str(r['reference']):22s} "
                  f"matrix={r['matrix']}")
        for k, v in headline.items():
            mark = "ok " if v["agree"] else "XX "
            print(f"  {mark}headline:{k:18s} ref={v['reference']} matrix={v['matrix']}")
        kinds = OrderedDict()
        for r in rows:
            c = kinds.setdefault(r["kind"], [0, 0])
            c[0] += 1
            c[1] += 1 if r["agree"] else 0
        print("  compared: " + "; ".join(f"{k} {a}/{n}" for k, (n, a) in kinds.items()))
        if dis:
            print(f"\n  DISAGREEMENTS: {len(dis)}")
            for d in dis:
                print("   -", json.dumps(d))
            worst = 1
        else:
            locked = _load(published_cases()[key]["reference"]).get("kind") == "regression_lock_from_adjudicated_matrix"
            what = ("its regression lock (written from the adjudicated matrix; not an independent check — see "
                    "compare-independent)" if locked else "the hand-made reference table")
            print(f"  {key}: agrees with {what} on every state, measurement, source, "
                  f"specimen and attribution ({len(rows)} comparisons) and on both headlines.")
    return worst


def command_compare_independent(args):
    if getattr(args, "write", False):
        INDEPENDENT_REPORT_PATH.write_text(json.dumps(independent_report(), indent=1, ensure_ascii=False) + "\n",
                                           encoding="utf-8")
        print(f"wrote {INDEPENDENT_REPORT_PATH.relative_to(ROOT)}")
    out = compare_independent_all() if not args.case else [compare_independent(args.case)]
    if args.json:
        print(json.dumps(out, indent=1, ensure_ascii=False))
        return 0
    for c in out:
        print(f"== {c['case']}: {c['cells_agree']}/{c['cells_compared']} cells agree with the independent reader; "
              f"{len(c['discrepancies'])} discrepancies")
        for d in c["discrepancies"]:
            where = f"{d['candidate_id'] or ''} {d['column'] or ''}".strip()
            print(f"   - [{d['kind']}] {where}: helios={d['helios']} independent={d['independent']}"
                  + (f"  -> {d['ruling']}" if d.get("ruling") else ""))
    return 0


def command_lock_reference(args):
    try:
        path = lock_reference(args.case)
    except ImportRefused as e:
        print(f"REFUSED: {e}", file=sys.stderr)
        return 2
    print(f"wrote {path.relative_to(ROOT)} (regression lock; not an independent check)")
    return 0


def command_ablate(args):
    res = run_ablations()
    print(json.dumps(res, indent=1))
    return 0 if res["all_ok"] else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("show")
    p.add_argument("--case", default=CASE_ID, help="bundled published case key (see 'cases')")
    sub.add_parser("cases")
    p = sub.add_parser("import")
    p.add_argument("--rna")
    p.add_argument("--display")
    p.add_argument("--tcell")
    p.add_argument("--bundle", help="a single upload object with rna/display/tcell inline")
    p.add_argument("--patient", help="expected coded patient id; records from another patient are rejected")
    p.add_argument("--specimen", help="expected specimen; records from another specimen are rejected")
    p.add_argument("--json", action="store_true")
    p = sub.add_parser("verify")
    p.add_argument("--case", default=None, help="verify one bundled case (default: all)")
    sub.add_parser("ablate")
    p = sub.add_parser("compare-independent")
    p.add_argument("--case", default=None)
    p.add_argument("--json", action="store_true")
    p.add_argument("--write", action="store_true", help="rewrite the committed comparison report")
    p = sub.add_parser("lock-reference", help="write the regression lock of a further published case")
    p.add_argument("--case", required=True)
    args = ap.parse_args(argv)
    return {"lock-reference": command_lock_reference, "show": command_show, "cases": command_cases, "import": command_import,
            "verify": command_verify, "ablate": command_ablate,
            "compare-independent": command_compare_independent}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
