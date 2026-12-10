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
  * A missing measurement stays UNKNOWN.
  * A numeric fluorescence reading ALONE cannot establish activation. The raw value is shown, but
    'recognition' is only called DETECTED when the record carries a documented interpretation or comparison
    (e.g. 4-1BB MFI vs a tetramer-negative control with an explicit call). A raw MFI with no documented
    interpretation is reported as MEASURED-BUT-NOT-INTERPRETED, never as recognition.
  * Killing is measured for a mixed (neoantigen-enriched) TIL group. It is shown once at group level; an
    individual candidate's share is reported as NOT MEASURED. A candidate's abundance (e.g. tetramer %) is
    reported as abundance, never as a measured killing share.
  * RNA: whole-gene expression is reported as such. Detecting an ALTERED transcript (the mutant allele is
    present in the transcript) is distinguished from QUANTIFYING altered-copy abundance.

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

FORMAT = "qhl-display-recognition-matrix/2"
CASE_ID = "12T"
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
    return json.loads(Path(path).read_text())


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


# ------------------------------------------------------------- conflict signatures
def peptide_response_state(value):
    """Map a reported peptide IFNg result to a state. A NEGATIVE peptide test is NEVER reactive."""
    if value in ("positive", "positive_mutant_only", "reactive"):
        return "detected"
    if value in ("tested_negative", "negative", "not_detected"):
        return "tested_not_detected"
    return "unknown"


def recognition_eval(ar):
    """Evaluate an autologous-recognition record. Returns (state, fields).
    A raw fluorescence value alone is MEASURED-BUT-NOT-INTERPRETED; recognition is DETECTED only with a
    documented interpretation (an explicit call, or a reference/comparison value)."""
    if not ar:
        return "unknown", OrderedDict()
    mfi = ar.get("mfi")
    call = ar.get("call")
    ref_mfi = ar.get("reference_mfi")
    interpreted = bool(call) or (ref_mfi is not None and ar.get("reference") is not None)
    fields = OrderedDict([("mfi", mfi), ("reference", ar.get("reference")),
                          ("reference_mfi", ref_mfi), ("call", call), ("basis", ar.get("basis")),
                          ("assay", ar.get("assay")), ("source_figure", ar.get("source_figure"))])
    if mfi is None and not interpreted:
        return "unknown", fields
    if interpreted and call in (None, "activated", "recognized", "positive", True):
        if mfi is None:
            # a documented positive call with no raw number is still a documented result
            return ("detected", fields) if call else ("unknown", fields)
        return "detected", fields
    if interpreted and call in ("not_activated", "negative", "no_recognition", False):
        return "tested_not_detected", fields
    # a raw number with no documented interpretation/comparison
    return "measured_uninterpreted", fields


def _sig(column, rec):
    """A material-value signature used to detect conflicting duplicate records for one (candidate, column)."""
    if column == "rna":
        return ("rna", bool(rec.get("gene_expressed")), bool(rec.get("altered_transcript_detected")))
    if column == "hla_display":
        return ("disp", bool(rec.get("displayed")), rec.get("hla_class") or None,
                rec.get("predicted_binding") or None)
    if column == "peptide_tcell":
        return ("pep", peptide_response_state(rec.get("peptide_ifn_gamma")))
    if column == "autologous_recognition":
        state, f = recognition_eval(rec.get("autologous_recognition"))
        return ("rec", state, f.get("call"), f.get("mfi"))
    return ("?",)


# ----------------------------------------------------------------- assembly
def assemble_case(inputs, expected_patient=None, expected_specimen=None, bundle=None):
    """Join the separable inputs into a case, binding every record to (patient, specimen, source).

    Returns a case object with, per candidate and column, the list of ACCEPTED (record, provenance) pairs,
    plus rejected[] (records that did not match the case) and the killing groups (with foreign groups /
    members removed and reported). Matching is by (patient, specimen) -- a shared candidate id alone never
    transfers evidence across patients or specimens; an undeclared specimen is rejected, not merged."""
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
                            ("source", _source_label(block))])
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

    # candidates must exist from an accepted record; preserve first-seen order
    return OrderedDict([
        ("format", "qhl-display-recognition-case/2"),
        ("case_id", header["case_id"]),
        ("retrospective_reconstruction", True),
        ("source", header.get("source") or SOURCE),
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
    """Short label + citation for the source of an input block."""
    src = block.get("source") or {}
    # an rna/2 input keeps its sources under 'sources'; fall back to the first one
    if not src and block.get("sources"):
        src = next(iter(block["sources"].values()))
    return OrderedDict([("citation", src.get("citation")), ("doi", src.get("doi")),
                        ("doi_url", src.get("doi_url")), ("location", src.get("location"))])


def _bind_killing_groups(tc, header, acc_spec, candidates):
    """Bind each killing group to (patient, specimen); drop foreign groups and foreign members, report both."""
    kept, foreign = [], []
    for g in tc.get("killing_groups", []):
        gp = str(g.get("patient", tc.get("patient", header["patient"])))
        gs = g.get("specimen", tc.get("specimen", header.get("specimen")))
        if gp != header["patient"] or gs not in acc_spec:
            foreign.append(OrderedDict([("group_id", g.get("group_id")), ("reason", "foreign_group"),
                                        ("group_patient", gp), ("group_specimen", gs),
                                        ("case_patient", header["patient"]),
                                        ("case_specimen", header.get("specimen"))]))
            continue
        members = [m for m in g.get("members", []) if m in candidates]
        foreign_members = [m for m in g.get("members", []) if m not in candidates]
        g2 = OrderedDict(g)
        g2["members"] = members
        g2["specimen"] = gs
        if foreign_members:
            g2["foreign_members"] = foreign_members
            foreign.append(OrderedDict([("group_id", g.get("group_id")), ("reason", "foreign_members"),
                                        ("foreign_members", foreign_members)]))
        if members:
            kept.append(g2)
        else:
            foreign.append(OrderedDict([("group_id", g.get("group_id")), ("reason", "no_matching_members"),
                                        ("members", g.get("members", []))]))
    return kept, foreign


# ---------------------------------------------------------------- cell builders
def _cell(state, result, what_tested, sources, provenance=None, note=None):
    assert state in STATES, state
    src_list = [s for s in (sources or []) if s]
    return OrderedDict([
        ("state", state), ("result", result), ("what_tested", what_tested),
        ("note", note),
        ("sources", src_list), ("source", "; ".join(src_list) if src_list else None),
        ("specimens", provenance or []),
        ("specimen", provenance[0]["specimen"] if provenance else None),
    ])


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


def _describe_value(column, rec):
    if column == "rna":
        return "expressed" if rec.get("gene_expressed") else "not expressed"
    if column == "hla_display":
        return "displayed" if rec.get("displayed") else "not displayed"
    if column == "peptide_tcell":
        return {"detected": "reactive", "tested_not_detected": "not reactive",
                "unknown": "unknown"}[peptide_response_state(rec.get("peptide_ifn_gamma"))]
    if column == "autologous_recognition":
        state, f = recognition_eval(rec.get("autologous_recognition"))
        return f"{state} (MFI {f.get('mfi')})"
    return "?"


def _rna_cell(pairs):
    if not pairs:
        return _cell("unknown", "no RNA measurement provided for this candidate/specimen",
                     "RNA-seq expression", [])
    rec, _prov = pairs[0]
    provenance = _prov_specimens(pairs)
    if not rec.get("gene_expressed"):
        return _cell("tested_not_detected", "gene not expressed", "RNA-seq gene-level expression",
                     [], provenance, note=rec.get("detail"))
    sources = []
    wg = (rec.get("_sources") or {}).get(rec.get("gene_expression_source"))
    sources.append(_fmt_src("Whole-gene expression", wg))
    if rec.get("altered_transcript_detected"):
        at = (rec.get("_sources") or {}).get(rec.get("altered_transcript_source"))
        sources.append(_fmt_src("Altered transcript detected (mutant allele present in transcript)", at))
        result = ("gene expressed (whole-gene); altered (mutant) transcript detected; "
                  "altered copy not separately quantified")
    else:
        result = ("gene expressed (whole-gene); altered transcript not separately confirmed; "
                  "altered copy not quantified")
    return _cell("detected", result, "RNA-seq (whole-gene) + cDNA sequencing where available",
                 sources, provenance, note=rec.get("detail"))


def _fmt_src(lead, src):
    if not src:
        return None
    loc = src.get("location")
    cite = src.get("citation")
    return f"{lead}: {cite}" + (f" [{loc}]" if loc else "")


def _display_cell(pairs):
    if not pairs:
        return _cell("unknown", "no HLA-peptidomics result provided for this candidate/specimen",
                     "HLA peptidomics (LC-MS/MS)", [])
    rec, _p = pairs[0]
    provenance = _prov_specimens(pairs)
    src = [_prov_src_line(provenance)]
    note = rec.get("detail")
    if rec.get("displayed"):
        return _cell("detected", f"displayed on {rec.get('hla_class', 'HLA')}",
                     "HLA peptidomics (LC-MS/MS) of the tumor cells", src, provenance, note=note)
    if rec.get("predicted_binding"):
        return _cell("predicted", f"predicted binder ({rec['predicted_binding']}); not observed on HLA",
                     "NetMHCpan binding prediction (not a measured display)", src, provenance, note=note)
    return _cell("tested_not_detected", "not identified in the HLA peptidome",
                 "HLA peptidomics (LC-MS/MS)", src, provenance, note=note)


def _prov_src_line(provenance):
    if not provenance:
        return None
    s = provenance[0].get("source") or {}
    return (s.get("citation") or "") + (f" [{s['location']}]" if s.get("location") else "")


def _peptide_cell(pairs):
    if isinstance(pairs, dict):  # tolerate a bare record (used by tests)
        pairs = [(pairs, OrderedDict([("specimen", None)]))]
    if not pairs:
        return _cell("unknown", "peptide T-cell assay not provided", "IFNgamma release to pulsed peptide", [])
    rec, _p = pairs[0]
    provenance = _prov_specimens(pairs)
    if "peptide_ifn_gamma" not in rec:
        return _cell("unknown", "peptide T-cell assay not provided", "IFNgamma release to pulsed peptide",
                     [], provenance)
    st = peptide_response_state(rec.get("peptide_ifn_gamma"))
    tet = rec.get("tetramer_pct")
    fig = rec.get("peptide_figure")
    if st == "detected":
        extra = f"; {tet}% tetramer+ (abundance)" if tet is not None else ""
        result = f"peptide-specific IFNgamma+ (mutant only){extra}"
    elif st == "tested_not_detected":
        result = "tested; no detectable IFNgamma response (not reactive)"
    else:
        result = "peptide T-cell response unknown"
    return _cell(st, result, "IFNgamma release, TILs + peptide-pulsed B cells (mutant vs WT)",
                 [fig], provenance, note=rec.get("detail"))


def _recognition_cell(pairs):
    if isinstance(pairs, dict):
        pairs = [(pairs, OrderedDict([("specimen", None)]))]
    if not pairs:
        return _cell("unknown", "autologous-recognition assay not provided",
                     "4-1BB activation on coculture with autologous tumor", [])
    rec, _p = pairs[0]
    provenance = _prov_specimens(pairs)
    state, f = recognition_eval(rec.get("autologous_recognition"))
    what = f.get("assay") or "4-1BB activation after coculture with the patient's own tumor cells"
    if state == "detected":
        comp = ""
        if f.get("mfi") is not None and f.get("reference_mfi") is not None:
            comp = f" — 4-1BB MFI {f['mfi']} vs {f.get('reference')} {f['reference_mfi']} → {f.get('call')}"
        elif f.get("mfi") is not None:
            comp = f" — documented call: {f.get('call')} (MFI {f['mfi']})"
        return _cell("detected", "activated on autologous tumor coculture" + comp, what,
                     [f.get("source_figure")], provenance, note=f.get("basis"))
    if state == "measured_uninterpreted":
        return _cell("measured_uninterpreted",
                     f"raw 4-1BB MFI {f.get('mfi')} measured, but with NO documented interpretation or "
                     f"comparison — recognition is NOT established from a fluorescence value alone",
                     what, [f.get("source_figure")], provenance)
    if state == "tested_not_detected":
        return _cell("tested_not_detected",
                     f"documented non-activation (MFI {f.get('mfi')}; {f.get('call')})", what,
                     [f.get("source_figure")], provenance, note=f.get("basis"))
    return _cell("unknown", "autologous-tumor recognition not tested for this candidate", what, [], provenance)


def _killing_cell(cid, killing_groups):
    for g in killing_groups:
        if cid in g.get("members", []):
            abundant = g.get("most_abundant_member") == cid
            result = (f"member of the '{g.get('group_id')}' neoantigen-enriched group whose killing of "
                      f"autologous tumor was measured at GROUP level; this candidate's individual share of "
                      f"killing was not measured")
            if abundant:
                result += (". This candidate is the most abundant reactive population "
                           "(by tetramer) — abundance, not a measured killing share")
            src = [g.get("source_figure")]
            if g.get("individual_share_measured"):
                src.append("individual share reported by the study")
            return _cell("group", result,
                         "fluorescence-based killing of autologous tumor cells (measured for a mixed TIL group)",
                         src, [OrderedDict([("specimen", g.get("specimen")), ("relationship", "group")])])
    return _cell("unknown", "not attributable to this candidate (not a member of a measured killing group)",
                 "fluorescence-based killing of autologous tumor cells", [])


# ---------------------------------------------------------------- matrix
def _inject_rna_sources(inputs):
    """Attach the rna input's 'sources' map onto each rna record so the cell builder can resolve them."""
    rna = inputs.get("rna")
    if rna and rna.get("sources"):
        for rec in rna.get("records", []):
            rec.setdefault("_sources", rna["sources"])


def build_matrix(case, conflicts_out=None):
    """One row per candidate, five evidence columns, each a cell with state/result/what/sources/specimens.
    Conflicting records surface as a 'conflict' cell and are appended to conflicts_out."""
    conflicts = conflicts_out if conflicts_out is not None else []
    kg = case.get("killing_groups", [])
    rows = []
    for cid, cols in case["candidates"].items():
        row = OrderedDict([("candidate_id", cid)])
        for col in ("rna", "hla_display", "peptide_tcell", "autologous_recognition"):
            pairs = cols.get(col, [])
            sigs = {_sig(col, rec) for rec, _p in pairs}
            if len(sigs) > 1:
                conflicts.append(OrderedDict([("candidate_id", cid), ("column", col),
                                              ("values", sorted({_describe_value(col, rec)
                                                                 for rec, _p in pairs}))]))
                row[col] = _conflict_cell(col, pairs)
            elif col == "rna":
                row[col] = _rna_cell(pairs)
            elif col == "hla_display":
                row[col] = _display_cell(pairs)
            elif col == "peptide_tcell":
                row[col] = _peptide_cell(pairs)
            else:
                row[col] = _recognition_cell(pairs)
        row["killing"] = _killing_cell(cid, kg)
        rows.append(row)
    present = case.get("inputs_present", [])
    partial = sorted(set(("rna", "hla_display", "tcell")) - set(present))
    return OrderedDict([
        ("format", FORMAT),
        ("case_id", case["case_id"]),
        ("retrospective_reconstruction", True),
        ("source", case["source"]),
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
            ("rna_level", "RNA-seq reports whole-gene expression. Detecting an altered (mutant) transcript "
                          "is distinguished from quantifying altered-copy abundance, which is not measured."),
            ("recognition", "A raw fluorescence value alone does not establish activation; recognition is "
                            "called only with a documented interpretation or comparison."),
            ("killing", "Killing was measured for a mixed (neoantigen-enriched) TIL group. Individual "
                        "per-candidate killing share is not measured; a candidate's abundance is not a "
                        "killing share."),
            ("display_vs_recognition", "Display and recognition can disagree: a peptide can be displayed "
                                       "on HLA yet elicit no detectable T-cell response."),
        ])),
        ("research_use_only", "Retrospective reconstruction of published measurements; not a treatment "
                              "recommendation. Kept separate from patient-level prediction accuracy."),
    ])


def build_bundled_matrix():
    inputs = bundled_inputs()
    _inject_rna_sources(inputs)
    case = assemble_case(inputs, expected_patient="12", expected_specimen="12T")
    return build_matrix(case)


def assemble_bundle(bundle):
    """Assemble an uploaded bundle object (its own case_id / patient / specimen / source)."""
    inputs = inputs_from_bundle(bundle)
    if not inputs:
        raise ImportRefused("The upload contains no rna / display / tcell records.")
    _inject_rna_sources(inputs)
    case = assemble_case(inputs, bundle=bundle)
    return build_matrix(case)


# ---------------------------------------------------------------- verification
def verify(matrix=None, reference=None):
    """Compare the matrix against the hand-made reference table, cell by cell, plus headlines."""
    matrix = matrix or build_bundled_matrix()
    reference = reference or _load(REFERENCE_PATH)
    ref_by_id = {c["candidate_id"]: c for c in reference["candidates"]}
    rows, disagreements = [], []
    for row in matrix["rows"]:
        cid = row["candidate_id"]
        ref = ref_by_id.get(cid)
        if ref is None:
            disagreements.append(OrderedDict([("candidate_id", cid), ("column", "*"),
                                              ("reason", "candidate missing from reference")]))
            continue
        for col in COLUMNS:
            got = row[col]["state"]
            want = ref[col].get("state")
            ok = (got == want)
            rows.append(OrderedDict([("candidate_id", cid), ("column", col),
                                     ("reference", want), ("matrix", got), ("agree", ok)]))
            if not ok:
                disagreements.append(OrderedDict([("candidate_id", cid), ("column", col),
                                                  ("reference", want), ("matrix", got)]))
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
    return assemble_case(inputs, expected_patient="12", expected_specimen="12T")


def ablation_no_display():
    m = build_matrix(_case_from(display=False))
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
    matrix = matrix or build_bundled_matrix()
    # verification only applies to the bundled reference case (12T)
    verified = None
    headline = None
    if matrix["case_id"] == CASE_ID:
        verified, _rows, headline, _dis = verify(matrix)
    out = OrderedDict(matrix)
    out["verified_against_reference"] = verified
    out["headline"] = headline
    return out


# ---------------------------------------------------------------- CLI
_SYM = {"detected": "YES", "tested_not_detected": "no (tested)", "unknown": "unknown",
        "predicted": "predicted", "group": "group", "measured_uninterpreted": "measured (uninterpreted)",
        "conflict": "CONFLICT"}


def _print_matrix(m):
    print(f"Case {m['case_id']}  (patient {m['patient']}, specimen {m['specimen']} / {m['specimen_type']})")
    src = m["source"]
    print(f"Source: {src.get('citation')}  {src.get('doi_url')}")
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
    for k in ("rejected_records", "conflicts", "foreign_groups"):
        if m.get(k):
            print(f"\n{k}: {len(m[k])}")
            for d in m[k]:
                print("  -", json.dumps(d))


def command_show(args):
    _print_matrix(build_bundled_matrix())
    return 0


def command_import(args):
    if args.bundle:
        bundle = _load(args.bundle)
        m = assemble_bundle(bundle)
    else:
        inputs = load_inputs(args.rna, args.display, args.tcell)
        if not inputs:
            print("provide at least one of --rna / --display / --tcell, or --bundle")
            return 2
        _inject_rna_sources(inputs)
        case = assemble_case(inputs, expected_patient=args.patient, expected_specimen=args.specimen)
        m = build_matrix(case)
    if args.json:
        print(json.dumps(product_payload(m), indent=1))
    else:
        _print_matrix(m)
    return 0


def command_verify(args):
    ok, rows, headline, dis = verify()
    for r in rows:
        mark = "ok " if r["agree"] else "XX "
        print(f"  {mark}{r['candidate_id']:14s} {r['column']:24s} ref={r['reference']:22s} matrix={r['matrix']}")
    for k, v in headline.items():
        mark = "ok " if v["agree"] else "XX "
        print(f"  {mark}headline:{k:18s} ref={v['reference']} matrix={v['matrix']}")
    if dis:
        print(f"\nDISAGREEMENTS: {len(dis)}")
        for d in dis:
            print("  -", json.dumps(d))
        return 1
    print("\nMatrix agrees with the hand-made reference table on every cell and headline.")
    return 0


def command_ablate(args):
    res = run_ablations()
    print(json.dumps(res, indent=1))
    return 0 if res["all_ok"] else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("show")
    p = sub.add_parser("import")
    p.add_argument("--rna")
    p.add_argument("--display")
    p.add_argument("--tcell")
    p.add_argument("--bundle", help="a single upload object with rna/display/tcell inline")
    p.add_argument("--patient", help="expected coded patient id; records from another patient are rejected")
    p.add_argument("--specimen", help="expected specimen; records from another specimen are rejected")
    p.add_argument("--json", action="store_true")
    sub.add_parser("verify")
    sub.add_parser("ablate")
    args = ap.parse_args(argv)
    return {"show": command_show, "import": command_import,
            "verify": command_verify, "ablate": command_ablate}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
