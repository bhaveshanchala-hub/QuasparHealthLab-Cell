#!/usr/bin/env python3
"""Display-vs-recognition evidence matrix for a published tumor case.

Answers one question for a coded tumor case: for this patient's tumor, which altered genes were
EXPRESSED, which corresponding peptides were actually DISPLAYED on HLA, and did the patient's own
T cells RECOGNIZE (and kill) the tumor?

It is a RETROSPECTIVE RECONSTRUCTION of published measurements. The bundled case is 12T from
Kalaora et al. 2018, "Combined Analysis of Antigen Presentation and T-cell Recognition Reveals
Restricted Immune Responses in Melanoma", Cancer Discovery 8(11):1366-1375,
doi:10.1158/2159-8290.CD-17-1418 (PMID 30209080, PMC6453138). It re-identifies no patient: 12T is a
published cell-line code; gene names, amino-acid changes and assay results are the paper's own public
values. Not a treatment recommendation. Kept separate from patient-level prediction accuracy.

Three SEPARATE inputs (any subset; RNA-only yields a useful partial report):
  * RNA           processed RNA measurements           (Supp Table S15; whole-gene expression)
  * HLA display   observed HLA-peptide identifications  (HLA peptidomics; Supp Table S9)
  * T-cell assays peptide IFNg / tetramer / 4-1BB / killing (Figure 3)

Records are matched by coded patient, specimen and the authors' candidate identifier (gene + change).
An original biopsy and a patient-derived cell line are kept distinct. Whole-gene expression is reported
as such; altered-copy expression is claimed only when the source measures it.

CLI:
  python src/helios_display_recognition.py show                         # bundled 12T matrix (CLI table)
  python -I src/helios_display_recognition.py import --rna R [--display D] [--tcell T]   # local import
  python src/helios_display_recognition.py verify                       # matrix vs hand-made reference
  python src/helios_display_recognition.py ablate                       # three ablations withdraw claims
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

FORMAT = "qhl-display-recognition/1"
CASE_ID = "12T"
SOURCE = OrderedDict([
    ("citation", "Kalaora et al. 2018, Cancer Discovery 8(11):1366-1375"),
    ("doi", "10.1158/2159-8290.CD-17-1418"),
    ("doi_url", "https://doi.org/10.1158/2159-8290.CD-17-1418"),
    ("pmid", "30209080"),
    ("pmcid", "PMC6453138"),
])

# The five evidence columns, in display order.
COLUMNS = ["rna", "hla_display", "peptide_tcell", "autologous_recognition", "killing"]
COLUMN_LABELS = OrderedDict([
    ("rna", "RNA evidence"),
    ("hla_display", "Measured HLA display"),
    ("peptide_tcell", "Peptide-specific T-cell response"),
    ("autologous_recognition", "Recognition of own tumor"),
    ("killing", "Tumor-cell killing"),
])
# The states a cell can take. "group" is a killing-only state (measured for a mixed group of T cells).
STATES = ("detected", "tested_not_detected", "unknown", "predicted", "group")


# ---------------------------------------------------------------- loading / matching
def _load(path):
    return json.loads(Path(path).read_text())


def load_inputs(rna=None, display=None, tcell=None):
    """Load any subset of the three inputs. Missing inputs are allowed (partial report)."""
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


def _match_key(patient, candidate_id):
    return (str(patient), str(candidate_id))


def assemble_case(inputs, expected_patient=None, expected_specimen=None):
    """Join the separable inputs by (patient, candidate_id). Returns a case object plus a report of
    which inputs were present, which records matched, and which were dropped for a patient/specimen
    mismatch. A record whose patient (or specimen, when expected_specimen is given) does not match is
    NOT merged -- that is how a mismatched patient id withdraws the claims that depended on it."""
    present = [k for k in ("rna", "hla_display", "tcell") if k in inputs]

    # Decide the case patient/specimen from the first present input unless told otherwise.
    anchor = inputs.get("rna") or inputs.get("hla_display") or inputs.get("tcell") or {}
    patient = str(expected_patient if expected_patient is not None else anchor.get("patient", ""))
    specimen = expected_specimen if expected_specimen is not None else anchor.get("specimen")
    specimen_type = anchor.get("specimen_type")

    candidates = OrderedDict()
    dropped = []

    def _accept(block, rec):
        bp = str(block.get("patient", ""))
        bs = block.get("specimen")
        if bp != patient:
            dropped.append(OrderedDict([("candidate_id", rec.get("candidate_id")),
                                        ("reason", "patient_mismatch"),
                                        ("record_patient", bp), ("case_patient", patient)]))
            return False
        if expected_specimen is not None and bs is not None and bs != expected_specimen:
            dropped.append(OrderedDict([("candidate_id", rec.get("candidate_id")),
                                        ("reason", "specimen_mismatch"),
                                        ("record_specimen", bs), ("case_specimen", expected_specimen)]))
            return False
        return True

    def _slot(cid):
        if cid not in candidates:
            candidates[cid] = OrderedDict([("candidate_id", cid), ("rna", None),
                                           ("display", None), ("tcell", None)])
        return candidates[cid]

    rna = inputs.get("rna")
    if rna:
        for rec in rna.get("records", []):
            if _accept(rna, rec):
                _slot(rec["candidate_id"])["rna"] = rec
    disp = inputs.get("hla_display")
    if disp:
        for rec in disp.get("records", []):
            if _accept(disp, rec):
                _slot(rec["candidate_id"])["display"] = rec
    tc = inputs.get("tcell")
    killing_groups = []
    if tc:
        for rec in tc.get("records", []):
            if _accept(tc, rec):
                _slot(rec["candidate_id"])["tcell"] = rec
        # killing groups only count for members that matched
        for g in tc.get("killing_groups", []):
            members = [m for m in g.get("members", []) if m in candidates]
            if members:
                g = OrderedDict(g)
                g["members"] = members
                killing_groups.append(g)

    return OrderedDict([
        ("format", FORMAT),
        ("case_id", CASE_ID),
        ("retrospective_reconstruction", True),
        ("source", SOURCE),
        ("patient", patient),
        ("specimen", specimen),
        ("specimen_type", specimen_type),
        ("inputs_present", present),
        ("candidates", list(candidates.values())),
        ("killing_groups", killing_groups),
        ("dropped_records", dropped),
    ])


# ---------------------------------------------------------------- cell builders
def _cell(state, result, what_tested, source):
    assert state in STATES, state
    return OrderedDict([("state", state), ("result", result),
                        ("what_tested", what_tested), ("source", source)])


def _rna_cell(rec):
    if not rec:
        return _cell("unknown", "no RNA measurement provided", "RNA-seq expression", None)
    if rec.get("gene_expressed"):
        altered = "measured" if rec.get("altered_copy_measured") else "not measured (whole-gene only)"
        return _cell("detected",
                     f"gene expressed (whole-gene); altered copy {altered}",
                     "RNA-seq gene-level expression",
                     rec.get("detail") or "Supp Table S15")
    return _cell("tested_not_detected", "gene not expressed", "RNA-seq gene-level expression",
                 rec.get("detail"))


def _display_cell(rec):
    if not rec:
        return _cell("unknown", "no HLA-peptidomics result provided", "HLA peptidomics (LC-MS/MS)", None)
    if rec.get("displayed"):
        return _cell("detected", f"displayed on {rec.get('hla_class', 'HLA')}",
                     "HLA peptidomics (LC-MS/MS) of the tumor cells", rec.get("detail"))
    if rec.get("predicted_binding") and not rec.get("displayed"):
        return _cell("predicted", f"predicted binder ({rec['predicted_binding']}); not observed on HLA",
                     "NetMHCpan binding prediction (not a measured display)", rec.get("detail"))
    return _cell("tested_not_detected", "not identified in the HLA peptidome",
                 "HLA peptidomics (LC-MS/MS)", rec.get("detail"))


def peptide_response_state(value):
    """Map a reported peptide IFNg result to a state. A NEGATIVE peptide test is NEVER reactive."""
    if value in ("positive", "positive_mutant_only", "reactive"):
        return "detected"
    if value in ("tested_negative", "negative", "not_detected"):
        return "tested_not_detected"
    return "unknown"


def _peptide_cell(rec):
    if not rec or "peptide_ifn_gamma" not in rec:
        return _cell("unknown", "peptide T-cell assay not provided", "IFNgamma release to pulsed peptide", None)
    st = peptide_response_state(rec.get("peptide_ifn_gamma"))
    tet = rec.get("tetramer_pct")
    if st == "detected":
        extra = f"; {tet}% tetramer+" if tet is not None else ""
        result = f"peptide-specific IFNgamma+ (mutant only){extra}"
    elif st == "tested_not_detected":
        result = "tested; no detectable IFNgamma response (not reactive)"
    else:
        result = "peptide T-cell response unknown"
    return _cell(st, result, "IFNgamma release, TILs + peptide-pulsed B cells (mutant vs WT)",
                 rec.get("detail"))


def _recognition_cell(rec):
    if not rec:
        return _cell("unknown", "autologous-recognition assay not provided",
                     "4-1BB activation on coculture with autologous tumor", None)
    mfi = rec.get("autologous_4_1BB_mfi")
    if mfi is not None:
        return _cell("detected", f"activated on autologous tumor coculture (4-1BB MFI {mfi})",
                     "4-1BB activation after coculture with the patient's own tumor cells", rec.get("detail"))
    # peptide reactivity alone does NOT establish autologous-tumor recognition
    return _cell("unknown", "autologous-tumor recognition not tested for this candidate",
                 "4-1BB activation on coculture with autologous tumor", rec.get("detail"))


def _killing_cell(cid, killing_groups):
    for g in killing_groups:
        if cid in g.get("members", []):
            dom = g.get("dominant_member")
            tag = " (dominant member)" if dom == cid else ""
            return _cell("group",
                         f"group-level killing of autologous tumor by the '{g.get('group_id')}' TIL population{tag}",
                         "fluorescence-based killing of autologous tumor cells (measured for a mixed TIL group)",
                         g.get("note") or g.get("result"))
    return _cell("unknown", "not attributable to this candidate (no individual killing measurement)",
                 "fluorescence-based killing of autologous tumor cells", None)


# ---------------------------------------------------------------- matrix
def build_matrix(case):
    """One row per candidate, five evidence columns, each a 3-state cell with result/what/source.
    Group-level killing is also returned once at group level (killing_groups)."""
    kg = case.get("killing_groups", [])
    rows = []
    for c in case["candidates"]:
        cid = c["candidate_id"]
        rows.append(OrderedDict([
            ("candidate_id", cid),
            ("rna", _rna_cell(c.get("rna"))),
            ("hla_display", _display_cell(c.get("display"))),
            ("peptide_tcell", _peptide_cell(c.get("tcell"))),
            ("autologous_recognition", _recognition_cell(c.get("tcell"))),
            ("killing", _killing_cell(cid, kg)),
        ]))
    partial = sorted(set(("rna", "hla_display", "tcell")) - set(case.get("inputs_present", [])))
    return OrderedDict([
        ("format", "qhl-display-recognition-matrix/1"),
        ("case_id", case["case_id"]),
        ("retrospective_reconstruction", True),
        ("source", case["source"]),
        ("patient", case.get("patient")),
        ("specimen", case.get("specimen")),
        ("specimen_type", case.get("specimen_type")),
        ("inputs_present", case.get("inputs_present", [])),
        ("missing_inputs", partial),
        ("partial", bool(partial)),
        ("columns", [OrderedDict([("key", k), ("label", COLUMN_LABELS[k])]) for k in COLUMNS]),
        ("rows", rows),
        ("killing_groups", kg),
        ("dropped_records", case.get("dropped_records", [])),
        ("notes", OrderedDict([
            ("rna_level", "RNA-seq reports whole-gene expression; altered-copy expression is claimed only "
                          "when the source measures it."),
            ("specimen", "Recognition and killing were measured on the 12T patient-derived cell line, not a "
                         "fresh biopsy."),
            ("killing", "Killing was measured for a mixed (neoantigen-enriched) TIL group; it is shown once at "
                        "group level and attributed to individual candidates only where the study supports it."),
            ("display_vs_recognition", "Display and recognition can disagree: a peptide can be displayed on HLA "
                                       "yet elicit no detectable T-cell response."),
        ])),
        ("research_use_only", "Retrospective reconstruction of published measurements; not a treatment "
                              "recommendation. Kept separate from patient-level prediction accuracy."),
    ])


def build_bundled_matrix():
    return build_matrix(assemble_case(bundled_inputs(), expected_patient="12", expected_specimen="12T"))


# ---------------------------------------------------------------- verification vs reference
def _ref_state(ref_cell):
    return ref_cell.get("state")


def verify(matrix=None, reference=None):
    """Compare the matrix (built from the inputs) against the hand-made reference table, cell by cell.
    Returns (ok, rows, disagreements). States must match; the reference is the ground truth."""
    matrix = matrix or build_bundled_matrix()
    reference = reference or _load(REFERENCE_PATH)
    ref_by_id = {c["candidate_id"]: c for c in reference["candidates"]}
    rows = []
    disagreements = []
    for row in matrix["rows"]:
        cid = row["candidate_id"]
        ref = ref_by_id.get(cid)
        if ref is None:
            disagreements.append(OrderedDict([("candidate_id", cid), ("column", "*"),
                                              ("reason", "candidate missing from reference")]))
            continue
        for col in COLUMNS:
            got = row[col]["state"]
            want = _ref_state(ref[col])
            ok = (got == want)
            rows.append(OrderedDict([("candidate_id", cid), ("column", col),
                                     ("reference", want), ("matrix", got), ("agree", ok)]))
            if not ok:
                disagreements.append(OrderedDict([("candidate_id", cid), ("column", col),
                                                  ("reference", want), ("matrix", got)]))
    # headline checks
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
def ablation_no_display():
    """Remove the HLA-display input entirely: every display claim must become 'unknown'."""
    case = assemble_case(load_inputs(RNA_PATH, None, TCELL_PATH), expected_patient="12", expected_specimen="12T")
    m = build_matrix(case)
    bad = [r["candidate_id"] for r in m["rows"] if r["hla_display"]["state"] != "unknown"]
    return OrderedDict([("ablation", "remove_display_evidence"),
                        ("expected", "every HLA-display cell is 'unknown'"),
                        ("withdrawn_ok", not bad),
                        ("offenders", bad),
                        ("matrix", m)])


def ablation_peptide_only_for_tumor():
    """Substitute a peptide-only assay for the autologous-tumor assay: drop the 4-1BB autologous
    readout from the T-cell input. Autologous-recognition must fall back to 'unknown' (peptide
    reactivity alone does not establish tumor recognition), while peptide reactivity is unchanged."""
    tc = _load(TCELL_PATH)
    tc = json.loads(json.dumps(tc))  # deep copy
    for rec in tc["records"]:
        rec["autologous_4_1BB_mfi"] = None  # only the peptide assay remains
    inputs = OrderedDict([("rna", _load(RNA_PATH)), ("hla_display", _load(DISPLAY_PATH)), ("tcell", tc)])
    case = assemble_case(inputs, expected_patient="12", expected_specimen="12T")
    m = build_matrix(case)
    rec_states = {r["candidate_id"]: r["autologous_recognition"]["state"] for r in m["rows"]}
    pep_states = {r["candidate_id"]: r["peptide_tcell"]["state"] for r in m["rows"]}
    # recognition withdrawn to unknown everywhere; peptide reactivity preserved for the two reactive ones
    rec_ok = all(v == "unknown" for v in rec_states.values())
    pep_ok = (pep_states.get("MED15_P>S") == "detected" and pep_states.get("NCAPH2_S>Y") == "detected"
              and pep_states.get("TPD52L2_S>L") == "tested_not_detected")
    return OrderedDict([("ablation", "peptide_only_for_tumor_assay"),
                        ("expected", "autologous-recognition becomes 'unknown'; peptide reactivity unchanged"),
                        ("recognition_withdrawn_ok", rec_ok),
                        ("peptide_preserved_ok", pep_ok),
                        ("recognition_states", rec_states),
                        ("peptide_states", pep_states)])


def ablation_mismatched_patient():
    """Give the display input a mismatched patient id. Its records must not merge, so display becomes
    'unknown' for every candidate while RNA and T-cell (correct patient) are unaffected."""
    disp = json.loads(json.dumps(_load(DISPLAY_PATH)))
    disp["patient"] = "999"  # wrong patient
    inputs = OrderedDict([("rna", _load(RNA_PATH)), ("hla_display", disp), ("tcell", _load(TCELL_PATH))])
    case = assemble_case(inputs, expected_patient="12", expected_specimen="12T")
    m = build_matrix(case)
    disp_bad = [r["candidate_id"] for r in m["rows"] if r["hla_display"]["state"] != "unknown"]
    dropped = [d for d in case["dropped_records"] if d["reason"] == "patient_mismatch"]
    pep_ok = any(r["peptide_tcell"]["state"] == "detected" for r in m["rows"])  # correct-patient data intact
    return OrderedDict([("ablation", "mismatched_patient_id"),
                        ("expected", "mismatched display records are dropped; display becomes 'unknown'; "
                                     "correctly-matched RNA/T-cell evidence is unaffected"),
                        ("display_withdrawn_ok", not disp_bad),
                        ("dropped_count", len(dropped)),
                        ("other_evidence_intact_ok", pep_ok),
                        ("offenders", disp_bad)])


def run_ablations():
    a1 = ablation_no_display()
    a2 = ablation_peptide_only_for_tumor()
    a3 = ablation_mismatched_patient()
    ok = (a1["withdrawn_ok"] and a2["recognition_withdrawn_ok"] and a2["peptide_preserved_ok"]
          and a3["display_withdrawn_ok"] and a3["other_evidence_intact_ok"])
    return OrderedDict([("format", "qhl-display-recognition-ablations/1"), ("all_ok", ok),
                        ("remove_display", OrderedDict([(k, a1[k]) for k in ("withdrawn_ok", "offenders")])),
                        ("peptide_only_for_tumor", OrderedDict([(k, a2[k]) for k in
                                                                ("recognition_withdrawn_ok", "peptide_preserved_ok")])),
                        ("mismatched_patient", OrderedDict([(k, a3[k]) for k in
                                                            ("display_withdrawn_ok", "dropped_count",
                                                             "other_evidence_intact_ok")]))])


# ---------------------------------------------------------------- product payload
def product_payload(matrix=None):
    matrix = matrix or build_bundled_matrix()
    ok, _rows, headline, _dis = verify(matrix)
    out = OrderedDict(matrix)
    out["verified_against_reference"] = ok
    out["headline"] = headline
    return out


# ---------------------------------------------------------------- CLI
_SYM = {"detected": "YES", "tested_not_detected": "no (tested)", "unknown": "unknown",
        "predicted": "predicted", "group": "group"}


def _print_matrix(m):
    print(f"Case {m['case_id']}  (patient {m['patient']}, specimen {m['specimen']} / {m['specimen_type']})")
    print(f"Source: {m['source']['citation']}  {m['source']['doi_url']}")
    if m["partial"]:
        print(f"PARTIAL report -- missing inputs: {', '.join(m['missing_inputs'])}")
    print()
    hdr = ["candidate"] + [COLUMN_LABELS[k] for k in COLUMNS]
    print(" | ".join(hdr))
    print("-" * 110)
    for r in m["rows"]:
        cells = [_SYM[r[k]["state"]] for k in COLUMNS]
        print(" | ".join([r["candidate_id"]] + cells))
    print()
    for g in m.get("killing_groups", []):
        print(f"Group killing [{g.get('group_id')}]: members {', '.join(g['members'])} -> {g.get('result')}")
    if m.get("dropped_records"):
        print(f"\nDropped records (not merged): {len(m['dropped_records'])}")
        for d in m["dropped_records"]:
            print(f"  - {d['candidate_id']}: {d['reason']}")


def command_show(args):
    _print_matrix(build_bundled_matrix())
    return 0


def command_import(args):
    inputs = load_inputs(args.rna, args.display, args.tcell)
    if not inputs:
        print("provide at least one of --rna / --display / --tcell")
        return 2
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
        print(f"  {mark}{r['candidate_id']:14s} {r['column']:24s} ref={r['reference']:20s} matrix={r['matrix']}")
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
    p.add_argument("--patient", help="expected coded patient id; records from another patient are dropped")
    p.add_argument("--specimen", help="expected specimen; records from another specimen are dropped")
    p.add_argument("--json", action="store_true")
    sub.add_parser("verify")
    sub.add_parser("ablate")
    args = ap.parse_args(argv)
    return {"show": command_show, "import": command_import,
            "verify": command_verify, "ablate": command_ablate}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
