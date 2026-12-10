#!/usr/bin/env python3
"""Regression tests for the display-vs-recognition evidence matrix (experiments/display-recognition-1).

The feature answers one question for a tumor case and makes every displayed conclusion traceable to the
right coded patient, specimen and assay -- including when the honest answer is "we don't know".

Covered here:
  Binding / provenance (a researcher can trace every cell):
    * the bundled 12T matrix agrees with the hand-made reference on every cell and both headlines;
    * every bundled cell is tagged with the specimen (12T) that supplied it;
    * a shared candidate id ALONE never transfers evidence across patients (fixture);
    * two specimens from one patient: a DOCUMENTED biopsy<->cell-line relationship is accepted and each
      cell shows its specimen, while an UNDECLARED specimen is rejected (fixture);
    * a foreign killing group is rejected and a foreign group member is dropped (fixture);
    * duplicate records that disagree become a CONFLICT and are reported; identical ones deduplicate (fixture);
    * each upload keeps its own case id and source -- nothing from 12T carries over.
  Scientific interpretation:
    * TPD52L2_S>L is displayed yet not recognized (recognition + killing left unknown);
    * recognition needs a documented interpretation: a raw MFI alone is measured-but-not-interpreted,
      never 'detected' (fixture + ablation); a documented zero is a negative, a bare zero is not;
    * killing stays group-level; the individual share is not measured and abundance is not a killing share;
    * RNA: whole-gene vs altered-transcript-detected are distinguished; MED15/TPD52L2 carry the 2016
      altered-transcript source, NCAPH2 is whole-gene only;
    * a missing measurement stays unknown; an RNA-only upload is a partial report;
    * the two earlier logic fixes still hold (negative peptide never reactive; two binary positives are
      not an increase).

CPU-only, stdlib, no network, no prompt text. Run: python tests/test_display_recognition.py
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import helios_display_recognition as hdr  # noqa: E402
import helios_biology as hb  # noqa: E402

FIX = ROOT / "experiments" / "display-recognition-1" / "fixtures"


def _assert(cond, msg):
    if not cond:
        raise AssertionError(msg)


def _row(matrix, cid):
    return next(r for r in matrix["rows"] if r["candidate_id"] == cid)


def _bundle(name):
    return hdr.assemble_bundle(json.loads((FIX / f"{name}.json").read_text()))


# ---------------------------------------------------------- matrix vs reference
def test_matrix_agrees_with_reference_table():
    ok, rows, headline, disagreements = hdr.verify()
    _assert(ok, f"matrix disagrees with reference: {json.dumps(disagreements)}")
    state_rows = [r for r in rows if r["kind"] == "state"]
    _assert(len(state_rows) == 3 * len(hdr.COLUMNS), f"expected 15 state comparisons, got {len(state_rows)}")
    _assert(len(rows) > len(state_rows), "measurements, sources, specimens and attribution are compared too")
    _assert(headline["displayed"]["matrix"] == ["MED15_P>S", "NCAPH2_S>Y", "TPD52L2_S>L"], "displayed set wrong")
    _assert(headline["peptide_reactive"]["matrix"] == ["MED15_P>S", "NCAPH2_S>Y"], "reactive set wrong")
    print("  ok: 15/15 states (+ measurements, sources, specimens, attribution) + 2 headlines agree with the reference")


def test_every_bundled_cell_has_specimen_provenance():
    m = hdr.build_bundled_matrix()
    for r in m["rows"]:
        for col in ("rna", "hla_display", "peptide_tcell", "autologous_recognition"):
            cell = r[col]
            if cell["state"] in ("detected", "tested_not_detected"):
                _assert(cell["specimen"] == "12T",
                        f"{r['candidate_id']}/{col} should be tagged specimen 12T, got {cell['specimen']}")
    print("  ok: every measured cell is bound to specimen 12T")


# ------------------------------------------------------ scientific interpretation
def test_teaching_case_displayed_but_not_recognized():
    m = hdr.build_bundled_matrix()
    tp = _row(m, "TPD52L2_S>L")
    _assert(tp["hla_display"]["state"] == "detected", "TPD52L2 should be displayed")
    _assert(tp["peptide_tcell"]["state"] == "tested_not_detected", "TPD52L2 peptide should be tested-not-detected")
    _assert(tp["autologous_recognition"]["state"] == "unknown", "TPD52L2 recognition must be unknown")
    _assert(tp["killing"]["state"] == "unknown", "TPD52L2 killing must be unknown")
    print("  ok: TPD52L2 displayed yet recognition/killing unknown")


def test_recognition_requires_documented_interpretation():
    # bundled 12T: documented comparison -> detected, and the comparison is shown
    m = hdr.build_bundled_matrix()
    med = _row(m, "MED15_P>S")["autologous_recognition"]
    _assert(med["state"] == "detected", "MED15 recognition should be detected (documented comparison)")
    _assert("5086" in med["result"] and "8824" in med["result"],
            f"recognition result must show the raw value and the comparison: {med['result']}")
    # a raw MFI with no interpretation is measured-but-not-interpreted, never detected
    st, _f = hdr.recognition_eval({"assay": "4-1BB", "mfi": 9000})
    _assert(st == "measured_uninterpreted", f"raw MFI alone must be measured_uninterpreted, got {st}")
    st2, _f2 = hdr.recognition_eval({"assay": "4-1BB", "mfi": 9000, "reference": "ctrl",
                                     "reference_mfi": 5000, "call": "activated",
                                     "basis": "exceeds the control (assay sheet)"})
    _assert(st2 == "detected", "a documented comparison must be detected")
    print("  ok: raw MFI alone is measured-but-not-interpreted; a documented comparison is detected")


def test_killing_is_group_level_abundance_not_share():
    m = hdr.build_bundled_matrix()
    g = m["killing_groups"][0]
    _assert(g.get("individual_share_measured") is False, "individual killing share must be marked not measured")
    for cid in ("MED15_P>S", "NCAPH2_S>Y"):
        cell = _row(m, cid)["killing"]
        _assert(cell["state"] == "group", f"{cid} killing should be group-level")
        _assert("not measured" in cell["result"].lower(),
                f"{cid} killing must say individual share not measured: {cell['result']}")
    nc = _row(m, "NCAPH2_S>Y")["killing"]["result"].lower()
    _assert("abundance" in nc and "not a measured killing share" in nc,
            f"NCAPH2 killing must separate abundance from killing share: {nc}")
    # the word 'dominant' must NOT appear in any killing cell (no dominant-in-killing claim)
    for cid in ("MED15_P>S", "NCAPH2_S>Y", "TPD52L2_S>L"):
        _assert("dominant" not in _row(m, cid)["killing"]["result"].lower(),
                f"{cid} killing must not claim a dominant killer")
    print("  ok: killing is group-level; individual share not measured; abundance != killing share")


def test_rna_two_sources_altered_transcript_vs_whole_gene():
    m = hdr.build_bundled_matrix()
    for cid in ("MED15_P>S", "TPD52L2_S>L"):
        cell = _row(m, cid)["rna"]
        _assert("altered (mutant) transcript detected" in cell["result"], f"{cid} should report altered transcript")
        joined = " ".join(cell["sources"])
        _assert("2016" in joined or "Oncotarget" in joined, f"{cid} must cite the 2016 altered-transcript source")
        _assert("whole-gene" in cell["result"] and "abundance not quantified" in cell["result"],
                f"{cid} must keep whole-gene vs altered-copy distinction")
    nc = _row(m, "NCAPH2_S>Y")["rna"]
    _assert("not tested or not reported" in nc["result"], "NCAPH2 altered transcript was not tested (whole-gene only)")
    _assert(nc["measurements"]["altered_transcript_detected"] is None, "not tested is null, never false")
    _assert(not any("2016" in s or "Oncotarget" in s for s in nc["sources"]),
            "NCAPH2 must not cite the 2016 study (it is not in it)")
    print("  ok: MED15/TPD52L2 carry altered-transcript (2016); NCAPH2 whole-gene only; copy not quantified")


# ----------------------------------------------------- binding / provenance (fixtures)
def test_shared_candidate_id_never_transfers_across_patients():
    m = _bundle("two_patients_shared_id")
    g1 = _row(m, "GENE1_m")
    _assert(g1["hla_display"]["state"] == "unknown",
            "a different patient's display must NOT transfer to GENE1_m")
    _assert(g1["rna"]["state"] == "detected", "GENE1_m RNA (correct patient) should stand")
    _assert(_row(m, "GENE2_m")["hla_display"]["state"] == "detected", "GENE2_m (correct patient) displayed")
    rej = [r for r in m["rejected_records"] if r["reason"] == "patient_mismatch"]
    _assert(len(rej) == 1, f"expected 1 patient-mismatch rejection, got {len(rej)}")
    print("  ok: shared candidate id does not transfer a different patient's evidence")


def test_two_specimens_documented_relationship_and_undeclared_rejected():
    m = _bundle("two_specimens_one_patient")
    g1 = _row(m, "GENE1_m")
    _assert(g1["rna"]["specimen"] == "S-BIOPSY", f"RNA should be tagged the biopsy, got {g1['rna']['specimen']}")
    _assert(g1["hla_display"]["specimen"] == "S-CELLLINE",
            f"display should be tagged the cell line, got {g1['hla_display']['specimen']}")
    rej = [r for r in m["rejected_records"] if r["reason"] == "specimen_not_in_case"]
    _assert(len(rej) == 1, "the undeclared specimen record must be rejected")
    linked = [a for a in m["accepted_specimens"] if a.get("relationship") == "derived_cell_line"]
    _assert(linked, "the documented biopsy->cell-line relationship must be recorded")
    print("  ok: documented biopsy/cell-line specimens both accepted and tagged; undeclared specimen rejected")


def test_foreign_killing_group_and_member_rejected():
    m = _bundle("foreign_killing_group")
    _assert(_row(m, "GENE2_m")["killing"]["state"] == "unknown",
            "GENE2_m (only in the foreign group) must get no killing")
    reasons = {g["reason"] for g in m["foreign_groups"]}
    _assert("foreign_group" in reasons, "the other-specimen group must be flagged foreign_group")
    _assert("foreign_members" in reasons, "the ghost member must be flagged foreign_members")
    # the valid group kept GENE1_m only
    kg = m["killing_groups"]
    _assert(kg and kg[0]["members"] == ["GENE1_m"], "the mixed group must keep only the real member")
    print("  ok: foreign-specimen group rejected; foreign member dropped; no unearned killing")


def test_duplicate_conflict_vs_dedup():
    m = _bundle("duplicate_conflict")
    _assert(_row(m, "GENEC_m")["hla_display"]["state"] == "conflict", "disagreeing duplicates must be a conflict")
    _assert(_row(m, "GENED_m")["hla_display"]["state"] == "detected", "identical duplicates deduplicate to detected")
    conf = [c for c in m["conflicts"] if c["candidate_id"] == "GENEC_m"]
    _assert(conf and set(conf[0]["values"]) == {"displayed", "not displayed"}, "the conflict must be reported with both values")
    print("  ok: conflicting duplicates -> conflict (reported); identical duplicates -> deduped")


def test_missing_and_zero_readings():
    m = _bundle("missing_and_zero")
    e = _row(m, "GENEE_m")
    _assert(e["autologous_recognition"]["state"] == "measured_uninterpreted",
            "a raw MFI of 0 with no interpretation is measured-but-not-interpreted")
    _assert("0" in e["autologous_recognition"]["result"], "the raw zero value must be shown")
    _assert(e["peptide_tcell"]["state"] == "unknown", "a missing peptide result stays unknown")
    f = _row(m, "GENEF_m")
    _assert(f["autologous_recognition"]["state"] == "tested_not_detected",
            "a documented zero (non-activation vs control) is a negative")
    print("  ok: raw 0 is uninterpreted; documented 0 is negative; missing stays unknown")


def test_upload_keeps_its_own_identity_no_12t_carryover():
    m = hdr.product_payload(_bundle("upload_incomplete"))
    _assert(m["case_id"] == "UP-1", "the upload must keep its own case id")
    _assert(m["verified_against_reference"] is None, "an uploaded case is not verified against the 12T reference")
    _assert(m["headline"] is None, "an uploaded case gets no 12T headline")
    blob = json.dumps(m)
    _assert("Kalaora" not in blob and "12T" not in blob and "10.1158" not in blob,
            "no 12T value, citation or DOI may leak into an uploaded case")
    # honest spread of states on an incomplete case
    _assert(_row(m, "GENEB_m")["autologous_recognition"]["state"] == "measured_uninterpreted",
            "GENEB recognition is a raw number -> measured_uninterpreted")
    _assert(_row(m, "GENEC_m")["rna"]["state"] == "unknown", "GENEC has no RNA -> unknown")
    _assert(all(r["killing"]["state"] == "unknown" for r in m["rows"]), "no killing assay -> killing unknown")
    print("  ok: uploaded case UP-1 keeps its own identity; no 12T carryover; honest incomplete states")


def test_rna_only_partial_report():
    inputs = hdr.load_inputs(hdr.RNA_PATH, None, None)
    hdr._inject_rna_sources(inputs)
    case = hdr.assemble_case(inputs, expected_patient="12", expected_specimen="12T")
    m = hdr.build_matrix(case)
    _assert(m["partial"], "RNA-only must be a partial report")
    for r in m["rows"]:
        _assert(r["rna"]["state"] == "detected", f"{r['candidate_id']} RNA detected")
        for col in ("hla_display", "peptide_tcell", "autologous_recognition", "killing"):
            _assert(r[col]["state"] == "unknown", f"{r['candidate_id']} {col} must be unknown in RNA-only")
    print("  ok: RNA-only -> partial report, all else unknown")


def test_import_refused_without_patient_or_case_id():
    for bad in ({"display": {"records": [{"candidate_id": "X", "displayed": True}]}},):
        try:
            hdr.assemble_bundle(bad)
            raise AssertionError("expected ImportRefused for a bundle with no patient/case_id")
        except hdr.ImportRefused:
            pass
    print("  ok: an upload with no patient / case id is refused, not guessed")


# ----------------------------------------------------------------- ablations
def test_run_ablations_all_ok():
    res = hdr.run_ablations()
    _assert(res["all_ok"], f"ablation gate failed: {json.dumps(res)}")
    for key in ("remove_display", "peptide_only_for_tumor", "mfi_only_no_interpretation",
                "mismatched_patient", "foreign_killing_group"):
        _assert(key in res, f"ablation {key} missing")
    print("  ok: all five ablations pass (incl. mfi-only-no-interpretation and foreign-killing-group)")


# -------------------------------------------------- earlier logic fixes (still hold)
def test_negative_peptide_is_never_reactive():
    for neg in ("tested_negative", "negative", "not_detected"):
        _assert(hdr.peptide_response_state(neg) == "tested_not_detected", f"{neg!r} must be tested_not_detected")
    for pos in ("positive", "positive_mutant_only", "reactive"):
        _assert(hdr.peptide_response_state(pos) == "detected", f"{pos!r} must be detected")
    print("  ok: negative peptide result never rendered as reactive")


def test_two_binary_positives_are_not_an_increase():
    import copy
    case = hb.load_case()
    base = copy.deepcopy(next(c for c in case["candidates"] if c["candidate_id"] == "MELA-01"))
    base["measurements"]["pre_vaccination"] = {"status": "positive", "detail": "detectable before"}
    base["measurements"]["post_vaccination"] = {"status": "positive", "individually_tested": True,
                                                "pooled_only": False, "detail": "individually positive after"}
    _assert(hb.classify_candidate_outcome(base)["endpoint"] == "pre_existing",
            "two bare binary positives must be pre_existing")
    base["measurements"]["post_vaccination"]["increase_measured"] = True
    _assert(hb.classify_candidate_outcome(base)["endpoint"] == "pre_existing_then_increase",
            "a measured rise must be pre_existing_then_increase")
    print("  ok: two bare positives -> pre_existing; measured rise -> increase")


def test_product_payload_shape():
    p = hdr.product_payload()
    _assert(p["format"] == hdr.FORMAT, "unexpected matrix format")
    _assert(p["verified_against_reference"] is True, "bundled 12T must verify")
    _assert([c["key"] for c in p["columns"]] == hdr.COLUMNS, "five evidence columns")
    for r in p["rows"]:
        for col in hdr.COLUMNS:
            for field in ("state", "result", "what_tested", "sources", "specimens"):
                _assert(field in r[col], f"{r['candidate_id']}/{col} missing {field}")
            _assert(r[col]["state"] in hdr.STATES, f"bad state {r[col]['state']}")
    print("  ok: product payload well-formed; verified=True; cells carry state/result/sources/specimens")


def main():
    tests = [
        test_matrix_agrees_with_reference_table,
        test_every_bundled_cell_has_specimen_provenance,
        test_teaching_case_displayed_but_not_recognized,
        test_recognition_requires_documented_interpretation,
        test_killing_is_group_level_abundance_not_share,
        test_rna_two_sources_altered_transcript_vs_whole_gene,
        test_shared_candidate_id_never_transfers_across_patients,
        test_two_specimens_documented_relationship_and_undeclared_rejected,
        test_foreign_killing_group_and_member_rejected,
        test_duplicate_conflict_vs_dedup,
        test_missing_and_zero_readings,
        test_upload_keeps_its_own_identity_no_12t_carryover,
        test_rna_only_partial_report,
        test_import_refused_without_patient_or_case_id,
        test_run_ablations_all_ok,
        test_negative_peptide_is_never_reactive,
        test_two_binary_positives_are_not_an_increase,
        test_product_payload_shape,
    ]
    for t in tests:
        print(f"- {t.__name__}")
        t()
    print(f"\nAll {len(tests)} display_recognition tests passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
