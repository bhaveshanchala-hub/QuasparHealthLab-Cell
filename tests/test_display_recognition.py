#!/usr/bin/env python3
"""Regression tests for the display-vs-recognition evidence matrix (experiments/display-recognition-1).

The feature answers one question for a published tumor case (12T, Kalaora et al. 2018): which altered
genes were EXPRESSED, which peptides were actually DISPLAYED on HLA, and did the patient's own T cells
RECOGNIZE (and kill) the tumor? Display and recognition can disagree.

Covered here:
  * the matrix built from the three separable inputs agrees with the hand-made reference table on every
    cell and both headlines (helios_display_recognition.verify);
  * the three ablations each withdraw exactly the unsupported claim:
      - remove the HLA-display input      -> every display cell becomes 'unknown';
      - substitute a peptide-only assay   -> autologous-recognition falls back to 'unknown', peptide
                                             reactivity is unchanged;
      - a mismatched patient id           -> the display records are dropped (not merged), display
                                             becomes 'unknown', the correctly-matched evidence is intact;
  * an RNA-only upload yields a useful PARTIAL report: RNA detected, every other column 'unknown'
    (no fabrication);
  * the teaching case TPD52L2_S>L is displayed on HLA yet has no detectable T-cell response, so its
    recognition and killing are left 'unknown', never asserted;
  * whole-gene RNA expression is reported as such; altered-copy expression is NOT claimed;
  * group-level killing is shown once at group level and attributed to an individual candidate only
    where the study supports it (dominant member), never invented for a candidate outside the group;
  * LOGIC FIX 1 (display module): a NEGATIVE peptide test is never described as reactive;
  * LOGIC FIX 2 (biology module): two binary positives (pre and post) do NOT become an 'increase'
    unless a magnitude rise was actually measured.

CPU-only, stdlib, no network, no prompt text. Run: python tests/test_display_recognition.py
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import helios_display_recognition as hdr  # noqa: E402
import helios_biology as hb  # noqa: E402


def _assert(cond, msg):
    if not cond:
        raise AssertionError(msg)


def _row(matrix, cid):
    return next(r for r in matrix["rows"] if r["candidate_id"] == cid)


# --------------------------------------------------------------- matrix vs reference
def test_matrix_agrees_with_reference_table():
    """Every cell and both headlines of the assembled matrix must match the hand-made reference."""
    ok, rows, headline, disagreements = hdr.verify()
    _assert(ok, f"matrix disagrees with reference: {json.dumps(disagreements)}")
    _assert(len(rows) == 3 * len(hdr.COLUMNS), f"expected 15 cell comparisons, got {len(rows)}")
    _assert(all(r["agree"] for r in rows), "a cell comparison did not agree")
    _assert(headline["displayed"]["agree"], "displayed headline disagrees")
    _assert(headline["peptide_reactive"]["agree"], "peptide-reactive headline disagrees")
    # the three displayed candidates and the two reactive ones are exactly the paper's
    _assert(headline["displayed"]["matrix"] == ["MED15_P>S", "NCAPH2_S>Y", "TPD52L2_S>L"],
            f"displayed set wrong: {headline['displayed']['matrix']}")
    _assert(headline["peptide_reactive"]["matrix"] == ["MED15_P>S", "NCAPH2_S>Y"],
            f"reactive set wrong: {headline['peptide_reactive']['matrix']}")
    print(f"  ok: 15/15 cells + 2 headlines agree; displayed={headline['displayed']['matrix']}, "
          f"reactive={headline['peptide_reactive']['matrix']}")


def test_teaching_case_displayed_but_not_recognized():
    """TPD52L2_S>L: displayed on HLA, but peptide test negative -> recognition and killing unknown.
    This is the case where display and recognition disagree; the feature must not assert recognition."""
    m = hdr.build_bundled_matrix()
    tp = _row(m, "TPD52L2_S>L")
    _assert(tp["hla_display"]["state"] == "detected", "TPD52L2 should be displayed on HLA")
    _assert(tp["peptide_tcell"]["state"] == "tested_not_detected",
            f"TPD52L2 peptide must be tested-but-not-detected, got {tp['peptide_tcell']['state']}")
    _assert("not reactive" in tp["peptide_tcell"]["result"].lower()
            or "no detectable" in tp["peptide_tcell"]["result"].lower(),
            f"negative peptide must be worded as non-reactive: {tp['peptide_tcell']['result']}")
    _assert(tp["autologous_recognition"]["state"] == "unknown",
            "displayed-but-not-reactive candidate must NOT claim autologous recognition")
    _assert(tp["killing"]["state"] == "unknown",
            "displayed-but-not-reactive candidate must NOT claim killing")
    # and the two reactive candidates DO carry recognition + group killing
    for cid in ("MED15_P>S", "NCAPH2_S>Y"):
        r = _row(m, cid)
        _assert(r["peptide_tcell"]["state"] == "detected", f"{cid} should be peptide-reactive")
        _assert(r["autologous_recognition"]["state"] == "detected", f"{cid} should recognize autologous tumor")
        _assert(r["killing"]["state"] == "group", f"{cid} killing should be group-level")
    print("  ok: TPD52L2 displayed yet recognition/killing left unknown; MED15/NCAPH2 recognized")


def test_rna_reports_whole_gene_not_altered_copy():
    """RNA evidence must say whole-gene expression and must NOT claim the altered copy was measured."""
    m = hdr.build_bundled_matrix()
    for cid in ("MED15_P>S", "NCAPH2_S>Y", "TPD52L2_S>L"):
        cell = _row(m, cid)["rna"]
        _assert(cell["state"] == "detected", f"{cid} RNA should be detected (gene expressed)")
        res = cell["result"].lower()
        _assert("whole-gene" in res, f"{cid} RNA must be labelled whole-gene: {cell['result']}")
        _assert("not measured" in res, f"{cid} must not claim altered-copy expression: {cell['result']}")
    _assert("whole-gene" in m["notes"]["rna_level"], "notes must flag the whole-gene vs altered-copy distinction")
    print("  ok: RNA reported as whole-gene; altered-copy expression explicitly not claimed")


def test_killing_is_group_level_not_invented_per_candidate():
    """Killing is a group-level measurement. It attaches only to group members; a candidate outside the
    group gets 'unknown', never an invented individual killing result."""
    m = hdr.build_bundled_matrix()
    _assert(len(m["killing_groups"]) == 1, "expected one killing group")
    g = m["killing_groups"][0]
    _assert(g["dominant_member"] == "NCAPH2_S>Y", "dominant member should be NCAPH2")
    med, ncaph2, tp = (_row(m, c) for c in ("MED15_P>S", "NCAPH2_S>Y", "TPD52L2_S>L"))
    _assert(ncaph2["killing"]["state"] == "group" and "dominant" in ncaph2["killing"]["result"],
            "NCAPH2 should be marked the dominant group member")
    _assert(med["killing"]["state"] == "group" and "dominant" not in med["killing"]["result"],
            "MED15 is a group member but not dominant")
    _assert(tp["killing"]["state"] == "unknown"
            and "not attributable" in tp["killing"]["result"].lower(),
            "a non-member candidate must not be given an individual killing result")
    print("  ok: killing attributed at group level; dominant=NCAPH2; non-member left unattributed")


# ------------------------------------------------------------------------- ablations
def test_ablation_remove_display():
    a = hdr.ablation_no_display()
    _assert(a["withdrawn_ok"], f"removing display did not withdraw every display cell: {a['offenders']}")
    print("  ok: remove-display ablation -> every HLA-display cell becomes 'unknown'")


def test_ablation_peptide_only_for_tumor():
    a = hdr.ablation_peptide_only_for_tumor()
    _assert(a["recognition_withdrawn_ok"],
            f"autologous-recognition should fall back to unknown: {a['recognition_states']}")
    _assert(a["peptide_preserved_ok"],
            f"peptide reactivity must be unchanged by the substitution: {a['peptide_states']}")
    print("  ok: peptide-only-for-tumor ablation -> recognition unknown, peptide reactivity preserved")


def test_ablation_mismatched_patient():
    a = hdr.ablation_mismatched_patient()
    _assert(a["display_withdrawn_ok"], f"mismatched display should be dropped: {a['offenders']}")
    _assert(a["dropped_count"] == 3, f"all three display records should be dropped, got {a['dropped_count']}")
    _assert(a["other_evidence_intact_ok"], "correctly-matched RNA/T-cell evidence must survive the mismatch")
    print(f"  ok: mismatched-patient ablation -> {a['dropped_count']} display records dropped, "
          f"other evidence intact")


def test_run_ablations_all_ok():
    res = hdr.run_ablations()
    _assert(res["all_ok"], f"combined ablation gate failed: {json.dumps(res)}")
    print("  ok: run_ablations() all_ok")


# ------------------------------------------------------------------ partial (RNA-only)
def test_rna_only_partial_report():
    """An RNA-only upload yields a partial report: RNA detected, every other column 'unknown'.
    Nothing about display, recognition or killing may be fabricated."""
    case = hdr.assemble_case(hdr.load_inputs(hdr.RNA_PATH, None, None),
                             expected_patient="12", expected_specimen="12T")
    m = hdr.build_matrix(case)
    _assert(m["partial"], "RNA-only matrix must be flagged partial")
    _assert(sorted(m["missing_inputs"]) == ["hla_display", "tcell"],
            f"missing inputs wrong: {m['missing_inputs']}")
    for r in m["rows"]:
        _assert(r["rna"]["state"] == "detected", f"{r['candidate_id']} RNA should be detected")
        for col in ("hla_display", "peptide_tcell", "autologous_recognition", "killing"):
            _assert(r[col]["state"] == "unknown",
                    f"{r['candidate_id']} {col} must be unknown in an RNA-only report, "
                    f"got {r[col]['state']}")
    _assert(not m["killing_groups"], "no killing groups without the T-cell input")
    print("  ok: RNA-only -> partial report, RNA detected, all else unknown (no fabrication)")


# ---------------------------------------------------- logic fix 1: negative peptide != reactive
def test_negative_peptide_is_never_reactive():
    """peptide_response_state maps any negative result to tested_not_detected, never 'detected'."""
    for neg in ("tested_negative", "negative", "not_detected"):
        _assert(hdr.peptide_response_state(neg) == "tested_not_detected",
                f"{neg!r} must map to tested_not_detected")
    for pos in ("positive", "positive_mutant_only", "reactive"):
        _assert(hdr.peptide_response_state(pos) == "detected", f"{pos!r} must map to detected")
    _assert(hdr.peptide_response_state(None) == "unknown", "absent result must be unknown")
    _assert(hdr.peptide_response_state("something_else") == "unknown", "unrecognized result must be unknown")
    # end to end through the cell builder
    cell = hdr._peptide_cell({"peptide_ifn_gamma": "tested_negative"})
    _assert(cell["state"] == "tested_not_detected", "negative peptide cell must be tested_not_detected")
    _assert("reactive" not in cell["result"].lower() or "not reactive" in cell["result"].lower(),
            f"a negative peptide result must not read as reactive: {cell['result']}")
    print("  ok: negative peptide result never rendered as reactive")


# ------------------------------------------- logic fix 2: two binary positives != an increase
def test_two_binary_positives_are_not_an_increase():
    """Pre-positive AND post-positive, with no measured magnitude rise, must classify as
    'pre_existing', NOT 'pre_existing_then_increase'. An explicit measured rise still yields increase."""
    kb, case = hb.load_kb(), hb.load_case()

    def cand(cid):
        return next(c for c in case["candidates"] if c["candidate_id"] == cid)

    # Construct a bare two-positive candidate: positive before AND individually positive after, with
    # NO measured magnitude rise (no increase_measured, no numeric level fields).
    import copy
    base = copy.deepcopy(cand("MELA-01"))
    base["measurements"]["pre_vaccination"] = {"status": "positive", "detail": "detectable before vaccination"}
    base["measurements"]["post_vaccination"] = {"status": "positive", "individually_tested": True,
                                                "pooled_only": False, "detail": "individually positive after"}
    out = hb.classify_candidate_outcome(base)
    _assert(out["endpoint"] == "pre_existing",
            f"two bare binary positives must be pre_existing, got {out['endpoint']}")

    # With an explicit measured rise, it IS an increase.
    base["measurements"]["post_vaccination"]["increase_measured"] = True
    out2 = hb.classify_candidate_outcome(base)
    _assert(out2["endpoint"] == "pre_existing_then_increase",
            f"a measured magnitude rise must yield pre_existing_then_increase, got {out2['endpoint']}")

    # The shipped MELA-04 fixture records a measured increase and must remain an increase example.
    out3 = hb.classify_candidate_outcome(cand("MELA-04"))
    _assert(out3["endpoint"] == "pre_existing_then_increase",
            f"MELA-04 fixture should stay an increase example, got {out3['endpoint']}")
    print(f"  ok: two bare positives -> pre_existing; measured rise -> pre_existing_then_increase; "
          f"MELA-04 -> {out3['endpoint']}")


# -------------------------------------------------------------- product payload shape
def test_product_payload_shape():
    """The payload the workspace consumes carries the verified flag, headline, columns, rows, source
    with a DOI url, and the research-use-only label."""
    p = hdr.product_payload()
    _assert(p["format"] == "qhl-display-recognition-matrix/1", "unexpected matrix format")
    _assert(p["verified_against_reference"] is True, "bundled payload must verify against the reference")
    _assert(p["retrospective_reconstruction"] is True, "payload must be labelled retrospective reconstruction")
    _assert(p["source"]["doi_url"].startswith("https://doi.org/"), "source must carry a DOI url")
    _assert([c["key"] for c in p["columns"]] == hdr.COLUMNS, "columns must be the five evidence columns")
    _assert(len(p["rows"]) == 3, "three candidate rows")
    _assert("headline" in p and "research_use_only" in p, "payload must carry headline + research-use label")
    for r in p["rows"]:
        for col in hdr.COLUMNS:
            cell = r[col]
            for field in ("state", "result", "what_tested", "source"):
                _assert(field in cell, f"{r['candidate_id']}/{col} missing {field}")
            _assert(cell["state"] in hdr.STATES, f"{r['candidate_id']}/{col} bad state {cell['state']}")
    print("  ok: product payload well-formed; verified=True; 5 columns x 3 rows with result/what/source")


def main():
    tests = [
        test_matrix_agrees_with_reference_table,
        test_teaching_case_displayed_but_not_recognized,
        test_rna_reports_whole_gene_not_altered_copy,
        test_killing_is_group_level_not_invented_per_candidate,
        test_ablation_remove_display,
        test_ablation_peptide_only_for_tumor,
        test_ablation_mismatched_patient,
        test_run_ablations_all_ok,
        test_rna_only_partial_report,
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
