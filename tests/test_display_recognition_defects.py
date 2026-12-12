#!/usr/bin/env python3
"""Regression tests for six independently reproduced defects in the display-vs-recognition matrix.

Each test was written to FAIL against commit 0c100c1 and is kept as a permanent regression check:

  D1  a missing or null gene_expressed / displayed field stays UNKNOWN; an explicit false is a tested
      negative and stays distinguishable from a missing measurement;
  D2  incorrectly typed fields (the string "false", the number 1, a string MFI) are REJECTED and reported,
      never coerced into a result;
  D3  a fluorescence reading with a comparator but no documented interpretation is shown as
      measured-but-uninterpreted whatever the numbers are (zero, equal to, below or above the reference);
      a documented call that contradicts its own numbers is flagged, never shown as recognition;
  D4  an upload without source information never inherits the bundled publication (citation, DOI or
      its assay descriptions);
  D5  an uploaded case named 12T never receives the bundled case's verification status;
  D6  reference verification detects altered measurements, source information, specimen identity and
      evidence attribution, not only the categorical states.

The module-level checks run on stdlib only; every fixture is also run through the CLI in a fresh process.
The same fixtures are exercised through the HTTP API in tests/test_workspace.py and through the browser in
the documented walkthrough. Run: python tests/test_display_recognition_defects.py
"""
import copy
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import helios_display_recognition as hdr  # noqa: E402

DEFECTS = ROOT / "experiments" / "display-recognition-1" / "fixtures" / "defects"
MODULE = ROOT / "src" / "helios_display_recognition.py"


def _assert(cond, msg):
    if not cond:
        raise AssertionError(msg)


def _payload(name):
    return hdr.product_payload(hdr.assemble_bundle(json.loads((DEFECTS / f"{name}.json").read_text())))


def _cli(name):
    """Run the fixture through the CLI in a fresh, isolated interpreter and parse the JSON it prints."""
    out = subprocess.run([sys.executable, "-I", str(MODULE), "import", "--bundle",
                          str(DEFECTS / f"{name}.json"), "--json"],
                         capture_output=True, text=True, timeout=120)
    _assert(out.returncode == 0, f"CLI failed for {name}: {out.stderr[-400:]}")
    return json.loads(out.stdout)


def _row(m, cid):
    return next(r for r in m["rows"] if r["candidate_id"] == cid)


def _states(m, col):
    return {r["candidate_id"]: r[col]["state"] for r in m["rows"]}


# ------------------------------------------------------------------ D1
def test_d1_missing_or_null_stays_unknown_and_false_stays_negative():
    for m in (_payload("null_and_missing_fields"), _cli("null_and_missing_fields")):
        rna, disp = _states(m, "rna"), _states(m, "hla_display")
        for cid in ("G_NULL_m", "G_MISSING_m"):
            _assert(rna[cid] == "unknown", f"{cid}: null/missing gene_expressed must be unknown, got {rna[cid]}")
            _assert(disp[cid] == "unknown", f"{cid}: null/missing displayed must be unknown, got {disp[cid]}")
        _assert(rna["G_FALSE_m"] == "tested_not_detected", "explicit gene_expressed=false is a tested negative")
        _assert(disp["G_FALSE_m"] == "tested_not_detected", "explicit displayed=false is a tested negative")
        _assert(rna["G_TRUE_m"] == "detected" and disp["G_TRUE_m"] == "detected", "explicit true is detected")
        # the unknown cell says the value was not reported, it does not say 'not expressed'/'not identified'
        txt = (_row(m, "G_NULL_m")["rna"]["result"] + " " + _row(m, "G_NULL_m")["hla_display"]["result"]).lower()
        _assert("not expressed" not in txt and "not identified" not in txt,
                f"a missing value must not be worded as a negative: {txt}")
    print("  ok D1: null/missing -> unknown; explicit false -> tested-not-detected; true -> detected (module + CLI)")


def test_d1_null_altered_transcript_is_not_a_negative():
    b = json.loads((DEFECTS / "null_and_missing_fields.json").read_text())
    b["rna"]["records"] = [
        {"candidate_id": "A_NULL_m", "gene_expressed": True, "gene_expression_source": "wg",
         "altered_transcript_detected": None},
        {"candidate_id": "A_FALSE_m", "gene_expressed": True, "gene_expression_source": "wg",
         "altered_transcript_detected": False},
    ]
    b["display"]["records"] = []
    m = hdr.assemble_bundle(b)
    null_txt = _row(m, "A_NULL_m")["rna"]["result"].lower()
    false_txt = _row(m, "A_FALSE_m")["rna"]["result"].lower()
    _assert("not tested" in null_txt or "not reported" in null_txt,
            f"a null altered-transcript field must read as not tested/not reported: {null_txt}")
    _assert("tested" in false_txt and "not detected" in false_txt and null_txt != false_txt,
            f"an explicit false altered-transcript must read as tested, not detected: {false_txt}")
    print("  ok D1: altered transcript null (not tested) is worded differently from false (tested, not detected)")


# ------------------------------------------------------------------ D2
def test_d2_string_and_numeric_booleans_are_rejected():
    for m in (_payload("string_boolean"), _cli("string_boolean")):
        disp, rna = _states(m, "hla_display"), _states(m, "rna")
        _assert(disp.get("G_STR_m", "unknown") != "detected",
                'displayed="false" (a string) must never render as displayed')
        _assert(rna.get("G_STR_m", "unknown") != "detected",
                'gene_expressed="false" (a string) must never render as expressed')
        _assert(disp.get("G_NUM_m", "unknown") != "detected", "displayed=1 (a number) must not be coerced to true")
        _assert(disp["G_OK_m"] == "detected" and rna["G_OK_m"] == "detected", "properly typed rows still load")
        bad = [r for r in m["rejected_records"] if r["reason"] == "invalid_field_type"]
        fields = sorted((r["candidate_id"], r["field"]) for r in bad)
        _assert(("G_STR_m", "displayed") in fields and ("G_STR_m", "gene_expressed") in fields
                and ("G_NUM_m", "displayed") in fields,
                f"each badly typed boolean must be reported with its field: {fields}")
        # a string-typed MFI is rejected too, so it cannot be compared or shown as a reading
        _assert(("G_OK_m", "autologous_recognition.mfi") in fields, f"string MFI must be rejected: {fields}")
        _assert(_row(m, "G_OK_m")["autologous_recognition"]["state"] == "unknown",
                "a rejected T-cell record leaves recognition unknown")
    print("  ok D2: string/number booleans and a string MFI are rejected and reported, never coerced (module + CLI)")


def test_d2_unknown_vocabulary_is_rejected_not_silently_unknown():
    b = {"case_id": "C", "patient": "P", "specimen": "S",
         "tcell": {"records": [{"candidate_id": "V_m", "peptide_ifn_gamma": "postive"}]}}
    m = hdr.assemble_bundle(b)
    bad = [r for r in m["rejected_records"] if r["reason"] == "invalid_field_value"]
    _assert(bad and bad[0]["field"] == "peptide_ifn_gamma",
            "a misspelt result value must be reported, not silently read as unknown")
    print("  ok D2: an unrecognised result word is reported for reconciliation")


# ------------------------------------------------------------------ D3
def test_d3_comparator_without_documented_call_is_uninterpreted():
    for m in (_payload("mfi_vs_reference"), _cli("mfi_vs_reference")):
        st = _states(m, "autologous_recognition")
        for cid in ("R_ZERO_m", "R_EQUAL_m", "R_BELOW_m", "R_ABOVE_m"):
            _assert(st[cid] == "measured_uninterpreted",
                    f"{cid}: a reading with a comparator but no documented call must be uninterpreted, got {st[cid]}")
            cell = _row(m, cid)["autologous_recognition"]
            _assert("4800" in cell["result"], f"{cid}: the reference value must be shown: {cell['result']}")
            _assert("activated on" not in cell["result"].lower(), f"{cid}: must not be worded as activated")
        _assert("0" in _row(m, "R_ZERO_m")["autologous_recognition"]["result"], "the raw zero must be shown")
        _assert(st["R_CALLED_m"] == "detected", "a documented call with its basis is detected")
        _assert(st["R_CONTRA_m"] == "conflict",
                f"a documented 'activated' call that does not exceed its own reference must be flagged, got {st['R_CONTRA_m']}")
        _assert(any(c["candidate_id"] == "R_CONTRA_m" for c in m["conflicts"]),
                "the contradictory call must be listed for reconciliation")
    print("  ok D3: zero / equal / below / above with a comparator but no call -> uninterpreted; contradiction flagged")


def test_d3_recognition_eval_requires_documented_call():
    ev = hdr.recognition_eval
    _assert(ev({"mfi": 0, "reference": "ctrl", "reference_mfi": 4800})[0] == "measured_uninterpreted",
            "0 vs reference without a call is uninterpreted")
    _assert(ev({"mfi": 9000, "reference": "ctrl", "reference_mfi": 4800})[0] == "measured_uninterpreted",
            "above reference without a call is still uninterpreted")
    _assert(ev({"mfi": 9000, "call": "activated"})[0] == "measured_uninterpreted",
            "a bare call with no documented basis or source is not a documented interpretation")
    _assert(ev({"mfi": 9000, "reference": "ctrl", "reference_mfi": 4800, "call": "activated",
                "basis": "exceeds control"})[0] == "detected", "documented call -> detected")
    _assert(ev({"mfi": 0, "reference": "ctrl", "reference_mfi": 4800, "call": "not_activated",
                "basis": "below control"})[0] == "tested_not_detected", "documented negative -> tested-not-detected")
    print("  ok D3: recognition_eval needs an explicit, documented call")


# ------------------------------------------------------------------ D4
def test_d4_upload_without_source_inherits_nothing():
    for m in (_payload("no_source"), _cli("no_source")):
        blob = json.dumps(m)
        for leak in ("Kalaora", "10.1158", "30209080", "PMC6453138", "Oncotarget", "12TIL", "NetMHCpan",
                     "neoantigen-enriched"):
            _assert(leak not in blob, f"an upload without a source must not contain {leak!r}")
        _assert(not (m["source"] or {}).get("citation"), f"no citation may be invented: {m['source']}")
        _assert(m["source_declared"] is False, "the payload must say the source was not declared")
        cell = _row(m, "N1_m")["hla_display"]
        _assert(cell["state"] == "detected" and not cell["sources"], "the cell is shown with no invented source")
    print("  ok D4: an upload with no source shows 'no source declared' and inherits no publication or assay text")


def test_d4_cli_prints_no_inherited_citation():
    out = subprocess.run([sys.executable, "-I", str(MODULE), "import", "--bundle", str(DEFECTS / "no_source.json")],
                         capture_output=True, text=True, timeout=120)
    _assert(out.returncode == 0, out.stderr[-300:])
    _assert("Kalaora" not in out.stdout and "doi.org" not in out.stdout, f"CLI table leaked a citation: {out.stdout[:300]}")
    _assert("no source declared" in out.stdout.lower(), "CLI table must say no source was declared")
    print("  ok D4: CLI table prints 'no source declared'")


# ------------------------------------------------------------------ D5
def test_d5_uploaded_case_named_12t_is_never_verified():
    for m in (_payload("uploaded_12T_lookalike"), _cli("uploaded_12T_lookalike")):
        _assert(m["case_id"] == "12T", "the upload keeps the id it declared")
        _assert(m["verified_against_reference"] is None,
                f"an uploaded case must never be verified because its id matches: {m['verified_against_reference']}")
        _assert(m["headline"] is None, "an uploaded case gets no bundled headline")
        _assert(m["origin"] == "upload", f"origin must be 'upload', got {m.get('origin')}")
        _assert("Kalaora" not in json.dumps(m), "the lookalike upload must not carry the bundled citation")
    b = hdr.product_payload()
    _assert(b["origin"] == "bundled_published_case" and b["verified_against_reference"] is True,
            "the bundled case is still verified")
    print("  ok D5: an uploaded '12T' is origin=upload, unverified, uncited; the bundled 12T is still verified")


def test_d5_upload_cannot_claim_bundled_origin():
    b = json.loads((DEFECTS / "uploaded_12T_lookalike.json").read_text())
    b["origin"] = "bundled_published_case"
    b["verified_against_reference"] = True
    m = hdr.product_payload(hdr.assemble_bundle(b))
    _assert(m["origin"] == "upload" and m["verified_against_reference"] is None,
            "origin and verification are set by the code path, never read from the upload")
    print("  ok D5: an upload cannot declare itself bundled or verified")


# ------------------------------------------------------------------ D6
def _verify_after(mutate):
    case = hdr._case_from(mutate=mutate)
    ok, _rows, _head, dis = hdr.verify(hdr.build_matrix(case))
    return ok, dis


def test_d6_verification_detects_altered_measurement():
    def m1(inputs):
        inputs["tcell"]["records"][0]["autologous_recognition"]["mfi"] = 8825      # was 8824
    def m2(inputs):
        inputs["tcell"]["records"][1]["tetramer_pct"] = 6.55                       # was 65.5
    def m3(inputs):
        inputs["tcell"]["records"][0]["autologous_recognition"]["reference_mfi"] = 508  # was 5086
    for name, mut in (("MFI 8824->8825", m1), ("tetramer 65.5->6.55", m2), ("reference 5086->508", m3)):
        ok, dis = _verify_after(mut)
        _assert(not ok, f"verification must fail when a measurement is altered ({name})")
        _assert(any(d.get("kind") == "measurement" for d in dis), f"{name}: disagreement must be typed 'measurement': {dis}")
    print("  ok D6: altered MFI, tetramer % and reference value are each detected")


def test_d6_verification_detects_altered_source():
    def m_doi(inputs):
        inputs["hla_display"]["source"]["doi"] = "10.0000/not-the-paper"
        inputs["hla_display"]["source"]["citation"] = "Someone et al. 2031, Another Journal"
    def m_fig(inputs):
        inputs["tcell"]["records"][0]["autologous_recognition"]["source_figure"] = "Fig. 9Z"
    for name, mut in (("display source", m_doi), ("recognition figure", m_fig)):
        ok, dis = _verify_after(mut)
        _assert(not ok, f"verification must fail when source information is altered ({name})")
        _assert(any(d.get("kind") == "source" for d in dis), f"{name}: disagreement must be typed 'source': {dis}")
    print("  ok D6: an altered citation/DOI and an altered figure reference are each detected")


def test_d6_verification_detects_specimen_identity():
    def mut(inputs):
        # a documented sister specimen supplies the T-cell records: every state is unchanged, the specimen is not
        inputs["tcell"]["specimen_relationships"] = [
            {"from": "12T", "to": "12T-XENO", "relationship": "derived_xenograft", "note": "test"}]
        inputs["rna"]["specimen_relationships"] = inputs["tcell"]["specimen_relationships"]
        for rec in inputs["tcell"]["records"]:
            rec["specimen"] = "12T-XENO"
    ok, dis = _verify_after(mut)
    _assert(not ok, "verification must fail when the specimen that supplied the evidence differs")
    _assert(any(d.get("kind") == "specimen" for d in dis), f"disagreement must be typed 'specimen': {dis}")
    print("  ok D6: evidence supplied by a different (even documented) specimen is detected")


def test_d6_verification_detects_attribution():
    def mut(inputs):
        inputs["tcell"]["killing_groups"][0]["most_abundant_member"] = "MED15_P>S"   # was NCAPH2_S>Y
    ok, dis = _verify_after(mut)
    _assert(not ok, "verification must fail when evidence attribution changes")
    _assert(any(d.get("kind") == "attribution" for d in dis), f"disagreement must be typed 'attribution': {dis}")

    def mut2(inputs):
        inputs["tcell"]["killing_groups"][0]["individual_share_measured"] = True
    ok2, dis2 = _verify_after(mut2)
    _assert(not ok2 and any(d.get("kind") == "attribution" for d in dis2),
            "claiming an individual killing share was measured must be detected")
    print("  ok D6: a changed most-abundant member and a claimed individual share are each detected")


def test_d6_unmodified_bundle_still_verifies_and_reports_kinds():
    ok, rows, _head, dis = hdr.verify()
    _assert(ok and not dis, f"the unmodified bundled case must verify: {dis}")
    kinds = {r.get("kind") for r in rows}
    _assert({"state", "measurement", "source", "specimen", "attribution"} <= kinds,
            f"verification must compare every kind, compared only: {sorted(k for k in kinds if k)}")
    print(f"  ok D6: unmodified bundle verifies on {len(rows)} comparisons across {len(kinds)} kinds")


def main():
    tests = [
        test_d1_missing_or_null_stays_unknown_and_false_stays_negative,
        test_d1_null_altered_transcript_is_not_a_negative,
        test_d2_string_and_numeric_booleans_are_rejected,
        test_d2_unknown_vocabulary_is_rejected_not_silently_unknown,
        test_d3_comparator_without_documented_call_is_uninterpreted,
        test_d3_recognition_eval_requires_documented_call,
        test_d4_upload_without_source_inherits_nothing,
        test_d4_cli_prints_no_inherited_citation,
        test_d5_uploaded_case_named_12t_is_never_verified,
        test_d5_upload_cannot_claim_bundled_origin,
        test_d6_verification_detects_altered_measurement,
        test_d6_verification_detects_altered_source,
        test_d6_verification_detects_specimen_identity,
        test_d6_verification_detects_attribution,
        test_d6_unmodified_bundle_still_verifies_and_reports_kinds,
    ]
    failed = []
    for t in tests:
        print(f"- {t.__name__}")
        try:
            t()
        except Exception as exc:  # report every defect, do not stop at the first
            failed.append(t.__name__)
            print(f"  FAIL: {type(exc).__name__}: {str(exc)[:300]}")
    if failed:
        print(f"\n{len(failed)} of {len(tests)} defect tests FAILED: {', '.join(failed)}")
        return 1
    print(f"\nAll {len(tests)} defect regression tests passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
