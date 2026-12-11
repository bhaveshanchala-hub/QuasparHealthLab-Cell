#!/usr/bin/env python3
"""Checks for the further published coded cases and their independent comparison.

Three published cases from different studies and cancer types (4095 colorectal, 4136 breast, Mel15
melanoma) are reconstructed with the display-vs-recognition evidence framework. A separate reader made a
reference table for each from the publication alone, without seeing the case bundle. These tests keep the
separation and the honesty rules in place:

  * the independent reference is a different artifact from the regression lock, and says so;
  * every first-pass difference is preserved, one by one, with a ruling;
  * a measurement the paper does not report stays UNKNOWN (never a tested negative, never a result);
  * no peptide sequence and no quotation from the papers is stored;
  * nothing here is described as predictive validation.

Stdlib only. Run: python tests/test_published_cases.py
"""
import copy
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import helios_display_recognition as dr  # noqa: E402

PUB = ROOT / "experiments" / "display-recognition-1" / "published"
NEW = ["4095", "4136", "Mel15"]
REPORT = PUB / "independent-comparison.json"


def _load(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def test_four_published_cases_from_different_studies_and_cancer_types():
    cases = dr.published_cases()
    assert list(cases)[0] == dr.CASE_ID and set(NEW) <= set(cases), list(cases)
    dois = {k: dr.build_published_matrix(k)["source"]["doi"] for k in cases}
    assert len(set(dois.values())) == len(dois), f"cases must come from different publications: {dois}"
    types = {cases[k]["cancer_type"] for k in NEW}
    assert len(types) == 3, types


def test_every_case_renders_without_rejected_or_foreign_records():
    for k in NEW:
        m = dr.build_published_matrix(k)
        assert m["origin"] == "bundled_published_case" and m["retrospective_reconstruction"] is True
        assert not m["rejected_records"] and not m["foreign_groups"], k
        assert m["rows"], k


def test_unreported_measurements_stay_unknown():
    # None of the three papers reports a killing assay against the patient's own tumour cells.
    for k in NEW:
        for r in dr.build_published_matrix(k)["rows"]:
            assert r["killing"]["state"] == "unknown", (k, r["candidate_id"], r["killing"]["state"])
    # 4095 and 4136 used peptide-pulsed or transfected antigen-presenting cells only: no HLA elution and no
    # assay against the patient's tumour, so display is never 'detected' and recognition stays unknown.
    for k in ("4095", "4136"):
        for r in dr.build_published_matrix(k)["rows"]:
            assert r["hla_display"]["state"] in ("unknown", "predicted"), (k, r["candidate_id"])
            assert r["autologous_recognition"]["state"] == "unknown", (k, r["candidate_id"])
    # Mel15: only SYTL4 was tested against the patient's own tumour material.
    rows = {r["candidate_id"]: r for r in dr.build_published_matrix("Mel15")["rows"]}
    assert rows["SYTL4_S363F"]["autologous_recognition"]["state"] == "detected"
    for cid, r in rows.items():
        if cid != "SYTL4_S363F":
            assert r["autologous_recognition"]["state"] == "unknown", (cid, r["autologous_recognition"]["state"])
            assert r["rna"]["state"] == "unknown", cid


def test_first_pass_over_call_would_be_caught_again():
    """The first Mel15 bundle entered a tested negative for recognition of own tumour from an experiment on
    peptide-pulsed target cells. Re-introducing that record must show up as a difference from the
    independent reader."""
    bundle = _load(PUB / "Mel15" / "bundle.json")
    bad = copy.deepcopy(bundle)
    for rec in bad["tcell"]["records"]:
        if rec["candidate_id"] == "AKAP6_M1482I" and rec.get("specimen") == "resection_day792_796":
            rec["autologous_recognition"] = {"assay": "expanded TIL vs peptide-pulsed target cells",
                                             "call": "no_recognition", "source_figure": "Fig. 6g"}
    inputs = dr.inputs_from_bundle(bad)
    dr._inject_rna_sources(inputs)
    m = dr.build_matrix(dr.assemble_case(inputs, bundle=bad), origin=dr.ORIGIN_BUNDLED)
    cmp_ = dr.compare_independent("Mel15", matrix=m)
    hit = [d for d in cmp_["discrepancies"] if d["kind"] == "state" and d["candidate_id"] == "AKAP6_M1482I"
           and d["column"] == "autologous_recognition"]
    assert hit and hit[0]["helios"] == "tested_not_detected" and hit[0]["independent"] == "unknown", cmp_["discrepancies"]


def test_independent_reference_is_separate_from_the_regression_lock():
    for k in NEW:
        ind = _load(PUB / k / "independent-reference.json")
        lock = _load(PUB / k / "reference-table.json")
        assert lock["kind"] == "regression_lock_from_adjudicated_matrix" and "not an independent check" in lock["purpose"]
        assert "without access to the case bundle" in ind["made_by"], k
        assert ind.get("original_sha256"), k
    # the bundled case keeps its hand-made reference and can never be overwritten from the matrix
    try:
        dr.lock_reference(dr.CASE_ID)
    except dr.ImportRefused:
        pass
    else:
        raise AssertionError("the hand-made reference of the bundled case must not be lockable from the matrix")


def test_verify_passes_and_lock_detects_a_change():
    for k in NEW:
        ok, rows, head, dis = dr.verify(dr.build_published_matrix(k))
        assert ok and not dis, (k, dis[:2])
    m = dr.build_published_matrix("4095")
    m2 = copy.deepcopy(m)
    m2["rows"][0]["peptide_tcell"]["state"] = "unknown"
    ok, _, _, dis = dr.verify(m2)
    assert not ok and any(d["column"] == "peptide_tcell" for d in dis)


def test_comparison_numbers_and_individual_discrepancies():
    got = {c["case"]: c for c in dr.compare_independent_all()}
    assert set(got) == set(NEW)
    assert (got["4095"]["cells_agree"], got["4095"]["cells_compared"], len(got["4095"]["discrepancies"])) == (5, 5, 0)
    assert (got["4136"]["cells_agree"], got["4136"]["cells_compared"], len(got["4136"]["discrepancies"])) == (20, 20, 2)
    assert (got["Mel15"]["cells_agree"], got["Mel15"]["cells_compared"], len(got["Mel15"]["discrepancies"])) == (35, 35, 1)
    for c in got.values():
        for d in c["discrepancies"]:
            assert d["ruling"] and d["ruling_note"], (c["case"], d)   # every remaining difference is explained
    kinds = sorted((d["kind"], d["candidate_id"], d["column"]) for d in got["Mel15"]["discrepancies"])
    assert kinds == [("candidate_naming", "MAP3K9_E689K", None)]
    # The agreement on NCAPG2 came from a change of representation made after the difference had been seen;
    # the record says so and keeps the earlier numbers.
    ch = got["Mel15"]["representation_changes"]
    assert len(ch) == 1 and ch[0]["candidate_id"] == "NCAPG2_P333L" and "not an independent confirmation" in ch[0]["what_this_does_not_show"]
    adj = _load(PUB / "Mel15" / "adjudication.json")
    assert adj["first_pass_summary"] == {"cells_compared": 30, "cells_agree": 25, "discrepancies": 8}


def test_blood_and_tumour_t_cells_are_separate_observations():
    """Mel15 NCAPG2: blood-derived T cells responded to the peptide, tumour-derived T cells did not. The cell
    must show both observations, each with its own figure and specimen, and must not call a conflict or merge
    them into a single unqualified result."""
    m = dr.build_published_matrix("Mel15")
    rows = {r["candidate_id"]: r for r in m["rows"]}
    cell = rows["NCAPG2_P333L"]["peptide_tcell"]
    obs = {o["t_cell_source"]: o for o in cell["by_t_cell_source"]}
    assert set(obs) == {"peripheral_blood", "tumor_infiltrating"}
    assert obs["peripheral_blood"]["state"] == "detected" and obs["peripheral_blood"]["figures"] == ["Fig. 5d,e,g"]
    assert obs["peripheral_blood"]["specimens"] == ["PBMC_serial"]
    assert obs["tumor_infiltrating"]["state"] == "tested_not_detected" and obs["tumor_infiltrating"]["figures"] == ["Fig. 6g"]
    assert obs["tumor_infiltrating"]["specimens"] == ["resection_day792_796"]
    for o in obs.values():
        assert o["source_refs"] and o["source_refs"][0]["doi"] == "10.1038/ncomms13404"
    assert cell["differs_by_t_cell_source"] is True and cell["state"] == "detected"
    assert "blood-derived" in cell["result"] and "tumour-derived" in cell["result"] and "not detected" in cell["result"]
    assert not m["conflicts"]
    # SYTL4 agrees across sources: still two observations, no difference flagged.
    s = rows["SYTL4_S363F"]["peptide_tcell"]
    assert len(s["by_t_cell_source"]) == 2 and s["differs_by_t_cell_source"] is False
    # The regression lock holds the per-source observations: swapping the sources must be detected.
    m2 = copy.deepcopy(m)
    for r in m2["rows"]:
        if r["candidate_id"] == "NCAPG2_P333L":
            r["peptide_tcell"]["by_t_cell_source"].reverse()
            a, b = r["peptide_tcell"]["by_t_cell_source"]
            a["t_cell_source"], b["t_cell_source"] = b["t_cell_source"], a["t_cell_source"]
    ok, _, _, dis = dr.verify(m2)
    assert not ok and any(d["kind"] == "t_cell_source" for d in dis)


def _mini_case(records):
    bundle = _load(PUB / "Mel15" / "bundle.json")
    b = copy.deepcopy(bundle)
    b["tcell"]["records"] = records
    inputs = dr.inputs_from_bundle(b)
    dr._inject_rna_sources(inputs)
    return dr.build_matrix(dr.assemble_case(inputs, bundle=b), origin=dr.ORIGIN_UPLOAD)


def test_results_from_different_t_cell_sources_never_merge_silently():
    pos = {"candidate_id": "NCAPG2_P333L", "specimen": "PBMC_serial", "peptide_ifn_gamma": "positive", "peptide_figure": "A"}
    neg = {"candidate_id": "NCAPG2_P333L", "specimen": "resection_day792_796", "peptide_ifn_gamma": "tested_negative", "peptide_figure": "B"}
    row = lambda m: [r for r in m["rows"] if r["candidate_id"] == "NCAPG2_P333L"][0]["peptide_tcell"]
    # 1. No source stated: a disagreement cannot be separated and stays a conflict.
    m = _mini_case([dict(pos), dict(neg)])
    assert row(m)["state"] == "conflict" and m["conflicts"]
    # 2. One source stated, the other not: still a conflict.
    m = _mini_case([dict(pos, t_cell_source="peripheral_blood"), dict(neg)])
    assert row(m)["state"] == "conflict"
    # 3. The same source disagrees with itself: a real conflict.
    m = _mini_case([dict(pos, t_cell_source="peripheral_blood"), dict(neg, t_cell_source="peripheral_blood")])
    assert row(m)["state"] == "conflict"
    # 4. Tumour-derived positive, blood-derived negative: two observations; the negative stays visible.
    m = _mini_case([dict(pos, t_cell_source="tumor_infiltrating"), dict(neg, t_cell_source="peripheral_blood")])
    c = row(m)
    assert c["state"] == "detected" and c["differs_by_t_cell_source"] and not m["conflicts"]
    assert [o["state"] for o in c["by_t_cell_source"]] == ["detected", "tested_not_detected"]
    # 5. A response seen only with a healthy donor's T cells is never the patient's own response.
    m = _mini_case([dict(pos, t_cell_source="healthy_donor"), dict(neg, t_cell_source="peripheral_blood")])
    c = row(m)
    assert c["state"] == "tested_not_detected" and "healthy donor" in c["result"]
    m = _mini_case([dict(pos, t_cell_source="healthy_donor")])
    c = row(m)
    assert c["state"] == "unknown" and "not tested with the patient's own T cells" in c["result"]
    # 6. An unknown source word is rejected, not guessed.
    m = _mini_case([dict(pos, t_cell_source="spleen")])
    assert any(r.get("field") == "t_cell_source" for r in m["rejected_records"]), m["rejected_records"]


def test_first_pass_is_preserved_item_by_item():
    want = {"4095": (5, 5, 0), "4136": (20, 20, 2), "Mel15": (25, 30, 8)}
    total_wrong = 0
    for k in NEW:
        adj = _load(PUB / k / "adjudication.json")
        s = adj["first_pass_summary"]
        assert (s["cells_agree"], s["cells_compared"], s["discrepancies"]) == want[k], (k, s)
        assert len(adj["first_pass"]) == s["discrepancies"]
        assert "not expert review" in adj["adjudicated_by"]
        for it in adj["first_pass"]:
            assert it["ruling"] and it["note"] and "action" in it, it
        total_wrong += sum(1 for it in adj["first_pass"] if it["ruling"] == "helios_wrong_corrected")
    assert total_wrong == 5          # five cells where Helios over-called and was corrected (Mel15)


def test_committed_report_matches_a_fresh_run():
    rep = _load(REPORT)
    assert rep["format"] == "qhl-display-recognition-independent-comparison/1"
    fresh = json.loads(json.dumps(dr.compare_independent_all()))
    assert rep["final"] == fresh, "independent-comparison.json is stale; rebuild it"
    t = rep["totals"]
    assert t["first_pass"] == {"cells_compared": 55, "cells_agree": 50, "discrepancies": 10}
    assert t["final"] == {"cells_compared": 60, "cells_agree": 60, "discrepancies": 3}
    assert list(rep["representation_changes"]) == ["Mel15"]
    assert t["helios_errors_found_and_corrected"] == 6
    assert "not predictive validation" in rep["what_this_is_not"].lower()


def test_no_sequences_or_quotations_are_stored():
    seq = re.compile(r"\b[ACDEFGHIKLMNPQRSTVWY]{8,}\b")
    for k in NEW:
        for name in ("bundle.json", "independent-reference.json", "reference-table.json", "adjudication.json"):
            text = (PUB / k / name).read_text(encoding="utf-8")
            hits = [h for h in seq.findall(text)]
            assert not hits, (k, name, hits[:3])
            if name == "independent-reference.json":
                assert '"quote"' not in text, (k, "quotations from the paper must stay out of the repository")


def test_cli_commands():
    run = lambda *a: subprocess.run([sys.executable, str(ROOT / "src" / "helios_display_recognition.py"), *a],
                                    capture_output=True, text=True, cwd=str(ROOT))
    r = run("verify")
    assert r.returncode == 0 and "DISAGREEMENTS" not in r.stdout, r.stdout[-600:] + r.stderr[-300:]
    for k in NEW:
        assert f"{k}: agrees with its regression lock" in r.stdout
    r = run("compare-independent")
    assert r.returncode == 0 and "Mel15: 35/35 cells agree" in r.stdout and "4095: 5/5" in r.stdout, r.stdout
    r = run("lock-reference", "--case", dr.CASE_ID)
    assert r.returncode == 2 and "REFUSED" in r.stderr
    r = run("show", "--case", "Mel15")
    assert r.returncode == 0 and "DIFFERS BY SOURCE" in r.stdout and "SYTL4_S363F" in r.stdout
    assert "blood-derived T cells: detected" in r.stdout and "tumour-infiltrating lymphocytes): tested, not detected" in r.stdout


def main():
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    failed = []
    for t in tests:
        print(f"- {t.__name__}")
        try:
            t()
        except Exception as exc:
            failed.append(t.__name__)
            print(f"  FAIL: {type(exc).__name__}: {str(exc)[:400]}")
    if failed:
        print(f"\n{len(failed)} of {len(tests)} published-case tests FAILED: {', '.join(failed)}")
        return 1
    print(f"\nAll {len(tests)} published-case tests passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
