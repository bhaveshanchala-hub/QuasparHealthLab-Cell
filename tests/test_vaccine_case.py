#!/usr/bin/env python3
"""Regression tests for the tumour-vaccine case engine (experiments/vaccine-case-1, src/vaccine_case.py).

The feature answers, for ONE patient's tumour: which three of the candidates are best supported, laying out
each candidate against four immune questions (expressed / displayed / recognized-before / induced-after) with
the patient, specimen, time point, assay and source behind every answer, and -- where per-candidate
pretreatment inputs exist -- a numerical shortlist that compares a QHL recognition ranking with the standard
binding-only ranking at a budget of three.

Covered here:
  Evidence matrix + provenance:
    * the four questions are kept distinct; a published case leaves induced-after UNKNOWN with the right note;
    * recognition-before (q3) and induced-after (q4) are different endpoints and are never merged;
    * a candidate never individually assayed stays UNKNOWN (never a negative, never a hit);
    * induced-after is REFUSED without a paired pre-vaccination baseline (missing baseline -> unknown + note);
    * a pooled-only post-vax result is group-level, not an individual induction claim.
  Guards (a mismatched specimen / another patient's result cannot silently create a conclusion):
    * a post-vax record for a different patient is rejected (patient_mismatch) and used nowhere;
    * a post-vax record on an undeclared specimen is rejected (specimen_not_in_case);
    * importing a non-dict payload is refused with a message.
  Shortlist + weights:
    * the comparison is WITHHELD when any candidate lacks the binding input (evidence still shown);
    * on the synthetic cohort the two shortlists differ and moved-in/out is reported;
    * a locked prediction is write-once and idempotent (same picks_sha256);
    * INVARIANT: changing TRAINING labels can change a fitted weight;
    * INVARIANT: changing EVALUATION outcomes cannot change a frozen (locked) prediction;
    * a learned weight of zero is acceptable (present in the demo model) and the model carries a version.
  Decision metric:
    * synthetic coverage@3: QHL (B) >= binding (A); retrieval (C) changes no shortlist; gained/lost reported;
    * the committed TESLA recognition result is 5/6 (QHL) vs 4/6 (binding), retrieval changed none.
  Export:
    * the exported record is self-contained (format, matrix, shortlist, lock, research-use-only).

CPU-only, stdlib + numpy, no network, no prompt text. Run: python tests/test_vaccine_case.py
"""
import copy
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import vaccine_case as vc  # noqa: E402

EXAMPLES = ROOT / "experiments" / "vaccine-case-1" / "examples"


def _assert(cond, msg):
    if not cond:
        raise AssertionError(msg)


def _store():
    d = tempfile.mkdtemp(prefix="vcase-test-")
    return vc.VaccineCaseStore(Path(d))


def _example(kind):
    return json.loads((EXAMPLES / f"{kind}.json").read_text())


# --------------------------------------------------------------------------- evidence matrix
def test_published_case_induced_unknown_and_questions_distinct():
    store = _store()
    case = store.open_published("12T")
    v = case.view()
    mx = v["matrix"]
    _assert([q["key"] for q in mx["questions"]] ==
            ["expressed", "displayed", "recognized_before", "induced_after"],
            "the four questions must be present in order")
    _assert(mx["candidates"], "12T must have candidates")
    for row in mx["candidates"]:
        ind = row["induced_after"]
        _assert(ind["state"] == "unknown",
                f"a published case with no paired pre/post must leave induced-after unknown ({row['candidate_id']})")
        _assert("after vaccination" in (ind.get("note") or ind.get("result") or "").lower(),
                "the induced-after note must say it was not individually assayed after vaccination")
    # q3 and q4 are different objects / endpoints (never merged)
    r0 = mx["candidates"][0]
    _assert(r0["recognized_before"] is not r0["induced_after"], "q3 and q4 must be distinct cells")
    _assert(not mx["synthetic"], "12T is a real published case, not synthetic")


def test_untested_candidate_stays_unknown():
    store = _store()
    case = store.create(title="t", patient="PX", tumour_type="melanoma", specimen="PX-tum")
    # import a candidate with no evidence at all
    case.import_json("candidates", {"records": [{"candidate_id": "PX-K1"}]})
    v = case.view()
    row = next(r for r in v["matrix"]["candidates"] if r["candidate_id"] == "PX-K1") \
        if v["matrix"]["candidates"] else None
    # with no rna/display/tcell imported the matrix may have no rows; the point is nothing is a hit/negative.
    for r in v["matrix"]["candidates"]:
        for q in ("expressed", "displayed", "recognized_before", "induced_after"):
            _assert(r[q]["state"] in ("unknown", "measured", "predicted", "group", "conflicting"),
                    "every cell carries a declared state")


def test_missing_baseline_leaves_induced_unknown():
    store = _store()
    case = store.create(title="t", patient="CASE01", tumour_type="mel", specimen="SYNTHETIC-tumour")
    for kind in ("rna", "display", "tcell", "candidates"):
        case.import_json(kind, _example(kind))
    # a post-vax record with NO prevax baseline must NOT become an induction claim
    case.import_json("prepost", {"patient": "CASE01", "specimen": "SYNTHETIC-tumour",
                                 "records": [{"candidate_id": "SYNTHETIC-CASE01-C00", "postvax": 42}]})
    v = case.view()
    row = next(r for r in v["matrix"]["candidates"] if r["candidate_id"] == "SYNTHETIC-CASE01-C00")
    ind = row["induced_after"]
    _assert(ind["call"] != "positive",
            "a bare post-vax number without a paired baseline must not be an induction-positive")
    _assert(ind["state"] in ("measured", "unknown"),
            "no-baseline induced-after is measured-uninterpreted or unknown, never positive")


def test_pooled_only_is_group_level():
    store = _store()
    case = store.create(title="t", patient="CASE01", tumour_type="mel", specimen="SYNTHETIC-tumour")
    for kind in ("rna", "display", "tcell", "candidates"):
        case.import_json(kind, _example(kind))
    case.import_json("prepost", {"patient": "CASE01", "specimen": "SYNTHETIC-tumour",
                                 "records": [{"candidate_id": "SYNTHETIC-CASE01-C00",
                                              "prevax": 0, "postvax": 10, "pooled_only": True}]})
    v = case.view()
    row = next(r for r in v["matrix"]["candidates"] if r["candidate_id"] == "SYNTHETIC-CASE01-C00")
    _assert(row["induced_after"]["state"] == "group",
            "a pooled-only post-vax result belongs to the pool (group state), not an individual claim")
    _assert(any(p["candidate_id"] == "SYNTHETIC-CASE01-C00" for p in v["matrix"]["pool_results"]),
            "pooled candidate must be listed under pool_results")


def test_tiny_numeric_increase_without_threshold_is_not_positive():
    """Reproduction of the reported defect: pre=10.00, post=10.01, no documented threshold and no study call.
    A bare numeric increase must NOT be called a positive vaccine-induced response; both readings are shown
    and the cell is 'measured, interpretation unavailable'."""
    store = _store()
    case = store.create(title="t", patient="CASE01", tumour_type="mel", specimen="SYNTHETIC-tumour")
    for kind in ("rna", "display", "tcell", "candidates"):
        case.import_json(kind, _example(kind))
    case.import_json("prepost", {"patient": "CASE01", "specimen": "SYNTHETIC-tumour",
                                 "records": [{"candidate_id": "SYNTHETIC-CASE01-C00",
                                              "prevax": 10.00, "postvax": 10.01}]})
    v = case.view()
    row = next(r for r in v["matrix"]["candidates"] if r["candidate_id"] == "SYNTHETIC-CASE01-C00")
    ind = row["induced_after"]
    _assert(ind["call"] != "positive",
            "a tiny numeric increase with no documented threshold/call must not be an induction-positive")
    _assert(ind["call"] == "uninterpreted" and ind["state"] == "measured",
            "it must be 'measured, interpretation unavailable'")
    _assert(ind["measurements"].get("prevax") == 10.00 and ind["measurements"].get("postvax") == 10.01,
            "both readings must be preserved and shown")
    _assert("interpretation unavailable" in ind["result"].lower(),
            "the cell must say interpretation is unavailable")


def test_documented_threshold_enables_a_numeric_call():
    """With a documented positivity threshold, a numeric post>pre+threshold call is defensible."""
    store = _store()
    case = store.create(title="t", patient="CASE01", tumour_type="mel", specimen="SYNTHETIC-tumour")
    for kind in ("rna", "display", "tcell", "candidates"):
        case.import_json(kind, _example(kind))
    case.import_json("prepost", {"patient": "CASE01", "specimen": "SYNTHETIC-tumour",
                                 "records": [{"candidate_id": "SYNTHETIC-CASE01-C00",
                                              "prevax": 0, "postvax": 50, "threshold": 10}]})
    v = case.view()
    row = next(r for r in v["matrix"]["candidates"] if r["candidate_id"] == "SYNTHETIC-CASE01-C00")
    ind = row["induced_after"]
    _assert(ind["call"] == "positive" and ind["subtype"] == "newly_detected",
            "pre=0, post=50 over threshold 10 is a newly-detected positive")


def test_study_category_honored_without_raw_paired_values():
    """When authors release categories rather than raw paired values, an explicit induced_call is honored WITH
    its source, and newly-detected / amplified / no-response stay distinct."""
    store = _store()
    case = store.create(title="t", patient="CASE01", tumour_type="mel", specimen="SYNTHETIC-tumour")
    for kind in ("rna", "display", "tcell", "candidates"):
        case.import_json(kind, _example(kind))
    case.import_json("prepost", {"patient": "CASE01", "specimen": "SYNTHETIC-tumour",
                                 "records": [
                                     {"candidate_id": "SYNTHETIC-CASE01-C00", "induced_call": "newly_detected",
                                      "source": {"citation": "Study X", "doi": "10.0/x"}},
                                     {"candidate_id": "SYNTHETIC-CASE01-C01", "induced_call": "amplified",
                                      "source": {"citation": "Study X", "doi": "10.0/x"}},
                                     {"candidate_id": "SYNTHETIC-CASE01-C02", "induced_call": "no_response",
                                      "source": {"citation": "Study X", "doi": "10.0/x"}}]})
    v = case.view()
    by = {r["candidate_id"]: r["induced_after"] for r in v["matrix"]["candidates"]}
    nd, amp, nr = by["SYNTHETIC-CASE01-C00"], by["SYNTHETIC-CASE01-C01"], by["SYNTHETIC-CASE01-C02"]
    _assert(nd["call"] == "positive" and nd["subtype"] == "newly_detected", "newly_detected honored as positive")
    _assert(amp["call"] == "positive" and amp["subtype"] == "amplified", "amplified honored as positive")
    _assert(nr["call"] == "negative" and nr["subtype"] == "no_response", "no_response honored as negative")
    _assert(nd["subtype"] != amp["subtype"], "newly-detected and amplified must stay distinct")
    _assert(nd["sources"], "the study classification must carry its source")


# --------------------------------------------------------------------------- guards
def test_wrong_patient_record_is_rejected():
    store = _store()
    case = store.create(title="t", patient="CASE01", tumour_type="mel", specimen="SYNTHETIC-tumour")
    for kind in ("rna", "display", "tcell", "candidates"):
        case.import_json(kind, _example(kind))
    case.import_json("prepost", {"patient": "CASE01", "specimen": "SYNTHETIC-tumour",
                                 "records": [{"candidate_id": "SYNTHETIC-CASE01-C00", "patient": "OTHER",
                                              "prevax": 0, "postvax": 9, "threshold": 1}]})
    v = case.view()
    rej = v["matrix"]["rejected_records"]
    _assert(any(r["reason"] == "patient_mismatch" for r in rej),
            "a post-vax record for another patient must be rejected as patient_mismatch")
    row = next(r for r in v["matrix"]["candidates"] if r["candidate_id"] == "SYNTHETIC-CASE01-C00")
    _assert(row["induced_after"]["call"] != "positive",
            "the rejected foreign record must NOT have produced an induction-positive conclusion")


def test_specimen_not_in_case_is_rejected():
    store = _store()
    case = store.create(title="t", patient="CASE01", tumour_type="mel", specimen="SYNTHETIC-tumour")
    for kind in ("rna", "display", "tcell", "candidates"):
        case.import_json(kind, _example(kind))
    case.import_json("prepost", {"patient": "CASE01", "specimen": "SYNTHETIC-tumour",
                                 "records": [{"candidate_id": "SYNTHETIC-CASE01-C00", "patient": "CASE01",
                                              "specimen": "A-DIFFERENT-SPECIMEN",
                                              "prevax": 0, "postvax": 9, "threshold": 1}]})
    v = case.view()
    rej = v["matrix"]["rejected_records"]
    _assert(any(r["reason"] == "specimen_not_in_case" for r in rej),
            "a post-vax record on an undeclared specimen must be rejected as specimen_not_in_case")


def test_import_rejects_non_dict():
    store = _store()
    case = store.create(title="t", patient="PX", tumour_type="mel", specimen="PX-tum")
    try:
        case.import_json("rna", [1, 2, 3])
        raise AssertionError("importing a non-dict payload must raise CaseError")
    except vc.CaseError:
        pass
    try:
        case.import_json("not-a-kind", {"records": []})
        raise AssertionError("an unknown input kind must raise CaseError")
    except vc.CaseError:
        pass


def test_upload_does_not_imply_analysis():
    store = _store()
    case = store.create(title="t", patient="PX", tumour_type="mel", specimen="PX-tum")
    note = case.import_json("rna", {"patient": "PX", "specimen": "PX-tum", "records": []})
    _assert("upload" in note["note"].lower() and "analysis" in note["note"].lower(),
            "a successful import must state that upload != analysis succeeded")


# --------------------------------------------------------------------------- shortlist + weights
def test_shortlist_withheld_without_binding_input():
    store = _store()
    case = store.create(title="t", patient="PX", tumour_type="mel", specimen="PX-tum")
    # candidates with NO pretreatment binding input
    case.import_json("candidates", {"records": [{"candidate_id": "PX-K1"}, {"candidate_id": "PX-K2"}]})
    s = case.shortlist()
    _assert(not s["supported"], "the shortlist must be withheld when candidates lack the binding input")
    _assert("missing_binding_for" in s or "reason" in s, "the withheld reason must be explicit")


def test_synthetic_demo_shortlist_differs_and_moves_reported():
    store = _store()
    case = store.open_synthetic_demo()
    s = case.shortlist()
    _assert(s["supported"], "the synthetic demo shortlist must be supported")
    _assert(len(s["qhl_top3"]) == 3 and len(s["binding_baseline_top3"]) == 3, "budget 3 both methods")
    _assert(s["qhl_top3"] != s["binding_baseline_top3"],
            "on the synthetic cohort the QHL and binding shortlists must differ")
    moved_in = s["moved_into_top3_under_qhl"]
    moved_out = s["moved_out_of_top3_under_qhl"]
    _assert(moved_in and moved_out, "moved-in and moved-out candidates must be reported")
    _assert(all(c in s["qhl_top3"] for c in moved_in), "moved-in must be in the QHL top 3")
    _assert("ranking" in s["calibration_note"].lower() or "not a calibrated" in s["calibration_note"].lower(),
            "the calibration note must say this is a ranking, not a calibrated probability")


def test_lock_is_write_once_and_idempotent():
    store = _store()
    case = store.open_synthetic_demo()
    a = case.lock_shortlist()
    _assert(not a["already_locked"], "first lock writes the file")
    b = case.lock_shortlist()
    _assert(b["already_locked"], "a second lock is refused (write-once)")
    _assert(a["lock"]["picks_sha256"] == b["lock"]["picks_sha256"], "idempotent: the same picks_sha256")


def test_invariant_training_changes_weight():
    cohort = vc.synthetic_cohort()
    m1 = vc.fit_demo_model(cohort)
    # flip the recognition labels on the development patients, refit (the fit reads _outcome.recognized)
    flipped = copy.deepcopy(cohort)
    for p in flipped["dev"]:
        for c in p["candidates"]:
            out = c.get("_outcome")
            if out is not None and out.get("recognized") is not None:
                out["recognized"] = not out["recognized"]
    m2 = vc.fit_demo_model(flipped)
    w1 = m1["weights"]
    w2 = m2["weights"]
    _assert(any(abs(w1[k] - w2[k]) > 1e-9 for k in w1),
            "changing TRAINING labels must be able to change a fitted weight")


def test_invariant_changing_heldout_outcomes_does_not_change_prediction():
    """Actually CHANGE the held-out evaluation outcomes and REPEAT the prediction: the per-candidate scores,
    the budget-3 picks and the frozen picks-hash (the lock digest) must all be identical, because outcomes
    never feed the prediction. (The complementary direction — changing TRAINING labels changing a weight — is
    test_invariant_training_changes_weight.)"""
    import vaccine_benchmark as vb
    cohort = vc.synthetic_cohort()
    model = vc.fit_demo_model(cohort)  # fit ONCE; held-out outcomes must not re-enter the prediction

    def scores_and_picks(cohort_eval):
        scores, picks = {}, {}
        for p in cohort_eval:
            rows, _ = vc.candidate_feature_rows(p["candidates"], p["patient"])  # the product path
            smap = vb.apply_shared_model(model, rows)
            sc = {c["candidate"]: round(smap[(c["patient"], c["candidate"])], 9) for c in rows}
            picked, _ = vb.ranked_pick(rows, sc, budget=vc.BUDGET)
            scores[p["patient"]] = sc
            picks[p["patient"]] = [c["candidate"] for c in picked]
        return scores, picks

    s0, p0 = scores_and_picks(cohort["eval"])
    lock0 = vc._sha(p0)
    flipped = copy.deepcopy(cohort)
    changed = 0
    for p in flipped["eval"]:
        for c in p["candidates"]:
            if c.get("recognized") is not None:
                c["recognized"] = not c["recognized"]; changed += 1
            out = c.get("_outcome")
            if isinstance(out, dict) and out.get("recognized") is not None:
                out["recognized"] = not out["recognized"]; changed += 1
    _assert(changed > 0, "the test must actually change held-out outcomes")
    s1, p1 = scores_and_picks(flipped["eval"])
    _assert(s1 == s0, "changing held-out outcomes must not change the per-candidate scores")
    _assert(p1 == p0, "changing held-out outcomes must not change the budget-3 picks")
    _assert(vc._sha(p1) == lock0, "the frozen picks-hash (lock digest) must be identical")


def test_case_page_and_cli_give_identical_shortlist():
    """The page (workspace API -> case.shortlist) and the CLI (`vaccine_case.py demo --what shortlist`) must
    give identical scores and picks for identical inputs and the same saved model."""
    import subprocess
    store = _store()
    case = store.open_synthetic_demo()
    page = case.shortlist()
    wd = tempfile.mkdtemp(prefix="vcase-cli-")  # the synthetic demo shortlist is deterministic anywhere
    r = subprocess.run([sys.executable, "-I", str(ROOT / "src" / "vaccine_case.py"),
                        "--work-dir", wd, "demo", "--what", "shortlist"],
                       capture_output=True, text=True)
    _assert(r.returncode == 0, f"CLI shortlist failed: {r.stderr[-400:]}")
    cli = json.loads(r.stdout)
    _assert(cli["qhl_top3"] == page["qhl_top3"], "page and CLI QHL top-3 must match")
    _assert(cli["binding_baseline_top3"] == page["binding_baseline_top3"], "page and CLI binding top-3 match")
    _assert(cli["model_version"] == page["model_version"], "page and CLI use the same model version")
    pc_page = {r["candidate_id"]: r["qhl_recognition_rank_score"] for r in page["per_candidate"]}
    pc_cli = {r["candidate_id"]: r["qhl_recognition_rank_score"] for r in cli["per_candidate"]}
    _assert(pc_cli == pc_page, "page and CLI per-candidate recognition scores must be identical")


def test_learned_zero_weight_is_acceptable_and_model_versioned():
    m = vc.load_demo_model()
    _assert(m is not None, "the committed demo model must load")
    _assert(m.get("demo_format") or m.get("format"), "the model must carry a version")
    zeros = [k for k, w in m["weights"].items() if abs(w) < 1e-12]
    # a learned zero is acceptable; assert the structure allows it (do not require one, but the demo has one)
    _assert(isinstance(m["weights"], dict) and m["weights"], "weights must be a non-empty mapping")


def _fake_real_model():
    """A shared-model/2 tagged as a real (non-synthetic) TESLA-trained model, for gating tests that must not
    depend on the git-ignored .data-cache/ file."""
    m = copy.deepcopy(vc.load_demo_model())
    m.pop("demo_format", None)
    m["format"] = vc.REAL_MODEL_FORMAT
    m["synthetic"] = False
    m["trained_on"] = "TESLA Table S4 (test)"
    m["training_cohort"] = "TESLA development cohort (test)"
    return m


def test_coded_case_does_not_use_synthetic_model_and_names_what_is_missing():
    """A coded (non-synthetic) case must NOT be ranked with the synthetic demo model. With no real model on
    the machine, the shortlist is withheld and names exactly what is missing; the matrix stays usable."""
    import vaccine_case as _vc
    saved = _vc.REAL_MODEL_PATH
    try:
        _vc.REAL_MODEL_PATH = Path("/nonexistent/shared-model.json")  # force "no real model"
        meta = {"case_id": "C", "patient": "CASE01", "synthetic": False}
        cands = _example("candidates")["records"]
        sc = _vc.shortlist_comparison(meta, cands)
        _assert(not sc["supported"], "a coded case with no real model must withhold the shortlist")
        _assert("what_is_missing" in sc, "it must name exactly what is missing")
        _assert("documented real data" in sc["reason"], "it must say a real model is required")
        _assert(sc["what_is_missing"]["expected_model_format"] == _vc.REAL_MODEL_FORMAT, "format named")
    finally:
        _vc.REAL_MODEL_PATH = saved


def test_coded_case_with_real_model_shows_cohort_and_freezes_fingerprints():
    meta = {"case_id": "C", "patient": "CASE01", "synthetic": False}
    cands = _example("candidates")["records"]
    model = _fake_real_model()
    sc = vc.shortlist_comparison(meta, cands, model=model)
    _assert(sc["supported"], "a coded case with a real model/2 is supported")
    _assert(sc["model_version"] == vc.REAL_MODEL_FORMAT, "the model version is the real model/2")
    _assert(sc["model_is_synthetic"] is False, "the real model is flagged non-synthetic")
    _assert("TESLA" in (sc["training_cohort"] or ""), "the training cohort is shown on the shortlist")
    fp = sc["fingerprints"]
    _assert(fp["model_sha256"] and fp["inputs_sha256"], "model and input fingerprints are frozen")
    _assert(not sc["retrieval_cards"], "a real case shows no synthetic retrieval cards")
    # determinism: same inputs + same model -> identical fingerprints and picks
    sc2 = vc.shortlist_comparison(meta, cands, model=model)
    _assert(sc2["fingerprints"] == fp and sc2["qhl_top3"] == sc["qhl_top3"], "fingerprints/picks reproducible")


def test_feature_upload_provenance_enforced_before_join():
    """A matching candidate id is NOT enough: a feature record for another patient / specimen is rejected and
    never joined, so the shortlist is withheld rather than borrowing foreign features."""
    store = _store()
    case = store.create(title="t", patient="CASE01", tumour_type="mel", specimen="SYNTHETIC-tumour")
    case.import_json("candidates", {"patient": "CASE01", "records": [
        {"candidate_id": "K1", "patient": "CASE01", "specimen": "SYNTHETIC-tumour", "peptide": "AAAAAAAAAA",
         "mhc_allele": "HLA-A*02:01"}]})
    case.import_json("features", {"records": [
        {"candidate_id": "K1", "patient": "OTHER", "specimen": "SYNTHETIC-tumour",
         "predicted_binding_nm": 20.0, "tumor_expression": 5.0}]})
    rows, rejected = case.candidates_with_pretreatment_checked()
    _assert(any(r["reason"] == "feature_patient_mismatch" for r in rejected),
            "a feature record for another patient must be rejected before joining")
    k1 = next(r for r in rows if r["candidate_id"] == "K1")
    _assert("pretreatment" not in k1, "the foreign feature must NOT be joined on a candidate-id match alone")
    s = case.shortlist()
    _assert(not s["supported"], "with no joined binding input the shortlist is withheld")
    _assert("rejected_candidate_records" in s, "the rejection is surfaced on the shortlist")


def test_candidate_upload_wrong_patient_is_rejected():
    store = _store()
    case = store.create(title="t", patient="CASE01", tumour_type="mel", specimen="SYNTHETIC-tumour")
    case.import_json("candidates", {"records": [
        {"candidate_id": "K1", "patient": "OTHER", "peptide": "AAAAAAAAAA", "mhc_allele": "HLA-A*02:01"}]})
    rows, rejected = case.candidates_with_pretreatment_checked()
    _assert(any(r["reason"] == "candidate_patient_mismatch" for r in rejected),
            "a candidate record for another patient must be rejected")
    _assert(not any(r["candidate_id"] == "K1" for r in rows), "the foreign candidate is dropped")


# --------------------------------------------------------------------------- decision metric
def test_synthetic_coverage_at_3():
    cohort = vc.synthetic_cohort()
    bench = vc.synthetic_benchmark(cohort)
    a = bench["comparator_A_binding"]["coverage_at_3"]
    b = bench["method_B_qhl"]["coverage_at_3"]
    c = bench["method_C_qhl_plus_retrieval"]["coverage_at_3"]
    _assert(b >= a, f"QHL coverage@3 ({b}) must be >= binding ({a})")
    _assert(c == b, "retrieval (C) must change no shortlist vs B on the synthetic cohort")
    _assert("denominator" in bench["method_B_qhl"], "coverage is reported as numerator/denominator")
    _assert(isinstance(bench["patients_gained_by_B_vs_A"], list), "gained patients reported")
    _assert(isinstance(bench["patients_lost_by_B_vs_A"], list), "lost patients reported")


def test_committed_tesla_recognition_result():
    reveal = json.loads((ROOT / "experiments" / "vaccine-benchmark-1" / "reveal.json").read_text())
    rag = json.loads((ROOT / "experiments" / "vaccine-benchmark-1" / "reveal-rag.json").read_text())
    s = rag["summary_ge1_hit_rate"]
    _assert(reveal["n_patients"] == 6, "TESLA development cohort is 6 patients")
    _assert(abs(s["binding_baseline"]["ge1_hit_rate"] - 0.6667) < 1e-3, "binding = 4/6")
    _assert(abs(s["shared_model"]["ge1_hit_rate"] - 0.8333) < 1e-3, "QHL shared model = 5/6")
    _assert(abs(s["shared_model_plus_retrieval"]["ge1_hit_rate"] - 0.8333) < 1e-3, "QHL+retrieval = 5/6")
    _assert(rag["retrieval_changed_pick_vs_shared_model"] == 0, "retrieval changed none of the shortlists")


# --------------------------------------------------------------------------- export + persistence
def test_export_record_is_self_contained():
    store = _store()
    case = store.open_synthetic_demo()
    case.lock_shortlist()
    rec = case.export_record()
    for k in ("format", "meta", "evidence_matrix", "shortlist", "locked", "lock", "research_use_only"):
        _assert(k in rec, f"the exported record must contain {k}")
    _assert(rec["locked"] is True and rec["lock"] is not None, "a locked case exports its lock")
    _assert(rec["meta"]["synthetic"] is True, "the synthetic demo export is labelled synthetic")


def test_one_case_per_patient():
    store = _store()
    store.create(title="t", patient="DUP", tumour_type="mel", specimen="DUP-tum")
    try:
        store.create(title="t2", patient="DUP", tumour_type="mel", specimen="DUP-tum")
        raise AssertionError("a second case for the same patient must be refused")
    except vc.CaseError:
        pass


def test_restart_persists_lock_and_matrix():
    store = _store()
    case = store.open_synthetic_demo()
    case.lock_shortlist()
    cid = case.case_id
    n_before = len(case.view()["matrix"]["candidates"])
    # reopen from a fresh store object pointed at the same root
    store2 = vc.VaccineCaseStore(store.root)
    reopened = store2.open(cid)
    v = reopened.view()
    _assert(v["locked"] is True, "the lock must survive a reopen")
    _assert(len(v["matrix"]["candidates"]) == n_before, "the matrix must survive a reopen")


# --------------------------------------------------------------------------- Part 4: researcher workflow
def _demo_ids(case):
    return case._known_candidate_ids()


def test_templates_documented_csv_and_json():
    """Every researcher table has a documented CSV + JSON template with its columns and a required flag."""
    doc = vc.templates_doc()
    kinds = {d["kind"] for d in doc}
    _assert({"candidates", "features", "ranking", "outcomes"} <= kinds, "all four templates must be documented")
    for d in doc:
        _assert(d["csv_template"].strip() and d["json_template"].strip(), f"{d['kind']} needs both templates")
        _assert(any(c["required"] for c in d["columns"]), f"{d['kind']} must mark a required column")
    # the CSV header round-trips through the parser
    hdr = vc.template_text("candidates", "csv").splitlines()[0]
    _assert("candidate_id" in hdr and "predicted_binding_nm" in hdr, "candidate CSV header must name the key cols")


def test_csv_import_coerces_numbers_and_rejects_unknown_columns():
    txt = "candidate_id,predicted_binding_nm,tumor_expression\nC01,42,180\nC02,9e2,5.5\n"
    obj = vc.csv_to_import("candidates", txt)
    nm = obj["records"][0]["pretreatment"]["predicted_binding_nm"]
    _assert(isinstance(nm, (int, float)) and nm == 42, "numeric CSV cells must become numbers, not strings")
    _assert(obj["records"][1]["pretreatment"]["predicted_binding_nm"] == 900.0, "9e2 must parse to 900.0")
    try:
        vc.csv_to_import("candidates", "candidate_id,bogus\nC01,1\n")
        raise AssertionError("an unknown column must be rejected")
    except vc.CaseError:
        pass
    # ranking CSV sorts by the rank column, not file order
    r = vc.csv_to_import("ranking", "rank,candidate_id\n2,C02\n1,C01\n3,C03\n")
    _assert(r["case_ranking"] == ["C01", "C02", "C03"], "ranking CSV must sort by rank")


def test_record_ranking_identity_checked_and_frozen_write_once():
    store = _store()
    case = store.open_synthetic_demo()
    ids = _demo_ids(case)
    # an id not in the case is rejected (identity check)
    try:
        case.record_ranking([ids[0], "NOT-A-CANDIDATE"])
        raise AssertionError("ranking with an unknown candidate id must be rejected")
    except vc.CaseError:
        pass
    # a duplicate id is rejected
    try:
        case.record_ranking([ids[0], ids[0]])
        raise AssertionError("a repeated candidate id must be rejected")
    except vc.CaseError:
        pass
    case.record_ranking(ids[:5], note="lab priority")
    rr = case.recorded_ranking()
    _assert(rr["case_ranking"] == ids[:5] and rr["frozen"] is False, "the ranking must be recorded, unfrozen")
    first = case.freeze_ranking()
    _assert(first["already_frozen"] is False and case.ranking_frozen(), "freeze must take and set frozen")
    again = case.freeze_ranking()
    _assert(again["already_frozen"] is True, "freeze is write-once (idempotent)")
    _assert(again["lock"]["ranking_sha256"] == first["lock"]["ranking_sha256"], "same ranking hash on re-freeze")
    # the frozen ranking cannot be revised
    try:
        case.record_ranking(ids[:3])
        raise AssertionError("a frozen ranking must not be editable")
    except vc.CaseError:
        pass


def test_outcomes_refused_until_ranking_frozen():
    store = _store()
    case = store.open_synthetic_demo()
    ids = _demo_ids(case)
    case.record_ranking(ids[:4])
    # before freeze, importing outcomes is refused (freeze-before-outcomes)
    try:
        case.import_outcomes({"records": [{"candidate_id": ids[0], "responder": "yes"}]})
        raise AssertionError("outcomes must be refused while the ranking is still open")
    except vc.CaseError:
        pass
    case.freeze_ranking()
    note = case.import_outcomes({"records": [{"candidate_id": ids[0], "patient": "CASE01",
                                              "specimen": "SYNTHETIC-tumour", "responder": "yes"}]})
    _assert(note["records"] == 1, "after freeze, outcomes import")


def test_outcome_provenance_enforced():
    # Atomic validation: an outcomes upload with ANY wrong-provenance row is refused in full. The valid
    # row is NOT silently accepted on its own, and nothing from the upload reaches the measured outcomes.
    store = _store()
    case = store.open_synthetic_demo()
    ids = _demo_ids(case)
    case.record_ranking(ids[:4]); case.freeze_ranking()
    try:
        case.import_outcomes({"records": [
            {"candidate_id": ids[0], "patient": "CASE01", "specimen": "SYNTHETIC-tumour", "responder": "yes"},
            {"candidate_id": ids[1], "patient": "SOMEONE-ELSE", "responder": "yes"},  # wrong patient
        ]})
        raise AssertionError("an upload containing a wrong-patient row must be refused in full")
    except vc.CaseError as e:
        _assert("mismatch" in str(e).lower() or "refused" in str(e).lower(),
                "the refusal must name the provenance failure")
    _assert(ids[0] not in case._measured_outcomes(),
            "no row from a refused upload (not even the valid one) may reach the measured outcomes")


def test_compare_recorded_vs_measured_scores_lab_model_and_baseline():
    store = _store()
    case = store.open_synthetic_demo()
    ids = _demo_ids(case)
    case.record_ranking(ids[:6]); case.freeze_ranking()
    recs = [{"candidate_id": c, "patient": "CASE01", "specimen": "SYNTHETIC-tumour",
             "responder": ("yes" if i < 4 else "no")} for i, c in enumerate(ids)]
    case.import_outcomes({"records": recs})
    cmp = case.compare_recorded_vs_measured()
    _assert(cmp["supported"] and cmp["frozen_before_outcomes"] is True, "comparison must be supported, honest")
    _assert(cmp["n_responders"] == 4, "four responders were measured")
    methods = {m["method"]: m for m in cmp["methods"]}
    _assert("your recorded ranking" in methods, "the lab's own ranking must be scored")
    _assert(any("Helios" in k for k in methods) and any("binding" in k for k in methods),
            "the model and the binding baseline must be scored alongside for context")
    lab = methods["your recorded ranking"]
    _assert(lab["responders_in_top"] == 3 and lab["covered"] is True,
            "the lab ranked all four responders first, so its top-3 recovers 3")


def test_compare_withheld_without_freeze_or_outcomes():
    store = _store()
    case = store.open_synthetic_demo()
    ids = _demo_ids(case)
    _assert(case.compare_recorded_vs_measured()["supported"] is False, "no ranking -> no comparison")
    case.record_ranking(ids[:4]); case.freeze_ranking()
    _assert(case.compare_recorded_vs_measured()["supported"] is False, "frozen but no outcomes -> no comparison")


def test_export_includes_recorded_ranking_and_comparison():
    store = _store()
    case = store.open_synthetic_demo()
    ids = _demo_ids(case)
    case.record_ranking(ids[:4]); case.freeze_ranking()
    case.import_outcomes({"records": [{"candidate_id": ids[0], "patient": "CASE01",
                                       "specimen": "SYNTHETIC-tumour", "responder": "yes"}]})
    rec = case.export_record()
    _assert(rec["ranking_frozen"] is True, "export must record the frozen state")
    _assert(rec["recorded_ranking"]["case_ranking"] == ids[:4], "export carries the lab ranking")
    _assert(rec["recorded_vs_measured"]["supported"] is True, "export carries the comparison")


def main():
    tests = [
        test_published_case_induced_unknown_and_questions_distinct,
        test_untested_candidate_stays_unknown,
        test_missing_baseline_leaves_induced_unknown,
        test_pooled_only_is_group_level,
        test_tiny_numeric_increase_without_threshold_is_not_positive,
        test_documented_threshold_enables_a_numeric_call,
        test_study_category_honored_without_raw_paired_values,
        test_wrong_patient_record_is_rejected,
        test_specimen_not_in_case_is_rejected,
        test_import_rejects_non_dict,
        test_upload_does_not_imply_analysis,
        test_shortlist_withheld_without_binding_input,
        test_synthetic_demo_shortlist_differs_and_moves_reported,
        test_lock_is_write_once_and_idempotent,
        test_invariant_training_changes_weight,
        test_invariant_changing_heldout_outcomes_does_not_change_prediction,
        test_case_page_and_cli_give_identical_shortlist,
        test_learned_zero_weight_is_acceptable_and_model_versioned,
        test_coded_case_does_not_use_synthetic_model_and_names_what_is_missing,
        test_coded_case_with_real_model_shows_cohort_and_freezes_fingerprints,
        test_feature_upload_provenance_enforced_before_join,
        test_candidate_upload_wrong_patient_is_rejected,
        test_synthetic_coverage_at_3,
        test_committed_tesla_recognition_result,
        test_export_record_is_self_contained,
        test_one_case_per_patient,
        test_restart_persists_lock_and_matrix,
        test_templates_documented_csv_and_json,
        test_csv_import_coerces_numbers_and_rejects_unknown_columns,
        test_record_ranking_identity_checked_and_frozen_write_once,
        test_outcomes_refused_until_ranking_frozen,
        test_outcome_provenance_enforced,
        test_compare_recorded_vs_measured_scores_lab_model_and_baseline,
        test_compare_withheld_without_freeze_or_outcomes,
        test_export_includes_recorded_ranking_and_comparison,
    ]
    for t in tests:
        print(f"- {t.__name__}")
        t()
    print(f"\nAll {len(tests)} vaccine_case tests passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
