#!/usr/bin/env python3
"""Audit-milestone regression tests for the tumour-vaccine case engine (src/vaccine_case.py).

These cover the defects an independent review of the running application reported, and the fixes made at
source for the first-researcher-pilot milestone. They are deliberately independent of the private model and
licensed data: every case here is built from the committed synthetic four-candidate-check fixtures or from
the clearly-synthetic demonstration cohort, so the file runs on a clean numpy-only install.

Covered here:
  Part 2 — the validated candidate registry is the authoritative source of candidate identity/count:
    * four accepted candidates with NO biological evidence still produce four evidence-matrix rows (not zero),
      each with the four questions UNKNOWN and identity sourced from the registry;
    * a ranking can be recorded and frozen with no outcomes present.
  Part 3 — scoring math (top-k selected BEFORE outcomes, positions and missing outcomes preserved):
    * A-unknown / B-neg / C-neg / D-pos -> frozen top-3 [A,B,C] is INDETERMINATE (not a miss), the first
      responder D is reported at its ORIGINAL rank 4, and measured vs unmeasured denominators are separate;
    * a measured positive inside the frozen top-3 is a hit; a fully-measured top-3 with no responder is a miss;
    * an unmeasured candidate is never dropped to pull a later candidate into the top-3.
  Part 4 — genuine freeze-before-outcome, two study modes, full frozen record:
    * blinded mode hides the post-vaccination readout and refuses outcomes until the freeze;
    * the frozen record carries study mode, registry fingerprint, recorded order, comparator selections,
      model version/fingerprint, budget and endpoint;
    * comparator selections are scored from the FROZEN selection, never recomputed after outcome release;
    * a silent post-freeze change to a frozen design input is detected (fingerprint mismatch);
    * a legacy case with no declared mode reports that its blinding cannot be verified.
  Part 5 — data integrity:
    * identifiers with leading zeroes are preserved as text;
    * duplicate candidate ids and non-numeric values are rejected and leave the previous record intact;
    * an outcome row whose candidate id is not in the registry is rejected (unknown candidate);
    * contradictory responder rows are surfaced and EXCLUDED from scoring (never silent last-wins);
    * a repeated identical import is a harmless idempotent no-op; a genuine change versions the record with a
      correction reason and archives the previous version; an all-rejected upload leaves the prior intact.

CPU-only, stdlib + numpy, no network, no prompt text. Run: python tests/test_vaccine_audit.py
"""
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import vaccine_case as vc  # noqa: E402

FX = ROOT / "examples" / "vaccine-cases" / "four-candidate-check"


def _assert(cond, msg):
    if not cond:
        raise AssertionError(msg)


def _store():
    return vc.VaccineCaseStore(Path(tempfile.mkdtemp(prefix="vaudit-")))


def _fx(name):
    return (FX / name).read_text()


def _fresh_case(study_mode=None, patient="AUDIT1"):
    """A fresh coded case with the four candidates (A,B,C,D) imported, no biological evidence."""
    store = _store()
    case = store.create(title="Audit", patient=patient, tumour_type="melanoma",
                        specimen="S1", specimen_type="tumour", study_mode=study_mode)
    case.import_csv("candidates", _fx("candidates.csv"))
    return case


# ----------------------------------------------------------------- Part 2: registry authoritative
def test_registry_is_authoritative_even_with_no_evidence():
    case = _fresh_case()
    mx = case.evidence_matrix()
    rows = mx["candidates"]
    _assert([r["candidate_id"] for r in rows] == ["A", "B", "C", "D"],
            f"all four accepted candidates must appear as matrix rows, got {[r['candidate_id'] for r in rows]}")
    _assert(mx.get("n_candidates") == 4, "matrix must report 4 candidates")
    for r in rows:
        for q in ("expressed", "displayed", "recognized_before", "induced_after"):
            _assert(r[q]["state"] == "unknown",
                    f"{r['candidate_id']} {q} must be unknown when no evidence was uploaded")
    _assert("registry" in (mx.get("candidate_identity_source") or "").lower(),
            "candidate identity must be sourced from the validated registry")
    # ranking controls get their candidate list from the matrix, so it must be non-empty
    _assert(mx["candidates"], "the matrix candidate list (which the ranking UI reads) must be populated")


def test_can_record_and_freeze_ranking_without_any_outcomes():
    case = _fresh_case()
    case.import_csv("ranking", _fx("ranking.csv"))
    _assert(case.recorded_ranking()["case_ranking"] == ["A", "B", "C", "D"], "ranking recorded in order")
    fr = case.freeze_ranking()
    _assert(fr["lock"]["frozen"] is True, "ranking must freeze with no outcomes present")
    _assert(not case._measured_outcomes(), "no outcomes should be present at freeze time")


# ----------------------------------------------------------------- Part 3: scoring math
def _frozen_four(study_mode="blinded"):
    case = _fresh_case(study_mode=study_mode)
    case.import_csv("ranking", _fx("ranking.csv"))  # A,B,C,D
    case.freeze_ranking()
    return case


def test_indeterminate_top3_preserves_positions_and_denominators():
    case = _frozen_four()
    case.import_csv("outcomes", _fx("outcomes-A-unknown-B-neg-C-neg-D-pos.csv"))
    cmp = case.compare_recorded_vs_measured()
    _assert(cmp["supported"], "comparison must be supported once outcomes are imported")
    lab = next(m for m in cmp["methods"] if m["source"] == "lab (frozen)")
    _assert(lab["top"] == ["A", "B", "C"], f"top-3 must be the frozen order A,B,C, got {lab['top']}")
    _assert(lab["result"] == "indeterminate",
            f"A-unknown/B-neg/C-neg top-3 with an unmeasured slot must be INDETERMINATE, got {lab['result']}")
    _assert(lab["measured_in_top"] == 2 and lab["unmeasured_in_top"] == 1,
            "top-3 must be 2 measured + 1 unmeasured")
    _assert(lab["rank_of_first_responder"] == 4,
            f"D (the only responder) must be reported at its ORIGINAL rank 4, got {lab['rank_of_first_responder']}")
    _assert(cmp["measured_denominator"] == 3 and cmp["unmeasured_denominator"] == 1,
            f"denominators must be measured=3 / unmeasured=1, got {cmp['measured_denominator']}/"
            f"{cmp['unmeasured_denominator']}")


def test_hit_when_measured_responder_in_top3():
    case = _frozen_four()
    case.import_csv("outcomes", _fx("outcomes-hit.csv"))  # A no, B yes, C no, D no
    cmp = case.compare_recorded_vs_measured()
    lab = next(m for m in cmp["methods"] if m["source"] == "lab (frozen)")
    _assert(lab["result"] == "hit", f"a measured responder (B) inside top-3 must be a hit, got {lab['result']}")
    _assert(lab["rank_of_first_responder"] == 2, "first responder B is at rank 2")


def test_miss_when_top3_fully_measured_and_no_responder():
    case = _frozen_four()
    case.import_csv("outcomes", _fx("outcomes-miss.csv"))  # A no, B no, C no, D yes
    cmp = case.compare_recorded_vs_measured()
    lab = next(m for m in cmp["methods"] if m["source"] == "lab (frozen)")
    _assert(lab["top"] == ["A", "B", "C"], "top-3 unchanged by outcomes")
    _assert(lab["result"] == "miss",
            f"a fully-measured top-3 with no responder must be a MISS, got {lab['result']}")
    _assert(lab["rank_of_first_responder"] == 4, "the only responder D is at its original rank 4")


def test_unmeasured_candidate_never_dropped_to_pull_in_a_later_one():
    # the engine's scorer must take the top-k BEFORE looking at outcomes
    score = vc.VaccineCase._score_ranking(["A", "B", "C", "D"], {"B": False, "C": False, "D": True}, 3)
    _assert(score["top"] == ["A", "B", "C"],
            f"top-3 must be [A,B,C] regardless of D being the only measured positive, got {score['top']}")
    _assert(score["result"] == "indeterminate", "A unmeasured in the frozen top-3 => indeterminate")


# ----------------------------------------------------------------- Part 4: freeze-before-outcome / modes
def test_blinded_hides_post_vax_and_refuses_outcomes_before_freeze():
    case = _fresh_case(study_mode="blinded")
    case.import_csv("ranking", _fx("ranking.csv"))
    mx = case.evidence_matrix()
    _assert(mx["post_vaccination_withheld_blinded"] is True,
            "blinded mode must withhold the post-vaccination readout before the freeze")
    _assert(case.outcomes_released() is False, "outcomes must not be released before freeze in blinded mode")
    try:
        case.import_csv("outcomes", _fx("outcomes-hit.csv"))
        raise AssertionError("outcomes must be refused before the freeze")
    except vc.CaseError:
        pass


def test_frozen_record_is_complete():
    case = _frozen_four()
    lock = json.loads(case.ranking_lock_path().read_text())
    _assert(lock["study_mode"] == "blinded", "frozen record carries the study mode")
    plan = lock["evaluation_plan"]
    for k in ("budget", "endpoint", "comparator_selections", "model_version", "model_fingerprint"):
        _assert(k in plan, f"evaluation plan must carry {k}")
    _assert(lock["case_ranking"] == ["A", "B", "C", "D"], "frozen record carries the recorded order")
    fp = lock["candidate_registry_fingerprint"]
    _assert(fp["registry_ids"] == ["A", "B", "C", "D"] and fp["sha256"],
            "frozen record carries the candidate registry fingerprint")
    _assert("pretreatment_fingerprints" in fp, "frozen record carries per-candidate pretreatment fingerprints")


def test_comparators_scored_from_frozen_selection_not_recomputed():
    # the synthetic demo has a supported shortlist (its own demo model); freeze it, then add outcomes for a
    # couple of its candidates so the comparison runs and must use the FROZEN comparator selections.
    store = _store()
    demo = store.open_synthetic_demo()
    ids = demo._known_candidate_ids()
    demo.record_ranking(ids)
    fr = demo.freeze_ranking()
    frozen_qhl = fr["lock"]["evaluation_plan"]["comparator_selections"]["qhl_recognition_top_k"]
    # import outcomes (after freeze) for two candidates
    pid, spec = demo.meta["patient"], demo.meta["specimen"]
    rows = [{"candidate_id": ids[0], "patient": pid, "specimen": spec, "responder": "yes"},
            {"candidate_id": ids[1], "patient": pid, "specimen": spec, "responder": "no"}]
    demo.import_outcomes({"records": rows})
    cmp = demo.compare_recorded_vs_measured()
    _assert(cmp["comparators_scored_from_frozen_selection"] is True,
            "comparators must be scored from the frozen selection, not recomputed")
    qhl = next(m for m in cmp["methods"] if m["method"].startswith("Helios"))
    _assert(qhl["ranking"] == frozen_qhl, "the scored QHL top-k must equal the frozen selection")
    _assert(qhl["selection"] == "frozen at freeze time", "the QHL comparator must be marked frozen")


def test_post_freeze_design_input_change_is_blocked_and_detected():
    case = _frozen_four()
    # re-importing the candidate table after freeze is refused (prevents a silent change)
    try:
        case.import_csv("candidates", _fx("candidates.csv"))
        raise AssertionError("candidate re-import after freeze must be refused")
    except vc.CaseError:
        pass
    # an out-of-band change to the accepted file is detected by the registry fingerprint
    accp = case._input_path("candidates.json")
    obj = json.loads(accp.read_text())
    obj["records"][0]["mhc_allele"] = "TAMPER*99:99"
    accp.write_text(json.dumps(obj))
    status = case.frozen_inputs_status()
    _assert(status["changed"] is True, "a post-freeze change to a frozen design input must be detected")


def test_legacy_case_blinding_not_verifiable():
    case = _fresh_case(study_mode=None)
    _assert(case.study_mode() == "unspecified", "a case with no declared mode reports 'unspecified'")
    _assert(case.blinding_verifiable() is False, "an unspecified case's blinding cannot be verified")


def test_study_mode_fixed_after_freeze():
    case = _frozen_four(study_mode="blinded")
    try:
        case.set_study_mode("retrospective")
        raise AssertionError("study mode must not be changeable after the freeze")
    except vc.CaseError:
        pass


# ----------------------------------------------------------------- Part 5: data integrity
def test_leading_zero_identifiers_preserved():
    out = vc.csv_to_import("candidates", _fx("integrity/candidates-leading-zero.csv"))
    ids = [r["candidate_id"] for r in out["records"]]
    _assert(ids == ["0042", "0043"], f"leading zeroes must be preserved as text, got {ids}")


def test_duplicate_candidate_id_rejected_prior_intact():
    case = _fresh_case()
    before = case._known_candidate_ids()
    try:
        case.import_csv("candidates", _fx("integrity/candidates-duplicate-id.csv"))
        raise AssertionError("a duplicate candidate id must be rejected")
    except vc.CaseError as e:
        _assert("duplicate" in str(e).lower(), "the rejection must name the duplicate")
    _assert(case._known_candidate_ids() == before, "the previous accepted registry must be unchanged")


def test_invalid_numeric_rejected():
    case = _fresh_case()
    try:
        case.import_csv("candidates", _fx("integrity/candidates-invalid-number.csv"))
        raise AssertionError("a non-numeric value in a numeric column must be rejected")
    except vc.CaseError as e:
        _assert("non-numeric" in str(e).lower(), "the rejection must name the invalid number")


def test_unknown_candidate_outcome_rejected():
    # Atomic validation: a mix of one valid row (B) and one unknown-candidate row (Z) is REFUSED in full.
    # QHL never accepts only part of an outcomes file, so the valid row B is NOT kept on its own and
    # nothing from the upload (neither B nor Z) reaches the measured outcomes.
    case = _frozen_four()
    payload = {"records": [{"candidate_id": "B", "patient": "AUDIT1", "specimen": "S1", "responder": "no"},
                           {"candidate_id": "Z", "patient": "AUDIT1", "specimen": "S1", "responder": "yes"}]}
    try:
        case.import_outcomes(payload)
        raise AssertionError("an upload with an unknown-candidate row must be refused in full")
    except vc.CaseError as e:
        _assert("Z" in str(e) and "outcome_unknown_candidate" in str(e),
                "the refusal must name the unknown candidate Z and the reason")
    _assert("Z" not in case._measured_outcomes() and "B" not in case._measured_outcomes(),
            "nothing from a refused upload may reach the measured outcomes")


def test_conflicting_outcomes_refused_not_last_wins():
    # A self-contradictory outcomes upload (same candidate called both yes and no) is REFUSED, naming the
    # conflicted candidate, and never silently resolved to one row (not last-wins, not first-wins).
    case = _frozen_four()
    try:
        case.import_csv("outcomes", _fx("integrity/outcomes-conflicting.csv"))  # B yes + B no
        raise AssertionError("a self-contradictory outcomes upload must be refused")
    except vc.CaseError as e:
        _assert("B" in str(e) and "contradictory" in str(e).lower(),
                "the refusal must name the conflicted candidate B")
    _assert("B" not in case._measured_outcomes(),
            "nothing is stored for a refused contradictory upload (B must not be scored)")


def test_conflicting_outcomes_do_not_change_a_saved_result():
    # Save a valid result first, then attempt a replacement whose only change is a contradictory B repeat.
    # The contradictory upload must be refused and the previously saved result left exactly as it was.
    case = _frozen_four()
    case.import_csv("outcomes", _fx("outcomes-A-unknown-B-neg-C-neg-D-pos.csv"))
    before = dict(case._measured_outcomes())
    conflict = ("candidate_id,patient,specimen,responder,assay\n"
                "B,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n"
                "C,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n"
                "D,AUDIT1,S1,yes,ex vivo IFN-g ELISPOT\n"
                "B,AUDIT1,S1,yes,ex vivo IFN-g ELISPOT\n")
    try:
        case.import_csv("outcomes", conflict)
        raise AssertionError("a contradictory replacement must be refused")
    except vc.CaseError:
        pass
    _assert(dict(case._measured_outcomes()) == before,
            "the previously saved outcomes result must be left unchanged by a refused contradictory upload")


def test_wrong_patient_and_undeclared_specimen_rejected():
    for name, reason in (("integrity/outcomes-wrong-patient.csv", "outcome_patient_mismatch"),
                         ("integrity/outcomes-undeclared-specimen.csv", "outcome_specimen_not_in_case")):
        case = _frozen_four()
        try:
            case.import_csv("outcomes", _fx(name))
            raise AssertionError(f"{name} should have every row rejected -> refused")
        except vc.CaseError as e:
            msg = str(e).lower()
            _assert("refused" in msg and "failed validation" in msg,
                    f"{name} must be refused leaving prior intact")


def test_idempotent_reimport_and_versioned_correction():
    case = _frozen_four()
    r1 = case.import_csv("outcomes", _fx("outcomes-A-unknown-B-neg-C-neg-D-pos.csv"))
    _assert(r1["version"] == 1 and r1["unchanged"] is False, "first import is version 1")
    r2 = case.import_csv("outcomes", _fx("outcomes-A-unknown-B-neg-C-neg-D-pos.csv"))
    _assert(r2["unchanged"] is True and r2["version"] == 1, "identical re-import is an idempotent no-op")
    r3 = case.import_outcomes(vc.csv_to_import("outcomes", _fx("outcomes-hit.csv")),
                              reason="re-read ELISPOT plate")
    _assert(r3["version"] == 2 and r3["unchanged"] is False, "a genuine change bumps the version")
    audit = case.input_versions("outcomes.json")["audit"]
    _assert(any(a.get("reason") == "re-read ELISPOT plate" for a in audit),
            "the correction reason must be recorded in the audit trail")
    _assert((case._versions_dir() / "outcomes.json.v1.json").exists(),
            "the previous version must be archived")


def test_all_rejected_upload_preserves_prior():
    case = _frozen_four()
    case.import_csv("outcomes", _fx("outcomes-A-unknown-B-neg-C-neg-D-pos.csv"))
    before = dict(case._measured_outcomes())
    try:
        case.import_csv("outcomes", _fx("integrity/outcomes-unknown-id.csv"))  # all rows unknown id
        raise AssertionError("an all-rejected upload must be refused")
    except vc.CaseError:
        pass
    _assert(dict(case._measured_outcomes()) == before,
            "the previously accepted outcomes must survive an all-rejected upload")


# ------------------------------------------------- PART 1 (independent review): atomic outcome replacement
#   An invalid outcomes upload must preserve the previous accepted result, version, fingerprint and audit
#   history; a legitimate correction needs an explicit reason. CSVs are built inline so the test states the
#   exact rows it depends on.
_HIT_CSV = ("candidate_id,patient,specimen,responder,assay\n"
            "A,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n"
            "B,AUDIT1,S1,yes,ex vivo IFN-g ELISPOT\n"     # B is in the frozen top-3 -> HIT
            "C,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n"
            "D,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n")
_MISS_CSV = ("candidate_id,patient,specimen,responder,assay\n"
             "A,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n"
             "B,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n"
             "C,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n"
             "D,AUDIT1,S1,yes,ex vivo IFN-g ELISPOT\n")   # only responder is D at rank 4 -> MISS
_INDETERMINATE_CSV = ("candidate_id,patient,specimen,responder,assay\n"
                      "A,AUDIT1,S1,,ex vivo IFN-g ELISPOT\n"   # A unmeasured in the top-3 -> indeterminate
                      "B,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n"
                      "C,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n"
                      "D,AUDIT1,S1,yes,ex vivo IFN-g ELISPOT\n")
# a would-be replacement that smuggles in an unregistered candidate X (the exact independent-review case)
_UNKNOWN_ID_CSV = ("candidate_id,patient,specimen,responder,assay\n"
                   "A,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n"
                   "B,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n"
                   "C,AUDIT1,S1,no,ex vivo IFN-g ELISPOT\n"
                   "D,AUDIT1,S1,yes,ex vivo IFN-g ELISPOT\n"
                   "X,AUDIT1,S1,yes,ex vivo IFN-g ELISPOT\n")


# a paired pre/post readout for one candidate (D), used to exercise prior outcome exposure before freeze
_PREPOST = {"records": [{"candidate_id": "D", "patient": "AUDIT1", "specimen": "S1",
                         "prevax": 0, "postvax": 8, "threshold": 1, "assay": "Synthetic check",
                         "source": {"citation": "SYNTHETIC"}}]}


def _lab_result(case):
    cmp = case.compare_recorded_vs_measured()
    return next(m for m in cmp["methods"] if m["source"] == "lab (frozen)")["result"]


def _assert_record_frozen_at(case, expected_result, expected_version, expected_sha):
    iv = case.input_versions("outcomes.json")
    _assert(_lab_result(case) == expected_result,
            f"saved verdict must stay {expected_result}, got {_lab_result(case)}")
    _assert(iv["version"] == expected_version,
            f"accepted version must stay {expected_version}, got {iv['version']}")
    _assert(iv["content_sha256"] == expected_sha, "the accepted fingerprint must be unchanged")


def test_invalid_replacement_preserves_saved_hit():
    # The exact defect from the independent review: a saved HIT, then an outcomes file that would flip the
    # verdict to MISS but also carries an unregistered candidate X. The whole upload must be refused and the
    # accepted record, version, fingerprint and HIT verdict left exactly as they were.
    case = _frozen_four()
    r1 = case.import_csv("outcomes", _HIT_CSV)
    _assert(r1["version"] == 1 and _lab_result(case) == "hit", "a HIT is saved as version 1")
    before = dict(case._measured_outcomes())
    sha = case.input_versions("outcomes.json")["content_sha256"]
    try:
        case.import_csv("outcomes", _UNKNOWN_ID_CSV, reason="re-read plate")
        raise AssertionError("an upload with an unregistered candidate must be refused in full")
    except vc.CaseError as e:
        _assert("X" in str(e), "the refusal must name the unregistered candidate X")
    _assert_record_frozen_at(case, "hit", 1, sha)
    _assert(dict(case._measured_outcomes()) == before, "the measured outcomes must be unchanged")
    _assert("X" not in case._measured_outcomes(), "the unregistered X must never be stored")


def test_invalid_replacement_preserves_saved_miss_and_indeterminate():
    # The same guarantee must hold over a saved MISS and a saved INDETERMINATE, not only over a HIT.
    for valid_csv, verdict in ((_MISS_CSV, "miss"), (_INDETERMINATE_CSV, "indeterminate")):
        case = _frozen_four()
        case.import_csv("outcomes", valid_csv)
        _assert(_lab_result(case) == verdict, f"the saved verdict must be {verdict}")
        sha = case.input_versions("outcomes.json")["content_sha256"]
        try:
            case.import_csv("outcomes", _UNKNOWN_ID_CSV, reason="re-read plate")
            raise AssertionError(f"an invalid replacement over a saved {verdict} must be refused")
        except vc.CaseError:
            pass
        _assert_record_frozen_at(case, verdict, 1, sha)


def test_legitimate_correction_requires_explicit_reason():
    # A fully-valid replacement that changes the accepted record is a correction and is refused until an
    # explicit reason is given; the prior verdict and version are preserved until then. With a reason it is
    # accepted as version 2, the verdict updates, the reason is in the audit trail and the prior is archived.
    case = _frozen_four()
    case.import_csv("outcomes", _HIT_CSV)
    try:
        case.import_csv("outcomes", _MISS_CSV)   # valid rows, but no reason for the change
        raise AssertionError("a correction to the accepted record must require an explicit reason")
    except vc.CaseError as e:
        _assert("reason" in str(e).lower(), "the refusal must ask for a correction reason")
    _assert(_lab_result(case) == "hit" and case.input_versions("outcomes.json")["version"] == 1,
            "until a reason is given the prior HIT and its version are preserved")
    note = case.import_csv("outcomes", _MISS_CSV, reason="ELISPOT plate re-read: B below threshold on repeat")
    _assert(note["version"] == 2 and _lab_result(case) == "miss",
            "with a reason the correction is accepted as version 2 and the verdict updates")
    audit = case.input_versions("outcomes.json")["audit"]
    _assert(any("re-read" in (a.get("reason") or "") for a in audit),
            "the correction reason must be recorded in the audit trail")
    _assert((case._versions_dir() / "outcomes.json.v1.json").exists(), "the prior version must be archived")


def test_invalid_replacement_preserved_across_restart():
    # The preserved record and the refusal of an invalid replacement must survive a process restart: a fresh
    # store opened from disk still shows the saved HIT at version 1 and still refuses the invalid upload.
    store = _store()
    case = store.create(title="Audit", patient="AUDIT1", tumour_type="melanoma",
                        specimen="S1", specimen_type="tumour", study_mode="blinded")
    case.import_csv("candidates", _fx("candidates.csv"))
    case.import_csv("ranking", _fx("ranking.csv"))
    case.freeze_ranking()
    case.import_csv("outcomes", _HIT_CSV)
    cid = case.case_id
    sha = case.input_versions("outcomes.json")["content_sha256"]
    reopened = vc.VaccineCaseStore(store.root).open(cid)        # simulated restart
    _assert_record_frozen_at(reopened, "hit", 1, sha)
    try:
        reopened.import_csv("outcomes", _UNKNOWN_ID_CSV, reason="re-read plate")
        raise AssertionError("after restart an invalid replacement must still be refused")
    except vc.CaseError:
        pass
    _assert_record_frozen_at(reopened, "hit", 1, sha)


# ---------------------------------------- PART 2 (independent review): exposure makes blinding unverifiable
def test_prior_outcome_exposure_makes_blinding_unverifiable_and_is_irreversible():
    # A case created WITHOUT a declared study mode that displays a paired pre/post outcome before the freeze
    # has exposed an outcome. Declaring "blinded" afterwards must NOT make the record claim verified blinding:
    # the exposure fact is persistent and irreversible, and the exported record must carry it.
    case = _fresh_case(study_mode=None)
    case.import_json("prepost", _PREPOST)
    _assert(case.outcome_exposed_before_freeze() is True,
            "displaying a paired outcome before the freeze must record outcome exposure")
    note = case.set_study_mode("blinded")
    _assert(note.get("blinding_verifiable") is False,
            "declaring blinded AFTER exposure must not report verifiable blinding")
    _assert("warning" in note, "declaring blinded after exposure must warn")
    case.import_csv("ranking", _fx("ranking.csv"))
    case.freeze_ranking()
    rec = case.export_record()
    _assert(rec["study_mode"] == "blinded", "the declared mode is recorded")
    _assert(rec["blinding_verifiable"] is False,
            "the exported record must NOT claim verified blinding after prior exposure")
    _assert(rec["outcome_exposed_before_freeze"] is True,
            "the exported record must carry the irreversible exposure fact")


def test_exposure_fact_survives_restart_and_cannot_be_cleared():
    # The exposure fact persists across a restart and cannot be undone by re-declaring the mode.
    store = _store()
    case = store.create(title="Audit", patient="AUDIT1", tumour_type="melanoma",
                        specimen="S1", specimen_type="tumour", study_mode=None)
    case.import_csv("candidates", _fx("candidates.csv"))
    case.import_json("prepost", _PREPOST)
    cid = case.case_id
    reopened = vc.VaccineCaseStore(store.root).open(cid)
    _assert(reopened.outcome_exposed_before_freeze() is True, "exposure must persist across restart")
    _assert(reopened.blinding_verifiable() is False, "blinding stays unverifiable across restart")
    reopened.set_study_mode("blinded")
    _assert(reopened.outcome_exposed_before_freeze() is True,
            "re-declaring the mode must not clear the exposure fact")
    _assert(reopened.blinding_verifiable() is False, "blinding remains unverifiable")


def test_blinded_from_creation_protects_outcomes_and_stays_verifiable():
    # A case declared blinded from creation never exposes an outcome, so its blinding remains verifiable
    # through the freeze. The paired readout stays withheld until the release point.
    case = _fresh_case(study_mode="blinded")
    case.import_json("prepost", _PREPOST)
    _assert(case.outcome_exposed_before_freeze() is False,
            "a blinded-from-start case must not expose the paired outcome on import")
    mx = case.evidence_matrix()
    _assert(mx.get("post_vaccination_withheld_blinded") is True,
            "the post-vaccination readout must be withheld before the freeze in blinded mode")
    case.import_csv("ranking", _fx("ranking.csv"))
    case.freeze_ranking()
    _assert(case.blinding_verifiable() is True,
            "a blinded-from-start case with no exposure keeps verifiable blinding after the freeze")


def main():
    tests = [
        test_registry_is_authoritative_even_with_no_evidence,
        test_can_record_and_freeze_ranking_without_any_outcomes,
        test_indeterminate_top3_preserves_positions_and_denominators,
        test_hit_when_measured_responder_in_top3,
        test_miss_when_top3_fully_measured_and_no_responder,
        test_unmeasured_candidate_never_dropped_to_pull_in_a_later_one,
        test_blinded_hides_post_vax_and_refuses_outcomes_before_freeze,
        test_frozen_record_is_complete,
        test_comparators_scored_from_frozen_selection_not_recomputed,
        test_post_freeze_design_input_change_is_blocked_and_detected,
        test_legacy_case_blinding_not_verifiable,
        test_study_mode_fixed_after_freeze,
        test_leading_zero_identifiers_preserved,
        test_duplicate_candidate_id_rejected_prior_intact,
        test_invalid_numeric_rejected,
        test_unknown_candidate_outcome_rejected,
        test_conflicting_outcomes_refused_not_last_wins,
        test_conflicting_outcomes_do_not_change_a_saved_result,
        test_wrong_patient_and_undeclared_specimen_rejected,
        test_idempotent_reimport_and_versioned_correction,
        test_all_rejected_upload_preserves_prior,
        test_invalid_replacement_preserves_saved_hit,
        test_invalid_replacement_preserves_saved_miss_and_indeterminate,
        test_legitimate_correction_requires_explicit_reason,
        test_invalid_replacement_preserved_across_restart,
        test_prior_outcome_exposure_makes_blinding_unverifiable_and_is_irreversible,
        test_exposure_fact_survives_restart_and_cannot_be_cleared,
        test_blinded_from_creation_protects_outcomes_and_stays_verifiable,
    ]
    for t in tests:
        print(f"- {t.__name__}")
        t()
    print(f"\nAll {len(tests)} vaccine_audit tests passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
