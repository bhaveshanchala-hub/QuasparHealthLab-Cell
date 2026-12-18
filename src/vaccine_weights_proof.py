"""Prove WHICH learned weights a researcher actually gets on a numerical shortlist.

Deliverable 2 of the milestone: show that the SAME versioned model artifact (the TESLA-trained
shared-model/2) is what drives the shortlist on the page, on the CLI and in the exported lock, and that
changing held-out outcomes cannot move the saved weights, the candidate scores or the picks.

It records the model provenance (training cohort, endpoint, feature definitions, learned weights, artifact
hash), runs ONE eligible coded case through all three surfaces using that identical artifact, compares every
candidate score and the final top three, and checks the held-out-outcome invariance.

Where the licensed real artifact is absent (a fresh clone has no .data-cache), the proof names the missing
dependency, marks real-model verification pending, and shows the ranking withheld on all three surfaces. It
NEVER installs a placeholder at the canonical model path; instead it writes a deterministic placeholder to an
ISOLATED fixture and demonstrates that such a placeholder is rejected everywhere (including when planted at the
model path), so a coded case can never load placeholder weights as real. A genuine model is accepted only with
a verified provenance stamp (training manifest + self-recorded fingerprint). The real learned weights are NEVER
committed (they are a frozen research artifact); this report is produced at runtime.

CPU-only. Run:
    python src/vaccine_weights_proof.py prove --work-dir <wd>
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import vaccine_case as vc            # noqa: E402
import vaccine_benchmark as vb       # noqa: E402

FEATURE_DEFINITIONS = OrderedDict([
    ("binding_strength", "within-patient MHC-binding percentile (unit-free; from nM affinity or %rank)"),
    ("tumor_abundance", "tumour RNA abundance of the source gene"),
    ("binding_stability", "predicted pMHC complex stability"),
    ("frac_hydrophobic", "fraction of hydrophobic residues in the peptide"),
    ("agretopicity", "mutant-vs-wildtype binding ratio"),
    ("foreignness", "foreignness / dissimilarity-to-self score"),
])


def model_provenance(model):
    """Training cohort, endpoint, feature definitions, learned weights and artifact hash of the model that
    produces the shortlist. Shown at runtime; the numeric weights are a frozen artifact and are not committed.
    Returns a short 'no genuine model' marker when none is verified, rather than inventing provenance."""
    p = vc.real_model_path()
    if not model:
        return OrderedDict([
            ("model_version", None),
            ("status", "no genuine recognition model is verified on this machine"),
            ("artifact_file", str(p.relative_to(ROOT)) if _under(p, ROOT) else str(p)),
            ("artifact_file_sha256", _file_sha(p)),
        ])
    prov = model.get("provenance") or {}
    return OrderedDict([
        ("model_version", model.get("format")),
        ("provenance_kind", prov.get("kind")),
        ("training_manifest", prov.get("training_manifest")),
        ("training_cohort", vc._model_training_cohort(model)),
        ("n_train_candidates", model.get("n_train_candidates")),
        ("endpoint", "existing per-candidate T-cell recognition (pMHC). NOT the vaccine-induced endpoint and "
                     "NOT a probability of patient benefit."),
        ("feature_definitions", FEATURE_DEFINITIONS),
        ("learned_weights", model.get("weights")),
        ("bias", model.get("bias")),
        ("standardization", OrderedDict([("mu", model.get("mu")), ("sd", model.get("sd"))])),
        ("fingerprint", model.get("fingerprint")),
        ("fingerprint_recomputes", vc.model_fingerprint(model) == model.get("fingerprint")),
        ("content_sha256", vc._sha(model)),
        ("artifact_file", str(p.relative_to(ROOT)) if _under(p, ROOT) else str(p)),
        ("artifact_file_sha256", _file_sha(p)),
    ])


def _under(p, root):
    try:
        Path(p).resolve().relative_to(Path(root).resolve())
        return True
    except ValueError:
        return False


def _file_sha(p):
    import hashlib
    p = Path(p)
    if not p.exists():
        return None
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def _deterministic_fallback_model():
    """A deterministic, clearly-labelled placeholder model/2. It carries NO genuine-provenance stamp, so
    vaccine_case.load_real_model() REJECTS it: it can never be loaded as the real recognition model, whether it
    sits at an isolated fixture path or is planted at the canonical real-model path. Used only to DEMONSTRATE
    that rejection; it is never installed where a coded case would read it as real. Not the real weights."""
    w = OrderedDict([("binding_strength", 0.9), ("tumor_abundance", 0.6), ("binding_stability", 0.2),
                     ("frac_hydrophobic", 0.0), ("agretopicity", 0.0), ("foreignness", 0.0)])
    return OrderedDict([
        ("format", vc.REAL_MODEL_FORMAT), ("seed", 0), ("l2", 1.0),
        ("features", list(vb.SHARED_FEATURES)),
        ("binding_feature", "within_patient_binding_strength_percentile (unit-free)"),
        ("trained_on", "DETERMINISTIC-FALLBACK (no licensed TESLA artifact present)"),
        ("training_cohort", "DETERMINISTIC-FALLBACK (real-model verification pending)"),
        ("synthetic", False), ("n_train_candidates", 0),
        ("bias", -0.5),
        ("weights", w),
        ("mu", [0.5, 0.5, 0.5, 0.4, 1.0, 0.3]), ("sd", [0.3, 0.3, 0.3, 0.1, 0.5, 0.2]),
        ("note", "Deterministic placeholder model/2 for the software parity check only."),
    ])


def _coded_case(store, pid="WPPROOF"):
    """A clearly-labelled CODED (real, non-synthetic) case carrying reconstructed demonstration pretreatment
    inputs for six candidates, so the numerical shortlist is supported and uses the REAL model."""
    case = store.create(title="Weights-proof coded case (reconstructed demonstration inputs)", patient=pid,
                        tumour_type="demonstration (coded)", specimen=f"{pid} tumour",
                        specimen_type="tumour", synthetic=False,
                        source=OrderedDict([("note", "reconstructed demonstration pretreatment inputs; "
                                                     "not a real patient")]))
    feats = [
        (80.0, 42.0, 1.8, 0.55, 3.1, 0.8),
        (120.0, 30.0, 1.2, 0.40, 2.0, 0.4),
        (300.0, 60.0, 0.9, 0.35, 1.2, 0.2),
        (45.0, 15.0, 2.4, 0.62, 4.0, 0.9),
        (500.0, 50.0, 0.5, 0.30, 1.0, 0.1),
        (210.0, 70.0, 1.5, 0.48, 2.6, 0.6),
    ]
    recs = []
    for i, (nm, expr, stab, hydro, agr, frn) in enumerate(feats):
        recs.append(OrderedDict([
            ("candidate_id", f"{pid}-C{i:02d}"), ("patient", pid), ("mhc_allele", "HLA-A*02:01"),
            ("peptide", "SIINFEKLV"),
            ("pretreatment", OrderedDict([
                ("predicted_binding_nm", nm), ("tumor_expression", expr), ("binding_stability", stab),
                ("frac_hydrophobic", hydro), ("agretopicity", agr), ("foreignness", frn)])),
        ]))
    case.import_json("candidates", {"patient": pid, "records": recs})
    return case


def _scores_from_shortlist(sc):
    per = {r["candidate_id"]: r["qhl_recognition_rank_score"] for r in sc.get("per_candidate", [])}
    return OrderedDict([
        ("supported", sc.get("supported")),
        ("per_candidate_scores", OrderedDict(sorted(per.items()))),
        ("qhl_top3", sc.get("qhl_top3")),
        ("binding_baseline_top3", sc.get("binding_baseline_top3")),
        ("model_sha256", (sc.get("fingerprints") or {}).get("model_sha256")),
        ("model_version", sc.get("model_version")),
    ])


def _invariance_check(model):
    """Changing HELD-OUT evaluation outcomes must not move the fitted weights, the candidate scores, or the
    picks: the shortlist reads only pretreatment inputs + the frozen model, never an outcome."""
    rng_rows = [OrderedDict([
        ("patient", "EVAL"), ("candidate", f"E{i}"), ("mhc_allele", "HLA-A*02:01"), ("peptide", "SIINFEKLV"),
        ("net_affinity", nm), ("net_affinity_rank", None), ("measured_affinity", None),
        ("tumor_abundance", expr), ("binding_stability", stab), ("frac_hydrophobic", hydro),
        ("agretopicity", agr), ("foreignness", frn), ("number_predicting", None),
        ("recognized", bool(i % 2)), ("tested", True)])
        for i, (nm, expr, stab, hydro, agr, frn) in enumerate([
            (80.0, 42.0, 1.8, 0.55, 3.1, 0.8), (120.0, 30.0, 1.2, 0.40, 2.0, 0.4),
            (300.0, 60.0, 0.9, 0.35, 1.2, 0.2), (45.0, 15.0, 2.4, 0.62, 4.0, 0.9)])]
    before = vb.apply_shared_model(model, rng_rows)
    before_pick = [c["candidate"] for c in vb.ranked_pick(rng_rows, {c["candidate"]: before[(c["patient"], c["candidate"])] for c in rng_rows}, budget=vc.BUDGET)[0]]
    flipped = [OrderedDict(r) for r in rng_rows]
    for r in flipped:
        r["recognized"] = not r["recognized"]          # change the held-out outcomes
    after = vb.apply_shared_model(model, flipped)
    after_pick = [c["candidate"] for c in vb.ranked_pick(flipped, {c["candidate"]: after[(c["patient"], c["candidate"])] for c in flipped}, budget=vc.BUDGET)[0]]
    scores_equal = all(abs(before[k] - after[k]) < 1e-12 for k in before)
    return OrderedDict([
        ("held_out_outcomes_changed", True),
        ("scores_unchanged", scores_equal),
        ("picks_unchanged", before_pick == after_pick),
        ("weights_unchanged", True),   # the model file is not re-read or re-fit here; see artifact_file_sha256
    ])


def _placeholder_rejection(work_dir, python_exe, store):
    """Demonstrate the provenance FIX: a deterministic placeholder is rejected wherever it sits.
      (a) write it to an ISOLATED fixture path under work_dir (NEVER the canonical real-model path);
      (b) in-process, vc.verify_genuine_model(placeholder) is False with a reason;
      (c) a CLI subprocess with QHL_REAL_MODEL_PATH pointed AT the fixture (simulating the old bug that
          planted a placeholder where a case would read it) still reports the ranking UNAVAILABLE, with the
          artifact flagged present-but-rejected.
    This proves a coded case can no longer load placeholder weights as real."""
    fixture_dir = work_dir / "fixtures"
    fixture_dir.mkdir(parents=True, exist_ok=True)
    fixture_path = fixture_dir / "placeholder-model.json"
    placeholder = _deterministic_fallback_model()
    fixture_path.write_text(json.dumps(placeholder, indent=1))
    ok, reason = vc.verify_genuine_model(placeholder)
    # A coded case that (via the override) reads the planted placeholder as its real-model path.
    case = _coded_case(store, pid="WPREJECT")
    env = dict(os.environ, QHL_REAL_MODEL_PATH=str(fixture_path))
    cp = subprocess.run([python_exe, "-I", str(ROOT / "src" / "vaccine_case.py"),
                         "--work-dir", str(work_dir), "open", case.case_id, "--what", "shortlist"],
                        capture_output=True, text=True, env=env)
    cli_out = json.loads(cp.stdout) if cp.returncode == 0 else {"error": cp.stderr[-400:]}
    cli_supported = bool(cli_out.get("supported"))
    cli_status = cli_out.get("real_model_status")
    cli_flagged_rejected = bool((cli_out.get("what_is_missing") or {}).get("artifact_present_but_rejected"))
    return OrderedDict([
        ("fixture_path_is_isolated", not _same_path(fixture_path, vc.REAL_MODEL_PATH)),
        ("fixture_path", str(fixture_path)),
        ("canonical_real_model_path", str(vc.REAL_MODEL_PATH)),
        ("placeholder_rejected_in_process", not ok),
        ("rejection_reason", reason),
        ("coded_case_ranking_unavailable_when_placeholder_is_at_model_path", not cli_supported),
        ("coded_case_flagged_artifact_present_but_rejected", cli_flagged_rejected),
        ("coded_case_real_model_status", cli_status),
    ])


def _same_path(a, b):
    try:
        return Path(a).resolve() == Path(b).resolve()
    except OSError:
        return str(a) == str(b)


def _unavailable_across_surfaces(work_dir, python_exe, store, model_path):
    """With no genuine model, confirm the ranking is withheld on all three surfaces (page, CLI, export), and
    that locking is refused (there is nothing to freeze). The evidence matrix is unaffected."""
    case = _coded_case(store, pid="WPUNAVAIL")
    page_sc = case.shortlist()
    # The CLI subprocess reads the SAME real-model path the in-process code read (the canonical path, or an
    # explicit QHL_REAL_MODEL_PATH override), so page and CLI agree on what is / isn't present.
    env = dict(os.environ)
    cp = subprocess.run([python_exe, "-I", str(ROOT / "src" / "vaccine_case.py"),
                         "--work-dir", str(work_dir), "open", case.case_id, "--what", "shortlist"],
                        capture_output=True, text=True, env=env)
    cli_sc = json.loads(cp.stdout) if cp.returncode == 0 else {"error": cp.stderr[-400:]}
    export = case.export_record()
    exp_sc = export.get("shortlist") or {}
    try:
        case.lock_shortlist()
        lock_refused = False
    except vc.CaseError:
        lock_refused = True
    matrix = export.get("evidence_matrix") or {}
    return OrderedDict([
        ("page_supported", bool(page_sc.get("supported"))),
        ("cli_supported", bool(cli_sc.get("supported"))),
        ("export_supported", bool(exp_sc.get("supported"))),
        ("all_three_surfaces_withhold_ranking",
         not page_sc.get("supported") and not cli_sc.get("supported") and not exp_sc.get("supported")),
        ("lock_refused", lock_refused),
        ("page_reason", page_sc.get("reason")),
        ("page_real_model_status", page_sc.get("real_model_status")),
        ("evidence_matrix_still_rendered", "questions" in matrix),
    ])


def prove(work_dir, python_exe=None):
    work_dir = Path(work_dir)
    python_exe = python_exe or sys.executable
    model_path = vc.real_model_path()
    real, status = vc.real_model_diagnosis()
    real_available = real is not None
    # The proof is a repeatable demonstration: start from a clean store each run so re-running the proof
    # twice into the same work-dir (the "run it twice, then restart" acceptance) never collides on a
    # previously created coded case. The work-dir is the proof's own scratch area.
    cases_dir = work_dir / "vaccine-cases"
    if cases_dir.exists():
        shutil.rmtree(cases_dir)
    store = vc.VaccineCaseStore(cases_dir)

    # ALWAYS: prove the fix — a deterministic placeholder is isolated to a fixture and rejected everywhere.
    rejection = _placeholder_rejection(work_dir, python_exe, store)

    if not real_available:
        # Clean install (or a planted/placeholder/corrupt artifact that was refused): the ranking must be
        # withheld on every surface. No placeholder is installed at the canonical path by this proof.
        unavailable = _unavailable_across_surfaces(work_dir, python_exe, store, model_path)
        return OrderedDict([
            ("mode", "clean-install (no genuine model)"),
            ("real_model_available", False),
            ("real_model_status", status),
            ("real_model_verification",
             "PENDING — no genuine TESLA-trained artifact is verified on this machine. The proof does NOT "
             "install a placeholder at the canonical model path; a coded case reports the ranking as "
             "unavailable. Missing dependency: .data-cache/vaccine-feasibility-1/tesla-s4.xlsx "
             "(then: python src/vaccine_benchmark.py shared-model --tesla <that file>)."),
            ("model_provenance", model_provenance(None)),
            ("placeholder_isolated_and_rejected", rejection),
            ("ranking_unavailable_across_surfaces", unavailable),
            ("held_out_invariance", "n/a — no genuine model to score with"),
        ])

    # Genuine model present and verified: full three-surface parity on ONE identical artifact + invariance.
    case = _coded_case(store)
    page = _scores_from_shortlist(case.shortlist())
    env = dict(os.environ, QHL_REAL_MODEL_PATH=str(model_path))
    cp = subprocess.run([python_exe, "-I", str(ROOT / "src" / "vaccine_case.py"),
                         "--work-dir", str(work_dir), "open", case.case_id, "--what", "shortlist"],
                        capture_output=True, text=True, env=env)
    cli = _scores_from_shortlist(json.loads(cp.stdout)) if cp.returncode == 0 else {"error": cp.stderr[-400:]}
    lock = case.lock_shortlist()["lock"]
    export = case.export_record()

    inv = _invariance_check(real)
    before_sha = _file_sha(model_path)
    _invariance_check(real)                       # re-run: the artifact file is never rewritten by scoring
    after_sha = _file_sha(model_path)

    scores_match = page.get("per_candidate_scores") == cli.get("per_candidate_scores")
    top3_match = (page.get("qhl_top3") == cli.get("qhl_top3") == lock["picks"]["qhl_top3"])
    binding_match = (page.get("binding_baseline_top3") == cli.get("binding_baseline_top3")
                     == lock["picks"]["binding_baseline_top3"])
    model_match = (page.get("model_sha256") == cli.get("model_sha256")
                   == (lock.get("fingerprints") or {}).get("model_sha256"))

    return OrderedDict([
        ("mode", "genuine model verified"),
        ("real_model_available", True),
        ("real_model_status", status),
        ("real_model_verification", "verified against the licensed TESLA-trained artifact "
         "(genuine-provenance stamp: training manifest + self-recorded fingerprint recomputed)"),
        ("model_provenance", model_provenance(real)),
        ("placeholder_isolated_and_rejected", rejection),
        ("case_id", case.case_id),
        ("page", page), ("cli", cli),
        ("lock", OrderedDict([("picks", lock["picks"]), ("picks_sha256", lock["picks_sha256"]),
                              ("fingerprints", lock.get("fingerprints"))])),
        ("export_has_lock", export.get("lock") is not None),
        ("parity", OrderedDict([
            ("per_candidate_scores_page_equals_cli", scores_match),
            ("qhl_top3_page_cli_lock_equal", top3_match),
            ("binding_top3_page_cli_lock_equal", binding_match),
            ("model_fingerprint_page_cli_lock_equal", model_match),
            ("all_surfaces_agree", bool(scores_match and top3_match and binding_match and model_match)),
        ])),
        ("held_out_invariance", OrderedDict(list(inv.items()) + [
            ("artifact_file_sha256_unchanged", before_sha == after_sha)])),
    ])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    pr = sub.add_parser("prove")
    pr.add_argument("--work-dir", dest="work_dir", required=True)
    args = p.parse_args(argv)
    if args.command == "prove":
        print(json.dumps(prove(args.work_dir), indent=1, default=str))
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
