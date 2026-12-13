"""Immutable, versioned evaluation RECORDS for the Zhao held-out evaluation (Part 2 of the reliability milestone).

A completed evaluation is written ONCE to a persistent record. The researcher-facing page reads that record;
opening a page, switching patients, refreshing the browser or restarting the server never retrains or rescores
a completed evaluation. Scoring reads the FROZEN selections stored in the record; it does not re-rank.

A record is a self-contained, content-fingerprinted JSON document holding:
  * schema_version, run_id, created_utc
  * dataset_fingerprint  : source citation + workbook sha256 + target count (detects changed inputs)
  * training_manifest    : development patient ids
  * evaluation_manifest  : held-out patient ids + patients excluded from the primary
  * model                : version/format, fingerprint, learned coefficients, preprocessing (mu/sd), L2
  * frozen_selections    : per primary patient, both methods' frozen top-3 with per-pick outcome + trace
  * evaluation_plan      : the pre-registered plan
  * outcome_release      : when outcomes were joined, and from where (the post-release provenance)
  * primary_result       : coverage@3, difference, paired 95% CI, decision (re-derived from frozen_selections)
  * exploratory_diagnostics, small_patients
  * record_fingerprint   : sha256 over the record (excluding this field) — tamper detection

Records are written under .data-cache/ (git-ignored, local only). Different run_ids are separate files, so a new,
separately versioned research run never overwrites a previous result.

CPU-only. Run:
    python src/zhao_record.py build                 # build + persist the primary record (idempotent)
    python src/zhao_record.py show --section primary_result
    python src/zhao_record.py verify                # re-verify fingerprint + inputs without rescoring
"""
import argparse
import hashlib
import json
import os
import re
import sys
import tempfile
from collections import OrderedDict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import zhao2026 as z            # noqa: E402
import zhao_eval as ze          # noqa: E402

SCHEMA_VERSION = "zhao-eval-record/1"
PRIMARY_RUN_ID = "zhao-eval/primary"
RECORDS_DIR = ROOT / ".data-cache" / "vaccine-zhao-1" / "records"


class RecordError(Exception):
    pass


class RecordTampered(RecordError):
    pass


class RecordStale(RecordError):
    pass


def _now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str).encode()


def record_fingerprint(record):
    """sha256 over the record with the 'record_fingerprint' field removed (order-independent)."""
    clean = {k: v for k, v in record.items() if k != "record_fingerprint"}
    return hashlib.sha256(_canonical(clean)).hexdigest()


def _run_path(run_id):
    safe = re.sub(r"[^A-Za-z0-9._-]", "_", run_id)
    return RECORDS_DIR / f"{safe}.json"


def _trace(t, rank_pos):
    return ze._target_trace(t, rank_pos)


def build_record(path=z.CANONICAL_XLSX, run_id=PRIMARY_RUN_ID, targets=None,
                 outcome_source=None, extra=None):
    """Run the pre-registered evaluation ONCE and assemble a complete, fingerprinted record.
    The record embeds the frozen selections with their per-pick outcomes, so it can be re-scored
    (verified) from the record alone, without re-reading the workbook or re-running the model."""
    result = ze.run_evaluation(path=path, targets=targets)
    if targets is None:
        targets = z.read_targets(path)
        workbook_sha = z._sha256_file(path)
    else:
        workbook_sha = result["workbook_sha256"]
    by_row = {t["source_row"]: t for t in targets}
    frozen = result["frozen_picks_before_scoring"]

    frozen_selections = OrderedDict()
    for pid, sel in frozen.items():
        lr, br = sel["learned_top3"], sel["binding_top3"]
        learned = [_trace(by_row[r], i + 1) for i, r in enumerate(lr)]
        binding = [_trace(by_row[r], i + 1) for i, r in enumerate(br)]
        frozen_selections[pid] = OrderedDict([
            ("learned_top3_rows", lr),
            ("binding_top3_rows", br),
            ("learned_shortlist", learned),
            ("binding_shortlist", binding),
            ("learned_hit", 1 if any(x["is_responder"] for x in learned) else 0),
            ("binding_hit", 1 if any(x["is_responder"] for x in binding) else 0),
            ("identical_set", sorted(lr) == sorted(br)),
        ])

    model = result["model"]
    record = OrderedDict([
        ("schema_version", SCHEMA_VERSION),
        ("run_id", run_id),
        ("created_utc", _now()),
        ("research_use_only", "Research use only. Not a treatment recommendation. A held-out evaluation WITHIN "
                              "one published cohort; a rank of existing recognition/response propensity, not a "
                              "probability of patient benefit and not independent external validation."),
        ("dataset_fingerprint", OrderedDict([
            ("source", z.SOURCE),
            ("workbook_sha256", workbook_sha),
            ("n_targets_total_after_exclusions", sum(1 for t in targets
                 if t["patient"] and t["patient"] not in ze.EXCLUDE_PATIENTS_FROM_PRIMARY
                 and t["responder"] is not None)),
        ])),
        ("evaluation_plan", result["plan"]),
        ("training_manifest", OrderedDict([
            ("dev_patients", result["split"]["dev_patients"]),
            ("n_dev_patients", result["split"]["n_dev_patients"]),
        ])),
        ("evaluation_manifest", OrderedDict([
            ("heldout_patients", result["split"]["heldout_patients"]),
            ("n_heldout_patients", result["split"]["n_heldout_patients"]),
            ("excluded_from_primary", list(ze.EXCLUDE_PATIENTS_FROM_PRIMARY)),
            ("n_patients_total", result["split"]["n_patients_total"]),
        ])),
        ("model", OrderedDict([
            ("format", model["format"]),
            ("fingerprint", model["model_fingerprint"]),
            ("l2_selected", model["l2_selected"]),
            ("l2_cv_coverage", model["l2_cv_coverage"]),
            ("learned_weights", model["learned_weights"]),
            ("bias", model["bias"]),
            ("preprocessing", OrderedDict([("standardize_mu", model.get("training_manifest", {}).get("mu")),
                                           ("note", "standardization fit on development targets only")])),
            ("features", model["features"]),
            ("n_train_targets", model["n_train_targets"]),
            ("n_train_patients", model["n_train_patients"]),
            ("training_manifest", model["training_manifest"]),
        ])),
        ("frozen_selections", frozen_selections),
        ("outcome_release", OrderedDict([
            ("released", True),
            ("released_utc", _now()),
            ("outcome_source", outcome_source or (f"{z.SOURCE['authors']} {z.SOURCE['year']} "
                               f"Supplementary Table 1 (sheet {z.SOURCE['sheet']}), ELISPOT ratio column")),
            ("note", "Outcomes were revealed AFTER both methods' selections were frozen; selections above were "
                     "fixed before this release and scored once."),
        ])),
        ("primary_result", result["primary_result"]),
        ("exploratory_diagnostics", result["exploratory_diagnostics"]),
        ("small_patients", result["small_patients_reported_separately"]),
        ("interpretation", result["interpretation"]),
    ])
    if extra:
        record["extra"] = extra
    record["record_fingerprint"] = record_fingerprint(record)
    return record


def write_record(record, path=None):
    """Write a record atomically (temp file + os.replace), so an interrupted write never leaves a partial
    record at the destination. Returns the path written."""
    run_id = record["run_id"]
    dest = Path(path) if path else _run_path(run_id)
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=str(dest.parent), prefix=".tmp-record-", suffix=".json")
    try:
        with os.fdopen(fd, "w") as fh:
            json.dump(record, fh, indent=1, default=str)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, dest)          # atomic on POSIX
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return dest


def load_record(path):
    """Load a record and verify its content fingerprint. Raises RecordTampered if the file was altered."""
    path = Path(path)
    if not path.exists():
        raise RecordError(f"no evaluation record at {path}")
    record = json.loads(path.read_text(), object_pairs_hook=OrderedDict)
    expected = record.get("record_fingerprint")
    actual = record_fingerprint(record)
    if expected != actual:
        raise RecordTampered(f"record fingerprint mismatch at {path}: the record was altered after it was "
                             f"written (expected {expected}, recomputed {actual})")
    return record


def score_record(record):
    """Score the FROZEN selections stored in the record (does NOT re-run the model or re-read the workbook).
    coverage@3 = fraction of primary patients whose stored frozen top-3 contains a responder. This is the
    immutable, reproducible scoring operation; running it twice on the same record yields identical numbers."""
    fs = record["frozen_selections"]
    n = len(fs)
    if n == 0:
        return OrderedDict([("denominator_patients_gt3_eligible", 0),
                            ("coverage_at_3_learned", 0.0), ("coverage_at_3_binding", 0.0)])
    cov_l = sum(sel["learned_hit"] for sel in fs.values())
    cov_b = sum(sel["binding_hit"] for sel in fs.values())
    return OrderedDict([
        ("denominator_patients_gt3_eligible", n),
        ("coverage_at_3_learned", round(cov_l / n, 4)),
        ("coverage_at_3_binding", round(cov_b / n, 4)),
        ("patients_gained", sum(1 for s in fs.values() if s["learned_hit"] and not s["binding_hit"])),
        ("patients_lost", sum(1 for s in fs.values() if s["binding_hit"] and not s["learned_hit"])),
    ])


def verify_against_inputs(record, path=z.CANONICAL_XLSX):
    """Check the record's dataset fingerprint against the current workbook. Returns (ok, reason).
    A changed workbook makes the record STALE (a new run is required); it is never silently rescored."""
    try:
        sha = z._sha256_file(path)
    except Exception as exc:                       # workbook absent / unreadable
        return True, f"workbook not present to compare ({exc}); record stands on its stored fingerprint"
    stored = record["dataset_fingerprint"]["workbook_sha256"]
    if sha != stored:
        return False, (f"input workbook changed (stored {stored[:12]}..., current {sha[:12]}...); the record is "
                       "STALE — build a new, separately versioned run rather than rescoring the old record")
    return True, "input workbook matches the record's dataset fingerprint"


def load_or_build(path=z.CANONICAL_XLSX, run_id=PRIMARY_RUN_ID, record_path=None, rebuild=False):
    """Return a verified record, building+persisting it only if absent (or rebuild=True). A present, verified,
    input-matching record is returned WITHOUT retraining or rescoring. Raises RecordStale if inputs changed."""
    dest = Path(record_path) if record_path else _run_path(run_id)
    if dest.exists() and not rebuild:
        record = load_record(dest)                 # verifies fingerprint
        ok, reason = verify_against_inputs(record, path)
        if not ok:
            raise RecordStale(reason)
        return record
    record = build_record(path=path, run_id=run_id)
    write_record(record, dest)
    return record


def list_runs():
    if not RECORDS_DIR.exists():
        return []
    out = []
    for p in sorted(RECORDS_DIR.glob("*.json")):
        try:
            r = load_record(p)
            out.append(OrderedDict([("run_id", r["run_id"]), ("created_utc", r["created_utc"]),
                                    ("path", str(p)), ("fingerprint_ok", True)]))
        except RecordTampered:
            out.append(OrderedDict([("path", str(p)), ("fingerprint_ok", False)]))
    return out


# ---------------------------------------------------------------------------------------------------------
# Neutral patient browser (Part 3): no method-favouring default; every primary + separately-reported patient
# is inspectable, with deterministic ordering and category filters.
# ---------------------------------------------------------------------------------------------------------

CATEGORIES = OrderedDict([
    ("both", "both methods recovered a responsive target"),
    ("learned_only", "learned method alone recovered a responsive target"),
    ("binding_only", "binding-only alone recovered a responsive target"),
    ("neither", "a responsive target existed but neither method's top-3 recovered one"),
    ("no_responder", "no responsive target existed in the tested list"),
])


def _patient_sort_key(pid):
    return (0, int(pid)) if str(pid).isdigit() else (1, str(pid))


def _category_from_hits(lh, bh):
    """Separate the four hit combinations (the 'no_responder' case is decided by the table builder, which
    knows the eligible-set responder count)."""
    if lh and bh:
        return "both"
    if lh and not bh:
        return "learned_only"
    if bh and not lh:
        return "binding_only"
    return "neither"


def patient_table(record, targets_by_patient_responders=None):
    """Neutral, deterministic table of every primary patient (and the separately-reported small patients).
    Ordered by patient id (numeric when possible), NOT by which method won. Each row carries the category.
    `targets_by_patient_responders`: optional {patient: n_responders_in_eligible_set} to mark 'no_responder'
    patients exactly; when absent, 'no_responder' is inferred as a patient both methods missed with 0 hits
    AND no responder in either frozen top-3 (a safe lower bound) — the primary record always supplies it via
    exploratory counts, so the page passes the exact map."""
    fs = record["frozen_selections"]
    rows = []
    for pid in sorted(fs, key=_patient_sort_key):
        sel = fs[pid]
        lh, bh = sel["learned_hit"], sel["binding_hit"]
        if targets_by_patient_responders is not None:
            n_resp = targets_by_patient_responders.get(pid, 0)
            responder_existed = n_resp > 0
        else:
            responder_existed = bool(lh or bh)
            n_resp = None
        cat = "no_responder" if not responder_existed else _category_from_hits(lh, bh)
        learned, binding = sel.get("learned_shortlist") or [], sel.get("binding_shortlist") or []
        cancer_type = (learned[0]["cancer_type"] if learned else
                       (binding[0]["cancer_type"] if binding else None))
        rows.append(OrderedDict([
            ("patient", pid),
            ("group", "primary"),
            ("cancer_type", cancer_type),
            ("n_eligible", sel.get("n_eligible")),
            ("n_responders_in_eligible", n_resp),
            # the frozen top-3 peptide ids, as the underlying evidence behind each comparison
            ("binding_top3", [x["peptide_id"] for x in binding]),
            ("learned_top3", [x["peptide_id"] for x in learned]),
            ("learned_hit", lh), ("binding_hit", bh),
            ("identical_set", sel["identical_set"]),
            ("category", cat),
        ]))
    return rows


def _responder_counts(path=z.CANONICAL_XLSX, targets=None):
    """{patient: n_responders among its ELIGIBLE targets} for the held-out PRIMARY patients. Used to mark the
    'no responsive target existed' category exactly. Reads outcomes (post-release); cheap."""
    if targets is None:
        targets = z.read_targets(path)
    targets = [t for t in targets if t["patient"] and t["patient"] not in ze.EXCLUDE_PATIENTS_FROM_PRIMARY
               and t["responder"] is not None]
    patients = sorted({t["patient"] for t in targets}, key=lambda s: (len(s), s))
    _, held = ze.assign_split(patients)
    held_set = set(held)
    held_by_pat = ze._by_patient([t for t in targets if t["patient"] in held_set and ze._eligible(t)])
    out = {}
    for pid, elig in held_by_pat.items():
        if len(elig) > ze.BUDGET:
            out[pid] = sum(1 for t in elig if t["responder"])
    return out


def page_payload(path=z.CANONICAL_XLSX, run_id=PRIMARY_RUN_ID, patient=None, category=None):
    """Record-backed payload for the case page. Reads a persisted, fingerprinted record; it does NOT retrain
    or rescore. Degrades gracefully when the workbook (and thus no record) is absent."""
    try:
        record = load_or_build(path=path, run_id=run_id)
    except (z.WorkbookUnavailable, RecordError) as exc:
        return OrderedDict([("available", False), ("reason", str(exc)), ("plan", ze.plan())])

    # exact responder counts to classify 'no responder existed' and to mark eligible sizes
    try:
        resp_counts = _responder_counts(path=path)
    except z.WorkbookUnavailable:
        resp_counts = None
    # add n_eligible to each frozen selection from the held-out eligible sets
    elig_sizes = {}
    try:
        tg = z.read_targets(path)
        tg = [t for t in tg if t["patient"] and t["patient"] not in ze.EXCLUDE_PATIENTS_FROM_PRIMARY
              and t["responder"] is not None]
        patients = sorted({t["patient"] for t in tg}, key=lambda s: (len(s), s))
        _, held = ze.assign_split(patients)
        hbp = ze._by_patient([t for t in tg if t["patient"] in set(held) and ze._eligible(t)])
        elig_sizes = {p: len(ts) for p, ts in hbp.items() if len(ts) > ze.BUDGET}
    except z.WorkbookUnavailable:
        pass
    for pid, sel in record["frozen_selections"].items():
        sel["n_eligible"] = elig_sizes.get(pid)

    table = patient_table(record, resp_counts)
    if category:
        table = [r for r in table if r["category"] == category]
    counts = OrderedDict((c, sum(1 for r in patient_table(record, resp_counts) if r["category"] == c))
                         for c in CATEGORIES)

    full_table = patient_table(record, resp_counts)
    if patient is None:
        patient = full_table[0]["patient"] if full_table else None   # neutral: first in deterministic order
    detail = patient_detail(record, patient) if patient else None

    pr = record["primary_result"]
    return OrderedDict([
        ("available", True),
        ("record", OrderedDict([("run_id", record["run_id"]), ("created_utc", record["created_utc"]),
                                ("record_fingerprint", record["record_fingerprint"]),
                                ("model_fingerprint", record["model"]["fingerprint"]),
                                ("workbook_sha256", record["dataset_fingerprint"]["workbook_sha256"]),
                                ("outcome_release", record["outcome_release"])])),
        ("cohort", z.SOURCE),
        ("design", "pre-registered held-out evaluation within one published cohort (immutable record)"),
        ("primary_result", pr),
        ("exploratory_diagnostics", record["exploratory_diagnostics"]),
        ("small_patients", record["small_patients"]),
        ("default_method", "learned" if pr["decision_show_learned_by_default"] else "binding"),
        ("category_filters", CATEGORIES),
        ("category_counts", counts),
        ("patient_table", table),
        ("selected_patient", patient),
        ("patient_detail", detail),
        ("interpretation", record["interpretation"]),
        ("plan_doc", "docs/zhao-eval-plan.md"),
    ])


def patient_detail(record, patient):
    """Both frozen shortlists for one patient, read from the record (no rescoring), with recovered outcomes."""
    fs = record["frozen_selections"]
    if patient not in fs:
        return OrderedDict([("available", False), ("reason", f"patient {patient} is not a held-out primary patient")])
    sel = fs[patient]
    learned, binding = sel["learned_shortlist"], sel["binding_shortlist"]
    return OrderedDict([
        ("available", True),
        ("patient", patient),
        ("cancer_type", learned[0]["cancer_type"] if learned else None),
        ("budget", ze.BUDGET),
        ("score_label", "ordinal RANK (higher = ranked earlier to test). Calibration has NOT been evaluated, "
                        "so this is a rank, not a probability of response or of patient benefit."),
        ("learned_shortlist", learned),
        ("binding_shortlist", binding),
        ("shortlists_differ", not sel["identical_set"]),
        ("recovered_outcomes", OrderedDict([
            ("learned_recovered_a_responder", bool(sel["learned_hit"])),
            ("binding_recovered_a_responder", bool(sel["binding_hit"])),
            ("learned_responder_rows", [x["source_row"] for x in learned if x["is_responder"]]),
            ("binding_responder_rows", [x["source_row"] for x in binding if x["is_responder"]]),
        ])),
    ])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    b = sub.add_parser("build", help="build + persist the evaluation record (idempotent unless --rebuild)")
    b.add_argument("--xlsx", default=None)
    b.add_argument("--run-id", default=PRIMARY_RUN_ID)
    b.add_argument("--rebuild", action="store_true")
    sh = sub.add_parser("show", help="print a section of the persisted record")
    sh.add_argument("--run-id", default=PRIMARY_RUN_ID)
    sh.add_argument("--section", default=None)
    v = sub.add_parser("verify", help="verify the record fingerprint + inputs without rescoring")
    v.add_argument("--xlsx", default=None)
    v.add_argument("--run-id", default=PRIMARY_RUN_ID)
    sub.add_parser("list", help="list persisted runs")
    args = p.parse_args(argv)

    if args.command == "build":
        path = Path(args.xlsx) if args.xlsx else z.CANONICAL_XLSX
        rec = load_or_build(path=path, run_id=args.run_id, rebuild=args.rebuild)
        print(json.dumps(OrderedDict([("run_id", rec["run_id"]), ("created_utc", rec["created_utc"]),
                                      ("record_fingerprint", rec["record_fingerprint"]),
                                      ("primary_result", rec["primary_result"])]), indent=1, default=str))
        return 0
    if args.command == "show":
        rec = load_record(_run_path(args.run_id))
        print(json.dumps(rec.get(args.section, rec) if args.section else rec, indent=1, default=str))
        return 0
    if args.command == "verify":
        path = Path(args.xlsx) if args.xlsx else z.CANONICAL_XLSX
        rec = load_record(_run_path(args.run_id))
        ok, reason = verify_against_inputs(rec, path)
        rescore = score_record(rec)
        print(json.dumps(OrderedDict([("fingerprint_ok", True), ("inputs_ok", ok), ("reason", reason),
                                      ("rescore_from_frozen", rescore),
                                      ("matches_stored_primary",
                                       rescore["coverage_at_3_learned"] ==
                                       rec["primary_result"]["coverage_at_3_learned"])]),
                         indent=1, default=str))
        return 0
    if args.command == "list":
        print(json.dumps(list_runs(), indent=1, default=str))
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
