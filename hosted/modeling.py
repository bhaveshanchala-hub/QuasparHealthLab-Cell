"""Offline model work on contributed, reviewed outcomes. This module runs only in the worker and the operator
command line, never inside a web request, and connects with roles the web application does not have.

The sequence is fixed:

    quarantine review  ->  immutable dataset snapshots  ->  offline fit on training folds only
    ->  evaluation plan locked before any external outcome is read  ->  one evaluation
    ->  a recorded decision  ->  (operator) silent challenger  ->  (operator) approval  ->  serving

Nothing here changes what researchers see. The order shown in the Studio is binding-only until an operator
promotes a model that passed, and promotion is a separate gate that is off by default. With too few
eligible outcomes every step stops and reports "insufficient data".

The fit and the scoring rule are the engine's own (``vaccine_benchmark``): the simple fitted ranker on the
shared pretreatment inputs, the confident-binder eligibility, the three-pick budget, the hit / miss /
indeterminate rule and the patient-level paired bootstrap. No second copy of any of them lives here.
"""
import hashlib
import json
import math
import os
from datetime import datetime, timezone
from pathlib import Path

from . import VERSION
from .engine import ENGINE_KEY, vb

EVALUABLE = ("tested_positive", "tested_negative")
BLOCKING = ("no_evaluable_outcomes", "duplicate_donor", "malformed_record")
HOLDING = ("suspicious_batch", "conflicting_resubmission")
ASSUMED_DISCORDANT_RATE = 0.10
BATCH_PER_HOUR = 60        # more records than this from one lab inside an hour are held for a person to look at
MCID = 0.05


def policy(settings, synthetic):
    """The rules a run is held to. Written into every snapshot, model record and evaluation plan."""
    need = vb.power_needed(mcid=MCID, discordant_rate=ASSUMED_DISCORDANT_RATE)
    real_min = settings.min_new_outcomes or need["n_patients_needed"]
    return {
        "version": "helios-model-policy/1",
        "synthetic_rehearsal": bool(synthetic),
        "metric": "paired patient-level coverage at three: an eligible patient counts as a hit when at least one "
                  "of the top three confident binders was individually measured as recognised",
        "budget": vb.PICKS, "comparator": "binding_baseline", "challenger": "simple_fitted_ranker",
        "bar": {"minimum_rate_difference": MCID, "interval": "entire paired 95% interval above zero"},
        # Rehearsals use an explicitly small number so the machinery can be exercised; it justifies nothing.
        "min_external_patients": 12 if synthetic else real_min,
        "min_new_independent_donors": 12 if synthetic else real_min,
        "power_basis": dict(need, note="Patients needed to detect the minimum difference with 80% power on the "
                                       "paired endpoint, under an assumed discordant-pair rate. The rate is an "
                                       "assumption to be agreed before the first real evaluation."),
        "min_training_labs": 2, "min_training_donors": 8, "max_lab_share_of_training": 0.5,
        "development_fraction": 0.2, "cv_folds": 4,
        "alternatives": [{"id": "simple_fitted_ranker_l2_1", "l2": 1.0},
                         {"id": "simple_fitted_ranker_l2_0.1", "l2": 0.1},
                         {"id": "simple_fitted_ranker_l2_10", "l2": 10.0}],
        "external_rule": "the lab whose first accepted contribution is most recent is held out whole as the "
                         "independent site; it contributes to no fit and no selection",
        "seed": vb.SEED, "public_small_count": 5,
    }


def _now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str)


def _sha(obj):
    return hashlib.sha256((obj if isinstance(obj, str) else _canon(obj)).encode("utf-8")).hexdigest()


def _bucket(token, n):
    return int(hashlib.sha256(token.encode()).hexdigest()[:8], 16) % n


# ------------------------------------------------------------------ rows the engine understands
def feature_rows(payload, donor):
    """Label-free engine rows for one contribution. Reads prediction-time inputs only."""
    rows = []
    for t in payload["targets"]:
        x = t["inputs"]
        rows.append({"patient": donor, "candidate": f"t{t['t']}", "mhc_allele": None, "peptide": "",
                     "net_affinity": x.get("net_affinity"), "net_affinity_rank": x.get("net_affinity_rank"),
                     "measured_affinity": None, "tumor_abundance": x.get("tumor_abundance"),
                     "binding_stability": x.get("binding_stability"), "frac_hydrophobic": x.get("frac_hydrophobic"),
                     "agretopicity": x.get("agretopicity"), "foreignness": x.get("foreignness"),
                     "number_predicting": None, "recognized": None, "tested": None})
    return rows


def labeled_rows(payload, donor):
    """The same rows with the measured state attached. Only a tested, quality-passed call is a label."""
    rows = feature_rows(payload, donor)
    for row, t in zip(rows, payload["targets"]):
        tested = t["result_state"] in EVALUABLE and t["qc_status"] != "fail"
        row["tested"] = tested
        row["recognized"] = bool(tested and t["result_state"] == "tested_positive")
    return rows


def _evaluable(payload):
    return sum(t["result_state"] in EVALUABLE and t["qc_status"] != "fail" for t in payload["targets"])


# ------------------------------------------------------------------ quarantine review
def review_quarantine(conn, reviewer="worker"):
    """Check each newly received record. Rejects what cannot be used, holds what looks wrong for a person to
    decide, accepts clean synthetic rehearsal records, and leaves clean real records for an operator."""
    out = {"accepted": 0, "rejected": 0, "held": 0, "awaiting_operator": 0}
    rows = conn.execute("select receipt_id, lab_id, lab_token, donor_token, case_token, synthetic, "
                        "endpoint_dataset, payload, payload_sha256, received_at from restricted.contributions "
                        "where state = 'quarantined' and review is null order by received_at for update").fetchall()
    for r in rows:
        p, flags, notes = r["payload"], [], []
        try:
            n_eval = _evaluable(p)
            labeled_rows(p, r["donor_token"])
        except (KeyError, TypeError):
            flags.append("malformed_record")
            n_eval = 0
        if "malformed_record" not in flags:
            if n_eval == 0:
                flags.append("no_evaluable_outcomes")
            earlier = conn.execute(
                "select receipt_id, case_token, payload_sha256 from restricted.contributions where donor_token = %s "
                "and endpoint_dataset = %s and synthetic = %s and receipt_id <> %s and received_at <= %s "
                "and state in ('accepted', 'quarantined')",
                (r["donor_token"], r["endpoint_dataset"], r["synthetic"], r["receipt_id"], r["received_at"])).fetchall()
            if any(e["case_token"] == r["case_token"] for e in earlier):
                flags.append("conflicting_resubmission")       # the same case again with different content
            elif earlier:
                flags.append("duplicate_donor")                # the same donor through a second case
            recent = conn.execute("select count(*) as n from restricted.contributions where lab_id = %s and "
                                  "received_at > %s - interval '1 hour'", (r["lab_id"], r["received_at"])).fetchone()
            if recent["n"] > BATCH_PER_HOUR:
                flags.append("suspicious_batch")
            states = [t["result_state"] for t in p["targets"]]
            if n_eval >= 4 and len({s for s in states if s in EVALUABLE}) == 1:
                notes.append("every_evaluable_call_identical")
            if p.get("selection_method") != "all_targets_tested":
                notes.append("selection_bias_possible:" + str(p.get("selection_method")))
            if p["frozen"].get("outcome_exposed_before_freeze"):
                notes.append("outcome_exposed_before_freeze")
            if p["frozen"].get("order_edited_by_researcher"):
                notes.append("order_edited_by_researcher")
        review = {"checked_at": _now(), "flags": flags, "notes": notes, "evaluable_outcomes": n_eval,
                  "targets": len(p.get("targets", []))}
        if any(f in BLOCKING for f in flags):
            state, key = "rejected", "rejected"
        elif any(f in HOLDING for f in flags):
            state, key = "quarantined", "held"
        elif r["synthetic"]:
            state, key = "accepted", "accepted"
        else:
            state, key = "quarantined", "awaiting_operator"
        review["outcome"] = key
        conn.execute("update restricted.contributions set state = %s, review = %s, reviewed_at = now(), "
                     "reviewed_by = %s where receipt_id = %s and state = 'quarantined'",
                     (state, json.dumps(review), reviewer, r["receipt_id"]))
        out[key] += 1
    return out


def operator_decide(conn, receipt, accept, by, reason):
    """A person accepts or rejects a record that automatic review left in quarantine."""
    row = conn.execute("select state, review from restricted.contributions where receipt_id = %s", (receipt,)).fetchone()
    if row is None or row["state"] != "quarantined" or row["review"] is None:
        raise ValueError("That receipt is not waiting for an operator decision.")
    review = dict(row["review"], operator={"by": by, "at": _now(), "accept": bool(accept), "reason": reason[:200]})
    if accept and any(f in BLOCKING for f in review.get("flags", [])):
        raise ValueError("Automatic review found a blocking problem; this record cannot be accepted.")
    conn.execute("update restricted.contributions set state = %s, review = %s, reviewed_at = now(), "
                 "reviewed_by = %s where receipt_id = %s", ("accepted" if accept else "rejected",
                                                             json.dumps(review), by, receipt))
    return review


# ------------------------------------------------------------------ eligibility and snapshots
def eligible(conn, dataset, synthetic, purpose):
    """Accepted, not withdrawn, permitted for this purpose, and still covered by a verified authorisation.
    Checked afresh every time a snapshot is taken."""
    rows = conn.execute(
        "select c.receipt_id, c.lab_id, c.lab_token, c.donor_token, c.payload, c.payload_sha256, c.received_at, "
        "c.terms_version, c.state, %s = any(c.purposes) as permitted, exists (select 1 from core.lab_authorizations a "
        "where a.lab_id = c.lab_id and a.purpose = %s and a.verified_at is not null and a.revoked_at is null "
        "and a.valid_until > now()) as authorised from restricted.contributions c "
        "where c.endpoint_dataset = %s and c.synthetic = %s order by c.received_at, c.receipt_id",
        (purpose, purpose, dataset, synthetic)).fetchall()
    keep, excluded = [], {}
    for r in rows:
        why = (r["state"] if r["state"] != "accepted" else "purpose_not_permitted" if not r["permitted"]
               else "authorisation_lapsed" if not r["authorised"] else None)
        if why:
            excluded[why] = excluded.get(why, 0) + 1
        else:
            keep.append(r)
    return keep, excluded


def split(train_rows, eval_rows, rules, spent=frozenset()):
    """Training, development and external sets with whole donors, and one whole lab held out as the
    independent site. Training and development come from records permitted for model training; the external
    set comes from records permitted for model evaluation. Returns (sets, exclusions, problem)."""
    first = {}
    for r in list(train_rows) + list(eval_rows):
        first[r["lab_token"]] = min(first.get(r["lab_token"], r["received_at"]), r["received_at"])
    if len(first) < rules["min_training_labs"] + 1:
        return None, {}, (f"contributions from at least {rules['min_training_labs'] + 1} independent labs are "
                          f"needed (two to fit, one held out); {len(first)} available")
    candidates = sorted({r["lab_token"] for r in eval_rows})
    if not candidates:
        return None, {}, "no lab has permitted its reviewed outcomes for model evaluation"
    external_lab = max(candidates, key=lambda lab: (first[lab], lab))
    held = [r for r in eval_rows if r["lab_token"] == external_lab]
    # An external outcome is scored once. Records already used in a decided evaluation are not scored again.
    sets = {"training": [], "development": [], "external": [r for r in held if str(r["receipt_id"]) not in spent]}
    excluded = {}
    if len(held) != len(sets["external"]):
        excluded["external_already_scored"] = len(held) - len(sets["external"])
    share = max(2, round(1 / rules["development_fraction"]))
    for r in train_rows:
        if r["lab_token"] != external_lab:
            sets["development" if _bucket(r["donor_token"], share) == 0 else "training"].append(r)
    by_lab = {}
    for r in sets["training"]:
        by_lab.setdefault(r["lab_token"], []).append(r)
    others = lambda lab: len({r["donor_token"] for k, v in by_lab.items() if k != lab for r in v})
    cap = rules["max_lab_share_of_training"]
    for lab in sorted(by_lab):                       # no single lab may supply more than its share of donors
        donors = sorted({r["donor_token"] for r in by_lab[lab]},
                        key=lambda d: hashlib.sha256(d.encode()).hexdigest())
        allowed = math.floor(cap / (1 - cap) * others(lab)) if cap < 1 else len(donors)
        if len(donors) > allowed:
            keep = set(donors[:allowed])
            excluded["lab_share_cap"] = excluded.get("lab_share_cap", 0) + sum(
                r["donor_token"] not in keep for r in by_lab[lab])
            by_lab[lab] = [r for r in by_lab[lab] if r["donor_token"] in keep]
    sets["training"] = sorted((r for v in by_lab.values() for r in v), key=lambda r: str(r["receipt_id"]))
    if len({r["lab_token"] for r in sets["training"]}) < rules["min_training_labs"]:
        return None, excluded, "fewer than two labs remain in training after the held-out lab and the lab-share cap"
    if len({r["donor_token"] for r in sets["training"]}) < rules["min_training_donors"]:
        return None, excluded, f"fewer than {rules['min_training_donors']} independent donors available for training"
    fresh = len({r["donor_token"] for r in sets["external"]})
    if fresh < rules["min_external_patients"]:
        return None, excluded, (f"the held-out lab has {fresh} donors whose outcomes have not been scored before; "
                                f"{rules['min_external_patients']} are needed for an evaluation")
    return sets, excluded, None


def spent_external(conn, dataset, synthetic):
    """Receipts whose outcomes a decided evaluation has already read."""
    return {str(r["receipt_id"]) for r in conn.execute(
        "select distinct i.receipt_id from restricted.evaluations e join restricted.snapshots s "
        "on s.id = e.snapshot_id join restricted.snapshot_items i on i.snapshot_id = s.id "
        "where e.result is not null and s.endpoint_dataset = %s and s.synthetic = %s", (dataset, synthetic))}


def _counts(rows):
    return {"contributions": len(rows), "independent_donors": len({r["donor_token"] for r in rows}),
            "labs": len({r["lab_token"] for r in rows}),
            "evaluable_outcomes": sum(_evaluable(r["payload"]) for r in rows),
            "positive_outcomes": sum(t["result_state"] == "tested_positive" and t["qc_status"] != "fail"
                                     for r in rows for t in r["payload"]["targets"])}


def take_snapshot(conn, role, purpose, dataset, synthetic, rows, exclusions, rules):
    """Write one immutable snapshot naming exactly which contributions it holds."""
    manifest = sorted(({"receipt_id": str(r["receipt_id"]), "payload_sha256": r["payload_sha256"],
                        "terms_version": r["terms_version"]} for r in rows), key=lambda m: m["receipt_id"])
    body = {"role": role, "purpose": purpose, "endpoint_dataset": dataset, "synthetic": synthetic, "items": manifest}
    digest = _sha(body)
    found = conn.execute("select id from restricted.snapshots where manifest_sha256 = %s", (digest,)).fetchone()
    if found:
        return found["id"], digest
    sid = conn.execute(
        "insert into restricted.snapshots (role, purpose, endpoint_dataset, synthetic, manifest, manifest_sha256, "
        "counts, exclusions, policy) values (%s, %s, %s, %s, %s, %s, %s, %s, %s) returning id",
        (role, purpose, dataset, synthetic, json.dumps(body), digest, json.dumps(_counts(rows)),
         json.dumps(exclusions), json.dumps(rules))).fetchone()["id"]
    for m in manifest:
        conn.execute("insert into restricted.snapshot_items (snapshot_id, receipt_id) values (%s, %s)",
                     (sid, m["receipt_id"]))
    return sid, digest


def snapshot_rows(conn, snapshot_id):
    return conn.execute(
        "select c.receipt_id, c.lab_token, c.donor_token, c.payload, c.payload_sha256, c.state "
        "from restricted.snapshot_items i join restricted.contributions c on c.receipt_id = i.receipt_id "
        "where i.snapshot_id = %s order by c.receipt_id", (snapshot_id,)).fetchall()


# ------------------------------------------------------------------ picks and scoring (the engine's rules)
def picks_for(model, feature_cands):
    """Top-three confident binders per patient for binding alone and, when a model is given, for the model.
    Computed from label-free rows, so nothing measured later can move them."""
    methods = {"binding_baseline": vb.binding_scores}
    if model is not None:
        methods["simple_fitted_ranker"] = lambda cands: vb.apply_shared_model(model, cands)
    picks, abstain = vb.build_external_picks(feature_cands, methods)
    return ({m: dict(v) for m, v in picks.items()}, {m: dict(v) for m, v in abstain.items()})


def coverage(model, rows):
    """Engine scoring of frozen picks against labels: returns the engine's reveal for these rows."""
    feats = [c for r in rows for c in feature_rows(r["payload"], r["donor_token"])]
    labeled = [c for r in rows for c in labeled_rows(r["payload"], r["donor_token"])]
    picks, abstain = picks_for(model, feats)
    challenger = "simple_fitted_ranker" if model is not None else "binding_baseline"
    reveal = vb.score_external_reveal(labeled, picks, abstain, challenger, "binding_baseline")
    return reveal, picks


def _rate(reveal, method):
    return reveal["summary_ge1_hit_rate"].get(method, {}).get("ge1_hit_rate")


# ------------------------------------------------------------------ offline fit
def fit(rows, rules, dataset, synthetic):
    """Choose among the predeclared alternatives by donor-grouped cross-validation inside the training set,
    then fit the chosen one on all of it. Reads training labels only."""
    cands = [c for r in rows for c in labeled_rows(r["payload"], r["donor_token"])]
    tested = [c for c in cands if c["tested"]]
    if len({c["recognized"] for c in tested}) < 2:
        return None, {"problem": "training outcomes contain a single class, so no model can be fitted"}
    donors = sorted({r["donor_token"] for r in rows})
    folds = rules["cv_folds"]
    table = []
    for alt in rules["alternatives"]:
        scores = []
        for k in range(folds):
            held = [r for r in rows if _bucket(r["donor_token"], folds) == k]
            kept = [c for r in rows if _bucket(r["donor_token"], folds) != k
                    for c in labeled_rows(r["payload"], r["donor_token"])]
            if not held or len({c["recognized"] for c in kept if c["tested"]}) < 2:
                continue
            fold_model = vb.fit_shared_model(kept, l2=alt["l2"], source="training fold")
            rate = _rate(coverage(fold_model, held)[0], "simple_fitted_ranker")
            if rate is not None:
                scores.append(rate)
        table.append({"id": alt["id"], "l2": alt["l2"], "fold_coverage": scores,
                      "mean_coverage": round(sum(scores) / len(scores), 4) if scores else None})
    usable = [t for t in table if t["mean_coverage"] is not None]
    # Highest cross-validated coverage; on a tie the more strongly regularised alternative wins.
    chosen = max(usable, key=lambda t: (t["mean_coverage"], t["l2"])) if usable else table[0]
    source = ("synthetic rehearsal" if synthetic else "contributed outcomes") + f" ({dataset})"
    model = vb.fit_shared_model(cands, l2=chosen["l2"], source=source)
    model = json.loads(json.dumps(model))
    model.update({"endpoint_dataset": dataset, "synthetic": bool(synthetic), "alternative": chosen["id"]})
    return model, {"alternatives": table, "chosen": chosen["id"], "n_training_donors": len(donors),
                   "n_training_outcomes": len(tested), "n_training_positive": sum(c["recognized"] for c in tested)}


def model_path(settings, version):
    if not settings.model_dir:
        raise RuntimeError("HELIOS_MODEL_DIR is not set. Model artifacts are kept outside the code and never in Git.")
    root = Path(settings.model_dir)
    root.mkdir(parents=True, exist_ok=True, mode=0o700)
    return root / (version + ".json")


def train(conn, settings, dataset, synthetic):
    """Snapshots, an offline fit, and a registry entry with everything needed to reproduce it.
    Returns {"status": "candidate", ...} or {"status": "insufficient data", "reason": ...}."""
    rules = policy(settings, synthetic)
    rows, excluded = eligible(conn, dataset, synthetic, "model_training")
    eval_rows, eval_excluded = eligible(conn, dataset, synthetic, "model_evaluation")
    sets, capped, problem = split(rows, eval_rows, rules, spent_external(conn, dataset, synthetic))
    excluded.update(capped)
    if problem:
        return {"status": "insufficient data", "reason": problem, "exclusions": excluded,
                "available": _counts(rows)}
    model, selection = fit(sets["training"], rules, dataset, synthetic)
    if model is None:
        return {"status": "insufficient data", "reason": selection["problem"], "exclusions": excluded}
    train_id, train_sha = take_snapshot(conn, "training", "model_training", dataset, synthetic, sets["training"],
                                        excluded, rules)
    dev_id, dev_sha = take_snapshot(conn, "development", "model_training", dataset, synthetic, sets["development"],
                                    {}, rules)
    body = _canon(model)
    digest = _sha(body)
    version = ("synthetic-" if synthetic else "") + f"helios-ranker-{dataset}-{digest[:12]}"
    existing = conn.execute("select id from restricted.model_versions where id = %s", (version,)).fetchone()
    development = None
    if sets["development"]:
        reveal, _ = coverage(model, sets["development"])
        development = {"n_donors": len({r["donor_token"] for r in sets["development"]}),
                       "binding_coverage": _rate(reveal, "binding_baseline"),
                       "model_coverage": _rate(reveal, "simple_fitted_ranker"),
                       "note": "Reported for information. Not used to choose or tune the model."}
    previous = conn.execute(
        "select id, record from restricted.model_versions where endpoint_dataset = %s and synthetic = %s "
        "order by created_at desc limit 1", (dataset, synthetic)).fetchone()
    changes = None
    if previous and previous["id"] != version:
        old = previous["record"]["weights"]
        changes = {"compared_with": previous["id"],
                   "delta": {k: round(model["weights"][k] - old.get(k, 0.0), 6) for k in model["weights"]}}
    record = {
        "format": "helios-model-record/1", "model_version": version, "created": _now(),
        "code": {"engine": ENGINE_KEY, "service": VERSION, "fit": "vaccine_benchmark.fit_shared_model",
                 "scoring": vb.scoring_code_sha256()},
        "feature_definitions": {"features": list(vb.SHARED_FEATURES), "binding": model["binding_feature"],
                                "orientation": "each feature is oriented so that higher means more likely "
                                               "recognised; weights are constrained to be non-negative"},
        "endpoint_dataset": dataset, "synthetic": bool(synthetic), "seed": model["seed"],
        "consent_snapshot": {"purpose": "model_training", "taken": _now(),
                             "terms_versions": sorted({r["terms_version"] for r in sets["training"]}),
                             "contributions": len(sets["training"]),
                             "rule": "accepted, not withdrawn, permitted for model training, and covered by a "
                                     "verified authorisation at the moment the snapshot was taken"},
        "input_hashes": {"training_manifest_sha256": train_sha, "development_manifest_sha256": dev_sha},
        "selection": selection, "weights": model["weights"], "bias": model["bias"], "weight_changes": changes,
        "development": development, "policy": rules, "artifact_sha256": digest,
        "limitations": "Fitted for ranking research only. It gives no probability of response for a patient "
                       "and supports no treatment or efficacy claim.",
    }
    if not existing:
        path = model_path(settings, version)
        path.write_text(body, encoding="utf-8")
        os.chmod(path, 0o600)
        conn.execute(
            "insert into restricted.model_versions (id, synthetic, endpoint_dataset, artifact_sha256, "
            "training_snapshot, development_snapshot, record) values (%s, %s, %s, %s, %s, %s, %s)",
            (version, synthetic, dataset, digest, train_id, dev_id, json.dumps(record)))
    return {"status": "candidate", "model_version": version, "artifact_sha256": digest, "record": record,
            "sets": sets, "exclusions": excluded, "evaluation_exclusions": eval_excluded,
            "already_registered": bool(existing)}


def load_artifact(conn, settings, version):
    """The stored model for a registry entry, refused unless its bytes match what was evaluated."""
    row = conn.execute("select artifact_sha256, synthetic, status from restricted.model_versions where id = %s",
                       (version,)).fetchone()
    if row is None:
        raise ValueError("Unknown model version.")
    body = model_path(settings, version).read_text(encoding="utf-8")
    if _sha(body) != row["artifact_sha256"]:
        raise ValueError("The stored model does not match the artifact that was registered and evaluated.")
    return json.loads(body), row


# ------------------------------------------------------------------ evaluation
def evaluate(conn, settings, version, external_rows, dataset, synthetic):
    """One evaluation on the held-out lab. The plan, including the frozen picks, is committed before any
    external outcome is read; the result is written once."""
    rules = policy(settings, synthetic)
    model, _ = load_artifact(conn, settings, version)
    still = [r for r in external_rows]
    ext_id, ext_sha = take_snapshot(conn, "external", "model_evaluation", dataset, synthetic, still, {}, rules)
    done = conn.execute("select id, result, plan from restricted.evaluations where model_version = %s and "
                        "snapshot_id = %s and result is not null", (version, ext_id)).fetchone()
    if done:                                  # never score the same model on the same outcomes twice
        return dict(done["result"], evaluation=str(done["id"]), plan=done["plan"], repeated=True)
    feats = [c for r in still for c in feature_rows(r["payload"], r["donor_token"])]
    picks, abstain = picks_for(model, feats)
    plan = {"format": "helios-evaluation-plan/1", "model_version": version,
            "artifact_sha256": _sha(_canon(model)), "external_manifest_sha256": ext_sha,
            "endpoint_dataset": dataset, "metric": rules["metric"], "budget": rules["budget"],
            "comparator": rules["comparator"], "challenger": rules["challenger"], "bar": rules["bar"],
            "min_external_patients": rules["min_external_patients"],
            "eligibility": "patients with at least one individually measured recognised target, as in the "
                           "engine's registered scoring rule",
            "exclusions": "indeterminate and abstained patients are excluded pairwise",
            "picks_sha256": _sha({"picks": picks, "abstain": abstain}), "seed": rules["seed"],
            "scoring_code_sha256": vb.scoring_code_sha256(), "locked": _now()}
    plan_sha = _sha(plan)
    eval_id = conn.execute(
        "insert into restricted.evaluations (model_version, snapshot_id, plan, plan_sha256) values (%s, %s, %s, %s) "
        "returning id", (version, ext_id, json.dumps(plan), plan_sha)).fetchone()["id"]
    conn.commit()                                                   # the plan is durable before outcomes are read
    labeled = [c for r in still for c in labeled_rows(r["payload"], r["donor_token"])]
    reveal = vb.score_external_reveal(labeled, picks, abstain, "simple_fitted_ranker", "binding_baseline")
    paired = reveal["paired_contrast"]
    n, diff, ci = paired["n_paired_patients"], paired["observed_rate_difference"], paired["ci95_rate_difference"]
    if n < rules["min_external_patients"]:
        decision = "insufficient_data"
    elif diff >= MCID and ci[0] is not None and ci[0] > 0:
        decision = "meets_bar"
    else:
        decision = "does_not_meet_bar"
    result = {"n_paired_patients": n, "n_eligible": reveal["n_eligible"], "n_patients": reveal["n_patients"],
              "binding_coverage": paired["comparator_hit_rate"], "model_coverage": paired["challenger_hit_rate"],
              "rate_difference": diff, "ci95": ci,
              "discordant_model_only": paired["discordant_challenger_only"],
              "discordant_binding_only": paired["discordant_comparator_only"],
              "indeterminate": len(reveal["patients_indeterminate"]), "decision": decision,
              "plan_sha256": plan_sha, "decided": _now(),
              "statement": "Laboratory recognition readouts on already contributed cases. No claim about clinical "
                           "benefit, treatment or vaccine efficacy follows from this result."}
    conn.execute("update restricted.evaluations set result = %s, decision = %s, decided_at = now() where id = %s",
                 (json.dumps(result), decision, eval_id))
    return dict(result, evaluation=str(eval_id), plan=plan)


def cycle(conn, settings, dataset, synthetic):
    """One pass of continuous evaluation for one endpoint dataset, after quarantine review has run.
    It never promotes anything."""
    rules = policy(settings, synthetic)
    rows, excluded = eligible(conn, dataset, synthetic, "model_training")
    donors = len({r["donor_token"] for r in rows})
    state = conn.execute("select outcomes_at_last_run from restricted.evaluation_state where endpoint_dataset = %s "
                         "and synthetic = %s", (dataset, synthetic)).fetchone()
    seen = state["outcomes_at_last_run"] if state else 0
    base = {"endpoint_dataset": dataset, "synthetic": synthetic, "exclusions": excluded,
            "independent_donors": donors, "new_since_last_run": donors - seen,
            "needed": rules["min_new_independent_donors"]}
    if donors - seen < rules["min_new_independent_donors"]:
        return dict(base, status="insufficient data",
                    reason=f"{donors - seen} new independent donors with reviewed, authorised outcomes; "
                           f"{rules['min_new_independent_donors']} are needed before an evaluation is run")
    trained = train(conn, settings, dataset, synthetic)
    if trained["status"] != "candidate":
        return dict(base, **{k: trained[k] for k in ("status", "reason") if k in trained})
    result = evaluate(conn, settings, trained["model_version"], trained["sets"]["external"], dataset, synthetic)
    conn.execute(
        "insert into restricted.evaluation_state (endpoint_dataset, synthetic, outcomes_at_last_run, last_run_at) "
        "values (%s, %s, %s, now()) on conflict (endpoint_dataset, synthetic) do update set "
        "outcomes_at_last_run = excluded.outcomes_at_last_run, last_run_at = now()", (dataset, synthetic, donors))
    return dict(base, status="evaluated", model_version=trained["model_version"], decision=result["decision"],
                result={k: v for k, v in result.items() if k != "plan"})


# ------------------------------------------------------------------ serving: shadow, approval, rollback
def _withdrawn_in_training(conn, version):
    return conn.execute(
        "select count(*) as n from restricted.model_versions m join restricted.snapshot_items i "
        "on i.snapshot_id = m.training_snapshot join restricted.contributions c on c.receipt_id = i.receipt_id "
        "where m.id = %s and c.state <> 'accepted'", (version,)).fetchone()["n"]


def _refuse(conn, channel, version, by, why):
    conn.execute("insert into restricted.serving_history (channel, action, to_version, by, reason) values "
                 "(%s, 'refuse', %s, %s, %s)", (channel, version, by, why[:300]))
    conn.commit()
    raise PermissionError(why)


def set_shadow(conn, settings, version, by):
    """Mark a model that passed its evaluation as a silent challenger. It still orders nothing."""
    row = conn.execute("select status from restricted.model_versions where id = %s", (version,)).fetchone()
    passed = conn.execute("select 1 from restricted.evaluations where model_version = %s and decision = 'meets_bar'",
                          (version,)).fetchone()
    if row is None or not passed or row["status"] != "candidate":
        raise PermissionError("Only a candidate whose locked evaluation met the bar can become a silent challenger.")
    load_artifact(conn, settings, version)
    conn.execute("update restricted.model_versions set status = 'shadow' where id = %s", (version,))
    return {"model_version": version, "status": "shadow", "by": by}


def promote(conn, settings, version, channel, by, reason):
    """Let an approved model take part in ordering on a channel. Every condition is re-checked here."""
    row = conn.execute("select status, synthetic from restricted.model_versions where id = %s", (version,)).fetchone()
    if row is None:
        raise ValueError("Unknown model version.")
    if channel == "production":
        if settings.gate_model_promotion != "on":
            _refuse(conn, channel, version, by, "Model promotion is switched off on this instance.")
        if row["synthetic"]:
            _refuse(conn, channel, version, by, "A model fitted on synthetic rehearsal data can never serve researchers.")
    elif not row["synthetic"]:
        _refuse(conn, channel, version, by, "The rehearsal channel takes synthetic models only.")
    if row["status"] not in ("shadow", "approved"):
        _refuse(conn, channel, version, by, "Only a silent challenger that met its bar can be promoted.")
    if not conn.execute("select 1 from restricted.evaluations where model_version = %s and decision = 'meets_bar'",
                        (version,)).fetchone():
        _refuse(conn, channel, version, by, "This model has no locked evaluation that met the bar.")
    gone = _withdrawn_in_training(conn, version)
    if gone:
        _refuse(conn, channel, version, by, f"{gone} contribution(s) in its training snapshot were withdrawn or "
                                           "rejected since it was fitted. Refit before promoting.")
    try:
        load_artifact(conn, settings, version)
    except (ValueError, OSError) as error:
        _refuse(conn, channel, version, by, str(error))
    if not reason or len(reason.strip()) < 8:
        _refuse(conn, channel, version, by, "Promotion needs a recorded approval reason.")
    current = conn.execute("select model_version from restricted.serving where channel = %s for update",
                           (channel,)).fetchone()["model_version"]
    conn.execute("update restricted.serving set previous_version = %s, model_version = %s, updated_at = now(), "
                 "updated_by = %s, reason = %s where channel = %s", (current, version, by, reason[:300], channel))
    conn.execute("update restricted.model_versions set status = 'approved' where id = %s", (version,))
    conn.execute("insert into restricted.serving_history (channel, action, from_version, to_version, by, reason) "
                 "values (%s, 'promote', %s, %s, %s, %s)", (channel, current, version, by, reason[:300]))
    return {"channel": channel, "serving": version, "previous": current}


def rollback(conn, channel, by, reason="operator rollback"):
    """One step back: to the last approved model if there was one, otherwise to binding only."""
    row = conn.execute("select model_version, previous_version from restricted.serving where channel = %s for update",
                       (channel,)).fetchone()
    target = row["previous_version"]
    if target is not None and conn.execute("select status from restricted.model_versions where id = %s",
                                           (target,)).fetchone()["status"] != "approved":
        target = None
    conn.execute("update restricted.serving set model_version = %s, previous_version = null, updated_at = now(), "
                 "updated_by = %s, reason = %s where channel = %s", (target, by, reason[:300], channel))
    if row["model_version"]:
        conn.execute("update restricted.model_versions set status = 'retired' where id = %s", (row["model_version"],))
    conn.execute("insert into restricted.serving_history (channel, action, from_version, to_version, by, reason) "
                 "values (%s, 'rollback', %s, %s, %s, %s)", (channel, row["model_version"], target, by, reason[:300]))
    return {"channel": channel, "serving": target or "binding only", "rolled_back_from": row["model_version"]}


def served(conn, settings, channel="production"):
    """What orders targets on this channel right now. Falls back to binding only if anything is wrong."""
    row = conn.execute("select model_version from restricted.serving where channel = %s", (channel,)).fetchone()
    if not row or not row["model_version"]:
        return None, None
    try:
        model, _ = load_artifact(conn, settings, row["model_version"])
    except (ValueError, OSError, RuntimeError):
        return None, row["model_version"]
    return model, row["model_version"]


# ------------------------------------------------------------------ what may be shown
def publish(conn, settings):
    """Refresh the two public facts: which method orders targets, and suppressed counts of real contributions."""
    model, version = served(conn, settings, "production")
    if model is None:
        ranking = {"status": "binding_only", "learned_model_contributed": False, "model_version": None,
                   "label": "Binding only. No learned model takes part in the order."}
        if version:
            ranking["note"] = "A promoted model failed its integrity check and is not in use."
    else:
        ranking = {"status": "approved_model", "learned_model_contributed": True, "model_version": version,
                   "label": "An approved learned model takes part in the order. See Methods."}
    small = policy(settings, False)["public_small_count"]
    show = lambda n: n if n >= small else f"fewer than {small}"
    real = conn.execute(
        "select count(distinct lab_token) as labs, count(distinct donor_token) as donors, count(*) as records "
        "from restricted.contributions where not synthetic and state = 'accepted'").fetchone()
    last = conn.execute("select e.decision, e.decided_at from restricted.evaluations e join restricted.model_versions m "
                        "on m.id = e.model_version where not m.synthetic and e.decision is not null "
                        "order by e.decided_at desc limit 1").fetchone()
    contributions = {"status": last["decision"].replace("_", " ") if last else "insufficient data",
                     "labs": show(real["labs"]), "independent_donors": show(real["donors"]),
                     "accepted_records": show(real["records"]),
                     "note": "Counts of real, reviewed, accepted contributions. Small counts are not shown exactly."}
    for key, value in (("ranking", ranking), ("contributions", contributions)):
        conn.execute("insert into core.public_stats (key, value) values (%s, %s) on conflict (key) do update "
                     "set value = excluded.value, updated_at = now()", (key, json.dumps(value, default=str)))
    return {"ranking": ranking, "contributions": contributions}


def operator_report(conn, settings):
    """The restricted view: exact counts, exclusions by reason, drift, and what is serving."""
    out = {"generated": _now(), "datasets": [], "serving": [], "models": [], "evaluations": []}
    groups = conn.execute("select distinct endpoint_dataset, synthetic from restricted.contributions "
                          "order by 2, 1").fetchall()
    for g in groups:
        dataset, synthetic = g["endpoint_dataset"], g["synthetic"]
        rows = conn.execute("select state, lab_token, donor_token, payload, review, received_at, purposes "
                            "from restricted.contributions where endpoint_dataset = %s and synthetic = %s",
                            (dataset, synthetic)).fetchall()
        accepted = [r for r in rows if r["state"] == "accepted"]
        states, missing, rejected, flags = {}, {}, {}, {}
        for r in rows:
            states[r["state"]] = states.get(r["state"], 0) + 1
            for f in (r["review"] or {}).get("flags", []) + (r["review"] or {}).get("notes", []):
                (rejected if r["state"] == "rejected" else flags)[f] = (rejected if r["state"] == "rejected" else flags).get(f, 0) + 1
        for r in accepted:
            for t in r["payload"]["targets"]:
                if not (t["result_state"] in EVALUABLE and t["qc_status"] != "fail"):
                    missing[t["result_state"]] = missing.get(t["result_state"], 0) + 1
        _, excluded = eligible(conn, dataset, synthetic, "model_training")
        per_lab = {}
        for r in accepted:
            per_lab.setdefault(r["lab_token"], set()).add(r["donor_token"])
        total = sum(len(v) for v in per_lab.values()) or 1
        out["datasets"].append({
            "endpoint_dataset": dataset, "synthetic": synthetic, "records_by_state": states,
            "accepted": _counts(accepted), "missing_outcomes_by_state": missing,
            "rejected_by_reason": rejected, "review_notes": flags, "exclusions_from_training_by_reason": excluded,
            "largest_lab_share_of_donors": round(max((len(v) for v in per_lab.values()), default=0) / total, 3),
            "permitted_for": {p: sum(p in r["purposes"] for r in accepted)
                              for p in ("quality_review", "model_evaluation", "model_training")},
            "drift": drift(conn, dataset, synthetic, accepted),
            "evaluation_threshold": policy(settings, synthetic)["min_new_independent_donors"],
        })
    out["serving"] = conn.execute("select channel, model_version, previous_version, updated_at, updated_by, reason "
                                  "from restricted.serving order by channel").fetchall()
    out["history"] = conn.execute("select channel, action, from_version, to_version, at, by, reason from "
                                  "restricted.serving_history order by id desc limit 20").fetchall()
    out["models"] = conn.execute("select id, status, synthetic, endpoint_dataset, created_at, artifact_sha256 "
                                 "from restricted.model_versions order by created_at desc limit 20").fetchall()
    out["evaluations"] = conn.execute(
        "select model_version, decision, decided_at, result -> 'rate_difference' as rate_difference, "
        "result -> 'ci95' as ci95, result -> 'n_paired_patients' as n_paired_patients from restricted.evaluations "
        "order by plan_locked_at desc limit 20").fetchall()
    out["authorizations_awaiting_verification"] = conn.execute(
        "select id, lab_id, purpose, basis_ref, recorded_at, valid_until from core.lab_authorizations "
        "where verified_at is null and revoked_at is null and valid_until > now() order by recorded_at").fetchall()
    if not groups:
        out["status"] = "insufficient data"
    return out


def drift(conn, dataset, synthetic, accepted):
    """How far the inputs of records outside the latest training snapshot sit from that snapshot, per feature,
    in training standard deviations. A large shift means the fitted model is being asked about different data."""
    latest = conn.execute("select training_snapshot from restricted.model_versions where endpoint_dataset = %s and "
                          "synthetic = %s order by created_at desc limit 1", (dataset, synthetic)).fetchone()
    if not latest:
        return {"status": "no fitted model to compare with"}
    inside = {str(r["receipt_id"]) for r in conn.execute(
        "select receipt_id from restricted.snapshot_items where snapshot_id = %s", (latest["training_snapshot"],))}
    base = snapshot_rows(conn, latest["training_snapshot"])
    newer = conn.execute("select receipt_id, payload from restricted.contributions where endpoint_dataset = %s and "
                         "synthetic = %s and state = 'accepted'", (dataset, synthetic)).fetchall()
    newer = [r for r in newer if str(r["receipt_id"]) not in inside]
    if not newer:
        return {"status": "no accepted records outside the training snapshot"}

    def values(rows, key):
        return [t["inputs"][key] for r in rows for t in r["payload"]["targets"] if t["inputs"].get(key) is not None]
    shift = {}
    for key in ("net_affinity", "net_affinity_rank", "tumor_abundance", "binding_stability", "frac_hydrophobic",
                "agretopicity", "foreignness"):
        a, b = values(base, key), values(newer, key)
        if len(a) < 2 or not b:
            continue
        mean = sum(a) / len(a)
        sd = (sum((x - mean) ** 2 for x in a) / (len(a) - 1)) ** 0.5 or 1.0
        shift[key] = round((sum(b) / len(b) - mean) / sd, 3)
    return {"status": "compared", "records_outside_training": len(newer), "standardised_mean_shift": shift}
