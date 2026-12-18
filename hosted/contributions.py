"""The optional contribution of reviewed results: the workspace side.

Nothing here runs unless a researcher chooses "Contribute reviewed results" on a frozen case that has a
measured-outcome table attached. Opening, importing, editing, saving, freezing, attaching outcomes, searching
and exporting never call this module's writers, and none of them can reach the restricted store: the web
database role has no access to it apart from three functions that re-check every condition in the database.

What leaves the workspace is rebuilt from an allowlist. Local identifiers, file names, notes, free-text
descriptors, alleles and sequences are not in it; targets are numbered by position and the lab, donor and case
are replaced by keyed tokens that only this deployment can recompute.
"""
import hashlib
import hmac
import json
import re

from . import cases, config
from .cases import Conflict, NotFound, Refused

FORMAT = "helios-contribution/1"
BINDING_ONLY = {
    "status": "binding_only", "learned_model_contributed": False, "model_version": None,
    "label": "Binding only. No learned model takes part in the order.",
}
PURPOSE_TEXT = {
    "quality_review": "Checking the record for completeness, duplicates and conflicts before any other use.",
    "model_evaluation": "Measuring, on data a model never trained on, whether a ranking method picks targets "
                        "that were later measured as recognised.",
    "model_training": "Fitting the weights of a ranking model offline. Never during a request, and never "
                      "without a later evaluation on separate data.",
}
ASSAY_CLASSES = (("elispot", r"elispot|eli-spot|fluorospot"), ("multimer", r"tetramer|multimer|dextramer"),
                 ("ics", r"intracellular|\bics\b|flow"), ("activation_marker", r"4-1bb|cd137|ox40|cd69|aim\b"))
WITHDRAW_REASONS = ("permission_withdrawn", "submitted_in_error", "data_corrected", "other")
NEVER = ("The uploaded files and their names", "Patient, specimen and target codes used in your lab",
         "Free-text descriptions (assay name, time point wording, source, correction reasons, notes)",
         "HLA alleles, peptide or nucleotide sequences, gene names",
         "Who in your lab prepared, reviewed or edited the case", "Drafts, searches, clicks and time on page",
         "The exact date and time of the freeze (only the month is kept)")
EVALUABLE = ("tested_positive", "tested_negative")


def linkage_key(settings):
    if settings.linkage_key:
        return settings.linkage_key.encode("utf-8")
    return hmac.new(settings.secret_key.encode("utf-8"), b"helios-linkage/1", hashlib.sha256).digest()


def token(settings, kind, *parts):
    """A keyed pseudonym. The same input always gives the same token here and cannot be reversed without the key."""
    message = (kind + "\x1f" + "\x1f".join(str(p) for p in parts)).encode("utf-8")
    return kind[0] + hmac.new(linkage_key(settings), message, hashlib.sha256).hexdigest()[:31]


def _assay_class(text):
    low = (text or "").lower()
    return next((name for name, pattern in ASSAY_CLASSES if re.search(pattern, low)), "other")


def _days(text):
    """Days after the reference point, read from wording such as "12 weeks", "week 12" or "day 21"."""
    low = (text or "").lower()
    unit = r"(days?|d|weeks?|wks?|w|months?|mos?)"
    m = re.search(r"(\d{1,4})\s*" + unit + r"\b", low)
    if m:
        number, word = m.group(1), m.group(2)
    else:
        m = re.search(r"\b" + unit + r"\s*(\d{1,4})\b", low)
        if not m:
            return None
        word, number = m.group(1), m.group(2)
    return int(number) * {"d": 1, "w": 7, "m": 30}[word[0]]


def serving_status(conn):
    row = conn.execute("select value from core.public_stats where key = 'ranking'").fetchone()
    return row["value"] if row else BINDING_ONLY


def _gate_reason(settings, synthetic, data_class):
    gate = settings.gate_contributions
    if gate == "off":
        return "Contributions are closed on this instance."
    if not synthetic and gate != "on":
        return "This instance accepts contributions of synthetic rehearsal data only."
    if not synthetic and data_class != "real_authorized":
        return "This workspace is not authorised for real data."
    return None


def case_state(conn, settings, lab_id, hosted):
    """Whether "Contribute reviewed results" can be offered for this case, and if not, why."""
    row = conn.execute("select c.synthetic, l.data_class from ws.cases c join core.labs l on l.id = c.lab_id "
                       "where c.lab_id = %s and c.version = %s limit 1", (lab_id, hosted["version"])).fetchone()
    lab = conn.execute("select data_class from core.labs where id = %s", (lab_id,)).fetchone()
    out = {"gate": settings.gate_contributions, "available": False, "terms_version": config.TERMS_VERSION}
    if settings.gate_contributions == "off":
        out["reason"] = "Contributions are closed on this instance."
    elif not hosted.get("frozen"):
        out["reason"] = "Freeze an order first. Only a frozen case with measured outcomes can be contributed."
    elif hosted["freeze"]["endpoint_dataset"] not in hosted.get("outcomes", {}):
        out["reason"] = "Attach the measured outcomes for the frozen endpoint first."
    else:
        out["available"] = True
    out["data_class"] = lab["data_class"] if lab else None
    del row
    return out


def build(conn, settings, lab_id, case_id):
    """The allowlisted record for one frozen case with outcomes, plus the tokens that travel beside it."""
    row = conn.execute("select uid, synthetic, version from ws.cases where lab_id = %s and case_id = %s",
                       (lab_id, case_id)).fetchone()
    if row is None:
        raise NotFound()
    lab = conn.execute("select data_class from core.labs where id = %s", (lab_id,)).fetchone()
    reason = _gate_reason(settings, row["synthetic"], lab["data_class"])
    if reason:
        raise Refused(reason)
    files = {r["path"]: r["body"] for r in conn.execute(
        "select path, body from ws.case_files where lab_id = %s and case_id = %s and path like 'hosted/%%' "
        "or (lab_id = %s and case_id = %s and path = 'meta.json')", (lab_id, case_id, lab_id, case_id))}
    if "hosted/freeze.json" not in files:
        raise Refused("Freeze an order first. Only a frozen case with measured outcomes can be contributed.")
    freeze = json.loads(files["hosted/freeze.json"])
    dataset = freeze["endpoint_dataset"]
    path = f"hosted/outcomes-{dataset}.json"
    if path not in files:
        raise Refused("Attach the measured outcomes for the frozen endpoint first.")
    table = json.loads(files[path])
    meta = json.loads(files["meta.json"])
    position = {cid: i + 1 for i, cid in enumerate(freeze["order"])}
    registry = [r["candidate_id"] for r in table["records"]]          # registry order, every target once
    by_id = {r["candidate_id"]: r for r in table["records"]}
    targets = []
    for index, cid in enumerate(registry, 1):
        record, inputs = by_id[cid], freeze.get("model_inputs", {}).get(cid, {})
        targets.append({
            "t": index, "frozen_position": position.get(cid),
            "eligible": bool(freeze["eligibility"].get(cid, {}).get("eligible")),
            "inputs": {k: inputs.get(k) for k in cases.MODEL_INPUTS},
            "result_state": record["result_state"], "value": record["value"], "qc_status": record["qc_status"],
        })
    method = freeze["method"]
    payload = {
        "format": FORMAT, "synthetic": bool(row["synthetic"]), "endpoint_dataset": dataset,
        "assay_class": _assay_class(table["assay"]), "time_point_days": _days(table["time_point"]),
        "threshold": table["threshold"], "units": table["units"], "selection_method": table["selection_method"],
        "outcome_table_version": table["version"],
        "frozen": {"month": freeze["frozen_at"][:7], "method": method["id"], "binding_scale": method["binding_scale"],
                   "binder_threshold": method["binder_threshold"], "budget": method["budget"],
                   "tie_policy": method["tie_policy"], "engine": method["engine"],
                   "order_edited_by_researcher": method["order_edited_by_researcher"],
                   "abstained": bool(freeze["abstained"]), "study_mode": freeze["study_mode"],
                   "blinding_verifiable": freeze["blinding_verifiable"],
                   "outcome_exposed_before_freeze": freeze["outcome_exposed_before_freeze"],
                   "learned_model_contributed": bool(freeze["model"]["learned_model_contributed"])},
        "targets": targets,
        "counts": table["counts"],
    }
    digest = hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()
    tokens = {"lab": token(settings, "lab", lab_id), "donor": token(settings, "donor", lab_id, meta.get("patient")),
              "case": token(settings, "case", row["uid"])}
    return payload, digest, tokens, row


def _authorizations(conn, lab_id):
    rows = conn.execute(
        "select purpose, basis_ref, valid_until, verified_at is not null as verified, revoked_at is not null as "
        "revoked, valid_until > now() as current from core.lab_authorizations where lab_id = %s "
        "order by recorded_at desc", (lab_id,)).fetchall()
    out = {}
    for purpose in config.PURPOSES:
        mine = [r for r in rows if r["purpose"] == purpose]
        usable = [r for r in mine if r["verified"] and not r["revoked"] and r["current"]]
        out[purpose] = {"on_file": bool(mine), "verified": bool(usable),
                        "valid_until": usable[0]["valid_until"] if usable else None,
                        "pending_verification": any(not r["verified"] and not r["revoked"] and r["current"]
                                                    for r in mine)}
    return out


def preview(conn, settings, lab_id, case_id):
    """Exactly what would be sent, field by field, before anyone is asked to permit anything."""
    payload, digest, _, _ = build(conn, settings, lab_id, case_id)
    evaluable = sum(t["result_state"] in EVALUABLE and t["qc_status"] != "fail" for t in payload["targets"])
    fields = [
        {"field": "Synthetic or real", "value": "synthetic" if payload["synthetic"] else "real",
         "why": "Synthetic records are used for rehearsal only and never mixed with real ones."},
        {"field": "Endpoint dataset", "value": payload["endpoint_dataset"],
         "why": "Baseline recognition, post-vaccination readout and paired newly detected response are kept apart."},
        {"field": "Assay class", "value": payload["assay_class"],
         "why": "A coded category derived from your assay description. The description itself is not sent."},
        {"field": "Time point (days)", "value": payload["time_point_days"],
         "why": "A number read from your time-point wording when it states days, weeks or months; otherwise blank."},
        {"field": "Positivity threshold and units", "value": f"{payload['threshold']} {payload['units']}",
         "why": "Needed to interpret each measured value."},
        {"field": "How tested targets were chosen", "value": payload["selection_method"],
         "why": "Selection can bias what a model learns, so it is recorded and reviewed."},
        {"field": "Frozen order", "value": f"{sum(t['frozen_position'] is not None for t in payload['targets'])} "
                                           f"positions, frozen in {payload['frozen']['month']}",
         "why": "The order fixed before outcomes were attached, as positions only."},
        {"field": "Freeze conditions", "value": {k: payload["frozen"][k] for k in (
            "method", "binding_scale", "binder_threshold", "budget", "order_edited_by_researcher", "study_mode",
            "blinding_verifiable", "outcome_exposed_before_freeze", "learned_model_contributed")},
         "why": "Whether the order was fixed blind to outcomes, and by which method."},
        {"field": "Per-target prediction-time inputs", "value": list(cases.MODEL_INPUTS),
         "why": "The numeric inputs as they stood at the freeze. Nothing measured later."},
        {"field": "Per-target measured result", "value": payload["counts"],
         "why": f"{evaluable} of {len(payload['targets'])} targets carry a tested, quality-passed call. "
                "Untested, withheld, pooled, conflicting and failed-QC targets stay labelled as such and are "
                "never treated as negatives."},
        {"field": "Target numbering", "value": f"t1 … t{len(payload['targets'])}",
         "why": "Targets are numbered by position. Your target codes are not sent."},
    ]
    return {
        "payload_sha256": digest, "fields": fields, "never_included": list(NEVER), "record": payload,
        "purposes": [{"id": p, "text": PURPOSE_TEXT[p]} for p in config.PURPOSES],
        "authorizations": _authorizations(conn, lab_id), "terms_version": config.TERMS_VERSION,
        "storage": "A restricted store separate from every workspace. The web application cannot read it.",
        "retention": "Kept until withdrawn, or until the operator's stated retention period ends, whichever "
                     "comes first. See the privacy page for the period on this instance.",
        "withdrawal": "An owner or reviewer of your lab can withdraw a contribution at any time. A withdrawn "
                      "record is excluded from every later dataset snapshot and from model promotion. A model "
                      "already fitted on a snapshot that contained it cannot be promoted without being refitted.",
        "who_decides": "Preparing this is not enough. A different owner or reviewer in your lab must approve it, "
                       "and your lab must have an authorisation on file, verified by the operator, for each "
                       "purpose you permit. A click alone cannot establish permission to reuse patient data.",
        "clinical_claim": "These are laboratory readouts. Contributing them makes no statement about clinical "
                          "benefit, and none is derived from them.",
    }


def prepare(conn, settings, lab_id, user_id, case_id, data, request_id=""):
    """Record one person's request to contribute. Nothing is sent until a different reviewer approves."""
    purposes = data.get("purposes")
    if (not isinstance(purposes, dict) or set(purposes) != set(config.PURPOSES)
            or not all(type(v) is bool for v in purposes.values())):
        raise Refused("Answer yes or no for each reuse purpose separately.")
    if not any(purposes.values()):
        raise Refused("No reuse purpose was permitted, so nothing was prepared.")
    if (purposes["model_training"] or purposes["model_evaluation"]) and not purposes["quality_review"]:
        raise Refused("Model use requires quality review first. Permit quality review, or permit neither.")
    if data.get("terms_version") != config.TERMS_VERSION:
        raise Refused("The contribution terms changed. Review the preview again.")
    if data.get("reviewed_preview") is not True:
        raise Refused("Review the field-by-field preview before preparing a contribution.")
    payload, digest, _, row = build(conn, settings, lab_id, case_id)
    if data.get("payload_sha256") != digest:
        raise Conflict("The case changed after the preview was shown. Review the preview again.")
    if conn.execute("select 1 from ws.contribution_requests where lab_id = %s and payload_sha256 = %s and state in "
                    "('awaiting_lab_review', 'submitted')", (lab_id, digest)).fetchone():
        raise Conflict("This exact record is already prepared or submitted.")
    request = conn.execute(
        "insert into ws.contribution_requests (lab_id, case_uid, prepared_by, terms_version, purposes, payload, "
        "payload_sha256) values (%s, %s, %s, %s, %s, %s, %s) returning id, prepared_at",
        (lab_id, row["uid"], user_id, config.TERMS_VERSION, json.dumps(purposes), json.dumps(payload),
         digest)).fetchone()
    conn.execute("insert into core.audit (lab_id, actor, action, object_type, object_ref, detail, request_id) "
                 "values (%s, %s, 'contribution.prepare', 'contribution_request', %s, %s, %s)",
                 (lab_id, user_id, str(request["id"]),
                  json.dumps({"purposes": [p for p, v in purposes.items() if v]}), request_id))
    return {"request": str(request["id"]), "state": "awaiting_lab_review", "prepared_at": request["prepared_at"],
            "next": "A different owner or reviewer in your lab must approve this before anything is sent."}


def list_for_lab(conn, settings, lab_id):
    requests = conn.execute(
        "select r.id, r.state, r.prepared_at, r.purposes, r.terms_version, r.receipt_id, r.reviewed_at, "
        "r.prepared_by = core.app_user() as mine, c.case_id, r.payload ->> 'endpoint_dataset' as endpoint_dataset "
        "from ws.contribution_requests r left join ws.cases c on c.lab_id = r.lab_id and c.uid = r.case_uid "
        "where r.lab_id = %s order by r.prepared_at desc limit 200", (lab_id,)).fetchall()
    role = conn.execute("select core.current_role_name() as r").fetchone()["r"]
    receipts = conn.execute("select * from ws.lab_receipts()").fetchall() if role in ("owner", "reviewer") else []
    return {"gate": settings.gate_contributions, "requests": requests, "receipts": receipts,
            "authorizations": _authorizations(conn, lab_id), "terms_version": config.TERMS_VERSION,
            "withdraw_reasons": list(WITHDRAW_REASONS)}


def review(conn, settings, lab_id, user_id, request, data, request_id=""):
    """A lab reviewer approves or declines. Approval is the only way a record reaches the restricted store."""
    decision = data.get("decision")
    row = conn.execute("select id, case_uid, prepared_by, state, payload_sha256 from ws.contribution_requests "
                       "where lab_id = %s and id::text = %s for update", (lab_id, str(request))).fetchone()
    if row is None:
        raise NotFound()
    if row["state"] != "awaiting_lab_review":
        raise Conflict("This contribution is no longer awaiting review.")
    if decision == "decline":
        state = "cancelled" if str(row["prepared_by"]) == str(user_id) else "declined"
        conn.execute("update ws.contribution_requests set state = %s, reviewed_by = %s, reviewed_at = now() "
                     "where id = %s", (state, user_id, row["id"]))
        conn.execute("insert into core.audit (lab_id, actor, action, object_type, object_ref, request_id) values "
                     "(%s, %s, %s, 'contribution_request', %s, %s)",
                     (lab_id, user_id, "contribution." + state, str(row["id"]), request_id))
        return {"state": state}
    if decision != "approve" or data.get("confirm") is not True:
        raise Refused("Choose approve or decline. Approval must be confirmed explicitly.")
    case = conn.execute("select case_id from ws.cases where lab_id = %s and uid = %s",
                        (lab_id, row["case_uid"])).fetchone()
    if case is None:
        raise Conflict("The case was deleted, so this contribution can no longer be approved.")
    _, digest, tokens, _ = build(conn, settings, lab_id, case["case_id"])
    if digest != row["payload_sha256"]:
        conn.execute("update ws.contribution_requests set state = 'cancelled', reviewed_at = now() where id = %s",
                     (row["id"],))
        return {"state": "cancelled", "reason": "The case changed after this contribution was prepared. "
                                                "Prepare it again from the current record."}
    receipt = conn.execute("select ws.submit_contribution(%s, %s, %s, %s) as receipt",
                           (row["id"], tokens["lab"], tokens["donor"], tokens["case"])).fetchone()["receipt"]
    return {"state": "submitted", "receipt": str(receipt), "terms_version": config.TERMS_VERSION,
            "status": "quarantined",
            "next": "The record is held in quarantine. It is used for nothing until it passes review."}


def withdraw(conn, settings, lab_id, user_id, receipt, data, request_id=""):
    why = data.get("reason")
    if why not in WITHDRAW_REASONS:
        raise Refused("Choose a withdrawal reason: " + ", ".join(WITHDRAW_REASONS) + ".")
    try:
        done = conn.execute("select ws.withdraw_contribution(%s::uuid, %s) as ok", (str(receipt), why)).fetchone()
    except Exception as error:
        if type(error).__name__ in ("InvalidTextRepresentation", "DataError"):
            raise NotFound() from None
        raise
    if not done["ok"]:
        raise NotFound()
    return {"withdrawn": True, "receipt": str(receipt),
            "effect": "Excluded from every later dataset snapshot and from model promotion."}


def record_authorization(conn, lab_id, user_id, data, request_id=""):
    """A lab owner records which document permits a reuse purpose. Only the operator can mark it verified."""
    from . import intake
    purpose, ref, days = data.get("purpose"), data.get("basis_ref"), data.get("valid_days")
    if purpose not in config.PURPOSES:
        raise Refused("Choose one reuse purpose.")
    if (not isinstance(ref, str) or not 4 <= len(ref.strip()) <= 120 or not ref.isprintable()
            or intake.scan_value(ref)):
        raise Refused("Give the reference of your approval or agreement document (4 to 120 characters, no "
                      "identifying details).")
    if type(days) is not int or not 1 <= days <= 366 * 3:
        raise Refused("Say for how many days the authorisation is valid (1 to 1098).")
    row = conn.execute(
        "insert into core.lab_authorizations (lab_id, purpose, basis_ref, recorded_by, valid_until) values "
        "(%s, %s, %s, %s, now() + make_interval(days => %s)) returning id, valid_until",
        (lab_id, purpose, ref.strip(), user_id, days)).fetchone()
    conn.execute("insert into core.audit (lab_id, actor, action, object_type, object_ref, detail, request_id) "
                 "values (%s, %s, 'authorization.record', 'authorization', %s, %s, %s)",
                 (lab_id, user_id, str(row["id"]), json.dumps({"purpose": purpose}), request_id))
    return {"id": str(row["id"]), "purpose": purpose, "valid_until": row["valid_until"], "verified": False,
            "next": "The operator must verify this document before it permits any contribution."}
