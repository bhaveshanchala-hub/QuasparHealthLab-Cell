"""Hosted case storage: the tested engine working on a private copy of one case.

A case is a small set of files, exactly as the local application writes them. Here each file is a row owned
by one lab. For a request the rows are copied into a private scratch directory, the unchanged engine runs on
that copy, and any files it wrote go back in the same transaction that read them. A failed step writes
nothing. Frozen records and archived versions are write-once, in this code and again in the database.
"""
import contextlib
import hashlib
import json
import os
import re
import shutil
import tempfile
from datetime import datetime, timezone
from pathlib import Path

from . import VERSION, intake, outcomes
from .engine import ENGINE_KEY, CaseError, qhl_studio, studio_drafts, studio_research, vc

IMMUTABLE = re.compile(r"(?:recorded-ranking-lock\.json|shortlist-lock\.json|inputs/versions/.+"
                       r"|hosted/freeze\.json|hosted/versions/.+)")
ENDPOINTS = {
    "baseline_recognition": "T-cell recognition of the target measured before vaccination",
    "post_vaccination_readout": "T-cell response to the target measured after vaccination",
    "paired_newly_detected": "Response newly detected after vaccination in a paired before-and-after assay",
}
MODEL_INPUTS = ("net_affinity", "net_affinity_rank", "tumor_abundance", "binding_stability", "frac_hydrophobic",
                "agretopicity", "foreignness")
DRAFTS = "studio-drafts.json"            # the engine's own file of saved drafts for a case
TIE_POLICY = "Stronger supplied binding first; ties keep the order of the uploaded table."


class NotFound(Exception):
    pass


class Conflict(Exception):
    pass


class Refused(Exception):
    """A request the workspace declines, with a message safe to show the person who made it."""


def _now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _sha(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def scratch_root(settings):
    base = settings.scratch_dir or ("/dev/shm" if os.path.isdir("/dev/shm") and os.access("/dev/shm", os.W_OK)
                                    else tempfile.gettempdir())
    path = Path(base) / "helios-scratch"
    path.mkdir(parents=True, exist_ok=True, mode=0o700)
    return path


@contextlib.contextmanager
def working_copy(settings, case_id=None, files=None):
    """A private directory holding one case, removed afterwards whatever happens."""
    root = Path(tempfile.mkdtemp(dir=scratch_root(settings)))
    try:
        store = vc.VaccineCaseStore(root)
        case = None
        if case_id is not None:
            base = store._case_dir(case_id)
            for path, body in files.items():
                target = base / path
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_text(body, encoding="utf-8")
            case = store.open(case_id)
        yield store, case
    finally:
        shutil.rmtree(root, ignore_errors=True)


def snapshot(case_dir):
    out = {}
    for path in sorted(Path(case_dir).rglob("*")):
        if path.is_file() and not path.name.startswith("."):
            out[path.relative_to(case_dir).as_posix()] = path.read_text(encoding="utf-8")
    return out


def _listing(meta):
    return {k: meta.get(k) for k in ("case_id", "patient", "title", "tumour_type", "origin", "created")} | {
        "synthetic": bool(meta.get("synthetic"))}


def _row(conn, lab_id, case_id, lock=False, brief=False):
    """The case's own row. The stored description is large for a large case, so it is never read whole here:
    ``brief`` adds the two things a draft save checks against (the basis and the target identifiers), and
    only when the description was stored for this exact version by this exact engine."""
    row = conn.execute(
        "select case_id, uid, version, synthetic, frozen, cache_key"
        + (", case when cache_key = %s || ':' || version then cache->>'basis' end as basis"
           ", case when cache_key = %s || ':' || version then jsonb_path_query_array(cache, '$.rows[*].id') end as ids"
           if brief else "")
        + " from ws.cases where lab_id = %s and case_id = %s" + (" for update" if lock else ""),
        ((ENGINE_KEY, ENGINE_KEY) if brief else ()) + (lab_id, case_id)).fetchone()
    if row is None:
        raise NotFound()
    return row


def _files(conn, lab_id, case_id):
    return {r["path"]: r["body"] for r in conn.execute(
        "select path, body from ws.case_files where lab_id = %s and case_id = %s", (lab_id, case_id))}


def _audit(conn, lab_id, user_id, action, ref, detail=None, request_id=""):
    conn.execute("insert into core.audit (lab_id, actor, action, object_type, object_ref, detail, request_id) "
                 "values (%s, %s, %s, 'case', %s, %s, %s)",
                 (lab_id, user_id, action, str(ref), json.dumps(detail or {}), request_id))


def _store_changes(conn, lab_id, case_id, before, after, version, meta, carry=False):
    changed = {p: b for p, b in after.items() if before.get(p) != b}
    removed = set(before) - set(after)
    for path in list(changed) + list(removed):
        if path in before and IMMUTABLE.fullmatch(path):
            raise Conflict("A frozen record cannot be changed.")
    if not changed and not removed:
        return version
    version += 1
    for path, body in changed.items():
        conn.execute(
            "insert into ws.case_files (lab_id, case_id, path, body, sha256, immutable, version) "
            "values (%s, %s, %s, %s, %s, %s, %s) on conflict (lab_id, case_id, path) do update "
            "set body = excluded.body, sha256 = excluded.sha256, version = excluded.version",
            (lab_id, case_id, path, body, _sha(body), bool(IMMUTABLE.fullmatch(path)), version))
    for path in removed:
        conn.execute("delete from ws.case_files where lab_id = %s and case_id = %s and path = %s",
                     (lab_id, case_id, path))
    size = sum(len(b.encode("utf-8")) for b in after.values())
    held, cache, cache_key, extra = f"{ENGINE_KEY}:{version - 1}", "null", "null", ()
    if carry and set(changed) == {DRAFTS} and not removed:
        # Only the list of saved drafts changed, and the description of a case does not depend on it (compared
        # with a fresh description in hosted/tests). Carry a description stored for the previous version by
        # this engine to the new version inside the database, so the next save or reopen stays quick.
        cache = ("case when cache_key = %s then jsonb_set(jsonb_set(cache, '{drafts}', %s::jsonb), '{hosted}', "
                 "%s::jsonb) end")
        cache_key = "case when cache_key = %s then %s end"
        extra = (held, after[DRAFTS], json.dumps(hosted_block(after, {"version": version}, None)),
                 held, f"{ENGINE_KEY}:{version}")
    conn.execute("update ws.cases set version = %s, updated_at = now(), bytes = %s, frozen = %s, listing = %s, "
                 f"cache = {cache}, cache_key = {cache_key} where lab_id = %s and case_id = %s",
                 (version, size, "recorded-ranking-lock.json" in after, json.dumps(_listing(meta))) + extra
                 + (lab_id, case_id))
    return version


def _mutate(conn, settings, lab_id, case_id, fn, expect_version=None, with_row=False):
    """Run ``fn(case)`` on a locked working copy and persist what it wrote, or nothing at all."""
    row = _row(conn, lab_id, case_id, lock=True, brief=with_row)
    if expect_version is not None and expect_version != row["version"]:
        raise Conflict("This case changed elsewhere. Reopen the case to review the latest version.")
    before = _files(conn, lab_id, case_id)
    with working_copy(settings, case_id, before) as (_, case):
        result = fn(case, row) if with_row else fn(case)
        after = snapshot(case.dir)
        meta = json.loads(after["meta.json"])
    version = _store_changes(conn, lab_id, case_id, before, after, row["version"], meta, carry=with_row)
    return result, version, row


def _quota(conn, lab_id, incoming):
    lab = conn.execute("select max_cases, max_bytes, data_class from core.labs where id = %s", (lab_id,)).fetchone()
    if lab is None:
        raise NotFound()
    used = conn.execute("select count(*) as n, coalesce(sum(bytes), 0) as b from ws.cases where lab_id = %s",
                        (lab_id,)).fetchone()
    if used["n"] >= lab["max_cases"] or used["b"] + incoming > lab["max_bytes"]:
        raise Refused("This workspace has reached its storage limit. Delete cases you no longer need.")
    return lab


def _insert_new(conn, lab_id, user_id, case, synthetic):
    files = snapshot(case.dir)
    size = sum(len(b.encode("utf-8")) for b in files.values())
    done = conn.execute(
        "insert into ws.cases (lab_id, case_id, synthetic, listing, bytes, created_by) "
        "values (%s, %s, %s, %s, %s, %s) on conflict do nothing returning uid",
        (lab_id, case.case_id, synthetic, json.dumps(_listing(case.meta)), size, user_id)).fetchone()
    if done is None:
        raise Conflict("A case with this code already exists. Reopen it from your case list.")
    for path, body in files.items():
        conn.execute("insert into ws.case_files (lab_id, case_id, path, body, sha256, immutable, version) "
                     "values (%s, %s, %s, %s, %s, %s, 1)",
                     (lab_id, case.case_id, path, body, _sha(body), bool(IMMUTABLE.fullmatch(path))))
    return done["uid"]


# ------------------------------------------------------------------ what the hosted page can do
def list_cases(conn, lab_id):
    return [r["listing"] for r in conn.execute(
        "select listing from ws.cases where lab_id = %s order by created_at desc", (lab_id,))]


def hosted_block(files, row, role):
    """What the page needs to know beyond the engine's own view."""
    freeze = json.loads(files["hosted/freeze.json"]) if "hosted/freeze.json" in files else None
    attached = {}
    for path, body in files.items():
        m = re.fullmatch(r"hosted/outcomes-([a-z_]+)\.json", path)
        if m:
            table = json.loads(body)
            attached[m.group(1)] = {"version": table["version"], "rows": len(table["records"]),
                                    "attached_at": table["stored_at"], "scored": table["scored"],
                                    "counts": table["counts"]}
    return {"version": row["version"], "role": role, "frozen": bool(freeze),
            "freeze": freeze and {k: freeze[k] for k in ("frozen_at", "draft_revision", "order", "endpoint_dataset",
                                                         "endpoint", "method", "engine_lock_sha256")},
            "outcomes": attached, "endpoints": ENDPOINTS, "engine": ENGINE_KEY}


def import_case(conn, settings, lab_id, user_id, payload, request_id="", role=None):
    """Import one case and return its description as JSON text, ready to send."""
    lab = _quota(conn, lab_id, 0)
    clean, n = intake.check(payload, settings, synthetic_only=lab["data_class"] != "real_authorized")
    with working_copy(settings) as (store, _):
        data = studio_drafts.present(qhl_studio.ingest(store, clean))
        meta = data["view"]["meta"]
        if lab["data_class"] != "real_authorized" and not meta.get("synthetic"):
            raise Refused("This workspace accepts synthetic data only.")
        case = store.open(meta["case_id"])
        _quota(conn, lab_id, sum(len(b) for b in snapshot(case.dir).values()))
        uid = _insert_new(conn, lab_id, user_id, case, bool(meta.get("synthetic")))
        files = snapshot(case.dir)
    _audit(conn, lab_id, user_id, "case.import", uid, {"targets": n, "synthetic": bool(meta.get("synthetic"))},
           request_id)
    row = _row(conn, lab_id, meta["case_id"])
    if "hosted" in data:
        raise RuntimeError("the engine description already carries a hosted block")
    hosted = hosted_block(files, row, None)
    # What the engine returned for the import is its description of the new case: store it, so the first save
    # and the first reopen do not describe the case again (compared with a fresh description in hosted/tests).
    # It is written out once; the same text is stored and sent, each with its own hosted block.
    text = json.dumps(data, default=str)
    conn.execute("update ws.cases set cache = jsonb_set(%s::jsonb, '{hosted}', %s::jsonb), cache_key = %s "
                 "where lab_id = %s and case_id = %s and version = %s",
                 (text, json.dumps(hosted), f"{ENGINE_KEY}:{row['version']}", lab_id, meta["case_id"], row["version"]))
    return text[:-1] + ', "hosted": ' + json.dumps(dict(hosted, role=role)) + "}"


def open_sample(conn, settings, lab_id, user_id, request_id=""):
    """The built-in synthetic sample, created once per lab."""
    case_id = "SYNTHETIC-demo-CASE01"
    if conn.execute("select 1 from ws.cases where lab_id = %s and case_id = %s", (lab_id, case_id)).fetchone():
        return case_id
    _quota(conn, lab_id, 0)
    with working_copy(settings) as (store, _):
        case = store.open_synthetic_demo()
        try:
            uid = _insert_new(conn, lab_id, user_id, case, True)
        except Conflict:
            return case_id
    _audit(conn, lab_id, user_id, "case.sample", uid, {}, request_id)
    return case_id


def load_stored(conn, lab_id, case_id, role, extend):
    """The stored description of the case as JSON text, or None when there is none for this version and this
    engine (the caller then describes the case with load()). The description stays inside the database: only
    its small hosted block is read here, completed by ``extend`` for this viewer and put back in place."""
    row = conn.execute("select version, cache->'hosted' as hosted from ws.cases where lab_id = %s and case_id = %s "
                       "and cache_key = %s || ':' || version", (lab_id, case_id, ENGINE_KEY)).fetchone()
    if row is None or row["hosted"] is None:
        return None
    hosted = dict(row["hosted"], role=role)
    extend(hosted)
    body = conn.execute("select jsonb_set(cache, '{hosted}', %s::jsonb)::text as body from ws.cases where lab_id = %s "
                        "and case_id = %s and version = %s and cache_key = %s",
                        (json.dumps(hosted), lab_id, case_id, row["version"], f"{ENGINE_KEY}:{row['version']}")).fetchone()
    return body["body"] if body else None


def load(conn, settings, lab_id, case_id, role=None):
    """Describe the case with the engine and store the description for this version."""
    row = _row(conn, lab_id, case_id)
    files = _files(conn, lab_id, case_id)
    with working_copy(settings, case_id, files) as (_, case):
        data = json.loads(json.dumps(studio_drafts.load(case), default=str))
    data["hosted"] = hosted_block(files, row, None)
    if role in ("owner", "reviewer", "member"):
        conn.execute("update ws.cases set cache = %s, cache_key = %s where lab_id = %s and case_id = %s "
                     "and version = %s", (json.dumps(data), f"{ENGINE_KEY}:{row['version']}", lab_id, case_id,
                                          row["version"]))
    data["hosted"]["role"] = role
    return data


def _current(row):
    """What a draft save is checked against, from the description stored for this exact version of the case
    by this exact engine, or None. The row is locked by the caller, so the version cannot move meanwhile."""
    if row["basis"] is None or row["ids"] is None:
        return None
    return {"basis": row["basis"], "rows": [{"id": i} for i in row["ids"]]}


def save_draft(conn, settings, lab_id, user_id, case_id, payload, request_id=""):
    # Saving checks the request against the case as described now. Importing or opening the case stored that
    # description for this version; reuse it instead of describing the case again. Same checks, same result.
    entry, version, row = _mutate(conn, settings, lab_id, case_id,
                                  lambda case, row: studio_drafts.save(case, payload, current=_current(row)),
                                  with_row=True)
    _audit(conn, lab_id, user_id, "draft.save", row["uid"], {"revision": entry["revision"], "targets": len(entry["ids"])},
           request_id)
    return dict(entry, case_version=version)


def ask(conn, settings, lab_id, case_id, payload):
    if not isinstance(payload, dict):
        raise ValueError("Expected a Studio question.")
    row = _row(conn, lab_id, case_id)          # the case must exist and be visible for every kind of question
    view, ids = {}, None
    if payload.get("kind") == "gaps":
        files = _files(conn, lab_id, case_id)
        with working_copy(settings, case_id, files) as (_, case):
            view = case.view()
        ids = payload.get("ids", [])
        if not isinstance(ids, list):
            raise ValueError("Expected a list of target IDs.")
        known = {r["candidate_id"] for r in view["matrix"]["candidates"]}
        if (len(ids) > len(known) or any(not isinstance(i, str) or i not in known for i in ids)
                or len(set(ids)) != len(ids)):
            raise ValueError("Choose each target at most once from this case.")
    del row
    return studio_research.ask(view, payload.get("kind"), question=payload.get("question"), ids=ids)


def freeze(conn, settings, lab_id, user_id, case_id, payload, served_model=None, request_id=""):
    """Freeze one saved draft as the order to be scored later. Write-once."""
    if not isinstance(payload, dict):
        raise Refused("Expected a freeze request.")
    dataset = payload.get("endpoint_dataset")
    if dataset not in ENDPOINTS:
        raise Refused("Choose which measured endpoint this order will be compared with.")
    revision = payload.get("draft_revision")
    if type(revision) is not int or type(payload.get("expect_version")) is not int:
        raise Refused("Save the draft first, then freeze that saved version.")

    def run(case):
        if case.ranking_frozen():
            raise CaseError("This case already has a frozen order. A freeze happens once.")
        data = studio_drafts.load(case)
        drafts = data["drafts"]
        if not 1 <= revision <= len(drafts) or revision != len(drafts):
            raise CaseError("Freeze the latest saved version. Reopen the case to see it.")
        draft = drafts[revision - 1]
        if draft["basis"] != data["basis"]:
            raise CaseError("The evidence changed after this version was saved. Save the draft again.")
        if not draft["ids"]:
            raise CaseError("An empty draft cannot be frozen.")
        case.record_ranking(draft["ids"], note=None)
        lock = case.freeze_ranking(endpoint=ENDPOINTS[dataset])["lock"]
        order = data["ordering"]
        rows = {r["id"]: r for r in data["rows"]}
        features, _ = vc.candidate_feature_rows(case.candidates_with_pretreatment(), case.meta.get("patient"))
        scale = order.get("scale")

        def reason(r):
            value = r.get("binding_rank") if scale == vc.BINDING_SCALE_RANK else r.get("binding_nm")
            if scale is None or value is None:
                return "no supplied binding value on the case scale"
            side = "at or below" if r["eligible"] else "above"
            return f"{value:g} {scale}, {side} the {order['binder_threshold']:g} {scale} confident-binder threshold"
        record = {
            "format": "helios-hosted-freeze/1", "frozen_at": lock["frozen_at"], "frozen_by": str(user_id),
            "draft_revision": revision, "draft_name": draft["name"], "order": draft["ids"],
            "endpoint_dataset": dataset, "endpoint": ENDPOINTS[dataset],
            "method": {"id": order["method"], "label": order["method_label"], "binding_scale": scale,
                       "binder_threshold": order.get("binder_threshold"), "budget": order["budget"],
                       "tie_policy": TIE_POLICY, "engine": ENGINE_KEY, "service_version": VERSION,
                       "order_edited_by_researcher": draft["ids"] != order["starting_set"]},
            "starting_set": order["starting_set"], "abstained": order["abstained"],
            "abstain_reason": order.get("abstain_reason"),
            "eligible_set": [r["id"] for r in data["rows"] if r["eligible"]],
            "eligibility": {cid: {"eligible": bool(r["eligible"]), "reason": reason(r)} for cid, r in rows.items()},
            "prediction_time_inputs": {cid: {k: r.get(k) for k in ("binding_nm", "binding_rank", "expression",
                                                                    "expression_units", "allele")}
                                       for cid, r in rows.items()},
            # The numeric pretreatment inputs exactly as the engine reads them, fixed at the moment of the
            # freeze. Nothing measured after this point can change them.
            "model_inputs": {str(f["candidate"]): {k: f.get(k) for k in MODEL_INPUTS} for f in features},
            "provenance": {"tables": data["files"], "registry": lock.get("candidate_registry_fingerprint"),
                           "basis": data["basis"]},
            "study_mode": lock["study_mode"], "blinding_verifiable": lock["blinding_verifiable"],
            "outcome_exposed_before_freeze": lock["outcome_exposed_before_freeze"],
            "model": {"learned_model_contributed": False, "served_model": served_model,
                      "comparison": order.get("model_comparison")},
            "engine_lock_sha256": lock["ranking_sha256"],
        }
        path = case.dir / "hosted" / "freeze.json"
        path.parent.mkdir(exist_ok=True)
        path.write_text(json.dumps(record, indent=1), encoding="utf-8")
        return record

    record, version, row = _mutate(conn, settings, lab_id, case_id, run, payload["expect_version"])
    _audit(conn, lab_id, user_id, "case.freeze", row["uid"],
           {"draft_revision": revision, "endpoint_dataset": dataset, "targets": len(record["order"])}, request_id)
    return {"frozen": True, "case_version": version, "freeze": record}


def attach_outcomes(conn, settings, lab_id, user_id, case_id, payload, request_id=""):
    """Attach one measured-outcome table to a frozen case. All rows are accepted or none are."""
    if not isinstance(payload, dict) or not isinstance(payload.get("file"), dict):
        raise Refused("Attach one measured-outcome table.")
    reason = payload.get("reason")
    if reason is not None and (not isinstance(reason, str) or len(reason) > 300 or not reason.isprintable()
                               or intake.scan_value(reason)):
        raise Refused("Give a short correction reason without identifying details (at most 300 characters).")

    def run(case):
        if not (case.dir / "hosted" / "freeze.json").exists():
            raise CaseError("Freeze an order before attaching measured outcomes.")
        frozen = json.loads((case.dir / "hosted" / "freeze.json").read_text(encoding="utf-8"))
        registry = [str(c) for c in case._known_candidate_ids()]
        table = outcomes.parse(payload["file"], settings, case.meta, registry)
        dataset = table["endpoint_dataset"]
        path = case.dir / "hosted" / f"outcomes-{dataset}.json"
        previous = json.loads(path.read_text(encoding="utf-8")) if path.exists() else None
        digest = _sha(json.dumps([table[k] for k in outcomes.CONTENT_KEYS], sort_keys=True))
        if previous and previous["content_sha256"] == digest:
            return {"unchanged": True, "endpoint_dataset": dataset, "version": previous["version"],
                    "scored": previous["scored"], "counts": previous["counts"]}
        if previous and not (reason and reason.strip()):
            raise CaseError("This table differs from the one already attached, so it is a correction and needs "
                            "a reason. The attached table is unchanged.")
        version = previous["version"] + 1 if previous else 1
        history = list(previous["history"]) if previous else []
        if previous:
            archive = case.dir / "hosted" / "versions" / f"outcomes-{dataset}.v{previous['version']}.json"
            archive.parent.mkdir(exist_ok=True)
            archive.write_text(json.dumps(previous, indent=1), encoding="utf-8")
        history.append({"version": version, "at": _now(), "by": str(user_id), "content_sha256": digest,
                        "reason": reason.strip() if previous else None})
        scored = dataset == frozen["endpoint_dataset"]
        if scored:
            # Only the table for the frozen endpoint feeds the engine's comparison, through the engine's own
            # atomic, versioned import. Every other state stays unknown there; nothing is guessed.
            case.import_outcomes({"records": outcomes.engine_records(table)}, reason=reason if previous else None)
        table.update({"format": "helios-hosted-outcomes/1", "version": version, "content_sha256": digest,
                      "stored_at": _now(), "history": history, "scored": scored,
                      "frozen_endpoint_dataset": frozen["endpoint_dataset"]})
        path.write_text(json.dumps(table, indent=1), encoding="utf-8")
        return {"unchanged": False, "endpoint_dataset": dataset, "version": version, "scored": scored,
                "counts": table["counts"]}

    result, version, row = _mutate(conn, settings, lab_id, case_id, run, payload.get("expect_version"))
    if not result["unchanged"]:
        _audit(conn, lab_id, user_id, "outcomes.attach", row["uid"],
               {"endpoint_dataset": result["endpoint_dataset"], "version": result["version"],
                "scored": result["scored"]}, request_id)
    return dict(result, case_version=version)


def export_record(conn, settings, lab_id, user_id, case_id, request_id=""):
    """Everything this lab holds for the case, as one file the researcher keeps."""
    row = _row(conn, lab_id, case_id)
    files = _files(conn, lab_id, case_id)
    with working_copy(settings, case_id, files) as (_, case):
        record = json.loads(json.dumps(case.export_record(), default=str))
    drafts = json.loads(files[DRAFTS]) if DRAFTS in files else []
    hosted = {p[len("hosted/"):]: json.loads(b) for p, b in files.items() if p.startswith("hosted/")}
    record.update({"hosted_export": {"format": "helios-hosted-case-export/1", "exported_at": _now(),
                                     "case_version": row["version"], "engine": ENGINE_KEY,
                                     "location": "hosted workspace"},
                   "drafts": drafts, "hosted_records": hosted})
    _audit(conn, lab_id, user_id, "case.export", row["uid"], {"version": row["version"]}, request_id)
    return record


def delete(conn, lab_id, case_id):
    """Delete a case and everything the workspace holds for it. A record already contributed from it lives in
    the separate restricted store and is not removed by this: the lab withdraws it there, and is told so."""
    sent = conn.execute("select count(*) as n from ws.contribution_requests r join ws.cases c on c.lab_id = r.lab_id "
                        "and c.uid = r.case_uid where c.lab_id = %s and c.case_id = %s and r.state = 'submitted'",
                        (lab_id, case_id)).fetchone()["n"]
    done = conn.execute("select ws.delete_case(%s) as ok", (case_id,)).fetchone()
    if not done["ok"]:
        raise NotFound()
    out = {"deleted": True, "contributed_records": sent}
    if sent:
        out["note"] = ("This case is deleted from your workspace. Records contributed from it earlier are held "
                       "separately and stay until an owner or reviewer withdraws them under Workspace, Receipts.")
    return out
