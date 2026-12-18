"""Editable target sets kept separate from each case's evidence and frozen rankings."""
import hashlib
import json
import threading
from datetime import datetime, timezone

import qhl_studio
from vaccine_case import CaseError, _atomic_write_json

_write_lock = threading.Lock()


def present(data):
    """Anchor revisions to the visible evidence. Never unblind the underlying case."""
    view = data["view"]
    basis = [data["rows"], view["matrix"]["candidates"], view["meta"]["case_id"]]
    data["basis"] = hashlib.sha256(json.dumps(basis, sort_keys=True, default=str).encode()).hexdigest()
    data["drafts"] = []
    return data


def load(case):
    data = present(qhl_studio.describe(case))
    path = case.dir / "studio-drafts.json"
    if path.exists():
        data["drafts"] = json.loads(path.read_text(encoding="utf-8"))
    return data


def save(case, payload, current=None):
    """Append one revision. ``current`` may carry what load() returned for exactly this state of the case, so
    a host that already holds it does not describe the case again; the saved revisions are always read from
    the case itself. Without it nothing changes: the case is described afresh."""
    if not isinstance(payload, dict):
        raise CaseError("Expected a draft.")
    with _write_lock:
        if current is None:
            data = load(case)
        else:
            path = case.dir / "studio-drafts.json"
            data = {"basis": current["basis"], "rows": current["rows"],
                    "drafts": json.loads(path.read_text(encoding="utf-8")) if path.exists() else []}
        revisions = data["drafts"]
        if (type(payload.get("revision")) is not int or payload.get("basis") != data["basis"]
                or payload.get("revision") != len(revisions)):
            raise CaseError("This case changed elsewhere. Reopen the case to review the latest version.")
        known = {r["id"] for r in data["rows"]}
        ids = payload.get("ids")
        if (not isinstance(ids, list) or any(not isinstance(i, str) or i not in known for i in ids)
                or len(ids) != len(set(ids))):
            raise CaseError("Choose each target at most once from this case.")
        name = payload.get("name", "")
        note = payload.get("note", "")
        if (not isinstance(name, str) or len(name) > 80 or not name.isprintable()
                or not isinstance(note, str) or len(note) > 1500):
            raise CaseError("Use a short draft name and at most 1,500 characters for notes.")
        entry = {"ids": ids, "name": name.strip() or "Vaccine draft", "note": note.strip(),
                 "basis": data["basis"], "revision": len(revisions)+1,
                 "saved": datetime.now(timezone.utc).isoformat(timespec="seconds")}
        revisions.append(entry)
        _atomic_write_json(case.dir / "studio-drafts.json", revisions)
        return entry
