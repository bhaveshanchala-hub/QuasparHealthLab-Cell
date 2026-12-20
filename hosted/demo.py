"""The public demonstration: one private, temporary sandbox per visitor, synthetic data only.

A sandbox is a directory named by a random identifier that only that visitor's signed cookie carries. It is
never written to the database, holds no account, and is removed after a period without use. The demonstration
has no route into any lab's storage.
"""
import os
import re
import secrets
import shutil
import tempfile
import threading
import time
from pathlib import Path

from . import intake, security
from .engine import CaseError, qhl_studio, sample_map, studio_drafts, studio_research, vc

SANDBOX = re.compile(r"[A-Za-z0-9_-]{32,64}")
MAX_CASES = 4


class Sandboxes:
    def __init__(self, settings):
        self.settings = settings
        base = settings.demo_dir or ("/dev/shm" if os.path.isdir("/dev/shm") and os.access("/dev/shm", os.W_OK)
                                     else tempfile.gettempdir())
        self.root = Path(base) / "helios-demo"
        self.root.mkdir(parents=True, exist_ok=True, mode=0o700)
        self._swept = 0.0
        self._lock = threading.Lock()

    # ---- identity
    def issue(self):
        sid = secrets.token_urlsafe(32)
        return sid, sid + "." + security.sign(self.settings.secret_key, "demo:" + sid)

    def resolve(self, cookie):
        sid, _, mac = str(cookie or "").partition(".")
        if SANDBOX.fullmatch(sid) and security.same(mac, security.sign(self.settings.secret_key, "demo:" + sid)):
            return sid
        return None

    # ---- storage
    def store(self, sid, create=False):
        path = self.root / sid
        if not path.is_dir():
            if not create:
                return None
            self.sweep()
            path.mkdir(mode=0o700, exist_ok=True)
        os.utime(path, None)
        return vc.VaccineCaseStore(path)

    def discard(self, sid):
        shutil.rmtree(self.root / sid, ignore_errors=True)

    def sweep(self, force=False):
        """Remove sandboxes idle past the limit, and the oldest ones beyond the cap."""
        now = time.time()
        with self._lock:
            if not force and now - self._swept < 30:
                return 0
            self._swept = now
        entries = []
        for entry in os.scandir(self.root):
            if entry.is_dir(follow_symlinks=False) and SANDBOX.fullmatch(entry.name):
                entries.append((entry.stat().st_mtime, entry.path))
        entries.sort()
        cutoff = now - self.settings.demo_ttl_minutes * 60
        over = max(0, len(entries) - self.settings.demo_max_sandboxes + 1)
        removed = 0
        for index, (seen, path) in enumerate(entries):
            if seen < cutoff or index < over:
                shutil.rmtree(path, ignore_errors=True)
                removed += 1
        return removed

    # ---- the six Studio operations, on this visitor's sandbox only
    def list(self, sid):
        store = self.store(sid) if sid else None
        return store.list() if store else []

    def open_sample(self, sid):
        return self.store(sid, create=True).open_synthetic_demo().view()

    def import_case(self, sid, payload):
        store = self.store(sid, create=True)
        if len(store.list()) >= MAX_CASES:
            raise CaseError("The demonstration keeps a few cases at a time. Reset the demonstration to start over.")
        clean, _ = intake.check(payload, self.settings, synthetic_only=True)
        return studio_drafts.present(qhl_studio.ingest(store, clean))

    def _case(self, sid, case_id):
        store = self.store(sid) if sid else None
        if store is None:
            raise CaseError("This demonstration session has ended. Start again from the sample case.")
        return store.open(case_id)

    def load(self, sid, case_id):
        return studio_drafts.load(self._case(sid, case_id))

    def save_draft(self, sid, case_id, payload):
        return studio_drafts.save(self._case(sid, case_id), payload)

    def ask(self, sid, case_id, payload):
        if not isinstance(payload, dict):
            raise ValueError("Expected a Studio question.")
        case = self._case(sid, case_id)
        view, ids = {}, None
        if payload.get("kind") == "gaps":
            view = case.view()
            ids = payload.get("ids", [])
            if not isinstance(ids, list):
                raise ValueError("Expected a list of target IDs.")
            known = {r["candidate_id"] for r in view["matrix"]["candidates"]}
            if (len(ids) > len(known) or any(not isinstance(i, str) or i not in known for i in ids)
                    or len(set(ids)) != len(ids)):
                raise ValueError("Choose each target at most once from this case.")
        return studio_research.ask(view, payload.get("kind"), question=payload.get("question"), ids=ids)

    # ---- the Sample Map of the tour: the built-in fictional example and its built-in revision, nothing else
    TOUR_ONLY = ("The sample tour shows the built-in fictional example only. To compare your own records, open "
                 "your data in the workspace; it is read in your browser and is not sent to this server.")

    def sample_map(self, sid, method, parts, payload=None):
        """One visitor's Sample Map. It accepts no file and links no case: the example and the revised example
        are built in, so nothing a visitor types can reach the comparison except a selection of targets."""
        if method != "GET" and (parts in (["import"], ["link"]) or parts[1:] == ["revise"]):
            raise sample_map.MapError(self.TOUR_ONLY)
        if method != "GET" and parts[1:] in (["drafts"], ["export"], ["changes"]) and not isinstance(payload, dict):
            raise sample_map.MapError("Expected a comparison.")
        root = self.root / sid
        if not root.is_dir():
            if method == "GET" and parts:
                raise sample_map.MapError("This demonstration session has ended. Start again from the example.")
            self.store(sid, create=True)
        os.utime(root, None)
        maps = sample_map.SampleMapStore(root / "sample-maps", data=sample_map.SYNTHETIC)
        if method == "GET" and parts == ["crosswalk-template"]:
            raise sample_map.MapError(self.TOUR_ONLY)
        answer = sample_map.route(maps, None, method, parts, payload)
        if method == "GET" and not parts:
            answer["linkable_cases"] = []
        return answer
