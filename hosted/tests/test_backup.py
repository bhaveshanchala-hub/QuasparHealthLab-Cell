"""Backup, restore and the replay of deletions, against real PostgreSQL with the real pg_dump and pg_restore.

Run:  python hosted/tests/test_backup.py

What is proved here:
  * a backup is unreadable without its key, and a changed or truncated file is refused whole;
  * a restore goes only into an empty database and never without the deletion ledger;
  * a case deleted, a workspace closed and a contribution withdrawn AFTER the backup was taken are gone or
    withdrawn again in the restored database before it serves anyone;
  * what was not deleted comes back byte for byte, with the same role separation, and the application runs
    on it; nobody stays signed in across a restore;
  * expired backups are removed and the newest is always kept.
"""
import base64
import contextlib
import io
import json
import os
import secrets
import sys
import tempfile
import types
import unittest
from datetime import datetime, timedelta, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import psycopg                                                     # noqa: E402
from psycopg import sql                                            # noqa: E402
from psycopg.rows import dict_row                                  # noqa: E402

from hosted import backup, cli, config, db, migrate, worker        # noqa: E402
from hosted.app import create_app                                  # noqa: E402
from hosted.tests.support import Browser, Stack, _swap, outcomes_csv   # noqa: E402
from hosted.tests.test_pipeline import DATASET, PURPOSES, planted_case   # noqa: E402


class Backup(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.environ["HELIOS_BACKUP_KEY"] = base64.b64encode(os.urandom(32)).decode()
        cls.stack = Stack(HELIOS_GATE_CONTRIBUTIONS="synthetic")
        cls.dir = Path(tempfile.mkdtemp(prefix="helios-backup-test-"))
        s = cls.stack
        cls.ada, cls.ben, cls.chen = s.browser("ada"), s.browser("ben"), s.browser("chen")
        cls.lab_one, cls.lab_two = cls.ada.make_lab("Lab one"), cls.chen.make_lab("Lab two")
        cls.ada.invite(cls.ben, "reviewer")
        cls.restored = []

    @classmethod
    def tearDownClass(cls):
        import shutil
        shutil.rmtree(cls.dir, ignore_errors=True)
        with psycopg.connect(cls.stack.superuser, autocommit=True) as conn:
            for name in cls.restored:
                conn.execute(sql.SQL("drop database if exists {} with (force)").format(sql.Identifier(name)))
        cls.stack.close()

    def case(self, browser, patient, seed, freeze=True):
        text, ids, truth = planted_case(patient, seed)
        data = browser.import_case(text).json()
        case_id = data["view"]["meta"]["case_id"]
        saved = browser.post(browser.case(case_id, "/studio-drafts"), {
            "basis": data["basis"], "ids": data["ordering"]["starting_set"], "revision": 0, "name": "Draft",
            "note": "kept across the restore"}).json()
        if freeze:
            browser.post(browser.case(case_id, "/freeze"), {"draft_revision": 1, "expect_version": saved["case_version"],
                                                            "endpoint_dataset": DATASET})
            r = browser.post(browser.case(case_id, "/outcomes"), {"file": {"name": "o.csv", "text": outcomes_csv(
                ids, truth, patient=patient)}})
            self.assertEqual(r.status_code, 200, r.text)
        return case_id

    def empty_database(self):
        name = "helios_r_" + secrets.token_hex(5)
        with psycopg.connect(self.stack.superuser, autocommit=True) as conn:
            conn.execute(sql.SQL("create database {}").format(sql.Identifier(name)))
        with psycopg.connect(_swap(self.stack.superuser, database=name), row_factory=dict_row) as conn:
            migrate.bootstrap(conn, name, self.stack.passwords)
        self.restored.append(name)
        return name, {role: _swap(self.stack.superuser, role, self.stack.passwords[role], name)
                      for role in self.stack.passwords}

    def schemas(self, url):
        with db.connect(url) as conn:
            return conn.execute("select count(*) as n from information_schema.schemata where schema_name in "
                                "('core', 'ws', 'restricted')").fetchone()["n"]

    def test_backup_restore_and_deletion_replay(self):
        settings = self.stack.settings
        keep = self.case(self.ada, "SYNTH-KEEP", 1)
        doomed = self.case(self.ada, "SYNTH-DOOMED", 2)
        self.case(self.chen, "SYNTH-LAB2", 3, freeze=False)
        for purpose in PURPOSES:                                   # one contribution, accepted
            made = self.ada.post(self.ada.lab_path("/authorizations"), {
                "purpose": purpose, "basis_ref": "Synthetic agreement SR-01", "valid_days": 90}).json()
            with contextlib.redirect_stdout(io.StringIO()):
                cli.main(["verify-authorization", made["id"], "--by", "Op", "--reason", "checked"], settings=settings)
        preview = self.ada.post(self.ada.case(keep, "/contribution/preview")).json()
        request = self.ada.post(self.ada.case(keep, "/contribution"), {
            "purposes": PURPOSES, "terms_version": preview["terms_version"], "reviewed_preview": True,
            "payload_sha256": preview["payload_sha256"]}).json()["request"]
        receipt = self.ben.post(self.ben.lab_path(f"/contributions/{request}/review"),
                                {"decision": "approve", "confirm": True}).json()["receipt"]
        with worker.connect(settings) as conn:
            worker.once(settings, conn)
        exported = self.ada.get(self.ada.case(keep, "/record")).json()

        # ---- the backup
        made = backup.create(settings, self.dir)
        path = Path(made["path"])
        self.assertEqual(oct(path.stat().st_mode)[-3:], "600")
        raw = path.read_bytes()
        for marker in (b"SYNTH-KEEP", b"SYNTHETIC-T", b"kept across the restore", b"PGDMP", b"helios_app"):
            self.assertNotIn(marker, raw)                          # nothing readable without the key
        self.assertEqual(backup.verify(path)["schema_version"], db.LATEST)

        # ---- after the backup: a deletion, a closed workspace, a withdrawal
        self.assertEqual(self.ada.post(self.ada.case(doomed, "/delete")).status_code, 200)
        self.assertEqual(self.chen.post(self.chen.lab_path("/close"), {"confirm": "Lab two"}).status_code, 200)
        self.assertEqual(self.ada.post(self.ada.lab_path(f"/receipts/{receipt}/withdraw"),
                                       {"reason": "permission_withdrawn"}).status_code, 200)
        os.environ["HELIOS_LEDGER_DIR"] = str(self.dir / "ledger")
        try:
            with worker.connect(settings) as conn:                 # the worker writes the ledger on every pass
                summary = worker.once(settings, conn)
        finally:
            del os.environ["HELIOS_LEDGER_DIR"]
        self.assertEqual(summary["ledger"], {"tombstones": 2, "withdrawals": 1})
        ledger = self.dir / "ledger" / backup.LEDGER
        text = ledger.read_text()
        for marker in ("SYNTH", "Lab two", "ada@", "kept across"):
            self.assertNotIn(marker, text)                         # identifiers and times only

        # ---- refusals: each leaves the target database empty
        name, urls = self.empty_database()
        owner = urls["helios_owner"]
        attempt = lambda file, ledger_=ledger, url=owner: backup.restore(settings, file, ledger_, target_url=url)
        with self.assertRaisesRegex(backup.BackupError, "deletion ledger is required"):
            attempt(path, None)
        key = os.environ["HELIOS_BACKUP_KEY"]
        os.environ["HELIOS_BACKUP_KEY"] = base64.b64encode(os.urandom(32)).decode()
        try:
            with self.assertRaisesRegex(backup.BackupError, "failed authentication"):
                attempt(path)
        finally:
            os.environ["HELIOS_BACKUP_KEY"] = key
        changed = self.dir / "changed.backup"
        body = bytearray(raw)
        body[len(body) // 2] ^= 1
        changed.write_bytes(bytes(body))
        with self.assertRaisesRegex(backup.BackupError, "failed authentication"):
            attempt(changed)
        short = self.dir / "short.backup"
        short.write_bytes(raw[:len(raw) - 200])
        with self.assertRaisesRegex(backup.BackupError, "cut short|failed authentication"):
            attempt(short)
        self.assertEqual(self.schemas(owner), 0)
        with self.assertRaisesRegex(backup.BackupError, "not empty"):
            attempt(path, url=self.stack.urls["helios_owner"])     # never over a live database

        # ---- the restore
        models = self.dir / "restored-models"
        done = backup.restore(settings, path, ledger, target_url=owner, model_dir=str(models))
        self.assertEqual(done["replayed"], {"cases": 1, "labs": 1, "withdrawals": 1})
        self.assertEqual(done["schema_version"], db.LATEST)
        with db.connect(owner) as conn:
            self.assertTrue(all(state == "applied" for _, _, state in migrate.status(conn)))
            one = lambda q, a=(): conn.execute(q, a).fetchone()
            self.assertIsNone(one("select 1 from ws.cases where case_id = %s", (doomed,)))           # deleted again
            self.assertIsNone(one("select 1 from ws.case_files where case_id = %s", (doomed,)))
            self.assertIsNone(one("select 1 from core.labs where id = %s", (self.lab_two,)))        # closed again
            self.assertIsNone(one("select 1 from ws.cases where lab_id = %s", (self.lab_two,)))
            self.assertEqual(one("select state from restricted.contributions where receipt_id = %s",
                                 (receipt,))["state"], "withdrawn")                                  # withdrawn again
            self.assertEqual(one("select count(*) as n from core.tombstones")["n"], 2)
            self.assertEqual(one("select count(*) as n from core.sessions")["n"], 0)
            restored_files = conn.execute("select path, body from ws.case_files where case_id = %s order by path",
                                          (keep,)).fetchall()
        original_files = self.stack.all("select path, body from ws.case_files where case_id = %s order by path", (keep,))
        self.assertEqual(restored_files, original_files)                                           # byte for byte
        self.assertGreater(len(restored_files), 5)
        again = backup.restore                                                                      # idempotent replay
        with db.connect(owner) as conn:
            self.assertEqual(backup.replay(conn, json.loads(text)), {"cases": 0, "labs": 0, "withdrawals": 0})
        with self.assertRaisesRegex(backup.BackupError, "not empty"):
            again(settings, path, ledger, target_url=owner)
        # Role separation survives the restore.
        with psycopg.connect(urls["helios_app"], autocommit=True) as conn:
            for statement in ("select 1 from restricted.contributions", "select 1 from ws.cases"):
                if "restricted" in statement:
                    with self.assertRaises(Exception):
                        conn.execute(statement)
                else:
                    self.assertEqual(conn.execute(statement).fetchall(), [])                        # no tenant, no rows

        # ---- the application runs on the restored database
        env = dict(self.stack.env, HELIOS_DATABASE_URL=urls["helios_app"], HELIOS_WORKER_DATABASE_URL=urls["helios_worker"],
                   HELIOS_OWNER_DATABASE_URL=owner, HELIOS_OPERATOR_DATABASE_URL=urls["helios_operator"])
        restored_settings = config.load(env)
        app = create_app(restored_settings)
        try:
            ada = Browser(types.SimpleNamespace(app=app))
            self.assertEqual(ada.get("/api/me").status_code, 401)                                   # signed out
            ada.sign_in("ada")
            ada.lab = self.lab_one
            listed = ada.get(ada.lab_path("/vaccine-cases")).json()
            self.assertEqual([c["case_id"] for c in listed["cases"]], [keep])
            again_ = ada.get(ada.case(keep, "/record")).json()
            for record in (again_, exported):                      # the export itself is stamped with its time
                record["hosted_export"].pop("exported_at")
            self.assertEqual(again_, exported)
            self.assertEqual(again_["drafts"][0]["note"], "kept across the restore")
            self.assertEqual(ada.get(ada.case(doomed)).status_code, 404)
            chen = Browser(types.SimpleNamespace(app=app)).sign_in("chen")
            self.assertEqual(chen.get(f"/api/labs/{self.lab_two}").status_code, 404)
            with worker.connect(restored_settings) as conn:                                        # and the worker
                rows, excluded = __import__("hosted.modeling", fromlist=["x"]).eligible(conn, DATASET, True, "model_training")
            self.assertEqual((rows, excluded), ([], {"withdrawn": 1}))
        finally:
            app.state.helios.db.close()

        # ---- expiry
        old = self.dir / "helios-20200101T000000Z.backup"
        old.write_bytes(b"x")
        old.with_suffix(".json").write_text(json.dumps({"created": "2020-01-01T00:00:00+00:00"}))
        for junk in (changed, short):
            junk.unlink()
        self.assertEqual(backup.expire(settings, self.dir), {"removed": [old.name], "kept": 1})
        future = datetime.now(timezone.utc) + timedelta(days=settings.backup_days + 400)
        self.assertEqual(backup.expire(settings, self.dir, now=future), {"removed": [], "kept": 1})   # newest stays

    def test_the_key_is_required_and_never_defaulted(self):
        key = os.environ.pop("HELIOS_BACKUP_KEY")
        try:
            with self.assertRaisesRegex(backup.BackupError, "HELIOS_BACKUP_KEY"):
                backup.create(self.stack.settings, self.dir)
            os.environ["HELIOS_BACKUP_KEY"] = "short"
            with self.assertRaisesRegex(backup.BackupError, "HELIOS_BACKUP_KEY"):
                backup.create(self.stack.settings, self.dir)
        finally:
            os.environ["HELIOS_BACKUP_KEY"] = key


if __name__ == "__main__":
    unittest.main(verbosity=2)
