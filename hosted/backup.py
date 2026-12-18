"""Encrypted backups, tested restore, expiry, and the replay of deletions made after a backup was taken.

    python -m hosted.backup create  --dir DIR           dump the database and the model artifacts, encrypted
    python -m hosted.backup verify  --file FILE         decrypt in memory-bounded chunks and check every digest
    python -m hosted.backup restore --file FILE --ledger LEDGER
                                                        into the EMPTY database named by HELIOS_RESTORE_DATABASE_URL
    python -m hosted.backup ledger  --dir DIR           write the deletion ledger now (the worker also does this)
    python -m hosted.backup expire  --dir DIR           delete backups older than HELIOS_BACKUP_DAYS

A backup is one file: AES-256-GCM in 1 MiB frames under a key that is never stored beside it
(HELIOS_BACKUP_KEY, 32 random bytes, base64). Without the key the file is unreadable; a changed, truncated
or re-ordered file fails authentication and is not restored.

A backup contains whatever existed when it was taken, including things deleted afterwards. The deletion
ledger closes that gap. It is a small content-free file (identifiers and times only) kept apart from the
database. Restore replays it, so a case deleted, a workspace closed or a contribution withdrawn after the
backup is deleted or withdrawn again before the restored database serves anyone.
"""
import argparse
import base64
import hashlib
import io
import json
import os
import shutil
import struct
import subprocess
import sys
import tarfile
import tempfile
from datetime import datetime, timedelta, timezone
from pathlib import Path
from urllib.parse import urlsplit

from cryptography.exceptions import InvalidTag
from cryptography.hazmat.primitives.ciphers.aead import AESGCM

from . import config, db

MAGIC = b"HELIOSBK1\n"
FRAME = 1024 * 1024
LEDGER = "deletion-ledger.json"
PG_BIN = os.environ.get("HELIOS_PG_BIN", "")


class BackupError(Exception):
    pass


def _key():
    raw = os.environ.get("HELIOS_BACKUP_KEY", "")
    try:
        key = base64.b64decode(raw, validate=True)
    except Exception:
        key = b""
    if len(key) != 32:
        raise BackupError("HELIOS_BACKUP_KEY must be 32 random bytes in base64. Generate one with: "
                          "python -c \"import os,base64;print(base64.b64encode(os.urandom(32)).decode())\"")
    return key


def _tool(name):
    for folder in filter(None, (PG_BIN, "/usr/lib/postgresql/16/bin")):
        if (Path(folder) / name).exists():
            return str(Path(folder) / name)
    found = shutil.which(name)
    if not found:
        raise BackupError(f"{name} is not installed. Install the PostgreSQL 16 client tools.")
    return found


def _pg_env(url):
    """Connection details go through the environment, never the command line, so they are not in `ps`."""
    parts = urlsplit(url)
    env = dict(os.environ, PGHOST=parts.hostname or "", PGPORT=str(parts.port or 5432), PGUSER=parts.username or "",
               PGPASSWORD=parts.password or "", PGDATABASE=parts.path.lstrip("/"))
    for item in filter(None, parts.query.split("&")):
        k, _, v = item.partition("=")
        if k in ("sslmode", "sslrootcert"):
            env["PG" + k.upper()] = v
    return env


def encrypt(source, target, key):
    """Stream ``source`` to ``target``. Each frame is bound to its position and to whether it is the last."""
    aead, prefix = AESGCM(key), os.urandom(4)
    target.write(MAGIC + prefix)
    counter, block = 0, source.read(FRAME)
    while True:
        following = source.read(FRAME)
        last = not following
        nonce = prefix + struct.pack(">Q", counter)
        sealed = aead.encrypt(nonce, block, MAGIC + (b"L" if last else b"M"))
        target.write(struct.pack(">I", len(sealed)) + sealed)
        counter += 1
        if last:
            return
        block = following


def decrypt(source, target, key):
    aead = AESGCM(key)
    if source.read(len(MAGIC)) != MAGIC:
        raise BackupError("This is not a Helios backup file.")
    prefix, counter, pending = source.read(4), 0, None
    while True:
        head = source.read(4)
        if pending is not None:
            last = not head
            try:
                target.write(aead.decrypt(prefix + struct.pack(">Q", counter), pending, MAGIC + (b"L" if last else b"M")))
            except InvalidTag:
                raise BackupError("The backup failed authentication: wrong key, or the file was changed "
                                  "or cut short. Nothing was restored.") from None
            counter += 1
            if last:
                return
        if len(head) != 4:
            raise BackupError("The backup file is cut short. Nothing was restored.")
        size = struct.unpack(">I", head)[0]
        pending = source.read(size)
        if len(pending) != size or size > FRAME + 64:
            raise BackupError("The backup file is cut short. Nothing was restored.")


def _sha(path):
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(FRAME), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _now():
    return datetime.now(timezone.utc)


# ------------------------------------------------------------------ the deletion ledger
def export_ledger(conn, folder):
    """Everything that was deleted or withdrawn, without content. Written atomically; safe to run often."""
    tombstones = conn.execute("select lab_id, object_type, object_ref, deleted_at from core.tombstones "
                              "order by id").fetchall()
    withdrawn = conn.execute("select receipt_id, withdrawn_at, withdrawal_reason from restricted.contributions "
                             "where state = 'withdrawn' order by withdrawn_at").fetchall()
    body = {"format": "helios-deletion-ledger/1", "written": _now().isoformat(timespec="seconds"),
            "tombstones": [{"lab_id": r["lab_id"] and str(r["lab_id"]), "type": r["object_type"],
                            "ref": r["object_ref"], "at": r["deleted_at"].isoformat()} for r in tombstones],
            "withdrawals": [{"receipt": str(r["receipt_id"]), "at": r["withdrawn_at"].isoformat(),
                             "reason": r["withdrawal_reason"]} for r in withdrawn]}
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True, mode=0o700)
    path = folder / LEDGER
    previous = json.loads(path.read_text()) if path.exists() else {"tombstones": [], "withdrawals": []}
    # The ledger only grows: an entry that the database has since forgotten (retention) is kept here.
    for key, ident in (("tombstones", lambda e: (e["type"], e["ref"])), ("withdrawals", lambda e: e["receipt"])):
        seen = {ident(e) for e in body[key]}
        body[key] = [e for e in previous.get(key, []) if ident(e) not in seen] + body[key]
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(body, indent=1), encoding="utf-8")
    os.chmod(tmp, 0o600)
    os.replace(tmp, path)
    return {"tombstones": len(body["tombstones"]), "withdrawals": len(body["withdrawals"]), "path": str(path)}


def replay(conn, ledger):
    """Apply every recorded deletion and withdrawal to a restored database. Idempotent."""
    out = {"cases": 0, "labs": 0, "withdrawals": 0}
    for entry in ledger.get("tombstones", []):
        if entry["type"] == "case":
            gone = conn.execute("delete from ws.cases where uid::text = %s returning lab_id", (entry["ref"],)).fetchone()
            out["cases"] += bool(gone)
        elif entry["type"] == "lab":
            gone = conn.execute("delete from core.labs where id::text = %s returning id", (entry["ref"],)).fetchone()
            out["labs"] += bool(gone)
        else:
            continue
        if not conn.execute("select 1 from core.tombstones where object_type = %s and object_ref = %s",
                            (entry["type"], entry["ref"])).fetchone():
            conn.execute("insert into core.tombstones (lab_id, object_type, object_ref, deleted_at) values "
                         "(%s, %s, %s, %s)", (None if entry["type"] == "lab" else entry["lab_id"], entry["type"],
                                              entry["ref"], entry["at"]))
    for entry in ledger.get("withdrawals", []):
        done = conn.execute(
            "update restricted.contributions set state = 'withdrawn', withdrawn_at = %s, withdrawal_reason = %s "
            "where receipt_id::text = %s and state <> 'withdrawn' returning receipt_id",
            (entry["at"], entry.get("reason"), entry["receipt"])).fetchone()
        out["withdrawals"] += bool(done)
    return out


# ------------------------------------------------------------------ create / verify / restore / expire
def create(settings, folder):
    key = _key()
    if not settings.owner_database_url:
        raise BackupError("HELIOS_OWNER_DATABASE_URL is required to take a backup.")
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True, mode=0o700)
    stamp = _now().strftime("%Y%m%dT%H%M%SZ")
    with tempfile.TemporaryDirectory(dir=folder) as work:
        work = Path(work)
        dump = work / "database.dump"
        done = subprocess.run([_tool("pg_dump"), "--format=custom", "--no-password", "--file", str(dump)],
                              env=_pg_env(settings.owner_database_url), capture_output=True, text=True)
        if done.returncode:
            raise BackupError("pg_dump failed: " + done.stderr.strip()[-300:])
        with db.connect(settings.owner_database_url) as conn:
            schema = db.schema_version(conn)
        manifest = {"format": "helios-backup/1", "created": _now().isoformat(timespec="seconds"),
                    "schema_version": schema, "files": {"database.dump": _sha(dump)},
                    "expires": (_now() + timedelta(days=settings.backup_days)).isoformat(timespec="seconds")}
        plain = work / "bundle.tar"
        with tarfile.open(plain, "w") as tar:
            tar.add(dump, "database.dump")
            models = Path(settings.model_dir) if settings.model_dir else None
            for path in sorted(models.glob("*.json")) if models and models.is_dir() else []:
                tar.add(path, "models/" + path.name)
                manifest["files"]["models/" + path.name] = _sha(path)
            body = json.dumps(manifest, indent=1).encode()
            info = tarfile.TarInfo("manifest.json")
            info.size = len(body)
            tar.addfile(info, io.BytesIO(body))
        target = folder / f"helios-{stamp}.backup"
        with open(plain, "rb") as source, open(work / "sealed", "wb") as sealed:
            encrypt(source, sealed, key)
        os.chmod(work / "sealed", 0o600)
        os.replace(work / "sealed", target)
    side = {"file": target.name, "sha256": _sha(target), "bytes": target.stat().st_size,
            "created": manifest["created"], "expires": manifest["expires"], "schema_version": schema}
    target.with_suffix(".json").write_text(json.dumps(side, indent=1), encoding="utf-8")
    return dict(side, path=str(target))


def _open(file, work, key):
    """Decrypt into ``work`` and return the manifest after checking every file against it."""
    plain = Path(work) / "bundle.tar"
    with open(file, "rb") as source, open(plain, "wb") as target:
        decrypt(source, target, key)
    with tarfile.open(plain) as tar:
        for member in tar.getmembers():
            name = member.name
            if not member.isfile() or name.startswith(("/", "..")) or ".." in Path(name).parts:
                raise BackupError("The backup holds an unexpected entry. Nothing was restored.")
        tar.extractall(Path(work) / "out", filter="data")
    out = Path(work) / "out"
    manifest = json.loads((out / "manifest.json").read_text())
    for name, digest in manifest["files"].items():
        if _sha(out / name) != digest:
            raise BackupError(f"{name} does not match the backup manifest. Nothing was restored.")
    return manifest, out


def verify(file):
    with tempfile.TemporaryDirectory() as work:
        manifest, out = _open(file, work, _key())
        listing = subprocess.run([_tool("pg_restore"), "--list", str(out / "database.dump")],
                                 capture_output=True, text=True)
        if listing.returncode:
            raise BackupError("The database dump inside the backup is not readable.")
        tables = sum(" TABLE DATA " in line for line in listing.stdout.splitlines())
    return {"ok": True, "created": manifest["created"], "schema_version": manifest["schema_version"],
            "files": len(manifest["files"]), "tables_with_data": tables}


def restore(settings, file, ledger_path, target_url=None, model_dir=None):
    """Restore into an empty database, replay deletions, and only then report success."""
    key = _key()
    target_url = target_url or os.environ.get("HELIOS_RESTORE_DATABASE_URL", "")
    if not target_url:
        raise BackupError("Set HELIOS_RESTORE_DATABASE_URL to the empty database to restore into "
                          "(connect as the schema owner).")
    if ledger_path is None or not Path(ledger_path).exists():
        raise BackupError("A deletion ledger is required. Restoring without it would bring back data that "
                          "people deleted or withdrew after the backup was taken.")
    ledger = json.loads(Path(ledger_path).read_text())
    with db.connect(target_url) as conn:
        busy = conn.execute("select count(*) as n from information_schema.schemata where schema_name in "
                            "('core', 'ws', 'restricted', 'helios_meta')").fetchone()["n"]
    if busy:
        raise BackupError("The target database is not empty. Restore only into a new, empty database.")
    with tempfile.TemporaryDirectory() as work:
        manifest, out = _open(file, work, key)
        done = subprocess.run([_tool("pg_restore"), "--no-password", "--exit-on-error", "--single-transaction",
                               "--no-owner", "--dbname", urlsplit(target_url).path.lstrip("/"),
                               str(out / "database.dump")],
                              env=_pg_env(target_url), capture_output=True, text=True)
        if done.returncode:
            raise BackupError("pg_restore failed: " + done.stderr.strip()[-400:])
        with db.connect(target_url) as conn:
            replayed = replay(conn, ledger)
            conn.execute("delete from core.sessions")              # nobody stays signed in across a restore
            conn.execute("delete from core.login_states")
            version = db.schema_version(conn)
        model_dir = model_dir or settings.model_dir
        restored_models = 0
        if model_dir and (out / "models").is_dir():
            Path(model_dir).mkdir(parents=True, exist_ok=True, mode=0o700)
            for path in (out / "models").glob("*.json"):
                shutil.copyfile(path, Path(model_dir) / path.name)
                os.chmod(Path(model_dir) / path.name, 0o600)
                restored_models += 1
    return {"restored": True, "backup_created": manifest["created"], "schema_version": version,
            "replayed": replayed, "models": restored_models,
            "next": "Run `python -m hosted.migrate status`, then one worker pass, before opening the service."}


def expire(settings, folder, now=None):
    """Delete backups past their retention. The newest backup is always kept."""
    now = now or _now()
    files = sorted(Path(folder).glob("helios-*.backup"))
    removed = []
    for path in files[:-1]:
        side = path.with_suffix(".json")
        try:
            created = datetime.fromisoformat(json.loads(side.read_text())["created"])
        except Exception:
            created = datetime.fromtimestamp(path.stat().st_mtime, timezone.utc)
        if now - created > timedelta(days=settings.backup_days):
            path.unlink()
            side.unlink(missing_ok=True)
            removed.append(path.name)
    return {"removed": removed, "kept": len(files) - len(removed)}


def main(argv=None, settings=None):
    p = argparse.ArgumentParser(prog="python -m hosted.backup", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=("create", "verify", "restore", "ledger", "expire"))
    p.add_argument("--dir")
    p.add_argument("--file")
    p.add_argument("--ledger")
    a = p.parse_args(argv)
    try:
        settings = settings or config.load()
        if a.command in ("create", "ledger", "expire") and not a.dir:
            raise BackupError("--dir is required.")
        if a.command in ("verify", "restore") and not a.file:
            raise BackupError("--file is required.")
        if a.command == "create":
            out = create(settings, a.dir)
        elif a.command == "verify":
            out = verify(a.file)
        elif a.command == "restore":
            out = restore(settings, a.file, a.ledger)
        elif a.command == "ledger":
            with db.connect(settings.owner_database_url or settings.worker_database_url) as conn:
                out = export_ledger(conn, a.dir)
        else:
            out = expire(settings, a.dir)
        print(json.dumps(out, indent=2, default=str))
        return 0
    except (BackupError, config.ConfigError) as error:
        print("Refused: " + str(error), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
