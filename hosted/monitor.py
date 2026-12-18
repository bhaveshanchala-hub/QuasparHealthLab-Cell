"""One health check an operator can run from cron. Exits 0 when everything is in order, 1 otherwise, and
prints one JSON object with the findings. It reads counts and times only, never case content.

    python -m hosted.monitor [--backups DIR]

Checks: the service answers and is ready; the schema matches this code; the worker finished a pass
recently and did not fail; the newest backup is recent; the disk has room; no production model is serving
without the promotion gate.
"""
import argparse
import json
import os
import shutil
import sys
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

from . import config, db


def check(settings, backups=None, base=None, now=None):
    now = now or datetime.now(timezone.utc)
    problems, facts = [], {}
    base = (base or os.environ.get("HELIOS_MONITOR_URL") or settings.base_url).rstrip("/")
    for path in ("/healthz", "/readyz"):
        started = time.perf_counter()
        try:
            with urllib.request.urlopen(base + path, timeout=5) as response:
                ok = response.status == 200
        except Exception as error:
            ok = False
            facts[path + "_error"] = type(error).__name__
        facts[path + "_ms"] = round((time.perf_counter() - started) * 1000, 1)
        if not ok:
            problems.append(f"{path} did not answer 200")
    url = settings.operator_database_url or settings.worker_database_url
    if url:
        with db.connect(url) as conn:
            version = db.schema_version(conn)
            facts["schema_version"] = version
            if version != db.LATEST:
                problems.append(f"schema is at {version}; this code expects {db.LATEST}")
            last = conn.execute("select state, finished_at, error_code from core.jobs where kind = 'worker.pass' "
                                "order by created_at desc limit 1").fetchone()
            if last is None or last["finished_at"] is None:
                problems.append("the worker has not finished a pass")
            else:
                age = (now - last["finished_at"]).total_seconds()
                facts["worker_pass_age_seconds"] = round(age)
                if last["state"] != "done":
                    problems.append("the last worker pass failed: " + str(last["error_code"]))
                if age > 3600:
                    problems.append("no worker pass in the last hour")
            failed = conn.execute("select count(*) as n from core.jobs where state = 'failed' and "
                                  "created_at > now() - interval '24 hours'").fetchone()["n"]
            facts["failed_jobs_24h"] = failed
            row = conn.execute("select value from core.public_stats where key = 'ranking'").fetchone()
            serving = (row or {}).get("value", {}).get("status", "binding_only")
            facts["ranking"] = serving
            if serving != "binding_only" and settings.gate_model_promotion != "on":
                problems.append("a learned model is serving while the promotion gate is off")
    else:
        problems.append("no operator or worker database URL: database checks were not run")
    if backups:
        files = sorted(Path(backups).glob("helios-*.backup"))
        facts["backups"] = len(files)
        if not files:
            problems.append("there is no backup")
        else:
            age = now.timestamp() - files[-1].stat().st_mtime
            facts["newest_backup_age_hours"] = round(age / 3600, 1)
            if age > 26 * 3600:
                problems.append("the newest backup is older than 26 hours")
    for label, path in (("data", backups or "/"), ("scratch", settings.scratch_dir or "/tmp")):
        try:
            usage = shutil.disk_usage(path)
        except OSError:
            continue
        facts[label + "_free_percent"] = round(100 * usage.free / usage.total, 1)
        if usage.free / usage.total < 0.10:
            problems.append(f"less than 10% free on the {label} volume")
    return {"ok": not problems, "checked": now.isoformat(timespec="seconds"), "problems": problems, "facts": facts}


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m hosted.monitor", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--backups")
    a = p.parse_args(argv)
    try:
        settings = config.load()
    except config.ConfigError as error:
        print(json.dumps({"ok": False, "problems": [str(error)]}))
        return 1
    result = check(settings, a.backups)
    print(json.dumps(result, indent=2))
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
