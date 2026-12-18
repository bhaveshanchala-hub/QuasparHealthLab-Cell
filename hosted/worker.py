"""The worker: a separate process with its own database role.

It does the things a web request must never do: review quarantined contributions, take dataset snapshots,
fit and evaluate offline, enforce withdrawals, apply the retention schedule, and refresh the few numbers the
public pages may show. It cannot read a lab's workspace (cases, drafts, files): its role has no access to them.

    python -m hosted.worker once        one pass, print a summary, exit
    python -m hosted.worker run         a pass every HELIOS_WORKER_INTERVAL_SECONDS (default 300)
    python -m hosted.worker alive       exit 0 while the loop is running (the container health check)

A pass never promotes a model. Promotion is an operator decision behind its own gate.
"""
import json
import os
import signal
import sys
import time

from . import config, db, modeling
from .logsafe import log
from .outcomes import DATASETS


def enforce_withdrawals(conn):
    """A model whose training data was later withdrawn or rejected is taken out of use: an unpromoted one can
    no longer be promoted, and a serving one is rolled back to binding only until it is refitted."""
    out = {"retired": 0, "rolled_back": 0}
    rows = conn.execute(
        "select distinct m.id, m.status from restricted.model_versions m join restricted.snapshot_items i "
        "on i.snapshot_id = m.training_snapshot join restricted.contributions c on c.receipt_id = i.receipt_id "
        "where m.status in ('candidate', 'shadow', 'approved') and c.state <> 'accepted'").fetchall()
    for row in rows:
        for channel in conn.execute("select channel from restricted.serving where model_version = %s",
                                    (row["id"],)).fetchall():
            conn.execute("update restricted.serving set previous_version = null, model_version = null, "
                         "updated_at = now(), updated_by = 'worker', reason = 'training data withdrawn' "
                         "where channel = %s", (channel["channel"],))
            conn.execute("insert into restricted.serving_history (channel, action, from_version, to_version, by, "
                         "reason) values (%s, 'rollback', %s, null, 'worker', 'a contribution in the training "
                         "snapshot was withdrawn or rejected; serving returned to binding only')",
                         (channel["channel"], row["id"]))
            out["rolled_back"] += 1
        conn.execute("update restricted.serving set previous_version = null where previous_version = %s",
                     (row["id"],))
        conn.execute("update restricted.model_versions set status = 'retired' where id = %s", (row["id"],))
        out["retired"] += 1
    return out


def once(settings, conn):
    """One full pass. Each step commits on its own so a later failure does not undo an earlier one."""
    summary = {"datasets": []}
    job = conn.execute("insert into core.jobs (kind, state, started_at, attempts) values ('worker.pass', "
                       "'running', now(), 1) returning id").fetchone()["id"]
    conn.commit()
    try:
        summary["retention"] = conn.execute(
            "select core.sweep(make_interval(days => %s), make_interval(days => %s), make_interval(days => %s)) as r",
            (settings.session_grace_days, settings.lab_grace_days, settings.audit_days)).fetchone()["r"]
        conn.commit()
        summary["withdrawals"] = enforce_withdrawals(conn)
        conn.commit()
        summary["reviewed"] = modeling.review_quarantine(conn)
        conn.commit()
        modes = [False] + ([True] if settings.gate_contributions == "synthetic" else [])
        for synthetic in modes:
            for dataset in DATASETS:
                result = modeling.cycle(conn, settings, dataset, synthetic)
                conn.commit()
                summary["datasets"].append({k: result.get(k) for k in (
                    "endpoint_dataset", "synthetic", "status", "reason", "decision", "model_version",
                    "independent_donors", "new_since_last_run", "needed")})
                log("worker.cycle", kind=dataset, state=result["status"], count=result["independent_donors"])
        summary["published"] = modeling.publish(conn, settings)
        ledger_dir = os.environ.get("HELIOS_LEDGER_DIR", "")
        if ledger_dir:                 # the content-free record that lets a restore replay deletions
            from . import backup
            done = backup.export_ledger(conn, ledger_dir)
            summary["ledger"] = {k: done[k] for k in ("tombstones", "withdrawals")}
        conn.execute("update core.jobs set state = 'done', finished_at = now(), result = %s where id = %s",
                     (json.dumps({"datasets": [{k: d[k] for k in ("endpoint_dataset", "synthetic", "status")}
                                               for d in summary["datasets"]],
                                  "retention": summary["retention"], "withdrawals": summary["withdrawals"],
                                  "reviewed": summary["reviewed"]}), job))
        conn.commit()
    except Exception as error:
        conn.rollback()
        conn.execute("update core.jobs set state = 'failed', finished_at = now(), error_code = %s where id = %s",
                     (type(error).__name__, job))
        conn.commit()
        log("worker.failed", error=type(error).__name__, job=job)
        raise
    return summary


def connect(settings):
    if not settings.worker_database_url:
        raise config.ConfigError("HELIOS_WORKER_DATABASE_URL is required for the worker.")
    conn = db.connect(settings.worker_database_url)
    conn.execute("set statement_timeout = '120s'")
    conn.execute("set lock_timeout = '10s'")
    conn.commit()
    return conn


# The loop touches this file every second while it waits and at the start of each pass. A pass is bounded by
# the database timeouts, so a file older than ALIVE_SECONDS means the loop is stuck or gone.
ALIVE = os.environ.get("HELIOS_WORKER_ALIVE_FILE", "/tmp/helios-worker.alive")
ALIVE_SECONDS = 900


def _alive():
    try:
        with open(ALIVE, "w") as handle:
            handle.write(str(int(time.time())))
    except OSError:
        pass


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    mode = argv[0] if argv else "once"
    if mode == "alive":                                 # the container health check
        try:
            age = time.time() - os.path.getmtime(ALIVE)
        except OSError:
            return 1
        return 0 if age < ALIVE_SECONDS else 1
    if mode not in ("once", "run"):
        print(__doc__)
        return 2
    try:
        settings = config.load()
    except config.ConfigError as error:
        print(error, file=sys.stderr)
        return 2
    if mode == "once":
        with connect(settings) as conn:
            print(json.dumps(once(settings, conn), indent=2, default=str))
        return 0
    interval = max(30, int(os.environ.get("HELIOS_WORKER_INTERVAL_SECONDS", "300")))
    stop = {"now": False}
    signal.signal(signal.SIGTERM, lambda *_: stop.update(now=True))
    signal.signal(signal.SIGINT, lambda *_: stop.update(now=True))
    log("worker.start", count=interval)
    while not stop["now"]:
        started = time.time()
        _alive()
        try:
            with connect(settings) as conn:
                once(settings, conn)
            log("worker.pass", ms=round((time.time() - started) * 1000), state="ok")
        except Exception as error:                      # keep running; the failed pass is recorded as a job
            log("worker.pass", ms=round((time.time() - started) * 1000), state="failed", error=type(error).__name__)
        while not stop["now"] and time.time() - started < interval:
            _alive()
            time.sleep(1)
    log("worker.stop")
    return 0


if __name__ == "__main__":
    sys.exit(main())
