"""Database access. Every tenant statement runs inside ``tenant()``, which sets the acting user and lab for
that transaction only; PostgreSQL row-level security does the rest."""
import contextlib
import contextvars
import hashlib
import time
from pathlib import Path

import psycopg
from psycopg.rows import dict_row
from psycopg_pool import ConnectionPool

# Durations only, for the Server-Timing header: [seconds in SQL, seconds waiting for a connection].
CLOCK = contextvars.ContextVar("helios_db_clock", default=None)


class TimedConnection(psycopg.Connection):
    def execute(self, *args, **kwargs):
        clock = CLOCK.get()
        if clock is None:
            return super().execute(*args, **kwargs)
        started = time.perf_counter()
        try:
            return super().execute(*args, **kwargs)
        finally:
            clock[0] += time.perf_counter() - started


@contextlib.contextmanager
def _waited(pool):
    clock, started = CLOCK.get(), time.perf_counter()
    with pool.connection() as conn:
        if clock is not None:
            clock[1] += time.perf_counter() - started
        yield conn

MIGRATIONS = Path(__file__).resolve().parent / "migrations"


class Database:
    def __init__(self, url, size=8, name="helios", statement_ms=15000):
        # Every statement, lock wait and idle transaction is bounded, so one slow request cannot hold the pool.
        limits = (f"-c statement_timeout={int(statement_ms)} -c lock_timeout=5000 "
                  f"-c idle_in_transaction_session_timeout={int(statement_ms) * 2}")
        self.pool = ConnectionPool(url, min_size=min(2, size), max_size=size, open=False, name=name,
                                   connection_class=TimedConnection, timeout=10, kwargs={"row_factory": dict_row, "application_name": name,
                                                       "options": limits})
        self.pool.open(wait=True, timeout=15)

    def close(self):
        self.pool.close()

    @contextlib.contextmanager
    def tx(self):
        """One transaction with no tenant context: sign-in, sessions, and nothing that touches case data."""
        with _waited(self.pool) as conn:
            yield conn

    @contextlib.contextmanager
    def tenant(self, user_id, lab_id=None):
        """One transaction acting as this user in this lab. The settings vanish at commit or rollback."""
        with _waited(self.pool) as conn:
            conn.execute("select set_config('app.user_id', %s, true), set_config('app.lab_id', %s, true)",
                         (str(user_id), str(lab_id or "")))
            yield conn


def migration_files():
    out = []
    for up in sorted(MIGRATIONS.glob("*.up.sql")):
        number = int(up.name.split("_", 1)[0])
        down = up.with_name(up.name.replace(".up.sql", ".down.sql"))
        out.append({"version": number, "name": up.name[:-7], "up": up, "down": down,
                    "sha256": hashlib.sha256(up.read_bytes()).hexdigest()})
    return out


LATEST = max((m["version"] for m in migration_files()), default=0)


def applied(conn):
    conn.execute("create schema if not exists helios_meta")
    conn.execute("create table if not exists helios_meta.migrations (version integer primary key, name text "
                 "not null, sha256 text not null, applied_at timestamptz not null default now())")
    # The service roles may read which version is applied (for /readyz); only the owner can change it.
    conn.execute("grant usage on schema helios_meta to helios_app, helios_worker, helios_operator")
    conn.execute("grant select on helios_meta.migrations to helios_app, helios_worker, helios_operator")
    return {r["version"]: r for r in conn.execute("select * from helios_meta.migrations order by version")}


def schema_version(conn):
    row = conn.execute("select to_regclass('helios_meta.migrations') as t").fetchone()
    if not row["t"]:
        return 0
    return conn.execute("select coalesce(max(version), 0) as v from helios_meta.migrations").fetchone()["v"]


def connect(url):
    return psycopg.connect(url, row_factory=dict_row)
