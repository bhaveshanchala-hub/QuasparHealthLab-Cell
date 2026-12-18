"""Schema migrations.

    python -m hosted.migrate status
    python -m hosted.migrate up [--to N]
    python -m hosted.migrate down --to N --confirm N     (destroys the data added by later migrations)
    python -m hosted.migrate bootstrap                   (create the three service roles; needs a superuser URL)

Each migration runs in one transaction, so a failure leaves the schema at the previous version.
"""
import argparse
import os
import sys

from psycopg import sql

from . import config, db


def status(conn):
    done = db.applied(conn)
    rows = []
    for m in db.migration_files():
        state = "applied" if m["version"] in done else "pending"
        if m["version"] in done and done[m["version"]]["sha256"] != m["sha256"]:
            state = "CHANGED SINCE APPLIED"
        rows.append((m["version"], m["name"], state))
    return rows


def up(conn, to=None):
    ran = []
    done = db.applied(conn)
    conn.commit()
    for m in db.migration_files():
        if m["version"] in done or (to is not None and m["version"] > to):
            continue
        with conn.transaction():
            conn.execute(m["up"].read_text(encoding="utf-8"))
            conn.execute("insert into helios_meta.migrations (version, name, sha256) values (%s, %s, %s)",
                         (m["version"], m["name"], m["sha256"]))
        ran.append(m["version"])
    return ran


def down(conn, to):
    ran = []
    done = db.applied(conn)
    conn.commit()
    for m in reversed(db.migration_files()):
        if m["version"] <= to or m["version"] not in done:
            continue
        with conn.transaction():
            conn.execute(m["down"].read_text(encoding="utf-8"))
            conn.execute("delete from helios_meta.migrations where version = %s", (m["version"],))
        ran.append(m["version"])
    return ran


ROLES = ("helios_owner", "helios_app", "helios_worker", "helios_operator")


def bootstrap(conn, database, passwords):
    """Create the service roles and hand the database to the schema owner. Idempotent."""
    conn.autocommit = True
    for role in ROLES:
        exists = conn.execute("select 1 from pg_roles where rolname = %s", (role,)).fetchone()
        verb = "alter" if exists else "create"
        conn.execute(sql.SQL("{} role {} login password {} nosuperuser nocreatedb nocreaterole noinherit")
                     .format(sql.SQL(verb), sql.Identifier(role), sql.Literal(passwords[role])))
    conn.execute(sql.SQL("alter database {} owner to helios_owner").format(sql.Identifier(database)))
    conn.execute(sql.SQL("revoke all on database {} from public").format(sql.Identifier(database)))
    for role in ROLES:
        conn.execute(sql.SQL("grant connect on database {} to {}").format(sql.Identifier(database),
                                                                         sql.Identifier(role)))


def published_examples(env):
    """Names of the bootstrap secrets that are the published development examples. Production refuses them."""
    names = ["HELIOS_SUPERUSER_DATABASE_URL"] + [role.upper() + "_PASSWORD" for role in ROLES]
    return [name for name in names if any(mark in env.get(name, "") for mark in config.PUBLISHED_EXAMPLE_MARKS)]


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m hosted.migrate", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=("status", "up", "down", "bootstrap"))
    p.add_argument("--to", type=int)
    p.add_argument("--confirm", type=int)
    a = p.parse_args(argv)
    if a.command == "bootstrap":
        url = os.environ.get("HELIOS_SUPERUSER_DATABASE_URL")
        if not url:
            sys.exit("Set HELIOS_SUPERUSER_DATABASE_URL to a superuser connection for this one-time step.")
        passwords = {}
        for role in ROLES:
            passwords[role] = os.environ.get(role.upper() + "_PASSWORD", "")
            if len(passwords[role]) < 16:
                sys.exit(f"Set {role.upper()}_PASSWORD (16 characters or more).")
        if os.environ.get("HELIOS_ENV", "development").strip().lower() == "production" and published_examples(os.environ):
            sys.exit("Refused in production: these are published development examples, generate new values: "
                     + ", ".join(published_examples(os.environ)))
        with db.connect(url) as conn:
            name = conn.execute("select current_database() as d").fetchone()["d"]
            conn.commit()
            bootstrap(conn, name, passwords)
        print("roles ready:", ", ".join(ROLES))
        return 0
    url = os.environ.get("HELIOS_OWNER_DATABASE_URL")
    if not url:
        sys.exit("Set HELIOS_OWNER_DATABASE_URL (the schema owner) to run migrations.")
    with db.connect(url) as conn:
        if a.command == "status":
            for version, name, state in status(conn):
                print(f"{version:04d}  {state:22s} {name}")
        elif a.command == "up":
            print("applied:", up(conn, a.to) or "nothing to do")
        else:
            if a.to is None or a.confirm != a.to:
                sys.exit("down removes data. Repeat the target as --confirm, e.g. down --to 1 --confirm 1")
            print("reverted:", down(conn, a.to) or "nothing to do")
    return 0


if __name__ == "__main__":
    sys.exit(main())
