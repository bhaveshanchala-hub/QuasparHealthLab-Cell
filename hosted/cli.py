"""Operator commands. Run on the server by a named person; every change is written to the audit trail.

    python -m hosted.cli check-config
    python -m hosted.cli report                                   exact counts, exclusions, drift, serving
    python -m hosted.cli authorizations                           lab permissions awaiting verification
    python -m hosted.cli verify-authorization ID --by NAME --reason TEXT
    python -m hosted.cli revoke-authorization ID --by NAME --reason TEXT
    python -m hosted.cli lab-data-class LAB real_authorized|synthetic_only --by NAME --reason TEXT
    python -m hosted.cli receipts [--state quarantined]
    python -m hosted.cli accept RECEIPT --by NAME --reason TEXT
    python -m hosted.cli reject RECEIPT --by NAME --reason TEXT
    python -m hosted.cli pass                                     one worker pass now (uses the worker role)
    python -m hosted.cli shadow MODEL --by NAME
    python -m hosted.cli promote MODEL --channel production|rehearsal --by NAME --reason TEXT
    python -m hosted.cli rollback --channel production|rehearsal --by NAME --reason TEXT
    python -m hosted.cli serving

Operator commands use HELIOS_OPERATOR_DATABASE_URL, a role that cannot read any lab's workspace.
"""
import argparse
import json
import sys

from . import config, db, modeling, worker


def _audit(conn, action, object_type, ref, by, reason, lab=None, **detail):
    conn.execute("insert into core.audit (lab_id, action, object_type, object_ref, detail) values (%s, %s, %s, %s, %s)",
                 (lab, action, object_type, str(ref),
                  json.dumps(dict(detail, operator=str(by)[:60], reason=str(reason)[:200]))))


def _operator(settings):
    url = settings.operator_database_url
    if not url:
        raise config.ConfigError("HELIOS_OPERATOR_DATABASE_URL is required for operator commands.")
    conn = db.connect(url)
    conn.execute("set statement_timeout = '60s'")
    return conn


def _show(obj):
    print(json.dumps(obj, indent=2, default=str))


def run(args, settings):
    if args.command == "check-config":
        _show({"ok": True, "environment": settings.env, "gates": {
            "public_demo": settings.gate_public_demo, "real_data": settings.gate_real_data,
            "contributions": settings.gate_contributions, "model_promotion": settings.gate_model_promotion},
            "evaluation_policy": {k: modeling.policy(settings, False)[k] for k in (
                "min_new_independent_donors", "min_external_patients", "bar", "power_basis")}})
        return 0
    if args.command == "pass":
        with worker.connect(settings) as conn:
            _show(worker.once(settings, conn))
        return 0
    with _operator(settings) as conn:
        if args.command == "report":
            _show(modeling.operator_report(conn, settings))
        elif args.command == "serving":
            _show({"serving": conn.execute("select * from restricted.serving order by channel").fetchall(),
                   "public": modeling.publish(conn, settings)})
        elif args.command == "authorizations":
            _show(conn.execute(
                "select a.id, a.lab_id, l.name as lab, a.purpose, a.basis_ref, a.recorded_at, a.valid_until, "
                "a.verified_at, a.verified_by, a.revoked_at from core.lab_authorizations a join core.labs l "
                "on l.id = a.lab_id order by a.recorded_at").fetchall())
        elif args.command in ("verify-authorization", "revoke-authorization"):
            row = conn.execute("select lab_id, purpose, verified_at, revoked_at, valid_until > now() as live "
                               "from core.lab_authorizations where id = %s", (args.id,)).fetchone()
            if row is None:
                raise ValueError("No such authorisation.")
            if args.command == "verify-authorization":
                if row["revoked_at"] or not row["live"]:
                    raise ValueError("That authorisation is revoked or expired; the lab must record a new one.")
                conn.execute("update core.lab_authorizations set verified_at = now(), verified_by = %s where id = %s",
                             (args.by[:60], args.id))
            else:
                conn.execute("update core.lab_authorizations set revoked_at = now() where id = %s", (args.id,))
            _audit(conn, "authorization." + args.command.split("-")[0], "authorization", args.id, args.by,
                   args.reason, lab=row["lab_id"], purpose=row["purpose"])
            _show({"ok": True, "authorization": args.id, "action": args.command})
        elif args.command == "lab-data-class":
            if args.value == "real_authorized" and settings.gate_real_data != "on":
                raise PermissionError("Real hosted case data is switched off on this instance "
                                      "(HELIOS_GATE_REAL_DATA). No lab can be authorised for it.")
            done = conn.execute("update core.labs set data_class = %s where id = %s and deleted_at is null "
                                "returning id", (args.value, args.lab)).fetchone()
            if done is None:
                raise ValueError("No such lab.")
            _audit(conn, "lab.data_class", "lab", args.lab, args.by, args.reason, lab=args.lab, state=args.value)
            _show({"ok": True, "lab": args.lab, "data_class": args.value})
        elif args.command == "end-sessions":
            ended = conn.execute("select core.end_all_sessions() as n").fetchone()["n"]
            _audit(conn, "sessions.end_all", "sessions", "all", args.by, args.reason, count=ended)
            _show({"ok": True, "sessions_ended": ended})
        elif args.command == "receipts":
            _show(conn.execute(
                "select receipt_id, lab_id, synthetic, endpoint_dataset, state, purposes, received_at, review, "
                "withdrawn_at from restricted.contributions where (%s::text is null or state = %s) "
                "order by received_at desc limit 200", (args.state, args.state)).fetchall())
        elif args.command in ("accept", "reject"):
            review = modeling.operator_decide(conn, args.receipt, args.command == "accept", args.by[:60], args.reason)
            _audit(conn, "contribution." + args.command, "receipt", args.receipt, args.by, args.reason)
            _show({"ok": True, "receipt": args.receipt, "review": review})
        elif args.command == "shadow":
            out = modeling.set_shadow(conn, settings, args.model, args.by[:60])
            _audit(conn, "model.shadow", "model", args.model, args.by, "silent challenger")
            _show(out)
        elif args.command == "promote":
            out = modeling.promote(conn, settings, args.model, args.channel, args.by[:60], args.reason)
            _audit(conn, "model.promote", "model", args.model, args.by, args.reason, state=args.channel)
            modeling.publish(conn, settings)
            _show(out)
        elif args.command == "rollback":
            out = modeling.rollback(conn, args.channel, args.by[:60], args.reason)
            _audit(conn, "model.rollback", "channel", args.channel, args.by, args.reason)
            modeling.publish(conn, settings)
            _show(out)
    return 0


def parser():
    p = argparse.ArgumentParser(prog="python -m hosted.cli", description="Helios operator commands")
    sub = p.add_subparsers(dest="command", required=True)

    def named(name, *positional, reason=True, by=True):
        c = sub.add_parser(name)
        for arg in positional:
            c.add_argument(arg)
        if by:
            c.add_argument("--by", required=True, help="the person making this decision")
        if reason:
            c.add_argument("--reason", required=True)
        return c
    for name in ("check-config", "report", "authorizations", "pass", "serving"):
        sub.add_parser(name)
    named("verify-authorization", "id")
    named("revoke-authorization", "id")
    c = named("lab-data-class", "lab")
    c.add_argument("value", choices=("real_authorized", "synthetic_only"))
    sub.add_parser("receipts").add_argument("--state", choices=("quarantined", "accepted", "rejected", "withdrawn"))
    named("end-sessions")
    named("accept", "receipt")
    named("reject", "receipt")
    named("shadow", "model", reason=False)
    named("promote", "model").add_argument("--channel", required=True, choices=("production", "rehearsal"))
    named("rollback").add_argument("--channel", required=True, choices=("production", "rehearsal"))
    return p


def main(argv=None, settings=None):
    args = parser().parse_args(argv)
    try:
        settings = settings or config.load()
        return run(args, settings)
    except config.ConfigError as error:
        print(error, file=sys.stderr)
        return 2
    except (ValueError, PermissionError, RuntimeError) as error:
        print("Refused: " + str(error), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
