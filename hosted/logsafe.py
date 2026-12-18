"""Structured logs that cannot carry case data.

Only the keys below are ever written, and only short machine values: route templates, status codes, timings,
internal identifiers and error class names. Request bodies, query strings, file names, case and target
identifiers, notes and search text are never passed to this module, and the tests prove it with markers.
"""
import json
import sys
import threading
import time

ALLOWED = ("event", "request_id", "method", "route", "status", "ms", "user", "lab", "error", "job", "kind",
           "count", "version", "state", "reason", "role", "gate", "phase")
_lock = threading.Lock()
_sink = None


def set_sink(fn):
    """Tests capture every line here."""
    global _sink
    _sink = fn


def log(event, **fields):
    record = {"ts": round(time.time(), 3), "event": str(event)[:60]}
    for key in ALLOWED[1:]:
        if key in fields and fields[key] is not None:
            value = fields[key]
            if isinstance(value, bool) or isinstance(value, (int, float)):
                record[key] = value
            else:
                record[key] = str(value)[:80]
    line = json.dumps(record, separators=(",", ":"))
    with _lock:
        if _sink is not None:
            _sink(line)
        else:
            sys.stdout.write(line + "\n")
            sys.stdout.flush()
