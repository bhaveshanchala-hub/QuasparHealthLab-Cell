"""Before/after tables from two latency reports written by hosted.bench.latency, as Markdown.

    python -m hosted.bench.compare BEFORE.json AFTER.json

Reads numbers only. A change is called a regression when the later p95 is more than 10% and more than 5 ms
above the earlier one; nothing is hidden when it is.
"""
import json
import sys


def _phases(report):
    return {(p["endpoint"], p["concurrent_users"]): p for p in report["phases"]}


def _sizes(report):
    return {(p["endpoint"], p["targets"]): p for p in report["sizes"]}


def _verdict(before, after):
    if after > before * 1.10 and after - before > 5:
        return "slower"
    if after < before * 0.90 and before - after > 5:
        return "faster"
    return "same"


def _rows(a, b, keys, label):
    out = [f"| {label[0]} | {label[1]} | p50 before | p50 after | p95 before | p95 after | p99 before | p99 after | "
           "requests/s before | after | errors | p95 |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for key in keys:
        x, y = a[key], b[key]
        ms = lambda p, q: p["ms"].get(q, "")
        out.append(f"| {key[0]} | {key[1]} | {ms(x, 'p50')} | {ms(y, 'p50')} | {ms(x, 'p95')} | {ms(y, 'p95')} | "
                   f"{ms(x, 'p99')} | {ms(y, 'p99')} | {x['throughput_per_second']} | {y['throughput_per_second']} | "
                   f"{x.get('unexpected_errors', 0)} / {y.get('unexpected_errors', 0)} | "
                   f"{_verdict(x['ms']['p95'], y['ms']['p95'])} |")
    return out


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        raise SystemExit(__doc__)
    before, after = (json.load(open(p, encoding="utf-8")) for p in argv)
    a, b = _phases(before), _phases(after)
    order = ("open", "search", "save", "export", "import")
    keys = [k for u in (1, 10, 50) for e in order for k in [(e, u)] if k in a and k in b]
    lines = [f"Before: `{before['label']}`, started {before['started']}. After: `{after['label']}`, started "
             f"{after['started']}. Milliseconds, measured at the client.", ""]
    for users in (1, 10, 50):
        lines += [f"**{users} concurrent user{'s' if users > 1 else ''}, 20-target case**", ""]
        lines += _rows(a, b, [k for k in keys if k[1] == users], ("endpoint", "users")) + [""]
    a, b = _sizes(before), _sizes(after)
    keys = [k for n in (20, 200, 1000) for e in ("import", "open_first", "open", "save", "export")
            for k in [(e, n)] if k in a and k in b]
    lines += ["**One user, by case size**", ""] + _rows(a, b, keys, ("endpoint", "targets")) + [""]
    for name, report in (("before", before), ("after", after)):
        t = report["totals"]
        lines.append(f"Totals {name}: {t['requests']} requests, {t['unexpected_errors']} unexpected errors, "
                     f"{t['incorrect_answers']} incorrect answers, {t['backpressure_429']} refused for back-pressure.")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
