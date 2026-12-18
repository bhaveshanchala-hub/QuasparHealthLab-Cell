"""Action-to-visible timings in a real browser, with and without ten other researchers working.

    python -m hosted.bench.browser BASE_URL --out DIR [--label L] [--quick]

Chromium (through Playwright) signs in with the development sign-in fixture, imports synthetic 20-, 200-
and 1,000-target cases and performs the actions a researcher performs: import to a usable table, a draft
edit to the repainted evidence summary, opening one target's evidence, saving, and reopening the case in a
fresh page load. Each is timed inside the page from the click to the first painted frame. The same actions
are then repeated while ten synthetic researchers open, search and save their own cases.

Provisional goals (95th percentile, ten users, 20 targets): draft edit to visible evidence 100 ms, import to
a usable table 2 s. Durations and counts only are written.
"""
import argparse
import json
import os
import random
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

from hosted.bench.client import Live
from hosted.bench.latency import OPS, QUERIES, User, call, digest, percentile
from hosted.synthetic import candidates_csv

GOALS = {"edit_to_evidence_ms": 100, "import_to_table_ms": 2000}
METRICS = ("import_to_table_ms", "edit_to_evidence_ms", "evidence_open_ms", "save_to_confirmed_ms", "reopen_to_table_ms")


def stats(values):
    values = [v for v in values if v is not None]
    if not values:
        return None
    return {"n": len(values), "p50": round(percentile(values, .5), 1), "p95": round(percentile(values, .95), 1),
            "max": round(max(values), 1)}


class Background:
    """Ten researchers, each on their own 20-target case: open, search, save, repeated until told to stop."""

    def __init__(self, base, owners, tag, users=10):
        fixtures = list(owners)
        self.users = [User(base, i + 1, fixtures[i % len(fixtures)], owners[fixtures[i % len(fixtures)]][1], tag + "B")
                      for i in range(users)]
        for u in self.users:
            u.new_case()
        probe = self.users[0]
        self.ref = {i: digest(probe.live.post(probe.live.case(probe.case_id, "/studio-ask"),
                                              {"kind": "support", "question": q}).json()) for i, q in enumerate(QUERIES)}
        self.stop, self.done, self.wrong, self.failed = threading.Event(), 0, 0, 0
        self.lock = threading.Lock()
        self.threads = []

    def _work(self, user):
        rng = random.Random(user.index)
        while not self.stop.is_set():
            op = rng.choice(("open", "open", "search", "search", "save"))
            try:
                r, _, bad = OPS[op](user, self.ref)
                with self.lock:
                    self.done += 1
                    self.wrong += bool(bad)
                    self.failed += r.status_code != 200
            except Exception:
                with self.lock:
                    self.failed += 1

    def start(self):
        self.started = time.time()
        self.threads = [threading.Thread(target=self._work, args=(u,), daemon=True) for u in self.users]
        for t in self.threads:
            t.start()

    def finish(self):
        self.stop.set()
        for t in self.threads:
            t.join(30)
        seconds = time.time() - self.started
        for u in self.users:
            u.drop()
        return {"users": len(self.users), "seconds": round(seconds, 1), "requests": self.done,
                "requests_per_second": round(self.done / seconds, 1) if seconds else None,
                "incorrect_answers": self.wrong, "failed_requests": self.failed}


def run_browser(base, lab, user, sizes, repeats, edits, tag, node, work):
    cases = []
    for n in sizes:
        for rep in range(repeats[n]):
            path = work / f"c{n}-{rep}-{tag}.csv"
            path.write_text(candidates_csv(n, patient=f"SYNTH-T{tag}N{n}R{rep}", seed=n + rep), encoding="utf-8")
            cases.append({"targets": n, "repeat": rep, "file": str(path), "edits": edits})
    plan, out = work / f"plan-{tag}.json", work / f"out-{tag}.json"
    plan.write_text(json.dumps({"user": user, "lab": lab, "cases": cases}))
    script = Path(__file__).with_name("browser_timing.cjs")
    env = dict(os.environ, NO_PROXY="127.0.0.1,localhost")
    done = subprocess.run([node, str(script), base, str(plan), str(out)], env=env, capture_output=True, text=True)
    if done.returncode != 0:
        raise SystemExit("The browser run failed:\n" + done.stderr[-2000:])
    return json.loads(out.read_text())


def summarise(run, sizes):
    table = []
    for n in sizes:
        rows = [r for r in run["results"] if r["targets"] == n]
        entry = {"targets": n, "cases": len(rows),
                 "every_row_shown": all(r["rows_shown"] == n for r in rows),
                 "saved_draft_shown_after_reopen": all(r["reopened_saved_draft"] for r in rows),
                 "cases_removed": sum(r["removed"] == 200 for r in rows)}
        for m in METRICS:
            values = [v for r in rows for v in (r[m] if isinstance(r[m], list) else [r[m]])]
            entry[m] = stats(values)
        table.append(entry)
    return table


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m hosted.bench.browser", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("base")
    p.add_argument("--out", required=True)
    p.add_argument("--label", default="run")
    p.add_argument("--node", default="node")
    p.add_argument("--quick", action="store_true")
    a = p.parse_args(argv)
    base, tag = a.base.rstrip("/"), format(int(time.time()) % 46656, "x").upper()
    sizes = (20, 200) if a.quick else (20, 200, 1000)
    repeats = {20: 3, 200: 2, 1000: 1} if a.quick else {20: 20, 200: 10, 1000: 5}
    edits = 5 if a.quick else 10
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    owners = {}
    for fixture in ("ada", "ben", "chen", "dana", "fay"):
        live = Live(base).sign_in(fixture)
        owners[fixture] = (live, live.make_lab(f"Browser timing {tag} {fixture}"))
    viewer = Live(base).sign_in("gus")
    lab = viewer.make_lab(f"Browser timing {tag} gus")
    report = {"format": "helios-browser-timing/1", "label": a.label, "base": base,
              "started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
              "machine": {"cpus": os.cpu_count(), "note": "browser, load generator and service share this machine"},
              "measured": "inside the page: click to the first painted frame after the result is in the document",
              "edits_per_case": edits}
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        try:
            quiet = run_browser(base, lab, "gus", sizes, repeats, edits, tag + "Q", a.node, work)
            report["alone"] = summarise(quiet, sizes)
            load = Background(base, owners, tag)
            load.start()
            try:
                busy = run_browser(base, lab, "gus", sizes, repeats, edits, tag + "L", a.node, work)
            finally:
                report["background_load"] = load.finish()
            report["with_ten_users"] = summarise(busy, sizes)
            report["page_errors"] = len(quiet["page_errors"]) + len(busy["page_errors"])
        finally:
            for live, lab_id in list(owners.values()) + [(viewer, lab)]:
                live.lab = lab_id
                live.post(f"/api/labs/{lab_id}/close")
    ref = next(r for r in report["with_ten_users"] if r["targets"] == 20)
    report["goals_at_10_users_20_targets"] = [
        {"action": m, "goal_p95_ms": g, "measured_p95_ms": ref[m]["p95"], "met": ref[m]["p95"] <= g} for m, g in GOALS.items()]
    report["finished"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    path = out / f"browser-{a.label}.json"
    path.write_text(json.dumps(report, indent=1))
    for key in ("alone", "with_ten_users"):
        for r in report[key]:
            print(key.ljust(15), str(r["targets"]).rjust(5), " ".join(f"{m.replace('_ms', '')}={r[m]['p50']}/{r[m]['p95']}" for m in METRICS))
    print(json.dumps({k: report[k] for k in ("background_load", "goals_at_10_users_20_targets", "page_errors")}, indent=1))
    return 0 if report["background_load"]["incorrect_answers"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
