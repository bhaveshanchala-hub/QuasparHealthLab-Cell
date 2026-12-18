"""Cold start and first traffic: restart the application container and send it work straight away.

    python -m hosted.bench.coldstart BASE_URL --container helios-app-1 --out DIR [--label L] [--repeats 5]

Ten synthetic researchers sign in and import a 20-target case each. The container is then restarted and the
harness measures: restart to first /healthz answer, restart to /readyz (database and evidence library
ready), and, sent the moment /healthz answers, ten simultaneous first literature searches and ten
simultaneous first case opens, followed by the same requests again once warm. Every answer is compared
with the answer recorded before the restart. Durations and counts only are written.
"""
import argparse
import json
import subprocess
import sys
import threading
import time
from pathlib import Path

import httpx

from hosted.bench.client import Live
from hosted.bench.latency import FIXTURES, QUERIES, User, digest, percentile


def spread(values):
    return {"n": len(values), "p50": round(percentile(values, .5), 1), "max": round(max(values), 1)} if values else None


def together(users, fn):
    """Run fn(user) for every user at the same moment; return (durations ms, wrong answers, failures)."""
    go, out, lock = threading.Barrier(len(users)), [], threading.Lock()

    def work(user):
        go.wait()
        started = time.perf_counter()
        try:
            ok, right = fn(user)
        except Exception:
            ok, right = False, True
        with lock:
            out.append(((time.perf_counter() - started) * 1000, ok, right))
    threads = [threading.Thread(target=work, args=(u,)) for u in users]
    [t.start() for t in threads]
    [t.join() for t in threads]
    return [o[0] for o in out], sum(not o[2] for o in out), sum(not o[1] for o in out)


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m hosted.bench.coldstart", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("base")
    p.add_argument("--container", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--label", default="run")
    p.add_argument("--repeats", type=int, default=5)
    a = p.parse_args(argv)
    base, tag = a.base.rstrip("/"), format(int(time.time()) % 46656, "x").upper()
    owners = {}
    for fixture in FIXTURES[:5]:
        live = Live(base).sign_in(fixture)
        owners[fixture] = (live, live.make_lab(f"Cold start {tag} {fixture}"))
    users = [User(base, i + 1, FIXTURES[i % 5], owners[FIXTURES[i % 5]][1], tag + "C") for i in range(10)]
    rounds = []
    try:
        for i, u in enumerate(users):
            u.new_case()
            u.question = QUERIES[(i * 13) % len(QUERIES)]
            u.answer = digest(u.live.post(u.live.case(u.case_id, "/studio-ask"),
                                          {"kind": "support", "question": u.question}).json())

        def search(u):
            r = u.live.post(u.live.case(u.case_id, "/studio-ask"), {"kind": "support", "question": u.question})
            return r.status_code == 200, r.status_code != 200 or digest(r.json()) == u.answer

        def opened(u):
            r = u.live.get(u.live.case(u.case_id))
            return r.status_code == 200, r.status_code != 200 or digest(r.json()["rows"]) == u.rows

        probe = httpx.Client(base_url=base, trust_env=False, timeout=2)
        for _ in range(a.repeats):
            started = time.perf_counter()
            subprocess.run(["docker", "restart", "-t", "10", a.container], check=True, capture_output=True)
            restarted = time.perf_counter()
            healthy = None
            while healthy is None:
                try:
                    if probe.get("/healthz").status_code == 200:
                        healthy = time.perf_counter()
                except httpx.HTTPError:
                    time.sleep(0.02)
            first_search, wrong_s, failed_s = together(users, search)
            first_open, wrong_o, failed_o = together(users, opened)
            ready = None
            while ready is None:
                try:
                    if probe.get("/readyz").status_code == 200:
                        ready = time.perf_counter()
                except httpx.HTTPError:
                    time.sleep(0.02)
            warm_search, wrong_w, failed_w = together(users, search)
            warm_open, wrong_v, failed_v = together(users, opened)
            rounds.append({
                "stop_and_start_container_ms": round((restarted - started) * 1000, 1),
                "start_to_healthz_ms": round((healthy - restarted) * 1000, 1),
                "start_to_readyz_ms": round((ready - restarted) * 1000, 1),
                "ten_simultaneous_first_searches_ms": spread(first_search),
                "ten_simultaneous_first_opens_ms": spread(first_open),
                "ten_simultaneous_warm_searches_ms": spread(warm_search),
                "ten_simultaneous_warm_opens_ms": spread(warm_open),
                "wrong_answers": wrong_s + wrong_o + wrong_w + wrong_v,
                "failed_requests": failed_s + failed_o + failed_w + failed_v})
            print(json.dumps(rounds[-1]))
    finally:
        for u in users:
            try:
                u.drop()
            except Exception:
                pass
        for live, lab in owners.values():
            live.lab = lab
            live.post(f"/api/labs/{lab}/close", {})
    report = {"format": "helios-coldstart/1", "label": a.label, "base": base, "container": a.container,
              "note": "docker restart returns when the new process has been started; times after it are the "
                      "application's own start. Sessions and cases survive the restart: they are in the database.",
              "rounds": rounds,
              "summary": {k: spread([r[k] for r in rounds]) for k in ("start_to_healthz_ms", "start_to_readyz_ms")}
              | {k: spread([r[k]["max"] for r in rounds]) for k in ("ten_simultaneous_first_searches_ms",
                                                                    "ten_simultaneous_first_opens_ms",
                                                                    "ten_simultaneous_warm_searches_ms",
                                                                    "ten_simultaneous_warm_opens_ms")},
              "wrong_answers": sum(r["wrong_answers"] for r in rounds),
              "failed_requests": sum(r["failed_requests"] for r in rounds)}
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / f"coldstart-{a.label}.json").write_text(json.dumps(report, indent=1))
    print(json.dumps({k: report[k] for k in ("summary", "wrong_answers", "failed_requests")}, indent=1))
    return 0 if report["wrong_answers"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
