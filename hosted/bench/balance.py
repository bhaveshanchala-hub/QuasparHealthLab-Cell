"""How evenly do the web worker processes share ten researchers' connections?

    python -m hosted.bench.balance BASE_URL --container helios-app-1 --out DIR [--label L] [--rounds 12]

The service runs two worker processes behind one listening socket. Each researcher (or each connection the
edge proxy keeps open) stays with the process that accepted it. This check opens ten keep-alive connections,
uses them together, and reads how much CPU time each worker process spent, which shows how the ten were
shared. Two patterns: all ten opened at once, and opened one after another while the service is idle.

It exists because ten-user timings of one image differed between runs by up to a factor of two, and this is
the cause. CPU seconds and durations only are written; requests go to the public status route.
"""
import argparse
import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import httpx

USERS, EACH = 10, 150
TICK = os.sysconf("SC_CLK_TCK")


def worker_pids(container):
    out = subprocess.run(["docker", "top", container, "-eo", "pid,args"], capture_output=True, text=True, check=True)
    return [int(line.split(None, 1)[0]) for line in out.stdout.splitlines()[1:] if "spawn_main" in line]


def cpu_seconds(pid):
    fields = Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
    return (int(fields[11]) + int(fields[12])) / TICK


def one_round(base, pids, one_at_a_time):
    clients = [httpx.Client(base_url=base, trust_env=False) for _ in range(USERS)]
    try:
        if one_at_a_time:
            for client in clients:
                client.get("/healthz")
                time.sleep(0.05)
        before = {p: cpu_seconds(p) for p in pids}
        barrier = threading.Barrier(USERS)
        failed = []

        def use(client):
            barrier.wait()
            for _ in range(EACH):
                if client.get("/api/public/status").status_code != 200:
                    failed.append(1)
        threads = [threading.Thread(target=use, args=(c,)) for c in clients]
        start = time.perf_counter()
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        wall = time.perf_counter() - start
        used = [round(cpu_seconds(p) - before[p], 2) for p in pids]
    finally:
        for client in clients:
            client.close()
    total = sum(used) or 1.0
    return {"wall_seconds": round(wall, 2), "cpu_seconds_per_worker": used,
            "smaller_share": round(min(used) / total, 2), "failed_requests": len(failed)}


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("base")
    p.add_argument("--container", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--label", default="run")
    p.add_argument("--rounds", type=int, default=12)
    a = p.parse_args(argv)
    pids = worker_pids(a.container)
    if len(pids) < 2:
        raise SystemExit("this check needs at least two worker processes (HELIOS_WEB_WORKERS)")
    report = {"format": "helios-worker-balance/1", "label": a.label, "base": a.base.rstrip("/"),
              "started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "worker_processes": len(pids),
              "connections": USERS, "requests_per_connection": EACH, "patterns": {}}
    for name, sequential in (("opened_together", False), ("opened_one_at_a_time", True)):
        rounds = []
        for _ in range(a.rounds):
            rounds.append(one_round(a.base.rstrip("/"), pids, sequential))
            time.sleep(6.5 if not sequential else 1.0)     # past the 5 s keep-alive: the next round reconnects
        shares = sorted(r["smaller_share"] for r in rounds)
        walls = [r["wall_seconds"] for r in rounds]
        report["patterns"][name] = {
            "rounds": rounds, "smaller_share_min": shares[0], "smaller_share_median": shares[len(shares) // 2],
            "smaller_share_max": shares[-1], "rounds_with_one_worker_under_a_quarter": sum(s < 0.25 for s in shares),
            "wall_seconds_fastest": min(walls), "wall_seconds_slowest": max(walls),
            "failed_requests": sum(r["failed_requests"] for r in rounds)}
    report["note"] = ("smaller_share is the less-used worker's part of the CPU time: 0.5 is an even split, 0 means "
                      "one process did everything. The client shares this machine with the service.")
    report["finished"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / f"worker-balance-{a.label}.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    print(json.dumps({k: {m: v for m, v in d.items() if m != "rounds"} for k, d in report["patterns"].items()}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
