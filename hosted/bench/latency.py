"""Latency and correctness-under-load harness for a running development instance. Synthetic data only.

    python -m hosted.bench.latency BASE_URL --out DIR [--quick] [--containers helios-app-1,helios-db-1]

It needs the development sign-in fixture and a raised request-rate limit (HELIOS_RATE_PER_MINUTE), so it
cannot run against production. Every case and workspace it creates is removed again.

What it measures, per endpoint and load level: client-side latency (p50, p95, p99, mean, max),
throughput, every non-success status, and the server's own Server-Timing breakdown (thread queue,
connection pool, SQL, engine and checks, response writing). What it verifies on every single response:
the case belongs to the caller, its rows are exactly the rows that caller imported, a save returns the
next revision, and a literature answer equals the answer computed alone before any load. A mismatch is
counted as an incorrect answer, never as a slow one. It writes raw per-request durations and a summary;
no request or response body is written anywhere.
"""
import argparse
import hashlib
import json
import os
import platform
import random
import statistics
import subprocess
import sys
import threading
import time
from pathlib import Path

from hosted.bench.client import Live
from hosted.synthetic import candidates_csv

FIXTURES = ("ada", "ben", "chen", "dana", "fay", "gus")
SUBJECTS = ("peptide display on HLA", "predicted binding affinity", "tumor RNA expression", "clonal mutations",
            "T cell recognition before vaccination", "IFN-gamma ELISPOT responses", "CD8 T cell responses",
            "CD4 T cell responses", "HLA loss of heterozygosity", "antigen presentation by tumor cells",
            "mass spectrometry immunopeptidomics", "binding stability", "self-similarity of a neoantigen",
            "frameshift neoantigens", "shared driver mutations", "low tumor mutational burden")
FRAMES = ("Does {} predict vaccine-induced T cell responses?", "What is the evidence that {} matters for a "
          "personalized cancer vaccine?", "How reliable is {} for choosing vaccine targets?",
          "Is {} associated with recognition of the tumor?", "When does {} fail to predict immunogenicity?",
          "What are the limitations of {} in melanoma?", "Does {} change after checkpoint therapy?",
          "How is {} measured and what does a negative result mean?")
QUERIES = [frame.format(subject) for subject in SUBJECTS for frame in FRAMES]       # 128 distinct questions
PARTS = ("recv", "queue", "pool", "db", "work", "write", "total")
GOALS = {"open": 300, "search": 300, "save": 500}                                 # p95 ms at 10 users, 20 targets


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()


def percentile(values, q):
    if not values:
        return None
    ordered = sorted(values)
    k = (len(ordered) - 1) * q
    lo, hi = int(k), min(int(k) + 1, len(ordered) - 1)
    return ordered[lo] + (ordered[hi] - ordered[lo]) * (k - lo)


def summarise(samples, wall):
    ok = [s for s in samples if s["status"] == 200]
    ms = [s["ms"] for s in ok]
    out = {"n": len(samples), "ok": len(ok), "wall_seconds": round(wall, 3),
           "throughput_per_second": round(len(ok) / wall, 2) if wall else None,
           "statuses": {str(k): sum(1 for s in samples if s["status"] == k) for k in sorted({s["status"] for s in samples})},
           "incorrect": sum(1 for s in samples if s.get("incorrect")),
           "ms": {k: round(v, 2) if v is not None else None for k, v in (
               ("p50", percentile(ms, 0.50)), ("p95", percentile(ms, 0.95)), ("p99", percentile(ms, 0.99)),
               ("mean", statistics.fmean(ms) if ms else None), ("max", max(ms) if ms else None))}}
    server = {}
    for part in PARTS:
        values = [s["server"][part] for s in ok if s.get("server") and part in s["server"]]
        if values:
            server[part] = {"p50": round(percentile(values, 0.5), 2), "p95": round(percentile(values, 0.95), 2)}
    out["server_ms"] = server
    totals = [s["ms"] - s["server"]["total"] for s in ok if s.get("server") and "total" in s["server"]]
    if totals:
        out["outside_server_ms"] = {"p50": round(percentile(totals, 0.5), 2), "p95": round(percentile(totals, 0.95), 2),
                                    "note": "client time minus server total: loopback network, HTTP framing, client JSON"}
    return out


def timing(response):
    out = {}
    for item in response.headers.get("server-timing", "").split(","):
        name, _, value = item.strip().partition(";dur=")
        if value:
            out[name] = float(value)
    return out


class Sampler(threading.Thread):
    """CPU and memory of the named containers, sampled from the container runtime. Numbers only."""

    def __init__(self, names):
        super().__init__(daemon=True)
        self.names, self.rows, self.stop = names, [], threading.Event()

    def run(self):
        while self.names and not self.stop.is_set():
            try:
                done = subprocess.run(["docker", "stats", "--no-stream", "--format", "{{.Name}}|{{.CPUPerc}}|{{.MemUsage}}"]
                                      + list(self.names), capture_output=True, text=True, timeout=15)
            except Exception:
                return
            for line in done.stdout.splitlines():
                name, cpu, mem = line.split("|")
                used = mem.split("/")[0].strip()
                scale = {"KiB": 1 / 1024, "MiB": 1, "GiB": 1024}.get(used[-3:], 1)
                self.rows.append((time.time(), name, float(cpu.rstrip("%")), float(used[:-3]) * scale))
            self.stop.wait(1.0)

    def window(self, start, end):
        out = {}
        for name in self.names:
            rows = [r for r in self.rows if r[1] == name and start <= r[0] <= end]
            if rows:
                out[name] = {"samples": len(rows), "cpu_percent_mean": round(statistics.fmean(r[2] for r in rows), 1),
                             "cpu_percent_max": round(max(r[2] for r in rows), 1),
                             "memory_mib_max": round(max(r[3] for r in rows), 1)}
        return out


class User:
    """One simulated researcher: their own session, their own case in a lab."""

    def __init__(self, base, index, fixture, lab, tag):
        self.index, self.tag = index, tag
        self.live = Live(base).sign_in(fixture)
        self.live.lab = lab
        self.rng = random.Random(1000 + index)
        self.serial = 0
        self.case_id = self.rows = self.basis = self.ids = None
        self.revision = 0

    def patient(self):
        self.serial += 1
        return f"SYNTH-L{self.tag}U{self.index}N{self.serial}"

    def new_case(self, n=20):
        patient = self.patient()
        r = self.live.import_case(candidates_csv(n, patient=patient, seed=self.index * 1000 + self.serial))
        if r.status_code != 200:
            raise RuntimeError(f"setup import failed: {r.status_code}")
        data = r.json()
        self.adopt(data, patient)
        return data

    def adopt(self, data, patient):
        self.case_id, self.patient_code = data["view"]["meta"]["case_id"], patient
        self.rows, self.basis = digest(data["rows"]), data["basis"]
        self.ids = [row["id"] for row in data["rows"]]
        self.revision, self.last = 0, None

    def drop(self):
        if self.case_id:
            self.live.post(self.live.case(self.case_id, "/delete"))
            self.case_id = None


def call(fn):
    started = time.perf_counter()
    response = fn()
    return response, (time.perf_counter() - started) * 1000


def op_open(user, ref):
    r, ms = call(lambda: user.live.get(user.live.case(user.case_id)))
    bad = False
    if r.status_code == 200:
        data = r.json()
        bad = data["view"]["meta"]["patient"] != user.patient_code or digest(data["rows"]) != user.rows \
            or len(data["drafts"]) != user.revision
    return r, ms, bad


def op_search(user, ref):
    q = user.rng.randrange(len(QUERIES))
    r, ms = call(lambda: user.live.post(user.live.case(user.case_id, "/studio-ask"),
                                        {"kind": "support", "question": QUERIES[q]}))
    return r, ms, r.status_code == 200 and digest(r.json()) != ref[q]


def op_save(user, ref):
    if user.revision >= 20:              # keep the case a 20-target case with a short history, as in normal use
        user.drop()
        user.new_case()
    ids = user.rng.sample(user.ids, user.rng.randint(1, 5))
    r, ms = call(lambda: user.live.post(user.live.case(user.case_id, "/studio-drafts"), {
        "basis": user.basis, "ids": ids, "revision": user.revision, "name": "Draft", "note": ""}))
    bad = False
    if r.status_code == 200:
        body = r.json()
        bad = body["revision"] != user.revision + 1 or body["ids"] != ids
        user.revision += 1
        user.last = ids
    return r, ms, bad


def op_export(user, ref):
    r, ms = call(lambda: user.live.get(user.live.case(user.case_id, "/record")))
    bad = False
    if r.status_code == 200:
        body = r.json()
        bad = len(body["drafts"]) != user.revision or user.patient_code not in r.text
    return r, ms, bad


def op_import(user, ref):
    patient = user.patient()
    text = candidates_csv(20, patient=patient, seed=user.index * 1000 + user.serial)
    r, ms = call(lambda: user.live.import_case(text))
    bad = False
    if r.status_code == 200:
        data = r.json()
        bad = data["view"]["meta"]["patient"] != patient or len(data["rows"]) != 20
        user.live.post(f"{user.live.root()}/vaccine-cases/{data['view']['meta']['case_id']}/delete")
    return r, ms, bad


OPS = {"open": op_open, "search": op_search, "save": op_save, "export": op_export, "import": op_import}


def run_phase(users, op, total, ref):
    """``total`` operations shared by the given users, each on its own thread."""
    samples, lock, left = [], threading.Lock(), [total]

    def work(user):
        while True:
            with lock:
                if left[0] <= 0:
                    return
                left[0] -= 1
            try:
                r, ms, bad = OPS[op](user, ref)
                row = {"ms": ms, "status": r.status_code, "server": timing(r), "incorrect": bool(bad)}
            except Exception as error:                        # a transport failure is an error, not a latency
                row = {"ms": None, "status": type(error).__name__, "server": {}, "incorrect": False}
            with lock:
                samples.append(row)

    threads = [threading.Thread(target=work, args=(u,)) for u in users]
    started_wall, started = time.time(), time.perf_counter()
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    wall = time.perf_counter() - started
    for s in samples:
        if s["ms"] is None:
            s["ms"] = 0.0
    return samples, wall, started_wall


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m hosted.bench.latency", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("base")
    p.add_argument("--out", required=True)
    p.add_argument("--quick", action="store_true", help="a short run to check the harness itself")
    p.add_argument("--containers", default="", help="container names to sample CPU and memory from")
    p.add_argument("--label", default="run")
    a = p.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    base, tag = a.base.rstrip("/"), format(int(time.time()) % 46656, "x").upper()
    warm_ops = 60 if a.quick else 1000
    levels = (1, 10) if a.quick else (1, 10, 50)
    sampler = Sampler([n for n in a.containers.split(",") if n])
    sampler.start()

    owners = {}
    for fixture in FIXTURES:
        live = Live(base).sign_in(fixture)
        owners[fixture] = (live, live.make_lab(f"Latency {tag} {fixture}"))
    report = {"format": "helios-latency/1", "label": a.label, "base": base, "started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
              "machine": {"cpus": os.cpu_count(), "platform": platform.platform(), "python": platform.python_version(),
                          "note": "the load generator and the service share this machine"},
              "reference_case_targets": 20, "queries": len(QUERIES), "phases": [], "sizes": [], "refused": []}
    raw = {}
    try:
        # Reference answers, computed alone before any load. Every later answer must equal these.
        probe = User(base, 0, "ada", owners["ada"][1], tag)
        probe.new_case()
        cold = []
        ref = {}
        for i, question in enumerate(QUERIES):
            r, ms = call(lambda: probe.live.post(probe.live.case(probe.case_id, "/studio-ask"),
                                                 {"kind": "support", "question": question}))
            assert r.status_code == 200, r.status_code
            ref[i] = digest(r.json())
            cold.append({"ms": ms, "status": 200, "server": timing(r), "incorrect": False})
        report["first_pass_over_queries"] = dict(summarise(cold, sum(c["ms"] for c in cold) / 1000),
                                                 first_request_ms=round(cold[0]["ms"], 2))
        again = [digest(probe.live.post(probe.live.case(probe.case_id, "/studio-ask"),
                                        {"kind": "support", "question": q}).json()) for q in QUERIES[:16]]
        report["search_is_deterministic"] = again == [ref[i] for i in range(16)]
        probe.drop()

        users = []
        for index in range(max(levels)):
            fixture = FIXTURES[index % len(FIXTURES)]
            user = User(base, index + 1, fixture, owners[fixture][1], tag)
            user.new_case()
            users.append(user)
        for level in levels:
            active = users[:level]
            for op in ("open", "search", "save", "export", "import"):
                count = warm_ops if level != 1 else max(60, warm_ops // 5)
                for user in active:                                       # warm: one untimed pass each
                    OPS[op](user, ref) if op != "import" else None
                samples, wall, wall_start = run_phase(active, op, count, ref)
                summary = summarise(samples, wall)
                summary.update({"endpoint": op, "concurrent_users": level,
                                "containers": sampler.window(wall_start, wall_start + wall)})
                expected = {"200"} | ({"429"} if op == "import" else set())
                summary["unexpected_errors"] = sum(n for s, n in summary["statuses"].items() if s not in expected)
                report["phases"].append(summary)
                raw[f"{op}@{level}"] = [round(s["ms"], 3) for s in samples if s["status"] == 200]
                print(f"{op:7s} users={level:<3d} n={summary['n']:<5d} p50={summary['ms']['p50']} p95={summary['ms']['p95']} "
                      f"p99={summary['ms']['p99']} thr={summary['throughput_per_second']}/s statuses={summary['statuses']} "
                      f"incorrect={summary['incorrect']}", flush=True)
        # After all load: every case still holds exactly what its owner saved last.
        stale = 0
        for user in users:
            data = user.live.get(user.live.case(user.case_id)).json()
            if digest(data["rows"]) != user.rows or len(data["drafts"]) != user.revision or (
                    user.revision and data["drafts"][-1]["ids"] != user.last):
                stale += 1
        report["cases_wrong_after_load"] = stale
        for user in users:
            user.drop()

        # Case size, one user: 20, 200 and 1,000 targets, then the first size that is refused.
        solo = User(base, 900, "gus", owners["gus"][1], tag)
        reps = 5 if a.quick else 20
        for n in (20, 200, 1000):
            rows = {k: [] for k in ("import", "open_first", "open", "save", "export")}
            for rep in range(reps if n < 1000 else max(3, reps // 4)):
                patient = solo.patient()
                text = candidates_csv(n, patient=patient, seed=n + rep)
                r, ms = call(lambda: solo.live.import_case(text))
                assert r.status_code == 200, (n, r.status_code)
                data = r.json()
                assert len(data["rows"]) == n
                solo.adopt(data, patient)
                rows["import"].append({"ms": ms, "status": 200, "server": timing(r)})
                # First open after an import recomputes the view; later opens reuse it until the case changes.
                solo.live.post(solo.live.case(solo.case_id, "/studio-drafts"), {
                    "basis": solo.basis, "ids": solo.ids[:3], "revision": 0, "name": "Draft", "note": ""})
                solo.revision = 1
                for key, times in (("open_first", 1), ("open", 3)):
                    for _ in range(times):
                        r, ms, bad = op_open(solo, ref)
                        rows[key].append({"ms": ms, "status": r.status_code, "server": timing(r), "incorrect": bad})
                r, ms, bad = op_save(solo, ref)
                rows["save"].append({"ms": ms, "status": r.status_code, "server": timing(r), "incorrect": bad})
                r, ms, bad = op_export(solo, ref)
                rows["export"].append({"ms": ms, "status": r.status_code, "server": timing(r), "incorrect": bad})
                solo.drop()
            for key, samples in rows.items():
                summary = summarise(samples, sum(s["ms"] for s in samples) / 1000)
                summary.update({"endpoint": key, "targets": n, "upload_bytes": len(text)})
                report["sizes"].append(summary)
                print(f"size {n:<5d} {key:10s} n={summary['n']:<3d} p50={summary['ms']['p50']} p95={summary['ms']['p95']} "
                      f"statuses={summary['statuses']}", flush=True)
        for n, why in ((1001, "one target over the documented limit"), (5000, "five times the limit")):
            text = candidates_csv(n, patient=solo.patient(), seed=n)
            r, ms = call(lambda: solo.live.import_case(text))
            report["refused"].append({"targets": n, "why": why, "status": r.status_code, "ms": round(ms, 2),
                                      "stored": r.status_code == 200})
        text = "candidate_id,patient,specimen\n" + "x" * (6 * 1024 * 1024)
        r, ms = call(lambda: solo.live.import_case(text))
        report["refused"].append({"upload_bytes": len(text), "why": "larger than the request limit", "status": r.status_code,
                                  "ms": round(ms, 2), "stored": r.status_code == 200})
        left = solo.live.get(solo.live.root() + "/vaccine-cases").json()["cases"]
        report["cases_left_by_refused_uploads"] = len(left)
    finally:
        sampler.stop.set()
        for live, lab in owners.values():
            try:
                for case in live.http.get(f"/api/labs/{lab}/vaccine-cases").json().get("cases", []):
                    live.lab = lab
                    live.post(live.case(case["case_id"], "/delete"))
                live.post(f"/api/labs/{lab}/close", {})
            except Exception:
                pass

    ten = {s["endpoint"]: s for s in report["phases"] if s["concurrent_users"] == 10}
    report["goals_at_10_users_20_targets"] = [
        {"endpoint": name, "goal_p95_ms": goal, "measured_p95_ms": ten[name]["ms"]["p95"],
         "met": ten[name]["ms"]["p95"] is not None and ten[name]["ms"]["p95"] <= goal} for name, goal in GOALS.items() if name in ten]
    total = sum(s["n"] for s in report["phases"])
    unexpected = sum(s["unexpected_errors"] for s in report["phases"])
    report["totals"] = {"requests": total, "unexpected_errors": unexpected,
                        "unexpected_error_rate": round(unexpected / total, 5) if total else None,
                        "backpressure_429": sum(s["statuses"].get("429", 0) for s in report["phases"]),
                        "incorrect_answers": sum(s["incorrect"] for s in report["phases"]) + report.get("cases_wrong_after_load", 0)}
    report["finished"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    (out / f"latency-{a.label}.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    (out / f"latency-{a.label}-raw.json").write_text(json.dumps({"format": "helios-latency-raw/1", "unit": "ms",
                                                              "successful_requests": raw}), encoding="utf-8")
    print(json.dumps({"goals": report["goals_at_10_users_20_targets"], "totals": report["totals"]}, indent=1))
    return 0 if report["totals"]["incorrect_answers"] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
