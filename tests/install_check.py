"""First-run check of the documented workspace install, standard library only.

Run it with the Python of the virtual environment you just made, from the repository folder:

    .venv/bin/python tests/install_check.py --fresh               (macOS, Linux)
    .\\.venv\\Scripts\\python.exe tests\\install_check.py --fresh    (Windows PowerShell)

It starts the workspace as the docs do (``python src/workspace.py serve``, here with a temporary work
folder and a free port), waits for the page, and opens the real Topotecan comparison the way the page
does (options first, then the view). It checks what a new researcher reads: the two cell models, the
dose, the unit, the measured values (recomputed here from the phase counts in the committed example), the
recorded held-out predictions, the pinned source link and the literature records. It checks that the page
arrives as UTF-8 (µ, −, →) on every platform, and that ``python src/workspace.py compare`` prints the same
numbers. ``--fresh`` also confirms there are no research weights, no private cache and no ChEMBL index.
It prints the seconds from launch to the page and to the first comparison, then stops the server.
"""

import json
import socket
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "compare" / "tahoe-topotecan-bt474-sw480.json"
MODELS = ("M1_drug_dose", "M2_drug_dose_composition", "M2b_slope")
WAIT_S = 180


def free_port():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def get(base, route, **query):
    url = base + route + ("?" + urllib.parse.urlencode(query) if query else "")
    with urllib.request.urlopen(url, timeout=60) as r:
        return r.status, r.headers.get("Content-Type", ""), r.read()


def recorded(example):
    """Measured change per line from the stored phase counts, and the mean recorded prediction per model."""
    out = {}
    for line in example["lines"]:
        treated = {r["sample"]: r for r in line["rows"] if not r["vehicle"]}
        changes = []
        for p in line["predictions"]:
            vehicle = [r for r in line["rows"] if r["vehicle"] and r["plate"] == p["plate"]]
            share = lambda rows: sum(int(r["S"]) + int(r["G2M"]) for r in rows) / sum(int(r["n"]) for r in rows)
            changes.append(100.0 * (share([treated[p["sample"]]]) - share(vehicle)))
        out[line["cell_line"]] = dict(name=line["cell_name"], measured=sum(changes) / len(changes),
                                      **{m: sum(p[m] for p in line["predictions"]) / len(line["predictions"]) for m in MODELS})
    return out


FRESH = "--fresh" in sys.argv


def main():
    if hasattr(sys.stdout, "reconfigure"):  # a redirected Windows console would otherwise use its code page
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    port = int(sys.argv[sys.argv.index("--port") + 1]) if "--port" in sys.argv else free_port()
    base = f"http://127.0.0.1:{port}"
    example = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    expect = recorded(example)
    problems, notes = [], []

    def check(ok, what):
        (notes if ok else problems).append(("ok    " if ok else "FAIL  ") + what)

    work = tempfile.mkdtemp(prefix="qhl-install-check-")
    started = time.perf_counter()
    server = subprocess.Popen([sys.executable, str(Path("src") / "workspace.py"), "--work-dir", work, "serve", "--port", str(port)],
                              cwd=ROOT, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    try:
        while True:
            if server.poll() is not None:
                raise SystemExit("the server stopped:\n" + server.stderr.read().decode("utf-8", "replace")[-3000:])
            try:
                status, ctype, page = get(base, "/")
                break
            except OSError:
                if time.perf_counter() - started > WAIT_S:
                    raise SystemExit(f"no page after {WAIT_S} s")
                time.sleep(0.2)
        t_page = time.perf_counter() - started
        html = page.decode("utf-8")
        check(status == 200 and "text/html" in ctype and "Compare two cell models at one dose" in html,
              "the page is served on 127.0.0.1 and holds the Compare tab")
        check("µM" in html and "−" in html and "→" in html, "the page arrives as UTF-8 (µ, −, →)")

        _, _, raw = get(base, "/api/compare/options")
        options = json.loads(raw)
        _, _, raw = get(base, "/api/compare/view")
        v = json.loads(raw)
        t_view = time.perf_counter() - started
        check("Topotecan (hydrochloride)" in json.dumps(options, ensure_ascii=False), "the drug list offers Topotecan (hydrochloride)")
        sel = v["selection"]
        check(v["drug"]["label"] == "Topotecan (hydrochloride)" and sel["endpoint"] == "cycling" and sel["dose"] == "0.5"
              and sel["dose_label"] == "0.5 µM · 24 h" and not v["synthetic"]["inputs"],
              f"the first comparison is the real Topotecan pair at {sel['dose_label']} (not synthetic)")
        cells = {c["role"]: c for c in v["cells"]}
        check(cells["A"]["id"] == "CVCL_0179" and "BT-474" in cells["A"]["label"] and cells["B"]["id"] == "CVCL_0546"
              and "SW480" in cells["B"]["label"], f"cell model A is {cells['A']['label']}, B is {cells['B']['label']}")
        check(v["endpoint"]["name"] == "RNA-defined cycling fraction" and v["endpoint"]["measured_unit"].startswith("percentage points (pp)")
              and v["endpoint"]["difference_unit"] == "pp", "the endpoint is RNA-defined cycling fraction in percentage points")
        ok, shown = True, []
        for c in cells.values():
            e = expect[c["id"]]
            ok = ok and c["measured"]["status"] == "measured" and abs(c["measured"]["value"] - e["measured"]) < 1e-9
            for m in MODELS:
                p = next(x for x in c["predictions"] if x["model"] == m)
                ok = ok and p["status"] == "predicted" and abs(p["value"] - e[m]) < 1e-9
            shown.append(f"{e['name']} {c['measured']['value']:+.3f} pp")
        diff = cells["A"]["measured"]["value"] - cells["B"]["measured"]["value"]
        ok = ok and abs(v["difference"]["measured"] - diff) < 1e-9
        check(ok, "measured values equal the stored phase counts and predictions equal the recorded ones: "
              + ", ".join(shown) + f", A − B {v['difference']['measured']:+.3f} pp")
        check([link["href"] for link in v["source"]["links"]] == [example["release"]], "the source links the pinned Tahoe-100M release")
        lit = v["literature"]
        first = next((r for r in lit.get("records", []) if r["published_measurement"]), None)
        check(lit.get("kind") == "records" and first is not None and first["assay"] and first["exposure_h"] and first["source_links"],
              f"the literature lists {len(lit.get('records', []))} records with assay, exposure and source")
        if FRESH:
            _, _, raw = get(base, "/api/state")
            models = json.loads(raw)["models"]
            chembl = (v.get("drug_evidence") or {}).get("chembl") or {}
            check(models["kind"] == "synthetic-demo" and v["source"]["stored"].startswith("committed examples")
                  and not chembl.get("available"),
                  "fresh setup: no research weights, no private cache, no ChEMBL index (the comparison needs none)")

        run = subprocess.run([sys.executable, str(Path("src") / "workspace.py"), "--work-dir", work, "compare"],
                             cwd=ROOT, capture_output=True)
        cli = json.loads(run.stdout) if run.returncode == 0 else None
        check(cli is not None and [c["measured"]["value"] for c in cli["cells"]] == [c["measured"]["value"] for c in v["cells"]]
              and cli["difference"] == v["difference"], "python src/workspace.py compare prints the same numbers")
    finally:
        server.terminate()
        try:
            server.wait(timeout=20)
        except subprocess.TimeoutExpired:
            server.kill()
    for line in notes + problems:
        print(line)
    print(f"Python {sys.version.split()[0]} on {sys.platform}; page after {t_page:.1f} s; "
          f"first comparison after {t_view:.1f} s from launch.")
    print(f"{len(notes)} checks passed, {len(problems)} failed.")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
