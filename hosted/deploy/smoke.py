"""End-to-end check of a running instance, over HTTP, with synthetic data only.

    python -m hosted.deploy.smoke http://127.0.0.1:8080
    python -m hosted.deploy.smoke --public https://helios.example.org
    python -m hosted.deploy.smoke --sites helioslab.bio

The first form walks the three paths a researcher can take on the hosted service: the public demo with no
account, and two private labs that use the same local identifiers. It needs the development sign-in
fixture, so it cannot run against production. Every case it creates is deleted again.

The second form is for a production address. It signs nobody in and creates no account: it checks the
transport (HTTPS, the redirect from plain HTTP, the security headers, cookie flags), that the instance
reports itself as production with no development fixture, what the four gates say, the research
workspace at the root (plain files that match their manifest, both new views in the build, and no way to
send it anything), and then walks the sample tour under /demo as a visitor and clears it. `--ca FILE` trusts a private certificate authority, for
a rehearsal that is not on the public internet.

The third form is for the four-name layout. Given the website's name it checks the website, the
documentation name, the status-only name and the redirects between them, then runs the second form
against the Studio at app.<name>. `--resolve-to ADDRESS` makes this process look those names up as
ADDRESS, for a rehearsal on one machine before any DNS record exists; it changes nothing outside this
process.

Exit code 0 means every step held.
"""
import hashlib
import io
import json
import sys
import zipfile

from hosted.bench.client import Live
from hosted.synthetic import candidates_csv, outcomes_csv

STEPS = []


def step(name, ok, detail=""):
    STEPS.append({"step": name, "ok": bool(ok), "detail": detail})
    return ok


def workspace(base, verify=True):
    """The research workspace at the root. A researcher's records are read by the engine in their browser,
    so what can be checked from outside is that the server hands over exactly the listed files, that the
    build holds both new views, and that there is nowhere to send a record."""
    visitor = Live(base, verify=verify)
    home = visitor.get("/")
    words = ("Open my data", "Download template", "Try a sample")
    places = [home.text.find(w) for w in words]
    step("workspace: the root is the research workspace, with its three starting actions in order",
         home.status_code == 200 and -1 not in places and places == sorted(places)
         and "/workspace/workspace.js" in home.text, str(home.status_code))
    step("workspace: the page carries no inline script and no visitor state",
         "HELIOS_HOST=" not in home.text and "<script>" not in home.text and "set-cookie" not in home.headers)
    policy = {part.split()[0]: part.split()[1:] for part in
              home.headers.get("content-security-policy", "").split("; ") if part.split()}
    step("workspace: the content policy allows this site's own files and nothing else",
         policy.get("default-src") == ["'none'"] and policy.get("script-src") == ["'self'", "'wasm-unsafe-eval'"]
         and policy.get("connect-src") == ["'self'"] and policy.get("form-action") == ["'none'"]
         and policy.get("frame-ancestors") == ["'none'"]
         and not any(w.startswith("http") or w in ("*", "'unsafe-eval'") for ws in policy.values() for w in ws),
         home.headers.get("content-security-policy", "")[:200])
    listed = visitor.get("/workspace/manifest.json")
    files = listed.json().get("files", {}) if listed.status_code == 200 else {}
    bodies, wrong = {}, []
    for name, entry in files.items():
        got = visitor.get("/" if name == "index.html" else "/workspace/" + name)
        bodies[name] = got.content
        if (got.status_code != 200 or hashlib.sha256(got.content).hexdigest() != entry["sha256"]
                or "set-cookie" in got.headers or got.headers.get("x-content-type-options") != "nosniff"):
            wrong.append(name)
    step("workspace: every file in the manifest is served exactly as listed, with no cookie",
         len(files) > 12 and not wrong, f"{len(files)} files" + (", wrong: " + ", ".join(wrong) if wrong else ""))
    wasm = [n for n in files if n.endswith(".wasm")]
    step("workspace: the engine runtime is served as WebAssembly",
         bool(wasm) and visitor.get("/workspace/" + wasm[0]).headers.get("content-type") == "application/wasm")
    try:
        with zipfile.ZipFile(io.BytesIO(bodies.get("engine.zip", b""))) as archive:
            engine = {n: archive.read(n).decode("utf-8", "replace") for n in archive.namelist() if n.endswith(".py")}
    except zipfile.BadZipFile:
        engine = {}
    maps, page = engine.get("src/sample_map.py", ""), bodies.get("sample-map.js", b"").decode("utf-8", "replace")
    overlay = bodies.get("workspace.js", b"").decode("utf-8", "replace")
    step("workspace: the build holds the Sample Map, evidence revisions and the What changed? view",
         "src/studio_local.py" in engine and "src/studio_intake.py" in engine
         and "def revise(" in maps and "def changes(" in maps and "example-revision" in page
         and "What changed?" in page and "whatChanged" in overlay and "sampleMap" in overlay,
         f"{len(engine)} engine modules")
    step("workspace: the engine in the build has nothing of the server in it",
         bool(engine) and not [n for n in engine if "hosted" in n])
    frame = visitor.get("/workspace/sample-map.html").headers.get("content-security-policy", "")
    step("workspace: its Sample Map frame may connect to nothing", "connect-src 'none'" in frame, frame[:120])
    marker = {"files": [{"name": "candidates.csv", "text": "candidate_id,patient\nSMOKE-1,SMOKE-P\n"}]}
    sent = {path: visitor.post(path, marker).status_code for path in
            ("/", "/workspace/engine.zip", "/workspace/import", "/workspace", "/api/vaccine-cases/studio-import",
             "/api/sample-map/import")}
    step("workspace: there is no address that accepts a record", all(code in (404, 405) for code in sent.values()),
         json.dumps(sent))
    step("workspace: the notices for the browser runtime are served with it",
         b"Pyodide" in bodies.get("THIRD-PARTY-NOTICES.txt", b"") and b"NumPy" in bodies.get("THIRD-PARTY-NOTICES.txt", b""))
    visitor.close()


def demo(base, verify=True):
    """The public paths: pages, status, and the sample tour as one visitor, with a second looking on."""
    visitor, other = Live(base, verify=verify), Live(base, verify=verify)
    step("health", visitor.get("/healthz").status_code == 200)
    ready = visitor.get("/readyz")
    step("ready, with the evidence library loaded and the workspace built",
         ready.status_code == 200 and ready.json().get("library") is True and ready.json().get("workspace") is True,
         json.dumps(ready.json()) if ready.status_code == 200 else str(ready.status_code))
    workspace(base, verify)
    home = visitor.get("/demo")
    step("tour page at /demo", home.status_code == 200 and "content-security-policy" in home.headers
         and "'unsafe-eval'" not in home.headers["content-security-policy"], str(home.status_code))
    links = json.loads(home.text.split("window.HELIOS_HOST=", 1)[1].split(";</script>", 1)[0])["links"]
    broken = [k for k, v in links.items() if visitor.get(v).status_code != 200]
    step("every link on the page answers", not broken, ", ".join(broken))
    status = visitor.get("/api/public/status").json()
    step("public status reports the ranking in use", "ranking" in json.dumps(status), json.dumps(status)[:160])

    # 1. Public demo: no account, private to the visitor.
    opened = visitor.post("/api/demo/vaccine-cases/open-demo")
    step("demo: sample case opens with no account", opened.status_code == 200, str(opened.status_code))
    case_id = opened.json()["meta"]["case_id"]
    view = visitor.get(visitor.case(case_id)).json()
    step("demo: rows and synthetic label", bool(view["rows"]) and view["view"]["meta"]["synthetic"])
    step("demo: no learned model is claimed", view["ordering"]["model_used"] is False)
    saved = visitor.post(visitor.case(case_id, "/studio-drafts"), {
        "basis": view["basis"], "ids": view["ordering"]["starting_set"][:2], "revision": 0, "name": "Mine", "note": ""})
    step("demo: a draft saves", saved.status_code == 200, str(saved.status_code))
    asked = visitor.post(visitor.case(case_id, "/studio-ask"), {
        "kind": "support", "question": "Does peptide display on HLA predict T cell recognition?"})
    step("demo: a literature question answers", asked.status_code == 200, str(asked.status_code))
    # Intake: the tour takes files that are synthetic by construction and refuses everything else, whole.
    own = visitor.post("/api/demo/vaccine-cases/studio-import",
                       {"files": [{"name": "candidates.csv", "text": candidates_csv(6, patient="PT-0417", specimen="BX-2",
                                                                                   prefix="N-")}]})
    step("demo: a file with a researcher's own identifiers is refused", own.status_code == 422, str(own.status_code))
    fictional = visitor.post("/api/demo/vaccine-cases/studio-import",
                             {"files": [{"name": "candidates.csv", "text": candidates_csv(6, patient="SYNTH-SMOKE")}]})
    step("demo: a synthetic file opens", fictional.status_code == 200, str(fictional.status_code))
    step("demo: the refused file left nothing behind", len(visitor.get("/api/demo/vaccine-cases").json()["cases"]) == 2)
    # The tour's Sample Map: the built-in example and its revision, and What changed? between them.
    step("demo: the Sample Map page", visitor.get("/demo/sample-map").status_code == 200)
    first, second = visitor.post("/api/demo/sample-map/example"), visitor.post("/api/demo/sample-map/example-revision")
    both = first.status_code == 200 and second.status_code == 200
    step("demo: the example map and its revision open", both, f"{first.status_code} {second.status_code}")
    if both:
        one, two = first.json(), second.json()
        ids = [t["id"] for t in two["targets"][:3]]
        asked = {"against": one["map_id"], "ids": ids, "modality": 1}
        changed = visitor.post(f"/api/demo/sample-map/{two['map_id']}/changes", asked)
        report = visitor.post(f"/api/demo/sample-map/{two['map_id']}/export", dict(asked, format="changes"))
        step("demo: What changed? compares the two revisions and exports a report",
             changed.status_code == 200 and changed.json().get("comparison") == "What changed?"
             and report.status_code == 200 and "What changed?" in report.json().get("text", ""),
             f"{changed.status_code} {report.status_code}")
        step("demo: the earlier revision is kept", visitor.get(f"/api/demo/sample-map/{one['map_id']}").status_code == 200)
        refused = [visitor.post("/api/demo/sample-map/import", {"name": "own.csv", "text": "candidate_id\nN-1\n"}),
                   visitor.post("/api/demo/sample-map/link", {"crosswalk": "x", "cases": ["a", "b"]}),
                   visitor.post(f"/api/demo/sample-map/{two['map_id']}/revise", {"name": "own.csv", "text": "x"})]
        step("demo: the Sample Map takes no file and links no case",
             all(r.status_code == 409 for r in refused), " ".join(str(r.status_code) for r in refused))
        step("demo: a second visitor has no map, even knowing its name",
             other.get("/api/demo/sample-map").json()["maps"] == []
             and other.get(f"/api/demo/sample-map/{two['map_id']}").status_code != 200)
    step("demo: a second visitor sees none of it", other.get("/api/demo/vaccine-cases").json()["cases"] == []
         and other.get(f"/api/demo/vaccine-cases/{case_id}/studio").status_code != 200)
    step("demo: a visitor cannot reach lab routes",
         visitor.get("/api/me").status_code == 401 and visitor.post("/api/labs", {"name": "x"}).status_code in (401, 403))
    visitor.post("/api/demo/reset")
    step("demo: reset empties the sandbox, cases and maps", visitor.get("/api/demo/vaccine-cases").json()["cases"] == []
         and visitor.get("/api/demo/sample-map").json()["maps"] == [])
    return status, opened


def production(base, verify=True):
    """What must be true of a production address before anyone is told about it."""
    import httpx
    step("address is HTTPS", base.startswith("https://"), base)
    status, opened = demo(base, verify)
    facts = status["deployment"]
    step("reports itself as production", facts["env"] == "production", facts["env"])
    gates = facts["gates"]
    step("public demonstration gate is on", gates["public_demo"] == "on", json.dumps(gates))
    step("the four gates are all reported", set(gates) >= {"public_demo", "real_data", "contributions", "model_promotion"},
         json.dumps(gates))
    visitor = Live(base, verify=verify)
    home = visitor.get("/")
    step("HSTS and the page's own security headers", "max-age=" in home.headers.get("strict-transport-security", "")
         and "default-src 'none'" in home.headers.get("content-security-policy", "")
         and home.headers.get("x-content-type-options") == "nosniff")
    cookies = opened.headers.get_list("set-cookie")
    step("demonstration cookie is Secure, HttpOnly, SameSite",
         bool(cookies) and all("secure" in c.lower() and "httponly" in c.lower() and "samesite" in c.lower()
                               for c in cookies), f"{len(cookies)} cookie(s)")
    try:
        plain = httpx.get("http://" + base.split("://", 1)[1].rstrip("/") + "/", follow_redirects=False,
                          timeout=20, trust_env=False)
        step("plain HTTP is redirected to HTTPS",
             plain.status_code in (301, 308) and plain.headers.get("location", "").startswith("https://"),
             str(plain.status_code))
    except httpx.HTTPError as e:
        step("plain HTTP is redirected to HTTPS", False, type(e).__name__)
    step("no development sign-in fixture", visitor.get("/dev-idp/authorize").status_code == 404
         and visitor.get("/dev-idp/.well-known/openid-configuration").status_code == 404)
    login = visitor.get("/auth/login")
    if facts["sign_in"]:
        where = login.headers.get("location", "")
        step("sign-in goes to an HTTPS identity provider outside this site",
             login.status_code == 303 and where.startswith("https://") and not where.startswith(base), str(login.status_code))
    else:
        step("no sign-in, and server-side real data, contributions and model promotion are closed",
             login.status_code == 404 and gates["real_data"] == "off" and gates["contributions"] == "off"
             and gates.get("model_promotion") == "off", f"{login.status_code} {json.dumps(gates)}")
        step("no sign-in: the lab address leads back to the root",
             visitor.get("/app").headers.get("location") == "/" and visitor.get("/api/me").status_code == 401)
        step("demonstration only: the pages say lab workspaces are not open",
             "not open on this instance" in visitor.get("/about/privacy").text)
    contact = visitor.get("/about/contact").text
    step("contact page names an operator and an address", "the operator of this instance" not in contact
         and "@" in contact)
    return all(s["ok"] for s in STEPS), {"sign_in": facts["sign_in"], "gates": gates,
                                         "ranking": status.get("ranking")}


def run(base):
    demo(base)

    # 2. Two private labs with the same local identifiers.
    ada, chen = Live(base).sign_in("ada"), Live(base).sign_in("chen")
    ada.make_lab("Smoke lab one")
    chen.make_lab("Smoke lab two")
    patient = "SYNTH-SMOKE"
    a = ada.import_case(candidates_csv(8, patient=patient, seed=1))
    b = chen.import_case(candidates_csv(8, patient=patient, seed=2))
    step("labs: both import the same patient code", a.status_code == 200 and b.status_code == 200,
         f"{a.status_code} {b.status_code}")
    da, dbb = a.json(), b.json()
    ca, cb = da["view"]["meta"]["case_id"], dbb["view"]["meta"]["case_id"]
    step("labs: each sees only its own values",
         sorted(r["id"] for r in da["rows"]) == sorted(r["id"] for r in dbb["rows"]) and
         json.dumps(da["rows"], sort_keys=True) != json.dumps(dbb["rows"], sort_keys=True) and
         chen.get(chen.case(cb)).json()["rows"] == dbb["rows"])
    crossed = [chen.get(f"/api/labs/{ada.lab}/vaccine-cases/{ca}/studio").status_code,
               chen.get(f"/api/labs/{ada.lab}/vaccine-cases").status_code,
               chen.get(f"/api/labs/{ada.lab}/vaccine-cases/{ca}/record").status_code,
               chen.post(f"/api/labs/{ada.lab}/vaccine-cases/{ca}/delete").status_code]
    step("labs: the other lab's addresses answer 404", set(crossed) == {404}, str(crossed))
    bad = ada.import_case(candidates_csv(4, patient="SYNTH-BAD", seed=3).replace("tpm", "furlongs"))
    issues = bad.json().get("issues", []) if bad.status_code == 422 else []
    step("labs: a bad file is refused whole, naming row and field",
         bad.status_code == 422 and issues and all("row" in i and "field" in i for i in issues), str(bad.status_code))
    start = da["ordering"]["starting_set"]
    saved = ada.post(ada.case(ca, "/studio-drafts"), {"basis": da["basis"], "ids": start, "revision": 0,
                                                    "name": "Draft", "note": ""})
    step("labs: a draft saves", saved.status_code == 200, str(saved.status_code))
    again = Live(base).sign_in("ada")
    again.lab = ada.lab
    reopened = again.get(again.case(ca))
    step("labs: the draft is there in a new browser session",
         reopened.status_code == 200 and len(reopened.json()["drafts"]) == 1)
    stale = ada.post(ada.case(ca, "/studio-drafts"), {"basis": da["basis"], "ids": start[:1], "revision": 0,
                                                    "name": "Draft", "note": ""})
    step("labs: a stale save is refused, not merged", stale.status_code == 409, str(stale.status_code))
    frozen = ada.post(ada.case(ca, "/freeze"), {"draft_revision": 1, "expect_version": saved.json()["case_version"],
                                                "endpoint_dataset": "post_vaccination_readout"})
    step("labs: the order freezes", frozen.status_code == 200 and frozen.json()["freeze"]["order"] == start,
         str(frozen.status_code))
    ids = [r["id"] for r in da["rows"]]
    states = ["tested_positive", "tested_negative", "untested", "failed_qc", "withheld", "pooled", "conflicting", "unknown"]
    wrong = ada.post(ada.case(ca, "/outcomes"), {"file": {"name": "o.csv", "text": outcomes_csv(
        ids, states, patient="SYNTH-OTHER")}})
    step("labs: outcomes for another patient are refused", wrong.status_code == 422, str(wrong.status_code))
    attached = ada.post(ada.case(ca, "/outcomes"), {"file": {"name": "o.csv", "text": outcomes_csv(
        ids, states, patient=patient)}})
    step("labs: measured outcomes attach after the freeze", attached.status_code == 200, str(attached.status_code))
    record = ada.get(ada.case(ca, "/record"))
    step("labs: the record exports with the frozen order and outcomes",
         record.status_code == 200 and "hosted_records" in record.json(), str(record.status_code))
    listed = ada.get(f"/api/labs/{ada.lab}/contributions")
    step("labs: nothing was contributed by ordinary use",
         listed.status_code == 200 and not listed.json().get("requests") and not listed.json().get("receipts"),
         str(listed.status_code))
    for who, cid in ((ada, ca), (chen, cb)):
        gone = who.post(who.case(cid, "/delete"))
        step("labs: the case deletes", gone.status_code == 200 and who.get(who.case(cid)).status_code == 404,
             str(gone.status_code))
    for who in (ada, chen):
        closed = who.post(f"/api/labs/{who.lab}/close", {"confirm": True})
        step("labs: the lab closes", closed.status_code == 200, f"{closed.status_code} {closed.text[:80]}")
    return all(s["ok"] for s in STEPS)


HEADLINE = "Accelerating personalized cancer vaccine discovery."
SITE_PAGES = ("/", "/platform/", "/research/", "/validation/", "/about/", "/contact/")
DOCS_PAGES = ("/", "/formats/", "/local/", "/hosting/", "/api/")


def sites(domain, verify=True):
    """The website, the documentation name and the status-only name, then the Studio as `production`."""
    import httpx
    site, app, api, docs = (f"https://{domain}", f"https://app.{domain}", f"https://api.{domain}",
                            f"https://docs.{domain}")
    web = httpx.Client(follow_redirects=False, timeout=20, trust_env=False, verify=verify)

    def get(url, **kw):
        try:
            return web.get(url, **kw)
        except httpx.HTTPError as e:
            return httpx.Response(599, text=type(e).__name__)

    home = get(site + "/")
    step("website: the home page answers over HTTPS with the headline", home.status_code == 200
         and HEADLINE in home.text, str(home.status_code))
    step("website: Launch Studio leads to the Studio's own name",
         f'<a class="go" href="{app}/">' in home.text and f'<a class="cta" href="{app}/">Launch Studio</a>' in home.text)
    policy = home.headers.get("content-security-policy", "")
    step("website: HSTS, a content policy that loads nothing from elsewhere, no sniffing, no framing",
         "max-age=" in home.headers.get("strict-transport-security", "") and "default-src 'none'" in policy
         and "script-src 'self'" in policy and "unsafe-inline" not in policy
         and home.headers.get("x-content-type-options") == "nosniff"
         and home.headers.get("x-frame-options") == "DENY", policy)
    step("website: sets no cookie", "set-cookie" not in home.headers)
    pages = {path: get(site + path).status_code for path in SITE_PAGES}
    step("website: every section answers", all(code == 200 for code in pages.values()), json.dumps(pages))
    kinds = {name: get(site + "/assets/" + name).headers.get("content-type", "") for name in
             ("site.css", "site.js", "dm-sans.woff2", "favicon.svg")}
    step("website: stylesheet, script, typeface and icon are served as what they are",
         "css" in kinds["site.css"] and "javascript" in kinds["site.js"] and "woff2" in kinds["dm-sans.woff2"]
         and "svg" in kinds["favicon.svg"], json.dumps(kinds))
    missing = get(site + "/no-such-page/")
    step("website: a missing page answers 404 with the site's own page", missing.status_code == 404
         and "This page does not exist." in missing.text, str(missing.status_code))
    step("website: the build settings file is not served", get(site + "/build.json").status_code == 404)
    plain = get(f"http://{domain}/")
    step("website: plain HTTP is redirected to HTTPS", plain.status_code in (301, 308)
         and plain.headers.get("location", "").startswith(site), str(plain.status_code))
    www = get(f"https://www.{domain}/platform/")
    step("website: the www name redirects to the bare name", www.status_code in (301, 308)
         and www.headers.get("location") == site + "/platform/", f"{www.status_code} {www.headers.get('location')}")
    moved = get(site + "/docs/formats/")
    step("website: /docs/ redirects to the documentation's own name", moved.status_code in (301, 308)
         and moved.headers.get("location") == docs + "/formats/", f"{moved.status_code} {moved.headers.get('location')}")

    front = get(docs + "/")
    step("documentation: its name opens Getting started", front.status_code == 200
         and "<h1>Getting started</h1>" in front.text, str(front.status_code))
    pages = {path: get(docs + path).status_code for path in DOCS_PAGES}
    step("documentation: every page answers", all(code == 200 for code in pages.values()), json.dumps(pages))
    step("documentation: links stay on its own name and the stylesheet loads there",
         f'href="{docs}/formats/"' in front.text and get(docs + "/assets/site.css").status_code == 200)
    step("documentation: the same security headers as the website",
         "default-src 'none'" in front.headers.get("content-security-policy", "")
         and "max-age=" in front.headers.get("strict-transport-security", ""))
    step("documentation: a missing page answers 404", get(docs + "/no-such-page/").status_code == 404)

    answers = {path: get(api + path) for path in ("/healthz", "/readyz", "/api/public/status")}
    step("status address: /healthz, /readyz and /api/public/status answer",
         all(r.status_code == 200 for r in answers.values()), json.dumps({k: r.status_code for k, r in answers.items()}))
    try:
        told = answers["/api/public/status"].json()
    except ValueError:
        told = {}
    step("status address: the public status names the method and the gates",
         "ranking" in told and "gates" in told.get("deployment", {}), json.dumps(told.get("deployment", {}).get("gates")))
    closed = {path: get(api + path).status_code for path in
              ("/", "/app", "/demo", "/demo/sample-map", "/workspace/manifest.json", "/workspace/engine.zip",
               "/auth/login", "/api/me", "/api/demo/vaccine-cases", "/api/demo/sample-map", "/about/privacy")}
    try:
        closed["POST /api/demo/vaccine-cases/open-demo"] = web.post(api + "/api/demo/vaccine-cases/open-demo").status_code
        closed["POST /api/public/status"] = web.post(api + "/api/public/status").status_code
    except httpx.HTTPError as e:
        closed["POST"] = type(e).__name__
    step("status address: everything else is 404, so no case can be reached through it",
         all(code == 404 for code in closed.values()), json.dumps(closed))
    step("status address: sets no cookie", all("set-cookie" not in r.headers for r in answers.values()))
    web.close()
    ok, facts = production(app, verify)
    return ok, dict(facts, names={"website": site, "studio": app, "status": api, "documentation": docs})


def resolve_to(address):
    """Look every name up as `address`, in this process only. For a one-machine rehearsal before DNS exists:
    the name still goes into the TLS handshake and the Host header, so the proxy's routing is what is tested."""
    import socket
    real = socket.getaddrinfo

    def lookup(host, *args, **kwargs):
        return real(address, *args, **kwargs)
    socket.getaddrinfo = lookup


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    public = "--public" in argv
    layout = "--sites" in argv
    verify = True
    if "--resolve-to" in argv:
        at = argv.index("--resolve-to")
        resolve_to(argv[at + 1])
        del argv[at:at + 2]
    if "--ca" in argv:
        import ssl
        at = argv.index("--ca")
        verify = ssl.create_default_context(cafile=argv[at + 1])
        del argv[at:at + 2]
    argv = [a for a in argv if a not in ("--public", "--sites")]
    if len(argv) != 1 or argv[0].startswith("-") or (public and layout):
        print(__doc__)
        return 2
    if layout:
        if "/" in argv[0] or ":" in argv[0]:
            print("--sites takes the website's name alone, for example helioslab.bio")
            return 2
        ok, facts = sites(argv[0], verify)
        print(json.dumps({"ok": ok, "site": argv[0], "mode": "sites", "instance": facts, "steps": STEPS}, indent=1))
    elif public:
        ok, facts = production(argv[0].rstrip("/"), verify)
        print(json.dumps({"ok": ok, "base": argv[0], "mode": "public", "instance": facts, "steps": STEPS}, indent=1))
    else:
        ok = run(argv[0])
        print(json.dumps({"ok": ok, "base": argv[0], "steps": STEPS}, indent=1))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
