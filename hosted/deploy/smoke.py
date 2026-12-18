"""End-to-end check of a running development instance, over HTTP, with synthetic data only.

    python -m hosted.deploy.smoke http://127.0.0.1:8080

It walks the three paths a researcher can take on the hosted service: the public demo with no account, and
two private labs that use the same local identifiers. It needs the development sign-in fixture, so it
cannot run against production. Every case it creates is deleted again. Exit code 0 means every step held.
"""
import json
import sys

from hosted.bench.client import Live
from hosted.synthetic import candidates_csv, outcomes_csv

STEPS = []


def step(name, ok, detail=""):
    STEPS.append({"step": name, "ok": bool(ok), "detail": detail})
    return ok


def run(base):
    visitor, other = Live(base), Live(base)
    step("health", visitor.get("/healthz").status_code == 200)
    ready = visitor.get("/readyz")
    step("ready, with the evidence library loaded", ready.status_code == 200 and ready.json().get("library") is True,
         json.dumps(ready.json()) if ready.status_code == 200 else str(ready.status_code))
    home = visitor.get("/")
    step("home page", home.status_code == 200 and "content-security-policy" in home.headers)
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
    step("demo: a second visitor sees none of it", other.get("/api/demo/vaccine-cases").json()["cases"] == []
         and other.get(f"/api/demo/vaccine-cases/{case_id}/studio").status_code != 200)
    step("demo: a visitor cannot reach lab routes",
         visitor.get("/api/me").status_code == 401 and visitor.post("/api/labs", {"name": "x"}).status_code in (401, 403))
    visitor.post("/api/demo/reset")
    step("demo: reset empties the sandbox", visitor.get("/api/demo/vaccine-cases").json()["cases"] == [])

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


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        print(__doc__)
        return 2
    ok = run(argv[0])
    print(json.dumps({"ok": ok, "base": argv[0], "steps": STEPS}, indent=1))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
