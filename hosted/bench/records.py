"""Record-correctness scorecard for the hosted workspace. Synthetic data only.

    python -m hosted.bench.records --out DIR [--sizes 1,3,20,200,1000]

It asks one question: does the hosted workspace show, save, export and keep exactly what a lab gave it?
It is a count of checked items and of defects, never combined with the retrieval or ranking scorecards.

The tables and the expectation for each (every value, evidence state, threshold flag, the order and the
starting set, by rules written down independently of the engine) come from src/studio_records.py. This
file drives the real application through its HTTP interface on a throwaway PostgreSQL database: two labs,
two signed-in researchers, drafts, a freeze, measured outcomes with a reasoned correction, exports, refused
tables, and a restart of the service in the middle. Every answer is compared with the expectation.

It needs the same environment as the hosted tests (HELIOS_SUPERUSER_DATABASE_URL and the role passwords)
and refuses to write over an existing result.
"""
import argparse
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "hosted" / "tests"))
sys.path.insert(0, str(ROOT / "src"))

from studio_records import (CATEGORIES, GOOD_ROW, HEAD, OUTCOME_STATES, QUESTIONS, Card, bad_tables,   # noqa: E402
                            check_export, check_view, digest, edge_cases, edge_text, expected, shown_states, table)


# ---------------------------------------------------------------- the run
def run(sizes):
    from support import Stack, outcomes_csv

    card, stack = Card(), Stack()
    notes, refused_sizes, cases = [], [], []
    started = time.time()
    try:
        ada, chen = stack.browser("ada"), stack.browser("chen")
        lab_one, lab_two = ada.make_lab("Scorecard lab one"), chen.make_lab("Scorecard lab two")

        def stored(browser):
            return len(browser.get(browser.lab_path("/vaccine-cases")).json()["cases"])

        def imported(browser, text, rows, where, **extra):
            r = browser.import_case(text, **extra)
            if not card.check("refused_inputs", r.status_code == 200, f"{where} import", r.text[:200]):
                return None
            data = r.json()
            check_view(card, data, rows, f"{where} import")
            return data

        def save(browser, case_id, ids, revision, basis, name, note=""):
            return browser.post(browser.case(case_id, "/studio-drafts"),
                                {"basis": basis, "ids": ids, "revision": revision, "name": name, "note": note})

        def drafts_of(data):
            return [(d["ids"], d["name"], d["note"], d["revision"]) for d in data["drafts"]]

        # ---- 1. cases of each size and each ordering situation
        plan = [(f"{n} targets, nM", n, "nM") for n in sizes]
        plan += [("20 targets, %Rank", 20, "%Rank"), ("20 targets, nM and %Rank mixed", 20, "mixed"),
                 ("20 targets, no binding values", 20, "none")]
        for index, (label, n, scale) in enumerate(plan):
            patient = f"SYNTH-RC{index:02d}"
            text, rows = table(n, patient, seed=100 + index, scale=scale)
            data = imported(ada, text, rows, label)
            if data is None:
                continue
            case_id = data["view"]["meta"]["case_id"]
            want = expected(rows)
            again = ada.get(ada.case(case_id)).json()
            check_view(card, again, rows, f"{label} open")
            card.equal("restart", digest([again["rows"], again["ordering"]]), digest([data["rows"], data["ordering"]]),
                       f"{label} open equals import")
            # Drafts: the starting set (or one target when it is empty), then a draft of every target reversed.
            first = want["start"] or [rows[0]["id"]]
            big = [r["id"] for r in reversed(rows)]
            wanted = [(first, "Starting draft", "", 1), (big, "Every target, reversed", "Synthetic note.", 2)]
            r1 = save(ada, case_id, first, 0, data["basis"], "Starting draft")
            r2 = save(ada, case_id, big, 1, data["basis"], "Every target, reversed", "Synthetic note.")
            card.check("saved_drafts", (r1.status_code, r2.status_code) == (200, 200), f"{label} save",
                       (r1.status_code, r2.status_code))
            if r2.status_code == 200:
                card.equal("saved_drafts", (r2.json()["ids"], r2.json()["revision"]), (big, 2), f"{label} save answer")
            # Saves that must change nothing: a stale revision, an id from no table, a repeated id.
            foreign = "SYNTHETIC-NOT-IN-THIS-CASE"
            for why, ids, revision in (("stale revision", first, 1), ("unknown id", [foreign], 2),
                                       ("repeated id", [rows[0]["id"]] * 2, 2)):
                bad = save(ada, case_id, ids, revision, data["basis"], "Must not be saved")
                card.check("saved_drafts", bad.status_code in (409, 422), f"{label} refused save: {why}", bad.status_code)
            opened = ada.get(ada.case(case_id)).json()
            card.equal("saved_drafts", drafts_of(opened), wanted, f"{label} drafts read back")
            check_view(card, opened, rows, f"{label} open after saves")
            record = ada.get(ada.case(case_id, "/record")).json()
            check_export(card, record, rows, wanted, label)
            cases.append({"label": label, "browser": "ada", "case_id": case_id, "rows": rows, "drafts": wanted,
                          "view": digest([opened["rows"], opened["ordering"], opened["drafts"]]),
                          "record": digest({k: v for k, v in record.items() if k != "hosted_export"})})

        # ---- 2. hand-written small cases: the rule at its edges
        for index, (label, spec, order, start) in enumerate(edge_cases()):
            for evidence in (False, True):
                where = f"edge: {label}" + (", some rows carrying evidence" if evidence else "")
                r = ada.import_case(edge_text(spec, f"SYNTH-EDGE{index}{'E' if evidence else ''}", evidence))
                if not card.check("refused_inputs", r.status_code == 200, where, r.text[:200]):
                    continue
                o = r.json()["ordering"]
                card.equal("order_and_starting_set", o["order"], ["SYNTHETIC-" + x for x in order], f"{where} (order)")
                card.equal("order_and_starting_set", o["starting_set"], ["SYNTHETIC-" + x for x in start],
                           f"{where} (starting set)")
                card.equal("order_and_starting_set", bool(o["abstained"]), not start, f"{where} (abstained)")
                if not evidence:
                    states = [shown_states(row) for row in r.json()["rows"]]
                    card.check("evidence_states", all(s[key] == ("unknown", None) for s in states for _, key in QUESTIONS),
                               f"{where} (blank cells stay unknown)")

        # ---- 3. tables that must be refused whole, naming the row and the field
        for label, text, row, field, _ in bad_tables():
            before = stored(ada)
            r = ada.import_case(text)
            issues = r.json().get("issues", []) if r.status_code == 422 else []
            named = any((row is None or i.get("row") == row) and (field is None or i.get("field") == field) for i in issues)
            card.check("refused_inputs", r.status_code == 422 and (named or (row is None and field is None)),
                       f"refused: {label}", f"status {r.status_code}, issues {[(i.get('row'), i.get('field')) for i in issues][:6]}")
            card.equal("refused_inputs", stored(ada), before, f"refused: {label} (nothing stored)")
        r = ada.import_case("\r\n".join([HEAD, GOOD_ROW]) + "\r\n", patient="SYNTH-ELSE")
        card.check("refused_inputs", r.status_code == 422, "refused: case details name another patient", r.status_code)
        over, _ = table(1001, "SYNTH-OVER", 7)
        before = stored(ada)
        r = ada.import_case(over)
        card.check("refused_inputs", r.status_code == 422, "refused: 1,001 targets", r.status_code)
        card.equal("refused_inputs", stored(ada), before, "refused: 1,001 targets (nothing stored)")
        refused_sizes.append({"targets": 1001, "status": r.status_code})

        # ---- 4. the same ids and the same patient code in two labs, and in two cases of one lab
        text_one, rows_one = table(20, "SYNTH-SAME", seed=501)
        text_two, rows_two = table(20, "SYNTH-SAME", seed=502)
        text_three, rows_three = table(20, "SYNTH-SAME2", seed=503)
        one = imported(ada, text_one, rows_one, "lab one, shared code")
        two = imported(chen, text_two, rows_two, "lab two, shared code")
        three = imported(ada, text_three, rows_three, "lab one, same ids, second patient")
        shared = one["view"]["meta"]["case_id"]
        card.equal("cross_case_joins", two["view"]["meta"]["case_id"], shared, "both labs hold the same case id")
        save(ada, shared, [rows_one[0]["id"]], 0, one["basis"], "Lab one draft", "MARKER-LAB-ONE")
        save(chen, shared, [rows_two[1]["id"]], 0, two["basis"], "Lab two draft", "MARKER-LAB-TWO")
        for browser, rows, own, other, where in ((ada, rows_one, "MARKER-LAB-ONE", "MARKER-LAB-TWO", "lab one"),
                                                 (chen, rows_two, "MARKER-LAB-TWO", "MARKER-LAB-ONE", "lab two")):
            view = browser.get(browser.case(shared))
            check_view(card, view.json(), rows, f"{where} shared code open")
            export = browser.get(browser.case(shared, "/record")).text
            card.check("cross_case_joins", own in view.text and other not in view.text and other not in export
                       and own in export, f"{where}: only its own draft note in the view and the export")
        check_view(card, ada.get(ada.case(three["view"]["meta"]["case_id"])).json(), rows_three,
                   "lab one, same ids, second patient open")
        for tail in ("/studio", "/record"):
            r = chen.get(f"/api/labs/{lab_one}/vaccine-cases/{shared}{tail}")
            card.check("cross_case_joins", r.status_code in (403, 404) and "SYNTHETIC-R" not in r.text,
                       f"lab two asking for lab one's case{tail}", r.status_code)
        r = chen.get(f"/api/labs/{lab_one}/vaccine-cases")
        card.check("cross_case_joins", r.status_code in (403, 404), "lab two listing lab one's cases", r.status_code)
        r = chen.post(f"/api/labs/{lab_one}/vaccine-cases/{shared}/studio-drafts",
                      {"basis": one["basis"], "ids": [rows_one[0]["id"]], "revision": 1, "name": "x", "note": ""})
        card.check("cross_case_joins", r.status_code in (403, 404), "lab two saving into lab one's case", r.status_code)
        card.equal("cross_case_joins", len(ada.get(ada.case(shared)).json()["drafts"]), 1, "lab one's drafts untouched")
        cases.append({"label": "lab two, shared code", "browser": "chen", "case_id": shared, "rows": rows_two,
                      "drafts": [([rows_two[1]["id"]], "Lab two draft", "MARKER-LAB-TWO", 1)], "view": None, "record": None})

        # ---- 5. freeze first, outcomes after; labels kept; the frozen order does not move
        patient = "SYNTH-BLIND"
        text, rows = table(24, patient, seed=900)
        data = imported(ada, text, rows, "blind flow")
        case_id, want = data["view"]["meta"]["case_id"], expected(rows)
        ids = [r["id"] for r in rows]
        states = [OUTCOME_STATES[i % len(OUTCOME_STATES)] for i in range(len(ids))]
        out_path, frz_path = ada.case(case_id, "/outcomes"), ada.case(case_id, "/freeze")
        outcome_file = lambda st, **kw: {"name": "outcomes.csv", "text": outcomes_csv(ids, st, patient=patient, **kw)}
        early = ada.post(out_path, {"file": outcome_file(states)})
        card.check("blinded_outcomes", early.status_code == 409, "outcomes before a freeze are refused", early.status_code)
        view = ada.get(ada.case(case_id)).json()
        card.check("blinded_outcomes", view["hosted"]["outcomes"] == {} and not view["view"].get("has_outcomes")
                   and view["view"]["outcome_exposed_before_freeze"] is False, "nothing attached, nothing exposed")
        card.equal("blinded_outcomes", view["view"]["study_mode"], "blinded", "study mode as imported")
        saved = save(ada, case_id, want["start"], 0, data["basis"], "To freeze").json()
        frozen = ada.post(frz_path, {"draft_revision": 1, "expect_version": saved["case_version"],
                                     "endpoint_dataset": "post_vaccination_readout"})
        card.check("blinded_outcomes", frozen.status_code == 200, "freeze", frozen.text[:200])
        freeze = frozen.json()["freeze"]
        card.equal("order_and_starting_set", freeze["order"], want["start"], "frozen order is the saved draft")
        card.equal("order_and_starting_set", sorted(freeze["eligible_set"]), sorted(want["eligible"]), "frozen eligible set")
        by_id = {r["id"]: r for r in rows}
        card.check("exported_rows", all(
            (v["binding_nm"], v["expression"], v["expression_units"], v["allele"])
            == (by_id[k]["value"], by_id[k]["expression"], by_id[k]["units"], by_id[k]["allele"])
            for k, v in freeze["prediction_time_inputs"].items()) and set(freeze["prediction_time_inputs"]) == set(ids),
            "frozen inputs equal the uploaded table")
        card.check("blinded_outcomes", freeze["outcome_exposed_before_freeze"] is False
                   and freeze["study_mode"] == "blinded", "freeze records blinded, not exposed")
        card.equal("scope_and_labels", freeze["model"]["learned_model_contributed"], False, "freeze: no learned model")
        wrong = ada.post(out_path, {"file": {"name": "o.csv", "text": outcomes_csv(ids, states, patient="SYNTH-OTHER")}})
        card.check("cross_case_joins", wrong.status_code == 422, "outcomes for another patient are refused", wrong.status_code)
        short = ada.post(out_path, {"file": {"name": "o.csv", "text": outcomes_csv(ids[:5], states[:5], patient=patient)}})
        card.check("refused_inputs", short.status_code == 422, "an incomplete outcome table is refused", short.status_code)
        bad = ada.post(out_path, {"file": outcome_file(states[:-1] + ["maybe"])})
        card.check("refused_inputs", bad.status_code == 422 and any(
            i.get("field") == "result_state" and i.get("row") == len(ids) + 1 for i in bad.json().get("issues", [])),
            "an unknown outcome label is refused with row and field", bad.status_code)
        card.equal("blinded_outcomes", ada.get(ada.case(case_id)).json()["hosted"]["outcomes"], {},
                   "refused outcome tables stored nothing")
        first = ada.post(out_path, {"file": outcome_file(states)})
        card.check("outcome_labels", first.status_code == 200 and first.json()["version"] == 1, "outcomes attached",
                   first.text[:200])
        corrected = ["tested_negative"] + states[1:]
        silent = ada.post(out_path, {"file": outcome_file(corrected)})
        card.check("outcome_labels", silent.status_code == 409, "a changed table without a reason is refused", silent.status_code)
        fixed = ada.post(out_path, {"file": outcome_file(corrected), "reason": "Plate re-read after a gating error"})
        card.check("outcome_labels", fixed.status_code == 200 and fixed.json()["version"] == 2, "reasoned correction",
                   fixed.text[:200])

        def check_blind(browser, where):
            view = browser.get(browser.case(case_id)).json()
            rec = browser.get(browser.case(case_id, "/record")).json()
            hosted = rec["hosted_records"]
            now = {r["candidate_id"]: r["result_state"] for r in hosted["outcomes-post_vaccination_readout.json"]["records"]}
            was = {r["candidate_id"]: r["result_state"]
                   for r in hosted["versions/outcomes-post_vaccination_readout.v1.json"]["records"]}
            for cid, a, b in zip(ids, corrected, states):
                card.check("outcome_labels", (now.get(cid), was.get(cid)) == (a, b), f"{where} {cid}",
                           f"stored {(now.get(cid), was.get(cid))}, uploaded {(a, b)}")
            history = hosted["outcomes-post_vaccination_readout.json"]["history"]
            card.check("outcome_labels", len(history) == 2 and history[1]["reason"] == "Plate re-read after a gating error"
                       and history[0]["reason"] is None, f"{where} correction history")
            counts = view["hosted"]["outcomes"]["post_vaccination_readout"]["counts"]
            card.equal("outcome_labels", {k: counts.get(k, 0) for k in OUTCOME_STATES},
                       {k: corrected.count(k) for k in OUTCOME_STATES}, f"{where} counts by label")
            # Whatever the engine now shows for "induced after vaccination", only a tested-negative row may be
            # a measured negative and only a tested-positive row a measured positive.
            label = dict(zip(ids, corrected))
            for row in view["rows"]:
                state, call = shown_states(row).get("induced_after", ("unknown", None))
                ok = not (state == "measured" and call == "negative" and label[row["id"]] != "tested_negative")
                ok = ok and not (state == "measured" and call == "positive" and label[row["id"]] != "tested_positive")
                card.check("outcome_labels", ok, f"{where} {row['id']} shown", f"{(state, call)} for {label[row['id']]}")
            card.equal("blinded_outcomes", view["hosted"]["freeze"]["order"], want["start"], f"{where} frozen order unchanged")
            card.equal("blinded_outcomes", hosted["freeze.json"], freeze, f"{where} frozen record unchanged")
            card.equal("blinded_outcomes", (view["ordering"]["order"], view["ordering"]["starting_set"]),
                       (want["order"], want["start"]), f"{where} order does not depend on outcomes")
            card.check("blinded_outcomes", view["view"]["outcome_exposed_before_freeze"] is False
                       and rec["outcome_exposed_before_freeze"] is False and rec["study_mode"] == "blinded",
                       f"{where} exposure record")
            return digest({k: v for k, v in rec.items() if k != "hosted_export"})

        blind_digest = check_blind(ada, "blind flow")

        # A case declared as looked at with outcomes known says so everywhere and is never restated as blinded.
        text_r, rows_r = table(6, "SYNTH-RETRO", seed=901)
        retro = ada.import_case(text_r, study_mode="retrospective")
        retro_id = None
        if card.check("blinded_outcomes", retro.status_code == 200, "retrospective import", retro.text[:200]):
            retro_id = retro.json()["view"]["meta"]["case_id"]
            card.equal("blinded_outcomes", retro.json()["view"]["study_mode"], "retrospective", "declared study mode shown")
            card.equal("blinded_outcomes", ada.get(ada.case(retro_id, "/record")).json()["study_mode"], "retrospective",
                       "declared study mode exported")

        # ---- 6. restart the service on the same database and ask again
        stack.start()
        people = {}
        for name, old in (("ada", ada), ("chen", chen)):
            fresh = stack.browser()
            fresh.http.cookies.update(old.http.cookies)
            fresh.lab = old.lab
            fresh.refresh()
            people[name] = fresh
        for c in cases:
            browser = people[c["browser"]]
            view = browser.get(browser.case(c["case_id"])).json()
            where = f"{c['label']} after restart"
            check_view(card, view, c["rows"], where)
            card.equal("saved_drafts", drafts_of(view), c["drafts"], f"{where} drafts")
            record = browser.get(browser.case(c["case_id"], "/record")).json()
            check_export(card, record, c["rows"], c["drafts"], where)
            if c["view"]:
                card.equal("restart", digest([view["rows"], view["ordering"], view["drafts"]]), c["view"], f"{where} view")
                card.equal("restart", digest({k: v for k, v in record.items() if k != "hosted_export"}), c["record"],
                           f"{where} export")
        card.equal("restart", check_blind(people["ada"], "blind flow after restart"), blind_digest,
                   "blind flow export after restart")
        if retro_id:
            card.equal("blinded_outcomes", people["ada"].get(people["ada"].case(retro_id)).json()["view"]["study_mode"],
                       "retrospective", "declared study mode after restart")
        r = people["chen"].get(f"/api/labs/{lab_one}/vaccine-cases/{shared}/studio")
        card.check("cross_case_joins", r.status_code in (403, 404), "lab two asking for lab one's case after restart",
                   r.status_code)
        notes.append("Filters, the selected subset on screen and the comparison panel are computed in the page "
                     "from these answers; they are exercised by the browser tests (tests/browser_studio.cjs, "
                     "hosted/tests/browser_hosted.cjs), not counted here.")
    finally:
        stack.close()

    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
        dirty = [line[3:] for line in subprocess.run(
            ["git", "status", "--porcelain", "--", "hosted", "src"], cwd=ROOT, capture_output=True,
            text=True).stdout.splitlines()]
    except OSError:
        commit, dirty = None, None
    from hosted import cases as hosted_cases
    total = sum(v[0] for v in card.count.values())
    defects = sum(v[1] for v in card.count.values())
    return {
        "scorecard": "record correctness, hosted workspace",
        "what_this_is": "A count of checked items and defects: whether the workspace shows, saves, exports and "
                        "keeps exactly what was uploaded. Synthetic tables only.",
        "what_this_is_not": "Not a measure of scientific accuracy, of literature retrieval or of whether an order "
                            "of targets is a good one. It is never combined with those scorecards.",
        "expectation": "Written in hosted/bench/records.py from the uploaded numbers, not taken from the engine.",
        "commit": commit, "uncommitted_files_in_code": dirty, "engine": hosted_cases.ENGINE_KEY,
        "python": platform.python_version(), "ran_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "seconds": round(time.time() - started, 1),
        "sizes": list(sizes), "refused_sizes": refused_sizes,
        "labs": 2, "restarts": 1,
        "categories": [{"name": name, "defect_means": meaning, "checked": card.count[name][0],
                        "defects": card.count[name][1]} for name, meaning in CATEGORIES],
        "checked": total, "defects": defects, "defect_list": card.defects, "notes": notes,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", required=True, help="directory for records-hosted.json; never overwritten")
    parser.add_argument("--sizes", default="1,3,20,200,1000")
    args = parser.parse_args(argv)
    target = Path(args.out) / "records-hosted.json"
    if target.exists():
        raise SystemExit(f"{target} exists. Results are never overwritten; choose a fresh directory.")
    result = run([int(x) for x in args.sizes.split(",")])
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    for c in result["categories"]:
        print(f"{c['name']:24s} checked {c['checked']:6d}   defects {c['defects']}")
    print(f"{'total':24s} checked {result['checked']:6d}   defects {result['defects']}   -> {target}")
    for d in result["defect_list"][:20]:
        print("  DEFECT", d["category"], "|", d["where"], "|", d["detail"])
    return 1 if result["defects"] else 0


if __name__ == "__main__":
    sys.exit(main())
