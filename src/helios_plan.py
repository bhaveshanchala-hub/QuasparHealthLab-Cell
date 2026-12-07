"""helios study planner: turn a biological ranking into a practical shortlist under real lab constraints.

Two decisions are kept separate and both are shown to the scientist:

  1. Biological ranking  - order candidates by predicted signed effect in the chosen direction. This is what
     the model thinks, ignoring cost.
  2. Practical shortlist - the set that actually fits the bench: a limited number of test slots, a limited
     amount of patient material, and a money budget, with one shared control that every tested candidate
     leans on. The best biological pick can fall off the shortlist because it costs too much material; when
     it does, the planner says so instead of hiding it.

A candidate with no usable evidence is reported as "insufficient evidence to rank", not given a made-up
number. A scientist can override any include/exclude, and the override is recorded with its reason and the
person who made it.

Nothing here is a treatment recommendation. The acceptance case HX-014 is entirely synthetic.

    python src/helios_plan.py hx014          # print the synthetic HX-014 plan (ranking + shortlist + why)
    python src/helios_plan.py lock  PATH      # hash a shortlist JSON so outcomes can't be back-fitted
    python src/helios_plan.py score PATH OUT  # score a locked shortlist against recorded outcomes
"""
import argparse
import csv
import hashlib
import io
import itertools
import json
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "helios-plan-1"

INSUFFICIENT = "insufficient evidence to rank"


def utc_now():
    import time
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def sha256_text(text):
    return hashlib.sha256(text.encode()).hexdigest()


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=1) + "\n")


def read_json(path):
    return json.loads(Path(path).read_text())


# ----------------------------------------------------------------- the two decisions

def rankable(candidates):
    """Split candidates into those that can be ranked and those with insufficient evidence."""
    ok, held = [], []
    for c in candidates:
        if c.get("predicted_effect") is None or c.get("evidence_state") == INSUFFICIENT:
            held.append(c)
        else:
            ok.append(c)
    return ok, held


def biological_ranking(candidates, direction="decrease"):
    """Order rankable candidates by predicted signed effect in the chosen direction (largest desired effect
    first). `direction` is 'decrease' (want the most negative effect) or 'increase' (most positive)."""
    ok, held = rankable(candidates)
    sign = -1.0 if direction == "decrease" else 1.0
    ordered = sorted(ok, key=lambda c: sign * c["predicted_effect"], reverse=True)
    out = []
    for i, c in enumerate(ordered, 1):
        out.append(OrderedDict([("rank", i), ("id", c["id"]),
                                ("predicted_effect", c["predicted_effect"]),
                                ("units", c["units"]), ("cost", c["cost"])]))
    held_out = [OrderedDict([("id", c["id"]), ("evidence_state", INSUFFICIENT),
                             ("reason", c.get("reason", "no measurement and no transferable training signal"))])
                for c in held]
    return out, held_out


def _feasible(subset, limits, control):
    units = sum(c["units"] for c in subset) + control["units"]
    cost = sum(c["cost"] for c in subset) + control["cost"]
    return (units <= limits["material_units"] and cost <= limits["money"], units, cost)


def practical_shortlist(candidates, limits, control, direction="decrease"):
    """Pick the feasible set of up to `slots` candidates with the best total desired effect, where feasible
    means material units and money (including the one shared control) stay within budget. Brute force over
    all subsets up to the slot count - panels are small (<=10 candidates, few slots)."""
    ok, _ = rankable(candidates)
    by_id = {c["id"]: c for c in ok}
    sign = -1.0 if direction == "decrease" else 1.0
    slots = limits["slots"]
    best = None
    for k in range(min(slots, len(ok)), 0, -1):
        for combo in itertools.combinations(ok, k):
            feas, units, cost = _feasible(combo, limits, control)
            if not feas:
                continue
            score = sum(sign * c["predicted_effect"] for c in combo)      # total desired effect
            key = (len(combo), score)                                      # prefer filling slots, then effect
            if best is None or key > best[0]:
                best = (key, combo, units, cost)
        if best is not None:
            break
    shortlist = [c["id"] for c in best[1]] if best else []
    chosen = OrderedDict([
        ("shortlist", shortlist),
        ("shared_control", control["id"]),
        ("slots_used", len(shortlist)), ("slots", slots),
        ("material_units_used", best[2] if best else control["units"]),
        ("material_units_budget", limits["material_units"]),
        ("cost_used", best[3] if best else control["cost"]),
        ("money_budget", limits["money"]),
    ])
    # Why a higher biological pick was left off: name the candidates that rank above the weakest chosen one
    # but don't fit, with the swap arithmetic.
    rank, _ = biological_ranking(candidates, direction)
    chosen_set = set(shortlist)
    dropped = []
    if shortlist:
        for r in rank:
            if r["id"] in chosen_set:
                continue
            # try swapping this candidate in for the lowest-ranked chosen candidate
            lowest = max((x for x in best[1]), key=lambda c: sign * c["predicted_effect"] * -1)  # weakest chosen
            trial = [c for c in best[1] if c["id"] != lowest["id"]] + [by_id[r["id"]]]
            feas, units, cost = _feasible(trial, limits, control)
            if not feas:
                dropped.append(OrderedDict([
                    ("id", r["id"]), ("predicted_effect", r["predicted_effect"]),
                    ("units", by_id[r["id"]]["units"]),
                    ("would_replace", lowest["id"]),
                    ("units_if_swapped", units), ("cost_if_swapped", cost),
                    ("fits", False),
                    ("why", f"swapping {r['id']} in for {lowest['id']} needs {units} material units "
                            f"(budget {limits['material_units']}) and ${cost} (budget ${limits['money']})")]))
    chosen["biologically_ranked_but_dropped"] = dropped
    return chosen


# ----------------------------------------------------------------- lock and score

def lock_shortlist(plan):
    body = OrderedDict([("shortlist", sorted(plan["shortlist"])), ("shared_control", plan["shared_control"]),
                        ("slots", plan["slots"]), ("material_units_budget", plan["material_units_budget"]),
                        ("money_budget", plan["money_budget"])])
    return OrderedDict([("format", "qhl-helios-plan-lock/1"), ("made_utc", utc_now()),
                        ("locked", body), ("sha256", sha256_text(json.dumps(body, sort_keys=True))),
                        ("note", "Outcomes read after this lock cannot change the shortlist.")])


def score_outcomes(shortlist, positives, all_candidates=None):
    """shortlist: ids actually tested. positives: ids that turned out positive (may include candidates that
    were never tested). Returns hits found, known hits missed (positive but not on the shortlist), and
    selected negatives (tested but not positive)."""
    tested = set(shortlist)
    pos = set(positives)
    hits_found = sorted(tested & pos)
    known_hit_missed = sorted(pos - tested)
    selected_negative = sorted(tested - pos)
    return OrderedDict([
        ("format", "qhl-helios-plan-outcome/1"), ("made_utc", utc_now()),
        ("synthetic", True),
        ("tested", sorted(tested)), ("positives", sorted(pos)),
        ("hits_found", hits_found), ("n_hits_found", len(hits_found)),
        ("known_hit_missed", known_hit_missed), ("n_known_hit_missed", len(known_hit_missed)),
        ("selected_negative", selected_negative), ("n_selected_negative", len(selected_negative)),
        ("reading", f"{len(hits_found)} of {len(pos)} positive candidates were recovered by the shortlist; "
                    f"{len(known_hit_missed)} positive candidate(s) were missed because they were not tested; "
                    f"{len(selected_negative)} tested candidate(s) were negative.")])


# ----------------------------------------------------------------- swap uncertainty, override, replacement

def _desirability(effect, direction):
    """How much a candidate moves the endpoint in the wanted direction: larger = more desired."""
    return (-1.0 if direction == "decrease" else 1.0) * effect


def swap_margins(plan, direction="decrease"):
    """How close the ordering calls are, in effect units. Two margins the scientist should see before
    committing: the top-two biological margin (is the #1 pick clearly ahead of #2?) and the shortlist swap
    margin (how far the weakest selected candidate sits above the strongest candidate left off). Small
    margins mean the choice is close and worth a second look. These are effect-unit gaps on the case's own
    predictions; for a measured cell line the ordering confidence is the committed order-reliability
    calibration (helios-shortlist-2), not a gap in fold-change."""
    ranking = plan["biological_ranking"]
    sl = plan["practical_shortlist"]
    chosen = set(sl["shortlist"])
    out = OrderedDict([("synthetic", bool(plan.get("synthetic"))),
                       ("units", "log2 fold-change vs matched vehicle" + (" (synthetic)" if plan.get("synthetic") else "")),
                       ("basis", "effect-unit gap on this case's predictions; measured cases use the "
                                 "committed order-reliability calibration instead")])
    if len(ranking) >= 2:
        top = _desirability(ranking[0]["predicted_effect"], direction)
        second = _desirability(ranking[1]["predicted_effect"], direction)
        out["top_two"] = OrderedDict([
            ("leader", ranking[0]["id"]), ("runner_up", ranking[1]["id"]),
            ("margin", round(top - second, 4)),
            ("close", (top - second) < 0.3),
            ("reading", f"{ranking[0]['id']} leads {ranking[1]['id']} by {round(top - second, 2)} in the wanted "
                        f"direction" + (" — a close call, confirm before relying on the order." if (top - second) < 0.3
                                         else "."))])
    # weakest selected vs strongest candidate ranked above it but left off
    sel_ranked = [r for r in ranking if r["id"] in chosen]
    if sel_ranked:
        weakest = min(sel_ranked, key=lambda r: _desirability(r["predicted_effect"], direction))
        above = [r for r in ranking if r["id"] not in chosen
                 and _desirability(r["predicted_effect"], direction) > _desirability(weakest["predicted_effect"], direction)]
        if above:
            best_left = max(above, key=lambda r: _desirability(r["predicted_effect"], direction))
            gap = _desirability(best_left["predicted_effect"], direction) - _desirability(weakest["predicted_effect"], direction)
            out["shortlist_swap"] = OrderedDict([
                ("weakest_selected", weakest["id"]), ("strongest_left_off", best_left["id"]),
                ("margin", round(gap, 4)), ("close", gap < 0.3),
                ("reading", f"{best_left['id']} is {round(gap, 2)} stronger than the weakest selected "
                            f"candidate {weakest['id']} but was left off for budget; see the documented "
                            f"alternative below.")])
    return out


def suggest_replacement(candidates, limits, control, shortlist, removed_id, direction="decrease"):
    """After a candidate is taken off the shortlist, the best-ranked candidate that now fits the freed
    budget. Returns None when nothing eligible fits."""
    ok, _ = rankable(candidates)
    by_id = {c["id"]: c for c in ok}
    kept = [by_id[i] for i in shortlist if i in by_id and i != removed_id]
    rank, _ = biological_ranking(candidates, direction)
    on = {c["id"] for c in kept}
    for r in rank:
        if r["id"] in on or r["id"] == removed_id:
            continue
        trial = kept + [by_id[r["id"]]]
        if len(trial) > limits["slots"]:
            continue
        feas, units, cost = _feasible(trial, limits, control)
        if feas:
            return OrderedDict([("id", r["id"]), ("predicted_effect", r["predicted_effect"]),
                                ("units_after", units), ("cost_after", cost),
                                ("why", f"best-ranked candidate that fits once {removed_id} is removed "
                                        f"({units} of {limits['material_units']} units, "
                                        f"${cost} of ${limits['money']}).")])
    return None


def apply_overrides(candidates, limits, control, base_shortlist, overrides, direction="decrease"):
    """Apply scientist overrides to a shortlist and recompute feasibility and the lock. Each override is
    {action: 'add'|'remove', id, reason, by}; a reason is required. The resulting shortlist may exceed
    budget — an override is a deliberate choice — so feasibility is reported, not enforced, and every
    override is recorded with its reason and who made it."""
    ok, _ = rankable(candidates)
    by_id = {c["id"]: c for c in ok}
    shortlist = [i for i in base_shortlist if i in by_id]
    recorded = []
    for ov in overrides or []:
        action, cid = ov.get("action"), ov.get("id")
        reason = (ov.get("reason") or "").strip()
        by = (ov.get("by") or "").strip() or "unattributed"
        if not reason:
            raise ValueError("every override needs a reason")
        if cid not in by_id:
            raise ValueError(f"{cid} is not a rankable candidate")
        if action == "add":
            if cid not in shortlist:
                shortlist.append(cid)
        elif action == "remove":
            shortlist = [i for i in shortlist if i != cid]
        else:
            raise ValueError(f"unknown override action {action!r}")
        recorded.append(OrderedDict([("action", action), ("id", cid), ("reason", reason), ("by", by),
                                     ("made_utc", utc_now())]))
    subset = [by_id[i] for i in shortlist]
    feas, units, cost = _feasible(subset, limits, control) if subset else (True, control["units"], control["cost"])
    over_slots = len(shortlist) > limits["slots"]
    chosen = OrderedDict([
        ("shortlist", shortlist), ("shared_control", control["id"]),
        ("slots_used", len(shortlist)), ("slots", limits["slots"]),
        ("material_units_used", units), ("material_units_budget", limits["material_units"]),
        ("cost_used", cost), ("money_budget", limits["money"]),
        ("feasible", bool(feas and not over_slots)),
        ("over_budget", not feas), ("over_slots", over_slots),
        ("overrides", recorded)])
    if not chosen["feasible"]:
        parts = []
        if over_slots:
            parts.append(f"{len(shortlist)} candidates for {limits['slots']} slots")
        if units > limits["material_units"]:
            parts.append(f"{units} of {limits['material_units']} material units")
        if cost > limits["money"]:
            parts.append(f"${cost} of ${limits['money']}")
        chosen["feasibility_note"] = "Over budget by scientist override: " + "; ".join(parts) + "."
    return chosen


# ----------------------------------------------------------------- exports (study plan, sample sheet, results)

def _csv(header, rows):
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(header)
    for r in rows:
        w.writerow(r)
    return buf.getvalue()


def sample_sheet(plan, shortlist, control):
    """A coded sample sheet for the tested candidates plus the one shared control: coded ids, role, material
    units and cost, and blank wet-lab columns (plate, well, operator) for the bench to fill. Synthetic for
    HX-014."""
    by_id = {c["id"]: c for c in plan["candidates"]}
    syn = bool(plan.get("synthetic"))
    header = ["sample_id", "role", "coded_population", "endpoint_direction", "material_units", "cost_usd",
              "plate", "well", "operator", "label"]
    rows = []
    label = "SYNTHETIC — no assay run" if syn else "measured"
    direction = "decrease" if "decrease" in (plan.get("endpoint") or "") else "increase"
    pop = plan.get("population", "")
    for cid in shortlist:
        c = by_id.get(cid, {})
        rows.append([cid, "test", pop, direction, c.get("units", ""), c.get("cost", ""), "", "", "", label])
    rows.append([control["id"], "shared_control", pop, direction, control["units"], control["cost"], "", "",
                 "", label])
    return _csv(header, rows)


def results_table(plan, shortlist, outcome, control):
    """One row per tested candidate — three separately identifiable results — plus the shared control: the
    recorded call (positive / negative) for each. Synthetic for HX-014; the label travels in every row."""
    syn = bool(outcome.get("synthetic") or plan.get("synthetic"))
    label = "SYNTHETIC" if syn else "measured"
    by_id = {c["id"]: c for c in plan["candidates"]}
    pos = set(outcome.get("positives", []))
    tested = outcome.get("tested", shortlist)
    header = ["result_id", "sample_id", "role", "predicted_effect", "outcome", "label"]
    rows = []
    for i, cid in enumerate(tested, 1):
        c = by_id.get(cid, {})
        call = "positive" if cid in pos else "negative"
        rows.append([f"R{i:02d}", cid, "test", c.get("predicted_effect", ""), call, label])
    rows.append([f"R{len(tested) + 1:02d}", control["id"], "shared_control", "", "control", label])
    return rows, header, _csv(header, rows)


def exports(plan, outcome, shortlist=None, override_plan=None):
    """The three downloadable artifacts for a study, each separately identifiable and carrying its synthetic
    label: the study plan (JSON, including any overrides), the coded sample sheet (CSV) and the results
    table (CSV)."""
    control = plan["constraints"]["shared_control"]
    sl = shortlist if shortlist is not None else plan["practical_shortlist"]["shortlist"]
    study = OrderedDict([
        ("format", "qhl-helios-study-plan/1"), ("made_utc", utc_now()),
        ("case", plan.get("case")), ("synthetic", bool(plan.get("synthetic"))),
        ("population", plan.get("population")), ("endpoint", plan.get("endpoint")),
        ("constraints", plan["constraints"]),
        ("biological_ranking", plan["biological_ranking"]),
        ("insufficient_evidence", plan["insufficient_evidence"]),
        ("shortlist", sl), ("shared_control", control["id"])])
    if override_plan is not None:
        study["override_plan"] = override_plan
        study["lock"] = lock_shortlist(OrderedDict([
            ("shortlist", sl), ("shared_control", control["id"]), ("slots", plan["constraints"]["test_slots"]),
            ("material_units_budget", plan["constraints"]["material_units"]),
            ("money_budget", plan["constraints"]["money"])]))
    else:
        study["lock"] = lock_shortlist(plan["practical_shortlist"])
    res_rows, res_head, res_csv = results_table(plan, sl, outcome, control)
    return OrderedDict([
        ("study_plan_json", json.dumps(study, indent=1)),
        ("sample_sheet_csv", sample_sheet(plan, sl, control)),
        ("results_table_csv", res_csv),
        ("results_table_rows", [OrderedDict(zip(res_head, r)) for r in res_rows])])


# ----------------------------------------------------------------- HX-014 synthetic acceptance case

def hx014_case():
    """Ten synthetic candidates; H06 is biologically strong but needs double the material, so the practical
    shortlist keeps H03 instead and H06 falls off. Effects are signed log2 fold-changes (synthetic)."""
    ev = lambda feat, contra, src: OrderedDict([
        ("supporting_tumor_features", feat), ("contrary_evidence", contra),
        ("source", src)])
    C = [
        ("H01", -1.9, 2, 100, ev("high target-pathway expression in the coded population",
                                 "none recorded", "synthetic: measured in 3 training cell lines")),
        ("H02", -0.4, 2, 100, ev("weak pathway signal", "flat in 2 of 3 training lines",
                                  "synthetic: predicted, no measurement")),
        ("H03", -1.4, 2, 110, ev("moderate pathway expression",
                                  "effect smaller in the matched donor", "synthetic: predicted + 1 measurement")),
        ("H04", -0.2, 2, 100, ev("little signal", "none", "synthetic: predicted")),
        ("H05", 0.1, 2, 100, ev("wrong direction", "increases the endpoint in training",
                                 "synthetic: predicted")),
        ("H06", -1.7, 4, 140, ev("strong pathway expression; attractive biologically",
                                  "needs twice the material to run at the required depth",
                                  "synthetic: measured in 2 training lines")),
        ("H07", -1.5, 2, 120, ev("good pathway coverage across training lines", "none recorded",
                                  "synthetic: measured in 4 training lines")),
        ("H08", -0.6, 2, 100, ev("modest signal", "unseen scaffold", "synthetic: predicted")),
        ("H09", None, 2, 100, ev("no transferable training signal and no local measurement",
                                 "cannot be placed", "synthetic: insufficient evidence")),
        ("H10", -0.3, 2, 100, ev("weak", "none", "synthetic: predicted")),
    ]
    candidates = []
    for cid, eff, units, cost, evidence in C:
        c = OrderedDict([("id", cid), ("predicted_effect", eff), ("predicted_effect_unit",
                         "log2 fold-change vs matched vehicle (synthetic)"),
                         ("units", units), ("cost", cost), ("evidence", evidence)])
        if eff is None:
            c["evidence_state"] = INSUFFICIENT
            c["reason"] = "no measurement and no transferable training signal"
        candidates.append(c)
    limits = OrderedDict([("slots", 3), ("material_units", 8), ("money", 500)])
    control = OrderedDict([("id", "CTRL-shared"), ("units", 1), ("cost", 100),
                           ("role", "one shared vehicle/positive control every tested candidate uses")])
    return candidates, limits, control


def hx014_plan():
    candidates, limits, control = hx014_case()
    ranking, held = biological_ranking(candidates, "decrease")
    shortlist = practical_shortlist(candidates, limits, control, "decrease")
    plan = OrderedDict([
        ("format", "qhl-helios-plan/1"), ("made_utc", utc_now()),
        ("case", "HX-014"), ("synthetic", True),
        ("endpoint", "reduce the endpoint (direction = decrease); effects in log2 fold-change vs matched vehicle"),
        ("population", "coded tumor population HX-014 (synthetic)"),
        ("constraints", OrderedDict([("test_slots", limits["slots"]),
                                     ("material_units", limits["material_units"]),
                                     ("money", limits["money"]),
                                     ("shared_control", control)])),
        ("biological_ranking", ranking),
        ("insufficient_evidence", held),
        ("practical_shortlist", shortlist),
        ("candidates", candidates),
    ])
    return plan


# ----------------------------------------------------------------- commands

def command_hx014(args):
    plan = hx014_plan()
    write_json(EXP / "hx014-plan.json", plan)
    lock = lock_shortlist(plan["practical_shortlist"])
    write_json(EXP / "hx014-lock.json", lock)
    # synthetic recorded outcomes: H01, H06, H07 positive
    outcome = score_outcomes(plan["practical_shortlist"]["shortlist"], ["H01", "H06", "H07"])
    write_json(EXP / "hx014-outcome.json", outcome)
    print(json.dumps(OrderedDict([
        ("biological_ranking", plan["biological_ranking"]),
        ("insufficient_evidence", plan["insufficient_evidence"]),
        ("practical_shortlist", plan["practical_shortlist"]),
        ("lock_sha256", lock["sha256"]),
        ("synthetic_outcome", outcome)]), indent=1))
    return 0


def command_lock(args):
    plan = read_json(args.path)
    sl = plan["practical_shortlist"] if "practical_shortlist" in plan else plan
    print(json.dumps(lock_shortlist(sl), indent=1))
    return 0


def command_score(args):
    data = read_json(args.path)
    out = score_outcomes(data["shortlist"], data["positives"], data.get("candidates"))
    write_json(Path(args.out), out)
    print(json.dumps(out, indent=1))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("hx014")
    lk = sub.add_parser("lock"); lk.add_argument("path")
    sc = sub.add_parser("score"); sc.add_argument("path"); sc.add_argument("out")
    args = parser.parse_args(argv)
    return {"hx014": command_hx014, "lock": command_lock, "score": command_score}[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
