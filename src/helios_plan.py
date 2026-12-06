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
import hashlib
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
