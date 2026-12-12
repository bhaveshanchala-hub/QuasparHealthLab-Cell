#!/usr/bin/env python3
"""Expert-review pilot 1: forty development questions, reviewed by qualified researchers, kept apart from the
benchmark.

Why a pilot. Before asking experts for ~1,800 reviews of the full evidence-library-2 benchmark, we need to know
whether two qualified reviewers, working independently from the same evidence, reach the same answer often
enough for their answers to be used as reference keys, how long a question takes, and what is wrong with the
questions. The pilot answers those three things on 40 questions. It does not produce answer keys.

What is kept apart:
  * its own private history (.data-cache/expert-review-pilot-1/), never the benchmark's;
  * export-keys and install-keys are refused: pilot reviews never become benchmark answer keys, so the full
    benchmark requirements (two independent reviews per question in the benchmark's own history, adjudication,
    human-only key policy) are unchanged;
  * reviews are refused until the plan (agreement threshold and decision rule) is registered and unchanged.

Selection (deterministic; see SELECTION_RULE and experiments/evidence-review-pilot-1/selection.json):
    python src/helios_review_pilot.py select            # recompute and compare with the committed selection
    python src/helios_review_pilot.py select --write    # write it (once, before registration)
    python src/helios_review_pilot.py register --by NAME   # record the plan and selection digests
    python src/helios_review_pilot.py status
    python src/workspace.py serve --review-study pilot-1   # reviewers use /review as usual
    python src/helios_review_pilot.py feedback REVIEWER_ID --file notes.txt --by NAME
    python src/helios_review_pilot.py report            # aggregate measures and the registered decision

Coordinator actions of the review tool (verify-reviewer, assign-open, ...) work on the pilot with
    python src/helios_review.py --store .data-cache/expert-review-pilot-1 --study pilot-1 ...
"""
import argparse
import hashlib
import json
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helios_evidence2_integrity as hi  # noqa: E402
import helios_review as hr  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PILOT_ID = "evidence-review-pilot-1"
PLAN_DIR = ROOT / "experiments" / PILOT_ID
STORE = ROOT / ".data-cache" / "expert-review-pilot-1"
N_QUESTIONS = 40
MIN_PER_DOMAIN = 2
VERDICT_ORDER = ("supported", "contradicted", "insufficient")
SELECTION_RULE = (
    "Eligible: the 360 written development questions (qid dev_*) whose judging input passes the benchmark "
    "integrity checks; the 126 legacy questions are excluded because they were used to build earlier methods and "
    "34 have no study family. Strata: the evidence category (library domain) of the question's seed entry. "
    "Allocation: every domain gets 2; the remaining questions are shared in proportion to each domain's "
    "eligible count minus 2, by largest remainder (ties by domain name). Within a domain, questions are ordered "
    "by SHA-256 of 'evidence-review-pilot-1:' + qid, split by the question writer's intended verdict, and taken "
    "round-robin over supported, contradicted, insufficient, starting at the (i mod 3)-th of these for the i-th "
    "domain in name order, so each domain mixes verdict types and the pilot as a whole is balanced; a "
    "question is skipped if its study family is already in the pilot (at most one question per study family). "
    "The intended verdict is used only to balance the selection; it is not shown to reviewers, not committed per "
    "question and not used in any measure. Review order: SHA-256 of 'order:' + qid.")


def _h(text):
    return hashlib.sha256(text.encode()).hexdigest()


def _written_questions(ctx):
    out = {}
    for p in sorted(ctx.build.glob("questions_dev_*.json")):
        for q in json.loads(p.read_text()):
            out[q["qid"]] = q
    return out


def select(ctx=None, n=N_QUESTIONS, min_per_domain=MIN_PER_DOMAIN):
    """The deterministic selection. Needs the private build cache (judging inputs and question files)."""
    ctx = ctx or hi.Ctx()
    res = hi.check("judging:dev", ctx)
    if not res["ok"]:
        raise hr.ReviewRefused("the pilot is selected only from consistent judging inputs: "
                               + "; ".join(res["problems"][:3]))
    packets = hr.Packets("dev", ctx)
    written = _written_questions(ctx)
    eligible = []
    for qid in packets.order:
        q = written.get(qid)
        if not qid.startswith("dev_") or q is None or q["seed"] not in ctx.pos:
            continue
        seed = ctx.pos[q["seed"]]
        if not seed.get("domain") or not seed.get("study_family"):
            continue
        eligible.append({"qid": qid, "domain": seed["domain"], "study_family": seed["study_family"],
                         "intended": q.get("intended"), "pool": packets.pool_of[qid],
                         "n_candidates": len(packets.labels(qid))})
    by_dom = defaultdict(list)
    for e in eligible:
        by_dom[e["domain"]].append(e)
    doms = sorted(by_dom)
    alloc = {d: min(min_per_domain, len(by_dom[d])) for d in doms}
    rest = n - sum(alloc.values())
    weight = {d: max(0, len(by_dom[d]) - alloc[d]) for d in doms}
    total = sum(weight.values())
    quota = {d: (rest * weight[d] / total if total else 0.0) for d in doms}
    for d in doms:
        alloc[d] += int(quota[d])
    left = n - sum(alloc.values())
    for d in sorted(doms, key=lambda d: (-(quota[d] - int(quota[d])), d))[:left]:
        alloc[d] += 1
    chosen, families = [], set()
    for di, d in enumerate(doms):
        start = di % len(VERDICT_ORDER)
        rotation = VERDICT_ORDER[start:] + VERDICT_ORDER[:start]
        buckets = {v: sorted((e for e in by_dom[d] if e["intended"] == v), key=lambda e: _h(f"{PILOT_ID}:{e['qid']}"))
                   for v in VERDICT_ORDER}
        other = sorted((e for e in by_dom[d] if e["intended"] not in VERDICT_ORDER),
                       key=lambda e: _h(f"{PILOT_ID}:{e['qid']}"))
        taken = 0
        while taken < alloc[d] and (any(buckets.values()) or other):
            for v in rotation + ("other",):
                bucket = other if v == "other" else buckets[v]
                if v == "other" and any(buckets.values()):
                    continue  # questions without an intended verdict only when the others are exhausted
                while bucket and taken < alloc[d]:
                    e = bucket.pop(0)
                    if e["study_family"] not in families:
                        chosen.append(e)
                        families.add(e["study_family"])
                        taken += 1
                        break
        if taken < alloc[d]:
            raise hr.ReviewRefused(f"domain {d}: only {taken} questions from distinct study families")
    chosen.sort(key=lambda e: _h(f"order:{e['qid']}"))
    items = [packets.items[e["qid"]][0] for e in chosen]
    return {
        "format": "qhl-review-pilot-selection/1", "pilot": PILOT_ID, "rule": SELECTION_RULE,
        "eligible_questions": len(eligible), "selected": len(chosen),
        "allocation_by_domain": {d: alloc[d] for d in doms},
        "eligible_by_domain": {d: len(by_dom[d]) for d in doms},
        "questions": [{k: e[k] for k in ("qid", "domain", "study_family", "pool", "n_candidates")} for e in chosen],
        "balance": {
            "intended_verdicts": dict(Counter(e["intended"] for e in chosen)),
            "domains": len({e["domain"] for e in chosen}),
            "study_families": len({e["study_family"] for e in chosen}),
            "pools": dict(sorted(Counter(e["pool"] for e in chosen).items())),
            "candidate_entries": sum(e["n_candidates"] for e in chosen),
            "pools_with_automated_keys_0_3_6": sum(e["pool"] in ("dev_0", "dev_3", "dev_6") for e in chosen)},
        "judging_items_sha256": hr.sha_obj(items),
        "benchmark_question_digest": packets.question_digest,
    }


def selection_path():
    return PLAN_DIR / "selection.json"


def load_json(p):
    return json.loads(Path(p).read_text())


def registration_problems(plan_dir=PLAN_DIR):
    """Empty when the plan and the selection are registered and unchanged since registration."""
    plan_dir = Path(plan_dir)
    rp = plan_dir / "registration.json"
    if not rp.exists():
        return ["the pilot plan is not registered (python src/helios_review_pilot.py register --by NAME)"]
    reg = load_json(rp)
    probs = []
    for name in ("plan.json", "plan.md", "selection.json"):
        p = plan_dir / name
        if not p.exists():
            probs.append(f"{name} missing")
        elif hi.sha_file(p) != reg["sha256"].get(name):
            probs.append(f"{name} changed after registration")
    return probs


def register(by, plan_dir=PLAN_DIR, store=STORE):
    plan_dir = Path(plan_dir)
    rp = plan_dir / "registration.json"
    if rp.exists():
        raise hr.ReviewRefused("the pilot is already registered; a changed plan is a new pilot")
    if hr.History(store).events():
        raise hr.ReviewRefused("the pilot history already has events; the plan must be registered before reviews")
    if not str(by).strip():
        raise hr.ReviewRefused("say who registers the plan (--by)")
    rec = {"format": "qhl-review-pilot-registration/1", "pilot": PILOT_ID, "registered_by": str(by).strip(),
           "registered_utc": hr.now_utc(),
           "sha256": {n: hi.sha_file(plan_dir / n) for n in ("plan.json", "plan.md", "selection.json")},
           "statement": "Registered before any pilot review was collected. The agreement threshold and decision "
                        "rule in plan.json are fixed for this pilot."}
    rp.write_text(json.dumps(rec, indent=1) + "\n")
    return rec


class PilotPackets(hr.Packets):
    """The benchmark's packets, restricted to the registered selection, checked against its digest."""

    def __init__(self, selection, ctx=None):
        super().__init__("dev", ctx)
        qids = [q["qid"] for q in selection["questions"]]
        missing = [q for q in qids if q not in self.items]
        if missing:
            raise hr.ReviewRefused(f"pilot questions missing from the judging inputs: {missing[:5]}")
        items = [self.items[q][0] for q in qids]
        if hr.sha_obj(items) != selection["judging_items_sha256"]:
            raise hr.ReviewRefused("the judging inputs of the pilot questions changed since selection")
        self.items = {q: self.items[q] for q in qids}
        self.pool_of = {q: "pilot-1" for q in qids}
        self.pools = {"pilot-1": items}
        self.order = qids
        self.question_digest = selection["judging_items_sha256"]


class PilotReview(hr.Review):
    study = {"id": PILOT_ID, "title": "Expert-review pilot 1 (40 development questions)",
             "note": "Pilot only: these reviews measure agreement, time and question quality. They never become "
                     "benchmark answer keys."}

    def __init__(self, store=STORE, packets=None, plan_dir=PLAN_DIR, ctx=None):
        self.plan_dir = Path(plan_dir)
        self._ctx = ctx
        super().__init__(store, packets=packets, split="dev")

    @property
    def packets(self):
        if self._packets is None:
            self._packets = PilotPackets(load_json(self.plan_dir / "selection.json"), self._ctx)
        return self._packets

    def _registered(self):
        probs = registration_problems(self.plan_dir)
        if probs:
            raise hr.ReviewRefused("pilot reviews are collected only under the registered plan: " + "; ".join(probs))

    def submit(self, rid, qid, payload):
        self._registered()
        return super().submit(rid, qid, payload)

    def correct(self, rid, qid, payload):
        self._registered()
        return super().correct(rid, qid, payload)

    def adjudicate(self, rid, qid, payload):
        self._registered()
        return super().adjudicate(rid, qid, payload)

    def export_keys(self, out_dir=None):
        raise hr.ReviewRefused("pilot reviews are kept apart from the benchmark and never become answer keys")

    def install_keys(self, build=None, replace_automated=False, by="coordinator"):
        raise hr.ReviewRefused("pilot reviews are kept apart from the benchmark and never become answer keys")


def _q(vals, f):
    vals = sorted(vals)
    if not vals:
        return None
    k = (len(vals) - 1) * f
    lo, hi_ = int(k), min(int(k) + 1, len(vals) - 1)
    return vals[lo] + (vals[hi_] - vals[lo]) * (k - lo)


def report(review, plan=None):
    """Aggregate pilot measures and the decision under the registered rule. Contains no question text, no
    reviewer names and no individual decision."""
    plan = plan or load_json(review.plan_dir / "plan.json")
    st = review.state()
    order = review.packets.order
    originals = {q: review.counted(st, q) for q in order}
    double = [q for q in order if len(originals[q]) >= 2]
    secs = [r.get("seconds_spent") for q in order for r in originals[q] if r.get("seconds_spent") is not None]
    mins = [s / 60 for s in secs]

    def differs(q, field):
        a, b = originals[q][:2]
        if field == "labels":
            return a["labels"] != b["labels"]
        return a.get(field) != b.get(field)

    dis = {f: sum(differs(q, f) for q in double) for f in ("verdict", "labels", "directness")}
    any_dis = sum(review.status(st, q) in ("disagreement", "adjudicated") for q in double)
    applic = {}
    for q in double:
        for lab in review.packets.labels(q):
            applic[(q, lab)] = {r["reviewer_id"]: r["labels"][lab] in ("supports", "contradicts")
                                for r in originals[q][:2]}
    ag = review.agreement()
    issues = Counter()
    flagged_by_both = 0
    for q in double:
        flags = [(r.get("question_issue") or "none") for r in originals[q][:2]]
        for f in flags:
            issues[f] += 1
        if all(f != "none" for f in flags):
            flagged_by_both += 1
    insufficient = [r for q in order for r in originals[q] if r["verdict"] == "insufficient"]
    by_domain = defaultdict(lambda: [0, 0])
    sel = {e["qid"]: e for e in load_json(review.plan_dir / "selection.json")["questions"]}
    for q in double:
        by_domain[sel[q]["domain"]][0] += 1
        by_domain[sel[q]["domain"]][1] += int(not differs(q, "verdict"))
    alpha = ag["verdict"]["krippendorff_alpha"]
    ci = ag["verdict"]["alpha_95ci"]
    med = statistics.median(mins) if mins else None
    rule = plan["decision_rule"]
    if len(double) < rule["minimum_questions_with_two_reviews"]:
        decision = "incomplete"
    elif alpha is None:
        decision = "incomplete"
    elif alpha < rule["rethink_below_alpha"]:
        decision = "rethink"
    elif (alpha >= rule["proceed_alpha"] and ci and ci[0] >= rule["proceed_lower_bound"]
          and med is not None and med <= rule["proceed_median_minutes_per_review"]
          and flagged_by_both < rule["revise_if_flagged_by_both_at_least"]):
        decision = "proceed"
    else:
        decision = "revise_and_repilot"
    return {
        "format": "qhl-review-pilot-report/1", "pilot": PILOT_ID,
        "registration_problems": registration_problems(review.plan_dir),
        "questions": len(order), "questions_with_two_original_reviews": len(double),
        "reviews": sum(len(v) for v in originals.values()),
        "recusals": sum(1 for v in st["reviews"].values() for e in v.values() if e["original"].get("recused")),
        "corrections": sum(len(e["corrections"]) for v in st["reviews"].values() for e in v.values()),
        "minutes_per_review": {"n": len(mins), "median": med, "q1": _q(mins, 0.25), "q3": _q(mins, 0.75),
                               "total_hours": round(sum(mins) / 60, 2) if mins else 0.0},
        "disagreement_frequency": {k: {"questions": v, "of": len(double)} for k, v in dis.items()},
        "questions_needing_adjudication": {"questions": any_dis, "of": len(double)},
        "agreement": {"verdict": ag["verdict"], "candidate_labels": ag["candidate_labels"],
                      "applicability": hr.summarise(applic, (True, False))},
        "agreement_by_domain_descriptive_only": {d: {"questions": n, "verdict_agree": a}
                                                 for d, (n, a) in sorted(by_domain.items())},
        "missing_evidence": {"insufficient_original_reviews": len(insufficient),
                             "with_a_note": sum(1 for r in insufficient if r.get("missing"))},
        "question_issues": dict(issues), "questions_flagged_by_both_reviewers": flagged_by_both,
        "reviewer_feedback_received": len(review.feedback()),
        "adjudications": len(st["adjudications"]),
        "decision": decision, "decision_rule": rule,
        "note": "Pilot measures only. Not benchmark answer keys and not an estimate of any method's accuracy.",
    }


def operating_characteristics(reps=200, boot=300, units=40, rater_accuracy=(0.5, 0.6, 0.7, 0.8, 0.9)):
    """Design calculation for the registered rule, on abstract categories (not on any question): each unit has a
    true category drawn from the verdict mix of the eligible questions; each of two raters reports it with
    probability `q`, otherwise a category drawn from the same mix. Returns, per q, the implied true alpha and how
    often the rule would say proceed or rethink with 40 units."""
    import random
    mix = {"supported": 124, "contradicted": 87, "insufficient": 149}
    cats, w = list(mix), list(mix.values())
    plan = load_json(PLAN_DIR / "plan.json")["decision_rule"]
    out = {}
    for q in rater_accuracy:
        rng = random.Random(int(q * 1000))

        def unit():
            c = rng.choices(cats, w)[0]
            return {r: (c if rng.random() < q else rng.choices(cats, w)[0]) for r in ("x", "y")}

        big = [list(unit().values()) for _ in range(20000)]
        proceed = rethink = 0
        alphas, halfw = [], []
        for r in range(reps):
            s = hr.summarise({i: unit() for i in range(units)}, tuple(cats), seed=r, boot=boot)
            a, lo = s["krippendorff_alpha"], s["alpha_95ci"][0]
            alphas.append(a)
            halfw.append(a - lo)
            proceed += a >= plan["proceed_alpha"] and lo >= plan["proceed_lower_bound"]
            rethink += a < plan["rethink_below_alpha"]
        out[str(q)] = {"true_alpha": round(hr.krippendorff_alpha(big), 3),
                       "median_estimated_alpha": round(statistics.median(alphas), 3),
                       "median_distance_alpha_to_lower_95_bound": round(statistics.median(halfw), 3),
                       "share_proceed_on_agreement": proceed / reps, "share_rethink": rethink / reps}
    return {"format": "qhl-review-pilot-design/1", "synthetic": True,
            "about": "Operating characteristics of the agreement part of the decision rule, from simulated raters on "
                     "abstract categories. No question was labelled; these numbers describe the rule, not reviewers.",
            "units": units, "replicates": reps, "bootstrap_resamples": boot, "by_rater_accuracy": out}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("select")
    s.add_argument("--write", action="store_true")
    r = sub.add_parser("register")
    r.add_argument("--by", required=True)
    sub.add_parser("status")
    f = sub.add_parser("feedback")
    f.add_argument("reviewer_id")
    f.add_argument("--file", required=True)
    f.add_argument("--by", required=True)
    dz = sub.add_parser("design", help="operating characteristics of the registered rule (synthetic)")
    dz.add_argument("--write", action="store_true")
    rp = sub.add_parser("report")
    rp.add_argument("--write", action="store_true", help="also write it to the private pilot folder")
    a = ap.parse_args(argv)
    if a.cmd == "select":
        sel = select()
        sp = selection_path()
        if a.write:
            if sp.exists():
                raise hr.ReviewRefused("selection.json exists; the selection is written once")
            sp.parent.mkdir(parents=True, exist_ok=True)
            sp.write_text(json.dumps(sel, indent=1) + "\n")
            out = {"written": str(sp.relative_to(ROOT)), "selected": sel["selected"]}
        else:
            same = sp.exists() and load_json(sp) == sel
            out = {"matches_committed_selection": same, "selected": sel["selected"], "balance": sel["balance"]}
        print(json.dumps(out, indent=1))
        return 0 if (a.write or out["matches_committed_selection"]) else 1
    if a.cmd == "register":
        print(json.dumps(register(a.by), indent=1))
        return 0
    if a.cmd == "design":
        out = operating_characteristics()
        if a.write:
            (PLAN_DIR / "design-operating-characteristics.json").write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps(out, indent=1))
        return 0
    rv = PilotReview()
    if a.cmd == "status":
        out = dict(rv.progress(), registration_problems=registration_problems(), chain=rv.history.verify())
    elif a.cmd == "feedback":
        out = rv.record_feedback(a.reviewer_id, Path(a.file).read_text(), a.by)
    else:
        out = report(rv)
        if a.write:
            p = STORE / "reports" / "pilot-report.json"
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(json.dumps(out, indent=1) + "\n")
            out["written"] = str(p)
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except hr.ReviewRefused as error:
        sys.exit(f"refused: {error}")
