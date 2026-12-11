#!/usr/bin/env python3
"""Regression tests for the Helios biology explainer (experiments/vaccine-kb-1).

Covers:
  * the versioned knowledge base validates, keeps its verbatim passages, and preserves
    contradictory / negative findings and the held-out-for-evaluation trials;
  * the passage-selection ranker is deterministic and that training beats the keyword
    baseline on the hard dev questions with no regressions, with no held-out-trial leakage
    into the training examples;
  * the two Part-3 evidence-logic rules, end to end through explain_case_question:
      A. remove the pre-vaccination baseline  -> a "newly detected" claim is withdrawn;
      B. the only evidence is a pooled result -> the individual candidate stays unknown;
  * the product and overview payloads have the shape the workspace consumes.

CPU-only, stdlib + numpy, no network, no prompt text. Run: python tests/test_helios_biology.py
"""
import copy
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import helios_biology as hb  # noqa: E402


def _assert(cond, msg):
    if not cond:
        raise AssertionError(msg)


# --------------------------------------------------------------------------- KB
def test_kb_validates_and_is_sourced():
    kb = hb.load_kb()
    ok, problems = hb.validate_kb(kb)
    _assert(ok, f"KB did not validate: {problems}")
    _assert(kb["format"] == hb.KB_FORMAT, "unexpected KB format tag")
    _assert(kb.get("version"), "KB must carry a version")
    claims = kb["claims"]
    _assert(len(claims) >= 20, f"expected a substantial KB, got {len(claims)} claims")

    # every claim records source + passage + the interpretation fields the task asks for
    for c in claims:
        for field in ("id", "topic", "endpoint_relevance", "statement", "polarity",
                      "source", "passage", "cancer_type", "study_population", "assay", "timing"):
            _assert(field in c, f"claim {c.get('id')} missing field {field}")
        _assert("verbatim" in c["passage"], f"claim {c['id']} missing verbatim flag")
        _assert(c["passage"].get("location"), f"claim {c['id']} has no passage location")
        # a verbatim passage must carry its exact quote; a non-verbatim one (e.g. an internal
        # computational result) may record a location without a literature quote
        if c["passage"].get("verbatim"):
            _assert(c["passage"].get("quote"), f"verbatim claim {c['id']} has no passage quote")
        _assert(isinstance(c.get("exceptions"), list), f"claim {c['id']} exceptions must be a list")

    # the overwhelming majority of passages are verbatim quotations
    verbatim = sum(1 for c in claims if c["passage"].get("verbatim"))
    _assert(verbatim >= len(claims) - 1, f"expected >= {len(claims)-1} verbatim passages, got {verbatim}")

    # contradictory and negative findings are preserved, not dropped
    polarities = {c["polarity"] for c in claims}
    _assert("contradictory" in polarities, "contradictory findings must be preserved")
    _assert("negative" in polarities, "negative findings must be preserved")
    print(f"  ok: KB {kb['version']} valid, {len(claims)} claims, {verbatim} verbatim, "
          f"polarities={sorted(polarities)}")


def test_held_out_trials_are_reserved():
    """Held-out trials are the evaluation set. Their passages live in the corpus (they are the
    retrieval targets of the test questions), but no held-out-trial passage may serve as the gold
    of a DEV question, i.e. none of them can enter the ranker's training examples."""
    kb, questions = hb.load_kb(), hb.load_questions()
    held = hb.held_out_dois(kb)
    _assert(held, "no held-out-for-evaluation trials recorded")
    held_claim_ids = {c["id"] for c in kb["claims"] if (c["source"].get("doi") or "") in held}
    _assert(held_claim_ids, "held-out trials should contribute passages to the corpus to retrieve against")

    dev_gold = {q["gold_id"] for q in questions["questions"] if q["split"] == "dev"}
    leaked = held_claim_ids & dev_gold
    _assert(not leaked, f"held-out-trial passages used as dev training golds: {leaked}")

    # and they genuinely are exercised as the evaluation (test) set
    test_gold = {q["gold_id"] for q in questions["questions"] if q["split"] == "test"}
    _assert(held_claim_ids & test_gold, "held-out-trial passages should be evaluated by test questions")
    print(f"  ok: {len(held)} trials reserved; {len(held_claim_ids)} of their passages retrievable, "
          f"evaluated only in test split, absent from dev training golds")


# ----------------------------------------------------------------- ranker / benchmark
def test_ranker_is_deterministic():
    kb, questions = hb.load_kb(), hb.load_questions()
    _, w1, _ = hb.train(kb, questions, write=False)
    _, w2, _ = hb.train(kb, questions, write=False)
    _assert(w1 == w2, "ranker training is not deterministic")
    _assert(len(w1) == len(hb.FEATURE_NAMES), "weight vector length != feature count")
    print(f"  ok: ranker deterministic over {len(w1)} features")


def test_no_heldout_leakage_into_training():
    kb, questions = hb.load_kb(), hb.load_questions()
    dev_gold = {q["gold_id"] for q in questions["questions"] if q["split"] == "dev"}
    test_gold = {q["gold_id"] for q in questions["questions"] if q["split"] == "test"}
    # training examples are built from the dev split only
    corpus = hb.Corpus(kb)
    examples = hb.build_train_examples(corpus, questions, split="dev")
    train_gold_ids = {corpus.ids[gold] for (_rows, gold, _w) in examples}
    _assert(train_gold_ids <= dev_gold,
            f"training gold set escaped the dev split: {train_gold_ids - dev_gold}")
    print(f"  ok: {len(train_gold_ids)} dev gold passages train; {len(test_gold)} test golds held out")


def test_training_beats_keyword_on_hard_dev():
    kb, questions = hb.load_kb(), hb.load_questions()
    _, weights, _ = hb.train(kb, questions, write=False)
    bench, _ = hb.run_benchmark(kb, questions, weights)
    dev = bench["results"]["dev"]
    _assert(dev["trained"]["hard"]["acc@1"] >= dev["keyword"]["hard"]["acc@1"],
            "trained should not trail keyword on hard dev questions")
    d = bench["deltas"]["dev"]["trained_vs_keyword"]
    _assert(len(d["improved"]) >= 1, "training should correct at least one keyword dev error")
    _assert(len(d["worsened"]) == 0, f"training regressed dev questions: {d['worsened']}")
    # held-out test: trained must at least match keyword overall
    tst = bench["results"]["test"]
    _assert(tst["trained"]["overall"]["acc@1"] >= tst["keyword"]["overall"]["acc@1"] - 1e-9,
            "trained should not trail keyword on the held-out test overall")
    print(f"  ok: dev hard acc@1 keyword {dev['keyword']['hard']['acc@1']:.3f} -> "
          f"trained {dev['trained']['hard']['acc@1']:.3f}; corrected {d['improved']}, worsened {d['worsened']}")


# ----------------------------------------------------- Part 3: evidence-logic rules
def _candidate(case, cid):
    return next(c for c in case["candidates"] if c["candidate_id"] == cid)


def test_rule_A_no_baseline_withdraws_newly_detected():
    """Removing the baseline measurement must make Helios withdraw any 'newly detected' claim."""
    kb, case = hb.load_kb(), hb.load_case()

    # MELA-01 WITH baseline -> newly_detected
    base = hb.explain_case_question(case, "MELA-01", "newly_detected", kb=kb)
    _assert(base["measured_in_this_patient"]["measured_outcome"]["endpoint"] == "newly_detected",
            "MELA-01 with baseline should be newly_detected")
    _assert("newly detected" in base["plain_answer"].lower(),
            "baseline-present answer should assert a newly detected response")
    _assert(not base["remains_unknown"], "nothing should be unknown for the baseline-present case")

    # Same candidate with the pre-vaccination baseline REMOVED
    stripped = copy.deepcopy(case)
    cand = _candidate(stripped, "MELA-01")
    cand["measurements"]["pre_vaccination"] = None
    out = hb.classify_candidate_outcome(cand)
    _assert(out["endpoint"] != "newly_detected",
            f"without a baseline the endpoint must not be newly_detected (got {out['endpoint']})")
    _assert("no_baseline" in out["flags"], f"expected a no_baseline flag, got {out['flags']}")

    ans = hb.explain_case_question(stripped, "MELA-01", "newly_detected", kb=kb)
    text = ans["plain_answer"].lower()
    _assert("newly detected" not in text or text.strip().startswith("unknown"),
            f"the 'newly detected' claim was not withdrawn: {ans['plain_answer']}")
    _assert(ans["remains_unknown"], "a withdrawn claim must leave something explicitly unknown")
    _assert("no_baseline" in ans["evidence_rules_applied"], "evidence rule A should be recorded")
    print(f"  ok: baseline removed -> endpoint {out['endpoint']}, "
          f"answer withdrawn to: {ans['plain_answer'][:60]}...")


def test_rule_B_pooled_only_leaves_candidate_unknown():
    """When the only evidence is a pooled result, the individual candidate's outcome stays unknown."""
    kb, case = hb.load_kb(), hb.load_case()
    cand = _candidate(case, "MELA-02")  # pooled_only fixture
    _assert(cand["measurements"]["post_vaccination"]["pooled_only"] is True,
            "MELA-02 fixture must be pooled-only")
    out = hb.classify_candidate_outcome(cand)
    _assert(out["endpoint"] == "unknown",
            f"pooled-only evidence must leave the candidate unknown (got {out['endpoint']})")
    _assert("pooled_only" in out["flags"], f"expected a pooled_only flag, got {out['flags']}")

    ans = hb.explain_case_question(case, "MELA-02", "newly_detected", kb=kb)
    _assert(ans["plain_answer"].lower().startswith("unknown"),
            f"pooled-only answer should open with Unknown: {ans['plain_answer']}")
    _assert(ans["remains_unknown"], "pooled-only case must leave the outcome explicitly unknown")
    _assert("pooled_only" in ans["evidence_rules_applied"], "evidence rule B should be recorded")

    # a genuine individually-deconvoluted positive is NOT left unknown (the rule is specific)
    control = hb.classify_candidate_outcome(_candidate(case, "MELA-01"))
    _assert(control["endpoint"] == "newly_detected",
            "individually-tested positive must not be swept up by the pooled rule")
    print(f"  ok: pooled-only -> {out['endpoint']} ({out['flags']}); "
          f"individually-tested control -> {control['endpoint']}")


# -------------------------------------------------------------- product payloads
def test_product_and_overview_payloads():
    kb, case = hb.load_kb(), hb.load_case()
    overview = hb.biology_overview(kb=kb, case=case)
    _assert(overview["kb_valid"], "overview reports an invalid KB")
    _assert(overview["benchmark"], "overview must embed a benchmark summary")
    _assert(overview["case"]["candidates"], "overview must list case candidates")

    payload = hb.product_payload(case=case, kb=kb)
    _assert(payload["answers"], "product payload must contain answers")
    for a in payload["answers"]:
        for field in ("plain_answer", "measured_in_this_patient", "from_other_research",
                      "remains_unknown", "exact_source", "research_use_only"):
            _assert(field in a, f"answer missing {field}")
        _assert(a["exact_source"].get("citation"), "every answer must cite an exact source")

    # scientist review is SEPARATE and never auto-filled
    sc = hb.score_answers(kb=kb)
    for item in sc["items"]:
        for v in item["scientist_review"].values():
            _assert(v is None, "scientist_review must be left open for a human")
    _assert(sc["training_corrected_case"], "scoring must name a training-corrected case")
    _assert(sc["still_failing_case"], "scoring must name a still-failing case")

    # error handling for bad ids
    _assert("error" in hb.biology_answer("NOPE", "newly_detected", kb=kb, case=case),
            "bad candidate id should return an error")
    _assert("error" in hb.biology_answer("MELA-01", "nope", kb=kb, case=case),
            "bad question id should return an error")
    print(f"  ok: overview+product payloads well-formed; scientist review open; "
          f"corrected={sc['training_corrected_case']}, still_failing={sc['still_failing_case']}")


def main():
    tests = [
        test_kb_validates_and_is_sourced,
        test_held_out_trials_are_reserved,
        test_ranker_is_deterministic,
        test_no_heldout_leakage_into_training,
        test_training_beats_keyword_on_hard_dev,
        test_rule_A_no_baseline_withdraws_newly_detected,
        test_rule_B_pooled_only_leaves_candidate_unknown,
        test_product_and_overview_payloads,
    ]
    for t in tests:
        print(f"- {t.__name__}")
        t()
    print(f"\nAll {len(tests)} helios_biology tests passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
