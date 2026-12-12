"""Replay the workspace's unfiltered Evidence Library 1 search on already scored v1 questions.

    python src/evaluate_evidence_search.py
    python src/evaluate_evidence_search.py --split published-test

Both splits use automated claim keys. Development informed fitting. The other
split's labels and benchmark were previously published. Neither is a new blind test.
"""

import argparse
import hashlib
import json

import helios_evidence as he


def summarize_decisions(rows):
    answerable = [row for row in rows if row["answerable"]]
    unanswerable = [row for row in rows if not row["answerable"]]
    answered = [row for row in rows if row["answered"]]
    accepted = sum(row["correct"] for row in answered)
    declined_correctly = sum(not row["answered"] for row in unanswerable)
    return {
        "overall_correct": [accepted + declined_correctly, len(rows)],
        "overall_wilson_ci95": he._wilson(accepted + declined_correctly, len(rows)),
        "answered_with_accepted_first_claim_among_answerable": [accepted, len(answerable)],
        "declined_among_unanswerable": [declined_correctly, len(unanswerable)],
        "accepted_first_claim_among_answers_given": [accepted, len(answered)],
        "answers_given_among_all": [len(answered), len(rows)],
    }


def evaluate(split="dev"):
    state = he._state()
    library, model = state["lib"], state["model"]
    if not model or not state["bench"]:
        raise ValueError("The committed model and method-selection benchmark are required.")
    benchmark = state["bench"]
    if model["sha256"] != benchmark["model_sha256"] or library["version"] != benchmark["library_version"]:
        raise ValueError("The published benchmark and loaded model or library differ.")
    split_key = {"dev": "dev", "published-test": "test"}[split]
    published = benchmark[split_key]
    method = he.product_method(model, benchmark)
    fitted_ids = set(model["fitted_on"]["question_ids"])
    dev_ids = {row["id"] for row in benchmark["dev"]["per_question"]["keyword"]}
    test_ids = {row["id"] for row in benchmark["test"]["per_question"]["keyword"]}
    if fitted_ids != dev_ids or dev_ids & test_ids:
        raise ValueError("The recorded fitting IDs and published disjoint splits no longer agree.")
    claim_split = he.claim_split(library)
    questions = [question for question in he.load_questions()["questions"]
                 if he.question_split(question, claim_split) == split_key]
    question_ids = [q["id"] for q in questions]
    if len(set(question_ids)) != len(questions) or any(
        sorted(question_ids) != sorted(row["id"] for row in published["per_question"][key])
        for key in (method, "keyword")
    ):
        raise ValueError("The requested questions differ from the previously published benchmark.")

    served = []
    for question in questions:
        response = he.search(question["question"])
        cards = response["results"]
        gold = question["gold_claims"]
        top_matches = bool(cards and cards[0]["id"] in gold)
        answered = not response["abstained"]
        served.append({"answerable": bool(gold), "answered": answered,
                       "correct": (answered and top_matches) if gold else not answered})
    keyword = he.score_method("keyword", state["index"], questions, model)
    return {
        "format": "qhl-served-evidence-search/1",
        "split": split,
        "library_version": library["version"],
        "model_sha256": model["sha256"],
        "questions_sha256": hashlib.sha256(
            json.dumps(questions, sort_keys=True).encode()).hexdigest(),
        "published_dev_test_question_id_overlap": len(dev_ids & test_ids),
        "selected_question_ids_found_in_fitting": len(set(question_ids) & fitted_ids),
        "split_history": ("Development questions were used for fitting." if split == "dev" else
                          "Previously scored study-family split. The answer keys and outcomes were already "
                          "published. This replay is neither blind nor independently expert-adjudicated."),
        "scope": "Unfiltered Evidence Library 1 search, default result limit. "
                 "Automated keys. "
                 "A correct answer requires the first returned claim to match an accepted claim. "
                 "A correct refusal requires an empty accepted-claim set. "
                 "Closest entries displayed after a refusal are not answers.",
        "metric_format": "Rates are [count, denominator]. Wilson intervals are descriptive "
                         "question-level bounds and do not account for study-family clustering.",
        "served_method": method,
        "historical_offline_benchmark_correct": {
            key: [published["methods"][key]["correct"], len(questions)] for key in (method, "keyword")
        },
        "served": summarize_decisions(served),
        "bm25_with_frozen_keyword_threshold": summarize_decisions(keyword),
        "paired_counts": {
            "served_only_correct": sum(left["correct"] and not right["correct"]
                                       for left, right in zip(served, keyword)),
            "bm25_only_correct": sum(right["correct"] and not left["correct"]
                                     for left, right in zip(served, keyword)),
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--split", choices=("dev", "published-test"), default="dev")
    print(json.dumps(evaluate(parser.parse_args().split), indent=2))
