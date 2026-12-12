"""Development-only comparison of two ways to decide whether to show BM25's top citation.

Run: python src/evidence_answerability_experiment.py
Use --write to replace experiments/evidence-library-1/answerability-dev-cv.json.
The shipped search, official benchmark, and model weights are never changed.
"""

import argparse
import hashlib
import json
from collections import Counter

import numpy as np

import helios_evidence as he


OUTPUT = he.EXP / "answerability-dev-cv.json"
FOLDS = 5


def examples():
    """Use only the pre-existing development-ID allowlist; both rules rank the same fixed library."""
    library = he.load_library()
    index = he.Index(library)
    dev_ids = set(he.load_model()["fitted_on"]["question_ids"])
    rows = []
    for question in he.load_questions()["questions"]:
        if question["id"] not in dev_ids:
            continue
        text = question["question"]
        gold = question["gold_claims"]
        scores = index.bm25(text)
        order = sorted(range(index.N), key=lambda i: (-scores[i], index.ids[i]))
        top, second = order[:2]
        mass = index.query_idf_mass(text)
        terms = set(he.hb.tokenize(text)) & set(index.toks[top])
        features = [scores[top] / mass, (scores[top] - scores[second]) / mass,
                    sum(index.idf[t] for t in sorted(terms)) / mass]
        # For no-answer items, include the closest retrieved family too. Multiple gold/writer
        # references link their families together instead of putting them on opposite sides.
        claim_ids = set(gold) | set(question.get("writer_key") or []) | {index.ids[top]}
        families = {index.claims[index.pos[cid]]["study_family"] for cid in claim_ids}
        rows.append({"id": question["id"], "families": families, "features": features,
                     "answerable": bool(gold), "right_top": index.ids[top] in gold})
    if {r["id"] for r in rows} != dev_ids or len(rows) != len(dev_ids):
        raise ValueError("Development IDs are missing or duplicated")
    return rows


def grouped_folds(rows):
    components = []
    for row in rows:
        joined = set(row["families"])
        remaining = []
        for component in components:
            if component & joined:
                joined.update(component)
            else:
                remaining.append(component)
        components = remaining + [joined]
    family_group = {family: min(group) for group in components for family in group}
    groups = [family_group[min(row["families"])] for row in rows]
    sizes = Counter(groups)
    if len(sizes) < FOLDS:
        raise ValueError("Too few disjoint study groups for five folds")
    counts = [0] * FOLDS
    assignment = {}
    for group in sorted(sizes, key=lambda g: (-sizes[g], hashlib.sha256(g.encode()).hexdigest())):
        fold = min(range(FOLDS), key=lambda k: counts[k])
        counts[fold] += sizes[group]
        assignment[group] = fold
    return groups, np.array([assignment[g] for g in groups])


def answer_with_logistic(train, targets, test):
    """Fixed C=1 logistic regression on training-fold standardized features, unpenalized intercept."""
    center = train.mean(axis=0)
    scale = train.std(axis=0)
    scale[scale == 0] = 1
    design = np.column_stack((np.ones(len(train)), (train - center) / scale))
    regularizer = np.eye(design.shape[1])
    regularizer[0, 0] = 0
    weights = np.zeros(design.shape[1])
    for _ in range(50):
        logits = np.clip(design @ weights, -40, 40)
        probability = 1 / (1 + np.exp(-logits))
        gradient = design.T @ (probability - targets) + regularizer @ weights
        curvature = probability * (1 - probability)
        hessian = design.T @ (curvature[:, None] * design) + regularizer
        step = np.linalg.solve(hessian, gradient)
        weights -= step
        if np.max(np.abs(step)) < 1e-8:
            break
    else:
        raise RuntimeError("Logistic regression did not converge")
    return (weights[0] + (test - center) / scale @ weights[1:]) >= 0


def summarize(answered, answerable, right_top):
    correct = (answered & right_top) | (~answered & ~answerable)
    return {"correct_decisions": int(correct.sum()), "questions": len(answered),
            "answered": int(answered.sum()), "correct_answers": int((answered & right_top).sum()),
            "unsupported_answers": int((answered & ~right_top).sum()),
            "declined_answerable": int((~answered & answerable).sum()),
            "declined_unanswerable": int((~answered & ~answerable).sum())}, correct


def evaluate():
    rows = examples()
    groups, folds = grouped_folds(rows)
    features = np.array([r["features"] for r in rows])
    answerable = np.array([r["answerable"] for r in rows])
    right_top = np.array([r["right_top"] for r in rows])
    baseline, logistic = np.zeros(len(rows), dtype=bool), np.zeros(len(rows), dtype=bool)
    splits = []
    for fold in range(FOLDS):
        mask = folds == fold
        train, test = np.flatnonzero(~mask), np.flatnonzero(mask)
        train_families = set.union(*(rows[i]["families"] for i in train))
        test_families = set.union(*(rows[i]["families"] for i in test))
        if train_families & test_families or len(set(right_top[train])) != 2:
            raise ValueError("Invalid family partition or single-class training fold")
        threshold = he._best_threshold(list(zip(features[train, 0], right_top[train])), ~answerable[train])
        baseline[test] = True if threshold is None else features[test, 0] >= threshold
        logistic[test] = answer_with_logistic(features[train], right_top[train], features[test])
        splits.append({"fold": fold + 1, "train_questions": len(train), "test_questions": len(test),
                       "test_groups": len({groups[i] for i in test}),
                       "ids": sorted(rows[i]["id"] for i in test)})
    baseline_summary, baseline_ok = summarize(baseline, answerable, right_top)
    logistic_summary, logistic_ok = summarize(logistic, answerable, right_top)
    return {
        "scope": "Exploratory grouped cross-validation on automated development keys. Not a deployed model.",
        "target": "Answer only when the fixed BM25 top passage is an accepted reference; no passage is generated.",
        "decision_metric": "Correct if answering with a keyed top passage or declining a question without an answer.",
        "comparison": "Same full library and BM25 ranking for both arms. Both fit only on the other folds' questions.",
        "groups": "Connected components of gold, writer-key and BM25-top study families; five size-balanced folds.",
        "limits": "Questions share authorship and writing conventions. The fixed library is searchable in every fold. "
                  "Family grouping does not separate every topic. These are not independent expert keys or clinical outcomes.",
        "recipe": "One ridge logistic classifier (C=1, cutoff 0.5) on top BM25 score and top-two margin divided "
                  "by query IDF mass, plus top-passage query-term IDF coverage. Standardize on each training fold.",
        "questions": len(rows), "groups_count": len(set(groups)), "answerable": int(answerable.sum()),
        "unanswerable": int((~answerable).sum()), "baseline_training_fold_bm25_threshold": baseline_summary,
        "candidate_ridge_logistic": logistic_summary,
        "candidate_gained": int((logistic_ok & ~baseline_ok).sum()),
        "candidate_lost": int((baseline_ok & ~logistic_ok).sum()),
        "folds": splits,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="save the development-only evaluation record")
    args = parser.parse_args()
    receipt = json.dumps(evaluate(), indent=2) + "\n"
    print(receipt, end="")
    if args.write:
        OUTPUT.write_text(receipt, encoding="utf-8")
