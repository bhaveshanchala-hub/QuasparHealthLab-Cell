# Expert-review pilot 1: plan

**Status: written and committed before any pilot review. Not yet registered.** Registration (`python src/helios_review_pilot.py register --by NAME`) records the SHA-256 of this file, `plan.json` and `selection.json`. The review tool refuses pilot reviews until then, and again if any of the three files changes.

## Why

The evidence-library-2 benchmark needs reference answers ("keys") for 886 questions. Automated judging of this material was stopped by a model safeguard and will not be retried, so the keys must come from qualified researchers: about 1,800 independent reviews plus adjudications. Before asking for that much expert time, we need to know three things:

1. Do two qualified reviewers, each working alone from the same evidence, reach the same verdict often enough for expert keys to be usable?
2. How long does one question take?
3. What is wrong with the questions (ambiguous wording, conclusions the entries cannot test, missing context)?

This pilot answers those questions on 40 development questions. **It produces no answer keys and measures no Helios method.**

## Questions

There are 40 written development questions, chosen by the deterministic rule in `selection.json`:

- every evidence category (12) is covered, with 2 to 5 questions each;
- the 40 questions come from 40 different study families;
- verdict types are mixed (15 intended supported, 11 contradicted, 14 insufficient; the intended verdict is used only for balance and is never shown or scored);
- 276 candidate entries in total, 4 to 9 per question.

Recompute the selection with `python src/helios_review_pilot.py select`; it must report `matches_committed_selection: true`.

## Reviewers and procedure

- **Reviewers.** At least 3 qualified reviewers; 4 are recommended. The qualification is in `plan.json`, and the coordinator verifies it against a public record.
- **Independent reviews.** Each question gets 2 independent reviews in the `/review` page. A reviewer never sees another reviewer's decision, any automated assessment or the question writer's intended answer.
- **Corrections.** The first submission is the original review and is kept. A correction is allowed only before anyone else has reviewed the question, and is recorded separately.
- **Adjudication.** Disagreements go to a third reviewer, assigned by the coordinator, who did not review that question. Only that reviewer sees the two reviews, without names.
- **What is recorded:** time per review (seconds from opening the question to recording it), labels, verdict, directness, missing evidence, confidence, comment, and an optional flag on the question itself. At the end, each reviewer's free-text feedback is also recorded.

## Measures and decision rule (fixed before any review)

**Primary measure:** Krippendorff's alpha (nominal) on the verdict, computed from original reviews only, with a bootstrap 95% interval.

| Outcome | Condition | Consequence |
|---|---|---|
| incomplete | fewer than 36/40 questions have two original reviews | no decision |
| **proceed** | alpha ≥ 0.67 **and** lower 95% bound ≥ 0.50 **and** median ≤ 20 min per review **and** fewer than 8 questions flagged by both reviewers | start the full development review with the same instructions |
| **revise and re-pilot** | anything between | revise instructions or question format; pilot 2 on 40 new questions; no pooling if the instructions changed |
| **rethink** | alpha < 0.40 | do not start the full review; redesign the questions first |

Secondary measures (reported, not decisive except as stated above):

- alpha on the four labels and on applicability;
- how often originals differ (verdict, labels, directness);
- the adjudication rate;
- time per review (median and interquartile range) and total hours;
- missing-evidence notes;
- question flags;
- agreement by category (descriptive only).

**What 40 questions can tell us.** The 95% interval on alpha is about ±0.2 wide. In a design simulation on abstract categories (`design-operating-characteristics.json`; no question was labelled), the rule:

- proceeds 85% of the time when true alpha is about 0.81;
- proceeds 22% of the time at about 0.64;
- proceeds 3% of the time at about 0.49;
- never proceeds at 0.35 or below.

Borderline agreement therefore leads to a revision rather than to a large review on uncertain footing. This is deliberate.

## Separation from the benchmark

- **Private history.** The pilot has its own history in `.data-cache/expert-review-pilot-1/`, which is private and outside Git.
- **No keys.** Export and install of keys are refused in code. Nothing from the pilot enters `key-sources-dev.json` or a key ledger.
- **Benchmark requirements unchanged.** Two independent reviews per question in the benchmark's own history, adjudication, and the human-only key policy (`experiments/evidence-library-2/key-policy.json`) all still apply.
- **No repeat reviews.** Pilot participants do not review or adjudicate the 40 pilot questions again in the full review.

## Resources

- 80 independent reviews, plus adjudications (perhaps 10 to 25, depending on agreement).
- Time per review is unknown; measuring it is one aim of the pilot. A planning range of 10 to 20 minutes gives 13 to 27 reviewer-hours plus adjudication.
- About 6 to 9 hours for each of 3 reviewers, or 4 to 7 hours each with 4.
- Coordinator time: about 4 hours, on verification, assignment, feedback and the report.
