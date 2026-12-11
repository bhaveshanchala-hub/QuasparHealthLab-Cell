# Coordinator checklist: expert-review pilot 1

Tick each item and keep the dated copy with the private pilot records (outside Git).

## Before inviting anyone
- [ ] Read `plan.md` and `plan.json`. Any change must be made **now**, before registration.
- [ ] Run `python src/helios_review_pilot.py select` and confirm it reports `matches_committed_selection: true`.
- [ ] Run `python src/helios_evidence2_integrity.py check --stage judging:dev` and confirm it passes. Packets are built only from consistent judging inputs.
- [ ] Register the plan: `python src/helios_review_pilot.py register --by "<your name>"`. Commit `registration.json`.
- [ ] Record the commit hash of the registration somewhere outside this machine (for example, an email to yourself and one collaborator).
- [ ] Fill in the bracketed fields of `reviewer-invitation.md`. Decide on any honorarium.
- [ ] Decide how reviewers will reach the page. It runs only on this machine (`python src/workspace.py serve --review-study pilot-1`), so they will need sessions in person or a supervised screen share. Hosting for remote reviewers would be a deployment and needs separate approval, institutional sign-in and encrypted transport.

## Recruiting (3 minimum, 4 recommended)
- [ ] Each candidate meets the qualification in `plan.json` and was not involved in writing questions or building Helios.
- [ ] Send the invitation and instructions. Record who was invited and when; do not record this in Git.
- [ ] After registration, verify each reviewer against a public record (institutional page, ORCID, publication list):
      `python src/helios_review.py --study pilot-1 verify-reviewer <id> --by "<your name>" --evidence "<where you checked>"`
- [ ] If a reviewer loses their access code: `python src/helios_review.py --study pilot-1 reissue-code <id> --by "<your name>"`.

## During the pilot
- [ ] Each week, run `python src/helios_review_pilot.py status`. Check progress and `registration_problems` (it must be empty), and confirm the history chain is intact.
- [ ] Record the chain head shown by `status` outside the machine each week.
- [ ] When disagreements appear, assign adjudicators:
      `python src/helios_review.py --study pilot-1 assign-open --by "<your name>"`
      or assign one question at a time with `assign-adjudicator`. Never assign someone who reviewed or recused from the question; the tool refuses this anyway.
- [ ] Do not look at individual reviews or tell reviewers how others answered. Do not discuss questions with reviewers until the pilot is closed.
- [ ] If a reviewer reports a technical problem, fix it without changing `plan.json`, `plan.md` or `selection.json`.

## Closing
- [ ] Stop when at least 36 of the 40 questions have two original reviews and every disagreement is adjudicated, or at the agreed end date.
- [ ] Collect each reviewer's free-text feedback and record it:
      `python src/helios_review_pilot.py feedback <id> --file <notes.txt> --by "<your name>"`
- [ ] Run `python src/helios_review_pilot.py report --write`. The decision (`proceed`, `revise_and_repilot`, `rethink` or `incomplete`) follows from the registered rule. Do not reinterpret it.
- [ ] Commit only the aggregate report (no question text, no reviewer names, no individual decisions) to `experiments/evidence-review-pilot-1/`, together with a short note on what the flags and feedback showed.
- [ ] If the decision is `proceed`, the full development review starts in the **benchmark** history (`.data-cache/expert-review/`), and pilot participants skip the 40 pilot questions there.
- [ ] If the decision is `revise_and_repilot`, write pilot 2 (new folder, 40 new questions, new registration) **before** changing the instructions in the page.

## Never
- Never export or install pilot reviews as answer keys. The tool refuses this; do not work around it.
- Never generate, simulate or fill in reviewer answers.
- Never use automated judging on these questions.
- Never commit the private pilot history, reviewer identities or free-text feedback.
