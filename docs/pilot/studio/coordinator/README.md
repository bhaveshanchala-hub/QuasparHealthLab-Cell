# Coordinator — Helios Studio pilot 1

**Participants must not see this folder.** It names what the pilot is looking for, which would
change what they look at.

Read `experiments/studio-pilot-1/plan.md` first; it is the registered protocol and this file only
says how to carry it out.

## Before anyone is contacted

1. Work through `acceptance-checks.md`. Every check must pass.
2. Get `invitation-draft.md` approved by the lab director. **No researcher is contacted before
   that approval**, and nothing in this package authorises contacting one.
3. Build the materials:

   ```bash
   python -I src/studio_pilot.py materials --out ~/studio-pilot-materials
   ```

   That writes `case-A/` and `case-B/` — exactly what a participant is given — plus a separate
   `coordinator-release/` folder holding each case's corrected T-cell table. You hand that over
   after the duplicate row has been found. It never goes in a participant's case folder.

4. Register the plan, which freezes it:

   ```bash
   python -I src/studio_pilot.py register --by "Your Name"
   ```

   This records the SHA-256 of `plan.md`, `plan.json` and `answer-key.json`. Scoring refuses to
   run before this, and refuses afterwards if any of the three changes. If you must change the
   plan after registering, that is a new pilot with a new id — not an edit.

5. Print the assignment:

   ```bash
   python -I src/studio_pilot.py sequences --n 8
   ```

   Use four or eight participants. Any other number leaves the counterbalance unbalanced, and the
   output says so.

## Running one session

Follow `checklist.md` line by line. The three rules that matter most:

- **Do not explain a screen during a task.** If a participant asks, write down what they asked
  and say you cannot answer until the end. That question is data.
- **Do not correct a wrong answer**, during the task or between the tasks. Both tasks must be
  answered from the same starting knowledge.
- **Write down what happened, not what you think it meant.** "Said the 148 nM looked measured"
  belongs in the notes; "misread prediction as measurement" belongs in the scoring afterwards.

Hand the participant, in order: the intro one-pager, the installation guide (Helios task only),
the task card for their case **and arm**, and the answer sheet. The questionnaire comes after
both tasks.

The duplicate row in `tcell.csv` is planted. In the Studio arm, Helios refuses the import and
names the duplicated target. In the manual arm nothing refuses anything — the participant either
notices or does not. Either way, once they have answered question 5 for that task, give them
that case's `coordinator-release/case-<id>/tcell.csv`, which is the corrected table, and let
them finish.

## After the sessions

1. Type the answers into a copy of `observations-template.csv`. One row per marked statement.
   Score the open probes separately, following `scoring-guide.md`.
2. Check the arithmetic on made-up input first if you want to:

   ```bash
   python -I src/studio_pilot.py score --obs rehearsal.csv --rehearsal
   ```

   Rehearsal output is stamped `rehearsal: true, researcher_data: false` and may not be written
   to `experiments/studio-pilot-1/result.json`; the tool refuses that.
3. Score for real:

   ```bash
   python -I src/studio_pilot.py score --obs observations.csv --out experiments/studio-pilot-1/result.json
   ```

4. The result carries a `decision`. Two of the four **proceed** conditions are yours to confirm,
   not the scorer's, and the result names them: that every participant finished both tasks with
   no screen explained, and that no participant wrote one of the six readings in free text.
5. Write the report against the registered plan. Report the decision the rule gives, including
   when it is *revise* — especially when it is *revise*.

## What not to do

- Do not pool results from two wordings of the same screen. A wording change ends that pilot.
- Do not drop a participant because their answers are inconvenient. Record a withdrawal as a
  withdrawal, with the reason as given.
- Do not fill in a missing answer. Missing stays missing.
- Do not describe the paired time difference as a time saving. The design cannot establish one.
- Do not let anything from this pilot be described as evidence about vaccine efficacy.
