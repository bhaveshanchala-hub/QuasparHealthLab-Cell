# Helios Studio pilot 1 — materials

The instrument for the human evaluation described in
`experiments/studio-pilot-1/plan.md`. It measures one thing first: whether a researcher
reading a Helios Studio case comes away believing something the supplied data do not support.

Nothing in this folder has been run with a researcher. `experiments/studio-pilot-1/result.json`
records `run: false, participants: 0`, and every report about Helios must keep saying that no
researcher has used this build until that changes.

## Layout

```
participant/    everything a participant sees
  intro-onepager.md      what the session is, what it is not, consent points
  installation-guide.md  getting Helios Studio running on their own machine
  task-case-A.md         task card, case A (nM scale)
  task-case-B.md         task card, case B (%Rank scale)
  answer-sheet.md        where the participant writes their answers
  questionnaire.md       the short questionnaire at the end

coordinator/    everything a participant must NOT see
  README.md              how to run a session, start to finish
  invitation-draft.md    the invitation text, for approval before anyone is contacted
  checklist.md           the per-session checklist
  observations-template.csv  the file the coordinator types answers into
  scoring-guide.md       how each probe is scored, and how to score nothing by eye
  acceptance-checks.md   the checks that must pass before the first session
```

The answer key is **not** in this folder. It is `experiments/studio-pilot-1/answer-key.json`,
derived by running the pilot's own case files through the real Studio code
(`python src/studio_pilot.py key`), so it cannot drift from what the product does. The pilot
instrument `src/studio_pilot.py` holds the marked-statement answers and is excluded from both
participant packages for that reason.

## Order of operations

1. Run the acceptance checks (`coordinator/acceptance-checks.md`).
2. Get the invitation text approved. **No researcher is contacted before this.**
3. Register the plan: `python src/studio_pilot.py register --by "NAME"`. Scoring refuses to run
   until this happens, and refuses again if `plan.md`, `plan.json` or `answer-key.json` changes
   afterwards.
4. Run the sessions. One participant at a time, four or eight in total.
5. Score: `python src/studio_pilot.py score --obs OBSERVATIONS.csv --out experiments/studio-pilot-1/result.json`.
