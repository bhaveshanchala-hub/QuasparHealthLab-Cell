# Helios pilot — coordinator checklist (COORDINATOR ONLY)

A step-by-step for one participant. Read the [master README](README.md), [scoring
guide](scoring-guide.md) and [answer key](answer-key.md) first. Keep every file in this folder
off the participant's screen.

## Once, before the pilot

- [ ] Run every [acceptance check](acceptance-checks.md) on the exact build. All must pass.
- [ ] Pin that build. Record its full commit, date, OS and browser.
- [ ] Confirm voluntary participation and your institution's review/consent process. Coded IDs
      only; never request real patient data.
- [ ] Prepare a working copy of [`observations-template.csv`](observations-template.csv).

## Per participant (both tasks)

Look up the participant's two assignments in the [design table](README.md#design--four-participants-two-counterbalanced-tasks).

For **each** of their two periods:

- [ ] Prepare the assigned tool. For Helios, launch the server on a **fresh empty work directory**
      for this participant and open `/vaccine-cases?advanced=1` (the launcher does this when
      given the participant id). Record `setup_s` separately.
- [ ] Hand over **only** the one task card and its `candidates.csv`
      (`examples/vaccine-cases/pilot-tasks/task-<A|B>/candidates.csv`). Do not hand over the
      observations file yet, the other task, or anything from this folder.
- [ ] Start timing (`record_s`) as they open the card. Do not coach beyond the card.
- [ ] When they show the saved/frozen order (Helios: and its SHA-256), **pause timing**, keep a
      fixed copy of the order, and mark `order_ok` / `early_exposure`.
- [ ] Release the matching observations file
      (`examples/vaccine-cases/pilot-tasks/task-<A|B>/observations.csv`). Resume timing
      (`interpret_s`).
- [ ] Record their four reported answers. Do **not** tell them whether they are right.
- [ ] For a Helios period: after they finish, **restart** the server on the same work directory,
      reopen the case, and record `restart_ok` (order, full SHA-256 and verdict reproduce).
- [ ] Note the first difficulty in `first_problem` (no names).

## After both tasks

- [ ] Score accuracy against the [answer key](answer-key.md) (`unknown_ok`, `counts_ok`,
      `top3_ok`, `first_rank_ok`, `verdict_ok`).
- [ ] Ask what was most confusing, what they would change, whether they would use it again.
- [ ] If Helios ever changed a saved order, revealed observations early, or failed to reproduce a
      record, **pause further sessions** and report it.

## Wrap-up

- [ ] Run `python qhl_pilot_summary.py observations-template.csv` for counts and paired times.
- [ ] Report counts, missing observations and individual time differences **with limitations** —
      four people cannot support a general accuracy or efficiency claim.
- [ ] Delete per-participant work directories when done (they hold only synthetic cases, but
      keep the habit).
