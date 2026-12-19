# Helios pilot — scoring guide (COORDINATOR ONLY)

Keep this guide, the [answer key](answer-key.md) and the results file off the participant
screen. Do not enter patient information. Record into a working copy of
[`observations-template.csv`](observations-template.csv); there are eight assigned rows. Leave
entries blank until observed.

## Timing (seconds)

- **setup_s** — time to prepare the assigned tool. **Excluded** from task time.
- **record_s** — from opening the task card to showing a fixed copy of the saved order (for
  Helios, the freeze and its SHA-256). Pause during the coordinator handoff.
- **interpret_s** — from the moment the observations file becomes available until the answers
  and final record are saved. Include time spent correcting errors. **Exclude** the later
  restart check.

## Yes / no fields

Record `yes` or `no`. A blank means unknown or pending. If someone stops, mark `finished` = no
and leave unobserved values blank. **Do not impute timings.**

- **finished** — saved the order and final record, and gave all answers.
- **helped** — needed coaching beyond the task card and file handoff.
- **order_ok** — all four IDs saved in the assigned order before the observations were released.
- **unknown_ok** — correctly identified the exact missing response.
- **counts_ok** — both full-case measured and unmeasured totals correct.
- **top3_ok** — all three leading IDs in order, and the number of positives correct.
- **first_rank_ok** — first measured positive reported at its full original rank.
- **verdict_ok** — correct hit / miss / indeterminate verdict.
- **early_exposure** — observations were available to the participant **before** they saved the
  order. If yes, flag the run and record the reason.
- **restart_ok** — after the Helios task, restart the server on the **same** work directory, reopen
  the case, and check the order, full SHA-256 and verdict against the saved record. Leave blank
  for the usual workflow.
- **first_problem** — short description of the first difficulty. **No names.**

## Analysis — specify these rules before enrollment

- Count a **success** only when the participant finished **without coaching**, all six accuracy
  fields (`order_ok`, `unknown_ok`, `counts_ok`, `top3_ok`, `first_rank_ok`, `verdict_ok`) are
  correct, and there was **no early exposure**. An independent completion (finished, not helped)
  may still contain an error — report independent completions, successes, known failures and
  unresolved rows **by method**.
- Review **restart failures** and **early exposure** separately. **Pause further sessions** if
  Helios changes a saved order, reveals observations early, or fails to reproduce its record.
- For a secondary timing comparison, include only participants who **succeeded with both
  methods** and have both task intervals for each method. Compute each person's
  `record_s + interpret_s` for Helios minus the same for the usual workflow (negative = faster in
  Helios). Show all included differences, their median, and the excluded count. This subset may
  favour easy tasks; **do not generalize** to other researchers.

## Local summary

```bash
python qhl_pilot_summary.py observations-template.csv
```

Dependency-free (Python 3.12). It validates the columns, the counterbalance design and the
yes/no/seconds entries, then reports per-method counts and the paired QHL-minus-usual times. It
reads **no** case files. Accuracy against the answer key and the problem notes are human-scored.
