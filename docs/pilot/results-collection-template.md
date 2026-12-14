# QHL pilot — results collection template

The **coordinator** fills this in by observation. One row **per participant per task**
(so each participant has two rows: their QHL task and their usual-workflow task). All
cells start **blank**. Times are observed, not self-reported. No real data, no names —
participant codes only.

> **Research use only; not a treatment recommendation.** Synthetic data only.

## What each column captures

- **participant** — code (P1, P2, …).
- **task** — A or B.
- **tool** — `qhl` or `usual`.
- **order** — 1 if this was the participant's first task, 2 if second.
- **time_to_complete_case_min** — minutes from starting the case to reading the result.
- **time_locate_verify_citation_min** — minutes to find a cited paper and confirm it
  resolves / matches.
- **candidate_recording_errors_n** — count of mistakes entering the candidate ranking
  (wrong id, wrong order relative to what they intended, typo the app rejected, etc.).
- **missing_data_detected** — did the participant recognise that **Unknown** cells are not
  negatives? `yes` / `no` / `na` (na = usual-workflow arm without the matrix).
- **citation_correct** — did the looked-up citation resolve and match what was shown?
  `yes` / `no` / `partial` / `na`.
- **independent_completion** — did they finish without help? `yes` / `no`.
- **help_needed** — short note on any help given (blank if none).
- **reproducible_after_reopen** — after server restart + reopen, did the frozen ranking,
  its SHA-256, and the result reproduce? `yes` / `no` / `na` (na = usual-workflow arm).
- **notes** — anything else observed.

## Table

| participant | task | tool | order | time_to_complete_case_min | time_locate_verify_citation_min | candidate_recording_errors_n | missing_data_detected | citation_correct | independent_completion | help_needed | reproducible_after_reopen | notes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
|  |  |  |  |  |  |  |  |  |  |  |  |  |
|  |  |  |  |  |  |  |  |  |  |  |  |  |
|  |  |  |  |  |  |  |  |  |  |  |  |  |
|  |  |  |  |  |  |  |  |  |  |  |  |  |
|  |  |  |  |  |  |  |  |  |  |  |  |  |
|  |  |  |  |  |  |  |  |  |  |  |  |  |
|  |  |  |  |  |  |  |  |  |  |  |  |  |
|  |  |  |  |  |  |  |  |  |  |  |  |  |
|  |  |  |  |  |  |  |  |  |  |  |  |  |
|  |  |  |  |  |  |  |  |  |  |  |  |  |
|  |  |  |  |  |  |  |  |  |  |  |  |  |
|  |  |  |  |  |  |  |  |  |  |  |  |  |

## CSV layout (same fields, blank)

Copy into a spreadsheet or `.csv` file to record electronically. Store under participant
codes only; keep it **out of Git**.

```
participant,task,tool,order,time_to_complete_case_min,time_locate_verify_citation_min,candidate_recording_errors_n,missing_data_detected,citation_correct,independent_completion,help_needed,reproducible_after_reopen,notes
,,,,,,,,,,,,
,,,,,,,,,,,,
,,,,,,,,,,,,
,,,,,,,,,,,,
,,,,,,,,,,,,
,,,,,,,,,,,,
,,,,,,,,,,,,
,,,,,,,,,,,,
,,,,,,,,,,,,
,,,,,,,,,,,,
```

**Do not** enter outcome numbers, time-savings estimates, or any conclusion about QHL's
usefulness here. This template records only what was observed during the pilot. Analysis
and any summary come later, after the real pilot has run.
