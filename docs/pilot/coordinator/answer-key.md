# Helios pilot — answer key (COORDINATOR ONLY)

> **Never show this page to a participant.** It reveals the expected results. The participant
> task cards ([task-A](../participant/task-A.md), [task-B](../participant/task-B.md)) and the
> candidate files contain **no answers** by design.

Score each participant's **own recorded order** in Helios. Other displayed methods can give
different answers; use the recorded-order row. Both tasks deliberately shuffle the CSV rows and
use an assigned order that is **not** a sort by the invented `predicted_binding_nm` column, so a
participant who silently re-sorts will not match. The first three positions stay fixed even when
a response is missing.

## Task A — PILOTA / S1

- Assigned saved order: **K7, M2, Q9, V4**. First three: **K7, M2, Q9**.
- Observations: M2 **yes**, V4 **no**, K7 **blank (unknown)**, Q9 **no**.
- **K7** is the unmeasured candidate. Across the full case: **3 measured, 1 unmeasured**.
- Measured positives in the first three: **1** (M2). First measured positive: **M2 at rank 2**.
- **Verdict: HIT** (a measured positive sits in the first three).

## Task B — PILOTB / S1

- Assigned saved order: **T6, F3, N8, R5**. First three: **T6, F3, N8**.
- Observations: F3 **no**, R5 **yes**, T6 **blank (unknown)**, N8 **no**.
- **T6** is the unmeasured candidate. Across the full case: **3 measured, 1 unmeasured**.
- Measured positives in the first three: **0**. First measured positive: **R5 at rank 4**
  (outside the first three).
- **Verdict: INDETERMINATE** — the first three hold no measured positive, but T6's missing
  response prevents a definite miss.

## Independently verified on the corrected build

Both cases were driven end to end in a real browser on a clean NumPy-only install by
`tests/browser_pilot_tasks.cjs`, which reproduces Task A = **HIT** (first positive M2 at rank 2)
and Task B = **INDETERMINATE** (first positive R5 at rank 4), and confirms both reproduce
unchanged (same order, SHA-256 and verdict) after the server is stopped and restarted on the
same work directory. The per-participant expected answers above are what a correct completion
should report.
