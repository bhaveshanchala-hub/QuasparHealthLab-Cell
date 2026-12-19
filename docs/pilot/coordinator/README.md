# Helios four-person usability pilot — coordinator master

**Coordinator only. Never put any file in this folder on a participant's screen** — the
[answer key](answer-key.md) and [scoring guide](scoring-guide.md) reveal the expected results.

## What this pilot can and cannot show

It asks whether a researcher can **preserve an assigned candidate order** and **correctly
interpret incomplete synthetic observations** without coaching, with **Helios** compared against
**each person's usual workflow**. It measures documentation and interpretation usability on a
small sample. It **cannot** establish predictive accuracy, clinical benefit, efficiency at
scale, or the quality of literature retrieval.

> **Research use only; not a treatment recommendation.** Helios claims no clinical effectiveness,
> personalized-vaccine efficacy, or predictive superiority. Its one head-to-head predictive
> test (Zhao et al. 2026, held-out) was a **negative result** — the learned ranking did not
> beat binding-affinity ranking, so binding-affinity ranking remains the default.

## Design — four participants, two counterbalanced tasks

Two synthetic tasks of comparable shape (four candidates, one unmeasured response each):
**Task A (PILOTA)** and **Task B (PILOTB)**. Each participant does **both** tasks — one with
Helios, one with their usual workflow — with task and tool order counterbalanced:

| Participant | Period 1 | Period 2 |
|---|---|---|
| P1 | Task A · usual workflow | Task B · Helios |
| P2 | Task B · Helios | Task A · usual workflow |
| P3 | Task B · usual workflow | Task A · Helios |
| P4 | Task A · Helios | Task B · usual workflow |

Assign participants in enrollment order. This balances task and tool across periods so a
simple A-vs-B or QHL-vs-usual difference is not confounded by order.

## Before you invite anyone

1. **Run the [acceptance checks](acceptance-checks.md)** against the exact build you will use.
   Two data-integrity defects were found on commit `f8a1950` and corrected afterwards — confirm
   the corrected behaviour on your build before any session. Keep testing separate from
   participant sessions.
2. **Pin one tested build** for all sessions. Record its full commit, date, OS and browser in
   your notes. Use **coded IDs only**; never ask for real patient records. Arrange voluntary
   participation and follow your institution's review and consent process.
3. **Prepare the app** before timing. Use Python 3.12 with NumPy 1.26.4 in a virtual
   environment (see [the participant installation guide](../participant/installation-guide.md)),
   a **separate empty work directory per participant** outside the repository, and a separate
   directory for your own practice. No model, licensed workbook or extra library is needed.

## What to hand out, and when

Give **one task card at a time** — never the next card, and never anything in this folder:

- Task A → [`participant/task-A.md`](../participant/task-A.md) + `examples/vaccine-cases/pilot-tasks/task-A/candidates.csv`
- Task B → [`participant/task-B.md`](../participant/task-B.md) + `examples/vaccine-cases/pilot-tasks/task-B/candidates.csv`

**Release the observations only after the order is saved.** Start the timer as the participant
opens the card. When they show you the saved/frozen order (and, for Helios, its SHA-256), **pause
timing, keep a fixed copy of that order**, and only then hand over the matching observations
file:

- Task A observations → `examples/vaccine-cases/pilot-tasks/task-A/observations.csv`
- Task B observations → `examples/vaccine-cases/pilot-tasks/task-B/observations.csv`

Resume timing when the observations become available. **Never correct a mistake during a task.**
Hold all correctness feedback until both of the participant's tasks are finished.

## Recording and scoring

Record each session into a working copy of [`observations-template.csv`](observations-template.csv)
(eight assigned rows). The field definitions, the private answer key, and the analysis rules
are in the [scoring guide](scoring-guide.md) and [answer key](answer-key.md). For a local
summary of counts and paired times (no packages required):

```bash
python qhl_pilot_summary.py observations-template.csv
```

The script reads only the observations file; it never opens a case. Accuracy and problem notes
are **human-scored** against the answer key.

## After both tasks

Ask which step was most confusing, what they would change, and whether they would use the
workflow again. Record problems without names. Report counts, missing observations, and
individual time differences **with their limitations** — four people cannot support a general
efficiency or accuracy claim.
