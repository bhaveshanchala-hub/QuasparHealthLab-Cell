# QHL researcher pilot — package index

This folder is the **first researcher-pilot package** for Quaspar Health Lab (QHL)
tumour-vaccine cases. It is a **usability and feasibility** pilot with **3–5 university
cancer-research labs**. It is **not** a study of scientific accuracy, predictive
performance, or patient benefit.

> **Research use only; not a treatment recommendation.** QHL does not claim clinical
> effectiveness, personalized-vaccine efficacy, or predictive superiority over existing
> methods. QHL's one head-to-head predictive test (Zhao et al. 2026, held-out) was a
> **negative result** — the learned ranking did not beat binding-affinity ranking, so
> binding-affinity ranking remains the default. This pilot measures whether the tool is
> **usable and feasible**, nothing more. See each document for the plain statement.

## What is in this package

| # | File | For whom | Purpose |
|---|---|---|---|
| 1 | [researcher-intro-onepager.md](researcher-intro-onepager.md) | Participant | One page: what QHL is, what the pilot asks (~60–90 min), what it does not claim |
| 2 | [installation-guide.md](installation-guide.md) | Participant | NumPy-only install for Windows / macOS / Linux, launch, open, stop |
| 3 | [participant-task-sheet.md](participant-task-sheet.md) | Participant | Step-by-step for the two practice tasks, with blanks to record answers |
| 4 | [coordinator-checklist.md](coordinator-checklist.md) | Coordinator | Consent, data handling, counterbalancing, run/observe/stop, reset |
| 5 | [feedback-questionnaire.md](feedback-questionnaire.md) | Participant | Blank Likert + SUS-style + free-text questionnaire |
| 6 | [results-collection-template.md](results-collection-template.md) | Coordinator | Blank table/CSV for the measures the coordinator records |
| 7 | [invitation-email-draft.md](invitation-email-draft.md) | Coordinator | Short, honest invitation email with placeholders |

## The practice data is synthetic

Both practice tasks use **invented (synthetic) data**. The two fixtures are the
four-candidate check at
`examples/vaccine-cases/four-candidate-check/` and a comparable relabelled set the
coordinator prepares (see the [coordinator checklist](coordinator-checklist.md)).
No real patient data is used, created, or needed. Keep any real data **out of this
repository** — private case files live under the server's `--work-dir`, which is outside
Git.

## How to read a comparison result (the real UI terms)

When a frozen ranking is compared against measured outcomes at **budget 3**, the app
reports one verdict per method, exactly as shown on the page:

- **hit** — a measured responder sits in the frozen top-3.
- **miss** — the whole top-3 is **measured** and none responded.
- **indeterminate** — no measured responder in the top-3, **but** a slot is still
  unmeasured, so a miss cannot be established.

Measured and unmeasured denominators are reported **separately**, the ranking is scored
**exactly as frozen**, and a responder outside the top-3 is reported at its **true rank**.
The ranking must be **frozen before any outcome is imported** (write-once).
