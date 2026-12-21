# Helios researcher pilot — package index

This folder is the **four-person usability pilot** for Helios Lab (Helios) tumour-vaccine
cases. It is a **usability and feasibility** pilot, **not** a study of scientific accuracy,
predictive performance, or patient benefit.

> **Research use only; not a treatment recommendation.** Helios claims no clinical effectiveness,
> personalized-vaccine efficacy, or predictive superiority over existing methods. Helios's one
> head-to-head predictive test (Zhao et al. 2026, held-out) was a **negative result** — the
> learned ranking did not beat binding-affinity ranking, so binding-affinity ranking remains
> the default. This pilot measures whether the tool is **usable and feasible**, nothing more.

> **A second, separate pilot exists.** This package tests the *formal* freeze-and-score ranking
> workflow. The human evaluation of **Helios Studio** — whether a researcher reading a Studio case
> comes away believing something the data do not support — is a different instrument with its own
> cases, probes and decision rule: `docs/pilot/studio/`, protocol in
> `experiments/studio-pilot-1/plan.md`.
>
> **A third pilot is designed.** `docs/pilot/processed/README.md` is a randomized crossover that
> times one review — from compatible processed files to a signed shortlist — in a scientist's usual
> tools and in Helios, on matched cases with independent reference answers. None of the three
> pilots has been run.

## Participant and coordinator materials are separate

```
docs/pilot/
├── participant/     ← share individual files as directed below
│   ├── researcher-intro-onepager.md   what Helios is and what the session asks
│   ├── installation-guide.md          NumPy-only install for Windows / macOS / Linux
│   ├── task-A.md                      Task A card — assigned order, NO answers
│   ├── task-B.md                      Task B card — assigned order, NO answers
│   └── feedback-questionnaire.md      post-session questionnaire
└── coordinator/     ← COORDINATOR ONLY — never on a participant screen
    ├── README.md                      master: design, counterbalance, handoff rules
    ├── answer-key.md                  expected results (A = HIT, B = INDETERMINATE)
    ├── scoring-guide.md               timing + yes/no fields + analysis rules
    ├── acceptance-checks.md           the checks to run on the build before any session
    ├── coordinator-checklist.md       per-participant step-by-step
    ├── observations-template.csv      the eight counterbalanced rows to fill in
    ├── qhl_pilot_summary.py           dependency-free counts + paired-time summary
    └── invitation-email-draft.md      honest invitation email with placeholders
```

Prepare the browser before the session. Keep the checkout, this index, the
installation guide and the observations folder with the coordinator. Give
each person the introduction and one assigned task card with its candidate
file. Wait for their saved order before releasing the matching observations.
Provide the questionnaire after both tasks.

The two task cards and the candidate files contain **no answers** — the expected results live
only in the coordinator's [answer key](coordinator/answer-key.md). The participant chooses
**Blinded evaluation** when creating the Helios case, and the coordinator releases the measured
observations **only after** the ranking order is saved and frozen.

## The practice data is synthetic

Both tasks use **invented (synthetic)** data in `examples/vaccine-cases/pilot-tasks/`:

- **Task A** — patient `PILOTA`, candidates Q9 K7 V4 M2; assigned order **K7 → M2 → Q9 → V4**.
- **Task B** — patient `PILOTB`, candidates N8 T6 R5 F3; assigned order **T6 → F3 → N8 → R5**.

Each task has a participant-facing `candidates.csv` and a coordinator-released
`observations.csv`. No real patient data is used, created, or needed. Keep any real data **out
of this repository** — private case files live under the server's `--work-dir`, outside Git.

## How to read a comparison result (the real UI terms)

When a frozen ranking is compared against measured outcomes at **budget 3**, the app reports one
verdict per method, exactly as shown on the page:

- **hit** — a measured responder sits in the frozen top-3.
- **miss** — the whole top-3 is **measured** and none responded.
- **indeterminate** — no measured responder in the top-3, **but** a slot is still unmeasured, so
  a miss cannot be established.

Measured and unmeasured denominators are reported **separately**, the ranking is scored **exactly
as frozen**, and a responder outside the top-3 is reported at its **true rank**. The ranking
must be **frozen before any outcome is imported** (write-once), and an outcome shown before the
freeze permanently marks the case as not verifiably blinded.

## Reproducibility

The two tasks are driven end to end on a clean NumPy-only install, in a real browser, by
`tests/browser_pilot_tasks.cjs`, which checks the verdicts against the answer key and confirms
each case reproduces (order, SHA-256, verdict) after a server restart. Run the full
[acceptance checks](coordinator/acceptance-checks.md) on your pinned build before any session.
