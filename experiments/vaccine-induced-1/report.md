# For a lab director: can Helios pick better vaccine candidates at a 3-test budget?

_Research use only. Not medical advice or a treatment recommendation._

## The question you asked
After a personalized vaccine, you can only afford to individually test a few of a patient's candidate neoantigens for a **newly detected or increased** T-cell response. At a budget of **3 tests per patient**, does Helios — using the patient's pretreatment evidence, or that plus published evidence — catch at least one responder for **more patients** than the standard binding-prediction ranking does, at the same budget?

## The honest answer
**We cannot answer this on the public data yet**, so we are **not** reporting a number of patients gained or lost, and we make **no claim of benefit**. Reporting a made-up advantage would be worse than saying "not yet."

Why, in one paragraph: the published vaccine trials do report, per candidate, whether a response appeared after vaccination — but the **inputs a ranker needs** (predicted binding strength, tumor expression) are locked inside publisher-licensed supplements or figures, not available as a clean table; the trials with this endpoint are **small and not comparable** (6, 13, 3 patients; different assays, cancers, and vaccine types); one of the few with pre-existing-vs-induced structure (Keskin) is confounded by steroids; the largest (82 patients, NEO-PV-01) gave the vaccine **together with** a checkpoint drug, so you cannot tell the vaccine's effect apart; and the strongest melanoma follow-up (Hu 2021) is the **same patients** as the anchor trial, so it is not independent. Holding out whole patients from so few leaves too little to measure a difference.

## What we did deliver
1. **A source-linked table** (`feasibility.md`) of exactly how many patients and individually tested candidates each publication provides, which have usable pretreatment evidence and a paired pre/post measurement, and which patients overlap across papers.
2. **A pre-registered comparison** (`plan.json`): three rankers (standard binding; pretreatment-evidence model; that plus published evidence), budget 3, measured by "patients with ≥1 confirmed response among their 3 picks," with weights learned on development patients only, held-out patients and their papers kept out of training and retrieval, and picks locked before any outcome is revealed.
3. **A working CPU harness** (`src/vaccine_induced.py`) that runs that comparison the moment a partner provides the data — including an **abstention** option so a patient with no confident candidate is reported "no confident pick," not forced to spend a test.
4. **The exact fields a partner lab must provide** (`partner-request.md`) to turn this from "cannot answer" into "answered."

## The anchor, in plain numbers (Ott 2017 melanoma vaccine)
Six patients completed vaccination. Of 97 individually tested peptides, **58 (60%)** drew a new CD4 T-cell response and **15 of 91 (16%)** a new CD8 response — all absent before vaccination. Note the CD4 rate is so high that **almost any 3 picks would catch a responder**, so the CD4 arm cannot separate rankers; the CD8 arm (16%) is where picking well matters.

## One case where published evidence changed a pick
On our labelled-synthetic demonstration (invented data that only reproduces the public totals — **not a result**), adding published evidence to the model, for one patient, **swapped one candidate out of the three picks for another**. Neither the dropped nor the added candidate was a true responder, so the swap **did not change** whether that patient's picks caught a response. That is the expected behaviour: these neoantigens are almost all unique to one patient, so there is little prior published evidence to borrow — the same lesson our earlier retrieval work found. A real worked case can only come from a real cohort's per-candidate table.

## What it would take to answer it
A partner lab provides one table — one row per tested candidate per patient, **tested-negatives included** — with predicted binding, tumor expression, mutation class, and the paired pre/post response call, plus HLA type and a note of any concurrent therapy and any papers re-reporting the same patients. For a development look, one cohort's table suffices (and is labelled development-only). For a real verdict, on the order of **80–120 patients** from compatible trials are needed. Full specification in `partner-request.md`.

## Bottom line
The benchmark is well-posed, the anchor is solid, and the harness is ready and tested. The public data cannot yet say whether Helios picks better than binding at a 3-test budget, so we say exactly that, name the missing fields, and keep the standard binding ranking as the default with pretreatment evidence shown as cited background. An inconclusive feasibility is a completed experiment.
