# QHL pilot — participant task sheet

You will complete **two short practice tasks** on **synthetic (invented) data**. Your
coordinator will tell you **which task to do first** and **which tool to use for each**
(QHL, or your usual workflow) — see the order they give you. The two tasks are built to be
of **comparable difficulty**, so order does not matter for the comparison.

> **Research use only; not a treatment recommendation.** All data here is invented. Nothing
> on screen is a real patient result, and nothing says anything about vaccine response or
> patient benefit.

Fill in the blanks as you go. Write what you actually see, even if it differs from what
this sheet expects — that is exactly the kind of thing the pilot wants to learn.

---

## Reading the result (reference)

At **budget 3**, the comparison reports one verdict:

- **hit** — a measured responder sits in the frozen top-3.
- **miss** — the whole top-3 is **measured** and none responded.
- **indeterminate** — no measured responder in the top-3, **but** a slot is still
  unmeasured, so a miss cannot be established.

Measured and unmeasured counts are reported **separately**; a responder outside the top-3
is reported at its **true rank**. You must **freeze your ranking before importing any
outcome**.

---

## Task A — patient AUDIT1 (candidates A, B, C, D)

**Files (synthetic), from your coordinator:**

- Candidate table: `examples/vaccine-cases/four-candidate-check/candidates.csv`
- Measured outcomes: `examples/vaccine-cases/four-candidate-check/outcomes-hit.csv`
- Citation to verify: `<coordinator: insert the paper + DOI the participant should look up — a real, accessible neoantigen-vaccine paper; suggested anchor: Ott et al., Nature 2017, NeoVax melanoma, DOI 10.1038/nature22991>`

**Steps**

1. **Create a case.** In the left sidebar click **Create a case**. Enter:
   - Patient / case code: `AUDIT1`
   - Short title: `Pilot Task A`
   - Tumour type: anything, e.g. `synthetic melanoma`
   - Specimen code: `S1`
   - Tick **Practice with invented inputs** (so the case and every export are labelled
     SYNTHETIC).
   - Click **Create the case**.
   - Start time (note it, or your coordinator will): ____:____

2. **Import the candidate table.** In **Import evidence (coded)**, use the
   **Candidate table (candidates)** button and choose the Task A `candidates.csv`.
   - How many candidates appear in the matrix? ______ (expected: 4 — A, B, C, D)

3. **Read the four-question evidence matrix** ("The four questions, per candidate").
   For each candidate, note the state shown in each column
   (Expressed? / Displayed? / Recognized before? / Induced after?). With only the
   candidate table imported, most cells will read **Unknown**.
   - Did any cell read as a silent "negative" where no assay was done? (circle) **yes / no**
     (expected: no — unmeasured reads **Unknown**)
   - Anything confusing about the matrix? _______________________________________

4. **Verify one literature citation.** Open a case under **Published examples (real)** in
   the sidebar (for example `12T`). In its matrix, open one cell that shows a measured
   answer and read the **source** line under it (citation + DOI/PMID). Then look that
   reference up (at `https://doi.org/<doi>`, PubMed, or the publisher) using the anchor
   paper your coordinator gave you, and confirm:
   - The DOI resolves to a real paper: **yes / no**
   - The cancer type / assay in the paper matches what the app shows: **yes / no / can't tell**
   - DOI you checked: ______________________________________________

5. **Record your ranking and freeze it.** Return to your `AUDIT1` case. In **Your lab's
   ranking → freeze → outcomes → compare**, under **1 · Record your ranking**, enter the
   candidate ids in priority order (highest first), comma- or space-separated. Use:
   `A, B, C, D`
   - Click **Save ranking**, then **Freeze ranking (before outcomes)**.
   - After freezing, the panel shows **Ranking frozen** with your order and a **SHA-256**.
     Write the first 8 characters of the SHA-256: ________
   - Did the app let you import outcomes **before** you froze? **yes / no**
     (expected: no — outcomes are allowed only after the freeze)

6. **Import the provided outcomes.** Under **3 · Import measured outcomes**, use
   **Upload outcomes** and choose the Task A `outcomes-hit.csv`.

7. **Read the result** under **4 · Recorded ranking vs measured outcomes** (budget 3).
   - Verdict (hit / miss / indeterminate): ____________ (expected: **hit**)
   - Measured / unmeasured of 4 candidates: ______ / ______ (expected: 4 / 0)
   - Responders in top-3: ______ (expected: 1)
   - Rank of first responder: ______ (expected: 2 — candidate B)
   - End time: ____:____

8. **Download the record (optional).** Click **Download the case record** and confirm the
   downloaded file is labelled SYNTHETIC.

---

## Task B — patient AUDIT2 (candidates P, Q, R, S)

Task B is the same workflow on a **comparable, relabelled synthetic set** your coordinator
provides (4 candidates, one responder). Only the labels and the provided outcomes differ.

**Files (synthetic), from your coordinator:**

- Candidate table: `<coordinator: Task B candidates.csv — AUDIT2 / S1, candidates P,Q,R,S>`
- Measured outcomes: `<coordinator: Task B outcomes.csv — responder is S at rank 4; P,Q,R measured negative>`
- Citation to verify: `<coordinator: a second real, accessible neoantigen-vaccine paper + DOI; suggested anchor: Hu et al., Nature Medicine 2021, NeoVax follow-up, DOI 10.1038/s41591-020-01206-4>`

**Steps**

1. **Create a case.** Click **Create a case**. Enter:
   - Patient / case code: `AUDIT2`
   - Short title: `Pilot Task B`
   - Tumour type: anything, e.g. `synthetic lung`
   - Specimen code: `S1`
   - Tick **Practice with invented inputs**.
   - Click **Create the case**.
   - Start time: ____:____

2. **Import the candidate table** (Task B `candidates.csv`).
   - How many candidates appear? ______ (expected: 4 — P, Q, R, S)

3. **Read the four-question evidence matrix.**
   - Any cell shown as a silent negative where no assay was done? **yes / no** (expected: no)
   - Anything confusing? _______________________________________

4. **Verify one literature citation** (same as Task A step 4, using the Task B anchor
   paper).
   - DOI resolves: **yes / no**
   - Cancer type / assay matches what the app shows: **yes / no / can't tell**
   - DOI you checked: ______________________________________________

5. **Record your ranking and freeze it.** In the ranking panel, enter: `P, Q, R, S`
   - Click **Save ranking**, then **Freeze ranking (before outcomes)**.
   - First 8 characters of the SHA-256: ________
   - Did the app allow outcomes before freezing? **yes / no** (expected: no)

6. **Import the provided outcomes** (Task B `outcomes.csv`).

7. **Read the result** (budget 3).
   - Verdict (hit / miss / indeterminate): ____________ (expected: **miss**)
   - Measured / unmeasured of 4 candidates: ______ / ______ (expected: 4 / 0)
   - Responders in top-3: ______ (expected: 0)
   - Rank of first responder: ______ (expected: 4 — candidate S, outside the top-3)
   - End time: ____:____

8. **Reproducibility check.** Tell your coordinator you are done. They may **stop and
   restart** the server and ask you to **reopen** this case.
   - After reopening, does the frozen ranking, its SHA-256, and the result look the same?
     **yes / no**
   - If no, what changed? _______________________________________

---

## After both tasks

- Please complete the **feedback questionnaire** ([feedback-questionnaire.md](feedback-questionnaire.md)).
- Note anything that surprised you, any wording that was unclear, and any feature you
  expected but did not find.

Thank you. Remember: this exercise tests the **tool's usability**, not your performance.
