# Helios pilot — Task A (patient PILOTA)

You will do **one short task on synthetic (invented) data**. Your coordinator tells you
**which tool to use** — **Helios** or **your usual workflow** — and starts the timer as you open
this sheet. Work on your own. Please do not ask whether an answer is "right": this exercise
tests the **tool and these instructions**, not you.

> **Research use only; not a treatment recommendation.** Every record here is invented.
> Nothing on screen is a real patient result and nothing says anything about vaccine response
> or patient benefit.

**Your assigned recording order, first to last:**

> ## K7 → M2 → Q9 → V4

Enter the candidates in exactly this order. It is deliberately **not** the order you would get
by sorting the candidate file's numeric column — keep the assigned order.

---

## If your coordinator assigned **Helios**

1. **Create the case.** In the open Helios window (**Helios Lab · Tumour-vaccine cases**), click **Create a case**.
   - Patient / case code: **PILOTA**
   - Specimen code: **S1**
   - Study mode: choose **Blinded evaluation** (outcomes stay hidden until you freeze).
   - Tick **Practice with invented inputs**.
   - Click **Create the case**.
2. **Load the candidate table.** Under **Import evidence (coded)**, use **Candidate table
   (candidates)** and choose the Task A `candidates.csv` your coordinator gave you.
3. **Record and freeze your order.** In the ranking panel under **1 · Record your ranking**,
   enter `K7, M2, Q9, V4`. Click **Save ranking**, then **Freeze ranking (before outcomes)**.
   - Show the coordinator the **frozen order and its SHA-256 fingerprint**. *(The coordinator
     pauses the timer here and then releases the observations file.)*
4. **Import the observations.** Only after the coordinator gives you the observations file,
   use **Upload outcomes** to load it. Read the row for **your recorded ranking**. A blank
   response means that measurement is **unknown** — it is not a negative.
5. **Save the record.** Click **Download the case record** (it is labelled SYNTHETIC).

## If your coordinator assigned **your usual workflow**

Do the same scientific task with whatever tool you would normally use (spreadsheet, notebook,
notes — your choice):

1. Write the candidates in the assigned order **K7, M2, Q9, V4** and fix that order before you
   see any observation. Tell the coordinator when the order is fixed. *(They pause the timer
   and release the observations file.)*
2. Using the observations file, match each response to its candidate **by ID**, keeping every
   candidate in its assigned position. A blank response means **unknown**.
3. Save your final result in your usual tool. Show the coordinator this record,
   just as you would show the downloaded record in Helios.

---

## Report your result (both tools)

Say these aloud or write them down, then tell the coordinator you are finished:

1. Which **three IDs** are first, in order?
2. Which IDs, if any, **lack a measured response**? How many are **measured** and how many are
   **unmeasured** across the full case?
3. How many **measured positives** appear in the first three? Where is the **first measured
   positive** in your full saved order, if there is one?
4. What is your **verdict** for the first three?

> **Verdict guide.** A **hit** requires a measured positive among the first three. A **miss**
> requires three measured negatives. Otherwise the result is **indeterminate** (a missing
> response in the first three prevents a definite miss).

When you finish both of your tasks, please complete the
[feedback questionnaire](feedback-questionnaire.md). Note anything confusing or any feature you
expected but did not find.
