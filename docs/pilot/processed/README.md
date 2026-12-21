# Processed-results crossover pilot — protocol

**Status: designed, not run. No participant has been approached and no result exists.**
Every number in this document is a target or a placeholder. Nothing here may be reported as a
finding, and no row of the result tables may be filled in except from a session that actually
happened.

> **Research use only.** This pilot measures how long a review takes and whether the reviews agree
> on measured facts. It says nothing about clinical benefit, vaccine efficacy or predictive accuracy.
> Helios's one head-to-head predictive test (Zhao et al. 2026, held out) was a **negative result**:
> the learned ranking did not beat binding-affinity ranking, which remains the default order.

This is the third Helios pilot and the only one with a time-to-outcome measure:

| Pilot | Question | Where |
|---|---|---|
| Researcher pilot | Is the freeze-and-score workflow usable? | `docs/pilot/` |
| Studio reading pilot | Does a reader come away believing something the data do not support? | `docs/pilot/studio/` |
| **This one** | From compatible processed files, how long to a signed review, and does it agree? | here |

## The question

A laboratory already holds, for a given specimen, a paired somatic VCF, a tumor RNA expression
table and a documented `all_epitopes.tsv`. Today a scientist turns those into a reviewed shortlist
with their own tools: spreadsheets, scripts, a notebook, whatever the lab uses. The question is
whether doing the same work in Helios takes less elapsed time and less hands-on time **without
losing accuracy**, and whether the two routes agree on the measured facts.

## Design

A randomized two-period crossover, scientist as their own control.

- **Participants.** 6–10 scientists who routinely review processed tumour sequencing results. Each
  works alone. Recruitment, consent and any institutional approval are the coordinator's to obtain
  before a single session; this repository holds no participant data and never will.
- **Cases.** Four equivalent case packs, two per participant. Each pack is one specimen's three
  files plus the manifest facts a researcher would have on paper. Packs are matched on row counts,
  allele count, the number of refusable rows and the number of candidates; the matching is fixed and
  published before randomization. **Each pack has an independent reference answer** — the shortlist
  and the measured facts, derived by a third party from the same files, sealed until both periods of
  that participant are over.
- **Arms.** *Usual tools* (whatever the scientist normally uses; they may use anything except
  Helios) and *Helios* (the processed-results path in Studio, run locally on their own machine).
- **Randomization.** Each participant is randomly assigned one of the four pack-and-order sequences
  (AB-usual-first, AB-Helios-first, CD-usual-first, CD-Helios-first) by a coordinator-held list
  generated before recruitment. The order is counterbalanced so period effects and pack effects do
  not sit on top of the arm.
- **Washout.** At least one working day between periods. The second period uses a different pack.
- **Blinding.** Participants cannot be blinded to the tool. The person who scores a review against
  the reference **is** blinded to which arm produced it: reviews are stripped of tool-specific
  formatting and scored from a coded copy.

## What a period consists of

Both arms end at the same place, so the comparison is fair:

1. The scientist receives the three files and the manifest facts.
2. They reconcile them into a candidate list, with each candidate's supporting evidence.
3. **They review every row the tool flagged** — refused rows, unmatched rows, conflicts — and
   decide what to do with each.
4. They produce a shortlist with a written reason per candidate.
5. **They sign the review off.** The signature, with a timestamp, is the end of the period in both
   arms.

## Measures

Primary, per period:

- **Elapsed time** from receiving the files to the signed review.
- **Hands-on minutes** (self-recorded start/stop, with the coordinator's stopwatch as a check).

Secondary, per period:

- **Corrections** — changes the scientist made after their first pass.
- **Omitted candidates** — in the reference answer, absent from the review.
- **Wrong joins** — a candidate, a measurement or a specimen attached to the wrong record. A
  **wrong-patient join is a safety event**: it stops the session and is reported in full.
- **Agreement on measured facts** — for the facts both routes report (variant, allele, predicted
  score and its unit, gene expression and its unit, variant-specific RNA fraction and depth, read
  counts), the proportion identical to the reference, with disagreements listed individually.
- **Flagged rows reviewed** — how many of the rows the tool refused or could not match were
  actually looked at, and how long that took.

Not measured here, and never folded into the time: sequencing, library preparation, upstream
computation (alignment, variant calling, expression quantification, epitope prediction), wet-lab
validation and vaccine manufacture. The clock starts at compatible files on a disk. A report that
quotes a median must quote that sentence with it.

## Analysis

Paired, within participant, with the pack and the period in the model:

- Report the **paired difference** per participant for each measure, then the median paired
  difference and a bootstrap 95% interval over participants. With 6–10 participants, the interval
  will be wide; that is the result, not a reason to drop it.
- Report agreement and wrong joins as **counts with the denominator**, never as a percentage alone.
- Report every participant's two periods, including any that were abandoned and why.
- Pre-specify the primary comparison: the paired difference in elapsed time. Everything else is
  secondary and is reported as such.

## Provisional success target

Stated in advance so it cannot be moved afterwards:

- Median elapsed time **under two hours** from compatible files to a signed review in the Helios arm.
- Median paired difference **favouring Helios** on elapsed time.
- **Zero wrong-patient joins** in either arm.
- **No loss of accuracy**: agreement with the reference in the Helios arm no worse than in the usual
  arm, and no candidate omitted in the Helios arm that the usual arm found.

Missing any of these is a result to report, not a reason to rerun the pilot with different cases.

## Before the first session

- [ ] Four case packs built and matched, with the matching table published.
- [ ] Independent reference answers produced by someone who will not score the reviews, and sealed.
- [ ] Randomization list generated and held by the coordinator alone.
- [ ] Consent, institutional approval and a data-handling plan in place. **No participant case, no
      patient data and no identifiable record enters this repository.**
- [ ] Session script, sign-off form and the stopwatch procedure rehearsed once end to end on the
      shipped synthetic example.
- [ ] A rule for what happens when a participant cannot finish: the period is recorded as
      unfinished with the reason, and the time is not imputed.

## What this pilot cannot show

It cannot show that Helios finds better candidates, that its ordering is more predictive, or that
anything it produces helps a patient. It compares the time and the agreement of a **review**, on
files both arms receive already processed. Candidate discovery, prediction quality and clinical
value are separate questions with separate instruments, and none of them is answered here.
