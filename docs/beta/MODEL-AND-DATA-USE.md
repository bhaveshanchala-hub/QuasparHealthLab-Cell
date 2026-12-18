# Model and data-use record

One page stating what orders targets today, what data any model has seen, and the rules for changing
either. Updated whenever one of those changes. Last updated 2026-12-18.

## What orders targets today

| | |
|---|---|
| Method in use | **Binding only.** The binding value the researcher supplies, on its own scale. |
| Learned model in the order | **None**, in the desktop application, the public demonstration and the hosted workspace. |
| Where the page says so | "How it works" on every case; `/about/methods`; `/api/public/status` |
| Licensed or learned weights in a clean install | None. Nothing is downloaded. |
| Synthetic demonstrator | Shown on synthetic sample cases only, labelled as such, for illustration. It never reorders the table and is never substituted for a real model on a real case. |
| Literature search | Has zero weight in the order. Retrieved text never reaches the ranking code. |

## The one evaluation of a learned ranker

A simple fitted ranker was evaluated once, under a plan registered before the outcomes were read
(`docs/zhao-eval-plan.md`), on an independent published cohort with a post-vaccination ELISPOT
endpoint measured only on targets already selected for vaccination.

| | Top-three coverage, 80 held-out patients |
|---|---|
| Learned ranker | 22 of 80 |
| Binding only | 20 of 80 |
| Difference | +2.5 percentage points |
| Paired 95% interval | −2.5 to +7.5 |
| Registered bar | not met |
| Decision | binding stays the default |

That result, its study-specific eligibility rules and its thresholds are frozen. The held-out patients
are not used for tuning and are not scored again. Nothing in this beta re-ran that evaluation.

## What may become a training or evaluation label

Only a measured result that a lab submitted through "Contribute reviewed results", and only when all
of these hold:

1. the contribution gate is open on the instance;
2. the lab has an authorisation on file for that exact purpose, verified by the operator, unexpired
   and not revoked;
3. the person preparing it chose that purpose explicitly, from options that start unselected;
4. a different lab member with the reviewer role approved it;
5. the record's state is `tested_positive` or `tested_negative` with QC passed;
6. the worker's quality pass found no duplicate donor, conflicting resubmission or suspicious batch;
7. it has not been withdrawn, checked again at each snapshot and before promotion.

Never a label, under any setting: clicks, bookmarks, ordering, edits, drafts, time on page, searches,
model predictions, model-generated text, an ordinary upload, an outcome table that was attached but
not contributed, and any result that is unknown, withheld, pooled, conflicting, failed QC or untested.

The three endpoint datasets are kept apart and never merged: recognition before vaccination, readout
after vaccination, and paired newly detected response. None of them is a measure of clinical benefit.

## How a model could be changed

| Step | Rule |
|---|---|
| Fit | Offline, by the worker, from an immutable snapshot with a recorded manifest. Never inside a request, never on upload. |
| Minimum data | At least 2 labs and 8 donors for training, no lab above half of the training set; an independent site held out whole. Without them the status is **insufficient data**. |
| Evaluation | Registered before outcomes are read; the most recently joined lab is the external site and contributes to no fit and no selection; each external set is spent once. |
| Bar | Paired patient-level gain in top-three coverage of at least 5 percentage points with the entire paired 95% interval above zero. |
| Sample size | Set from a power calculation at the first real evaluation; the assumed discordant-pair rate (10%) must be agreed before then. |
| First exposure | Silent challenger: computed, logged as counts, not shown, not used for the order. |
| Promotion | Operator command, refused unless the promotion gate is open with its review reference, the bar was met on real data, and no withdrawn record is in the training snapshot. |
| Rollback | One command, always available, back to the previous version or to binding only. |
| Weights | Stored in the model volume. Never in Git, never in an image. |

Verified with synthetic data in `hosted/tests/test_pipeline.py`: changing training labels changes the
weights; changing withheld outcomes cannot change frozen picks; a model that misses the bar is never
promoted; promotion on the rehearsal channel and rollback both work; no ordinary upload reaches the
store.

## Current status of the contribution programme

| | |
|---|---|
| Real contributions received | 0 |
| Real models fitted | 0 |
| Real evaluations run in this beta | 0 |
| Status reported by the software | insufficient data |
| Gates | real data off, contributions off, model promotion off |

## What is not claimed

No probability that a target is immunogenic. No treatment recommendation. No tumour simulation. No
vaccine efficacy. No improvement over a manual workflow: that needs the unrun researcher study.
