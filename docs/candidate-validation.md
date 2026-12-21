# Testing a shortlist in a laboratory, and scoring it honestly

Helios can put three candidates in front of a researcher. Whether that order finds more individually
confirmed positives than binding alone, on *their* case, is a question Helios cannot answer. Only
their laboratory can, by assaying candidates and reporting what happened.

This is the paperwork that exchange needs: `src/candidate_validation.py`, the three routes it is
reached through, and the panel in Studio that writes the files and reads one back. It collects
nothing, it trains nothing, and it refuses to turn the answers into a claim the answers do not
support.

Research use only. Nothing here predicts a clinical response, and a recognized candidate is not a
treated patient.

## What a researcher does

1. Open the case, read the evidence, settle on three distinct targets.
2. **Plan laboratory testing** in the draft card. State what the assay will answer, in their own
   words, and lock the shortlist. The freeze happens once.
3. Download the two files. Take the blinded template to the bench.
4. Read the filled-in template back. Helios says what the calls support, and what they do not.

Step 2 writes the freeze through the case engine's own `record_ranking` / `freeze_ranking`, not
through a second mechanism built for this. That matters: outcomes are already refused everywhere in
Helios until that write-once lock exists, and the lock captures the digest of the design inputs at
the moment it is written.

## The two files, and why they are two

### The testing manifest — what to assay

Coded, local, JSON. It carries:

| Field | What it holds |
|---|---|
| `selections.locked_shortlist` | the researcher's three, as frozen |
| `selections.binding_order_shortlist` | what the product's own binding order would have chosen, as it stood at the freeze |
| `selections.method_of_comparator`, `binder_threshold`, `binding_scale` | the rule that produced the comparator, in its own units |
| `to_assay` | every candidate either order chose: target, gene, transcript, HLA, predicted value, units, predictor and version |
| `counterfactual_pool` | every other candidate in the record |
| `ranking_sha256`, `ledger_sha256`, `manifest_sha256` | the freeze it came from, the reconciliation record behind it, and itself |
| `contains_no_sequences` | no peptide sequence is in this file |

Neither selection is ever recomputed once an outcome exists.

The **counterfactual pool** is listed because of a failure mode that is easy to walk into and
impossible to repair afterwards: a researcher who assays only the three they chose can never learn
what the other order would have found. The file that goes to the bench is the only place that choice
can still be made, so it names what else could be assayed.

### The outcome template — what happened

Blinded, local, CSV. It carries no rank, no method, no predicted value and no ordering, and its rows
are sorted by candidate identifier. Whoever fills it in cannot read a prediction out of it. That is
the whole reason the two are separate files rather than one.

Its columns are the ones that are easy to leave implicit and then impossible to recover:

```
candidate_id, target_id, hla_allele, tested, call, time_point, specimen_source,
assay, assay_definition, quality_flag, prior_exposure, provenance, note
```

Every vocabulary is closed, and a value outside one is refused rather than guessed at:

* `tested` — yes, no
* `call` — positive, negative, indeterminate
* `time_point` — baseline, on_treatment, follow_up, not_stated
* `specimen_source` — tumor, blood, lymph_node, other, not_stated
* `quality_flag` — ok, low_cells, failed_control, high_background, other
* `prior_exposure` — none, candidate_seen_before, assay_repeated, not_stated

`blood` and `tumor` are not the same evidence. `""` and `negative` are not the same answer. A
candidate with no row is **untested**, which is neither a positive nor a negative, and is never
counted as one.

## What the readout is refused for

Every row is validated before any row is stored. On any failure nothing is stored at all:

* an untested candidate carrying a call;
* a tested candidate with no call, no assay, or no provenance;
* any value outside a closed vocabulary;
* a row naming a candidate that is not in this manifest — the identifier itself is not repeated back
  into the message, because it came from the returned file;
* two rows that disagree about one candidate. They are refused, not resolved: Helios never picks a
  winner by row order. Two *identical* rows for one candidate are accepted as one.

A correction to an already-accepted set needs an explicit reason, and every accepted version is
kept, with its content digest. The record has to say that a measured outcome changed, and why.

## What the score is allowed to claim

The comparison is reported only where the assays can carry it.

* **Comparable** — every candidate *both* orders chose was assayed. The result reports what each
  order found, with the note that one case at one budget is an observation about this case, not a
  measured improvement: that needs patients, not candidates.
* **Limited** — the picks of one order were assayed and the other's were not. The result describes
  the first order, names the exact candidates missing (`missing_counterfactual`), and states that it
  does **not** establish that the other order would have found less. No `difference` block is
  produced at all.

Alongside either, the score states what it is not claiming: no clinical outcome, no response
probability for any candidate, and no general conclusion from one case.

## A vaccine-induced response is a different endpoint

The endpoint above is pre-existing recognition: what a candidate's assay says *before* any vaccine.
A response the vaccine created cannot be read from the same file, and `induced_requirements()`
specifies what it would need rather than quietly allowing it:

* a baseline assay and a follow-up assay of the same candidate, in the same assay family, read under
  the same definition of a positive;
* the same specimen source at both time points, or an explicit statement that it changed;
* both time points named in the record, not inferred from the order of the rows;
* the pre-vaccination result preserved even when it is negative.

**Newly detected** (negative at baseline, positive at follow-up) and **amplified** (positive at
baseline, larger at follow-up) are different biological claims and stay separate. Pooling them would
let an amplified pre-existing response be reported as one the vaccine created. A single time point
supports neither, and Helios does not report one from it.

## What is switched off, and stays off

There is no contribution process in this build. `CONTRIBUTION` describes what one would be and why it
is disabled, and the panel shows those words rather than a copy of them:

* There is no collection endpoint and no telemetry.
* Files a researcher opens stay on their computer. Helios has nowhere to send them.
* No model weight anywhere in Helios is fitted from an upload, a click, a saved draft, retrieved
  literature or an inferred outcome. An outcome imported here scores a comparison and nothing else —
  `test_outcomes_are_never_read_as_a_prediction_input` checks that the order on the page is
  byte-identical after an import.

Turning contribution on is **not a code change**. It waits on three things that are not Helios's to
grant: explicit, informed, revocable permission from the researcher for a named purpose;
institutional authorization covering the records and their re-use; and independent review of the
evaluation design and of what would be published from it.

## Where it lives

| Part | File |
|---|---|
| The manifest, the template, the readout and the score | `src/candidate_validation.py` |
| The three routes, the freeze and the stored versions | `src/studio_local.py` (`validation_state`, `validation_lock`, `validation_outcomes`) |
| The panel in Studio | `src/studio/local/workspace.js` (`labTesting`) |
| 46 regression tests | `tests/test_candidate_validation.py` (in CI) |
| The round trip in a real browser | `tests/browser_candidate_review.cjs`, check 11c |

Routes, all local, all inside the worker in the tab:

```
GET  /api/vaccine-cases/<key>/validation?rev=N
POST /api/vaccine-cases/<key>/validation-lock       {candidate_ids, endpoint, note, manifest?}
POST /api/vaccine-cases/<key>/validation-outcomes   {text, reason?}
```

Two command-line views of the fixed parts:

```bash
python -I src/candidate_validation.py vocabulary
```

```bash
python -I src/candidate_validation.py contribution
```

## Limitations, stated plainly

* **A case opened as a plain candidate table cannot export a manifest.** The manifest names the
  target, predictor, units and HLA of every row it asks a laboratory to assay, and a bare table does
  not carry them. The refusal says so. Only a case built from processed results, with a
  reconciliation record behind it, reaches this panel.
* **A shortlist is frozen once per evidence revision.** A different shortlist is refused rather than
  substituted, because the frozen one is the one that was tested. Correcting the evidence takes a new
  reviewed revision, which carries its own freeze.
* **The freeze does not travel in the project file.** Reopening a saved project rebuilds the case
  from its files; it does not restore a lock, because a lock restored from an editable file would be
  a lock in name only. The manifest the researcher exported is the durable artifact, and it can be
  re-attached to the same revision and the same re-made freeze — its `ledger_sha256` and
  `ranking_sha256` are checked against both, and a mismatch is refused.
* **One case cannot establish that either order is better in general.** The primary question —
  whether Helios's order recovers more individually measured positives for a fixed testing budget —
  is a patient-level question. What this workflow produces is one patient's contribution to it, in a
  form that can be pooled later without being re-interpreted.
* **Nothing here has been run on a real case.** Every number in this document's tests comes from the
  shipped synthetic example. The workflow is built and verified; it has not been used.
