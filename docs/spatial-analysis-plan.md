# Proposed analysis plan: does verified spatial evidence add predictive information?

Status: **proposed, not run.** Nothing in this plan has been executed, no model has been fitted
against it, and no forecasting capability has been enabled anywhere in Helios. It is written here so
that the question is settled before anyone looks at an answer, and so that a reader can see exactly
what would have to be true before it could be run at all.

Nothing in Helios trains on a researcher's upload. A file opened in the spatial review is read, used
to answer the question on screen, and dropped. Were this plan ever run, it would be run deliberately,
on a dataset assembled for it, by people who had the authorizations listed below — never as a
by-product of someone using the product.

## 1. The one question

> For a predefined, individually measured immune endpoint, does verified spatial evidence about where a
> target was observed add predictive information beyond a locked non-spatial comparator?

One question, one endpoint, one comparator. Not "is Helios better", not "does spatial help", and not a
search across endpoints until something separates.

**The endpoint.** The immune response measured for one candidate in one patient, by one assay, at one
predefined time point, reported per candidate rather than pooled per patient: for example a positive or
negative IFN-γ ELISpot call for a given peptide at the predefined post-vaccination time point, with its
assay definition fixed in advance. A patient-level outcome (response, progression, survival) is **not**
this endpoint and would not substitute for it. Candidate-level and patient-level questions are different
questions and the second is out of scope here.

**The comparator.** A frozen, already-published Helios artifact that uses no spatial input, fitted
before this plan existed, with its weights and its version recorded. The comparator is locked before any
spatial feature is computed. It is not refitted, retuned or reselected for this comparison.

**The challenger.** The same comparator plus spatial features, and nothing else changed: the same
inputs, the same training procedure, the same hyperparameters, the same seeds.

## 2. What counts as spatial evidence

Only what the importer already verifies, and nothing derived from a picture:

| Feature | Definition | Source |
|---|---|---|
| `observed_in_tumor` | the target was positive in at least one specimen with a reviewed intratumoral position | Sample Map evidence × reviewed positions |
| `n_positive_sites` | number of distinct sampled specimens, with reviewed positions, positive for the target | as above, denominator reported with it |
| `n_sampled_sites` | number of sampled specimens with reviewed positions in this lesion and time point | positions table |
| `site_separation_mm` | the largest pairwise distance between positive sampled positions, in millimetres | positions, through the affine |
| `fraction_of_sampled_sites` | `n_positive_sites / n_sampled_sites` | explicitly a fraction of **samples**, never of volume |

Excluded on purpose, because the data do not support them: any interpolation between sampled points, any
coverage or heat map over unsampled tissue, any inferred share of tumour volume, any feature computed
from the display mesh, and any feature that depends on matching a position in one scan to a position in
another.

## 3. What the data would have to contain

This plan cannot run on what Helios can currently reach. The gap is specific, and it is the same gap the
replay mode reports on screen.

**Missing from the outcome record.** The outcome template records which candidate was assayed and what
sort of specimen it came from. To join an outcome to a place, each row would need:

- `specimen_id` — which sampled specimen the assayed material came from, spelled as the Sample Map and
  the positions table spell it;
- `lesion_id` — which lesion that specimen came from;
- `frame` — the imaging frame its position was reviewed in;
- `scan_time_point` — the dated imaging time point it belongs to;
- `collected` — the date the material was taken, separately from the date it was assayed.

**Missing from the imaging side.** For each case: a reviewed binary segmentation in the same frame as
the positions, a reviewed position for each sampled specimen, and a stated time point for both. The
spatial review already requires and checks all of these; what does not yet exist is a *cohort* of cases
that have them.

**Cohort size.** Not stated here, and deliberately so: a sample size follows from the endpoint's base
rate and the smallest difference worth detecting, and both are properties of the cohort this plan would
be run on. The size is fixed, in writing, before the data are seen — not chosen afterwards from what
turned out to be available.

## 4. How it would be run

1. **Register first.** This file, the endpoint definition, the comparator version and digest, the
   feature list in §2, the split, the metric, the decision rule and the sample size are committed before
   any outcome is read. The commit is the registration.
2. **Split by patient, never by candidate.** Every candidate from one patient lands on one side. A
   split that puts two candidates from the same patient on opposite sides leaks.
3. **Fit the challenger on the training side only.** The comparator is not refitted at all.
4. **One evaluation.** The held-out side is scored once, for both models, after both are frozen.
5. **Two controls, run with the real comparison, not after it.**
   - *Shuffle:* the spatial features are permuted across patients. A challenger that still wins has won
     on something other than spatial evidence, and the result is void.
   - *Missing-at-random:* cases are dropped at the observed rate of missing positions, to show the
     result is not an artefact of which cases happen to have reviewed geometry.
6. **The decision rule, written before the run.** The challenger is preferred only if it beats the
   comparator on the predefined metric by more than the predefined margin on the held-out side, **and**
   the shuffle control shows no such gain. Anything else is reported as no evidence of improvement. A
   negative result is published in the same words as a positive one — as the Zhao and IMPROVE results on
   this project already were.
7. **No promotion.** Whatever the answer, no ranking model in Helios is promoted on the strength of this
   plan alone. Promotion is a separate decision with its own gate, and it is not part of this plan.

## 5. What would still be unknown afterwards

Even a clean positive result would establish that verified spatial evidence carries information about
one immune endpoint in one cohort, measured one way. It would not establish that it carries information
about patient benefit, that the gain transfers to another cohort or another assay, or that any of it
supports a clinical decision. Those are separate questions and would need separate, independently
reviewed studies.

## 6. Until then

Forecasting stays disabled. Helios does not predict shrinkage, response, tumour killing or patient
benefit from anatomy, and does not produce an injection point, access path, route, dose, schedule or
formulation. The spatial review shows what was measured, where it was measured, and what is still
unresolved or unsampled — and says so in those words.
