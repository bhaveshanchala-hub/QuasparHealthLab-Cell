# Author clarifications before a one-time IMPROVE external test

**For: Dr. Qiang (to relay to the IMPROVE authors, Borch/Hadrup, DTU).**
Research use only; no treatment recommendation.

## What changed since the previous version of this request

The previous request asked the authors to **add** a coded patient id and the
selection-time features to the open release. **That is no longer needed.** The
authors' `data.zip` already ships
`data/03_data_for_CV/IMPROVE/03_3_final_peptide_features_Partition_for_CV.txt`,
which contains — for all **70 patients / 17,520 candidates** — the `Patient` id,
`cohort`, the 27 selection-time features, and the five CV-fold assignments
(verified: see `improve-audit.md`). So the data to run a per-patient, budget-of-3
recognition test **is already in hand**. What remains is **permission and three
small confirmations**, none of which we can answer ourselves.

## The asks (smallest set)

1. **Reuse terms / license.** The `IMPROVE_paper` repo ships **no LICENSE file**.
   Please confirm we may use `data.zip` for a **one-time, research-use external
   benchmark**, and state the data license. *(This is the only hard blocker.)*

2. **No-overlap confirmation.** We will treat IMPROVE's 70 patients as a **sealed
   external test** and build our development set from other sources (TESLA, and —
   pending Part 3 — Müller/NCI-HiTIDE and CEDAR). IMPROVE's own benchmark is
   **CEDAR** (your `01_cedar_benchmark_neoepitopes.tsv`). Please confirm **no
   patient and no neoepitope candidate** is shared between the 70 IMPROVE patients
   and (a) CEDAR, (b) the Müller/NCI-HiTIDE release, (c) the TESLA consortium set.
   Any overlap must be excluded from our training/retrieval so IMPROVE stays
   independent.

3. **Data-dictionary for the sealed columns + units.** We keep `identity`,
   `response`, `validation` (cols 20–22) **unread** until a separate evaluator
   reveals them. Please confirm: `response` is the per-candidate recognized /
   not-recognized call; what `identity` and `validation` encode; and that
   `RankEL`/`RankBA` (and `*_4.1`) are **percentile %Rank** (NetMHCpan 4.0 / 4.1),
   with **no nM affinity** recorded anywhere (we treat %Rank and nM as different
   quantities and will rank the binding comparator by %Rank).

4. **One data point** (minor): one patient has **70 candidates**, below the
   paper's stated 100-peptide minimum — intended, or a filtering artifact?

## How the blind external run would work (no renegotiation later)

1. A **separate evaluator** holds the `response` column; the model-builder's code
   reads only the non-outcome columns (enforced in `vaccine_benchmark.py`, which
   opens a **feature-only** file for external prediction — see Part 2).
2. We apply a model **frozen on development data** (TESLA ± retrieved evidence)
   and the established **%Rank** binding baseline; we freeze three picks per
   patient and hash them with the model, the evidence index, the comparator and
   the coded patient list (`picks-lock.json`).
3. We hand the evaluator the frozen picks + the scoring-code hash.
4. The evaluator runs the reveal, matching by **(patient id, candidate id)**, and
   reports per patient: hit (≥1 confirmed positive in 3), miss (3 confirmed
   negatives), or indeterminate (an untested pick, none positive).
5. We report patients gained / lost / missed-by-both / indeterminate with the
   paired 95% interval and per-cohort counts.

This needs nothing added to the data; it needs **item 1 (license)** to proceed
and **item 2 (overlap)** to stay honest. Items 3–4 are documentation.
