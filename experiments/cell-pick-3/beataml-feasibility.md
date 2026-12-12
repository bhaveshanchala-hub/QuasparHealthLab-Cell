# cell-pick-3 — Beat AML external-test feasibility (metadata only)

_Research use only; not a treatment recommendation. Only specimen counts, the drug-panel size, the dose/assay design and identifier schemes were read from the publications and portal pages — **no ex-vivo drug-sensitivity values were read**. Candidate-test outcomes stay sealed; sci-Plex 3 / CTRPv2 / IMPROVE stay sealed; paid compute on hold._

## The question
Can the exported cell-pick model be tested **blind** on Beat AML — a cohort it has never seen — with compatible doses, supported compounds, per-donor pretreatment transcriptomes, and **genuinely new donors**?

## What Beat AML supplies (from metadata)
- **RNA-seq:** 451 specimens / 411 patients (Tyner et al., Nature 2018).
- **Ex-vivo drug sensitivity:** 409 specimens / 363 patients against a **122-inhibitor** panel, 7-point dose-response, interpolated AUC (Tyner 2018).
- **Harmonized cohort (Bottomly et al., Cancer Cell 2022):** 805 patients / 942 specimens cumulative (Waves 3+4 add 293 specimens / 279 patients).
- **Donors:** primary AML patient specimens — **none are among the 329 PRISM/DepMap training+val_donor cell lines.** These are the genuinely new donors that cell-pick-2 Part 4 found missing in public cell-line screens.
- **Access / identifiers:** dbGaP phs001657.v1.p1 (controlled), GDC `BEATAML1.0-COHORT`, open `vizome.org/aml2`; inhibitors by name (mappable to `broad_id` via InChIKey/ChEMBL).

## The four requirements
| requirement | Beat AML | status |
|---|---|---|
| **≥10 supported compounds** (overlap with the 688 PRISM compounds) | 122-inhibitor kinase-heavy panel overlaps the PRISM Repurposing library | **very likely ≥10, not yet exactly counted** (needs an InChIKey/ChEMBL mapping of the 122 names — doable from open data) |
| **Per-donor pretreatment RNA** | 451 RNA-seq specimens, baseline | **yes, but PRIMARY-specimen bulk RNA-seq → needs harmonization to DepMap `log2(TPM+1)` space** |
| **PRISM-comparable dose** | 7-point ≤ ~10 µM, ~72 h **primary-cell** AUC/IC50 | **not like-for-like**: a point near code 2 (~0.625 µM) is interpolable, but exposure (72 h primary blasts vs 5-day pooled cell lines) and readout (AUC vs log2 fold change) differ |
| **Genuinely new donors** | primary AML patients | **yes** |

## Verdict
Beat AML is the **first and strongest external candidate** that combines genuinely new donors, per-donor pretreatment RNA, and plausible PRISM-compound overlap — exactly the gap named in cell-pick-2 Part 4. But it is a **domain-shift transfer test** (primary AML blasts, 72 h ex-vivo AUC), **not** a like-for-like replication of PRISM's 5-day cell-line log2 fold change.

It qualifies for a **blind transfer test** once two open-metadata numbers are computed and three harmonizations are specified:
1. exact paired-specimen count (RNA **and** drug) — from the open Vizome/GDC sample manifest (metadata, not outcomes);
2. exact compound overlap ≥10 — from an InChIKey/ChEMBL mapping of the 122 inhibitors to the 688 `broad_id`s;
3. harmonize RNA to the model's gene space; convert the outcome to a comparable per-compound effect; interpolate a dose near code 2.

**MCID for a transfer test:** +5 percentage points in the active-pick fraction (assay-agnostic) or an agreed effect-size margin in the cohort's own scale. The 0.02 log2FC MCID is PRISM-scale and does **not** transfer directly to AUC.

## Blinded protocol
Phase 1 — pull the open manifest + inhibitor list only, compute the two counts, harmonize RNA, and **freeze the three picks per specimen** from pretreatment RNA + ≥10 supported compounds before any outcome is seen (the exported bundle + `cell_pick_repeatability_reproduce.py` already freeze picks reproducibly). Phase 2 — the controlled-access holder (or a partner) scores the frozen picks against the held AUC values; **outcomes never enter this environment until picks are locked.**

## Sources
- [Tyner et al., Nature 2018 (PMID 30333627)](https://www.nature.com/articles/s41586-018-0623-z)
- [Bottomly et al., Cancer Cell 2022 (PMC9378589)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9378589)
- [GDC BEATAML1.0-COHORT publication page](https://gdc.cancer.gov/about-data/publications/BEATAML1-0-COHORT-2022)
- [CTD2 OHSU-1 data portal](https://www.cancer.gov/ccg/research/functional-genomics/ctd2/data-portal/oregon-health-science-university-1)
