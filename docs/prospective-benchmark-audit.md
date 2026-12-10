# Can Helios be tested prospectively and blindly? — evidence audit (`benchmark-audit-1`)

**Question.** Does sufficient independent, patient-linked, historical evidence exist to evaluate a neoantigen / personalized-cancer-vaccine evidence tool PROSPECTIVELY AND BLINDLY (freeze the tool, then score it against outcomes it never saw)?

**Scope.** Audit only. Metadata, accessions, study-level/aggregate published counts and access terms only. No per-patient or per-candidate outcome values, peptide sequences or HLA genotypes were collected. No controlled data downloaded. Bibliographic facts and abstract counts verified via PubMed/PMC (cite DOIs); where a count comes only from a prior repo doc or a licensed supplement it is marked as such. Bibliographic facts come from **PubMed** / PubMed Central records; every source is listed with its DOI.

**This is an audit, not a result.** No model was fitted, no outcome table was opened, and nothing here is a claim about accuracy. Outcome data stays separated from development: the audit records *where* outcomes live and under what terms, never the outcomes themselves.

- **Artifact:** `experiments/benchmark-audit-1/audit.json` (22 sources, 11 cohort-overlap relations, 10 items flagged unverified).
- **Shown in the workspace:** Biology tab → *Evidence library* → "What a prospective test would need".

## Verdict

> A strictly PROSPECTIVE, BLIND benchmark (freeze the tool now, then score it against per-candidate outcomes it never saw) is NOT cleanly feasible today on the open record for either endpoint. Every patient-linked source with per-candidate labels either (a) has already generated and usually published its outcomes - so 'never saw' collapses to a trust/procedure claim rather than genuinely unseen/future data - or (b) is too small, assay-heterogeneous, clinically confounded, or controlled-access. The honest, achievable approximation is a BLINDED RETROSPECTIVE lock-and-score, and only for the EXISTING-RECOGNITION endpoint.

Two endpoints are kept apart throughout and are never pooled:

- **R** — pre-existing autologous T-cell recognition of a candidate, measured by pMHC multimer/tetramer or TIL/IVS screen, no vaccine (TESLA, IMPROVE, NCI Surgery Branch, Muller/HiTIDE, CEDAR-derived, immunopeptidomics cases).
- **V** — a per-candidate T-cell response newly detected OR increased after a personalized vaccine vs a pre-vaccination baseline (Ott 2017/Hu 2021, Sahin 2017, Carreno 2015, Keskin 2019, Hilf 2019, Ott 2020, Awad 2022, Rojas 2023, Palmer 2022, Weber/KEYNOTE-942).

### Existing recognition (R)

- **development in hand:** TESLA, 6 patients / 608 candidates (open benchmark, used by this project to fit the model) - development only, not independent.
- **best independent retrospective test today:** IMPROVE, up to 70 patients / 17,520 individually-assayed candidates (open data.zip, features + patient grouping present, outcomes sealable by a separate evaluator). This is the single realistic independent lock-and-score set, PROVIDED two confirmations: (1) reuse license (repo ships none), and (2) no patient/candidate overlap with the dev corpus and the tool was not trained on IMPROVE or its 3 source cohorts.
- **blindness caveat:** IMPROVE's outcomes are openly downloadable, so 'blind' is procedural (a separate evaluator withholds them), NOT prospective in the strict sense. The lock->verify->reveal machinery the project already built (hash picks/model/code before any outcome is read; UNKNOWN for untested; whole-patient hold-out) is what makes this defensible.
- **scale up:** Muller/HiTIDE would add ~131 patients (recognition, 178 immunogenic across ~1.78M candidates), roughly tripling the independent set, but needs the deposit located + license confirmed + source-PMID overlap (NCI, possibly TESLA) resolved. NCI Surgery Branch (Parkhurst 75 GI patients; Gartner model) is larger still but controlled-access and assay-incompatible (TMG/IVS not poolable with multimer) and entangled with predictor training.
- **realistic independent patient count:** ~70 today (IMPROVE), pending the license + overlap checks; cleanest single stratum = 26 melanoma (closest to TESLA's type). Up to ~200 if Muller access/license/overlap are resolved and de-duplicated. TESLA's 6 are development-only and do not add to the independent count.

### Vaccine-induced response (V)

- **feasible today:** No. Across Ott 2017, Hu 2021, Sahin 2017, Keskin 2019, Hilf 2019, Ott 2020, Awad 2022, Rojas 2023, Palmer 2022 and Weber/KEYNOTE-942, ZERO publications offer an openly machine-readable per-candidate table pairing pretreatment inputs with the vaccine-induced outcome. Per-candidate numeric inputs (binding IC50, expression TPM) are locked in licensed supplements or figure heatmaps; outcomes are often figure-encoded or pooled; KEYNOTE-942's public endpoint is clinical RFS, not per-epitope immunogenicity.
- **additional blockers:** cohorts are small (Ott 6, Carreno 3, Keskin effectively ~2, Hilf neoepitope arm ~2/pt, Sahin ~5-13) and heterogeneous (ELISPOT vs tetramer vs ICS; class I vs II; ex vivo vs IVS); the larger ones are confounded by concurrent checkpoint blockade and/or chemotherapy (Ott 2020 anti-PD-1; Awad 2022 chemo+anti-PD-1; Rojas 2023 anti-PD-L1+FOLFIRINOX; Palmer 2022 nivo+ipi; Weber 2024 pembrolizumab); and the CD4 arm of the anchor is saturated at a 3-pick budget. A >=10pp coverage@3 difference would need ~80-120 whole patients that do not exist on the open record.
- **realistic independent patient count:** effectively 0 on open machine-readable data; a real run requires a partner lab's per-candidate table placed under local cache (never committed), and even pooled it would be development-scale and confounded.

### Is a prospective blind benchmark feasible?

Not strictly. Truly prospective blinding (tool frozen, outcomes generated afterward) requires a NEW partner/consortium screen run after the freeze - exactly what the project's blinded-request.md and partner-request.md solicit. On the historical record the closest attainable product is a blinded RETROSPECTIVE lock-and-score on the existing-recognition endpoint, using IMPROVE as the sealed external test (~70 patients) against a tool developed on TESLA (6) with a separate evaluator holding the labels.

### Exactly what is missing

1. A clear reuse LICENSE for IMPROVE's data.zip (repo ships none).
2. Confirmation of NO patient/candidate overlap between the IMPROVE-70 and any development/retrieval corpus (CEDAR, Muller, TESLA), and that the tool under test was not trained on IMPROVE or its 3 source cohorts.
3. Located deposit + confirmed license + resolved source-PMID overlap for Muller/HiTIDE (the only path to >~70 independent recognition patients).
4. Openly machine-readable per-candidate pretreatment-input tables for EVERY vaccine cohort (currently in licensed supplements / figure heatmaps).
5. De-confounded vaccine-induced readouts (cohorts without concurrent checkpoint blockade/chemo) and per-epitope (not pooled, not figure-encoded) outcome columns.
6. Genuinely unseen/future outcomes for strict prospective blinding - i.e. a prospective partner screen performed AFTER the tool is frozen.
7. Assay harmonization before any pooling: multimer/tetramer (TESLA, IMPROVE) vs TMG/IVS (NCI) vs ELISPOT (vaccines) are not interchangeable; class I vs II and ex-vivo vs stimulated must be kept separate; binding units differ (TESLA nM vs IMPROVE %Rank).

### Recommendation

Ship the existing-recognition retrospective lock-and-score with IMPROVE as the sealed external test (after the license + overlap confirmations), reported per patient with the recognized-candidate ceiling and an explicit 'no confident pick' abstention; keep TESLA as development; make NO claim of benefit from 6 development patients. Treat the vaccine-induced endpoint as a well-posed question that the open record cannot answer, and pursue it only through the pre-registered partner-data request. Reserve the word 'prospective' for a design in which the tool is frozen before the scoring outcomes exist.

## Source-by-source summary

| Source | PMID / DOI | Endpoint | Eligible patients | Per-candidate inputs + outcome machine-readable? | Usable today? |
|---|---|---|---|---|---|
| TESLA (Tumor nEoantigen SeLection Alliance), Wells et al. | 33038342 · [DOI](https://doi.org/10.1016/j.cell.2020.09.015) | R | 6 subjects in the primary validation slice (per abstract, 608 epitopes assessed for T-cell binding … | yes | usable now for a blinded retrospective lock-and-score, BUT only as DEVELOPMENT for this project (not independent) |
| IMPROVE feature model, Borch/Nielsen/Hadrup et al. | 38633261 · [DOI](https://doi.org/10.3389/fimmu.2024.1360281) | R | 70 patients (26 melanoma + 24 bladder + 20 basket | yes | usable only with (a) confirmed reuse terms and (b) confirmed no-overlap with the dev corpus |
| IMPROVE sub-cohort 1: melanoma TIL-ACT, Kristensen et al. | 34813506 · [DOI](https://doi.org/10.1172/JCI150535) | R | 26 (the melanoma rows inside IMPROVE-70). | only via the IMPROVE harmonized table (not as a standalone open per-c… | usable only with a data-access agreement / IMPROVE license |
| IMPROVE sub-cohort 2: metastatic urothelial anti-PD-L1, Holm et al. | 35410325 · [DOI](https://doi.org/10.1038/s41467-022-29342-0) | R | 24 (bladder rows inside IMPROVE-70). | only via IMPROVE harmonized table. | usable only with a data-access agreement / IMPROVE license |
| IMPROVE sub-cohort 3: pan-cancer basket (preprint), Moss et al. | [DOI](https://doi.org/10.1101/2024.03.17.585416) | R | 20 (basket rows inside IMPROVE-70). | only via IMPROVE harmonized table. | usable only inside the sealed IMPROVE-70 with its license |
| NCI Surgery Branch GI neoantigen TIL screen, Parkhurst et al. | 31164343 · [DOI](https://doi.org/10.1158/2159-8290.CD-18-1494) | R | 75 patients with common GI cancers screened | no | usable only with a data-access agreement (NCI collaboration) |
| NCI/multi-type HLA-I neoepitope ranking model, Gartner et al. | 34927080 · [DOI](https://doi.org/10.1038/s43018-021-00197-6) | R | a ranking model built on known neoepitopes aggregated across many NCI patients (patient-linked at s… | no | not usable as an independent blind test (it is a predictor built on overlapping controlled data) |
| Muller / NCI-HiTIDE harmonized neoantigen-immunogenicity datasets, Mu… | 37816353 · [DOI](https://doi.org/10.1016/j.immuni.2023.09.002) | R | 131 patients = 120 from two external large-scale neoantigen immunogenicity screens + 11 in-house | likely yes once the deposit is located, but UNCONFIRMED here. | usable only with a data-access agreement / once the deposit + license are confirmed and source-PMID overlap is resolved |
| CEDAR (Cancer Epitope Database and Analysis Resource), Kosaloglu-Yalc… | 36250634 · [DOI](https://doi.org/10.1093/nar/gkac902) | R | not a cohort - a per-assay aggregation of published primary literature (some of which ARE the bench… | no | not usable as a blind test cohort |
| NeoVax, Ott et al | 28678778 · [DOI](https://doi.org/10.1038/nature22991) | V | 10 enrolled -> 8 vaccines made -> 6 vaccinated and immunogenicity-analyzed (patient-linked, per imm… | no | not usable on the open record (inputs not machine-readable, outcomes figure/pool-encoded, 6 patients, CD4 saturated) |
| NeoVax long-term follow-up, Hu et al. | 33479501 · [DOI](https://doi.org/10.1038/s41591-020-01206-4) | V | 8 (patients 1-6 ARE Ott 2017's 6 vaccinated + 2 additional). | no | not usable (follow-up/duplicate of the anchor |
| IVAC MUTANOME, Sahin et al. | 28678784 · [DOI](https://doi.org/10.1038/nature23003) | V | 13 widely cited, but the OPEN abstract states only 'five patients with metastatic disease' - exact … | no | not usable on the open record |
| GBM neoantigen vaccine, Keskin et al. | 30568305 · [DOI](https://doi.org/10.1038/s41586-018-0792-9) | V | 10 enrolled | no | not usable (steroid confound + ~2 interpretable patients + inputs not open). |
| GAPVAC-101 actively personalized GBM vaccine, Hilf et al. | 30568303 · [DOI](https://doi.org/10.1038/s41586-018-0810-y) | V | 15 vaccinated | no | not usable (neoepitope arm too small per patient). |
| Dendritic-cell neoantigen vaccine, Carreno et al. | 25837513 · [DOI](https://doi.org/10.1126/science.aaa3828) | V | 3. | partial (inputs in SI tables | not usable as a standalone blind test (3 patients, outcome figure-encoded) |
| NEO-PV-01 + anti-PD-1 (melanoma/NSCLC/bladder), Ott et al. | 33064988 · [DOI](https://doi.org/10.1016/j.cell.2020.08.053) | V | 82 vaccinated/analyzed (the largest vaccine-induced cohort). | no | not usable (confounded by concurrent anti-PD-1 |
| NEO-PV-01 + chemo + anti-PD-1 (NSCLC), Awad et al. | 36027916 · [DOI](https://doi.org/10.1016/j.ccell.2022.08.003) | V | 38 treated/analyzed. | no | not usable (concurrent chemo + anti-PD-1 confound |
| autogene cevumeran (PDAC), Rojas et al. | 37165196 · [DOI](https://doi.org/10.1038/s41586-023-06063-y) | V | 16 treated with atezolizumab + autogene cevumeran (15 then received mFOLFIRINOX). | no | not usable on the open record (inputs not machine-readable, 16 patients, concurrent anti-PD-L1 + chemo confound) |
| ChAd68/samRNA neoantigen vaccine + nivo/ipi (metastatic solid tumors)… | 35970920 · [DOI](https://doi.org/10.1038/s41591-022-01937-6) | V | phase 1/2 interim | no | not usable (aggregate immunogenicity, dual-checkpoint confound, inputs not open). |
| mRNA-4157 (V940) + pembrolizumab, KEYNOTE-942, Weber et al. | 38246194 · [DOI](https://doi.org/10.1016/S0140-6736(23)02268-7) | V | 157 randomized (107 combination, 50 pembrolizumab monotherapy). | no | not usable for a per-epitope blinded benchmark (its public endpoint is clinical RFS, not per-candidate immunogenicity). |
| Combined immunopeptidomics + TIL recognition (melanoma), Kalaora et a… | 30209080 · [DOI](https://doi.org/10.1158/2159-8290.CD-17-1418) | R | 7 patients (16 tumors). | no | not usable at scale (7 patients, 11 tested ligands) |
| MS identification of native melanoma neoepitopes + T-cell test, Bassa… | 27869121 · [DOI](https://doi.org/10.1038/ncomms13404) | R | small (melanoma tissue immunopeptidome | no | not usable at scale (handful of tested ligands) |

## Per-source detail

For each source: pretreatment information, outcome completeness, overlap with other cohorts, measurement compatibility and licensing.

### TESLA (Tumor nEoantigen SeLection Alliance), Wells et al.

*Cell 2020 · PMID 33038342 · [DOI 10.1016/j.cell.2020.09.015](https://doi.org/10.1016/j.cell.2020.09.015) · trial: none (consortium benchmark; molecular data from the Liu/Van Allen melanoma cohort) · checked in: abstract (PMID 33038342) + repo doc*

- **Eligible patients:** 6 subjects in the primary validation slice (per abstract, 608 epitopes assessed for T-cell binding in patient-matched samples) + an independent validation cohort scored on 310 epitopes. Patient-linked, per-candidate.
- **Candidates:** 608 synthesized/assayed pMHC candidates (primary); 310 (independent cohort). Per abstract.
- **Pretreatment information:** per-candidate predicted binding (multiple pipelines), measured binding affinity (nM), tumor abundance/expression, binding stability, agretopicity, foreignness, hydrophobicity, peptide, 6-digit HLA; from shared WES/RNA. Present in licensed Table S4.
- **Outcome assay:** pMHC multimer (6-subject slice); tetramer in patient-matched PBMC (independent 310-pMHC cohort). Pre-existing recognition, class I.
- **Pre-vaccination baseline:** n/a (not a vaccine; recognition is pre-existing)
- **Outcome completeness:** every one of the 608 (and 310) candidates was individually assayed (binary VALIDATED). Upstream: teams submitted 7-81,904 ranked pMHC per sample (median 204); only the 608 top-ranked were synthesized, so most predicted candidates were enumerated but NOT individually tested.
- **Data access:** TESLA benchmark on Synapse syn21048999 = open download (registered benchmark / DUA click-through); raw WES/RNA on dbGaP phs000452.v3.p1 = controlled-access DUA. Table S4 = Elsevier/PMC licensed supplementary.
- **Overlapping cohorts / leakage:** Purpose-built open benchmark; its 'foreignness' feature uses IEDB homology. Now widely reused to benchmark NetMHCpan and other predictors, so it may be inside the training/benchmark history of common predictors. ALREADY USED BY THIS PROJECT AS THE DEVELOPMENT COHORT (lock/reveal fit a LOPO model on TESLA outcomes) -> TESLA is development, NOT an independent held-out test for any tool developed on it.
- **Measurement compatibility:** multimer/tetramer binding readout; class I; affinity recorded in nM. Pools with IMPROVE only on the recognition endpoint, but IMPROVE records %Rank not nM, so binding features are unit-incompatible without per-allele conversion.
- **Licensing:** Synapse benchmark reusable under its terms; Table S4 not redistributable; dbGaP raw controlled.
- **Usability:** usable now for a blinded retrospective lock-and-score, BUT only as DEVELOPMENT for this project (not independent); 6 patients cannot certify a ranker.

### IMPROVE feature model, Borch/Nielsen/Hadrup et al.

*Front Immunol 2024 · PMID 38633261 · [DOI 10.3389/fimmu.2024.1360281](https://doi.org/10.3389/fimmu.2024.1360281) · trial: aggregates 3 source cohorts (see sub-rows) · checked in: abstract (PMID 38633261) + repo doc (data.zip reproduced counts, sha256)*

- **Eligible patients:** 70 patients (26 melanoma + 24 bladder + 20 basket; no cross-cohort patients), each with per-candidate features AND a per-candidate recognition label.
- **Candidates:** 17,520 neoepitope candidates (abstract: ~17,500); per patient 70-1,092 (median 200).
- **Pretreatment information:** 27 selection-time features present and near-complete in the open data.zip CV table: predicted binding %Rank (RankEL/RankBA NetMHCpan 4.0 and 4.1), Stability, Expression, hydrophobicity, DAI/agretopicity (161/17,520 missing), Foreigness, PrioScore, clonality/VAF, TME/CYT. NO measured-nM-affinity column and NO prior-teams agreement count.
- **Outcome assay:** DNA barcode-labeled pMHC multimers, resolved per individual candidate; PBMC (mUC) and PBMC+TIL (melanoma TIL-ACT, basket). Class I. Pre-existing recognition (TIL-ACT products / pre-post checkpoint blockade).
- **Pre-vaccination baseline:** n/a (not a vaccine)
- **Outcome completeness:** all 17,520 candidates individually screened by barcoded multimer (not pooled). Outcome columns identity/response/validation present in the open file but kept SEALED by a separate evaluator in this project.
- **Data access:** processed data + 27-feature CV table + patient grouping + CV folds all in the open data.zip on the SRHgroup/IMPROVE_paper GitHub (openly downloadable). Underlying raw sequencing resides in the 3 source-cohort papers (controlled/variable). NO ENA/EGA/SRA/dbGaP/Zenodo accession in the IMPROVE paper itself.
- **Overlapping cohorts / leakage:** This CV table IS IMPROVE's own random-forest training/CV data -> NEVER compare against IMPROVE's own RF. Independent of a tool trained on TESLA/Muller/CEDAR ONLY IF no patient/candidate overlap exists with those corpora (data.zip also ships a bundled CEDAR extract 01_cedar_benchmark_neoepitopes.tsv and cedar_bench_results/, so a dev set drawing on CEDAR could couple to the test). Benchmarked in-paper against NetMHCpan, NNAlign, IEDB immunogenicity tool, CEDAR.
- **Measurement compatibility:** barcoded-multimer binding; class I; binding in %Rank (not nM). Cannot be unit-pooled with TESLA's nM without per-allele conversion; comparator on IMPROVE must rank by %Rank.
- **Licensing:** data openly downloadable but ships NO explicit license (LICENSE/LICENSE.md/.txt/COPYING all 404) -> reuse terms UNCONFIRMED; must be obtained from authors before redistribution.
- **Usability:** usable only with (a) confirmed reuse terms and (b) confirmed no-overlap with the dev corpus; then usable now for a blinded retrospective lock-and-score as the single best independent EXISTING-recognition external test, up to 70 patients / 17,520 candidates (cleanest single cohort = 26 melanoma, closest to TESLA type). NB 'blind' is PROCEDURAL only - the outcomes already exist and are openly downloadable, so blinding depends on a separate evaluator holding them, not on the outcomes being genuinely unseen/future.

### IMPROVE sub-cohort 1: melanoma TIL-ACT, Kristensen et al.

*J Clin Invest 2022 · PMID 34813506 · [DOI 10.1172/JCI150535](https://doi.org/10.1172/JCI150535) · trial: CCIT-Denmark/DTU TIL-ACT program · checked in: repo doc + PubMed metadata (PMID 34813506)*

- **Eligible patients:** 26 (the melanoma rows inside IMPROVE-70).
- **Candidates:** predicted neoepitopes from WES/RNA; 106 recognized neoepitopes reported (=1.8% of predicted; 3.45% within IMPROVE's melanoma rows).
- **Pretreatment information:** as in IMPROVE (features recomputed in the harmonized table).
- **Outcome assay:** barcoded pMHC multimers (TIL product + blood), class I. Pre-existing.
- **Pre-vaccination baseline:** n/a
- **Outcome completeness:** per-candidate (within IMPROVE table).
- **Data access:** own raw-sequencing accession not captured in retrieved sources (controlled/unclear); processed labels flow into IMPROVE data.zip.
- **Overlapping cohorts / leakage:** one of the three IMPROVE training cohorts; on the §D PMID exclusion list (34813506). Would be inside CEDAR if CEDAR curated it.
- **Measurement compatibility:** barcoded multimer, class I, %Rank binding (via IMPROVE).
- **Licensing:** via IMPROVE data.zip (license unconfirmed).
- **Usability:** usable only with a data-access agreement / IMPROVE license; otherwise accessible only as part of the sealed IMPROVE-70 test.

### IMPROVE sub-cohort 2: metastatic urothelial anti-PD-L1, Holm et al.

*Nat Commun 2022 · PMID 35410325 · [DOI 10.1038/s41467-022-29342-0](https://doi.org/10.1038/s41467-022-29342-0) · trial: NCT02108652 · checked in: repo doc + PubMed metadata (PMID 35410325)*

- **Eligible patients:** 24 (bladder rows inside IMPROVE-70).
- **Candidates:** patient-specific barcoded-multimer libraries; 2.36% immunogenic within IMPROVE.
- **Pretreatment information:** as in IMPROVE.
- **Outcome assay:** DNA-barcoded pMHC multimers, PBMC CD8; pre vs 3-week post anti-PD-L1. Pre-existing recognition (not vaccine-induced).
- **Pre-vaccination baseline:** n/a (checkpoint pre/post, not a vaccine baseline)
- **Outcome completeness:** per-candidate (within IMPROVE table).
- **Data access:** seq accession not captured; processed labels in IMPROVE data.zip.
- **Overlapping cohorts / leakage:** IMPROVE training cohort; PMID exclusion list (35410325).
- **Measurement compatibility:** barcoded multimer, class I, %Rank.
- **Licensing:** via IMPROVE data.zip (unconfirmed).
- **Usability:** usable only with a data-access agreement / IMPROVE license; else only inside the sealed IMPROVE-70.

### IMPROVE sub-cohort 3: pan-cancer basket (preprint), Moss et al.

*bioRxiv 2024 (NOT peer-reviewed) · [DOI 10.1101/2024.03.17.585416](https://doi.org/10.1101/2024.03.17.585416) · trial: RH pan-cancer basket (ICB) · checked in: repo doc (bioRxiv DOI)*

- **Eligible patients:** 20 (basket rows inside IMPROVE-70).
- **Candidates:** WES+RNA predicted libraries; 2.16% immunogenic within IMPROVE.
- **Pretreatment information:** as in IMPROVE.
- **Outcome assay:** DNA-barcoded MHC multimers, PBMC + TIL; pre/post ICB. Pre-existing.
- **Pre-vaccination baseline:** n/a
- **Outcome completeness:** per-candidate (within IMPROVE table).
- **Data access:** NOT deposited (preprint, cc_no); labels only via IMPROVE data.zip.
- **Overlapping cohorts / leakage:** IMPROVE training cohort; drop if a published PMID appears (preprints usually not CEDAR-curated).
- **Measurement compatibility:** barcoded multimer, class I, %Rank.
- **Licensing:** preprint, no accession; via IMPROVE data.zip (unconfirmed).
- **Usability:** usable only inside the sealed IMPROVE-70 with its license; not independently.

### NCI Surgery Branch GI neoantigen TIL screen, Parkhurst et al.

*Cancer Discov 2019 · PMID 31164343 · [DOI 10.1158/2159-8290.CD-18-1494](https://doi.org/10.1158/2159-8290.CD-18-1494) · trial: NCI Surgery Branch (Rosenberg) protocols · checked in: abstract (PMID 31164343)*

- **Eligible patients:** 75 patients with common GI cancers screened; neoantigen-reactive TIL found in 62/75 (83%). Patient-linked, per-mutation.
- **Candidates:** 124 neoantigen-reactive TIL populations identified; 1.6% of gene products encoded by somatic nonsynonymous mutations were immunogenic; 99% of determinants unique (private).
- **Pretreatment information:** WES-derived mutant gene products (TMG/minigene and peptide pools); HLA typing; expression. Per-candidate numeric inputs not released as an open machine-readable table.
- **Outcome assay:** high-throughput in-vitro T-cell recognition screen of mutant gene products (TMG/tandem-minigene + peptide), autologous TIL. Pre-existing recognition (not vaccine). Class I and II.
- **Pre-vaccination baseline:** n/a
- **Outcome completeness:** per-mutation screening across all expressed nonsynonymous mutations (large negative set), but published as counts/figures, not a per-candidate inputs+outcome column table.
- **Data access:** NCI-internal; raw sequencing controlled-access; no open per-candidate recognition table deposited. Would require an NCI data-access agreement / collaboration.
- **Overlapping cohorts / leakage:** NCI Surgery Branch screens feed Gartner 2021 (the Nat Cancer ML model) and are one of the external sources in Muller/HiTIDE 2023 -> a tool trained on Gartner/Muller could not be blind-tested here. Assay (TMG/IVS) differs from multimer cohorts.
- **Measurement compatibility:** TMG/minigene IVS functional screen - NOT directly poolable with pMHC-multimer binding cohorts (TESLA/IMPROVE) or ELISPOT vaccine cohorts; mixes class I and II.
- **Licensing:** controlled; collaboration/DUA required.
- **Usability:** usable only with a data-access agreement (NCI collaboration); not usable on the open record for a per-candidate lock-and-score.

### NCI/multi-type HLA-I neoepitope ranking model, Gartner et al.

*Nat Cancer 2021 · PMID 34927080 · [DOI 10.1038/s43018-021-00197-6](https://doi.org/10.1038/s43018-021-00197-6) · trial: NCI Surgery Branch (aggregated across tumor types) · checked in: PubMed metadata (PMID 34927080) + repo doc*

- **Eligible patients:** a ranking model built on known neoepitopes aggregated across many NCI patients (patient-linked at source).
- **Candidates:** model trained on known class-I neoepitopes vs non-immunogenic candidates (counts in paper; not re-verified here beyond title/abstract metadata).
- **Pretreatment information:** class-I binding and related features; derived from WES/RNA.
- **Outcome assay:** aggregates NCI TMG/IVS recognition screens; pre-existing recognition, class I.
- **Pre-vaccination baseline:** n/a
- **Outcome completeness:** aggregated known-neoepitope set; not an open per-patient per-candidate inputs+outcome release.
- **Data access:** controlled NCI source data; the model is a predictor, not an open labeled test cohort.
- **Overlapping cohorts / leakage:** This is itself a PUBLISHED PREDICTOR (a potential comparator or a thing-under-test), AND its training data overlaps NCI Surgery Branch (Parkhurst) and feeds Muller/HiTIDE. A tool must not be blind-scored on data used to build it.
- **Measurement compatibility:** TMG/IVS functional, class I; not poolable with multimer or ELISPOT cohorts.
- **Licensing:** controlled source data; model code/availability per paper.
- **Usability:** not usable as an independent blind test (it is a predictor built on overlapping controlled data); usable as a named COMPARATOR only.

### Muller / NCI-HiTIDE harmonized neoantigen-immunogenicity datasets, Muller et al.

*Immunity 2023 · PMID 37816353 · [DOI 10.1016/j.immuni.2023.09.002](https://doi.org/10.1016/j.immuni.2023.09.002) · trial: harmonization of 2 external large-scale screens + 1 in-house · checked in: abstract (PMID 37816353) + repo doc*

- **Eligible patients:** 131 patients = 120 from two external large-scale neoantigen immunogenicity screens + 11 in-house. Patient-linked, per neo-peptide.
- **Candidates:** 46,017 somatic SNVs -> 1,781,445 neo-peptides; 212 mutations / 178 neo-peptides immunogenic (the individually-assayed positives; the rest are individually-assayed negatives - a very large negative set).
- **Pretreatment information:** harmonized WES+RNA-derived features: class-I binding, presentation-hotspot location, binding promiscuity, oncogenicity of the mutated gene, expression.
- **Outcome assay:** autologous-T-cell recognition (harmonized across source screens); pre-existing recognition, class I.
- **Pre-vaccination baseline:** n/a
- **Outcome completeness:** per neo-peptide recognition label across ~1.78M candidates; the largest harmonized recognition resource.
- **Data access:** paper is NOT open access (no PMC); data-availability statement and harmonized tables are behind www.cell.com (blocked in the repo's environment). Gfeller-lab deposit location (GitHub/Zenodo) UNCONFIRMED; GfellerLab/NeoRanking 404'd at the tried URL.
- **Overlapping cohorts / leakage:** one external screen is the NCI Surgery Branch (Gartner 2021, PMID 34927080); the 2nd external screen is UNCONFIRMED and must be read off the methods. MAY overlap TESLA if TESLA is one of its screens (UNCONFIRMED) -> TESLA-sourced rows dropped by PMID as a precaution. Predates IMPROVE (2024), so does not contain the IMPROVE-70 outcomes.
- **Measurement compatibility:** harmonized recognition labels; class I; pooling with TESLA/IMPROVE requires reconciling the underlying assays (multimer vs IVS) and binding units.
- **Licensing:** to be read off the Cell data-availability statement + Gfeller deposit; do not redistribute until confirmed.
- **Usability:** usable only with a data-access agreement / once the deposit + license are confirmed and source-PMID overlap is resolved; then the largest independent recognition test (~131 patients, or ~120 after de-duplicating the in-house 11 if the tool used them).

### CEDAR (Cancer Epitope Database and Analysis Resource), Kosaloglu-Yalcin et al.

*Nucleic Acids Res 2023 · PMID 36250634 · [DOI 10.1093/nar/gkac902](https://doi.org/10.1093/nar/gkac902) · trial: n/a (database) · checked in: abstract (PMID 36250634) + repo doc*

- **Eligible patients:** not a cohort - a per-assay aggregation of published primary literature (some of which ARE the benchmark cohorts).
- **Candidates:** snapshot 31 Jul 2022: 224,355 cancer epitopes from 875 references; ~34,889 T-cell assays; >16,100 neoepitopes from 200 references. Human-neoepitope T-cell positive:negative split NOT broken out in the paper (needs a live filtered export).
- **Pretreatment information:** per-assay metadata (peptide, HLA restriction, host, assay type, outcome); NOT a per-candidate pretreatment-feature table.
- **Outcome assay:** mixed (multimer, cytokine release, proliferation, cytotoxicity) - records negatives and positives; per-row source PMID.
- **Pre-vaccination baseline:** varies; induction field distinguishes 'Naturally occurring disease' vs 'Vaccination' vs 'Animal model'.
- **Outcome completeness:** per-assay; recognition can be isolated (human AND naturally-occurring AND cytokine/proliferation/multimer), with cytotoxicity and vaccination kept in separate columns.
- **Data access:** freely accessible (cedar.iedb.org); IEDB data is CC BY 4.0 with a citation request (the identical CC BY 4.0 on the CEDAR download page is UNCONFIRMED from the blocked environment). Bulk tcell_full_v3.zip + REST API available when the host is allowlisted.
- **Overlapping cohorts / leakage:** NOT an independent cohort - it is a UNION of primary studies, some of which are benchmark cohorts (TESLA, Kristensen, Holm likely curated). Must dedupe by source PMID; used as a RETRIEVAL/evidence index, never as a held-out test.
- **Measurement compatibility:** heterogeneous assays by design; usable only after filtering to one assay family and one endpoint.
- **Licensing:** CC BY 4.0 (verify on live page).
- **Usability:** not usable as a blind test cohort; usable as an evidence/retrieval index for the recognition endpoint with PMID-level de-duplication, once the host is reachable.

### NeoVax, Ott et al. (ANCHOR for vaccine-induced)

*Nature 2017 · PMID 28678778 · [DOI 10.1038/nature22991](https://doi.org/10.1038/nature22991) · trial: NCT01970358 · checked in: repo doc + PubMed metadata (PMID 28678778)*

- **Eligible patients:** 10 enrolled -> 8 vaccines made -> 6 vaccinated and immunogenicity-analyzed (patient-linked, per immunizing peptide).
- **Candidates:** 97 unique immunizing long peptides (CD4 arm 297 assay peptides -> 97 IMP; CD8 arm 173 epitope peptides -> 91 IMP).
- **Pretreatment information:** NetMHCpan v2.4 class-I IC50 (the standard ranking), RNA-seq TPM of the mutated allele, mutation class - present but only as figure heatmap rings (Ext Data Fig 8b) and licensed Nature supplements; NOT openly machine-readable.
- **Outcome assay:** ex vivo IFN-gamma ELISPOT (CD4; +1 round pre-stimulation), CD8 after in-vitro stimulation, class II tetramer for phenotyping.
- **Pre-vaccination baseline:** yes - paired pre/post (Ext Data Fig 6a matched pre- vs wk16 ELISPOT); pre-vaccination per-candidate responses are essentially all negative, so the usable pretreatment evidence is the tumor/sequence inputs, not a pre-existing immune signal.
- **Outcome completeness:** per-IMP deconvoluted calls: CD4 58/97 (~60%, saturated at budget 3), CD8 15/91 (~16%, the discriminating regime). Pool-level results and non-deconvoluted IMP = UNKNOWN (never a negative). Post-pembrolizumab responses (Pts 2,6) excluded from the vaccine-induced endpoint.
- **Data access:** WES/RNA under dbGaP phs001451.v2.p1 (controlled DUA). Per-candidate numeric inputs locked in licensed supplements/heatmaps.
- **Overlapping cohorts / leakage:** Ott 2017's 6 patients are a SUBSET of Hu 2021's 8 (same trial, follow-up). If NeoVax is held out, Hu 2021 and any NeoVax follow-up must be excluded from training AND retrieval.
- **Measurement compatibility:** ELISPOT / IVS (functional) - NOT poolable with multimer/tetramer binding cohorts; mixes class I and II.
- **Licensing:** Nature supplements licensed; dbGaP controlled.
- **Usability:** not usable on the open record (inputs not machine-readable, outcomes figure/pool-encoded, 6 patients, CD4 saturated). Usable only with a partner-provided per-candidate table (place under .data-cache, never committed) - and even then it is development-scale, not a powered independent test.

### NeoVax long-term follow-up, Hu et al.

*Nat Med 2021 · PMID 33479501 · [DOI 10.1038/s41591-020-01206-4](https://doi.org/10.1038/s41591-020-01206-4) · trial: NCT01970358 (same trial as Ott 2017) · checked in: repo doc + PubMed metadata (PMID 33479501)*

- **Eligible patients:** 8 (patients 1-6 ARE Ott 2017's 6 vaccinated + 2 additional).
- **Candidates:** same NeoVax long-peptide platform; follow-up reports memory/spreading, no new per-candidate immunogenicity rate.
- **Pretreatment information:** as Ott 2017 (not openly machine-readable).
- **Outcome assay:** IFN-gamma ELISpot, class II tetramer, scRNA (median ~310 cells/patient).
- **Pre-vaccination baseline:** follow-up of the paired-baseline anchor.
- **Outcome completeness:** long-term persistence + epitope spreading; not a fresh per-candidate labeled set. Hu's spreading analysis also reuses the Ott 2020 NEO-PV-01 cohort (data-level overlap).
- **Data access:** dbGaP phs001451.v2.p1 (controlled DUA); TCR in supplements.
- **Overlapping cohorts / leakage:** DUPLICATE of the anchor patients -> must be excluded wherever NeoVax patients are held out; also data-level overlap with Ott 2020.
- **Measurement compatibility:** ELISpot/tetramer; not poolable with multimer binding cohorts.
- **Licensing:** controlled.
- **Usability:** not usable (follow-up/duplicate of the anchor; no independent per-candidate labels).

### IVAC MUTANOME, Sahin et al.

*Nature 2017 · PMID 28678784 · [DOI 10.1038/nature23003](https://doi.org/10.1038/nature23003) · trial: NCT02035956 · checked in: repo doc + PubMed metadata (PMID 28678784)*

- **Eligible patients:** 13 widely cited, but the OPEN abstract states only 'five patients with metastatic disease' - exact N NOT verifiable from open text.
- **Candidates:** ~10 neo-epitopes/patient (2 pentatope RNAs x 5), ~130 total (commonly cited; per-epitope table in licensed supplements).
- **Pretreatment information:** computational neo-epitope prediction + expression; in Nature supplements (licensed), not openly machine-readable.
- **Outcome assay:** ELISPOT/ICS (per paper; not confirmable from open text). Post-vaccination, paired, de novo + pre-existing distinguished.
- **Pre-vaccination baseline:** yes (paired).
- **Outcome completeness:** headline 'all patients responded to multiple neo-epitopes'; per-epitope immunogenicity table not open.
- **Data access:** not open-access via PMC; accession/assay/per-epitope counts unverified.
- **Overlapping cohorts / leakage:** independent (BioNTech/TRON Mainz); no patient overlap with NeoVax.
- **Measurement compatibility:** ELISPOT/ICS; not poolable with multimer cohorts.
- **Licensing:** licensed/unconfirmed.
- **Usability:** not usable on the open record; data-access agreement required and even then small/heterogeneous.

### GBM neoantigen vaccine, Keskin et al.

*Nature 2019 · PMID 30568305 · [DOI 10.1038/s41586-018-0792-9](https://doi.org/10.1038/s41586-018-0792-9) · trial: NCT02287428 · checked in: repo doc + PubMed metadata (PMID 30568305)*

- **Eligible patients:** 10 enrolled; 8 vaccinated; 5 booster-evaluable; effectively ~2 interpretable (patients 7 & 8) after a dexamethasone confound suppressed responses in the steroid-treated patients.
- **Candidates:** median 12 immunizing long peptides/patient (range 7-20).
- **Pretreatment information:** NetMHCpan v2.4 class I IC50<500nM (Suppl Table 3a,b), RNA-seq (Suppl Table 1b) - in licensed Nature SI Excel + Extended Data figures, not openly machine-readable.
- **Outcome assay:** ex vivo IFN-gamma ELISPOT, IVS, single-cell TCR. Post-vaccination prime-boost, de novo, paired.
- **Pre-vaccination baseline:** yes (de novo).
- **Outcome completeness:** de novo CD4/CD8 in steroid-free patients; per-peptide calls in figures only; ~2 interpretable patients caps usefulness.
- **Data access:** author manuscript open in PMC; per-candidate values in licensed SI; own sequencing accession dbGaP phs001519 (controlled); raw not captured.
- **Overlapping cohorts / leakage:** same group as Ott/Wu (DFCI/Broad), shared methodology, but a DIFFERENT disease/trial/patients - NO patient overlap.
- **Measurement compatibility:** ELISPOT/IVS; not poolable with multimer cohorts.
- **Licensing:** SI licensed; dbGaP controlled.
- **Usability:** not usable (steroid confound + ~2 interpretable patients + inputs not open).

### GAPVAC-101 actively personalized GBM vaccine, Hilf et al.

*Nature 2019 · PMID 30568303 · [DOI 10.1038/s41586-018-0810-y](https://doi.org/10.1038/s41586-018-0810-y) · trial: GAPVAC-101 · checked in: repo doc + PubMed metadata (PMID 30568303)*

- **Eligible patients:** 15 vaccinated; but the neoepitope arm (APVAC2) is ~2 neoepitopes/patient and APVAC1 is unmutated shared antigens (not neoantigens).
- **Candidates:** APVAC2 ~2 neoepitopes/patient.
- **Pretreatment information:** predicted binding + immunopeptidome (mass spec) + expression; not openly machine-readable.
- **Outcome assay:** ELISPOT/ICS; APVAC2 predominantly CD4 Th1 responses. Paired.
- **Pre-vaccination baseline:** yes.
- **Outcome completeness:** neoepitope arm too small per patient and mixes unmutated antigens.
- **Data access:** licensed supplements; independent consortium.
- **Overlapping cohorts / leakage:** independent consortium; no patient overlap.
- **Measurement compatibility:** ELISPOT/ICS; not poolable; mixes class I and II and unmutated antigens.
- **Licensing:** licensed.
- **Usability:** not usable (neoepitope arm too small per patient).

### Dendritic-cell neoantigen vaccine, Carreno et al.

*Science 2015 · PMID 25837513 · [DOI 10.1126/science.aaa3828](https://doi.org/10.1126/science.aaa3828) · trial: not a registered RCT (pilot) · checked in: repo doc + PubMed metadata (PMID 25837513)*

- **Eligible patients:** 3.
- **Candidates:** 21 class-I 9mers tested (7/patient); 9 immunogenic, 12 tested-negative.
- **Pretreatment information:** in-silico HLA-A*02:01 affinity + T2 binding assay (Table S4); cDNA-capture expression (Tables S1-S3); mass-spec confirmation. PARTIAL open (inputs in SI; outcome figure-based).
- **Outcome assay:** DC loaded with peptides; per-candidate immunogenicity in Fig 1B (figure-encoded). Paired (mixed de novo + pre-existing). Class I only.
- **Pre-vaccination baseline:** yes (mixed).
- **Outcome completeness:** 9/21 immunogenic + 12 tested-negative, but outcome is a figure, not a machine-readable column.
- **Data access:** sequencing in NCBI BioProject PRJNA278450 (OPEN - the one open sequencing accession among the vaccine cohorts); per-candidate immunogenicity still figure-encoded.
- **Overlapping cohorts / leakage:** independent (WashU); no patient overlap.
- **Measurement compatibility:** DC-vaccine T-cell readout, class I only; not poolable with multimer cohorts.
- **Licensing:** SI reusable per Science terms; BioProject open.
- **Usability:** not usable as a standalone blind test (3 patients, outcome figure-encoded); the open BioProject helps only for re-deriving inputs. Data-access not the blocker; size and format are.

### NEO-PV-01 + anti-PD-1 (melanoma/NSCLC/bladder), Ott et al.

*Cell 2020 · PMID 33064988 · [DOI 10.1016/j.cell.2020.08.053](https://doi.org/10.1016/j.cell.2020.08.053) · trial: NCT02897765 · checked in: repo doc + PubMed metadata (PMID 33064988)*

- **Eligible patients:** 82 vaccinated/analyzed (the largest vaccine-induced cohort).
- **Candidates:** up to 20 immunizing peptides/patient.
- **Pretreatment information:** predicted binding + expression; in Cell supplements (licensed), not openly machine-readable.
- **Outcome assay:** ELISPOT; de novo responses reported largely pooled ('all patients').
- **Pre-vaccination baseline:** yes (paired), but vaccine starts AFTER a nivolumab lead-in.
- **Outcome completeness:** de novo responses reported pooled; per-candidate inputs not open. CONFOUNDED by concurrent anti-PD-1 - 'vaccine-induced' cannot be cleanly separated from checkpoint-induced.
- **Data access:** Cell supplements licensed; Neon Therapeutics trial.
- **Overlapping cohorts / leakage:** different trial/company; no patient overlap with NeoVax, but Hu 2021 reused 33 of its 330 non-vaccine neoepitopes (data-level).
- **Measurement compatibility:** ELISPOT; not poolable with multimer cohorts.
- **Licensing:** licensed.
- **Usability:** not usable (confounded by concurrent anti-PD-1; outcomes pooled; inputs not open).

### NEO-PV-01 + chemo + anti-PD-1 (NSCLC), Awad et al.

*Cancer Cell 2022 · PMID 36027916 · [DOI 10.1016/j.ccell.2022.08.003](https://doi.org/10.1016/j.ccell.2022.08.003) · trial: phase Ib (NEO-PV-01, first-line non-squamous NSCLC) · checked in: abstract (PMID 36027916)*

- **Eligible patients:** 38 treated/analyzed.
- **Candidates:** personalized neoantigen set per patient (up to ~20); exact per-patient counts in licensed supplements.
- **Pretreatment information:** predicted binding + expression (BioNTech pipeline); not openly machine-readable.
- **Outcome assay:** ELISPOT/flow; de novo CD4+ and CD8+ neoantigen-specific responses post-vaccination; epitope spread to KRAS G12C/G12V detected.
- **Pre-vaccination baseline:** yes (de novo post-vaccination).
- **Outcome completeness:** de novo responses reported; CONFOUNDED by concurrent pemetrexed/carboplatin chemotherapy AND pembrolizumab - vaccine effect not separable.
- **Data access:** Cancer Cell supplements licensed; BioNTech/Natera.
- **Overlapping cohorts / leakage:** NEO-PV-01 platform (shares lineage with Ott 2020 NEO-PV-01 but a different trial/patients).
- **Measurement compatibility:** ELISPOT; not poolable with multimer cohorts.
- **Licensing:** licensed.
- **Usability:** not usable (concurrent chemo + anti-PD-1 confound; inputs not open).

### autogene cevumeran (PDAC), Rojas et al.

*Nature 2023 · PMID 37165196 · [DOI 10.1038/s41586-023-06063-y](https://doi.org/10.1038/s41586-023-06063-y) · trial: NCT04161755 · checked in: abstract (PMID 37165196)*

- **Eligible patients:** 16 treated with atezolizumab + autogene cevumeran (15 then received mFOLFIRINOX).
- **Candidates:** a maximum of 20 neoantigens per patient; 25 neoantigens induced responses (per repo/paper).
- **Pretreatment information:** WES/RNA from resected PDAC (BioNTech uridine mRNA-lipoplex pipeline); per-candidate inputs in licensed supplements, not openly machine-readable; sequencing accession NOT present in retrieved PMC text (flagged unverified).
- **Outcome assay:** ex vivo high-threshold IFN-gamma ELISpot (>7 spots) + CloneTrack; de novo high-magnitude neoantigen-specific T cells in 8/16.
- **Pre-vaccination baseline:** yes (de novo).
- **Outcome completeness:** de novo responses in 8/16; per-candidate inputs not open. CONFOUNDED by concurrent atezolizumab (anti-PD-L1) + mFOLFIRINOX.
- **Data access:** Nature supplements licensed; sequencing accession unconfirmed (nature.com blocked in repo env).
- **Overlapping cohorts / leakage:** independent (BioNTech/Genentech/MSK); no patient overlap.
- **Measurement compatibility:** ELISpot; not poolable with multimer cohorts.
- **Licensing:** licensed.
- **Usability:** not usable on the open record (inputs not machine-readable, 16 patients, concurrent anti-PD-L1 + chemo confound); data-access agreement required.

### ChAd68/samRNA neoantigen vaccine + nivo/ipi (metastatic solid tumors), Palmer et al.

*Nat Med 2022 · PMID 35970920 · [DOI 10.1038/s41591-022-01937-6](https://doi.org/10.1038/s41591-022-01937-6) · trial: NCT03639714 · checked in: abstract (PMID 35970920)*

- **Eligible patients:** phase 1/2 interim; small per-arm numbers (exact N not re-extracted; primary endpoints were safety and RP2D).
- **Candidates:** individualized neoantigen cassettes (Gritstone EDGE-selected); per-patient counts in supplements.
- **Pretreatment information:** Gritstone EDGE model features from WES/RNA; not openly machine-readable per candidate.
- **Outcome assay:** ex vivo/IVS T-cell assays; vaccination induced long-lasting neoantigen-specific CD8 T-cell responses (reported in aggregate).
- **Pre-vaccination baseline:** yes (post-vaccination induction).
- **Outcome completeness:** immunogenicity reported as aggregate CD8 induction, not an open per-candidate table. CONFOUNDED by concurrent nivolumab + ipilimumab (dual checkpoint blockade).
- **Data access:** Nat Med supplements licensed; Gritstone.
- **Overlapping cohorts / leakage:** independent (Gritstone EDGE predictor is itself a model; no patient overlap).
- **Measurement compatibility:** ELISpot/IVS; not poolable; concurrent dual checkpoint.
- **Licensing:** licensed.
- **Usability:** not usable (aggregate immunogenicity, dual-checkpoint confound, inputs not open).

### mRNA-4157 (V940) + pembrolizumab, KEYNOTE-942, Weber et al.

*Lancet 2024 · PMID 38246194 · [DOI 10.1016/S0140-6736(23)02268-7](https://doi.org/10.1016/S0140-6736(23)02268-7) · trial: NCT03897881 · checked in: abstract (PMID 38246194)*

- **Eligible patients:** 157 randomized (107 combination, 50 pembrolizumab monotherapy).
- **Candidates:** mRNA-4157 encodes up to 34 neoantigens/patient (platform); the primary Lancet paper does NOT publish a per-patient per-epitope immunogenicity table.
- **Pretreatment information:** Moderna/Merck neoantigen-selection pipeline from WES/RNA; not released per candidate.
- **Outcome assay:** the registered PRIMARY endpoint is recurrence-free survival (clinical), with distant-metastasis-free survival secondary; per-epitope immune readouts are not the primary deliverable and are not openly machine-readable.
- **Pre-vaccination baseline:** not a per-candidate immune baseline in the primary paper.
- **Outcome completeness:** clinical endpoint only (RFS HR 0.561, 95% CI 0.309-1.017, p=0.053); NO per-epitope recognition labels published; CONFOUNDED by concurrent pembrolizumab for any immune readout.
- **Data access:** trial sponsor (Moderna/Merck); no open per-candidate release.
- **Overlapping cohorts / leakage:** independent; sponsor-held.
- **Measurement compatibility:** clinical endpoint - not an epitope-level recognition assay at all.
- **Licensing:** sponsor-controlled.
- **Usability:** not usable for a per-epitope blinded benchmark (its public endpoint is clinical RFS, not per-candidate immunogenicity).

### Combined immunopeptidomics + TIL recognition (melanoma), Kalaora et al.

*Cancer Discov 2018 · PMID 30209080 · [DOI 10.1158/2159-8290.CD-17-1418](https://doi.org/10.1158/2159-8290.CD-17-1418) · trial: n/a (observational; Weizmann/MD Anderson/NCI) · checked in: abstract (PMID 30209080)*

- **Eligible patients:** 7 patients (16 tumors).
- **Candidates:** HLA-peptidomics + neoantigen prediction; 11 mutated ligands tested, 4 immunogenic (2 neoantigen-specific clonotypes killed ~90% of autologous cells).
- **Pretreatment information:** HLA class-I immunopeptidome (mass spec) + WES/RNA neoantigen prediction. Candidate enumeration is MS-presentation-based, differing from pure prediction-based cohorts.
- **Outcome assay:** TIL recognition (functional) of MS-identified + predicted neoantigens; pre-existing, class I.
- **Pre-vaccination baseline:** n/a
- **Outcome completeness:** small per-candidate recognition set (11 tested); not a scalable inputs+outcome table.
- **Data access:** immunopeptidomics via PRIDE/ProteomeXchange typical for the group (accession not re-verified here); raw sequencing controlled/unclear.
- **Overlapping cohorts / leakage:** involves NCI (Rosenberg) and BioNTech/TRON co-authors; MS-based candidate sets may enter CEDAR/immunopeptidomics resources.
- **Measurement compatibility:** MS-presentation + functional TIL readout; class I; not directly poolable with multimer-prediction cohorts (different candidate-enumeration basis).
- **Licensing:** per-repository (unconfirmed).
- **Usability:** not usable at scale (7 patients, 11 tested ligands); illustrative only. Data-access agreement would be needed for raw inputs.

### MS identification of native melanoma neoepitopes + T-cell test, Bassani-Sternberg et al.

*Nat Commun 2016 · PMID 27869121 · [DOI 10.1038/ncomms13404](https://doi.org/10.1038/ncomms13404) · trial: n/a (observational; TUM/Max Planck) · checked in: abstract (PMID 27869121)*

- **Eligible patients:** small (melanoma tissue immunopeptidome; T-cell testing on a subset; per-patient N not a cohort-scale design).
- **Candidates:** 95,500 patient-presented peptides surveyed; 11 mutated ligands identified, 4/11 proved immunogenic by neoantigen-specific T-cell responses.
- **Pretreatment information:** MS immunopeptidome of native tumor tissue (presentation-based candidate identification), not a prediction-feature table.
- **Outcome assay:** neoantigen-specific T-cell responses (functional), tumor-reactive T cells in tumor + blood; pre-existing, class I.
- **Pre-vaccination baseline:** n/a
- **Outcome completeness:** 11 mutated ligands tested, 4 immunogenic; a proof-of-principle set, not a per-candidate inputs+outcome benchmark.
- **Data access:** MS data via ProteomeXchange/PRIDE typical (accession not re-verified here).
- **Overlapping cohorts / leakage:** foundational immunopeptidomics dataset reused across MS-presentation predictors (e.g. MixMHCpred lineage).
- **Measurement compatibility:** MS-presentation + functional; class I; not poolable with prediction-ranked multimer cohorts.
- **Licensing:** per-repository.
- **Usability:** not usable at scale (handful of tested ligands); illustrative of the MS-presentation route only.

## Overlapping cohorts

| A | B | Relation | What to do |
|---|---|---|---|
| Ott 2017 (28678778) | Hu 2021 (33479501) | SAME trial NCT01970358; Ott's 6 vaccinated patients are a subset of Hu's 8; Hu is the long-term follow-up | exclude Hu (and any NeoVax follow-up) from training AND retrieval whenever NeoVax patients are held out |
| Hu 2021 (33479501) | Ott 2020 NEO-PV-01 (33064988) | DATA-LEVEL: Hu's epitope-spreading analysis reuses 33 of 330 non-vaccine neoepitopes from the 25-patient NEO-PV-01 cohort | do not treat Hu's spreading analysis as independent of Ott 2020 |
| Ott 2017 (28678778) | Keskin 2019 (30568305) | same group (DFCI/Broad, Wu/Ott), shared SLP+poly-ICLC methodology, different disease/trial/patients | no patient overlap; platform/cancer differ |
| NEO-PV-01 (Ott 2020, 33064988) | NEO-PV-01 NSCLC (Awad 2022, 36027916) | same vaccine platform/company (Neon->BioNTech), different trials/patients | no patient overlap; both ELISPOT, both checkpoint-confounded |
| IMPROVE-70 (38633261) | Kristensen 26 (34813506) + Holm 24 (35410325) + Moss basket 20 (bioRxiv) | IMPROVE training set = its three source cohorts (26+24+20) | IMPROVE RF is trained on exactly these -> never compare against IMPROVE's own RF; the 70 are the sealed external test only for a tool NOT trained on them |
| IMPROVE-70 (38633261) | CEDAR (36250634) | data.zip ships a bundled CEDAR extract; CEDAR likely curates Kristensen/Holm | drop CEDAR rows with source PMIDs 34813506/35410325 from any dev/index; confirm no candidate overlap |
| Muller/HiTIDE (37816353) | NCI Surgery Branch (Parkhurst 31164343 / Gartner 34927080) | an NCI Surgery Branch screen (Gartner 2021) is one of Muller's two external screens | a tool trained on Gartner/Muller cannot be blind-tested on NCI; add each contributing PMID to the exclusion list |
| Muller/HiTIDE (37816353) | TESLA (33038342) | MAY overlap if TESLA is Muller's 2nd external screen (UNCONFIRMED) | drop TESLA-sourced Muller rows by PMID as a precaution; confirm from Muller methods when cell.com is reachable |
| TESLA (33038342) | common predictors (NetMHCpan/PRIME/BigMHC) | TESLA is widely reused to benchmark/train predictors; its foreignness feature uses IEDB | a comparator predictor may already have seen TESLA -> treat TESLA as development, not a clean independent test, for such predictors |
| this project | TESLA (33038342) | the project fit its LOPO evidence model on TESLA outcomes (lock/reveal) | TESLA is DEVELOPMENT for this project; it cannot also serve as the independent held-out test |
| Sahin 2017 / Hilf 2019 / Carreno 2015 / Rojas 2023 / Palmer 2022 / Weber 2024 | * | independent groups/companies | no patient overlap among them |

## Not verified in this audit

- TESLA 37/608 and 4/310 immunogenic counts: confirmed in prior repo docs and the paper, but the abstract I opened states only the 608 and 310 assayed totals and the ~98%-filtered/precision>0.70 model performance, not the 37/4 positives. Treat the positive counts as repo/paper-detail, not abstract-verified.
- Muller/HiTIDE: 131-patient (120 external + 11 in-house), 178-immunogenic-neo-peptide and 46,017-SNV / 1,781,445-neo-peptide counts are abstract-verified (PMID 37816353), but the identity of the 2nd external screen, the exact deposit location/URL, the license, and whether TESLA is one of its screens are ALL unconfirmed (full text behind cell.com, blocked).
- IMPROVE data.zip license: no LICENSE file found in the repo at audit time; reuse terms genuinely unconfirmed.
- Sahin 2017 patient count: '13' is widely cited but the open abstract states only 'five patients with metastatic disease'; exact N and the per-epitope immunogenicity table are not open-access-verifiable.
- Rojas 2023 sequencing-data accession: not present in retrieved PMC text; flagged unverified (nature.com blocked in the repo environment).
- Gartner 2021 and Palmer 2022 per-candidate/per-patient counts were not re-extracted beyond title+abstract metadata; endpoints and confounds are abstract-verified but exact N per arm are not.
- Weber/KEYNOTE-942: the mRNA-4157 platform encodes up to 34 neoantigens/patient (general knowledge), but the Lancet primary paper publishes a clinical RFS endpoint and no open per-epitope immunogenicity table; any per-epitope data would be in a separate/sponsor report not audited here.
- Kristensen/Holm/Moss standalone raw-sequencing accessions and licenses were not captured from retrieved sources; they are accessible in practice only via the IMPROVE harmonized release.
- Immunopeptidomics cases (Kalaora 2018, Bassani-Sternberg 2016) MS-data accessions (ProteomeXchange/PRIDE) were not re-verified in this session; marked accordingly.
- 'Blind' for any open cohort is procedural, not information-theoretic: the outcomes already exist and several are public, so a determined operator could in principle have seen them. Only a separate-evaluator custody chain (as the project built) and a prospective partner screen mitigate this.

## How this connects to earlier work in this repository

- vaccine-feasibility-1 (TESLA, Wells 2020 Cell, PMID 33038342): TESLA is the one in-hand cohort whose licensed Table S4 separates per-candidate INPUTS (NetMHCpan affinity nM, measured affinity, tumor abundance, stability, agretopicity, foreignness, etc.) from the per-candidate OUTCOME (VALIDATED = autologous-T-cell recognition). Public marginals: 6 patients, 608 synthesized/assayed candidates, 37 validated immunogenic (~6%). A retrospective recognition ranking is feasible from Table S4 alone (no controlled Synapse join needed); a reconstructed ten-candidate / budget-3 panel run showed the locked MHC-I binding comparator recovered 19/34 in-panel positives (above random 10.2, below ceiling 32). VERDICT: retrospectively illustrative only, NOT powered to certify a ranker (6 patients; ~391 patients needed for the registered +10pp MCID). Report as a per-patient case series; TESLA is development-only.
- vaccine-benchmark-1 (Helios recognition benchmark): budget-3 'find >=1 already-recognized candidate' on TESLA, 6 patients. Pre-registered challenger (shortlist_selection) vs comparator (top-3 NetMHCpan): net -1 patient, 95% CI [-0.667,+0.333] spans zero, MCID not met, NO claim of benefit. Lock->verify->reveal discipline: picks/model/code/patient-list hashed before any outcome is read; untested candidate = UNKNOWN (never a negative); pooled response never attributed to an individual candidate; whole patients kept together; models fit leave-one-patient-out. A separate predict-external / reveal-external path never fits and never reads a development label, for an independent cohort, with an already-fitted shared model (model/2) using a unit-free within-patient binding percentile.
- vaccine-benchmark-1 RAG (Parts 3-5): added retrieved prior recognition observations to the shared model. On TESLA (6 patients) retrieval changed 0/6 picks and zeroed all 3 retrieval weights, because TESLA neoepitopes are private (0 shared peptides across patients) -> no cross-patient match to retrieve. A powered retrieval test needs a corpus with recurrent epitopes across many studies (CEDAR + Muller), which the network policy blocked. Retrieval ships as a display-only evidence card, not a ranker change.
- vaccine-benchmark-1 IMPROVE audit (Borch 2024, PMID 38633261): CORRECTED verdict. Earlier '0 of 70 usable' was WRONG (it read the sparse 3-column tool table). The authors' data.zip (openly downloadable from the IMPROVE_paper GitHub, 103,626,234 bytes) contains data/03_data_for_CV/IMPROVE/03_3_final_peptide_features_Partition_for_CV.txt (15,857,933 bytes, sha256 382edf8a...): 17,520 candidates, 70 distinct patients (melanoma 26 / bladder 24 / Basket 20, no cross-cohort patients), 88 columns incl. 27 selection-time features (~<=1% missing), patient grouping, and the authors' 5 CV folds. Outcome columns (identity/response/validation, indices 20-22) are kept SEALED by a separate evaluator. IMPROVE QUALIFIES as an independent EXISTING-recognition external test of up to 70 patients / 17,520 individually-assayed candidates, NOT as development data (it is IMPROVE's own RF CV set, so never compare against IMPROVE's own RF). Remaining blockers: (gate 7) reuse terms UNCONFIRMED (no LICENSE file in repo), and (gate 5/cohort) must confirm no overlap with any dev corpus (CEDAR/Muller/TESLA). Units: IMPROVE binding is percentile %Rank (RankEL/RankBA), NOT nM; no measured-affinity column; so a nM floor like 500 does not translate and %Rank must be used for the IMPROVE comparator.
- vaccine-benchmark-1 dev-set-and-index (Part 3): TESLA is the only license-clean, leakage-safe, fully-in-hand recognition cohort WITH features + labels + reuse path -> used as development. CEDAR (PMID 36250634) is a per-assay aggregation of published literature (records negatives; per-row source PMID) - NOT an independent cohort; overlap handled by source-PMID exclusion. Muller/NCI-HiTIDE (PMID 37816353) is a harmonized recognition set (131 patients = 120 external + 11 in-house) but is behind cell.com (blocked) with an unconfirmed deposit/license. Enforced PMID exclusion list for any index/training: {33038342 TESLA, 34813506 Kristensen, 35410325 Holm, any published RH-basket PMID, the held-out study of the run}. Whole-STUDY hold-out is not exercisable inside a single-study (TESLA-only) dev set; whole-PATIENT hold-out is enforced throughout.
- vaccine-induced-1 (Ott 2017 NeoVax anchor, PMID 28678778, NCT01970358): endpoint = vaccine-induced (newly detected/increased post-vaccine, paired). On the openly published record the learn-on-development/test-on-held-out comparison CANNOT be run. All four gate conditions fail: (1) per-candidate pretreatment inputs (binding IC50, expression TPM) are only in licensed supplements / figure heatmaps - zero off-the-shelf tables across all vaccine cohorts; (2) outcomes are often figure-encoded or pooled; (3) vaccine-only de-novo-interpretable cohorts are tiny and heterogeneous (Ott 6, Sahin ~13, Carreno 3, Keskin effectively ~2 after a dexamethasone confound, Hilf neoepitope arm ~2/pt), differ in assay/peptide/cancer/adjuvant, and the largest (Ott 2020 n=82) is confounded by concurrent anti-PD-1; (4) whole-patient hold-out leaves too few per split - a >=10pp coverage@3 difference needs ~80-120 patients. The CD4 arm of Ott is saturated at ~60% responders, so a 3-pick budget cannot discriminate there; the CD8 arm (~16%) is the discriminating regime. Honest deliverable = source-linked table + pre-registered design + CPU harness + clearly-synthetic demo + exact partner-lab fields; no fabricated result.
- Overlap discipline already fixed by the project: Ott 2017's 6 vaccinated patients are a SUBSET of Hu 2021's 8 (same trial NCT01970358, long-term follow-up) -> if NeoVax patients are held out, Hu 2021 and every NeoVax follow-up must be excluded from training AND retrieval. Hu 2021's epitope-spreading analysis also reuses the Ott 2020 NEO-PV-01 cohort (data-level overlap). Keskin is the same group (DFCI/Broad) but a different GBM trial with no patient overlap.

*Research use only. An audit of what could be tested, not a test. Reserve the word "prospective" for a design in which the tool is frozen before the scoring outcomes exist.*
