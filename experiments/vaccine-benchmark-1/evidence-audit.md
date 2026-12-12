# Evidence Audit: Neoantigen T-cell-Recognition & Personalized-Vaccine Cohorts

Defensive cancer-immunotherapy benchmark audit. Sources: PubMed / PubMed Central and bioRxiv via Claude Science MCP tools (plus two WebSearch / three WebFetch confirmations). Generated 2026-12-07.

**Data-hygiene statement:** Only accession IDs, study-level/aggregate published counts, access terms, and methodology were captured. No per-patient per-candidate recognition labels, peptide sequences, or HLA genotypes were collected. Full-text JSON was parsed programmatically for aggregate counts/accessions only.

**PubMed attribution:** Metadata/full text from PubMed/PMC. DOIs linked per row. The Moss et al. basket cohort is a bioRxiv preprint (NOT peer-reviewed).

## Master table (one row per cohort)

| Cohort | PMID / DOI | Journal yr | Accession(s) & repo | Access | Patients (N) | Cancer type(s) | Candidate selection | Assay | Timing | Immunogenic (positives) | Tested / negatives | Endpoint |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **TESLA** (Wells) | 33038342 / [10.1016/j.cell.2020.09.015](https://doi.org/10.1016/j.cell.2020.09.015) | Cell 2020 | Synapse **syn21048999** (benchmark); dbGaP **phs000452.v3.p1** (molecular) | **Open** (Synapse) + controlled-DUA (dbGaP raw) | **6** validation (3 melanoma + 3 NSCLC); indep. cohort **3** melanoma | metastatic melanoma, NSCLC | Consortium: 25–28 teams' top-ranked pMHC from shared WES/RNA; 6-digit HLA; synth >90% pure | **pMHC multimer** (6-subj); **tetramer** (indep. 310) | Pre-existing (patient-matched PBMC) | **37 / 608 (6%)**; indep. **4 / 310** | 571 non-immunogenic (primary) | **EXISTING** |
| **IMPROVE** (Borch/Nielsen/Hadrup) | 38633261 / [10.3389/fimmu.2024.1360281](https://doi.org/10.3389/fimmu.2024.1360281) | Front Immunol 2024 | **GitHub** SRHgroup/IMPROVE_paper + _tool (no ENA/EGA/SRA/dbGaP) | Open code/processed; raw per source cohorts | **70** (26+24+20) | melanoma, urothelial, pan-cancer basket | MuPeXI; NetMHCpan-4.0 %Rank<2 binders; PrioScore | **DNA-barcoded pMHC multimers**; PBMC ± TIL | Existing (TIL-ACT / pre-post ICB) | **467 / 17,520 (2.7%)** | 17,053 non-immunogenic | **EXISTING** |
| ↳ IMPROVE-1 melanoma TIL-ACT (Kristensen) | 34813506 / [10.1172/JCI150535](https://doi.org/10.1172/JCI150535) | J Clin Invest 2022 | own accession not captured | controlled/unclear | **26** | metastatic melanoma | predicted neoepitopes from WES/RNA | barcoded pMHC multimers (TIL product + blood) | Existing (TIL-ACT) | **106 neoepitopes = 1.8% of predicted** (paper); 3.45% in IMPROVE | not isolated | **EXISTING** |
| ↳ IMPROVE-2 mUC anti-PD-L1 (Holm) | 35410325 / [10.1038/s41467-022-29342-0](https://doi.org/10.1038/s41467-022-29342-0) | Nat Commun 2022 | **NCT02108652**; seq accession not captured | controlled/unclear | **24** | metastatic urothelial carcinoma | patient-specific barcoded multimer libraries | DNA-barcoded pMHC multimers; PBMC CD8 | Pre vs 3-wk post anti-PD-L1 (existing) | 2.36% in IMPROVE | not isolated | **EXISTING** |
| ↳ IMPROVE-3 pan-cancer basket (Moss, **preprint**) | — / [10.1101/2024.03.17.585416](https://doi.org/10.1101/2024.03.17.585416) | bioRxiv 2024 | none (cc_no) | **not deposited** (preprint) | **20** | pan-cancer solid metastatic | WES+RNA predicted libraries | DNA-barcoded MHC multimers; PBMC + TIL | Pre/post ICB (existing) | 2.16% in IMPROVE | not isolated | **EXISTING** |
| **NeoVax** (Ott) | 28678778 / [10.1038/nature22991](https://doi.org/10.1038/nature22991) | Nature 2017 | **NCT01970358**; dbGaP (pending at pub → later **phs001451.v2.p1**) | controlled-DUA | **10 enrolled; 6 vaccinated** | melanoma (resected III/IV) | WES/RNA; HLA-I binder prediction; ≤20 long peptides/pt | ex vivo **IFN-γ ELISPOT** (CD4); CD8 after IVS; class II tetramer | **Post-vaccination** (priming+boost, ~wk16) | CD4 **58/97 (60%)**; CD8 **15/97 (16%)** | CD4 39/97, CD8 82/97 not targeted | **VACCINE-INDUCED** |
| **autogene cevumeran** (Rojas) | 37165196 / [10.1038/s41586-023-06063-y](https://doi.org/10.1038/s41586-023-06063-y) | Nature 2023 | **NCT04161755**; seq accession NOT in retrieved text ⚠ | not confirmed | **16** (biomarker-evaluable) | PDAC (pancreatic) | WES/RNA resected PDAC; mRNA-lipoplex ≤20 MHC-I/II neoantigens | ex vivo **IFN-γ ELISpot** (high-threshold >7 spots); CloneTrack | **Post-vaccination** (~1–3 wk post-prime; 5–6 wk post-mFOLFIRINOX) | de novo responses in **8/16**; **25 neoantigens** induced responses | 8/16 non-responders | **VACCINE-INDUCED** |
| **IVAC MUTANOME** (Sahin) | 28678784 / [10.1038/nature23003](https://doi.org/10.1038/nature23003) | Nature 2017 | not confirmed (not open-access) ⚠ | not confirmed | **13** | melanoma (III/IV) | WES/RNA; RNA poly-neo-epitope (~10/vaccine, design) | ELISPOT/ICS (per paper; not confirmable here) | Post-vaccination | **All 13** responded to multiple neo-epitopes; 2/5 metastatic objective responses; 1 CR +PD-1 | not extractable | **VACCINE-INDUCED** |
| **GBM vaccine** (Keskin) | 30568305 / [10.1038/s41586-018-0792-9](https://doi.org/10.1038/s41586-018-0792-9) | Nature 2019 | **NCT02287428**; own seq accession not captured ⚠ | controlled/unclear | **10 enrolled; 2 withdrawn; 8 vaccinated; 5 booster-evaluable** | glioblastoma (MGMT-unmeth) | WES (med 116 SNV) + RNA; NetMHCpan v2.4 IC50<500 nM; ≤20 long peptides | ex vivo **IFN-γ ELISPOT**; IVS; single-cell TCR | **Post-vaccination** prime-boost | De novo CD4+/CD8+ in dexamethasone-free pts (esp. Pts 7,8); dexamethasone pts (4,5,6) null | per-figure only | **VACCINE-INDUCED** |
| **NeoVax long-term** (Hu) | 33479501 / [10.1038/s41591-020-01206-4](https://doi.org/10.1038/s41591-020-01206-4) | Nat Med 2021 | **NCT01970358**; dbGaP **phs001451.v2.p1**; TCR in Suppl. | controlled-DUA | **8** (6 from Ott 2017) | melanoma | NeoVax long-peptide platform (≤20/pt) | IFN-γ ELISpot; class II tetramer; scRNA (med 310 cells/pt) | **Post-vaccination long-term** (med ~55 mo) | Long-term persistent memory + epitope spreading (follow-up; no new rate) | N/A | **VACCINE-INDUCED** |

⚠ = count/accession flagged as unverified (see "Flagged" below).

## Existing-recognition vs vaccine-induced

- **EXISTING T-CELL RECOGNITION** (pre-existing neoantigen-reactive T cells detected by multimer/tetramer, no vaccine): **TESLA**; **IMPROVE** and all three of its sub-cohorts — **Kristensen** (melanoma TIL-ACT), **Holm** (mUC, anti-PD-L1), **Moss** (pan-cancer basket, ICB).
- **VACCINE-INDUCED** (de novo/boosted responses measured after a personalized vaccine): **Ott/NeoVax** (melanoma), **Rojas/autogene cevumeran** (PDAC), **Sahin/IVAC MUTANOME** (melanoma), **Keskin** (glioblastoma), **Hu/NeoVax long-term** (melanoma).

Assay contrast: existing-recognition cohorts use **MHC multimer / tetramer** binding readouts (TESLA pMHC multimer+tetramer; IMPROVE DNA-barcoded multimers). Vaccine-induced cohorts use **functional IFN-γ ELISPOT/ELISpot** (± in-vitro stimulation), with tetramers used for phenotyping in NeoVax/Hu.

## Access & overlap

**Open access**
- TESLA benchmark — Synapse **syn21048999** (open download, purpose-built benchmark).
- IMPROVE — processed data + model code on **GitHub** (SRHgroup/IMPROVE_paper, IMPROVE_tool).

**Controlled access (dbGaP DUA)**
- TESLA raw molecular (WES/RNA) — dbGaP **phs000452.v3.p1**.
- NeoVax melanoma (Ott 2017 → Hu 2021) — dbGaP **phs001451.v2.p1**.

**Not deposited / unverified**
- Moss basket — bioRxiv preprint, no public accession (cc_no), NOT peer-reviewed.
- Rojas (autogene cevumeran) — sequencing accession not present in retrieved PMC text; Nature Data Availability section not reachable in this session (nature.com/Frontiers blocked).
- Sahin (IVAC MUTANOME) — not open-access via PMC; accession/assay/per-epitope counts unverified.
- Keskin GBM — own sequencing accession not captured (only GTEx/TCGA reference phs000424 cited).
- Kristensen & Holm — own raw-sequencing accessions not captured from retrieved sources.

**Overlap / re-use**
- **IMPROVE training = its 3 cohorts**: 70 patients = Kristensen 26 + Holm 24 + Moss 20 (all DTU/Hadrup barcoded-multimer screens).
- IMPROVE benchmarked against **NetMHCpan, NNAlign, IEDB immunogenicity tool, CEDAR**.
- **TESLA** is an independent open benchmark; its "foreignness" feature uses **IEDB** homology; now widely reused across predictor evaluations.
- **NeoVax melanoma** (Ott 2017) is re-interrogated in **Hu 2021** (same phs001451) and shares platform/methods with **Keskin GBM 2019** (overlapping Dana-Farber/Broad + DTU investigators).

## Flagged (could not fully verify)

1. **Rojas** sequencing-data accession — not in retrieved PMC full text; could not confirm via WebSearch (nature.com Data Availability not accessible). Trial = NCT04161755.
2. **Sahin** — full text not open-access; per-epitope immunogenic counts, exact assay, neo-epitopes/patient, and accession are abstract-level/unverified.
3. **Keskin** — own trial sequencing accession not captured; exact per-peptide immunogenic counts are in figures only, not aggregated in text.
4. **IMPROVE** per-cohort patient/peptide breakdowns are in Figure 1A (image) — only per-cohort immunogenic *fractions* (3.45% / 2.36% / 2.16%) are in text; patient counts (26/24/20) come from the three source papers.
5. **Kristensen / Holm** own raw-data accessions not captured from retrieved sources.
6. **frontiersin.org** had to be reached via PMC mirror because the host is not allowed in this session's network settings.
