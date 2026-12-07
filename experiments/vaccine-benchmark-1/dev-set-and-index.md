# Development set and evidence index (rag-1, Part 3)

**Research use only. Not a treatment recommendation.** This is the Part-3 audit that finalizes the
`plan-rag-1.md` sources. It records, for each candidate source: independent patients, studies, candidate
pools, individually-assayed positives/negatives, unknowns, endpoint type, overlap with the sealed IMPROVE 70,
reuse terms, and a per-row source-citation mechanism. It reads **availability and overlap only** — never a
sealed recognition outcome.

Three endpoints are tracked and **never pooled**: (R) existing T-cell **recognition** (pre-existing response,
by multimer/tetramer/ELISpot/co-culture), (V) **vaccine-induced** response, (K) **tumor killing /
cytotoxicity**. Only **recognition (R)** enters training, the evidence index, and scoring.

---

## A. What is physically in hand in this environment (and what is not)

| Source | Reachable here? | Role |
|---|---|---|
| **TESLA Table S4** (Wells 2020), licensed, `.data-cache/vaccine-feasibility-1/tesla-s4.xlsx` | **yes** | development cohort **and** runnable evidence index |
| **IMPROVE** CV table `03_3_final_peptide_features_Partition_for_CV.txt` | yes (cached, outcomes sealed) | **sealed external test** — never a dev or index source |
| **CEDAR** live DB / API (`cedar.iedb.org`, `cedar-api.iedb.org`) | **no** — not in the network allowlist (DNS blocked) | audited from the paper; export recipe specified below |
| **Müller / NCI-HiTIDE** harmonized release (`www.cell.com` supplement; `GfellerLab/NeoRanking`) | **no** — Cell host not in allowlist; GitHub repo 404 at the tried name | audited from the abstract + source papers; recipe specified below |

Network allowlist (this environment) includes `eutils.ncbi.nlm.nih.gov`, `www.ebi.ac.uk` (Europe PMC),
`pmc.ncbi.nlm.nih.gov`, `ftp.ncbi.nlm.nih.gov`, `zenodo.org`, `www.nature.com`, figshare and Hugging Face. It
does **not** include `cedar.iedb.org`, `cedar-api.iedb.org`, or `www.cell.com`. The audit below is therefore
complete as a **documentation + export-recipe** deliverable; the bulk CEDAR/Müller pulls are deferred to an
environment where those hosts are allowlisted (one line in the environment's network settings) or to the
separate-evaluator external-test phase. **No sealed IMPROVE outcome was read to produce any of this.**

---

## B. Development cohort (the comparison is scored here)

**TESLA — Wells et al., *Cell* 2020** (PMID **33038342**, DOI
[10.1016/j.cell.2020.09.015](https://doi.org/10.1016/j.cell.2020.09.015)).

- **6 patients**, individually-assayed neoantigen candidates, endpoint = **recognition (R)** (pre-existing
  autologous T-cell reactivity by multimer).
- Per-candidate pretreatment inputs present in Table S4: predicted binding **affinity in nM**, measured
  affinity, tumor abundance, binding stability, fraction hydrophobic, agretopicity, foreignness, peptide,
  HLA allele. Public marginals re-derived earlier: 6 patients, 608 candidates, 37 individually-confirmed
  positives (`evidence-audit-reproduction.md`).
- This is the **only** source in hand with per-candidate features **and** individual recognition labels **and**
  a reuse licence, so it is the development cohort. It is **development-only**; no claim of clinical benefit.
- **Whole-study hold-out is not exercisable inside a single-study dev set** — every dev patient is from TESLA.
  Whole-study hold-out becomes testable only once the dev set spans ≥2 studies (CEDAR/Müller scale-up, §E).
  Whole-**patient** hold-out is enforced throughout (below).

---

## C. CEDAR audit (Cancer Epitope Database and Analysis Resource)

Koşaloğlu-Yalçın Z, Blazeska N, Vita R, Carter H, Nielsen M, Schoenberger S, Sette A, Peters B.
"The Cancer Epitope Database and Analysis Resource (CEDAR)." *Nucleic Acids Research* 2023 Jan 6;51(D1):
D845–D852. **PMID 36250634**; **PMC9825495**; **DOI [10.1093/nar/gkac902](https://doi.org/10.1093/nar/gkac902)**.
LJI. (Facts below from the peer-reviewed paper, snapshot **31 Jul 2022**; live DB is larger now.)

- **Scope / independence:** manually-curated cancer epitope + receptor database on IEDB infrastructure. Three
  mutually-exclusive antigen classes: **Neoantigen / Viral / Germline-Self-Host**. It aggregates *published
  primary literature* found by automated PubMed queries + curator referral — so it is **not an independent
  cohort**; it is a union of primary studies, some of which are our benchmark cohorts. Overlap is handled by
  **source-PMID exclusion** (§D), not by trusting the database to be disjoint.
- **Resolution:** **per-assay** (peptide/epitope + MHC/HLA restriction + host + assay type + outcome). An
  epitope appears once per assay. **Negatives are recorded** ("both negative and positive outcomes" curated
  per publication) — a key property: it supplies individually-assayed **negatives**, not only positives.
- **Counts (31 Jul 2022):** 224,355 cancer epitopes from 875 references; ~317,000 assays total of which
  **34,889 are T-cell assays**; **>16,100 neoepitopes from 200 references**. The human-neoepitope T-cell
  positive:negative split is **NOT** broken out in the paper — obtainable only by a live filtered export
  (**UNCONFIRMED** until then).
- **Endpoint separation (R/V/K):** two independent field groups make this clean —
  (1) assay subtype (OBI): **cytotoxicity** (→ K), **cytokine release** / **proliferation** (→ activation/R);
  (2) induction: **"Naturally occurring disease" vs "Vaccination" vs "Animal model"** (→ R vs V). Isolate
  recognition with: host = human **AND** naturally-occurring **AND** (cytokine/proliferation/multimer), and
  keep cytotoxicity (K) and vaccination (V) in separate columns, never merged.
- **Per-row citation:** **yes** — curation is strictly per-publication; every assay row carries its source
  Reference (PMID). PMID-level provenance (hence PMID-level exclusion) is guaranteed.
- **Reuse / licence:** IEDB data is **CC BY 4.0** with a citation request. CEDAR shares the IEDB infrastructure
  and is "freely accessible," but the identical CC BY 4.0 text on the CEDAR download page is **UNCONFIRMED**
  from here (host blocked) — verify on the live download page before redistribution; cite DOI 10.1093/nar/gkac902.
- **Access / export (for when `cedar.iedb.org`/`cedar-api.iedb.org` are allowlisted):** per-query "Export
  Results" (per tab, optional IRIs); **bulk** homepage → "More CEDAR" → "Database Export": full DB in XML +
  MySQL, and **CSV metric exports** split by class — **`tcell_full_v3.zip`**, `bcell_full_v3.zip`,
  `mhc_ligand_full.zip`. A REST query API (`cedar-api.iedb.org`, e.g. `epitope_search`) now exists.

---

## D. Overlap with the sealed IMPROVE 70, and the exclusion rule

The sealed external test = IMPROVE's 70 patients across three source cohorts:
**Kristensen melanoma** (JCI 2022, PMID **34813506**), **Holm urothelial** (Nat Commun 2022, PMID **35410325**),
**RH basket** (bioRxiv 2024.03.17.585416, a preprint). CEDAR curates peer-reviewed literature, so:

| Cohort / source | In CEDAR? | In Müller? | Action |
|---|---|---|---|
| Kristensen melanoma (PMID 34813506) | plausible (UNCONFIRMED) | no (Müller 2023 predates coverage) | **drop CEDAR rows with this PMID** |
| Holm urothelial (PMID 35410325) | plausible (UNCONFIRMED) | no | **drop CEDAR rows with this PMID** |
| RH basket (preprint) | unlikely (preprints not curated) | no | drop if a published PMID later appears |
| **TESLA** (PMID 33038342) | **likely** | **possibly** (if a Müller external screen) | **drop CEDAR/Müller rows with this PMID**; TESLA is the dev cohort, so it is also excluded from the index per held-out patient/study |
| NCI Surgery Branch (e.g. Gartner 2021, PMID 34927080) | likely | **yes** (an in-house/external Müller source) | keep in index **only** if not a held-out study in the run |

**Enforced exclusion (in code, by PMID):** from both training and the evidence index drop every row whose
`source_pmid` ∈ {33038342, 34813506, 35410325, + any published RH PMID, + the held-out study of the current
run}. Because every CEDAR/Müller row carries a source PMID, this is a reliable deduplication key. A source
citation is **retained for every surviving observation** so the exclusion is auditable.

---

## E. Müller / NCI-HiTIDE audit

Müller M, Huber F, Arnaud M, … Bassani-Sternberg M, Gfeller D. "Machine learning methods and harmonized
datasets improve immunogenic neoantigen prediction." *Immunity* 2023 Nov 14;56(11):2650–2663. **PMID 37816353**;
**DOI [10.1016/j.immuni.2023.09.002](https://doi.org/10.1016/j.immuni.2023.09.002)**. **Not open access**
(no PMC); the abstract and source-paper trail below are from Europe PMC (reachable); the data-availability
statement and harmonized tables sit behind `www.cell.com` (blocked here).

- **Patients / pools (from abstract):** **131 patients** = **120 from two external large-scale neoantigen
  immunogenicity screens + 11 in-house**. **46,017 somatic SNVs → 1,781,445 neo-peptides**, of which
  **212 mutations / 178 neo-peptides were immunogenic** (the individually-assayed **positives**; the
  non-immunogenic remainder are the individually-assayed **negatives** — a large negative set). Endpoint =
  **recognition (R)** by **autologous T cells**.
- **The two external screens (for overlap):** one is an **NCI Surgery Branch** screen — Gartner et al.,
  *Nature Cancer* 2021, **PMID 34927080** (identified via the reachable literature trail). The identity of the
  second external screen is **UNCONFIRMED** from reachable sources (full text behind `www.cell.com`). It must
  be read off the paper's data-availability/methods once that host is reachable, and each contributing study's
  PMID added to the exclusion list.
- **Independence from the sealed IMPROVE 70:** Müller (2023) **predates** IMPROVE (2024) and the RH preprint,
  so it does **not** contain the IMPROVE-70 outcomes. It **may overlap TESLA** if TESLA is one of its external
  screens — **UNCONFIRMED** — so TESLA-sourced Müller rows are dropped by PMID as a precaution (§D).
- **Endpoint separation:** Müller scores recognition (R) only; it does not pool vaccine-induced or cytotoxicity
  endpoints. Keep it in the R column.
- **Per-row citation:** the harmonized release is built from named source screens; retain each observation's
  originating screen + PMID as its citation.
- **Reuse / licence + access:** to be read off the Cell data-availability statement and the Gfeller-lab
  deposit (GitHub/Zenodo) once reachable. `GfellerLab/NeoRanking` 404'd at the tried URL and no `NeoRanking`
  Zenodo record was found from here; the correct deposit location is **UNCONFIRMED** and must be taken from the
  paper's data-availability statement. **Do not redistribute** until the licence is confirmed.

---

## F. The evidence index actually used in the Part-4 run (and why)

Because CEDAR and Müller are network-blocked in this environment, and because re-using IMPROVE's bundled CEDAR
extract would couple the retrieval corpus to the sealed external test, the Part-4 development run uses the
**only license-clean, leakage-safe, fully-in-hand recognition corpus**: **TESLA's own cross-patient
observations under whole-patient hold-out.**

- **Index rows:** one per individually-assayed TESLA candidate: `{peptide, mhc_allele, recognized, source_pmid
  = 33038342, source_study = "TESLA", donor = <patient>}`. Every row carries a citation (Wells 2020 + donor).
- **Hold-out (enforced in code):** when scoring patient *P*, the index contains **no observation from *P***
  (whole-patient). When *fitting* the retrieval weights, each training patient *Q*'s retrieved features are
  computed against the index with **both *P* and *Q* removed** (nested LOPO) — so no candidate ever retrieves
  itself or its own patient.
- **Retrieval match keys:** (i) **exact peptide**, (ii) **peptide k-mer ≥ 7**, (iii) **same HLA allele**. The
  retrieved features are counts/rates of *prior recognized* matches among *other* patients.
- **Honest limitation (stated up front):** neoepitopes are overwhelmingly **private** point mutations, so
  cross-patient **exact-peptide** and **k-mer** matches are expected to be **near zero**; the only
  non-degenerate retrieved signal within a single 6-patient study is the coarse **same-allele prior-recognition
  rate**. This caps how much retrieval *can* add here and makes a **null or near-null** development result the
  expected outcome. A properly-powered test of retrieval needs a corpus with **recurrent/shared** recognized
  epitopes across many studies — i.e. CEDAR (negatives included) and Müller — which is exactly the scale-up
  this audit specifies and gates behind host allowlisting + the external-test freeze.

The engine also accepts an **external index TSV** with the same columns, so a CEDAR/Müller export drops in
without code changes once reachable. Per-row `source_pmid` drives the §D exclusion automatically.

---

## G. What is committed vs sealed

Committed: this audit, `plan-rag-1.md`, aggregate reveal numbers, frozen hashes (picks, model, evidence-index
digest, scoring code), and the write-ups. **Never committed:** TESLA Table S4, peptide sequences, HLA
genotypes, per-patient positive counts, the evidence index itself, any IMPROVE per-candidate value, and the
sealed IMPROVE outcomes (held by a separate evaluator). Prompts stay out of Git; paid compute on hold.
