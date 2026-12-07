# IMPROVE cohort audit — can it serve as an independent recognition benchmark?

**Research use only.** Blinding discipline: this audit read the paper, the
repository file layout and the committed table's **column schema and row/patient
structure** only. No per-candidate recognition label *value* was read or
collected — the `response` column's contents were left unseen so the cohort
stays usable as a blind test if it is ever run.

**Attribution:** facts from PubMed / PubMed Central. IMPROVE — Borch, Hadrup
et al., *Front Immunol* 2024, PMID 38633261, [DOI](https://doi.org/10.3389/fimmu.2024.1360281),
PMCID PMC11021644. Source cohorts: Kristensen [DOI](https://doi.org/10.1172/JCI150535),
Holm [DOI](https://doi.org/10.1038/s41467-022-29342-0), Moss (bioRxiv
[DOI](https://doi.org/10.1101/2024.03.17.585416)).

## What IMPROVE is

17,520 neoepitope candidates screened across **70 cancer patients** on
immunotherapy; **467 (2.7%)** T-cell recognized. Recognition assay: **DNA
barcode-labeled peptide–MHC multimers** — *"Neopeptides were folded with the
corresponding HLA and labeled with DNA barcodes… Each patient-specific multimer
library was screened using patient-derived samples, including PBMCs and TILs, and
the melanoma cohort was also screened using the infusion product."* Each pMHC
carries a unique barcode, so recognition is resolved **per individual candidate**
(not pooled). Responses are **pre-existing** (naturally occurring), measured
during TIL-ACT or checkpoint blockade — **not vaccine-induced**. IMPROVE itself
is a random forest over **27 features**, trained on these 70 patients by
**fivefold patient-grouped cross-validation**.

## Per-cohort table

| Cohort (ref) | Cancer / treatment | Patients | Assay / timing | Endpoint class | Per-candidate labels | Reuse terms |
|---|---|---|---|---|---|---|
| **Kristensen** (melanoma) | metastatic melanoma, TIL-ACT | **26** | barcoded pMHC multimers; PBMC + TIL + infusion product; pre-existing | EXISTING recognition | yes (barcoded, individual) | source raw-seq accession not captured (controlled/unclear) |
| **Holm** (mUC) | metastatic urothelial, anti-PD-L1 (NCT02108652) | **24** | barcoded pMHC multimers; PBMC; pre vs 3-wk post CPI | EXISTING recognition | yes | source raw-seq accession not captured |
| **Moss** (basket) | pan-cancer basket, CPI (**bioRxiv preprint**) | **20** | barcoded pMHC multimers; PBMC + TIL | EXISTING recognition | yes | preprint, not deposited |
| **IMPROVE total** | 3 cohorts combined | **70** | as above | EXISTING recognition | yes | GitHub "all data and scripts" (no explicit license captured) |

Per-cohort immunogenic fractions reported by IMPROVE: 3.45% melanoma, 2.36% mUC,
2.16% basket. Per-cohort patient counts appear only in the paper's Figure 1A; the
26/24/20 split is from the three source papers (independently reproduced in
`evidence-audit-reproduction.md`).

## Which Helios inputs were genuinely available at selection time?

Helios's registered evidence model uses eight inputs. Mapping each to IMPROVE
(what the *model* computed — **not** what the open repository actually ships):

| Helios input | IMPROVE counterpart | In IMPROVE's model? | In the OPEN committed table? |
|---|---|---|---|
| `net_affinity` (predicted MHC binding) | RankBA / RankEL (NetMHCpan 4.0) | **present** | **no** |
| `measured_affinity` (wet-lab binding) | — (IMPROVE uses predicted binding only) | **ABSENT** | no |
| `tumor_abundance` | Expression / NetMHCExp | present | no |
| `binding_stability` | Stability (NetMHCstabpan 1.0) | **present** | no |
| `frac_hydrophobic` | HydroCore / PropHydroAro / HydroAll | present | no |
| `agretopicity` | DAI (differential agretopicity index) | present | no |
| `foreignness` | Foreigness | present | no |
| `number_predicting` (agreement / uncertainty) | — (no consensus/prior-teams feature) | **ABSENT** | no |

**Measured binding affinity and a "number of methods predicting" agreement
feature do not exist in IMPROVE** — the first because IMPROVE never did wet-lab
binding, the second because IMPROVE has no prior-teams consensus feature (unlike
TESLA, which pooled 25–28 teams' rankings). Six of the eight Helios inputs have
an IMPROVE counterpart; two do not.

## The decisive repository fact

The only per-candidate recognition data **openly committed** to the IMPROVE
repository is `neoepitope_tabels/In_house_neoepitope_for_CV.tsv`, whose entire
header is:

```
Mut_peptide	HLA_allele	response
```

Three columns: peptide, HLA allele, and the recognition label. There is **no
patient identifier, no cohort column, and none of the 27 features**. The feature
values the model used, and the patient grouping (MM / mUC / RH ids), are **not in
the repository**; regenerating them requires running `IMPROVE_tool` on the raw
per-patient WES/RNA/HLA sequencing, which is not deposited (the source cohorts'
raw-sequencing accessions were flagged controlled/unclear in Part 1). The Data
Availability Statement says only: *"All data and scripts used for the present
manuscript can be found at: https://github.com/SRHgroup/IMPROVE_paper"* — with no
Zenodo, accession, per-patient feature table, or explicit license.

## Qualification gates and verdict

| Gate | Needed | IMPROVE |
|---|---|---|
| 1. Existing recognition (not vaccine) | yes | **PASS** |
| 2. Per-candidate individually-tested labels | yes | **PASS** (barcoded) |
| 3. Independent of the Helios model under test | yes | **PASS** — our binding_baseline / evidence_model / shortlist are fit on TESLA, so IMPROVE is not in their training (caveat: NetMHCpan binding is shared upstream of both) |
| 4. Per-patient grouping available to us | yes | **FAIL** — the open table has no patient id, so per-patient pools and a "3 tests per patient" budget cannot be formed |
| 5. Selection-time per-candidate features available to us | yes | **FAIL** — the open table has only peptide/HLA/response; the feature table and raw sequencing are not released |
| 6. The specific Helios inputs exist | ideally | **PARTIAL** — `measured_affinity` and `number_predicting` are absent from IMPROVE entirely |
| 7. Reuse terms clear | yes | **UNCONFIRMED** — blanket GitHub claim, no explicit license captured; source raw data controlled/unclear |

**Verdict: no cohort qualifies on the openly available data.** Patients usable
today for the per-patient budget-3 recognition benchmark: **0 of 70** — not
because the recognition data is the wrong kind (it is exactly the right kind:
existing, per-candidate, barcoded), but because the open release carries no
patient identifier and none of the selection-time features, and IMPROVE is in any
case its own model's cross-validation training data (gate 3 holds only for *our*
TESLA-fit methods, not for a comparison that would reuse IMPROVE's own RF).

With a small, non-identifying data addition (next section) up to **26** melanoma
patients (the cleanest match to TESLA's cancer type), or all **70**, could be
made usable as a blind, independent existing-recognition cohort.

## Tools used (Part B)

- `mcp__PubMed__get_article_metadata` — PMID 38633261 (resolve title, abstract, PMCID).
- `mcp__PubMed__get_full_text_article` — PMC11021644 (assay, timing, 27 features, Data Availability, cross-validation overlap); read via subagent to keep label values out of context.
- `web-fetch` subagents — `github.com/SRHgroup/IMPROVE_paper` and `/IMPROVE_tool` file layout and READMEs; raw header + structure of `In_house_neoepitope_for_CV.tsv` (schema and row/patient structure only; `response` values left unread).
