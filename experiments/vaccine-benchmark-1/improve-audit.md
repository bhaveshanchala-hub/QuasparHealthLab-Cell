# IMPROVE cohort audit — can it serve as an independent recognition test?

**Research use only.** Blinding discipline: this audit read the paper, the
repository layout, and the committed feature table's **schema and the `Patient`
/ `cohort` / feature columns only**. The three recognition-outcome columns —
`identity`, `response`, `validation` (indices 20–22) — were **never read**: a
sealed reader (`sealed_inspect.py`, in the experiment's scripts) skips their
values so the cohort stays usable as a blind external test.

## Correction notice (supersedes the previous version of this file)

The previous version of this audit concluded **"0 of 70 patients usable; no
patient id and no features in the open release."** **That was wrong.** It relied
on the sparse three-column table `neoepitope_tabels/In_house_neoepitope_for_CV.tsv`
(peptide / HLA / response) in the *IMPROVE_tool* repo and did not open the
authors' `data.zip` in the *IMPROVE_paper* repo. The correct file is:

```
data/03_data_for_CV/IMPROVE/03_3_final_peptide_features_Partition_for_CV.txt
```

inside `data.zip` (openly downloadable from
`https://raw.githubusercontent.com/SRHgroup/IMPROVE_paper/main/data.zip`,
103,626,234 bytes; the extracted CV table is 15,857,933 bytes,
sha256 `382edf8a372b9907c917b83714927abf321a88e83f8ed89a86a5ade476d23fe6`).
It **does** carry patient ids, cohort, the full feature set, and the CV-fold
assignment. The corrected verdict is below.

## Reproduced counts (from `Patient` and `cohort` only; outcomes sealed)

| Quantity | Paper | This file | Match |
|---|---|---|---|
| Total candidates (rows) | 17,520 | **17,520** | ✓ |
| Patients | 70 | **70** (distinct `Patient`) | ✓ |
| melanoma cohort | 26 | **26** patients, 5,921 rows | ✓ |
| urothelial (`bladder`) cohort | 24 | **24** patients, 6,237 rows | ✓ |
| basket (`Basket`) cohort | 20 | **20** patients, 5,362 rows | ✓ |
| per-patient candidate range | 100–1,092 | **70–1,092** (median 200) | see note |

No patient appears in more than one cohort (clean patient-grouped structure).
The `Partition` column holds the authors' **five CV folds** (0–4: 3209 / 2785 /
4102 / 4489 / 2935 rows) — i.e. this table **is** IMPROVE's own cross-validation
training data. Note: one patient has 70 candidates, below the paper's stated
100-minimum — a small data-dictionary discrepancy to confirm with the authors.

## What IMPROVE is (unchanged facts)

17,520 neoepitope candidates across **70 immunotherapy patients**; **467 (2.7%)**
T-cell recognized. Assay: **DNA barcode-labeled peptide–MHC multimers**, resolved
**per individual candidate**. Responses are **pre-existing / naturally occurring**
(screened from PBMC ± TIL during TIL-ACT or CPI) — **not vaccine-induced**.
Three source cohorts: melanoma TIL-ACT (Kristensen, ref 5), metastatic urothelial
anti-PD-L1 (Holm, ref 7), pan-cancer basket CPI (RH, ref 20). IMPROVE itself is a
random forest over 27 features, trained on these 70 by fivefold patient-grouped CV.

## Schema (88 columns) and which Helios inputs are genuinely available

The table has 88 columns. The selection-time features Helios uses are **present
and near-complete** (missingness measured directly):

| Helios input | IMPROVE column(s) | Present in open file? | Missing |
|---|---|---|---|
| predicted MHC binding | `RankEL`, `RankBA` (NetMHCpan 4.0); `RankEL_4.1`, `RankBA_4.1` (4.1) | **yes** | 0 / 17,520 |
| binding stability | `Stability` (NetMHCstabpan) | **yes** | 0 |
| tumor abundance | `Expression` (+ `NetMHCExp`, `HLAexp`) | **yes** | 0 |
| hydrophobicity | `HydroCore`, `HydroAll`, `PropHydroAro` | **yes** | 0 |
| agretopicity | `DAI_4.1`, `DAI` | **yes** | 161 / 17,520 (`DAI_4.1`) |
| foreignness | `Foreigness` | **yes** | 0 |
| priority score | `PrioScore` | **yes** | 0 |
| clonality / VAF | `CelPrev`, `VarAlFreq` | **yes** | 0 |
| TME / cytolytic | `CYT`, `Tcells`, `TcellsCD8`, `MCPmean`, … | **yes** | 0 (`CYT`) |

**Units — decisive for the comparator (and for Part 2).** The binding columns are
**percentile %Rank** (`RankEL` eluted-ligand %Rank, `RankBA` binding-affinity
%Rank), **not affinity in nM**. There is **no nM / IC50 / measured-affinity
column anywhere in the 88** — IMPROVE used predicted binding only, and never
recorded wet-lab affinity. So a "binding baseline" on IMPROVE must rank by
**predicted %Rank**, and %Rank and nM must be treated as different quantities
(lower %Rank = stronger; a nM threshold like 500 nM does not translate to a %Rank
threshold without the per-allele distribution). Two inputs Helios can use
elsewhere are therefore still **absent** from IMPROVE: a **measured (nM) affinity**
and a **prior-teams agreement count** (IMPROVE has no consensus feature).

## Audit dimensions

- **Selection-time availability:** every feature above was computed by the
  authors from pre-treatment WES + RNAseq before T-cell screening, so all are
  genuinely available at the moment a lab would choose which peptides to test.
- **Units / missingness:** quantified above — binding is %Rank not nM; only
  `DAI_4.1` has material missingness (161 rows).
- **Assay timing:** pre-existing recognition, barcoded multimer screen of patient
  PBMC/TIL; not vaccine-induced. (Confirm per-cohort timing with authors.)
- **Cohort overlap:** the 70-patient set is distinct from TESLA's 6. **But**
  `data.zip` also ships `01_cedar_benchmark_neoepitopes.tsv` and
  `cedar_bench_results/` — IMPROVE's own external benchmark is **CEDAR**. If our
  development set (Part 3) draws on CEDAR or on Müller/NCI, we must confirm **no
  patient or candidate overlap** with these 70, or IMPROVE is no longer an
  independent test. This is the single most important overlap check for Parts 3–5.
- **Reuse terms:** **no LICENSE file in the IMPROVE_paper repo** (checked LICENSE,
  LICENSE.md/.txt, COPYING → all 404). The data is openly downloadable but ships
  **no explicit license** — reuse terms are **unconfirmed** and must be obtained.

## Qualification gates and corrected verdict

| Gate | Needed | IMPROVE (corrected) |
|---|---|---|
| 1. Existing recognition (not vaccine) | yes | **PASS** |
| 2. Per-candidate individually-tested labels | yes | **PASS** (barcoded) |
| 3. Per-patient grouping available to us | yes | **PASS** — `Patient` + `cohort`, 70 clean groups |
| 4. Selection-time per-candidate features available | yes | **PASS** — 27 features present, ≤1% missing |
| 5. Independent of the model under test | yes | **PASS for a model we train on TESLA/Müller/CEDAR**; **FAIL for IMPROVE's own RF** (this file is its CV training data) — so we never compare against IMPROVE's RF, only against our own TESLA-fit methods |
| 6. The specific Helios inputs exist | ideally | **PARTIAL** — measured (nM) affinity and a prior-teams count are absent; binding is %Rank only |
| 7. Reuse terms clear | yes | **FAIL (unconfirmed)** — no license in repo |

**Corrected verdict:** IMPROVE **qualifies as an independent existing-recognition
*external test* cohort** — **up to 70 patients, 17,520 individually-assayed
candidates**, with patient grouping and selection-time features all in the open
`data.zip`. It is **not** development data for us (it is IMPROVE's own CV set, and
its outcomes stay **sealed**). The only true blockers to a one-time external run
are **reuse terms (gate 7)** and the **overlap confirmation (gate 5/cohort)**;
units (gate 6) are handled in code by treating %Rank and nM as distinct and using
%Rank for the IMPROVE comparator.

**Patients usable as a sealed external test, pending the two confirmations: up to
70** (cleanest single cohort = melanoma TIL-ACT, 26, closest to TESLA's type).

## What still requires an author's clarification

1. **Reuse terms / license** for `data.zip` and the CV feature table — the repo
   ships none. (Smallest blocker; see `dr-qiang-request.md`.)
2. **No-overlap confirmation** between the 70 IMPROVE patients and any CEDAR /
   Müller-NCI / TESLA patient or candidate we might use in development.
3. **Column semantics** for `identity`, `response`, `validation` (kept sealed) and
   confirmation that `response` is the recognized/not-recognized call.
4. **Units** confirmation: `RankEL`/`RankBA` are %Rank (4.0) and `*_4.1` are %Rank
   (4.1); no nM affinity was recorded.
5. The one patient with **70 candidates** (< the paper's 100 minimum).

## Tools used

- `curl` (public raw.githubusercontent.com) — downloaded `data.zip`; checked for a
  LICENSE (none).
- `sealed_inspect.py` (Python, `-I`) — schema, row/patient/cohort counts, feature
  missingness, CV-fold distribution; **outcome columns never read**.
- `mcp__PubMed__get_full_text_article` (PMC11021644, cached earlier) — assay,
  timing, cohort identities, 27-feature definitions.
