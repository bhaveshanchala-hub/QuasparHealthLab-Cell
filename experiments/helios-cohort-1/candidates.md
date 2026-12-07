# Independent validation cohort — candidate shortlist (Helios Lab / QuasparHealthLab)

**Task:** find an INDEPENDENT cohort to validate a drug-response *ranking* model. Model input = a sample's
pretreatment RNA profile + a panel of compounds tested at matched dose/time; output = ranking of which
compounds most change the log2-normalized expression of a specified gene (treated vs matched vehicle).
Training/dev data = **Tahoe-100M** (pooled established cell lines) — not independent, excluded as a candidate.

**Blinding discipline:** everything below is from METADATA ONLY (design, counts, sources, platforms, doses,
times, presence of controls). No response values, fold-changes, or winner/hit lists were read or reported.

**SEALED — not searched, read, proposed, or used:** sci-Plex 3 (Srivatsan 2020) and CTRPv2.

**Qualifying bar (all required):** (a) per-sample pretreatment/baseline transcriptome; (b) MULTIPLE
individually-tested compounds on the SAME sample (ideally ~10, comparable dose & time); (c) matched
vehicle/control; (d) post-treatment RNA readout comparable to ours (bulk or scRNA expression change);
and a cohort of independent samples (prioritize patient-derived: PDX / organoid / primary / blood).

**Tooling note:** PubMed via MCP (mcp__PubMed__*); ChEMBL MCP available (not needed — compound identities
here are unambiguous INN drug names); bioRxiv MCP (category browse only, no keyword search — low yield);
GEO via NCBI eutils (esearch/esummary) + acc.cgi machine-readable briefs over WebFetch. **No "Science
reviewer" tool exists in this session** (not available). The GitHub MCP server failed to connect (not needed).

---

## Reference (NOT a candidate) — the model's own training set
**Tahoe-100M** — Zhang et al., Cell 2026 — PMID 42753697, [DOI](https://doi.org/10.1016/j.cell.2026.08.035).
50 established cancer cell lines × 1,100 drug-dose conditions, scRNA-seq (Parse / "Mosaic" cell-village
multiplexing). This is the dev data; any candidate overlapping its 50 lines is NOT independent.

---

## Ranked candidates

### 1. GSE343714 — BEST candidate (closest patient-derived structural match; still does NOT qualify)
- **Accession:** GEO **GSE343714**; BioProject PRJNA1512433. "Patient-derived Colorectal Cancer Organoids
  Enable Functional Prioritization of Molecular Tumor Board-Recommended Therapies." Boerries Lab, Freiburg.
  No PMID yet. *(Route: GEO eutils + acc.cgi, WebFetch.)*
- **Sample source:** patient-derived tumor organoid (PDTO) — **colorectal**, from a lung metastasis of
  metastatic CRC (KRAS G12V). Single organoid line "FreezeO-21".
- **# donors/samples:** **1 donor** (1 line); 24 RNA-seq libraries = 12 conditions × 2 replicates.
- **# distinct compounds on the same sample:** **3 single agents** (afatinib, lapatinib, trametinib)
  **+ 2 combinations** (afatinib+trametinib, lapatinib+trametinib). True per-sample multi-compound design
  (the one line receives every arm), but well below a ~10-compound panel.
- **Doses & times:** afatinib 1000 nM, lapatinib 5000 nM, trametinib 10 nM (fixed per drug — **doses differ
  by compound**, not a single shared dose). Two exposure times: **6 h and 72 h**.
- **Baseline profiles:** no separate untreated baseline; the DMSO arm is the pretreatment-equivalent/vehicle.
- **Matched controls:** **yes — DMSO vehicle** at both 6 h and 72 h (GSM..735/736, 747/748).
- **RNA platform/assay:** **bulk RNA-seq**, GPL34284; count matrix supplied (GSE343714_FreezeO21_count.csv.gz).
- **Tahoe overlap:** none (patient-derived organoid, not a cell line).
- **Why it does NOT qualify:** N=1 donor (cannot validate a cross-sample ranking model as a cohort); only
  3 distinct single agents (+combos) vs the ~10 needed; doses not shared across compounds. **But** the arm
  structure (multiple single agents on one sample + DMSO + two timepoints + post-treatment bulk RNA) is
  exactly the per-sample template we want — it is the real-world near-miss to emulate / scale with a partner.

### 2. MIX-Seq — McFarland et al., Nat Commun 2020 (cell-line multiplexed panel)
- **Accession:** figshare record 10298696 ("MIX-seq data"); paper PMID 32855387,
  [DOI](https://doi.org/10.1038/s41467-020-17440-w). *(Route: PubMed MCP + WebSearch.)*
- **Sample source:** **established cancer cell lines** pooled (~24 to 100+ lines/pool), multiple cancer types.
- **# samples:** 100+ lines (NOT donors).
- **# distinct compounds:** multiple chemical perturbations profiled across pools; dose & timepoint
  multiplexing via cell hashing — many drugs per line across experiments.
- **Doses & times:** multiple doses and post-treatment timepoints (multiplexed).
- **Baseline / controls:** DMSO/vehicle conditions included.
- **RNA platform/assay:** **scRNA-seq** (10x), SNP-based demultiplexing — readout comparable to ours.
- **Tahoe overlap:** **HIGH / near-certain** — both draw from CCLE-type established lines; cell-line identity
  overlap with Tahoe-100M's 50 lines is very likely. **Disqualifying for independence.**
- **Why it does NOT qualify:** not patient-derived; near-certain line overlap with the training set. (Also:
  the figshare bundle co-packages drug-sensitivity/response values — keep those blinded if ever touched.)

### 3. LINCS L1000 / Connectivity Map (methodological comparator only)
- **Accession:** GEO **GSE92742** (Phase I), **GSE70138** (Phase II). *(Route: prior catalog knowledge;
  verify before use — not independently re-fetched this session.)*
- **Sample source:** **established human cell lines** (dozens incl. the 9 "core" lines).
- **# distinct compounds per line:** thousands of compounds per core line, with DMSO controls — but
  **one-drug-per-well** (many drugs per line, not co-tested as a per-sample panel).
- **Doses & times:** core 10 µM / 24 h (subsets at other doses/times).
- **RNA readout:** **L1000 — 978 landmark genes** (rest imputed); NOT a full transcriptome.
- **Tahoe overlap:** likely (core lines are common CCLE lines).
- **Why it does NOT qualify:** established cell lines (overlap), reduced-representation readout (978 genes),
  one-drug-per-well. Useful only as a methods/benchmark comparator, not an independent validation cohort.

### 4. GSE315341 — AML Menin-inhibitor resistance (partial patient-derived; does NOT qualify)
- **Accession:** GEO **GSE315341**, GPL24676. *(Route: GEO eutils/acc.cgi.)*
- **Source:** AML **cell lines** (MV4-11, OCI-AML3 + resistant derivatives) **plus some patient-derived AML**.
- **Compounds:** SNDX-50469, revumenib (SNDX-5613), FHD-286, OTX015 + combinations; 16 h targeted mRNA-seq.
- **# donors:** unspecified; patient samples mixed with cell lines; per-donor drug mapping not stated.
- **Controls:** sensitive-vs-resistant comparison; vehicle not clearly declared.
- **Why it does NOT qualify:** resistance/combination study, not a clean per-donor panel; mixed cell lines
  (overlap risk); few distinct compounds; treatment-to-donor mapping not establishable from metadata.

### 5. GSE322852 — melanoma patient-derived model WCM214 (in vivo; does NOT qualify)
- **Accession:** GEO **GSE322852** (bulk RNA-seq). *(Route: GEO eutils.)*
- **Source:** WCM214 (patient-derived melanoma) tumors treated **in vivo**.
- **Compounds:** dabrafenib/trametinib, ADI-PEG20, and combination vs treatment-naive.
- **Why it does NOT qualify:** in vivo (no ex vivo matched-vehicle per-sample panel); 2–3 agents; one model.

---

## Checked and rejected (brief — avoid re-investigating)
- **GSE239386 (Trellis, CRC PDO+CAF):** the scRNA-seq portion is mono-/co-culture comparisons; drug responses
  are in the (non-RNA) mass-cytometry arm. No per-sample RNA drug panel. *(GEO.)*
- **GSE311811 / GSE283335 superseries (GENEVA, lung PDO + cell-line pools):** single compound (ARS-1620)
  dose series — not a multi-compound panel; **Goodarzi/UCSF lab = same group as Tahoe → "Mosaic/mosaic"
  pooling and cell-line overlap risk**. PMID 41735640. *(GEO.)*
- **PMID 42934735 (OncoPro vs Wnt PDTO, 33-drug panel):** 33-drug screen is **viability-based and done on
  only n=3 PDTOs**, SEPARATE from the bulk transcriptomics (baseline characterization). No per-drug
  post-treatment RNA readout. [DOI](https://doi.org/10.1186/s40164-026-00831-y). *(PubMed MCP.)*
- **GSE287496 (CDK12 neuroblastoma):** cell lines (N206, SH-SY5Y), 4 CDK12 agents; not patient-derived. *(GEO.)*
- **GSE303378 (CML):** predominantly a transgenic **mouse** BM model (imatinib / BI-3406 / combo); human arm
  is few-drug, 48 h ex vivo, protocol-text only. Not a panel. *(GEO.)*
- **GSE305503 (retinoblastoma organoid):** abstract cites a 37-compound screen but only 2 drugs (ABT-737,
  Luminespib) + vehicle are deposited, pooled. *(GEO.)*

## Bottom line
No public dataset meets all criteria. The only genuine **patient-derived** per-sample multi-compound +
matched-vehicle + post-treatment-RNA design found is **GSE343714**, and it is a single donor with 3 single
agents. A true ~10-compound per-sample panel with matched baseline across a cohort of patient-derived
samples does not appear to exist publicly → the deliverable is the partner-ready data request (see verdict.md).
