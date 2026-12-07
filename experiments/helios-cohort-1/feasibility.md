# Independent validation cohort feasibility: is there a public cohort to validate the ten-to-three ranker?
_Research use only. Nothing here is a treatment recommendation. Status: a metadata-only feasibility screen of public perturbation-RNA datasets, a verdict, and — because no public cohort qualifies — a partner-ready data request. Only design/metadata, counts, sources, platforms, doses, times and presence of controls were read. No response values, fold-changes, viability/sensitivity numbers or published winner/hit lists were read or committed. sci-Plex 3 (Srivatsan 2020) and CTRPv2 were not searched, read, proposed or used._

## The question
Helios Lab ranks compounds by **how much each changes the expression of a specified gene** in a given sample (effect = Δ log2 normalized expression, treated vs matched vehicle; see `experiments/helios-shortlist-2/`). Its training/development data is **Tahoe-100M** — pooled, established cancer cell lines — so Tahoe cannot confirm the model independently (see `experiments/helios-personalization-1/`, which treats every Tahoe number as development evidence). This screen asks a prerequisite for a Claude Science validation: **does a public cohort exist that could test the ranker independently of Tahoe?**

## Qualifying bar (all four required, across a cohort of independent samples)
1. **Per-sample pretreatment / baseline transcriptome** of each sample (or an untreated time-0 aliquot).
2. **Multiple compounds individually tested on the SAME sample** — ideally ~10, at comparable dose and exposure time so rankings are comparable.
3. **Matched vehicle/control** per sample.
4. **Post-treatment RNA readout** comparable to ours (bulk or scRNA expression change).
Prioritize **patient-derived** (PDX / organoid / primary / blood); an established line that overlaps Tahoe's 50 lines breaks independence.

## Verdict: no public cohort qualifies

> **No public dataset meets all four requirements simultaneously across a cohort of independent, preferably patient-derived samples.** This is the expected outcome, not a failed search: the design the ranker needs — one sample, a shared multi-compound panel, matched vehicle, and post-treatment transcriptome, repeated over many independent donors — is not something public perturbation-RNA studies were built to provide.

The recurring failure modes, each disqualifying on its own:
- **One-drug-per-sample.** Most perturbation-RNA studies profile a single compound (often a dose series), so there is no within-sample ranking to score. (e.g. GENEVA/GSE311811's ARS-1620 series; GSE322852.)
- **Drug screen is viability-only; transcriptome is baseline-only.** A wide drug panel and an RNA profile both exist, but are not coupled per drug — the RNA is baseline characterization, not a per-drug post-treatment readout. (e.g. the OncoPro 33-drug PDTO panel, PMID 42934735.)
- **Cell-line based with training-set overlap.** MIX-Seq and LINCS L1000 have the right per-sample multi-compound + vehicle + expression-change structure, but use established CCLE-type lines that overlap Tahoe-100M's 50 lines, breaking independence. (L1000 also returns only 978 landmark genes, not a full transcriptome.)
- **Patient-derived but tiny / thin.** The one genuine patient-derived per-sample multi-compound design (GSE343714) is a single donor with three single agents (+2 combinations) at doses that differ by compound.

The per-dataset metadata is in `feasibility-table.tsv` (ranked, with the qualifying flag and the reason each fails); the full ranked shortlist with provenance is in `candidates.md`. Both are metadata-only.

### Closest real-world template (for emulation, not validation)
**GSE343714** — a patient-derived CRC organoid (FreezeO-21): several single agents + DMSO vehicle + two exposure times + post-treatment **bulk** RNA-seq on the SAME patient-derived sample. That arm layout is precisely the per-sample case-file structure the ranker needs. It is not a validation cohort because it is one donor with three single agents at non-shared doses — but it is exactly what the partner request below asks to scale: replicate across many donors, and widen to a shared ~10-compound panel at a fixed dose/time.

### What stays blinded regardless of source
If a candidate cohort is ever obtained, predictions are frozen (hashed) **before** any reveal. We never ingest, before the model's rankings are locked: measured expression-change / fold-change values, viability/sensitivity (AUC/IC50/GI50), or any published "top hit / winner" compound list. For MIX-Seq specifically, the figshare bundle co-packages drug-sensitivity values — load count matrices + design metadata only, and hold sensitivity back. Any obtained data lives under `.data-cache/` (git-ignored) and is never committed; only metadata aggregates and this write-up are.

## Partner-ready data request (the deliverable)
Because no public cohort qualifies, the deliverable is a request a partner lab (or biobank) can act on. It is reproduced in full in `partner-request.md`. In brief:

- **Samples:** N ≥ 20 patient-derived samples (PDX-derived cells, PDOs, or freshly isolated primary tumor cells), covering **both solid and blood cancers** (a solid-organoid arm **and** a primary AML/ALL/MM ex vivo arm; blood-cancer primaries are especially valuable and under-represented). Not established cell lines that overlap our 50 Tahoe lines; if any immortalized line is included, ship its identity (RRID or SNP fingerprint) so overlaps can be excluded.
- **Per sample:** a baseline/pretreatment transcriptome; a **shared ~10-compound panel** individually tested on every sample at **one fixed dose and one fixed exposure time** held constant across compounds (compounds as InChIKey or ChEMBL ID); a matched vehicle/control; a post-treatment RNA readout comparable to ours (full-transcriptome bulk RNA-seq or scRNA-seq preferred; L1000's 978 genes only as a fallback); ideally ≥2 replicates per sample × condition.
- **Ship metadata, not responses.** Sample source & cancer type, donor ID, cell-line identity if any, compound InChIKey/ChEMBL ID, dose (µM), exposure time (h), vehicle, platform/assay, depth — and keep all response summaries on the partner's side until our predictions are frozen.
- **Minimal viable version:** GSE343714 scaled from 1 donor / 3 drugs to ≥20 donors against a fixed ~10-compound shared panel at a single dose / 24 h + DMSO + bulk RNA-seq.

When such a cohort arrives, the scoring is already specified and frozen-prediction discipline is already built: the ten-to-three benchmark rule in `experiments/helios-personalization-1/plan.md` and the vaccine shadow-mode protocol in `experiments/vaccine-feasibility-1/` both show the pattern — register the rule and hash predictions before reveal.

## Route / tool provenance
- **Tahoe-100M (reference), MIX-Seq, OncoPro 33-drug PDTO, AML/organoid literature:** PubMed via MCP.
- **GSE343714, GSE311811/GSE283335, GSE239386, GSE287496, GSE303378, GSE315341, GSE322852, GSE305503 and broad GEO sweeps:** NCBI eutils (esearch/esummary, db=gds) + GEO acc.cgi machine-readable briefs, fetched over HTTPS.
- **MIX-Seq data location (figshare 10298696, no GEO):** web search.
- **bioRxiv MCP:** category browse only (no keyword search) → no usable leads. **ChEMBL MCP:** available, not needed (compound identities here are unambiguous INN drug names).

## Attribution (metadata records sourced from PubMed)
According to PubMed: Tahoe-100M — Zhang et al., Cell 2026, PMID 42753697, [DOI](https://doi.org/10.1016/j.cell.2026.08.035); MIX-Seq — McFarland et al., Nat Commun 2020, PMID 32855387, [DOI](https://doi.org/10.1038/s41467-020-17440-w); OncoPro/Wnt PDTO 33-drug — Seghers et al., Exp Hematol Oncol 2026, PMID 42934735, [DOI](https://doi.org/10.1186/s40164-026-00831-y). GSE/BioProject accessions are GEO metadata records (no response values read).
