# Partner-ready data request — independent validation cohort for the Helios ten-to-three ranker
_Research use only. Nothing here is a treatment recommendation. This is a request specification, to hand to a partner lab or biobank. No private data, response values or winner lists are involved in sending it._

## What the model does, in one line
It **ranks compounds by how much each changes the expression of a specified gene** in a given sample: effect = Δ log2 normalized expression, treated vs matched vehicle, at a fixed dose and exposure time. The use case is "I have this sample and ten candidate compounds, and I can test three — which three?"

## Why we need external data
The model is trained and developed on **Tahoe-100M**, pooled established cancer cell lines. Any validation on cell lines that overlap those 50 lines is not independent. We need an **ex vivo perturbation cohort**, preferably patient-derived, built as below.

## The ask

**Samples (prioritized):**
- **N ≥ 20 patient-derived samples** — PDX-derived cells, patient-derived organoids (PDOs), or freshly isolated primary tumor cells. More is better; N ≥ 20 is the minimum for a meaningful ranking evaluation.
- Cover **both solid and hematologic/blood cancers** — e.g. a CRC/PDAC/lung organoid arm **and** a primary AML/ALL/MM ex vivo arm. Blood-cancer primary samples are especially valuable and under-represented publicly.
- **Must not be established cell lines** that overlap our 50 Tahoe-100M lines. If any immortalized line is included, provide its identity (name/RRID or SNP fingerprint) so we can exclude overlaps.

**Per sample, required design:**
1. **Baseline / pretreatment transcriptome** of each sample (or an untreated time-0 aliquot).
2. A **shared compound panel of ~10 compounds**, each **individually tested on every sample** (the same panel across all donors), at a **single fixed dose and a single fixed exposure time** common to all compounds (e.g. 1 µM, 24 h — pick one dose and one time and hold them constant; a shared panel at matched dose/time is what makes rankings comparable). Provide the compound list as **InChIKey or ChEMBL ID** (we reconcile identities in ChEMBL).
3. A **matched vehicle/control** condition per sample (e.g. DMSO at the same volume and time) — ≥1 replicate.
4. A **post-treatment RNA readout** per sample × compound, comparable to ours: **bulk RNA-seq** (full transcriptome) **or** scRNA-seq. Reduced-representation panels (e.g. L1000's 978 genes) are acceptable only as a fallback — full transcriptome strongly preferred.
5. Ideally **≥2 replicates** per sample × condition (so winners can be checked against well-to-well noise).

**Metadata to ship with it (no response values):** sample source & cancer type; donor ID; cell-line identity if any; compound InChIKey/ChEMBL ID; dose (µM); exposure time (h); vehicle; platform/assay; read depth or cells/sample; processing/normalization pipeline.

**Minimal viable version** if the full ask is infeasible: a single well-characterized PDO/PDX biobank line profiled against a ~10-compound shared panel at a fixed dose / 24 h + DMSO + bulk RNA-seq, replicated across ≥20 lines — i.e. the GSE343714 arm layout scaled from 1 donor and 3 drugs to ≥20 donors and a fixed ~10-compound panel.

## Blinding (how we keep the validation honest)
**Send us only design/metadata + expression matrices; keep all response summaries on your side until our predictions are frozen.** We freeze (hash) the model's rankings for every sample before any reveal. Until that lock, we do not ingest measured expression-change/fold-change values, viability/sensitivity (AUC/IC50/GI50), or any "top hit/winner" compound list. After the lock, we score strict top-three recovery, a tie-aware variant, effect-lost, and abstentions, clustered by sample with bootstrap confidence intervals — the same rule registered in `experiments/helios-personalization-1/plan.md`.

## The near-miss template to emulate
**GSE343714** (patient-derived CRC organoid, FreezeO-21) already has the right per-sample shape: several single agents + DMSO vehicle + two exposure times + post-treatment bulk RNA-seq on one patient-derived sample. It needs only to be replicated across many donors and widened to a shared ~10-compound panel at one fixed dose/time. That is this request, concretely.
