# Vaccine-induced response benchmark: can we predict a newly detected or increased T-cell response after personalized cancer vaccination?

_Research use only. Nothing here is a treatment recommendation. Status: a source-linked feasibility audit (Claude for Science), a pre-registered three-pick design, a CPU harness, a clearly-synthetic demonstration, and the exact fields a partner lab would need. No licensed data and no prompt are committed; paid compute is on hold._

Bibliographic facts were retrieved via PubMed; each study's DOI is linked. Confirm any per-candidate numeric value against the primary publication's supplementary files before use.

## The question — kept distinct from Helios's other studies
Given a vaccinated patient's **individually tested** candidate neoantigens and a budget of **3 tests**, does a ranker that uses the patient's **pretreatment evidence** (and, separately, that plus **published evidence**) put at least one **vaccine-induced** responder among its 3 picks for more patients than the standard MHC-binding ranking does — at the same budget?

The endpoint is a T-cell response that is **newly detected OR increased after vaccination** relative to a pre-vaccination baseline (paired). This is deliberately different from:
- **TESLA / `vaccine-feasibility-1`** — *pre-existing* recognition of a candidate, before any vaccine.
- **GSE243545 / `helios-response-1`** — a post-treatment tumor *gene-expression* change.

## The anchor: Ott et al. 2017, Nature (NeoVax)
[10.1038/nature22991](https://doi.org/10.1038/nature22991) · PMID 28678778 · PMC5577644 · trial NCT01970358. Melanoma; synthetic long peptides + poly-ICLC.

- **Patient flow:** 10 enrolled → 8 had vaccines made (13–20 immunizing peptides each) → **6 vaccinated and analysed** for immunogenicity.
- **Individually tested candidates (unit = immunizing peptide, IMP):** CD4 arm **297 assay peptides → 97 IMP**; CD8 arm **173 epitope peptides → 91 IMP**.
- **Vaccine-induced outcome:** CD4 responses to **58/97 (60%)** IMP (19 ex vivo + 39 after pre-stimulation); CD8 to **15/91 (16%)**; 10% of IMP elicited both.
- **Paired pre/post:** yes — pre-vaccination responses were undetectable and became detectable post-vaccination (matched pre- vs week-16 ELISPOT, Ext Data Fig 6a). Because pre-vax per-candidate responses are essentially all negative, the usable **pretreatment evidence is the tumor/sequence inputs** (predicted HLA binding, RNA expression, mutation class), not a pre-existing immune signal.
- **Pretreatment inputs:** NetMHCpan v2.4 class-I IC50 (the standard ranking), RNA-seq TPM of the mutated allele, mutation class — present, but only as **figure heatmap rings (Ext Data Fig 8b)** and publisher-licensed supplements, **not openly machine-readable**.

Two structural points the anchor itself reveals:
1. **The CD4 endpoint is nearly saturated** (60% of IMP respond). At a 3-pick budget almost any three picks include a responder, so a ranking cannot be meaningfully separated on the CD4 arm. The **CD8 arm (16%)** is the regime where ranking matters.
2. The per-candidate **outcome labels** are recoverable from the open record (the counts above), but the per-candidate **numeric inputs** are locked in licensed supplements/heatmaps.

## Source-linked feasibility table
Patients vaccinated & analysed, individually tested candidates, whether a **paired pre/post** per-candidate measurement exists, and whether the **pretreatment inputs** and a **per-candidate (inputs+outcome) table** are openly machine-readable. Pooled-only responses and untested candidates are **UNKNOWN**, never a confirmed negative.

| Cohort (DOI) | Patients vaccinated & analysed | Individually tested candidates | Paired pre/post per candidate | Pretreatment inputs machine-readable public | Public per-candidate table | Role / caveat |
|---|--:|--:|:--:|:--:|:--:|---|
| Ott 2017, Nature ([10.1038/nature22991](https://doi.org/10.1038/nature22991)) | 6 | 97 CD4 IMP / 91 CD8 IMP (58 / 15 responders) | yes | no | no | **ANCHOR** |
| Sahin 2017, Nature ([10.1038/nature23003](https://doi.org/10.1038/nature23003)) | 13¹ | ~10/pt (~130) | yes | no | no | strongest **independent** melanoma candidate, but inputs not openly machine-readable |
| Keskin 2019, Nature ([10.1038/s41586-018-0792-9](https://doi.org/10.1038/s41586-018-0792-9)) | 8 vaccinated / 5 booster-evaluable | median 12 (7–20)/pt | yes (de novo) | no (SI Excel) | no | same-group GBM sibling; **steroid confound → only pts 7 & 8 immunogenic** |
| Hilf 2019, Nature ([10.1038/s41586-018-0810-y](https://doi.org/10.1038/s41586-018-0810-y)) | 15 | APVAC2 neoepitopes ~2/pt | yes | no | no | independent GBM consortium; neoepitope arm tiny; mixes unmutated antigens |
| Carreno 2015, Science ([10.1126/science.aaa3828](https://doi.org/10.1126/science.aaa3828)) | 3 | 21 (9 immunogenic / 12 negative) | yes (mixed de novo + pre-existing) | partial (inputs in SI; outcome in Fig 1B) | partial | too small; class-I only; all prior ipilimumab |
| Ott 2020, Cell ([10.1016/j.cell.2020.08.053](https://doi.org/10.1016/j.cell.2020.08.053)) | 82 | up to 20/pt | yes (de novo, reported pooled "all patients") | no | no | largest, but **confounded by concurrent anti-PD-1** |
| Hu 2021, Nat Med ([10.1038/s41591-020-01206-4](https://doi.org/10.1038/s41591-020-01206-4)) | 8 | — | follow-up | no (SI Excel) | no | **FOLLOW-UP of the anchor** (see overlap) |

¹ N=13 for Sahin is widely cited but is **not verifiable from open-access text** (the open abstract states only "five patients with metastatic disease").

**Usable per-candidate rows (pretreatment inputs AND paired vaccine-induced outcome) that are openly machine-readable: zero across all seven publications.** Outcome labels are extractable (often figure-encoded); numeric pretreatment inputs sit in publisher-licensed supplements. Raw sequencing, where archived, is controlled access (Keskin dbGaP phs001519; Hu/NeoVax dbGaP phs001451.v2.p1; Carreno BioProject PRJNA278450 is the one *open* sequencing accession, but its per-candidate immunogenicity outcome is a figure).

## Overlapping patients across publications
- **Ott 2017 ⊂ Hu 2021** — SAME trial NCT01970358; Hu 2021's patients 1–6 **are** Ott 2017's six vaccinated patients (+2 vaccinated after Ott's cutoff). Hu 2021 is the ~4-year follow-up re-report of the anchor.
- **Hu 2021 ↔ Ott 2020 (data-level)** — Hu's epitope-spreading analysis reuses the 25-patient NEO-PV-01/nivolumab cohort (33 of 330 non-vaccine neoepitopes).
- **Ott 2017 / Hu 2021 / Keskin 2019** — same group (Wu/Ott, DFCI/Broad) and shared methodology; **Keskin is a different trial (GBM, NCT02287428) with no patient overlap**.
- **Ott 2020 vs Ott 2017/Hu 2021** — shared senior author only; different trial/company/patients.
- **Sahin 2017, Hilf 2019, Carreno 2015** — independent cohorts, no patient overlap.

Consequence for the held-out discipline: if NeoVax (Ott 2017) patients are the held-out set, **Hu 2021 and any other NeoVax follow-up must be excluded from training and from retrieval**. More generally, a held-out patient's own paper and every follow-up re-report of that patient are out of training and out of the retrieval library.

## Feasibility verdict
**On the openly published record, the learn-on-development / test-on-held-out comparison cannot be run.** All four gate conditions fail:
1. **Inputs not openly machine-readable** — per-candidate binding IC50 and expression TPM are in licensed supplements or figure heatmaps for every matching cohort (zero off-the-shelf tables).
2. **Outcome often not a clean column** — several cohorts encode the per-candidate response in figures (Carreno Fig 1B) or pooled statements ("all patients", Ott 2020).
3. **Too few whole patients, heterogeneous** — vaccine-only, de-novo-interpretable cohorts are small (Ott 6, Sahin 13, Carreno 3; Keskin effectively ~2 after the steroid confound; Hilf's neoepitope arm ~2/patient), and they differ in assay, peptide format, cancer, and adjuvant, so pooling to learn weights is not defensible. Ott 2020 (n=82) is confounded by concurrent anti-PD-1.
4. **Holding out whole patients** leaves too few per split for a powered paired comparison; a ≥10-point coverage@3 difference would need on the order of ~80–120 patients.

Per the registered decision rule, the honest deliverable is therefore: this **source-linked table**, the **pre-registered design** (`plan.json`), a **clearly-synthetic demonstration** of the harness, and the **exact missing fields** (`partner-request.md`). No real result is fabricated. An inconclusive feasibility is a completed experiment.

## What the harness does (and the synthetic demonstration)
`src/vaccine_induced.py` implements the registered design on CPU: three rankers — **A** standard binding, **B** a non-negative LOPO model on pretreatment evidence, **C** B + a published-evidence feature — each picking 3 per patient with a 500 nM binder floor and an explicit **abstention** ("no confident pick"), picks **locked (hashed) before the outcome is revealed**, scored by **coverage@3** with a **patient-clustered paired bootstrap**, plus gained/lost patients and a changed-pick classifier.

The demonstration runs on a fixture that reproduces **only** Ott's public marginals (6 patients; CD8 arm 91 candidates / 15 responders; CD4 arm 97 / 58). **Every per-patient split, feature value, and response label is invented**, so the demo proves the machinery and shows the table format — **it is not evidence and its direction must not be read.** It confirms: the CD4 arm is saturated (all methods 6/6 at ceiling 6/6, so ranking is undiscriminable), the CD8 arm discriminates, lock-verify passes, abstention/bootstrap/gained-lost/changed-pick all produce output. The helped/hurt classification of a changed pick is exercised deterministically in the unit tests (`tests/test_vaccine_induced.py`).

**One changed-pick case (synthetic CD8 arm):** for patient SYNTH-03, adding published evidence swapped one candidate out of the three picks for another (removed `…-14`, added `…-02`); neither was a vaccine-induced responder, so the change had **no net effect** on whether a responder was caught — the expected outcome when neoantigens are private and there is little matching precedent to retrieve. The real worked case can only come from a real cohort's per-candidate table.

## Bottom line
The vaccine-induced-response endpoint is **well-posed and worth benchmarking**, and the anchor (Ott 2017) plus the design and harness are ready. But **the public record cannot answer it today**: no cohort offers an off-the-shelf, machine-readable per-candidate table of pretreatment inputs paired with the vaccine-induced outcome, the candidate cohorts are small and heterogeneous, and the CD4 arm is saturated at a 3-pick budget. The gap is specific and listed in `partner-request.md`. Until a partner provides it, Helios shows the standard binding ranking and the pretreatment evidence as cited background — and makes **no claim of benefit**.
