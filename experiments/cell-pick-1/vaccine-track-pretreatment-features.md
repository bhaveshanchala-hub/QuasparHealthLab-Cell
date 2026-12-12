# Vaccine track: which pretreatment tumor features sit beside *individually measured* recognition outcomes?

**Research use only. Not a treatment recommendation.** This note is the bridge
the director asked for: cell-pick-1 measures **drug response in cancer cell
lines**, which is a different endpoint from the personalized-vaccine goal. A
representation that helps pick drugs for a cell line is not evidence it helps
pick neoantigens for a patient — that needs its own test, on data where a
**pretreatment tumor feature** is paired with an **individually measured T-cell
recognition outcome** for the **same coded patient**. Here is what such data
actually looks like today, from the audits already committed under
`experiments/vaccine-benchmark-1/` (`evidence-audit.md/.json`,
`evidence-audit-reproduction.md`, `dev-set-and-index.md`, `improve-audit.md`).

## The rule for inclusion
A row counts only if, for one coded patient, we have **(a)** a pretreatment
tumor feature measured *before* any vaccine, and **(b)** that **specific
candidate** individually tested for existing T-cell recognition (multimer /
tetramer / cytokine on single peptides), **not** a pooled vaccine-induced
response attributed to the pool. Pooled-only and post-vaccine-only cohorts fail
the rule and are listed for completeness, not for use.

## What is available now (individually-measured recognition + pretreatment features)

| Cohort | Indiv. recognition labels? | Pretreatment tumor features paired per candidate | On open data? | Usable here |
|---|---|---|---|---|
| **TESLA** (Wells 2020, PMID 33038342) | **Yes** — 608 candidate peptides individually assayed across 6 patients | per-candidate: predicted & **measured binding affinity (nM)**, **tumor RNA abundance (TPM)**, peptide stability, HLA allele; patient HLA type | Yes (licensed Table S4, local, git-ignored) | **Yes — the development cohort.** Only 6 patients; Helios already saw it ⇒ development, not confirmation |
| **IMPROVE** (Kristensen/Holm/Moss) | Yes — 70 patients, individually screened | per-candidate **%Rank** binding (unit differs from TESLA nM), tumor expression; full pretreatment panel is in the authors' partition file | **Sealed** (held for an honest external test) | **Held out.** 0 of 70 opened; see `improve-audit.md` |
| **CEDAR** (IEDB cancer epitope DB, PMID 36250634) | Yes — recognized/neg epitopes across many studies, **with negatives** | varies by source study; often **no paired pretreatment tumor feature** for the same patient | Yes, but host `cedar.iedb.org` is **not allowlisted** in this environment | Audited; a corpus for *retrieval*, weak on paired per-patient pretreatment features |
| **Müller / NCI-HiTIDE** (PMID 37816353) | Yes — 131 patients, 178 immunogenic neo-peptides; one external screen (Gartner 2021, PMID 34927080) | tumor expression / binding per candidate for a subset | host `www.cell.com` **not allowlisted**; abstract-level audit only | Audited; a scale-up corpus, not in hand |
| Ott, Rojas, Sahin, Keskin, Hu (vaccine trials) | **No** at the candidate level — responses are **vaccine-induced** and often **pooled** | n/a | mixed | **Excluded** — wrong endpoint (induced, not pre-existing; pooled, not individual) |

## The honest state of the vaccine track
- **The only in-hand, license-clean, leakage-safe cohort with individually
  measured recognition *and* paired pretreatment features is TESLA** — 6
  patients, development-only. That is enough to *build and falsify* a method
  (we did: `report-rag-1.md`), not to claim benefit.
- The pretreatment features that are actually paired per candidate in TESLA are
  **binding affinity (nM), tumor RNA abundance (TPM), peptide stability, and HLA
  type** — a small, concrete set. The encoder a vaccine model needs is therefore
  *not* the 19k-gene expression vector of cell-pick-1; it is this per-peptide
  feature set, and it must carry the **absent-vs-measured-zero** distinction the
  cell-pick-1 encoder already enforces (`qhl-cell-encoder/1`), because a missing
  stability or abundance value is not a zero.
- **CEDAR and Müller** add recurrent, cross-study recognition labels — the right
  corpus for the retrieval question — but they are network-blocked here and are
  thin on *paired per-patient pretreatment features*. They answer "has anyone's
  T cells recognized this peptide?", not "does this patient's pretreatment tumor
  state predict their own recognition?".
- **IMPROVE (70 patients) is the standing opportunity**: it has both, on a scale
  that could actually settle a benefit question. Its outcomes stay **sealed**
  until an independent, pre-registered run (the registered request is in
  `experiments/vaccine-benchmark-1/blinded-request.md` and `dr-qiang-request.md`).

## What stays frozen
IMPROVE outcomes remain **sealed**. Paid compute remains **on hold**. The
CEDAR/Müller scale-up is one network-allowlist change away and is specified in
`dev-set-and-index.md`; it is not run here. No treatment recommendation is made.
