# Spatial evidence and the "digital twin": what would have to be true first

**No clinical or external validation of this platform has happened.** Nothing in Helios has been tested
in a clinic, replicated by another group, or evaluated against a patient outcome by anyone outside this
project. The spatial feature under discussion imports a NIfTI volume plus a reviewed binary
segmentation and shows where the supplied specimens sit, with the evidence already attached to them. It
forecasts nothing.

Two ranking evaluations have already been run and both were negative. On the Zhao cohort, binding-only
ranking recovered 20 of 80 held-out patients against 22 of 80 for a learned model (+2.5 points, paired
95% interval −2.5 to +7.5; the registered bar was +5 points *and* an interval excluding zero, and
neither was met). On the IMPROVE development set, binding order gave 24 of 48 patients a hit against 20
of 48 for a learned challenger (−8.3 points, interval −18.8 to 0.0), and the sealed 22 patients were
therefore never opened. Binding order is the default because nothing has displaced it.

The question here is narrower than "could a digital twin exist": what would be scientifically required
for a *validated, patient-specific response model* that uses verified spatial evidence to predict a
defined, individually measured immune endpoint better than a locked non-spatial comparator.

---

## 1. What the literature actually establishes

### Regional heterogeneity of mutation, expression and presentation

Multi-region sequencing has established heterogeneity robustly. TRACERx 421 analysed 1,644 tumour
regions from 421 prospectively enrolled patients with non-small-cell lung cancer, and found 22 of 40
common cancer genes under significant subclonal selection in lung adenocarcinoma; subclonal whole-genome
doubling was detected in 19% of tumours and copy-number heterogeneity was associated with extrathoracic
relapse within a year of surgery ([PMID 37046096](https://pubmed.ncbi.nlm.nih.gov/37046096/),
doi:10.1038/s41586-023-05783-5). It measured genomics and disease-free survival; it did **not** measure
per-region immune readouts, record coordinates registered to imaging, or involve vaccination. The same
consortium's multi-region PDX work found that model establishment imposed a genomic bottleneck, with
individual models often representing a single subclone (48 models, 22 patients,
[PMID 38821942](https://pubmed.ncbi.nlm.nih.gov/38821942/), doi:10.1038/s41467-024-47547-3) — which
rules out PDX panels as a cheap substitute for sampling the real tumour.

Presentation machinery is also heterogeneous. McGranahan et al. found allele-specific HLA loss of
heterozygosity in 40% of NSCLCs — focal, often subclonal, enriched in metastatic sites, occurring as
parallel events ([PMID 29107330](https://pubmed.ncbi.nlm.nih.gov/29107330/),
doi:10.1016/j.cell.2017.10.001), inferred computationally from sequencing with no peptide measured.
Rosenthal et al. analysed 258 regions from 88 early-stage untreated NSCLCs with RNA sequencing and
histopathology-assessed tumour-infiltrating lymphocyte estimates, and reported that immune infiltration
varied both between and within tumours, with distinct neoantigen-presentation dysfunction mechanisms
enriched in distinct immune microenvironments
([PMID 30894752](https://pubmed.ncbi.nlm.nih.gov/30894752/), doi:10.1038/s41586-019-1032-7) — a
histopathological estimate, not an antigen-specific assay.

The most direct evidence that expression does not stand in for presentation comes from
immunopeptidomics. Bathini et al. applied a low-input MHC-I workflow to primary renal cell carcinoma
fragments and reported extensive intratumoral heterogeneity in antigen presentation that was *poorly
correlated with source protein expression* ([PMID 41571884](https://pubmed.ncbi.nlm.nih.gov/41571884/),
doi:10.1038/s42003-026-09570-6; preprint doi:10.1101/2025.07.17.664894). It is a methods paper on a
small number of specimens, and it reports no T-cell outcome.

Functional immune escape differs between subclones of one tumour: Dijkstra et al. grew organoid lines
from 11 tumour regions of three TRACERx patients, isolated 81 clonal sublines, and found
cancer-intrinsic and subclonal immune escape in all three patients on co-culture with autologous
tumour-infiltrating lymphocytes or NK cells ([PMID 40614739](https://pubmed.ncbi.nlm.nih.gov/40614739/),
doi:10.1016/j.ccell.2025.06.012). Three patients; no prediction was attempted or tested.

### Spatial, registered sampling

Mathur et al. — the paper the platform already names — used 3D surgical neuronavigation to take 103
spatially mapped samples from 10 patients with newly diagnosed, treatment-naïve IDH-wildtype
glioblastoma, each sample's location recorded as coordinates registered to a pre-operative MR image, and
integrated with the scan to distinguish contrast-enhancing from non-enhancing regions
([PMID 38242087](https://pubmed.ncbi.nlm.nih.gov/38242087/), doi:10.1016/j.cell.2023.12.013). It found
no significant difference in tumour purity between contrast-enhancing and non-enhancing samples, and no
relationship between purity and relative distance from the MRI-defined centroid. On antigens, it
identified each patient's MHC variants and applied two binding predictors (HLAthena and MHCFlurry 2.0)
to fusion-derived peptides. Those neoantigens were **predicted, not measured**: the study contains no
immunopeptidomics, no T-cell assay and no vaccination, and its limitations section calls in vitro and in
vivo work "a necessary next step".

Hu et al. went further on registration: 313 multi-regional biopsies, 111 from non-enhancing tumour,
across 68 high-grade glioma patients, taken by stereotactic MRI-guided localisation (4–5 specimens per
tumour, targets generally at least 1 cm apart), with whole-exome and RNA sequencing spatially matched to
multiparametric MRI ([PMID 37770427](https://pubmed.ncbi.nlm.nih.gov/37770427/),
doi:10.1038/s41467-023-41559-1). Immune content there is signature-based, inferred from bulk RNA — no
antigen-specific measurement, no vaccine, no individually measured immune endpoint.

The second paper the platform names, Shafighi et al.'s Tumoroscope, bounds what spot-level spatial data
can resolve ([PMID 39472583](https://pubmed.ncbi.nlm.nih.gov/39472583/),
doi:10.1038/s41467-024-53374-3). It deconvolutes clone proportions within spatial-transcriptomics spots
from H&E, whole-exome sequencing and spatial transcriptomics, and states its resolution plainly: the
spot diameter, 100 µm for the reference prostate data and 55 µm for its new breast data, amounting to
"spatially resolved mini bulks of a typical range of 1-100 cells". The breast dataset is three sections
from a *single patient*, two samples each, 4,885–4,992 spots per sample, 608 high-confidence SNVs; the
prostate reference comes from one multifocal prostate cancer
([PMID 29925878](https://pubmed.ncbi.nlm.nih.gov/29925878/), doi:10.1038/s41467-018-04724-5). The
authors note that standard protocols read only the first 300 bp of gene sequences, that infiltrating
immune cells typically lack the mutations the model keys on, and that their central finding "should be
further validated in additional patient samples and using independent data".

### Spatial immune architecture at scale

Imaging mass cytometry has produced large spatial immune atlases: 35 markers across 720 images from 352
breast cancer patients ([PMID 31959985](https://pubmed.ncbi.nlm.nih.gov/31959985/),
doi:10.1038/s41586-019-1876-x); ten recurrent microenvironment structures across 693 breast tumours
([PMID 35437329](https://pubmed.ncbi.nlm.nih.gov/35437329/), doi:10.1038/s41588-022-01041-y); more than
1.6 million cells from 416 lung adenocarcinoma patients
([PMID 36725934](https://pubmed.ncbi.nlm.nih.gov/36725934/), doi:10.1038/s41586-022-05672-3). These
measured cell phenotypes, their organisation, and associations with survival. None measured per-antigen
T-cell recognition and none is registered to a radiological volume; a cohort-level survival association
is not patient-specific prediction of an immune endpoint.

### Computational claims of patient-specific simulation

| Approach | What was done | Patients | What was not shown |
|---|---|---|---|
| Mechanistic PDE prostate growth "first step towards the digital twin" ([PMID 39539952](https://pubmed.ncbi.nlm.nih.gov/39539952/), doi:10.3389/fphys.2024.1421591) | Finite-element tumour growth with oxygen transport initialised from diagnostic MRI; parameters fitted jointly on two patients | Framework validated against follow-up data from **4** patients | No immune endpoint; no pre-registration; no locked comparator; no held-out institution |
| Spatial QSP coupled to an agent-based model ([PMID 35867773](https://pubmed.ncbi.nlm.nih.gov/35867773/), doi:10.1371/journal.pcbi.1010254) | Simulated tumour growth and immunotherapy response; invasive-front immuno-architecture guided by digital pathology of triple-negative breast cancer | Simulation study; no patient cohort predicted | No prospective patient-level prediction; no individually measured endpoint |
| QSP model of neoadjuvant PD-1 inhibition ([PMID 31236847](https://pubmed.ncbi.nlm.nih.gov/31236847/), doi:10.1208/s12248-019-0350-x) | Calibrated to available data; simulated a set of **12** patients with known TMB and binding affinity from NCT02259621 | Nominated effector/regulatory T-cell numbers as candidate predictors | No out-of-sample validation against measured per-patient response |
| QSP virtual clinical trial, HER2-negative breast cancer ([PMID 32158754](https://pubmed.ncbi.nlm.nih.gov/32158754/), doi:10.3389/fbioe.2020.00141) | In silico trial of an epigenetic modulator with checkpoint inhibitors | Virtual cohort only | Candidate biomarkers "to be considered in clinical trials" — not validated ones |
| Review: "Towards verifiable cancer digital twins" ([PMID 39507514](https://pubmed.ncbi.nlm.nih.gov/39507514/), doi:10.3389/fphys.2024.1473125) | Proposes an agent-based framework linking cell-scale signalling to tissue-scale response | None (review) | States verification, validation and uncertainty quantification as outstanding requirements |

The mechanistic and QSP literature shows that patient-informed simulations can be *built* and can
reproduce calibration data. **No study reviewed here shows that a spatially informed model predicts an
individually measured immune endpoint better than a non-spatial comparator.** That comparison appears not
to have been reported at all.

### Where the individually measured endpoint does exist

Per-candidate immune readouts exist, but in small vaccine trials without registered spatial sampling.
Ott et al. vaccinated six melanoma patients against up to 20 predicted neoantigens each; vaccine-induced
CD4+ and CD8+ T cells targeted 58 (60%) and 15 (16%) respectively of the 97 unique neoantigens used
across patients ([PMID 28678778](https://pubmed.ncbi.nlm.nih.gov/28678778/), doi:10.1038/nature22991).
Sahin et al. reported that all treated melanoma patients developed responses against multiple vaccine
neo-epitopes, with neo-epitope-specific killing of autologous tumour cells in post-vaccination resected
metastases from two patients ([PMID 28678784](https://pubmed.ncbi.nlm.nih.gov/28678784/),
doi:10.1038/nature23003). In glioblastoma, Keskin et al. showed circulating polyfunctional
neoantigen-specific responses in patients not on dexamethasone, with TCR evidence of migration into the
tumour ([PMID 30568305](https://pubmed.ncbi.nlm.nih.gov/30568305/), doi:10.1038/s41586-018-0792-9; the
enrolled number is not stated in the abstract and is unverified here), and GAPVAC-101 treated 15
HLA-A\*02:01- or A\*24:02-positive patients using mutation, transcriptome *and immunopeptidome* analyses
of the individual tumour ([PMID 30568303](https://pubmed.ncbi.nlm.nih.gov/30568303/),
doi:10.1038/s41586-018-0810-y). In pancreatic cancer, autogene cevumeran induced de novo high-magnitude
neoantigen-specific T cells in 8 of 16 patients
([PMID 37165196](https://pubmed.ncbi.nlm.nih.gov/37165196/), doi:10.1038/s41586-023-06063-y). All are
small and single-arm, and none records where in the tumour each candidate's supporting specimen came
from.

---

## 2. Datasets that exist, and what they do not contain

| Repository / accession | Contents | Spatial coordinates? | Patients | Access |
|---|---|---|---|---|
| EGA **EGAS00001006785** (plus EGAD00001005221/2, EGAD00001009496/7) — Mathur et al. | Exome, RNA-seq, ATAC-seq, Hi-C from 103 neuronavigation-mapped GBM specimens | **Yes** — LPS coordinates registered to pre-operative MR | 10 (11 participants described) | Controlled; EGA data access committee |
| GEO **GSE226726** — same study | Processed single-cell ATAC-seq, 11 samples, titled "Multiregional sampling of primary glioblastoma specimens" | Derived from the above | 10 | Open |
| Synapse **syn52256644** — Hu et al. | Whole-exome and RNA sequencing for 313 stereotactically localised biopsies; imaging inputs at `github.com/HuLiLab/Multi-Regional-GBM-Imaging-and-Genetics` | **Yes** — spatially matched to multiparametric MRI | 68 | Stated as publicly accessible in the paper. **The Synapse terms page could not be reached from this session and the exact conditions are unverified.** |
| EGA **EGAS00001006494** — TRACERx 421 | Whole-exome sequencing, 1,644 regions | No published registered coordinates | 421 | Controlled by the TRACERx data access committee |
| EGA **EGAS00001003001** (prostate, Berglund et al.) and **EGAD00001011061** (breast, Tumoroscope) | Spatial transcriptomics plus WES; breast is 3 sections × 2 samples | Within-section spot coordinates only; no radiological registration | 1 prostate, 1 breast | Controlled |
| TCIA **UPenn-GBM**, doi:10.1038/s41597-022-01560-7 | Multiparametric clinical MRI, expert-revised tumour sub-region annotations, radiomic features, clinical/demographic/molecular information | Tumour segmentations, but no per-specimen sampling coordinates | 630 | Open, CC BY |
| TCIA **Ivy GAP** / Allen Institute, doi:10.1126/science.aaf2666 | MRI on TCIA; anatomic-structure RNA-seq (five structures; 148 RNA samples from 34 tumours per the TCIA description) held separately | Histological structure labels on slides, **not** 3D coordinates in the scan | ~41 imaging (counts differ between TCIA pages; treat as approximate) | Imaging CC BY 3.0; clinical/genomic database needs registration |
| TCIA **DRO-Toolkit**, doi:10.7937/T062-8262; method doi:10.18383/j.tom.2019.00030 | 32 synthetic 3D digital reference objects, CT and SEG, supplied as DICOM and NIfTI | Geometry is exact by construction | **0 — phantoms, not patients** | Open |
| **HLA Ligand Atlas**, doi:10.1136/jitc-2020-002071 | Paired HLA-I/HLA-II immunopeptidomes from 227 benign tissue samples; 90,428 HLA-I and 142,625 HLA-II ligands | No | 16 subjects at autopsy plus 5 thymus and 2 ovary samples from living donors | Open |
| **IMPROVE**, doi:10.3389/fimmu.2024.1360281 | Screened and unscreened neoepitope tables with individually measured recognition outcomes | **No spatial information at all** | See `docs/improve-dataset.md`; reuse terms unsettled | Repository carries no licence file |

**Where the three things do not co-exist.** Registered imaging plus multi-region molecular data exists
(Mathur; Hu). Individually measured per-candidate immune outcomes exist (Ott; Sahin; Keskin; GAPVAC-101;
Rojas; IMPROVE). **No public dataset found in this review contains all three — registered imaging, the
per-region molecular measurement, and an individually measured per-candidate immune readout — for the
same patients.** The DRO Toolkit is worth naming for what it *is* good for: a phantom collection with
exact known geometry, able to test whether the viewer's coordinate handling, voxel spacing and
segmentation overlay are correct. It says nothing whatever about biology.

Two verification caveats. The TCIA REST API, the EGA metadata API and the TCIA wiki were all unreachable
from this session's network, so the EGA accessions above are quoted from the papers' own data-availability
statements rather than confirmed against the repository, and the Synapse access conditions are unverified.
The bioRxiv tool available here supports date and category filtering but not keyword search, so preprint
discovery went through PubMed and one direct DOI lookup; a systematic preprint sweep has not been done.

---

## 3. The exact missing data and evidence

| Field / measurement needed | Why the question cannot be answered without it | Any existing public source? |
|---|---|---|
| Per-specimen 3D coordinates in the same frame as the imported volume, with the registration method and residual error recorded | Without it there is no verified link between a displayed position and the evidence attached to it, so "spatial" input is not defined | Mathur (10 patients, EGA); Hu (68 patients, Synapse). Both without immune outcomes |
| Per-candidate, per-patient measured T-cell recognition in a post-treatment sample, with assay, threshold and date | This is the endpoint. Without it there is nothing to predict | Vaccine trials above (6–16 patients each); IMPROVE (no spatial data) |
| The *same* patients carrying both of the above | A model cannot be fitted or tested across two disjoint cohorts | **None found** |
| Measured surface presentation (immunopeptidomics) per sampled region, not predicted | Presentation heterogeneity is poorly correlated with source protein expression (doi:10.1038/s42003-026-09570-6), so predicted presentation cannot substitute | Bathini et al. (RCC fragments, methods-scale); GAPVAC-101 used immunopeptidomics but per tumour, not per region |
| Region-level HLA allele-specific copy number alongside the coordinate | Allele-specific HLA loss is focal and subclonal (doi:10.1016/j.cell.2017.10.001), so a whole-tumour HLA call may not hold at the sampled point | Inferable from TRACERx and the multi-region exomes above; never paired with a measured immune endpoint |
| A pre-treatment-only input manifest with timestamps | Any post-treatment measurement used as input makes the comparison circular | Not published as such by any cohort |
| An explicit record of which parts of the segmented volume were never sampled | Unsampled volume is the dominant unknown; treating it as measured would be fabrication | No cohort publishes a sampling-coverage record |
| Patient and institution identifiers sufficient for overlap checking between cohorts | Cohorts overlap (TRACERx feeds several of the papers above); undetected overlap inflates any result | Partially, via consortium membership; not systematically |
| Repeat-assay agreement for the chosen immune readout | Without it the achievable ceiling is unknown and a small gain cannot be interpreted | Not published for per-candidate ELISPOT at cohort scale |

---

## 4. A proposed independent validation plan

This is a protocol sketch, not a commitment, and nothing in it has been run.

- **Endpoint.** Per patient, binary: does the model's top-3 candidate shortlist contain at least one
  candidate with measured T-cell recognition in at least one post-vaccination sample? The primary
  quantity is coverage@3, the endpoint both existing negative evaluations used, so the bar is comparable.
- **Indication.** One, prespecified. Newly diagnosed IDH-wildtype glioblastoma is the natural choice: it
  is the only setting where registered multi-region sampling (doi:10.1016/j.cell.2023.12.013;
  doi:10.1038/s41467-023-41559-1) and personalised vaccination with per-peptide readouts
  (doi:10.1038/s41586-018-0792-9; doi:10.1038/s41586-018-0810-y) both already exist, albeit not yet in
  the same patients.
- **Assay and timing.** One assay, fixed before enrolment: ex vivo IFN-γ ELISPOT on PBMC against each
  individual candidate peptide at a single prespecified post-vaccination timepoint, with the positivity
  threshold, replicate count and background rule written down in advance. All samples run in one
  laboratory, blinded to the model's ranking.
- **Inputs.** Pre-treatment only, with timestamps: imaging volume, reviewed segmentation, specimen
  coordinates with registration residuals, and the molecular measurements from those specimens. Any input
  dated after the first vaccine dose disqualifies the patient from the primary analysis.
- **Grouping.** Whole-patient; every candidate row for a patient sits entirely in development or entirely
  in evaluation, assigned deterministically from a seed committed before the split.
- **Held-out institutions.** At least two enrolling institutions contribute *only* to evaluation and
  nothing to development, reported separately as well as pooled.
- **Overlap checks.** Before unblinding, cross-check evaluation patients against every development cohort
  on institution, enrolment window and, where consortium rules allow, participant identifier. Any
  suspected overlap is disclosed and the patient excluded from the primary analysis.
- **Missing and unsampled regions.** Candidates whose specimen lacks a coordinate, or whose coordinate
  falls outside the reviewed segmentation, are declared ineligible before outcomes are opened — not
  imputed. Unsampled volume is recorded as a coverage fraction and reported, never filled in.
- **Locked comparator.** Ranking by strongest predicted MHC binding affinity, locked in code with a hash,
  identical tie-breaking in both arms, no access to any spatial field. One comparator, prespecified.
- **Minimum useful effect.** +10 percentage points of coverage@3 — double the +5-point bar of the two
  earlier registrations, because a registered-imaging, coordinate-verified pipeline costs an order of
  magnitude more per patient than reordering an existing list.
- **Uncertainty.** Paired patient-level bootstrap, 2,000 draws, the same draws in both arms, with
  discordant-pair counts reported alongside the interval.
- **Calibration.** Not applicable while the output is an ordering. Were it ever a probability, calibration
  would have to be measured and reported before display; the platform shows no probability anywhere today.
- **Who evaluates.** A group with no part in building the model holds the outcome file; the model and both
  arms' shortlists are frozen and hashed before outcomes are opened.
- **Decision rule, fixed before outcomes are opened.** The spatial model becomes the default only if the
  gain is at least +10 points **and** the paired 95% interval excludes zero **and** the
  held-out-institution subset points the same way. Otherwise binding order remains the default and the
  result is published as negative. A negative result completes the experiment.

**Sample-size sketch.** This is the only part of this document containing numbers that are not measured.
Every one of them is an assumption.

- *Assumption 1:* comparator coverage@3 ≈ 0.50, chosen because Helios's own IMPROVE development stage
  measured 24/48 = 0.500 for binding order. Not a literature value, and not a glioblastoma value.
- *Assumption 2:* minimum useful net gain δ = 0.10, per the decision rule above.
- *Assumption 3:* the discordant-pair rate — patients where exactly one arm gets a hit — is 0.20 to 0.40.
  Nothing measured supports any particular value; the range is a guess and the answer is very sensitive
  to it.
- *Assumption 4:* two-sided α = 0.05, power 0.80, McNemar's test on paired binary outcomes.

Under those assumptions the evaluable sample size is **155 patients at a 0.20 discordance rate, 234 at
0.30, 312 at 0.40**; at δ = 0.15, 68, 103 and 138. For comparison, the largest registered multi-region
glioma cohort found here has 68 patients and no immune endpoint, and the largest personalised vaccine
trial with per-peptide readouts cited here has 16. **The required cohort does not currently exist, and
the shortfall is roughly an order of magnitude.** That, not any modelling difficulty, is the binding
constraint.

---

## 5. What stays disabled, and why

Until the plan above has been run by someone else and has passed, the following stay off. Each would
require evidence that does not exist.

| Disabled | Why |
|---|---|
| Any prediction of tumour shrinkage, growth or volume change | Requires a validated growth model for the individual patient. The closest published work validated on 4 patients with parameters fitted on 2 (doi:10.3389/fphys.2024.1421591), with no immune endpoint |
| Any probability of response | No calibration has ever been measured for any learned component here, and the platform shows no probability anywhere |
| Any statement of patient benefit, survival or outcome | Nothing in Helios has been tested against a clinical outcome; association with survival in a cohort (doi:10.1038/s41586-019-1876-x; doi:10.1038/s41588-022-01041-y) is not a patient-specific claim |
| Any injection point, route, dose, schedule or formulation | No study reviewed here relates a spatial feature to an administration decision. Suggesting one from a 3D view would be an invention with a needle at the end of it |
| Any inference of unmeasured regions from measured ones | Presentation heterogeneity correlates poorly with expression even within one tumour (doi:10.1038/s42003-026-09570-6), HLA loss is focal and subclonal (doi:10.1016/j.cell.2017.10.001), and spot-level data are themselves mini-bulks of 1–100 cells (doi:10.1038/s41467-024-53374-3). Filling an unsampled region is fabrication, and would be indistinguishable on screen from a measurement |
| Any suggestion that showing positions improves target selection | No study shows this. The two ranking evaluations that have been run here were negative, and nothing spatial has been evaluated at all |

What the spatial view is for, and all it is for: showing a researcher where the specimens they already
have came from, so the evidence attached to those specimens can be read in the place it was taken from.
It locates existing measurements. It does not extend them.

---

## References

According to PubMed, from which this metadata was retrieved, and from publisher full text where quoted.
Accessions are as stated in each paper's own data-availability statement.

1. Mathur R, et al. *Cell* 2024;187:446–463.e16. [doi:10.1016/j.cell.2023.12.013](https://doi.org/10.1016/j.cell.2023.12.013) · PMID 38242087
2. Shafighi S, et al. *Nat Commun* 2024;15:9343. [doi:10.1038/s41467-024-53374-3](https://doi.org/10.1038/s41467-024-53374-3) · PMID 39472583
3. McGranahan N, et al. *Cell* 2017;171:1259–1271.e11. [doi:10.1016/j.cell.2017.10.001](https://doi.org/10.1016/j.cell.2017.10.001) · PMID 29107330
4. Rosenthal R, et al. *Nature* 2019;567:479–485. [doi:10.1038/s41586-019-1032-7](https://doi.org/10.1038/s41586-019-1032-7) · PMID 30894752
5. Frankell AM, et al. *Nature* 2023;616:525–533. [doi:10.1038/s41586-023-05783-5](https://doi.org/10.1038/s41586-023-05783-5) · PMID 37046096
6. Dijkstra KK, et al. *Cancer Cell* 2025;43:1833–1849.e10. [doi:10.1016/j.ccell.2025.06.012](https://doi.org/10.1016/j.ccell.2025.06.012) · PMID 40614739
7. Hynds RE, et al. *Nat Commun* 2024;15:4653. [doi:10.1038/s41467-024-47547-3](https://doi.org/10.1038/s41467-024-47547-3) · PMID 38821942
8. Hu LS, et al. *Nat Commun* 2023;14:6066. [doi:10.1038/s41467-023-41559-1](https://doi.org/10.1038/s41467-023-41559-1) · PMID 37770427
9. Bathini M, et al. *Commun Biol* 2026;9. [doi:10.1038/s42003-026-09570-6](https://doi.org/10.1038/s42003-026-09570-6) · PMID 41571884; preprint [doi:10.1101/2025.07.17.664894](https://doi.org/10.1101/2025.07.17.664894)
10. Jackson HW, et al. *Nature* 2020;578:615–620. [doi:10.1038/s41586-019-1876-x](https://doi.org/10.1038/s41586-019-1876-x) · PMID 31959985
11. Danenberg E, et al. *Nat Genet* 2022;54:660–669. [doi:10.1038/s41588-022-01041-y](https://doi.org/10.1038/s41588-022-01041-y) · PMID 35437329
12. Sorin M, et al. *Nature* 2023;614:548–554. [doi:10.1038/s41586-022-05672-3](https://doi.org/10.1038/s41586-022-05672-3) · PMID 36725934
13. Berglund E, et al. *Nat Commun* 2018;9:2419. [doi:10.1038/s41467-018-04724-5](https://doi.org/10.1038/s41467-018-04724-5) · PMID 29925878
14. Ott PA, et al. *Nature* 2017;547:217–221. [doi:10.1038/nature22991](https://doi.org/10.1038/nature22991) · PMID 28678778
15. Sahin U, et al. *Nature* 2017;547:222–226. [doi:10.1038/nature23003](https://doi.org/10.1038/nature23003) · PMID 28678784
16. Keskin DB, et al. *Nature* 2019;565:234–239. [doi:10.1038/s41586-018-0792-9](https://doi.org/10.1038/s41586-018-0792-9) · PMID 30568305
17. Hilf N, et al. *Nature* 2019;565:240–245. [doi:10.1038/s41586-018-0810-y](https://doi.org/10.1038/s41586-018-0810-y) · PMID 30568303
18. Rojas LA, et al. *Nature* 2023;618:144–150. [doi:10.1038/s41586-023-06063-y](https://doi.org/10.1038/s41586-023-06063-y) · PMID 37165196
19. Marcu A, et al. *J Immunother Cancer* 2021;9:e002071. [doi:10.1136/jitc-2020-002071](https://doi.org/10.1136/jitc-2020-002071) · PMID 33858848
20. Patient-specific prostate tumour growth simulation. *Front Physiol* 2024;15:1421591. [doi:10.3389/fphys.2024.1421591](https://doi.org/10.3389/fphys.2024.1421591) · PMID 39539952
21. Towards verifiable cancer digital twins. *Front Physiol* 2024;15:1473125. [doi:10.3389/fphys.2024.1473125](https://doi.org/10.3389/fphys.2024.1473125) · PMID 39507514
22. Coupled spatial QSP / agent-based model. *PLoS Comput Biol* 2022;18:e1010254. [doi:10.1371/journal.pcbi.1010254](https://doi.org/10.1371/journal.pcbi.1010254) · PMID 35867773
23. Computational model of neoadjuvant PD-1 inhibition in NSCLC. *AAPS J* 2019;21:79. [doi:10.1208/s12248-019-0350-x](https://doi.org/10.1208/s12248-019-0350-x) · PMID 31236847
24. Virtual clinical trial in HER2-negative breast cancer. *Front Bioeng Biotechnol* 2020;8:141. [doi:10.3389/fbioe.2020.00141](https://doi.org/10.3389/fbioe.2020.00141) · PMID 32158754
25. Bakas S, et al. UPenn-GBM cohort. *Sci Data* 2022;9:453. [doi:10.1038/s41597-022-01560-7](https://doi.org/10.1038/s41597-022-01560-7) · PMID 35906241
26. Puchalski RB, et al. An anatomic transcriptional atlas of human glioblastoma. *Science* 2018;360:660–663. [doi:10.1126/science.aaf2666](https://doi.org/10.1126/science.aaf2666) · PMID 29748285
27. Jaggi A, et al. Stanford DRO Toolkit. *Tomography* 2020;6:111–117. [doi:10.18383/j.tom.2019.00030](https://doi.org/10.18383/j.tom.2019.00030) · PMID 32548287; collection [doi:10.7937/T062-8262](https://doi.org/10.7937/T062-8262)
28. Borch A, et al. IMPROVE. *Front Immunol* 2024. [doi:10.3389/fimmu.2024.1360281](https://doi.org/10.3389/fimmu.2024.1360281) — see `docs/improve-dataset.md` for the unsettled reuse terms
