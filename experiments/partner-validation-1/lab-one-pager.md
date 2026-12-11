# Can a tumour's RNA help choose which compounds to test first?

*A one-page invitation to an oncology research laboratory. Research use only: this is not a treatment
recommendation and involves no patient care.*

## The problem

When a laboratory has a limited number of tumour models, it can test only a few compounds properly on each.
Helios is a research tool that proposes which 3 of a laboratory's planned 10 compounds to test first, using
each model's untreated RNA profile. We do not yet know whether this helps. On public cell-line data, Helios's
RNA-guided choice was only slightly better than choosing by compound and dose alone, at about 0.625 µM:
0.007 log2 fold change, about 4% of the room for improvement. That result was found during development and
has never been tested on models Helios has not seen. Helios's previous independent tests did **not** show an
improvement. We say so up front.

## What we ask

- **Tumour models from 20–40 donors** who are not in public cell-line collections. Organoids,
  patient-derived cultures or new cell lines all qualify. Each donor counts once.
- **Untreated bulk RNA-seq** for each model, of the kind many laboratories already collect.
- **A panel of 10 compounds** at about 0.625 µM, in at least duplicate wells, read with a standard viability
  assay over about 5 days. The compounds must be ones Helios's model knows; the checker lists them. Ideally
  this is a screen you already plan to run.
- **Coded data only.** No names, dates, cell-line names, patient records or clinical outcomes. We refuse them.

## What happens

1. **Feasibility, 10 minutes, on your own computer.** A small script reads your coded metadata only and tells
   you how many donor groups could take part. Nothing leaves your laboratory.
2. **Lock.** You send the RNA profiles. Helios fixes its picks for every model in one run and gives you a
   fingerprint of them. You timestamp the fingerprint with a third party before any result exists.
3. **Experiment.** You run the panel as planned. The people reading the plates do not see the picks.
4. **One-time scoring.** You release the results. A pre-written analysis compares Helios's picks with
   picking by compound and dose. It also runs two controls that use the wrong RNA profile on purpose.

## What you get

- A pre-specified, honest answer to one question:
  - **better**: RNA-guided picks responded more strongly, and not by chance;
  - **no meaningful benefit**;
  - **worse**; or
  - **inconclusive**, with the smallest benefit your study could have detected.
- Co-authorship of the report, whatever the result. A clear negative result is as publishable, and as useful,
  as a positive one.
- Your data stays yours. Only coded files are exchanged, and only at the steps above.

## What it will not tell you

This study cannot show patient benefit. It concerns tumour-cell response in the laboratory. Immune
recognition (for example T-cell assays) can be added as a separate, optional sub-study, but it is never mixed
into this result. Clinical outcomes are out of scope.

## Why it matters

If RNA-guided picking gives a benefit of at least 0.05 log2 fold change, worth acting on, laboratories could
use scarce models more efficiently, and further model development is justified. If not, the project changes
direction. Either way, the answer comes from your models, not from the data Helios was built on.

*Contact: the Helios study coordinator. The full plan, data dictionary and scripts are in
`experiments/partner-validation-1/`.*
