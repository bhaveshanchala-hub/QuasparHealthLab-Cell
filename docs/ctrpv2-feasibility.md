# CTRPv2 feasibility check (metadata only)

**Question.** Could CTRPv2 serve as the independent test of the scaled E2
candidate: *E2 scaled by λ = 0.434 predicts differences between cells with
lower error than predicting no difference (scaled E2 against E0)*?

**Status.** Not established. The two metadata tables the check needs could not
be obtained on 2026-12-03, so compounds, doses and donor independence are
unverified. No CTRPv2 file was read and no outcome was opened. The checker is
written and tested on synthetic tables and runs on the real ones with one
command. Until then the route to an independent test is the partner experiment
described in [partner-scaled-e2-test.md](partner-scaled-e2-test.md).

The report is
[feasibility.json](../experiments/ctrpv2-feasibility-1/feasibility.json).

## What was done

| Step | Outcome |
| --- | --- |
| Reserve the study before any access | `CTRP@v2.0_2015_ctd2_expanded` is in the study registry with role `reserved_confirmation`, recorded before any CTRPv2 file was read; none has been. Its manifest lists no files and `outcomes_read: false`. |
| Guard against reading outcomes | The checker refuses the outcome files by name (`v20.data.*`) and refuses any table that holds an outcome column (viability, AUC, EC50 and the like). It accepts only the per-compound and per-cell-line tables. |
| Fetch the two metadata tables | Failed; see below. |
| Protocol, from the publications | CellTiter-Glo, 72 h, 1,536-well plates, 16 concentrations in a twofold series from each compound's top concentration, in duplicate (Seashore-Ludlow 2015, PMID 26482930; Rees 2016, PMID 26656090). |
| Likely precision | Computed from development data; see the table below. |

## Why the tables could not be read

- **The public address no longer serves the files.** Every path under
  `ctd2-data.nci.nih.gov/Public/Broad/CTRPv2.0_2015_ctd2_ExpandedDataset/`,
  the dataset archive included, answers `301 Moved Permanently` to the front
  page of `studycatalog.cancer.gov`.
- **That host and the other mirrors are outside this environment's network
  policy:** `studycatalog.cancer.gov`, `depmap.org`, `zenodo.org` and
  `portals.broadinstitute.org`.
- **Other routes gave nothing usable.** The Europe PMC supplement of Rees 2016
  returned a server error and then an archive holding one empty image; the
  supplement of Seashore-Ludlow 2015 has no archive. Figshare holds only
  derived objects that carry outcomes, and those were not opened.

No change to the network policy was requested: the files' new location is not
known, so there was no specific host to ask for.

## What the check will verify

Run it once the two tables are on the local machine:

```bash
python src/ctrp_feasibility.py inspect --compounds v20.meta.per_compound.txt --cell-lines v20.meta.per_cell_line.txt
```

| Item | Rule |
| --- | --- |
| Compounds | Matched by parent InChIKey computed from the listed structure against compounds with an E2 model. Names are not used. A structure that matches several catalog entries is not used. |
| Doses | The 16 nominal concentrations (top ÷ 2^k) are compared with the PRISM-tested doses of that compound. A dose counts when it is within 1.10-fold of one PRISM tested. |
| Donor independence | A cell line is eligible only when its donor is outside the 329 PRISM refit donors and outside the 466 GDSC2 donors whose outcomes fitted λ. |
| Expression | The cell line needs pretreatment expression in DepMap 24Q4, the release the models were fitted on. |
| Verdict | *Feasible from metadata* needs at least 90 eligible donor groups and at least 20 compounds with a matched dose. Group sizes are upper bounds: which line met which compound is stored with the outcomes and is not read. |

If the verdict is feasible, the next step is the frozen plan and prediction
receipt for scaled E2 against E0, written before any outcome is opened, as in
external test 1. That step was not reached.

Two things are already known that lower the odds. CTRPv2's cell lines overlap
heavily with PRISM and GDSC2, so the donor exclusion may leave few. And the
assay differs from both studies behind the candidate: 72 h and ATP per well,
against PRISM's five-day pooled barcodes (where E2 was fitted) and GDSC2's
four-day ATP assay (where λ was fitted). A different assay may need a
different multiplier.

## Likely precision

How wide would the interval of scaled E2 − E0 be in a study of a given size?
Estimated by resampling donors, with replacement, from the GDSC2 development
cohort (24 compound subsets × 60 donor draws per cell of the table). The
development effect is −0.00873 log2 units.

| Compounds | Donors | Standard error | Expected 95% half-width | Effect ÷ standard error |
| --- | --- | --- | --- | --- |
| 59 | 30 | 0.00280 | 0.00549 | 3.1 |
| 59 | 60 | 0.00253 | 0.00496 | 3.5 |
| 59 | 90 | 0.00216 | 0.00423 | 4.0 |
| 59 | 150 | 0.00195 | 0.00383 | 4.5 |
| 59 | 250 | 0.00181 | 0.00354 | 4.8 |
| 20 | 30 | 0.00402 | 0.00788 | 2.2 |
| 20 | 60 | 0.00370 | 0.00725 | 2.4 |
| 20 | 90 | 0.00307 | 0.00602 | 2.8 |
| 20 | 150 | 0.00310 | 0.00608 | 2.8 |
| 20 | 250 | 0.00307 | 0.00602 | 2.8 |
| 7 | 30 | 0.00608 | 0.01192 | 1.4 |
| 7 | 60 | 0.00568 | 0.01113 | 1.5 |
| 7 | 90 | 0.00492 | 0.00964 | 1.8 |
| 7 | 150 | 0.00436 | 0.00854 | 2.0 |
| 7 | 250 | 0.00449 | 0.00881 | 1.9 |

- **About 90 donors with all 59 compounds** gives a clear test: an expected
  half-width of 0.004 against an effect of 0.009.
- **Twenty compounds** is the practical minimum, and adding donors beyond 90
  does not help: the remaining spread is between compounds.
- **Seven compounds are too few** at any number of donors tried.

These numbers assume the new study is as noisy as GDSC2, tests each compound
at the GDSC2 doses and has at least 10 cell models per drug-dose group. They
are a planning aid drawn from data QHL has already inspected, not a power
guarantee. They also assume the effect carries over unchanged to the new
assay, which is the thing the test would find out.

## What was changed

- **Study registry.** A new release, `CTRP@v2.0_2015_ctd2_expanded`, with
  role `reserved_confirmation`.
- **Manifest.**
  [CTRP-v2.0_2015_ctd2_expanded-v1.json](../experiments/data-manifests/CTRP-v2.0_2015_ctd2_expanded-v1.json):
  no files, no outcomes read.
- The frozen candidate, the E2 checkpoint and the seven-drug partner bundle are
  unchanged.

## Commands

```bash
python src/ctrp_feasibility.py check
```

```bash
python tests/test_ctrp_feasibility.py
```

`precision` needs the saved GDSC2 labels (local, not in Git). `inspect` needs
the two metadata tables.
