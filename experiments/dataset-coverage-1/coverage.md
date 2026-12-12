# Dataset coverage

Generated 2026-12-04T04:39:05+00:00 by `python src/coverage_report.py` from the release files. Counts only; no outcome values.

`n/a`: the quantity does not exist for that release. `unknown`: it exists but the files were not obtained (reserved releases). Derived pair comparisons and model predictions are separate columns and are never counted as measurements.

| Release | Stage | Verified compounds | Compounds listed | Cell lines | Known donors | Unknown donors | Single-cell profiles | Treated samples/wells | Conditions | Measured values |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PRISM Repurposing secondary 19Q4 (HTS002) | available | 1,356 | 1,396 | 488 | 473 | 8 | n/a | 33,504 | 5,018,502 | 5,018,502 |
| PRISM Repurposing secondary 19Q4 (HTS002) | passed qc | 1,355 | 1,361 | 477 | 470 | 0 | n/a | 32,664 | 4,786,390 | 4,786,390 |
| PRISM Repurposing secondary 19Q4 (HTS002) | entered training | 685 | 688 | 335 | 329 | 0 | n/a | 16,512 | 1,698,335 | 1,698,335 |
| PRISM Repurposing secondary 19Q4 (HTS002) | held out | 1,354 | 1,360 | 142 | 141 | 0 | n/a | 32,640 | 1,432,208 | 1,432,208 |
| GDSC2 8.5 | available | 221 | 298 | 969 | 956 | 13 | n/a | 4,221,305 | 1,870,796 | 4,221,305 |
| GDSC2 8.5 | passed qc | 59 | 63 | 466 | 466 | 0 | n/a | 105,371 | 49,836 | 105,371 |
| GDSC2 8.5 | entered training | 0 | 0 | 0 | 0 | 0 | n/a | 0 | 0 | 0 |
| GDSC2 8.5 | held out | 59 | 63 | 466 | 466 | 0 | n/a | 105,371 | 49,836 | 105,371 |
| GDSC2 8.4 | available | 221 | 295 | 969 | 956 | 13 | n/a | n/a | 242,036 | 242,036 |
| GDSC2 8.4 | passed qc | 0 | 0 | 0 | 0 | 0 | n/a | 0 | 0 | 0 |
| GDSC2 8.4 | entered training | 0 | 0 | 0 | 0 | 0 | n/a | 0 | 0 | 0 |
| GDSC2 8.4 | held out | 0 | 0 | 0 | 0 | 0 | n/a | 0 | 0 | 0 |
| DepMap 24Q4 expression (OmicsExpressionProteinCodingGenesTPMLogp1) | available | n/a | n/a | 1,673 | 1,586 | 0 | n/a | n/a | n/a | 32,109,889 |
| DepMap 24Q4 expression (OmicsExpressionProteinCodingGenesTPMLogp1) | passed qc | n/a | n/a | 1,673 | 1,586 | 0 | n/a | n/a | n/a | 32,109,889 |
| DepMap 24Q4 expression (OmicsExpressionProteinCodingGenesTPMLogp1) | entered training | n/a | n/a | 335 | 329 | 0 | n/a | n/a | n/a | 6,429,655 |
| DepMap 24Q4 expression (OmicsExpressionProteinCodingGenesTPMLogp1) | held out | n/a | n/a | 142 (PRISM frozen-test) + 466 (GDSC2 external test) | n/a | n/a | n/a | n/a | n/a | n/a |
| Tahoe-100M | available | 352 | 379 | 50 | 49 | 1 | 100,648,790 | 1,316 | 56,829 | 100,648,790 |
| Tahoe-100M | passed qc | 352 | 379 | 50 | 49 | 1 | 95,624,334 | 1,316 | 56,827 | 95,624,334 |
| Tahoe-100M | selected for cell state task | n/a | 131 | n/a | n/a | n/a | 28,423,994 | 353 | n/a | n/a |
| Tahoe-100M | analyzed | 123 | 131 | 48 | 47 | 1 | 28,377,741 | 343 | 8,788 | 16,035 |
| Tahoe-100M | entered training | 103 | 109 | 48 | 47 | 1 | 24,273,170 | 297 | 6,636 | 13,883 |
| Tahoe-100M | held out | 103 | 109 | 48 | 47 | 1 | 24,272,216 | 297 | 6,636 | 13,883 |
| CTRP v2.0 (2015, CTD2 expanded) | available | unknown | unknown | unknown | unknown | unknown | unknown | unknown | unknown | unknown |
| CTRP v2.0 (2015, CTD2 expanded) | passed qc | unknown | unknown | unknown | unknown | unknown | unknown | unknown | unknown | unknown |
| CTRP v2.0 (2015, CTD2 expanded) | entered training | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| CTRP v2.0 (2015, CTD2 expanded) | held out | unknown | unknown | unknown | unknown | unknown | unknown | unknown | unknown | unknown |
| sci-Plex 3 (Srivatsan et al. 2020, GEO GSE139944) | available | unknown | unknown | unknown | unknown | unknown | unknown | unknown | unknown | unknown |
| sci-Plex 3 (Srivatsan et al. 2020, GEO GSE139944) | passed qc | unknown | unknown | unknown | unknown | unknown | unknown | unknown | unknown | unknown |
| sci-Plex 3 (Srivatsan et al. 2020, GEO GSE139944) | entered training | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| sci-Plex 3 (Srivatsan et al. 2020, GEO GSE139944) | held out | unknown | unknown | unknown | unknown | unknown | unknown | unknown | unknown | unknown |

| Release | Derived pair comparisons | Model-generated predictions |
|---|---:|---:|
| PRISM Repurposing secondary 19Q4 (HTS002) | 0 | — |
| GDSC2 8.5 | 931,426 | 199,344 |
| GDSC2 8.4 | 0 | 0 |
| DepMap 24Q4 expression (OmicsExpressionProteinCodingGenesTPMLogp1) | 0 | 0 |
| Tahoe-100M | 16,035 | 55,532 |
| CTRP v2.0 (2015, CTD2 expanded) | 0 | 0 |
| sci-Plex 3 (Srivatsan et al. 2020, GEO GSE139944) | 0 | 0 |

## Deduplicated across releases

- Distinct parent structures measured in human cells: 1,677 (sum over releases 1,929).
- Distinct cell lines: 1,114 (1,105 with a DepMap ID).
- Distinct known donors: 1,070; cell lines with an unknown donor: 22.

Compound release combinations:

- PRISM Repurposing secondary 19Q4 (HTS002): 1,143
- Tahoe-100M: 211
- GDSC2 8.5: 103
- PRISM Repurposing secondary 19Q4 (HTS002) + Tahoe-100M: 102
- GDSC2 8.5 + PRISM Repurposing secondary 19Q4 (HTS002): 79
- GDSC2 8.5 + PRISM Repurposing secondary 19Q4 (HTS002) + Tahoe-100M: 32
- GDSC2 8.5 + Tahoe-100M: 7

Stage definitions:

- PRISM Repurposing secondary 19Q4 (HTS002), passed qc: QHL's eligible frame: cell lines that passed STR profiling and have DepMap 24Q4 expression, compounds with a parsed structure, finite published value
- PRISM Repurposing secondary 19Q4 (HTS002), entered training: rows fitted by the frozen viability checkpoints 0.3.0 (E0, E1, E2, E3a): masks train and val_donor, on-grid doses
- PRISM Repurposing secondary 19Q4 (HTS002), held out: rows of the 141 frozen-test donor groups: never fitted by any 0.3.0 checkpoint; already inspected by earlier pilots, so exploratory, not a confirmation set
- GDSC2 8.5, passed qc: the external-test cohort: verified compound identity, DepMap expression, a dose within 2.5-fold of the PRISM grid, a donor never fitted, plate controls passing
- GDSC2 8.5, entered training: frozen checkpoints: none (they never saw GDSC2)
- GDSC2 8.5, held out: scored once by the four frozen checkpoints before any GDSC2 fitting (external test 1)
- GDSC2 8.4, passed qc: none counted: 242,033 of 242,036 (model, drug) curves are carried again by 8.5 and counted there; the other 3 are not used
- DepMap 24Q4 expression (OmicsExpressionProteinCodingGenesTPMLogp1), passed qc: profiles with every gene finite
- DepMap 24Q4 expression (OmicsExpressionProteinCodingGenesTPMLogp1), entered training: lines whose expression entered the 0.3.0 checkpoints' fit
- DepMap 24Q4 expression (OmicsExpressionProteinCodingGenesTPMLogp1), held out: lines whose expression was read only to predict held-out outcomes
- Tahoe-100M, available: every profile row in obs_metadata at the pinned revision
- Tahoe-100M, passed qc: pass_filter == 'full' (the release's QC)
- Tahoe-100M, selected for cell state task: complete experimental groups chosen from sample metadata before any expression was read (plan.json, selection)
- Tahoe-100M, analyzed: unique QC-passing profiles whose state entered an eligible condition's treated or matched-vehicle fraction, and so a computed change
- Tahoe-100M, entered training: eligible (well, cell line) conditions that trained at least one covered held-out prediction (same treatment, another plate, another cell line), with their reference vehicle pools and the vehicle pools that supplied baselines. Leave one plate out, so a condition trains other folds and is held out in its own. measured_values = (well, cell line) changes; conditions = distinct drug, dose, cell line
- Tahoe-100M, held out: eligible (well, cell line) predicted with its plate and its cell line left out of training, and covered (at least five training conditions of the same treatment), with the reference vehicle pools of their own plates

Identifier crosswalks (public identifiers only): `compound-crosswalk.csv`, `cell-line-crosswalk.csv`.
