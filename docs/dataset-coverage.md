# Dataset coverage: what QHL's data actually contains

Counts made from the release files on this machine by
`python src/coverage_report.py`. Counts only: no outcome value is written.
Full table: [`experiments/dataset-coverage-1/coverage.md`](../experiments/dataset-coverage-1/coverage.md)
(machine-readable: [`coverage.json`](../experiments/dataset-coverage-1/coverage.json)).
Public identifier crosswalks:
[`compound-crosswalk.csv`](../experiments/dataset-coverage-1/compound-crosswalk.csv),
[`cell-line-crosswalk.csv`](../experiments/dataset-coverage-1/cell-line-crosswalk.csv).

## What is counted

For each release and each stage (available, passed QC, entered training,
held out):

| Column | Meaning |
|---|---|
| Verified compounds | distinct parent structures (first InChIKey block), one structure per source identifier |
| Compounds listed | distinct compound identifiers in the release, verified or not |
| Cell lines | distinct cell lines |
| Known donors | distinct DepMap patient IDs behind those lines |
| Unknown donors | lines whose donor has no patient ID (shown, not dropped) |
| Single-cell profiles | individual cell RNA profiles (n/a for bulk assays) |
| Treated samples or wells | independently treated wells, or plate-level samples for bulk screens |
| Conditions | distinct drug, dose and cell line |
| Measured values | measured endpoint values (well readouts, curve fits or single-cell profiles) |

Derived pair comparisons and model predictions have their own columns and are
never counted as measurements. `n/a` means the quantity does not exist for
that release; `unknown` means it exists but the files were not obtained (the
reserved releases).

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

### Tahoe-100M rows

- **Selected:** the complete experimental groups of the cell-state task.
- **Analyzed:** profiles that entered a computed change.
- **Entered training:** conditions that trained at least one covered held-out
  prediction, with their vehicle pools.
- **Held out:** covered conditions predicted with their plate and their cell
  line left out.

The profile totals equal the run's own reconciliation in
[`result.json`](../experiments/tahoe-cell-state-1/result.json). The report
checks that the condition counts agree.

Hold-out is by plate, so a condition is held out in its own fold and trains
the others. The two rows therefore overlap.

Model-generated predictions for Tahoe are 13,883 covered conditions × 4
models.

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

Conditions and wells are not merged across releases: assays, exposures and
readouts differ. GDSC2 8.4 curves are counted once, under 8.5.

## Reserved releases

- **CTRP v2.0** is the reserved confirmation study. Its outcomes are sealed:
  nothing is counted and nothing entered training.
- **sci-Plex 3** is reserved as the frozen test of the cell-state checkpoint
  and has not been downloaded.

## Reproduce

```bash
python src/coverage_report.py
```

```bash
python tests/test_coverage_report.py
```

It needs the releases already imported on this machine (PRISM 19Q4, GDSC2
8.4 and 8.5 metadata, DepMap 24Q4, Tahoe-100M metadata, and the local
cell-state run for the Tahoe training and held-out stages).
