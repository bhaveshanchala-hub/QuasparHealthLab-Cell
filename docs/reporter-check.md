# reporter-check-1: does a fluorescent reporter agree with QHL's RNA cell-cycle call?

A separate study from [blind-reveal-1](blind-reveal.md), whose result stands as
the completed external result. Research use only. Nothing here is a treatment
recommendation.

**Question.** When QHL's RNA rule calls a cell S or G2/M, how often does an
independent fluorescent reporter of the same cell agree?

**Answer.** In this dataset the rule calls almost every cell S or G2/M. It
found every cell the reporter put in S/G2M (sensitivity 100%), and it also
called 83% of the reporter's G1 cells S or G2/M (specificity 17%). On each
plate it put the S/G2M fraction 23 to 29 percentage points (pp) above the
reporter's.

## Data

GSE146773 (Mahdessian et al., Nature 2021): 1,152 U-2 OS FUCCI cells, index
sorted into three 384-well plates and sequenced with SMART-seq2. The FUCCI
reporter is red in G1 (Cdt1) and green in S, G2 and M (Geminin). The authors
recorded each cell's fluorescence at the sort and gated it into G1, S-ph (both
colours, the G1/S transition) and G2M (green only).

The gate of each cell comes from the authors' fluorescence file on GEO
(`GSE146773_fucci_coords.csv.gz`, column `phase_by_facs_gating`). It was
checked against the "cell cycle phase" field of each GEO sample record: the two
agree for all 1,146 cells in both. The three index-sort export files behind
those gates are published only in the authors' Google Drive archive, which this
environment cannot reach.

## Frozen before any call was compared with a label

`experiments/reporter-check-1/plan.json` and `freeze.json` were committed and
pushed (commit `bbbf513`) after reading labels, cell ids and gene ids only. No
expression value had been read. The freeze hashes the plan, the rule's gene
ids, the input files and the scoring code; `run` refuses if any of them
changed, and refuses to run twice.

- **Cell-id matching.** `<well>_<plate>`, exact string equality across the
  count file, the GEO sample title and the fluorescence file.
- **Exclusions, in order.** No GEO record; malformed id; not in the
  fluorescence file; outside the three gates; the two label sources disagree;
  zero counts; fewer than 500 genes detected (the authors' own cell filter).
- **Phase mapping.** Reporter G1 is "not S/G2M"; reporter S-ph and G2M are
  "S/G2M". QHL S and G2M are "S/G2M"; QHL G1 and Undecided are not.
- **RNA rule.** tahoe-cell-state-1, unchanged, through
  `blind_compare.cell_phases`, the function used at the MIX-Seq reveal. The
  rule's genes are mapped to Ensembl ids through Tahoe-100M's own gene table
  (`rule-genes.json`). All 97 signature genes and 3,483 of 3,766 control genes
  are in the count file.

## Result

Records: `result.json`, `result-plates.csv`. Per-cell calls stay local.

**Cells.** 1,059 matched and 93 excluded, of 1,152.

| Exclusion | Cells |
| --- | --- |
| Outside the authors' three gates | 79 |
| Fewer than 500 genes detected | 8 |
| Not in the fluorescence file | 6 |
| No GEO record, malformed id, labels disagree, zero counts | 0 |

**Agreement on S/G2M.**

| | Value | Cells | 95% interval |
| --- | --- | --- | --- |
| Sensitivity: reporter S/G2M cells that QHL calls S or G2M | 100% | 716 of 716 | 99.5% to 100% |
| Specificity: reporter G1 cells that QHL does not call S or G2M | 16.9% | 58 of 343 | 13.3% to 21.2% |
| When QHL calls S or G2M, the reporter agrees | 71.5% | 716 of 1,001 | 68.7% to 74.2% |
| When QHL calls G1, the reporter agrees | 100% | 58 of 58 | 93.8% to 100% |

**Each plate, same cells.**

| Plate | Cells | QHL S/G2M | Reporter S/G2M | Difference (95% interval) | Sensitivity | Specificity |
| --- | --- | --- | --- | --- | --- | --- |
| 355 | 354 | 94.6% | 65.5% | +29.1 pp (24.6 to 33.6) | 100% | 15.6% |
| 356 | 348 | 94.3% | 71.0% | +23.3 pp (19.3 to 27.9) | 100% | 19.8% |
| 357 | 357 | 94.7% | 66.4% | +28.3 pp (23.8 to 33.1) | 100% | 15.8% |

Cells were sorted by gate, so the reporter fraction reflects the sort, not the
culture. The comparison is between two measurements of the same cells.

**Confusion matrix** (rows: reporter gate; columns: QHL phase).

| Reporter | QHL G1 | QHL S | QHL G2M | QHL Undecided | Cells |
| --- | --- | --- | --- | --- | --- |
| G1 | 58 | 100 | 185 | 0 | 343 |
| S-ph | 0 | 227 | 106 | 0 | 333 |
| G2M | 0 | 20 | 363 | 0 | 383 |

The misclassification is one-sided. QHL never calls a reporter S-ph or G2M
cell G1. It calls most reporter G1 cells cycling, and more often G2M (185)
than S (100). Within the cycling gates the two broadly agree: 95% of reporter
G2M cells are QHL G2M, and 68% of reporter S-ph cells are QHL S. FUCCI's green
gate spans S, G2 and M, so the S against G2M split is descriptive only.

**Scores without the threshold.** The rule calls a cell cycling when either
score is at or above 0. The larger of the two scores is above 0 in 83% of
reporter G1 cells. It separates reporter S/G2M from G1 with an AUROC of 0.75
(0.81 for G2M against G1). Half of the reporter G1 cells have a G2/M score in
the range of the reporter G2M cells (G1 median 0.29, upper quarter above 0.58;
G2M median 0.69). So the problem here is not only where the cut sits.

**Reading guide, set beforehand:** `scores_do_not_track_the_reporter_here`
(AUROC below 0.80). The label is blunt: the scores do pick out every
reporter-positive cell, and they fail to set the reporter's G1 cells apart.

**Secondary analyses, registered.** None changes the picture.

| Analysis | Cells | Sensitivity | Specificity | QHL − reporter | AUROC |
| --- | --- | --- | --- | --- | --- |
| TPM in place of counts | 1,059 | 100% | 16.9% | +26.9 pp | 0.75 |
| Without the 500-gene filter | 1,067 | 100% | 17.1% | +26.9 pp | 0.75 |
| Reporter G1 and G2M only | 726 | 100% | 16.9% | +39.3 pp | 0.81 |

## Exploratory: Tahoe-100M against MIX-Seq vehicle, shared cell lines

**Exploratory.** MIX-Seq is open, and the pooled vehicle fractions of both
studies had already been seen. Nothing here is a registered test. The analysis
was described in the plan before it was run. Record:
`exploratory-shared-lines.json`.

Ten cell lines are in both studies (same DepMap id; at least 50 cells in a
MIX-Seq DMSO arm). Each line counts once. The frozen rule gives a higher
vehicle cycling fraction in MIX-Seq for all ten. The mean difference is
+50.6 pp (95% interval 40.9 to 59.2, bootstrap over lines); the median is
+55.3 pp. Nine of ten differ by at least 20 pp. The lines' order barely
carries over (rank correlation 0.28).

| Cell line | Tahoe-100M | MIX-Seq | Difference |
| --- | --- | --- | --- |
| A549 | 27.1% | 95.7% | +68.6 pp |
| MIA PaCa-2 | 36.2% | 97.3% | +61.1 pp |
| LOX-IMVI | 31.5% | 92.1% | +60.6 pp |
| LoVo | 27.2% | 87.3% | +60.2 pp |
| HT-29 | 29.1% | 87.7% | +58.6 pp |
| NCI-H23 | 48.1% | 100% | +51.9 pp |
| HCT15 | 48.2% | 98.8% | +50.6 pp |
| SK-MEL-2 | 38.4% | 82.7% | +44.3 pp |
| NCI-H2347 | 37.2% | 68.1% | +30.9 pp |
| J82 | 75.8% | 94.9% | +19.1 pp |

The difference seen across all lines after the reveal is not explained by the
two studies using different lines. It cannot be shown from these data how much
is the measurement and how much is culture conditions, but a 50 pp gap in the
same lines is far larger than any treatment effect the rule was used to
measure.

## What this does and does not show

- In U-2 OS on SMART-seq2, the rule's "S or G2/M" call does not distinguish the
  reporter's G1 cells. In MIX-Seq it reads the same lines about 50 pp higher
  than in Tahoe-100M. Both point the same way: the rule's zero point does not
  carry across datasets.
- The rule's control genes and its cut at 0 were fixed on Tahoe-100M vehicle
  cells. Within Tahoe-100M, treated and vehicle cells share a platform and a
  plate, so a change in fraction there is less exposed to this problem. That
  has not been checked against an independent reporter.
- One cell line, one platform that neither Tahoe-100M nor MIX-Seq uses, and
  sorted cells. FUCCI reports two proteins; RNA and protein need not change at
  the same moment, so some disagreement in reporter G1 cells may be timing
  rather than error. This study cannot separate the two.

## Reproduce

```bash
python src/reporter_check.py register
```

```bash
python src/reporter_check.py freeze
```

```bash
python src/reporter_check.py run
```

```bash
python src/reporter_check.py shared-lines
```

`python tests/test_reporter_check.py` runs on synthetic data only: matching
and each exclusion, the unchanged rule against the function used at the
MIX-Seq reveal, sensitivity, specificity and the confusion matrix, the plate
comparison, the reading guide, equal weighting of shared lines, the freeze,
and the consistency of the committed records.
