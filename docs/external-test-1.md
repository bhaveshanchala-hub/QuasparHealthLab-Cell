# External test 1: PRISM-trained equations on GDSC2 8.5

**Question.** For a known drug at a concentration PRISM tested, does a cell
line's pretreatment expression predict its response in an independent assay
better than drug, dose and tissue alone?

**Status.** Scored once, on 2026-12-03. **Registered verdict: improvement not
demonstrated.** E2's cell-effect error is not lower than E1's on GDSC2 8.5:
the difference is +0.00336 with a 95% interval of −0.00185 to +0.01066. The
numbers are in [Result](#result-scored-once-2026-12-03).

The cohort, the analysis plan and the predictions of four frozen checkpoints
were committed with their hashes in
[prediction-receipt.json](../experiments/gdsc2-external-test-1/prediction-receipt.json)
before any GDSC2 response value was read. Until the scoring run, `INTENSITY`
was cut off every raw line before parsing. `LN_IC50`, `AUC`, `RMSE` and
`Z_SCORE` have never been loaded. GDSC2 is public, so these outcomes were
unopened by QHL, not blinded to the field. GDSC2 8.5 is now development data
for any later model choice.

**Not this question.** The seven-drug partner study. This benchmark does not
use, change or score the frozen partner bundle (content SHA-256
`1429a972…4d02ec`) and gives no partner-study verdict. Nor does it concern
unseen molecules or patients.

## Design: a cross-assay transfer test

| | Trained on | Tested on |
| --- | --- | --- |
| Study | PRISM Repurposing 19Q4 secondary screen HTS002 | GDSC2 release 8.5 raw data (27Oct23) |
| Format | pooled barcoded cell lines | one cell line per 1536-well plate |
| Exposure | 5 days (120 h) by the published protocol; no duration per row in the release | `DURATION` 4 days = 96 h, from treatment to read-out |
| Read-out | Luminex barcode abundance | CellTiter-Glo luminescence (`ASSAY` Glo) |
| Value | published log2 fold change against DMSO, ComBat-corrected | log2 viability against the plate's DMSO wells, computed by the plan |

What can transfer is the difference between cell lines at one drug and one
concentration (the *cell effect*). Absolute values are not compared. The
checkpoints are applied as frozen: nothing is refit, rescaled or selected on
GDSC2.

Exposure units come from the release's own raw-data dictionary
(`GDSC_Raw_Data_Description.pdf`, SHA-256 `9ac8696e…b68e`): "Duration of the
assay in days from cell line drug treatment to end point measurement". The
PRISM five-day incubation is quoted from Corsello et al., *Nature Cancer* 1,
235–248 (2020), and kept apart from the row-level field, which the release does
not have. Both are in version 2 of the study manifests in
[experiments/data-manifests/](../experiments/data-manifests/).

## Cohort (metadata only)

One row per GDSC drug id, concentration, cell model, donor and assay condition:
[cohort.csv.gz](../experiments/gdsc2-external-test-1/cohort.csv.gz).

| | Count |
| --- | --- |
| Rows | 49,836 |
| Drug-dose groups | 214 (63 GDSC drug ids, 59 PRISM compounds) |
| Cell models = unique donor groups | 466 (99 in the PRISM frozen holdout, 367 outside the PRISM split) |
| Cell models per drug-dose group | 10 to 465, median 263.5 |
| Wells behind the rows | 105,371 |
| Rows whose lineage the drug's tissue model saw | 36,389 |

Eligible donors per drug and dose are in
[cohort-donors-per-drug-and-dose.csv](../experiments/gdsc2-external-test-1/cohort-donors-per-drug-and-dose.csv).
Fifteen compounds have one PRISM-tested dose in GDSC2, 19 have two, and 25
have three to ten. Dose codes 0 (10 µM) and 5 (0.0098 µM) account for 121 of
the 214 groups.

### Compound identity

A name match is not enough. A GDSC2 drug id is *verified* only when all of
these hold; anything else is *unknown* and excluded.

1. The GDSC drug's own name resolves in PubChem to one parent structure
   (largest fragment, uncharged; RDKit standard InChIKey). If the name has no
   PubChem record, its synonyms must agree unanimously.
2. No synonym resolves to a different skeleton.
3. A PRISM compound's own SMILES gives the identical full InChIKey, including
   the stereochemistry and isotope layers.
4. DepMap's compound cross-reference (`PortalCompounds.csv`) does not point to
   a different structure.

GDSC publishes no structures (release 8.5 carries names, synonyms and targets
only, and `www.cancerrxgene.org` now answers HTTP 410), so the GDSC side rests
on PubChem's name records. Evidence per drug id:
[compound-identity.csv](../experiments/gdsc2-external-test-1/compound-identity.csv).

| 299 GDSC2 drug ids in the raw data | Count |
| --- | --- |
| Verified (46 also confirmed by the DepMap cross-reference) | 64, against 59 PRISM compounds |
| Unknown: no PRISM compound with that structure or name | 160 |
| Unknown: name has no PubChem record | 54 |
| Unknown: a synonym resolves to another structure | 8 |
| Unknown: stereochemistry or isotope layer differs | 7 |
| Unknown: drug id not in the screened-compounds file | 4 |
| Unknown: the name resolves to several structures | 2 |

Two verified pairs have no name in common and were found by structure (GDSC
GSK2110183B and PRISM GSK2110183; GDSC JQ1 and PRISM JQ1-(+)). Five PRISM
compounds have two GDSC drug ids each; they stay separate groups under one
compound. Docetaxel id 1007 is verified but was screened at no PRISM-tested
concentration, which leaves 63 drug ids.

### Dose

The dose code is derived from the verified compound, the GDSC2 concentration
(micromolar, per the dictionary) and the frozen 1.10-fold tolerance of the
partner bundle. PRISM tested one concentration per compound and dose code, and
those concentrations deviate from the nominal grid by up to 1.98-fold, so
matching is against the tested concentrations. 368,270 experiments of verified
drugs are off that grid and excluded. No interpolation.

### Cell model and donor

| 969 GDSC2 cell models | Count |
| --- | --- |
| Eligible | 467 (466 have a cohort experiment) |
| Refit donor: the cell itself | 240 |
| Refit donor: same DepMap patient and Sanger patient, another cell | 10 |
| No DepMap 24Q4 expression | 237 |
| Unknown identity | 15 (7 without a DepMap id, 5 not in the 24Q4 model table, 2 RRID conflicts, 1 with several DepMap ids) |

A model is eligible when Cell Model Passports gives one DepMap id, the DepMap
24Q4 model table points back to the same Sanger model, COSMIC ids and RRIDs
agree wherever both sides give one, and pretreatment expression exists. It is
excluded when its cell, catalog donor group, DepMap patient id or Sanger
patient id belongs to any of the 329 refit donor groups (335 cells, 329 DepMap
patients, 328 Sanger patients).

Expression is aligned by gene identifier, not by column position. DepMap 24Q4
has 17 Entrez ids on two columns each, so a gene is matched on symbol and
Entrez id together. The cached expression rows of all 466 cohort cells equal
the published file exactly.

### Against the earlier estimates

[docs/equation-benchmark.md](equation-benchmark.md) estimated 68 drugs and 471
donors from names and the nominal grid.

| Earlier estimate | Now | Difference |
| --- | --- | --- |
| 68 drugs | 59 compounds | 10 lose their identity (7 stereochemistry: lestaurtinib, EPZ-5676, temsirolimus, cytarabine, SB-590885, linsitinib, OSI-027; 3 synonym conflicts: cyclophosphamide, NVP-AUY922, LY2109761); 1 found by structure (JQ1) |
| 471 donor groups | 466 | 3 share a patient with a refit donor, 1 has an RRID conflict, 1 is eligible but has no cohort experiment |

## Models

| Role | Equation | Selection |
| --- | --- | --- |
| Primary candidate | E2 expression | chosen post hoc on PRISM (amendment 1 of benchmark 0.3.0, written after those results were seen) |
| Primary comparator | E1 tissue | prespecified here |
| Reference | E0 drug-dose median | prespecified here |
| Secondary candidate | E3a full without dose × expression | winner by the registered rule of plan 0.3.0 |

All four are fitted on the same 329 PRISM development donor groups (train +
val_donor of split `5cbb8602…dd78`), 688 drugs, 1,698,335 rows; the code checks
that donors, cells, rows, gene columns and tested doses are identical across
the four before predicting. E0 and E1 were fitted for this test with the
fitting code of 0046626. Each checkpoint reproduces its development
predictions in a fresh process through the same inference path the external
predictions use (E0 exactly; E1, E2, E3a within 4×10⁻¹⁵).

## Analysis plan

[analysis-plan.json](../experiments/gdsc2-external-test-1/analysis-plan.json)
is committed before any outcome is read. It was first committed in cd47a87 and
revised once, after an independent review of the scoring code and before the
receipt. The review found no error in the labels, the primary metric, the
interval or the verdict; the revision is listed in the plan's `history`. The
primary metric, comparison, uncertainty method and decision criteria did not
change.

- **Labels.** Per plate, v = (I − mean(B)) / (mean(NC-1) − mean(B)), where
  NC-1 wells are DMSO-treated cells and B wells are media without cells. A
  plate needs at least 10 usable wells of each and mean(NC-1) > mean(B). A
  position with more than one row other than DMSO back-fill is not used; a
  back-fill row with a different reading makes the well conflicting. Label =
  log2(max(v, 2⁻¹⁰)): nonpositive values are floored and counted, not dropped.
  Replicates: the median within a plate, then across plates.
- **Groups.** GDSC drug id, concentration, `DURATION` and `ASSAY`. Each plate
  holds one cell line, so cells are compared across plates within a group. A
  group is scored with at least 10 cell models from 10 donor groups.
- **Primary metric.** Compound-macro cell-effect MAE, E2 minus E1.
- **Uncertainty.** Paired bootstrap over donor groups, 1,000 draws, seed 1904,
  95% percentile interval. One primary comparison, so no adjustment.
- **Decision.** *E2 improves on E1* when the interval lies below zero; *E2 is
  worse than E1* when it lies above; otherwise *improvement not demonstrated*.
  *Insufficient evidence* when fewer than 30 compounds, 200 donor groups or
  80% of the cohort rows are scored.
- **Descriptive.** E0 and E3a comparisons, within-group Spearman, lineage and
  donor-role subsets, dose code 0 against the other codes, floor 2⁻⁵, per
  compound. E1 predicts one value for every cell in 53 of the 214 groups, so
  the Spearman difference uses only the groups where both models have one.

Absolute error charges a model for every predicted cell effect that is not
there, and E2 predicts larger effects than E1 here (mean absolute predicted
effect 0.135 against 0.037 log2 units). With no transferable signal the
expected verdict is therefore *E2 is worse than E1*, not a tie. The rank
correlation, which ignores size, is reported beside it.

## Rehearsal on invented outcomes

`rehearse` scores the frozen predictions against INVENTED outcomes written in
the GDSC2 raw layout. It reads no GDSC2 response value.

| Invented outcome | E2 − E1 (95% interval, 200 draws) | Verdict |
| --- | --- | --- |
| Cell noise only | +0.0224 (+0.0184 to +0.0268) | E2 is worse than E1 |
| Noise plus the cell effect E2 predicts | −0.0188 (−0.0232 to −0.0155) | E2 improves on E1 |
| Noise plus the cell effect E1 predicts | +0.0234 (+0.0192 to +0.0279) | E2 is worse than E1 |

## Result (scored once, 2026-12-03)

**Registered verdict: improvement not demonstrated.** The 95% interval of the
primary difference includes zero.

| Primary comparison | Value |
| --- | --- |
| Cell-effect MAE, E2 expression | 0.38056 |
| Cell-effect MAE, E1 tissue | 0.37720 |
| E2 − E1 | +0.00336 (95% interval −0.00185 to +0.01066) |
| Rows scored | 49,836 of 49,836 |
| Compounds, drug-dose groups, donor groups | 59, 214, 466 |

The run was made on commit `982dbb3` with receipt `001e56d5…48e4`, no code
change and the registered settings (1,000 donor-bootstrap draws, seed 1904).
The outcomes were opened at 2026-12-03T04:25:08Z. The aggregate result is
[result.json](../experiments/gdsc2-external-test-1/result.json).

**Exclusions at scoring: none.** Every cohort row had a usable well on a plate
with enough controls: 105,371 drug wells on 5,391 plates. No plate, well, row
or group was dropped. 98 wells were floored at 2⁻¹⁰, 87 of them nonpositive.
24,698 wells read above their plate's DMSO mean and were kept as measured. All
exclusions were made earlier, from metadata (see
[Cohort](#cohort-metadata-only)).

### Secondary results (descriptive)

Cell-effect MAE of the other two models: E0 0.37677, E3a 0.38089. E0 predicts
no cell effect, so its error is the mean absolute observed cell effect. No
model lowers it.

| Comparison | Difference | 95% interval |
| --- | --- | --- |
| E1 − E0 | +0.00043 | −0.00051 to +0.00157 |
| E2 − E0 | +0.00378 | −0.00168 to +0.01114 |
| E3a − E1 | +0.00369 | +0.00066 to +0.00655 |
| E3a − E0 | +0.00411 | +0.00111 to +0.00726 |
| E2 − E3a | −0.00033 | −0.00333 to +0.00603 |

**Rank comparison.** Within-group Spearman correlation between predicted and
observed values: E2 0.147 (214 groups), E3a 0.134 (214 groups), E1 0.045 (161
groups; E1 predicts one value for every cell in the other 53). E0 has none.
On the 161 groups where both are defined, E2 − E1 is +0.110 (95% interval
+0.089 to +0.129).

**Sensitivity.** With the floor at 2⁻⁵: E2 0.37346, E1 0.36994, difference
+0.00352 (−0.00171 to +0.01070). The verdict is the same.

**Subsets**, E2 − E1 cell-effect MAE. The group minimum is applied again inside
each subset.

| Subset | Rows | Compounds | Groups | Donors | E2 | E1 | Difference (95% interval) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Dose code 0 | 16,078 | 43 | 44 | 466 | 0.74401 | 0.76113 | −0.01712 (−0.02431 to −0.00816) |
| Other dose codes | 33,758 | 58 | 170 | 466 | 0.24783 | 0.23992 | +0.00791 (+0.00252 to +0.01591) |
| Lineage seen by the tissue model | 36,389 | 59 | 214 | 332 | 0.30956 | 0.29926 | +0.01030 (+0.00478 to +0.01870) |
| Donors in the PRISM frozen holdout | 10,694 | 59 | 161 | 99 | 0.27996 | 0.26835 | +0.01160 (+0.00416 to +0.01817) |
| Donors outside the PRISM split | 38,769 | 59 | 202 | 367 | 0.40896 | 0.40706 | +0.00190 (−0.00401 to +0.01118) |

**Per compound** (unadjusted intervals): the point estimate favours E2 for 31
of 59 compounds. The interval lies below zero for 10 and above zero for 12.

### Reading

- The registered claim is not supported. On GDSC2, E2 does not predict cell
  effects with lower absolute error than E1.
- The verdict is not "E2 is worse than E1" either: the interval includes zero.
  The plan expected "worse" if no signal transferred, but that expectation
  came from invented outcomes, so its absence here is not by itself evidence
  of transfer.
- Ordering and size are different questions, and only the first has support
  here. E2 orders cells within a drug and dose weakly but better than E1
  (descriptive, not the registered comparison). Its predicted effect sizes do
  not lower absolute error.
- The metrics do not separate a difference in scale between the assays from a
  signal that is simply weak. No rescaling was registered and none was tried.
- The subsets are descriptive and unadjusted. E2 has lower error at dose code
  0, where observed cell effects are largest, and higher error at the other
  dose codes.

## The one-time scoring run

Run once, on 2026-12-03 (see [Result](#result-scored-once-2026-12-03)). It
cannot be run again: the registry records the opening and `score` refuses a
second one. The commands are kept as the record of what was run. The run needs
NumPy and the raw file
`GDSC2_public_raw_data_27Oct23.csv.zip` (SHA-256 `7bc484eb…`, full value in
the receipt) from
`https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/`.

```bash
python src/external_test.py verify
```

```bash
python src/external_test.py score --confirm "open GDSC2 8.5 outcomes once" --raw /path/to/GDSC2_public_raw_data_27Oct23.csv.zip
```

Before reading `INTENSITY`, `score` checks the receipt against the plan,
cohort, predictions, raw file and code, requires GDSC2 8.5 to be registered as
`reserved_confirmation`, refuses if a result already exists, and records the
opening in
[study-registry.json](../experiments/data-manifests/study-registry.json).
After that the release is `confirmation_opened` and a second run is refused,
even if the first one was interrupted. The labels are saved in `.data-cache/`
as soon as they are built; if the run stops after that, `score --resume` with
the same phrase finishes it from them without reading the raw file again.
Commit the registry and `result.json` straight after the run. From then on
GDSC2 8.5 is development data for any later model choice. Row-level labels
stay out of Git.

## Files

Committed: the plan, the cohort and prediction tables (label-free), the
identity evidence, the counts, the receipt, the study manifests, the registry
with the opening, and the aggregate result. Not committed: raw data,
expression matrices, checkpoints and weights, the PubChem and DepMap lookups,
and any row-level outcome.

```bash
python src/external_test.py identity --cached
python src/external_test.py cohort
OPENBLAS_NUM_THREADS=1 python src/external_test.py predict
python src/external_test.py receipt
OPENBLAS_NUM_THREADS=1 python src/external_test.py rehearse
python tests/test_external_test.py
```

## Limits

- Exposure, read-out and normalization differ between the assays. A null or
  *worse* result can reflect the assay change as well as the absence of signal.
- Cell lines of one group were screened on different plates and dates. Plate
  normalization removes plate scale, not every batch effect.
- GDSC-side identity rests on PubChem name records. 71 drug ids stay
  unresolved for that reason (54 without a record, 8 synonym conflicts, 7
  stereochemistry differences, 2 with several structures) and are excluded;
  some are probably molecules PRISM also screened.
- E2 was selected post hoc on PRISM; E3a is reported beside it for that reason.
- 59 compounds and 466 donors. Results describe cell-line assay response.
