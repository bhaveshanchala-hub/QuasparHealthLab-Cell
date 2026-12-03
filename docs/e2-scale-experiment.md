# E2 scale experiment: one multiplier on E2's cell effect (GDSC2 8.5, development)

**Question.** Does E2 predict useful variation between cells but exaggerate its
magnitude?

**Status.** Development result. GDSC2 8.5 was opened once for
[external test 1](external-test-1.md) and QHL has inspected it. This
experiment was designed after that result was read and it fits a number on the
same outcomes. Nothing here is a confirmation.

**Answer.** Yes, on held-out GDSC2 donors. Scaling E2's predicted cell effect
by about 0.43 lowers the cell-effect error below both the original E2 and a
prediction of no cell difference, in all five folds. The gain is small: 0.0087
log2 units, 2.2% of the error. It still needs an untouched study or a blinded
experiment before it counts as more than a development finding.

## The model

One number, λ between 0 and 1, scales E2's predicted deviation from the mean
of its drug-dose group:

```
prediction = m + λ · (E2 − m)      m = mean E2 prediction of the drug-dose group
```

- λ = 0 predicts no cell difference: the cell effect of E0.
- λ = 1 is E2.
- A positive λ keeps E2's ordering of the cells in a group.
- One global λ for every compound, dose and cell model. E2 itself is not
  refitted and no checkpoint changes.

## Design

The plan is [plan.json](../experiments/gdsc2-e2-scale-dev-1/plan.json),
committed in `b7aedb3` before any multiplier was fitted.

| | |
| --- | --- |
| Outcomes | the labels saved by the one-time scoring run of external test 1 (local, not in Git; SHA-256 `f6f2d087…7c40db`). The raw file is not read and the one-time command is not run. |
| Rows | the frozen cohort: 49,836 rows, 214 drug-dose groups, 59 compounds, 466 donors |
| Folds | five, by donor: every row of a donor is in one fold. Donors are dealt to folds by a hash of their identifier; no outcome is used. |
| Fit | λ minimizes the registered compound-macro cell-effect MAE on the training donors. Group means are taken over training rows only. |
| Score | held-out donors, on their own rows, the same rows for scaled E2, E2, E1 and E0, with the registered scorer and group minimum (10 cell models from 10 donors) |
| Estimate | the mean of the five held-out fold values |
| Uncertainty | paired donor bootstrap within each held-out fold, 1,000 draws, seed 1904; λ is held at its fitted value inside a fold's draws |

**Decision rule, fixed in the plan.** The gain is *reproducible* only when λ
is above zero in every fold, the scaled E2 has lower held-out error than E0 in
every fold, and the pooled 95% interval of scaled E2 − E0 lies below zero. If
λ is zero in every fold or the pooled difference is not below zero, *zero cell
difference still performs best*. Anything else is *not reproducible*.

## Result

**Verdict by the plan's rule: reproducible gain over zero cell difference.**

### λ and held-out error in each fold

Compound-macro cell-effect MAE on the held-out donors. λ is fitted on the
other four folds' donors.

| Fold | λ | Donors | Rows | Groups | Compounds | Scaled E2 | E2 | E1 | E0 | Scaled E2 − E0 (95% interval) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.4403 | 94 | 9,868 | 151 | 59 | 0.36511 | 0.37786 | 0.37446 | 0.37293 | −0.00782 (−0.01220 to −0.00284) |
| 1 | 0.3670 | 93 | 9,253 | 130 | 59 | 0.41789 | 0.42227 | 0.42819 | 0.42902 | −0.01114 (−0.01394 to −0.00753) |
| 2 | 0.4352 | 93 | 9,608 | 151 | 59 | 0.41385 | 0.42419 | 0.42396 | 0.41973 | −0.00588 (−0.01044 to −0.00152) |
| 3 | 0.4395 | 93 | 9,511 | 151 | 59 | 0.40199 | 0.40968 | 0.41130 | 0.41101 | −0.00901 (−0.01272 to −0.00517) |
| 4 | 0.4859 | 93 | 9,680 | 151 | 59 | 0.38059 | 0.39128 | 0.39042 | 0.39041 | −0.00982 (−0.01424 to −0.00512) |

### Mean over the five folds

| Model | Cell-effect MAE |
| --- | --- |
| Scaled E2 | 0.39589 |
| E2 | 0.40506 |
| E1 tissue | 0.40566 |
| E0 (no cell difference) | 0.40462 |

| Comparison | Difference | 95% interval | Folds below zero |
| --- | --- | --- | --- |
| Scaled E2 − E0 | −0.00873 | −0.01024 to −0.00672 | 5 of 5 |
| Scaled E2 − E2 | −0.00917 | −0.01212 to −0.00662 | 5 of 5 |
| Scaled E2 − E1 | −0.00978 | −0.01162 to −0.00762 | 5 of 5 |
| E2 − E0 | +0.00044 | −0.00346 to +0.00523 | 2 of 5 |
| E1 − E0 | +0.00104 | −0.00016 to +0.00247 | 1 of 5 |

- **Does the gain survive comparison with E0?** Yes. The scaled E2 is below
  E0 in every fold and the pooled interval lies below zero. The gain is 2.2%
  of E0's error.
- **Is the magnitude exaggerated?** Yes, by the plan's criteria. λ is below
  one in every fold (0.37 to 0.49) and the scaled E2 is below the original E2
  in every fold.
- **Unscaled, E2 does not beat E0** on these rows either: +0.00044, interval
  through zero. The gain comes from the scaling.

### Coverage

47,920 of the 49,836 cohort rows are scored (96.2%), from all 466 donors. Every
fold scores all 59 compounds and 130 to 151 of the 214 drug-dose groups. The
rest are held-out rows of groups with fewer than 10 held-out cell models. The
fold values are therefore not comparable with the registered 0.377: they cover
fewer, larger groups.

### Ranks

In every scored held-out group of every fold (734 group checks) the rank
vector of the scaled prediction is identical to E2's, and the within-group
Spearman correlation of the scaled model equals E2's exactly (0.132 to 0.169
by fold, against 0.004 to 0.067 for E1). Scaling changed the size of the
predicted differences, not their order.

### Descriptive

- **All donors, in-sample.** λ fitted on all 466 donors is 0.4342 (95%
  donor-bootstrap interval 0.3405 to 0.5111). In-sample error is 0.36872 at
  that λ, 0.37677 at λ = 0 and 0.38056 at λ = 1. In-sample numbers are not
  evidence of a gain.
- **Sensitivity.** With the labels floored at 2⁻⁵ the fold values of λ are
  0.437, 0.367, 0.434, 0.434 and 0.484, scaled E2 − E0 is −0.00883 (−0.01033
  to −0.00681), and the verdict is the same.

Aggregates: [result.json](../experiments/gdsc2-e2-scale-dev-1/result.json) and
[comparison-table.md](../experiments/gdsc2-e2-scale-dev-1/comparison-table.md).
Each fold value was also recomputed with separate code that shares nothing
with the experiment module; the largest difference was 2×10⁻¹⁶.

## Frozen candidate

Because the gain met the plan's rule, the candidate is frozen in
[candidate.json](../experiments/gdsc2-e2-scale-dev-1/candidate.json):

| | |
| --- | --- |
| Candidate | `E2_scaled-gdsc2-dev-1` |
| λ | 0.4341666301573871, fitted once on all 466 donors |
| Base model | the E2 checkpoint of external test 1, unchanged |
| Candidate SHA-256 | `fca92c432b6ed74abe94b2cea49b5140032da49542aa803f1df99023bbdc4002` |
| Status | development candidate, not confirmed |

It is not part of the seven-drug partner bundle, which is unchanged.

## What would confirm it

The claim to test: *E2 scaled by λ = 0.434 predicts differences between cells
with lower error than predicting no difference.* A confirming test needs all
of the following.

1. **Outcomes QHL has never read.** Not GDSC2 8.5 (development data now) and
   not PRISM HTS002 (training data). The study is registered as reserved
   before any access and opened once, after a receipt of the predictions.
2. **Donors outside both sets.** Not among the 329 PRISM refit donors, and not
   among the 466 GDSC2 donors whose outcomes fitted λ. Donors of the 466 may be
   reported separately; they do not confirm anything.
3. **The same kind of rows.** Compounds verified by structure among those with
   an E2 model, at concentrations within 1.10-fold of one PRISM tested,
   pretreatment expression with verified gene identifiers, viability
   normalized within plate, at least 10 cell models from 10 donors per group.
4. **Nothing refitted.** λ and E2 are used as frozen. No multiplier is fitted
   on the new study.
5. **The same metric and a fixed rule.** Compound-macro cell-effect MAE,
   scaled E2 against E0 as the primary comparison, paired donor bootstrap;
   confirmed when the 95% interval lies below zero. Scaled E2 against E1 and
   against E2 are secondary.
6. **Enough rows.** Here each held-out fold of 93 or 94 donors and 59
   compounds (about 9,500 rows) had an interval below zero on its own, with
   half-widths of 0.003 to 0.005 against an effect of 0.009. A test with far
   fewer compounds needs many more donors; that scaling has not been computed.

Two routes meet these conditions.

- **An untouched public screen.** CTRPv2 is a candidate, not yet a choice. QHL
  has never opened it, and its suitability has not been checked: no metadata
  was read for this experiment. Its cell lines are likely to overlap heavily
  with PRISM and GDSC2, so the donor exclusion may leave few. As with external
  test 1, the cohort is built from metadata first; if too few donors remain
  outside both sets, that is the finding and the partner route is needed. A
  different assay may also need a different scale, which this test would
  show.
- **A blinded partner experiment.** The partner assays about 90 or more cell
  models from donors outside both sets, across as many of the 59 compounds as
  practical at PRISM-tested concentrations, with pretreatment expression. QHL
  sends predictions of scaled E2, E2, E1 and E0 with a receipt before any
  outcome is released. This is a new protocol beside the seven-drug partner
  study, not a change to its frozen bundle. Seven drugs alone are probably too
  few for an effect of this size.

## What was changed outside this experiment

- **Study registry.** A `fitting` event was recorded for GDSC2 8.5 at
  2026-12-03T05:01:47Z, before the first fit. The confirmation event of
  external test 1 is kept. The release's role is now `development`.
- **Registry test.** `tests/test_study_import.py` used to require that
  GDSC2 8.5 never be `development`. It now requires what that rule protected:
  one confirmation, recorded before any fitting.
- Nothing else of external test 1 changed: its plan, cohort, predictions,
  receipt, scorer and result have the same hashes, and
  `python src/external_test.py verify` still matches.

## Limits

- GDSC2 8.5 has been inspected. The hypothesis, the model and the plan were
  written after the registered result was read.
- λ was fitted and tested on GDSC2 cell lines in one laboratory and assay. A
  gain on held-out GDSC2 donors does not show that the multiplier carries
  over to another assay.
- The intervals hold λ fixed within a fold. The spread of λ across folds (0.37
  to 0.49) and the bootstrap interval of the all-donor fit show how well it
  is determined.
- One multiplier cannot correct an error that differs by drug or dose, and
  none was fitted per drug or dose.
- The gain is 2.2% of the error. Most of the difference between cells is
  still unpredicted.

## Commands

```bash
python src/e2_scale_experiment.py check
```

```bash
python tests/test_e2_scale_experiment.py
```

`run` needs the saved labels and refuses when a result exists. It was run
once, on 2026-12-03.
