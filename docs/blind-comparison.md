# blind-comparison-1: frozen QHL against CellGemma on a study neither was scored on here

**Question.** For the same drug, dose and 24-hour exposure, how close is each
model to the measured change in cycling fraction, and can it order two cell
lines that respond differently?

This page says how the comparison is built, what is locked, and how to
reproduce each step. Every number is generated into
[`experiments/blind-comparison-1/summary.md`](../experiments/blind-comparison-1/summary.md)
from the committed records. Research use only; nothing here is a treatment
recommendation.

**State.** Not scored; outcomes are sealed. The panel (318 cases) is fixed
and QHL's predictions are locked. **The pre-registered conversion from
expression to cycling fraction failed its development check, and a
separately versioned three-number conversion then missed the same bar on
fresh Tahoe wells** (error ratio 0.517 against 0.5), so CellGemma has no
cycling-fraction prediction to score. CellGemma has not
been run, no GPU has been rented, and no MIX-Seq expression value has been
read. What is missing, exactly, is listed at the end of the summary.

## Order of work, and what each step may read

| Step | Command | Reads | Writes |
| --- | --- | --- | --- |
| 1. Plan | – | nothing | `plan.json`, committed before any response was read |
| 2. Panel | `python src/blind_compare.py panel` | MIX-Seq metadata only: README, supplementary tables, `classifications.csv` and `genes.tsv` of each archive, by byte range | `panel.json` (cases, rule, exposure audit, sha256 of the case list) |
| 3. Conversion check | `python src/blind_compare.py conversion-stream` then `conversion-fit` (and `conversion-diagnose`, post hoc) | Tahoe-100M development wells of cycle-response-1 | `conversion.json` (pass or fail; frozen), `conversion-diagnostics.json` |
| 4. QHL | `python src/blind_compare.py qhl` | the frozen checkpoint (digest verified), DepMap 24Q4 profiles | `predictions-qhl.json`, `predictions-zero-change.json` |
| 5. CellGemma inputs | `python src/blind_compare.py cellgemma-inputs` | the release's small files, DepMap 24Q4 profiles | `cellgemma-inputs.json` (pins, prompt hash), `predictions-cellgemma-reference-only.json`; prompts stay local |
| 6. Lock | `python src/blind_compare.py lock` | the files above | `lock.json`; pushed, so the push is the public timestamp |
| 7. CellGemma generation (GPU) | `python cellgemma_run.py …` on a rented GPU | the locked prompts and the pinned weights | `generations.jsonl` (text only) |
| 8. CellGemma predictions | `python src/blind_compare.py cellgemma-import generations.jsonl`, then `lock` again | the generations, the decoder, the frozen conversion | `predictions-cellgemma.json`; the lock becomes complete and is pushed |
| 9. Score, once | `python src/blind_compare.py score` | **the MIX-Seq expression matrices, for the first time** | `result.json`, `result-table.csv` |

`score` refuses to run until the lock holds all four prediction files, and
refuses to run twice. `open_matrix` in `src/blind_mixseq.py` is the only
function that fetches an expression matrix, and it checks the lock itself.

## What is compared

- **QHL**: the frozen `cycle-response-1` checkpoint through `predict_one`,
  unchanged. Its selected model is the average change at each dose, so it
  gives the same number to every drug and cell line at one dose. It abstains
  by its frozen rule (dose outside 0.05 to 5 µM, no similar training drug,
  cell profile far from training), and each abstention carries its reason.
- **CellGemma + conversion**: `google/cellgemma-e4b` at a pinned revision,
  with its `tahoe` decoder. It returns expression, so a conversion to a
  cycling-fraction change follows (below).
- **CellGemma reference only + conversion** (control): the same conversion
  applied to CellGemma's reference prediction (baseline plus the decoder's
  mean shift) with no generated genes. It shows what the conversion returns
  before the language model contributes.
- **Zero change**: 0 for every case.

Both systems get only what exists before treatment: drug name and structure,
dose, the 24-hour exposure, and the cell line's untreated DepMap 24Q4
profile. No MIX-Seq cell is an input to either. CellGemma's `Source:` line is
built from that DepMap profile over the decoder's genes, scaled to the
library total its own control profiles have (1,543) and ranked as in the
model card. That is a bulk profile where the card uses single-cell controls;
it is a limit of the comparison, not a tuned choice.

## The outcome

100 × (cycling fraction of the cell line in the treated arm − the same in the
DMSO arm of the same experiment), in percentage points (pp). A cell is
cycling when the frozen rule of `tahoe-cell-state-1` scores it S or G2/M;
control genes are the frozen ones, matched to MIX-Seq by symbol. A case
measured in more than one experiment takes the mean of its experiments.

## The conversion and its check

CellGemma's output is a predicted expression profile. Two candidate
conversions to a change in cycling fraction were written into the plan before
fitting: one on the log-scale signature score, one on the relative abundance
of the S and G2/M genes. Each is a straight line with two numbers. They are
fitted and checked on Tahoe-100M development wells only, out of fold over
QHL's five development scaffold folds. A conversion is used only if its
out-of-fold Pearson correlation is at least 0.8 and its out-of-fold error is
at most half the error of predicting zero.

**Outcome: failed.** The better candidate (the log-scale score) reached an
out-of-fold correlation of 0.80, which passes, and an out-of-fold error of
2.18 pp against an allowed 1.86 pp, which does not. No conversion is frozen.

Looked at afterwards, on the same development rows and used for nothing: the
changes in these Tahoe wells are small (predicting zero is off by 3.72 pp on
average), and counting noise alone would leave a perfect conversion 1.34 pp
off, so the bar left little room. On rows that change by at least 5 pp the
failed conversion's error is 0.42 of the zero-change error, and 99.2% of all
rows are within 10 pp. A three-number variant (separate S and G2/M slopes)
reaches 1.92 pp, which also misses the bar. These numbers are in
`conversion-diagnostics.json`, marked post hoc. Whether to amend the
pre-registration (a revised conversion, a pass bar that accounts for counting
noise, and a check on development wells not yet used) is a decision for the
study owner; it has not been made here, and the lock would record it.

## Conversion check 2: within Tahoe, separately versioned

Check 1 and its records (`conversion.json`, `conversion-diagnostics.json`,
`lock.json`) are kept as they are. Check 2 lives in
`experiments/blind-comparison-1/conversion-check-2/` and in
`src/blind_conversion_check2.py`, so the scorer file hashed in the lock is
not changed.

- **Conversion:** three numbers (intercept, a slope on the S score change, a
  slope on the G2/M score change), fitted by least squares on the 2,378
  development rows check 1 already inspected, and on nothing else. This form
  was picked after check 1 failed, which is why it is checked on rows not
  yet seen.
- **Fresh wells, chosen from metadata:** per plate, in a fixed hash order,
  the first 6 development treated wells that check 1 did not use, whose drug
  and scaffold group check 1 did not use, with no drug twice. That gives 84
  wells, 84 drugs and 78 scaffold groups, none shared with check 1. Doses:
  27 at 0.05 µM, 24 at 0.5 µM, 33 at 5 µM.
- **What is shared, and why this is only a within-Tahoe check:** all 14
  plates, the same 29 development cell lines (29 donors) and the same 28
  vehicle wells. The vehicle pools' cycling fractions were already inspected
  in check 1, and every fresh row on a plate and line shares that pool.
  Passing says the conversion carries to new drugs in the same experiment,
  not to a new study, assay or cell population.
- **Order:** coefficients, well list, code and scoring rule were committed
  and pushed before any fresh well was streamed. The stream refuses to start
  otherwise, and the scorer runs once.
- **Rule, unchanged from check 1:** Pearson ≥ 0.80 and mean absolute error
  ≤ half the zero-change error, on the point estimates over all fresh rows.
  Both errors, their ratio and the correlation are reported with 95%
  intervals from a two-way cluster bootstrap over drugs and cell lines.
- **Consequence:** if it misses, the result is recorded, no conversion is
  used and MIX-Seq stays sealed. If it passes, an eight-case GPU timing run
  is proposed for approval; nothing is rented without it, and MIX-Seq stays
  sealed until the lock is complete.

**Outcome: missed, narrowly.** Scored once on 2,320 fresh rows (82 wells,
82 drugs, 76 scaffold groups; two selected wells had no cell line with 100
cells). The correlation passes: 0.870 (95% interval 0.821 to 0.908). The
error does not: 2.09 pp (1.82 to 2.37) against an allowed 2.02 pp, which is
half the zero-change error of 4.03 pp (3.42 to 4.68). The ratio is 0.517
(0.456 to 0.589); 29% of bootstrap draws pass both criteria. Counting noise
alone would leave a perfect conversion 1.34 pp off on these rows. Under the
plan no conversion is used, MIX-Seq stays sealed and CellGemma is not run.
The record is `conversion-check-2/result.json`.

## Scoring, fixed before unblinding

- **Table**: one row per case with drug, dose, cell line, both predictions,
  the measured change and both absolute errors, in pp.
- **Error**: mean absolute error on the cases both models answered (case mean
  and mean of per-drug means), with zero change and the control on the same
  cases.
- **Tolerance**: share of cases within 10 pp. Ten is the largest counting
  standard deviation the 50-cell rule allows.
- **Answered**: share of all eligible cases each model answered.
- **Pairs**: all pairs of cell lines given the same drug at the same dose in
  the same experiment. A pair "responds differently" when its measured
  difference is at least twice its counting standard error. For those:
  correct, wrong, tied (predictions within 0.01 pp) and not answered, each
  shown.
- **Uncertainty**: paired differences in error (QHL − CellGemma, each −
  zero change) with a 95% interval from a two-way cluster bootstrap over
  drugs and cell lines, 2,000 draws.
- **Subsets**: each exposure stratum, the cases with at least 100 cells in
  every arm, and each drug.

## Running CellGemma (needs a GPU; not run, and not useful until a conversion passes)

CellGemma has 7.7 billion parameters, 15.5 GB of weights in bfloat16. It does
not fit the 4-CPU, 15 GB machine this work runs on. **No GPU has been rented.**
The steps, for when one is approved:

1. A pod with one GPU of 24 GB or more (48 GB leaves room for three samples
   of the longest outputs), 40 GB of disk, a PyTorch image with CUDA.
2. Copy `src/cellgemma_run.py`, `experiments/blind-comparison-1/cellgemma-inputs.json`
   and the local `cellgemma-prompts.jsonl` to the pod. The runner checks the
   prompt file against the locked sha256 and every weight file against its
   pinned sha256 before generating.
3. Install and time eight cases first:

```bash
pip install "transformers>=5.18" accelerate huggingface_hub
```

```bash
python cellgemma_run.py --prompts cellgemma-prompts.jsonl --pins cellgemma-inputs.json --out generations.jsonl --limit 8 --usd-per-hour PRICE
```

4. The runner prints measured tokens per second and a projection for the
   rest. If that is acceptable, run the same command without `--limit`; it
   resumes after the last case written.
5. Bring `generations.jsonl` back, then steps 8 and 9 of the table above.

The pod holds no outcome: only prompts go in and only generated text comes out.

## Partner-held data

The same case-list and prediction formats apply to a dataset a partner holds.
The data holder acknowledges the sha256 of each prediction file before
releasing outcomes. Templates and the order of work:
[`experiments/blind-comparison-1/partner/`](../experiments/blind-comparison-1/partner/README.md).

## Sealed and untouched

sci-Plex 3 and CTRPv2 were not downloaded, opened or read. QHL's frozen
checkpoint, plan and splits are unchanged, and its reserved test was not
rescored. Nothing here refits QHL's response model.

## Tests

`python tests/test_blind_compare.py` runs on synthetic data only: the
cycling measurement on a made-up count matrix, the error and pair metrics
with ties and abstentions, the bootstrap, the conversion check, CellGemma's
prompt and decoding path, the lock refusal, and the consistency of the
committed panel, plan, lock and summary.
