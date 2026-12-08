# Helios drug-response pick benchmark (cell-pick-1)

**Research use only. Cell-line viability assay; not a treatment recommendation.**

Does a previously unseen cancer cell line's **pretreatment RNA** let Helios pick
**three of ten** known compounds (at a fixed dose) that produce a **stronger
measured response** than picking from the **compounds and dose alone**? Finding a
good set of three is the goal; there is no single "correct" drug.

This benchmark scores **cell-line viability** (PRISM HTS002 log2 fold change vs
DMSO). It is a different endpoint from the personalized-vaccine track; the two
are kept apart (see `experiments/cell-pick-1/vaccine-track-pretreatment-features.md`).

## Files

| File | What it is |
|---|---|
| `experiments/cell-pick-1/plan.json` | Pre-registration (decision, dose, endpoint, outcome-blind panels, splits, methods, controls, success rule) — committed before any fit. |
| `experiments/cell-pick-1/report.md` | Technical report + the three plain-English answers. |
| `experiments/cell-pick-1/research-summary.md` | Plain-language public summary. |
| `experiments/cell-pick-1/vaccine-track-pretreatment-features.md` | What pretreatment tumor features are paired with individually-measured recognition outcomes (vaccine track). |
| `experiments/cell-pick-1/workspace-comparison.json` | Committed synthetic coded example that drives the My-case "Drug-response picks (experimental)" panel. |
| `src/cell_pick.py` | Engine: encoder, representations, falsification controls, panels, scoring, checkpoint. |
| `tests/test_cell_pick.py` | Dependency-light regression tests (encoder, donor-leakage, retrieval fallback, panels, checkpoint). |

## Design (as pre-registered)

- **Fit on the 263 training donor groups only.** Score the 66 held-out
  `val_donor` groups. The frozen 0.3.0 checkpoints are **not** reused (they were
  refit on train+val_donor and would leak the scored cells).
- **Dose code 0 (~10 µM)** is the registered primary; lower codes are a
  sensitivity analysis.
- **Outcome-blind panels:** 20 seeded panels of 10 eligible compounds per cell;
  every method scores the same panels. Pick the 3 strongest predicted; score =
  mean measured log2 fold change of those 3 (lower = stronger).
- **Primary metric:** donor-macro mean-of-3; paired cluster bootstrap over the 66
  donor groups (1,000 draws, seed 1904), 95% percentile intervals.

## Methods

- **dose_median** — compound-and-dose median, cell-blind ("drug and dose alone").
- **tissue** — + OncoTree lineage (a cell descriptor, not the cell's own RNA).
- **expression** — screened-gene ridge with a gene×dose term (the primary
  cell-profile method).
- **factors** — PCA factors fit on training cells.
- **pathways** — MSigDB Hallmark (pinned) activity, with a **shuffled gene-set**
  control.
- **retrieval** — nearest training lines in factor space; support-weighted
  neighbour residuals; **fallback** to dose_median when support is weak.

## Falsification controls (on the expression model, swapped in at predict time)

- **constant profile** — every cell set to the training-cell mean (the X term
  collapses; prediction reverts toward cell-blind).
- **wrong-donor profile** — each cell given another same-lineage line's RNA.

The cell profile "helps" only if the real profile beats dose_median **and** beats
both controls (paired intervals below zero); pathways must also beat their
shuffled control.

## The encoder (`qhl-cell-encoder/1`)

A coded pretreatment profile becomes stable gene ids, aligned numeric expression
(log2(TPM+1), DepMap 24Q4), and an explicit **present** mask — so an **absent
gene** (present=False, NaN) and a **measured zero** (present=True, 0.0) survive
upload as different things. Normalization and PCA are fit on training donors only.

## Running it

```bash
# PRISM warehouse + DepMap expression live under .data-cache (git-ignored)
python src/cell_pick.py run --workers 4 --checkpoint   # fit on train, score val_donor, freeze + verify
python src/cell_pick.py run --dose-code 2              # a sensitivity dose
python src/cell_pick.py verify                         # reload the frozen decision in a fresh process
python src/cell_pick.py encoder-example               # one real profile encoded (absent vs measured-zero)
python tests/test_cell_pick.py                        # regression tests (no licensed data needed)

# the My-case experimental comparison in the app
python src/workspace.py --work-dir /tmp/ws serve --port 8765   # "My case" -> Drug-response picks (experimental)
```

## Headline (development, dose code 0, 66 donor groups, 684 compounds, 1,340 panels)

| Method | mean measured log2FC of 3 picks | vs drug-and-dose (95% CI) |
|---|---|---|
| oracle | −4.99 | — |
| drug & dose alone | −4.75 | — |
| expression (cell RNA) | −4.76 | −0.003 [−0.011, +0.006] |
| random pick | −2.38 | — |

At the registered primary dose the cell's RNA did **not** beat drug-and-dose, and
did not beat the constant- or wrong-donor-profile controls — at ~10 µM the
decision saturates (99.9% of three-pick sets already contain an active compound).

**The answer is dose-dependent.** The registered sensitivity doses reveal a
window: at a **non-saturating dose (code 2, ~0.625 µM)** the line's own RNA *does*
help — expression vs drug-and-dose −0.0070 [−0.0126, −0.0012], beating **both**
falsification controls, with pathways beating their shuffled control; at the
lowest dose (code 4, ~0.039 µM) the benefit disappears (too little is killable).
The code-2 gain is small (~4% of the drug-and-dose→oracle gap) and on development
data — a **lead to confirm** on an independent cohort, not a demonstrated benefit.
The cell-profile ranking ships only as a clearly labelled experimental view. See
`report.md` (Dose sensitivity).

## cell-pick-2: a runnable export, and how far the dose-2 lead really goes

The middle-dose model is now **exportable and exactly reproducible**. `src/cell_pick.py`
writes a dose-independent bundle (per-compound E2 weights, preprocessing, stable
gene/compound ids, units, per-code doses, SHA-256 hashes) for all **688** eligible
compounds; `src/cell_pick_reproduce.py` reloads it in a process that imports no
training code and reads no outcomes, reads a held-out profile and ten compounds
from files, and reproduces every prediction (max |Δ| ≤ 1.8e-15) and all three
picks (0 shortlist mismatches) at doses 0, 2 and 4. A 1e-9 ranking grid makes the
picks machine-independent. "My case" serves the comparison through this same
predictor. See `experiments/cell-pick-2/`.

Three honest follow-ups temper the dose-2 lead:

- **Matched across doses (post hoc).** On identical donors and panels at all three
  doses (667 compounds, 66 donor groups), the middle dose is **not** significantly
  better than either neighbour: dose2−dose0 = +0.004 [−0.014, +0.021], dose2−dose4
  = −0.010 [−0.021, +0.0004], neither excluding zero (Bonferroni-adjusted). Dose 0's
  larger magnitude is moot — its active-pick fraction is saturated at 0.999.
- **Replicate repeatability.** Rescoring the fixed picks on independent replicate
  wells (PRISM replicate-level release), the advantage is below its own measurement
  noise: one replicate draw −0.0104 [−0.017, −0.004] (below zero), the other −0.0008
  [−0.007, +0.005] (not). 695/1,340 panels have sufficient repeats.
- **Leverage & wrong-donor.** The −0.0070 dose-2 advantage never flips sign under
  leave-one-donor-out or leave-one-drug-out (top drug ≈23% of the gain); the
  corrected wrong-donor control (64 genuine same-lineage/different-donor swaps, only
  2 singleton-pooled) still favours the real profile, −0.0092 [−0.0159, −0.0032].

**Bottom line:** the cell-RNA gain is robust in composition but at the edge of
measurement noise and not distinct across doses — a lead to confirm blind. The
pre-specified smallest worthwhile improvement is **0.02 log2FC** (≈3× replicate
noise) or **+5 pp** active-pick fraction, needing ~6 genuinely new donors (~21 at
0.01). No untouched public cohort qualifies here; the test is a sealed-outcome
partner cohort (`experiments/cell-pick-2/feasibility.md`). Production default
unchanged pending independent evidence.

## cell-pick-3: does learning which measurements repeat help pick better compounds?

Pre-registered in `experiments/cell-pick-3/plan.json` before fitting. On the
already-open PRISM HTS002 + DepMap development data, one CPU challenger was trained
against two frozen comparators (drug-and-dose and the existing RNA model), all
sharing the same held-out donor-grouped split, the same 10-compound panels and the
same 3-test budget.

**The challenger** starts from each compound's usual effect at the dose, adds the
frozen RNA correction, and **shrinks that correction by a per-compound reliability
λ ∈ [0,1]** — a one-way ICC(1) estimated from agreement between *training* replicate
wells only (λ→0 when the measurements do not repeat). The λ==1 ablation is exactly
the existing RNA model, so (challenger − RNA) isolates the contribution of
repeatability. λ is estimated fold-only and is stable across inner training halves
(r=0.89).

**Result (dose 2, held-out):** the RNA correction gives a small real edge over
drug-and-dose (−0.0070 log2FC, interval below zero), but shrinking it by
repeatability makes it slightly *worse* (challenger − RNA = +0.0024, interval spans
zero) because most compounds have low cross-cell ICC (median λ=0.155). The
challenger−RNA difference **flips sign** across two disjoint replicate draws, so it
does not repeat. A one-reveal active-learning replay likewise finds that **seeing
the first result does not improve the remaining two choices** (+0.0010, interval
spans zero). Inconclusive is a completed experiment: on this development data,
repeatability does not help Helios pick better compounds.

**Abstention fix:** the My-case predictor now never invents a personalized pick —
unsupported compounds are never substituted into a short shortlist (the method
abstains), and a profile sharing no genes with a compound's model falls back to
drug-and-dose instead of a median-imputed "personalized" value.

**External test:** Beat AML is the strongest external candidate so far (genuinely
new primary-AML donors + per-donor pretreatment RNA + a kinase-heavy panel
overlapping PRISM), but a domain-shift transfer test, not a like-for-like
replication; metadata-only audit (outcomes unread) in
`experiments/cell-pick-3/beataml-feasibility.md`. Production default unchanged
pending independent evidence.
