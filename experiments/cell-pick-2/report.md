# cell-pick-2 — a reproducible middle-dose model, and how far the benefit really goes

_Research use only. Nothing here is a treatment recommendation. Development data (PRISM Repurposing 19Q4 secondary HTS002; the val_donor slice was inspected by earlier experiments). The production default is unchanged pending independent evidence. Builds on `experiments/cell-pick-1/` (commit d49cfba)._

## The three plain answers

**1. Can another lab reproduce the three picks from an upload? — Yes, exactly.**
A fresh Python process that imports **no training code and reads no outcomes** (`src/cell_pick_reproduce.py`, run with `python -I`) loads the exported bundle, reads a held-out profile and ten compound ids **from files**, and re-derives every prediction and the three picks. Across **every** eligible saved panel at all three doses the largest numerical difference from the original run is ≤ **1.8×10⁻¹⁵** and the number of shortlist mismatches is **0** (dose 0: 11,529 pairs; dose 2 and dose 4 likewise; `imports: []`). A 1e-9 ranking grid makes the picks identical on any machine.

**2. How large and repeatable is the benefit of using the right cell? — Small, and at the edge of the noise.**
At the middle dose the cell-RNA shortlist beats the drug-and-dose baseline by **−0.0070 log2FC** (donor-macro mean of the 3 picks; lower = stronger kill). That gain **survives** leverage checks (no single donor or drug flips it) and the **corrected** wrong-donor control (**−0.0092** [−0.0159, −0.0032] on genuinely different-donor swaps). But it is **smaller than replicate measurement noise**: the same fixed picks rescored on two disjoint replicate wells give **−0.0104** (below zero) and **−0.0008** (not), and on matched donors the middle dose is **not** statistically distinguishable from either neighbouring dose. It is a lead, not a demonstrated repeatable benefit.

**3. What can we now test blind? — A partner viability cohort of genuinely new donors.**
No untouched public cohort with new donors + pretreatment RNA + PRISM-compound overlap is available here (CTRPv2 is sealed and donor-overlapping; GDSC2 is already used; PRISM-primary is the same panel). The blind test is a partner cohort of **~6 new donors** (at an MCID of 0.02 log2FC; ~21 at 0.01) carrying pretreatment RNA and ≥10 supported compounds at a 5-day dose near code 2 (~0.625 µM), with picks frozen before any reveal. The **smallest improvement worth measuring RNA for is 0.02 log2FC** (≈ 3× the replicate-noise floor) or **+5 percentage points** in the active-pick fraction.

---

## Part 1 — the model a researcher can run

**Export.** `src/cell_pick.py build_bundle` writes a dose-independent bundle: per-compound screened-gene weights (`w_X`, `w_Xz`), standardization (`x_mu`/`x_sd`/`x_med`), column means, `z` parameters, `dose_median[code]` and `code_to_dose[code]`, plus `gene_ids` (19,193 protein-coding genes, `SYMBOL (ENTREZ)`), compound ids (`broad_id`), units (`log2(TPM+1)`), the encoder version (`qhl-cell-encoder/1`), and SHA-256 hashes of the arrays and gene ids. It is fit on the **263 train donor groups only** (the 329-donor checkpoints are leaky and were not used).

**Coverage.** Eligibility is dose-specific (a compound with no eval cell at a given dose was dropped from that dose's run), so the first build covered only the 684 compounds eligible at dose 0 and could not reproduce the 2–4 extra compounds that appear in dose-2/dose-4 panels. Because the E2 fit pools all doses, the bundle now serializes a model for **every compound eligible at any dose (688)**, and `code_to_dose` falls back to the deterministic per-code µM, so the export predicts at any supported dose with no gaps.

**Determinism.** Ranking quantizes predictions to 1e-9 before sorting (ties below measurable resolution broken by panel position), so the three picks are identical in the training run, the exported bundle, and any other machine's arithmetic. The checkpoint writer now records the run's actual dose code (previously hard-coded).

**Reproduction receipts** (`.data-cache/cell-pick-1/**/reproduction-receipt.json`):

| dose | µM | pairs compared | max |Δ prediction| | shortlist mismatches | near-ties <1e-9 | reproduced |
|---|---|---|---|---|---|---|
| 0 | 10 | 11,529 | 1.8e-15 | 0 | 0 | yes |
| 2 | 0.625 | 11,499 | 8.9e-16 | 0 | 0 | yes |
| 4 | 0.039 | 11,499 | 8.9e-16 | 0 | 0 | yes |

**My case.** `workspace.cell_pick_comparison()` builds the two-column comparison through the **same** predictor (`cell_pick_predict.predict_profile`) from the exported bundle at the middle dose (example: ACH-000182, one substitution), falling back to the committed example only on a fresh checkout. Edge cases are covered by the test suite: missing genes (imputed to the training median and counted), unfamiliar compounds (reported unsupported), unsupported doses (NaN → unsupported), measured-zero vs absent, hash tamper, and a clean-install path needing only numpy + stdlib. **27/27 tests pass.**

## Part 2 — does the middle dose really differ? (POST HOC)

This contrast was **not** in the cell-pick-1 pre-registration; it is reported post hoc with paired donor-group bootstrap and a Bonferroni adjustment for the two comparisons. Restricting to (cell, compound) pairs measured at **all three doses** gives one matched pool — **3,560 pairs, 667 compounds, 67 cells, 66 donor groups, 1,340 panels** — and one set of panels scored identically at each dose. The matching costs only ~17–19 compounds (684/686/685 → 667) and keeps **all** 66 donor groups.

| dose | µM | mean-of-3 (expression) | mean-of-3 (drug+dose) | RNA advantage | active-pick fraction (expr / base) | panels: gained / lost a hit |
|---|---|---|---|---|---|---|
| 0 | 10 | −4.555 | −4.541 | −0.0145 | 0.999 / 0.999 | 0 / 0 |
| 2 | 0.625 | −1.527 | −1.516 | −0.0104 | 0.823 / 0.822 | 2 / 1 (net +1) |
| 4 | 0.039 | −0.448 | −0.448 | +0.00002 | 0.466 / 0.466 | 2 / 2 (net 0) |

Paired contrasts (negative ⇒ advantage larger at the middle dose): **dose2 − dose0 = +0.0041** [95% −0.0135, +0.0215]; **dose2 − dose4 = −0.0104** [95% −0.0209, +0.0004; Bonferroni −0.0221, +0.0019]. **Neither excludes zero**, before or after adjustment. Dose 0's larger magnitude is meaningless — at 10 µM the active-pick fraction is saturated at 0.999, so there is nothing for the RNA to improve. **On matched donors the middle dose is not a distinct window.**

## Part 3 — does the gain survive scrutiny?

**Replicate rescoring (selections fixed; measured score rescored on independent wells).** The per-replicate wells live in `.data-cache/prism-19q4-replicate` (Figshare 9393293 v4), not in the collapsed warehouse. Of 11,526 dose-2 (cell, compound) pairs, **9,158 (79%)** have ≥2 wells; **695 of 1,340** panels have every pick of both methods measured on ≥2 wells. Rescoring the fixed picks on two **disjoint** wells: draw 1 = **−0.0104** [−0.017, −0.004] (below zero), draw 2 = **−0.0008** [−0.007, +0.005] (**not** below zero). **The advantage does not reliably repeat across replicate wells** — it sits at the level of measurement noise.

**Leverage.** Full dose-2 advantage **−0.0070** (66 donors, 686 drugs). Leave-one-donor-out stays in [−0.0079, −0.0060]; leave-one-drug-out stays in [−0.0082, −0.0054]; **neither ever flips sign**. The single most influential drug accounts for ~**23%** of the gain — not most of it.

**Wrong-donor control audit.** The pre-registered control's Sattolo shuffle pools singleton lineages into a cross-lineage swap. Here only **2 of 67** eval cells were singleton-pooled; **64** received a genuinely different donor of the **same** lineage. On that genuine subset the real profile still beats the wrong-donor profile: **−0.0092** [−0.0159, −0.0032] (full control −0.00995). The control is valid — the earlier result was not an artifact of singleton pooling.

**Net:** the middle-dose advantage is robust to *which* donors and drugs are in the sample and to the corrected wrong-donor control, but it is **not** robust to independent replicate measurement and **not** distinguishable across doses. Robust in composition, fragile in magnitude.

## Part 4 — the independent test (metadata only)

Full feasibility in `feasibility.md` / `feasibility.json`. Summary: no untouched public cohort with **genuinely new donors** + pretreatment RNA + PRISM-compound overlap + a 5-day-comparable dose is reachable here (CTRPv2 sealed, donor-overlapping, metadata source 301-redirects; GDSC2 already used; PRISM-primary is the same panel). The deliverable is a two-phase partner request (pattern of `helios-cohort-1`) plus a **pre-specified MCID of 0.02 log2FC advantage** (or +5 pp active-pick fraction), needing **~6 new donors** at that MCID (~21 at 0.01). Reserved outcomes stay sealed; paid compute stays on hold.

## Reproduce

```bash
.venv/bin/python src/cell_pick.py run --dose-code 0 --reproduce   # build bundle + fresh-process receipt
.venv/bin/python src/cell_pick_reproduce.py --bundle .data-cache/cell-pick-1/bundle \
    --run-dir .data-cache/cell-pick-1 --dose-code 0               # standalone reproduction
.venv/bin/python src/cell_pick_dose.py                            # Part 2 (post hoc matched contrast)
.venv/bin/python src/cell_pick_scrutiny.py                        # Part 3 (replicate / leverage / wrong-donor)
.venv/bin/python -m unittest tests.test_cell_pick                 # 27 tests
```

Prompts are kept out of Git; licensed data lives under `.data-cache/` (git-ignored) and is never committed.
