# cell-pick-3 — does learning which measurements repeat help Helios pick better compounds?

_Research use only. Nothing here is a treatment recommendation. Development data (PRISM Repurposing 19Q4 secondary HTS002 + DepMap 24Q4). The production default is unchanged pending independent evidence. Pre-registered in `plan.json` before fitting. Builds on `cell-pick-1`/`cell-pick-2`._

## The one-line answer

**Repeatability weighting did not give a lab better picks.** On the held-out cancer cell lines, the existing RNA correction gives a small, real edge over drug-and-dose (−0.0070 log2FC); **shrinking that correction by how well each compound's training measurements repeat makes it slightly *worse*, and the difference does not survive independent replicate wells.** An inconclusive-but-clean negative — a completed experiment.

## The decision table (dose code 2, ~0.625 µM; held-out val_donor; 66 donor groups, 1,340 panels, 3-of-10 budget)

| method | how it picks | mean measured log2FC of the 3 picks (lower = better) | advantage vs drug-and-dose (95% donor bootstrap) | advantage vs RNA = the repeatability contribution | did it repeat on independent replicate wells? |
|---|---|---|---|---|---|
| **drug & dose** (frozen) | compound's usual effect at the dose | **−1.4823** | — | — | — |
| **RNA** (frozen, existing) | + correction from the cell's RNA | **−1.4893** | **−0.0070** [−0.0126, −0.0012] ✓ below zero | — | directional only: draw 1 −0.0104 ✓, draw 2 −0.0120 ✗ |
| **challenger** (new) | + RNA correction **shrunk by per-compound replicate reliability** | **−1.4869** | −0.0046 [−0.0101, +0.0004] ✗ | **+0.0024** [−0.0013, +0.0059] ✗ not below zero | **no** — challenger−RNA flips sign across draws (+0.0043, −0.0097), neither excludes zero |

**Reading:** the challenger lands *between* drug-and-dose and the RNA model. Weighting by repeatability pulled the correction back toward the baseline (median reliability λ = 0.155 — most compounds have little reproducible cross-cell signal), removing some of the RNA model's small benefit rather than adding to it. The repeatability contribution (challenger − RNA = **+0.0024**, i.e. slightly worse) has a 95% interval spanning zero and **flips sign** between two disjoint replicate draws, so it is noise.

- **Active-pick fraction** (≥1 pick with measured ≤ −1.0 log2FC): drug-and-dose 0.809, RNA 0.810, challenger 0.810 — unchanged.
- **Where the challenger changed picks vs RNA:** 190 / 1,340 panels differ, but **0 gained and 0 lost** an active pick (net 0). Vs drug-and-dose: 96 panels differ, +2 / −1 active (net +1).
- **Abstentions:** 0 — the benchmark panels are all-eligible by construction. The My-case path *does* abstain (see "Abstention fix" below); that policy is active, it simply never triggers on these panels.
- **Reliability is itself trustworthy:** λ is stable across two inner training-donor halves (Pearson r = 0.89, sign concordance 0.78) and estimated from training replicate wells only — 657 / 686 compounds estimable, 29 shrunk fully to λ = 0 for want of training replicates. So the negative result is not because λ is noise; it is that down-weighting an already-tiny correction by reliability does not improve 3-of-10 picks.

Dose code 0 (~10 µM) is saturated (active-pick fraction 0.999 for every method); reported in `result-dose0.json` for completeness.

## Active-learning replay (retrospective, budget 3) — does seeing the first result help?

Every arm spends the same 3 measurements and shares the same first pick (the RNA top-1); they differ only in how the remaining two are chosen, so any difference is attributable to using the first result.

| arm | the remaining two picks | mean-of-3 log2FC | vs static |
|---|---|---|---|
| **static (RNA)** | RNA next-2 (ignore the reveal) | −1.4893 | — |
| **adaptive (model)** | reveal pick-1, then trust RNA for the rest only if its predicted direction was right on the revealed pick, else fall back to drug-and-dose | −1.4883 | **+0.0010** [−0.0027, +0.0046] ✗ |
| **simple adaptive** | drug-and-dose next-2 | −1.4833 | (−0.0060 vs static) |

**Seeing the first result does not improve the remaining two choices** (adaptive − static = +0.0010, interval includes zero; the one-observation gate trusted RNA on 746 / 1,340 panels). A first, more aggressive online estimator (rescaling the remaining corrections by the revealed residual) was *much* worse and was discarded as pathological, not reported as the method — the gate above is the fair test.

## Abstention fix (My case) — never invent a personalized pick

Two gaps in the portable predictor were closed before fitting (committed first, `tests` 30→34):
- **Unsupported compounds** (not in the model, or not tested at the dose) are **never substituted in** to fill a short shortlist. With fewer than three supported compounds the shortlist is simply shorter (`abstained = true`, `n_picks_returned` reported) instead of ranking an `inf` placeholder.
- A profile that **matches none of a compound's model genes** can no longer emit a median-imputed "personalized" value: the prediction falls back to drug-and-dose, so a profile sharing no genes with the model yields cell picks **identical** to drug-and-dose (`cell_profile_personalized = false`) — never an invented pick.
- Inert on real profiles: the frozen bundle still reproduces exactly (dose 0 max |Δ| 1.8×10⁻¹⁵, dose 2 8.9×10⁻¹⁶, 0 shortlist mismatches, `imports: []`).

## Reproduction

```bash
python src/cell_pick_repeatability.py --dose-code 2            # fit lambda, score the 3 methods
python src/cell_pick_repeatability.py --rescore --dose-code 2  # rescore frozen picks on replicate wells
python src/cell_pick_repeatability.py --replay  --dose-code 2  # one-reveal active-learning replay
python -I src/cell_pick_repeatability_reproduce.py \
    --bundle .data-cache/cell-pick-1/bundle --run-dir .data-cache/cell-pick-1/dose-2 \
    --lambda-table experiments/cell-pick-3/lambda-table-dose2.json \
    --picks experiments/cell-pick-3/challenger-picks-dose2.json --dose-code 2   # fresh-process picks: 0/1340 mismatch, imports []
python -m unittest tests.test_cell_pick                        # 34 tests
```

The challenger's three picks reproduce in a process that **imports no training code and reads no outcome** (0 / 1,340 shortlist mismatches, `imports: []`), from the exported bundle + the committed per-compound reliability table + the held-out profiles.

## The required answers

**Which method gave a lab better choices for the same three tests?** The existing RNA model, by a hair (−0.0070 log2FC over drug-and-dose). The repeatability-weighted challenger was **not** better than the RNA model (−0.0024 worse, interval spans zero).

**By how much?** The RNA edge is ~0.007 log2FC (≈0.5% extra viability drop) — below the 0.02 MCID. The repeatability contribution is +0.0024 log2FC (slightly harmful) and not distinguishable from zero.

**Did the advantage repeat?** No. The challenger−RNA difference flips sign across two disjoint replicate draws; the RNA−baseline edge repeats only directionally (one draw below zero, one not), consistent with cell-pick-2. **Inconclusive is a completed experiment: on this development data, using repeatability does not help Helios pick better compounds.**

## External test

Beat AML is the strongest external candidate yet (genuinely new primary-AML donors + per-donor pretreatment RNA + a kinase-heavy inhibitor panel overlapping PRISM) — but a **domain-shift transfer test**, not a like-for-like replication. Full audit (metadata only, outcomes unread) in `beataml-feasibility.md` / `.json`. Sealed studies stay sealed; paid compute on hold.
