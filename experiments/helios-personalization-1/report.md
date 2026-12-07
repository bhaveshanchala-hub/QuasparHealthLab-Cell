# helios-personalization-1 — when is personalization possible, and does the cell-aware model use it?

_Research use only. Nothing here is a treatment recommendation. Tahoe-100M is a **development** benchmark already opened in earlier QHL work, so every number here is development evidence, not an independent confirmation (that is what `experiments/helios-cohort-1/` prepares). The analysis rule was registered and committed in `plan.md` **before** this result was computed; see `plan_sha256` below._

## The one question, fixed before computing
For the **same gene, dose, exposure and candidate panel**, how often does **changing the cell line change the winning compound by enough that independent repeat wells would agree the change is real** — and when it does, does knowing the cell let the model pick better than ignoring it?

- **Plan SHA-256 (registered before compute):** `9ad72ea73ecd3a5e01699cc15e1691494d2ccb09ef090f2f9e42ac583daacf48`
- **Effect unit:** difference in log2(1 + counts per 10,000), treated minus plate vehicle mean
- **Direction (primary):** decrease (winner = strongest signed effect)
- **Constants:** PANEL=10, PICKS=3, Z_REP=1.0 replicate-SD units, MIN_LINES=10, BOOTSTRAP=2000, SEED=20261207, gene_stride=1

## Coverage and the replicate-noise scale (disclosed, not assumed)
The reproducibility gate is calibrated on the subset of (line, compound, dose) conditions that have independent repeat plates — the only place well-to-well noise can be measured directly.

- **n_conditions:** 24329
- **n_multi_plate_conditions:** 3065
- **replicate_sd_median_over_genes:** 0.06668248772621155
- **s_g_global_fill:** 0.06668248772621155

## 1. Does the winning compound change across cell lines? (noise-**threshold** result)
Panels are cut from the measured per-plate data **outcome-blind** (compounds sorted lexicographically, consecutive non-overlapping tens), so the rule cannot stack winners. For each panel×gene, over its eligible lines, we count how often the measured winner changes at all, and how often that change survives a **noise threshold**: the winner's margin to the runner-up must exceed `Z_REP·s_g`, where `s_g` is a single pooled per-gene replicate SD (0.0667) estimated from the ≥2-plate conditions. This is a threshold on a model of the noise, **not** a direct test that independent plates agree — see §1b for that.

| Dose (µM) | Compounds eligible | Panels | Panel×gene units | Reproducible units | Winner changes | Reproducible winner changes | Reproducible-change rate |
|---|---|---|---|---|---|---|---|
| 0.05 | 289 | 28 | 28028 | 27666 | 27503 | 22407 | 81.0% |
| 0.5 | 287 | 28 | 28028 | 27891 | 27464 | 23917 | 85.8% |
| 5.0 | 290 | 29 | 29029 | 28727 | 27318 | 22161 | 77.1% |

_Reproducible-change rate = reproducible winner changes / reproducible panel×gene units — i.e. among the units where a winner clears the SD threshold, how often it differs across lines. **This 77–86% is a noise-threshold figure** (it gates on a pooled-SD margin), not a measured rate of independent-plate agreement. §1b measures that agreement directly and it is much lower._

## 1b. Repeat-plate check — do independent plates actually agree on the winner?
The §1 gate uses one pooled replicate-SD number as a proxy for well-to-well noise. §1b drops the model and uses the repeat plates directly: for each (line, dose) with the structure to support it, each condition's plates are split into two independent halves A and B, the same outcome-blind ten-candidate panels are cut from the compounds that have ≥2 plates in ≥ `MIN_LINES` lines, and the winner is computed **separately on each half**. (This is the per-plate agreement check promised in `plan.md` §5, now delivered.)

**Coverage is sparse, and disclosed.** Only **3,065 of 24,329** (line, compound, dose) conditions have ≥2 plates, and **most of those have exactly 2** (so each independent half is a single plate — the noisiest honest estimate). Complete ten-candidate panels in which **every** compound is replicated in ≥10 common lines exist only here: **10 complete repeat-plate panels** (1 at 0.05 µM from 14 eligible compounds, 1 at 0.5 µM from 13, 8 at 5 µM from 83), giving **183,376** (line, panel, gene) units that can be compared across independent plates.

| Measure (direct, no noise model) | 0.05 µM | 0.5 µM | 5.0 µM | Overall |
|---|---|---|---|---|
| Complete repeat-plate panels | 1 | 1 | 8 | **10** |
| (line, panel, gene) units | 18 484 | 21 142 | 143 750 | **183 376** |
| **Cross-plate winner agreement** (same line, A vs B) | 22.0% | 22.1% | 36.0% | **32.9%** |
| Same-cell **disagreement** rate (= noise floor) | 78.0% | 77.9% | 64.1% | **67.1%** |
| Line-pairs whose full-data winner changes | 110 528 | 129 270 | 766 511 | **1 006 309** |
| **Cross-line winner-change repeat rate** (change holds on both A and B) | 58.1% | 52.4% | 61.3% | **59.8%** |

**What this says.** Two independent plates of the **same** cell pick the same winner only **32.9%** of the time — i.e. the winner among ten compounds disagrees across independent plates **~67%** of the time at this replication depth. A cross-line winner change repeats across both independent splits **59.8%** of the time — which is **below** that same-cell disagreement floor (67.1%). So at the coverage the open data actually provide, the repeat-plate check **cannot** establish that cross-line winner changes are real rather than plate noise: the winner is noise-dominated when each independent estimate is a single plate. **What can be estimated** is exactly the direct agreement rate (32.9%) and its noise floor (67.1%); a clean reproducible-personalization rate needs deeper replication (≥3–4 plates per condition across a shared ten-panel) than the opened cache holds. This is why §1's 77–86% is reported as a noise-**threshold** result, not a direct reproducibility of winners.

## 2. On the reproducible subset, does the cell-aware model choose better?
Scored on **683277** reproducible panel×gene units (of 1782715 eligible), clustered by cell line with 2000-sample bootstrap CIs. Three methods on identical panels: frozen **candidate_only** (the served, cell-blind default), **cell_interaction** (the reordering cell-aware model), and the **strongest simple training-data baseline** (per-compound mean effect over training lines, which ignores the line).

### All chemistry
| Method | Strict top-3 | Tie-aware top-3 | Effect lost | Abstentions | Lines | Units |
|---|---|---|---|---|---|---|
| candidate_only | 67.8% [60.9%, 72.0%] | 67.8% [60.9%, 72.0%] | 0.072 [0.061, 0.089] | 39.7% [35.6%, 46.7%] | 45 | 683277 |
| cell_interaction | 68.1% [61.3%, 72.3%] | 68.1% [61.3%, 72.3%] | 0.071 [0.060, 0.088] | 37.9% [34.3%, 43.9%] | 45 | 683277 |
| baseline | 86.5% [85.1%, 87.9%] | 86.5% [85.1%, 87.9%] | 0.023 [0.020, 0.026] | 20.3% [19.6%, 21.1%] | 16 | 442560 |

### Familiar chemistry
| Method | Strict top-3 | Tie-aware top-3 | Effect lost | Abstentions | Lines | Units |
|---|---|---|---|---|---|---|
| candidate_only | 86.5% [85.1%, 87.9%] | 86.5% [85.1%, 87.9%] | 0.023 [0.020, 0.026] | 20.6% [19.9%, 21.4%] | 16 | 442560 |
| cell_interaction | 86.8% [85.4%, 88.1%] | 86.8% [85.4%, 88.1%] | 0.022 [0.019, 0.025] | 21.2% [19.8%, 22.7%] | 16 | 442560 |
| baseline | 86.5% [85.1%, 87.9%] | 86.5% [85.1%, 87.9%] | 0.023 [0.020, 0.026] | 20.3% [19.6%, 21.1%] | 16 | 442560 |

### Unfamiliar chemistry
| Method | Strict top-3 | Tie-aware top-3 | Effect lost | Abstentions | Lines | Units |
|---|---|---|---|---|---|---|
| candidate_only | 33.4% [32.8%, 34.0%] | 33.4% [32.8%, 34.0%] | 0.162 [0.159, 0.165] | 74.8% [74.5%, 75.2%] | 45 | 240717 |
| cell_interaction | 33.7% [33.1%, 34.3%] | 33.7% [33.1%, 34.3%] | 0.161 [0.157, 0.164] | 68.7% [67.5%, 69.9%] | 45 | 240717 |
| baseline | — | — | — | — | — | — |

_Strict = measured reproducible winner is in the method's top-3. Tie-aware = any member of the winner's tied set (within Z_REP·s_g) is in the top-3. Effect lost = signed gap (in effect units) between the measured best and the best the method put in its top-3; lower is better. Abstention = a line where no candidate beats the zero-change reference by Z_REP·s_g, reported as 'no confident pick' rather than forced into the budget._

_The simple training-data baseline is defined only for **familiar** chemistry: an unfamiliar (unseen-scaffold) compound was held out of training, so it has no per-compound training mean and the baseline cannot score it — which is itself the point. On familiar chemistry, a cell-blind per-compound training average already matches the model; the hard, open problem is the unfamiliar regime, where no method here is strong and the baseline cannot even play._

## 3. Registered improvement from a measured failure — does a cell-aware blend earn adoption?
Hypothesis (registered): blend p=(1-L)*candidate_only + L*cell_interaction; L fit on development lines. Fit L on a development half of the cell lines (22 lines), evaluate strict top-3 on the held-out half (23 lines), compare to candidate_only on the same held-out lines.

| L | dev strict |
|---|---|
| 0.0 | 69.0% |
| 0.1 | 69.1% |
| 0.2 | 69.3% |
| 0.3 | 69.3% |
| 0.4 | 69.4% |
| 0.5 | 69.5% |
| 0.6 | 69.5% |
| 0.7 | 69.5% |
| 0.8 | 69.5%  ← chosen |
| 0.9 | 69.5% |
| 1.0 | 69.5% |

- **Chosen L (on development lines):** 0.8
- **Held-out gain vs candidate_only:** +0.22pp [+0.05pp, +0.49pp] (over 23 held-out lines)
- **Clears the pre-registered bar?** By the letter, yes (the held-out CI excludes 0). **But the blend stays EXPERIMENTAL — it is not adopted and is not served.** The gain is a fraction of a percentage point on Tahoe *development* lines; the direct repeat-plate check (§1b) shows the winner signal is noise-dominated at the replication depth this data provides; and no independent cohort exists yet to confirm it (§4). The served default stays `candidate_only`; the blend is a candidate to carry into independent validation, not a change to ship.

## 4. Worked metadata-chosen case (all ten predictions beside measurements)
A single eligible case, chosen by metadata (not by outcome): **CVCL_0320** (familiar_compound_unseen_line), gene **FOS**, 5.0 µM, direction **decrease**. This is development evidence — the measurements come from the opened Tahoe cache.

| Compound | Measured effect (rank) | candidate_only (rank) | cell_interaction (rank) |
|---|---|---|---|
| AZD1390 | -1.177 (1) | -0.458 (1) | -0.548 (2) |
| EX229 | -0.984 (2) | -0.418 (2) | -0.569 (1) |
| Afatinib | -0.942 (3) | -0.116 (4) | -0.171 (4) |
| Tubulin inhibitor 6 | -0.572 (4) | -0.145 (3) | -0.233 (3) |
| Irinotecan | -0.357 (5) | 0.051 (6) | -0.037 (5) |
| LY-2584702 (tosylate salt) | -0.268 (6) | 0.214 (8) | 0.159 (7) |
| TAK-901 | -0.136 (7) | 0.995 (10) | 0.772 (10) |
| Minodronic acid | -0.081 (8) | 0.037 (5) | -0.015 (6) |
| AT7519 | 0.002 (9) | 0.198 (7) | 0.177 (8) |
| PF-06260933 | 0.085 (10) | 0.323 (9) | 0.283 (9) |

_Lower (more negative) effect = stronger decrease = better for direction 'decrease'. The measured winner (rank 1) is what a lab would most want its top-3 to contain._
## Bottom line (three findings)
1. **The winner changes across cell lines — but how much of that is real is limited by replication.** By the SD-threshold measure (§1) the confident winner differs across lines in a large majority of panel×gene units (77–86%). That is a **noise-threshold** figure. The direct repeat-plate check (§1b) is more sobering: independent plates of the *same* cell agree on the winner only ~33% of the time, and a cross-line winner change repeats across independent plates (59.8%) *less* often than the same cell disagrees with itself (67.1%). So "the winning compound depends on the cell" is visible in the data, but at this replication depth the open Tahoe cache cannot prove those changes are real rather than plate noise — deeper replication is needed to settle it. Knowing the cell *could* help; the evidence that it does is not yet reproducible.
2. **Cell-awareness is not the axis that decides a good pick; chemistry is.** On the 683,277 reproducible units, candidate_only and cell_interaction recover the winner at nearly identical rates with overlapping CIs (§2). The decisive split is familiar vs unfamiliar chemistry (≈0.87 vs ≈0.33 strict). On familiar chemistry a cell-blind per-compound training average already ties the model; the open problem is unfamiliar chemistry, where every method here is weak.
3. **A registered cell-aware blend clears the pre-registered bar on development data — but stays experimental, not adopted.** The blend (L=0.8, fit on development lines) beats candidate_only on held-out lines by +0.22pp [+0.05pp, +0.49pp] strict top-3 recovery, a confidence interval that excludes zero, so by the letter of the registered rule it clears the bar. **But the gain is a fraction of a percentage point; this is Tahoe development evidence, not an independent confirmation; §1b shows the per-winner signal is noise-dominated at this replication depth; and §4 (`experiments/helios-cohort-1/`) establishes that none of the screened public cohorts qualifies to confirm it.** **So the served default stays `candidate_only` and the blend ships nowhere** — it is a candidate to carry into the independent validation prepared in §4. That is the honest reading of "keep the current default until a replacement earns adoption."

_Per-condition effects, winner lists and the worked-case raw measurements stay under `.data-cache/` (git-ignored); only these aggregates, `plan.md`, `plan.json` and `worked-case.json` are committed. No GPU was used. sci-Plex 3 and CTRPv2 stay sealed._
