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

## 1. Does the winning compound change across cell lines, reproducibly?
Panels are cut from the measured per-plate data **outcome-blind** (compounds sorted lexicographically, consecutive non-overlapping tens), so the rule cannot stack winners. For each panel×gene, over its eligible lines, we count how often the measured winner changes at all, and how often that change survives the reproducibility gate (margin ≥ Z_REP·s_g) on both lines.

| Dose (µM) | Compounds eligible | Panels | Panel×gene units | Reproducible units | Winner changes | Reproducible winner changes | Reproducible-change rate |
|---|---|---|---|---|---|---|---|
| 0.05 | 289 | 28 | 28028 | 27666 | 27503 | 22407 | 81.0% |
| 0.5 | 287 | 28 | 28028 | 27891 | 27464 | 23917 | 85.8% |
| 5.0 | 290 | 29 | 29029 | 28727 | 27318 | 22161 | 77.1% |

_Reproducible-change rate = reproducible winner changes / reproducible panel×gene units — i.e. among the units where a winner is called confidently, how often the confident winner differs across lines._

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
- **Adopt?** YES — **cell-aware blend earns adoption on held-out lines.**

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
1. **Personalization is real in this data.** On the measurable (replicated) subset, the confident winning compound changes across cell lines reproducibly in a large majority of panel×gene units (per-dose reproducible-change rates in §1). So for the same gene, dose and panel, which compound wins genuinely depends on the cell — knowing the cell *could* in principle help.
2. **Cell-awareness is not the axis that decides a good pick; chemistry is.** On the 683,277 reproducible units, candidate_only and cell_interaction recover the winner at nearly identical rates with overlapping CIs (§2). The decisive split is familiar vs unfamiliar chemistry (≈0.87 vs ≈0.33 strict). On familiar chemistry a cell-blind per-compound training average already ties the model; the open problem is unfamiliar chemistry, where every method here is weak.
3. **A registered cell-aware blend clears the pre-registered bar on development data — but only just, and only on development data.** The blend (L=0.8, fit on development lines) beats candidate_only on held-out lines by +0.22pp [+0.05pp, +0.49pp] strict top-3 recovery, a confidence interval that excludes zero. By the letter of the registered rule it earns adoption. **But the gain is a fraction of a percentage point, and this is Tahoe development evidence, not an independent confirmation** — and §4 (`experiments/helios-cohort-1/`) establishes that no public independent cohort yet exists to confirm it. **So the served default stays `candidate_only`**: the blend is a validated-on-development candidate to carry into the independent validation prepared in §4, not a change to ship on a sub-percent development edge. That is the honest reading of "keep the current default until a replacement earns adoption."

_Per-condition effects, winner lists and the worked-case raw measurements stay under `.data-cache/` (git-ignored); only these aggregates, `plan.md`, `plan.json` and `worked-case.json` are committed. No GPU was used. sci-Plex 3 and CTRPv2 stay sealed._
