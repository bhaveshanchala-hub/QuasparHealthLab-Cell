# cell-pick-2 Part 4 — independent-test feasibility (metadata only)

_Research use only; not a treatment recommendation. Only dataset design, counts, platforms, doses and donor identity were considered — no viability/fold-change outcomes were read or committed. sci-Plex 3, CTRPv2 and the IMPROVE reserved outcomes stay sealed; paid compute stays on hold._

## The question
Can the exported cell-pick model (`experiments/cell-pick-2/`, PRISM HTS002 E2 on DepMap expression) be tested **blind** on a cohort it has never seen — one with **compatible doses**, **known compounds**, **per-donor pretreatment transcriptomes**, and **genuinely new donors** (cell models outside the 329 PRISM/DepMap lines used for training + val_donor)?

## What a qualifying cohort must supply (all four)
1. **Compound overlap** with the 688 exported PRISM compounds (≥10, by broad_id or structure/InChIKey).
2. **Per-donor pretreatment RNA** comparable to DepMap `log2(TPM+1)`, protein-coding genes by `SYMBOL (ENTREZ)`.
3. **A PRISM-comparable dose** near a supported code (the middle code 2 ≈ 0.625 µM), read as viability / log2 fold change vs vehicle.
4. **Genuinely new donors** — not among the 329 training + val_donor lines.

## Verdict: no untouched public cohort with genuinely new donors is available here
| cohort | compounds | pretreatment RNA | new donors? | dose/assay | eligible? |
|---|---|---|---|---|---|
| **CTRPv2** | overlaps PRISM (unverified) | CCLE lines (overlap DepMap) | **no** | ATP 72 h, 16-pt | **no** — sealed by standing constraint; donors overlap training; metadata source 301-redirects (see `ctrpv2-feasibility-1`) |
| **GDSC2 8.5** | partial overlap | Sanger/CCLE (overlap DepMap) | **no** | ATP ~72–96 h | **no** — already used in this project's known-drug track; donor overlap |
| **PRISM primary (HTS001)** | full overlap | same DepMap lines | **no** | single ~2.5 µM, 5-day | **no** — same lab and same cell panel: neither independent nor new |
| **Partner viability cohort** | to be agreed | to be supplied | **yes, if sourced** | fixed supported dose | **eligible** if it supplies the missing field below |

**Exact eligible counts are not computable from cached metadata**: no untouched cohort combines genuinely new donors, PRISM-compound overlap, and per-donor pretreatment RNA reachable in this environment (CTRPv2's public tables 301-redirect; GDSC2 and PRISM-primary reuse training donors).

**The one missing field that blocks a public test:** a viability cohort on **genuinely new donors** (ideally patient-derived) that *also* carries **per-donor pretreatment RNA** and tests **≥10 of the 688 supported compounds** at a **PRISM-comparable 5-day dose near code 2 (~0.625 µM)**. That is the partner request (same two-phase, sealed-outcome pattern as `experiments/helios-cohort-1/partner-request.md`).

## The smallest improvement worth measuring RNA for (MCID — set before any outcome)
- **Metric:** donor-macro mean measured log2 fold change of the 3 picks (lower = stronger kill); advantage = cell-profile picks − drug-and-dose picks.
- **Development reality (dose 2):** advantage **−0.0070** (sd 0.0234 over 66 donors). The **same fixed picks** rescored on two **disjoint replicate wells** give **−0.0104** and **−0.0008** (spread ≈ **0.0096**): *the effect is smaller than its own measurement noise.*
- **MCID = 0.02 log2FC advantage** (≈ 3× the replicate-noise floor, ≈ 1.4% extra viability drop) — or equivalently **+5 percentage points** in the fraction of panels with ≥1 active pick (development net change was +1 of 1340 panels, ≈ +0.07 pp). A smaller gain cannot be told from replicate noise, so it is not worth measuring RNA for.
- **Cohort size** (new donors as variable as development donors; 1.96·sd/√N < MCID):

  | MCID (log2FC) | new donors for a 95% CI that excludes 0 |
  |---|---|
  | 0.01 | 21 |
  | 0.02 | 6 |
  | 0.03 | 3 |

  The development effect (0.007) is **below** the recommended 0.02 MCID, so a blind test is as likely to show **no worthwhile benefit** as to confirm one — which is exactly why it must be run blind.

## What stays sealed and how the test stays blind
The exported bundle + `cell_pick_reproduce.py` already freeze the three picks from pretreatment RNA + ten chosen compounds **before** any outcome is seen. Phase 1 sends design metadata + pretreatment RNA only; Phase 2 keeps outcomes on the partner's side until the picks are locked. sci-Plex 3, CTRPv2 and the IMPROVE reserved outcomes stay sealed; paid compute stays on hold; the production default is unchanged pending independent evidence.
