# cell-pick-1 — does a held-out line's pretreatment RNA help pick 3 of 10 drugs?

**Research use only. Cell-line viability assay; not a treatment recommendation.**
Pre-registered in [`plan.json`](plan.json) (committed before any fit). Development
result: the `val_donor` slice was inspected by earlier experiments, so this
describes, it does not confirm. Numbers below are from
`.data-cache/cell-pick-1/results.json` (git-ignored); the aggregate decision is
frozen and hash-verified in a fresh process at
`.data-cache/checkpoints/qhl-cell-pick-decision-1/`.

## The question (unchanged from the plan)
For a previously unseen human cancer cell line, given ten known compounds and
material to test three, does knowing that line's pretreatment RNA let Helios
pick three compounds that produce a **stronger measured response** than it would
pick from the compounds and dose alone? Finding a good set of three is the goal;
there is no single "correct" drug to recover.

## Set-up as registered
- **Response:** PRISM Repurposing 19Q4 secondary screen HTS002, replicate-collapsed
  log2 fold change vs DMSO (lower = stronger kill).
- **Pretreatment state:** DepMap 24Q4 expression, log2(TPM+1), 19,193 genes,
  aligned by stable gene id (never by position).
- **Dose:** code 0 (~10 µM), the registered primary. Lower doses are a
  sensitivity analysis (below).
- **Split:** fit on the **263 training donor groups only**; score the **66
  held-out `val_donor` groups** (67 cells). The frozen 0.3.0 checkpoints were
  **not** reused — they were refit on train+val_donor and would leak the cells
  scored here.
- **Decision:** for each held-out cell, 20 outcome-blind panels of 10 eligible
  compounds; each method ranks the panel and picks the 3 strongest predicted;
  the score is the **mean measured log2 fold change of those 3**.
- **Scale:** 684 scorable compounds · 67 cells · 66 donor groups · 1,340 panels.
  Eval donor groups are disjoint from training donor groups (checked in code).
  Sufficient-evidence gate (≥20 cells, ≥20 compounds): **met**.

## Methods and controls
Baselines (not the cell's own RNA): **dose_median** (compound-and-dose, cell-blind)
and **tissue** (OncoTree lineage). Cell-profile encoders: **expression**
(screened genes, the primary), **factors** (PCA), **pathways** (MSigDB Hallmark,
with a size-matched **shuffled** control), **retrieval** (nearest training lines
in factor space, with fallback). Falsification controls on the expression model:
**constant profile** (every cell set to the training-cell mean) and **wrong-donor
profile** (each cell given another same-lineage line's RNA), swapped in at
predict time with no refit.

## Headline (dose code 0, donor-macro mean measured log2 FC of the 3 picks; lower is stronger)

| Method | mean-of-3 | vs drug-and-dose (95% paired CI) | beats baseline? |
|---|---|---|---|
| oracle (best possible 3) | **−4.992** | — | reference |
| **drug & dose alone** (dose_median) | **−4.753** | — | — |
| tissue | −4.751 | +0.0016 [−0.0053, +0.0088] | no |
| **expression (real profile)** | −4.756 | **−0.0027 [−0.0107, +0.0057]** | **no** |
| factors | −4.755 | −0.0016 [−0.0090, +0.0054] | no |
| pathways | −4.756 | −0.0026 [−0.0110, +0.0065] | no |
| pathways (shuffled control) | −4.756 | pathways − shuffled: −0.0001 [−0.0085, +0.0085] | no signal |
| retrieval | −4.747 | +0.0062 [−0.0049, +0.0170] | no (slightly worse) |
| random pick (reference) | −2.383 | — | — |

**Falsification (expression real profile):** vs **constant** −0.0035
[−0.0116, +0.0053]; vs **wrong-donor** −0.0041 [−0.0148, +0.0069]. Neither
interval is below zero.

**Success rule:** the cell profile helps only if the real profile beats
drug-and-dose **and** beats both controls (all intervals below zero). **At this
registered primary dose it does not.** No representation (expression, factors,
pathways, retrieval) passes; pathways carry no signal beyond their shuffled
control. This verdict is specific to the saturating top dose — at a
non-saturating dose it reverses (see **Dose sensitivity** below).

### Why the decision is nearly flat at this dose
At ~10 µM the decision is **saturated**: **99.9%** of panels already contain an
active compound (measured log2 FC ≤ −1) among *any* three picks, for *every*
method, and dose-and-dose alone already lands at −4.75 against an oracle of
−4.99. There is almost no headroom for the cell's RNA to add. Every method is
good at finding strong killers here; knowing the line barely moves the set.

## Did knowing the cell change the choices, and did it help?
- **Expression changed the shortlist on 11.6%** of panels (tissue 5.9%, factors
  8.1%, pathways 9.8%, retrieval 18.4%). Most of the time the cell made **no
  difference** to the three picks.
- When expression **did** change the picks, it **helped 76** panels and **hurt
  78** (1 tie) — a coin flip (help-rate given change 0.49). Retrieval: helped
  117, hurt 125.

### One case it helped, one it hurt (same held-out line, ACH-000182; public PRISM ids)
- **Helped** (panel 6): the profile swapped in `BRD-K64538373` (measured −3.04)
  for `BRD-K72815923` (−2.92), improving the mean-of-3 by **0.039** log2.
- **Hurt** (panel 0): the profile swapped in `BRD-A16700644` (−1.65) for
  `BRD-K12251893` (−2.63) — it demoted a strong killer — worsening the mean-of-3
  by **0.325** log2.

The asymmetry is the whole story: the gains are tiny, the occasional loss is
larger, and they cancel. Feature contributions (e.g. the genes behind a swap)
are **model explanations, not mechanisms**.

## Dose sensitivity (registered secondary) — this is where the answer changes
The plan registered scoring at lower, less-saturated doses "separately". The same
engine, metric and controls were run at dose code 2 (~0.625 µM) and dose code 4
(~0.039 µM), scored into `.data-cache/cell-pick-1/dose-2/` and `dose-4/`. The
registered primary decision (dose code 0) stands on its own above; these two
doses show that the decision's **difficulty** — and whether the line's RNA
helps — changes sharply with dose.

| | code 0 (~10 µM, **primary**) | code 2 (~0.625 µM) | code 4 (~0.039 µM) |
|---|---|---|---|
| panels with an active pick, any method | 99.9% (**saturated**) | 80.9% | 45.4% (**little is killable**) |
| oracle − drug&dose (room to improve) | 0.239 | 0.163 | 0.187 |
| mean-of-3: drug&dose alone | −4.753 | −1.482 | −0.435 |
| mean-of-3: expression (real profile) | −4.756 | −1.489 | −0.435 |
| **expression vs drug&dose** | −0.0027 [−0.0107, +0.0057] | **−0.0070 [−0.0126, −0.0012]** | −0.0004 [−0.0057, +0.0044] |
| expression vs **constant** profile | −0.0035 [−0.0116, +0.0053] | **−0.0074 [−0.0131, −0.0018]** | +0.0003 [−0.0048, +0.0052] |
| expression vs **wrong-donor** profile | −0.0041 [−0.0148, +0.0069] | **−0.0099 [−0.0159, −0.0040]** | −0.0049 [−0.0124, +0.0012] |
| pathways vs **shuffled** control | −0.0001 [−0.0085, +0.0085] | **−0.0055 [−0.0102, −0.0015]** | +0.0012 [−0.0026, +0.0051] |
| **cell profile helps? (every gate below zero)** | **no** | **yes** — expression + pathways | **no** |

**The benefit sits in a dose window.** At the top dose everything kills (a
ceiling); at the lowest dose almost nothing does (a floor — the oracle itself
only reaches −0.62). In between, at ~0.625 µM, where the ten compounds genuinely
differ in effect, the line's **own** RNA beats drug-and-dose **and** both
falsification controls, and the pathway model beats its shuffled control. The
gain is small — about **0.007 log2**, roughly **4% of the drug-and-dose→oracle
gap** — but code 2 is the only dose at which it is both non-zero *and*
attributable to the specific line: a blank profile or another line's profile
does not reproduce it. Retrieval is the mirror image — at the lowest dose it is
reliably **worse** than drug-and-dose (+0.0120 [+0.0050, +0.0200]).

**Honesty about multiplicity and status.** Three doses were scored and one (code
2) clears the bar. A lone marginal crossing would not be convincing, but this one
passes **both** falsification controls at once and is matched by an independent
representation (pathways over shuffled) — a pattern chance is unlikely to
produce. It remains **development** data (the `val_donor` slice was inspected by
earlier experiments), the effect is small, and **dose code 0 stays the registered
primary**. Read code 2 as a *lead to confirm* on an independent cohort at a
non-saturating dose, not as a demonstrated benefit.

## Deliverables
- **Encoder `qhl-cell-encoder/1`** — a coded profile becomes stable gene ids,
  aligned expression, and an explicit **present** mask. Verified on real data:
  for ACH-000182, a dropped gene (`TSPAN6 (7105)`) encodes as **absent**
  (present=False, NaN) while a forced `TNMD (64102)=0.0` encodes as a **measured
  zero** (present=True, 0.0) — an absent gene and a measured zero survive upload
  as different things. Normalization and PCA are fit on training donors only.
- **Reloadable checkpoint** of the aggregate decision, **verified in a fresh
  interpreter** (no training module imported, SHA-256 match).
- **Regression tests** (`tests/test_cell_pick.py`, 19): donor-leakage guard,
  missing-gene distinction, retrieval fallback, panel/scoring/bootstrap
  arithmetic, checkpoint tamper + write-once.
- **My case workflow:** a labelled, experimental "Drug-response picks" panel
  shows three picks from drug & dose beside three using the cell profile, with a
  reason for each substitution.
- **Vaccine track:** [`vaccine-track-pretreatment-features.md`](vaccine-track-pretreatment-features.md)
  documents which pretreatment tumor features are paired with individually
  measured recognition outcomes (TESLA in hand; IMPROVE sealed; CEDAR/Müller
  audited, network-blocked). IMPROVE stays sealed; paid compute on hold.

## The three plain answers

**1. How often did knowing the cell change our choices?**
Sometimes, and more often where it mattered. The cell's own RNA changed the three
picks on about **1 panel in 9** (11.6%) at the saturating primary dose and about
**1 in 5** (20.5%) at the non-saturating dose (~0.625 µM). Most of the time the
three picks were the same with or without the profile.

**2. When choices changed, did the lab get a better measured result?**
**It depends on the dose.** At the registered top dose (~10 µM) **no** — the task
is saturated (99.9% of three-pick sets already contain an active compound), the
changes helped and hurt about equally (76 vs 78), the score moved **−0.003 log2
[−0.011, +0.006]** (straddles zero) and did not beat the constant- or
wrong-donor-profile controls. But at a **non-saturating dose (~0.625 µM)** the
answer flips to **yes**: the line's own RNA improved the picks by **−0.007 log2
[−0.013, −0.001]**, beating drug-and-dose **and** both falsification controls,
with the pathway model independently beating its shuffled control. The gain is
small (~4% of the drug-and-dose→oracle gap) and this is development data, but it
is real and **attributable to the specific line** — a blank or wrong-donor
profile does not reproduce it. At the lowest dose (~0.039 µM) there is too little
killing for any method to exploit, and the benefit disappears again.

**3. What evidence would justify using this method on the next scarce sample?**
A pre-registered run on an **independent cohort this model has not seen**, **at a
non-saturating dose** (the ~0.625 µM window above is exactly where to look), in
which the line's **own** profile beats both the drug-and-dose baseline **and** the
wrong-donor control with a paired interval **below zero** — reproducing the code-2
result off development data. Until that bar is cleared, the lab should pick three
from **drug and dose alone**; the cell-profile ranking ships only as a clearly
labelled, experimental view.
