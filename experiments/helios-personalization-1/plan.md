# helios-personalization-1 — when is personalization possible, and is it reproducible?

_Research use only. Nothing here is a treatment recommendation. Tahoe-100M is a **development** benchmark
already opened in earlier QHL work, so every number here is development evidence, not an independent
confirmation. This plan is registered and committed **before** the result is computed; the compute follows in
a separate commit._

## The one question, fixed before computing

For the **same gene, dose, exposure and candidate panel**, how often does **changing the cell line change the
winning compound by enough that independent repeat wells would agree the change is real**?

This is the precondition for personalization. If the measured winner almost never changes with the cell line
once well-to-well noise is accounted for, then knowing the cell cannot help choose better candidates, and a
larger cell-aware model cannot be justified by this dataset. If it does change reproducibly on a measurable
subset, that subset is where personalization is worth testing.

## Data

Measured per-plate effects from the opened Tahoe-100M cache (`.data-cache/helios-shortlist-1/rows.npz`,
git-ignored; only aggregates are committed):
- `t_drug, t_dose, t_line, t_plate, t_effect[27815, 1001], t_ok` — one row per measured
  (compound, dose, line, **plate**); `t_effect` is the treated-minus-plate-vehicle effect for each of the
  1001 bench genes, in the model's unit (difference in log2(1 + counts per 10,000)); `t_ok` marks usable
  gene cells. `t_plate` gives the independent repeat structure.
- Doses present: 0.05, 0.5, 5.0 µM. Exposure is fixed at the benchmark's 24 h.
- Familiar vs unfamiliar chemistry is split on the frozen model's 290 training compounds
  (`helios-shortlist-2/model.npz: train_drugs`).

Coverage is disclosed in the result, not assumed. A first pass shows cross-line coverage is rich (most
compound×dose pairs are measured in 27–29 of 29 lines) but **independent replicates are sparse: only ~12.6%
of (line, compound, dose) conditions have ≥2 plates**. The reproducibility gate is therefore calibrated on
that replicate subset and the uncovered remainder is reported, not hidden.

## The rule (registered)

1. **Effect per condition.** For a (line, compound, dose) and gene g, the measured effect is the mean of
   `t_effect` over that condition's plate rows where `t_ok`. Direction: primary analysis is **decrease**
   (winner = most negative signed effect), matching the served ten-to-three benchmark; **increase** is
   reported alongside.
2. **Replicate noise.** Using only conditions with ≥2 plates, compute per gene the standard deviation across
   plate means; pool to the median across conditions to get a per-gene replicate SD `s_g`. This is the
   well-to-well scale a winner must beat to be called reproducible.
3. **Outcome-blind panels.** For each dose δ, take the compounds measured in a common set of ≥ `MIN_LINES`
   lines at δ; sort compound names lexicographically; cut consecutive, non-overlapping panels of
   `PANEL = 10` (drop the remainder). The rule never reads any effect, so it cannot stack winners.
4. **Eligible lines for a panel.** A line is eligible for a panel at gene g if it has a usable mean effect
   for all `PANEL` compounds at δ for g.
5. **Measured winner + reproducibility gate.** Per eligible line, the winner is the panel compound with the
   strongest signed effect for g. Its **margin** is the signed gap to the runner-up. The winner is
   **reproducible** iff `margin ≥ Z_REP · s_g` with `Z_REP = 1.0` (independent wells would agree on the
   order). Where the winner's own condition has ≥2 plates, we additionally check the per-plate winners agree,
   and report that stricter rate separately.
6. **Cross-line winner change.** For a panel+gene, over its eligible lines, count the distinct **reproducible**
   winners. "The cell matters here" when ≥2 distinct reproducible winners occur. We report, with denominators:
   - how often the measured winner changes across lines at all;
   - how often that change is **reproducible** (survives the gate on both lines of a pair);
   - the share of eligible panel-gene units that are reproducible at all.
7. **Does the cell profile help choose better (on the reproducible subset)?** On eligible, reproducible
   panel-gene units, for each line take the top-3 by (a) the frozen **candidate_only** model, (b) the
   **cell_interaction** model, and (c) the **strongest simple training-data baseline** (per-compound mean
   effect for g over training lines, which ignores the line). Report, clustered by cell line with bootstrap
   CIs:
   - **strict**: measured reproducible winner in the method's top-3;
   - **tie-aware**: any member of the winner's tied set (within `Z_REP · s_g`) in the top-3;
   - **effect lost**: signed gap between the measured best and the best the method put in its top-3;
   - **abstentions**: a line where no candidate beats the zero-change reference by `Z_REP · s_g` is reported
     as "no confident pick", not forced into the budget.
   Familiar and unfamiliar chemistry are reported separately.
8. **Decision.** The served default stays **candidate_only** unless the cell-aware model beats it on
   reproducible ranking reversals by a bootstrap CI that excludes 0. If the data support testing an
   improvement, one specific hypothesis arising from a **measured** failure is registered here, fit on
   development data only, and compared on the same terms. **Keep the current default until a replacement earns
   adoption.**

## Constants (frozen here)

    PANEL = 10
    PICKS = 3
    Z_REP = 1.0              # reproducibility / tie threshold in replicate-SD units
    MIN_LINES = 10           # a panel's compounds must be commonly measured in >= 10 lines
    DIRECTION_PRIMARY = "decrease"
    BOOTSTRAP = 2000         # cluster bootstrap over cell lines
    SEED = 20261207

## What is committed

Only aggregates, this plan, and the registered constants. Per-condition effects, winner lists and the
worked-case measurements stay under `.data-cache/` (git-ignored). No GPU is used; the analysis is sorts and
counts over cached arrays on CPU. sci-Plex 3 and CTRPv2 stay sealed.
