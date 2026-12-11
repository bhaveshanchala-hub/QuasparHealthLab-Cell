# Helios Lab

_Open-source oncology research workspace in Quaspar Health Lab (QHL). Research use only; nothing here is a
treatment recommendation. Original branding; no accelerator or institutional affiliation._

Helios Lab ranks a small panel of candidates for a coded tumor population, turns that ranking into a
shortlist that fits the bench, and shows the evidence behind every claim. It runs on this machine; uploads
stay in the session folder and the page makes no outside request.

Launch it with the existing workspace server:

```bash
python src/workspace.py --models synthetic-demo serve
```

The header reads **Helios Lab / Quaspar Health Lab · research workspace**. The primary view is **My case** —
a researcher's own coded case carried end to end (upload → rank → plan → lock → export → score); see
[docs/helios-mycase.md](helios-mycase.md). The synthetic HX-014 walkthrough described below now sits behind
**Demo candidates** / **Demo study plan**, and the earlier QHL screens are grouped under **Research tools**
(Compare, Drug, Samples, Plate, Results · GDSC2, Cell state, Gene response), which are unchanged.

For a real case the model must be built (see *Weight reproduction* in
[docs/helios-mycase.md](helios-mycase.md)); the `--models synthetic-demo` launch above shows the demo views on
a fresh checkout.

## The three views

**Candidates.** The ten-candidate panel for the population, ranked by predicted signed effect on the
endpoint. Numeric columns are right-aligned; each row carries a status
(proposed → selected → tested → administered → outcome). Selecting a row (click or <kbd>Enter</kbd>) opens a
keyboard-accessible **evidence panel**: the predicted signed effect with its unit, labelled a *prediction*;
training coverage; supporting tumor features; contrary evidence; the source of each claim; and the status.
A candidate with no usable evidence is shown as **insufficient evidence to rank** — never a made-up number.
The table **sorts on any column header** (keyboard-accessible, with `aria-sort`). The one primary action is
**Plan experiment**, which marks the candidate *selected* and opens the plan.

A second panel, **Predict a case from the model**, ranks the researcher's own candidates with the frozen
`helios-shortlist-2` model: a benchmark cell line (or an uploaded coded profile), a gene, direction, dose and
2–10 candidates by Tahoe name or SMILES. It shows the served (cell-blind) effect, the cell-aware effect as a
labelled comparison, the checked reliability against the leader, and in-training flags — or
*Insufficient evidence to rank* with the missing comparison named when validation does not support the
endpoint, cancer type or sample source. It degrades to a clear message where the fitted model is not present
(e.g. a fresh checkout). See [docs/helios-shortlist-2.md](helios-shortlist-2.md).

**Study plan.** Two decisions, kept separate and both visible:
- the **biological ranking** (what the model thinks, ignoring cost), and
- the **practical shortlist** (the best-effect set that fits the test slots, patient material and money,
  counting one shared control that every tested candidate uses).

When a stronger biological pick will not fit, the plan names it (the **documented alternative**) and shows the
swap arithmetic. **How close are the calls?** reports the top-two biological margin and the shortlist swap
margin in effect units, flagged when close — explicitly noting that measured cases use the committed
order-reliability calibration, not a fold-change gap. A scientist can **override the shortlist** (take a
candidate off or put a documented alternative on): a reason is required and recorded with the scientist's
initials, the result may knowingly exceed budget (and is flagged with the exact overage), a **replacement
suggestion** names the best-ranked candidate that fits once one is removed, and the override re-locks with a
fresh SHA-256. **Lock shortlist** shows the SHA-256 so outcomes read afterward cannot change it. The plan can
be **exported** as three separately identifiable files, every row carrying its synthetic label: the study
plan (JSON, with any override), a coded sample sheet (CSV) and a results table (CSV).

**Results.** What the shortlist recovered once outcomes were read — hits found, known hits missed, selected
negatives — labelled synthetic for the acceptance case. When the ten-to-three benchmark has been scored and
committed, this view also renders its per-category numbers and the one full held-out ten-row table.

## The synthetic acceptance case HX-014

Ten candidates, three test slots, eight units of patient material, a $500 budget, one shared control
(1 unit, $100). Helios shortlists **H01 / H03 / H07** with the shared control — 7 of 8 material units,
$430 of $500. **H06** ranks second biologically but swapping it in for H03 needs 9 units, over the budget, so
it falls off, and the plan says so. With recorded synthetic outcomes H01/H06/H07 positive, the shortlist
recovers **2 hits (H01, H07)**, **misses 1 known hit (H06)** because it was never tested, and spends one slot
on a **negative (H03)**. Everything in HX-014 is synthetic. See `src/helios_plan.py` and
`experiments/helios-plan-1/`.

## The vaccine question, kept distinct

Helios Lab keeps two different vaccine questions apart:
- **Gene response after vaccination** (`src/helios_study.py`, the *Gene response* research tool): which genes
  changed in a patient's tumor cells after an idiotype DNA vaccine (public study GSE243545).
- **Neoantigen recognition ranking** (`src/vaccine_feasibility.py`): can a method rank the candidate
  neoantigens a patient's own T cells will recognise? This is a **feasibility audit** of TESLA
  (Wells et al., Cell 2020) as a retrospective benchmark — 6 patients, 608 candidates, 37 immunogenic. The
  obtainable Table S4 carries candidate-level inputs **and** the `VALIDATED` outcome, so no controlled join is
  needed for a retrospective check. Candidates are cut into **reconstructed ten-candidate panels** by an
  outcome-blind rule and scored against a **locked** established comparator (predicted MHC-I binding, a
  three-test budget, a 500 nM binder floor that triggers abstention); unpicked candidates stay **unknown**,
  never negative. On a local copy of S4 the comparator recovers 19 of 34 in-panel positives (random ≈ 10.2,
  ceiling 32), with 9 complete-miss panels and 0 abstentions. The verdict is unchanged: a **case series**, not
  a certification — six patients cannot carry that weight — with a **shadow-mode** adoption path before any
  ranker influences a real selection, and **no GPU** needed or rented. No TESLA data is committed (Table S4 is
  publisher-licensed; Synapse syn21048999 is controlled access); only cohort aggregates, the registered rule
  and the write-up are. See `experiments/vaccine-feasibility-1/feasibility.md`.

## The benchmark behind the ranking

The Candidates ranking is backed by the ten-to-three gene-response benchmark on Tahoe-100M — see
[docs/helios-shortlist.md](helios-shortlist.md) for the registered design, the three held-out categories, the
baselines (including a zero-change reference and a shuffled-profile control), and the central comparison:
does knowing the cell's pretreatment profile improve the shortlist over a method that ignores it?

## Measured vs synthetic — what is and isn't an accuracy claim

The workspace deliberately mixes one **synthetic walkthrough** with several **measured** results, and labels
them apart on every screen and export:

- **Synthetic (no accuracy claim):** the HX-014 acceptance case — its ten candidates, effects, costs,
  shortlist, override and outcomes — and the demonstration checkpoint behind the upload/Compare/cell-state
  screens (random weights, fitted to no data). These exist to show how the workspace behaves; every value is
  invented and carries a synthetic label. Nothing here measures how well Helios predicts.
- **Measured (the actual accuracy):** the ten-to-three gene-response benchmark on Tahoe-100M
  ([helios-shortlist.md](helios-shortlist.md), [helios-shortlist-2.md](helios-shortlist-2.md)) — held-out
  panels, a zero-change reference and a cell-blind baseline, scored once against a pushed lock. Its honest
  headline: a compound-structure ranker recovers the measured top three well, and knowing the cell's
  pretreatment profile **can** reorder the ten (30.4% of category-A panels) but does **not** clear the
  registered bar in the primary category, so the simpler model is served. The prediction panel's
  reliability-vs-leader comes from this measured calibration.
- **Measured, licensed, kept local:** the TESLA vaccine panel reveal (19 of 34 in-panel positives recovered
  by the locked binding comparator) — computed from a local Table S4, with only cohort aggregates committed.

Read the Results view and the benchmark docs for accuracy; read HX-014 only for the workflow.

## What stays local, what is committed

Row-level single-cell counts, uploads, prompts and private research files stay under `.data-cache/`
(git-ignored) or the session folder. Only aggregates and public crosswalks are committed: the registered
plans, panel definitions, model metadata, the one-time result, the worked example, and the synthetic
acceptance cases.
