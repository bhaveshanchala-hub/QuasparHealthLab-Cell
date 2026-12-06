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

The header reads **Helios Lab / Quaspar Health Lab · research workspace**. The navigation has three
Helios views, then the earlier QHL screens grouped under **Research tools** (Compare, Drug, Samples, Plate,
Results · GDSC2, Cell state, Gene response), which are unchanged.

## The three views

**Candidates.** The ten-candidate panel for the population, ranked by predicted signed effect on the
endpoint. Numeric columns are right-aligned; each row carries a status
(proposed → selected → tested → administered → outcome). Selecting a row (click or <kbd>Enter</kbd>) opens a
keyboard-accessible **evidence panel**: the predicted signed effect with its unit, labelled a *prediction*;
training coverage; supporting tumor features; contrary evidence; the source of each claim; and the status.
A candidate with no usable evidence is shown as **insufficient evidence to rank** — never a made-up number.
The one primary action is **Plan experiment**, which marks the candidate *selected* and opens the plan.

**Study plan.** Two decisions, kept separate and both visible:
- the **biological ranking** (what the model thinks, ignoring cost), and
- the **practical shortlist** (the best-effect set that fits the test slots, patient material and money,
  counting one shared control that every tested candidate uses).

When a stronger biological pick will not fit, the plan names it and shows the swap arithmetic. The one
primary action is **Lock shortlist**, which shows the SHA-256 so outcomes read afterward cannot change it.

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
  (Wells et al., Cell 2020) as a retrospective benchmark — 6 patients, 608 candidates, 37 immunogenic — with
  a per-patient budget-of-three planner that keeps each patient whole across splits. The verdict:
  retrospectively illustrative, **not powered** to certify a ranker with six patients. No TESLA data is
  committed (Table S4 is publisher-licensed; Synapse syn21048999 is controlled access). See
  `docs/` and `experiments/vaccine-feasibility-1/feasibility.md`.

## The benchmark behind the ranking

The Candidates ranking is backed by the ten-to-three gene-response benchmark on Tahoe-100M — see
[docs/helios-shortlist.md](helios-shortlist.md) for the registered design, the three held-out categories, the
baselines (including a zero-change reference and a shuffled-profile control), and the central comparison:
does knowing the cell's pretreatment profile improve the shortlist over a method that ignores it?

## What stays local, what is committed

Row-level single-cell counts, uploads, prompts and private research files stay under `.data-cache/`
(git-ignored) or the session folder. Only aggregates and public crosswalks are committed: the registered
plans, panel definitions, model metadata, the one-time result, the worked example, and the synthetic
acceptance cases.
