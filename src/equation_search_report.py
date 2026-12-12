#!/usr/bin/env python3
"""Readable tables from the equation search's committed result files.

Reads only the aggregate files under ``experiments/equation-search-1`` and
writes markdown beside them. It fits nothing and opens no outcome, label or
weight file. Standard library only.

Subcommands: ``write`` (write the markdown files), ``check`` (the committed
markdown is what the result files render to) and ``summary`` (print the key
numbers).
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP_DIR = ROOT / "experiments" / "equation-search-1"
OUTPUTS = ("equation-results.md", "finalists.md", "controls.md", "biomarker-check.md")
PROCEDURE, COMPARATOR = "search_procedure", "E2_scaled_refit"
SHOWN = {PROCEDURE: "Search procedure (the whole selection)", COMPARATOR: "Scaled E2, multiplier refitted in each training set",
         "E0_dose_median": "E0 (no cell difference)", "E1_tissue": "E1 tissue", "E2_expression": "E2 expression"}
FAMILY_NAMES = {"S": "one frozen term, rescaled", "P": "parts of one checkpoint, separate multipliers",
                "B": "blend of E2 expression and E1 tissue", "T": "lineage offsets fitted on GDSC2",
                "G": "gene signature fitted on GDSC2", "C": "proliferation index", "TG": "lineage offsets, then genes"}


# ---------------------------------------------------------------------------
# Loading and number formats
# ---------------------------------------------------------------------------

def load(directory=EXP_DIR):
    """The committed aggregate files of one run, as plain objects."""
    directory = Path(directory)

    def read(name):
        return json.loads((directory / name).read_text(encoding="utf-8"))

    with open(directory / "equation-results.csv", encoding="utf-8", newline="") as handle:
        table = list(csv.DictReader(handle))
    return {"result": read("result.json"), "controls": read("controls.json"), "finalists": read("finalists.json")["finalists"],
            "biomarkers": read("biomarker-check.json"), "plan": read("plan.json"), "panel": read("biomarker-panel.json"),
            "table": table}


def num(value, digits=5, signed=False):
    """A number for a table cell: a real minus sign, a fixed number of decimals, a dash when missing."""
    if value is None or value == "":
        return "–"
    value = float(value)
    text = f"{abs(value):.{digits}f}"
    if float(text) == 0.0:
        return text
    if value < 0:
        return "−" + text
    return ("+" + text) if signed else text


def interval(pair, digits=5):
    if not pair or pair[0] is None:
        return "–"
    return f"{num(pair[0], digits, True)} to {num(pair[1], digits, True)}"


def percent(fraction):
    return f"{100 * float(fraction):.0f}%"


def cell(text):
    """Text that is safe inside a markdown table cell."""
    return str(text).replace("|", "\\|").replace("\n", " ")


def markdown_table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "| " + " | ".join("---" for _ in header) + " |"]
    lines += ["| " + " | ".join(cell(c) for c in row) + " |" for row in rows]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Key numbers
# ---------------------------------------------------------------------------

def summary(data):
    """The numbers a reader needs first, taken from the result files without recomputation."""
    result, controls, table = data["result"], data["controls"], data["table"]
    pooled = result["pooled"]
    ok = [r for r in table if r["status"] == "ok"]
    best_held = min(ok, key=lambda r: float(r["held_out_error"])) if ok else None
    best_inner = min(ok, key=lambda r: float(r["inner_cv_error"])) if ok else None
    below = [r for r in ok if float(r["held_out_minus_scaled_E2"]) < 0]
    by_delta = [r for r in ok if float(r["held_out_minus_scaled_E2"]) <= -float(data["plan"]["selection"]["minimum_worthwhile_improvement"])]
    shuffles = controls.get("shuffles") or {}
    return {
        "verdict": result["decision"]["verdict"], "criteria": result["decision"]["criteria"],
        "cell_effect_mae": pooled["cell_effect_mae"], "comparisons": pooled["comparisons"],
        "selected_by_fold": pooled["selected"], "best_inner_formula_by_fold": pooled["best_inner_formula"],
        "comparator_lambda_by_fold": pooled["comparator_lambda"],
        "formulas": len(table), "formulas_fitted_in_all_folds": len(ok),
        "formulas_with_a_failure": sum(int(r["failures"] or 0) > 0 for r in table),
        "settings": result["attempts"]["settings"],
        "best_single_formula_by_held_out_error": best_held and {k: best_held[k] for k in (
            "formula", "equation", "held_out_error", "held_out_minus_scaled_E2", "folds_below_scaled_E2")},
        "best_formula_by_inner_error": best_inner and {k: best_inner[k] for k in (
            "formula", "equation", "inner_cv_error", "held_out_error", "held_out_minus_scaled_E2")},
        "formulas_below_scaled_E2_on_held_out_donors": len(below),
        "formulas_at_least_the_minimum_below_scaled_E2": len(by_delta),
        "budget": result["budget"], "coverage": result["coverage"], "spearman": result["spearman"],
        "drugs": {k: {a: b for a, b in v.items() if a != "per_compound"} for k, v in result["drugs"].items()},
        "shuffles": {k: v for k, v in shuffles.items() if k != "runs_detail"},
        "planted": {k: {a: b for a, b in v.items() if a != "runs_detail"} for k, v in controls.get("planted", {}).items()},
        "biomarkers": data["biomarkers"]["summary"], "comparator_check": result["comparator_check"],
    }


# ---------------------------------------------------------------------------
# The full table of equations
# ---------------------------------------------------------------------------

def reference_table(result):
    pooled = result["pooled"]
    rows = []
    for name in (PROCEDURE, COMPARATOR, "E0_dose_median", "E1_tissue", "E2_expression"):
        compare = pooled["comparisons"].get(f"{PROCEDURE}_minus_{name}")
        rows.append([SHOWN[name], num(pooled["cell_effect_mae"][name]), num(result["spearman"].get(name), 3),
                     num(compare["difference"], 5, True) if compare else "–",
                     interval(compare["interval_95"]) if compare else "–",
                     f"{compare['folds_below_zero']} of 5" if compare else "–"])
    return markdown_table(["Model", "Cell-effect MAE", "Spearman", "Procedure − model", "95% interval",
                           "Folds where the procedure is lower"], rows)


def folds_table(result):
    """Per outer fold: what the inner folds preferred, by how much, and the held-out errors."""
    rows = []
    for f in sorted(result["folds"], key=lambda r: r["fold"]):
        mae, held = f["cell_effect_mae"], f["held_out"]
        rows.append([f["fold"], held["donors"], held["rows"], held["groups"], held["compounds"],
                     f"`{f['best_inner_formula']}`", num(f.get("selected_inner_error")), num(f["comparator_inner_error"]),
                     num(f["inner_margin_over_comparator"], 5, True),
                     f"`{f['selected']}`" if f["selected"] else "none: scaled E2 used", num(f["comparator_lambda"], 4),
                     num(mae[PROCEDURE]), num(mae[COMPARATOR]), num(mae["E0_dose_median"]), num(mae["E1_tissue"]),
                     num(mae["E2_expression"])])
    return markdown_table(["Fold", "Donors", "Rows", "Groups", "Compounds", "Best formula in the inner folds",
                           "Its inner-fold error", "Scaled E2's inner-fold error", "Margin (needs +0.00400)",
                           "New equation selected", "Refitted λ", "Procedure", "Scaled E2", "E0", "E1", "E2"], rows)


def compounds_table(result, other):
    """Per compound: the procedure against one comparator, worst first."""
    entry = result["drugs"].get(f"{PROCEDURE}_minus_{other}")
    if not entry:
        return None, None
    rows = [[r["compound"], num(r["difference"], 5, True), interval(r["interval_95"]), r["folds"],
             "worse, interval above zero" if r["interval_95"][0] > 0 else
             "better, interval below zero" if r["interval_95"][1] < 0 else
             "no difference" if r["difference"] == 0 else "worse" if r["difference"] > 0 else "better"]
            for r in entry["per_compound"]]
    return entry, markdown_table(["Compound", "Difference", "95% interval", "Folds scored", "Reading"], rows)


def formula_rows(table):
    """Every formula, ranked by the inner-fold error the selection used; failed formulas last."""
    ok = sorted((r for r in table if r["status"] == "ok"), key=lambda r: float(r["inner_cv_error"]))
    failed = [r for r in table if r["status"] != "ok"]
    rows = []
    for rank, r in enumerate(ok, 1):
        mark = " (scaled E2's own formula)" if r["same_formula_as_comparator"] == "True" else ""
        rows.append([rank, f"`{r['formula']}`{mark}", r["family"], r["equation"], r["settings_tried"], r["weights"],
                     num(r["inner_cv_error"]), num(r["held_out_error"]), num(r["held_out_minus_scaled_E2"], 5, True),
                     num(r["held_out_minus_E0"], 5, True), f"{r['folds_below_scaled_E2']} of 5", num(r["spearman"], 3),
                     r["times_best_in_inner_folds"], r["times_selected"], "ok"])
    for r in failed:
        rows.append(["–", f"`{r['formula']}`", r["family"], r["equation"], r["settings_tried"], "–", "–", "–", "–", "–",
                     "–", "–", "–", "–", r["status"]])
    return rows


def compound_sections(result):
    parts = []
    for other, title in ((COMPARATOR, "scaled E2"), ("E0_dose_median", "E0 (no cell difference)")):
        entry, text = compounds_table(result, other)
        if entry is None:
            continue
        parts += [
            f"## Per compound: procedure − {title}",
            "",
            f"{entry['compounds']} compounds; {entry['worse']} worse and {entry['better']} better by the mean of the "
            f"folds; the 95% donor-bootstrap interval lies above zero for {len(entry['interval_above_zero'])} and "
            f"below zero for {len(entry['interval_below_zero'])}. Positive means the procedure had higher error. "
            "Worst first.",
            "",
            text,
            "",
        ]
    return parts


def results_markdown(data):
    result, table = data["result"], data["table"]
    families = {}
    for r in table:
        families.setdefault(r["family"], []).append(r)
    family_rows = []
    for key, members in families.items():
        ok = [m for m in members if m["status"] == "ok"]
        best = min(ok, key=lambda m: float(m["held_out_error"])) if ok else None
        family_rows.append([key, FAMILY_NAMES.get(key, ""), len(members), sum(int(m["settings_tried"]) for m in members),
                            len(members) - len(ok), f"`{best['formula']}`" if best else "–",
                            num(best["held_out_error"]) if best else "–",
                            num(best["held_out_minus_scaled_E2"], 5, True) if best else "–",
                            sum(float(m["held_out_minus_scaled_E2"]) < 0 for m in ok)])
    attempts = result["attempts"]
    parts = [
        "# Equation search 1: every equation tried",
        "",
        "Generated by `python src/equation_search_report.py write` from `result.json` and `equation-results.csv`. "
        "Development result on GDSC2 8.5, a study QHL has already inspected.",
        "",
        f"**Verdict by the plan's rule: {result['decision']['verdict']}.**",
        "",
        "## How to read it",
        "",
        "- Errors are compound-macro cell-effect MAE in log2 units of viability, the mean of the five outer folds. Lower is better.",
        "- *Inner-fold error* is what the selection saw: donors of the training folds only. Formulas are ranked by it.",
        "- *Held-out error* is on the outer fold's donors. For a single formula it is descriptive: picking a formula by "
        "this column is the mistake the nested design prevents, and it plays no part in the verdict.",
        "- *− scaled E2* and *− E0* are held-out differences; a negative number means the formula had lower error.",
        "- *Weights* counts the non-zero weights fitted on GDSC2 training donors (mean of the folds).",
        "",
        "## The procedure and the comparators, on identical held-out rows",
        "",
        reference_table(result),
        "",
        f"{attempts['formulas']} formulas and {attempts['settings']} settings were tried in each of five outer folds "
        f"({attempts['formula_settings_times_outer_folds']} formula-setting-fold fits, each on four inner folds). "
        f"{attempts['formulas_fitted_in_all_folds']} formulas were fitted in every fold; "
        f"{attempts['formulas_with_a_failure']} had a failure. Every attempt is in `attempts.csv.gz`.",
        "",
        "## By family",
        "",
        markdown_table(["Family", "What changes", "Formulas", "Settings", "Failed", "Lowest held-out error",
                        "Its error", "− scaled E2", "Formulas below scaled E2"], family_rows),
        "",
        "## Per outer fold",
        "",
        "The margin is scaled E2's inner-fold error minus the best formula's. A new equation is used only when the "
        "margin is at least +0.00400. The last five columns are held-out cell-effect MAE.",
        "",
        folds_table(result),
        "",
        *compound_sections(result),
        f"## All {len(table)} formulas",
        "",
        markdown_table(["Rank", "Formula", "Family", "Equation", "Settings", "Weights", "Inner-fold error",
                        "Held-out error", "− scaled E2", "− E0", "Folds below scaled E2", "Spearman",
                        "Best in inner folds (of 5)", "Selected (of 5)", "Status"], formula_rows(table)),
        "",
    ]
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# Finalists: equation, terms, units and one worked example
# ---------------------------------------------------------------------------

def _example_markdown(example):
    lines = []
    rows = []
    for term in example["terms"]:
        if "A[drug, dose]" in term:
            rows.append([term["term"], num(term["value"], 6, True), f"A = {num(term['A[drug, dose]'], 6)}",
                         num(term["product"], 6, True)])
        else:
            rows.append([term["term"], num(term["value"], 6, True), num(term["weight"], 6, True),
                         num(term["product"], 6, True)])
    lines.append(markdown_table(["Weight or term", "Value for this cell (a)", "Fitted weight, or amplitude A (b)",
                                 "a × b (log2 units)"], rows))
    lines += ["", "For a row named `l…[term]` the value is the frozen term for this cell (multiplied by zc, |E0| or s "
              "for `l1`, as the equation says) and the weight is the fitted multiplier. For a new term the value is "
              "the term itself, from the fitted weights, and it is multiplied by its amplitude A."]
    for term in example["terms"]:
        if term.get("genes"):
            lines += ["", f"Genes inside `{term['term']}` (x = (expression − training mean) ÷ training SD):", "",
                      markdown_table(["Gene", "log2(TPM+1)", "Training mean", "Training SD", "x", "b", "b·x"],
                                     [[g["gene"], num(g["log2_tpm_plus_1"], 4), num(g["training_mean"], 4),
                                       num(g["training_sd"], 4), num(g["x"], 4, True), num(g["b"], 6, True),
                                       num(g["b"] * g["x"], 6, True)] for g in term["genes"]])]
    reference = example["reference"]
    lines += [
        "",
        f"- Sum of the terms: **{num(example['sum_of_terms'], 6, True)}**",
        f"- Reference: the mean of the same sum over the {reference['cells']} held-out cells of this drug-dose group: "
        f"**{num(reference['mean'], 6, True)}**",
        f"- Predicted cell effect = sum − reference = **{num(example['predicted_cell_effect_log2'], 6, True)} log2 units**",
        f"- Predicted log2 fold change = E0 ({num(example['E0_log2_fold_change'], 6, True)}) + cell effect = "
        f"**{num(example['predicted_log2_fold_change'], 6, True)}**",
    ]
    return "\n".join(lines)


def finalists_markdown(data):
    cards, result = data["finalists"], data["result"]
    selected = [s for s in result["pooled"]["selected"] if s]
    parts = [
        "# Equation search 1: finalists",
        "",
        "Generated by `python src/equation_search_report.py write` from `finalists.json`. Development result on GDSC2 8.5.",
        "",
        "Finalists are the formulas selected in an outer fold, the formulas that were best in the inner folds of an "
        "outer fold, then the lowest inner-fold errors until there are seven. A finalist is not a winner: "
        f"the verdict is **{result['decision']['verdict']}**, and "
        + (f"the procedure selected a new equation in {len(selected)} of 5 folds." if selected else
           "the procedure selected no new equation in any fold."),
        "",
        "Every equation predicts a **cell effect**: how far one cell's log2 viability lies from the mean of the cells "
        "compared in the same drug-dose group. `dE2`, `dE1` and the like are a frozen checkpoint's term, centred within "
        "the group. All weights shown are from outer fold 0's training donors, which exclude the example cell's donor.",
        "",
    ]
    if cards:
        example = cards[0]["worked_example"]
        parts += [
            "## The worked example's cell",
            "",
            markdown_table(["", ""], [
                ["Cell model", f"{example['cell_model']} ({example['depmap_id']}), {example['lineage']}"],
                ["Compound and dose", f"{example['compound']} ({example['prism_broad_id']}) at {example['tested_concentration_uM']} µM"],
                ["Row", f"`{example['row_id']}`, held out in outer fold {example['outer_fold_of_the_cell']}"],
                ["zc", f"{num(example['zc_log10_concentration_minus_origin'], 6, True)} log10 µM"],
                ["E0 at this drug and dose", f"{num(example['E0_log2_fold_change'], 6, True)} log2 fold change"],
            ]),
            "",
            "The same row is used for every finalist. Its measured value is not shown: one cell's outcome stays local.",
            "",
            "To recompute a number below from the saved weights (local, not in Git):",
            "",
            "```bash",
            "python src/equation_search.py example",
            "```",
            "",
        ]
    for i, card in enumerate(cards, 1):
        row = card["table_row"]
        parts += [
            f"## {i}. `{card['formula']}`",
            "",
            "```",
            card["equation"],
            "```",
            "",
            markdown_table(["Inner-fold error", "Held-out error", "− scaled E2", "− E0", "Folds below scaled E2",
                            "Weights", "Best in inner folds", "Selected"],
                           [[num(row.get("inner_cv_error")), num(row.get("held_out_error")),
                             num(row.get("held_out_minus_scaled_E2"), 5, True), num(row.get("held_out_minus_E0"), 5, True),
                             f"{row.get('folds_below_scaled_E2')} of 5", row.get("weights"),
                             f"{row.get('times_best_in_inner_folds')} of 5", f"{row.get('times_selected')} of 5"]]),
            "",
            "**Terms**",
            "",
            markdown_table(["Symbol", "Definition", "Unit"], [[f"`{t['symbol']}`", t["definition"], t["unit"]]
                                                               for t in card["terms"]]),
            "",
            "**Worked example**",
            "",
            _example_markdown(card["worked_example"]),
            "",
            f"Weights: `{card['weights_file']}`, SHA-256 `{card['weights_sha256']}`.",
            "",
        ]
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# Controls: shuffled data and planted effects
# ---------------------------------------------------------------------------

def controls_markdown(data):
    controls, result, plan = data["controls"], data["result"], data["plan"]
    declared, budget = controls["declared"], result["budget"]
    shuffles = controls.get("shuffles")
    parts = [
        "# Equation search 1: controls",
        "",
        "Generated by `python src/equation_search_report.py write` from `controls.json`.",
        "",
        "The whole procedure, comparator included, was rerun on data where the answer is known.",
        "",
        "## Budget",
        "",
        f"- Declared: {budget['cpu_seconds_declared'] / 3600:.1f} CPU-hours. Used: {budget['cpu_seconds_used'] / 3600:.2f} CPU-hours.",
        f"- Datasets completed: {budget['datasets_completed']} (the real outcomes, {declared['planted_runs']} planted "
        f"and {declared['shuffles']} shuffled were declared).",
        "- Stopped early: " + ("no." if not budget["stopped"] else
                               f"yes, {budget['stopped']['reason']}; {len(budget['stopped']['datasets_not_attempted'])} "
                               "datasets were not attempted."),
        "",
        "## Shuffled data: how often the search finds a gain in noise",
        "",
        plan["controls"]["shuffle"],
        "",
    ]
    if shuffles:
        n = shuffles["runs"]
        spread = shuffles["procedure_minus_E0"]
        naive = shuffles["best_single_formula_by_held_out_error_minus_E0"]
        parts += [
            markdown_table(["Question", f"Shuffled datasets (of {n})", "Share"], [
                ["Apparent gain: pooled procedure − E0 at most −0.004",
                 round(shuffles["fraction_with_apparent_gain_over_E0"] * n), percent(shuffles["fraction_with_apparent_gain_over_E0"])],
                ["Any gain over E0 with a pooled interval below zero",
                 round(shuffles["fraction_with_any_gain_over_E0_and_interval_below_zero"] * n),
                 percent(shuffles["fraction_with_any_gain_over_E0_and_interval_below_zero"])],
                ["A new equation selected in any fold",
                 round(shuffles["fraction_selecting_a_new_equation_in_any_fold"] * n),
                 percent(shuffles["fraction_selecting_a_new_equation_in_any_fold"])],
                ["The full rule against scaled E2 passes",
                 round(shuffles["fraction_passing_rule_against_scaled_E2"] * n),
                 percent(shuffles["fraction_passing_rule_against_scaled_E2"])],
                ["Without nesting: the best single formula by held-out error gains 0.004 over E0",
                 round(shuffles["fraction_where_best_single_formula_by_held_out_error_gains_delta_over_E0"] * n),
                 percent(shuffles["fraction_where_best_single_formula_by_held_out_error_gains_delta_over_E0"])],
            ]),
            "",
            f"Pooled procedure − E0 over the shuffles: mean {num(spread['mean'], 5, True)}, "
            f"from {num(spread['min'], 5, True)} to {num(spread['max'], 5, True)}. "
            f"Best single formula by held-out error − E0: mean {num(naive['mean'], 5, True)}, "
            f"lowest {num(naive['min'], 5, True)}.",
            "",
        ]
    else:
        parts += ["No shuffled dataset was completed within the budget.", ""]
    parts += ["## Planted effects: does the search find a real one", "", plan["controls"]["planted"]["what"] + ".", ""]
    rows = []
    for key, entry in controls.get("planted", {}).items():
        scenario = key.split("@")[0]
        n = entry["runs"]
        picked = ", ".join(f"`{k}` × {v}" for k, v in sorted(entry["selected_formulas"].items(), key=lambda kv: -kv[1]))
        rows.append([scenario, entry["truth"], entry["magnitude"], n,
                     f"{round(entry['fraction_selecting_a_new_equation_in_any_fold'] * n)} of {n}",
                     f"{round(entry['fraction_passing_rule_against_scaled_E2'] * n)} of {n}",
                     num(entry["mean_procedure_minus_scaled_E2"], 5, True), num(entry["mean_procedure_minus_E0"], 5, True),
                     picked])
    if rows:
        parts += [markdown_table(["Scenario", "Planted truth", "Magnitude", "Datasets", "New equation selected",
                                  "Rule against scaled E2 passes", "Mean procedure − scaled E2", "Mean procedure − E0",
                                  "Selected per fold (formula × folds)"], rows), "",
                  "Expected: " + plan["controls"]["planted"]["expected"] + ".", ""]
    else:
        parts += ["No planted dataset was completed within the budget.", ""]
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# Biological plausibility: the pre-recorded panel
# ---------------------------------------------------------------------------

def _call(entry):
    if entry is None:
        return "–"
    if "spearman" not in entry:
        return f"inconclusive ({entry.get('why', '')}; {entry['cells']} cells)"
    return f"{entry['call']}: ρ = {num(entry['spearman'], 3, True)} ({interval(entry['interval_95'], 3)}), {entry['cells']} cells"


def biomarker_markdown(data):
    check, panel = data["biomarkers"], data["panel"]
    by_id = {a["id"]: a for a in panel["associations"]}
    sources = panel["sources"]
    scored = [a for a in check["associations"] if a["status"] == "scored"]
    other = [a for a in check["associations"] if a["status"] != "scored"]
    models = list(scored[0]["model_implied"]) if scored else []
    summary_ = check["summary"]

    def tally(counts):
        return ", ".join(f"{counts.get(k, 0)} {k}" for k in ("agreement", "contradiction", "inconclusive"))

    parts = [
        "# Equation search 1: biological plausibility check",
        "",
        "Generated by `python src/equation_search_report.py write` from `biomarker-check.json` and `biomarker-panel.json`.",
        "",
        f"The panel of {summary_['associations']} published drug–biomarker associations was committed before any "
        f"equation was fitted (panel SHA-256 `{check['panel_sha256']}`). {summary_['scored']} are scored; "
        f"{summary_['context_only']} are context only, because the source gives no numerical viability measurement "
        "with units, or concerns a different measurement.",
        "",
        "Everything here is **viability**. Nothing in the panel or the models measures RNA change or morphology, and "
        "the one entry whose published number is an RNA measurement is context only.",
        "",
        "Two columns are kept apart and never merged:",
        "",
        "- **Measured**: the correlation, in the GDSC2 development cells, between the gene's pretreatment expression "
        "and measured log2 viability. It says whether the published association is visible in this screen at all.",
        "- **Model-implied**: the same correlation with a model's *predicted* cell effect, from weights that never saw "
        "the cell's donor. It says whether the model carries the association.",
        "",
        "A negative ρ means higher expression goes with lower viability (more sensitive). *Agreement* and "
        "*contradiction* need a 95% interval that excludes zero; anything else is inconclusive.",
        "",
        "## Counts",
        "",
    ]
    count_rows = []
    if "measured_in_gdsc2_development_data" in summary_:
        m = summary_["measured_in_gdsc2_development_data"]
        count_rows.append(["Measured viability (GDSC2 development data)", tally(m["all_scored"]),
                           tally(m["independent_of_the_training_screen"])])
    for name, m in summary_["model_implied"].items():
        count_rows.append([f"Model-implied: `{name}`", tally(m["all_scored"]), tally(m["independent_of_the_training_screen"])])
    parts += [markdown_table(["", f"All {summary_['scored']} scored",
                              f"The {summary_['scored_with_a_source_independent_of_the_training_screen']} whose source "
                              "does not reuse the training screen (PRISM)"], count_rows), "",
              "Sources that used GDSC or CTRP response data are marked under *Flags* in each entry below. Where a "
              "source used GDSC, agreement of the *measured* column is not independent of it.", "",
              "## Scored associations", ""]
    for a in scored:
        info = by_id[a["id"]]
        cites = "; ".join(f"{sources[s]['citation']} PMID {sources[s]['pmid']} (response data: "
                          f"{sources[s]['response_data_from']}; checked from {sources[s]['checked_from']})"
                          for s in info["sources"])
        parts += [
            f"### {a['id']}. {a['compound']} and {a['gene']}",
            "",
            markdown_table(["", ""], [
                ["Expected", info["expected_direction"]],
                ["Source's cell context", info["cell_context"]],
                ["Source's endpoint", info["evidence"]],
                ["Source", cites],
                ["Flags", "; ".join(a["flags"]) if a["flags"] else "none"],
                ["Tested here", f"{a['tested_concentration_uM']} µM; {a['cell_context_used']}"],
                ["Measured viability", _call(a["measured_in_gdsc2_development_data"])],
            ] + [[f"Model-implied: `{m}`", _call(a["model_implied"][m])] for m in models]),
            "",
        ]
    parts += ["## Not scored", "",
              markdown_table(["Id", "Compound", "Gene", "Expected", "Status", "Why", "Flags"],
                             [[a["id"], a["compound"], a["gene"], a["expected_direction"], a["status"], a.get("why") or "",
                               "; ".join(a["flags"]) if a["flags"] else ""] for a in other]), ""]
    return "\n".join(parts)


RENDERERS = {"equation-results.md": results_markdown, "finalists.md": finalists_markdown,
             "controls.md": controls_markdown, "biomarker-check.md": biomarker_markdown}


def render(data):
    return {name: RENDERERS[name](data) for name in OUTPUTS}


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------

def command_write(args):
    directory = Path(args.dir)
    for name, text in render(load(directory)).items():
        (directory / name).write_text(text, encoding="utf-8")
        print(f"wrote {name} ({len(text.splitlines())} lines)")


def command_check(args):
    directory = Path(args.dir)
    problems = []
    for name, text in render(load(directory)).items():
        path = directory / name
        if not path.exists():
            problems.append(f"{name} is missing")
        elif path.read_text(encoding="utf-8") != text:
            problems.append(f"{name} differs from what the result files render to")
    print(json.dumps({"problems": problems, "matches": not problems}, indent=2))
    return 0 if not problems else 1


def command_summary(args):
    print(json.dumps(summary(load(Path(args.dir))), indent=1))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dir", default=str(EXP_DIR), help=argparse.SUPPRESS)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("write", help="write the markdown tables beside the result files")
    sub.add_parser("check", help="the committed markdown equals what the result files render to")
    sub.add_parser("summary", help="print the key numbers")
    args = parser.parse_args(argv)
    return {"write": command_write, "check": command_check, "summary": command_summary}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
