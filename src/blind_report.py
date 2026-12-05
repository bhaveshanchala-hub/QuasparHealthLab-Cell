"""Write experiments/blind-comparison-1/summary.md from the committed records. Reads no outcome and no matrix.

    python src/blind_report.py            # write summary.md
    python src/blind_report.py --check    # fail if summary.md is not what the records give

Before the lock is complete the page is a status page (panel, audit, locked predictions, what is missing).
After ``python src/blind_compare.py score`` has written result.json, it also holds the result and the
case table. It is kept apart from blind_compare.py so the scorer's file does not change after the lock.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "blind-comparison-1"
SUMMARY = EXP / "summary.md"
NAMES = OrderedDict(qhl="QHL (frozen)", cellgemma="CellGemma + conversion",
                    cellgemma_reference_only="CellGemma reference only + conversion", zero_change="Zero change")
STRATA = {"new_pairing_of_familiar_components": "new pairing of familiar components",
          "new_scaffold_and_new_donor": "new scaffold and new donor", "mixed": "mixed",
          "familiar_components": "familiar components", "unknown": "unknown"}


def read(name):
    path = EXP / name
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=OrderedDict) if path.exists() else None


def table(header, rows, right=()):
    out = ["| " + " | ".join(header) + " |",
           "| " + " | ".join("---:" if i in right else "---" for i in range(len(header))) + " |"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def pp(v, digits=2, signed=False):
    if v is None or v == "":
        return "–"
    return f"{v:+.{digits}f}" if signed else f"{v:.{digits}f}"


def ci(rec, signed=False):
    if rec is None:
        return "–"
    lo, hi = rec["ci95"]
    return f"{pp(rec['mean'], signed=signed)} ({pp(lo, signed=signed)} to {pp(hi, signed=signed)})"


def share(v):
    return "–" if v is None else f"{100 * v:.1f}%"


def panel_section(panel):
    c = panel["counts"]
    out = ["## The panel (chosen from metadata only)", "",
           f"Source: MIX-Seq, {panel['source']['paper']}; figshare {panel['source']['doi']}. Only the README, the "
           "supplementary tables and, from each archive, `classifications.csv` and `genes.tsv` were read "
           "(by byte range). No expression matrix was fetched.", "", "The written rule:", ""]
    out += [f"- **{k.replace('_', ' ')}**: {v}" for k, v in panel["rule"].items()]
    out += ["", f"**{c['cases']} cases**: {c['drugs']} drugs, {c['cell_lines']} cell lines from {c['donors']} donors, "
                f"{c['experiment_rows']} drug × line × experiment rows. {c['cases_measured_in_more_than_one_experiment']} "
                f"cases were measured in more than one experiment (independent repeats); "
                f"{c['cases_with_at_least_100_cells_in_every_arm']} have at least 100 cells in every arm; "
                f"{c['same_drug_same_experiment_cell_line_pairs']:,} same-drug, same-dose, same-experiment cell-line pairs.",
            ""]
    by_drug = Counter(x["drug"] for x in panel["cases"])
    exps = {d: sorted({e for x in panel["cases"] if x["drug"] == d for e in x["experiments"]}, key=int) for d in by_drug}
    rows = []
    for d in sorted(by_drug):
        r = panel["drugs"][d]
        listed = ", ".join(r["cellgemma_listed_in"]) or "–"
        rows.append([d, f"{r['dose_uM']:g}", by_drug[d], ", ".join(exps[d]), r["qhl_status"].replace("_", " "),
                     r["cellgemma_status"] + (f" ({listed})" if r["cellgemma_listed_in"] else "")])
    out += [table(["Drug", "Dose (µM)", "Cases (cell lines)", "Experiments", "QHL: drug", "CellGemma: drug"], rows,
                  right=(1, 2)), ""]
    out += ["Rows left out by the rule:", ""]
    out += [f"- {v:,}: {k}" for k, v in c["excluded_experiment_rows"].items()]
    return out


def audit_section(panel):
    c = panel["counts"]
    lines = panel["cell_lines"]
    used = {x["depmap_model"] for x in panel["cases"]}
    q = Counter(lines[a]["qhl_status"] for a in used)
    g = Counter(lines[a]["cellgemma_status"] for a in used)
    out = ["## Prior exposure of each model", "",
           "QHL's training set is known exactly (the development folds of cycle-response-1). CellGemma's is known "
           "only from its model card. A drug or line is marked *listed* for CellGemma when it appears in a "
           "fine-tuning study whose lists could be read (Tahoe-100M, EmeraldBay, and the three sci-Plex 3 lines "
           "the card names). Everything else is **unknown**, never \"new\": the card publishes no held-out "
           "splits, sci-Plex 3 is sealed here and its drug list was not read, the LINCS L1000 compound list could "
           "not be fetched from this environment, and it could not be established whether MIX-Seq cells are in "
           "the pretraining corpora.", "",
           f"Cell lines: for QHL {q.get('trained', 0)} in training and {q.get('new_donor', 0)} from a new donor"
           + (f" ({sum(v for k, v in q.items() if k not in ('trained', 'new_donor'))} other)"
              if set(q) - {"trained", "new_donor"} else "")
           + f"; for CellGemma {g.get('listed', 0)} listed and {g.get('unknown', 0)} unknown.", ""]
    rows = []
    for key, n in c["by_both"].items():
        qs, gs = key.replace("QHL ", "").split(" / CellGemma ")
        rows.append([STRATA[qs], STRATA[gs], n])
    out += [table(["QHL stratum", "CellGemma stratum", "Cases"], rows, right=(2,)), "",
            f"Reported separately, as asked: **new pairing of familiar components** "
            f"({c['by_qhl_stratum'].get('new_pairing_of_familiar_components', 0)} cases for QHL; "
            f"{c['by_cellgemma_stratum'].get('familiar_components', 0)} for CellGemma) and **new scaffold plus new "
            f"donor** ({c['by_qhl_stratum'].get('new_scaffold_and_new_donor', 0)} cases for QHL; for CellGemma no "
            f"case can be asserted new, so that cell is *unknown*, {c['by_cellgemma_stratum'].get('unknown', 0)} cases)."]
    return out


def predictions_section(panel, lock):
    out = ["## Predictions", ""]
    qhl = read("predictions-qhl.json")
    if qhl:
        reasons = Counter(r["reasons"][0].split(":")[0] for r in qhl["predictions"] if r["abstained"])
        by_dose = OrderedDict()
        dose = {x["case_id"]: x["dose_uM"] for x in panel["cases"]}
        for r in qhl["predictions"]:
            if not r["abstained"]:
                by_dose.setdefault(dose[r["case_id"]], set()).add(r["prediction_pp"])
        out += [f"**QHL.** Checkpoint sha256 `{qhl['model_version']['checkpoint_sha256']}` verified against the frozen "
                f"record; selected model `{qhl['model_version']['selected_model']}`; called through `predict_one`, "
                f"unchanged. Answered {qhl['answered']} of {len(qhl['predictions'])} cases "
                f"({100 * qhl['answered'] / len(qhl['predictions']):.1f}%); abstained on {qhl['abstained']} "
                f"(first reason: " + ", ".join(f"{k} {v}" for k, v in reasons.most_common()) + ").", "",
                "The frozen model is the average change at each dose, the same for every drug and cell line:", "",
                table(["Dose (µM)", "QHL prediction (pp)"],
                      [[f"{d:g}", ", ".join(pp(v, signed=True) for v in sorted(vs))] for d, vs in sorted(by_dose.items())],
                      right=(0, 1)), "",
                "It cannot order two cell lines given the same drug and dose; every such pair it answers is a tie.", ""]
    conv = read("conversion.json")
    if conv:
        d = conv["development"]
        rows = [[k + (" (chosen)" if k == conv["chosen"] else ""), pp(v["out_of_fold_mae_pp"]),
                 f"{v['out_of_fold_pearson']:.3f}", pp(v["intercept_pp"], 3, True), pp(v["slope_pp_per_unit"], 2, True)]
                for k, v in conv["candidates"].items()]
        crit = conv["criteria"]
        out += ["**Conversion from expression to cycling fraction (development check).** Fitted on Tahoe-100M "
                f"development wells only: {d['rows']:,} well × line rows from {d['wells']} treated wells on {d['plates']} "
                f"plates, {d['drugs']} drugs, {d['cell_lines']} cell lines, {d['profiles']:,} treated single-cell "
                f"profiles. Mean absolute measured change on these rows (the error of predicting zero): "
                f"{pp(conv['zero_change_mae_pp'])} pp.", "",
                table(["Candidate", "Out-of-fold MAE (pp)", "Out-of-fold Pearson", "Intercept (pp)", "Slope (pp per unit)"],
                      rows, right=(1, 2, 3, 4)), "",
                f"Pass needs out-of-fold Pearson ≥ {crit['min_out_of_fold_pearson']} and out-of-fold MAE ≤ "
                f"{crit['max_out_of_fold_mae_share_of_zero_change']} × the zero-change MAE "
                f"({pp(crit['max_out_of_fold_mae_share_of_zero_change'] * conv['zero_change_mae_pp'])} pp). "
                + ("**Passed.** The conversion is frozen in `conversion.json`."
                   if conv["passed"] else "**Failed** (the correlation passes, the error does not). Under the plan no "
                   "conversion is used, so CellGemma's output cannot be turned into a cycling-fraction prediction."), ""]
        diag = read("conversion-diagnostics.json")
        if diag and not conv["passed"]:
            a, b = diag["pre_registered_chosen"], diag["post_hoc_variant"]

            def cells(d):
                return [pp(d["out_of_fold_mae_pp"]), f"{d['share_of_zero_change_mae']:.2f}", f"{d['out_of_fold_pearson']:.2f}",
                        share(d["share_within_5_pp"]), share(d["share_within_10_pp"]),
                        f"{d['rows_changing_at_least_5_pp']['share_of_zero_change_mae']:.2f}",
                        share(d["direction_right_where_change_is_at_least_2_counting_sd"]["share"])]

            out += ["*Post hoc, development rows only (computed after the failure; used for nothing).* The check was "
                    f"hard to pass on these rows: the changes are small (zero-change MAE {pp(diag['zero_change_mae_pp'])} "
                    f"pp), the allowed error was {pp(diag['allowed_mae_pp'])} pp, and counting noise alone gives a perfect "
                    f"conversion {pp(diag['counting_floor_mae_pp'])} pp.", "",
                    table(["Conversion", "Out-of-fold MAE (pp)", "Share of zero-change MAE", "Pearson", "Rows within 5 pp",
                           "Rows within 10 pp", "Share of zero-change MAE, rows changing ≥ 5 pp",
                           "Direction right, rows changing ≥ 2 counting SD"],
                          [["Pre-registered (`" + a["feature"] + "`)"] + cells(a),
                           ["Not pre-registered: separate S and G2/M slopes"] + cells(b)], right=tuple(range(1, 8))), "",
                    "The variant in the second row was looked at after the failure, on the rows it would be judged on. "
                    "It is shown to size the gap, not as a passing conversion: it also misses the pre-registered bar.", ""]
    ref = read("predictions-cellgemma-reference-only.json")
    if ref:
        values = [r["prediction_pp"] for r in ref["predictions"] if r["prediction_pp"] is not None]
        if values:
            out += [f"**Reference-only control.** The same conversion applied to CellGemma's reference prediction "
                    f"alone (no generation): {len(values)} cases, from {pp(min(values), signed=True)} to "
                    f"{pp(max(values), signed=True)} pp, mean {pp(sum(values) / len(values), signed=True)} pp.", ""]
    out += check2_section()
    inputs = read("cellgemma-inputs.json")
    cg = read("predictions-cellgemma.json")
    if inputs:
        pins = inputs["pins"]
        out += [f"**CellGemma.** `{pins['model_id']}` at revision `{pins['revision']}`, decoder `{pins['decoder']}`. "
                f"Weights, decoder, reference shift and tokenizer are pinned by sha256 in `cellgemma-inputs.json`. "
                f"{inputs['prompts']['cases']} prompts, sha256 `{inputs['prompts']['sha256']}`"
                + (f", {inputs['prompts']['tokens']['median']:,} tokens each (median)" if inputs["prompts"].get("tokens")
                   else "") + ".", ""]
        if cg:
            reasons = Counter(r["reasons"][0].split(":")[0] for r in cg["predictions"] if r["abstained"])
            out += [f"Answered {cg['answered']} of {len(cg['predictions'])} cases; abstained on {cg['abstained']}"
                    + (" (" + ", ".join(f"{k} {v}" for k, v in reasons.most_common()) + ")." if reasons else "."), ""]
        else:
            out += ["**Not run.** CellGemma has 7.7 billion parameters (15.5 GB of weights); it does not fit the "
                    "4-CPU, 15 GB machine this work runs on, and needs a rented GPU. No GPU has been rented."
                    + ("" if conv and conv["passed"] else " Without a conversion that passed, running it would not "
                       "yield a scorable prediction, so there is nothing to rent a GPU for yet."), ""]
    return out


def lock_section(lock):
    out = ["## Lock", ""]
    if not lock:
        return out + ["Not locked yet."]
    e = lock["entries"]
    out += [f"First locked {lock['first_locked_utc']}; updated {lock['updated_utc']}. "
            + ("**Complete.**" if lock["complete"] else "**Not complete**: missing " + ", ".join(
                f"`{m}`" for m in lock["missing"]) + ". The scorer refuses to read outcomes until it is.")
            + f" Outcomes: {lock['outcomes']}.", ""]
    rows = [["Case list", f"`{e['cases_sha256']}`"], ["Plan", f"`{e['plan_sha256']}`"],
            ["Conversion", f"`{e['conversion_sha256']}`" if e["conversion_sha256"] else
             f"none frozen: the check failed (record `{e['conversion_check']['record_sha256']}`)"],
            ["QHL checkpoint", f"`{e['qhl_checkpoint_sha256']}`"],
            ["CellGemma revision", f"`{e['cellgemma']['revision']}`"],
            ["CellGemma prompts", f"`{e['cellgemma_prompts_sha256']}`"], ["Tolerance", f"{e['tolerance_pp']:g} pp"]]
    rows += [[f"Scoring rule: `{f}`", f"`{d}`"] for f, d in e["scoring_rule_sha256"].items()]
    rows += [[f"Predictions: {NAMES[n]}", f"`{p['sha256']}` ({p['answered']} answered, {p['abstained']} abstained)"]
             for n, p in lock["predictions"].items()]
    return out + [table(["Locked item", "sha256"], rows)]


def check2_section():
    """Conversion check 2: separately versioned, within Tahoe-100M."""
    plan, res = read("conversion-check-2/plan.json"), read("conversion-check-2/result.json")
    if not plan:
        return []
    d, c = plan["disclosure"], plan["conversion"]["coefficients"]
    out = ["**Conversion check 2 (separately versioned; check 1 above is preserved unchanged).** A three-number "
           f"conversion, {pp(c['intercept_pp'], 3, True)} pp {pp(c['slope_s_pp_per_unit'], 1, True)} × dS "
           f"{pp(c['slope_g2m_pp_per_unit'], 1, True)} × dG, fitted only on check 1's 2,378 inspected rows and "
           f"committed with the well rule and scoring rule before any fresh well was read. It is scored once on "
           f"{d['new_treated_wells']} previously unused development treated wells ({d['wells_per_plate']} per plate; "
           f"{d['new_drugs']} drugs and {d['new_scaffold_groups']} scaffold groups new to check 1). **Within-Tahoe "
           f"only:** all {d['plates_shared_with_check_1']} plates, the same {d['cell_lines_eligible']} cell lines "
           f"({d['donors_eligible']} donors) and the same {d['vehicle_wells_shared_with_check_1']} vehicle wells are "
           "shared with check 1. Pass rule unchanged: Pearson ≥ 0.80 and error ≤ half the zero-change error on the "
           "fresh rows.", ""]
    if not res:
        return out + ["Not scored yet.", ""]
    cov = res["covered"]

    def v(rec, signed=False, digits=2):
        return f"{pp(rec['value'], digits, signed)} ({pp(rec['ci95'][0], digits, signed)} to {pp(rec['ci95'][1], digits, signed)})"

    out += [f"Scored once, {res['scored_utc']}: {res['rows']:,} fresh rows from {cov['treated_wells']} wells, "
            f"{cov['drugs']} drugs, {cov['scaffold_groups']} scaffold groups, {cov['cell_lines']} cell lines.", "",
            table(["Measure (fresh rows)", "Value (95% interval)", "Criterion", ""],
                  [["Conversion MAE, pp", v(res["conversion_mae_pp"]), f"≤ {pp(res['allowed_mae_pp'])} pp",
                    "passes" if res["mae_passes"] else "**misses**"],
                   ["Zero-change MAE, pp", v(res["zero_change_mae_pp"]), "", ""],
                   ["Ratio (conversion ÷ zero change)", v(res["ratio_conversion_to_zero_change"], digits=3), "≤ 0.5",
                    ""],
                   ["Pearson", v(res["pearson"], digits=3), "≥ 0.80",
                    "passes" if res["pearson_passes"] else "**misses**"]], right=(1,)), "",
            f"**{'Passed' if res['passed'] else 'Missed'}.** Counting floor on these rows "
            f"{pp(res['counting_floor_mae_pp'])} pp; {share(res['bootstrap_share_passing_both'])} of bootstrap draws "
            f"pass both criteria. {res['consequence']}", ""]
    return out


def missing_section(lock, result):
    """What stands between the present state and the table of numbers."""
    if result:
        return []
    conv, cg = read("conversion.json"), read("predictions-cellgemma.json")
    items = []
    if conv is None:
        items.append("The conversion's development check has not been run.")
    elif not conv["passed"]:
        res2 = read("conversion-check-2/result.json")
        if res2 and res2["passed"]:
            pass
        elif res2:
            items.append("**A conversion that passes a development check.** Check 1 failed, and the separately "
                         "versioned check 2 also missed on fresh Tahoe wells, so CellGemma has no cycling-fraction "
                         "prediction to score.")
        else:
            items.append("**A conversion that passes a development check.** The pre-registered one failed, so the "
                         "plan gives CellGemma no cycling-fraction prediction. Check 2 (a separately versioned "
                         "three-number conversion) is frozen and not yet scored.")
    if not cg:
        items.append("**CellGemma's generations.** They need a rented GPU; none has been rented.")
    if lock and not lock["complete"]:
        items.append("**A complete lock.** It holds QHL's and zero change's predictions; CellGemma's and the "
                     "reference-only control's are missing.")
    items.append("**The measured changes.** No MIX-Seq expression matrix has been fetched. The scorer reads them "
                 "once, after the lock is complete, so there is no table of measured values or errors yet.")
    return ["", "## What is missing", ""] + [f"{i}. {x}" for i, x in enumerate(items, 1)]


def summary_rows(s):
    rows = []
    same = s.get("same_cases", {})
    for m, label in NAMES.items():
        own = s.get("own_answered", {}).get(m)
        r = same.get(m)
        rows.append([label, share(s["answered_share"].get(m)), ci(r["mae_pp"]) if r else "–",
                     pp(r["drug_macro_mae_pp"]) if r else "–", share(r["within_tolerance_share"]) if r else "–",
                     f"{pp(own['mae_pp'])} (n = {own['cases']})" if own else "–"])
    return rows


def result_section(result):
    tol = result["tolerance_pp"]
    m = result["measured"]
    s = result["all_cases"]
    out = ["## Result", "",
           f"Scored once, {result['scored_utc']}. Measured change across the {s['cases']} cases: mean absolute "
           f"{pp(m['mean_abs_change_pp'])} pp, SD {pp(m['sd_pp'])} pp, 5th / 50th / 95th percentile "
           + " / ".join(pp(v, signed=True) for v in m["p5_p50_p95"]) + f" pp. Counting floor (the expected error of a "
           f"perfect predictor from finite cells alone): {pp(m['counting_floor_pp'])} pp.", "",
           f"Errors are on the {s['answered_by_both']} cases answered by both QHL and CellGemma. Tolerance: {tol:g} pp, "
           "fixed before unblinding.", "",
           table(["Model", "Answered (of all eligible)", "MAE, same cases (95% interval), pp", "Drug-macro MAE, pp",
                  f"Within {tol:g} pp", "MAE on its own answered cases, pp"], summary_rows(s), right=(1, 2, 3, 4, 5)), ""]
    diff = s.get("paired_difference_in_mae_pp", {})
    if diff:
        out += ["Paired differences in absolute error on the same cases (negative: the first is closer). 95% interval "
                "from a two-way cluster bootstrap over drugs and cell lines:", "",
                table(["Comparison", "Difference in MAE (95% interval), pp"],
                      [[k.replace("_minus_", " − ").replace("_", " "), ci(v, signed=True)] for k, v in diff.items()],
                      right=(1,)), ""]
    p = result["pairs"]
    out += ["### Ordering two cell lines given the same drug and dose", "",
            f"{p['pairs']:,} same-drug, same-experiment pairs; {p['responding_differently']:,} respond differently "
            f"({p['rule']}). Only those are scored.", "",
            table(["Model", "Correct", "Wrong", "Tied", "Not answered", "Correct of answered pairs",
                   "Correct of pairs not tied"],
                  [[NAMES[k], v["correct"], v["wrong"], v["tied"], v["not_answered"], share(v["accuracy"]),
                    share(v["accuracy_excluding_ties"])] for k, v in p["by_model"].items() if k in NAMES],
                  right=(1, 2, 3, 4, 5, 6)), ""]
    out += ["### By stratum and subset", ""]
    rows = []
    for name, sub in result["subsets"].items():
        if not sub.get("cases"):
            continue
        same = sub.get("same_cases", {})
        d = sub.get("paired_difference_in_mae_pp", {}).get("qhl_minus_cellgemma")
        rows.append([name.replace("_", " "), sub["cases"], sub.get("answered_by_both", 0),
                     share(sub["answered_share"]["qhl"]), share(sub["answered_share"]["cellgemma"]),
                     pp(same["qhl"]["mae_pp"]["mean"]) if "qhl" in same else "–",
                     pp(same["cellgemma"]["mae_pp"]["mean"]) if "cellgemma" in same else "–",
                     pp(same["zero_change"]["mae_pp"]["mean"]) if "zero_change" in same else "–", ci(d, signed=True)])
    out += [table(["Subset", "Cases", "Answered by both", "QHL answered", "CellGemma answered", "QHL MAE", "CellGemma MAE",
                   "Zero-change MAE", "QHL − CellGemma (95% interval)"], rows, right=tuple(range(1, 9))), "",
            "### By drug", ""]
    rows = []
    for d, r in result["by_drug"].items():
        rows.append([d, f"{r['dose_uM']:g}", r["cases"], pp(r["measured_mean_pp"], signed=True), pp(r["measured_sd_pp"])]
                    + [f"{pp(r[m]['mae_pp'])} ({r[m]['answered']})" if m in r else "–"
                       for m in ("qhl", "cellgemma", "zero_change")])
    out += [table(["Drug", "Dose (µM)", "Cases", "Measured mean (pp)", "Measured SD across lines (pp)",
                   "QHL MAE (answered)", "CellGemma MAE (answered)", "Zero-change MAE (answered)"], rows,
                  right=tuple(range(1, 8))), "",
            "Per-drug errors are on each model's own answered cases, so the columns of one row can cover different "
            "cases.", ""]
    if result.get("replicates", {}).get("cases"):
        r = result["replicates"]
        out += [f"Independent repeats: {r['cases']} cases were measured in more than one experiment; their measured "
                f"changes differ by {pp(r['mean_abs_difference_between_experiments_pp'])} pp on average.", ""]
    if "conversion_ceiling" in result:
        c = result["conversion_ceiling"]
        out += [f"Conversion ceiling (not a prediction: {c['what']}): MAE {pp(c['mae_pp'])} pp, Pearson "
                f"{c['pearson']:.3f}, within tolerance {share(c['within_tolerance_share'])}.", ""]
    path = EXP / "result-table.csv"
    if path.exists():
        with path.open(encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh))
        out += ["### Every case", "", "All values in percentage points. Blank: the model abstained "
                "(reasons are in `result-table.csv`).", "",
                table(["Drug", "Dose (µM)", "Cell line", "QHL prediction", "CellGemma + conversion", "Measured change",
                       "QHL abs. error", "CellGemma abs. error"],
                      [[r["drug"], r["dose_uM"], r["cell_line"], r["qhl_prediction_pp"] or "–",
                        r.get("cellgemma_prediction_pp") or "–", r["measured_change_pp"], r["qhl_abs_error_pp"] or "–",
                        r.get("cellgemma_abs_error_pp") or "–"] for r in rows], right=(1, 3, 4, 5, 6, 7)), ""]
    return out


def build():
    plan, panel, lock, result = read("plan.json"), read("panel.json"), read("lock.json"), read("result.json")
    state = ("scored" if result else "locked, outcomes sealed" if lock and lock["complete"]
             else "partly locked, outcomes sealed" if lock else "not locked")
    out = ["# blind-comparison-1: frozen QHL against CellGemma on MIX-Seq", "",
           "Generated by `python src/blind_report.py` from the committed records. Research use only.", "",
           f"**Question.** {plan['question']}", "", f"**State: {state}.**", ""]
    if result:
        out += result_section(result) + [""]
    out += panel_section(panel) + [""] + audit_section(panel) + [""] + predictions_section(panel, lock) + lock_section(lock)
    out += missing_section(lock, result)
    final = read("conversion-final.json")
    if final:
        out += ["", "## Final status of the conversion", "", final["decision"],
                f"Continued in {final['continued_in']}."]
    out += ["", "## Limits", ""] + [f"- {x}" for x in plan["limits"]]
    return "\n".join(out).rstrip() + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    text = build()
    if args.check:
        if not SUMMARY.exists() or SUMMARY.read_text(encoding="utf-8") != text:
            raise SystemExit("summary.md is not what the records give; run python src/blind_report.py")
        print("summary.md matches the records")
        return 0
    SUMMARY.write_text(text, encoding="utf-8")
    print(f"wrote {SUMMARY.relative_to(ROOT)} ({len(text.splitlines())} lines)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
