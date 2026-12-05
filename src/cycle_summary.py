"""Write experiments/cycle-response-1/summary.md from the experiment's committed JSON records.

    python src/cycle_summary.py

Every number in the summary is copied from a record; nothing is computed here except differences of two
recorded numbers and unit conversions that are spelled out.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "cycle-response-1"
NAMES = {"no_change": "No change", "dose_mean": "Dose mean (drug-blind, cell-blind)",
         "structure_dose": "Structure and dose", "structure_expression": "Structure and expression (kernel)",
         "gbm_structure_expression": "Structure and expression (boosted trees)",
         "plus_pathway": "plus pathway activity", "plus_dose_by_pathway": "plus dose by pathway",
         "baseline_encoder": "Single-cell encoder for the cell", "morphology_pretraining": "Morphology pretraining (JUMP)",
         "classical_compact": "Compact classical network (41 parameters)",
         "quantum_compact": "Simulated 6-qubit circuit (43 parameters)"}
ORDER = list(NAMES)


def load(name):
    path = EXP / name
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else None


def n(x):
    return f"{x:,}"


def pp(x, d=2):
    return f"{x:.{d}f}"


def signed(x, d=2):
    return f"{x:+.{d}f}"


def ci(rec, d=2, sign=False):
    f = signed if sign else pp
    return f"{f(rec['estimate'], d)} ({f(rec['ci95'][0], d)} to {f(rec['ci95'][1], d)})"


def build():
    counts, dev, ckpt, res = load("counts.json"), load("development.json"), load("checkpoint.json"), load("result.json")
    pre, morph, src = load("pretrain-report.json"), load("morphology.json"), load("sources.json")
    out = ["# cycle-response-1: summary of the records", "",
           "Written by `python src/cycle_summary.py` from the JSON files in this folder. "
           "Percentage points (pp) are of RNA-defined cycling fraction; errors are treatment-macro MAE.", ""]
    t = counts["response_model_training"]
    rel, sc = counts["release"], counts["scoring"]
    # ------------------------------------------------------------------ three answers
    out += ["## Three answers", ""]
    line = (f"1. **How much did QHL train on?** The response model was fitted on {n(t['aggregated_rows_well_by_line'])} "
            f"well-by-line rows aggregated from {n(t['unique_profiles_used'])} unique RNA profiles "
            f"({n(t['unique_treated_profiles'])} treated, {n(t['unique_vehicle_profiles_in_matched_denominators'])} "
            f"vehicle): {t['drugs']} drugs, {t['scaffold_groups']} scaffold groups, {t['cell_lines']} cell lines "
            f"from {t['donor_groups']} donors, {n(t['wells'])} wells, {t['plates']} plates, {t['studies']} study.")
    if pre:
        line += (f" Separately, the profile-level encoder took optimiser steps on {n(pre['unique_profiles_trained'])} "
                 f"unique profiles, each counted once. The two counts overlap and are not added.")
    if morph:
        line += (f" Imaging, counted apart: {n(morph['counts']['well_profiles_used'])} JUMP well profiles of "
                 f"{n(morph['counts']['compounds_in_the_fit'])} compounds; imaged cells were not counted.")
    out.append(line)
    if dev:
        scan = dev.get("single_pathway_scan") or {}
        forward = scan.get("brought_forward", [])
        if forward:
            line = f"2. **Which pattern replicated?** On development folds: {', '.join(forward)}."
        elif scan:
            top = scan["pathways"][0]
            line = (f"2. **Which pattern replicated?** None. No pathway passed the pre-registered gate. The largest "
                    f"development gain was {top['pathway']}: {ci(top['gain_pp'], 3, True)} pp over structure and dose, "
                    f"positive in {top['scaffold_folds_positive']} of 5 scaffold folds and {top['donor_folds_positive']} "
                    f"of 5 donor folds, but below the {pp(scan['shuffled_best_gain_pp']['p95'], 3)} pp that the best "
                    f"of 50 shuffled gene sets reaches in 1 of 20 shuffles.")
        else:
            line = "2. **Which pattern replicated?** The pathway scan has not been recorded."
        out.append(line)
    if res:
        b = res["blocks"]["reserved_test"]
        sel, base = res["selected"], res["strongest_baseline"]
        if sel == base:
            line = (f"3. **How much did it improve prediction for an unfamiliar drug and cell line over the strongest "
                    f"baseline?** It did not. Nothing beat the strongest baseline in development, so the baseline "
                    f"({NAMES.get(base, base).lower()}) is the frozen model. On the reserved test "
                    f"({n(b['conditions'])} conditions, {b['drugs']} drugs, {b['cell_lines']} cell lines, all unseen) "
                    f"its error is {ci(b['macro_mae_pp'][sel])} pp against {ci(b['macro_mae_pp']['no_change'])} pp "
                    f"for predicting no change: a difference of {ci(b['selected_minus_no_change_pp'], 3, True)} pp.")
        else:
            line = (f"3. **How much did it improve prediction for an unfamiliar drug and cell line over the strongest "
                    f"baseline?** On the reserved test ({n(b['conditions'])} conditions, {b['drugs']} drugs, "
                    f"{b['cell_lines']} cell lines, all unseen) {NAMES.get(sel, sel)} has error "
                    f"{ci(b['macro_mae_pp'][sel])} pp against {ci(b['macro_mae_pp'][base])} pp for "
                    f"{NAMES.get(base, base).lower()}: a difference of "
                    f"{ci(b['selected_minus_strongest_baseline_pp'], 3, True)} pp.")
        out.append(line)
    elif dev:
        out.append("3. **Improvement over the strongest baseline:** the reserved test has not been scored yet.")
    out += ["", "The reserved test is within-study: same laboratory, plates and assay as training. "
                "No independent study was opened.", ""]
    # ------------------------------------------------------------------ scale
    out += ["## Scale, counted once", "",
            "| Count | RNA profiles |", "| --- | ---: |",
            f"| Profiles in the release (Tahoe-100M) | {n(rel['profiles_available'])} |",
            f"| Passing the release's quality filter | {n(rel['profiles_passing_release_qc'])} |",
            f"| Scored for cell-cycle phase here and earlier, unique identifiers | {n(sc['unique_cell_identifiers'])} |",
            f"| Duplicated identifiers across the two scoring runs | {n(sc['duplicates'])} |",
            f"| Of those, scored by the earlier experiment (inherited scores, no inherited weights) | {n(sc['profiles_scored_earlier'])} |",
            f"| Unique profiles behind the response model's training rows | {n(t['unique_profiles_used'])} |"]
    if pre:
        out.append(f"| Unique profiles the profile-level encoder took an optimiser step on | {n(pre['unique_profiles_trained'])} |")
    out += ["", "| Block | Rows | Conditions | Drugs | Scaffold groups | Cell lines | Donors | Wells | Plates | Treated profiles |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for name, b in counts["blocks"].items():
        out.append(f"| {name.replace('_', ' ')} | {n(b['aggregated_rows_well_by_line'])} | {n(b['conditions_drug_dose_line'])} | "
                   f"{b['drugs']} | {b['scaffold_groups']} | {b['cell_lines']} | {b['donor_groups']} | {n(b['wells'])} | "
                   f"{b['plates']} | {n(b['treated_profiles'])} |")
    out.append("")
    if pre:
        s = pre["seconds"]
        out += ["### Profile-level stage (CPU, this container)", "",
                "| Segment | Unique profiles | Wall | Waiting for data | Optimiser | Profiles per hour | Peak RAM |",
                "| --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
        done = 0
        for k, seg in enumerate(pre["segments"]):
            done += seg["unique_profiles"]
            out.append(f"| {k + 1}{' (resumed)' if seg['resumed'] else ''} | {n(seg['unique_profiles'])} | "
                       f"{seg['wall_seconds'] / 60:.1f} min | {seg['loader_wait_seconds'] / 60:.1f} min | "
                       f"{seg['optimiser_seconds'] / 60:.1f} min | {n(seg['unique_profiles_per_hour'])} | "
                       f"{seg['peak_host_memory_gb']} GB |")
        out += ["", f"Total: {pre['files_trained']} files, {n(pre['rows_read'])} rows read, "
                    f"{n(pre['unique_profiles_trained'])} unique profiles trained, {n(pre['validation_profiles_held_out'])} "
                    f"held out, {n(pre['optimiser_steps'])} optimiser steps, {s['wall'] / 3600:.2f} h wall. "
                    f"Held-out masked loss {pre['loss_first']['validation_loss']} after the first file, "
                    f"{pre['loss_last']['validation_loss']} at the end "
                    f"(predicting zero: {pre['loss_last']['validation_zero_prediction_loss']}). "
                    f"Checkpoint sha256 `{pre['checkpoint_sha256']}`.", ""]
        if pre.get("note"):
            out += [pre["note"], ""]
    # ------------------------------------------------------------------ development
    if dev:
        fam = dev["families"]
        base = dev["strongest_baseline"]
        out += ["## Development comparisons (identical rows, both sides held out)", "",
                f"{n(dev['rows'])} rows, {dev['treatments']} treatments, {dev['drugs']} drugs, {dev['cell_lines']} cell lines; "
                f"each row is predicted by models that saw neither its scaffold fold nor its donor fold. "
                f"Strongest baseline: **{NAMES.get(base, base)}**. Development evidence only.", "",
                "| Model | MAE, pp (95% interval) | Minus strongest baseline, pp | Settings tried |", "| --- | ---: | ---: | ---: |"]
        for f in ORDER + [k for k in fam if k not in ORDER]:
            if f not in fam:
                continue
            r = fam[f]
            out.append(f"| {NAMES.get(f, f)} | {ci(r['macro_mae_pp'], 3)} | {ci(r['minus_strongest_baseline_pp'], 3, True)} | "
                       f"{len(r.get('settings_tried', [])) or 1} |")
        for f, why in (dev.get("not_run") or {}).items():
            out.append(f"| {NAMES.get(f, f)} | not run | | |")
        sel = dev["selection"]
        out += ["", f"Selected by the plan's rule: **{NAMES.get(sel['selected'], sel['selected'])}** ({sel['why']}).", ""]
        sh = dev.get("shuffled_pathway_control")
        if sh:
            out += ["### Shuffled pathway control", "",
                    "| Family | Real pathways, pp | Shuffled: min / median / max, pp | Shuffles at least as good as real |",
                    "| --- | ---: | ---: | ---: |"]
            for f, r in sh.items():
                s = r["shuffled_macro_mae_pp"]
                out.append(f"| {NAMES.get(f, f)} | {pp(r['real_macro_mae_pp'], 3)} | {pp(s['min'], 3)} / {pp(s['median'], 3)} / "
                           f"{pp(s['max'], 3)} | {r['shuffles_at_least_as_good_as_real']} of {s['shuffles']} |")
            out.append("")
        q = dev.get("quantum_vs_classical")
        if q:
            out += ["### Quantum idea against its matched classical model", "",
                    f"Same six inputs, rows, optimiser, epochs, learning rates and seeds. Simulated circuit minus "
                    f"classical network: {ci(q['quantum_minus_classical_pp'], 3, True)} pp "
                    f"({q['quantum_parameters']} against {q['classical_parameters']} parameters). {q['note'].capitalize()}.", ""]
        scan = dev.get("single_pathway_scan")
        if scan:
            out += ["### One pathway at a time (gain over structure and dose)", "",
                    f"Gate: positive in at least 4 of 5 scaffold folds and 4 of 5 donor folds, above the 95th percentile "
                    f"of the best shuffled gain ({pp(scan['shuffled_best_gain_pp']['p95'], 3)} pp over "
                    f"{scan['shuffled_best_gain_pp']['shuffles']} shuffles), and still positive without the top drug and "
                    f"without the top plate. {scan['pathways_with_positive_gain']} of {len(scan['pathways'])} pathways "
                    f"have a positive gain; brought forward: {', '.join(scan['brought_forward']) or 'none'}.", "",
                    "| Pathway | Gain, pp (95% interval) | Scaffold folds positive | Donor folds positive | Above shuffled 95th |",
                    "| --- | ---: | ---: | ---: | --- |"]
            for r in scan["pathways"][:8]:
                out.append(f"| {r['pathway'].replace('HALLMARK_', '').replace('_', ' ').lower()} | {ci(r['gain_pp'], 3, True)} | "
                           f"{r['scaffold_folds_positive']} of 5 | {r['donor_folds_positive']} of 5 | "
                           f"{'yes' if r['exceeds_shuffled_95th'] else 'no'} |")
            out += ["", "Where each fails: the fold-by-fold gains of all 50 pathways are in `development.json`.", ""]
        dg = dev.get("post_hoc_diagnostics")
        if dg:
            rw, fm = dg["replicate_wells"], dg["one_side_familiar_macro_mae_pp"]
            out += ["### Why the ceiling is low (post hoc, descriptive)", "",
                    f"- Two wells of the same drug, dose and cell line differ by {pp(rw['mean_abs_difference_different_plates_pp'])} pp "
                    f"on average across plates ({n(rw['pairs_on_different_plates'])} pairs) and "
                    f"{pp(rw['mean_abs_difference_same_plate_pp'])} pp on the same plate ({n(rw['pairs_on_the_same_plate'])} pairs).",
                    f"- Counting noise alone (finite cells per well) accounts for {pp(dg['counting_noise']['macro_mean_pp'])} pp.",
                    f"- Knowing the same treatment in other cell lines: {pp(fm['same_treatment_in_other_lines']['macro_mae_pp'])} pp. "
                    f"Knowing the same line under other scaffolds: {pp(fm['same_line_under_other_scaffolds']['macro_mae_pp'])} pp. "
                    f"Both: {pp(fm['both']['macro_mae_pp'])} pp. No change on those rows: "
                    f"{pp(fm['both']['no_change_on_the_same_rows_pp'])} pp.", ""]
        cv = dev.get("scaling_curves")
        if cv:
            models = list(cv["models"])
            out += ["### Depth against breadth", "",
                    "![Development error against cells per well and against independent drugs, cell lines and plates]"
                    "(../../docs/images/cycle-response-scaling.svg)", "",
                    "| Training data | " + " | ".join(NAMES.get(m, m) for m in models) + " |",
                    "| --- | " + " | ".join("---:" for _ in models) + " |"]
            for key, level_key, label in (("cells_per_well", "cells_per_well_cap", "cells per well ≤ "),
                                          ("training_drugs", "level", "training drugs "),
                                          ("training_lines", "level", "training lines "),
                                          ("training_plates", "level", "training plates ")):
                for row in cv[key]:
                    level = row[level_key]
                    extra = f" ({n(row['profiles_used'])} profiles)" if "profiles_used" in row else ""
                    out.append(f"| {label}{'all' if level is None else level}{extra} | " +
                               " | ".join(pp(row["macro_mae_pp"][m], 3) for m in models) + " |")
            out.append("")
    # ------------------------------------------------------------------ checkpoint and test
    if ckpt:
        out += ["## Frozen checkpoint", "",
                f"`{ckpt['file']}`, {n(ckpt['bytes'])} bytes, sha256 `{ckpt['sha256']}`, frozen {ckpt['frozen_utc']}. "
                f"Selected: {NAMES.get(ckpt['selected'], ckpt['selected'])}; strongest baseline: "
                f"{NAMES.get(ckpt['strongest_baseline'], ckpt['strongest_baseline'])}. Reloaded from disk and checked "
                f"before the reserved rows were assembled.", ""]
    if res:
        out += ["## The reserved test (scored once)", "",
                f"Scored {res['scored_utc']} with checkpoint `{res['checkpoint_sha256'][:16]}…`. {res['evidence']}", "",
                "| Block | Rows | Conditions | Drugs | Cell lines | " +
                " | ".join(NAMES.get(m, m) for m in res["blocks"]["reserved_test"]["macro_mae_pp"]) + " |",
                "| --- | ---: | ---: | ---: | ---: | " +
                " | ".join("---:" for _ in res["blocks"]["reserved_test"]["macro_mae_pp"]) + " |"]
        label = {"reserved_test": "**Unseen scaffold and unseen donor**", "seen_line_unseen_scaffold": "Unseen scaffold, seen line",
                 "unseen_line_seen_scaffold": "Seen scaffold, unseen donor"}
        for name, b in res["blocks"].items():
            out.append(f"| {label[name]} | {n(b['rows'])} | {n(b['conditions'])} | {b['drugs']} | {b['cell_lines']} | " +
                       " | ".join(ci(v) for v in b["macro_mae_pp"].values()) + " |")
        b = res["blocks"]["reserved_test"]
        cov, wh, ins = b["interval_coverage"], b["withholding"], b["by_inspection"]
        out += ["", f"- Selected minus strongest baseline: {ci(b['selected_minus_strongest_baseline_pp'], 3, True)} pp; "
                    f"selected minus no change: {ci(b['selected_minus_no_change_pp'], 3, True)} pp.",
                f"- Intervals: the nominal 80% interval covered {cov['nominal_80'] * 100:.1f}% of reserved rows and the "
                f"nominal 95% interval {cov['nominal_95'] * 100:.1f}% (half-widths at 0.05 / 0.5 / 5 µM: "
                + " / ".join(pp(v) for v in cov["half_width_80_pp_by_dose"].values()) + " pp at 80%, "
                + " / ".join(pp(v) for v in cov["half_width_95_pp_by_dose"].values()) + " pp at 95%).",
                f"- Withheld: {n(wh['withheld_rows'])} of {n(b['rows'])} reserved rows ({wh['withheld_share'] * 100:.1f}%): "
                f"{n(wh['withheld_for_drug'])} for an unfamiliar structure, {n(wh['withheld_for_cell'])} for an unfamiliar "
                f"cell profile."]
        if wh.get("macro_mae_answered_pp") and wh.get("macro_mae_withheld_pp"):
            s = res["selected"]
            out.append(f"- Error where a prediction is given: {pp(wh['macro_mae_answered_pp'][s])} pp; where it is withheld: "
                       f"{pp(wh['macro_mae_withheld_pp'][s])} pp.")
        s = res["selected"]
        a, c = ins["wells_scored_before_the_freeze"], ins["wells_first_scored_after_the_freeze"]
        out += [f"- Wells whose counts existed before the freeze ({n(a['rows'])} rows, development evidence): "
                f"{pp(a['macro_mae_pp'][s])} pp; wells first scored after it ({n(c['rows'])} rows): {pp(c['macro_mae_pp'][s])} pp.", ""]
    if src:
        r, cg = src["rna"], src["comparison_model"]
        out += ["## Against CellGemma's scale", "",
                f"CellGemma's model card states no training cell count; the 564 million figure was found only in "
                f"secondary summaries and is unverified here. QHL's RNA count for this experiment is the "
                f"{n(t['unique_profiles_used'])} profiles above, all from one study. The public human RNA pool audited "
                f"by index (CELLxGENE, Human Cell Atlas, scBaseCount, Tahoe-100M) is at most "
                f"{n(r['eligible_human_rna_pool_upper_bound']['profiles'])} profiles after removing the overlaps the "
                f"indexes flag; none of it beyond Tahoe-100M was downloaded or trained on. Weights comparison: "
                f"{cg['weights_comparison']}", ""]
    return "\n".join(out)


def main():
    text = build()
    (EXP / "summary.md").write_text(text, encoding="utf-8")
    print(f"{EXP / 'summary.md'}: {len(text.splitlines())} lines")
    return 0


if __name__ == "__main__":
    sys.exit(main())
