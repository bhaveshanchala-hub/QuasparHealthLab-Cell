"""helios-response-1: the one-page results table, written from the committed records.

    python src/helios_report.py

Reads experiments/helios-response-1/*.json and writes results.md. It computes nothing new.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import helios_study as hs  # noqa: E402
from helios_study import MATURE_B, PLASMA_LIKE, PREDICTORS, UNIT  # noqa: E402

RESULTS_MD = hs.EXP / "results.md"


def fmt(x, digits=3):
    return "n/a" if x is None else f"{x:.{digits}f}"


def pct(x, digits=1):
    return "n/a" if x is None else f"{100 * x:.{digits}f}%"


NAMES = {"zero_change": "Zero change", "cohort_mean_change": "Other patients' mean change",
         "personal_baseline": "Personal (baseline RNA)"}


def results_markdown(labels, reproduction, prediction, trace):
    lines = ["# helios-response-1: results on one page", "",
             "Public data: GSE243545 (Szymura et al., Nat Commun 2024). Research use only. Exploratory. "
             "A before/after difference without a control arm is not a vaccine effect.", ""]
    pairs = labels["pairs_with_enough_cells"]
    lines += ["## Pairs", "",
              f"- GEO lists {labels['geo_patients']} patients. {len(labels['patients_with_both_time_points'])} have "
              f"both time points at the sample level; {', '.join(labels['baseline_only'])} has baseline only.",
              f"- LPL-008 was split by hashtag: {labels['lpl008_hashtags']['baseline']} baseline cells, "
              f"{labels['lpl008_hashtags']['follow-up']} follow-up, {labels['lpl008_hashtags']['both']} both, "
              f"{labels['lpl008_hashtags']['neither']} neither.",
              f"- Pairs with at least {labels['minimum_cells']} tumor-clone cells per baseline half and at follow-up: "
              + "; ".join(f"{name} {pairs[name]['pairs']}" for name in pairs) + ".", ""]
    lines += ["## IGF1 (REPRODUCTION of a published result)", "",
              f"Verdict by the rule set beforehand: `{reproduction['verdict']}`.", "",
              "| Tumor population | Time | Cells | Cells with IGF1 | % expressing | Pooled value | Rank-sum p |",
              "| --- | --- | --- | --- | --- | --- | --- |"]
    for name in (PLASMA_LIKE, MATURE_B):
        pooled = reproduction["result"][name]["pooled_over_patients"]
        for when, label in (("baseline", "before"), ("follow_up", "after")):
            s = pooled[when]
            lines.append(f"| {name} | {label} | {s['cells']} | {s['cells_expressing']} | "
                         f"{fmt(s['percent_expressing'], 1)}% | {fmt(s['pooled_log2_cp10k'])} | "
                         f"{fmt(pooled['p_value'], 4) if when == 'follow_up' else ''} |")
    plasma = reproduction["result"][PLASMA_LIKE]
    lines += ["", f"Per patient, plasma-like, with at least {labels['minimum_cells']} cells at both time points: "
              f"{len(plasma['patients_with_enough_cells'])} patients; % expressing rose in "
              f"{len(plasma['patients_percent_expressing_up'])} and fell in "
              f"{len(plasma['patients_percent_expressing_down'])}.",
              "Published: increased in plasma cell-like clusters 5 and 10 (cluster 10 P = 0.018), not in B-cell "
              "clusters 0, 1 and 2; no numeric values published. Pooled value: " + UNIT + ".", ""]
    lines += ["## Held-out prediction test (exploratory)", ""]
    for key, t in prediction["tests"].items():
        lines += [f"**{key.capitalize()}: {t['population']}.** "
                  + (f"{len(t['patients_evaluable'])} patients, {t['eligible_genes']} genes. "
                     f"Reading: `{t['summary']['reading']}`." if t["status"] == "run" else t["status"]), ""]
        if t["status"] != "run":
            continue
        lines += ["| Predictor | Mean absolute error (log2) | Direction accuracy | Coverage |", "| --- | --- | --- | --- |"]
        for name in PREDICTORS:
            s = t["summary"][name]
            lines.append(f"| {NAMES[name]} | {fmt(s['mean_absolute_error'])} | {pct(s['direction_accuracy'])} | "
                         f"{pct(s['coverage'])} |")
        d = t["summary"]["paired_difference_in_error"]
        lines += ["", "Personal minus zero change: "
                  f"{fmt(d['personal_baseline_minus_zero_change']['mean'])} "
                  f"(95% interval {fmt(d['personal_baseline_minus_zero_change']['interval_95'][0])} to "
                  f"{fmt(d['personal_baseline_minus_zero_change']['interval_95'][1])}). Personal minus other patients' "
                  f"mean: {fmt(d['personal_baseline_minus_cohort_mean_change']['mean'])} "
                  f"({fmt(d['personal_baseline_minus_cohort_mean_change']['interval_95'][0])} to "
                  f"{fmt(d['personal_baseline_minus_cohort_mean_change']['interval_95'][1])}).", "",
                  "| Patient | Cells A / B / follow-up | Noise threshold | Genes changed | Zero | Other patients | Personal |",
                  "| --- | --- | --- | --- | --- | --- | --- |"]
        for patient, row in t["patients"].items():
            lines.append(f"| {patient} | {' / '.join(str(v) for v in row['cells'].values())} | "
                         f"{fmt(row['noise_threshold'], 2)} | {row['genes_changed']} of {row['genes']} | "
                         + " | ".join(fmt(row[name]['mean_absolute_error']) for name in PREDICTORS) + " |")
        lines.append("")
    row = trace["rows"][0]
    lines += ["## One row traced to its source", "",
              f"{row['patient']}, {row['gene']} ({row['ensembl_id']}), {row['population']}:", ""]
    for when, label in (("baseline", "Before"), ("follow_up", "After")):
        s = row[when]
        lines.append(f"- {label}: GEO {s['geo_rna_sample']} (`{s['rna_files'][0]}`), tumor clone from "
                     f"{s['geo_receptor_sample']}; {s['cells_in_population']} cells; {s['gene_umis_in_population']} "
                     f"{row['gene']} UMIs of {s['all_umis_in_population']:,}; value {fmt(s['value'], 4)}.")
    lines += [f"- Signed change: {row['signed_change']:+.4f} log2 units.", ""]
    return "\n".join(lines)


def main():
    page = results_markdown(hs.read_json(hs.LABELS), hs.read_json(hs.REPRODUCTION), hs.read_json(hs.PREDICTION),
                            hs.read_json(hs.TRACE))
    RESULTS_MD.write_text(page)
    print(page)


if __name__ == "__main__":
    main()
