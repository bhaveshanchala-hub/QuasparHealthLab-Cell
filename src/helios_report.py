"""helios-response-1: the one-page results table, written from the committed records.

    python src/helios_report.py

Reads experiments/helios-response-1/*.json and writes results.md. It reads no data: the only arithmetic is on
the committed cell counts (the plasma-like share of tumor-clone cells, and the share expressing IGF1 expected from
the change in mix alone).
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


def p_text(p):
    return "n/a" if p is None else "< 0.0001" if p < 0.0001 else f"{p:.4f}"


def in_words(reproduction):
    """The pooled numbers behind the verdict, as a sentence."""
    out = []
    for name, expected in ((PLASMA_LIKE, "the paper reports a rise"), (MATURE_B, "the paper reports no change")):
        pooled = reproduction["result"][name]["pooled_over_patients"]
        before, after = pooled["baseline"]["percent_expressing"], pooled["follow_up"]["percent_expressing"]
        if before is None or after is None:
            continue
        move = "rose" if after > before else "fell" if after < before else "did not move"
        p = "n/a" if pooled["p_value"] is None else f"{pooled['p_value']:.2g}"
        out.append(f"in {name} cells the share expressing IGF1 {move} from {before:.1f}% to {after:.1f}% "
                   f"(p = {p}; {expected})")
    return "Here, " + "; ".join(out) + "." if out else ""


def reading(reproduction):
    """What agrees and disagrees with the paper, and the part of the all-tumor change that the mix accounts for.
    Each line is written only when the committed counts support it."""
    result = reproduction["result"]
    names = (PLASMA_LIKE, MATURE_B, "tumor intermediate", hs.ALL_TUMOR)
    if any(n not in result for n in names):
        return []
    plasma, mature, _, whole = (result[n]["pooled_over_patients"] for n in names)
    percent = lambda q, when: q[when]["percent_expressing"]  # noqa: E731
    if any(percent(result[n]["pooled_over_patients"], w) is None or not whole[w]["cells"]
           for n in names for w in ("baseline", "follow_up")):
        return []
    lines = []
    if all(percent(plasma, w) > 5 * percent(mature, w) for w in ("baseline", "follow_up")):
        lines.append("- Agrees with the paper: IGF1 is expressed mostly in plasma-like tumor cells and hardly in mature "
                     "B tumor cells.")
    if percent(plasma, "follow_up") <= percent(plasma, "baseline"):
        lines.append("- Disagrees with the paper: no rise inside plasma-like tumor cells."
                     + (" A small rise in mature B tumor cells, which depends on where the marker-score margin is set."
                        if percent(mature, "follow_up") > percent(mature, "baseline") else ""))
    share = [100 * plasma[w]["cells"] / whole[w]["cells"] for w in ("baseline", "follow_up")]
    mix = sum(result[n]["pooled_over_patients"]["follow_up"]["cells"] * percent(result[n]["pooled_over_patients"], "baseline")
              for n in names[:3]) / whole["follow_up"]["cells"]
    lines.append(f"- Composition, kept apart from RNA: plasma-like cells are {share[0]:.1f}% of tumor-clone cells before "
                 f"and {share[1]:.1f}% after. With each population's baseline share expressing IGF1 and the follow-up "
                 f"mix of populations, {mix:.1f}% of tumor-clone cells would express IGF1; "
                 f"{percent(whole, 'follow_up'):.1f}% do."
                 + (" The rise across all tumor-clone cells is accounted for by the mix."
                    if percent(whole, "follow_up") > percent(whole, "baseline") and mix >= percent(whole, "follow_up") else ""))
    return lines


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
              f"- Pairs reconstructed with at least {labels['minimum_cells']} cells in each baseline half and at "
              f"follow-up: " + "; ".join(f"{name} {pairs[name]['pairs']}" for name in pairs) + "."]
    lpl008 = labels.get("counts", {}).get("LPL-008")
    if lpl008 and "follow-up" in lpl008:
        lines.append(f"- Tumor cells are the patient's dominant B-cell receptor clone. LPL-008 has "
                     f"{lpl008['baseline']['tumor_clone_cells']} such cells before and "
                     f"{lpl008['follow-up']['tumor_clone_cells']} after, so it gives no usable tumor pair.")
    target = labels.get("lpl002_published_target")
    if target and not target["agrees"]:
        lines.append(f"- Disagreement with the paper: for LPL-002 the heavy chain printed as the vaccine target "
                     f"({target['published_cdr3']}, {target['source']}) is not the most frequent clone in GEO "
                     f"({target['dominant_cdr3_in_geo']}). The other eight idiotype sequences are not public.")
    if labels.get("geo_label_quirks"):
        lines.append("- GEO label quirk: " + "; ".join(labels["geo_label_quirks"]) + ".")
    lines.append("")
    lines += ["## IGF1 (REPRODUCTION of a published result)", "",
              f"Verdict by the rule set beforehand: `{reproduction['verdict']}`. "
              + in_words(reproduction), "",
              "| Tumor population | Time | Cells | Cells with IGF1 | % expressing | Pooled value | Rank-sum p |",
              "| --- | --- | --- | --- | --- | --- | --- |"]
    for name in (PLASMA_LIKE, MATURE_B, hs.ALL_TUMOR):
        pooled = reproduction["result"][name]["pooled_over_patients"]
        for when, label in (("baseline", "before"), ("follow_up", "after")):
            s = pooled[when]
            lines.append(f"| {name} | {label} | {s['cells']} | {s['cells_expressing']} | "
                         f"{fmt(s['percent_expressing'], 1)}% | {fmt(s['pooled_log2_cp10k'])} | "
                         f"{p_text(pooled['p_value']) if when == 'follow_up' else ''} |")
    plasma = reproduction["result"][PLASMA_LIKE]
    lines += ["", f"- Per patient, plasma-like, with at least {labels['minimum_cells']} cells at both time points: "
              f"{len(plasma['patients_with_enough_cells'])} patients; % expressing rose in "
              f"{len(plasma['patients_percent_expressing_up'])} and fell in "
              f"{len(plasma['patients_percent_expressing_down'])}."]
    lines += reading(reproduction)
    lines += ["- Other label settings: " + "; ".join(f"{key.replace('_', ' ')}: `{value['verdict']}`"
                                                    for key, value in reproduction["sensitivity"].items()) + ".",
              "- Published: increased in plasma cell-like clusters 5 and 10 (cluster 10 P = 0.018), not in B-cell "
              "clusters 0, 1 and 2. No numeric value is published, and the authors' cluster labels are not public, so "
              "these are marker-score groups, not their clusters. Pooled value: " + UNIT + ".", ""]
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
