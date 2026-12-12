#!/usr/bin/env python3
"""Partner validation 1: metadata-only feasibility checker and sample-size calculation.

A partner laboratory runs this on its own machine, on coded metadata only, BEFORE sharing anything:

    python src/partner_feasibility.py check --dir PARTNER_DIR [--bundle .data-cache/cell-pick-1/bundle]
    python src/partner_feasibility.py sample-size [--write]
    python src/partner_feasibility.py synthetic-example --out DIR     # SYNTHETIC files to practise with

`check` reads models.csv, panel.csv and profile_header.txt (plus, optionally, immune_candidates_meta.csv and
retrospective_manifest.csv), validates them against experiments/partner-validation-1/data-dictionary.json and
reports how many independent donor groups could enter the primary analysis. It never reads expression values or
outcomes: an outcome file, an outcome column, a clinical-outcome column or an identifier column is refused.
The report contains only codes and counts.

The four outcome domains (retrospective observations, tumour-cell response, immune recognition, clinical
outcomes) are kept apart: each has its own file and analysis, and clinical outcomes are refused everywhere."""
import argparse
import csv
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STUDY_DIR = ROOT / "experiments" / "partner-validation-1"
PRACTICE_DIR = STUDY_DIR / "practice"     # public compound and gene identifiers for practice files (no values)
DICT_PATH = STUDY_DIR / "data-dictionary.json"
SAMPLE_SIZE_PATH = STUDY_DIR / "sample-size.json"
SYNTHETIC_MARKER = "SYNTHETIC-README.txt"
TRAINING_EXPOSURE_H = 120   # PRISM HTS002 five-day protocol

PRIMARY_UM = 0.625          # PRISM dose code 2: the confirmatory hypothesis (the retrospective lead)
SECONDARY_UM = 10.0         # PRISM dose code 0: registered primary of cell-pick-1, where RNA did not help
DOSE_TOLERANCE = 0.10
PANEL_SIZE = 10
MIN_REPLICATES = 2
MIN_GENE_SHARE = 0.90       # share of the frozen model's genes that must be in the pretreatment profile

# Retrospective basis for the sample size (development data, PRISM HTS002 + DepMap 24Q4; docs/cell-pick.md and
# experiments/cell-pick-1/report.md). These are development estimates, not independent evidence.
BASIS = {
    "source": "cell-pick-1, dose code 2 (~0.625 uM), 66 held-out donor groups, 20 panels of 10 per cell",
    "rna_minus_drug_and_dose": -0.0070,
    "interval_95": [-0.0126, -0.0012],
    "n_donor_groups": 66,
    "panels_per_cell": 20,
    "drug_and_dose_mean_of_3": -1.482,
    "oracle_mean_of_3": -1.645,
    "random_mean_of_3": -0.269,
}
MCID = 0.05   # log2FC of the mean of 3 picks, about 3.4% lower viability per chosen compound


class Refused(ValueError):
    pass


def dictionary():
    return json.loads(DICT_PATH.read_text())


def _read_csv(p):
    with open(p, newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    if not rows:
        raise Refused(f"{p.name} is empty")
    header = [h.strip() for h in rows[0]]
    return header, [dict(zip(header, (c.strip() for c in r))) for r in rows[1:] if any(c.strip() for c in r)]


DATE_RE = re.compile(r"\b(19|20)\d\d[-/.](0?[1-9]|1[0-2])[-/.](0?[1-9]|[12]\d|3[01])\b|\b(0?[1-9]|[12]\d|3[01])[-/.]"
                     r"(0?[1-9]|1[0-2])[-/.](19|20)\d\d\b")
EMAIL_RE = re.compile(r"[^@\s]+@[^@\s]+\.[a-z]{2,}", re.I)


def _norm(col):
    return re.sub(r"[^a-z0-9]+", "_", col.lower()).strip("_")


def _refused_columns(header, d, allow_outcomes=False):
    bad = []
    groups = d["refused_everywhere"]
    for col in header:
        n = _norm(col)
        for kind in ("identifiers", "clinical_outcomes") + (() if allow_outcomes else ("outcomes_at_feasibility",)):
            if any(tok == n or tok in n.split("_") or n.startswith(tok) for tok in groups[kind]):
                bad.append((col, kind))
                break
    return bad


def _check_value(spec, v):
    t = spec["type"]
    if v == "":
        return "blank" if spec.get("required") else None
    if t == "code" or (t == "text" and spec.get("pattern")):
        return None if re.match(spec["pattern"], v) else "does not match the coded format"
    if t == "enum":
        return None if v in spec["values"] else f"not one of {', '.join(spec['values'])}"
    if t in ("number", "number_or_unknown", "integer"):
        if t == "number_or_unknown" and v == "unknown":
            return None
        try:
            x = float(v)
        except ValueError:
            return "not a number"
        if not math.isfinite(x) or ("min" in spec and x < spec["min"]):
            return "out of range"
        if t == "integer" and x != int(x):
            return "not a whole number"
    return None


def _validate_file(name, header, rows, spec, d, problems):
    cols = spec["columns"]
    for col, kind in _refused_columns(header, d):
        problems.append(f"{name}: column '{col}' is refused ({kind.replace('_', ' ')}); remove it")
    unknown = [c for c in header if c not in cols]
    if unknown:
        problems.append(f"{name}: columns not in the data dictionary: {unknown}")
    missing = [c for c, s in cols.items() if s.get("required") and c not in header]
    if missing:
        problems.append(f"{name}: required columns missing: {missing}")
    bad = Counter()
    for r in rows:
        for c, s in cols.items():
            if c in r:
                why = _check_value(s, r[c])
                if why:
                    bad[(c, why)] += 1
        for c, v in r.items():
            if DATE_RE.search(v or "") or EMAIL_RE.search(v or ""):
                bad[(c, "looks like a date or e-mail address (possible identifier)")] += 1
    for (c, why), n in sorted(bad.items()):
        problems.append(f"{name}: {n} value(s) in '{c}' {why}")


def _gene_ids(header_line):
    out = []
    for g in header_line[1:]:
        m = re.search(r"\((\d+)\)\s*$", g) or re.match(r"^(\d+)$", g.strip())
        out.append(m.group(1) if m else None)
    return out


def _bundle(bundle):
    if not bundle:
        return None
    b = Path(bundle)
    comps = json.loads((b / "compounds.json").read_text())
    genes = [ln.strip() for ln in (b / "gene_ids.txt").read_text().splitlines() if ln.strip()]
    manifest = json.loads((b / "manifest.json").read_text())
    def tested_at(c, um):
        return any(abs(float(v) - um) <= DOSE_TOLERANCE * um for v in (c.get("codes_with_dose") or {}).values())
    return {"broad_prefixes": {c["broad_id"][:13] for c in comps},
            "at_dose": {"primary": {c["broad_id"][:13] for c in comps if tested_at(c, PRIMARY_UM)},
                        "secondary": {c["broad_id"][:13] for c in comps if tested_at(c, SECONDARY_UM)}},
            "genes": genes, "gene_entrez": [e for e in _gene_ids(["model_code"] + genes)], "manifest": manifest}


def _dose_class(um):
    for label, ref in (("primary", PRIMARY_UM), ("secondary", SECONDARY_UM)):
        if abs(um - ref) <= DOSE_TOLERANCE * ref:
            return label
    return None


def check(directory, bundle=None):
    """Metadata-only feasibility report. Returns {"ok", "problems", "warnings", "summary", ...}."""
    d = dictionary()
    directory = Path(directory)
    files = {p.name for p in directory.iterdir() if p.is_file()}
    problems, warnings = [], []
    synthetic = SYNTHETIC_MARKER in files
    files.discard(SYNTHETIC_MARKER)
    if synthetic:
        warnings.append("SYNTHETIC example files: practice only, not a real laboratory and not evidence")
    step1 = {n for n, s in d["files"].items() if s["step"] == 1}
    later = {n for n, s in d["files"].items() if s["step"] > 1}
    for n in sorted(files & later):
        if d["files"][n]["step"] == 2:
            problems.append(f"{n} holds expression values, which are not needed (or shared) for feasibility; remove it")
        else:
            problems.append(f"{n} is an outcome file: outcomes are shared only after predictions are locked; remove it")
    for n in sorted(files - step1 - later):
        problems.append(f"{n} is not part of the feasibility package (only {', '.join(sorted(step1))})")
    for n in sorted(step1):
        if d["files"][n]["required"] and n not in files:
            problems.append(f"{n} is required")
    if problems and not ({"models.csv", "panel.csv"} <= files):
        return {"ok": False, "problems": problems, "warnings": warnings, "summary": None}
    tables = {}
    for n in sorted(files & step1):
        if n.endswith(".csv"):
            header, rows = _read_csv(directory / n)
            _validate_file(n, header, rows, d["files"][n], d, problems)
            tables[n] = rows
    hdr_line = []
    if "profile_header.txt" in files:
        lines = [ln for ln in (directory / "profile_header.txt").read_text(encoding="utf-8").splitlines() if ln.strip()]
        if len(lines) != 1:
            problems.append("profile_header.txt must hold the header line only (no expression values)")
        hdr_line = next(csv.reader([lines[0]])) if lines else []
        if hdr_line and hdr_line[0].strip() != "model_code":
            problems.append("profile_header.txt must start with model_code")
    models = tables.get("models.csv", [])
    panel = tables.get("panel.csv", [])
    model_codes = [m.get("model_code") for m in models]
    for c, k in Counter(model_codes).items():
        if k > 1:
            problems.append(f"models.csv: model code {c} appears {k} times")
    donor_of = {m.get("model_code"): m.get("donor_group_code") for m in models}
    orphans = sorted({r.get("model_code") for r in panel} - set(donor_of))
    if orphans:
        problems.append(f"panel.csv: {len(orphans)} model code(s) not in models.csv")
    imm = tables.get("immune_candidates_meta.csv", [])
    donors = set(donor_of.values())
    if imm and {r.get("donor_group_code") for r in imm} - donors:
        problems.append("immune_candidates_meta.csv: donor group codes not in models.csv")

    # genes
    b = _bundle(bundle)
    genes = [g for g in _gene_ids(hdr_line) if g] if hdr_line else []
    unparsed = sum(1 for g in _gene_ids(hdr_line) if g is None) if hdr_line else 0
    gene_report = {"columns": max(0, len(hdr_line) - 1), "with_entrez_id": len(genes), "without_entrez_id": unparsed}
    if b:
        have = set(genes)
        gene_report["model_genes"] = len(b["genes"])
        gene_report["model_genes_present"] = sum(g in have for g in b["gene_entrez"] if g)
        gene_report["model_genes_missing"] = gene_report["model_genes"] - gene_report["model_genes_present"]
        share = gene_report["model_genes_present"] / max(1, gene_report["model_genes"])
        gene_report["share_present"] = round(share, 4)
        gene_report["meets_coverage_rule"] = share >= MIN_GENE_SHARE
        if share < MIN_GENE_SHARE:
            problems.append(f"only {share:.1%} of the model's {gene_report['model_genes']} genes are in the profile "
                            f"header; the analysis plan requires at least {MIN_GENE_SHARE:.0%} (the frozen model fills "
                            "absent genes with the training median, so low coverage would turn RNA-guided picks into "
                            "imputed picks)")
        elif gene_report["model_genes_missing"]:
            warnings.append(f"{gene_report['model_genes_missing']} model genes are absent from the header; the frozen "
                            "model fills them with the training median, as fixed in the bundle")
    elif hdr_line:
        warnings.append("no frozen bundle given: gene coverage and compound support cannot be verified here")

    # donor eligibility
    by_donor = defaultdict(list)
    for m in models:
        by_donor[m.get("donor_group_code")].append(m)
    status = {}
    for dg, ms in by_donor.items():
        ov = {m.get("overlaps_training_donors") for m in ms}
        if len(ov) > 1:
            status[dg] = "contradictory_overlap_statements"
        elif ov != {"no"}:
            status[dg] = "overlap_yes" if ov == {"yes"} else "overlap_unknown"
        elif any(m.get("profile_planned") != "yes" for m in ms):
            status[dg] = "no_pretreatment_profile"
        else:
            status[dg] = "eligible"

    # panels at the registered concentrations
    per_model = defaultdict(lambda: {"primary": set(), "secondary": set()})
    support = Counter()
    exposures = Counter()
    for r in panel:
        try:
            um = float(r.get("concentration_um", "nan"))
            reps = int(float(r.get("replicate_wells", "0")))
        except ValueError:
            continue
        exposures[r.get("exposure_h", "")] += 1
        cls = _dose_class(um)
        cid = r.get("compound_id", "")
        if b:
            if not cid.startswith("BRD-"):
                sup = "unverifiable_inchikey"
            elif cid[:13] not in b["broad_prefixes"]:
                sup = "not_in_model"
            elif cls and cid[:13] not in b["at_dose"][cls]:
                sup = "in_model_not_trained_at_this_dose"
            else:
                sup = "supported"
        else:
            sup = "unverifiable_without_bundle"
        support[sup] += 1
        if cls and reps >= MIN_REPLICATES and sup not in ("not_in_model", "in_model_not_trained_at_this_dose"):
            per_model[r.get("model_code")][cls].add(cid[:13] if cid.startswith("BRD-") else cid)
    donor_counts = {}
    for dg in by_donor:
        best = {k: max((len(per_model[m["model_code"]][k]) for m in by_donor[dg]), default=0)
                for k in ("primary", "secondary")}
        donor_counts[dg] = best
    eligible = [dg for dg, s in status.items() if s == "eligible"]
    primary_ready = [dg for dg in eligible if donor_counts[dg]["primary"] >= PANEL_SIZE]
    secondary_ready = [dg for dg in eligible if donor_counts[dg]["secondary"] >= PANEL_SIZE]
    off = sum(k for e, k in exposures.items() if e not in ("unknown", "") and _float(e) is not None
              and abs(_float(e) - TRAINING_EXPOSURE_H) > 24)
    if off:
        warnings.append(f"{off} panel row(s) use an exposure more than 24 h from the {TRAINING_EXPOSURE_H} h training "
                        "protocol; they stay eligible but are reported as a pre-specified subgroup (SAP section 6)")
    if exposures.get("unknown"):
        warnings.append(f"{exposures['unknown']} panel row(s) have unknown exposure")
    target = targets()
    n = len(primary_ready)
    if n >= target["confirmatory_donor_groups"]:
        verdict = "adequate for the confirmatory primary analysis"
    elif n >= target["minimum_useful_donor_groups"]:
        verdict = "useful but underpowered: can rule out a large benefit, cannot confirm a small one"
    elif n >= 5:
        verdict = "pilot only: estimates variability and logistics; no conclusion about benefit"
    else:
        verdict = "not feasible for the primary analysis as planned"
    summary = {
        "models": len(models), "donor_groups": len(by_donor),
        "donor_group_status": dict(Counter(status.values())),
        "eligible_donor_groups": len(eligible),
        "eligible_with_10_compounds_at_primary_dose": n,
        "eligible_with_10_compounds_at_secondary_dose": len(secondary_ready),
        "panel_rows_by_support": dict(support),
        "lineages": dict(Counter(m.get("oncotree_lineage") for m in models)),
        "model_types": dict(Counter(m.get("model_type") for m in models)),
        "genes": gene_report,
        "immune_recognition_substudy_donor_groups": len({r.get("donor_group_code") for r in imm}),
        "retrospective_datasets": len(tables.get("retrospective_manifest.csv", [])),
        "verdict": verdict,
        "targets": target,
    }
    if tables.get("retrospective_manifest.csv"):
        warnings.append("retrospective datasets are analysed only as a labelled retrospective replay, never as "
                        "validation evidence")
    return {"format": "qhl-partner-feasibility/1", "ok": not problems, "synthetic": synthetic, "problems": problems, "warnings": warnings,
            "summary": summary, "metadata_only": True,
            "note": "Feasibility from coded metadata only. No expression values or outcomes were read."}


def _float(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def targets():
    """The committed recommendation (sample-size.json); recomputed only if the file is missing."""
    if SAMPLE_SIZE_PATH.exists():
        return json.loads(SAMPLE_SIZE_PATH.read_text())["recommendation"]
    return sample_size()["recommendation"]


# ------------------------------------------------------------------------------------------- sample size

def _n_paired(delta, sigma, alpha=0.05, power=0.8):
    """Smallest n for a two-sided paired t-test (exact noncentral t) to detect a mean difference `delta`."""
    import numpy as np
    from scipy import stats
    with np.errstate(all="ignore"):
        return _n_paired_inner(delta, sigma, alpha, power, stats)


def _n_paired_inner(delta, sigma, alpha, power, stats):
    for n in range(3, 100000):
        df = n - 1
        tcrit = stats.t.ppf(1 - alpha / 2, df)
        nc = abs(delta) / sigma * math.sqrt(n)
        if 1 - stats.nct.cdf(tcrit, df, nc) + stats.nct.cdf(-tcrit, df, nc) >= power:
            return n
    return None


def _n_equivalence(margin, sigma, alpha=0.05, power=0.8, true_delta=0.0):
    """Smallest n for TOST equivalence within +/-margin (normal approximation with a t-correction)."""
    from scipy import stats
    for n in range(3, 100000):
        df = n - 1
        se = sigma / math.sqrt(n)
        t = stats.t.ppf(1 - alpha, df)
        p = (stats.t.cdf((margin - true_delta) / se - t, df) - stats.t.cdf(-(margin + true_delta) / se + t, df))
        if p >= power:
            return n
    return None


def _detectable(n, sigma, alpha=0.05, power=0.8):
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if _n_paired(mid, sigma, alpha, power) <= n:
            hi = mid
        else:
            lo = mid
    return hi


def sample_size():
    hw = (BASIS["interval_95"][1] - BASIS["interval_95"][0]) / 2
    sd_avg = hw * math.sqrt(BASIS["n_donor_groups"]) / 1.96
    sd_single = sd_avg * math.sqrt(BASIS["panels_per_cell"])
    sigmas = [round(sd_avg, 3), 0.05, 0.075, round(sd_single, 3)]
    deltas = [abs(BASIS["rna_minus_drug_and_dose"]), 0.025, MCID, 0.10]
    headroom = BASIS["drug_and_dose_mean_of_3"] - BASIS["oracle_mean_of_3"]
    grid = [{"sd_of_donor_differences": s, "true_benefit": dl,
             "donor_groups_for_80pct_power": _n_paired(dl, s), "donor_groups_for_90pct_power": _n_paired(dl, s, power=0.9)}
            for s in sigmas for dl in deltas]
    equiv = [{"sd_of_donor_differences": s, "margin": MCID, "donor_groups_for_80pct_power": _n_equivalence(MCID, s)}
             for s in sigmas]
    detect = [{"donor_groups": n, **{f"sd_{s}": round(_detectable(n, s), 4) for s in sigmas}} for n in (10, 20, 30, 40, 60)]
    conf = _n_paired(MCID, sigmas[-1])
    return {
        "format": "qhl-partner-sample-size/1",
        "endpoint": "per donor group: mean measured log2FC of Helios's 3 picks minus that of drug-and-dose's 3 picks "
                    "(lower = stronger response), at ~0.625 uM",
        "basis": dict(BASIS, derived_sd_donor_average_of_20_panels=round(sd_avg, 4),
                      derived_sd_single_panel_upper=round(sd_single, 4),
                      headroom_drug_and_dose_to_oracle=round(headroom, 3),
                      retrospective_gain_as_share_of_headroom=round(abs(BASIS["rna_minus_drug_and_dose"]) / headroom, 3),
                      how_sd_was_derived="SD of donor-level differences backed out of the reported 95% interval "
                                         "(half-width x sqrt(66) / 1.96) for donors averaged over 20 panels; a donor "
                                         "with one panel of 10 is bounded above by that x sqrt(20), assuming panels "
                                         "independent. The partner SD is unknown and is the main uncertainty."),
        "mcid": {"value": MCID, "why": "about 3.4% lower viability per chosen compound; about 30% of the "
                                       "drug-and-dose-to-oracle headroom at this dose; differences smaller than this do "
                                       "not change which compounds a laboratory would test"},
        "superiority_grid": grid, "equivalence_grid": equiv, "detectable_benefit_at_80pct_power": detect,
        "recommendation": {
            "confirmatory_donor_groups": conf,
            "minimum_useful_donor_groups": 20,
            "statement": f"{conf} eligible donor groups give 80% power to detect a benefit of {MCID} log2FC even at "
                         f"the pessimistic SD ({sigmas[-1]}), and about 80% power to show equivalence within "
                         f"+/-{MCID} if there is no benefit. 20 donor groups can detect about "
                         f"{round(_detectable(20, sigmas[-1]), 3)} at that SD. The retrospective effect "
                         f"({abs(BASIS['rna_minus_drug_and_dose'])}) cannot be confirmed by any single partner: it "
                         f"would need {_n_paired(deltas[0], sigmas[0])} to {_n_paired(deltas[0], sigmas[-1])} donor "
                         "groups. A partner study can only show whether RNA-guided picking gives a practically "
                         "meaningful benefit."},
    }


# ------------------------------------------------------------------------------------------ synthetic example

def practice_identifiers():
    """The public identifiers practice files use, so the coordinator's frozen bundle can verify and use them without
    the laboratory holding the bundle: 14 compounds tested at the primary concentration (PRISM Broad ids) and the
    bundle's 19,193 gene columns (DepMap labels "SYMBOL (Entrez id)"). Identifiers only; no values. See
    experiments/partner-validation-1/practice/README.md."""
    import gzip
    comps = [ln.strip() for ln in (PRACTICE_DIR / "compounds.txt").read_text().splitlines() if ln.strip()]
    genes = [ln.strip() for ln in gzip.decompress((PRACTICE_DIR / "genes.txt.gz").read_bytes()).decode().splitlines()
             if ln.strip()]
    return comps, genes


def synthetic_example(out, n_donors=24, seed=7, bundle=None, practice=False):
    """SYNTHETIC coded metadata for practising the checker. Not a real laboratory, not evidence.

    With a frozen bundle, or with ``practice=True`` (the committed public identifiers, no bundle needed), the panel
    uses compounds and genes the model knows (public Broad ids and Entrez ids), so the practice report shows what a
    feasible package looks like; otherwise the ids are made up."""
    import random
    rng = random.Random(seed)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    lineages = ["Bowel", "Pancreas", "Lung", "Breast", "Ovary/Fallopian Tube"]
    b = _bundle(bundle)
    if b:
        comps = sorted(b["at_dose"]["primary"])[:14]
        gene_cols = [g for g in b["genes"]]
    elif practice:
        comps, gene_cols = practice_identifiers()
    else:
        comps = [f"BRD-K{rng.randrange(10**7, 10**8):08d}" for _ in range(14)]
        gene_cols = ["TP53 (7157)", "KRAS (3845)", "EGFR (1956)"]
    with open(out / "models.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["model_code", "donor_group_code", "model_type", "oncotree_lineage", "site_band",
                    "donor_treatment_band", "passage_band", "overlaps_training_donors", "profile_planned"])
        for i in range(n_donors):
            w.writerow([f"M{1000 + i}", f"D{500 + i}", "organoid", lineages[i % 5], rng.choice(["primary", "metastasis"]),
                        rng.choice(["treatment_naive", "pretreated"]), "6-15", "no" if i % 8 else "unknown", "yes"])
    with open(out / "panel.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["model_code", "compound_id", "concentration_um", "exposure_h", "readout", "replicate_wells", "vehicle"])
        for i in range(n_donors):
            for c in comps[: 10 + i % 5]:
                w.writerow([f"M{1000 + i}", c, "0.625", "120", "viability_atp", "3", "DMSO"])
    with open(out / "profile_header.txt", "w", newline="") as fh:
        csv.writer(fh).writerow(["model_code"] + gene_cols)
    (out / "SYNTHETIC-README.txt").write_text("SYNTHETIC example files for practising the feasibility check. Not real "
                                              "data and not evidence. The checker labels its report SYNTHETIC while this file is present.\n")
    return {"written": str(out), "synthetic": True}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check")
    c.add_argument("--dir", required=True)
    c.add_argument("--bundle")
    s = sub.add_parser("sample-size")
    s.add_argument("--write", action="store_true")
    e = sub.add_parser("synthetic-example")
    e.add_argument("--out", required=True)
    e.add_argument("--bundle")
    a = ap.parse_args(argv)
    if a.cmd == "check":
        out = check(a.dir, a.bundle)
    elif a.cmd == "sample-size":
        out = sample_size()
        if a.write:
            (STUDY_DIR / "sample-size.json").write_text(json.dumps(out, indent=1) + "\n")
    else:
        out = synthetic_example(a.out, bundle=a.bundle)
    print(json.dumps(out, indent=1))
    return 0 if out.get("ok", True) else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Refused as error:
        sys.exit(f"refused: {error}")
