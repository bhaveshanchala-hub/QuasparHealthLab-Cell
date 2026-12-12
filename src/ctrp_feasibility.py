#!/usr/bin/env python3
"""CTRPv2 as a possible independent test of scaled E2: a feasibility check from metadata only.

The question is whether CTRPv2 could confirm the development finding of the E2
scale experiment (scaled E2 against E0) before anyone at QHL opens a CTRPv2
outcome. This module reads compound, cell-line and protocol metadata and never
an outcome: no viability value, no curve parameter, no AUC.

Order of work, enforced by the code:

1. ``register``   records CTRPv2 in the study registry as reserved for
                  confirmation, before any study file is read.
2. ``inspect``    reads metadata files placed in the local study folder and
                  writes the feasibility report (aggregates only).
3. ``check``      re-checks the committed report against the committed inputs.

Outcome-bearing files and columns are listed in ``RESERVED`` and are refused by
name. Nothing here fits, tunes or scores a model.
"""

import argparse
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import study_import as si  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
STUDY, RELEASE = "CTRP", "v2.0_2015_ctd2_expanded"
EXP_DIR = ROOT / "experiments" / "ctrpv2-feasibility-1"
REPORT_PATH = EXP_DIR / "feasibility.json"
LOCAL_DIR = si.STUDY_ROOT / "ctrpv2"
REGISTRY_COMMITTED = ROOT / "experiments" / "data-manifests" / "study-registry.json"
MANIFEST_COMMITTED = ROOT / "experiments" / "data-manifests"
CANONICAL_URL = "https://ctd2-data.nci.nih.gov/Public/Broad/CTRPv2.0_2015_ctd2_ExpandedDataset/"
LAMBDA_CANDIDATE = ROOT / "experiments" / "gdsc2-e2-scale-dev-1" / "candidate.json"
E2_SCALE_RESULT = ROOT / "experiments" / "gdsc2-e2-scale-dev-1" / "result.json"

# Files and columns that carry outcomes. They are never opened, parsed or stored.
RESERVED = {
    "files": ("v20.data.curves_post_qc.txt", "v20.data.per_cpd_post_qc.txt", "v20.data.per_cpd_pre_qc.txt",
              "v20.data.per_cpd_avg.txt", "v20.data.per_cpd_well.txt"),
    "columns": ("cpd_pred_pv", "cpd_avg_pv", "area_under_curve", "apparent_ec50_umol", "pred_pv_high_conc",
                "raw_value_log2", "bsub_value_log2", "dmso_zscore_log2", "cpd_expt_avg_log2", "p1_center",
                "p2_slope", "p3_total_decline", "p4_baseline"),
    "column_prefixes": ("auc", "ec50", "ic50", "pv_", "viability"),
}
DOSE_TOLERANCE = 1.10
MIN_GROUP = 10
PROTOCOL = {
    "assay": "CellTiter-Glo (ATP luminescence)", "exposure_h": 72, "plate": "1,536-well",
    "dose_series": "16 concentrations, twofold dilution from the compound's top concentration, in duplicate",
    "source": "Seashore-Ludlow B et al., Cancer Discov 2015;5(11):1210-23 (PMID 26482930); "
              "Rees MG et al., Nat Chem Biol 2016;12(2):109-16 (PMID 26656090)",
}


def reservation_manifest():
    """Version 1: written before any CTRPv2 file is read. It names the source and what stays unopened."""
    return {
        "format": si.STUDY_MANIFEST_FORMAT, "study": STUDY, "release": RELEASE, "manifest_version": 1,
        "role": "reserved_confirmation",
        "role_reason": "registered before any file of the study was read. Outcomes unopened; usable to confirm a "
                       "checkpoint frozen before opening, on donors the checkpoint never saw. Public data: unopened "
                       "by QHL, not blinded to the field.",
        "source": {"canonical_url": CANONICAL_URL, "publications": PROTOCOL["source"]},
        "files": [], "outcomes_read": False,
        "endpoints": [{"kind": "viability", "timing": "post_treatment", "status": "reserved",
                       "note": "percent viability per concentration (cpd_pred_pv, cpd_avg_pv) and curve summaries "
                               "(area_under_curve, apparent_ec50_umol); never read"}],
        "assay": PROTOCOL,
        "reserved": {"files": list(RESERVED["files"]), "columns": list(RESERVED["columns"]),
                     "column_prefixes": list(RESERVED["column_prefixes"])},
    }


def register(when=None, registries=(REGISTRY_COMMITTED, si.REGISTRY_PATH), manifest_dirs=(MANIFEST_COMMITTED,
                                                                                         si.MANIFEST_DIR)):
    """Record CTRPv2 as reserved for confirmation. Idempotent; never lowers a role the release has earned."""
    manifest = si.finalize_manifest(reservation_manifest())
    when = when or si.now_utc()
    for directory in manifest_dirs:
        si.write_manifest(manifest, directory)
    out = {}
    for path in registries:
        registry = si.load_registry(path)
        key = si.release_key(STUDY, RELEASE)
        if key not in registry["releases"]:
            si.register_release(registry, manifest, when=when)
            si.save_registry(registry, path)
        shown = Path(path).resolve()
        shown = str(shown.relative_to(ROOT)) if shown.is_relative_to(ROOT) else shown.name
        out[shown] = registry["releases"][key]["role"]
    return {"release": si.release_key(STUDY, RELEASE), "manifest_sha256": manifest["manifest_sha256"], "roles": out}


def require_reserved(registries=(REGISTRY_COMMITTED, si.REGISTRY_PATH)):
    """Refuse to read any study file unless the release is registered and still unopened."""
    for path in registries:
        registry = si.load_registry(path)
        if not si.confirmation_allowed(registry, STUDY, RELEASE):
            raise SystemExit(f"Refused: {si.release_key(STUDY, RELEASE)} is not registered as reserved in {path}")


def is_reserved_name(name):
    base = Path(name).name.lower()
    return base in RESERVED["files"] or base.startswith("v20.data.")


def is_reserved_column(name):
    low = name.strip().lower()
    return low in RESERVED["columns"] or any(low.startswith(p) for p in RESERVED["column_prefixes"])


# ---------------------------------------------------------------------------
# Reading metadata tables (never an outcome)
# ---------------------------------------------------------------------------

def read_meta_table(path):
    """Rows of a tab- or comma-separated metadata table. A reserved file or column stops the read."""
    path = Path(path)
    if is_reserved_name(path.name):
        raise SystemExit(f"Refused: {path.name} holds outcomes and stays unopened")
    with open(path, newline="", encoding="utf-8-sig") as handle:
        header = handle.readline()
        delimiter = "\t" if header.count("\t") >= header.count(",") else ","
        columns = [c.strip() for c in next(csv.reader([header], delimiter=delimiter))]
        reserved = [c for c in columns if is_reserved_column(c)]
        if reserved:
            raise SystemExit(f"Refused: {path.name} has outcome columns ({', '.join(reserved)}); nothing was read")
        rows = [dict(zip(columns, (v.strip() for v in values)))
                for values in csv.reader(handle, delimiter=delimiter) if values]
    return columns, rows


def nominal_doses(top_um, points=16, factor=2.0):
    """The protocol's dilution series from the top concentration, in uM, highest first."""
    return [float(top_um) / factor ** k for k in range(points)]


def match_doses(nominal, tested, tolerance=DOSE_TOLERANCE):
    """Each PRISM-tested concentration with the nearest nominal CTRP concentration, when within the tolerance."""
    out = []
    for t in tested:
        best = min(nominal, key=lambda n: abs(math.log(n / t)))
        fold = max(best / t, t / best)
        if fold <= tolerance:
            out.append({"prism_tested_uM": t, "ctrp_nominal_uM": best, "fold_difference": round(fold, 4)})
    return out


def compound_table(rows, by_inchikey, tested_doses, parent, names_of=None):
    """Structure identity and dose compatibility of every CTRP compound with a PRISM-fitted E2 model.

    ``by_inchikey(key)`` lists the E2 model compounds with that parent InChIKey;
    ``tested_doses(compound_id)`` their PRISM-tested concentrations in uM;
    ``parent(smiles)`` the parent structure. Names are shown, never matched on.
    """
    out = []
    for row in rows:
        entry = {"ctrp_master_cpd_id": row.get("master_cpd_id"), "ctrp_name": row.get("cpd_name"),
                 "top_test_conc_uM": None, "status": None, "prism_broad_id": None, "matched_doses": []}
        smiles = row.get("cpd_smiles") or ""
        try:
            entry["top_test_conc_uM"] = float(row.get("top_test_conc_umol") or "")
        except ValueError:
            pass
        if not smiles:
            out.append(dict(entry, status="no_structure"))
            continue
        try:
            key = parent(smiles)["inchikey"]
        except Exception:  # noqa: BLE001 - any unreadable structure is reported, never guessed
            key = None
        if not key:
            out.append(dict(entry, status="structure_not_readable"))
            continue
        matches = by_inchikey(key)
        entry["parent_inchikey"] = key
        if not matches:
            out.append(dict(entry, status="no_e2_model"))
            continue
        if len(matches) > 1:
            out.append(dict(entry, status="several_e2_models", candidates=sorted(matches)))
            continue
        entry["prism_broad_id"] = matches[0]
        if names_of:
            entry["prism_names"] = names_of(matches[0])
        if not entry["top_test_conc_uM"] or entry["top_test_conc_uM"] <= 0:
            out.append(dict(entry, status="structure_verified_no_top_concentration"))
            continue
        entry["matched_doses"] = match_doses(nominal_doses(entry["top_test_conc_uM"]), tested_doses(matches[0]))
        out.append(dict(entry, status="structure_verified_with_dose" if entry["matched_doses"]
                        else "structure_verified_no_dose_within_tolerance"))
    return out


def _fold(name):
    return "".join(ch for ch in str(name or "").upper() if ch.isalnum())


def cell_table(rows, depmap, dev, gdsc_cells, gdsc_patients, expression_ids, catalog):
    """Identity and donor independence of every CTRP cell line.

    A line is eligible only when its name maps to exactly one DepMap model,
    that model has a patient id, a lineage and 24Q4 expression, and neither the
    cell nor its donor is among the PRISM refit donors or the GDSC2 donors.
    """
    by_name = defaultdict(list)
    for model_id, info in depmap.items():
        by_name[_fold(info.get("name"))].append(model_id)
    out = []
    for row in rows:
        name = row.get("ccl_name")
        entry = {"ctrp_master_ccl_id": row.get("master_ccl_id"), "ctrp_name": name, "depmap_id": None}
        hits = by_name.get(_fold(name), [])
        if len(hits) != 1:
            out.append(dict(entry, status="unknown:no_single_depmap_model" if hits else "unknown:name_not_in_depmap"))
            continue
        ach = hits[0]
        model = depmap[ach]
        entry.update(depmap_id=ach, depmap_patient=model.get("patient_id"), lineage=model.get("lineage"))
        if not model.get("patient_id"):
            out.append(dict(entry, status="unknown:no_depmap_patient_id"))
            continue
        group = catalog.get(ach, {}).get("donor_group")
        overlap = [label for label, hit in (("cell", ach in dev["cells"]), ("catalog_group", group in dev["groups"]),
                                            ("depmap_patient", model["patient_id"] in dev["depmap_patients"]),
                                            ("sanger_model", model.get("sanger") in dev["sanger_models"])) if hit]
        if overlap:
            out.append(dict(entry, status="prism_refit_donor:" + "+".join(overlap)))
        elif ach in gdsc_cells or model["patient_id"] in gdsc_patients:
            out.append(dict(entry, status="gdsc2_development_donor"))
        elif ach not in expression_ids:
            out.append(dict(entry, status="no_pretreatment_expression_in_depmap_24q4"))
        elif not model.get("lineage"):
            out.append(dict(entry, status="unknown:no_lineage"))
        else:
            out.append(dict(entry, status="eligible"))
    return out


THRESHOLDS = {"eligible_donor_groups": 90, "compounds_with_a_dose": 20,
              "why": "The E2 scale experiment saw an interval below zero in every held-out fold of 93 or 94 donors and "
                     "59 compounds. The precision table in this report gives the expected interval for other sizes."}


def summarize(compounds, cells):
    """Counts and the verdict. Coverage of drug-cell pairs is an upper bound: it is stored with the outcomes."""
    status_c, status_l = Counter(c["status"] for c in compounds), Counter(c["status"].split(":")[0] for c in cells)
    usable = [c for c in compounds if c["status"] == "structure_verified_with_dose"]
    eligible = [c for c in cells if c["status"] == "eligible"]
    donors = {c["depmap_patient"] for c in eligible}
    feasible = len(donors) >= THRESHOLDS["eligible_donor_groups"] and len(usable) >= THRESHOLDS["compounds_with_a_dose"]
    return {
        "compounds": {"listed": len(compounds), "by_status": dict(sorted(status_c.items())),
                      "structure_verified_with_a_dose_within_tolerance": len(usable),
                      "matched_drug_dose_groups": sum(len(c["matched_doses"]) for c in usable)},
        "cell_lines": {"listed": len(cells), "by_status": dict(sorted(status_l.items())),
                       "eligible_cell_models": len(eligible), "eligible_donor_groups": len(donors),
                       "eligible_by_lineage": dict(sorted(Counter(c["lineage"] for c in eligible).items()))},
        "upper_bound_note": "Which cell line was tested with which compound is stored with the outcomes and was not "
                            "read. Group sizes are upper bounds that assume every eligible line was tested with "
                            "every matched compound.",
        "thresholds": THRESHOLDS,
        "verdict": "feasible from metadata" if feasible else "not feasible from metadata",
    }


# ---------------------------------------------------------------------------
# Likely precision, from development data (GDSC2 8.5 saved labels; no CTRPv2 value)
# ---------------------------------------------------------------------------

def precision_table(design, y, lam, donors=(30, 60, 90, 150, 250), compounds=(7, 20, 59), compound_sets=24,
                    donor_sets=60, seed=1904):
    """Spread of 'scaled E2 - E0' in studies of a given size, by resampling the GDSC2 development cohort.

    For each number of compounds the same random compound subsets are used at
    every number of donors; within a subset, that many donors are drawn with
    replacement from the 466, as a new study of that size would draw them from
    the same population. The standard deviation over the draws (root mean
    square over the compound subsets) stands in for the study's standard
    error. Lambda is the frozen candidate's, fitted on these same donors, so
    the mean is in-sample and only the spread is used. A donor drawn twice
    counts twice toward a group's minimum of 10, which flatters the smallest
    sizes slightly.
    """
    import numpy as np

    import equation_search as es

    ds = es.Dataset(design, y)
    scaled = lam * ds.feature("e2")
    n_cells, n_compounds = design.n_cells, design.n_compounds
    order = np.argsort(design.row_cell, kind="stable")
    bounds = np.searchsorted(design.row_cell[order], np.arange(n_cells + 1))
    rows_of = [order[bounds[i]:bounds[i + 1]] for i in range(n_cells)]
    rows_out = []
    for c in compounds:
        pick = np.random.default_rng([seed, c])
        subsets = [np.sort(pick.choice(n_compounds, size=min(c, n_compounds), replace=False))
                   for _ in range(compound_sets)]
        for d in donors:
            sds, means, scored = [], [], []
            for number, chosen in enumerate(subsets):
                rng = np.random.default_rng([seed, c, d, number])
                in_compound = np.isin(design.row_compound, chosen)
                values = []
                for _ in range(donor_sets):
                    index = np.concatenate([rows_of[i] for i in rng.integers(0, n_cells, size=d)])
                    index = index[in_compound[index]]
                    rows = es.Rows(ds, index)
                    if rows.n_valid == 0:
                        continue
                    error = rows.error(np.column_stack([scaled[index], np.zeros(index.size)]))
                    values.append(float(error[0] - error[1]))
                    scored.append(rows.n_valid)
                if len(values) > 1:
                    sds.append(float(np.std(values, ddof=1)))
                    means.append(float(np.mean(values)))
            if not sds:
                rows_out.append({"donors": d, "compounds": c, "status": "no group reaches 10 cell models"})
                continue
            se = float(np.sqrt(np.mean(np.square(sds))))
            rows_out.append({"donors": d, "compounds": c, "compounds_scored_mean": float(np.mean(scored)),
                             "standard_error": se, "expected_interval_half_width_95": 1.96 * se,
                             "in_sample_difference_mean": float(np.mean(means))})
    return rows_out


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------

SOURCE_CHECK = {
    "checked_utc": "2026-12-03",
    "canonical_host": "ctd2-data.nci.nih.gov",
    "finding": "Every path under the dataset's public address, the dataset archive and the three documents beside it "
               "included, answers 301 Moved Permanently to the front page of studycatalog.cancer.gov. No file is "
               "served there any more.",
    "other_sources_tried": [
        "Europe PMC supplementary files of Rees 2016 (PMC4718762): a server error, then an archive holding one empty "
        "image; of Seashore-Ludlow 2015 (PMC4631646): no archive",
        "figshare search for the metadata tables: only derived objects that carry outcomes; not used",
    ],
    "not_reachable_from_this_environment": ["studycatalog.cancer.gov", "depmap.org", "zenodo.org",
                                            "portals.broadinstitute.org"],
    "files_read": 0, "outcomes_read": False,
}


def load_local_identity():
    """Local, label-free inputs of the donor check: DepMap models, the catalog, refit donors, GDSC2 donors."""
    import external_test as xt

    depmap, catalog, cmp_models = xt.read_depmap_models(), xt.read_catalog(), xt.read_cmp()
    manifest = json.loads((xt.checkpoint_paths()["E2_expression"] / "manifest.json").read_text(encoding="utf-8"))
    dev = xt.development_donor_keys(xt.development_groups(manifest, catalog), catalog, depmap, cmp_models)
    cohort = xt.read_table(xt.COHORT_CSV)
    expression_ids = set(json.loads((xt.DEPMAP_DIR / "expression_ids.json").read_text(encoding="utf-8")))
    return {"depmap": depmap, "catalog": catalog, "dev": dev, "expression_ids": expression_ids,
            "gdsc_cells": {r["depmap_id"] for r in cohort}, "gdsc_patients": {r["depmap_patient_id"] for r in cohort}}


def command_inspect(args):
    """Feasibility from the two metadata tables. Refuses anything that carries an outcome."""
    import external_test as xt
    import workspace as ws

    require_reserved()
    _c_columns, c_rows = read_meta_table(args.compounds)
    _l_columns, l_rows = read_meta_table(args.cell_lines)
    models = ws.load_models("frozen")
    local = load_local_identity()
    compounds = compound_table(
        c_rows, models.by_inchikey,
        lambda b: models.support(b)["E2_expression"]["tested_concentrations_uM"], xt.parent_structure,
        names_of=lambda b: models.identity[b].get("names", []))
    cells = cell_table(l_rows, local["depmap"], local["dev"], local["gdsc_cells"], local["gdsc_patients"],
                       local["expression_ids"], local["catalog"])
    summary = summarize(compounds, cells)
    summary["inputs"] = {"compounds": {"file": Path(args.compounds).name, "sha256": si.sha256_file(args.compounds),
                                       "rows": len(c_rows)},
                         "cell_lines": {"file": Path(args.cell_lines).name, "sha256": si.sha256_file(args.cell_lines),
                                        "rows": len(l_rows)}}
    summary["compound_identity"] = [{k: c.get(k) for k in ("ctrp_name", "status", "prism_broad_id",
                                                           "top_test_conc_uM", "matched_doses")} for c in compounds
                                    if c["status"].startswith("structure_verified")]
    print(json.dumps({k: v for k, v in summary.items() if k != "compound_identity"}, indent=1))
    return summary


def command_precision(_args):
    import equation_search as es

    design = es.load_design()
    y = es.load_real_outcomes(design)
    lam = float(json.loads(LAMBDA_CANDIDATE.read_text(encoding="utf-8"))["lambda"])
    table = precision_table(design, y, lam)
    print(json.dumps(table, indent=1))
    return table


def build_report(precision, inspection=None):
    candidate = json.loads(LAMBDA_CANDIDATE.read_text(encoding="utf-8"))
    pooled = json.loads(E2_SCALE_RESULT.read_text(encoding="utf-8"))["cross_validation"]["pooled"]
    effect = pooled["comparisons"]["E2_scaled_minus_E0_dose_median"]
    for row in precision:
        if "standard_error" in row:
            row["development_effect_over_standard_error"] = abs(effect["difference"]) / row["standard_error"]
    return {
        "format": "qhl-ctrpv2-feasibility/1", "study": si.release_key(STUDY, RELEASE),
        "registry_role": "reserved_confirmation", "outcomes_read": False,
        "claim_to_test": "E2 scaled by the frozen multiplier predicts differences between cells with lower error than "
                         "predicting no difference (scaled E2 against E0).",
        "frozen": {"candidate": candidate["candidate_id"], "lambda": candidate["lambda"],
                   "candidate_sha256": candidate["candidate_sha256"]},
        "protocol_from_the_publications": PROTOCOL,
        "protocol_differences": "CTRPv2 exposes cells for 72 h and reads ATP per well; PRISM, where E2 was fitted, is "
                                "a five-day pooled barcode assay; GDSC2, where the multiplier was fitted, is a four-day "
                                "ATP assay. A different assay may need a different multiplier.",
        "source_availability": SOURCE_CHECK,
        "metadata_inspection": inspection,
        "status": ("inspected from metadata" if inspection else
                   "not established: the metadata tables could not be obtained, so compounds, doses and donor "
                   "independence are unverified"),
        "verdict": inspection["verdict"] if inspection else "not feasible to establish in this session",
        "development_effect": {"scaled_E2_minus_E0": effect["difference"], "interval_95": effect["interval_95"],
                               "from": "experiments/gdsc2-e2-scale-dev-1/result.json (held-out folds)"},
        "likely_precision": {
            "what": "expected standard error of 'scaled E2 - E0' for a study of a given size, from donors resampled "
                    "out of the GDSC2 development cohort (same assay, cell lines only). It assumes the new study is "
                    "as noisy as GDSC2, tests each compound at the GDSC2 doses and has at least 10 cell models per "
                    "drug-dose group.",
            "rows": precision},
        "next_step": "python src/ctrp_feasibility.py inspect --compounds v20.meta.per_compound.txt --cell-lines "
                     "v20.meta.per_cell_line.txt, once those two tables are available locally. Until then the "
                     "partner route in docs/partner-scaled-e2-test.md is the way to an independent test.",
    }


def command_report(args):
    inspection = None
    if args.compounds and args.cell_lines:
        inspection = command_inspect(args)
    report = build_report(command_precision(args), inspection)
    EXP_DIR.mkdir(parents=True, exist_ok=True)
    REPORT_PATH.write_text(json.dumps(report, indent=1) + "\n", encoding="utf-8")
    print(f"Wrote {REPORT_PATH.relative_to(ROOT)}: {report['verdict']}")
    return report


def command_check(_args):
    problems = []
    for path in (REGISTRY_COMMITTED,):
        registry = si.load_registry(path)
        entry = registry["releases"].get(si.release_key(STUDY, RELEASE))
        if entry is None or entry["role"] != "reserved_confirmation":
            problems.append("CTRPv2 is not registered as reserved for confirmation")
        elif any(e["event"] != "registered" for e in entry["events"]):
            problems.append("CTRPv2 has events other than its registration")
    if REPORT_PATH.exists():
        report = json.loads(REPORT_PATH.read_text(encoding="utf-8"))
        candidate = json.loads(LAMBDA_CANDIDATE.read_text(encoding="utf-8"))
        if report["outcomes_read"] is not False:
            problems.append("the report says outcomes were read")
        if report["frozen"]["lambda"] != candidate["lambda"] or \
                report["frozen"]["candidate_sha256"] != candidate["candidate_sha256"]:
            problems.append("the report's frozen candidate differs from candidate.json")
    out = {"problems": problems, "matches": not problems}
    print(json.dumps(out, indent=1))
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("register", help="record CTRPv2 as reserved for confirmation, before any file is read")
    for name, text in (("inspect", "feasibility from the compound and cell-line tables"),
                       ("report", "write the feasibility report (with the tables when given)")):
        p = sub.add_parser(name, help=text)
        p.add_argument("--compounds", required=name == "inspect")
        p.add_argument("--cell-lines", required=name == "inspect")
    sub.add_parser("precision", help="likely precision by study size, from development data")
    sub.add_parser("check", help="check the registry entry and the committed report")
    args = parser.parse_args(argv)
    if args.command == "register":
        print(json.dumps(register(), indent=1))
    else:
        {"inspect": command_inspect, "report": command_report, "precision": command_precision,
         "check": command_check}[args.command](args)


if __name__ == "__main__":
    main()
