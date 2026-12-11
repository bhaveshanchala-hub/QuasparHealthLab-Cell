#!/usr/bin/env python3
"""Researcher cases for partner validation 1: describe a planned screen, check it, lock the picks, score once.

A case is one planned tumour-model screen. The researcher describes it with the three coded metadata files that
``partner_feasibility.check`` reads (models.csv, panel.csv, profile_header.txt). When the check says the screen
qualifies and the frozen model bundle is on this machine, the case connects to ``partner_study.predict`` (the
frozen model, unchanged), ``partner_study.make_receipt``, an outcome release and ``partner_study.score``, which
applies the registered decision rules in experiments/partner-validation-1/sap.json unchanged.

Every case lives in its own folder under the workspace's local work directory (``.data-cache/workspace/cases``,
git-ignored). Nothing is sent anywhere. A case's stage is recomputed from the files in that folder, so reopening a
case, or restarting the server, recovers it. The lock, the receipt, the release and the result are each written
once with an exclusive create: repeating an action, or a restart in the middle of one, can never overwrite them.

Roles follow experiments/partner-validation-1/blinded-workflow.md:

    laboratory lead   sees the panel to run and the lock's digest, never the picks, until the result exists
    plate reader      sees the plate map only (the 10 compounds per model, no picks) until the result exists
    Helios coordinator makes and locks the picks, so sees them and which method made each; never sees an outcome
                      before the lock (the release is refused until the laboratory has acknowledged the lock)

The SYNTHETIC example works on a fresh install without private files. Its feasibility check, receipt, release
and scoring run the real code on invented inputs. Its picks are REPLAYED: drawn from a fixed seed, not made by
the frozen model, which is not distributed with the repository. It is labelled SYNTHETIC everywhere, its record
says so, and it can never become a real study record.

RNA-guided picking is a research hypothesis under evaluation. Three independent evaluations did not beat their
baselines. Nothing here selects a treatment or says anything about patients."""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import io
import json
import os
import random
import re
import secrets
import shutil
import sys
import threading
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import partner_feasibility as pf  # noqa: E402
import partner_study as ps  # noqa: E402

CASE_FORMAT = "qhl-screen-case/1"
DEFAULT_BUNDLE = ROOT / ".data-cache" / "cell-pick-1" / "bundle"
STEP1 = ("models.csv", "panel.csv", "profile_header.txt")
TEXT_FILES = ("models.csv", "panel.csv")          # small enough to edit on the page
MAX_FILE = 64 * 1024 * 1024
CASE_ID = re.compile(r"^c[0-9a-f]{8}$")
EXAMPLE_SEED = 7
EXAMPLE_PICK_SEED = 20270104
ROLES = {
    "lab": "Laboratory lead",
    "reader": "Plate reader",
    "coordinator": "Helios coordinator",
}
SYNTHETIC_BANNER = ("SYNTHETIC EXAMPLE - invented models, invented compounds, invented outcomes. The picks were "
                    "replayed from a fixed seed, not made by the frozen model. This is a walkthrough of the workflow, "
                    "not a study record and not evidence about RNA-guided picking.")
PRACTICE_BANNER = ("SYNTHETIC PRACTICE CASE - the inputs were marked as invented when the case was created. The real "
                   "checker, and the frozen model if it is on this machine, run on them; the lock record says synthetic. "
                   "Not a study record and not evidence.")
HYPOTHESIS = ("RNA-guided picking is a research hypothesis under evaluation. Three independent evaluations did not beat "
              "their baselines. This tool describes compound response in tumour models; it does not select treatments "
              "and says nothing about patients.")
EXAMPLE_PROVENANCE = [
    {"step": "Describe the screen", "how": "synthetic inputs",
     "detail": "24 invented organoid models from 24 invented donor groups, written by "
               "partner_feasibility.synthetic_example with a fixed seed. Compound codes are invented."},
    {"step": "Feasibility check", "how": "real code, synthetic inputs",
     "detail": "partner_feasibility.check runs on the example metadata. It runs without the frozen bundle, because the "
               "invented compound codes cannot be in any real model, so compound and gene coverage read 'could not "
               "verify'."},
    {"step": "Picks and lock", "how": "replayed",
     "detail": "The frozen model is not run. The picks are drawn from each model's 10-compound panel with a fixed seed "
               "and written in the real lock format, marked synthetic and replayed. They show what a lock looks like, "
               "not what the model would pick."},
    {"step": "Receipt", "how": "real code, synthetic inputs",
     "detail": "partner_study.make_receipt on the replayed lock record."},
    {"step": "Outcome release", "how": "synthetic inputs",
     "detail": "Invented log2 fold changes from a fixed seed, with no benefit for any method built in."},
    {"step": "Scoring", "how": "real code, synthetic inputs",
     "detail": "partner_study.score with the registered decision rules (sap.json) unchanged."},
]


class CaseError(ValueError):
    """An action the case cannot take in its current state (shown to the researcher as is)."""


class NotAllowed(CaseError):
    """The role in use may not see or do this (blinding)."""


def _now():
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0)


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _write_once(path, data):
    """Create ``path`` with ``data``; refuse if it exists. Written to a temporary name first and then linked into
    place, so a crash never leaves a half-written file under the final name and a second attempt cannot overwrite."""
    path = Path(path)
    tmp = path.with_name(f".{path.name}.{secrets.token_hex(4)}.tmp")
    tmp.write_bytes(data)
    try:
        os.link(tmp, path)
    except FileExistsError:
        raise CaseError(f"{path.name} already exists and is never overwritten")
    except OSError:            # a filesystem without hard links: exclusive create instead
        try:
            with open(path, "xb") as fh:
                fh.write(data)
        except FileExistsError:
            raise CaseError(f"{path.name} already exists and is never overwritten")
    finally:
        tmp.unlink(missing_ok=True)


# ---------------------------------------------------------------------------------------------------- bundle

_BUNDLE_CACHE = {}
_BUNDLE_LOCK = threading.Lock()


def bundle_status(path=None):
    """Whether the frozen model named in sap.json is on this machine. Hash-verified once per path and process."""
    path = Path(path) if path else DEFAULT_BUNDLE
    key = str(path)
    with _BUNDLE_LOCK:
        if key in _BUNDLE_CACHE:
            return dict(_BUNDLE_CACHE[key])
        fm = ps.sap()["frozen_model"]
        out = {"available": False, "path": key, "format": fm["bundle_format"],
               "arrays_sha256": fm["arrays_sha256"]}
        if not (path / "manifest.json").exists():
            out["reason"] = ("The frozen model bundle (qhl-cell-pick-model/1) is not on this machine. It is not "
                             "distributed with the repository.")
        else:
            try:
                import cell_pick_predict as cpp
                man = cpp.load_bundle(path)["manifest"]
                if man.get("arrays_sha256") != fm["arrays_sha256"] or man.get("gene_ids_sha256") != fm["gene_ids_sha256"]:
                    out["reason"] = "A bundle is present but it is not the frozen model named in the analysis plan."
                else:
                    out["available"] = True
                    out["reason"] = "Frozen model verified against the analysis plan (SHA-256)."
            except Exception as error:  # a broken or partial bundle is "not available", never a pass
                out["reason"] = f"A bundle is present but could not be verified ({type(error).__name__})."
        _BUNDLE_CACHE[key] = out
        return dict(out)


# ------------------------------------------------------------------------------------- feasibility in words

FIELD_WHY = {
    "model_code": "Codes link each model's metadata, panel and profile without names; nothing identifying is kept.",
    "donor_group_code": "The donor group is the unit of analysis: models from one donor are averaged before comparing.",
    "model_type": "Recorded so results can be described by model type.",
    "oncotree_lineage": "Recorded so results can be described by lineage.",
    "site_band": "Recorded so results can be described by site.",
    "donor_treatment_band": "Recorded so results can be described by prior treatment.",
    "passage_band": "Recorded so results can be described by passage.",
    "overlaps_training_donors": "Only donors absent from the model's training data (DepMap/PRISM) test it blind.",
    "profile_planned": "RNA-guided picks need an untreated RNA profile before any outcome exists.",
    "compound_id": "Compounds are matched by Broad id or InChIKey, never by name.",
    "concentration_um": "The registered comparison is at about 0.625 uM (within 10%).",
    "exposure_h": "The model was trained on a 120 h exposure; other exposures are a pre-specified subgroup.",
    "readout": "Recorded so the measured response can be interpreted.",
    "replicate_wells": "Each compound needs at least 2 replicate wells for a stable measurement.",
    "vehicle": "Responses are relative to the vehicle on the same plate.",
}
FILE_WHY = {
    "models.csv": "Lists each tumour model and its donor group; it decides which models are eligible.",
    "panel.csv": "Lists the compounds each model will be tested with; the 10-compound panel comes from it.",
    "profile_header.txt": "The header line of the planned RNA profile shows which genes will be measured; the frozen "
                          "model needs at least 90% of its genes.",
}


def _issue(level, where, what, why, action):
    return {"level": level, "where": where, "what": what, "why": why, "action": action}


def _explain_problem(text, dictionary):
    """One problem string from partner_feasibility.check, as where / what / why / what to do."""
    files = dictionary["files"]

    def meaning(name, col):
        spec = files.get(name, {}).get("columns", {}).get(col, {})
        allowed = f" Allowed values: {', '.join(spec['values'])}." if spec.get("values") else ""
        return (FIELD_WHY.get(col) or spec.get("meaning") or "Required by the data dictionary.") + allowed

    m = re.match(r"^(\S+) is required$", text)
    if m:
        return _issue("blocker", m.group(1), f"{m.group(1)} has not been added.", FILE_WHY.get(m.group(1), ""),
                      f"Add {m.group(1)} (download the example to see the format).")
    m = re.match(r"^(\S+): (\d+) value\(s\) in '([^']+)' (.+)$", text)
    if m:
        name, n, col, why = m.groups()
        return _issue("blocker", f"{name} → {col}", f"{n} value(s) {why}.", meaning(name, col),
                      f"Correct column '{col}' in {name}, then check again.")
    m = re.match(r"^(\S+): required columns missing: (.+)$", text)
    if m:
        cols = ", ".join(re.findall(r"'([^']+)'", m.group(2)))
        return _issue("blocker", m.group(1), f"Required column(s) missing: {cols}.", FILE_WHY.get(m.group(1), ""),
                      f"Add the column(s) {cols} to {m.group(1)}.")
    m = re.match(r"^(\S+): columns not in the data dictionary: (.+)$", text)
    if m:
        cols = ", ".join(re.findall(r"'([^']+)'", m.group(2)))
        return _issue("blocker", m.group(1), f"Column(s) the checker does not know: {cols}.",
                      "Only coded columns listed in the data dictionary are accepted, so nothing identifying slips in.",
                      f"Remove {cols} from {m.group(1)}, or rename to a dictionary column.")
    m = re.match(r"^(\S+): column '([^']+)' is refused \(([^)]+)\); remove it$", text)
    if m:
        return _issue("blocker", f"{m.group(1)} → {m.group(2)}", f"Column '{m.group(2)}' is refused ({m.group(3)}).",
                      "Identifiers, clinical outcomes and (at this stage) any measured response are never accepted.",
                      f"Delete column '{m.group(2)}' from {m.group(1)}.")
    m = re.match(r"^models\.csv: model code (\S+) appears (\d+) times$", text)
    if m:
        return _issue("blocker", "models.csv → model_code", f"Model code {m.group(1)} appears {m.group(2)} times.",
                      FIELD_WHY["model_code"], "Give each model one row and a unique code.")
    m = re.match(r"^panel\.csv: (\d+) model code\(s\) not in models\.csv$", text)
    if m:
        return _issue("blocker", "panel.csv → model_code", f"{m.group(1)} model code(s) in the panel are not in models.csv.",
                      "Each panel row must belong to a listed model.", "Add those models to models.csv or fix the codes.")
    if text.startswith("profile_header.txt must hold the header line only"):
        return _issue("blocker", "profile_header.txt", "The file holds more than the header line.",
                      "Expression values are not needed, or shared, to check feasibility.",
                      "Keep only the first line (model_code followed by gene columns).")
    if text.startswith("profile_header.txt must start with model_code"):
        return _issue("blocker", "profile_header.txt", "The first column is not model_code.", FILE_WHY["profile_header.txt"],
                      "Start the header with model_code.")
    m = re.match(r"^only ([\d.]+%) of the model's (\d+) genes are in the profile header", text)
    if m:
        return _issue("blocker", "profile_header.txt", f"Only {m.group(1)} of the frozen model's {m.group(2)} genes are present.",
                      "The model fills absent genes with its training median, so with low coverage the 'RNA-guided' "
                      "picks would mostly be imputed. The plan requires at least 90%.",
                      "Use gene columns written as 'SYMBOL (Entrez id)' or bare Entrez ids, from a whole-transcriptome profile.")
    m = re.match(r"^(\S+) holds expression values", text)
    if m:
        return _issue("blocker", m.group(1), "Expression values were added at the feasibility step.",
                      "Feasibility uses coded metadata only.", f"Remove {m.group(1)}; profiles are added after a pass.")
    m = re.match(r"^(\S+) is an outcome file", text)
    if m:
        return _issue("blocker", m.group(1), "An outcome file was added before the picks were locked.",
                      "No outcome may be seen before the lock.", f"Remove {m.group(1)}.")
    return _issue("blocker", "inputs", text, "Required by the data dictionary.", "Correct the input and check again.")


def explain_check(report, bundle):
    """partner_feasibility.check's report in plain language: eligible, ineligible or could not verify.

    A missing prerequisite is never a pass: without the frozen bundle, compound support and gene coverage are
    unverified and the result is 'could not verify', whatever the counts say."""
    d = pf.dictionary()
    issues = [_explain_problem(p, d) for p in report.get("problems", [])]
    s = report.get("summary") or {}
    verified = bool(bundle and bundle.get("available"))
    if s:
        st = s.get("donor_group_status", {})
        for key, where, what, why, action in (
                ("overlap_unknown", "models.csv → overlaps_training_donors", "donor group(s) marked 'unknown'",
                 FIELD_WHY["overlaps_training_donors"],
                 "Ask QHL for the private list of training donors, then set yes or no."),
                ("overlap_yes", "models.csv → overlaps_training_donors", "donor group(s) are in the training data",
                 FIELD_WHY["overlaps_training_donors"], "These cannot be in the blinded analysis; no action needed."),
                ("contradictory_overlap_statements", "models.csv → overlaps_training_donors",
                 "donor group(s) have models that disagree about training overlap",
                 "All models from one donor must agree.", "Make the statements agree for each donor group."),
                ("no_pretreatment_profile", "models.csv → profile_planned", "donor group(s) without a planned profile",
                 FIELD_WHY["profile_planned"], "Plan an untreated RNA profile for these models, or leave them out.")):
            if st.get(key):
                issues.append(_issue("note", where, f"{st[key]} {what}; they are not counted.", why, action))
        short = s.get("eligible_donor_groups", 0) - s.get("eligible_with_10_compounds_at_primary_dose", 0)
        if short > 0:
            issues.append(_issue("note", "panel.csv", f"{short} otherwise eligible donor group(s) have fewer than 10 "
                                 "compounds at about 0.625 uM with at least 2 replicate wells.",
                                 "The comparison picks 3 of exactly 10 compounds per model.",
                                 "Add compounds at 0.625 uM (within 10%) with at least 2 wells each."))
        sup = s.get("panel_rows_by_support", {})
        if sup.get("not_in_model"):
            issues.append(_issue("note", "panel.csv → compound_id", f"{sup['not_in_model']} panel row(s) use compounds "
                                 "the frozen model was not trained on; they cannot be in a panel.",
                                 "The model can only rank compounds it was trained on.",
                                 "Replace them with supported compounds if the panel falls below 10."))
        if sup.get("in_model_not_trained_at_this_dose"):
            issues.append(_issue("note", "panel.csv → concentration_um", f"{sup['in_model_not_trained_at_this_dose']} "
                                 "panel row(s) use a compound at a dose the model was not trained at.",
                                 FIELD_WHY["concentration_um"], "Use 0.625 uM for these compounds."))
        if sup.get("unverifiable_inchikey"):
            issues.append(_issue("note", "panel.csv → compound_id", f"{sup['unverifiable_inchikey']} row(s) use an "
                                 "InChIKey; the bundle is keyed by Broad id, so they are not counted.",
                                 FIELD_WHY["compound_id"], "Give the Broad id where one exists."))
    if not verified and s:
        reason = (bundle or {}).get("reason") or "The frozen model bundle is not available."
        issues.append(_issue("cannot_verify", "frozen model bundle",
                             "Compound coverage could not be verified, and neither could gene coverage.",
                             f"{reason} Without it, nobody can confirm that the panel's compounds and the profile's "
                             "genes are ones the frozen model can use.",
                             "Run the check on a machine that holds the frozen bundle (the Helios coordinator's), "
                             "or ask QHL to run it on these three files."))
    n = s.get("eligible_with_10_compounds_at_primary_dose", 0) if s else 0
    if report.get("problems") or not s:
        status, headline = "ineligible", "Not eligible as entered: fix the blocking issues below, then check again."
    elif not verified:
        status = "could_not_verify"
        headline = (f"Could not verify. As entered, {n} donor group(s) would qualify, but compound and gene coverage "
                    "could not be checked against the frozen model.")
    elif s.get("verdict", "").startswith("not feasible"):
        status = "ineligible"
        headline = (f"Not eligible: {n} donor group(s) qualify; at least 5 are needed even for a pilot "
                    f"({pf.targets()['minimum_useful_donor_groups']} for a useful study).")
    else:
        status = "eligible"
        headline = f"Eligible: {n} donor group(s) qualify. {s['verdict'][0].upper() + s['verdict'][1:]}."
    return {"status": status, "headline": headline, "issues": issues,
            "counts": {"models": s.get("models"), "donor_groups": s.get("donor_groups"),
                       "eligible_donor_groups": s.get("eligible_donor_groups"),
                       "donor_groups_with_10_at_0_625_um": n,
                       "power": s.get("verdict"),
                       "targets": s.get("targets")} if s else None,
            "warnings": report.get("warnings", []), "bundle_verified": verified,
            "synthetic": bool(report.get("synthetic"))}


# ------------------------------------------------------------------------------------------ result in words

VERDICT_MEANING = {
    "pilot only": ("Pilot only", "Fewer than 20 donor groups were scored. Under the registered plan the estimates describe "
                   "variability and logistics; no conclusion about benefit is drawn either way."),
    "RNA-guided picking is better": (
        "RNA-guided picks responded more strongly",
        "The 95% interval for RNA minus drug-and-dose lies entirely below zero, and so do both falsification controls "
        "(one shared profile for every model; another donor's profile). Under the plan this supports the hypothesis "
        "for these tumour models at about 0.625 uM. It is one study in cell models, not evidence about patients."),
    "picks differ": (
        "Picks differ, but the gain is not shown to come from the donor's own RNA",
        "RNA-guided picks responded more strongly than drug-and-dose picks, but at least one falsification control did "
        "not exclude zero, so the gain may come from using any profile rather than this donor's."),
    "no practically meaningful benefit": (
        "No practically meaningful difference",
        "The 90% interval lies inside plus or minus 0.05 log2 fold change, the smallest difference a laboratory would "
        "act on. Any benefit is too small to change which compounds a laboratory would test."),
    "RNA-guided picking is worse": (
        "RNA-guided picks responded less strongly",
        "The 95% interval lies entirely above zero: drug-and-dose picks responded more strongly."),
    "inconclusive": (
        "Inconclusive",
        "The data do not settle the question. The 95% interval includes zero, so neither a benefit nor a harm is "
        "shown. The 90% interval is too wide to rule out a difference of 0.05 log2 fold change, so the methods are not "
        "shown to be practically equivalent either. Under the registered plan this is neither evidence for nor "
        "against RNA-guided picking. The thresholds and analysis cannot be changed after the fact; answering the "
        "question needs more donor groups in a new, separately locked study."),
}


def explain_result(result):
    verdict = result["primary"]["verdict"]
    key = next(k for k in VERDICT_MEANING if verdict.startswith(k))
    title, meaning = VERDICT_MEANING[key]
    if verdict.startswith("RNA-guided picking is better") and "smaller than" in verdict:
        title += ", but by less than a laboratory would act on"
        meaning += (" The estimated difference is smaller than 0.05 log2 fold change, the minimum difference the plan "
                    "treats as meaningful.")
    p = result["primary"]["rna_minus_drug_and_dose_95"]
    f = result["falsification"]

    def ci(c):
        if not c.get("n_donor_groups"):
            return "not estimable"
        return f"{c['estimate']:+.3f} (95% interval {c['lower']:+.3f} to {c['upper']:+.3f}; {c['n_donor_groups']} donor groups)"

    numbers = [
        {"label": "RNA picks minus drug-and-dose picks (primary)", "value": ci(p),
         "read": "Negative means the RNA-guided picks responded more strongly (lower viability)."},
        {"label": "RNA picks minus one shared profile (control)", "value": ci(f["rna_minus_constant_profile"]),
         "read": "Tests whether any profile, not this donor's, explains a difference."},
        {"label": "RNA picks minus another donor's profile (control)", "value": ci(f["rna_minus_wrong_donor"]),
         "read": "Tests whether the donor's own profile matters."},
    ]
    if p.get("n_donor_groups"):
        numbers.append({"label": "Donor groups where RNA picks did better / worse / tied",
                        "value": f"{p['n_negative']} / {p['n_positive']} / {p['n_identical_picks_or_tie']}",
                        "read": "Ties include donor groups where both methods picked the same compounds."})
    return {"verdict": verdict, "title": title, "meaning": meaning, "numbers": numbers,
            "excluded": {"models_excluded_incomplete_panel": result["models_excluded_incomplete_panel"],
                         "rows_excluded_qc": result["rows_excluded_qc"]},
            "code_deviations_since_lock": result.get("code_deviations_since_lock") or [],
            "limits": HYPOTHESIS}


# --------------------------------------------------------------------------------------------- the example

def _example_lock(inputs, lock_dir, created):
    """REPLAYED picks for the SYNTHETIC example, in the real lock format. Not model output: each model's panel is
    chosen by the registered panel rule; the picks are drawn from a fixed seed."""
    plan = ps.sap()
    el = plan["eligibility"]
    _, models = pf._read_csv(inputs / "models.csv")
    _, panel = pf._read_csv(inputs / "panel.csv")
    rng = random.Random(EXAMPLE_PICK_SEED)
    comps = sorted({r["compound_id"] for r in panel})
    invented_median = {c: rng.uniform(-1.6, -0.2) for c in comps}
    by_model = defaultdict(set)
    for r in panel:
        if abs(float(r["concentration_um"]) - el["primary_concentration_um"]) <= 0.1 * el["primary_concentration_um"] \
                and int(r["replicate_wells"]) >= el["min_replicate_wells"]:
            by_model[r["model_code"]].add(r["compound_id"])
    rows = []
    for m in sorted(models, key=lambda m: m["model_code"]):
        if m["overlaps_training_donors"] != "no" or m["profile_planned"] != "yes":
            continue
        cs = sorted(by_model[m["model_code"]], key=lambda c: ps._h(f"panel:{m['model_code']}:{c}"))[:el["panel_size"]]
        if len(cs) < el["panel_size"]:
            continue
        dd = sorted(cs, key=lambda c: invented_median[c])[:3]
        rest = [c for c in cs if c not in dd]
        picks = {"drug_and_dose": dd}
        for meth in ("rna", "constant_profile", "wrong_donor"):
            keep = rng.sample(dd, 2) if meth != "constant_profile" else dd[:]
            picks[meth] = keep if len(keep) == 3 else keep + [rng.choice(rest)]
        for meth in ps.METHODS:
            for k, c in enumerate(picks[meth], 1):
                rows.append([m["model_code"], m["donor_group_code"], meth, k, c])
        for c in cs:
            rows.append([m["model_code"], m["donor_group_code"], "panel", 0, c])
    lock_dir.mkdir(parents=True)
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(["model_code", "donor_group_code", "method", "pick_rank", "compound_id"])
    w.writerows(rows)
    (lock_dir / "predictions.csv").write_text(buf.getvalue())
    donors = {r[1] for r in rows}
    record = {
        "format": ps.RECORD_FORMAT, "study": plan["study"], "created_utc": created.isoformat(),
        "sap_sha256": ps.sha256_file(ps.SAP_PATH), "data_dictionary_sha256": ps.sha256_file(pf.DICT_PATH),
        "code_sha256": {n: ps.sha256_file(ROOT / "src" / n) for n in
                        ("partner_study.py", "partner_feasibility.py", "cell_pick_predict.py")},
        "bundle": None,
        "inputs_sha256": {n: ps.sha256_file(inputs / n) for n in ("models.csv", "panel.csv")},
        "predictions": {"file": "predictions.csv", "sha256": ps.sha256_file(lock_dir / "predictions.csv")},
        "dose_code": 2, "concentration_um": el["primary_concentration_um"],
        "n_models": len({r[0] for r in rows}), "n_donor_groups": len(donors),
        "synthetic": True,
        "replayed": "SYNTHETIC example: picks drawn from a fixed seed, not made by the frozen model. Not a study record.",
        "no_outcome_read": True,
    }
    (lock_dir / "record.json").write_text(json.dumps(record, indent=1) + "\n")


def _example_outcomes(predictions_path):
    """Invented outcomes for the example's panels: a compound effect plus noise, no benefit for any method."""
    rng = random.Random(EXAMPLE_PICK_SEED + 1)
    with open(predictions_path, newline="") as fh:
        panel = [(r["model_code"], r["compound_id"]) for r in csv.DictReader(fh) if r["method"] == "panel"]
    effect = {}
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(["model_code", "compound_id", "concentration_um", "exposure_h", "log2_fold_change", "n_replicates",
                "qc_pass"])
    for m, c in panel:
        base = effect.setdefault(c, rng.uniform(-1.4, -0.3))
        w.writerow([m, c, "0.625", "120", f"{base + rng.gauss(0, 0.45):.4f}", "3", "yes"])
    return buf.getvalue().encode()


def example_template():
    """The downloadable example in the accepted format (SYNTHETIC; no private files)."""
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        pf.synthetic_example(Path(tmp), n_donors=24, seed=EXAMPLE_SEED)
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
            for name in STEP1 + (pf.SYNTHETIC_MARKER,):
                z.write(Path(tmp) / name, f"SYNTHETIC-example-metadata/{name}")
            z.writestr("SYNTHETIC-example-metadata/HOW-TO-USE.txt",
                       "These three files are the accepted format for the feasibility check.\n"
                       "models.csv: one row per tumour model (random codes only, no names).\n"
                       "panel.csv: one row per model and compound you plan to test.\n"
                       "profile_header.txt: only the header line of the planned RNA profile.\n"
                       "Full column definitions: experiments/partner-validation-1/data-dictionary.md\n\n"
                       + SYNTHETIC_BANNER + "\n")
        return buf.getvalue()


# ------------------------------------------------------------------------------------------------- the case

class Case:
    def __init__(self, directory):
        self.dir = Path(directory)
        self.inputs = self.dir / "inputs"
        self.lock_dir = self.dir / "lock"

    # -- storage ------------------------------------------------------------------------------------------------
    @property
    def meta(self):
        return json.loads((self.dir / "case.json").read_text())

    def _save_meta(self, meta):
        tmp = self.dir / f".case.json.{secrets.token_hex(4)}.tmp"
        tmp.write_text(json.dumps(meta, indent=1) + "\n")
        os.replace(tmp, self.dir / "case.json")

    def _event(self, text, role=None):
        meta = self.meta
        meta.setdefault("history", []).append({"utc": _now().isoformat(), "role": role, "event": text})
        self._save_meta(meta)

    @property
    def example(self):
        return self.meta.get("kind") == "example"

    def _json(self, name):
        p = self.dir / name
        return json.loads(p.read_text()) if p.exists() else None

    def inputs_digest(self):
        return {n: _sha((self.inputs / n).read_bytes()) for n in STEP1 if (self.inputs / n).exists()}

    # -- stage ----------------------------------------------------------------------------------------------------
    def stage(self):
        """The stage, recomputed from the files on disk (never from memory), and what happens next."""
        if (self.dir / "result.json").exists():
            return "scored", "Read the result and download your record.", None
        if (self.dir / "release" / "release.json").exists():
            return "released", "Score once.", "coordinator"
        if (self.dir / "receipt.json").exists():
            return "acknowledged", ("Run the 10-compound panel, decide QC, then release the outcomes."
                                    if not self.example else "Release the example's invented outcomes."), "lab"
        if (self.lock_dir / "record.json").exists():
            return "locked", "Acknowledge the lock (receipt) before any outcome is released.", "lab"
        feas = self._json("feasibility.json")
        if not feas or feas.get("inputs_sha256") != self.inputs_digest():
            missing = [n for n in STEP1 if not (self.inputs / n).exists()]
            if missing:
                return "describe", f"Add {', '.join(missing)}, then run the feasibility check.", None
            return "describe", "Run the feasibility check." if not feas else \
                "The inputs changed since the last check: run the check again.", None
        status = feas["explained"]["status"]
        if self.example:
            return "checked", "Make the picks (replayed for the example) and lock them.", "coordinator"
        if status == "ineligible":
            return "checked", "Fix the blocking issues, then check again.", None
        if status == "could_not_verify":
            return "checked", ("Blocked: the frozen model bundle is needed to verify compound and gene coverage "
                               "before the picks can be made."), None
        if not (self.dir / "profiles" / "profiles.csv").exists():
            return "checked", "Add the untreated RNA profiles (profiles.csv), then lock the picks.", "coordinator"
        return "checked", "Make and lock the picks.", "coordinator"

    STAGE_LABEL = {"describe": "Describe the screen", "checked": "Checked", "locked": "Picks locked",
                   "acknowledged": "Lock acknowledged", "released": "Outcomes released", "scored": "Scored"}

    def summary(self):
        meta = self.meta
        stage, action, actor = self.stage()
        feas = self._json("feasibility.json")
        label = self.STAGE_LABEL[stage]
        if stage == "checked" and feas:
            label = {"eligible": "Eligible", "ineligible": "Not eligible",
                     "could_not_verify": "Could not verify"}[feas["explained"]["status"]]
        return {"id": meta["id"], "title": meta["title"], "kind": meta["kind"], "synthetic": meta["synthetic"],
                "created_utc": meta["created_utc"], "stage": stage, "stage_label": label, "next_action": action,
                "next_actor": ROLES.get(actor) if actor else None, "next_role": actor}

    # -- describe -----------------------------------------------------------------------------------------------
    def _editable(self):
        if (self.lock_dir / "record.json").exists():
            raise CaseError("The picks are locked: the inputs they were made from are frozen and cannot change.")
        if self.example:
            raise CaseError("The SYNTHETIC example's inputs are fixed. Create a case to enter your own screen.")

    def save(self, title=None, description=None, texts=None):
        meta = self.meta
        if title is not None:
            title = str(title).strip()[:120]
            if not title:
                raise CaseError("Give the case a short title.")
            meta["title"] = title
        if description is not None:
            meta["description"] = str(description)[:4000]
        if texts:
            self._editable()
        self._save_meta(meta)
        for name, text in (texts or {}).items():
            if name not in TEXT_FILES:
                raise CaseError(f"{name} cannot be edited here")
            self._put(name, str(text).encode("utf-8"))

    def _put(self, name, data):
        self.inputs.mkdir(exist_ok=True)
        p = self.inputs / name
        if not data.strip():
            p.unlink(missing_ok=True)
            return
        if len(data) > MAX_FILE:
            raise CaseError(f"{name} is larger than {MAX_FILE // (1024 * 1024)} MB")
        tmp = self.inputs / f".{name}.{secrets.token_hex(4)}.tmp"
        tmp.write_bytes(data.replace(b"\r\n", b"\n"))
        os.replace(tmp, p)

    def upload(self, name, data, role=None):
        if name in STEP1:
            self._editable()
            if name == "profile_header.txt":
                lines = [ln for ln in data.decode("utf-8", "replace").splitlines() if ln.strip()]
                if len(lines) > 1:   # keep only the header: expression values are never needed for feasibility
                    raise CaseError("profile_header.txt must hold only the header line of the profile; this file has "
                                    f"{len(lines)} lines. Upload just the first line.")
            self._put(name, data)
            self._event(f"added {name} ({len(data):,} bytes)", role)
            return
        if name == "profiles.csv":
            self._require(role, "coordinator", "Only the Helios coordinator receives the profiles (step 2).")
            if self.example:
                raise CaseError("The SYNTHETIC example has no profiles: its picks are replayed.")
            feas = self._json("feasibility.json")
            if not feas or feas["explained"]["status"] != "eligible" or self.stage()[0] != "checked":
                raise CaseError("Profiles are added only after the screen has passed the feasibility check.")
            if (self.lock_dir / "record.json").exists():
                raise CaseError("The picks are already locked.")
            head = data[:4096].decode("utf-8", "replace").splitlines()[0] if data else ""
            if not head.startswith("model_code"):
                raise CaseError("profiles.csv must start with a model_code column, one row per model.")
            d = self.dir / "profiles"
            d.mkdir(exist_ok=True)
            tmp = d / f".profiles.{secrets.token_hex(4)}.tmp"
            tmp.write_bytes(data)
            os.replace(tmp, d / "profiles.csv")
            self._event(f"added profiles.csv ({len(data):,} bytes; kept on this machine only)", role)
            return
        raise CaseError(f"{name} is not an input of this step")

    # -- check --------------------------------------------------------------------------------------------------
    def check(self, bundle, role=None):
        if (self.lock_dir / "record.json").exists():
            raise CaseError("The picks are locked; the feasibility result they were made from is kept as it was.")
        self.inputs.mkdir(exist_ok=True)
        present = [n for n in os.listdir(self.inputs) if not n.startswith(".") and n != pf.SYNTHETIC_MARKER]
        if not present:
            raise CaseError("Nothing to check yet: add models.csv, panel.csv and profile_header.txt.")
        use_bundle = None if self.example else bundle
        try:
            report = pf.check(self.inputs, use_bundle["path"] if use_bundle and use_bundle["available"] else None)
        except pf.Refused as error:
            report = {"ok": False, "problems": [str(error)], "warnings": [], "summary": None}
        if report.get("summary") is None:
            # The checker stops at a missing file. Validate what is present too, with the checker's own rules, so
            # the researcher sees every blocker at once instead of one per round.
            d = pf.dictionary()
            for name in ("models.csv", "panel.csv"):
                if (self.inputs / name).exists():
                    try:
                        header, rows = pf._read_csv(self.inputs / name)
                        pf._validate_file(name, header, rows, d["files"][name], d, report["problems"])
                    except pf.Refused as error:
                        report["problems"].append(str(error))
        explained = explain_check(report, use_bundle)
        if self.example:
            explained["issues"].append(_issue(
                "note", "example", "This example never uses the frozen bundle: its compound codes are invented.",
                "So the check shows what 'could not verify' looks like. A real case stops here until coverage is "
                "verified; the example continues as a replay.", "Continue the walkthrough."))
        feas = {"checked_utc": _now().isoformat(), "inputs_sha256": self.inputs_digest(),
                "bundle": {k: (use_bundle or {}).get(k) for k in ("available", "reason")},
                "explained": explained, "report": report}
        tmp = self.dir / f".feasibility.{secrets.token_hex(4)}.tmp"
        tmp.write_text(json.dumps(feas, indent=1) + "\n")
        os.replace(tmp, self.dir / "feasibility.json")
        self._event(f"feasibility check: {explained['status']}", role)
        return feas

    # -- lock -----------------------------------------------------------------------------------------------------
    @staticmethod
    def _require(role, wanted, message):
        if role != wanted:
            raise NotAllowed(message + f" Switch to '{ROLES[wanted]}' to do this.")

    def make_lock(self, bundle, role):
        self._require(role, "coordinator", "The Helios coordinator makes and locks the picks.")
        if (self.lock_dir / "record.json").exists():
            raise CaseError("The picks are already locked. A lock is never overwritten or re-made.")
        stage, action, _ = self.stage()
        if stage != "checked":
            raise CaseError(action)
        feas = self._json("feasibility.json")
        partial = self.dir / f".lock.{secrets.token_hex(4)}.partial"
        try:
            if self.example:
                _example_lock(self.inputs, partial, _now())
            else:
                if feas["explained"]["status"] != "eligible":
                    raise CaseError(action)
                if not bundle or not bundle.get("available"):
                    raise CaseError("Blocked: " + (bundle or {}).get("reason", "the frozen model bundle is not available."))
                src = self.dir / f".predict-inputs.{secrets.token_hex(4)}"
                src.mkdir()
                try:
                    for n in ("models.csv", "panel.csv", "profile_header.txt", pf.SYNTHETIC_MARKER):
                        if (self.inputs / n).exists():
                            shutil.copyfile(self.inputs / n, src / n)
                    shutil.copyfile(self.dir / "profiles" / "profiles.csv", src / "profiles.csv")
                    ps.predict(src, bundle["path"], partial)
                except ps.StudyError as error:
                    raise CaseError(f"The frozen model refused these inputs: {error}")
                finally:
                    shutil.rmtree(src, ignore_errors=True)
            try:
                os.rename(partial, self.lock_dir)     # atomic; fails if a lock already exists
            except OSError:
                raise CaseError("The picks are already locked. A lock is never overwritten or re-made.")
        finally:
            shutil.rmtree(partial, ignore_errors=True)
        rec = self.lock_dir / "record.json"
        self._event(f"picks locked; record SHA-256 {ps.sha256_file(rec)}" + (" (replayed example)" if self.example else ""),
                    role)
        return ps.sha256_file(rec)

    # -- receipt --------------------------------------------------------------------------------------------------
    def receipt(self, role, timestamp_ref=None):
        self._require(role, "lab", "The laboratory acknowledges the lock and keeps the receipt.")
        if not (self.lock_dir / "record.json").exists():
            raise CaseError("There is no lock to acknowledge yet.")
        if (self.dir / "receipt.json").exists():
            raise CaseError("The lock has already been acknowledged. The receipt is kept as first written.")
        ref = (str(timestamp_ref).strip()[:500] if timestamp_ref else None) or (
            "SYNTHETIC: no real timestamp" if self.example else None)
        rec = ps.make_receipt(self.lock_dir / "record.json", ref)
        _write_once(self.dir / "receipt.json", (json.dumps(rec, indent=1) + "\n").encode())
        self._event("lock acknowledged (receipt written)", role)
        return rec

    # -- release ---------------------------------------------------------------------------------------------------
    def release(self, role, data=None):
        self._require(role, "lab", "Only the laboratory releases outcomes.")
        if not (self.dir / "receipt.json").exists():
            raise CaseError("Outcomes can be released only after the laboratory has acknowledged the lock.")
        rel = self.dir / "release"
        if (rel / "release.json").exists():
            raise CaseError("Outcomes were already released. A release is final and cannot be replaced.")
        if self.example:
            if data:
                raise CaseError("The SYNTHETIC example releases its own invented outcomes.")
            data = _example_outcomes(self.lock_dir / "predictions.csv")
        if not data or not data.strip():
            raise CaseError("Upload tumour_response.csv (the laboratory's frozen, QC-decided results).")
        header = next(csv.reader([data.decode("utf-8", "replace").splitlines()[0]]))
        header = [h.strip() for h in header]
        spec = pf.dictionary()["files"]["tumour_response.csv"]["columns"]
        missing = [c for c, s in spec.items() if s.get("required") and c not in header]
        if missing:
            raise CaseError(f"tumour_response.csv: required column(s) missing: {', '.join(missing)}.")
        bad = pf._refused_columns(header, pf.dictionary(), allow_outcomes=True)
        if bad:
            raise CaseError(f"tumour_response.csv: column '{bad[0][0]}' is refused ({bad[0][1].replace('_', ' ')}).")
        rel.mkdir(exist_ok=True)
        _write_once(rel / "tumour_response.csv", data)
        when = _now().isoformat()
        _write_once(rel / "release.json", (json.dumps(
            {"released_utc": when, "tumour_response_sha256": _sha(data), "synthetic": self.example}, indent=1)
            + "\n").encode())
        self._event("outcomes released", role)
        return when

    # -- score ----------------------------------------------------------------------------------------------------
    def score(self, role):
        self._require(role, "coordinator", "The Helios coordinator runs the one-time scoring.")
        if (self.dir / "result.json").exists():
            raise CaseError("This case has already been scored. Scoring runs once; the result is kept as first written.")
        rel = self._json("release/release.json")
        if not rel:
            raise CaseError("Outcomes have not been released yet.")
        try:
            result = ps.score(self.lock_dir, self.dir / "receipt.json", self.dir / "release" / "tumour_response.csv",
                              rel["released_utc"])
        except ps.StudyError as error:
            self._event(f"scoring refused: {error}", role)
            raise CaseError(f"Scoring was refused: {error}")
        if self.example:
            result["replayed"] = "SYNTHETIC example: replayed picks and invented outcomes. Not evidence."
        _write_once(self.dir / "result.json", (json.dumps(result, indent=1) + "\n").encode())
        self._event(f"scored once: {result['primary']['verdict']}", role)
        return result

    # -- what a role may see --------------------------------------------------------------------------------------
    def _picks(self):
        with open(self.lock_dir / "predictions.csv", newline="") as fh:
            rows = list(csv.DictReader(fh))
        by = defaultdict(lambda: {"donor": None, "panel": [], "methods": defaultdict(list)})
        for r in rows:
            e = by[r["model_code"]]
            e["donor"] = r["donor_group_code"]
            if r["method"] == "panel":
                e["panel"].append(r["compound_id"])
            else:
                e["methods"][r["method"]].append(r["compound_id"])
        out = []
        for m in sorted(by):
            e = by[m]
            rna, dd = e["methods"].get("rna", []), e["methods"].get("drug_and_dose", [])
            out.append({"model_code": m, "donor_group_code": e["donor"], "panel": e["panel"],
                        "rna": rna, "drug_and_dose": dd,
                        "constant_profile": e["methods"].get("constant_profile", []),
                        "wrong_donor": e["methods"].get("wrong_donor", []),
                        "same_picks": sorted(rna) == sorted(dd)})
        return out

    def view(self, role, bundle):
        if role not in ROLES:
            raise NotAllowed("Choose a role: laboratory lead, plate reader or Helios coordinator.")
        meta = self.meta
        s = self.summary()
        scored = s["stage"] == "scored"
        out = {"case": s, "role": role, "role_label": ROLES[role], "description": meta.get("description", ""),
               "history": meta.get("history", [])[-40:], "hypothesis": HYPOTHESIS,
               "synthetic_banner": (SYNTHETIC_BANNER if self.example else PRACTICE_BANNER) if meta["synthetic"] else None,
               "provenance": EXAMPLE_PROVENANCE if self.example else None,
               "bundle": {k: bundle.get(k) for k in ("available", "reason")} if not self.example else
               {"available": False, "reason": "Not used by the SYNTHETIC example."},
               "editable": not self.example and not (self.lock_dir / "record.json").exists()}
        files = {}
        for n in STEP1:
            p = self.inputs / n
            if p.exists():
                info = {"bytes": p.stat().st_size}
                if n in TEXT_FILES:
                    info["text"] = p.read_text(encoding="utf-8", errors="replace")
                else:
                    head = p.read_text(encoding="utf-8", errors="replace").splitlines()[:1]
                    info["gene_columns"] = max(0, len(next(csv.reader(head))) - 1) if head else 0
                files[n] = info
        out["files"] = files
        out["profiles_added"] = (self.dir / "profiles" / "profiles.csv").exists()
        feas = self._json("feasibility.json")
        if feas:
            out["feasibility"] = dict(feas["explained"], checked_utc=feas["checked_utc"],
                                      current=feas["inputs_sha256"] == self.inputs_digest()
                                      or (self.lock_dir / "record.json").exists())
        rec_path = self.lock_dir / "record.json"
        if rec_path.exists():
            rec = json.loads(rec_path.read_text())
            out["lock"] = {"record_sha256": ps.sha256_file(rec_path), "created_utc": rec["created_utc"],
                           "n_models": rec["n_models"], "n_donor_groups": rec["n_donor_groups"],
                           "sap_sha256": rec["sap_sha256"], "synthetic": rec.get("synthetic"),
                           "replayed": rec.get("replayed"), "model": None if rec.get("bundle") is None else
                           "frozen model qhl-cell-pick-model/1 (arrays " + rec["bundle"]["arrays_sha256"][:12] + "…)"}
            picks = self._picks()
            out["plate_map"] = [{"model_code": p["model_code"], "donor_group_code": p["donor_group_code"],
                                 "compounds": p["panel"]} for p in picks]
            if role == "coordinator" or scored:
                out["picks"] = picks
                out["picks_summary"] = {"models": len(picks),
                                        "models_where_rna_and_drug_and_dose_differ":
                                            sum(not p["same_picks"] for p in picks)}
            else:
                out["picks_hidden"] = ("Hidden from the laboratory until the result exists, so the people running and "
                                       "reading the plates cannot be influenced by which compounds were picked.")
        rc = self._json("receipt.json")
        if rc:
            out["receipt"] = {k: rc[k] for k in ("record_sha256", "acknowledged_utc", "independent_timestamp_reference")}
        rel = self._json("release/release.json")
        if rel:
            out["release"] = rel
        res = self._json("result.json")
        if res:
            out["result"] = explain_result(res)
            out["result"]["raw"] = res
        return out

    # -- exports --------------------------------------------------------------------------------------------------
    def export(self, role, bundle):
        """A zip of what this role may hold. SYNTHETIC cases carry the label in every file name and in README."""
        view = self.view(role, bundle)
        meta = self.meta
        prefix = "SYNTHETIC-" if meta["synthetic"] else ""
        scored = view["case"]["stage"] == "scored"
        buf = io.BytesIO()
        lines = []
        if meta["synthetic"]:
            lines += [SYNTHETIC_BANNER if self.example else PRACTICE_BANNER, ""]
        lines += [f"Case {meta['id']}: {meta['title']}", f"Exported for: {ROLES[role]}",
                  f"Exported (UTC): {_now().isoformat()}", f"Stage: {view['case']['stage_label']}",
                  f"Next action: {view['case']['next_action']}", "", HYPOTHESIS, ""]
        if view.get("provenance"):
            lines.append("How each step of this example was produced:")
            lines += [f"  - {p['step']}: {p['how']}. {p['detail']}" for p in view["provenance"]]
            lines.append("")
        f = view.get("feasibility")
        if f:
            lines += [f"Feasibility: {f['headline']}"]
            lines += [f"  [{i['level']}] {i['where']}: {i['what']} Why: {i['why']} Next: {i['action']}" for i in f["issues"]]
            lines.append("")
        if view.get("lock"):
            lk = view["lock"]
            lines += [f"Lock record SHA-256: {lk['record_sha256']} (created {lk['created_utc']}); "
                      f"{lk['n_models']} models, {lk['n_donor_groups']} donor groups."]
            if not view.get("picks"):
                lines.append("Picks: not included. The laboratory receives them only after the result exists.")
            lines.append("")
        if view.get("result"):
            r = view["result"]
            lines += [f"Result: {r['title']}", f"Registered verdict: {r['verdict']}", r["meaning"]]
            lines += [f"  {n['label']}: {n['value']}. {n['read']}" for n in r["numbers"]]
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr(f"{prefix}README.txt", "\n".join(lines) + "\n")
            z.writestr(f"{prefix}case.json", json.dumps(
                {"format": CASE_FORMAT, "id": meta["id"], "title": meta["title"], "synthetic": meta["synthetic"],
                 "kind": meta["kind"], "exported_for": role, "stage": view["case"]["stage"],
                 "provenance": view.get("provenance"), "history": meta.get("history", [])}, indent=1))
            if f:
                z.writestr(f"{prefix}feasibility.json", json.dumps(self._json("feasibility.json"), indent=1))
            if view.get("plate_map"):
                pm = io.StringIO()
                w = csv.writer(pm, lineterminator="\n")
                w.writerow(["model_code", "donor_group_code", "compound_id", "concentration_um"])
                for p in view["plate_map"]:
                    for c in p["compounds"]:
                        w.writerow([p["model_code"], p["donor_group_code"], c, "0.625"])
                z.writestr(f"{prefix}plate-map.csv", pm.getvalue())
            if role != "reader" and (self.lock_dir / "record.json").exists():
                z.write(self.lock_dir / "record.json", f"{prefix}record.json")
            if view.get("picks"):
                z.write(self.lock_dir / "predictions.csv", f"{prefix}predictions.csv")
            if role != "reader" and (self.dir / "receipt.json").exists():
                z.write(self.dir / "receipt.json", f"{prefix}receipt.json")
            if role != "reader" and (self.dir / "release" / "release.json").exists():
                z.write(self.dir / "release" / "release.json", f"{prefix}release.json")
            if scored:
                z.write(self.dir / "result.json", f"{prefix}result.json")
        name = f"{prefix}case-{meta['id']}-{role}.zip"
        return name, buf.getvalue()


# ------------------------------------------------------------------------------------------------- the store

class CaseStore:
    """All cases under one local folder. One lock serialises every change, so double clicks queue rather than race."""

    def __init__(self, root, bundle=None):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        self.bundle_path = Path(bundle) if bundle else DEFAULT_BUNDLE
        self.lock = threading.RLock()

    def bundle(self):
        return bundle_status(self.bundle_path)

    def list(self):
        out = []
        for d in sorted(self.root.iterdir()):
            if CASE_ID.match(d.name) and (d / "case.json").exists():
                try:
                    out.append(Case(d).summary())
                except (ValueError, KeyError, OSError):
                    continue
        return sorted(out, key=lambda c: c["created_utc"], reverse=True)

    def get(self, cid):
        if not CASE_ID.match(str(cid or "")) or not (self.root / cid / "case.json").exists():
            raise CaseError("No such case.")
        return Case(self.root / cid)

    def _new(self, kind, title, description, synthetic=False):
        cid = "c" + secrets.token_hex(4)
        d = self.root / cid
        d.mkdir()
        (d / "inputs").mkdir()
        meta = {"format": CASE_FORMAT, "id": cid, "kind": kind, "synthetic": kind == "example" or bool(synthetic),
                "title": title, "description": description, "created_utc": _now().isoformat(), "history": []}
        (d / "case.json").write_text(json.dumps(meta, indent=1) + "\n")
        return Case(d)

    def create(self, title, description="", synthetic=False):
        """A case for a real screen. ``synthetic=True`` marks a practice case: the same real checker and model, on
        inputs the researcher declares invented, labelled SYNTHETIC in the lock record and every export."""
        title = str(title or "").strip()[:120]
        if not title:
            raise CaseError("Give the case a short title, for example 'Colorectal organoid screen, spring 2027'.")
        with self.lock:
            case = self._new("real", title, str(description or "")[:4000], synthetic)
            if synthetic:
                (case.inputs / pf.SYNTHETIC_MARKER).write_text(
                    "SYNTHETIC practice case: inputs declared invented by the researcher. Not real data, not evidence.\n")
            case._event("practice case created (synthetic inputs)" if synthetic else "case created")
            return case

    def example(self, fresh=False):
        """Reopen the SYNTHETIC example, or start a new copy."""
        with self.lock:
            if not fresh:
                for c in self.list():
                    if c["kind"] == "example":
                        return self.get(c["id"])
            case = self._new("example", "SYNTHETIC example: 24 invented organoid models",
                             "A planned screen of 10 compounds at 0.625 uM in 24 invented organoid models, one per "
                             "invented donor group. Everything in this case is invented.")
            pf.synthetic_example(case.inputs, n_donors=24, seed=EXAMPLE_SEED)
            case._event("SYNTHETIC example created")
            return case


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="Researcher cases (normally used through `python src/workspace.py serve`).")
    ap.add_argument("--root", default=str(ROOT / ".data-cache" / "workspace" / "cases"))
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list")
    a = ap.parse_args(argv)
    print(json.dumps(CaseStore(a.root).list(), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
