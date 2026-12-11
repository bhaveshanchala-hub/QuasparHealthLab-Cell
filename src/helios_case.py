"""helios-case: carry one researcher's real case from upload through rank, plan, lock, export and score.

The study planner in `helios_plan.py` is tied to the synthetic acceptance case HX-014. This module is the
case-centric spine for a *real* case: a coded sample, a cancer type, a gene and endpoint, a dose and exposure,
a panel of up to ten candidates, and (for an upload) a coded pretreatment expression profile. It threads the
same identity through every step so nothing drifts between prediction and measurement:

    case_id · candidate_ids · sample_source · cancer_type · gene · endpoint(direction) · dose · exposure ·
    model_version · effect unit

Ranking is delegated to the frozen `helios_shortlist2` model (`rank_case`). The planner, lock, exports and
scorer here reuse the budget primitives in `helios_plan` but stamp the real case onto every artifact and
filename. A supported case gets a predictive ranking; an UNSUPPORTED sample (wrong endpoint, unvalidated
cancer type, patient-derived or blood-cancer source with no validation) is still usable — its measured genes
are preserved and the researcher builds a MANUAL plan, with the missing evidence named. Untested candidates
stay UNKNOWN; they are never scored as negatives. HX-014 remains available through `helios_plan`.

Research use only. Nothing here is a treatment recommendation.

    python src/helios_case.py template            # print the candidate-table and profile input templates
    python src/helios_case.py rank CASE.json       # rank a case JSON (prints the ranking document)
    python src/helios_case.py plan CASE.json        # rank + build the two-decision plan
    python src/helios_case.py lock CASE.json OUT     # lock the selection (versioned) to OUT
    python src/helios_case.py score CASE.json LOCK OUTCOMES   # match measured outcomes to a locked case
"""
import argparse
import csv
import io
import json
from collections import OrderedDict
from pathlib import Path

import helios_plan as hp
import helios_shortlist2 as h2

ROOT = Path(__file__).resolve().parents[1]

CASE_FORMAT = "qhl-helios-case/1"
MODEL_VERSION = h2.EXPERIMENT                      # the served model's experiment id (helios-shortlist-2)
EFFECT_UNIT = h2.hs.EFFECT_UNIT
SAMPLE_SOURCES = ("established cell line", "patient-derived tumor", "blood cancer population", "unknown")
DEFAULT_CONSTRAINTS = {"slots": 3, "material_units": 8, "money": 500,
                       "shared_control": {"id": "CTRL-shared", "units": 1, "cost": 100}}


# ----------------------------------------------------------------- the case spec

def normalize_case(spec):
    """Validate and fill a case dict. Preserves the researcher's cancer-type label verbatim. Requires an
    explicit sample source (one of SAMPLE_SOURCES, 'unknown' allowed). Candidates: 2..10, each with an id and
    a token (Tahoe name or SMILES); optional per-candidate material units and cost."""
    errors = []
    case_id = str(spec.get("case_id") or "").strip()
    if not case_id:
        errors.append("case_id is required")
    source = str(spec.get("sample_source") or "").strip()
    if source not in SAMPLE_SOURCES:
        errors.append(f"sample_source must be one of {list(SAMPLE_SOURCES)} (use 'unknown' if not known)")
    gene = str(spec.get("gene") or "").strip()
    if not gene:
        errors.append("gene is required")
    direction = str(spec.get("direction") or "decrease").strip()
    if direction not in ("decrease", "increase"):
        errors.append("direction must be 'decrease' or 'increase'")
    cands = spec.get("candidates") or []
    norm_cands = []
    seen_ids = set()
    for i, c in enumerate(cands, 1):
        cid = str(c.get("candidate_id") or c.get("id") or f"C{i:02d}").strip()
        tok = str(c.get("token") or c.get("compound") or "").strip()
        if not tok:
            errors.append(f"candidate row {i} ({cid}): a token (Tahoe name or SMILES) is required")
        if cid in seen_ids:
            errors.append(f"candidate id '{cid}' is used more than once")
        seen_ids.add(cid)
        row = OrderedDict([("candidate_id", cid), ("token", tok)])
        row["units"] = _num(c.get("units"), 1)
        row["cost"] = _num(c.get("cost"), 0)
        norm_cands.append(row)
    if not (2 <= len(norm_cands) <= h2.hs.PANEL_SIZE):
        errors.append(f"give between 2 and {h2.hs.PANEL_SIZE} candidates (got {len(norm_cands)})")
    cons = dict(DEFAULT_CONSTRAINTS)
    for k in ("slots", "material_units", "money"):
        if spec.get(k) is not None:
            cons[k] = _num(spec.get(k), cons[k])
    if spec.get("shared_control"):
        sc = spec["shared_control"]
        cons["shared_control"] = {"id": str(sc.get("id") or "CTRL-shared"),
                                  "units": _num(sc.get("units"), 1), "cost": _num(sc.get("cost"), 100)}
    case = OrderedDict([
        ("format", CASE_FORMAT),
        ("case_id", case_id),
        ("synthetic", bool(spec.get("synthetic", False))),
        ("sample_source", source),
        ("cancer_type", spec.get("cancer_type") if spec.get("cancer_type") not in (None, "") else "unspecified"),
        ("gene", gene), ("direction", direction),
        ("readout", str(spec.get("readout") or "RNA").strip()),
        ("dose_uM", _num(spec.get("dose_uM", spec.get("dose")), 5.0)),
        ("exposure_hours", int(_num(spec.get("exposure_hours", spec.get("hours")), 24))),
        ("model_version", MODEL_VERSION), ("effect_unit", EFFECT_UNIT),
        ("cell_line", spec.get("cell_line") or None),
        ("profile", spec.get("profile") or None),
        ("candidates", norm_cands),
        ("constraints", cons),
    ])
    return case, errors


def _num(v, default):
    if v is None or v == "":
        return default
    try:
        f = float(v)
        return int(f) if f == int(f) else f
    except (TypeError, ValueError):
        return default


# ----------------------------------------------------------------- rank (delegates to the frozen model)

def _rank_namespace(case):
    """Build the argparse-style object helios_shortlist2.rank_case expects from a normalized case."""
    tokens = ",".join(c["token"] for c in case["candidates"])
    return argparse.Namespace(
        cell_line=case.get("cell_line") or None,
        profile=None, profile_dict=case.get("profile") or None,
        cancer_type=case.get("cancer_type") if case.get("cancer_type") != "unspecified" else None,
        sample_source=case.get("sample_source"),
        gene=case["gene"], readout=case.get("readout", "RNA"),
        direction=case["direction"], dose=str(case["dose_uM"]), hours=str(case["exposure_hours"]),
        candidates=tokens)


def _withheld_doc(case, reason):
    """A ranking document for an upload the model cannot rank at all (no benchmark line and no profile, or
    a readout/dose the model does not serve). The workflow stays usable: the researcher builds a manual plan."""
    return OrderedDict([
        ("served_model", case["model_version"]), ("ranking_withheld", "Insufficient evidence to rank"),
        ("validation", OrderedDict([("gate", "insufficient"),
            ("cancer_type_scope", case.get("cancer_type")),
            ("missing_comparison", [reason])])),
        ("displayed_candidates", [OrderedDict([
            ("candidate", c["token"]), ("candidate_id", c["candidate_id"])]) for c in case["candidates"]])])


def model_available():
    """True when the fitted helios-shortlist-2 model is present in this checkout. The model lives under
    .data-cache (git-ignored), so a fresh checkout / CI runner has no weights and must stay usable."""
    try:
        return (h2.LOCAL / "model.npz").exists()
    except Exception:
        return False


def rank(case):
    """Rank the case with the frozen model. Returns the model's ranking document, with the researcher's
    candidate_id attached to each row by position/token so downstream steps can carry the id. When the model
    is not built in this checkout, or it cannot score the upload at all (coded line, no profile, unsupported
    readout/dose), the result is a withheld document rather than an error, so the manual plan path stays open."""
    if not model_available():
        return _withheld_doc(case, "the fitted model is not built in this checkout "
                             "(.data-cache/helios-shortlist-2/model.npz is absent); plan manually or build the model")
    try:
        doc = h2.rank_case(_rank_namespace(case))
    except (ValueError, KeyError, SystemExit, FileNotFoundError, OSError) as e:
        return _withheld_doc(case, "the model has no profile or benchmark line to rank this upload: %s" % e)
    tok_to_id = {}
    for c in case["candidates"]:
        tok_to_id.setdefault(c["token"], c["candidate_id"])
    rows = doc.get("ranking") or doc.get("displayed_candidates") or []
    for r in rows:
        r["candidate_id"] = tok_to_id.get(r.get("candidate"), r.get("candidate"))
    return doc


# ----------------------------------------------------------------- plan (two decisions; supported or manual)

def _served_effect(row):
    if "served_predicted_effect" in row:
        return row.get("served_predicted_effect")
    return row.get("predicted_effect_candidate_only")


def plan(case, ranking_doc, overrides=None, base_shortlist=None):
    """Turn a ranking into the two decisions. Supported case (gate rankable): a biological ranking by the
    served model and a budget-fitting practical shortlist. Unsupported case: a MANUAL plan — candidates are
    selectable by id with no predicted effect, the researcher builds the shortlist by override, and the
    missing evidence is named. Returns a plan document stamped with the case identity."""
    cons = case["constraints"]
    control = cons["shared_control"]
    limits = {"slots": cons["slots"], "material_units": cons["material_units"], "money": cons["money"]}
    units_of = {c["candidate_id"]: c["units"] for c in case["candidates"]}
    cost_of = {c["candidate_id"]: c["cost"] for c in case["candidates"]}
    valid_ids = {c["candidate_id"] for c in case["candidates"]}
    supported = ranking_doc.get("validation", {}).get("gate") == "rankable"
    head = _plan_head(case, ranking_doc, supported)

    if supported:
        cand_dicts = []
        for r in ranking_doc.get("ranking", []):
            cid = r["candidate_id"]
            cand_dicts.append({"id": cid, "predicted_effect": _served_effect(r),
                               "units": units_of.get(cid, 1), "cost": cost_of.get(cid, 0),
                               "token": r.get("candidate")})
        for r in ranking_doc.get("candidates_without_usable_structure", []) or []:
            cid = r.get("candidate_id", r.get("candidate"))
            cand_dicts.append({"id": cid, "predicted_effect": None, "units": units_of.get(cid, 1),
                               "cost": cost_of.get(cid, 0), "token": r.get("candidate"),
                               "reason": r.get("structure", "no usable structure")})
        ranking, held = hp.biological_ranking(cand_dicts, case["direction"])
        shortlist = hp.practical_shortlist(cand_dicts, limits, control, case["direction"])
        head["biological_ranking"] = ranking
        head["insufficient_evidence"] = held
        head["practical_shortlist"] = shortlist
        head["candidates"] = cand_dicts
        base = base_shortlist if base_shortlist is not None else shortlist["shortlist"]
        if overrides:
            head["override_result"] = hp.apply_overrides(cand_dicts, limits, control, base, overrides,
                                                         case["direction"])
            removed = [o["id"] for o in overrides if o.get("action") == "remove"]
            if removed:
                head["replacement"] = hp.suggest_replacement(cand_dicts, limits, control, base, removed[-1],
                                                             case["direction"])
    else:
        head["mode"] = "manual"
        head["manual_note"] = ("This sample is not supported for a predictive rank, so Helios makes no "
                               "ranked recommendation. The measured genes are preserved and the researcher "
                               "selects candidates manually; every selection is recorded.")
        head["missing_for_predictive_rank"] = ranking_doc.get("validation", {}).get("missing_comparison")
        manual_cands = [{"id": c["candidate_id"], "token": c["token"], "units": c["units"], "cost": c["cost"]}
                        for c in case["candidates"]]
        head["candidates"] = manual_cands
        # Building the first plan is a selection and needs no reason; changing an established base
        # (a prior locked selection passed as base_shortlist) is an override and does need one.
        deviating = base_shortlist is not None
        chosen = list(base_shortlist or [])
        recorded = []
        for ov in overrides or []:
            action = ov.get("action") or ("remove" if ov.get("remove") else "add")
            cid = ov.get("id") or ov.get("add") or ov.get("select") or ov.get("remove")
            if cid is None:
                raise ValueError("a manual selection must name a candidate id")
            if cid not in valid_ids:
                raise ValueError("unknown candidate id in manual selection: %s" % cid)
            if deviating and not (ov.get("reason") or "").strip():
                raise ValueError("changing an established selection requires a reason")
            if action == "remove":
                chosen = [i for i in chosen if i != cid]
            elif cid not in chosen:
                chosen.append(cid)
            recorded.append(OrderedDict([
                ("action", action), ("id", cid),
                ("reason", (ov.get("reason") or ("initial selection" if not deviating else "")).strip()),
                ("by", (ov.get("by") or ov.get("initials") or "unattributed").strip()),
                ("made_utc", hp.utc_now())]))
        units_used = sum(units_of.get(i, 1) for i in chosen) + control["units"]
        cost_used = sum(cost_of.get(i, 0) for i in chosen) + control["cost"]
        head["manual_shortlist"] = OrderedDict([
            ("shortlist", chosen), ("shared_control", control["id"]),
            ("slots_used", len(chosen)), ("slots", limits["slots"]),
            ("material_units_used", units_used), ("material_units_budget", limits["material_units"]),
            ("cost_used", cost_used), ("money_budget", limits["money"]),
            ("feasible", len(chosen) <= limits["slots"] and units_used <= limits["material_units"]
             and cost_used <= limits["money"]),
            ("deviates_from_base", deviating),
            ("selections", recorded)])
    return head


def _plan_head(case, ranking_doc, supported):
    return OrderedDict([
        ("format", "qhl-helios-case-plan/1"), ("made_utc", hp.utc_now()),
        ("case_id", case["case_id"]), ("synthetic", case["synthetic"]),
        ("sample_source", case["sample_source"]), ("cancer_type", case["cancer_type"]),
        ("gene", case["gene"]), ("direction", case["direction"]),
        ("dose_uM", case["dose_uM"]), ("exposure_hours", case["exposure_hours"]),
        ("model_version", case["model_version"]), ("effect_unit", case["effect_unit"]),
        ("served_model", ranking_doc.get("served_model")),
        ("supported_for_predictive_rank", supported),
        ("constraints", case["constraints"])])


# ----------------------------------------------------------------- lock (versioned; preserves prior lock)

def _selection_of(plan_doc):
    if plan_doc.get("mode") == "manual":
        return list(plan_doc["manual_shortlist"]["shortlist"])
    if "override_result" in plan_doc:
        return list(plan_doc["override_result"]["shortlist"])
    return list(plan_doc["practical_shortlist"]["shortlist"])


def lock(case, plan_doc, version=1, previous=None):
    """Hash the case identity and the selection so measurements read afterward cannot change it. Versioned:
    an override or re-selection makes a NEW version that references the previous lock's sha, so the earlier
    lock is preserved, not overwritten. `previous` may be a prior lock doc or a bare sha string."""
    prev_sha = previous.get("sha256") if isinstance(previous, dict) else previous
    body = OrderedDict([
        ("case_id", case["case_id"]), ("sample_source", case["sample_source"]),
        ("cancer_type", case["cancer_type"]), ("gene", case["gene"]), ("direction", case["direction"]),
        ("dose_uM", case["dose_uM"]), ("exposure_hours", case["exposure_hours"]),
        ("model_version", case["model_version"]), ("effect_unit", case["effect_unit"]),
        ("selection", sorted(_selection_of(plan_doc))),
        ("shared_control", case["constraints"]["shared_control"]["id"])])
    return OrderedDict([
        ("format", "qhl-helios-case-lock/1"), ("made_utc", hp.utc_now()),
        ("version", int(version)), ("previous_sha256", prev_sha),
        ("locked", body), ("sha256", hp.sha256_text(json.dumps(body, sort_keys=True))),
        ("note", "Outcomes read after this lock cannot change the selection; an override creates a new "
                 "version that references this sha and preserves this lock.")])


# ----------------------------------------------------------------- exports (case-stamped, case_id filenames)

def _csv(header, rows):
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(header)
    for r in rows:
        w.writerow(r)
    return buf.getvalue()


def _slug(text):
    keep = [ch if (ch.isalnum() or ch in "-_") else "-" for ch in str(text)]
    return "".join(keep).strip("-") or "case"


def exports(case, ranking_doc, plan_doc, outcome=None, lock_doc=None):
    """Three separately identifiable files for the real case, each row stamped with the case id, model version,
    endpoint and unit, and labelled synthetic when the case is. Filenames derive from the case id."""
    selection = _selection_of(plan_doc)
    control = case["constraints"]["shared_control"]
    syn = bool(case["synthetic"])
    label = "SYNTHETIC" if syn else "measured-case"
    slug = _slug(case["case_id"])
    tok_of = {c["candidate_id"]: c["token"] for c in case["candidates"]}
    # served effect per candidate (supported cases only)
    eff_of = {}
    for r in ranking_doc.get("ranking", []) or []:
        eff_of[r.get("candidate_id", r.get("candidate"))] = _served_effect(r)

    study = OrderedDict([
        ("format", "qhl-helios-case-study-plan/1"), ("made_utc", hp.utc_now()),
        ("case_id", case["case_id"]), ("synthetic", syn),
        ("sample_source", case["sample_source"]), ("cancer_type", case["cancer_type"]),
        ("gene", case["gene"]), ("direction", case["direction"]),
        ("dose_uM", case["dose_uM"]), ("exposure_hours", case["exposure_hours"]),
        ("model_version", case["model_version"]), ("effect_unit", case["effect_unit"]),
        ("served_model", ranking_doc.get("served_model")),
        ("supported_for_predictive_rank", plan_doc.get("supported_for_predictive_rank")),
        ("constraints", case["constraints"]),
        ("selection", selection),
        ("plan", plan_doc),
        ("lock", lock_doc)])

    ss_header = ["case_id", "sample_id", "role", "sample_source", "cancer_type", "gene",
                 "endpoint_direction", "dose_uM", "exposure_h", "material_units", "cost_usd",
                 "plate", "well", "operator", "model_version", "label"]
    units_of = {c["candidate_id"]: c["units"] for c in case["candidates"]}
    cost_of = {c["candidate_id"]: c["cost"] for c in case["candidates"]}
    ss_rows = []
    for cid in selection:
        ss_rows.append([case["case_id"], cid, "test", case["sample_source"], case["cancer_type"], case["gene"],
                        case["direction"], case["dose_uM"], case["exposure_hours"],
                        units_of.get(cid, 1), cost_of.get(cid, 0), "", "", "", case["model_version"], label])
    ss_rows.append([case["case_id"], control["id"], "shared_control", case["sample_source"], case["cancer_type"],
                    case["gene"], case["direction"], case["dose_uM"], case["exposure_hours"],
                    control["units"], control["cost"], "", "", "", case["model_version"], label])

    # The results file carries, on every row, everything the scorer re-validates on reimport: the case id,
    # endpoint direction, planned material units, and the lock version + digest it was sealed against. An
    # override makes a new lock with a new digest, so a file exported from the earlier lock is detected as
    # stale rather than silently recorded.
    lock_version = lock_doc["version"] if lock_doc else ""
    lock_sha = lock_doc["sha256"] if lock_doc else ""
    rt_header = ["case_id", "result_id", "candidate_id", "token", "role", "endpoint_direction",
                 "material_units", "predicted_effect", "effect_unit", "measured_effect", "outcome",
                 "model_version", "lock_version", "lock_sha256", "label"]
    rt_rows = []
    pos = set((outcome or {}).get("positives", []))
    for i, cid in enumerate(selection, 1):
        measured = ""
        call = "unknown"
        if outcome:
            m = outcome.get("measured", {}).get(cid)
            if m is not None:
                measured = m
            if cid in pos:
                call = "positive"
            elif cid in set(outcome.get("tested", [])):
                call = "negative"
        rt_rows.append([case["case_id"], f"R{i:02d}", cid, tok_of.get(cid, ""), "test",
                        case["direction"], units_of.get(cid, 1), eff_of.get(cid, ""), case["effect_unit"],
                        measured, call, case["model_version"], lock_version, lock_sha, label])
    rt_rows.append([case["case_id"], f"R{len(selection) + 1:02d}", control["id"], "", "shared_control",
                    case["direction"], control["units"], "", case["effect_unit"], "", "control",
                    case["model_version"], lock_version, lock_sha, label])

    return OrderedDict([
        ("study_plan_json", json.dumps(study, indent=1)),
        ("sample_sheet_csv", _csv(ss_header, ss_rows)),
        ("results_table_csv", _csv(rt_header, rt_rows)),
        ("results_table_rows", [OrderedDict(zip(rt_header, r)) for r in rt_rows]),
        ("filenames", OrderedDict([("study_plan", f"helios-{slug}-study-plan.json"),
                                   ("sample_sheet", f"helios-{slug}-sample-sheet.csv"),
                                   ("results_table", f"helios-{slug}-results.csv")]))])


# ----------------------------------------------------------------- score (match measurements to the lock)

def _measured_value(raw):
    """A results cell is MEASURED only when it holds a number. Blank, whitespace or None means the candidate
    was not run and stays unknown. Returns (value_or_None, is_blank, is_bad_number)."""
    if raw is None:
        return None, True, False
    s = str(raw).strip()
    if s == "":
        return None, True, False
    try:
        return float(s), False, False
    except (TypeError, ValueError):
        return None, False, True


def _lock_digest(lock_doc):
    return hp.sha256_text(json.dumps(lock_doc["locked"], sort_keys=True))


def score(case, lock_doc, outcomes):
    """Match imported outcomes to a locked case. `outcomes` is a dict:
        {case_id, endpoint_direction, effect_unit, lock_version, lock_sha256,
         rows: [{candidate_id, measured_effect, recognized?, case_id?, material_units?,
                 endpoint_direction?, lock_version?, lock_sha256?}]}.

    Before any result is recorded the scorer re-validates the file against the lock:
      * the lock's own SHA-256 is recomputed from its locked body and must match (a tampered lock is refused);
      * the top-level case id, endpoint direction and effect unit must match the lock;
      * every row's case id must match (a file that mixes cases is refused);
      * candidate ids must be unique (a duplicated candidate is refused);
      * each row's material units must match the case's planned units for that candidate;
      * each row's endpoint direction, where present, must match the lock; and
      * the file's lock version/digest, where present, must match the CURRENT lock — a file exported from an
        earlier lock version (e.g. before an override) is refused as STALE rather than silently recorded.
    Only then are measurements scored over the LOCKED selection: a numeric cell is TESTED, a blank cell stays
    UNKNOWN (never scored negative), and candidates absent from the file also stay unknown."""
    locked = lock_doc["locked"]
    mismatches = []

    # (0) lock integrity: the digest must be reproducible from the locked body itself.
    recomputed = _lock_digest(lock_doc)
    if recomputed != lock_doc.get("sha256"):
        mismatches.append(f"lock digest does not verify: recomputed {recomputed[:12]}… "
                          f"!= stored {str(lock_doc.get('sha256'))[:12]}… (the lock has been altered)")
        return OrderedDict([("format", "qhl-helios-case-score/1"), ("matched", False),
                            ("mismatches", mismatches),
                            ("note", "measurements were refused: the lock itself failed its integrity check")])

    cur_sha = lock_doc.get("sha256")
    cur_ver = lock_doc.get("version")

    # (1) top-level identity.
    if str(outcomes.get("case_id") or "").strip() != locked["case_id"]:
        mismatches.append(f"result case_id '{outcomes.get('case_id')}' != locked case_id '{locked['case_id']}'")
    if outcomes.get("endpoint_direction") and outcomes["endpoint_direction"] != locked["direction"]:
        mismatches.append(f"endpoint direction '{outcomes.get('endpoint_direction')}' != locked "
                          f"'{locked['direction']}'")
    if outcomes.get("effect_unit") and outcomes["effect_unit"] != locked["effect_unit"]:
        mismatches.append(f"effect unit '{outcomes.get('effect_unit')}' != locked '{locked['effect_unit']}'")

    # (1b) stale export: the file carries the lock it was sealed against; it must be the current lock.
    file_sha = (outcomes.get("lock_sha256") or "").strip()
    if file_sha and cur_sha and file_sha != cur_sha:
        mismatches.append(f"stale export: results were sealed against lock {file_sha[:12]}… but the current "
                          f"lock is {cur_sha[:12]}… — re-export from the current lock (an override makes a "
                          f"new lock version)")
    file_ver = outcomes.get("lock_version")
    if file_ver not in (None, "") and cur_ver is not None and str(file_ver) != str(cur_ver):
        mismatches.append(f"stale export: results carry lock version {file_ver} but the current lock is "
                          f"version {cur_ver}")

    # (2) per-row validation: mixed cases, duplicate ids, wrong units, per-row direction/lock.
    rows = outcomes.get("rows", []) or []
    units_of = {c["candidate_id"]: c.get("units") for c in case.get("candidates", [])}
    seen = set()
    for r in rows:
        cid = str(r.get("candidate_id") or "").strip()
        if not cid:
            mismatches.append("a results row has no candidate_id")
            continue
        if cid in seen:
            mismatches.append(f"duplicate candidate id '{cid}' in the results file")
        seen.add(cid)
        rc = r.get("case_id")
        if rc not in (None, "") and str(rc).strip() != locked["case_id"]:
            mismatches.append(f"row '{cid}' carries case_id '{rc}' != locked '{locked['case_id']}' "
                              f"(the file mixes cases)")
        rd = r.get("endpoint_direction")
        if rd not in (None, "") and str(rd).strip() != locked["direction"]:
            mismatches.append(f"row '{cid}' endpoint direction '{rd}' != locked '{locked['direction']}'")
        ru = r.get("material_units")
        if ru not in (None, "") and cid in units_of and units_of[cid] not in (None, ""):
            try:
                if int(float(ru)) != int(float(units_of[cid])):
                    mismatches.append(f"row '{cid}' material units {ru} != planned {units_of[cid]}")
            except (TypeError, ValueError):
                mismatches.append(f"row '{cid}' has non-numeric material units '{ru}'")
        rsha = (r.get("lock_sha256") or "").strip()
        if rsha and cur_sha and rsha != cur_sha:
            mismatches.append(f"row '{cid}' was sealed against a different lock ({rsha[:12]}…) — stale export")
        _, _, bad = _measured_value(r.get("measured_effect"))
        if bad:
            mismatches.append(f"row '{cid}' has a non-numeric measured_effect '{r.get('measured_effect')}'")

    if mismatches:
        return OrderedDict([("format", "qhl-helios-case-score/1"), ("matched", False),
                            ("mismatches", mismatches),
                            ("note", "measurements were refused before recording: they do not match the lock")])

    # (3) score over the locked selection. Blank => unknown (not tested); a number => tested.
    selection = list(locked["selection"])
    by_cand = {str(r.get("candidate_id")): r for r in rows}
    per = []
    tested, positives = [], []
    for cid in selection:
        row = by_cand.get(cid)
        measured, is_blank, _ = _measured_value(row.get("measured_effect")) if row is not None else (None, True, False)
        if row is None or is_blank:
            note = "not in the results file; stays unknown" if row is None else "blank measurement; stays unknown"
            per.append(OrderedDict([("candidate_id", cid), ("status", "unknown"),
                                    ("measured_effect", None), ("note", note)]))
            continue
        tested.append(cid)
        recognized = row.get("recognized")
        if recognized is None:
            sgn = -1.0 if locked["direction"] == "decrease" else 1.0
            recognized = (sgn * measured) > 0            # moved the endpoint the wanted way
        if recognized:
            positives.append(cid)
        per.append(OrderedDict([("candidate_id", cid), ("status", "positive" if recognized else "negative"),
                                ("measured_effect", measured)]))
    extra = sorted(set(by_cand) - set(selection))
    hits = sorted(set(tested) & set(positives))
    return OrderedDict([
        ("format", "qhl-helios-case-score/1"), ("matched", True),
        ("case_id", locked["case_id"]), ("locked_sha256", lock_doc["sha256"]),
        ("lock_version", cur_ver),
        ("gene", locked["gene"]), ("direction", locked["direction"]), ("effect_unit", locked["effect_unit"]),
        ("selection", selection), ("per_candidate", per),
        ("n_tested", len(tested)), ("n_positive", len(hits)),
        ("n_unknown", len(selection) - len(tested)),
        ("measured_outside_selection", extra or None),
        ("note", "candidates not measured stay unknown; they are not counted as negatives")])


# ----------------------------------------------------------------- input templates + importers

def template_candidates_csv():
    header = ["candidate_id", "token", "units", "cost"]
    example = [["C01", "Docetaxel", "2", "100"],
               ["C02", "Rapamycin", "2", "100"],
               ["C03", "CCO (a SMILES string)", "2", "100"]]
    return _csv(header, example)


def template_profile_json():
    return json.dumps(OrderedDict([
        ("_comment", "Coded pretreatment expression profile: {gene_symbol: log2(TPM+1)}. Use coded gene "
                     "symbols only; no patient identifiers. Any human cancer type, including blood cancers."),
        ("FOS", 4.21), ("ACTG1", 7.80), ("JUN", 3.15)]), indent=1)


def parse_candidates_csv(text):
    """Parse an uploaded candidate table, returning (rows, errors) with row-level messages. Tolerant of
    header case and extra columns; requires candidate_id and token."""
    rows, errors = [], []
    try:
        reader = csv.DictReader(io.StringIO(text))
        fields = {(f or "").strip().lower(): f for f in (reader.fieldnames or [])}
    except Exception as e:                                   # noqa: BLE001
        return [], [f"could not read the file as CSV: {e}"]
    if "token" not in fields and "compound" not in fields:
        errors.append("missing a 'token' column (Tahoe name or SMILES per candidate)")
    tok_key = fields.get("token") or fields.get("compound")
    id_key = fields.get("candidate_id") or fields.get("id")
    u_key = fields.get("units")
    c_key = fields.get("cost")
    for i, raw in enumerate(reader, 1):
        tok = (raw.get(tok_key) or "").strip() if tok_key else ""
        cid = (raw.get(id_key) or "").strip() if id_key else f"C{i:02d}"
        if not tok:
            errors.append(f"row {i}: empty token (need a Tahoe name or SMILES)")
            continue
        row = OrderedDict([("candidate_id", cid or f"C{i:02d}"), ("token", tok)])
        if u_key and (raw.get(u_key) or "").strip():
            if _is_num(raw[u_key]):
                row["units"] = _num(raw[u_key], 1)
            else:
                errors.append(f"row {i}: units '{raw[u_key]}' is not a number")
        if c_key and (raw.get(c_key) or "").strip():
            if _is_num(raw[c_key]):
                row["cost"] = _num(raw[c_key], 0)
            else:
                errors.append(f"row {i}: cost '{raw[c_key]}' is not a number")
        rows.append(row)
    if not rows and not errors:
        errors.append("no candidate rows found")
    return rows, errors


def parse_profile(text):
    """Parse a coded pretreatment profile (JSON {gene: value} or a two-column TSV/CSV). Returns (dict,
    errors). Skips comment keys starting with '_'."""
    text = (text or "").strip()
    if not text:
        return {}, ["the profile file is empty"]
    if text[0] in "{[":
        try:
            obj = json.loads(text)
        except Exception as e:                              # noqa: BLE001
            return {}, [f"profile is not valid JSON: {e}"]
        prof, errors = {}, []
        for k, v in obj.items():
            if str(k).startswith("_"):
                continue
            if _is_num(v):
                prof[str(k)] = float(v)
            else:
                errors.append(f"gene '{k}': value '{v}' is not a number")
        if not prof and not errors:
            errors.append("no gene:value pairs found in the profile")
        return prof, errors
    # delimited
    prof, errors = {}, []
    delim = "\t" if "\t" in text.splitlines()[0] else ","
    for i, line in enumerate(text.splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(delim)
        if len(parts) < 2:
            errors.append(f"line {i}: expected 'gene{delim}value'")
            continue
        g, v = parts[0].strip(), parts[1].strip()
        if g.lower() in ("gene", "gene_symbol", "symbol"):
            continue                                         # header
        if _is_num(v):
            prof[g] = float(v)
        else:
            errors.append(f"line {i}: value '{v}' for gene '{g}' is not a number")
    if not prof and not errors:
        errors.append("no gene:value pairs found in the profile")
    return prof, errors


def _is_num(v):
    try:
        float(v)
        return True
    except (TypeError, ValueError):
        return False


# ----------------------------------------------------------------- commands

def _read_json(path):
    return json.loads(Path(path).read_text())


def command_template(args):
    print("# candidate table (CSV)\n" + template_candidates_csv())
    print("# coded pretreatment profile (JSON)\n" + template_profile_json())
    return 0


def command_rank(args):
    case, errors = normalize_case(_read_json(args.case))
    if errors:
        print(json.dumps({"errors": errors}, indent=1)); return 2
    print(json.dumps(rank(case), indent=1))
    return 0


def command_plan(args):
    case, errors = normalize_case(_read_json(args.case))
    if errors:
        print(json.dumps({"errors": errors}, indent=1)); return 2
    doc = rank(case)
    print(json.dumps(plan(case, doc), indent=1))
    return 0


def command_lock(args):
    case, errors = normalize_case(_read_json(args.case))
    if errors:
        print(json.dumps({"errors": errors}, indent=1)); return 2
    doc = rank(case)
    lk = lock(case, plan(case, doc))
    Path(args.out).write_text(json.dumps(lk, indent=1) + "\n")
    print(json.dumps(lk, indent=1))
    return 0


def command_score(args):
    case, errors = normalize_case(_read_json(args.case))
    if errors:
        print(json.dumps({"errors": errors}, indent=1)); return 2
    lk = _read_json(args.lock)
    outcomes = _read_json(args.outcomes)
    print(json.dumps(score(case, lk, outcomes), indent=1))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="command", required=True)
    sub.add_parser("template")
    r = sub.add_parser("rank"); r.add_argument("case")
    p = sub.add_parser("plan"); p.add_argument("case")
    lk = sub.add_parser("lock"); lk.add_argument("case"); lk.add_argument("out")
    sc = sub.add_parser("score"); sc.add_argument("case"); sc.add_argument("lock"); sc.add_argument("outcomes")
    args = ap.parse_args(argv)
    return {"template": command_template, "rank": command_rank, "plan": command_plan,
            "lock": command_lock, "score": command_score}[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
