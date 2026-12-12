"""Serve aggregate response estimates at the observed concentrations of known PRISM compounds."""

import hashlib
import json
import math
from collections import defaultdict
from functools import lru_cache
from pathlib import Path


STUDY = Path(__file__).resolve().parents[1] / "experiments" / "response-probability-1"


@lru_cache(maxsize=1)
def _catalog():
    raw_model = (STUDY / "model.json").read_bytes()
    model = json.loads(raw_model)
    validation = json.loads((STUDY / "validation.json").read_text(encoding="utf-8"))
    if (model["format"] != "qhl-response-probability/1"
            or validation["format"] != "qhl-response-probability-validation/1"
            or validation["model_sha256"] != hashlib.sha256(raw_model).hexdigest()
            or model["split_sha256"] != validation["split"]["manifest_sha256"]):
        raise RuntimeError("The PRISM fit and validation record do not match.")

    actual = defaultdict(dict)
    nominal = defaultdict(dict)
    validation_rows = {(r["compound_id"], r["dose_um"]): r for r in validation["conditions"]}
    for row in model["conditions"]:
        cid, dose, level = row["compound_id"], row["dose_um"], row["nominal_dose_um"]
        if dose in actual[cid] or level in nominal[cid]:
            raise RuntimeError("Repeated PRISM compound and concentration in the fit.")
        counts = validation_rows.pop((cid, dose), None)
        if counts is None:
            raise RuntimeError("Validation record missing for a fitted PRISM condition.")
        actual[cid][dose] = {
            "compound_id": cid, "name": row["name"], "nominal_dose_um": level, "dose_um": dose,
            "hits": row["train_hits"], "donors": row["train_donors"], "probability": row["probability"],
            "prior_rate": row["dose_prior"], "prior_weight": model["prior_strength"],
            "median_log2fc": row["median_log2fc"], "validation_hits": counts["validation_hits"],
            "validation_donors": counts["validation_donors"],
        }
        nominal[cid][level] = dose
    if validation_rows:
        raise RuntimeError("Validation record contains conditions outside the PRISM fit.")

    compounds = []
    for cid, levels in nominal.items():
        doses = [levels[level] for level in sorted(levels)]
        compounds.append({"id": cid, "name": actual[cid][doses[0]]["name"], "doses": doses,
                          "nominal_doses": sorted(levels)})
    compounds.sort(key=lambda c: (c["name"].casefold(), c["id"]))
    summary = {k: validation[k] for k in ("endpoint", "design", "weighting", "uncertainty", "overall", "by_dose")}
    menu = {"compounds": compounds, "validation": summary, "threshold_log2fc": model["threshold_log2fc"],
            "model_sha256": validation["model_sha256"], "prior_weight": model["prior_strength"],
            "source_url": "https://doi.org/" + model["provenance"]["doi"]}
    return menu, actual, nominal


def options():
    """Return the supported full compound IDs, paired nominal/actual concentrations, and validation summary."""
    return _catalog()[0]


def _check_id(cid, known):
    if not isinstance(cid, str) or cid not in known:
        raise ValueError("Select a supported full Broad compound ID from the study.")


def _check_dose(dose):
    if (type(dose) not in (int, float) or dose <= 0
            or (isinstance(dose, float) and not math.isfinite(dose))):
        raise ValueError("Provide a finite positive numeric concentration in micromolar.")


def estimate(compound_id, dose_um):
    """Look up the fitted risk at an exact published concentration."""
    menu, actual, _ = _catalog()
    _check_id(compound_id, actual)
    _check_dose(dose_um)
    if dose_um not in actual[compound_id]:
        raise ValueError(f"No estimate at that measured concentration for {compound_id}.")
    return {**actual[compound_id][dose_um], "threshold_log2fc": menu["threshold_log2fc"],
            "source_url": menu["source_url"]}


def compare(compound_ids, nominal_dose_um):
    """Compare a full panel at one nominal level, returning each compound's actual tested concentration."""
    if not isinstance(compound_ids, list) or not 1 <= len(compound_ids) <= 10:
        raise ValueError("Select between one and ten distinct compounds.")
    _check_dose(nominal_dose_um)
    menu, actual, nominal = _catalog()
    seen = set()
    rows = []
    for cid in compound_ids:
        _check_id(cid, actual)
        if cid in seen:
            raise ValueError("Select each compound only once.")
        seen.add(cid)
        if nominal_dose_um not in nominal[cid]:
            raise ValueError(f"No estimate at that nominal concentration for {cid}.")
        rows.append(dict(actual[cid][nominal[cid][nominal_dose_um]]))
    rows.sort(key=lambda r: (-r["probability"], r["compound_id"]))
    return {"rows": rows, "threshold_log2fc": menu["threshold_log2fc"], "nominal_dose_um": nominal_dose_um,
            "model_sha256": menu["model_sha256"],
            "source_url": menu["source_url"]}
