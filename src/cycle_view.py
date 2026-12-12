"""Compare's "predict for your own drug and cells" step: the frozen cycle-response-1 model, read only.

Nothing here fits or retrains anything, and nothing leaves the machine: the uploaded expression table is
parsed in memory and is not written to disk.

Which model answers:
  research   .data-cache/cycle-response-1/checkpoint/cycle-response-1.npz, used only when its sha256 equals
             the one recorded in experiments/cycle-response-1/checkpoint.json;
  synthetic  <work dir>/cycle-response-synthetic/cycle-response-1.npz, a model fitted to made-up data
             (python src/cycle_response.py synthetic-checkpoint), for checking the interface;
  absent     neither file is on this machine: the page says so and shows how to rebuild the model.
"""
from __future__ import annotations

import json
import threading
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP_DIR = ROOT / "experiments" / "cycle-response-1"
RESEARCH = ROOT / ".data-cache" / "cycle-response-1" / "checkpoint" / "cycle-response-1.npz"
SYNTHETIC_DIR = "cycle-response-synthetic"
MAX_BYTES = 8 * 1024 * 1024
REBUILD = ["python src/cell_state.py run", "python src/cycle_response.py stream", "python src/cycle_response.py build",
           "python src/cycle_response.py develop --stage families scan shuffled gbm compact report",
           "python src/cycle_response.py freeze-model", "python src/cycle_response.py test"]

_lock = threading.Lock()
_cache = {}


class CycleRefused(ValueError):
    """The request cannot be answered; the message is shown to the researcher."""


def _json(path):
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def locate(work_dir):
    """(kind, path, note). The research checkpoint is used only if it is the frozen one."""
    import tahoe_release as tr
    record = _json(EXP_DIR / "checkpoint.json")
    if RESEARCH.exists() and record:
        key = (str(RESEARCH), RESEARCH.stat().st_mtime_ns)
        with _lock:
            digest = _cache.get(("sha", key))
            if digest is None:
                digest = _cache[("sha", key)] = tr.sha256_file(RESEARCH)
        if digest == record.get("sha256"):
            return "research", RESEARCH, None
        return "absent", None, "A checkpoint file is on this machine but it is not the frozen one, so it is not used."
    synthetic = Path(work_dir) / SYNTHETIC_DIR / "cycle-response-1.npz"
    if synthetic.exists():
        return "synthetic", synthetic, None
    return "absent", None, None


def _predictor(path):
    import cycle_response as cr
    key = (str(path), Path(path).stat().st_mtime_ns)
    with _lock:
        hit = _cache.get(key)
        if hit is None:
            hit = _cache[key] = cr.Predictor(path)
        return hit


def track_record():
    """The committed, aggregate results a researcher should read next to any prediction."""
    result, record = _json(EXP_DIR / "result.json"), _json(EXP_DIR / "checkpoint.json")
    counts, dev = _json(EXP_DIR / "counts.json"), _json(EXP_DIR / "development.json")
    out = {"plan": "experiments/cycle-response-1/plan.json"}
    if record:
        out["checkpoint_sha256"] = record["sha256"]
        out["selected"], out["strongest_baseline"] = record["selected"], record["strongest_baseline"]
    if counts:
        t = counts["response_model_training"]
        out["trained_on"] = {k: t[k] for k in ("unique_profiles_used", "aggregated_rows_well_by_line", "drugs",
                                                 "scaffold_groups", "cell_lines", "donor_groups", "wells", "plates",
                                                 "studies")}
    if result:
        block = result["blocks"]["reserved_test"]
        sel, base = result["selected"], result["strongest_baseline"]
        out["reserved_test"] = {
            "what": "reserved scaffolds x reserved donors of Tahoe-100M (a within-study test)",
            "conditions": block["conditions"], "drugs": block["drugs"], "cell_lines": block["cell_lines"],
            "macro_mae_pp": {m: block["macro_mae_pp"][m] for m in dict.fromkeys(["no_change", base, sel])},
            "selected_minus_strongest_baseline_pp": block["selected_minus_strongest_baseline_pp"],
            "interval_coverage": block.get("interval_coverage"), "withholding": block.get("withholding")}
    if dev:
        scan = dev.get("single_pathway_scan") or {}
        out["patterns_brought_forward"] = scan.get("brought_forward", [])
    return out


def status(work_dir):
    kind, path, note = locate(work_dir)
    out = {"available": kind != "absent", "kind": kind, "note": note, "track_record": track_record(),
           "inputs": {"structure": "SMILES", "dose": "uM, 0.05 to 5", "exposure": "24 h only",
                      "expression": "two columns: gene symbol, value; untreated cells; log2(TPM+1) or TPM"},
           "rebuild": REBUILD, "research_use_only": True}
    if path is not None:
        meta = _predictor(path).meta
        out["model"] = {"selected": meta["selected"], "strongest_baseline": meta["strongest_baseline"],
                        "supported": meta["supported"], "panel_genes": len(meta["panel_genes"]),
                        "synthetic": bool(meta.get("synthetic"))}
    if kind == "absent":
        out["message"] = ("The frozen model is not on this machine. Its checkpoint is kept out of the repository; "
                          "rebuild it from the public release with the commands below, then reload this page.")
    elif kind == "synthetic":
        out["message"] = ("SYNTHETIC model: fitted to made-up data to demonstrate the workflow. "
                          "Its numbers mean nothing about any drug or cell.")
    return out


def predict(work_dir, smiles, dose, exposure, units, data):
    """One prediction for the Compare tab. ``data`` is the uploaded expression table's bytes."""
    import cycle_response as cr
    kind, path, note = locate(work_dir)
    if path is None:
        raise CycleRefused(note or "The frozen model is not on this machine; see the rebuild commands.")
    if not data:
        raise CycleRefused("Choose an untreated expression file first.")
    if len(data) > MAX_BYTES:
        raise CycleRefused("The expression file is larger than 8 MB; send two columns: gene symbol and value.")
    if units not in ("log2tpm1", "tpm"):
        raise CycleRefused("Units must be log2(TPM+1) or TPM.")
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise CycleRefused("The expression file is not UTF-8 text.") from None
    try:
        expression = cr.parse_expression(text, units)
    except ValueError as error:
        raise CycleRefused(f"Expression file: {error}") from None
    if len(expression) < 10:
        raise CycleRefused("The expression file has fewer than ten gene rows: expected gene symbol, value.")

    def number(value, label):
        try:
            return float(value)
        except (TypeError, ValueError):
            raise CycleRefused(f"{label} must be a number.") from None
    out = cr.predict_one((smiles or "").strip(), number(dose, "Dose"), number(exposure, "Exposure"), expression,
                         checkpoint=_predictor(path))
    out["model_kind"] = kind
    out["genes_in_file"] = len(expression)
    out["track_record"] = track_record() if kind == "research" else None
    out["explanation_label"] = "hypothesis"
    return out
