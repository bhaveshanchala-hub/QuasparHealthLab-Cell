"""Measured-outcome tables for a frozen case.

One table describes one endpoint dataset. The three datasets are kept apart and never merged:

    baseline_recognition       recognition measured before vaccination
    post_vaccination_readout   response measured after vaccination
    paired_newly_detected      response newly detected after vaccination in a paired assay

Every target in the case appears exactly once, with one explicit state, so a target that was never tested
can never be mistaken for a negative result. These are laboratory readouts. None of them is a statement
about clinical benefit.
"""
import csv
import io
import json
import math
import re

from . import intake
from .engine import CaseError, qhl_studio as qs

DATASETS = ("baseline_recognition", "post_vaccination_readout", "paired_newly_detected")
STATES = ("tested_positive", "tested_negative", "unknown", "withheld", "pooled", "conflicting", "failed_qc",
          "untested")
QC = ("pass", "fail", "not_reported")
UNITS = ("sfu_per_1e6_cells", "percent_of_cd8", "percent_of_cd4", "fold_change", "mfi", "pg_per_ml",
         "stimulation_index", "binary_call")
SELECTION = ("all_targets_tested", "vaccine_targets_only", "pooled_then_deconvoluted", "subset_by_availability",
             "other_documented")
DESCRIPTORS = ("endpoint_dataset", "assay", "time_point", "threshold", "units", "selection_method", "source")
ROW_FIELDS = ("candidate_id", "patient", "specimen", "result_state", "value", "qc_status")
CONTENT_KEYS = ("endpoint_dataset", "assay", "time_point", "threshold", "units", "selection_method", "source",
                "records")
SHORT = re.compile(r"[A-Za-z0-9][A-Za-z0-9 ._()+/:#%,-]{0,79}")


def template_csv():
    head = ",".join(ROW_FIELDS + DESCRIPTORS)
    tail = "post_vaccination_readout,IFN-gamma ELISPOT,week 12 after first dose,50,sfu_per_1e6_cells," \
           "all_targets_tested,Synthetic assay run A"
    rows = [("SYNTHETIC-T01", "tested_positive", "182", "pass"), ("SYNTHETIC-T02", "tested_negative", "12", "pass"),
            ("SYNTHETIC-T03", "untested", "", "not_reported"), ("SYNTHETIC-T04", "failed_qc", "", "fail")]
    return "\r\n".join([head] + [f"{cid},DEMO07,S1,{state},{value},{qc},{tail}" for cid, state, value, qc in rows]) + "\r\n"


def _refuse(issues, truncated=False):
    n = len(issues)
    raise intake.IntakeRefused(f"The outcome table was not attached. {n} problem{'s' if n != 1 else ''} to fix. "
                               "The case and any table already attached are unchanged.", issues, truncated)


def parse(file, settings, meta, registry):
    """Validate one outcome table against the case. Returns the normalized table or raises with every problem."""
    out = intake._Collector()
    name, text = file.get("name"), file.get("text")
    if not isinstance(name, str) or not isinstance(text, str) or not intake.NAME.fullmatch(name):
        raise CaseError("Attach one CSV or JSON outcome table with a plain file name.")
    if len(text.encode("utf-8", "replace")) > settings.max_upload_bytes:
        raise CaseError("The outcome table is larger than this workspace accepts.")
    label = "outcomes" + (".json" if name.lower().endswith(".json") else ".csv")
    text = text.lstrip("\ufeff")
    header, rows, numbers = {}, [], []
    if label.endswith(".json"):
        try:
            obj = json.loads(text, object_pairs_hook=intake._unique)
        except (ValueError, RecursionError):
            raise CaseError("The outcome table is not valid JSON, or repeats a field.") from None
        if not isinstance(obj, dict) or not isinstance(obj.get("records"), list):
            raise CaseError("A JSON outcome table needs the descriptors and one records list.")
        rows = obj.pop("records")
        header = obj
        numbers = list(range(1, len(rows) + 1))
        for key in sorted(set(header) - set(DESCRIPTORS) - {"patient", "specimen"}):
            out.add(label, None, key, "Unsupported field.")
        if not all(isinstance(r, dict) for r in rows):
            raise CaseError("Every outcome record must be an object.")
    else:
        try:
            reader = csv.reader(io.StringIO(text, newline=""), strict=True)
            cols = [c.strip().lower() for c in next(reader, [])]
            if not cols or "" in cols or len(set(cols)) != len(cols):
                raise CaseError("The outcome table needs one header row with unique column names.")
            for line in reader:
                if not line:
                    continue
                if len(line) != len(cols):
                    out.add(label, reader.line_num, None, f"This row has {len(line)} cells; the header has {len(cols)}.")
                    continue
                rows.append(dict(zip(cols, (c.strip() for c in line))))
                numbers.append(reader.line_num)
        except csv.Error:
            raise CaseError("The outcome table is not readable CSV.") from None
        for col in cols:
            if col not in ROW_FIELDS + DESCRIPTORS:
                out.add(label, 1, col, "Unsupported field: " + intake._why_unsupported(col) + "."
                        if col not in ("responder",) else "Use result_state with one of: " + ", ".join(STATES) + ".")
        # In a CSV the descriptors are columns that must hold one value for the whole file.
        for key in DESCRIPTORS:
            values = {r.get(key, "") for r in rows}
            if len(values) > 1:
                out.add(label, None, key, "This column must hold the same value on every row: one table "
                                          "describes one assay and one endpoint.")
            header[key] = next(iter(values)) if len(values) == 1 else ""
    if not rows:
        raise CaseError("The outcome table has no rows.")
    if len(rows) > settings.max_targets:
        raise CaseError(f"The outcome table has more than {settings.max_targets} rows.")

    table = {}
    dataset = str(header.get("endpoint_dataset") or "").strip()
    if dataset not in DATASETS:
        out.add(label, None, "endpoint_dataset", "Use one of: " + ", ".join(DATASETS) + ".")
    table["endpoint_dataset"] = dataset
    for key in ("assay", "time_point", "source"):
        value = str(header.get(key) or "").strip()
        if not SHORT.fullmatch(value) or not re.search("[A-Za-z]", value):
            out.add(label, None, key, "Required: a short description of at most 80 characters.")
        elif intake.scan_value(value):
            out.add(label, None, key, "This value " + intake.scan_value(value) + ".")
        table[key] = value
    units = str(header.get("units") or "").strip().lower()
    if units not in UNITS:
        out.add(label, None, "units", "Use one of: " + ", ".join(UNITS) + ".")
    table["units"] = units
    selection = str(header.get("selection_method") or "").strip().lower()
    if selection not in SELECTION:
        out.add(label, None, "selection_method", "Say how tested targets were chosen. Use one of: "
                + ", ".join(SELECTION) + ".")
    table["selection_method"] = selection
    threshold = header.get("threshold")
    if threshold in (None, ""):
        table["threshold"] = None
        if units != "binary_call":
            out.add(label, None, "threshold", "State the positivity threshold used for this readout.")
    else:
        try:
            table["threshold"] = float(threshold)
            if isinstance(threshold, bool) or not math.isfinite(table["threshold"]) or table["threshold"] < 0:
                raise ValueError
        except (TypeError, ValueError):
            table["threshold"] = None
            out.add(label, None, "threshold", "Must be a non-negative number.")

    known, seen, records = set(registry), {}, []
    accepted = {str(meta.get("specimen"))} | {str(r.get("specimen") if isinstance(r, dict) else r)
                                               for r in (meta.get("specimen_relationships") or [])}
    for row, number in zip(rows, numbers):
        for field in sorted(set(row) - set(ROW_FIELDS) - set(DESCRIPTORS)):
            out.add(label, number, field, "Unsupported field.")
        cid = str(row.get("candidate_id") or "").strip()
        if not qs.CODE.fullmatch(cid):
            out.add(label, number, "candidate_id", "Missing or malformed target id.")
            continue
        if cid not in known:
            out.add(label, number, "candidate_id", "This target is not in the case.")
            continue
        if cid in seen:
            out.add(label, number, "candidate_id", f"Duplicate target (first on row {seen[cid]}). Report one "
                                                    "state per target; use 'conflicting' if assays disagree.")
            continue
        seen[cid] = number
        patient, specimen = str(row.get("patient") or "").strip(), str(row.get("specimen") or "").strip()
        if label.endswith(".json"):
            patient = patient or str(header.get("patient") or "").strip()
            specimen = specimen or str(header.get("specimen") or "").strip()
        if patient != str(meta.get("patient")):
            out.add(label, number, "patient", "Must be this case's patient code.")
        if specimen not in accepted:
            out.add(label, number, "specimen", "Must be a specimen declared for this case.")
        state = str(row.get("result_state") or "").strip().lower()
        if state not in STATES:
            out.add(label, number, "result_state", "Use one of: " + ", ".join(STATES) + ".")
        qc = str(row.get("qc_status") or "").strip().lower() or "not_reported"
        if qc not in QC:
            out.add(label, number, "qc_status", "Use pass, fail or not_reported.")
        elif (qc == "fail") != (state == "failed_qc") and state in STATES:
            out.add(label, number, "qc_status", "A failed quality check is reported as result_state failed_qc, "
                                                "and only then.")
        value = row.get("value")
        if value in (None, ""):
            value = None
        else:
            try:
                value = float(value)
                if isinstance(row.get("value"), bool) or not math.isfinite(value):
                    raise ValueError
            except (TypeError, ValueError):
                out.add(label, number, "value", "Must be a number or blank.")
                value = None
            if value is not None and state in ("untested", "withheld"):
                out.add(label, number, "value", "An untested or withheld target cannot carry a value.")
        records.append({"candidate_id": cid, "patient": patient, "specimen": specimen, "result_state": state,
                        "value": value, "qc_status": qc})
    missing = [c for c in registry if c not in seen]
    if missing and not any(i["field"] == "candidate_id" for i in out.items):
        shown = ", ".join(missing[:8]) + (f" and {len(missing) - 8} more" if len(missing) > 8 else "")
        out.add(label, None, "candidate_id", f"{len(missing)} target(s) in this case have no row: {shown}. List "
                                             "every target once; use 'untested' for targets that were not assayed.")
    if out.items:
        _refuse(out.items, out.truncated)
    order = {c: i for i, c in enumerate(registry)}
    records.sort(key=lambda r: order[r["candidate_id"]])
    table["records"] = records
    table["counts"] = {s: sum(r["result_state"] == s for r in records) for s in STATES}
    table["tested_targets"] = [r["candidate_id"] for r in records
                               if r["result_state"] in ("tested_positive", "tested_negative", "conflicting", "failed_qc")]
    return table


def engine_records(table):
    """The engine's scoring table: a definite call only for a clean tested positive or negative."""
    call = {"tested_positive": "yes", "tested_negative": "no"}
    return [{"candidate_id": r["candidate_id"], "patient": r["patient"], "specimen": r["specimen"],
             "responder": call.get(r["result_state"], ""), "assay": table["assay"], "units": table["units"],
             "source": table["source"]} for r in table["records"]]
