"""Local intake of coded candidate records. All interpretation stays in VaccineCase."""
import csv
import io
import json
import math
import re
import tempfile
from collections import OrderedDict
from pathlib import Path

import studio_research as sr
import vaccine_case as vc

CaseError = vc.CaseError
NUMBERS = set(vc.TEMPLATE_SPECS["candidates"]["feature_columns"])
CALLS = {"rna": "gene_expressed", "display": "displayed", "tcell": "peptide_ifn_gamma"}
DETAILS = {"rna": set(), "display": {"hla_class", "assay"},
           "tcell": {"t_cell_source", "peptide_assay"}}
RECOGNITION = {"tumor_recognition", "tumor_recognition_source"}
COMMON = {"candidate_id", "candidate", "patient", "specimen"}
EXTRA = {"predicted_binding_predictor", "tumor_expression_units", "mutation_class"}
KINDS = {"candidates", "features", *CALLS}
CODE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,62}[A-Za-z0-9_-]|[A-Za-z0-9]")
UNSUPPORTED = ("Use coded candidate CSV or JSON only. Remove raw sequences, clinical "
               "data and post-vaccination outcomes before importing.")

# ---------------------------------------------------------------------------------------------------
# Where the records came from
# ---------------------------------------------------------------------------------------------------
# Three answers, and they are kept apart on purpose. RESEARCH is a researcher's own records. SYNTHETIC is
# an invented example that demonstrates the application. UNKNOWN is a case restored from a project saved
# before Helios recorded the answer: it is not research, because nobody ever said it was.
ORIGIN_RESEARCH, ORIGIN_SYNTHETIC, ORIGIN_UNKNOWN = "research", "synthetic", "unknown"
ORIGINS = (ORIGIN_RESEARCH, ORIGIN_SYNTHETIC, ORIGIN_UNKNOWN)
DECLARED_ORIGINS = (ORIGIN_RESEARCH, ORIGIN_SYNTHETIC)
# The marker the shipped examples carry on their case, specimen and target codes. Finding it NEVER makes a
# case synthetic: a researcher may use any codes they like, and an example may be renamed. It only decides
# whether an undeclared import is believable enough to open, so that an example is never opened by
# accident as somebody's research. Origin itself comes from what the researcher declared.
EXAMPLE_CODE = re.compile(r"(?i)synthetic(?:[-_].*)?")
EXAMPLE_REFUSAL = ("These files carry example codes ({codes}), so they look like one of the invented "
                   "examples rather than your own records. Say they are example data when you open "
                   "them, to keep them apart from your research, or correct the codes if these are "
                   "your own records.")
ORIGIN_BASIS = {
    ORIGIN_RESEARCH: "You opened these files as your own research records, and no example codes were "
                     "found in them.",
    ORIGIN_SYNTHETIC: "You opened these files as an example, and they carry the example codes {codes}.",
    ORIGIN_UNKNOWN: "Not recorded. This case was restored from a project saved before Helios recorded "
                    "where a case's records came from, so it is kept apart from both.",
}


def example_codes(values):
    """The (field, code) pairs among ``values`` that carry the example marker, in the order given."""
    out = []
    for field, code in values:
        if isinstance(code, str) and EXAMPLE_CODE.fullmatch(code.strip()):
            out.append((field, code.strip()))
    return out


def origin_basis(origin, marks=()):
    """How the origin of one case was established, in the words a researcher reads next to it."""
    if origin == ORIGIN_SYNTHETIC:
        codes = ", ".join(sorted({c for _, c in marks}))[:200]
        return (ORIGIN_BASIS[ORIGIN_SYNTHETIC].format(codes=codes) if codes else
                "You opened these files as an example. They carry no example codes of their own, so that "
                "declaration is the only record of where they came from.")
    return ORIGIN_BASIS.get(origin or ORIGIN_UNKNOWN, ORIGIN_BASIS[ORIGIN_UNKNOWN])


def declared_origin(payload):
    """The origin one import declares: the explicit mode, or the import form's older synthetic flag."""
    origin = payload.get("data_origin", payload.get("origin"))
    if origin is None:
        return ORIGIN_SYNTHETIC if payload.get("synthetic") is True else None
    if origin not in DECLARED_ORIGINS:
        raise CaseError("Say whether these are your own research records or one of the examples. Helios "
                        "records that origin with the case and does not accept any other answer.")
    return origin


def _text(value, field, limit=120):
    if value is None:
        return ""
    if type(value) not in (str, int) or len(str(value)) > limit or (value != "" and not str(value).isprintable()):
        raise CaseError(f"Enter a short, single-line value for {field}.")
    return str(value).strip()


def _code(value, field):
    code = _text(value, field)
    if not CODE.fullmatch(code) or re.fullmatch(r"(?i)(?:con|prn|aux|nul|com[0-9]|lpt[0-9])(?:\..*)?", code):
        raise CaseError(f"Use a coded {field} of 1–64 letters, digits, dots, dashes or underscores.")
    return code


def _unique(pairs):
    obj = {}
    for key, val in pairs:
        if key in obj:
            raise CaseError(f"Duplicate field {key}. Keep one column per field.")
        obj[key] = val
    return obj


def _read(file):
    if not isinstance(file, dict) or not isinstance(file.get("text"), str):
        raise CaseError("Each upload needs a filename and text content.")
    name = _text(file.get("name"), "filename", 200)
    if "/" in name or "\\" in name or not name.lower().endswith((".csv", ".json")):
        raise CaseError(UNSUPPORTED)
    raw = file["text"].lstrip("\ufeff")
    try:
        if name.lower().endswith(".json"):
            obj = json.loads(raw, object_pairs_hook=_unique)
            if isinstance(obj, list):
                obj = {"records": obj}
            if not isinstance(obj, dict) or ("records" in obj and "candidates" in obj):
                raise CaseError(f"{name} needs one records list.")
            rows = obj.pop("records", None) if "records" in obj else obj.pop("candidates", None)
            _allowed(obj, {"patient", "specimen", "source"}, name)
        else:
            reader = csv.reader(io.StringIO(raw, newline=""), strict=True)
            cols = [k.strip().lower() for k in next(reader, [])]
            if not cols or "" in cols or len(set(cols)) != len(cols):
                raise CaseError(f"{name} needs one header with unique, nonempty columns.")
            obj, rows = {}, []
            for line in reader:
                if not line:
                    continue
                if len(line) != len(cols):
                    raise CaseError(f"{name} row {reader.line_num} has the wrong number of columns.")
                rows.append(dict(zip(cols, (x.strip() for x in line))))
    except CaseError:
        raise
    except (csv.Error, ValueError, RecursionError) as exc:
        raise CaseError(f"Cannot read {name}. Check the file format.") from exc
    if not isinstance(rows, list) or not rows or not all(isinstance(r, dict) for r in rows):
        raise CaseError(f"{name} needs at least one candidate record.")
    kind = file.get("kind")
    if not kind:
        stem = Path(name).stem.lower()
        kind = stem if stem in KINDS else "candidates"
    if not isinstance(kind, str) or kind not in KINDS:
        raise CaseError(UNSUPPORTED)
    src = obj.get("source")
    if src is None:
        src = {}
    if not isinstance(src, dict):
        raise CaseError(f"{name} source must be an object with a citation.")
    _allowed(src, {"citation", "method", "doi", "location", "doi_url"}, name)
    source = {k: _text(v, k, 500) for k, v in src.items()}
    source["citation"] = source.get("citation") or name
    source["filename"] = name
    return kind, name, obj, rows, source


def _allowed(obj, allowed, label):
    unexpected = sorted(obj.keys() - allowed)
    if unexpected:
        raise CaseError(f"{label} has an unsupported field ({unexpected[0]}). {UNSUPPORTED}")


def _number(key, value, cid):
    try:
        number = float(value)
    except (ValueError, TypeError, OverflowError):
        number = math.nan
    if (isinstance(value, bool) or not math.isfinite(number) or number < 0
            or key == "predicted_binding_rank" and number > 100
            or key == "frac_hydrophobic" and number > 1
            or key == "number_predicting" and not number.is_integer()):
        raise CaseError(f"{cid} needs a valid {key} or a blank cell.")
    return number


def _call(value, key, cid):
    if value is None:
        return None
    word = str(value).lower().strip()
    if word in ("", "unknown", "not_tested", "not tested", "na", "n/a"):
        return None
    if word in ("yes", "true", "positive"):
        return True
    if word in ("no", "false", "negative", "tested_negative"):
        return False
    raise CaseError(f"{cid} has an invalid {key} call. Use yes, no or blank.")


def _recognition(row, cid):
    """Require a direct call with an assay reference. Never infer it from a peptide test."""
    call = _call(row.get("tumor_recognition"), "tumor_recognition", cid)
    ref = row.get("tumor_recognition_source")
    if ref is not None and not isinstance(ref, str):
        raise CaseError(f"{cid} needs a short coded assay reference in tumor_recognition_source.")
    basis = _text(ref, "tumor_recognition_source")
    if basis and (not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9 ._(),#:/+–-]*", basis)
                  or re.search(r"(?i)\b(?:dob|mrn|ssn|patient name|medical record|date of birth)\b", basis)):
        raise CaseError(f"{cid} needs a coded tumor_recognition_source without personal information.")
    if call is None:
        return None
    if (basis.lower() in {"", "unknown", "not_tested", "not tested", "na", "n/a", "none",
                         "null", "undocumented", "not reported", "yes", "no"}
            or not re.search("[A-Za-z]", basis)):
        raise CaseError(f"{cid} needs a documented assay reference in tumor_recognition_source "
                        "or a blank tumor_recognition cell.")
    return {"call": "positive" if call else "negative", "basis": basis}


def _prepare(payload):
    files = payload.get("files")
    if not isinstance(files, list) or not files or len(files) > len(KINDS):
        raise CaseError("Attach a candidates file and up to four supporting files.")
    tables = {}
    for file in files:
        kind, name, header, rows, source = _read(file)
        if any(previous[0] == name for previous in tables.values()):
            raise CaseError("Please give each file its own unique name.")
        if kind in tables:
            raise CaseError(f"Use only one {kind} file. Name separate tables features, rna, display or tcell.")
        tables[kind] = (name, header, rows, source)
    if "candidates" not in tables:
        raise CaseError("Attach a candidates.csv or candidates.json registry.")
    ids = {}
    for key in ("patient", "specimen"):
        values = [payload.get(key)]
        for _, header, rows, _ in tables.values():
            values.append(header.get(key))
            values.extend(r.get(key) for r in rows)
        codes = {_code(v, key) for v in values if v not in (None, "")}
        if len(codes) != 1:
            raise CaseError(f"Provide one coded {key}. All files and rows must agree on {key}.")
        ids[key] = codes.pop()
    blocks = {}
    registry = {}
    for kind in ["candidates"] + [k for k in tables if k != "candidates"]:
        name, _, rows, source = tables[kind]
        fields = set(COMMON)
        if kind in ("candidates", "features"):
            fields.update(NUMBERS | EXTRA | {"pretreatment"})
        if kind in ("candidates", "tcell"):
            fields.update(RECOGNITION)
        if kind == "candidates":
            fields.update({"mhc_allele", "peptide", *CALLS.values()})
            fields.update(*DETAILS.values())
        elif kind in CALLS:
            fields.update({CALLS[kind]} | DETAILS[kind])
        seen = set()
        for index, row in enumerate(rows, 1):
            _allowed(row, fields, name)
            if "candidate" in row and "candidate_id" in row:
                raise CaseError(f"{name} must use a single candidate_id field.")
            cid = _code(row.get("candidate_id", row.get("candidate")), f"candidate_id in {name} record {index}")
            if cid in seen:
                raise CaseError(f"Duplicate candidate {cid} in {name}.")
            seen.add(cid)
            base = {**ids, "candidate_id": cid}
            if kind == "candidates":
                # The legacy template allows coded peptide tags. Never import sequences.
                tag = _text(row.get("peptide"), "peptide")
                if tag and not re.fullmatch(r"(?i)(?:peptide|pep|tag|p)[_-]?[0-9]+", tag):
                    raise CaseError(UNSUPPORTED)
                registry[cid] = dict(base)
                if row.get("mhc_allele"):
                    registry[cid]["mhc_allele"] = _text(row["mhc_allele"], "mhc_allele", 48)
            elif cid not in registry:
                raise CaseError(f"{cid} in {name} is missing from the candidate registry.")
            if kind in ("features", "candidates"):
                nested = row.get("pretreatment", {})
                if not isinstance(nested, dict):
                    raise CaseError(f"{cid} needs a pretreatment object.")
                _allowed(nested, NUMBERS | EXTRA, name)
                feat = {}
                for src in [row, nested]:
                    for key in sorted((NUMBERS | EXTRA).intersection(src)):
                        if src[key] in ("", None):
                            continue
                        value = _number(key, src[key], cid) if key in NUMBERS else _text(src[key], key)
                        if key in feat and value != feat[key]:
                            raise CaseError(f"Conflicting {key} for {cid}.")
                        feat[key] = value
                if feat and kind == "candidates":
                    registry[cid]["pretreatment"] = feat
                if kind == "features":
                    if "pretreatment" in registry[cid] and feat:
                        raise CaseError(f"Provide {cid} measurements in just one file to avoid an ambiguous join.")
                    if feat:
                        blocks.setdefault(kind, {"source": source, "records": []})["records"].append({**base, **feat})
            for assay, key in CALLS.items():
                call = _call(row.get(key), key, cid)
                direct = _recognition(row, cid) if assay == "tcell" else None
                if call is None and direct is None:
                    continue
                if kind == "candidates" and assay in tables:
                    label = "T-cell" if assay == "tcell" else key
                    raise CaseError(f"Provide {label} calls in just one file.")
                rec = dict(base)
                if call is not None:
                    rec[key] = ("positive" if call else "tested_negative") if assay == "tcell" else call
                if direct is not None:
                    rec["autologous_recognition"] = direct
                for k in DETAILS[assay]:
                    if row.get(k):
                        rec[k] = _text(row[k], k)
                blocks.setdefault(assay, {"source": source, "records": []})["records"].append(rec)
        if kind != "candidates" and kind not in blocks:
            label = "peptide_ifn_gamma or tumor_recognition" if kind == "tcell" else CALLS.get(kind, "feature")
            raise CaseError(f"{name} has no reported {label} values. Omit empty tables.")
    blocks["candidates"] = {"source": tables["candidates"][3], "records": list(registry.values())}
    return ids, blocks, [x[0] for x in tables.values()]


def ingest(store, payload):
    """Stage a complete intake outside the store index and publish only after validation."""
    if not isinstance(payload, dict):
        raise CaseError("Attach a coded candidate table.")
    ids, blocks, names = _prepare(payload)
    mode = payload.get("study_mode", "blinded")
    if mode not in vc.STUDY_MODES:
        raise CaseError("Choose blinded or retrospective study mode.")
    if not isinstance(payload.get("synthetic", False), bool):
        raise CaseError("The synthetic flag must be true or false.")
    # Where these records came from. A caller that says nothing leaves it unrecorded rather than
    # research: the desktop product has always had callers that never declared it, and claiming
    # research on their behalf is the mistake this field exists to prevent.
    origin = payload.get("_origin") if payload.get("_origin") in ORIGINS else declared_origin(payload)
    marks = example_codes([("patient", ids["patient"]), ("specimen", ids["specimen"])] +
                          [("candidate_id", r["candidate_id"]) for r in blocks["candidates"]["records"]])
    if marks and origin in (None, ORIGIN_RESEARCH):
        # Before this check the prefix silently marked the case synthetic, which let an example be
        # opened as research and recorded as neither.
        raise CaseError(EXAMPLE_REFUSAL.format(codes=", ".join(sorted({c for _, c in marks}))[:200]))
    synthetic = origin == ORIGIN_SYNTHETIC
    with tempfile.TemporaryDirectory(dir=store.root) as tmp:
        staged = vc.VaccineCaseStore(tmp)
        case = staged.create(title=_text(payload.get("title"), "title") or ids["patient"],
                             tumour_type=_text(payload.get("tumour_type"), "tumour_type"),
                             study_mode=mode, synthetic=synthetic, data_origin=origin,
                             origin_basis=origin_basis(origin, marks),
                             source={"citation": ", ".join(names), "studio_files": names}, **ids)
        dest = store._case_dir(case.case_id)
        if dest.exists():
            raise CaseError("A case with this code already exists. Reopen it from your case list.")
        for kind, block in blocks.items():
            case.import_json(kind, {**ids, **block})
        # The caller passes the mutation each candidate row belongs to when it knows it, so the draft
        # this reading starts with is the one a later reading of the same revision starts with.
        given = payload.get("_targets")
        result = describe(case, targets=given if isinstance(given, dict) else None)
        if result["view"]["matrix"]["rejected_records"]:
            raise CaseError("Some assay rows could not be verified. Check the coded source data.")
        try:
            case.dir.rename(dest)
        except OSError as exc:
            raise CaseError("Could not save the new case. Check for duplicate codes and available disk space.") from exc
        return result


ORDER_LABELS = {
    "binding_nm": "Predicted binding affinity, strongest first (nM)",
    "binding_rank": "Predicted binding percentile, strongest first (%Rank)",
    "case_order": "Order of the uploaded file",
}
SCALE_FOR_METHOD = {"binding_nm": vc.BINDING_SCALE_NM, "binding_rank": vc.BINDING_SCALE_RANK}
NO_ORDER = ("No binding values were supplied, so Helios lists the targets in the order of the uploaded "
            "file and starts an empty draft.")


def _model_comparison(case, synthetic, result=None):
    """Summarize the engine's own learned-model-versus-binding comparison for this case, including the
    reason it is unavailable. The comparison never reorders the table; it is reported separately so a
    researcher can see whether a model was involved at all.

    `result` is the comparison the case has already produced for this same revision, if the caller holds
    one. The page payload carries it, and computing it twice for one screen costs a case of a thousand
    targets about half a second for an identical answer.
    """
    try:
        result = case.shortlist() if result is None else result
    except Exception as exc:  # pragma: no cover - the engine degrades rather than breaking the page
        return {"available": False, "reason": f"The ranking engine is unavailable on this computer ({exc}).",
                "model_status": None}
    if result.get("supported"):
        return {"available": True, "reason": None,
                "model_status": "synthetic demonstration model" if synthetic else "verified",
                "model_version": result.get("model_version"),
                "training_cohort": result.get("training_cohort"),
                "model_is_synthetic": bool(result.get("model_is_synthetic")),
                "endpoint": result.get("endpoint_predicted"),
                "binding_top3": result.get("binding_baseline_top3", []),
                "model_top3": result.get("qhl_top3", []),
                "moved_in": result.get("moved_into_top3_under_qhl", []),
                "moved_out": result.get("moved_out_of_top3_under_qhl", []),
                "calibration_note": result.get("calibration_note")}
    out = {"available": False, "reason": result.get("reason"),
           "model_status": result.get("real_model_status"),
           "model_is_synthetic": False}
    if result.get("missing_binding_for"):
        out["missing_binding_for"] = result["missing_binding_for"]
    if result.get("mixed_binding_scales"):
        out["mixed_binding_scales"] = True
    return out


def _distinct_targets(ranked, targets, budget):
    """The first `budget` rows of distinct targets, and the rows folded out behind them.

    A mutation can be predicted on more than one transcript or HLA, and every one of those rows is a
    separate candidate row with its own binding value. They are not separate targets: the tumour
    measurements behind them are one set of measurements of one variant. A draft that spent two of its
    three slots on two rows of one mutation would compare two targets while claiming three, so the
    starting set takes the strongest row of each target and says which rows it folded in behind it.

    `ranked` is the engine's own ranking of the eligible rows, strongest first; nothing here reorders it.
    Rows with no known target are each their own target, which is what the simple CSV path reports.
    """
    picked, seen = [], {}
    for cid in ranked:
        if len(picked) >= budget:
            break
        key = targets.get(cid)
        if key is not None and key in seen:
            continue
        if key is not None:
            seen[key] = cid
        picked.append(cid)
    # Exactly the rows a budget of three rows would have seeded and a budget of three targets does not,
    # each naming the row that holds that target's slot. Nothing else is reported as folded: a row
    # further down the order was never going to start the draft.
    folded = [OrderedDict([("candidate_id", cid), ("target_id", targets.get(cid)),
                           ("with", seen.get(targets.get(cid)))])
              for cid in ranked[:budget] if cid not in picked]
    return picked, folded


def ordering(case, rows, candidates, targets=None, shortlist=None):
    """Order the candidate table with the engine's own binding rules and say so in plain words.

    The order, the confident-binder threshold and the starting set all come from vaccine_benchmark
    (binding_scores, _is_binder, ranked_pick), so the table a researcher reads cannot drift away from the
    ranking the scientific engine would produce. No learned model takes part: that comparison is reported
    separately under model_comparison.

    `targets` maps a candidate id to the mutation it belongs to, when the case records one. Every row
    stays in `order`; the mapping only stops one mutation from filling more than one draft slot.

    `shortlist` is the model-versus-binding comparison the caller has already computed for this same
    revision, passed through so that one screen does not compute it twice.
    """
    targets = targets or {}
    meta = case.meta
    synthetic = bool(meta.get("synthetic"))
    patient = meta.get("patient") or meta.get("case_id")
    limits = []
    out = {"method": "case_order", "method_label": ORDER_LABELS["case_order"], "scale": None,
           "binder_threshold": None, "order": [r["id"] for r in rows], "starting_set": [],
           "folded_into_starting_set": [],
           "eligible": {r["id"]: False for r in rows}, "abstained": True, "abstain_reason": NO_ORDER,
           "model_used": False, "limitations": limits, "budget": vc.BUDGET}
    units = {r["expression_units"] for r in rows if r.get("expression") is not None and r["expression_units"]}
    if len(units) > 1:
        limits.append("Reported expression uses more than one unit (" + ", ".join(sorted(units)) +
                      "), so those values are not comparable with each other.")
    try:
        vb = vc._vb()
        feature_rows, _ = vc.candidate_feature_rows(candidates, patient)
    except Exception as exc:  # pragma: no cover - NumPy ships with the installer
        limits.append(f"The ranking engine is unavailable on this computer ({exc}).")
        out["model_comparison"] = {"available": False, "reason": str(exc), "model_status": None}
        return out
    scale, mixed = vc.binding_scale_report(feature_rows)
    out["model_comparison"] = _model_comparison(case, synthetic, shortlist)
    if mixed:
        out["abstain_reason"] = vc.MIXED_SCALE_REASON
        limits.append("Binding is given in nM for some targets and as a percentile (%Rank) for others. "
                      "The two scales are never compared, so no binding order is shown.")
        return out
    if scale is None:
        limits.append("No target carries a predicted binding value, so there is no binding order to show.")
        return out
    method = "binding_nm" if scale == vc.BINDING_SCALE_NM else "binding_rank"
    floor = vc.binder_floor(scale)
    scores = vb.binding_scores(feature_rows)
    by_id = {r["candidate"]: r for r in feature_rows}
    index = {r["candidate"]: i for i, r in enumerate(feature_rows)}
    score = {cid: scores[(str(patient), cid)] for cid in by_id}
    eligible = {cid: bool(vb._is_binder(by_id[cid])) for cid in by_id}
    order = sorted((r["id"] for r in rows), key=lambda cid: (-score.get(cid, -1e18), index.get(cid, 0)))
    # The engine ranks every eligible row; the draft then takes the strongest row of each distinct
    # mutation, so three slots are three targets. Asking for the whole eligible list rather than three
    # rows changes no ordering: ranked_pick sorts and then slices.
    ranked, abstained = vb.ranked_pick(feature_rows, score, budget=len(feature_rows))
    picks, folded = _distinct_targets([c["candidate"] for c in ranked], targets, vc.BUDGET)
    unknown = [cid for cid in by_id if vc.candidate_binding_scale(by_id[cid]) is None]
    above = [cid for cid in by_id if not eligible[cid] and cid not in unknown]
    out.update({"method": method, "method_label": ORDER_LABELS[method], "scale": scale,
                "binder_threshold": floor, "order": order, "eligible": eligible,
                "starting_set": picks, "folded_into_starting_set": folded,
                "abstained": bool(abstained), "abstain_reason": None})
    if abstained:
        comparison = "at or below" if scale == vc.BINDING_SCALE_NM else "at or below"
        out["abstain_reason"] = (f"No target binds {comparison} {floor:g} {scale}, the threshold the engine "
                                 "treats as a confident binder, so Helios starts an empty draft.")
    if folded:
        held = sorted({m["target_id"] for m in folded})
        limits.append(f"{len(folded)} stronger-binding row{'s' if len(folded) != 1 else ''} "
                      f"{'are' if len(folded) != 1 else 'is'} another transcript or HLA of "
                      f"{', '.join(held)}, already in the starting set, so "
                      f"{'they do' if len(folded) != 1 else 'it does'} not take a second slot. "
                      "Every row stays in the table.")
    limits.append("Binding values are supplied predictions from your file, not laboratory measurements.")
    limits.append("The order uses binding alone. Reported assays and published literature do not change it, "
                  "and no response probability is calculated.")
    if above:
        limits.append(f"{len(above)} target{'s' if len(above) != 1 else ''} above the {floor:g} {scale} "
                      "binder threshold can be reviewed but do not start a draft.")
    if unknown:
        limits.append(f"{len(unknown)} target{'s' if len(unknown) != 1 else ''} without a binding value "
                      f"{'are' if len(unknown) != 1 else 'is'} listed last and cannot be ordered.")
    return out


def describe(case, targets=None):
    """Project only accepted pretreatment features alongside the engine's blinded view.

    `targets` maps a candidate id to the mutation it belongs to. A processed-results import knows that
    mapping from its reconciliation record; the simple CSV path carries no variant coordinates, so it
    passes none and every row is its own target.
    """
    view = case.view()
    labels = sr.question_labels(view["matrix"])
    candidates = {c["candidate_id"]: c for c in case.candidates_with_pretreatment()}
    rows, ordered_candidates = [], []
    for record in view["matrix"]["candidates"]:
        cid = record["candidate_id"]
        row = candidates.get(cid, {})
        feat = row.get("pretreatment") or {}
        ordered_candidates.append({**row, "candidate_id": cid})
        rows.append({"id": cid, "binding_nm": vc._num_or_none(feat.get("predicted_binding_nm")),
                     "binding_rank": vc._num_or_none(feat.get("predicted_binding_rank")),
                     "expression": vc._num_or_none(feat.get("tumor_expression")),
                     "expression_units": feat.get("tumor_expression_units") or None,
                     "allele": row.get("mhc_allele") or None,
                     "evidence": sr.candidate_evidence(record, labels)})
    # The evidence matrix lists targets that carry an assay result before those that carry none. That is a
    # listing order, not a ranking input: put the rows back in the order of the candidate table before the
    # engine orders them, so "ties keep the order of the uploaded file" and "listed in the order of the
    # uploaded file" are true whatever evidence a row happens to carry.
    table_place = {cid: i for i, cid in enumerate(candidates)}
    in_table_order = sorted(range(len(rows)), key=lambda i: table_place.get(rows[i]["id"], len(table_place)))
    rows = [rows[i] for i in in_table_order]
    ordered_candidates = [ordered_candidates[i] for i in in_table_order]
    order = ordering(case, rows, ordered_candidates, targets=targets, shortlist=view.get("shortlist"))
    place ={cid: i for i, cid in enumerate(order["order"])}
    rows.sort(key=lambda r: place.get(r["id"], 0))
    for row in rows:
        row["eligible"] = bool(order["eligible"].get(row["id"], False))
    order.pop("eligible")
    source = case.meta.get("source")
    names = source.get("studio_files") if isinstance(source, dict) else None
    if not names:
        names = [f"{kind}.json" for kind in sorted(KINDS) if case._input_path(f"{kind}.json").is_file()]
    return {"view": view, "rows": rows, "files": names, "ordering": order}
