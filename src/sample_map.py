"""Sample Map: which sampled specimens hold a positive record for the targets in a draft.

A comparison across specimens is its own object. It references the records it was made from and their
revisions, keeps a frozen copy of the calls it read, and stores drafts beside that copy. It never writes
to a Studio case, never loosens the one-specimen Studio importer, and never overwrites anything: every
import or link makes a new object.

Nothing here predicts, scores, imputes or ranks. A cell is a reported call for one target in one specimen
for one kind of measurement. The counting rule is RULE_TEXT, applied identically by the page and by the
exports. Synthetic records only.
"""
import csv
import hashlib
import html
import io
import json
import re
import secrets
import threading
from collections import OrderedDict
from datetime import date, datetime, timezone
from pathlib import Path

FORMAT = "helios-sample-map/1"
CROSSWALK_FORMAT = "helios-sample-map-crosswalk/2"
RULE_ID = "helios-sample-map-rule/1"
RULE_TEXT = ("A specimen is Positive when at least one selected target has an admissible positive record "
             "for the chosen measurement, Negative only when every selected target has an explicit negative "
             "record, Unresolved otherwise, and Empty when no target is selected. A record is admissible "
             "only when it was reported for that specimen itself as yes or no. Pooled or patient-level "
             "records, records whose specimen source is not stated, and conflicting, withheld, not tested, "
             "failed quality control, unreported and missing records never count as positive or negative.")

FIELDS = ("gene_expressed", "displayed", "peptide_ifn_gamma")
TITLES = ("Tumor RNA", "Surface display", "T-cell recognition")
# How each kind of measurement is named in a Studio case record.
CASE_KEYS = ("expressed", "displayed", "recognized_before")
HEADER = ("candidate_id", "patient", "specimen") + FIELDS
IGNORED_COLUMNS = ("mhc_allele", "predicted_binding_nm", "predicted_binding_rank", "tumor_expression",
                   "tumor_expression_units", "measured_affinity", "binding_stability", "frac_hydrophobic",
                   "agretopicity", "foreignness", "number_predicting")

# Every state a record can be in. Only the first two are admissible.
STATES = OrderedDict([
    ("yes", "Positive"), ("no", "Negative"), ("conflict", "Conflicting"),
    ("pooled", "Pooled or patient-level"), ("unsourced", "Source not stated"), ("withheld", "Withheld"),
    ("not_tested", "Not tested"), ("failed_qc", "Failed quality control"), ("blank", "Unreported"),
    ("absent", "No row"),
])
CSV_VALUES = {"yes": "yes", "no": "no", "": "blank", "conflict": "conflict", "pooled": "pooled",
              "withheld": "withheld", "not_tested": "not_tested", "failed_qc": "failed_qc"}
STATUS = OrderedDict([("yes", "Positive"), ("no", "Negative"), ("open", "Unresolved"), ("empty", "Empty")])
WHY = {
    "yes": "A positive observation was supplied for this specimen.",
    "no": "A negative observation was supplied for this specimen.",
    "conflict": "The source reports a disagreement. The comparison leaves it unresolved.",
    "pooled": "The result was not obtained from this specimen alone: it was reported for a pool, for the "
              "patient, or with T cells taken from elsewhere. It is not copied onto specimens and counts "
              "for none of them.",
    "unsourced": "A result exists, but its record does not say that the T cells came from this specimen. "
                 "Without that it cannot be told apart from a patient-level result, so it counts for no "
                 "specimen.",
    "withheld": "The result is withheld. Its value is not available to this view.",
    "not_tested": "The source says this was not tested. That is not a negative result.",
    "failed_qc": "The measurement failed quality control. It counts as neither positive nor negative.",
    "blank": "The source does not report a result.",
    "absent": "This target has no record for this specimen. Its status cannot be inferred.",
}

MAX_SPECIMENS = 8
MAX_TARGETS = 1000
MAX_FILES = 8
MAX_BYTES = 5_000_000
MAX_DRAFT = 3
EXAMPLE_ID = "SM-EXAMPLE"

OK_TARGET = re.compile(r"SYNTHETIC-[A-Za-z0-9][A-Za-z0-9._-]{0,23}")
OK_LABEL = re.compile(r"SYNTH-[A-Za-z0-9][A-Za-z0-9._-]{0,19}")
OK_CODE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}")
OK_MAP_ID = re.compile(r"SM-[A-Z0-9]{6,12}")
OK_TEXT = re.compile(r"[A-Za-z0-9][A-Za-z0-9 ._,:;()*/+#-]{0,119}")
# A T-cell result belongs to a specimen only when the T cells were taken from that specimen. Blood,
# lymph-node, engineered or donor T cells describe the patient or something else, never one tumor specimen.
SPECIMEN_T_CELL_SOURCES = ("tumor_infiltrating",)
UNSTATED_T_CELL_SOURCES = (None, "", "not_stated")

_lock = threading.Lock()


class MapError(ValueError):
    """A refusal the researcher can act on. Never carries a reported value."""


# ---------------------------------------------------------------------------------------------------
# The built-in example: eight fictional targets in four fictional specimens. One character per specimen.
# ---------------------------------------------------------------------------------------------------
_EXAMPLE = (
    ("C06", "++-+", "+---", "-?--"), ("C02", "++++", "++?-", "++?-"), ("C19", "-++-", "-++-", "--+-"),
    ("C08", "++-+", "++-+", "-?-+"), ("C13", "-?++", "-?-+", "--??"), ("C10", "+++-", "-+!-", "?+?-"),
    ("C21", "+--?", "+-??", "?--?"), ("C05", "?++x", "-+?x", "???x"),
)
EXAMPLE_BASELINE = ("SYNTHETIC-C06", "SYNTHETIC-C02", "SYNTHETIC-C19")
EXAMPLE_SWAP = ("SYNTHETIC-C06", "SYNTHETIC-C02", "SYNTHETIC-C08")


def example_csv():
    word = {"+": "yes", "-": "no", "?": "", "!": "conflict"}
    lines = [",".join(HEADER)]
    for place, name in enumerate(("Core", "Margin", "Node", "Liver")):
        for target, *calls in _EXAMPLE:
            if calls[0][place] == "x":
                continue
            lines.append(",".join(["SYNTHETIC-" + target, "SYNTH-101", "SYNTH-" + name]
                                  + [word[line[place]] for line in calls]))
    return "\r\n".join(lines) + "\r\n"


# ---------------------------------------------------------------------------------------------------
# Reading synthetic CSV files
# ---------------------------------------------------------------------------------------------------
def _csv_line(line, row):
    """One record per line, quoted fields allowed. Row numbers stay the line numbers of the file."""
    values, value, quoted, closed, i = [], "", False, False, 0
    while i < len(line):
        ch = line[i]
        if quoted:
            if ch != '"':
                value += ch
            elif line[i + 1:i + 2] == '"':
                value += '"'
                i += 1
            else:
                closed, quoted = True, False
        elif ch == ",":
            values.append(value.strip())
            value, closed = "", False
        elif ch == '"' and value == "" and not closed:
            quoted = True
        elif ch == '"' or closed:
            raise MapError(f"Row {row} has invalid quoting.")
        else:
            value += ch
        i += 1
    if quoted:
        raise MapError(f"Row {row} has an unclosed quote.")
    values.append(value.strip())
    return values


def _file_name(value, index):
    name = value if isinstance(value, str) else ""
    name = name.replace("\\", "/").rsplit("/", 1)[-1].strip()
    if not name or len(name) > 120 or not name.isprintable() or not name.lower().endswith(".csv"):
        return f"file-{index}.csv"
    return name


def parse_files(files):
    """Validate a whole batch or refuse it. Returns the pieces of a map; stores nothing."""
    if not isinstance(files, list) or not files:
        raise MapError("Choose at least one CSV.")
    if len(files) > MAX_FILES:
        raise MapError("Use up to eight CSVs totaling at most 5 MB.")
    texts = []
    for item in files:
        if not isinstance(item, dict) or not isinstance(item.get("text"), str):
            raise MapError("Each file needs a name and text content.")
        texts.append(item["text"])
    if sum(len(t.encode("utf-8")) for t in texts) > MAX_BYTES:
        raise MapError("Use up to eight CSVs totaling at most 5 MB.")
    allowed = set(HEADER) | set(IGNORED_COLUMNS)
    targets, samples, cells, alleles, sources, digests, files_of = [], [], {}, {}, [], {}, {}
    patient = None
    for index, (item, text) in enumerate(zip(files, texts), 1):
        label = f"File {index}"
        lines = text.lstrip("\ufeff").replace("\r\n", "\n").replace("\r", "\n").split("\n")
        cols = _csv_line(lines[0], 1)
        if len(set(cols)) != len(cols):
            raise MapError(f"{label} has duplicate headers.")
        if any(c not in allowed for c in cols):
            raise MapError(f"{label} contains an unsupported column. Use the six-column example.")
        for col in HEADER:
            if col not in cols:
                raise MapError(f"{label} is missing {col}.")
        count = 0
        for number, line in enumerate(lines[1:], 2):
            if not line.strip():
                continue
            place = f"{label}, row {number}"
            values = _csv_line(line, number)
            if len(values) != len(cols):
                raise MapError(f"{place} has a different column count from its header.")
            row = dict(zip(cols, values))
            target, specimen = row["candidate_id"], row["specimen"]
            if (not OK_LABEL.fullmatch(row["patient"]) or not OK_TARGET.fullmatch(target)
                    or not OK_LABEL.fullmatch(specimen)):
                raise MapError(f"{place} needs synthetic IDs. See the example for the required prefixes.")
            if patient is not None and row["patient"] != patient:
                raise MapError(f"{place} belongs to a different case.")
            patient = row["patient"]
            if (target, specimen) in cells:
                raise MapError(f"{place} repeats a target and specimen pair. Resolve duplicates before "
                               "comparing.")
            allele = row.get("mhc_allele") or ""
            if target in alleles and alleles[target] != allele:
                raise MapError(f"{place} has inconsistent or missing HLA labels for a shared target ID.")
            if allele and not OK_TEXT.fullmatch(allele):
                raise MapError(f"{place} needs a short coded HLA label.")
            calls = []
            for field in FIELDS:
                state = CSV_VALUES.get(row[field].lower())
                if state is None:
                    # The value itself is never echoed: a refusal must not disclose a reported result.
                    raise MapError(f"{place} needs yes, no, conflict, pooled, withheld, not_tested, "
                                   f"failed_qc or blank for {field}.")
                calls.append(state)
            if target not in alleles:
                targets.append(target)
            alleles[target] = allele
            if specimen not in files_of:
                samples.append(specimen)
                files_of[specimen] = []
            if index not in files_of[specimen]:
                files_of[specimen].append(index)
            if len(targets) > MAX_TARGETS or len(samples) > MAX_SPECIMENS:
                raise MapError("This view accepts up to 1,000 unique targets and 8 specimens.")
            cells[(target, specimen)] = {"c": calls, "f": index, "r": number}
            count += 1
        if not count:
            raise MapError(f"{label} has no data rows.")
        digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
        sources.append(OrderedDict([("index", index), ("label", label), ("kind", "synthetic_csv"),
                                    ("name", _file_name(item.get("name"), index)), ("sha256", digest),
                                    ("rows", count)]))
        digests[index] = digest
    records = []
    for specimen in samples:
        # One record per specimen. A specimen split over several files cites every one of them.
        used = files_of[specimen]
        revision = (digests[used[0]] if len(used) == 1 else
                    hashlib.sha256("".join(digests[i] for i in used).encode("utf-8")).hexdigest())
        records.append(OrderedDict([
            ("record_id", "F" + "+".join(str(i) for i in used) + ":" + specimen), ("kind", "synthetic_csv"),
            ("specimen", specimen), ("patient", patient), ("revision", revision),
            ("time_point", "declared the same for every specimen"), ("stale", False)]))
    return {
        "case": OrderedDict([("label", patient), ("patients", [patient])]),
        "samples": samples,
        "targets": [OrderedDict([("id", t), ("identity", "declared by the importer: the shared ID"),
                                 ("presentation", alleles[t])]) for t in targets],
        "cells": cells, "sources": sources, "records": records,
    }


# ---------------------------------------------------------------------------------------------------
# Linking existing synthetic Studio cases through a reviewed crosswalk
# ---------------------------------------------------------------------------------------------------
def _only(obj, allowed, where):
    if not isinstance(obj, dict):
        raise MapError(f"The crosswalk needs an object for {where}.")
    extra = sorted(set(obj) - set(allowed))
    if extra:
        raise MapError(f"The crosswalk has an unsupported field in {where} ({extra[0]}).")
    return obj


def _coded(value, where, pattern=OK_CODE):
    if not isinstance(value, str) or not pattern.fullmatch(value):
        raise MapError(f"The crosswalk needs a short coded value for {where}.")
    return value


def _case_state(cell, specimen, modality):
    """Translate one cell of a Studio case's own view. Reads the state and the call, nothing else."""
    if not isinstance(cell, dict):
        return "blank"
    state = cell.get("state")
    if state == "withheld":
        return "withheld"
    if state == "conflicting":
        return "conflict"
    if state == "group":
        return "pooled"
    if state != "measured":
        return "blank"  # not measured, or a prediction: neither is a reported observation
    if cell.get("specimen") != specimen:
        return "pooled"  # no provenance tying the result to this specimen
    if modality == 2:
        source = cell.get("t_cell_source")
        if source in UNSTATED_T_CELL_SOURCES:
            return "unsourced"
        if source not in SPECIMEN_T_CELL_SOURCES:
            return "pooled"
    return {"positive": "yes", "negative": "no"}.get(cell.get("call"), "blank")


def read_case(case):
    """The read-only projection of one Studio case that a map may use. Goes through the case's own view,
    which already withholds what a blinded case must not show."""
    import studio_drafts  # local import: Studio's own description of a case and its revision
    data = studio_drafts.load(case)
    meta, matrix = data["view"]["meta"], data["view"]["matrix"]
    by_id = {r["id"]: r for r in data["rows"]}
    specimen = meta.get("specimen") or ""
    candidates = OrderedDict()
    for record in matrix["candidates"]:
        cid = record["candidate_id"]
        row = by_id.get(cid, {})
        candidates[cid] = {
            "states": [_case_state(record.get(key), specimen, m) for m, key in enumerate(CASE_KEYS)],
            "assays": [str((record.get(key) or {}).get("assay") or "") for key in CASE_KEYS],
            "allele": row.get("allele") or "",
            "units": row.get("expression_units") or "",
        }
    return {"case_id": meta["case_id"], "patient": meta.get("patient") or "", "specimen": specimen,
            "synthetic": bool(meta.get("synthetic")), "time_point": meta.get("collection_time") or "",
            "revision": data["basis"], "candidates": candidates}


def eligible_cases(case_store):
    """Synthetic Studio cases that could be linked. Identity only; no results."""
    out = []
    for meta in case_store.list():
        if meta.get("synthetic"):
            out.append(OrderedDict([("case_id", meta["case_id"]), ("patient", meta.get("patient")),
                                    ("title", meta.get("title"))]))
    return out


def crosswalk_template(case_store, case_ids=None):
    """A crosswalk to be completed and signed by a reviewer. Unusable as it is: the identity of every
    target and the review are left empty on purpose, because matching ID strings prove nothing."""
    records, by_target = [], OrderedDict()
    for meta in eligible_cases(case_store):
        if case_ids and meta["case_id"] not in case_ids:
            continue
        info = read_case(case_store.open(meta["case_id"]))
        records.append(OrderedDict([("case_id", info["case_id"]), ("patient", info["patient"]),
                                    ("specimen", info["specimen"]), ("time_point", info["time_point"]),
                                    ("revision", info["revision"])]))
        for cid, cand in info["candidates"].items():
            entry = by_target.setdefault(cid, OrderedDict([("target", cid), ("identity", ""),
                                                           ("presentation", cand["allele"]),
                                                           ("members", OrderedDict())]))
            entry["members"][info["case_id"]] = cid
    return OrderedDict([
        ("format", CROSSWALK_FORMAT), ("synthetic", True),
        ("case", OrderedDict([("label", ""), ("same_case_reviewed", False)])),
        ("records", records), ("targets", list(by_target.values())),
        ("review", OrderedDict([("reviewer", ""), ("reviewed_on", ""),
                                ("confirms_identity_time_point_and_assays", False)])),
        ("how_to_complete", "Give the case a label. For every target, write its molecular identity and the "
                            "HLA it is presented on, and keep only the members that are that same target. "
                            "Give every record the same time point. Then a second person signs the review. "
                            "Keep each revision unchanged. If a case changes, download and review a fresh "
                            "template. Rows were pre-grouped by ID text only, which is not evidence of identity."),
    ])


def link_cases(case_store, crosswalk):
    """Build the pieces of a map from existing synthetic Studio cases. Refuses anything ambiguous."""
    cw = _only(crosswalk, ("format", "synthetic", "case", "records", "targets", "review", "how_to_complete"),
               "the crosswalk")
    if cw.get("format") != CROSSWALK_FORMAT:
        raise MapError(f"The crosswalk format must be {CROSSWALK_FORMAT}. Download a new template "
                       "and review the current cases before linking.")
    if cw.get("synthetic") is not True:
        raise MapError("This view accepts synthetic records only. The crosswalk must say synthetic: true.")
    review = _only(cw.get("review"), ("reviewer", "reviewed_on", "confirms_identity_time_point_and_assays"),
                   "review")
    if review.get("confirms_identity_time_point_and_assays") is not True:
        raise MapError("A reviewed crosswalk is required. A reviewer has to confirm case identity, target "
                       "identity, time point and assays before records are linked.")
    reviewer = _coded(review.get("reviewer"), "review.reviewer")
    try:
        reviewed_on = date.fromisoformat(str(review.get("reviewed_on")))
    except ValueError:
        raise MapError("The crosswalk needs review.reviewed_on as a date (YYYY-MM-DD).") from None
    if reviewed_on > datetime.now(timezone.utc).date():
        raise MapError("The crosswalk review date is in the future.")
    case = _only(cw.get("case"), ("label", "same_case_reviewed"), "case")
    label = _coded(case.get("label"), "case.label")

    listed = cw.get("records")
    if not isinstance(listed, list) or not listed:
        raise MapError("The crosswalk needs at least one record.")
    if len(listed) > MAX_SPECIMENS:
        raise MapError("This view accepts up to 1,000 unique targets and 8 specimens.")
    infos = OrderedDict()
    for place, entry in enumerate(listed, 1):
        _only(entry, ("case_id", "patient", "specimen", "time_point", "revision"), f"record {place}")
        case_id = _coded(entry.get("case_id"), f"record {place} case_id")
        if case_id in infos:
            raise MapError(f"Record {place} lists a case twice. One specimen is one record.")
        try:
            info = read_case(case_store.open(case_id))
        except MapError:
            raise
        except Exception:
            raise MapError(f"Record {place} does not name a case in this workspace.") from None
        if not info["synthetic"]:
            raise MapError(f"Record {place} is not a synthetic case. This view accepts synthetic records only.")
        if entry.get("patient") != info["patient"] or entry.get("specimen") != info["specimen"]:
            raise MapError(f"Record {place} does not match its case: the patient and specimen codes in the "
                           "crosswalk have to be the ones stored in the case.")
        # Use the very same visible snapshot for review and for the resulting cells. Never
        # fingerprint raw files here, since that could reveal a change to a withheld outcome.
        if entry.get("revision") != info["revision"]:
            raise MapError(f"Record {place} ({case_id}) needs the current case revision. Download a "
                           "new template and review the current cases before linking.")
        declared = entry.get("time_point") or ""
        if declared and (not isinstance(declared, str) or not OK_TEXT.fullmatch(declared)):
            raise MapError(f"Record {place} needs a short time point.")
        if info["time_point"] and declared and info["time_point"] != declared:
            raise MapError(f"Record {place} has a time point that differs from the one stored in its case.")
        info["time_point"] = info["time_point"] or declared
        if not info["time_point"]:
            raise MapError(f"Record {place} has no time point. Records can only be compared at the same "
                           "time point, so each one needs it stated.")
        infos[case_id] = info
    ordered = list(infos.values())
    if len({i["specimen"] for i in ordered}) != len(ordered):
        raise MapError("Two records carry the same specimen code. A specimen can appear once.")
    if len({i["patient"] for i in ordered}) > 1 and case.get("same_case_reviewed") is not True:
        raise MapError("The records carry different patient codes. They can be joined only when the "
                       "crosswalk states that a reviewer confirmed they are the same case.")
    if len({i["time_point"] for i in ordered}) > 1:
        raise MapError("The records are from different time points and cannot be compared in one map.")

    listed = cw.get("targets")
    if not isinstance(listed, list) or not listed:
        raise MapError("The crosswalk needs at least one target.")
    if len(listed) > MAX_TARGETS:
        raise MapError("This view accepts up to 1,000 unique targets and 8 specimens.")
    targets, used, identities, cells = [], set(), set(), {}
    for place, entry in enumerate(listed, 1):
        where = f"target {place}"
        _only(entry, ("target", "identity", "presentation", "members"), where)
        target = _coded(entry.get("target"), f"{where} target", re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,39}"))
        if any(t["id"] == target for t in targets):
            raise MapError(f"The crosswalk lists {where} under a label that is already used.")
        identity = entry.get("identity")
        if not isinstance(identity, str) or not OK_TEXT.fullmatch(identity):
            raise MapError(f"The crosswalk needs the molecular identity of {where}. A matching ID is not "
                           "evidence that two records describe the same target.")
        presentation = entry.get("presentation")
        if not isinstance(presentation, str) or not OK_TEXT.fullmatch(presentation):
            raise MapError(f"The crosswalk needs an HLA label for the presentation context of {where}.")
        if (identity.lower(), presentation.lower()) in identities:
            raise MapError(f"The crosswalk is ambiguous: {where} repeats the identity and presentation of "
                           "another target.")
        identities.add((identity.lower(), presentation.lower()))
        members = entry.get("members")
        if not isinstance(members, dict) or not members:
            raise MapError(f"The crosswalk needs the members of {where}.")
        for case_id, cid in members.items():
            if case_id not in infos:
                raise MapError(f"The crosswalk links {where} to a case that is not among its records.")
            cand = infos[case_id]["candidates"].get(cid) if isinstance(cid, str) else None
            if cand is None:
                raise MapError(f"The crosswalk links {where} to a candidate that its case does not hold.")
            if (case_id, cid) in used:
                raise MapError(f"The crosswalk is ambiguous: {where} reuses a candidate already linked to "
                               "another target.")
            used.add((case_id, cid))
            if not cand["allele"] or cand["allele"] != presentation:
                raise MapError(f"The presentation context of {where} differs between the crosswalk and a "
                               "linked record, or is missing in one of them.")
            info = infos[case_id]
            cells[(target, info["specimen"])] = {"c": cand["states"], "f": list(infos).index(case_id) + 1,
                                                 "r": None, "m": cid}
        targets.append(OrderedDict([("id", target), ("identity", identity), ("presentation", presentation)]))

    # Assay definitions and units have to agree wherever more than one record reports the measurement.
    for m, title in enumerate(TITLES):
        seen = {}
        for case_id, cid in used:
            cand = infos[case_id]["candidates"][cid]
            if cand["states"][m] in ("yes", "no", "conflict"):
                seen.setdefault(cand["assays"][m], case_id)
        if len(seen) > 1:
            raise MapError(f"The linked records define the {title} assay differently. Results from different "
                           "assay definitions are not compared.")
    units = {infos[c]["candidates"][cid]["units"] for c, cid in used} - {""}
    if len(units) > 1:
        raise MapError("The linked records report expression in different units and are not compared.")

    sources, records = [], []
    for index, info in enumerate(ordered, 1):
        sources.append(OrderedDict([("index", index), ("label", f"Record {index}"), ("kind", "studio_case"),
                                    ("name", info["case_id"]), ("sha256", info["revision"]),
                                    ("rows", len(info["candidates"]))]))
        records.append(OrderedDict([
            ("record_id", info["case_id"]), ("kind", "studio_case"), ("specimen", info["specimen"]),
            ("patient", info["patient"]), ("revision", info["revision"]),
            ("time_point", info["time_point"]), ("stale", False)]))
    return {
        "case": OrderedDict([("label", label), ("patients", sorted({i["patient"] for i in ordered}))]),
        "samples": [i["specimen"] for i in ordered], "targets": targets, "cells": cells,
        "sources": sources, "records": records,
        "crosswalk": OrderedDict([("kind", "reviewed"), ("format", CROSSWALK_FORMAT), ("reviewer", reviewer),
                                  ("reviewed_on", reviewed_on.isoformat()),
                                  ("sha256", hashlib.sha256(json.dumps(crosswalk, sort_keys=True)
                                                            .encode("utf-8")).hexdigest())]),
    }


# ---------------------------------------------------------------------------------------------------
# The counting rule
# ---------------------------------------------------------------------------------------------------
def cell_state(doc, target, sample_index, modality):
    row = doc["cells"].get(target)
    entry = row[sample_index] if row else None
    return entry["c"][modality] if entry else "absent"


def evaluate(doc, ids, sample_index, modality):
    """Status of one specimen for one set of targets, and what stays unknown even when it is positive."""
    if not ids:
        return {"status": "empty", "positives": [], "unresolved": []}
    states = [(t, cell_state(doc, t, sample_index, modality)) for t in ids]
    positives = [t for t, s in states if s == "yes"]
    status = "yes" if positives else "no" if all(s == "no" for _, s in states) else "open"
    return {"status": status, "positives": positives,
            "unresolved": [{"target": t, "state": s} for t, s in states if s not in ("yes", "no")]}


def review(doc, baseline, draft, modality):
    return [{"specimen": s, "baseline": evaluate(doc, baseline, i, modality),
             "draft": evaluate(doc, draft, i, modality)} for i, s in enumerate(doc["samples"])]


def _selection(doc, ids, what):
    known = {t["id"] for t in doc["targets"]}
    if (not isinstance(ids, list) or len(ids) > MAX_DRAFT or len(set(ids)) != len(ids)
            or any(not isinstance(i, str) or i not in known for i in ids)):
        raise MapError(f"Choose up to three targets from this map for the {what}, each at most once.")
    return ids


def _modality(value):
    if type(value) is not int or not 0 <= value < len(FIELDS):
        raise MapError("Choose Tumor RNA, Surface display or T-cell recognition.")
    return value


# ---------------------------------------------------------------------------------------------------
# The comparison object and its store
# ---------------------------------------------------------------------------------------------------
def _digest(doc):
    body = {k: v for k, v in doc.items() if k != "digest"}
    return hashlib.sha256(json.dumps(body, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()


def _now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _write(path, obj):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1), encoding="utf-8")
    tmp.replace(path)


def _document(map_id, origin, parts, crosswalk=None):
    samples = parts["samples"]
    cells = OrderedDict()
    for target in parts["targets"]:
        cells[target["id"]] = [parts["cells"].get((target["id"], s)) for s in samples]
    doc = OrderedDict([
        ("format", FORMAT), ("map_id", map_id), ("created", _now()), ("origin", origin), ("synthetic", True),
        ("case", parts["case"]), ("crosswalk", crosswalk or parts.get("crosswalk")),
        ("sources", parts["sources"]), ("records", parts["records"]), ("samples", samples),
        ("targets", parts["targets"]), ("cells", cells),
        ("rule", OrderedDict([("id", RULE_ID), ("text", RULE_TEXT)])),
    ])
    doc["digest"] = _digest(doc)
    return doc


DECLARED = OrderedDict([
    ("kind", "declared"),
    ("statement", "The importer confirmed that the data are synthetic, that a shared ID is the same target "
                  "in every specimen, and that the specimens carry comparable measurements from the same "
                  "time point. Accepted for synthetic records only; real records need a reviewed crosswalk."),
])


class SampleMapStore:
    """One folder per comparison: map.json is written once, drafts.json only ever grows."""

    def __init__(self, root):
        self.root = Path(root)

    def _dir(self, map_id):
        if not isinstance(map_id, str) or not OK_MAP_ID.fullmatch(map_id):
            raise MapError("No such sample map.")
        return self.root / map_id

    def _create(self, origin, parts, map_id=None, crosswalk=None):
        with _lock:
            self.root.mkdir(parents=True, exist_ok=True)
            while map_id is None or (self.root / map_id).exists():
                if map_id == EXAMPLE_ID:
                    return self.load(map_id)
                map_id = "SM-" + secrets.token_hex(4).upper()
            doc = _document(map_id, origin, parts, crosswalk)
            folder = self.root / map_id
            folder.mkdir()  # fails rather than overwrite
            _write(folder / "map.json", doc)
            _write(folder / "drafts.json", [])
            return doc

    def open_example(self):
        if (self.root / EXAMPLE_ID / "map.json").is_file():
            return self.load(EXAMPLE_ID)
        parts = parse_files([{"name": "Helios-Synthetic.csv", "text": example_csv()}])
        return self._create("example", parts, EXAMPLE_ID, DECLARED)

    def import_csv(self, payload):
        if not isinstance(payload, dict):
            raise MapError("Choose at least one CSV.")
        if payload.get("confirmed") is not True:
            raise MapError("Please check the confirmation before importing.")
        return self._create("synthetic_csv", parse_files(payload.get("files")), None, DECLARED)

    def link(self, case_store, payload):
        if not isinstance(payload, dict) or not isinstance(payload.get("crosswalk"), dict):
            raise MapError("Attach a reviewed crosswalk.")
        return self._create("studio_cases", link_cases(case_store, payload["crosswalk"]))

    def load(self, map_id):
        path = self._dir(map_id) / "map.json"
        if not path.is_file():
            raise MapError("No such sample map.")
        doc = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=OrderedDict)
        if doc.get("format") != FORMAT or doc.get("digest") != _digest(doc):
            raise MapError("This sample map was changed outside Helios and is not shown.")
        return doc

    def drafts(self, map_id):
        path = self._dir(map_id) / "drafts.json"
        return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else []

    def list(self):
        out = []
        if self.root.is_dir():
            for folder in sorted(self.root.iterdir()):
                try:
                    doc = self.load(folder.name)
                except (MapError, ValueError, OSError):
                    continue
                out.append(OrderedDict([("map_id", doc["map_id"]), ("origin", doc["origin"]),
                                        ("case", doc["case"]["label"]), ("samples", len(doc["samples"])),
                                        ("targets", len(doc["targets"])), ("created", doc["created"])]))
        return sorted(out, key=lambda m: m["created"], reverse=True)

    def view(self, map_id, case_store=None):
        """What the page shows. Flags a linked case whose revision moved on; never re-reads its results."""
        doc = self.load(map_id)
        for record in doc["records"]:
            if record["kind"] == "studio_case" and case_store is not None:
                try:
                    record["stale"] = read_case(case_store.open(record["record_id"]))["revision"] != record["revision"]
                except Exception:
                    record["stale"] = True
        doc["drafts"] = self.drafts(map_id)
        doc["states"] = STATES
        doc["why"] = WHY
        doc["fields"] = list(FIELDS)
        doc["titles"] = list(TITLES)
        doc["full_labels"] = needs_full_labels(doc)
        doc["limits"] = {"draft": MAX_DRAFT, "specimens": MAX_SPECIMENS, "targets": MAX_TARGETS}
        if doc["origin"] == "example":
            doc["example"] = {"baseline": list(EXAMPLE_BASELINE), "swap": list(EXAMPLE_SWAP)}
        return doc

    def save_draft(self, map_id, payload):
        """Append one revision of the baseline and the draft. The map itself is never rewritten."""
        if not isinstance(payload, dict):
            raise MapError("Expected a comparison to save.")
        doc = self.load(map_id)
        entry = OrderedDict([
            ("baseline", _selection(doc, payload.get("baseline"), "baseline")),
            ("draft", _selection(doc, payload.get("draft"), "draft")),
            ("modality", _modality(payload.get("modality"))),
        ])
        name = payload.get("name", "")
        if not isinstance(name, str) or len(name) > 80 or not name.isprintable():
            raise MapError("Use a short name for the saved comparison.")
        with _lock:
            saved = self.drafts(map_id)
            if payload.get("revision") != len(saved):
                raise MapError("This comparison was saved elsewhere. Reopen it to see the latest version.")
            entry.update(name=name.strip() or "Comparison", map_digest=doc["digest"],
                         revision=len(saved) + 1, saved=_now())
            saved.append(entry)
            _write(self._dir(map_id) / "drafts.json", saved)
        return entry

    def export(self, map_id, payload):
        if not isinstance(payload, dict):
            raise MapError("Choose what to export.")
        doc = self.load(map_id)
        baseline = _selection(doc, payload.get("baseline"), "baseline")
        draft = _selection(doc, payload.get("draft"), "draft")
        modality = _modality(payload.get("modality"))
        kind = payload.get("format")
        stem = f"Helios-synthetic-{doc['map_id']}-{FIELDS[modality]}"
        if kind == "csv":
            return {"filename": stem + ".csv", "mime": "text/csv",
                    "text": audit_csv(doc, baseline, draft, modality)}
        if kind == "svg":
            if not baseline and not draft:
                raise MapError("Select a target before exporting a figure.")
            return {"filename": stem + ".svg", "mime": "image/svg+xml",
                    "text": figure_svg(doc, baseline, draft, modality)}
        raise MapError("Choose the figure or the table.")


# ---------------------------------------------------------------------------------------------------
# Exports
# ---------------------------------------------------------------------------------------------------
AUDIT_COLUMNS = ("data", "patient", "candidate_id", "specimen", "measurement", "baseline", "draft", "call",
                 "baseline_sample_status", "draft_sample_status", "source", "source_row", "source_field",
                 "admissible", "baseline_unresolved", "draft_unresolved", "map_id", "map_revision",
                 "record_id", "record_revision", "source_name", "source_sha256", "source_candidate_id",
                 "time_point", "rule_id", "rule")


def _safe(value):
    """A cell a spreadsheet will not run as a formula."""
    text = "" if value is None else str(value)
    return "'" + text if text[:1] in ("=", "+", "-", "@", "\t", "\r") else text


def short(label):
    return re.sub(r"^SYNTHETIC-|^SYNTH-", "", label)


def needs_full_labels(doc):
    """Keep labels unique across the whole map, even when filtering or exporting a subset."""
    for ids in (doc["samples"], doc["cells"]):
        labels = {short(value) for value in ids}
        if "" in labels or len(labels) != len(ids):
            return True
    return False


def audit_csv(doc, baseline, draft, modality):
    """Every target in every specimen for one measurement: draft membership, the call, where it came
    from, and the rule that was applied. Search filters never change it."""
    sources = {s["index"]: s for s in doc["sources"]}
    records = {r["specimen"]: r for r in doc["records"]}
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\r\n")
    writer.writerow(AUDIT_COLUMNS)
    unresolved = lambda side: "; ".join(f"{u['target']} ({STATES[u['state']]})" for u in side["unresolved"])
    for index, row in enumerate(review(doc, baseline, draft, modality)):
        record = records[row["specimen"]]
        for target in doc["targets"]:
            tid = target["id"]
            entry = doc["cells"][tid][index]
            state = entry["c"][modality] if entry else "absent"
            source = sources.get(entry["f"]) if entry else None
            writer.writerow([_safe(v) for v in (
                "Synthetic", doc["case"]["label"], tid, row["specimen"], TITLES[modality],
                "true" if tid in baseline else "false", "true" if tid in draft else "false",
                STATES[state], STATUS[row["baseline"]["status"]], STATUS[row["draft"]["status"]],
                source["label"] if source else "No row", (entry or {}).get("r") or "", FIELDS[modality],
                "yes" if state in ("yes", "no") else "no", unresolved(row["baseline"]),
                unresolved(row["draft"]), doc["map_id"], doc["digest"], record["record_id"],
                record["revision"], source["name"] if source else "", source["sha256"] if source else "",
                (entry or {}).get("m") or (tid if entry else ""), record["time_point"], RULE_ID, RULE_TEXT)])
    return out.getvalue()


def figure_svg(doc, baseline, draft, modality):
    """A meeting figure. Every piece of text is escaped; nothing from a file reaches the markup raw."""
    rows = review(doc, baseline, draft, modality)
    selected = list(OrderedDict.fromkeys(list(baseline) + list(draft)))
    display_id = str if needs_full_labels(doc) else short
    names = lambda ids: ", ".join(display_id(i) for i in ids) if ids else "None"
    single = len(rows) == 1
    width, height = 1140, 496 + 48 * len(rows) + 51 * len(selected)
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
             f'viewBox="0 0 {width} {height}" font-family="Arial,sans-serif">'
             "<title>Helios synthetic sample comparison</title>"]

    def rect(x, y, w, h, colour, radius=0):
        parts.append(f'<rect x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" fill="{colour}" rx="{radius}"/>')

    def label(x, y, text, size=16, weight=400, fill="#272536", anchor="start", most=1064):
        text = str(text)
        squeeze = (f' textLength="{most:g}" lengthAdjust="spacingAndGlyphs"'
                   if len(text) * size * .62 > most else "")
        parts.append(f'<text x="{x:g}" y="{y:g}" fill="{fill}" font-size="{size}" font-weight="{weight}" '
                     f'text-anchor="{anchor}"{squeeze}>{html.escape(text)}</text>')

    rect(0, 0, width, height, "white")
    label(38, 44, f"HELIOS    /    SYNTHETIC CASE    /    {doc['case']['label']}", 15, 700, "#6744e8")
    label(38, 91, TITLES[modality] + (" in one specimen" if single else " across samples"), 34, 650)
    label(38, 126, "Baseline    " + names(baseline), 16)
    label(38, 152, "Draft         " + names(draft), 16)
    count = lambda side: sum(r[side]["status"] == "yes" for r in rows)
    shown = lambda side, ids: f"{count(side)} / {len(rows)}" if ids else "Empty"
    if single:
        label(38, 197, "One specimen was sampled. Nothing here compares sites.", 18, 600)
    else:
        label(38, 197, "Samples with at least one positive result", 18, 600)
        label(1102, 197, f"{shown('baseline', baseline)}   →   {shown('draft', draft)}", 23, 650,
              "#5734c9", "end")
    y = 213
    rect(38, y, 1064, 36, "#f4f2fc", 6)
    for x, text in zip((50, 250, 400, 550, 830), ("Specimen", "Baseline", "Draft", "Positive targets in draft",
                                                   "Still unknown in draft")):
        label(x, y + 24, text, 15, 600)
    y += 38
    for row in rows:
        rect(38, y, 1064, 46, "#fafafc", 5)
        label(50, y + 29, display_id(row["specimen"]), 16, 550, "#262532", "start", 190)
        for x, side in ((250, "baseline"), (400, "draft")):
            status = row[side]["status"]
            label(x, y + 29, STATUS[status], 16, 550, "#087566" if status == "yes" else "#5e5c6b")
        label(550, y + 29, names(row["draft"]["positives"]), 16, 500, "#22212f", "start", 265)
        label(830, y + 29, names([u["target"] for u in row["draft"]["unresolved"]]), 16, 500, "#6b5a1e",
              "start", 260)
        y += 48
    y += 41
    label(38, y, "Target evidence", 19, 650)
    y += 28
    step = 801 / len(rows)
    for i, row in enumerate(rows):
        label(302 + step * (i + .5), y, display_id(row["specimen"]), 15, 550, "#4a4857", "middle", step - 8)
    y += 10
    colours = {"yes": "#d7f3ea", "no": "#edeef3", "conflict": "#feefcf", "pooled": "#eef3fb",
               "unsourced": "#eef3fb", "withheld": "#ecebf0", "failed_qc": "#fbeaea"}
    sources = {s["index"]: s for s in doc["sources"]}
    for tid in selected:
        label(38, y + 28, display_id(tid), 16, 550, "#3b3649", "start", 255)
        for i in range(len(rows)):
            state = cell_state(doc, tid, i, modality)
            entry = doc["cells"][tid][i]
            # Where the call came from: the source and, for a file, the row.
            origin = "no row" if not entry else (sources[entry["f"]]["label"]
                                                 + (f" · row {entry['r']}" if entry.get("r") else ""))
            rect(304 + step * i, y, step - 5, 44, colours.get(state, "#f3f1fc"), 6)
            label(302 + step * (i + .5), y + 19, STATES[state], 14, 500, "#383249", "middle", step - 11)
            label(302 + step * (i + .5), y + 35, origin, 11, 400, "#6f6b80", "middle", step - 11)
        y += 51
    label(38, y + 34, "Positive = at least one yes reported for that specimen. Negative = every selected "
                      "result is an explicit no. Unresolved = anything else.", 15)
    label(38, y + 60, "Only sampled specimens are counted. No inference about tumor-wide coverage or vaccine "
                      "response. Synthetic example for research review.", 15)
    label(38, y + 86, f"Map {doc['map_id']}  ·  revision {doc['digest'][:12]}  ·  rule {RULE_ID}", 13, 400,
          "#77738a")
    # Source identifiers: the label used above and the start of each source's checksum. File names stay
    # out of the figure; the audit table carries them in full.
    label(38, y + 108, "Sources  ·  " + "  ·  ".join(f"{s['label']} {s['sha256'][:12]}" for s in doc["sources"]),
          13, 400, "#77738a")
    parts.append("</svg>")
    return "".join(parts)
