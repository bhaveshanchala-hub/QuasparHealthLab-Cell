"""Reproducible importer and SEPARATELY VERSIONED endpoint model for Zhao et al., Front. Immunol. 2026,
Supplementary Table 1 (sheet S1), DOI 10.3389/fimmu.2026.1829509.s001.

This cohort's endpoint is the authors' POST-VACCINATION ELISPOT response among previously selected, vaccinated
neoantigen targets (column D, "ELSPOT ratio"); a target is a RESPONDER when the ratio meets the authors'
threshold of 2. This is a DIFFERENT endpoint from:
  * the TESLA existing-recognition model (qhl-vaccine-benchmark-model/2), and
  * the Sahin paired pre/post induced-response case,
so it carries its OWN model id (qhl-vaccine-zhao-elspot-model/1) and never loads as, or is loaded by, either of
those. The ELISPOT ratio is the OUTCOME: it is read only to label/score, never as a prediction input. Tumour RNA
is NOT available in this cohort, so no abundance feature is used.

Reconciliation against the published table (asserted): 2,317 CD8+ neoantigen targets, 352 patients, 313
responders (258 with a numeric ratio >= 2 plus 55 recorded as ">=5.0", which meet the threshold).

Eight physical rows (1614-1621) carry neither an explicit patient id nor an id-cell merge: their merge appears
lost in the published file, immediately after patient 219's lone explicit row (1613, Lung, no merge) and before
patient 220 (merge B1622:B1630). Source evidence (a dropped merge + eight contiguous unlabelled rows with a
blank cancer-type cell, right after 219) points to patient 219, but the grouping is INFERRED, not certain. We
preserve every worksheet row and the patient grouping, attribute the orphans to patient 219 (flagged
orphan_inferred), and EXCLUDE patient 219 from the primary per-patient analysis while disclosing it, so a
researcher can inspect the inference. The published reconciliation totals do not depend on this choice (the
patient count is 352 either way).

Licensed-data policy: peptide sequences (mut/wt) and HLA genotypes stay LOCAL and are never written into a
committed artifact or log. .data-cache/ is git-ignored.

CPU-only. Run:
    python src/zhao2026.py reconcile --xlsx .data-cache/vaccine-zhao-1/zhao-2026-suppl-table-1.xlsx
    python src/zhao2026.py predictors
"""
import argparse
import hashlib
import json
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

SOURCE = OrderedDict([
    ("title", "Supplementary Table 1. Summary of 2,317 CD8+ T cell-restricted neoantigen peptides derived "
              "from SNVs"),
    ("authors", "Zhao et al."),
    ("year", 2026),
    ("journal", "Frontiers in Immunology"),
    ("doi", "10.3389/fimmu.2026.1829509.s001"),
    ("sheet", "S1"),
])

CANONICAL_XLSX = ROOT / ".data-cache" / "vaccine-zhao-1" / "zhao-2026-suppl-table-1.xlsx"
SHEET_NAME = "S1"

# Published quantities we reconcile against.
EXPECTED = OrderedDict([
    ("n_targets", 2317),
    ("n_patients", 352),
    ("n_responders", 313),
    ("n_ge5_sentinel", 55),
])

RESPONSE_THRESHOLD = 2.0                 # ELISPOT ratio >= 2 => responder (authors' threshold)
GE5_SENTINELS = {"≥5.0", ">=5.0", "≥5", ">5.0", ">=5"}   # right-censored; all meet the threshold

# Worksheet columns (sheet S1). Header is physical row 2; data are physical rows 3..2319.
COL_PEPTIDE_ID = "A"
COL_PATIENT = "B"
COL_CANCER = "C"
COL_OUTCOME = "D"                        # ELSPOT ratio — OUTCOME, never a predictor

# Every predictor column, with units and the direction that favours stronger presentation / recognition.
# "in_model": used by the simple endpoint model (clear, binding-related direction). "binding_only": the single
# comparator feature for the binding-only baseline. Sequence/HLA columns are context only and stay local.
PREDICTORS = OrderedDict([
    ("E", OrderedDict([("name", "mutation type"), ("unit", "categorical (all 'SNV' in this cohort)"),
                       ("direction", "n/a — constant here"), ("in_model", False)])),
    ("F", OrderedDict([("name", "peptide(mut)"), ("unit", "amino-acid sequence (LOCAL ONLY; not committed)"),
                       ("direction", "n/a"), ("in_model", False)])),
    ("G", OrderedDict([("name", "peptide(wt)"), ("unit", "amino-acid sequence (LOCAL ONLY; not committed)"),
                       ("direction", "n/a"), ("in_model", False)])),
    ("H", OrderedDict([("name", "Length"), ("unit", "peptide length (amino acids, 8-11)"),
                       ("direction", "n/a — ordinal context"), ("in_model", False)])),
    ("I", OrderedDict([("name", "position"), ("unit", "mutated-residue position within the peptide (1-based)"),
                       ("direction", "n/a — positional context"), ("in_model", False)])),
    ("J", OrderedDict([("name", "gravyScore"), ("unit", "GRAVY hydrophobicity index (unit-free, ~ -3.7..3.1)"),
                       ("direction", "higher = more hydrophobic; effect on response not assumed"),
                       ("in_model", False)])),
    ("K", OrderedDict([("name", "HLA type"), ("unit", "HLA allele (categorical; LOCAL ONLY; not committed)"),
                       ("direction", "n/a"), ("in_model", False)])),
    ("L", OrderedDict([("name", "NetMHC-3"), ("unit", "NetMHCpan-3.0 predicted binding rank (lower = stronger)"),
                       ("direction", "lower = stronger binder"), ("in_model", False)])),
    ("M", OrderedDict([("name", "NetMHC-4"), ("unit", "NetMHCpan-4.x predicted binding affinity (nM; lower = "
                                                      "stronger)"),
                       ("direction", "lower = stronger binder"), ("in_model", False)])),
    ("N", OrderedDict([("name", "MHCflurryBA"), ("unit", "MHCflurry predicted binding affinity (nM; lower = "
                                                         "stronger)"),
                       ("direction", "lower nM = stronger binder"),
                       ("in_model", True), ("binding_only", True),
                       ("feature", "affinity_strength = -log10(nM + 1)")])),
    ("O", OrderedDict([("name", "BigMHC EL"), ("unit", "BigMHC eluted-ligand presentation score (0-1)"),
                       ("direction", "higher = more likely presented"),
                       ("in_model", True), ("feature", "presentation_bigmhc = value")])),
    ("P", OrderedDict([("name", "NetMHCstab"), ("unit", "NetMHCstabpan predicted pMHC stability (half-life, h)"),
                       ("direction", "higher = more stable"),
                       ("in_model", True), ("feature", "stability = log10(h + 1)")])),
    ("Q", OrderedDict([("name", "NetCTLpan TAP"), ("unit", "NetCTLpan TAP transport score (0-1)"),
                       ("direction", "higher = better transported"),
                       ("in_model", True), ("feature", "tap_transport = value")])),
    ("R", OrderedDict([("name", "NetCTLpan Cleavage"), ("unit", "NetCTLpan C-terminal cleavage score"),
                       ("direction", "higher = better cleaved"),
                       ("in_model", True), ("feature", "cleavage = value")])),
    ("S", OrderedDict([("name", "MHCflurryProc"), ("unit", "MHCflurry antigen-processing score (0-1)"),
                       ("direction", "higher = better processed"),
                       ("in_model", True), ("feature", "processing = value")])),
    ("T", OrderedDict([("name", "mixmhcPred-3.0"), ("unit", "MixMHCpred-3.0 presentation score (log-likelihood "
                                                            "ratio)"),
                       ("direction", "higher = more likely presented"),
                       ("in_model", True), ("feature", "presentation_mixmhc = value")])),
    ("U", OrderedDict([("name", "MHCflurryPres"), ("unit", "MHCflurry presentation score (0-1)"),
                       ("direction", "higher = more likely presented"),
                       ("in_model", True), ("feature", "presentation_mhcflurry = value")])),
])

# The endpoint model's oriented feature names, in order (all oriented so higher favours presentation/
# recognition). No tumour RNA (unavailable). The ELISPOT ratio is NOT among these — it is outcome-side.
MODEL_FEATURES = ("affinity_strength", "presentation_bigmhc", "stability", "tap_transport",
                  "cleavage", "processing", "presentation_mixmhc", "presentation_mhcflurry")
BINDING_ONLY_COLUMN = "N"                # MHCflurryBA affinity; comparator ranks by strongest predicted binding

ZHAO_MODEL_FORMAT = "qhl-vaccine-zhao-elspot-model/1"
ENDPOINT = ("post-vaccination ELISPOT response among previously selected, vaccinated neoantigen targets "
            "(column D 'ELSPOT ratio' >= 2 = responder). NOT existing recognition (TESLA) and NOT a paired "
            "pre/post induced response (Sahin); NOT a probability of patient benefit.")


class ZhaoError(ValueError):
    pass


class WorkbookUnavailable(Exception):
    pass


def _sha256_file(path):
    h = hashlib.sha256()
    h.update(Path(path).read_bytes())
    return h.hexdigest()


# ---------------------------------------------------------------------------------------------------------
# Merge-aware reader for sheet S1
# ---------------------------------------------------------------------------------------------------------

_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
_RNS = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def _col_letters(ref):
    return re.match(r"([A-Z]+)", ref or "A").group(1)


def _row_num(ref):
    return int(re.search(r"\d+", ref).group())


def read_sheet_s1(path=CANONICAL_XLSX):
    """Read sheet S1 into {physical_row: {col_letter: value}} with the Patient-ID (B) and Cancer-type (C)
    MERGED cells forward-filled from each merge's anchor value. Every data row is kept, including the eight
    orphan rows that have no id. Resolves the sheet by its display name, so sheet order does not matter."""
    path = Path(path)
    if not path.exists():
        raise WorkbookUnavailable(f"Zhao workbook not found at {path} (licensed; place under .data-cache/).")
    with zipfile.ZipFile(path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(f"{_NS}si"):
                shared.append("".join(t.text or "" for t in si.iter(f"{_NS}t")))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {r.get("Id"): r.get("Target") for r in rels}
        target, names = None, []
        for s in wb.find(f"{_NS}sheets"):
            names.append(s.get("name"))
            if s.get("name") == SHEET_NAME:
                tgt = rid_to_target.get(s.get(f"{_RNS}id"), "")
                target = "xl/" + tgt.lstrip("/") if not tgt.startswith("xl/") else tgt
        if target is None:
            raise ZhaoError(f"sheet {SHEET_NAME!r} not found; sheets present: {names}")
        ws = ET.fromstring(z.read(target))

        def cell_value(c):
            t = c.get("t")
            if t == "inlineStr":
                istr = c.find(f"{_NS}is")
                return "".join(tt.text or "" for tt in istr.iter(f"{_NS}t")) if istr is not None else ""
            v = c.find(f"{_NS}v")
            if v is None:
                return ""
            return shared[int(v.text)] if t == "s" else (v.text or "")

        rows = {}
        for r in ws.iter(f"{_NS}row"):
            ri = int(r.get("r"))
            rows[ri] = {_col_letters(c.get("r")): cell_value(c) for c in r.findall(f"{_NS}c")}

        # Forward-fill the Patient-ID (B) and Cancer-type (C) merges from each anchor cell.
        mc = ws.find(f"{_NS}mergeCells")
        merges = [m.get("ref") for m in mc.findall(f"{_NS}mergeCell")] if mc is not None else []
        filled = {}
        for ref in merges:
            col = _col_letters(ref.split(":")[0])
            if col not in (COL_PATIENT, COL_CANCER):
                continue
            a, b = ref.split(":")
            r1, r2 = _row_num(a), _row_num(b)
            anchor = rows.get(r1, {}).get(col, "")
            for rr in range(r1, r2 + 1):
                filled.setdefault(rr, {})[col] = anchor
    return rows, filled


# ---------------------------------------------------------------------------------------------------------
# Targets, grouping (including orphan handling) and outcome parsing
# ---------------------------------------------------------------------------------------------------------

def _parse_outcome(raw):
    """(ratio_or_None, censored_ge5, responder). The 55 '>=5.0' sentinels are right-censored at 5 and meet the
    threshold. A plain numeric ratio >= 2 is a responder. The ratio is OUTCOME-side only."""
    s = (raw or "").strip()
    if s in GE5_SENTINELS:
        return None, True, True
    try:
        r = float(s)
    except ValueError:
        return None, False, None            # genuinely unparseable (none expected beyond the 55 sentinels)
    return r, False, (r >= RESPONSE_THRESHOLD)


def read_targets(path=CANONICAL_XLSX):
    """Per-target records (physical rows 3..2319), with patient grouping provenance and the OUTCOME parsed.
    Predictors are kept as raw column values; sequences/HLA stay on the record only for local use."""
    rows, filled = read_sheet_s1(path)
    data_rows = sorted(rr for rr in rows if rr >= 3)
    targets = []
    last_explicit_patient = None
    for rr in data_rows:
        row = rows.get(rr, {})
        explicit = (row.get(COL_PATIENT, "") or "").strip()
        merged = (filled.get(rr, {}).get(COL_PATIENT, "") or "").strip()
        if explicit:
            patient, grouping = explicit, "explicit"
            last_explicit_patient = explicit
        elif merged:
            patient, grouping = merged, "merge_filled"
            last_explicit_patient = merged
        elif last_explicit_patient is not None:
            patient, grouping = last_explicit_patient, "orphan_inferred_from_preceding"
        else:
            patient, grouping = None, "unassigned"
        cancer = (row.get(COL_CANCER, "") or filled.get(rr, {}).get(COL_CANCER, "") or "").strip()
        ratio, censored, responder = _parse_outcome(row.get(COL_OUTCOME, ""))
        predictors = OrderedDict((col, row.get(col, "")) for col in PREDICTORS)
        targets.append(OrderedDict([
            ("source_row", rr),
            ("peptide_id", (row.get(COL_PEPTIDE_ID, "") or "").strip()),
            ("patient", patient),
            ("patient_grouping", grouping),
            ("cancer_type", cancer),
            ("elspot_ratio", ratio),                 # OUTCOME-side; None if censored/unparseable
            ("elspot_censored_ge5", censored),
            ("responder", responder),                # OUTCOME-side label
            ("predictors", predictors),
        ]))
    return targets


def uncertain_patients(targets):
    """Patients that received at least one orphan-inferred row — their grouping is uncertain, so they are
    excluded from the PRIMARY per-patient analysis and disclosed."""
    bad = OrderedDict()
    for t in targets:
        if t["patient_grouping"] == "orphan_inferred_from_preceding" and t["patient"]:
            bad.setdefault(t["patient"], []).append(t["source_row"])
    return bad


def reconcile(path=CANONICAL_XLSX):
    """Reconcile the importer against the published quantities and report the orphan handling."""
    targets = read_targets(path)
    n_targets = len(targets)
    patients = OrderedDict()
    for t in targets:
        if t["patient"]:
            patients.setdefault(t["patient"], 0)
            patients[t["patient"]] += 1
    n_patients = len(patients)
    n_numeric_ge2 = sum(1 for t in targets if t["elspot_ratio"] is not None
                        and t["elspot_ratio"] >= RESPONSE_THRESHOLD)
    n_ge5 = sum(1 for t in targets if t["elspot_censored_ge5"])
    n_responders = sum(1 for t in targets if t["responder"])
    unparseable = [t["source_row"] for t in targets if t["responder"] is None]
    orphans = uncertain_patients(targets)
    checks = OrderedDict([
        ("n_targets", OrderedDict([("got", n_targets), ("expected", EXPECTED["n_targets"]),
                                   ("ok", n_targets == EXPECTED["n_targets"])])),
        ("n_patients", OrderedDict([("got", n_patients), ("expected", EXPECTED["n_patients"]),
                                    ("ok", n_patients == EXPECTED["n_patients"])])),
        ("n_responders", OrderedDict([("got", n_responders), ("expected", EXPECTED["n_responders"]),
                                      ("ok", n_responders == EXPECTED["n_responders"])])),
        ("n_ge5_sentinel", OrderedDict([("got", n_ge5), ("expected", EXPECTED["n_ge5_sentinel"]),
                                        ("ok", n_ge5 == EXPECTED["n_ge5_sentinel"])])),
    ])
    return OrderedDict([
        ("source", SOURCE),
        ("workbook_sha256", _sha256_file(path)),
        ("n_targets", n_targets),
        ("n_patients", n_patients),
        ("n_responders", n_responders),
        ("n_responders_numeric_ge2", n_numeric_ge2),
        ("n_responders_ge5_sentinel", n_ge5),
        ("responders_decomposition", f"{n_numeric_ge2} numeric (ratio>=2) + {n_ge5} '>=5.0' = {n_responders}"),
        ("unparseable_outcome_rows", unparseable),
        ("reconciles", all(c["ok"] for c in checks.values())),
        ("checks", checks),
        ("orphan_rows", OrderedDict([
            ("rows", [t["source_row"] for t in targets
                      if t["patient_grouping"] == "orphan_inferred_from_preceding"]),
            ("attributed_to_patients", {p: rr for p, rr in orphans.items()}),
            ("handling", "preserved and attributed to the preceding explicit patient by inference; those "
                         "patients are EXCLUDED from the primary per-patient analysis and disclosed"),
            ("excluded_from_primary", list(orphans.keys())),
        ])),
        ("outcome_is_label_only", "The ELISPOT ratio (column D) is the OUTCOME; it is read only to label and "
                                  "score, never as a prediction input."),
        ("tumour_rna", "not available in this cohort; no abundance feature is used"),
    ])


# ---------------------------------------------------------------------------------------------------------
# Feature encoding and the separately versioned endpoint model
# ---------------------------------------------------------------------------------------------------------

def _f(raw):
    try:
        return float(str(raw).strip())
    except (ValueError, AttributeError):
        return None


def encode_row_features(predictors):
    """Oriented prediction-time features (higher favours presentation/recognition) for ONE target, from the
    raw predictor column values. Missing values are NaN (imputed to the training mean at apply time). The
    ELISPOT ratio is NOT used here — it is outcome-side."""
    import math
    N, O, P, Q, R, S, T, U = (_f(predictors.get(c)) for c in ("N", "O", "P", "Q", "R", "S", "T", "U"))
    nan = float("nan")
    return OrderedDict([
        ("affinity_strength", (-math.log10(N + 1.0)) if N is not None and N >= 0 else nan),
        ("presentation_bigmhc", O if O is not None else nan),
        ("stability", math.log10(P + 1.0) if P is not None and P >= 0 else nan),
        ("tap_transport", Q if Q is not None else nan),
        ("cleavage", R if R is not None else nan),
        ("processing", S if S is not None else nan),
        ("presentation_mixmhc", T if T is not None else nan),
        ("presentation_mhcflurry", U if U is not None else nan),
    ])


def _feature_matrix(targets):
    import numpy as np
    X = np.array([[encode_row_features(t["predictors"])[f] for f in MODEL_FEATURES] for t in targets],
                 dtype=float)
    return X


def binding_only_scores(targets):
    """Binding-only comparator: rank by strongest predicted MHC binding affinity (MHCflurryBA, column N).
    Higher score = stronger binder (score = -nM). A target with no affinity gets -inf (ranked last)."""
    out = OrderedDict()
    for t in targets:
        nm = _f(t["predictors"].get(BINDING_ONLY_COLUMN))
        out[t["source_row"]] = (-nm) if nm is not None else float("-inf")
    return out


def model_fingerprint(model):
    import vaccine_case as vc
    return vc.model_fingerprint(model)


def stamp_zhao_model(model, training_manifest):
    """Stamp the endpoint model as a genuine Zhao-endpoint artifact: a provenance block with the training
    manifest and a self-recorded content fingerprint. Separately identified from the TESLA recognition model."""
    out = OrderedDict(model)
    out.pop("fingerprint", None)
    out["provenance"] = OrderedDict([
        ("kind", "genuine"),
        ("training_manifest", OrderedDict(training_manifest)),
    ])
    out["fingerprint"] = model_fingerprint(out)
    return out


def verify_zhao_model(model):
    """(ok, reason). Accept only a stamped Zhao endpoint model: right format id, genuine provenance, a manifest
    naming the source + non-zero training count, and a fingerprint that recomputes."""
    if not isinstance(model, dict):
        return False, "model artifact is not a JSON object"
    if model.get("format") != ZHAO_MODEL_FORMAT:
        return False, f"format {model.get('format')!r} is not {ZHAO_MODEL_FORMAT!r}"
    prov = model.get("provenance") or {}
    if prov.get("kind") != "genuine":
        return False, f"no genuine-provenance stamp (provenance.kind={prov.get('kind')!r})"
    manifest = prov.get("training_manifest") or {}
    if not manifest.get("source"):
        return False, "training manifest does not name a data source"
    if not (manifest.get("n_train_targets") or 0) > 0:
        return False, "training manifest records zero training targets"
    fp = model.get("fingerprint")
    if not fp:
        return False, "no self-recorded fingerprint"
    if model_fingerprint(model) != fp:
        return False, "fingerprint mismatch — model content altered after fit"
    return True, None


def fit_endpoint_model(dev_targets, l2=1.0, seed=20261207, source=None, extra_manifest=None):
    """Fit a simple regularized (non-negative-weight) logistic on sign-oriented prediction-time features over
    the DEVELOPMENT targets, predicting the responder label (ELISPOT ratio >= 2). Preprocessing (standardize)
    is fit on development targets only. Records the learned coefficients, feature definitions, training count,
    and a provenance stamp. Returns the stamped model dict (weights are a runtime artifact, never committed)."""
    import numpy as np
    import vaccine_benchmark as vb
    labelled = [t for t in dev_targets if t["responder"] is not None]
    X = _feature_matrix(labelled)
    y = np.array([1.0 if t["responder"] else 0.0 for t in labelled], dtype=float)
    mu, sd = vb._standardize_fit(X)
    Xz = vb._apply_standardize(X, mu, sd)
    w, b = vb._fit_nonneg_logistic(Xz, y, l2=float(l2), seed=seed)
    model = OrderedDict([
        ("format", ZHAO_MODEL_FORMAT),
        ("seed", int(seed)),
        ("l2", float(l2)),
        ("endpoint", ENDPOINT),
        ("response_threshold", RESPONSE_THRESHOLD),
        ("features", list(MODEL_FEATURES)),
        ("binding_only_comparator", "MHCflurryBA affinity (column N); rank by strongest predicted binding"),
        ("weights", OrderedDict((f, float(wi)) for f, wi in zip(MODEL_FEATURES, w))),
        ("bias", float(b)),
        ("mu", [float(x) for x in mu]),
        ("sd", [float(x) for x in sd]),
        ("n_train_targets", int(len(labelled))),
        ("n_train_patients", len({t["patient"] for t in labelled if t["patient"]})),
        ("tumour_rna", "not available in this cohort; no abundance feature used"),
        ("note", "Ranks EXISTING per-target presentation/recognition propensity for the Zhao ELISPOT endpoint; "
                 "NOT a calibrated probability of patient benefit. Separately versioned from the TESLA "
                 "recognition model and the Sahin paired-response case."),
    ])
    manifest = OrderedDict([
        ("source", source or f"{SOURCE['authors']} {SOURCE['year']}, {SOURCE['journal']} "
                             f"(DOI {SOURCE['doi']}), sheet {SOURCE['sheet']}"),
        ("doi", SOURCE["doi"]),
        ("sheet", SOURCE["sheet"]),
        ("endpoint", ENDPOINT),
        ("response_threshold", RESPONSE_THRESHOLD),
        ("n_train_targets", int(len(labelled))),
        ("n_train_patients", int(len({t["patient"] for t in labelled if t["patient"]}))),
        ("features", list(MODEL_FEATURES)),
    ])
    if extra_manifest:
        manifest.update(extra_manifest)
    return stamp_zhao_model(model, manifest)


def apply_endpoint_model(model, targets):
    """Responder-propensity score in (0,1) per target (keyed by source_row), using the frozen model's
    standardization + weights. Reads prediction-time features only; never the outcome."""
    import numpy as np
    ok, reason = verify_zhao_model(model)
    if not ok:
        raise ZhaoError(f"refusing to apply an unverified Zhao endpoint model: {reason}")
    import vaccine_benchmark as vb
    X = _feature_matrix(targets)
    mu = np.array(model["mu"], dtype=float)
    sd = np.array(model["sd"], dtype=float)
    Xz = vb._apply_standardize(X, mu, sd)
    w = np.array([model["weights"][f] for f in model["features"]], dtype=float)
    z = Xz @ w + model["bias"]
    p = 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))
    return OrderedDict((t["source_row"], float(pi)) for t, pi in zip(targets, p))


# ---------------------------------------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------------------------------------

def _guard_local(path):
    try:
        Path(path).resolve().relative_to((ROOT / ".data-cache").resolve())
        return True
    except ValueError:
        return False


def cmd_reconcile(args):
    path = Path(args.xlsx) if args.xlsx else CANONICAL_XLSX
    if not _guard_local(path):
        print("refusing: the licensed Zhao workbook must live under .data-cache/ (git-ignored).")
        return 2
    try:
        rep = reconcile(path)
    except WorkbookUnavailable as exc:
        print(json.dumps(OrderedDict([("available", False), ("reason", str(exc))]), indent=1))
        return 2
    print(json.dumps(rep, indent=1, default=str))
    return 0 if rep["reconciles"] else 1


def cmd_predictors(args):
    print(json.dumps(OrderedDict([
        ("source", SOURCE),
        ("outcome", OrderedDict([("column", COL_OUTCOME), ("name", "ELSPOT ratio"),
                                 ("threshold", RESPONSE_THRESHOLD),
                                 ("note", "OUTCOME-side only; >=2 = responder; 55 '>=5.0' sentinels meet it")])),
        ("predictors", PREDICTORS),
        ("model_features", list(MODEL_FEATURES)),
        ("binding_only_comparator_column", BINDING_ONLY_COLUMN),
        ("endpoint", ENDPOINT),
        ("model_format", ZHAO_MODEL_FORMAT),
    ]), indent=1))
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    rc = sub.add_parser("reconcile", help="reconcile the importer against the published quantities")
    rc.add_argument("--xlsx", default=None)
    sub.add_parser("predictors", help="print the outcome + every predictor with units and direction")
    args = p.parse_args(argv)
    if args.command == "reconcile":
        return cmd_reconcile(args)
    if args.command == "predictors":
        return cmd_predictors(args)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
