#!/usr/bin/env python3
"""A versioned local bundle of the seven known-drug models, for a blinded evaluation.

The bundle holds exactly the models that the donor-signal diagnostic's
known-drug test fitted and scored (``qhl-hts002-donor-signal-diagnostic-0.2.0``):
for each eligible panel compound, the compound-dose median, the drug-specific
tissue baseline, the compact biomarker model and the bounded broader-expression
model. Each model is stored with its preprocessing (training medians for
imputation, means and standard deviations, dose standardization, centring),
its coefficients, its gene identifiers and the concentrations it was trained
on. Arrays are saved without pickles and checked against SHA-256 digests
recorded in the manifest when the bundle is loaded.

Prediction, checking and scoring use only NumPy and the standard library, so a
partner can run them without the PRISM warehouse or the training code.

Commands:

    export    refit through the known-drug test and save the bundle (needs the warehouse)
    verify    reload the bundle in this process and reproduce the evaluation predictions
    describe  print compounds, supported doses and gene counts (no coefficients)
    check     metadata-only compatibility report: no expression values, no labels
    predict   label-free predictions with a timestamped record
    score     compare recorded predictions with labels released after the record

Weights, predictions and partner data stay under ``.data-cache/`` (gitignored).
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / ".data-cache"
BUNDLE_ROOT = CACHE / "known-drug-bundle"
BUNDLE_FORMAT = "qhl-known-drug-bundle/1"
BUNDLE_VERSION = "qhl-hts002-known-drug-models-0.2.0"
DEFAULT_BUNDLE = BUNDLE_ROOT / BUNDLE_VERSION
VERIFICATION_DIR = BUNDLE_ROOT / "verification"
EXISTING_EVALUATION = CACHE / "donor-signal-diagnostic" / "known_drug_metrics.json"
SOURCE_EXPERIMENT = "qhl-hts002-donor-signal-diagnostic-0.2.0"
RECORD_FORMAT = "qhl-known-drug-prediction-record/1"

MODEL_KINDS = ("compound_dose_median", "drug_tissue", "biomarker", "bounded_expression")
BASELINE_KINDS = ("compound_dose_median", "drug_tissue")
EXPRESSION_KINDS = ("biomarker", "bounded_expression")
FEATURE_KINDS = ("drug_tissue",) + EXPRESSION_KINDS
COMPARISONS = tuple((m, b) for m in EXPRESSION_KINDS for b in BASELINE_KINDS)

# A request must sit within 10% of a concentration the compound was trained on.
# Nothing is interpolated between or extrapolated beyond tested concentrations.
DOSE_MATCH_FACTOR = 1.10
UNITS_TO_MICROMOLAR = {"M": 1e6, "mM": 1e3, "uM": 1.0, "µM": 1.0, "μM": 1.0, "nM": 1e-3, "pM": 1e-6}
# Mean |standardized expression| above this flags a likely normalization mismatch.
EXPRESSION_SCALE_WARNING = 3.0
TIE_RELATIVE_TOLERANCE = 1e-12

REQUEST_COLUMNS = ("request_id", "cell_model_id", "compound_name", "compound_id",
                   "concentration", "concentration_unit", "exposure_time_h")
REQUEST_OPTIONAL = ("assay_batch",)
CELL_COLUMNS = ("cell_model_id", "donor_group_id", "oncotree_lineage")
CELL_OPTIONAL = ("overlaps_training_cell_lines",)
LABEL_COLUMNS = ("request_id", "log2_fold_change")

INCHIKEY = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
BROAD_FULL = re.compile(r"^BRD-[A-Z]\d{8}-\d{3}-\d{2}-\d$")
BROAD_PREFIX = re.compile(r"^BRD-[A-Z]\d{8}$")
DEPMAP_GENE = re.compile(r"^(.+?) \((\d+)\)$")


class BundleError(ValueError):
    """The bundle, or an input file, cannot be used as given."""


# ----------------------------------------------------------------------------
# Hashing and small utilities
# ----------------------------------------------------------------------------
def canonical_json(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def array_digest(name, array):
    array = np.ascontiguousarray(array)
    h = hashlib.sha256()
    h.update(name.encode("utf-8"))
    h.update(array.dtype.str.encode("ascii"))
    h.update(json.dumps(list(array.shape)).encode("ascii"))
    h.update(array.tobytes())
    return h.hexdigest()


def utc_now():
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()


def parse_utc(text):
    value = dt.datetime.fromisoformat(str(text).replace("Z", "+00:00"))
    if value.tzinfo is None:
        raise BundleError(f"Timestamp needs a UTC offset: {text}")
    return value.astimezone(dt.timezone.utc)


def git_commit():
    try:
        out = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True,
                             timeout=10, check=False)
        return out.stdout.strip() or None
    except (OSError, subprocess.SubprocessError):
        return None


def parse_gene_header(header):
    """``SYMBOL (ENTREZ)`` (DepMap), a bare Entrez id, or a bare symbol."""
    text = str(header).strip()
    match = DEPMAP_GENE.match(text)
    if match:
        return match.group(1), match.group(2)
    if text.isdigit():
        return None, text
    return (text or None), None


def _fmt(value):
    if value is None:
        return ""
    if isinstance(value, float):
        return "" if not math.isfinite(value) else repr(value)
    return str(value)


def read_csv(path, required, optional=(), name="file"):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        header = [h.strip() for h in (reader.fieldnames or [])]
        missing = [c for c in required if c not in header]
        if missing:
            raise BundleError(f"{name} is missing column(s): {', '.join(missing)}")
        unexpected = [c for c in header if c not in required and c not in optional]
        if unexpected:
            raise BundleError(
                f"{name} has unexpected column(s): {', '.join(unexpected)}. Only the specified "
                "metadata columns are accepted, so response labels cannot travel with prediction inputs.")
        duplicates = [c for c, n in Counter(header).items() if n > 1]
        if duplicates:
            raise BundleError(f"{name} repeats column(s): {', '.join(duplicates)}")
        rows = [{k.strip(): (v or "").strip() for k, v in row.items()} for row in reader]
    return rows


def write_csv(path, rows, columns):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([_fmt(row.get(c)) for c in columns])


# ----------------------------------------------------------------------------
# Bundle construction (export side)
# ----------------------------------------------------------------------------
def plain(obj):
    """JSON-ready copy: NumPy scalars and arrays become Python values."""
    if isinstance(obj, dict):
        return {str(k): plain(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [plain(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return plain(obj.tolist())
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, Path):
        return str(obj)
    return obj


def gene_records(gene_ids):
    out = []
    for gene_id in gene_ids:
        symbol, entrez = parse_gene_header(gene_id)
        out.append({"gene_id": str(gene_id), "symbol": symbol, "entrez": entrez})
    return out


def compound_entry_from_fitted(index, identity, item, data, gene_ids, donor_of_cell):
    """Manifest entry and arrays for one compound's four fitted models.

    ``item`` holds ``models`` (kind -> fitted ``DrugSpecificModel`` with
    ``selected_alpha`` where it applies), ``selection``, ``example``, ``genes``
    and ``expected_corr_sign``. Only training rows enter the entry.
    """
    models = item["models"]
    prefix = f"c{index}"
    arrays = {}
    base = models["compound_dose_median"]
    dose_median = np.asarray(base.dose_median, dtype=np.float64)
    for kind in FEATURE_KINDS:
        if not np.array_equal(np.asarray(models[kind].dose_median), dose_median, equal_nan=True):
            raise BundleError(f"{identity['broad_id']}: {kind} has a different compound-dose median")
    train_rows = np.asarray(base.train_rows, dtype=np.int64)
    codes = np.asarray(data["codes"])[train_rows]
    doses = np.asarray(data["doses"], dtype=np.float64)[train_rows]
    cells = np.asarray(data["cell_index"])[train_rows]
    tested = np.full(8, np.nan)
    supported = []
    for k in range(8):
        sel = codes == k
        if not np.any(sel):
            continue
        values = np.unique(doses[sel])
        if values.size != 1:
            raise BundleError(f"{identity['broad_id']}: dose index {k} maps to {values.size} concentrations")
        tested[k] = float(values[0])
        supported.append({
            "dose_index": k,
            "nominal_uM": 10.0 / 4.0 ** k,
            "tested_concentration_uM": float(values[0]),
            "n_training_rows": int(sel.sum()),
            "n_training_cells": int(np.unique(cells[sel]).size),
            "training_median_log2_fold_change": float(dose_median[k]),
        })
    arrays[f"{prefix}__dose_median"] = dose_median
    arrays[f"{prefix}__tested_concentration_uM"] = tested
    model_entries = {"compound_dose_median": {
        "kind": "compound_dose_median",
        "form": "training median log2 fold change at the matched tested concentration",
        "arrays": {"dose_median": f"{prefix}__dose_median"},
    }}
    for kind in FEATURE_KINDS:
        model = models[kind]
        alpha = getattr(model, "selected_alpha", None)
        if alpha is None:
            raise BundleError(f"{identity['broad_id']}: {kind} has no selected penalty")
        names = {}
        for field, value in (("med", model.med), ("mu", model.mu), ("sd", model.sd),
                             ("col_mean", model.col_mean), ("coef", model.coefficients(alpha)),
                             ("z_mu", np.float64(model.z_mu)), ("z_sd", np.float64(model.z_sd))):
            key = f"{prefix}__{kind}__{field}"
            arrays[key] = np.asarray(value, dtype=np.float64)
            names[field] = key
        entry = {
            "kind": kind,
            "form": "dose_median[dose] + ([x, x * z] - col_mean) @ coef; x = (filled - mu) / sd; "
                    "z = (log10(tested concentration uM) - z_mu) / z_sd",
            "selected_alpha": float(alpha),
            "arrays": names,
            "selection_on_training_donors": plain(item["selection"].get(kind)),
        }
        if kind == "drug_tissue":
            entry["features"] = "one-hot OncoTree lineage of the training cells"
            entry["lineages"] = [str(level) for level in model.levels]
            entry["unseen_lineage"] = "deviation 0: the prediction equals the compound-dose median"
        else:
            entry["features"] = ("declared biomarker gene(s)" if kind == "biomarker" else
                                 f"{int(model.cols.size)} genes screened by |Pearson r| with the training "
                                 "cells' mean residual")
            entry["genes"] = gene_records([gene_ids[int(c)] for c in model.cols])
            entry["expression"] = "DepMap 24Q4 OmicsExpressionProteinCodingGenesTPMLogp1: log2(TPM + 1)"
            if kind == "bounded_expression":
                entry["n_genes"] = int(model.cols.size)
                key = f"{prefix}__{kind}__screen_abs_r"
                arrays[key] = np.asarray(model.screen_abs_r, dtype=np.float64)
                names["screen_abs_r"] = key
        model_entries[kind] = entry
    train_cells = np.unique(cells)
    entry = {
        **identity,
        "panel_example": item["example"],
        "published_biomarker": {"genes": list(item["genes"]), "expected_corr_sign": item["expected_corr_sign"]},
        "training": {
            "partition": "train (training scaffolds, training donor groups)",
            "n_rows": int(train_rows.size),
            "n_cells": int(train_cells.size),
            "n_donor_groups": len({donor_of_cell[int(c)] for c in train_cells}),
        },
        "supported_doses": supported,
        "models": model_entries,
    }
    return entry, arrays


def build_manifest(compounds, arrays, provenance=None, evaluation_reference=None):
    digests = {name: {"dtype": np.asarray(a).dtype.str, "shape": list(np.asarray(a).shape),
                      "sha256": array_digest(name, np.asarray(a))} for name, a in sorted(arrays.items())}
    content = {
        "bundle_format": BUNDLE_FORMAT,
        "bundle_version": BUNDLE_VERSION,
        "source_experiment": SOURCE_EXPERIMENT,
        "endpoint": "PRISM log2 fold change relative to DMSO (median of replicate wells)",
        "exposure_time": "not recorded in the source files; not modeled",
        "patient_response_inference": "unavailable",
        "dose_matching": {
            "rule": "nearest tested concentration of the same compound, accepted within the factor below",
            "max_fold_difference": DOSE_MATCH_FACTOR,
            "interpolation": "none",
            "extrapolation": "none",
            "units_accepted": sorted(UNITS_TO_MICROMOLAR),
        },
        "missing_data": {
            "gene_absent_or_value_not_finite": "expression model withheld for that request (missing_genes)",
            "cell_without_expression": "expression models withheld (missing_expression)",
            "lineage_absent": "tissue model withheld (missing_lineage)",
            "lineage_not_in_training": "tissue model returns the compound-dose median (as evaluated)",
            "compound_not_in_bundle": "all models withheld (unknown_compound)",
        },
        "compound_identity": "full Broad ID, Broad compound prefix (BRD-Xnnnnnnnn), or a full InChIKey equal to "
                             "the recorded or largest-fragment key; connectivity-only InChIKey matches are refused",
        "evaluation_plan": evaluation_plan(),
        "compounds": compounds,
        "arrays": digests,
    }
    manifest = {
        "content": content,
        "content_sha256": sha256_bytes(canonical_json(content).encode("utf-8")),
        "provenance": provenance or {},
    }
    if evaluation_reference is not None:
        manifest["evaluation_reference"] = evaluation_reference
    return manifest


def evaluation_plan():
    return {
        "primary_metric": "compound-macro cell-effect MAE: absolute error of each cell's deviation from the "
                          "(compound, tested concentration, exposure time) group mean, label versus prediction",
        "rows": "identical rows only: every model has a prediction, the label is finite, and the cell model "
                "is not flagged as overlapping the training cell lines",
        "comparisons": [f"{m} - {b}" for m, b in COMPARISONS],
        "uncertainty": "donor groups resampled with replacement (1,000 draws, seed 1904); a drawn copy of a "
                       "cell is its own cell and group means are recomputed in every draw",
        "decision_rule": "an expression model beats a baseline only if the Bonferroni-adjusted (4 comparisons) "
                         "98.75% percentile interval of the difference lies below zero",
        "secondary": ["mean within-group Spearman (averaged tied ranks; constant groups undefined)",
                      "compound-macro row MAE (assay calibration differs between screens)"],
        "blinding": "predictions are recorded and hashed before labels are released; scoring refuses labels "
                    "released before the record's timestamp or predictions whose hash differs",
    }


def write_bundle(out_dir, manifest, arrays):
    out_dir = Path(out_dir)
    manifest_path = out_dir / "manifest.json"
    if manifest_path.exists():
        current = json.loads(manifest_path.read_text(encoding="utf-8"))
        if current.get("content_sha256") == manifest["content_sha256"]:
            return {"status": "unchanged", "path": str(out_dir), "content_sha256": manifest["content_sha256"]}
        raise BundleError(f"{out_dir} already holds different content ({current.get('content_sha256')}); "
                          "a changed model needs a new bundle version")
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp = out_dir / "arrays.npz.partial"
    with open(tmp, "wb") as handle:
        np.savez(handle, **{k: np.asarray(v) for k, v in arrays.items()})
    os.replace(tmp, out_dir / "arrays.npz")
    manifest_path.write_text(json.dumps(manifest, indent=2, allow_nan=False), encoding="utf-8")
    return {"status": "written", "path": str(out_dir), "content_sha256": manifest["content_sha256"]}


# ----------------------------------------------------------------------------
# Loading
# ----------------------------------------------------------------------------
class Bundle:
    def __init__(self, path):
        self.path = Path(path)
        manifest_path = self.path / "manifest.json"
        if not manifest_path.exists():
            raise BundleError(f"No bundle manifest at {manifest_path}")
        self.manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        content = self.manifest.get("content") or {}
        if content.get("bundle_format") != BUNDLE_FORMAT:
            raise BundleError(f"Unsupported bundle format: {content.get('bundle_format')}")
        digest = sha256_bytes(canonical_json(content).encode("utf-8"))
        if digest != self.manifest.get("content_sha256"):
            raise BundleError("Manifest content does not match its recorded SHA-256")
        self.content = content
        self.content_sha256 = digest
        self.version = content["bundle_version"]
        self.arrays = {}
        with np.load(self.path / "arrays.npz", allow_pickle=False) as archive:
            names = set(archive.files)
            if names != set(content["arrays"]):
                raise BundleError("Bundle arrays differ from the manifest's array list")
            for name, meta in content["arrays"].items():
                array = np.asarray(archive[name])
                if array.dtype.str != meta["dtype"] or list(array.shape) != meta["shape"]:
                    raise BundleError(f"Array {name} has an unexpected dtype or shape")
                if array_digest(name, array) != meta["sha256"]:
                    raise BundleError(f"Array {name} does not match its recorded SHA-256")
                self.arrays[name] = array
        self.compounds = content["compounds"]
        self._index_identity()

    def _index_identity(self):
        self.by_key = {}
        self.by_connectivity = defaultdict(set)
        for position, compound in enumerate(self.compounds):
            keys = {compound["broad_id"], compound["broad_compound_prefix"], compound["inchikey"],
                    compound["inchikey_largest_fragment"]}
            for key in keys:
                if key in self.by_key and self.by_key[key] != position:
                    raise BundleError(f"Identifier {key} names two bundle compounds")
                self.by_key[key] = position
            for key in (compound["inchikey"], compound["inchikey_largest_fragment"]):
                self.by_connectivity[key[:14]].add(position)

    def resolve_compound(self, compound_id):
        """(position or None, how) for a Broad ID, Broad prefix or InChIKey."""
        text = str(compound_id).strip()
        if not text:
            return None, "compound_id_missing"
        upper = text.upper()
        if BROAD_FULL.match(upper) or BROAD_PREFIX.match(upper):
            if upper in self.by_key:
                return self.by_key[upper], "broad_id" if BROAD_FULL.match(upper) else "broad_compound_prefix"
            prefix = upper[:13]
            if BROAD_FULL.match(upper) and prefix in self.by_key:
                return self.by_key[prefix], "broad_compound_prefix_other_batch"
            return None, "not_in_bundle"
        if INCHIKEY.match(upper):
            if upper in self.by_key:
                return self.by_key[upper], "inchikey"
            if upper[:14] in self.by_connectivity:
                return None, "inchikey_connectivity_only_refused"
            return None, "not_in_bundle"
        return None, "unrecognized_identifier"

    def array(self, name):
        return self.arrays[name]

    def required_genes(self):
        """Every gene an expression model reads, with the models that read it."""
        genes = {}
        for compound in self.compounds:
            for kind in EXPRESSION_KINDS:
                for gene in compound["models"][kind]["genes"]:
                    record = genes.setdefault(gene["gene_id"], {**gene, "used_by": []})
                    record["used_by"].append(f"{compound['name']}:{kind}")
        return genes


def load_bundle(path=DEFAULT_BUNDLE):
    return Bundle(path)


# ----------------------------------------------------------------------------
# Inputs
# ----------------------------------------------------------------------------
def to_micromolar(value, unit):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None, "concentration_not_a_number"
    if not math.isfinite(number) or number <= 0:
        return None, "concentration_not_positive"
    unit = str(unit).strip()
    if unit not in UNITS_TO_MICROMOLAR:
        return None, f"unit_not_accepted:{unit or 'blank'}"
    return number * UNITS_TO_MICROMOLAR[unit], None


def match_dose(compound, concentration_uM):
    tested = [(d["dose_index"], d["tested_concentration_uM"]) for d in compound["supported_doses"]]
    distances = [abs(math.log10(concentration_uM) - math.log10(c)) for _k, c in tested]
    best = int(np.argmin(distances))
    index, value = tested[best]
    fold = 10.0 ** distances[best]
    if distances[best] <= math.log10(DOSE_MATCH_FACTOR) + 1e-12:
        return index, value, fold, None
    return None, value, fold, f"nearest_tested_{value!r}_uM_is_{fold:.3g}_fold_away"


class ExpressionTable:
    """Partner expression, keeping only the columns the bundle needs.

    Rows are cell models, the first column is ``cell_model_id`` and every other
    column is a gene header (``SYMBOL (ENTREZ)``, a bare Entrez id, or with
    ``gene_key="symbol"`` a bare symbol).
    """

    def __init__(self, path, wanted_keys, gene_key="entrez"):
        if gene_key not in ("entrez", "symbol"):
            raise BundleError("gene_key must be 'entrez' or 'symbol'")
        self.path = Path(path)
        self.gene_key = gene_key
        wanted = set(wanted_keys)
        with open(path, newline="", encoding="utf-8-sig") as handle:
            reader = csv.reader(handle)
            header = next(reader)
            if not header or header[0].strip() != "cell_model_id":
                raise BundleError("The expression file's first column must be cell_model_id")
            key_of_column = {}
            seen = Counter()
            unparsed = 0
            for position, text in enumerate(header[1:], start=1):
                symbol, entrez = parse_gene_header(text)
                key = entrez if gene_key == "entrez" else symbol
                if key is None:
                    unparsed += 1
                    continue
                seen[key] += 1
                if key in wanted:
                    key_of_column[position] = key
            duplicated = sorted(k for k in wanted if seen[k] > 1)
            if duplicated:
                raise BundleError(f"Expression headers repeat required gene key(s): {', '.join(duplicated[:10])}")
            self.n_header_genes = len(header) - 1
            self.n_headers_without_key = unparsed
            self.columns = {key: i for i, key in enumerate(sorted(set(key_of_column.values())))}
            positions = sorted(key_of_column)
            cells, values = [], []
            for row in reader:
                if not row or not row[0].strip():
                    continue
                cells.append(row[0].strip())
                vec = np.full(len(self.columns), np.nan)
                for position in positions:
                    text = row[position].strip() if position < len(row) else ""
                    try:
                        vec[self.columns[key_of_column[position]]] = float(text)
                    except ValueError:
                        pass
                values.append(vec)
        repeated = [c for c, n in Counter(cells).items() if n > 1]
        if repeated:
            raise BundleError(f"Expression rows repeat cell_model_id(s): {', '.join(repeated[:10])}")
        self.cell_row = {c: i for i, c in enumerate(cells)}
        self.matrix = np.vstack(values) if values else np.zeros((0, len(self.columns)))


def gene_key_of(gene, gene_key):
    return gene["entrez"] if gene_key == "entrez" else gene["symbol"]


def _lineage_lookup(levels):
    exact = {level: level for level in levels}
    folded = {level.casefold(): level for level in levels}
    return exact, folded


# ----------------------------------------------------------------------------
# Prediction (no labels)
# ----------------------------------------------------------------------------
def predict_requests(bundle, requests, cells, expression=None):
    """One output row per request with a prediction or a reason for each model.

    ``requests`` and ``cells`` are lists of dicts with the specified columns;
    ``expression`` is an ``ExpressionTable`` or None (baselines only).
    """
    cell_meta = {}
    for row in cells:
        cid = row["cell_model_id"]
        if not cid:
            raise BundleError("cells file has a blank cell_model_id")
        if cid in cell_meta:
            raise BundleError(f"cells file repeats cell_model_id {cid}")
        cell_meta[cid] = row
    ids = [r["request_id"] for r in requests]
    if any(not i for i in ids):
        raise BundleError("requests file has a blank request_id")
    repeated = [i for i, n in Counter(ids).items() if n > 1]
    if repeated:
        raise BundleError(f"requests file repeats request_id(s): {', '.join(repeated[:10])}")

    out = []
    batches = defaultdict(list)  # (compound position, kind) -> [(output index, dose index, concentration, cell)]
    for request in requests:
        row = {c: request.get(c, "") for c in REQUEST_COLUMNS + REQUEST_OPTIONAL}
        for kind in MODEL_KINDS:
            row[f"pred_{kind}"] = None
            row[f"status_{kind}"] = None
            row[f"detail_{kind}"] = ""
        out.append(row)

        def withhold(kinds, status, detail=""):
            for kind in kinds:
                if row[f"status_{kind}"] is None:
                    row[f"status_{kind}"] = status
                    row[f"detail_{kind}"] = detail

        position, how = bundle.resolve_compound(request["compound_id"])
        row["compound_match"] = how
        if position is None:
            withhold(MODEL_KINDS, "unknown_compound", how)
            continue
        compound = bundle.compounds[position]
        row["bundle_compound"] = compound["name"]
        row["bundle_broad_id"] = compound["broad_id"]
        row["compound_name_matches_bundle"] = request.get("compound_name", "").strip().casefold() == \
            compound["name"].casefold()
        concentration, problem = to_micromolar(request["concentration"], request["concentration_unit"])
        if problem:
            withhold(MODEL_KINDS, "invalid_concentration", problem)
            continue
        row["concentration_uM"] = concentration
        dose_index, tested, fold, problem = match_dose(compound, concentration)
        row["nearest_tested_concentration_uM"] = tested
        row["fold_from_nearest_tested"] = fold
        if problem:
            withhold(MODEL_KINDS, "unsupported_dose", problem)
            continue
        row["dose_index"] = dose_index
        row["matched_concentration_uM"] = tested
        cid = request["cell_model_id"]
        if cid not in cell_meta:
            withhold(MODEL_KINDS, "unknown_cell_model", "cell_model_id is not in the cells file")
            continue
        index = len(out) - 1
        base = float(bundle.array(compound["models"]["compound_dose_median"]["arrays"]["dose_median"])[dose_index])
        row["pred_compound_dose_median"] = base
        row["status_compound_dose_median"] = "ok"
        lineage = cell_meta[cid].get("oncotree_lineage", "").strip()
        if not lineage:
            withhold(["drug_tissue"], "missing_lineage", "oncotree_lineage is blank")
        else:
            batches[(position, "drug_tissue")].append((index, dose_index, tested, cid))
        for kind in EXPRESSION_KINDS:
            if expression is None:
                withhold([kind], "missing_expression", "no expression file was given")
            elif cid not in expression.cell_row:
                withhold([kind], "missing_expression", "cell_model_id is not in the expression file")
            else:
                batches[(position, kind)].append((index, dose_index, tested, cid))

    for (position, kind), items in batches.items():
        compound = bundle.compounds[position]
        model = compound["models"][kind]
        names = model["arrays"]
        med, mu, sd = (bundle.array(names[k]) for k in ("med", "mu", "sd"))
        col_mean, coef = bundle.array(names["col_mean"]), bundle.array(names["coef"])
        z_mu, z_sd = float(bundle.array(names["z_mu"])), float(bundle.array(names["z_sd"]))
        dose_median = bundle.array(compound["models"]["compound_dose_median"]["arrays"]["dose_median"])
        keep = []
        raw = []
        if kind == "drug_tissue":
            levels = model["lineages"]
            exact, folded = _lineage_lookup(levels)
            for item in items:
                index, _dose, _tested, cid = item
                given = cell_meta[cid]["oncotree_lineage"].strip()
                level = exact.get(given) or folded.get(given.casefold())
                out[index]["lineage_seen_in_training"] = level is not None
                raw.append([1.0 if level == lv else 0.0 for lv in levels])
                keep.append(item)
        else:
            genes = model["genes"]
            keys = [gene_key_of(g, expression.gene_key) for g in genes]
            absent = [g["gene_id"] for g, k in zip(genes, keys) if k is None or k not in expression.columns]
            for item in items:
                index = item[0]
                if absent:
                    out[index][f"status_{kind}"] = "missing_genes"
                    out[index][f"detail_{kind}"] = (f"{len(absent)} of {len(genes)} required genes absent: "
                                                    + ";".join(absent[:5]) + (";..." if len(absent) > 5 else ""))
                    continue
                vec = expression.matrix[expression.cell_row[item[3]], [expression.columns[k] for k in keys]]
                bad = [genes[i]["gene_id"] for i in np.flatnonzero(~np.isfinite(vec))]
                if bad:
                    out[index][f"status_{kind}"] = "missing_genes"
                    out[index][f"detail_{kind}"] = (f"{len(bad)} of {len(genes)} required values not finite: "
                                                    + ";".join(bad[:5]) + (";..." if len(bad) > 5 else ""))
                    continue
                raw.append(vec)
                keep.append(item)
        if not keep:
            continue
        raw = np.asarray(raw, dtype=np.float64).reshape(len(keep), -1)
        filled = np.where(np.isfinite(raw), raw, med)
        x = (filled - mu) / sd
        z = ((np.log10(np.array([it[2] for it in keep], dtype=np.float64)) - z_mu) / z_sd)[:, None]
        design = np.hstack([x, x * z])
        deviation = (design - col_mean) @ coef
        if kind == "drug_tissue":
            unseen = np.array([not out[it[0]]["lineage_seen_in_training"] for it in keep])
            deviation[unseen] = 0.0
        base = dose_median[np.array([it[1] for it in keep], dtype=np.int64)]
        prediction = base + deviation
        for i, item in enumerate(keep):
            row = out[item[0]]
            row[f"pred_{kind}"] = float(prediction[i])
            row[f"status_{kind}"] = "ok"
            if kind == "bounded_expression":
                scale = float(np.mean(np.abs(x[i])))
                row["expression_mean_abs_z"] = scale
                if scale > EXPRESSION_SCALE_WARNING:
                    row["warning"] = "expression_scale_check"
    return out


PREDICTION_COLUMNS = (REQUEST_COLUMNS + REQUEST_OPTIONAL + (
    "compound_match", "bundle_compound", "bundle_broad_id", "compound_name_matches_bundle",
    "concentration_uM", "nearest_tested_concentration_uM", "fold_from_nearest_tested", "dose_index",
    "matched_concentration_uM", "lineage_seen_in_training", "expression_mean_abs_z", "warning",
) + tuple(f"{p}_{k}" for k in MODEL_KINDS for p in ("pred", "status", "detail")))


def run_predict(bundle_path, requests_path, cells_path, expression_path, out_dir, gene_key="entrez"):
    started = time.perf_counter()
    bundle = load_bundle(bundle_path)
    requests = read_csv(requests_path, REQUEST_COLUMNS, REQUEST_OPTIONAL, "requests file")
    cells = read_csv(cells_path, CELL_COLUMNS, CELL_OPTIONAL, "cells file")
    wanted = {gene_key_of(g, gene_key) for g in bundle.required_genes().values()} - {None}
    expression = ExpressionTable(expression_path, wanted, gene_key) if expression_path else None
    rows = predict_requests(bundle, requests, cells, expression)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    predictions_path = out_dir / "predictions.csv"
    if predictions_path.exists():
        raise BundleError(f"{predictions_path} exists; predictions are write-once, choose a new directory")
    write_csv(predictions_path, rows, PREDICTION_COLUMNS)
    status_counts = {kind: dict(Counter(r[f"status_{kind}"] for r in rows)) for kind in MODEL_KINDS}
    record = {
        "record_format": RECORD_FORMAT,
        "created_utc": utc_now(),
        "bundle": {"version": bundle.version, "content_sha256": bundle.content_sha256},
        "code": {"file": "src/known_drug_bundle.py", "sha256": sha256_file(__file__), "git_commit": git_commit()},
        "inputs": {
            "requests": {"file": Path(requests_path).name, "sha256": sha256_file(requests_path), "n_rows": len(requests)},
            "cells": {"file": Path(cells_path).name, "sha256": sha256_file(cells_path), "n_rows": len(cells)},
            "expression": None if expression is None else {
                "file": Path(expression_path).name, "sha256": sha256_file(expression_path),
                "n_cells": len(expression.cell_row), "n_header_genes": expression.n_header_genes,
                "gene_key": gene_key},
        },
        "outputs": {"predictions": {"file": predictions_path.name, "sha256": sha256_file(predictions_path),
                                    "n_rows": len(rows)}},
        "status_counts": status_counts,
        "labels_read": False,
        "seconds": time.perf_counter() - started,
    }
    record["record_sha256"] = sha256_bytes(canonical_json(record).encode("utf-8"))
    (out_dir / "prediction_record.json").write_text(json.dumps(record, indent=2), encoding="utf-8")
    return record, rows


def check_metadata(bundle, requests, cells, gene_headers=None, gene_key="entrez"):
    """What a partner can learn before sharing expression values or labels."""
    cell_meta = {r["cell_model_id"]: r for r in cells}
    per_request = []
    lineages = set()
    for compound in bundle.compounds:
        lineages.update(compound["models"]["drug_tissue"]["lineages"])
    exact, folded = _lineage_lookup(sorted(lineages))
    available = None
    if gene_headers is not None:
        available = set()
        for header in gene_headers:
            symbol, entrez = parse_gene_header(header)
            key = entrez if gene_key == "entrez" else symbol
            if key is not None:
                available.add(key)
    for request in requests:
        item = {"request_id": request["request_id"]}
        position, how = bundle.resolve_compound(request["compound_id"])
        item["compound_match"] = how
        if position is None:
            item["status"] = "unknown_compound"
            per_request.append(item)
            continue
        compound = bundle.compounds[position]
        item["bundle_compound"] = compound["name"]
        concentration, problem = to_micromolar(request["concentration"], request["concentration_unit"])
        if problem:
            item["status"] = "invalid_concentration"
            item["detail"] = problem
            per_request.append(item)
            continue
        dose_index, tested, fold, problem = match_dose(compound, concentration)
        if problem:
            item.update(status="unsupported_dose", detail=problem)
            per_request.append(item)
            continue
        item["matched_concentration_uM"] = tested
        meta = cell_meta.get(request["cell_model_id"])
        if meta is None:
            item["status"] = "unknown_cell_model"
            per_request.append(item)
            continue
        given = meta.get("oncotree_lineage", "").strip()
        item["lineage_seen_in_training"] = bool(given) and (given in exact or given.casefold() in folded)
        if available is not None:
            for kind in EXPRESSION_KINDS:
                genes = compound["models"][kind]["genes"]
                missing = [g["gene_id"] for g in genes if gene_key_of(g, gene_key) not in available]
                item[f"{kind}_missing_genes"] = missing
        item["status"] = "supported"
        per_request.append(item)
    missing_cells = sorted({r["cell_model_id"] for r in requests} - set(cell_meta))
    donor_sizes = Counter(r.get("donor_group_id", "") for r in cells)
    report = {
        "bundle": {"version": bundle.version, "content_sha256": bundle.content_sha256},
        "n_requests": len(requests),
        "status_counts": dict(Counter(item["status"] for item in per_request)),
        "requests_with_unknown_cell_model": len([r for r in requests if r["cell_model_id"] in missing_cells]),
        "cells_without_donor_group": sum(1 for r in cells if not r.get("donor_group_id")),
        "n_donor_groups": len([d for d in donor_sizes if d]),
        "unseen_lineages": sorted({r["oncotree_lineage"] for r in cells if r.get("oncotree_lineage")
                                   and r["oncotree_lineage"] not in exact
                                   and r["oncotree_lineage"].casefold() not in folded}),
        "cells_overlapping_training": sum(1 for r in cells if r.get("overlaps_training_cell_lines", "").lower()
                                          in ("yes", "true", "1")),
        "gene_key": gene_key,
        "requests": per_request,
    }
    if available is not None:
        required = bundle.required_genes()
        report["required_genes_missing"] = sorted(g for g, rec in required.items()
                                                  if gene_key_of(rec, gene_key) not in available)
        report["n_required_genes"] = len(required)
    return report


# ----------------------------------------------------------------------------
# Scoring (labels only after the record exists)
# ----------------------------------------------------------------------------
def _group_starts(*columns):
    n = columns[0].size
    if n == 0:
        return np.zeros(0, dtype=np.int64)
    change = np.zeros(n - 1, dtype=bool)
    for column in columns:
        change |= np.diff(column) != 0
    return np.r_[0, np.flatnonzero(change) + 1]


def cell_effect_mae(y, pred, compound, group, cell):
    """Compound-macro mean |label deviation - predicted deviation| from the group mean.

    Duplicate rows of a cell in a group are averaged first, groups with one
    cell drop out, and cells, then groups, then compounds are averaged. This
    is the definition the known-drug test used, re-implemented here so that a
    partner can score without the training code.
    """
    y = np.asarray(y, dtype=np.float64)
    pred = np.asarray(pred, dtype=np.float64)
    compound = np.asarray(compound, dtype=np.int64)
    group = np.asarray(group, dtype=np.int64)
    cell = np.asarray(cell, dtype=np.int64)
    if y.size == 0:
        return float("nan"), 0
    order = np.lexsort((cell, group, compound))
    compound, group, cell = compound[order], group[order], cell[order]
    observed, expected = y[order], pred[order]
    starts = _group_starts(compound, group, cell)
    counts = np.diff(np.r_[starts, observed.size])
    observed = np.add.reduceat(observed, starts) / counts
    expected = np.add.reduceat(expected, starts) / counts
    compound, group = compound[starts], group[starts]
    starts = _group_starts(compound, group)
    counts = np.diff(np.r_[starts, observed.size])
    keep = counts >= 2
    if not np.any(keep):
        return float("nan"), 0
    observed_mean = np.repeat(np.add.reduceat(observed, starts) / counts, counts)
    expected_mean = np.repeat(np.add.reduceat(expected, starts) / counts, counts)
    effect = np.add.reduceat(np.abs((observed - observed_mean) - (expected - expected_mean)), starts) / counts
    group_compound = compound[starts][keep]
    effect = effect[keep]
    cstarts = _group_starts(group_compound)
    ccounts = np.diff(np.r_[cstarts, group_compound.size])
    return float((np.add.reduceat(effect, cstarts) / ccounts).mean()), int(cstarts.size)


def compound_macro_mae(y, pred, compound):
    _u, inverse = np.unique(np.asarray(compound, dtype=np.int64), return_inverse=True)
    if inverse.size == 0:
        return float("nan"), 0
    per = np.bincount(inverse, weights=np.abs(np.asarray(y) - np.asarray(pred))) / np.bincount(inverse)
    return float(per.mean()), int(per.size)


def _tolerance(x):
    scale = float(np.max(np.abs(x))) if x.size else 1.0
    return TIE_RELATIVE_TOLERANCE * max(1.0, scale)


def average_ranks(values):
    x = np.asarray(values, dtype=np.float64).ravel()
    order = np.argsort(x, kind="mergesort")
    ordered = x[order]
    new = np.r_[True, np.diff(ordered) > _tolerance(x)]
    group = np.cumsum(new) - 1
    mean_rank = np.bincount(group, weights=np.arange(1, x.size + 1, dtype=np.float64)) / np.bincount(group)
    ranks = np.empty(x.size)
    ranks[order] = mean_rank[group]
    return ranks


def spearman(a, b):
    """(rho or None, reason). Constant inputs or fewer than 3 pairs are undefined."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if a.size < 3:
        return None, "fewer_than_3_pairs"
    if float(a.max() - a.min()) <= _tolerance(a):
        return None, "constant_label"
    if float(b.max() - b.min()) <= _tolerance(b):
        return None, "constant_prediction"
    ra = average_ranks(a)
    rb = average_ranks(b)
    ra -= ra.mean()
    rb -= rb.mean()
    return float(min(1.0, max(-1.0, float(np.dot(ra, rb)) / math.sqrt(float(np.dot(ra, ra)) * float(np.dot(rb, rb)))))), None


def within_group_spearman(y, pred, compound, group):
    key = np.asarray(compound, dtype=np.int64) * 1_000_003 + np.asarray(group, dtype=np.int64)
    values, reasons = [], Counter()
    for k in np.unique(key):
        sel = key == k
        rho, reason = spearman(y[sel], pred[sel])
        if rho is None:
            reasons[reason] += 1
        else:
            values.append(rho)
    return {"mean_spearman": float(np.mean(values)) if values else None, "n_groups_defined": len(values),
            "n_groups_undefined": dict(reasons)}


def _codes(values):
    labels = sorted(set(values))
    lookup = {v: i for i, v in enumerate(labels)}
    return np.array([lookup[v] for v in values], dtype=np.int64), labels


def score_rows(pred_rows, labels, cells, n_boot=1000, seed=1904):
    """Metrics on identical rows for the four models, with donor-group resampling."""
    donor_of = {r["cell_model_id"]: r["donor_group_id"] for r in cells}
    overlapping = {r["cell_model_id"] for r in cells
                   if str(r.get("overlaps_training_cell_lines", "")).strip().lower() in ("yes", "true", "1")}
    label_of = {}
    for r in labels:
        try:
            label_of[r["request_id"]] = float(r["log2_fold_change"])
        except ValueError:
            label_of[r["request_id"]] = float("nan")
    excluded = Counter()
    rows = []
    for r in pred_rows:
        if any(r[f"status_{k}"] != "ok" for k in MODEL_KINDS):
            excluded["a_model_withheld"] += 1
            continue
        y = label_of.get(r["request_id"], float("nan"))
        if not math.isfinite(y):
            excluded["label_missing_or_not_finite"] += 1
            continue
        if not donor_of.get(r["cell_model_id"]):
            excluded["no_donor_group"] += 1
            continue
        if r["cell_model_id"] in overlapping:
            excluded["overlaps_training_cell_lines"] += 1
            continue
        rows.append((r, y))
    if not rows:
        return {"n_rows": 0, "excluded": dict(excluded)}
    y = np.array([v for _r, v in rows])
    preds = {k: np.array([float(r[f"pred_{k}"]) for r, _v in rows]) for k in MODEL_KINDS}
    compound, compound_labels = _codes([r["bundle_broad_id"] for r, _v in rows])
    group, _ = _codes([(int(r["dose_index"]), str(r["exposure_time_h"]).strip(), str(r.get("assay_batch") or ""))
                       for r, _v in rows])
    cell, _ = _codes([r["cell_model_id"] for r, _v in rows])
    donor = [donor_of[r["cell_model_id"]] for r, _v in rows]

    per_compound = {}
    for c, broad in enumerate(compound_labels):
        sel = compound == c
        per_compound[broad] = {
            "n_rows": int(sel.sum()), "n_cells": int(np.unique(cell[sel]).size),
            "metrics": {k: {
                "cell_effect_mae": cell_effect_mae(y[sel], preds[k][sel], compound[sel], group[sel], cell[sel])[0],
                "row_mae": float(np.mean(np.abs(y[sel] - preds[k][sel]))),
                "within_group_spearman": within_group_spearman(y[sel], preds[k][sel], compound[sel], group[sel]),
            } for k in MODEL_KINDS},
        }
    point = {k: {"cell_effect_mae_compound_macro": cell_effect_mae(y, preds[k], compound, group, cell)[0],
                 "row_mae_compound_macro": compound_macro_mae(y, preds[k], compound)[0]} for k in MODEL_KINDS}

    by_donor = defaultdict(list)
    for i, d in enumerate(donor):
        by_donor[d].append(i)
    donor_labels = sorted(by_donor)
    donor_rows = [np.asarray(by_donor[d], dtype=np.int64) for d in donor_labels]
    rng = np.random.default_rng(seed)
    pairs = COMPARISONS + (("drug_tissue", "compound_dose_median"),)
    draws = {f"{m}_minus_{b}": [] for m, b in pairs}
    n_cells = int(cell.max()) + 1
    for _ in range(int(n_boot)):
        picked = rng.integers(0, len(donor_rows), size=len(donor_rows))
        idx = np.concatenate([donor_rows[p] for p in picked])
        copy = np.concatenate([np.full(donor_rows[p].size, j, dtype=np.int64) for j, p in enumerate(picked)])
        key = copy * n_cells + cell[idx]
        value = {k: cell_effect_mae(y[idx], preds[k][idx], compound[idx], group[idx], key)[0] for k in MODEL_KINDS}
        for m, b in pairs:
            draws[f"{m}_minus_{b}"].append(value[m] - value[b])
    adjusted = 100.0 * 0.05 / len(COMPARISONS)
    differences = {}
    for m, b in pairs:
        arr = np.asarray(draws[f"{m}_minus_{b}"])
        arr = arr[np.isfinite(arr)]
        estimate = point[m]["cell_effect_mae_compound_macro"] - point[b]["cell_effect_mae_compound_macro"]
        entry = {"estimate": estimate, "n_finite_draws": int(arr.size)}
        if arr.size:
            entry["interval_95"] = [float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))]
            entry["interval_bonferroni"] = [float(np.percentile(arr, adjusted / 2)),
                                            float(np.percentile(arr, 100 - adjusted / 2))]
            if (m, b) in COMPARISONS:
                entry["expression_beats_baseline"] = bool(entry["interval_bonferroni"][1] < 0)
        differences[f"{m}_minus_{b}"] = entry
    return {
        "n_rows": int(y.size), "n_cells": int(np.unique(cell).size), "n_donor_groups": len(donor_labels),
        "n_compounds": len(compound_labels), "excluded": dict(excluded), "point": point,
        "differences_cell_effect_mae": differences, "per_compound": per_compound,
        "n_boot": int(n_boot), "seed": int(seed), "plan": evaluation_plan(),
    }


def run_score(prediction_dir, labels_path, cells_path, labels_released_utc, n_boot=1000, seed=1904):
    prediction_dir = Path(prediction_dir)
    record = json.loads((prediction_dir / "prediction_record.json").read_text(encoding="utf-8"))
    body = {k: v for k, v in record.items() if k != "record_sha256"}
    if sha256_bytes(canonical_json(body).encode("utf-8")) != record.get("record_sha256"):
        raise BundleError("The prediction record does not match its own SHA-256")
    predictions_path = prediction_dir / record["outputs"]["predictions"]["file"]
    if sha256_file(predictions_path) != record["outputs"]["predictions"]["sha256"]:
        raise BundleError("predictions.csv differs from the file recorded before labels were released")
    if sha256_file(cells_path) != record["inputs"]["cells"]["sha256"]:
        raise BundleError("The cells file differs from the one used for the predictions")
    released = parse_utc(labels_released_utc)
    created = parse_utc(record["created_utc"])
    if not created < released:
        raise BundleError(f"Labels released at {released.isoformat()} do not follow the prediction record "
                          f"({created.isoformat()}); the comparison would not be blinded")
    with open(predictions_path, newline="", encoding="utf-8") as handle:
        pred_rows = list(csv.DictReader(handle))
    labels = read_csv(labels_path, LABEL_COLUMNS, (), "labels file")
    cells = read_csv(cells_path, CELL_COLUMNS, CELL_OPTIONAL, "cells file")
    result = score_rows(pred_rows, labels, cells, n_boot=n_boot, seed=seed)
    result["prediction_record_sha256"] = record["record_sha256"]
    result["prediction_created_utc"] = record["created_utc"]
    result["labels_released_utc"] = released.isoformat()
    result["labels_sha256"] = sha256_file(labels_path)
    return result


# ----------------------------------------------------------------------------
# Export and the reload check
# ----------------------------------------------------------------------------
def _compound_identity(warehouse, broad_id):
    import prism_loader  # noqa: E402  (export only)
    from rdkit import Chem, RDLogger
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.*")
    connection = prism_loader.connect(warehouse)
    rows = connection.execute(
        "SELECT DISTINCT name, smiles, moa, target FROM treatment WHERE broad_id = ? AND screen_id = 'HTS002'",
        [broad_id]).fetchall()
    connection.close()
    if len(rows) != 1:
        raise BundleError(f"{broad_id}: expected one HTS002 treatment record, found {len(rows)}")
    name, smiles, moa, target = rows[0]
    canonical = {Chem.MolToSmiles(Chem.MolFromSmiles(part.strip()), isomericSmiles=True)
                 for part in str(smiles).split(", ") if part.strip()}
    if len(canonical) != 1:
        raise BundleError(f"{broad_id}: the SMILES field holds more than one structure")
    canonical = canonical.pop()
    mol = Chem.MolFromSmiles(canonical)
    parent = rdMolStandardize.LargestFragmentChooser().choose(mol)
    return {
        "name": str(name), "broad_id": broad_id, "broad_compound_prefix": broad_id[:13],
        "smiles": canonical, "inchikey": Chem.MolToInchiKey(mol),
        "inchikey_largest_fragment": Chem.MolToInchiKey(parent),
        "moa": moa, "target": target,
        "identity_source": "PRISM 19Q4 secondary treatment table (HTS002)",
    }


def _anonymous(prefix, value):
    return f"{prefix}-{sha256_bytes(f'qhl-verification:{value}'.encode('utf-8'))[:12]}"


def compare_known_drug_payloads(new, old):
    """Largest absolute difference between two known-drug metric payloads."""
    if old is None:
        return {"available": False}
    diffs = []
    old_pc = {c["broad_id"]: c for c in old["per_compound"]}
    for item in new["per_compound"]:
        ref = old_pc.get(item["broad_id"])
        if ref is None:
            return {"available": True, "match": False, "reason": f"{item['broad_id']} absent"}
        for model, values in item["metrics"].items():
            for field in ("row_mae", "cell_effect_mae"):
                diffs.append(abs(values[field] - ref["metrics"][model][field]))
    for model, values in new["pooled_panel"]["point"].items():
        for field in ("cell_effect_mae_compound_macro", "row_mae_compound_macro"):
            diffs.append(abs(values[field] - old["pooled_panel"]["point"][model][field]))
    for label, values in new["pooled_panel"]["differences_paired_donor_resampling"].items():
        ref = old["pooled_panel"]["differences_paired_donor_resampling"][label]["cell_effect_mae"]
        for field in ("estimate", "percentile_2_5", "percentile_97_5"):
            diffs.append(abs(values["cell_effect_mae"][field] - ref[field]))
    return {"available": True, "n_values_compared": len(diffs), "max_abs_difference": float(max(diffs)),
            "match": bool(max(diffs) == 0.0)}


def export_bundle(out_dir=DEFAULT_BUNDLE, warehouse=None, seed=1904, verification_dir=VERIFICATION_DIR):
    """Refit through ``known_drug_test`` and save the bundle plus verification inputs."""
    started = time.perf_counter()
    import donor_signal_diagnostic as dsd  # noqa: E402  (needs the warehouse)
    import prism_loader  # noqa: E402

    warehouse = warehouse or prism_loader.DEFAULT_WAREHOUSE
    payload = dsd.known_drug_test(warehouse=warehouse, seed=seed, keep_fitted=True)
    ctx = payload.pop("_fitted")
    existing = json.loads(EXISTING_EVALUATION.read_text(encoding="utf-8")) if EXISTING_EVALUATION.exists() else None
    agreement = compare_known_drug_payloads(payload, existing)
    data, frame = ctx["data"], ctx["frame"]
    compounds, arrays = [], {}
    for index, item in enumerate(ctx["compounds"]):
        identity = _compound_identity(warehouse, item["broad_id"])
        entry, entry_arrays = compound_entry_from_fitted(index, identity, item, data, frame["gene_ids"],
                                                         ctx["donor_of_cell"])
        compounds.append(entry)
        arrays.update(entry_arrays)
    provenance = {
        "created_utc": utc_now(),
        "git_commit": git_commit(),
        "split_manifest_sha256": ctx["partition"]["manifest_sha256"],
        "sources": plain(frame.get("sources")),
        "excluded_panel_members": [{k: m.get(k) for k in ("name", "broad_id", "status", "reason")}
                                   for m in payload["panel_members"] if m["status"] != "eligible"],
        "fit": "train partition only; settings selected by inner donor-grouped folds of training donors",
        "weights_location": "local only (.data-cache, gitignored)",
    }
    reference = {"existing_evaluation_file": str(EXISTING_EVALUATION.relative_to(ROOT)),
                 "refit_metrics_vs_existing_evaluation": agreement}
    manifest = build_manifest(compounds, arrays, provenance, reference)
    written = write_bundle(out_dir, manifest, arrays)

    # verification inputs in the partner format: anonymized ids, no labels in the request files
    verification_dir = Path(verification_dir)
    verification_dir.mkdir(parents=True, exist_ok=True)
    tissue = data["cell_tissue"]
    donor_of_cell = ctx["donor_of_cell"]
    requests, labels, reference_rows, identity_key = [], [], [], {}
    cells_used = []
    for entry, item in zip(compounds, ctx["compounds"]):
        for j, r in enumerate(item["scored_rows"]):
            c = int(data["cell_index"][r])
            depmap_id = frame["cell_labels"][c]
            cid = _anonymous("cm", depmap_id)
            if cid not in identity_key:
                identity_key[cid] = depmap_id
                cells_used.append(c)
            rid = f"kd-{len(requests) + 1:06d}"
            requests.append({"request_id": rid, "cell_model_id": cid, "compound_name": entry["name"],
                             "compound_id": entry["inchikey"], "concentration": float(data["doses"][r]),
                             "concentration_unit": "uM", "exposure_time_h": "unknown"})
            labels.append({"request_id": rid, "log2_fold_change": float(data["responses"][r])})
            reference_rows.append({"request_id": rid, **{f"pred_{k}": float(item["predictions"][k][j])
                                                          for k in MODEL_KINDS}})
    cells_rows = [{"cell_model_id": _anonymous("cm", frame["cell_labels"][c]),
                   "donor_group_id": _anonymous("dg", donor_of_cell[c]),
                   "oncotree_lineage": str(tissue[c]),
                   "overlaps_training_cell_lines": "no"} for c in cells_used]
    write_csv(verification_dir / "requests.csv", requests, REQUEST_COLUMNS)
    write_csv(verification_dir / "cells.csv", cells_rows, CELL_COLUMNS + CELL_OPTIONAL)
    write_csv(verification_dir / "labels.csv", labels, LABEL_COLUMNS)
    write_csv(verification_dir / "reference_predictions.csv", reference_rows,
              ("request_id",) + tuple(f"pred_{k}" for k in MODEL_KINDS))
    write_csv(verification_dir / "identity_key.csv",
              [{"cell_model_id": k, "depmap_id": v} for k, v in sorted(identity_key.items())],
              ("cell_model_id", "depmap_id"))
    with open(verification_dir / "expression.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["cell_model_id"] + list(frame["gene_ids"]))
        for c in cells_used:
            writer.writerow([_anonymous("cm", frame["cell_labels"][c])]
                            + [repr(float(v)) for v in data["matrix"][c]])
    summary = {
        "bundle": written,
        "n_compounds": len(compounds),
        "refit_metrics_vs_existing_evaluation": agreement,
        "verification_inputs": {"dir": str(verification_dir), "n_requests": len(requests),
                                "n_cells": len(cells_rows), "n_genes": len(frame["gene_ids"])},
        "seconds": time.perf_counter() - started,
    }
    (verification_dir / "export_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def verify_reload(bundle_path=DEFAULT_BUNDLE, verification_dir=VERIFICATION_DIR, tolerance=1e-12):
    """Reload the bundle, predict from label-free files, and compare with the evaluation.

    Runs in whatever process calls it; the CLI ``verify`` is a fresh process
    that never imports the training code.
    """
    started = time.perf_counter()
    verification_dir = Path(verification_dir)
    out_dir = verification_dir / f"reload-{dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')}"
    record, rows = run_predict(bundle_path, verification_dir / "requests.csv", verification_dir / "cells.csv",
                               verification_dir / "expression.csv", out_dir)
    with open(verification_dir / "reference_predictions.csv", newline="", encoding="utf-8") as handle:
        reference = {r["request_id"]: r for r in csv.DictReader(handle)}
    comparison = {}
    for kind in MODEL_KINDS:
        diffs, exact, not_ok = [], 0, 0
        for row in rows:
            if row[f"status_{kind}"] != "ok":
                not_ok += 1
                continue
            ref = float(reference[row["request_id"]][f"pred_{kind}"])
            diffs.append(abs(row[f"pred_{kind}"] - ref))
            exact += int(row[f"pred_{kind}"] == ref)
        comparison[kind] = {"n_rows": len(rows), "n_withheld": not_ok, "n_bitwise_equal": exact,
                            "max_abs_difference": float(max(diffs)) if diffs else None}
    labels = read_csv(verification_dir / "labels.csv", LABEL_COLUMNS, (), "labels file")
    cells = read_csv(verification_dir / "cells.csv", CELL_COLUMNS, CELL_OPTIONAL, "cells file")
    as_text = [{k: _fmt(v) for k, v in r.items()} for r in rows]
    scored = score_rows(as_text, labels, cells, n_boot=0)
    metric_check = {"available": False}
    if EXISTING_EVALUATION.exists():
        existing = json.loads(EXISTING_EVALUATION.read_text(encoding="utf-8"))
        diffs = []
        for item in existing["per_compound"]:
            mine = scored["per_compound"][item["broad_id"]]["metrics"]
            for kind in MODEL_KINDS:
                diffs.append(abs(mine[kind]["cell_effect_mae"] - item["metrics"][kind]["cell_effect_mae"]))
                diffs.append(abs(mine[kind]["row_mae"] - item["metrics"][kind]["row_mae"]))
                theirs = item["metrics"][kind]["within_dose_spearman"]["mean_spearman"]
                ours = mine[kind]["within_group_spearman"]["mean_spearman"]
                if theirs is None or ours is None:
                    diffs.append(0.0 if theirs is None and ours is None else float("inf"))
                else:
                    diffs.append(abs(ours - theirs))
        for kind in MODEL_KINDS:
            ref = existing["pooled_panel"]["point"][kind]
            for field in ("cell_effect_mae_compound_macro", "row_mae_compound_macro"):
                diffs.append(abs(scored["point"][kind][field] - ref[field]))
        metric_check = {"available": True, "file": str(EXISTING_EVALUATION.relative_to(ROOT)),
                        "n_values_compared": len(diffs), "max_abs_difference": float(max(diffs)),
                        "pooled_cell_effect_mae": {k: scored["point"][k]["cell_effect_mae_compound_macro"]
                                                   for k in MODEL_KINDS}}
    prediction_ok = all(c["n_withheld"] == 0 and c["max_abs_difference"] is not None
                        and c["max_abs_difference"] <= tolerance for c in comparison.values())
    metrics_ok = metric_check.get("available") and metric_check["max_abs_difference"] <= tolerance
    report = {
        "check": "reloaded bundle reproduces the known-drug evaluation predictions",
        "process_id": os.getpid(),
        "training_code_imported": any(name in sys.modules for name in
                                      ("donor_signal_diagnostic", "interaction_network", "response_model")),
        "bundle": record["bundle"],
        "prediction_record_sha256": record["record_sha256"],
        "prediction_dir": str(out_dir),
        "tolerance": tolerance,
        "predictions": comparison,
        "metrics_vs_existing_evaluation": metric_check,
        "passed": bool(prediction_ok and metrics_ok),
        "seconds": time.perf_counter() - started,
    }
    (verification_dir / "reload_check.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def describe(bundle):
    out = {"bundle_version": bundle.version, "content_sha256": bundle.content_sha256, "compounds": []}
    for compound in bundle.compounds:
        out["compounds"].append({
            "name": compound["name"], "broad_id": compound["broad_id"], "inchikey": compound["inchikey"],
            "tested_concentrations_uM": [d["tested_concentration_uM"] for d in compound["supported_doses"]],
            "training": compound["training"],
            "models": {k: {"selected_alpha": m.get("selected_alpha"),
                           "n_genes": len(m.get("genes", [])) or None,
                           "n_lineages": len(m.get("lineages", [])) or None}
                       for k, m in compound["models"].items()},
        })
    out["n_required_genes"] = len(bundle.required_genes())
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("export")
    p.add_argument("--bundle", default=str(DEFAULT_BUNDLE))
    p.add_argument("--warehouse", default=None)
    p = sub.add_parser("verify")
    p.add_argument("--bundle", default=str(DEFAULT_BUNDLE))
    p.add_argument("--verification-dir", default=str(VERIFICATION_DIR))
    p = sub.add_parser("describe")
    p.add_argument("--bundle", default=str(DEFAULT_BUNDLE))
    p = sub.add_parser("check")
    p.add_argument("--bundle", default=str(DEFAULT_BUNDLE))
    p.add_argument("--requests", required=True)
    p.add_argument("--cells", required=True)
    p.add_argument("--genes", help="gene identifiers, one per line (no expression values)")
    p.add_argument("--gene-key", choices=("entrez", "symbol"), default="entrez")
    p.add_argument("--out")
    p = sub.add_parser("predict")
    p.add_argument("--bundle", default=str(DEFAULT_BUNDLE))
    p.add_argument("--requests", required=True)
    p.add_argument("--cells", required=True)
    p.add_argument("--expression")
    p.add_argument("--gene-key", choices=("entrez", "symbol"), default="entrez")
    p.add_argument("--out", required=True)
    p = sub.add_parser("score")
    p.add_argument("--predictions", required=True, help="directory written by predict")
    p.add_argument("--labels", required=True)
    p.add_argument("--cells", required=True)
    p.add_argument("--labels-released-utc", required=True)
    p.add_argument("--n-boot", type=int, default=1000)
    p.add_argument("--out")
    args = parser.parse_args(argv)
    try:
        if args.command == "export":
            result = export_bundle(args.bundle, args.warehouse)
        elif args.command == "verify":
            result = verify_reload(args.bundle, args.verification_dir)
        elif args.command == "describe":
            result = describe(load_bundle(args.bundle))
        elif args.command == "check":
            bundle = load_bundle(args.bundle)
            requests = read_csv(args.requests, REQUEST_COLUMNS, REQUEST_OPTIONAL, "requests file")
            cells = read_csv(args.cells, CELL_COLUMNS, CELL_OPTIONAL, "cells file")
            genes = None
            if args.genes:
                genes = [line.strip() for line in Path(args.genes).read_text(encoding="utf-8").splitlines()
                         if line.strip()]
            result = check_metadata(bundle, requests, cells, genes, args.gene_key)
            if args.out:
                Path(args.out).write_text(json.dumps(result, indent=2), encoding="utf-8")
        elif args.command == "predict":
            record, _rows = run_predict(args.bundle, args.requests, args.cells, args.expression, args.out,
                                        args.gene_key)
            result = record
        else:
            result = run_score(args.predictions, args.labels, args.cells, args.labels_released_utc, args.n_boot)
            if args.out:
                Path(args.out).write_text(json.dumps(result, indent=2), encoding="utf-8")
    except BundleError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2))
    if args.command == "verify" and not result["passed"]:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
