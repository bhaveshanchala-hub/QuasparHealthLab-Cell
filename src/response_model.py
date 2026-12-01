"""Compare PRISM viability predictors on held-out scaffolds and donor groups.

The frozen baseline is checkpoint qhl-prism-hts002-0.1.0a1: the cell-model
catalog shipped with that preview. Eligible lines are the catalog's paired
DepMap IDs. Pretreatment expression is DepMap 24Q4 protein-coding
log2(TPM+1), matched by DepMap ID. Development responses are HTS002 only.
Cell-line holdout follows the catalog donor group, so two lines from one
donor stay together. The primary screen is reserved until those parameters
are written, then scored once.

Gene medians, gene selection, and principal components use development cell
lines. Feature means, feature scales, the per-dose median, and both linear
models use fit rows only.
"""

import argparse
import csv
import json
import math
import sys
import warnings
from pathlib import Path

import duckdb
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

import prism_loader


RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CATALOG_DIR = ROOT / "catalog"
DEPMAP_CACHE = ROOT / ".data-cache" / "depmap-24q4"
PRIMARY_CACHE = ROOT / ".data-cache" / "prism-primary-19q4"
MODEL_CACHE = ROOT / ".data-cache" / "models"
SECONDARY_ASSAY = prism_loader.PRISM_ASSAY_ID
PRIMARY_ASSAY = "prism_repurposing_primary_19q4"
CHECKPOINT_ID = "qhl-prism-hts002-0.1.0a1"
HTS_SCREEN = "HTS002"

DEPMAP_DOI = "10.25452/figshare.plus.27993248.v1"
DEPMAP_FILE = {
    "name": "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
    "file_id": 51065489,
    "md5": "71794802b750ce77c422dad0720a40af",
    "size": 506628654,
}
DEPMAP_CITATION = (
    "Broad DepMap (2024). DepMap 24Q4 Public, version 1. figshare+. Dataset. "
    "https://doi.org/10.25452/figshare.plus.27993248.v1"
)

PRIMARY_FILES = (
    {
        "role": "readme",
        "name": "primary-screen-readme.txt",
        "file_id": 20237700,
        "md5": "0cb01777a60e7bacee187d85159d279e",
        "size": 5919,
    },
    {
        "role": "cell_line",
        "name": "primary-screen-cell-line-info.csv",
        "file_id": 20237718,
        "md5": "580b9f0b5118d44f473ffa4efac7e0c2",
        "size": 46849,
    },
    {
        "role": "treatment",
        "name": "primary-screen-replicate-collapsed-treatment-info.csv",
        "file_id": 20237715,
        "md5": "ec1da11ef0710944269cdd783b5bd341",
        "size": 1185606,
    },
    {
        "role": "logfold_change",
        "name": "primary-screen-replicate-collapsed-logfold-change.csv",
        "file_id": 20237709,
        "md5": "47ee90bbca457ed07c238f1803018033",
        "size": 41254209,
    },
)

# The secondary-screen README describes an 8-step 4-fold series from 10 uM.
# Bin membership is a function of the published dose alone.
NOMINAL_DOSES = tuple(10.0 / (4.0 ** step) for step in range(8))
NOMINAL_LOGS = tuple(math.log10(dose) for dose in NOMINAL_DOSES)
MAX_LOG_DISTANCE = math.log10(2.0)

SLICE_NAMES = ("unseen_scaffold", "unseen_cell", "unseen_both")
MODEL_NAMES = ("dose_median", "structure", "structure_expression")


class Config:
    """Pre-specified settings. Evaluation slices do not choose these values."""

    def __init__(self, **overrides):
        self.n_bits = 512
        self.radius = 2
        self.n_components = 32
        self.gene_keep = 1024
        self.alpha = 1.0
        self.test_fraction = 0.30
        self.calibration_fraction = 0.20
        self.tanimoto_min = 0.30
        self.cell_distance_quantile = 0.95
        self.min_bin_count = 30
        self.conformal_level = 0.90
        self.seed = 1904
        self.chunk = 16384
        for key, value in overrides.items():
            if not hasattr(self, key):
                raise TypeError(f"Unknown setting {key}")
            setattr(self, key, value)

    def as_dict(self):
        return {
            key: getattr(self, key)
            for key in (
                "n_bits", "radius", "n_components", "gene_keep", "alpha",
                "test_fraction", "calibration_fraction", "tanimoto_min",
                "cell_distance_quantile", "min_bin_count", "conformal_level",
                "seed", "chunk",
            )
        }


class ExpressionPreprocessor:
    """Median impute, variance filter, and PCA fit on one cell-line set."""

    def __init__(self, gene_index, median, mean, components):
        self.gene_index = np.asarray(gene_index, dtype=np.int64)
        self.median = np.asarray(median, dtype=np.float64)
        self.mean = np.asarray(mean, dtype=np.float64)
        self.components = np.asarray(components, dtype=np.float64)

    @classmethod
    def fit(cls, matrix, gene_keep, n_components):
        rows = np.asarray(matrix, dtype=np.float64)
        if rows.ndim != 2 or rows.shape[0] < 2:
            raise ValueError("Expression preprocessing needs at least two cell lines")
        with np.errstate(invalid="ignore"):
            median = np.nanmedian(rows, axis=0)
        usable = np.isfinite(median)
        imputed = np.where(np.isfinite(rows), rows, median)
        variance = np.zeros(rows.shape[1], dtype=np.float64)
        variance[usable] = imputed[:, usable].var(axis=0)
        selectable = np.flatnonzero(usable & (variance > 0))
        if selectable.size == 0:
            raise ValueError("No gene has positive variance on the development cell lines")
        order = selectable[np.argsort(-variance[selectable], kind="mergesort")]
        chosen = order[: min(gene_keep, order.size)]
        centered = imputed[:, chosen] - imputed[:, chosen].mean(axis=0)
        _u, _s, vt = np.linalg.svd(centered, full_matrices=False)
        rank = min(n_components, centered.shape[0] - 1, centered.shape[1])
        if rank < 1:
            raise ValueError("Expression preprocessing produced no component")
        components = vt[:rank].T
        mean = imputed[:, chosen].mean(axis=0)
        return cls(chosen, median[chosen], mean, components)

    def transform(self, matrix):
        rows = np.asarray(matrix, dtype=np.float64)
        selected = rows[:, self.gene_index]
        filled = np.where(np.isfinite(selected), selected, self.median)
        return (filled - self.mean) @ self.components


class LinearModel:
    def __init__(self, coef, mean, std, half_width, uses_expression):
        self.coef = np.asarray(coef, dtype=np.float64)
        self.mean = np.asarray(mean, dtype=np.float64)
        self.std = np.asarray(std, dtype=np.float64)
        self.half_width = float(half_width)
        self.uses_expression = bool(uses_expression)

    def predict_raw(self, raw):
        scaled = (np.asarray(raw, dtype=np.float64) - self.mean) / self.std
        design = np.concatenate(
            [np.ones((scaled.shape[0], 1), dtype=np.float64), scaled],
            axis=1,
        )
        return design @ self.coef


class DoseMedianModel:
    def __init__(self, medians, counts, half_width, min_count):
        self.medians = {int(key): float(value) for key, value in medians.items()}
        self.counts = {int(key): int(value) for key, value in counts.items()}
        self.half_width = float(half_width)
        self.min_count = int(min_count)

    def predict(self, codes):
        codes = np.asarray(codes, dtype=np.int64)
        pred = np.full(codes.shape, np.nan, dtype=np.float64)
        abstain = np.ones(codes.shape, dtype=bool)
        if codes.size == 0 or not self.medians:
            return pred, abstain
        keys = np.array(sorted(self.medians), dtype=np.int64)
        medians = np.array([self.medians[int(key)] for key in keys], dtype=np.float64)
        counts = np.array([self.counts.get(int(key), 0) for key in keys], dtype=np.int64)
        positions = np.searchsorted(keys, codes)
        in_range = positions < keys.size
        matched = np.zeros(codes.shape, dtype=bool)
        matched[in_range] = keys[positions[in_range]] == codes[in_range]
        pred[matched] = medians[positions[matched]]
        abstain[matched] = counts[positions[matched]] < self.min_count
        return pred, abstain


class FrozenModels:
    def __init__(self, config, development_scaffolds, development_cells, preprocessor,
                 structure, expression, dose, reference_fp, reference_cells,
                 reference_coords, reference_neighbor, cell_threshold):
        self.config = config
        self.development_scaffolds = set(development_scaffolds)
        self.development_cells = set(development_cells)
        self.preprocessor = preprocessor
        self.structure = structure
        self.expression = expression
        self.dose = dose
        self.reference_fp = np.asarray(reference_fp, dtype=np.float64)
        self.reference_cells = list(reference_cells)
        self.reference_coords = np.asarray(reference_coords, dtype=np.float64)
        self.reference_neighbor = np.asarray(reference_neighbor, dtype=np.float64)
        self.cell_threshold = float(cell_threshold)


def structure_from_smiles(smiles, n_bits, radius):
    """Return one scaffold and fingerprint, or None when the field is unusable.

    Repeated copies of one structure stay. Distinct structures in one field
    stay unresolved instead of being collapsed to a single string.
    """
    if smiles is None:
        return None
    parts = [part.strip() for part in str(smiles).split(", ") if part.strip()]
    if not parts:
        return None
    canonical = []
    mol = None
    for part in parts:
        parsed = Chem.MolFromSmiles(part)
        if parsed is None:
            return None
        canonical.append(Chem.MolToSmiles(parsed, isomericSmiles=True))
        mol = parsed
    if len(set(canonical)) != 1:
        return None
    mol = Chem.MolFromSmiles(canonical[0])
    if mol is None:
        return None
    scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
    if not scaffold:
        scaffold = "acyclic"
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
    fingerprint = np.asarray(generator.GetFingerprintAsNumPy(mol), dtype=np.float64)
    return {
        "scaffold": scaffold,
        "fingerprint": fingerprint,
        "canonical": canonical[0],
    }


def build_structure_library(records, n_bits, radius):
    """Parse one SMILES field per broad id. Conflicting rows raise."""
    grouped = {}
    for broad_id, smiles in records:
        grouped.setdefault(broad_id, set()).add("" if smiles is None else str(smiles))
    library = {}
    rejected = {}
    for broad_id, fields in grouped.items():
        if len(fields) != 1:
            raise ValueError(f"{broad_id} has more than one SMILES field")
        parsed = structure_from_smiles(next(iter(fields)), n_bits, radius)
        if parsed is None:
            rejected[broad_id] = "ambiguous_or_unparseable"
        else:
            library[broad_id] = parsed
    return library, rejected


def holdout_ids(ids, seed, test_fraction):
    labels = sorted(set(ids))
    if len(labels) < 3:
        raise ValueError("A split needs at least three ids")
    generator = np.random.default_rng(seed)
    order = generator.permutation(len(labels))
    n_test = max(1, int(round(len(labels) * test_fraction)))
    n_test = min(n_test, len(labels) - 2)
    shuffled = [labels[index] for index in order]
    return set(shuffled[n_test:]), set(shuffled[:n_test])


def dose_codes(doses):
    """Map each positive dose to a nominal step, or a negative off-grid code."""
    values = np.asarray(doses, dtype=np.float64)
    if np.any(~np.isfinite(values) | (values <= 0)):
        raise ValueError("Dose codes require finite positive concentrations")
    log_dose = np.log10(values)
    distance = np.abs(log_dose[:, None] - np.asarray(NOMINAL_LOGS)[None, :])
    nearest = distance.argmin(axis=1)
    nearest_distance = distance[np.arange(values.size), nearest]
    codes = nearest.astype(np.int64)
    off_grid = nearest_distance > (MAX_LOG_DISTANCE - 1e-12)
    off_codes = -1 - np.rint(log_dose * 1000.0).astype(np.int64)
    codes[off_grid] = off_codes[off_grid]
    return codes


def conformal_quantile(abs_residual, level):
    residuals = np.sort(np.asarray(abs_residual, dtype=np.float64))
    if residuals.size == 0 or not np.all(np.isfinite(residuals)):
        raise ValueError("Calibration residuals must be finite and non-empty")
    rank = math.ceil((residuals.size + 1) * level)
    if rank < 1:
        rank = 1
    if rank > residuals.size:
        return float(residuals[-1])
    return float(residuals[rank - 1])


def max_tanimoto(query, reference):
    query = np.asarray(query, dtype=np.float64)
    reference = np.asarray(reference, dtype=np.float64)
    intersection = query @ reference.T
    query_sum = query.sum(axis=1, keepdims=True)
    reference_sum = reference.sum(axis=1)
    union = query_sum + reference_sum - intersection
    similarity = np.zeros_like(intersection)
    positive = union > 0
    similarity[positive] = intersection[positive] / union[positive]
    both_empty = (query_sum == 0) & (reference_sum == 0)
    similarity[both_empty] = 1.0
    return similarity.max(axis=1)


def nearest_distances(query, reference, exclude_self):
    query = np.asarray(query, dtype=np.float64)
    reference = np.asarray(reference, dtype=np.float64)
    if reference.shape[0] == 0 or query.shape[1] == 0:
        raise ValueError("Distance requires reference cells and components")
    query_sq = np.sum(query * query, axis=1, keepdims=True)
    reference_sq = np.sum(reference * reference, axis=1)
    squared = query_sq + reference_sq - 2.0 * query @ reference.T
    np.maximum(squared, 0, out=squared)
    if exclude_self:
        if query.shape != reference.shape or not np.allclose(query, reference):
            raise ValueError("Self-exclusion requires identical coordinates")
        np.fill_diagonal(squared, np.inf)
    return np.sqrt(squared.min(axis=1))


def fit_dose_median(codes, y):
    order = np.argsort(codes, kind="mergesort")
    ordered_codes = np.asarray(codes, dtype=np.int64)[order]
    ordered_y = np.asarray(y, dtype=np.float64)[order]
    if ordered_codes.size == 0:
        return {}, {}
    breaks = np.flatnonzero(np.diff(ordered_codes)) + 1
    starts = np.r_[0, breaks]
    ends = np.r_[breaks, ordered_codes.size]
    medians = {}
    counts = {}
    for start, end in zip(starts, ends):
        key = int(ordered_codes[start])
        medians[key] = float(np.median(ordered_y[start:end]))
        counts[key] = int(end - start)
    return medians, counts


def fit_linear(raw_fn, indices, y, alpha, chunk):
    indices = np.asarray(indices, dtype=np.int64)
    if indices.size == 0:
        raise ValueError("The linear model has no fit rows")
    if indices.size > 100000:
        print(f"Fitting a linear model on {indices.size} rows", file=sys.stderr)
    probe = raw_fn(indices[:1])
    width = probe.shape[1]
    total = np.zeros(width, dtype=np.float64)
    squares = np.zeros(width, dtype=np.float64)
    seen = 0
    for start in range(0, indices.size, chunk):
        block = indices[start:start + chunk]
        raw = raw_fn(block)
        total += raw.sum(axis=0)
        squares += np.square(raw).sum(axis=0)
        seen += block.size
    mean = total / seen
    variance = squares / seen - np.square(mean)
    std = np.sqrt(np.maximum(variance, 0))
    std[std < 1e-8] = 1.0
    gram = np.zeros((width + 1, width + 1), dtype=np.float64)
    target = np.zeros(width + 1, dtype=np.float64)
    responses = np.asarray(y, dtype=np.float64)
    for start in range(0, indices.size, chunk):
        block = indices[start:start + chunk]
        scaled = (raw_fn(block) - mean) / std
        design = np.concatenate(
            [np.ones((block.size, 1), dtype=np.float64), scaled],
            axis=1,
        )
        gram += design.T @ design
        target += design.T @ responses[block]
    penalty = np.full(width + 1, alpha * seen, dtype=np.float64)
    penalty[0] = 0.0
    gram[np.arange(width + 1), np.arange(width + 1)] += penalty
    try:
        coef = np.linalg.solve(gram, target)
    except np.linalg.LinAlgError:
        coef = np.linalg.lstsq(gram, target, rcond=None)[0]
    return coef, mean, std


def predict_linear(model, raw_fn, n_rows, chunk):
    predicted = np.empty(n_rows, dtype=np.float64)
    for start in range(0, n_rows, chunk):
        block = np.arange(start, min(start + chunk, n_rows))
        predicted[block] = model.predict_raw(raw_fn(block))
    return predicted


def metric_block(y, predicted, abstain, half_width):
    y = np.asarray(y, dtype=np.float64)
    predicted = np.asarray(predicted, dtype=np.float64)
    abstain = np.asarray(abstain, dtype=bool)
    n_rows = int(y.size)
    finite = np.isfinite(predicted) & np.isfinite(y)
    error = np.full(n_rows, np.nan, dtype=np.float64)
    error[finite] = np.abs(y[finite] - predicted[finite])
    covered = np.zeros(n_rows, dtype=bool)
    covered[finite] = error[finite] <= half_width
    answered = finite & ~abstain

    def average(mask, values):
        if int(mask.sum()) == 0:
            return None
        return float(np.mean(values[mask]))

    def root_mean_square(mask):
        if int(mask.sum()) == 0:
            return None
        delta = y[mask] - predicted[mask]
        return float(np.sqrt(np.mean(np.square(delta))))

    return {
        "n": n_rows,
        "n_predicted": int(finite.sum()),
        "n_abstain": int(abstain.sum()),
        "abstain_rate": None if n_rows == 0 else float(abstain.mean()),
        "mae": average(finite, error),
        "rmse": root_mean_square(finite),
        "coverage_90": average(finite, covered.astype(np.float64)),
        "n_answered": int(answered.sum()),
        "mae_answered": average(answered, error),
        "rmse_answered": root_mean_square(answered),
        "coverage_90_answered": (
            float(covered[answered].mean()) if answered.any() else None
        ),
    }


def _slice_masks(cell_labels, scaffolds, cell_index, compound_index, development_cells,
                 development_scaffolds):
    cell_seen = np.array([label in development_cells for label in cell_labels], dtype=bool)
    scaffold_seen = np.array(
        [label in development_scaffolds for label in scaffolds],
        dtype=bool,
    )
    row_cell = cell_seen[np.asarray(cell_index)]
    row_scaffold = scaffold_seen[np.asarray(compound_index)]
    return {
        "unseen_scaffold": (~row_scaffold) & row_cell,
        "unseen_cell": row_scaffold & (~row_cell),
        "unseen_both": (~row_scaffold) & (~row_cell),
    }


def compare(cell_index, compound_index, cell_labels, compound_labels, scaffolds,
            fingerprints, doses, responses, expression_ids, expression, config=None,
            donor_groups=None):
    """Fit on development rows and score the three held-out slices.

    ``scaffolds`` and ``fingerprints`` align with ``compound_labels``.
    ``expression`` aligns with ``expression_ids``. ``donor_groups`` aligns
    with ``cell_labels``. Lines that share a group are held out together.
    """
    config = config or Config()
    cell_index = np.asarray(cell_index, dtype=np.int64)
    compound_index = np.asarray(compound_index, dtype=np.int64)
    doses = np.asarray(doses, dtype=np.float64)
    responses = np.asarray(responses, dtype=np.float64)
    fingerprints = np.asarray(fingerprints, dtype=np.float64)
    n_rows = int(responses.size)
    if not (cell_index.shape == compound_index.shape == doses.shape == (n_rows,)):
        raise ValueError("Observation arrays have different lengths")
    if fingerprints.shape != (len(compound_labels), config.n_bits):
        raise ValueError("Fingerprint matrix does not match the compound list")
    if len(scaffolds) != len(compound_labels):
        raise ValueError("Scaffold list does not match the compound list")
    if not np.all(np.isfinite(responses)) or not np.all(np.isfinite(doses) & (doses > 0)):
        raise ValueError("Responses and doses must be finite, and doses must be positive")
    if cell_index.min() < 0 or cell_index.max() >= len(cell_labels):
        raise ValueError("Cell index is outside the cell list")
    if compound_index.min() < 0 or compound_index.max() >= len(compound_labels):
        raise ValueError("Compound index is outside the compound list")

    expression_index = {label: index for index, label in enumerate(expression_ids)}
    missing = [label for label in cell_labels if label not in expression_index]
    if missing:
        raise ValueError(f"Cell lines without expression: {missing[:3]}")
    expression_rows = np.array([expression_index[label] for label in cell_labels], dtype=np.int64)

    if donor_groups is None:
        donor_groups = list(cell_labels)
    if len(donor_groups) != len(cell_labels):
        raise ValueError("Donor groups do not match the cell list")
    development_scaffolds, test_scaffolds = holdout_ids(
        scaffolds, config.seed, config.test_fraction
    )
    development_groups, test_groups = holdout_ids(
        donor_groups, config.seed + 1, config.test_fraction
    )
    development_cells = {
        label for label, group in zip(cell_labels, donor_groups)
        if group in development_groups
    }
    test_cells = {
        label for label, group in zip(cell_labels, donor_groups)
        if group in test_groups
    }
    if len(development_cells) < 2 or len(development_scaffolds) < 2:
        raise ValueError("Development split is too small")

    cell_seen = np.array([label in development_cells for label in cell_labels], dtype=bool)
    scaffold_seen = np.array(
        [label in development_scaffolds for label in scaffolds],
        dtype=bool,
    )
    development_row = cell_seen[cell_index] & scaffold_seen[compound_index]
    development_positions = np.flatnonzero(development_row)
    if development_positions.size < 5:
        raise ValueError("Development rows are too few to fit and calibrate")
    generator = np.random.default_rng(config.seed + 2)
    n_calibration = max(1, int(round(development_positions.size * config.calibration_fraction)))
    n_calibration = min(n_calibration, development_positions.size - 1)
    draw = generator.permutation(development_positions.size)
    calibration_idx = np.sort(development_positions[draw[:n_calibration]])
    fit_idx = np.sort(development_positions[draw[n_calibration:]])

    development_cell_positions = np.flatnonzero(cell_seen)
    reference_cells = [cell_labels[int(position)] for position in development_cell_positions]
    preprocessor = ExpressionPreprocessor.fit(
        expression[expression_rows[development_cell_positions]],
        config.gene_keep,
        config.n_components,
    )
    scores = preprocessor.transform(expression[expression_rows])
    reference_coords = scores[development_cell_positions]
    neighbor = nearest_distances(reference_coords, reference_coords, exclude_self=True)
    finite_neighbor = neighbor[np.isfinite(neighbor)]
    if finite_neighbor.size == 0:
        cell_threshold = math.inf
    else:
        cell_threshold = float(np.quantile(finite_neighbor, config.cell_distance_quantile))

    development_compound_positions = np.flatnonzero(scaffold_seen)
    reference_fp = fingerprints[development_compound_positions]
    codes = dose_codes(doses)
    medians, counts = fit_dose_median(codes[fit_idx], responses[fit_idx])

    def raw_structure(row_idx):
        log_dose = np.log10(doses[row_idx])[:, None]
        return np.concatenate([fingerprints[compound_index[row_idx]], log_dose], axis=1)

    def raw_expression(row_idx):
        log_dose = np.log10(doses[row_idx])[:, None]
        return np.concatenate(
            [fingerprints[compound_index[row_idx]], log_dose, scores[cell_index[row_idx]]],
            axis=1,
        )

    structure_coef, structure_mean, structure_std = fit_linear(
        raw_structure, fit_idx, responses, config.alpha, config.chunk
    )
    expression_coef, expression_mean, expression_std = fit_linear(
        raw_expression, fit_idx, responses, config.alpha, config.chunk
    )
    structure_model = LinearModel(structure_coef, structure_mean, structure_std, 0.0, False)
    expression_model = LinearModel(
        expression_coef, expression_mean, expression_std, 0.0, True
    )
    structure_pred = predict_linear(structure_model, raw_structure, n_rows, config.chunk)
    expression_pred = predict_linear(expression_model, raw_expression, n_rows, config.chunk)
    dose_model = DoseMedianModel(medians, counts, 0.0, config.min_bin_count)
    dose_pred, dose_abstain = dose_model.predict(codes)

    structure_model.half_width = conformal_quantile(
        np.abs(responses[calibration_idx] - structure_pred[calibration_idx]),
        config.conformal_level,
    )
    expression_model.half_width = conformal_quantile(
        np.abs(responses[calibration_idx] - expression_pred[calibration_idx]),
        config.conformal_level,
    )
    dose_residual = responses[calibration_idx] - dose_pred[calibration_idx]
    dose_residual = dose_residual[np.isfinite(dose_residual)]
    dose_model.half_width = conformal_quantile(np.abs(dose_residual), config.conformal_level)

    similarity = max_tanimoto(fingerprints, reference_fp)
    compound_novel = similarity < config.tanimoto_min
    query_distances = nearest_distances(scores, reference_coords, exclude_self=False)
    # Development cells are scored against other development cells.
    query_distances[development_cell_positions] = neighbor
    cell_novel = query_distances > cell_threshold
    structure_abstain = compound_novel[compound_index]
    expression_abstain = structure_abstain | cell_novel[cell_index]

    frozen = FrozenModels(
        config,
        development_scaffolds,
        development_cells,
        preprocessor,
        structure_model,
        expression_model,
        dose_model,
        reference_fp,
        reference_cells,
        reference_coords,
        neighbor,
        cell_threshold,
    )
    slices = _slice_masks(
        cell_labels, scaffolds, cell_index, compound_index,
        development_cells, development_scaffolds,
    )
    calibration_mask = np.zeros(n_rows, dtype=bool)
    calibration_mask[calibration_idx] = True
    predictions = {
        "dose_median": dose_pred,
        "structure": structure_pred,
        "structure_expression": expression_pred,
    }
    abstains = {
        "dose_median": dose_abstain,
        "structure": structure_abstain,
        "structure_expression": expression_abstain,
    }
    widths = {
        "dose_median": dose_model.half_width,
        "structure": structure_model.half_width,
        "structure_expression": expression_model.half_width,
    }
    model_metrics = {}
    for name in MODEL_NAMES:
        blocks = {
            "calibration": metric_block(
                responses[calibration_mask],
                predictions[name][calibration_mask],
                abstains[name][calibration_mask],
                widths[name],
            )
        }
        for slice_name, mask in slices.items():
            blocks[slice_name] = metric_block(
                responses[mask], predictions[name][mask], abstains[name][mask], widths[name]
            )
        model_metrics[name] = blocks
    metrics = {
        "n_rows": n_rows,
        "n_fit": int(fit_idx.size),
        "n_calibration": int(calibration_idx.size),
        "n_cells": len(cell_labels),
        "n_compounds": len(compound_labels),
        "n_development_cells": len(development_cells),
        "n_test_cells": len(test_cells),
        "n_development_donor_groups": len(development_groups),
        "n_test_donor_groups": len(test_groups),
        "n_development_scaffolds": len(development_scaffolds),
        "n_test_scaffolds": len(test_scaffolds),
        "n_development_compounds": int(development_compound_positions.size),
        "n_components": int(preprocessor.components.shape[1]),
        "n_genes_selected": int(preprocessor.gene_index.size),
        "cell_distance_threshold": cell_threshold if math.isfinite(cell_threshold) else None,
        "interval_half_width": widths,
        "models": model_metrics,
    }
    audit = {
        "development_scaffolds": development_scaffolds,
        "test_scaffolds": test_scaffolds,
        "development_cells": development_cells,
        "test_cells": test_cells,
        "development_donor_groups": development_groups,
        "test_donor_groups": test_groups,
        "gene_index": preprocessor.gene_index.copy(),
        "gene_median": preprocessor.median.copy(),
        "structure_mean": structure_model.mean.copy(),
        "structure_coef": structure_model.coef.copy(),
        "expression_coef": expression_model.coef.copy(),
        "dose_medians": dict(dose_model.medians),
        "half_widths": dict(widths),
        "fit_idx": fit_idx.copy(),
        "calibration_idx": calibration_idx.copy(),
        "slices": slices,
    }
    return metrics, frozen, audit


def score_frozen(frozen, cell_index, compound_index, cell_labels, compound_labels,
                 scaffolds, fingerprints, doses, responses, expression_ids, expression):
    """Apply frozen parameters. This does not update coefficients or intervals."""
    cell_index = np.asarray(cell_index, dtype=np.int64)
    compound_index = np.asarray(compound_index, dtype=np.int64)
    doses = np.asarray(doses, dtype=np.float64)
    responses = np.asarray(responses, dtype=np.float64)
    fingerprints = np.asarray(fingerprints, dtype=np.float64)
    n_rows = int(responses.size)
    expression_index = {label: index for index, label in enumerate(expression_ids)}
    missing = [label for label in cell_labels if label not in expression_index]
    if missing:
        raise ValueError(f"Blind cell lines without expression: {missing[:3]}")
    expression_rows = np.array([expression_index[label] for label in cell_labels], dtype=np.int64)
    before = (
        frozen.structure.coef.copy(),
        frozen.expression.coef.copy(),
        dict(frozen.dose.medians),
        frozen.structure.half_width,
        frozen.cell_threshold,
    )
    scores = frozen.preprocessor.transform(expression[expression_rows])
    codes = dose_codes(doses)

    def raw_structure(row_idx):
        log_dose = np.log10(doses[row_idx])[:, None]
        return np.concatenate([fingerprints[compound_index[row_idx]], log_dose], axis=1)

    def raw_expression(row_idx):
        log_dose = np.log10(doses[row_idx])[:, None]
        return np.concatenate(
            [fingerprints[compound_index[row_idx]], log_dose, scores[cell_index[row_idx]]],
            axis=1,
        )

    structure_pred = predict_linear(
        frozen.structure, raw_structure, n_rows, frozen.config.chunk
    )
    expression_pred = predict_linear(
        frozen.expression, raw_expression, n_rows, frozen.config.chunk
    )
    dose_pred, dose_abstain = frozen.dose.predict(codes)
    similarity = max_tanimoto(fingerprints, frozen.reference_fp)
    compound_novel = similarity < frozen.config.tanimoto_min
    distances = nearest_distances(scores, frozen.reference_coords, exclude_self=False)
    reference_index = {
        label: index for index, label in enumerate(frozen.reference_cells)
    }
    for position, label in enumerate(cell_labels):
        if label in reference_index:
            distances[position] = frozen.reference_neighbor[reference_index[label]]
    cell_novel = distances > frozen.cell_threshold
    structure_abstain = compound_novel[compound_index]
    expression_abstain = structure_abstain | cell_novel[cell_index]
    slices = _slice_masks(
        cell_labels, scaffolds, cell_index, compound_index,
        frozen.development_cells, frozen.development_scaffolds,
    )
    slices = {"overall": np.ones(n_rows, dtype=bool), **slices}
    predictions = {
        "dose_median": dose_pred,
        "structure": structure_pred,
        "structure_expression": expression_pred,
    }
    abstains = {
        "dose_median": dose_abstain,
        "structure": structure_abstain,
        "structure_expression": expression_abstain,
    }
    widths = {
        "dose_median": frozen.dose.half_width,
        "structure": frozen.structure.half_width,
        "structure_expression": frozen.expression.half_width,
    }
    model_metrics = {}
    for name in MODEL_NAMES:
        model_metrics[name] = {
            slice_name: metric_block(
                responses[mask], predictions[name][mask], abstains[name][mask], widths[name]
            )
            for slice_name, mask in slices.items()
        }
    after = (
        frozen.structure.coef.copy(),
        frozen.expression.coef.copy(),
        dict(frozen.dose.medians),
        frozen.structure.half_width,
        frozen.cell_threshold,
    )
    if not np.array_equal(before[0], after[0]) or not np.array_equal(before[1], after[1]):
        raise RuntimeError("Blind scoring changed a linear coefficient")
    if before[2] != after[2] or before[3] != after[3] or before[4] != after[4]:
        raise RuntimeError("Blind scoring changed a frozen parameter")
    return {
        "n_rows": n_rows,
        "n_cells": len(cell_labels),
        "n_compounds": len(compound_labels),
        "interval_half_width": widths,
        "models": model_metrics,
    }


def _jsonable(value):
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, np.floating):
        number = float(value)
        return None if not math.isfinite(number) else number
    if isinstance(value, float):
        return None if not math.isfinite(value) else value
    if isinstance(value, np.integer):
        return int(value)
    return value


def write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(_jsonable(payload), indent=2, allow_nan=False) + "\n", encoding="utf-8")


def save_frozen(directory, frozen, secondary):
    """Write the fit and the modeled rows. The directory stays outside git."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        directory / "arrays.npz",
        structure_coef=frozen.structure.coef,
        structure_mean=frozen.structure.mean,
        structure_std=frozen.structure.std,
        expression_coef=frozen.expression.coef,
        expression_mean=frozen.expression.mean,
        expression_std=frozen.expression.std,
        gene_index=frozen.preprocessor.gene_index,
        gene_median=frozen.preprocessor.median,
        gene_mean=frozen.preprocessor.mean,
        components=frozen.preprocessor.components,
        reference_fp=frozen.reference_fp,
        reference_coords=frozen.reference_coords,
        reference_neighbor=frozen.reference_neighbor,
        cell_index=np.asarray(secondary["cell_index"], dtype=np.int64),
        compound_index=np.asarray(secondary["compound_index"], dtype=np.int64),
        doses=np.asarray(secondary["doses"], dtype=np.float64),
        responses=np.asarray(secondary["responses"], dtype=np.float64),
        fingerprints=np.asarray(secondary["fingerprints"], dtype=np.float64),
    )
    meta = {
        "config": frozen.config.as_dict(),
        "structure_half_width": frozen.structure.half_width,
        "expression_half_width": frozen.expression.half_width,
        "dose_half_width": frozen.dose.half_width,
        "dose_medians": {str(key): value for key, value in frozen.dose.medians.items()},
        "dose_counts": {str(key): value for key, value in frozen.dose.counts.items()},
        "dose_min_count": frozen.dose.min_count,
        "cell_threshold": (
            None if not math.isfinite(frozen.cell_threshold) else frozen.cell_threshold
        ),
        "development_scaffolds": sorted(frozen.development_scaffolds),
        "development_cells": sorted(frozen.development_cells),
        "reference_cells": list(frozen.reference_cells),
        "cell_labels": list(secondary["cell_labels"]),
        "compound_labels": list(secondary["compound_labels"]),
        "donor_groups": list(secondary.get("donor_groups") or secondary["cell_labels"]),
        "scaffolds": list(secondary["scaffolds"]),
    }
    (directory / "frozen.json").write_text(json.dumps(meta), encoding="utf-8")


def load_frozen(directory):
    directory = Path(directory)
    meta = json.loads((directory / "frozen.json").read_text(encoding="utf-8"))
    arrays = np.load(directory / "arrays.npz")
    config = Config(**meta["config"])
    preprocessor = ExpressionPreprocessor(
        arrays["gene_index"], arrays["gene_median"], arrays["gene_mean"], arrays["components"]
    )
    structure = LinearModel(
        arrays["structure_coef"], arrays["structure_mean"], arrays["structure_std"],
        meta["structure_half_width"], False,
    )
    expression = LinearModel(
        arrays["expression_coef"], arrays["expression_mean"], arrays["expression_std"],
        meta["expression_half_width"], True,
    )
    dose = DoseMedianModel(
        {int(key): value for key, value in meta["dose_medians"].items()},
        {int(key): value for key, value in meta["dose_counts"].items()},
        meta["dose_half_width"],
        meta["dose_min_count"],
    )
    threshold = meta["cell_threshold"]
    if threshold is None:
        threshold = math.inf
    frozen = FrozenModels(
        config,
        meta["development_scaffolds"],
        meta["development_cells"],
        preprocessor,
        structure,
        expression,
        dose,
        arrays["reference_fp"],
        meta["reference_cells"],
        arrays["reference_coords"],
        arrays["reference_neighbor"],
        threshold,
    )
    frame = {
        "cell_index": arrays["cell_index"],
        "compound_index": arrays["compound_index"],
        "doses": arrays["doses"],
        "responses": arrays["responses"],
        "fingerprints": arrays["fingerprints"],
        "cell_labels": list(meta["cell_labels"]),
        "compound_labels": list(meta["compound_labels"]),
        "donor_groups": list(meta["donor_groups"]),
        "scaffolds": list(meta["scaffolds"]),
    }
    return frozen, frame


def run_study(secondary, expression_ids, expression, blind_loader, output_dir, config=None,
              provenance=None):
    """Fit and score the secondary screen, save it, then read the blind assay."""
    config = config or Config()
    output_dir = Path(output_dir)
    metrics, frozen, audit = compare(
        secondary["cell_index"],
        secondary["compound_index"],
        secondary["cell_labels"],
        secondary["compound_labels"],
        secondary["scaffolds"],
        secondary["fingerprints"],
        secondary["doses"],
        secondary["responses"],
        expression_ids,
        expression,
        config,
        secondary.get("donor_groups"),
    )
    secondary_payload = {
        "provenance": provenance or {},
        "match": secondary["match"],
        "config": config.as_dict(),
        "nominal_doses_uM": list(NOMINAL_DOSES),
        "evaluation": metrics,
    }
    secondary_path = output_dir / "secondary_metrics.json"
    write_json(secondary_path, secondary_payload)
    save_frozen(output_dir / "frozen", frozen, secondary)
    blind = blind_loader(frozen)
    blind_metrics = score_frozen(
        frozen,
        blind["cell_index"],
        blind["compound_index"],
        blind["cell_labels"],
        blind["compound_labels"],
        blind["scaffolds"],
        blind["fingerprints"],
        blind["doses"],
        blind["responses"],
        expression_ids,
        expression,
    )
    blind_payload = {
        "assay_id": PRIMARY_ASSAY,
        "match": blind["match"],
        "evaluation": blind_metrics,
    }
    write_json(output_dir / "blind_metrics.json", blind_payload)
    return secondary_payload, blind_payload, audit, secondary_path


def format_block(block):
    return (
        f"n={block['n']}  abstain={block['n_abstain']} "
        f"({_num(block['abstain_rate'])})  "
        f"MAE={_num(block['mae'])}  RMSE={_num(block['rmse'])}  "
        f"coverage={_num(block['coverage_90'])}  "
        f"answered={block['n_answered']}  "
        f"MAE_answered={_num(block['mae_answered'])}  "
        f"RMSE_answered={_num(block['rmse_answered'])}  "
        f"coverage_answered={_num(block['coverage_90_answered'])}"
    )


def _num(value):
    if value is None:
        return "n/a"
    return f"{value:.4f}"


def format_report(secondary_payload, blind_payload):
    match = secondary_payload["match"]
    evaluation = secondary_payload["evaluation"]
    lines = [
        f"Checkpoint {match['checkpoint_id']} is the frozen cell-model catalog.",
        "DepMap 24Q4 pretreatment log2(TPM+1) expression matched to PRISM by DepMap ID.",
        f"Catalog matrix rows: {match['catalog_matrix_rows']}",
        f"Catalog paired cell lines: {match['catalog_paired_cell_lines']}",
        f"Expression profiles: {match['n_expression_profiles']}  genes: {match['n_expression_genes']}",
        f"Paired cell lines present in the expression file: {match['n_paired_ids_in_expression']}",
        f"Paired cell lines missing from expression: {match['paired_ids_missing_from_expression']}",
        f"HTS002 compound names with an observed response in a paired cell line: {match['n_hts002_compound_names']}",
        f"HTS002 broad ids with an observed response in a paired cell line: {match['n_hts002_broad_ids']}",
        f"Broad ids with one parseable structure: {match['n_broad_ids_with_structure']}",
        f"Broad ids excluded for ambiguous or unparseable SMILES: {match['n_broad_ids_rejected']}",
        f"Observed HTS002 responses before the structure filter: {match['n_observed_responses']}",
        f"Donor groups in the modeled cell lines: {match['n_donor_groups']}",
        f"Modeled rows (paired expression, one structure, positive dose, HTS002): {evaluation['n_rows']}",
        f"Fit rows: {evaluation['n_fit']}  calibration rows: {evaluation['n_calibration']}",
        (
            f"Development scaffolds: {evaluation['n_development_scaffolds']}  "
            f"held-out scaffolds: {evaluation['n_test_scaffolds']}"
        ),
        (
            f"Development donor groups: {evaluation['n_development_donor_groups']}  "
            f"held-out donor groups: {evaluation['n_test_donor_groups']}"
        ),
        (
            f"Development cell lines: {evaluation['n_development_cells']}  "
            f"held-out cell lines: {evaluation['n_test_cells']}"
        ),
        (
            f"Genes retained: {evaluation['n_genes_selected']}  "
            f"components: {evaluation['n_components']}"
        ),
        "Interval half-widths (log2 fold change): "
        + ", ".join(
            f"{name}={evaluation['interval_half_width'][name]:.4f}"
            for name in MODEL_NAMES
        ),
        "",
        "Secondary screen, HTS002. Error is absolute log2 fold change versus DMSO.",
        "coverage is the fraction of predictions inside the 90% interval.",
    ]
    for name in MODEL_NAMES:
        lines.append(name)
        for slice_name in ("calibration",) + SLICE_NAMES:
            lines.append(f"  {slice_name}: {format_block(evaluation['models'][name][slice_name])}")
    blind_eval = blind_payload["evaluation"]
    lines.extend([
        "",
        "Primary screen, scored with the secondary-screen parameters held fixed.",
        f"Blind rows: {blind_eval['n_rows']}  cell lines: {blind_eval['n_cells']}  "
        f"broad ids: {blind_eval['n_compounds']}",
        f"Primary smiles fields that differ from the frozen structure: "
        f"{blind_payload['match'].get('n_smiles_disagreements', 0)}",
    ])
    for name in MODEL_NAMES:
        lines.append(name)
        for slice_name in ("overall",) + SLICE_NAMES:
            lines.append(
                f"  {slice_name}: {format_block(blind_eval['models'][name][slice_name])}"
            )
    diagnostic = secondary_payload.get("checkpoint_diagnostic")
    if diagnostic:
        lines[1:1] = [
            (
                "Frozen preview diagnostic, MCF7 minus A549, "
                "from QHL_Paired_Response_Check.csv: "
                f"n={diagnostic['n_comparisons']}  "
                f"MAE={_num(diagnostic['mae'])}  "
                f"coverage={_num(diagnostic['coverage'])}  "
                f"intervals excluding zero={diagnostic['n_intervals_excluding_zero']}"
            )
        ]
    return "\n".join(lines) + "\n"


def _cached_expression(cache):
    cache = Path(cache)
    manifest_path = cache / "expression_manifest.json"
    matrix_path = cache / "expression.npy"
    ids_path = cache / "expression_ids.json"
    genes_path = cache / "expression_genes.json"
    if not (manifest_path.exists() and matrix_path.exists() and ids_path.exists() and genes_path.exists()):
        return None
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("source_md5") != DEPMAP_FILE["md5"]:
        return None
    return (
        json.loads(ids_path.read_text(encoding="utf-8")),
        json.loads(genes_path.read_text(encoding="utf-8")),
        np.load(matrix_path),
    )


def load_expression(cache=DEPMAP_CACHE, check_download=True):
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    cached = _cached_expression(cache)
    if cached is not None:
        return cached
    source = cache / DEPMAP_FILE["name"]
    if check_download and (
        not source.exists()
        or source.stat().st_size != DEPMAP_FILE["size"]
        or prism_loader.file_md5(source) != DEPMAP_FILE["md5"]
    ):
        print(f"Downloading {DEPMAP_FILE['name']}", file=sys.stderr)
        prism_loader.download(
            f"https://ndownloader.figshare.com/files/{DEPMAP_FILE['file_id']}",
            source,
        )
    digest = prism_loader.require_md5(source, DEPMAP_FILE["md5"])
    if source.stat().st_size != DEPMAP_FILE["size"]:
        raise ValueError("DepMap expression file size does not match the pin")
    del digest
    print("Parsing DepMap expression", file=sys.stderr)
    ids, genes, matrix = _parse_expression(source)
    np.save(cache / "expression.npy", matrix)
    (cache / "expression_ids.json").write_text(json.dumps(ids), encoding="utf-8")
    (cache / "expression_genes.json").write_text(json.dumps(genes), encoding="utf-8")
    (cache / "expression_manifest.json").write_text(json.dumps({
        "source_name": DEPMAP_FILE["name"],
        "source_md5": DEPMAP_FILE["md5"],
        "doi": DEPMAP_DOI,
        "n_rows": len(ids),
        "n_genes": len(genes),
        "transform": "log2(TPM+1)",
    }), encoding="utf-8")
    return ids, genes, matrix


def _parse_expression(path):
    ids = []
    parsed_rows = []
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        header = next(csv.reader([handle.readline().rstrip("\r\n")]))
        if not header or header[0] != "":
            raise ValueError("Expression matrix needs a blank row-id header")
        genes = header[1:]
        if len(genes) != len(set(genes)):
            raise ValueError("Expression gene columns are not unique")
        width = len(genes)
        for line in handle:
            line = line.rstrip("\r\n")
            if not line:
                continue
            comma = line.find(",")
            row_id = line[:comma]
            if not row_id.startswith("ACH-"):
                raise ValueError(f"Expression row {row_id!r} is not a DepMap ID")
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", DeprecationWarning)
                values = np.fromstring(line[comma + 1:], sep=",", dtype=np.float32)
            if values.size != width:
                values = _expression_values(next(csv.reader([line]))[1:], width)
            ids.append(row_id)
            parsed_rows.append(values)
            if len(ids) % 400 == 0:
                print(f"Parsed {len(ids)} expression profiles", file=sys.stderr)
    if len(ids) != len(set(ids)):
        raise ValueError("Expression DepMap IDs are not unique")
    if not ids:
        raise ValueError("Expression matrix has no rows")
    return ids, genes, np.vstack(parsed_rows)


def _expression_values(tokens, width):
    if len(tokens) != width:
        raise ValueError("Expression row width does not match the header")
    try:
        return np.asarray(tokens, dtype=np.float32)
    except ValueError:
        values = np.empty(width, dtype=np.float32)
        for index, token in enumerate(tokens):
            if token in ("", "NA", "NaN", "nan"):
                values[index] = np.nan
            else:
                values[index] = float(token)
        return values


def _fetch_codes(connection, sql):
    payload = connection.execute(sql).fetchnumpy()
    return (
        np.asarray(payload["cell_code"], dtype=np.int64),
        np.asarray(payload["compound_code"], dtype=np.int64),
        np.asarray(payload["dose"], dtype=np.float64),
        np.asarray(payload["response"], dtype=np.float64),
    )


def load_catalog(catalog_dir=CATALOG_DIR):
    path = Path(catalog_dir) / "QHL_Cell_Model_Coverage.csv"
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError("The cell-model catalog is empty")
    return rows


def checkpoint_diagnostic(catalog_dir=CATALOG_DIR):
    """Published MCF7 minus A549 check for the frozen preview. Not refit here."""
    path = Path(catalog_dir) / "QHL_Paired_Response_Check.csv"
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    comparisons = sum(int(row["test_compounds"]) for row in rows)
    inside = sum(int(row["observed_differences_inside_interval"]) for row in rows)
    resolved = sum(int(row["intervals_excluding_zero"]) for row in rows)
    weighted_error = sum(
        float(row["mean_absolute_error_mcf7_minus_a549_log2_signal"]) * int(row["test_compounds"])
        for row in rows
    )
    return {
        "checkpoint_id": CHECKPOINT_ID,
        "comparison": "MCF7 minus A549",
        "n_comparisons": comparisons,
        "n_inside_nominal_90": inside,
        "coverage": None if comparisons == 0 else inside / comparisons,
        "n_intervals_excluding_zero": resolved,
        "resolution_rate": None if comparisons == 0 else resolved / comparisons,
        "mae": None if comparisons == 0 else weighted_error / comparisons,
        "source": path.name,
    }


def load_secondary(warehouse, expression_ids, library, catalog_rows):
    paired = [row for row in catalog_rows if row["paired_data_status"] == "paired"]
    donor_of = {row["depmap_id_exact"]: row["same_donor_split_group"] for row in paired}
    expression_set = set(expression_ids)
    paired_ids = [row["depmap_id_exact"] for row in paired]
    missing = [depmap_id for depmap_id in paired_ids if depmap_id not in expression_set]
    eligible = [depmap_id for depmap_id in paired_ids if depmap_id in expression_set]
    connection = prism_loader.connect(warehouse)
    connection.execute("CREATE TEMP TABLE ok_cell(depmap_id VARCHAR, code INTEGER)")
    connection.executemany(
        "INSERT INTO ok_cell VALUES (?, ?)",
        [(depmap_id, code) for code, depmap_id in enumerate(eligible)],
    )
    counts = connection.execute("""
        SELECT COUNT(DISTINCT t.name), COUNT(DISTINCT t.broad_id), COUNT(*)
        FROM measurement m
        JOIN cell_line c ON c.row_name = m.matrix_row_id
        JOIN treatment t ON t.column_name = m.matrix_column_id
        JOIN ok_cell ON ok_cell.depmap_id = c.depmap_id
        WHERE m.assay_id = ?
          AND t.screen_id = ?
          AND m.response_text IS NOT NULL
    """, [SECONDARY_ASSAY, HTS_SCREEN]).fetchone()
    broad_ids = [
        row[0] for row in connection.execute("""
            SELECT DISTINCT t.broad_id
            FROM measurement m
            JOIN cell_line c ON c.row_name = m.matrix_row_id
            JOIN treatment t ON t.column_name = m.matrix_column_id
            JOIN ok_cell ON ok_cell.depmap_id = c.depmap_id
            WHERE m.assay_id = ?
              AND t.screen_id = ?
              AND m.response_text IS NOT NULL
            ORDER BY t.broad_id
        """, [SECONDARY_ASSAY, HTS_SCREEN]).fetchall()
    ]
    usable = [broad_id for broad_id in broad_ids if broad_id in library]
    rejected = [broad_id for broad_id in broad_ids if broad_id not in library]
    connection.execute("CREATE TEMP TABLE ok_compound(broad_id VARCHAR, code INTEGER)")
    connection.executemany(
        "INSERT INTO ok_compound VALUES (?, ?)",
        [(broad_id, code) for code, broad_id in enumerate(usable)],
    )
    cell_index, compound_index, doses, responses = _fetch_codes(connection, f"""
        SELECT ok_cell.code AS cell_code,
               ok_compound.code AS compound_code,
               CAST(t.dose AS DOUBLE) AS dose,
               CAST(m.response_text AS DOUBLE) AS response
        FROM measurement m
        JOIN cell_line c ON c.row_name = m.matrix_row_id
        JOIN treatment t ON t.column_name = m.matrix_column_id
        JOIN ok_cell ON ok_cell.depmap_id = c.depmap_id
        JOIN ok_compound ON ok_compound.broad_id = t.broad_id
        WHERE m.assay_id = {prism_loader.sql_literal(SECONDARY_ASSAY)}
          AND t.screen_id = {prism_loader.sql_literal(HTS_SCREEN)}
          AND m.response_text IS NOT NULL
          AND TRY_CAST(m.response_text AS DOUBLE) IS NOT NULL
          AND isfinite(TRY_CAST(m.response_text AS DOUBLE))
          AND TRY_CAST(t.dose AS DOUBLE) > 0
    """)
    connection.close()
    if cell_index.size == 0:
        raise ValueError("No HTS002 rows matched a paired cell line and a structure")
    fingerprints = np.vstack([library[broad_id]["fingerprint"] for broad_id in usable])
    scaffolds = [library[broad_id]["scaffold"] for broad_id in usable]
    cell_index, compound_index, cell_labels, compound_labels, scaffolds, fingerprints = (
        _compact_indices(
            cell_index, compound_index, eligible, usable, scaffolds, fingerprints
        )
    )
    donor_groups = [donor_of[label] for label in cell_labels]
    match = {
        "checkpoint_id": CHECKPOINT_ID,
        "catalog_matrix_rows": len(catalog_rows),
        "catalog_paired_cell_lines": len(paired),
        "n_expression_profiles": len(expression_ids),
        "n_expression_genes": None,
        "n_paired_ids_in_expression": len(eligible),
        "paired_ids_missing_from_expression": missing,
        "n_hts002_compound_names": int(counts[0]),
        "n_hts002_broad_ids": int(counts[1]),
        "n_observed_responses": int(counts[2]),
        "n_broad_ids_with_structure": len(compound_labels),
        "n_broad_ids_rejected": len(rejected),
        "n_donor_groups": len(set(donor_groups)),
    }
    return {
        "cell_index": cell_index,
        "compound_index": compound_index,
        "cell_labels": cell_labels,
        "compound_labels": compound_labels,
        "donor_groups": donor_groups,
        "scaffolds": scaffolds,
        "fingerprints": fingerprints,
        "doses": doses,
        "responses": responses,
        "match": match,
    }


def _compact_indices(cell_index, compound_index, cell_labels, compound_labels,
                     scaffolds, fingerprints):
    cell_keep = np.unique(cell_index)
    compound_keep = np.unique(compound_index)
    cell_lookup = np.empty(len(cell_labels), dtype=np.int64)
    compound_lookup = np.empty(len(compound_labels), dtype=np.int64)
    cell_lookup[cell_keep] = np.arange(cell_keep.size)
    compound_lookup[compound_keep] = np.arange(compound_keep.size)
    return (
        cell_lookup[cell_index],
        compound_lookup[compound_index],
        [cell_labels[int(index)] for index in cell_keep],
        [compound_labels[int(index)] for index in compound_keep],
        [scaffolds[int(index)] for index in compound_keep],
        fingerprints[compound_keep],
    )


def _pin_file(cache, pin):
    cache.mkdir(parents=True, exist_ok=True)
    dest = cache / pin["name"]
    fresh = (
        dest.exists()
        and dest.stat().st_size == pin["size"]
        and prism_loader.file_md5(dest) == pin["md5"]
    )
    if not fresh:
        print(f"Downloading {pin['name']}", file=sys.stderr)
        prism_loader.download(
            f"https://ndownloader.figshare.com/files/{pin['file_id']}",
            dest,
        )
    prism_loader.require_md5(dest, pin["md5"])
    if dest.stat().st_size != pin["size"]:
        dest.unlink(missing_ok=True)
        raise ValueError(f"Size mismatch for {pin['name']}")
    return dest


def _null_token(value):
    if value is None or value in ("", "NA"):
        return None
    return value


def load_blind(frozen, secondary_library, expression_ids, cache=PRIMARY_CACHE):
    """Read the primary screen and score it without changing ``frozen``."""
    cache = Path(cache)
    paths = {pin["role"]: _pin_file(cache, pin) for pin in PRIMARY_FILES}
    protocol = prism_loader.protocol_from_readme(paths["readme"].read_text(encoding="utf-8"))
    if protocol["response_unit"] != prism_loader.PRISM_RESPONSE_UNIT:
        raise ValueError("Primary screen response unit is not the secondary-screen unit")
    if protocol["control"] != prism_loader.PRISM_CONTROL:
        raise ValueError("Primary screen control is not DMSO")
    if protocol["concentration_unit"] != prism_loader.PRISM_CONCENTRATION_UNIT:
        raise ValueError("Primary screen concentration unit is not uM")
    with paths["cell_line"].open(newline="", encoding="utf-8") as handle:
        cell_reader = csv.DictReader(handle)
        if "row_name" not in cell_reader.fieldnames or "depmap_id" not in cell_reader.fieldnames:
            raise ValueError(f"Primary cell-line columns are {cell_reader.fieldnames}")
        cells = []
        for record in cell_reader:
            depmap_id = _null_token(record["depmap_id"])
            row_name = _null_token(record["row_name"])
            if depmap_id is None or row_name is None:
                continue
            cells.append((row_name, depmap_id))
    with paths["treatment"].open(newline="", encoding="utf-8") as handle:
        treatment_reader = csv.DictReader(handle)
        required = {"column_name", "broad_id", "name", "dose", "smiles"}
        if not required.issubset(set(treatment_reader.fieldnames)):
            raise ValueError(f"Primary treatment columns are {treatment_reader.fieldnames}")
        treatments = list(treatment_reader)
    column_ids = prism_loader.matrix_column_ids(paths["logfold_change"])
    treatment_columns = {record["column_name"] for record in treatments}
    overlap = [column for column in column_ids if column in treatment_columns]
    if not overlap:
        raise ValueError("Primary matrix columns do not match primary treatment ids")
    print("Reading the primary-screen log-fold-change matrix", file=sys.stderr)
    frame = _primary_frame(
        paths["logfold_change"], cells, treatments, frozen, secondary_library,
        expression_ids,
    )
    frame["match"]["protocol"] = {
        "response_unit": protocol["response_unit"],
        "control": protocol["control"],
        "concentration_unit": protocol["concentration_unit"],
        "exposure_time": protocol["exposure_time"],
        "exposure_time_unit": protocol["exposure_time_unit"],
        "doi": prism_loader.FIGSHARE_DOI,
        "files": [
            {"name": pin["name"], "md5": pin["md5"], "size": pin["size"]}
            for pin in PRIMARY_FILES
        ],
    }
    return frame


def _resolved_primary_structures(treatments, frozen, secondary_library):
    smiles_by_broad = {}
    for record in treatments:
        smiles_by_broad.setdefault(record["broad_id"], set()).add(record["smiles"])
    resolved = {}
    disagreements = []
    rejected = []
    for broad_id, fields in smiles_by_broad.items():
        if broad_id in secondary_library:
            resolved[broad_id] = secondary_library[broad_id]
            canonical = secondary_library[broad_id]["canonical"]
            for smiles in fields:
                parsed = structure_from_smiles(
                    smiles, frozen.config.n_bits, frozen.config.radius
                )
                if parsed is None or parsed["canonical"] != canonical:
                    disagreements.append(broad_id)
                    break
            continue
        if len(fields) != 1:
            rejected.append(broad_id)
            continue
        parsed = structure_from_smiles(
            next(iter(fields)), frozen.config.n_bits, frozen.config.radius
        )
        if parsed is None:
            rejected.append(broad_id)
        else:
            resolved[broad_id] = parsed
    return resolved, disagreements, rejected


def _primary_frame(matrix_path, cells, treatments, frozen, secondary_library,
                   expression_ids):
    if len({row_name for row_name, _depmap_id in cells}) != len(cells):
        raise ValueError("Primary cell-line row_name values are not unique")
    if len({depmap_id for _row_name, depmap_id in cells}) != len(cells):
        raise ValueError("Primary DepMap IDs are not unique")
    if len({record["column_name"] for record in treatments}) != len(treatments):
        raise ValueError("Primary treatment column_name values are not unique")
    expression_set = set(expression_ids)
    n_cells_without_expression = len({
        depmap_id for _row_name, depmap_id in cells if depmap_id not in expression_set
    })
    cells = [
        (row_name, depmap_id)
        for row_name, depmap_id in cells
        if depmap_id in expression_set
    ]
    resolved, disagreements, rejected = _resolved_primary_structures(
        treatments, frozen, secondary_library
    )
    if not resolved:
        raise ValueError("Primary screen has no usable structures")
    labels = sorted(resolved)
    label_code = {broad_id: code for code, broad_id in enumerate(labels)}
    connection = duckdb.connect()
    connection.execute(f"""
        CREATE TABLE wide AS
        SELECT * FROM {prism_loader.read_csv_sql(matrix_path)}
    """)
    described = [row[0] for row in connection.execute("DESCRIBE wide").fetchall()]
    file_columns = prism_loader.matrix_column_ids(matrix_path)
    if described[1:] != file_columns:
        raise ValueError("Primary matrix headers do not match the file column ids")
    row_column = described[0]
    row_ident = prism_loader.sql_ident(row_column)
    connection.execute("""
        CREATE TABLE long(
            row_name VARCHAR,
            column_name VARCHAR,
            response_text VARCHAR
        )
    """)
    batch = 100
    for start in range(0, len(file_columns), batch):
        selects = []
        for name in file_columns[start:start + batch]:
            value = f"NULLIF(NULLIF({prism_loader.sql_ident(name)}, 'NA'), '')"
            selects.append(
                f"SELECT {row_ident}, {prism_loader.sql_literal(name)}, {value} FROM wide"
            )
        connection.execute("INSERT INTO long\n" + "\nUNION ALL\n".join(selects))
        done = min(start + batch, len(file_columns))
        if done == len(file_columns) or done % 1000 == 0:
            print(f"Unpivoted {done}/{len(file_columns)} primary treatments", file=sys.stderr)
    connection.execute("DROP TABLE wide")
    connection.execute("CREATE TABLE cell(row_name VARCHAR, depmap_id VARCHAR, code INTEGER)")
    connection.executemany(
        "INSERT INTO cell VALUES (?, ?, ?)",
        [
            (row_name, depmap_id, code)
            for code, (row_name, depmap_id) in enumerate(cells)
        ],
    )
    connection.execute("""
        CREATE TABLE treatment(
            column_name VARCHAR, broad_id VARCHAR, dose VARCHAR, code INTEGER
        )
    """)
    connection.executemany(
        "INSERT INTO treatment VALUES (?, ?, ?, ?)",
        [
            (
                record["column_name"], record["broad_id"], record["dose"],
                label_code[record["broad_id"]],
            )
            for record in treatments
            if record["broad_id"] in label_code
        ],
    )
    joined_columns = connection.execute("""
        SELECT COUNT(*) FROM (
            SELECT DISTINCT column_name FROM long
            INTERSECT
            SELECT column_name FROM treatment
        )
    """).fetchone()[0]
    joined_rows = connection.execute("""
        SELECT COUNT(*) FROM (
            SELECT DISTINCT row_name FROM long
            INTERSECT
            SELECT row_name FROM cell
        )
    """).fetchone()[0]
    if joined_columns == 0 or joined_rows == 0:
        raise ValueError("Primary matrix did not join to its published ids")
    cell_index, compound_index, doses, responses = _fetch_codes(connection, """
        SELECT cell.code AS cell_code,
               treatment.code AS compound_code,
               CAST(treatment.dose AS DOUBLE) AS dose,
               CAST(long.response_text AS DOUBLE) AS response
        FROM long
        JOIN cell ON cell.row_name = long.row_name
        JOIN treatment ON treatment.column_name = long.column_name
        WHERE long.response_text IS NOT NULL
          AND TRY_CAST(long.response_text AS DOUBLE) IS NOT NULL
          AND isfinite(TRY_CAST(long.response_text AS DOUBLE))
          AND TRY_CAST(treatment.dose AS DOUBLE) > 0
    """)
    n_joined = int(connection.execute("""
        SELECT COUNT(*)
        FROM long
        JOIN cell ON cell.row_name = long.row_name
        JOIN treatment ON treatment.column_name = long.column_name
        WHERE long.response_text IS NOT NULL
    """).fetchone()[0])
    connection.close()
    if cell_index.size == 0:
        raise ValueError("Primary screen has no modeled responses")
    fingerprints = np.vstack([resolved[broad_id]["fingerprint"] for broad_id in labels])
    scaffolds = [resolved[broad_id]["scaffold"] for broad_id in labels]
    cell_labels = [depmap_id for _row_name, depmap_id in cells]
    cell_index, compound_index, cell_labels, compound_labels, scaffolds, fingerprints = (
        _compact_indices(
            cell_index, compound_index, cell_labels, labels, scaffolds, fingerprints
        )
    )
    return {
        "cell_index": cell_index,
        "compound_index": compound_index,
        "cell_labels": cell_labels,
        "compound_labels": compound_labels,
        "scaffolds": scaffolds,
        "fingerprints": fingerprints,
        "doses": doses,
        "responses": responses,
        "match": {
            "n_joined_responses": n_joined,
            "n_rows": int(responses.size),
            "n_cells": len(cell_labels),
            "n_broad_ids": len(compound_labels),
            "n_new_structures_rejected": len(rejected),
            "n_smiles_disagreements": len(disagreements),
            "n_cells_without_expression": n_cells_without_expression,
            "joined_matrix_columns": int(joined_columns),
            "joined_matrix_rows": int(joined_rows),
        },
    }


def _secondary_library(warehouse, config):
    connection = prism_loader.connect(warehouse)
    conflicts = connection.execute("""
        SELECT broad_id, COUNT(DISTINCT smiles) AS n_smiles
        FROM treatment
        WHERE screen_id = ?
        GROUP BY broad_id
        HAVING COUNT(DISTINCT smiles) > 1
    """, [HTS_SCREEN]).fetchall()
    if conflicts:
        raise ValueError(f"HTS002 broad ids have conflicting SMILES: {conflicts[:3]}")
    records = connection.execute("""
        SELECT broad_id, MIN(smiles)
        FROM treatment
        WHERE screen_id = ?
        GROUP BY broad_id
        ORDER BY broad_id
    """, [HTS_SCREEN]).fetchall()
    connection.close()
    print(f"Parsing structures for {len(records)} HTS002 broad ids", file=sys.stderr)
    return build_structure_library(records, config.n_bits, config.radius)


def evaluate(warehouse=prism_loader.DEFAULT_WAREHOUSE, output_dir=MODEL_CACHE, config=None):
    config = config or Config()
    catalog_rows = load_catalog()
    expression_ids, genes, expression = load_expression()
    library, _rejected = _secondary_library(warehouse, config)
    secondary = load_secondary(warehouse, expression_ids, library, catalog_rows)
    secondary["match"]["n_expression_genes"] = len(genes)
    provenance = {
        "checkpoint_id": CHECKPOINT_ID,
        "secondary_assay_id": SECONDARY_ASSAY,
        "secondary_screen": HTS_SCREEN,
        "secondary_doi": prism_loader.FIGSHARE_DOI,
        "expression_doi": DEPMAP_DOI,
        "expression_file": DEPMAP_FILE["name"],
        "expression_md5": DEPMAP_FILE["md5"],
        "expression_transform": "log2(TPM+1) protein-coding genes, pretreatment",
        "blind_assay_id": PRIMARY_ASSAY,
        "blind_reserved_until_secondary_metrics_written": True,
    }
    diagnostic = checkpoint_diagnostic()

    def blind_loader(_frozen):
        return load_blind(_frozen, library, expression_ids)

    secondary_payload, blind_payload, _audit, _path = run_study(
        secondary,
        expression_ids,
        expression,
        blind_loader,
        output_dir,
        config,
        provenance,
    )
    secondary_payload["checkpoint_diagnostic"] = diagnostic
    write_json(output_dir / "secondary_metrics.json", secondary_payload)
    report = format_report(secondary_payload, blind_payload)
    sys.stdout.write(report)
    return secondary_payload, blind_payload


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warehouse", default=str(prism_loader.DEFAULT_WAREHOUSE))
    parser.add_argument("--output", default=str(MODEL_CACHE))
    args = parser.parse_args(argv)
    evaluate(Path(args.warehouse), Path(args.output))


if __name__ == "__main__":
    main()
