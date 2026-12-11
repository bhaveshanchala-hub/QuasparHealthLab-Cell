#!/usr/bin/env python3
"""cell-pick-1: does a held-out cancer cell line's pretreatment RNA help pick
3 of 10 known compounds that produce a stronger measured response than the
compounds and dose alone?

Pre-registered in ``experiments/cell-pick-1/plan.json`` (committed before any
fit here). Research use only; not a treatment recommendation.

Everything label-derived is fit on the 263 TRAIN donor groups only. The 66
held-out ``val_donor`` groups are scored, never fit. The frozen 0.3.0
checkpoints are NOT reused: they were refit on train+val_donor and would leak
the cells this experiment scores.

Decision, per held-out cell: draw outcome-blind panels of 10 eligible compounds
at PRISM dose code 0 (~10 uM); each method ranks the panel by predicted log2
fold change and picks the 3 strongest; the score is the mean MEASURED log2 fold
change of those 3 (lower = stronger). The cell's own RNA helps only if it beats
the compound-and-dose baseline AND beats a constant-profile and a
wrong-donor-profile control (falsification).
"""
import hashlib
import json
import math
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import equation_benchmark as eb  # noqa: E402  (light: numpy only at import time)

# donor_signal_diagnostic and response_model pull in duckdb/torch/rdkit, so they
# are imported lazily inside the functions that fit models. The encoder and the
# two-column comparison formatter need neither, so a fresh checkout / the
# workspace can import this module cheaply.

ROOT = Path(__file__).resolve().parents[1]
PLAN_PATH = ROOT / "experiments" / "cell-pick-1" / "plan.json"
OUT_DIR = ROOT / ".data-cache" / "cell-pick-1"
CHECKPOINT_DIR = ROOT / ".data-cache" / "checkpoints" / "qhl-cell-pick-decision-1"
EXPERIMENT_ID = "qhl-cell-pick-1"
ENCODER_VERSION = "qhl-cell-encoder/1"
CHECKPOINT_FORMAT = "qhl-cell-pick-checkpoint/1"

E0, E1, E2 = eb.E0, eb.E1, eb.E2
SEED = 1904
DOSE_CODE = 0          # ~10 uM, the PRISM-tested concentration nearest 10 uM
PANEL_SIZE = 10
PICKS = 3
R_PANELS = 20
N_BOOT = 1000
ACTIVE_LOG2FC = -1.0   # >= 2-fold viability drop
TIE = 0.01             # log2 units: a pick-score change smaller than this is "unresolved"
MIN_SCORABLE_CELLS = 20
MIN_SCORABLE_COMPOUNDS = 20

# Representation-specific model-size grids (chosen inside training inner folds).
EXPRESSION_COUNTS = eb.GENE_COUNTS           # (50, 200) screened genes
FACTOR_KEEP_GENES = 4000                     # variance pre-filter for PCA
FACTOR_COMPONENTS = 60
FACTOR_COUNTS = (10, 30, 60)
PATHWAY_COUNTS = (10, 25, 50)
RETRIEVAL_MAX_NEIGHBORS = 15
RETRIEVAL_MIN_SUPPORT = 3

HALLMARK = ROOT / ".data-cache" / "msigdb" / "h.all.v2024.1.Hs.symbols.gmt"
HALLMARK_SHA256 = "ee2463540042078bfa3f67828e1e223bb354446d9fbb4d22845866835ba5c772"

EXPRESSION_UNITS = "log2(TPM+1)"
EXPRESSION_SOURCE = "DepMap 24Q4 OmicsExpressionProteinCodingGenesTPMLogp1"

# Baselines are not the cell's own RNA; the cell-profile methods are.
BASELINES = ("dose_median", "tissue")
CELL_METHODS = ("expression", "factors", "pathways", "pathways_shuffled", "retrieval")
CONTROLS = ("expression_constant", "expression_wrong_donor")
METHODS = BASELINES + CELL_METHODS + CONTROLS


def file_sha256(path):
    return eb.file_sha256(path)


def canonical_sha256(payload):
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":"), default=_plain).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def _plain(value):
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    raise TypeError(type(value))


def load_plan(path=PLAN_PATH):
    plan = json.loads(Path(path).read_text(encoding="utf-8"))
    if plan.get("experiment_id") != EXPERIMENT_ID:
        raise ValueError("The plan file names another experiment")
    return plan, file_sha256(path)


# ---------------------------------------------------------------------------
# Part 2: the versioned encoder. A coded pretreatment profile becomes stable
# gene ids, aligned numeric expression, and an explicit missing-value mask, so
# an absent gene and a measured zero survive upload as different things.
# ---------------------------------------------------------------------------
class CellEncoder:
    """Align a coded pretreatment profile to the model's gene order.

    ``gene_ids`` is the model's stable gene order (``SYMBOL (ENTREZ)``). The
    encoder matches an uploaded column to a model gene by exact (symbol, Entrez)
    pair, or by Entrez id when that id names exactly one model gene (a renamed
    symbol still matches), reusing the audited ``ExpressionFrame`` rule. It
    returns, for one profile, the aligned value vector and a boolean ``present``
    mask: ``present=False`` means the gene was ABSENT from the upload (value
    ``NaN``); ``present=True`` with value ``0.0`` means a measured zero. The two
    are never conflated.
    """

    def __init__(self, gene_ids, units=EXPRESSION_UNITS, source=EXPRESSION_SOURCE,
                 version=ENCODER_VERSION):
        self.gene_ids = [str(g) for g in gene_ids]
        self.units = units
        self.source = source
        self.version = version
        self.n_genes = len(self.gene_ids)
        self._pairs = [eb.gene_identifier(g) for g in self.gene_ids]
        shared = eb.shared_entrez_ids(self.gene_ids)
        self._by_pair = {}
        self._by_entrez = defaultdict(list)
        for i, (symbol, entrez) in enumerate(self._pairs):
            self._by_pair[(symbol, entrez)] = i
            if entrez is not None:
                self._by_entrez[entrez].append(i)
        self._shared = shared

    def _match(self, symbol, entrez):
        pos = self._by_pair.get((symbol, entrez))
        if pos is None and entrez is not None and entrez not in self._shared \
                and len(self._by_entrez.get(entrez, ())) == 1:
            pos = self._by_entrez[entrez][0]
        return pos

    def encode(self, headers, row):
        values = np.full(self.n_genes, np.nan, dtype=np.float64)
        present = np.zeros(self.n_genes, dtype=bool)
        seen = set()
        matched_columns = 0
        for header, raw in zip(headers, row):
            symbol, entrez = eb.gene_identifier(header)
            pos = self._match(symbol, entrez)
            if pos is None:
                continue
            matched_columns += 1
            try:
                number = float(raw)
            except (TypeError, ValueError):
                continue
            if not math.isfinite(number):
                continue          # an explicit NaN upload stays "absent"
            values[pos] = number
            present[pos] = True
            seen.add(pos)
        n_present = int(present.sum())
        return {
            "values": values,
            "present": present,
            "n_genes": self.n_genes,
            "n_present": n_present,
            "n_absent": self.n_genes - n_present,
            "n_upload_columns": len(headers),
            "n_columns_matched_to_model": matched_columns,
            "units": self.units,
            "source": self.source,
            "encoder_version": self.version,
        }

    def manifest(self):
        return {
            "encoder_version": self.version, "n_genes": self.n_genes,
            "units": self.units, "source": self.source,
            "gene_ids_sha256": hashlib.sha256("\n".join(self.gene_ids).encode("utf-8")).hexdigest(),
            "alignment": "exact (symbol, Entrez) pair, or unique Entrez id; ambiguous Entrez treated as absent",
            "missing_rule": "present=False -> gene absent (value NaN); present=True with value 0.0 -> measured zero",
        }


def encoder_example(frame, data):
    """One real input -> encoded, proving absent != measured-zero.

    Takes a real DepMap cell's profile, writes it as an upload where one gene is
    dropped (absent) and one gene is forced to 0.0 (a measured zero), and shows
    the encoder keeps them apart.
    """
    encoder = CellEncoder(data["gene_ids"])
    cell = 0
    headers = list(data["gene_ids"])
    rowvals = np.asarray(data["matrix"][cell], dtype=np.float64)
    absent_pos = next(i for i in range(len(headers)) if math.isfinite(rowvals[i]))
    zero_pos = next(i for i in range(len(headers)) if i != absent_pos and math.isfinite(rowvals[i]))
    upload_headers = [h for i, h in enumerate(headers) if i != absent_pos]
    upload_row = [0.0 if i == zero_pos else float(rowvals[i])
                  for i in range(len(headers)) if i != absent_pos]
    enc = encoder.encode(upload_headers, upload_row)
    return {
        "cell_label": frame["cell_labels"][cell],
        "dropped_gene": {"gene_id": headers[absent_pos],
                         "model_value_log2tpm_p1": float(rowvals[absent_pos]),
                         "encoded_present": bool(enc["present"][absent_pos]),
                         "encoded_value_is_nan": bool(np.isnan(enc["values"][absent_pos]))},
        "measured_zero_gene": {"gene_id": headers[zero_pos],
                               "upload_value": 0.0,
                               "encoded_present": bool(enc["present"][zero_pos]),
                               "encoded_value": float(enc["values"][zero_pos])},
        "n_genes": enc["n_genes"], "n_present": enc["n_present"], "n_absent": enc["n_absent"],
        "units": enc["units"], "source": enc["source"], "encoder_version": enc["encoder_version"],
        "shows": "the dropped gene is absent (present=False, NaN); the forced zero is a measured 0.0 (present=True)",
    }


# ---------------------------------------------------------------------------
# Representations: each maps the base expression matrix (cells x genes) to a
# feature matrix (cells x features), with every data-derived step fit on TRAIN
# cells only. The ridge over features (with a feature x dose interaction) and
# its per-fold feature screen are the reused FamilyFit E2 machinery.
# ---------------------------------------------------------------------------
def factor_matrix(data, train_cells):
    import response_model as rm  # noqa: E402
    pre = rm.ExpressionPreprocessor.fit(data["matrix"][train_cells], FACTOR_KEEP_GENES, FACTOR_COMPONENTS)
    coords = pre.transform(data["matrix"])
    names = [f"PC{i + 1}" for i in range(coords.shape[1])]
    record = {"kind": "pca_factors", "n_prefilter_genes": int(pre.gene_index.size),
              "n_components": int(coords.shape[1]), "fit_on": "train cells only",
              "prefilter": "highest-variance genes on train cells, then PCA"}
    return np.asarray(coords, dtype=np.float64), names, record


def _hallmark_sets():
    if eb.file_sha256(HALLMARK) != HALLMARK_SHA256:
        raise ValueError("the Hallmark gene-set file does not match the pinned checksum")
    sets = {}
    for line in HALLMARK.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        name, _url, *members = line.split("\t")
        sets[name] = [m for m in members if m]
    return sets


def pathway_matrices(data, train_cells):
    """Hallmark gene-set mean-expression activity, and a size-matched shuffle.

    Activity of a pathway in a cell is the mean expression of its member genes.
    Each column is standardized by its TRAIN-cell mean and sd. The shuffled
    control permutes gene->pathway membership across the union of pathway genes,
    so every pathway keeps its size and gene coverage but loses its identity.
    """
    symbol_of = [eb.gene_identifier(g)[0] for g in data["gene_ids"]]
    col_of_symbol = {}
    for col, sym in enumerate(symbol_of):
        if sym is not None and sym not in col_of_symbol:
            col_of_symbol[sym] = col
    sets = _hallmark_sets()
    names = sorted(sets)
    members = {n: sorted({col_of_symbol[s] for s in sets[n] if s in col_of_symbol}) for n in names}
    names = [n for n in names if members[n]]
    union = sorted({c for n in names for c in members[n]})
    rng = np.random.default_rng(int.from_bytes(b"cell-pick-hallmark-shuffle", "big") % (2 ** 32))
    perm = dict(zip(union, rng.permutation(union).tolist()))
    shuffled = {n: [perm[c] for c in members[n]] for n in names}

    def activity(assign):
        mat = data["matrix"]
        out = np.empty((mat.shape[0], len(names)), dtype=np.float64)
        for j, n in enumerate(names):
            cols = assign[n]
            block = mat[:, cols]
            out[:, j] = np.nanmean(np.where(np.isfinite(block), block, np.nan), axis=1)
        mu = out[train_cells].mean(axis=0)
        sd = out[train_cells].std(axis=0)
        sd = np.where(sd < 1e-8, 1.0, sd)
        return (out - mu) / sd

    real = activity(members)
    shuf = activity(shuffled)
    record = {"kind": "hallmark_activity", "hallmark_sha256": HALLMARK_SHA256,
              "n_pathways": len(names), "n_genes_in_any_pathway": len(union),
              "standardized_on": "train cells only",
              "shuffle": "gene->pathway membership permuted across the pathway-gene union; size and coverage preserved"}
    return np.asarray(real, dtype=np.float64), np.asarray(shuf, dtype=np.float64), names, record


def _fit_rep(data_rep, tr, donor_of_cell, pos, gene_counts):
    finals, choice, _folds, _plan = eb.select_and_fit(
        data_rep, tr, donor_of_cell, SEED + int(pos), None,
        equations=(E2,), gene_counts=gene_counts)
    return finals["real"], choice[E2]


def _predict_rep(fit, data_rep, rows, choice, matrix=None):
    if matrix is None:
        matrix = data_rep["matrix"]
    return fit.predict(data_rep, rows, matrix, E2, choice["n_genes"], choice["tissue_penalty"],
                       [choice["alpha"]])[:, 0]


# ---------------------------------------------------------------------------
# Retrieval: nearest pretreatment profiles from training donors, in the
# train-fit factor space. The estimate is the compound-dose-0 median plus a
# support-weighted mean of neighbour residuals; it falls back to the median
# (the cell-blind baseline) when support is weak.
# ---------------------------------------------------------------------------
def _train_radius(coords):
    if coords.shape[0] < 2:
        return float("inf")
    sq = (coords[:, None, :] - coords[None, :, :]) ** 2
    dist = np.sqrt(sq.sum(axis=2))
    np.fill_diagonal(dist, np.inf)
    return float(np.median(dist.min(axis=1)))


def retrieval_predict(embed, data, tr0, eval_cells, dose_median0):
    """Per eval cell: (prediction, evidence). ``tr0`` are this compound's
    training rows at dose code 0; ``embed`` is the factor embedding."""
    train_cells = data["cell_index"][tr0]
    y = data["responses"][tr0]
    resid = y - dose_median0
    ref = embed[train_cells]
    radius = _train_radius(ref)
    preds = np.empty(eval_cells.size, dtype=np.float64)
    evidence = []
    for i, cell in enumerate(eval_cells):
        q = embed[cell]
        dist = np.sqrt(((ref - q) ** 2).sum(axis=1))
        order = np.argsort(dist, kind="mergesort")
        within = [j for j in order if dist[j] <= radius][:RETRIEVAL_MAX_NEIGHBORS]
        support = len(within)
        if support >= RETRIEVAL_MIN_SUPPORT:
            w = 1.0 / (dist[within] + 1e-9)
            preds[i] = dose_median0 + float(np.average(resid[within], weights=w))
            fallback = False
        else:
            preds[i] = dose_median0
            fallback = True
        top = order[:3]
        evidence.append({
            "support": support, "fallback": fallback, "radius": radius,
            "n_train_candidates": int(ref.shape[0]),
            "nearest_similarity": float(1.0 / (1.0 + dist[top[0]])) if top.size else None,
            "neighbors": [{"train_cell": int(train_cells[j]),
                           "similarity": float(1.0 / (1.0 + dist[j])),
                           "residual_log2fc": float(resid[j])} for j in top],
        })
    return preds, evidence


# ---------------------------------------------------------------------------
# Per-compound work (predictions for every method at dose code 0)
# ---------------------------------------------------------------------------
_STATE = {}


def _compound_job(job):
    import donor_signal_diagnostic as dsd  # noqa: E402
    pos, tr, ev = job
    data = _STATE["data"]
    donor_of_cell = _STATE["donor_of_cell"]
    dose_code = _STATE.get("dose_code", DOSE_CODE)
    started = time.perf_counter()

    train_donors = {donor_of_cell[int(c)] for c in np.unique(data["cell_index"][tr])}
    eval_donors = {donor_of_cell[int(c)] for c in np.unique(data["cell_index"][ev])}
    if train_donors & eval_donors:
        raise AssertionError(f"compound {pos}: an evaluation donor group is in the fit rows")

    ctd_global = _STATE.get("code_to_dose_global")
    ev0 = ev[data["codes"][ev] == dose_code]
    ev0 = ev0[np.isfinite(data["responses"][ev0])]
    if ev0.size == 0:
        # No eval cell at this dose: this compound is not scored here, but its
        # dose-independent E2 model still belongs in the exportable bundle so the
        # exported model covers every compound eligible at any dose. Fit only the
        # expression model (the scoring predictions below need eval rows).
        expr_fit, expr_choice = _fit_rep(data, tr, donor_of_cell, pos, EXPRESSION_COUNTS)
        return {
            "model_only": True,
            "position": int(pos),
            "broad_id": _STATE["compound_labels"][int(pos)],
            "expr_model": serialize_expression_model(expr_fit, expr_choice, data, tr, ctd_global),
            "n_train_cells": int(np.unique(data["cell_index"][tr]).size),
            "n_train_donor_groups": len({donor_of_cell[int(c)] for c in np.unique(data["cell_index"][tr])}),
        }
    eval_cells = data["cell_index"][ev0]
    y = data["responses"][ev0]

    tr0 = tr[data["codes"][tr] == dose_code]
    tr0 = tr0[np.isfinite(data["responses"][tr0])]
    dose_median0 = float(np.median(data["responses"][tr0])) if tr0.size else float("nan")

    preds, choices = {}, {}

    # baseline 1: compound-dose median (cell-blind)
    e0 = dsd.DrugSpecificModel("compound_dose_median").fit(data, tr)
    preds["dose_median"] = e0.predict(data, ev0)
    # baseline 2: tissue-aware
    tissue_fit, tissue_choice = _fit_rep_equation(data, tr, donor_of_cell, pos, E1)
    preds["tissue"] = tissue_fit.predict(data, ev0, data["matrix"], E1, tissue_choice["n_genes"],
                                         tissue_choice["tissue_penalty"], [tissue_choice["alpha"]])[:, 0]
    choices["tissue"] = _clean_choice(tissue_choice)

    # cell-profile method 1: screened expression (E2) + the two falsification controls
    expr_fit, expr_choice = _fit_rep(data, tr, donor_of_cell, pos, EXPRESSION_COUNTS)
    choices["expression"] = _clean_choice(expr_choice)
    preds["expression"] = _predict_rep(expr_fit, data, ev0, expr_choice)
    preds["expression_constant"] = _predict_rep(expr_fit, data, ev0, expr_choice, _STATE["const_matrix"])
    preds["expression_wrong_donor"] = _predict_rep(expr_fit, data, ev0, expr_choice, _STATE["wrong_matrix"])
    # the exportable, dose-independent E2 model for this compound (Part 1 bundle)
    expr_model = serialize_expression_model(expr_fit, expr_choice, data, tr, ctd_global)

    # cell-profile method 2: PCA factors
    data_fac = dict(data, matrix=_STATE["factor_matrix"])
    fac_fit, fac_choice = _fit_rep(data_fac, tr, donor_of_cell, pos, FACTOR_COUNTS)
    choices["factors"] = _clean_choice(fac_choice)
    preds["factors"] = _predict_rep(fac_fit, data_fac, ev0, fac_choice)

    # cell-profile method 3: hallmark pathways, with a size-matched shuffle control
    data_path = dict(data, matrix=_STATE["pathway_matrix"])
    path_fit, path_choice = _fit_rep(data_path, tr, donor_of_cell, pos, PATHWAY_COUNTS)
    choices["pathways"] = _clean_choice(path_choice)
    preds["pathways"] = _predict_rep(path_fit, data_path, ev0, path_choice)
    data_pshuf = dict(data, matrix=_STATE["pathway_shuffled_matrix"])
    pshuf_fit, pshuf_choice = _fit_rep(data_pshuf, tr, donor_of_cell, pos, PATHWAY_COUNTS)
    choices["pathways_shuffled"] = _clean_choice(pshuf_choice)
    preds["pathways_shuffled"] = _predict_rep(pshuf_fit, data_pshuf, ev0, pshuf_choice)

    # cell-profile method 4: retrieval
    preds["retrieval"], retrieval_evidence = retrieval_predict(
        _STATE["factor_matrix"], data, tr0, eval_cells, dose_median0)

    return {
        "position": int(pos),
        "cells": eval_cells.astype(np.int64),
        "rows": ev0.astype(np.int64),
        "y": y.astype(np.float64),
        "preds": {m: np.asarray(preds[m], dtype=np.float64) for m in METHODS},
        "choices": choices,
        "dose_median0": dose_median0,
        "expr_model": expr_model,
        "broad_id": _STATE["compound_labels"][int(pos)],
        "retrieval_evidence": retrieval_evidence,
        "n_train_rows": int(tr.size), "n_train_cells": int(np.unique(data["cell_index"][tr]).size),
        "n_train_donor_groups": len(train_donors),
        "n_eval_cells": int(eval_cells.size),
        "seconds": time.perf_counter() - started,
    }


def _fit_rep_equation(data, tr, donor_of_cell, pos, equation):
    finals, choice, _f, _p = eb.select_and_fit(
        data, tr, donor_of_cell, SEED + int(pos), None, equations=(equation,))
    return finals["real"], choice[equation]


def _clean_choice(choice):
    return {"n_genes": choice["n_genes"], "alpha": choice["alpha"],
            "inner_cv_row_mae": choice["inner_cv_row_mae"], "n_settings": choice["n_settings"]}


def _init_worker(state):
    _STATE.update(state)


def run_compounds(jobs, state, workers):
    if workers <= 1:
        _init_worker(state)
        return [_compound_job(j) for j in jobs]
    import multiprocessing as mp

    _STATE.update(state)
    ctx = mp.get_context("fork")
    with ctx.Pool(workers) as pool:
        return pool.map(_compound_job, jobs, chunksize=1)


# ---------------------------------------------------------------------------
# Panels and scoring
# ---------------------------------------------------------------------------
def build_panels(cell_to_compounds, cell_positions):
    """Outcome-blind panels: membership depends only on which (compound, cell)
    pairs were measured, never on the value."""
    panels = {}
    for cell in sorted(cell_to_compounds):
        pool = sorted(cell_to_compounds[cell])
        if len(pool) < PANEL_SIZE:
            continue
        rng = np.random.default_rng(SEED + int(cell_positions[cell]))
        cell_panels = []
        for _ in range(R_PANELS):
            pick = rng.choice(len(pool), size=PANEL_SIZE, replace=False)
            cell_panels.append([pool[i] for i in sorted(pick)])
        panels[cell] = cell_panels
    return panels


SELECT_DECIMALS = 9  # quantization grid for ranking: sub-1e-9 gaps are true ties


def pick_indices(pred):
    """The PICKS strongest (lowest predicted log2 fold change). NaN never picked.

    Predictions are quantized to ``SELECT_DECIMALS`` decimals before ranking so a
    gap below 1e-9 (a tie far below any measurable response) is broken by panel
    position, not float-rounding noise. This keeps the three picks identical in
    the training run, the exported bundle, and any other machine's arithmetic."""
    arr = np.where(np.isfinite(pred), pred, np.inf).astype(np.float64)
    order = np.argsort(np.round(arr, SELECT_DECIMALS), kind="mergesort")
    return order[:PICKS]


def score_panels(panels, measured, method_pred):
    """Per (method, cell): mean over panels of the mean measured log2FC of the
    3 picks. Also oracle/random references and per-panel detail for the change
    analysis."""
    cell_scores = {m: {} for m in METHODS}
    oracle = {}
    random_ref = {}
    detail = []  # (cell, panel_idx, {method: (picks tuple, score, hit)})
    for cell, cell_panels in panels.items():
        per_method = {m: [] for m in METHODS}
        orc, rnd = [], []
        for p_idx, panel in enumerate(cell_panels):
            yv = np.array([measured[(cell, c)] for c in panel], dtype=np.float64)
            orc.append(float(np.sort(yv)[:PICKS].mean()))
            rnd.append(float(yv.mean()))
            row = {}
            for m in METHODS:
                pv = np.array([method_pred[m][(cell, c)] for c in panel], dtype=np.float64)
                idx = pick_indices(pv)
                picks = tuple(panel[i] for i in idx)
                score = float(yv[idx].mean())
                hit = bool(yv[idx].min() <= ACTIVE_LOG2FC)
                per_method[m].append(score)
                row[m] = {"picks": picks, "score": score, "hit": hit}
            detail.append((cell, p_idx, row))
        for m in METHODS:
            cell_scores[m][cell] = float(np.mean(per_method[m]))
        oracle[cell] = float(np.mean(orc))
        random_ref[cell] = float(np.mean(rnd))
    return cell_scores, oracle, random_ref, detail


def donor_macro(cell_values, donor_of_cell):
    by_donor = defaultdict(list)
    for cell, v in cell_values.items():
        by_donor[donor_of_cell[int(cell)]].append(v)
    donor_means = {d: float(np.mean(vs)) for d, vs in by_donor.items()}
    return donor_means, float(np.mean(list(donor_means.values())))


def paired_bootstrap(cell_scores, donor_of_cell, comparisons, extra=None, n_boot=N_BOOT, seed=SEED):
    """Resample the eval donor groups jointly for every method; percentile 95%."""
    donor_cells = defaultdict(list)
    for cell in next(iter(cell_scores.values())):
        donor_cells[donor_of_cell[int(cell)]].append(cell)
    donors = sorted(donor_cells)
    extra = extra or {}
    per_method_donor = {}
    for m in cell_scores:
        per_method_donor[m] = {d: float(np.mean([cell_scores[m][c] for c in donor_cells[d]])) for d in donors}
    for name, values in extra.items():
        per_method_donor[name] = {d: float(np.mean([values[c] for c in donor_cells[d]])) for d in donors}
    rng = np.random.default_rng(seed)
    draws = {label: [] for label in comparisons}
    D = len(donors)
    for _ in range(int(n_boot)):
        pick = rng.integers(0, D, size=D)
        sampled = [donors[i] for i in pick]
        means = {m: float(np.mean([per_method_donor[m][d] for d in sampled])) for m in per_method_donor}
        for label, (a, b) in comparisons.items():
            draws[label].append(means[a] - means[b])
    out = {}
    for label, (a, b) in comparisons.items():
        point_a = float(np.mean([per_method_donor[a][d] for d in donors]))
        point_b = float(np.mean([per_method_donor[b][d] for d in donors]))
        arr = np.array(draws[label], dtype=np.float64)
        out[label] = {"first": a, "second": b, "estimate": point_a - point_b,
                      "interval_95": [float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))],
                      "below_zero": bool(np.percentile(arr, 97.5) < 0.0)}
    return out


def change_analysis(detail, measured, reference="dose_median"):
    """How often each method's shortlist differs from the baseline, and whether
    the change helped (lower measured mean), hurt, or was unresolved."""
    out = {}
    for m in METHODS:
        if m == reference:
            continue
        changed = helped = hurt = unresolved = 0
        total = 0
        for _cell, _p, row in detail:
            total += 1
            if set(row[m]["picks"]) == set(row[reference]["picks"]):
                continue
            changed += 1
            diff = row[m]["score"] - row[reference]["score"]
            if diff < -TIE:
                helped += 1
            elif diff > TIE:
                hurt += 1
            else:
                unresolved += 1
        out[m] = {"n_panels": total, "n_changed": changed,
                  "change_rate": changed / total if total else None,
                  "helped": helped, "hurt": hurt, "unresolved": unresolved,
                  "help_rate_given_change": helped / changed if changed else None}
    return out


def activity_hit_rates(detail):
    out = {}
    for m in METHODS:
        hits = sum(1 for _c, _p, row in detail if row[m]["hit"])
        total = len(detail)
        out[m] = {"n_panels": total, "n_with_active_pick": hits,
                  "hit_rate": hits / total if total else None}
    return out


# ---------------------------------------------------------------------------
# The experiment
# ---------------------------------------------------------------------------
def run_experiment(warehouse=None, out_dir=OUT_DIR, workers=4, limit=None, n_boot=N_BOOT,
                   dose_code=DOSE_CODE, write_bundle=None, bundle_dir=None):
    import interaction_network as inet  # noqa: E402

    started = time.perf_counter()
    plan, plan_sha = load_plan()
    frame, partition, data, masks, excluded = eb.load_data(warehouse)
    donor_of_cell = list(frame["donor_groups"])
    cell_positions = {int(c): int(c) for c in range(len(donor_of_cell))}

    train_cells = np.unique(data["cell_index"][np.flatnonzero(masks["train"])])
    eval_cells_all = np.unique(data["cell_index"][np.flatnonzero(masks["eval"])])

    # global, train-only representations and the two control matrices
    factor_mat, factor_names, factor_record = factor_matrix(data, train_cells)
    pathway_mat, pathway_shuf, pathway_names, pathway_record = pathway_matrices(data, train_cells)
    train_mean = np.nanmean(np.where(np.isfinite(data["matrix"][train_cells]),
                                     data["matrix"][train_cells], np.nan), axis=0)
    train_mean = np.where(np.isfinite(train_mean), train_mean, 0.0)
    const_matrix = data["matrix"].copy()
    const_matrix[eval_cells_all] = train_mean
    wrong_matrix, wrong_record = eb.shuffled_matrix(data, [int(c) for c in eval_cells_all], SEED)

    jobs, eligibility_excluded = eb.eligible_drugs(data, masks, donor_of_cell)
    if limit:
        jobs = jobs[: int(limit)]

    state = {"data": data, "donor_of_cell": donor_of_cell, "factor_matrix": factor_mat,
             "pathway_matrix": pathway_mat, "pathway_shuffled_matrix": pathway_shuf,
             "const_matrix": const_matrix, "wrong_matrix": wrong_matrix, "dose_code": dose_code,
             "compound_labels": list(frame["compound_labels"]),
             "code_to_dose_global": global_code_to_dose(data)}
    t_fit = time.perf_counter()
    results = [r for r in run_compounds(jobs, state, workers) if r is not None]
    fit_seconds = time.perf_counter() - t_fit

    # assemble the (cell, compound) prediction/measurement table at dose code 0
    measured = {}
    method_pred = {m: {} for m in METHODS}
    cell_to_compounds = defaultdict(set)
    per_compound = []
    retrieval_cards = {}
    bundle_models = []
    for res in results:
        pos = res["position"]
        if res.get("model_only"):
            # eligible at another dose but not scored here: its dose-independent
            # model still goes in the bundle so the export covers every compound
            bundle_models.append(dict(res["expr_model"], broad_id=res["broad_id"], position=pos))
            continue
        for i, cell in enumerate(res["cells"]):
            cell = int(cell)
            measured[(cell, pos)] = float(res["y"][i])
            cell_to_compounds[cell].add(pos)
            for m in METHODS:
                method_pred[m][(cell, pos)] = float(res["preds"][m][i])
            retrieval_cards[(cell, pos)] = res["retrieval_evidence"][i]
        bundle_models.append(dict(res["expr_model"], broad_id=res["broad_id"], position=pos))
        per_compound.append({
            "broad_id": frame["compound_labels"][pos], "position": pos,
            "n_eval_cells": res["n_eval_cells"], "n_train_cells": res["n_train_cells"],
            "n_train_donor_groups": res["n_train_donor_groups"], "choices": res["choices"],
            "dose_median_log2fc_code0": res["dose_median0"]})

    panels = build_panels(cell_to_compounds, cell_positions)
    scorable_cells = sorted(panels)
    scorable_compounds = sorted({c for cell in scorable_cells for c in cell_to_compounds[cell]
                                 if len(cell_to_compounds[cell]) >= PANEL_SIZE})
    n_donor_groups = len({donor_of_cell[c] for c in scorable_cells})
    sufficient = (len(scorable_cells) >= MIN_SCORABLE_CELLS
                  and len(scorable_compounds) >= MIN_SCORABLE_COMPOUNDS)

    cell_scores, oracle, random_ref, detail = score_panels(panels, measured, method_pred)

    # donor-macro primary metric per method
    summary = {}
    for m in METHODS:
        _dm, overall = donor_macro(cell_scores[m], donor_of_cell)
        summary[m] = {"mean_measured_log2fc_of_picks": overall}
    _odm, oracle_overall = donor_macro(oracle, donor_of_cell)
    _rdm, random_overall = donor_macro(random_ref, donor_of_cell)

    # uncertainty: the registered comparisons
    comparisons = {
        "expression_vs_dose_median": ("expression", "dose_median"),
        "expression_vs_constant": ("expression", "expression_constant"),
        "expression_vs_wrong_donor": ("expression", "expression_wrong_donor"),
        "factors_vs_dose_median": ("factors", "dose_median"),
        "pathways_vs_dose_median": ("pathways", "dose_median"),
        "pathways_vs_shuffled": ("pathways", "pathways_shuffled"),
        "retrieval_vs_dose_median": ("retrieval", "dose_median"),
        "tissue_vs_dose_median": ("tissue", "dose_median"),
    }
    contrasts = paired_bootstrap(cell_scores, donor_of_cell, comparisons, n_boot=n_boot)

    # success rule
    helps = (contrasts["expression_vs_dose_median"]["below_zero"]
             and contrasts["expression_vs_constant"]["below_zero"]
             and contrasts["expression_vs_wrong_donor"]["below_zero"])
    representations_passing = []
    for m, beats_control in [("expression", True), ("factors", False),
                             ("pathways", "pathways_vs_shuffled"), ("retrieval", False)]:
        base = contrasts[f"{m}_vs_dose_median"]["below_zero"]
        if m == "expression":
            ok = helps
        elif beats_control == "pathways_vs_shuffled":
            ok = base and contrasts["pathways_vs_shuffled"]["below_zero"]
        else:
            ok = base
        if ok:
            representations_passing.append(m)

    changes = change_analysis(detail, measured)
    hits = activity_hit_rates(detail)

    payload = {
        "experiment_id": EXPERIMENT_ID, "plan_file": str(PLAN_PATH.relative_to(ROOT)),
        "plan_sha256": plan_sha, "code_commit": eb.git_commit(),
        "role": "development result: the val_donor slice was inspected by earlier experiments",
        "research_use_only": "cell-line drug-response assay; not a treatment recommendation",
        "split_manifest_sha256": partition["manifest_sha256"],
        "dose_code": dose_code, "panel_size": PANEL_SIZE, "picks": PICKS, "panels_per_cell": R_PANELS,
        "data": {
            "n_eligible_compounds": len(jobs), "eligibility_exclusions": eligibility_excluded,
            "dose_alignment_excluded_broad_ids": len(excluded),
            "n_scorable_cells": len(scorable_cells), "n_scorable_compounds": len(scorable_compounds),
            "n_scorable_donor_groups": n_donor_groups,
            "n_train_donor_groups": len({donor_of_cell[int(c)] for c in train_cells}),
            "n_panels_total": len(detail),
            "eval_disjoint_from_train": not ({donor_of_cell[int(c)] for c in eval_cells_all}
                                             & {donor_of_cell[int(c)] for c in train_cells}),
            "sufficient_evidence": bool(sufficient),
        },
        "encoder": encoder_example(frame, data),
        "representations": {"factors": factor_record, "pathways": pathway_record},
        "controls": {"constant_profile": "every eval cell set to the train-cell mean expression vector",
                     "wrong_donor_profile": wrong_record},
        "primary_metric": "donor-macro mean measured log2 fold change of the 3 picks (lower = stronger)",
        "summary": summary,
        "oracle_mean_of_3": oracle_overall, "random_pick_mean_of_3": random_overall,
        "contrasts": contrasts,
        "success": {"cell_profile_helps": bool(helps),
                    "representations_passing": representations_passing,
                    "rule": "expression beats dose_median AND beats constant AND beats wrong-donor; "
                            "pathways must also beat the shuffled control"},
        "shortlist_change": changes,
        "activity_hit": hits,
        "n_boot": int(n_boot),
        "seconds": {"total": time.perf_counter() - started, "fits": fit_seconds},
        "hardware": inet.hardware_record(), "peak_rss_mib": inet.peak_rss_mib(), "workers": workers,
        "weights_note": "feature weights are predictive associations within PRISM HTS002, not mechanisms",
    }

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "results.json").write_text(json.dumps(inet._jsonable(payload), indent=2), encoding="utf-8")
    (out_dir / "per_compound.json").write_text(json.dumps(inet._jsonable(per_compound)), encoding="utf-8")
    _save_scored_tables(out_dir, measured, method_pred, cell_scores, oracle, random_ref,
                        donor_of_cell, frame)

    # Part 1: the exportable model bundle (dose-independent) and the per-dose
    # tables a fresh process needs to reproduce predictions and the three picks.
    if write_bundle is None:
        write_bundle = (dose_code == DOSE_CODE)
    bundle_dir = Path(bundle_dir) if bundle_dir else (OUT_DIR / "bundle")
    if write_bundle:
        meta = {"experiment_id": EXPERIMENT_ID, "plan_sha256": plan_sha,
                "code_commit": eb.git_commit(),
                "split_manifest_sha256": partition["manifest_sha256"],
                "built_from_dose_code": dose_code,
                "note": "fit on the 263 train donor groups only; predicts at any dose"}
        build_bundle(bundle_models, data["gene_ids"], meta, bundle_dir)
        _save_profiles(bundle_dir, eval_cells_all, data, frame)
        payload["bundle_dir"] = str(bundle_dir.relative_to(ROOT))
    _save_verify_tables(out_dir, panels, measured, method_pred)
    payload["bundle_dir"] = payload.get("bundle_dir", str(bundle_dir.relative_to(ROOT)))
    representative = representative_cases(detail, measured, method_pred, frame, data, donor_of_cell,
                                          results, retrieval_cards)
    (out_dir / "representative-cases.json").write_text(json.dumps(inet._jsonable(representative), indent=2),
                                                       encoding="utf-8")
    payload["representative_cases"] = representative
    return payload


def _save_scored_tables(out_dir, measured, method_pred, cell_scores, oracle, random_ref,
                        donor_of_cell, frame):
    """Coded arrays for the fresh-process verify and the checkpoint. Never the
    raw expression matrices."""
    cells = sorted({c for c, _ in measured})
    comps = sorted({p for _, p in measured})
    np.savez_compressed(
        out_dir / "scored.npz",
        cells=np.array(cells, dtype=np.int64),
        comps=np.array(comps, dtype=np.int64),
        donor=np.array([donor_of_cell[c] for c in cells], dtype=object),
    )


def _save_profiles(bundle_dir, eval_cells, data, frame):
    """The held-out cells' pretreatment profiles aligned to the model gene order,
    so the fresh predictor can read a real profile as an 'upload'. Git-ignored
    (licensed expression lives only under .data-cache)."""
    bundle_dir = Path(bundle_dir)
    eval_cells = np.asarray(sorted(int(c) for c in eval_cells), dtype=np.int64)
    matrix = np.asarray(data["matrix"][eval_cells], dtype=np.float64)
    np.savez_compressed(
        bundle_dir / "profiles.npz",
        cells=eval_cells,
        cell_labels=np.array([frame["cell_labels"][c] for c in eval_cells], dtype=object),
        matrix=matrix,
    )


def _save_verify_tables(out_dir, panels, measured, method_pred):
    """Per-dose arrays for the fresh-process reproduction: the panels, the
    measured response, and the run's expression and drug-and-dose predictions for
    every (cell, compound) that entered a panel. Predictions only (no raw RNA)."""
    out_dir = Path(out_dir)
    pairs = sorted({(int(cell), int(c)) for cell in panels for panel in panels[cell] for c in panel})
    cells = np.array([a for a, _ in pairs], dtype=np.int64)
    comps = np.array([b for _, b in pairs], dtype=np.int64)
    np.savez_compressed(
        out_dir / "verify_predictions.npz",
        cells=cells, comps=comps,
        measured=np.array([measured[(a, b)] for a, b in pairs], dtype=np.float64),
        expr_pred=np.array([method_pred["expression"][(a, b)] for a, b in pairs], dtype=np.float64),
        dose_pred=np.array([method_pred["dose_median"][(a, b)] for a, b in pairs], dtype=np.float64),
    )
    panels_out = {str(cell): [[int(c) for c in panel] for panel in panels[cell]] for cell in panels}
    (out_dir / "panels.json").write_text(json.dumps(panels_out), encoding="utf-8")


# ---------------------------------------------------------------------------
# Representative cases: one where the cell profile helped, one where it hurt,
# with measured numbers and the model evidence that moved the rank.
# ---------------------------------------------------------------------------
def representative_cases(detail, measured, method_pred, frame, data, donor_of_cell, results, cards):
    helped = hurt = None
    for cell, p_idx, row in detail:
        if set(row["expression"]["picks"]) == set(row["dose_median"]["picks"]):
            continue
        diff = row["expression"]["score"] - row["dose_median"]["score"]
        case = _case_record(cell, p_idx, row, measured, frame, data, donor_of_cell, results, cards)
        if diff < -TIE and helped is None:
            helped = case
        elif diff > TIE and hurt is None:
            hurt = case
        if helped and hurt:
            break
    return {"helped": helped, "hurt": hurt,
            "note": "feature contributions are model explanations, not mechanisms"}


def _case_record(cell, p_idx, row, measured, frame, data, donor_of_cell, results, cards):
    expr_picks = set(row["expression"]["picks"])
    base_picks = set(row["dose_median"]["picks"])
    swapped_in = sorted(expr_picks - base_picks)
    swapped_out = sorted(base_picks - expr_picks)

    def describe(comp):
        card = cards.get((cell, comp), {})
        return {"broad_id": frame["compound_labels"][comp],
                "measured_log2fc": measured[(cell, comp)],
                "retrieval_support": card.get("support"), "retrieval_fallback": card.get("fallback")}

    return {
        "cell_label": frame["cell_labels"][cell], "donor_group": donor_of_cell[int(cell)],
        "panel_index": p_idx,
        "expression_pick_score": row["expression"]["score"],
        "dose_median_pick_score": row["dose_median"]["score"],
        "difference_log2fc": row["expression"]["score"] - row["dose_median"]["score"],
        "compounds_cell_profile_added": [describe(c) for c in swapped_in],
        "compounds_cell_profile_dropped": [describe(c) for c in swapped_out],
        "cell_profile_picks": [describe(c) for c in sorted(expr_picks)],
        "dose_only_picks": [describe(c) for c in sorted(base_picks)],
    }


# ---------------------------------------------------------------------------
# Part 4b: the two-column "My case" comparison. Three picks from drug and dose
# beside three picks using this cell's profile, with a reason for every
# substitution. Experimental; development only.
# ---------------------------------------------------------------------------
EXPERIMENTAL_LABEL = ("EXPERIMENTAL ranking — development result on PRISM HTS002 (cell-line viability), "
                      "research use only, not a treatment recommendation")


def two_column_comparison(cell_label, panel, direction="stronger response = lower log2 fold change"):
    """Format one held-out cell's 10-compound panel as two shortlists.

    ``panel`` is a list of dicts with ``compound`` and the two predictions
    ``dose_median_pred`` and ``expression_pred`` (lower = predicted stronger),
    optional ``measured`` log2 fold change, and optional ``top_genes`` (a list of
    ``[gene_id, weight]``) explaining the cell-profile rank. Picks are the 3
    strongest predicted by each method. Every compound the cell profile adds
    (and the one it drops in its place) gets a plain reason."""
    def strongest(key):
        ok = [r for r in panel if r.get(key) is not None and math.isfinite(r[key])]
        return [r["compound"] for r in sorted(ok, key=lambda r: r[key])[:PICKS]]

    dose_picks = strongest("dose_median_pred")
    cell_picks = strongest("expression_pred")
    by_id = {r["compound"]: r for r in panel}

    def describe(cid, method_key):
        r = by_id[cid]
        return {"compound": cid, "predicted_log2fc": r.get(method_key),
                "measured_log2fc": r.get("measured")}

    added = [c for c in cell_picks if c not in dose_picks]
    dropped = [c for c in dose_picks if c not in cell_picks]
    substitutions = []
    for i, cid in enumerate(added):
        out_id = dropped[i] if i < len(dropped) else None
        genes = by_id[cid].get("top_genes") or []
        gene_text = ", ".join(f"{g}" for g, _w in genes[:3]) if genes else "the cell's expression profile"
        reason = (f"this cell's profile predicts a stronger response for {cid} "
                  + (f"than for {out_id}" if out_id else "")
                  + f"; the rank is driven by {gene_text}")
        substitutions.append({"added": cid, "dropped": out_id, "reason": reason,
                              "explanation_is_model_not_mechanism": True})
    return {
        "label": EXPERIMENTAL_LABEL, "cell": cell_label, "direction": direction,
        "three_picks_from_drug_and_dose": [describe(c, "dose_median_pred") for c in dose_picks],
        "three_picks_using_this_cell_profile": [describe(c, "expression_pred") for c in cell_picks],
        "substitutions": substitutions,
        "no_substitution": not substitutions,
        "picks_identical": set(dose_picks) == set(cell_picks),
    }


def synthetic_comparison_example():
    """A committable, coded example that drives the workspace panel without any
    licensed data. Numbers are illustrative, not measured."""
    panel = [
        {"compound": "BRD-A-0001", "dose_median_pred": -0.4, "expression_pred": -0.5, "measured": -0.3},
        {"compound": "BRD-A-0002", "dose_median_pred": -1.8, "expression_pred": -1.9, "measured": -2.0},
        {"compound": "BRD-A-0003", "dose_median_pred": -1.5, "expression_pred": -2.6, "measured": -2.7},
        {"compound": "BRD-A-0004", "dose_median_pred": -1.2, "expression_pred": -1.0, "measured": -0.9},
        {"compound": "BRD-A-0005", "dose_median_pred": -0.2, "expression_pred": -0.1, "measured": 0.0},
        {"compound": "BRD-A-0006", "dose_median_pred": -0.9, "expression_pred": -2.0, "measured": -2.1,
         "top_genes": [["ERBB2 (2064)", 0.41], ["GRB7 (2886)", 0.22]]},
        {"compound": "BRD-A-0007", "dose_median_pred": -0.6, "expression_pred": -0.7, "measured": -0.5},
        {"compound": "BRD-A-0008", "dose_median_pred": -0.3, "expression_pred": -0.2, "measured": -0.4},
        {"compound": "BRD-A-0009", "dose_median_pred": -0.1, "expression_pred": 0.1, "measured": 0.2},
        {"compound": "BRD-A-0010", "dose_median_pred": -0.5, "expression_pred": -0.6, "measured": -0.7},
    ]
    out = two_column_comparison("CODED-LINE-EXAMPLE (synthetic)", panel)
    out["synthetic"] = True
    out["note"] = ("Illustrative coded example for the workspace; not measured data. Drug-and-dose alone picks "
                   "BRD-A-0002/0003/0004; using the cell profile swaps in BRD-A-0006 (an ERBB2-high line) over "
                   "BRD-A-0004.")
    return out


# ---------------------------------------------------------------------------
# Exportable model bundle. The fitted E2 expression model and the drug-and-dose
# baseline for every eligible compound, serialized so a fresh process with no
# training code can reproduce the predictions and the three picks. The E2 model
# is fit across all doses (dose enters only through the standardized z term), so
# one bundle predicts at ANY dose: the middle-dose decision is this same bundle
# evaluated at dose code 2.
# ---------------------------------------------------------------------------
BUNDLE_FORMAT = "qhl-cell-pick-model/1"


def global_code_to_dose(data):
    """The deterministic µM for each PRISM dose code (10/4**k), read straight off
    the data (every row at a given code shares the same µM). Used as the per-code
    dose authority so the exported model predicts at any code even for a compound
    whose own training rows happen to miss that code."""
    out = np.full(8, np.nan)
    codes = data["codes"]
    doses = data["doses"]
    y = data["responses"]
    ok = np.isfinite(y) & (codes >= 0) & (codes < 8)
    for c in np.unique(codes[ok]):
        out[int(c)] = float(np.median(doses[ok & (codes == c)]))
    return out


def serialize_expression_model(fit, choice, data, rows, code_to_dose_global=None):
    """The chosen-setting E2 weights and the drug-and-dose baseline for one
    compound, as flat float64 arrays a training-code-free predictor can apply.

    Reconstructs ``cell_pick_predict._predict_one`` exactly:
    predicted = dose_median[code] + w_X . (x_std - col_mean_X)
                                  + w_Xz . (x_std*z - col_mean_Xz)."""
    k = int(choice["n_genes"])
    alpha = float(choice["alpha"])
    pos_k = fit.position[k]                              # positions within fit.cols
    gene_cols = fit.cols[pos_k].astype(np.int64)         # indices into data["gene_ids"]
    coef, subset, cols = fit.coefficients(E2, k, 1.0, [alpha])
    where = {int(c): i for i, c in enumerate(subset)}
    w_X = coef[[where[int(c)] for c in cols["X"]], 0]
    w_Xz = coef[[where[int(c)] for c in cols["Xz"]], 0]
    lay = fit.layout()
    cm_X = fit.col_mean[lay["X"][pos_k]]
    cm_Xz = fit.col_mean[lay["Xz"][pos_k]]
    rows = np.asarray(rows, dtype=np.int64)
    codes = data["codes"][rows]
    doses = data["doses"][rows]
    y = data["responses"][rows]
    ok = np.isfinite(y) & (codes >= 0) & (codes < 8)
    code_to_dose = np.full(8, np.nan)
    for c in np.unique(codes[ok]):
        sel = ok & (codes == c)
        code_to_dose[c] = float(np.median(doses[sel]))
    # fall back to the deterministic global µM for any code this compound's own
    # training rows miss, so the model still predicts there (dose is per-code fixed)
    if code_to_dose_global is not None:
        miss = ~np.isfinite(code_to_dose)
        code_to_dose[miss] = np.asarray(code_to_dose_global, dtype=np.float64)[miss]
    return {
        "n_genes": k, "alpha": alpha,
        "gene_cols": gene_cols,
        "w_X": np.asarray(w_X, dtype=np.float64), "w_Xz": np.asarray(w_Xz, dtype=np.float64),
        "x_mu": fit.x_mu[pos_k].astype(np.float64), "x_sd": fit.x_sd[pos_k].astype(np.float64),
        "x_med": fit.x_med[pos_k].astype(np.float64),
        "cm_X": np.asarray(cm_X, dtype=np.float64), "cm_Xz": np.asarray(cm_Xz, dtype=np.float64),
        "z_mu": float(fit.z_mu), "z_sd": float(fit.z_sd),
        "dose_median": np.asarray(fit.dose_median, dtype=np.float64),
        "code_to_dose": code_to_dose,
    }


def build_bundle(models, gene_ids, meta, bundle_dir):
    """Write the portable model bundle. ``models`` is a list of
    ``{"broad_id","position", <serialize_expression_model fields>}`` in order."""
    bundle_dir = Path(bundle_dir)
    bundle_dir.mkdir(parents=True, exist_ok=True)
    gene_ids = [str(g) for g in gene_ids]
    (bundle_dir / "gene_ids.txt").write_text("\n".join(gene_ids), encoding="utf-8")
    comp_k = np.array([m["n_genes"] for m in models], dtype=np.int64)
    cat = lambda key: (np.concatenate([np.asarray(m[key]) for m in models])
                       if models else np.zeros(0))
    arrays = {
        "comp_pos": np.array([m["position"] for m in models], dtype=np.int64),
        "comp_k": comp_k,
        "gene_cols": cat("gene_cols").astype(np.int64),
        "w_X": cat("w_X").astype(np.float64), "w_Xz": cat("w_Xz").astype(np.float64),
        "x_mu": cat("x_mu").astype(np.float64), "x_sd": cat("x_sd").astype(np.float64),
        "x_med": cat("x_med").astype(np.float64),
        "cm_X": cat("cm_X").astype(np.float64), "cm_Xz": cat("cm_Xz").astype(np.float64),
        "z_mu": np.array([m["z_mu"] for m in models], dtype=np.float64),
        "z_sd": np.array([m["z_sd"] for m in models], dtype=np.float64),
        "dose_median": np.stack([m["dose_median"] for m in models]) if models else np.zeros((0, 8)),
        "code_to_dose": np.stack([m["code_to_dose"] for m in models]) if models else np.zeros((0, 8)),
    }
    np.savez(bundle_dir / "arrays.npz", **arrays)
    compounds = [{"broad_id": m["broad_id"], "position": int(m["position"]),
                  "n_genes_chosen": int(m["n_genes"]), "alpha": float(m["alpha"]),
                  "codes_with_dose": {int(c): float(m["code_to_dose"][c])
                                      for c in range(8) if math.isfinite(m["code_to_dose"][c])}}
                 for m in models]
    (bundle_dir / "compounds.json").write_text(json.dumps(compounds, indent=2), encoding="utf-8")
    manifest = dict(meta)
    manifest.update({
        "bundle_format": BUNDLE_FORMAT,
        "encoder_version": ENCODER_VERSION,
        "units": EXPRESSION_UNITS, "source": EXPRESSION_SOURCE,
        "n_model_genes": len(gene_ids), "n_compounds": len(models),
        "gene_ids_sha256": hashlib.sha256("\n".join(gene_ids).encode("utf-8")).hexdigest(),
        "arrays_sha256": file_sha256(bundle_dir / "arrays.npz"),
        "method": "FamilyFit E2 (screened-gene ridge with a gene x dose term); predicts at any dose",
        "baseline": "dose_median[code] (compound-and-dose median, cell-blind)",
        "research_use_only": "cell-line drug-response model; not a treatment recommendation",
    })
    (bundle_dir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return bundle_dir


# ---------------------------------------------------------------------------
# Checkpoint: freeze the decision table and verify it reloads in a fresh process
# ---------------------------------------------------------------------------
def save_checkpoint(payload, out_dir=OUT_DIR, checkpoint_dir=CHECKPOINT_DIR):
    checkpoint_dir = Path(checkpoint_dir)
    if checkpoint_dir.exists():
        raise FileExistsError(f"{checkpoint_dir} exists; checkpoints are write-once")
    checkpoint_dir.mkdir(parents=True)
    summary = {m: payload["summary"][m]["mean_measured_log2fc_of_picks"] for m in METHODS}
    frozen = {
        "checkpoint_format": CHECKPOINT_FORMAT, "experiment_id": EXPERIMENT_ID,
        "plan_sha256": payload["plan_sha256"], "code_commit": payload["code_commit"],
        "split_manifest_sha256": payload["split_manifest_sha256"],
        "dose_code": payload.get("dose_code", DOSE_CODE), "primary_metric": payload["primary_metric"],
        "summary_donor_macro": summary,
        "oracle_mean_of_3": payload["oracle_mean_of_3"],
        "random_pick_mean_of_3": payload["random_pick_mean_of_3"],
        "contrasts": {k: {"estimate": v["estimate"], "interval_95": v["interval_95"],
                          "below_zero": v["below_zero"]} for k, v in payload["contrasts"].items()},
        "success": payload["success"], "encoder_version": ENCODER_VERSION,
    }
    body = json.dumps(frozen, sort_keys=True, indent=2)
    (checkpoint_dir / "decision.json").write_text(body, encoding="utf-8")
    manifest = {"checkpoint_format": CHECKPOINT_FORMAT, "decision_sha256": canonical_sha256(frozen)}
    (checkpoint_dir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return checkpoint_dir


def load_checkpoint(checkpoint_dir=CHECKPOINT_DIR):
    checkpoint_dir = Path(checkpoint_dir)
    manifest = json.loads((checkpoint_dir / "manifest.json").read_text(encoding="utf-8"))
    frozen = json.loads((checkpoint_dir / "decision.json").read_text(encoding="utf-8"))
    if manifest.get("checkpoint_format") != CHECKPOINT_FORMAT:
        raise ValueError("Not a cell-pick checkpoint")
    if canonical_sha256(frozen) != manifest["decision_sha256"]:
        raise ValueError("Checkpoint decision differs from the recorded SHA-256")
    return frozen


def verify_checkpoint_fresh(checkpoint_dir=CHECKPOINT_DIR):
    """Reload the frozen decision in a brand-new interpreter (no training module
    imported) and confirm the summary survives byte-for-byte."""
    script = (
        "import json, sys, hashlib\n"
        "from pathlib import Path\n"
        f"d = Path({str(checkpoint_dir)!r})\n"
        "m = json.loads((d/'manifest.json').read_text())\n"
        "frozen = json.loads((d/'decision.json').read_text())\n"
        "blob = json.dumps(frozen, sort_keys=True, separators=(',',':')).encode()\n"
        "got = hashlib.sha256(blob).hexdigest()\n"
        "assert got == m['decision_sha256'], 'hash mismatch'\n"
        "print(json.dumps(frozen['summary_donor_macro']))\n"
    )
    import subprocess
    proc = subprocess.run([sys.executable, "-I", "-c", script], capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"fresh-process verify failed: {proc.stderr.strip()}")
    return json.loads(proc.stdout)


def _checkpoint_dir_for(dose_code):
    if dose_code == DOSE_CODE:
        return CHECKPOINT_DIR
    return CHECKPOINT_DIR.with_name(f"{CHECKPOINT_DIR.name}-dose-{dose_code}")


def reproduce_from_bundle(dose_code=DOSE_CODE, bundle_dir=None, run_dir=None):
    """Run the standalone, training-code-free reproducer (``python -I``) and
    write its receipt beside the dose run. Confirms the exported bundle
    reproduces the run's predictions and 3 picks for every saved panel."""
    bundle_dir = Path(bundle_dir) if bundle_dir else (OUT_DIR / "bundle")
    run_dir = Path(run_dir) if run_dir else (OUT_DIR if dose_code == DOSE_CODE
                                             else OUT_DIR / f"dose-{dose_code}")
    import subprocess
    script = ROOT / "src" / "cell_pick_reproduce.py"
    proc = subprocess.run([sys.executable, "-I", str(script), "--bundle", str(bundle_dir),
                           "--run-dir", str(run_dir), "--dose-code", str(dose_code)],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"reproduction failed: {proc.stderr.strip()}")
    receipt = json.loads(proc.stdout)
    (run_dir / "reproduction-receipt.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    return receipt


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser(description="cell-pick-1 drug-response decision experiment")
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("run", help="fit on train, score the held-out decision")
    run.add_argument("--workers", type=int, default=4)
    run.add_argument("--limit", type=int, default=None)
    run.add_argument("--n-boot", type=int, default=N_BOOT)
    run.add_argument("--dose-code", type=int, default=DOSE_CODE,
                     help="PRISM dose code to score (0 = ~10 uM, the registered primary)")
    run.add_argument("--checkpoint", action="store_true", help="freeze + fresh-process verify")
    run.add_argument("--reproduce", action="store_true",
                     help="after the run, reproduce predictions + 3 picks from the bundle in a fresh process")
    sub.add_parser("verify", help="reload the frozen decision in a fresh process")
    rep = sub.add_parser("reproduce", help="reproduce a dose run's predictions + 3 picks from the bundle")
    rep.add_argument("--dose-code", type=int, default=DOSE_CODE)
    sub.add_parser("encoder-example", help="show one real profile encoded")
    args = parser.parse_args(argv)

    if args.command == "run":
        out = OUT_DIR if args.dose_code == DOSE_CODE else OUT_DIR / f"dose-{args.dose_code}"
        payload = run_experiment(workers=args.workers, limit=args.limit, n_boot=args.n_boot,
                                 dose_code=args.dose_code, out_dir=out)
        print(json.dumps(payload["summary"], indent=2))
        print("cell profile helps:", payload["success"]["cell_profile_helps"])
        if args.checkpoint:
            cp = save_checkpoint(payload, checkpoint_dir=_checkpoint_dir_for(args.dose_code))
            print("checkpoint:", cp, "fresh-verify:", verify_checkpoint_fresh(cp))
        if args.reproduce:
            print("reproduction:", json.dumps(reproduce_from_bundle(args.dose_code, run_dir=out)))
        return 0
    if args.command == "verify":
        print(json.dumps(verify_checkpoint_fresh(), indent=2))
        return 0
    if args.command == "reproduce":
        print(json.dumps(reproduce_from_bundle(args.dose_code), indent=2))
        return 0
    if args.command == "encoder-example":
        frame, _p, data, _m, _e = eb.load_data()
        print(json.dumps(encoder_example(frame, data), indent=2))
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
