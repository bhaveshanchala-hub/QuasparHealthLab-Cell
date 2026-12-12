"""Which equation predicts known-drug differences between cell lines? (QHL 0.3.0)

The plan is fixed in ``experiments/equation-benchmark-0.3.0.json`` and was
committed before any fit. This module runs it on the PRISM 19Q4 HTS002 data
with DepMap 24Q4 pretreatment expression, reusing the locked partition, the
data loaders and the model definitions of ``donor_signal_diagnostic``:

``E0_dose_median``     y = m[drug, dose]
``E1_tissue``          + T a + (T z) b                       (existing drug_tissue)
``E2_expression``      + X w + (X z) v                       (existing bounded_expression)
``E3_full``            + T a + (T z) b + X w + (X z) v       (new candidate)
``E3a_full_without_dose_expression``  + T a + (T z) b + X w
``E3s_full_shuffled_expression``      E3 with each cell's expression taken from
                       another cell of the same lineage (negative control)
``G_global_ridge_256`` the existing global cell-offset ridge

``m`` is the drug's training median at the nominal dose, ``T`` the
standardized one-hot lineage of the training cells, ``X`` the standardized
expression of the genes screened inside each fit, and ``z`` the centered,
scaled log10 concentration. Every label-derived quantity (medians, gene
screening, standardization, penalties) is refit inside each donor-grouped
inner fold. One ``FamilyFit`` per drug and fold serves every equation and
setting; for one setting it equals ``DrugSpecificModel`` (tested).

Subcommands: ``plan``, ``run``, ``bundle-donors``, ``retrain``, ``predict``,
``verify-checkpoint``. Results are development results: the unseen-donor slice
was inspected before. Each drug has its own coefficients, so nothing here
predicts an unseen molecule.
"""

import argparse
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

sys.path.insert(0, str(Path(__file__).resolve().parent))

ROOT = Path(__file__).resolve().parents[1]
PLAN_PATH = ROOT / "experiments" / "equation-benchmark-0.3.0.json"
OUT_DIR = ROOT / ".data-cache" / "equation-benchmark"
CHECKPOINT_ROOT = ROOT / ".data-cache" / "checkpoints"
EXPERIMENT_ID = "qhl-equation-benchmark-0.3.0"
CHECKPOINT_FORMAT = "qhl-equation-checkpoint/1"

E0, E1, E2, E3, E3A, E3S, G = ("E0_dose_median", "E1_tissue", "E2_expression", "E3_full",
                               "E3a_full_without_dose_expression", "E3s_full_shuffled_expression",
                               "G_global_ridge_256")
EQUATIONS = (E0, E1, E2, E3, E3A, E3S, G)
DRUG_SPECIFIC = (E1, E2, E3, E3A, E3S)
ALPHAS = (1e5, 1e4, 1e3, 1e2, 1e1, 1e0)
GENE_COUNTS = (50, 200)
TISSUE_PENALTY = (1.0, 0.1, 0.01)
INNER_FOLDS = 5
SEED = 1904
SHUFFLE_SEED = 20261202
N_BOOT = 1000
DECISIONS = {"D1": (E1, E0), "D2": (E2, E1), "D3": (E3, E1), "D4": (E3A, E1), "D5": (G, E1),
             "D6": (E3, E3S), "D7": (E3, E3A), "D8": (E3, E2)}
ELIGIBILITY = {"min_train_cells": 30, "min_train_donor_groups": 10, "min_eval_cells": 10}


def file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_plan(path=PLAN_PATH):
    plan = json.loads(Path(path).read_text(encoding="utf-8"))
    if plan.get("experiment_id") != EXPERIMENT_ID:
        raise ValueError("The plan file names another experiment")
    return plan, file_sha256(path)


def git_commit():
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                              check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


# ----------------------------------------------------------------------------
# Settings: every equation's grid, in tie-breaking order
# ----------------------------------------------------------------------------
def equation_settings(equation, gene_counts=GENE_COUNTS):
    """(gene count, tissue penalty multiplier, alpha) in the order ties are broken.

    Stronger shrinkage first, then fewer genes, then the larger tissue penalty;
    a later setting must be strictly better to win (as in the 0.2.0 test).
    """
    if equation == E1:
        return [(None, 1.0, a) for a in ALPHAS]
    if equation == E2:
        return [(k, 1.0, a) for k in gene_counts for a in ALPHAS]
    if equation in (E3, E3A, E3S):
        return [(k, lam, a) for k in gene_counts for lam in TISSUE_PENALTY for a in ALPHAS]
    raise ValueError(equation)


def blocks_of(equation):
    return {E1: ("T", "Tz"), E2: ("X", "Xz"), E3: ("T", "Tz", "X", "Xz"), E3A: ("T", "Tz", "X"),
            E3S: ("T", "Tz", "X", "Xz")}[equation]


# ----------------------------------------------------------------------------
# One drug, one set of fit rows: all drug-specific equations at once
# ----------------------------------------------------------------------------
class FamilyFit:
    """Fit everything label-derived for one drug from ``rows`` only.

    The design columns are ``[T, T z, X, X z]`` with the 200 screened genes;
    an equation and setting selects a subset of columns and a penalty per
    column (``alpha`` for expression, ``alpha * lambda_t`` for tissue).
    ``coefficients`` solves that ridge exactly through one eigendecomposition
    per (equation, gene count, tissue penalty).
    """

    def __init__(self, gene_counts=GENE_COUNTS):
        self.gene_counts = tuple(gene_counts)
        self.k_max = max(self.gene_counts)

    def fit(self, data, rows, matrix):
        rows = np.asarray(rows, dtype=np.int64)
        y = data["responses"][rows]
        codes = data["codes"][rows]
        ok = np.isfinite(y) & (codes >= 0) & (codes < 8)
        rows, y, codes = rows[ok], y[ok], codes[ok]
        self.train_rows = rows
        self.dose_median = np.full(8, np.nan)
        for c in np.unique(codes):
            self.dose_median[c] = np.median(y[codes == c])
        resid = y - self.dose_median[codes]
        logdose = np.log10(data["doses"][rows])
        self.z_mu = float(logdose.mean())
        self.z_sd = float(logdose.std()) if logdose.std() > 1e-12 else 1.0
        cells = data["cell_index"][rows]
        uniq, inverse = np.unique(cells, return_inverse=True)
        self.train_cells = uniq
        # tissue block
        self.levels = sorted({str(t) for t in data["cell_tissue"][uniq]})
        t_raw = self._tissue_raw(data, uniq)
        self.t_mu = t_raw.mean(axis=0)
        sd = t_raw.std(axis=0)
        self.t_sd = np.where(sd < 1e-8, 1.0, sd)
        # expression screen on the training cells' mean residual
        raw = np.asarray(matrix[uniq], dtype=np.float64)
        if np.isnan(raw).any():
            med = np.nanmedian(raw, axis=0)
            raw = np.where(np.isfinite(raw), raw, np.where(np.isfinite(med), med, 0.0))
        centred = raw - raw.mean(axis=0)
        scale = np.sqrt((centred ** 2).sum(axis=0))
        cell_resid = np.bincount(inverse, weights=resid) / np.bincount(inverse)
        target = cell_resid - cell_resid.mean()
        tnorm = math.sqrt(float(np.dot(target, target)))
        with np.errstate(invalid="ignore", divide="ignore"):
            r = (centred.T @ target) / (scale * tnorm)
        r = np.where((scale > 1e-8) & np.isfinite(r), np.abs(r), -1.0)
        order = np.argsort(-r, kind="mergesort")
        self.cols = np.sort(order[: self.k_max])
        self.position = {k: np.searchsorted(self.cols, np.sort(order[:k])) for k in self.gene_counts}
        x_raw = np.asarray(matrix[np.ix_(uniq, self.cols)], dtype=np.float64)
        med = np.nanmedian(x_raw, axis=0) if np.isnan(x_raw).any() else np.median(x_raw, axis=0)
        self.x_med = np.where(np.isfinite(med), med, 0.0)
        x_raw = np.where(np.isfinite(x_raw), x_raw, self.x_med)
        self.x_mu = x_raw.mean(axis=0)
        sd = x_raw.std(axis=0)
        self.x_sd = np.where(sd < 1e-8, 1.0, sd)
        self.screen_abs_r = r[self.cols]
        design = self.design(data, rows, matrix)
        self.col_mean = design.mean(axis=0)
        centred_design = design - self.col_mean
        target_rows = resid - resid.mean()
        self.gram = centred_design.T @ centred_design
        self.cross = centred_design.T @ target_rows
        self._eig = {}
        return self

    def _tissue_raw(self, data, cells):
        tissue = data["cell_tissue"][cells]
        if not self.levels:
            return np.zeros((cells.size, 0))
        return np.stack([(tissue == level).astype(np.float64) for level in self.levels], axis=1)

    @property
    def n_levels(self):
        return len(self.levels)

    def layout(self):
        L, K = self.n_levels, self.cols.size
        return {"T": np.arange(0, L), "Tz": np.arange(L, 2 * L), "X": np.arange(2 * L, 2 * L + K),
                "Xz": np.arange(2 * L + K, 2 * L + 2 * K)}

    def design(self, data, rows, matrix):
        cells = data["cell_index"][rows]
        uniq, inverse = np.unique(cells, return_inverse=True)
        t = ((self._tissue_raw(data, uniq) - self.t_mu) / self.t_sd)[inverse]
        x_raw = np.asarray(matrix[np.ix_(uniq, self.cols)], dtype=np.float64)
        x_raw = np.where(np.isfinite(x_raw), x_raw, self.x_med)
        x = ((x_raw - self.x_mu) / self.x_sd)[inverse]
        z = ((np.log10(data["doses"][rows]) - self.z_mu) / self.z_sd)[:, None]
        return np.hstack([t, t * z, x, x * z])

    def columns(self, equation, k):
        lay = self.layout()
        out = {}
        for block in blocks_of(equation):
            if block in ("X", "Xz"):
                out[block] = lay[block][self.position[k]]
            else:
                out[block] = lay[block]
        return out

    def _solve(self, equation, k, lam):
        key = (equation, k, lam)
        if key not in self._eig:
            cols = self.columns(equation, k)
            subset = np.concatenate([cols[b] for b in blocks_of(equation)])
            mult = np.concatenate([np.full(cols[b].size, lam if b in ("T", "Tz") else 1.0)
                                   for b in blocks_of(equation)])
            s = 1.0 / np.sqrt(mult)
            gram = self.gram[np.ix_(subset, subset)] * np.outer(s, s)
            val, vec = np.linalg.eigh(gram)
            val = np.clip(val, 0.0, None)
            proj = vec.T @ (self.cross[subset] * s)
            self._eig[key] = (subset, s, val, vec, proj, cols)
        return self._eig[key]

    def coefficients(self, equation, k, lam, alphas):
        """Coefficient matrix (columns of the subset x alphas) and the subset."""
        subset, s, val, vec, proj, cols = self._solve(equation, k, lam)
        alphas = np.atleast_1d(np.asarray(alphas, dtype=np.float64))
        coef = s[:, None] * (vec @ (proj[:, None] / (val[:, None] + alphas[None, :])))
        return coef, subset, cols

    def parts(self, data, rows, matrix, equation, k, lam, alphas, design=None):
        """Per-block contributions (rows x alphas) for the given rows. Unseen lineages get no tissue part."""
        rows = np.asarray(rows, dtype=np.int64)
        if design is None:
            design = self.design(data, rows, matrix)
        centred = design - self.col_mean
        coef, subset, cols = self.coefficients(equation, k, lam, alphas)
        where = {int(c): i for i, c in enumerate(subset)}
        levels = set(self.levels)
        unseen = np.array([str(t) not in levels for t in data["cell_tissue"][data["cell_index"][rows]]], dtype=bool)
        out = {}
        for block in blocks_of(equation):
            idx = [where[int(c)] for c in cols[block]]
            part = centred[:, cols[block]] @ coef[idx]
            if block in ("T", "Tz"):
                part[unseen] = 0.0
            out[block] = part
        return out

    def base(self, data, rows):
        codes = data["codes"][rows]
        out = np.full(codes.size, np.nan)
        on = (codes >= 0) & (codes < 8)
        out[on] = self.dose_median[codes[on]]
        return out

    def predict(self, data, rows, matrix, equation, k, lam, alphas, design=None):
        parts = self.parts(data, rows, matrix, equation, k, lam, alphas, design)
        total = sum(parts.values())
        return self.base(data, rows)[:, None] + total


# ----------------------------------------------------------------------------
# Selection inside donor-grouped inner folds
# ----------------------------------------------------------------------------
def _matrices(data, shuffled):
    return {"real": data["matrix"], "shuffled": shuffled}


def _equation_matrix(equation):
    return "shuffled" if equation == E3S else "real"


def select_and_fit(data, train_rows, donor_of_cell, compound_seed, shuffled, equations=DRUG_SPECIFIC,
                   n_folds=INNER_FOLDS, keep_fold_weights=True, gene_counts=GENE_COUNTS):
    """Nested selection for every drug-specific equation; returns final fits, choices and fold records."""
    import donor_signal_diagnostic as dsd  # noqa: E402

    mats = _matrices(data, shuffled)
    plan = dsd.inner_folds(train_rows, data["cell_index"], donor_of_cell, n_folds, compound_seed)
    settings = {eq: equation_settings(eq, gene_counts) for eq in equations}
    totals = {eq: np.zeros((len(s), 2)) for eq, s in settings.items()}
    fold_records = []
    for fit_rows, val_rows in plan:
        if val_rows.size == 0:
            continue
        fits = {}
        for kind in {_equation_matrix(eq) for eq in equations}:
            fits[kind] = FamilyFit(gene_counts).fit(data, fit_rows, mats[kind])
        y = data["responses"][val_rows]
        fold = {"weights": {}, "genes": {kind: f.cols.copy() for kind, f in fits.items()},
                "positions": {kind: {k: v.copy() for k, v in f.position.items()} for kind, f in fits.items()},
                "shares": {}}
        designs = {kind: f.design(data, val_rows, mats[kind]) for kind, f in fits.items()}
        for eq in equations:
            kind = _equation_matrix(eq)
            fit = fits[kind]
            groups = []
            for k, lam, _a in settings[eq]:
                if (k, lam) not in groups:
                    groups.append((k, lam))
            for k, lam in groups:
                index = [i for i, (kk, ll, _a) in enumerate(settings[eq]) if (kk, ll) == (k, lam)]
                alphas = [settings[eq][i][2] for i in index]
                parts = fit.parts(data, val_rows, mats[kind], eq, k, lam, alphas, designs[kind])
                pred = fit.base(data, val_rows)[:, None] + sum(parts.values())
                finite = np.isfinite(pred) & np.isfinite(y)[:, None]
                err = np.where(finite, np.abs(pred - y[:, None]), 0.0)
                totals[eq][index, 0] += err.sum(axis=0)
                totals[eq][index, 1] += finite.sum(axis=0)
                if keep_fold_weights and eq in (E2, E3, E3A):
                    coef, subset, cols = fit.coefficients(eq, k, lam, alphas)
                    fold["weights"][(eq, k, lam)] = (coef, subset, cols)
                    var = {b: p.var(axis=0) for b, p in parts.items()}
                    fold["shares"][(eq, k, lam)] = var
        fold_records.append(fold)
    choice = {}
    for eq in equations:
        scores = np.where(totals[eq][:, 1] > 0, totals[eq][:, 0] / np.maximum(totals[eq][:, 1], 1), np.inf)
        best = 0
        for i in range(1, scores.size):
            if scores[i] < scores[best] - 1e-12:
                best = i
        k, lam, alpha = settings[eq][best]
        choice[eq] = {"n_genes": k, "tissue_penalty": lam, "alpha": alpha,
                      "inner_cv_row_mae": float(scores[best]), "n_settings": len(settings[eq])}
    finals = {kind: FamilyFit(gene_counts).fit(data, train_rows, mats[kind])
              for kind in {_equation_matrix(eq) for eq in equations}}
    return finals, choice, fold_records, plan


def _jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if a | b else 1.0


def stability_summary(final, fold_records, choice, gene_ids, eq, top=10):
    """Fold stability of the selected setting's weights: genes, signs and term shares."""
    k, lam, alpha = choice[eq]["n_genes"], choice[eq]["tissue_penalty"], choice[eq]["alpha"]
    coef, subset, cols = final.coefficients(eq, k, lam, [alpha])
    where = {int(c): i for i, c in enumerate(subset)}
    genes_final = final.cols[final.position[k]]
    static = coef[[where[int(c)] for c in cols["X"]], 0]
    order = np.argsort(-np.abs(static), kind="mergesort")[:top]
    top_genes = [(int(genes_final[i]), float(static[i])) for i in order]
    fold_sets, fold_weight = [], []
    shares = []
    for fold in fold_records:
        key = (eq, k, lam)
        if key not in fold["weights"]:
            continue
        coef_f, subset_f, cols_f = fold["weights"][key]
        alphas = list(ALPHAS)
        j = alphas.index(alpha)
        where_f = {int(c): i for i, c in enumerate(subset_f)}
        genes_f = fold["genes"]["real"][fold["positions"]["real"][k]]
        w = coef_f[[where_f[int(c)] for c in cols_f["X"]], j]
        fold_sets.append(set(int(g) for g in genes_f))
        fold_weight.append(dict(zip((int(g) for g in genes_f), w)))
        var = fold["shares"][key]
        total = sum(float(v[j]) for v in var.values())
        shares.append({b: (float(v[j]) / total if total > 0 else float("nan")) for b, v in var.items()})
    pairs = [_jaccard(a, b) for i, a in enumerate(fold_sets) for b in fold_sets[i + 1:]]
    stable = []
    for gene, w in top_genes:
        same = sum(1 for fw in fold_weight if gene in fw and np.sign(fw[gene]) == np.sign(w) and w != 0)
        stable.append({"gene": gene_ids[gene], "weight_final": w, "folds_selected_same_sign": same,
                       "n_folds": len(fold_weight)})
    share_summary = {}
    for b in blocks_of(eq):
        values = [s[b] for s in shares if b in s and np.isfinite(s[b])]
        share_summary[b] = {"mean": float(np.mean(values)) if values else None,
                            "sd": float(np.std(values)) if values else None}
    return {
        "equation": eq, "n_folds": len(fold_sets),
        "gene_set_jaccard_mean": float(np.mean(pairs)) if pairs else None,
        "top_weights": stable,
        "top_weights_sign_stable_4_of_5": (sum(1 for s in stable if s["folds_selected_same_sign"] >= 4)
                                           / len(stable)) if stable else None,
        "term_variance_share_validation_rows": share_summary,
    }


# ----------------------------------------------------------------------------
# Paired donor bootstrap with weights (equal to resampling with copies)
# ----------------------------------------------------------------------------
class PairedScorer:
    """Cell-effect and row error on fixed rows, for any donor-multiplicity weights.

    Rows are averaged first within (drug, dose, cell), as ``_cell_effect_mae``
    does. A cell drawn ``w`` times counts as ``w`` cells: group means are
    weighted, a group needs a total weight of two, and cells, then groups,
    then drugs are averaged. With all weights one this is ``_cell_effect_mae``.
    """

    def __init__(self, y, compound, code, cell, donor_labels):
        y = np.asarray(y, dtype=np.float64)
        compound = np.asarray(compound, dtype=np.int64)
        code = np.asarray(code, dtype=np.int64)
        cell = np.asarray(cell, dtype=np.int64)
        self.n_rows = y.size
        self.compound_ids, comp = np.unique(compound, return_inverse=True)
        self.donors = sorted(set(donor_labels))
        donor_code = {d: i for i, d in enumerate(self.donors)}
        self.row_donor = np.array([donor_code[d] for d in donor_labels], dtype=np.int64)
        self.row_comp = comp
        order = np.lexsort((cell, code, comp))
        self.order = order
        sc, sd, sl = comp[order], code[order], cell[order]
        change = np.r_[True, (np.diff(sc) != 0) | (np.diff(sd) != 0) | (np.diff(sl) != 0)]
        self.agg_of_sorted = np.cumsum(change) - 1
        self.n_agg = int(self.agg_of_sorted[-1] + 1) if y.size else 0
        self.agg_count = np.bincount(self.agg_of_sorted, minlength=self.n_agg)
        first = np.flatnonzero(change)
        self.agg_comp = sc[first]
        self.agg_donor = self.row_donor[order][first]
        gchange = np.r_[True, (np.diff(sc[first]) != 0) | (np.diff(sd[first]) != 0)]
        self.agg_group = np.cumsum(gchange) - 1
        self.n_groups = int(self.agg_group[-1] + 1) if first.size else 0
        self.group_comp = self.agg_comp[np.flatnonzero(gchange)]
        self.n_comp = self.compound_ids.size
        self.y_agg = self.aggregate(y)
        self.y = y

    def aggregate(self, values):
        values = np.asarray(values, dtype=np.float64)
        return np.bincount(self.agg_of_sorted, weights=values[self.order], minlength=self.n_agg) / self.agg_count

    def donor_weights(self, counts=None):
        if counts is None:
            counts = np.ones(len(self.donors))
        return np.asarray(counts, dtype=np.float64)

    def cell_effect(self, preds_agg, counts=None):
        """Per-drug and macro cell-effect MAE for a list of aggregated predictions."""
        w = self.donor_weights(counts)[self.agg_donor]
        wg = np.bincount(self.agg_group, weights=w, minlength=self.n_groups)
        keep = wg >= 1.5
        safe = np.where(wg > 0, wg, 1.0)
        ybar = np.bincount(self.agg_group, weights=w * self.y_agg, minlength=self.n_groups) / safe
        dy = self.y_agg - ybar[self.agg_group]
        kept_comp = self.group_comp[keep]
        n_per_comp = np.bincount(kept_comp, minlength=self.n_comp)
        out = []
        for p in preds_agg:
            pbar = np.bincount(self.agg_group, weights=w * p, minlength=self.n_groups) / safe
            err = np.abs(dy - (p - pbar[self.agg_group]))
            geff = np.bincount(self.agg_group, weights=w * err, minlength=self.n_groups) / safe
            per = np.bincount(kept_comp, weights=geff[keep], minlength=self.n_comp)
            with np.errstate(invalid="ignore", divide="ignore"):
                per = np.where(n_per_comp > 0, per / np.maximum(n_per_comp, 1), np.nan)
            out.append(per)
        per = np.vstack(out)
        valid = n_per_comp > 0
        macro = per[:, valid].mean(axis=1) if valid.any() else np.full(len(out), np.nan)
        return per, macro

    def row_error(self, preds, counts=None):
        w = self.donor_weights(counts)[self.row_donor]
        wc = np.bincount(self.row_comp, weights=w, minlength=self.n_comp)
        out = []
        for p in preds:
            e = np.bincount(self.row_comp, weights=w * np.abs(self.y - p), minlength=self.n_comp)
            with np.errstate(invalid="ignore", divide="ignore"):
                out.append(np.where(wc > 0, e / np.where(wc > 0, wc, 1.0), np.nan))
        per = np.vstack(out)
        valid = wc > 0
        return per, per[:, valid].mean(axis=1)


def paired_bootstrap(scorer, preds, names, comparisons, n_boot=N_BOOT, seed=SEED, per_drug=True):
    """Draw donor groups with replacement (as ``_cluster_draws``) and record paired differences."""
    agg = [scorer.aggregate(p) for p in preds]
    idx = {n: i for i, n in enumerate(names)}
    rng = np.random.default_rng(seed)
    D = len(scorer.donors)
    macro_draws = {label: {"cell_effect": [], "row": []} for label in comparisons}
    drug_draws = {label: [] for label in comparisons} if per_drug else None
    for _ in range(int(n_boot)):
        picked = rng.integers(0, D, size=D)
        counts = np.bincount(picked, minlength=D)
        per, macro = scorer.cell_effect(agg, counts)
        _rper, rmacro = scorer.row_error(preds, counts)
        for label, (a, b) in comparisons.items():
            macro_draws[label]["cell_effect"].append(macro[idx[a]] - macro[idx[b]])
            macro_draws[label]["row"].append(rmacro[idx[a]] - rmacro[idx[b]])
            if per_drug:
                drug_draws[label].append(per[idx[a]] - per[idx[b]])
    return macro_draws, ({k: np.vstack(v) for k, v in drug_draws.items()} if per_drug else None)


def percentile_interval(values, level):
    arr = np.asarray(values, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return None
    tail = (100.0 - level) / 2.0
    return [float(np.percentile(arr, tail)), float(np.percentile(arr, 100.0 - tail))]


def choose_winner(decisions):
    """Apply the plan's winner rule to the decision table (``improves`` per D1..D8)."""
    imp = {k: bool(v["improves"]) for k, v in decisions.items() if not k.startswith("_")}
    reference = E1 if imp["D1"] else E0
    gate = imp["D6"]
    qualifies = {E2: imp["D2"] and gate, E3: imp["D3"] and gate, E3A: imp["D4"] and gate, G: imp["D5"]}
    trail = [f"reference: {reference} (D1 {'improves' if imp['D1'] else 'does not improve'})",
             f"shuffled-expression gate D6: {'passed' if gate else 'not passed'}"]
    winner = None
    if qualifies[E3] and imp["D7"] and imp["D8"]:
        winner = E3
    elif qualifies[E3A] and qualifies[E2] and not imp["D7"] and not imp["D8"]:
        winner = min((E2, E3A), key=lambda e: decisions["_point"][e])
    elif qualifies[E3A]:
        winner = E3A
    elif qualifies[E2]:
        winner = E2
    elif qualifies[G]:
        winner = G
    trail.append("qualifying: " + (", ".join(e for e, q in qualifies.items() if q) or "none"))
    return {"winner": winner or reference, "reference": reference, "qualifying": [e for e, q in qualifies.items() if q],
            "trail": trail}


AMENDMENT_1 = {
    "id": "qhl-equation-benchmark-0.3.0-amendment-1",
    "written": "after the 0.3.0 results were seen; post hoc",
    "defect": "The registered rule falls to E3a whenever E3 fails D7 or D8. With D7 improving (removing the "
              "dose-dependent expression term hurts) and D8 not improving (removing tissue does not hurt), it picks "
              "E3a, the equation that drops the one term the data say matters, although E3 beats E3a (D7).",
    "rule": "Start from E3 if it qualifies. Remove the tissue block when D8 shows no improvement; remove the "
            "dose-dependent expression block when D7 shows no improvement. Kept both: E3. Kept only the "
            "dose-dependent expression: E2. Kept only tissue: E3a. Kept neither: the lower point estimate of E2 and "
            "E3a. The result must itself qualify; otherwise the registered rule applies.",
}


def choose_by_term_removal(decisions):
    """Amendment 1 (post hoc): keep exactly the terms whose removal significantly worsens error."""
    imp = {k: bool(v["improves"]) for k, v in decisions.items() if not k.startswith("_")}
    registered = choose_winner(decisions)
    gate = imp["D6"]
    qualifies = {E2: imp["D2"] and gate, E3: imp["D3"] and gate, E3A: imp["D4"] and gate}
    if not qualifies[E3]:
        return {**registered, "rule": "registered (E3 does not qualify)"}
    keep_tissue, keep_dose_expression = imp["D8"], imp["D7"]
    if keep_tissue and keep_dose_expression:
        chosen = E3
    elif keep_dose_expression:
        chosen = E2
    elif keep_tissue:
        chosen = E3A
    else:
        chosen = min((E2, E3A), key=lambda e: decisions["_point"][e])
    if not qualifies.get(chosen, False):
        return {**registered, "rule": f"registered ({chosen} does not qualify)"}
    trail = [f"E3 qualifies (D3 and D6)",
             f"tissue block: {'kept' if keep_tissue else 'removed'} (D8 {'improves' if keep_tissue else 'does not improve'})",
             f"dose-dependent expression block: {'kept' if keep_dose_expression else 'removed'} "
             f"(D7 {'improves' if keep_dose_expression else 'does not improve'})"]
    return {"winner": chosen, "reference": registered["reference"], "qualifying": registered["qualifying"],
            "trail": trail, "rule": AMENDMENT_1["id"]}


# ----------------------------------------------------------------------------
# Data, eligibility, shuffled control
# ----------------------------------------------------------------------------
def load_data(warehouse=None):
    import donor_signal_diagnostic as dsd  # noqa: E402
    import response_model  # noqa: E402

    config, frame, partition = dsd.load_frame_and_partition(warehouse)
    responses = np.asarray(frame["responses"], dtype=np.float64)
    codes = response_model.dose_codes(frame["doses"])
    catalog = {r["depmap_id_exact"]: (r.get("oncotree_lineage") or "NA") for r in response_model.load_catalog()}
    data = {
        "responses": responses, "cell_index": np.asarray(frame["cell_index"], dtype=np.int64),
        "compound_index": np.asarray(frame["compound_index"], dtype=np.int64), "codes": codes,
        "doses": np.asarray(frame["doses"], dtype=np.float64),
        "matrix": np.asarray(frame["cell_matrix"], dtype=np.float64), "gene_ids": frame["gene_ids"],
        "n_compounds": len(frame["compound_labels"]),
        "cell_tissue": np.array([catalog.get(lab, "NA") for lab in frame["cell_labels"]], dtype=object),
    }
    audit = dsd.dose_alignment_audit(warehouse)
    excluded = set(audit["excluded_broad_ids"])
    on_grid = (codes >= 0) & (codes < 8) & np.isfinite(responses)
    compound_excluded = np.array([lab in excluded for lab in frame["compound_labels"]])
    usable = on_grid & ~compound_excluded[data["compound_index"]]
    masks = {"train": partition["masks"]["train"] & usable, "eval": partition["masks"][dsd.EVAL_SLICE] & usable}
    return frame, partition, data, masks, sorted(excluded)


def sattolo_within(groups, seed):
    """A permutation of cells with no fixed point inside each group (Sattolo's cyclic shuffle)."""
    rng = np.random.default_rng(seed)
    perm = {}
    for key in sorted(groups):
        members = list(groups[key])
        n = len(members)
        target = list(members)
        for i in range(n - 1, 0, -1):
            j = int(rng.integers(0, i))
            target[i], target[j] = target[j], target[i]
        for a, b in zip(members, target):
            perm[a] = b
    return perm


def shuffled_matrix(data, development_cells, seed=SHUFFLE_SEED):
    """Each development cell takes the expression of another development cell of its lineage."""
    by_lineage = defaultdict(list)
    for c in sorted(int(c) for c in development_cells):
        by_lineage[str(data["cell_tissue"][c])].append(c)
    singles = [cells[0] for cells in by_lineage.values() if len(cells) == 1]
    groups = {k: v for k, v in by_lineage.items() if len(v) > 1}
    if len(singles) > 1:
        groups["__singleton_lineages__"] = singles
    perm = sattolo_within(groups, seed)
    out = data["matrix"].copy()
    for a, b in perm.items():
        out[a] = data["matrix"][b]
    kept_own = [c for c in development_cells if perm.get(int(c), int(c)) == int(c)]
    return out, {"seed": seed, "n_cells": len(development_cells), "n_lineage_groups": len(groups),
                 "n_singleton_lineages": len(singles), "n_cells_with_own_profile": len(kept_own),
                 "rule": "Sattolo cyclic permutation within each lineage among development cells; lineages with "
                         "one development cell are permuted among themselves"}


def eligible_drugs(data, masks, donor_of_cell):
    comp = data["compound_index"]
    out, excluded = [], Counter()
    train_by = defaultdict(list)
    for r in np.flatnonzero(masks["train"]):
        train_by[int(comp[r])].append(r)
    eval_by = defaultdict(list)
    for r in np.flatnonzero(masks["eval"]):
        eval_by[int(comp[r])].append(r)
    for pos in sorted(train_by):
        tr = np.asarray(train_by[pos], dtype=np.int64)
        ev = np.asarray(eval_by.get(pos, []), dtype=np.int64)
        cells_tr = np.unique(data["cell_index"][tr])
        donors_tr = {donor_of_cell[int(c)] for c in cells_tr}
        cells_ev = np.unique(data["cell_index"][ev]) if ev.size else np.array([], dtype=np.int64)
        if cells_tr.size < ELIGIBILITY["min_train_cells"]:
            excluded["fewer_training_cells"] += 1
        elif len(donors_tr) < ELIGIBILITY["min_train_donor_groups"]:
            excluded["fewer_training_donor_groups"] += 1
        elif cells_ev.size < ELIGIBILITY["min_eval_cells"]:
            excluded["fewer_evaluation_cells"] += 1
        else:
            out.append((pos, tr, ev))
    return out, dict(excluded)


# ----------------------------------------------------------------------------
# Per-drug work (run in worker processes)
# ----------------------------------------------------------------------------
_STATE = {}


def _drug_job(job):
    pos, tr, ev = job
    data, donor_of_cell, shuffled = _STATE["data"], _STATE["donor_of_cell"], _STATE["shuffled"]
    started = time.perf_counter()
    train_donors = {donor_of_cell[int(c)] for c in np.unique(data["cell_index"][tr])}
    eval_donors = {donor_of_cell[int(c)] for c in np.unique(data["cell_index"][ev])}
    if train_donors & eval_donors:
        raise AssertionError(f"Drug {pos}: an evaluation donor group is in the fit rows")
    finals, choice, folds, _plan = select_and_fit(data, tr, donor_of_cell, SEED + int(pos), shuffled)
    mats = _matrices(data, shuffled)
    preds = {}
    import donor_signal_diagnostic as dsd  # noqa: E402
    preds[E0] = dsd.DrugSpecificModel("compound_dose_median").fit(data, tr).predict(data, ev)
    for eq in DRUG_SPECIFIC:
        kind = _equation_matrix(eq)
        c = choice[eq]
        preds[eq] = finals[kind].predict(data, ev, mats[kind], eq, c["n_genes"], c["tissue_penalty"],
                                         [c["alpha"]])[:, 0]
    stability = {eq: stability_summary(finals["real"], folds, choice, data["gene_ids"], eq) for eq in (E2, E3, E3A)}
    real = finals["real"]
    return {
        "position": int(pos), "predictions": preds, "choice": choice, "stability": stability,
        "n_train_rows": int(tr.size), "n_train_cells": int(np.unique(data["cell_index"][tr]).size),
        "n_train_donor_groups": len(train_donors), "n_eval_donor_groups": len(eval_donors),
        "eval_donors_unseen": True, "seconds": time.perf_counter() - started,
        "screened_genes_200": [data["gene_ids"][int(c)] for c in real.cols],
    }


def _init_worker(state):
    _STATE.update(state)


def run_drugs(jobs, state, workers):
    if workers <= 1:
        _init_worker(state)
        return [_drug_job(j) for j in jobs]
    import multiprocessing as mp

    _STATE.update(state)  # inherited through fork
    ctx = mp.get_context("fork")
    with ctx.Pool(workers) as pool:
        return pool.map(_drug_job, jobs, chunksize=1)


# ----------------------------------------------------------------------------
# The benchmark
# ----------------------------------------------------------------------------
def run_benchmark(warehouse=None, out_dir=OUT_DIR, n_boot=N_BOOT, workers=4, limit=None):
    import donor_signal_diagnostic as dsd  # noqa: E402
    import interaction_network as inet  # noqa: E402

    started = time.perf_counter()
    plan, plan_sha = load_plan()
    frame, partition, data, masks, excluded = load_data(warehouse)
    donor_of_cell = list(frame["donor_groups"])
    development_donors = partition["train_donors"] | partition["val_donors"]
    development_cells = [c for c, d in enumerate(donor_of_cell) if d in development_donors]
    shuffled, shuffle_record = shuffled_matrix(data, development_cells)
    jobs, eligibility_excluded = eligible_drugs(data, masks, donor_of_cell)
    if limit:
        jobs = jobs[: int(limit)]
    # the retained global baseline, fit once on every usable training row
    global_model, global_record = dsd.fit_global_ridge(
        data, np.flatnonzero(masks["train"]), "variance_256", dsd.GLOBAL_ALPHAS["expression_ridge_256"],
        donor_of_cell, SEED)
    t_fit = time.perf_counter()
    results = run_drugs(jobs, {"data": data, "donor_of_cell": donor_of_cell, "shuffled": shuffled}, workers)
    fit_seconds = time.perf_counter() - t_fit
    # identical rows: finite label and every equation finite
    rows_all, preds_all = [], {eq: [] for eq in EQUATIONS}
    per_drug_info = []
    for (pos, tr, ev), res in zip(jobs, results):
        p = dict(res["predictions"])
        p[G] = global_model.predict(data, ev, global_record["alpha"])
        keep = np.isfinite(data["responses"][ev])
        for v in p.values():
            keep &= np.isfinite(v)
        rows_all.append(ev[keep])
        for eq in EQUATIONS:
            preds_all[eq].append(p[eq][keep])
        per_drug_info.append({**{k: v for k, v in res.items() if k != "predictions"},
                              "broad_id": frame["compound_labels"][pos], "n_eval_rows": int(keep.sum()),
                              "n_eval_rows_dropped_nonfinite": int((~keep).sum()),
                              "n_eval_cells": int(np.unique(data["cell_index"][ev[keep]]).size)})
    rows = np.concatenate(rows_all)
    preds = [np.concatenate(preds_all[eq]) for eq in EQUATIONS]
    y = data["responses"][rows]
    comp, code, cell = data["compound_index"][rows], data["codes"][rows], data["cell_index"][rows]
    donor = [donor_of_cell[int(c)] for c in cell]
    scorer = PairedScorer(y, comp, code, cell, donor)
    agg = [scorer.aggregate(p) for p in preds]
    per_ce, macro_ce = scorer.cell_effect(agg)
    per_row, macro_row = scorer.row_error(preds)
    spearman = {eq: dsd._rank_correlation(y, p, comp, code) for eq, p in zip(EQUATIONS, preds)}
    # cross-check against the existing metric definitions
    check_ce = {eq: dsd._cell_effect_mae(y, p, comp, code, cell)[0] for eq, p in zip(EQUATIONS, preds)}
    check_row = {eq: dsd._compound_macro_mae(y, p, comp)[0] for eq, p in zip(EQUATIONS, preds)}
    metric_check = max(max(abs(check_ce[eq] - macro_ce[i]), abs(check_row[eq] - macro_row[i]))
                       for i, eq in enumerate(EQUATIONS))
    if metric_check > 1e-9:
        raise AssertionError(f"Weighted scorer disagrees with the existing metrics ({metric_check})")
    t_boot = time.perf_counter()
    descriptive = {f"{a}_minus_{b}": (a, b) for a, b in [(E1, E0), (E2, E0), (E3, E0), (E3A, E0), (G, E0),
                                                         (E3S, E1), (E2, E3S)]}
    comparisons = {**{k: v for k, v in DECISIONS.items()}, **descriptive}
    macro_draws, drug_draws = paired_bootstrap(scorer, preds, EQUATIONS, comparisons, n_boot=n_boot)
    boot_seconds = time.perf_counter() - t_boot
    adjusted = 100.0 * (1.0 - 0.05 / len(DECISIONS))
    idx = {eq: i for i, eq in enumerate(EQUATIONS)}
    decisions, others = {}, {}
    for label, (a, b) in comparisons.items():
        est = float(macro_ce[idx[a]] - macro_ce[idx[b]])
        entry = {"first": a, "second": b, "estimate_cell_effect_mae": est,
                 "interval_95": percentile_interval(macro_draws[label]["cell_effect"], 95.0),
                 "estimate_row_mae": float(macro_row[idx[a]] - macro_row[idx[b]]),
                 "interval_95_row_mae": percentile_interval(macro_draws[label]["row"], 95.0),
                 "n_finite_draws": int(np.isfinite(macro_draws[label]["cell_effect"]).sum())}
        if label in DECISIONS:
            entry["interval_bonferroni"] = percentile_interval(macro_draws[label]["cell_effect"], adjusted)
            entry["improves"] = bool(entry["interval_bonferroni"] is not None
                                     and entry["interval_bonferroni"][1] < 0)
            decisions[label] = entry
        else:
            others[label] = entry
    winner = choose_winner({**decisions, "_point": {eq: float(macro_ce[idx[eq]]) for eq in EQUATIONS}})
    # per-drug table
    drug_rows = []
    for j, info in enumerate(per_drug_info):
        c = scorer.compound_ids.tolist().index(jobs[j][0]) if jobs[j][0] in scorer.compound_ids else None
        row = {"broad_id": info["broad_id"], "n_eval_rows": info["n_eval_rows"], "n_eval_cells": info["n_eval_cells"],
               "n_train_cells": info["n_train_cells"], "n_train_donor_groups": info["n_train_donor_groups"]}
        for eq in EQUATIONS:
            row[f"cell_effect_mae__{eq}"] = float(per_ce[idx[eq], c]) if c is not None else None
            row[f"row_mae__{eq}"] = float(per_row[idx[eq], c]) if c is not None else None
        for label in DECISIONS:
            draws = drug_draws[label][:, c] if c is not None else np.array([])
            a, b = DECISIONS[label]
            row[f"{label}_estimate"] = float(per_ce[idx[a], c] - per_ce[idx[b], c]) if c is not None else None
            interval = percentile_interval(draws, 95.0)
            row[f"{label}_interval_95"] = interval
        for eq in (E2, E3, E3A, E3S, E1):
            ch = info["choice"][eq]
            row[f"choice__{eq}"] = {"n_genes": ch["n_genes"], "tissue_penalty": ch["tissue_penalty"],
                                    "alpha": ch["alpha"]}
        drug_rows.append(row)
    per_drug_summary = {}
    for label in DECISIONS:
        ests = np.array([r[f"{label}_estimate"] for r in drug_rows if r[f"{label}_estimate"] is not None])
        below = sum(1 for r in drug_rows if r[f"{label}_interval_95"] and r[f"{label}_interval_95"][1] < 0)
        above = sum(1 for r in drug_rows if r[f"{label}_interval_95"] and r[f"{label}_interval_95"][0] > 0)
        per_drug_summary[label] = {"n_drugs": int(ests.size), "n_first_lower_error": int((ests < 0).sum()),
                                   "median_difference": float(np.median(ests)) if ests.size else None,
                                   "n_interval_95_below_zero": below, "n_interval_95_above_zero": above,
                                   "note": "descriptive per-drug 95% intervals, no multiplicity adjustment"}
    stability = {}
    for eq in (E2, E3, E3A):
        items = [info["stability"][eq] for info in per_drug_info]
        jac = [s["gene_set_jaccard_mean"] for s in items if s["gene_set_jaccard_mean"] is not None]
        sign = [s["top_weights_sign_stable_4_of_5"] for s in items if s["top_weights_sign_stable_4_of_5"] is not None]
        shares = defaultdict(list)
        share_sd = defaultdict(list)
        for s in items:
            for b, v in s["term_variance_share_validation_rows"].items():
                if v["mean"] is not None:
                    shares[b].append(v["mean"])
                    share_sd[b].append(v["sd"])
        chosen = Counter((info["choice"][eq]["n_genes"], info["choice"][eq]["tissue_penalty"],
                          info["choice"][eq]["alpha"]) for info in per_drug_info)
        stability[eq] = {
            "median_gene_set_jaccard_across_inner_folds": float(np.median(jac)) if jac else None,
            "median_share_of_top10_weights_sign_stable_in_4_of_5_folds": float(np.median(sign)) if sign else None,
            "term_variance_share_mean_over_drugs": {b: float(np.mean(v)) for b, v in shares.items()},
            "term_variance_share_fold_sd_median_over_drugs": {b: float(np.median(v)) for b, v in share_sd.items()},
            "selected_settings_top": [{"n_genes": k, "tissue_penalty": lam, "alpha": a, "n_drugs": n}
                                      for (k, lam, a), n in chosen.most_common(6)],
        }
    eval_donors = sorted(set(donor))
    train_donors = sorted({donor_of_cell[int(c)] for c in np.unique(data["cell_index"][np.flatnonzero(masks["train"])])})
    summary_table = []
    for eq in EQUATIONS:
        summary_table.append({
            "equation": eq, "fit_split": "train (263 training donor groups, training scaffolds)",
            "eval_split": "val_donor (unseen donor groups, development, previously inspected)",
            "n_drugs": int(scorer.n_comp), "n_eval_donor_groups": len(eval_donors), "n_rows": int(y.size),
            "cell_effect_mae": float(macro_ce[idx[eq]]), "row_mae": float(macro_row[idx[eq]]),
            "within_dose_spearman": spearman[eq]["mean_spearman"],
        })
    payload = {
        "experiment_id": EXPERIMENT_ID, "plan_file": str(PLAN_PATH.relative_to(ROOT)), "plan_sha256": plan_sha,
        "code_commit": git_commit(), "role": "development result: the unseen-donor slice was inspected before",
        "split_manifest_sha256": partition["manifest_sha256"], "frozen_holdout": "not read for fitting, not scored",
        "unseen_molecules": plan["not_this_question"],
        "data": {"n_drugs_eligible": len(jobs), "eligibility_exclusions": eligibility_excluded,
                 "dose_alignment_excluded_broad_ids": len(excluded), "n_rows": int(y.size),
                 "n_eval_donor_groups": len(eval_donors), "n_eval_cells": int(np.unique(cell).size),
                 "n_train_donor_groups_total": len(train_donors),
                 "eval_donors_disjoint_from_train_donors": not (set(eval_donors) & set(train_donors)),
                 "n_genes_available": int(data["matrix"].shape[1])},
        "shuffled_control": shuffle_record,
        "global_ridge": global_record,
        "summary_table": summary_table,
        "decisions": decisions, "descriptive_comparisons": others, "winner": winner,
        "per_drug_summary": per_drug_summary, "stability": stability,
        "spearman": spearman, "metric_crosscheck_max_abs_difference": float(metric_check),
        "n_boot": int(n_boot), "bonferroni_level_percent": adjusted,
        "seconds": {"total": time.perf_counter() - started, "drug_fits": fit_seconds, "bootstrap": boot_seconds},
        "hardware": inet.hardware_record(), "peak_rss_mib": inet.peak_rss_mib(), "workers": workers,
        "weights_note": "Weights are predictive associations within PRISM HTS002, not mechanisms.",
    }
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "results.json").write_text(json.dumps(inet._jsonable(payload), indent=2), encoding="utf-8")
    (out_dir / "per_drug.json").write_text(json.dumps(inet._jsonable(drug_rows)), encoding="utf-8")
    (out_dir / "per_drug_stability.json").write_text(
        json.dumps(inet._jsonable([{"broad_id": i["broad_id"], **i["stability"]} for i in per_drug_info])),
        encoding="utf-8")
    np.savez_compressed(out_dir / "eval_predictions.npz", rows=rows, **{eq: p for eq, p in zip(EQUATIONS, preds)})
    return payload


# ----------------------------------------------------------------------------
# The frozen seven-drug bundle: which evaluation donors has it never seen?
# ----------------------------------------------------------------------------
def bundle_donor_check(bundle_dir, warehouse=None):
    import known_drug_bundle as kdb  # noqa: E402

    bundle = kdb.load_bundle(bundle_dir)
    frame, partition, data, masks, _excluded = load_data(warehouse)
    donor_of_cell = list(frame["donor_groups"])
    labels = frame["compound_labels"]
    out = []
    all_train, all_eval = set(), set()
    for compound in bundle.compounds:
        pos = labels.index(compound["broad_id"])
        tr = np.flatnonzero(masks["train"] & (data["compound_index"] == pos))
        ev = np.flatnonzero(masks["eval"] & (data["compound_index"] == pos))
        cells = np.unique(data["cell_index"][tr])
        donors = {donor_of_cell[int(c)] for c in cells}
        eval_donors = {donor_of_cell[int(c)] for c in np.unique(data["cell_index"][ev])}
        recorded = compound["training"]
        all_train |= donors
        all_eval |= eval_donors
        out.append({
            "name": compound["name"], "broad_id": compound["broad_id"],
            "training_cells_rederived": int(cells.size), "training_cells_recorded": recorded["n_cells"],
            "training_donor_groups_rederived": len(donors), "training_donor_groups_recorded": recorded["n_donor_groups"],
            "training_rows_rederived": int(tr.size), "training_rows_recorded": recorded["n_rows"],
            "counts_match": (int(cells.size), len(donors), int(tr.size)) == (recorded["n_cells"],
                                                                            recorded["n_donor_groups"],
                                                                            recorded["n_rows"]),
            "evaluation_donor_groups": len(eval_donors),
            "evaluation_donor_groups_never_seen": len(eval_donors - donors),
            "evaluation_donor_groups_seen": sorted(eval_donors & donors),
        })
    frozen = set(partition["frozen_test_donors"])
    return {
        "bundle": {"version": bundle.version, "content_sha256": bundle.content_sha256},
        "split_manifest_sha256": partition["manifest_sha256"],
        "recorded_split_manifest_sha256": json.loads((Path(bundle_dir) / "manifest.json").read_text())["provenance"]
        ["split_manifest_sha256"],
        "per_compound": out,
        "all_counts_match": all(o["counts_match"] for o in out),
        "n_training_donor_groups_any_compound": len(all_train),
        "n_val_donor_groups_never_seen": len(set(partition["val_donors"]) - all_train),
        "n_val_donor_groups": len(partition["val_donors"]),
        "n_frozen_holdout_donor_groups_never_seen": len(frozen - all_train),
        "note": "Training donors re-derived from the locked split (train mask of each bundle compound) and checked "
                "against the counts recorded in the bundle. Every unseen-donor (val_donor) and frozen-holdout donor "
                "group listed as never seen was outside the training rows of every bundle model.",
    }


# ----------------------------------------------------------------------------
# Candidate checkpoint: refit the chosen equation on all accepted development data
# ----------------------------------------------------------------------------
def _checkpoint_arrays(fit, eq, choice, prefix):
    arrays = {f"{prefix}/dose_median": fit.dose_median}
    if eq == E0:
        return arrays, {"blocks": {}}
    coef, subset, cols = fit.coefficients(eq, choice["n_genes"], choice["tissue_penalty"], [choice["alpha"]])
    arrays.update({f"{prefix}/col_mean": fit.col_mean[subset], f"{prefix}/coef": coef[:, 0],
                   f"{prefix}/t_mu": fit.t_mu, f"{prefix}/t_sd": fit.t_sd,
                   f"{prefix}/x_med": fit.x_med, f"{prefix}/x_mu": fit.x_mu, f"{prefix}/x_sd": fit.x_sd})
    lay = fit.layout()
    where = {int(c): i for i, c in enumerate(subset)}
    meta = {"z_mu": fit.z_mu, "z_sd": fit.z_sd, "levels": list(fit.levels), "blocks": {}}
    for block in blocks_of(eq):
        local = [where[int(c)] for c in cols[block]]
        if block in ("X", "Xz"):
            genes = (cols[block] - lay[block][0]).tolist()
            meta["blocks"][block] = {"coef_index": local, "gene_positions": genes}
        else:
            meta["blocks"][block] = {"coef_index": local}
    return arrays, meta


def _retrain_job(job):
    """Refit one drug on its development rows; return only arrays, metadata and fitted values."""
    index, pos, rows, winner = job
    data, donor_of_cell = _STATE["data"], _STATE["donor_of_cell"]
    seed = SEED + int(pos)
    prefix = f"c{index:04d}"
    if winner == E0:
        fit = FamilyFit().fit(data, rows, data["matrix"])
        choice = {"n_genes": None, "tissue_penalty": None, "alpha": None}
    else:
        finals, choices, _folds, _ = select_and_fit(data, rows, donor_of_cell, seed, None, equations=(winner,),
                                                    keep_fold_weights=False)
        fit, choice = finals["real"], choices[winner]
    arrays, meta = _checkpoint_arrays(fit, winner, choice, prefix)
    genes = [data["gene_ids"][int(c)] for c in fit.cols] if winner in (E2, E3, E3A) else []
    if winner == E0:
        pred = fit.base(data, rows)
    else:
        pred = fit.predict(data, rows, data["matrix"], winner, choice["n_genes"], choice["tissue_penalty"],
                           [choice["alpha"]])[:, 0]
    return arrays, meta, choice, genes, pred


def retrain_candidate(winner, warehouse=None, out_root=CHECKPOINT_ROOT, workers=4, limit=None,
                      incumbent=None, selection=None, study_manifests=None):
    """Refit ``winner`` on every development donor (train + val_donor) of the eligible drugs."""
    plan, plan_sha = load_plan()
    frame, partition, data, masks, excluded = load_data(warehouse)
    donor_of_cell = list(frame["donor_groups"])
    jobs, _ = eligible_drugs(data, masks, donor_of_cell)
    if limit:
        jobs = jobs[: int(limit)]
    dev_mask = masks["train"] | masks["eval"]
    version = f"qhl-hts002-equation-candidate-0.3.0-{winner}"
    out = Path(out_root) / version
    if (out / "manifest.json").exists():
        raise FileExistsError(f"{out} exists; a checkpoint version is written once")
    arrays, compounds = {}, []
    all_rows, all_pred = [], []
    started = time.perf_counter()
    work = [(i, pos, np.flatnonzero(dev_mask & (data["compound_index"] == pos)), winner)
            for i, (pos, _tr, _ev) in enumerate(jobs)]
    state = {"data": data, "donor_of_cell": donor_of_cell}
    if workers <= 1:
        _init_worker(state)
        fitted = [_retrain_job(j) for j in work]
    else:
        import multiprocessing as mp

        _STATE.update(state)  # inherited through fork
        with mp.get_context("fork").Pool(workers) as pool:
            fitted = pool.map(_retrain_job, work, chunksize=1)
    for (index, pos, rows, _w), (a, meta, choice, genes, pred) in zip(work, fitted):
        arrays.update(a)
        cells = np.unique(data["cell_index"][rows])
        compounds.append({"broad_id": frame["compound_labels"][pos], "prefix": f"c{index:04d}", "choice": choice,
                          "screened_gene_ids": genes, "n_rows": int(rows.size), "n_cells": int(cells.size),
                          "n_donor_groups": len({donor_of_cell[int(c)] for c in cells}), **meta})
        all_rows.append(rows)
        all_pred.append(pred)
    out.mkdir(parents=True, exist_ok=True)
    np.savez(out / "arrays.npz", **arrays)
    rows = np.concatenate(all_rows)
    pred = np.concatenate(all_pred)
    cell_list = sorted({frame["cell_labels"][int(c)] for c in np.unique(data["cell_index"][rows])})
    cell_pos = {c: i for i, c in enumerate(cell_list)}
    broad_list = [c["broad_id"] for c in compounds]
    broad_pos = {b: i for i, b in enumerate(broad_list)}
    np.savez(out / "reference_predictions.npz", cells=np.array(cell_list), broads=np.array(broad_list),
             cell=np.array([cell_pos[frame["cell_labels"][int(c)]] for c in data["cell_index"][rows]], dtype=np.int32),
             broad=np.array([broad_pos[frame["compound_labels"][int(c)]] for c in data["compound_index"][rows]],
                            dtype=np.int32),
             conc=data["doses"][rows], code=data["codes"][rows].astype(np.int8), prediction=pred)
    dev_donors = sorted(partition["train_donors"] | partition["val_donors"])
    cell_meta = {frame["cell_labels"][c]: {"lineage": str(data["cell_tissue"][c])}
                 for c in np.unique(data["cell_index"][rows])}
    manifest = {
        "checkpoint_format": CHECKPOINT_FORMAT, "version": version, "status": "candidate",
        "created_utc": dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat(),
        "code_commit": git_commit(), "plan_sha256": plan_sha, "equation": winner,
        "equation_formula": plan["equations"][winner]["formula"] if winner in plan["equations"] else None,
        "data": {"studies": ["prism-hts002-19q4"], "expression": "depmap-24q4-OmicsExpressionProteinCodingGenesTPMLogp1",
                 "eligible_frame_npz_sha256": file_sha256(ROOT / ".data-cache" / "interaction" / "eligible_frame.npz"),
                 "expression_manifest_sha256": file_sha256(ROOT / ".data-cache" / "depmap-24q4" /
                                                           "expression_manifest.json")},
        "split": {"split_manifest_sha256": partition["manifest_sha256"], "fit_masks": ["train", "val_donor"],
                  "n_development_donor_groups": len(dev_donors),
                  "development_donor_groups_sha256": hashlib.sha256("\n".join(dev_donors).encode()).hexdigest(),
                  "never_scored_by_this_checkpoint": "frozen holdout; any evaluation of this candidate needs donors "
                                                     "and studies outside these development donor groups"},
        "features": {"gene_ids": list(data["gene_ids"]), "dose_unit": "uM", "dose_codes": "10/4**k uM",
                     "lineage_source": "OncoTree lineage (catalog)"},
        "cells": cell_meta,
        "compounds": compounds,
        "arrays_sha256": file_sha256(out / "arrays.npz"),
        "reference_predictions_sha256": file_sha256(out / "reference_predictions.npz"),
        "incumbent": incumbent,
        "selection": selection,
        "study_manifests": study_manifests or [],
        "preprocessing": "per drug, stored in arrays.npz: dose_median (training median per dose code), z_mu/z_sd "
                         "(log10 concentration), levels/t_mu/t_sd (lineage one-hot), x_med/x_mu/x_sd (screened "
                         "genes), col_mean (design column means), coef (ridge weights)",
        "workers": int(workers),
        "seconds": time.perf_counter() - started,
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    registry_path = Path(out_root) / "registry.json"
    registry = json.loads(registry_path.read_text()) if registry_path.exists() else {"checkpoints": []}
    registry["checkpoints"] = [c for c in registry["checkpoints"] if c["version"] != version]
    if incumbent and not any(c.get("status") == "incumbent" for c in registry["checkpoints"]):
        registry["checkpoints"].append({**incumbent, "status": "incumbent"})
    registry["checkpoints"].append({"version": version, "status": "candidate", "path": str(out.relative_to(ROOT)),
                                    "equation": winner, "selection": selection,
                                    "manifest_sha256": file_sha256(out / "manifest.json")})
    registry_path.write_text(json.dumps(registry, indent=1), encoding="utf-8")
    return manifest


def amendment_report(out_dir=OUT_DIR, warehouse=None, n_boot=N_BOOT):
    """Amendment 1 (post hoc): re-derive the decisions from the saved predictions, apply the term-removal rule,
    and add descriptive comparisons the registered plan did not list. Uses the run's bootstrap draws (same seed)."""
    out_dir = Path(out_dir)
    results = json.loads((out_dir / "results.json").read_text(encoding="utf-8"))
    frame, partition, data, masks, excluded = load_data(warehouse)
    donor_of_cell = list(frame["donor_groups"])
    with np.load(out_dir / "eval_predictions.npz", allow_pickle=False) as saved:
        rows = saved["rows"]
        preds = [saved[eq] for eq in EQUATIONS]
    y = data["responses"][rows]
    comp, code, cell = data["compound_index"][rows], data["codes"][rows], data["cell_index"][rows]
    scorer = PairedScorer(y, comp, code, cell, [donor_of_cell[int(c)] for c in cell])
    _per, macro = scorer.cell_effect([scorer.aggregate(p) for p in preds])
    idx = {eq: i for i, eq in enumerate(EQUATIONS)}
    extra = {"E2_minus_E3a": (E2, E3A), "E2_minus_E3s": (E2, E3S), "E3_minus_E3a_D7": (E3, E3A),
             "E3_minus_E2_D8": (E3, E2)}
    draws, _ = paired_bootstrap(scorer, preds, EQUATIONS, extra, n_boot=n_boot, per_drug=False)
    adjusted = 100.0 * (1.0 - 0.05 / len(DECISIONS))
    comparisons = {}
    for label, (a, b) in extra.items():
        comparisons[label] = {"first": a, "second": b, "estimate_cell_effect_mae": float(macro[idx[a]] - macro[idx[b]]),
                              "interval_95": percentile_interval(draws[label]["cell_effect"], 95.0),
                              "interval_99_375": percentile_interval(draws[label]["cell_effect"], adjusted)}
    reproduced = all(abs(comparisons[k]["interval_99_375"][i] - results["decisions"][d]["interval_bonferroni"][i]) < 1e-12
                     for k, d in (("E3_minus_E3a_D7", "D7"), ("E3_minus_E2_D8", "D8")) for i in (0, 1))
    point = {row["equation"]: row["cell_effect_mae"] for row in results["summary_table"]}
    amended = choose_by_term_removal({**results["decisions"], "_point": point})
    report = {"amendment": AMENDMENT_1, "registered_winner": results["winner"], "amended_choice": amended,
              "comparisons_post_hoc": comparisons, "run_decisions_reproduced_from_saved_predictions": reproduced,
              "note": "post-hoc comparisons on the same development slice; descriptive, not confirmation"}
    (out_dir / "amendment-1.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def load_checkpoint(path):
    path = Path(path)
    manifest = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
    if manifest.get("checkpoint_format") != CHECKPOINT_FORMAT:
        raise ValueError("Not an equation checkpoint")
    if file_sha256(path / "arrays.npz") != manifest["arrays_sha256"]:
        raise ValueError("Checkpoint arrays differ from the recorded SHA-256")
    with np.load(path / "arrays.npz", allow_pickle=False) as handle:
        arrays = {k: handle[k] for k in handle.files}
    return manifest, arrays


INFERENCE_VERSION = "qhl-equation-inference/2"
DOSE_MATCH_FACTOR = 1.10  # the frozen dose tolerance: the value the seven-drug partner bundle uses
UNITS_TO_MICROMOLAR = {"M": 1e6, "mM": 1e3, "uM": 1.0, "µM": 1.0, "μM": 1.0, "nM": 1e-3, "pM": 1e-6}
_GENE_HEADER = re.compile(r"^\s*(.*?)\s*\((\d+)\)\s*$")
_DOSE_TABLES = {}


class InferenceRefused(ValueError):
    """An external request that the checkpoint must not answer."""


def gene_identifier(header):
    """``(symbol, entrez)`` of a gene column: ``SYMBOL (ENTREZ)`` or a bare Entrez id; ``None`` parts are unknown."""
    text = str(header).strip()
    found = _GENE_HEADER.match(text)
    if found:
        return (found.group(1) or None), found.group(2)
    return (None, text) if text.isdigit() else (text or None, None)


def shared_entrez_ids(gene_headers):
    """Entrez ids carried by more than one column (DepMap 24Q4 has 17 such ids, on 34 columns)."""
    counts = Counter(gene_identifier(h)[1] for h in gene_headers)
    return {k for k, n in counts.items() if k is not None and n > 1}


class ExpressionFrame:
    """Pretreatment expression with gene columns addressed by identifier, never by position.

    ``gene_headers`` name the columns of every row in ``rows`` (cell id ->
    vector, log2(TPM+1)). A model gene is found by its exact symbol and Entrez
    id, or, when the model's Entrez id belongs to one model gene only, by the
    one input column carrying that Entrez id (so a renamed symbol still
    matches). An Entrez id shared by two genes can only be matched with its
    symbol; anything ambiguous is treated as missing. Columns without an
    Entrez id are ignored, and a repeated (symbol, Entrez id) pair is refused.
    """

    def __init__(self, gene_headers, rows):
        self.rows = rows
        self.by_pair, self.by_entrez = {}, defaultdict(list)
        self.ignored_columns = 0
        for position, header in enumerate(gene_headers):
            symbol, entrez = gene_identifier(header)
            if entrez is None:
                self.ignored_columns += 1
                continue
            if (symbol, entrez) in self.by_pair:
                raise InferenceRefused(f"Gene {symbol or ''} ({entrez}) names two expression columns")
            self.by_pair[(symbol, entrez)] = position
            self.by_entrez[entrez].append(position)
        self.n_columns = len(gene_headers)

    def __contains__(self, cell_id):
        return cell_id in self.rows

    def positions(self, model_headers, shared=()):
        """Column of each model gene, or ``None`` when one cannot be identified without doubt."""
        out = []
        for header in model_headers:
            symbol, entrez = gene_identifier(header)
            if entrez is None:
                return None
            position = self.by_pair.get((symbol, entrez))
            if position is None and entrez not in shared and len(self.by_entrez.get(entrez, ())) == 1:
                position = self.by_entrez[entrez][0]
            if position is None:
                return None
            out.append(position)
        return out

    def take(self, cell_id, positions):
        row = np.asarray(self.rows[cell_id], dtype=np.float64)
        if row.shape != (self.n_columns,):
            raise InferenceRefused(f"Expression row of {cell_id} has {row.size} values for {self.n_columns} columns")
        return row[positions]


def checkpoint_dose_table(path, manifest=None):
    """Tested concentration (uM) per compound and dose code, from the checkpoint's hash-checked training rows."""
    path = Path(path)
    if manifest is None:
        manifest = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
    digest = manifest.get("reference_predictions_sha256")
    if digest in _DOSE_TABLES:
        return _DOSE_TABLES[digest]
    reference = path / "reference_predictions.npz"
    if digest is None or file_sha256(reference) != digest:
        raise ValueError("Checkpoint reference predictions differ from the recorded SHA-256")
    with np.load(reference, allow_pickle=False) as ref:
        broads = ref["broads"].tolist()
        key = ref["broad"].astype(np.int64) * 16 + ref["code"].astype(np.int64)
        conc = np.asarray(ref["conc"], dtype=np.float64)
    order = np.argsort(key, kind="stable")
    key, conc = key[order], conc[order]
    starts = np.flatnonzero(np.r_[True, key[1:] != key[:-1]])
    low, high = np.minimum.reduceat(conc, starts), np.maximum.reduceat(conc, starts)
    if np.any(low != high):
        raise ValueError("A dose code has several tested concentrations")
    table = {b: {} for b in broads}
    for k, c in zip(key[starts].tolist(), low.tolist()):
        table[broads[k // 16]][k % 16] = c
    _DOSE_TABLES[digest] = table
    return table


def resolve_dose(tested, concentration, unit, claimed_code=None, factor=DOSE_MATCH_FACTOR):
    """``(dose_code, tested_uM, problem)`` for one request.

    ``tested`` maps a compound's dose codes to the concentrations it was
    trained at. The code is derived here from the concentration and its unit;
    a caller's ``claimed_code`` can only confirm it. No interpolation: a
    concentration further than ``factor`` from every tested one is off-grid.
    """
    try:
        number = float(concentration)
    except (TypeError, ValueError):
        return None, None, "concentration_not_a_number"
    if not math.isfinite(number) or number <= 0:
        return None, None, "concentration_not_positive"
    unit = str(unit).strip() if unit is not None else ""
    if unit not in UNITS_TO_MICROMOLAR:
        return None, None, f"unit_not_accepted:{unit or 'blank'}"
    micromolar = number * UNITS_TO_MICROMOLAR[unit]
    if not tested:
        return None, None, "compound_has_no_tested_dose"
    limit = math.log10(factor) + 1e-12
    ranked = sorted((abs(math.log10(micromolar) - math.log10(c)), code, c) for code, c in tested.items())
    hits = [item for item in ranked if item[0] <= limit]
    if not hits:
        distance, _code, value = ranked[0]
        return None, None, f"off_grid:nearest_tested_{value!r}_uM_is_{10.0 ** distance:.3g}_fold_away"
    if len(hits) > 1:
        return None, None, "ambiguous_dose:" + "_or_".join(repr(v) for _d, _c, v in hits) + "_uM"
    _distance, code, value = hits[0]
    if claimed_code is not None and str(claimed_code).strip() != "":
        try:
            claimed = int(str(claimed_code).strip())
        except ValueError:
            return None, None, f"dose_code_not_an_integer:{claimed_code}"
        if claimed != code:
            return None, None, f"conflicting_dose_code:claimed_{claimed}_derived_{code}"
    return code, value, None


def predict_requests(path, requests, expression, lineage_of, strict=False):
    """NumPy-only prediction of external requests from a saved checkpoint.

    Each request is a mapping with ``cell_id``, ``compound_id`` (the verified
    Broad id), ``concentration``, ``unit`` and optionally ``dose_code``. The
    dose code comes from the compound, concentration, unit and the frozen
    tolerance; the prediction is for the tested concentration of that code.
    ``expression`` is an ``ExpressionFrame`` and ``lineage_of`` maps a cell id
    to its OncoTree lineage. Returns one record per request: ``prediction``
    (``None`` when refused), ``dose_code``, ``tested_concentration_uM``,
    ``lineage_seen`` and ``problem``. ``strict`` raises on the first refusal.
    """
    manifest, arrays = load_checkpoint(path)
    doses = checkpoint_dose_table(path, manifest)
    eq = manifest["equation"]
    compounds = {c["broad_id"]: c for c in manifest["compounds"]}
    shared = shared_entrez_ids(manifest["features"]["gene_ids"])
    out = [{"prediction": None, "dose_code": None, "tested_concentration_uM": None, "lineage_seen": None,
            "problem": None} for _ in requests]
    by_compound = defaultdict(list)
    for i, request in enumerate(requests):
        compound = request.get("compound_id")
        if compound not in compounds:
            out[i]["problem"] = "unknown_compound"
            continue
        code, value, problem = resolve_dose(doses[compound], request.get("concentration"), request.get("unit"),
                                            request.get("dose_code"))
        if problem is None and not np.isfinite(arrays[f"{compounds[compound]['prefix']}/dose_median"][code]):
            problem = "dose_code_without_training_rows"
        blocks = compounds[compound].get("blocks", {})
        cell = request.get("cell_id")
        if problem is None and ("T" in blocks or "Tz" in blocks) and not lineage_of.get(cell):
            problem = "missing_lineage"
        if problem is None and ("X" in blocks or "Xz" in blocks) and cell not in expression:
            problem = "missing_expression"
        if problem is not None:
            out[i]["problem"] = problem
            continue
        out[i].update(dose_code=code, tested_concentration_uM=value)
        by_compound[compound].append(i)
    for compound, rows in by_compound.items():
        comp = compounds[compound]
        p = comp["prefix"]
        blocks = comp.get("blocks", {})
        x_all = None
        if "X" in blocks or "Xz" in blocks:
            positions = expression.positions(comp["screened_gene_ids"], shared)
            if positions is None:
                for i in rows:
                    out[i].update(problem="missing_genes", dose_code=None, tested_concentration_uM=None)
                rows = []
            if rows:
                raw = np.vstack([expression.take(requests[i]["cell_id"], positions) for i in rows])
                raw = np.where(np.isfinite(raw), raw, arrays[f"{p}/x_med"])
                x_all = (raw - arrays[f"{p}/x_mu"]) / arrays[f"{p}/x_sd"]
        if not rows:
            continue
        codes = np.array([out[i]["dose_code"] for i in rows], dtype=np.int64)
        base = arrays[f"{p}/dose_median"][codes]
        if eq == E0:
            for i, value in zip(rows, base):
                out[i]["prediction"] = float(value)
            continue
        conc = np.array([out[i]["tested_concentration_uM"] for i in rows], dtype=np.float64)
        z = ((np.log10(conc) - comp["z_mu"]) / comp["z_sd"])[:, None]
        levels = comp["levels"]
        lineage = [lineage_of.get(requests[i]["cell_id"]) for i in rows]
        onehot = np.array([[1.0 if lg == lv else 0.0 for lv in levels] for lg in lineage]).reshape(len(rows),
                                                                                                    len(levels))
        t = (onehot - arrays[f"{p}/t_mu"]) / arrays[f"{p}/t_sd"]
        unseen = np.array([lg not in levels for lg in lineage], dtype=bool)
        coef, col_mean = arrays[f"{p}/coef"], arrays[f"{p}/col_mean"]
        total = np.zeros(len(rows))
        for block, info in blocks.items():
            idx = np.asarray(info["coef_index"], dtype=np.int64)
            if block == "T":
                values = t
            elif block == "Tz":
                values = t * z
            elif block == "X":
                values = x_all[:, info["gene_positions"]]
            else:
                values = x_all[:, info["gene_positions"]] * z
            part = (values - col_mean[idx]) @ coef[idx]
            if block in ("T", "Tz"):
                part[unseen] = 0.0
            total += part
        for i, value, seen in zip(rows, base + total, ~unseen):
            out[i]["prediction"] = float(value)
            out[i]["lineage_seen"] = bool(seen)
    if strict:
        refused = Counter(r["problem"].split(":")[0] for r in out if r["problem"])
        if refused:
            raise InferenceRefused(f"Requests refused: {dict(refused)}")
    return out


def verify_checkpoint_fresh(path):
    """Reload a candidate in a process that imports only NumPy and this file's prediction path.

    The training rows go through ``predict_requests`` as external requests
    would: the dose code is derived from the concentration and confirmed
    against the recorded one, and expression is aligned by Entrez id from the
    source matrix's own headers.
    """
    path = Path(path)
    code = f"""
import json, sys, numpy as np
sys.path.insert(0, {str(Path(__file__).resolve().parent)!r})
import equation_benchmark as eb
manifest, _ = eb.load_checkpoint({str(path)!r})
ref = np.load({str(path / 'reference_predictions.npz')!r}, allow_pickle=False)
expr_ids = json.load(open({str(ROOT / '.data-cache' / 'depmap-24q4' / 'expression_ids.json')!r}))
matrix = np.load({str(ROOT / '.data-cache' / 'depmap-24q4' / 'expression.npy')!r}, mmap_mode='r')
genes = json.load(open({str(ROOT / '.data-cache' / 'depmap-24q4' / 'expression_genes.json')!r}))
row_of = {{c: i for i, c in enumerate(expr_ids)}}
cells = ref['cells'].tolist()
frame = eb.ExpressionFrame(genes, {{c: np.asarray(matrix[row_of[c]], dtype=np.float32).astype(np.float64)
                                   for c in cells}})
lineage = {{c: v['lineage'] for c, v in manifest['cells'].items()}}
broads = ref['broads'].tolist()
requests = [{{'cell_id': cells[c], 'compound_id': broads[b], 'concentration': float(x), 'unit': 'uM',
             'dose_code': int(k)}} for c, b, x, k in zip(ref['cell'].tolist(), ref['broad'].tolist(),
                                                        ref['conc'].tolist(), ref['code'].tolist())]
records = eb.predict_requests({str(path)!r}, requests, frame, lineage)
pred = np.array([np.nan if r['prediction'] is None else r['prediction'] for r in records])
diff = np.abs(pred - ref['prediction'])
mods = sorted(m for m in sys.modules if m in ('donor_signal_diagnostic', 'interaction_network', 'response_model'))
print(json.dumps({{'inference': eb.INFERENCE_VERSION, 'n_rows': int(pred.size),
                  'n_refused': sum(1 for r in records if r['problem']),
                  'n_bitwise_equal': int((pred == ref['prediction']).sum()),
                  'max_abs_difference': float(np.nanmax(diff)) if diff.size else None,
                  'n_nonfinite': int((~np.isfinite(pred)).sum()), 'training_modules_imported': mods}}))
"""
    started = time.perf_counter()
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    report = json.loads(done.stdout.strip().splitlines()[-1])
    report["seconds"] = time.perf_counter() - started
    report["passed"] = (report["n_nonfinite"] == 0 and report["n_refused"] == 0
                        and report["max_abs_difference"] is not None
                        and report["max_abs_difference"] <= 1e-12 and not report["training_modules_imported"])
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("plan")
    p = sub.add_parser("run")
    p.add_argument("--n-boot", type=int, default=N_BOOT)
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--limit", type=int, help="first N eligible drugs only (timing checks)")
    p.add_argument("--out", default=str(OUT_DIR))
    p = sub.add_parser("bundle-donors")
    p.add_argument("--bundle", default=str(ROOT / ".data-cache" / "known-drug-bundle" /
                                         "qhl-hts002-known-drug-models-0.2.0"))
    sub.add_parser("amendment", help="post-hoc amendment 1: term-removal rule and extra comparisons")
    p = sub.add_parser("retrain")
    p.add_argument("--equation", choices=EQUATIONS[:5], required=True)
    p.add_argument("--selection", required=True, help="why this equation (e.g. registered rule, amendment 1)")
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--limit", type=int)
    p = sub.add_parser("verify-checkpoint")
    p.add_argument("--checkpoint", required=True)
    args = parser.parse_args(argv)
    if args.command == "plan":
        plan, sha = load_plan()
        result = {"experiment_id": plan["experiment_id"], "plan_sha256": sha, "decisions": plan["decision_comparisons"]}
    elif args.command == "run":
        result = run_benchmark(out_dir=args.out, n_boot=args.n_boot, workers=args.workers, limit=args.limit)
        result = {k: result[k] for k in ("summary_table", "decisions", "winner", "per_drug_summary", "data", "seconds")}
    elif args.command == "bundle-donors":
        result = bundle_donor_check(args.bundle)
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        (OUT_DIR / "bundle_donor_check.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    elif args.command == "retrain":
        bundle = ROOT / ".data-cache" / "known-drug-bundle" / "qhl-hts002-known-drug-models-0.2.0"
        incumbent = None
        if (bundle / "manifest.json").exists():
            m = json.loads((bundle / "manifest.json").read_text())
            incumbent = {"version": m["content"]["bundle_version"], "content_sha256": m["content_sha256"],
                         "path": str(bundle.relative_to(ROOT)), "role": "frozen seven-drug bundle for the partner study"}
        studies = []
        registry_file = ROOT / ".data-cache" / "studies" / "registry.json"
        if registry_file.exists():
            for key, entry in sorted(json.loads(registry_file.read_text())["releases"].items()):
                if entry["role"] in ("development", "predictor_source"):
                    studies.append({"release": key, "role": entry["role"],
                                    "manifest_sha256": entry["manifests"][-1]["manifest_sha256"]})
        manifest = retrain_candidate(args.equation, workers=args.workers, limit=args.limit, incumbent=incumbent,
                                     selection=args.selection, study_manifests=studies)
        result = {k: manifest[k] for k in ("version", "equation", "created_utc", "arrays_sha256", "seconds")}
        result["n_compounds"] = len(manifest["compounds"])
    elif args.command == "amendment":
        result = amendment_report()
    else:
        result = verify_checkpoint_fresh(args.checkpoint)
        out = Path(args.checkpoint) / "fresh_process_check.json"
        out.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2, default=str))
    return 0


if __name__ == "__main__":
    sys.exit(main())
