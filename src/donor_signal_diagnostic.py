"""Can pretreatment expression predict donor (cell-line) differences for known compounds?

This is a bounded, CPU-only, *linear* diagnostic. It does not enlarge or retrain
the interaction network. It reuses the locked pilot partition
(``src/interaction_network.py``) and evaluates only on the existing unseen-donor
development slice (``val_donor``). The previously inspected frozen holdout is
never reopened here.

The question under test: for a known compound at a matched nominal dose, do two
independent donor cell lines differ in PRISM HTS002 log2 fold change in a way
that pretreatment expression predicts, beyond what a drug-and-dose median or a
tissue label already explain?

Three stages, each a subcommand:

``audit``
    Measurement alignment. Verifies compound, cell, donor, concentration, dose
    unit, and assay/control provenance. For every nominal-dose contrast group it
    reports the range of original concentrations, separates harmless decimal
    formatting from meaningful dose differences, and applies a documented
    exclusion rule. If the official replicate-level PRISM files are present it
    measures triplicate agreement at matched compound+cell+dose (the measurement
    noise floor); it never estimates replicate noise from the collapsed matrix
    and never treats different cell lines as replicates.

``panel``
    A small positive-control panel of published drug-biomarker examples from the
    original PRISM publication (Corsello et al., 2020, PMC7328899). Each example
    is resolved to a local HTS002 broad id, and each biomarker gene is checked
    for presence in DepMap and for survival of the 256-gene variance selection.
    Every example is reported, including misses.

``run``
    Fits and compares, on identical eligible rows of the unseen-donor slice:
    a training compound-and-dose median; a training-only tissue-aware baseline;
    regularized expression ridge models on the broad gene set and on the 256
    selected genes; and a compact ridge on the published biomarker genes.
    Normalization, imputation, and the ridge penalty are fit only inside
    donor-grouped training folds. Reports per-compound and compound-macro MAE,
    cell-effect error, and within-(compound,dose) rank correlation, with paired
    donor-resampling intervals. Results are labeled exploratory because this
    development slice has already been inspected.

Patient-response inference stays unavailable. Exposure duration is undocumented
for this screen and is not predicted. The output is a PRISM log2 fold change
relative to DMSO, not a clinical effect.
"""

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prism_loader  # noqa: E402
import response_model  # noqa: E402
import interaction_network as inet  # noqa: E402


ROOT = Path(__file__).resolve().parents[1]
ARTIFACT_ROOT = ROOT / ".data-cache" / "donor-signal-diagnostic"
REPLICATE_CACHE = ROOT / ".data-cache" / "prism-19q4-replicate"
EXPERIMENT_ID = "qhl-hts002-donor-signal-diagnostic-0.1.0"
EVAL_SLICE = "val_donor"  # unseen donors, training scaffolds: the "unseen-donor development slice"

# The documented dose-alignment rule. A nominal-dose bin is on-grid when the
# published concentration is within a factor of two of the nominal 10/4**k grid
# (``response_model.MAX_LOG_DISTANCE`` == log10(2)). Harmless decimal formatting
# (tiny |log10| deviation) is retained. A (compound, bin) that resolves to more
# than one distinct published concentration, or to an off-grid concentration, is
# a genuine mismatch and is excluded from donor contrasts.
FORMATTING_LOG_TOLERANCE = 1e-3  # |log10(a)-log10(b)| below this is formatting, not a dose change

# Positive-control panel. These are literature-informed diagnostics on
# previously studied data, NOT independent validation or novel discoveries.
# Each entry records the published association and an exact quote from
# Corsello et al. (2020), Nat Cancer, "Discovering the anti-cancer potential of
# non-oncology drugs by systematic viability profiling", PMC7328899.
PRISM_PUBLICATION = {
    "citation": (
        "Corsello SM, Nagari RT, Spangler RD, et al. Discovering the anti-cancer "
        "potential of non-oncology drugs by systematic viability profiling. "
        "Nat Cancer. 2020;1:235-248. PMC7328899."
    ),
    "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC7328899/",
}
PANEL = [
    {
        "example": "tepoxalin_ABCB1_sensitivity",
        "compound_names": ["tepoxalin"],
        "genes": ["ABCB1"],
        "direction": "high ABCB1 expression -> sensitivity (opposite of oncology drugs)",
        # Expected sign of corr(gene expression, log2 fold change). log2FC < 0 is
        # killing/sensitivity, so "high gene -> sensitivity" implies a negative
        # correlation; "high gene -> resistance" (or "low gene -> sensitivity")
        # implies a positive correlation.
        "expected_corr_sign": -1,
        "quote": (
            "An unexpected finding, however, was that a single drug, tepoxalin, had "
            "the opposite relationship to ABCB1: high ABCB1 expression predicted "
            "sensitivity to tepoxalin."
        ),
    },
    {
        "example": "ABCB1_resistance_oncology",
        "compound_names": ["docetaxel", "paclitaxel", "vincristine", "vinorelbine", "carfilzomib"],
        "genes": ["ABCB1"],
        "direction": "high ABCB1 expression -> resistance",
        "expected_corr_sign": +1,
        "quote": (
            "As expected, high mRNA expression of the ABCB1 transporter (encoding "
            "ABCB1, also known as MDR1 or p-glycoprotein) was the top predictor of "
            "resistance to numerous oncology drugs including taxanes (docetaxel and "
            "paclitaxel), vinca alkaloids (vincristine and vinorelbine), and "
            "proteasome inhibitors (carfilzomib)."
        ),
    },
    {
        "example": "disulfiram_metallothionein_sensitivity",
        "compound_names": ["disulfiram"],
        "genes": ["MT1E", "MT2A"],
        "direction": "low MT1E/MT2A expression -> sensitivity (high -> resistance)",
        "expected_corr_sign": +1,
        "quote": (
            "Examination of the relevant region of 16q revealed that both copy "
            "number loss and low expression of the metallothionein-encoding genes "
            "MT1E and MT2A were correlated with disulfiram-induced cell killing "
            "(Pearson correlations of 0.33 and 0.23, respectively, across 560 lines)."
        ),
    },
    {
        "example": "PDE3A_inducers_sensitivity",
        "compound_names": ["anagrelide", "zardaverine", "tanaproget", "AG-1296", "DCEBIO"],
        "genes": ["PDE3A"],
        "direction": "high PDE3A expression -> sensitivity",
        "expected_corr_sign": -1,
        "quote": (
            "Among the genomic features most highly correlated with non-oncology "
            "drug activity was the expression of the gene PDE3A (phosphodiesterase "
            "3A), whose expression correlated with killing by 11 structurally "
            "diverse compounds."
        ),
    },
]


# ----------------------------------------------------------------------------
# Shared frame / partition
# ----------------------------------------------------------------------------
def load_frame_and_partition(warehouse=None):
    config = inet.TrainConfig()
    frame = inet.load_frame(config, warehouse=warehouse)
    partition = inet.assign_partitions(
        frame["scaffolds"], frame["donor_groups"],
        frame["cell_index"], frame["compound_index"], config,
    )
    inet.assert_split_separation(partition, frame["cell_index"], frame["compound_index"])
    return config, frame, partition


def gene_symbol(gene_id):
    """DepMap ids look like ``SYMBOL (ENTREZ)``. Return the leading symbol."""
    return str(gene_id).split(" (")[0]


# ----------------------------------------------------------------------------
# Stage 1: measurement alignment audit
# ----------------------------------------------------------------------------
def dose_alignment_audit(warehouse=None):
    """Range of published concentrations per nominal bin, and the exclusion set."""
    warehouse = warehouse or prism_loader.DEFAULT_WAREHOUSE
    con = prism_loader.connect(warehouse)
    rows = con.execute(
        """
        SELECT t.broad_id, t.name, CAST(t.dose AS DOUBLE) AS dose
        FROM treatment t
        WHERE t.screen_id = ?
        ORDER BY t.broad_id, dose
        """,
        [response_model.HTS_SCREEN],
    ).fetchall()
    con.close()
    broad = np.array([r[0] for r in rows], dtype=object)
    names = {r[0]: r[1] for r in rows}
    doses = np.array([r[2] for r in rows], dtype=np.float64)
    codes = response_model.dose_codes(doses)
    nominal = response_model.NOMINAL_DOSES

    bins = []
    for c in range(8):
        sel = codes == c
        if not sel.any():
            bins.append({"code": c, "nominal_uM": nominal[c], "n_columns": 0})
            continue
        d = doses[sel]
        dev = np.abs(np.log10(d) - math.log10(nominal[c]))
        bins.append({
            "code": c,
            "nominal_uM": float(nominal[c]),
            "n_columns": int(sel.sum()),
            "min_published_uM": float(d.min()),
            "max_published_uM": float(d.max()),
            "fold_range": float(d.max() / d.min()),
            "max_abs_log10_dev_from_nominal": float(dev.max()),
            "n_distinct_published_values": int(np.unique(np.round(d, 10)).size),
        })

    # Per-compound: a clean 4-fold series, one column per bin, is dose-aligned
    # for a cross-donor contrast (both donors share the one column => identical
    # concentration). Excluded: off-grid columns and any (compound, bin) with
    # more than one distinct published concentration.
    from collections import defaultdict
    by_compound = defaultdict(list)
    for b, d in zip(broad, doses):
        by_compound[b].append(d)

    off_grid = []
    for b, d, c in zip(broad, doses, codes):
        if c < 0:
            off_grid.append({"broad_id": b, "name": names[b], "published_uM": float(d)})

    duplicate_bin_compounds = []
    for b, ds in by_compound.items():
        cc = response_model.dose_codes(np.array(sorted(ds)))
        on = cc[cc >= 0]
        if on.size != np.unique(on).size:
            duplicate_bin_compounds.append({"broad_id": b, "name": names[b],
                                            "published_uM": sorted(float(x) for x in ds)})

    ratios = []
    for b, ds in by_compound.items():
        if len(ds) == 8:
            s = sorted(ds)
            ratios.extend(s[i + 1] / s[i] for i in range(7))
    ratios = np.array(ratios) if ratios else np.array([np.nan])

    excluded_broad_ids = sorted({r["broad_id"] for r in off_grid}
                                | {r["broad_id"] for r in duplicate_bin_compounds})
    return {
        "screen": response_model.HTS_SCREEN,
        "assay_id": response_model.SECONDARY_ASSAY,
        "control": prism_loader.PRISM_CONTROL,
        "concentration_unit": prism_loader.PRISM_CONCENTRATION_UNIT,
        "exposure_time": None,
        "n_compounds": len(by_compound),
        "columns_per_compound": {int(k): int(v) for k, v in
                                 zip(*np.unique([len(v) for v in by_compound.values()],
                                                return_counts=True))},
        "within_compound_consecutive_ratio": {
            "median": float(np.nanmedian(ratios)),
            "min": float(np.nanmin(ratios)),
            "max": float(np.nanmax(ratios)),
            "ideal": 4.0,
        },
        "nominal_bins": bins,
        "formatting_vs_meaningful": (
            "Within a compound the 8 columns form a clean 4-fold series "
            "(median consecutive ratio ~4.0); decimal differences such as "
            "0.00061034 vs 0.000610352 are formatting of one concentration. "
            "The ~1.8x spread per nominal bin is across compounds, whose "
            "per-compound top dose varies; it does not change the concentration "
            "either donor sees within one compound's shared column."
        ),
        "exclusion_rule": (
            "Exclude a (compound, nominal-bin) donor contrast when the bin maps "
            "to an off-grid published concentration (|log10 dev| > log10 2) or to "
            "more than one distinct published concentration for that compound. "
            "Both donors must be measured on the same published-concentration "
            "column. Harmless decimal formatting (|log10 dev| < %g) is retained."
            % FORMATTING_LOG_TOLERANCE
        ),
        "off_grid_columns": off_grid,
        "duplicate_bin_compounds": duplicate_bin_compounds,
        "excluded_broad_ids": excluded_broad_ids,
    }


def replicate_agreement(replicate_cache=REPLICATE_CACHE):
    """Within-triplicate agreement at matched compound+cell+dose for HTS002.

    Uses the official replicate-level files (not the replicate-collapsed matrix).
    Different cell lines are never treated as replicates.
    """
    cache = Path(replicate_cache)
    treat = cache / "secondary-screen-replicate-treatment-info.csv"
    matrix = cache / "secondary-screen-logfold-change.csv"
    if not (treat.exists() and matrix.exists()):
        return {
            "available": False,
            "reason": (
                "Official replicate-level PRISM files not present. Expected "
                "secondary-screen-replicate-treatment-info.csv and "
                "secondary-screen-logfold-change.csv (replicate level) under "
                f"{cache}. Download from Figshare 9393293 v4 (file ids 20237760, "
                "20237730). Replicate noise is NOT estimated from the collapsed "
                "matrix and different cell lines are NOT treated as replicates."
            ),
        }
    import csv
    from collections import defaultdict
    col_key = {}
    with treat.open(newline="") as fh:
        for row in csv.DictReader(fh):
            if row["screen_id"] == response_model.HTS_SCREEN and \
               row["perturbation_type"] == "experimental_treatment":
                col_key[row["column_name"]] = (row["broad_id"], row["dose"])
    with matrix.open() as fh:
        header = fh.readline().rstrip("\n").split(",")
        cols = header[1:]
        keep = [i for i, c in enumerate(cols) if c in col_key]
        keys = [col_key[cols[i]] for i in keep]
        n_rows_guess = sum(1 for _ in fh)
    data = np.empty((n_rows_guess, len(keep)), dtype=np.float32)
    with matrix.open() as fh:
        fh.readline()
        r = 0
        for line in fh:
            parts = line.rstrip("\n").split(",")
            data[r] = np.array(
                [np.nan if (parts[1 + i] in ("", "NA")) else parts[1 + i] for i in keep],
                dtype=np.float32,
            )
            r += 1
    data = data[:r]
    groups = defaultdict(list)
    for j, k in enumerate(keys):
        groups[k].append(j)
    within_sd = []
    within_range = []
    rep_counts = []
    for idx in groups.values():
        sub = data[:, idx]
        finite = np.isfinite(sub)
        cnt = finite.sum(axis=1)
        ok = cnt >= 2
        rep_counts.append(cnt[cnt >= 1])
        if not ok.any():
            continue
        s = sub[ok]
        f = np.isfinite(s)
        c = f.sum(axis=1)
        mean = np.where(f, s, 0.0).sum(axis=1) / c
        sample_var = np.where(f, (s - mean[:, None]) ** 2, 0.0).sum(axis=1) / (c - 1)
        within_sd.append(np.sqrt(sample_var))
        smax = np.where(f, s, -np.inf).max(axis=1)
        smin = np.where(f, s, np.inf).min(axis=1)
        within_range.append(smax - smin)
    within_sd = np.concatenate(within_sd)
    within_range = np.concatenate(within_range)
    rep_counts = np.concatenate(rep_counts)
    mean_sd = float(np.nanmean(within_sd))
    eff_k = float(rep_counts.mean())
    collapsed_se = mean_sd / math.sqrt(eff_k)

    def q(a, p):
        return float(np.nanpercentile(a, p))

    return {
        "available": True,
        "source": "secondary-screen-logfold-change.csv (replicate level)",
        "screen": response_model.HTS_SCREEN,
        "n_triplicate_groups": len(groups),
        "replicate_matrix_shape": [int(data.shape[0]), int(data.shape[1])],
        "n_cell_group_obs_ge2_reps": int(within_sd.size),
        "mean_effective_reps_per_collapsed_entry": eff_k,
        "within_replicate_sd_log2fc": {
            "mean": mean_sd, "median": q(within_sd, 50),
            "p25": q(within_sd, 25), "p75": q(within_sd, 75), "p90": q(within_sd, 90),
        },
        "within_replicate_range_log2fc": {
            "mean": float(np.nanmean(within_range)), "median": q(within_range, 50),
            "p90": q(within_range, 90),
        },
        "noise_floor_on_donor_difference": {
            "raw_single_replicate_mae": float(math.sqrt(2) * mean_sd * math.sqrt(2 / math.pi)),
            "collapsed_label_mae": float(math.sqrt(2) * collapsed_se * math.sqrt(2 / math.pi)),
            "note": (
                "SD(A-B)=sqrt(2)*noise SD; MAE(|A-B|)=SD(A-B)*sqrt(2/pi) under a "
                "Gaussian noise model. The collapsed label averages ~%.2f reps, so "
                "its per-entry noise SD is the single-replicate SD / sqrt(reps)."
                % eff_k
            ),
        },
    }


# ----------------------------------------------------------------------------
# Stage 2: positive-control panel
# ----------------------------------------------------------------------------
def _spearman(a, b):
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if a.size < 3 or a.std() == 0 or b.std() == 0:
        return float("nan")
    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    return float(np.corrcoef(ra, rb)[0, 1])


def _per_cell_compound_response(frame, codes, compound_pos, development_mask):
    """Each development cell's mean on-grid log2FC for one compound."""
    responses = np.asarray(frame["responses"], dtype=np.float64)
    cell_index = np.asarray(frame["cell_index"], dtype=np.int64)
    compound_index = np.asarray(frame["compound_index"], dtype=np.int64)
    sel = (compound_index == compound_pos) & (codes >= 0) & (codes < 8) \
        & np.isfinite(responses) & development_mask[cell_index]
    if not sel.any():
        return {}
    from collections import defaultdict
    acc = defaultdict(list)
    for c, y in zip(cell_index[sel], responses[sel]):
        acc[int(c)].append(y)
    return {c: float(np.mean(v)) for c, v in acc.items()}


def positive_control_panel(warehouse=None):
    config, frame, partition = load_frame_and_partition(warehouse)
    train_cells = np.flatnonzero([d in partition["train_donors"] for d in frame["donor_groups"]])
    schema = inet.fit_gene_schema(frame["cell_matrix"], train_cells, frame["gene_ids"], config.gene_keep)
    selected = set(schema.gene_ids)
    gene_ids = frame["gene_ids"]
    symbol_to_id = {}
    for g in gene_ids:
        symbol_to_id.setdefault(gene_symbol(g), g)
    # development cells (train + validation donors); the frozen holdout is excluded
    development_donors = partition["train_donors"] | partition["val_donors"]
    development_mask = np.array([d in development_donors for d in frame["donor_groups"]])
    codes = response_model.dose_codes(frame["doses"])
    matrix = np.asarray(frame["cell_matrix"], dtype=np.float64)
    compound_pos = {lab: i for i, lab in enumerate(frame["compound_labels"])}

    # training variance rank, to explain in/out of the 256 selection
    train_matrix = matrix[train_cells]
    median = np.nanmedian(train_matrix, axis=0)
    imputed = np.where(np.isfinite(train_matrix), train_matrix, median)
    variance = imputed.var(axis=0)
    order = np.argsort(-variance, kind="mergesort")
    rank_of = {int(order[i]): i for i in range(order.size)}

    con = prism_loader.connect(warehouse or prism_loader.DEFAULT_WAREHOUSE)

    def resolve(name):
        rows = con.execute(
            "SELECT DISTINCT t.broad_id FROM treatment t "
            "WHERE t.screen_id = ? AND lower(t.name) = lower(?)",
            [response_model.HTS_SCREEN, name],
        ).fetchall()
        return [r[0] for r in rows]

    present_broad = set(frame["compound_labels"])
    panel = []
    for entry in PANEL:
        gene_positions = {sym: gene_ids.index(symbol_to_id[sym])
                          for sym in entry["genes"] if symbol_to_id.get(sym)}
        compounds = []
        for name in entry["compound_names"]:
            ids = resolve(name)
            modeled = [b for b in ids if b in present_broad]
            # per-compound literature reproduction: correlate each biomarker gene's
            # expression with this compound's per-cell mean log2FC (development cells)
            correlations = {}
            if modeled:
                per_cell = _per_cell_compound_response(frame, codes, compound_pos[modeled[0]],
                                                       development_mask)
                cells = np.array(sorted(per_cell), dtype=np.int64)
                y = np.array([per_cell[int(c)] for c in cells]) if cells.size else np.array([])
                for sym, gi in gene_positions.items():
                    if cells.size >= 3:
                        expr = matrix[cells, gi]
                        ok = np.isfinite(expr)
                        rho = _spearman(expr[ok], y[ok])
                        matches = (np.sign(rho) == entry["expected_corr_sign"]) \
                            if np.isfinite(rho) else None
                        correlations[sym] = {
                            "spearman_expr_vs_log2fc": rho,
                            "n_cells": int(ok.sum()),
                            "expected_sign": entry["expected_corr_sign"],
                            "sign_matches_published": bool(matches) if matches is not None else None,
                        }
            compounds.append({
                "name": name,
                "hts002_broad_ids": ids,
                "in_hts002": bool(ids),
                "in_modeled_frame": bool(modeled),
                "biomarker_correlation_development_cells": correlations,
            })
        genes = []
        for sym in entry["genes"]:
            gid = symbol_to_id.get(sym)
            genes.append({
                "symbol": sym,
                "depmap_gene_id": gid,
                "in_depmap": gid is not None,
                "in_256_selection": gid in selected if gid else False,
                "training_variance_rank": (rank_of[gene_ids.index(gid)] if gid else None),
            })
        panel.append({
            "example": entry["example"],
            "direction": entry["direction"],
            "expected_corr_sign": entry["expected_corr_sign"],
            "quote": entry["quote"],
            "compounds": compounds,
            "genes": genes,
        })
    con.close()
    return {
        "publication": PRISM_PUBLICATION,
        "disclaimer": (
            "Literature-informed diagnostics on previously studied data. Not "
            "independent validation and not novel discoveries. Examples were "
            "fixed before inspecting any new response result and are reported in "
            "full, including misses."
        ),
        "n_selected_genes": config.gene_keep,
        "n_total_genes": len(gene_ids),
        "panel": panel,
    }


# ----------------------------------------------------------------------------
# Stage 3: diagnostic models
# ----------------------------------------------------------------------------
def _compound_dose_table(responses, compound_index, codes, mask):
    on = mask & (codes >= 0) & (codes < 8)
    key = compound_index[on] * 8 + codes[on]
    order = np.argsort(key, kind="mergesort")
    key = key[order]
    values = responses[on][order]
    table = {}
    if key.size:
        change = np.flatnonzero(np.diff(key)) + 1
        for a, b in zip(np.r_[0, change], np.r_[change, key.size]):
            table[int(key[a])] = float(np.median(values[a:b]))
    dose_medians, _ = response_model.fit_dose_median(codes[mask], responses[mask])
    dose_table = {int(k): float(v) for k, v in dose_medians.items()}
    return table, dose_table


def _predict_compound_dose(rows, compound_index, codes, table, dose_table):
    out = np.empty(rows.size, dtype=np.float64)
    for i, r in enumerate(rows):
        out[i] = table.get(int(compound_index[r] * 8 + codes[r]),
                           dose_table.get(int(codes[r]), np.nan))
    return out


def _standardize_fit(matrix, train_idx):
    med = np.nanmedian(matrix[train_idx], axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    filled = np.where(np.isfinite(matrix[train_idx]), matrix[train_idx], med)
    mu = filled.mean(axis=0)
    sd = filled.std(axis=0)
    sd[sd < 1e-8] = 1.0
    return med, mu, sd


def _design(matrix, idx, cols, med, mu, sd):
    block = matrix[np.ix_(idx, cols)]
    filled = np.where(np.isfinite(block), block, med[cols])
    return (filled - mu[cols]) / sd[cols]


def _dual_ridge_fit(x, y, alpha):
    """Kernel (dual) ridge for p >= n: solve an n x n system.

    Returns a predictor closure for a new standardized design matrix.
    """
    gram = x @ x.T
    n = gram.shape[0]
    coef = np.linalg.solve(gram + alpha * np.eye(n), y)

    def predict(x_new):
        return (x_new @ x.T) @ coef

    return predict


def _donor_folds(train_cells, donor_groups, n_folds, seed):
    donors = np.array([donor_groups[c] for c in train_cells])
    uniq = np.unique(donors)
    rng = np.random.default_rng(seed)
    assign = rng.integers(0, n_folds, size=uniq.size)
    fold_of = {d: int(assign[i]) for i, d in enumerate(uniq)}
    return np.array([fold_of[d] for d in donors])


def _select_alpha(matrix, train_cells, cols, target, donor_groups, alphas, n_folds, seed):
    fold = _donor_folds(train_cells, donor_groups, n_folds, seed)
    best_alpha, best_err = alphas[0], np.inf
    for alpha in alphas:
        errs = []
        for f in range(n_folds):
            tr = train_cells[fold != f]
            va = train_cells[fold == f]
            if va.size == 0 or tr.size < 2:
                continue
            med, mu, sd = _standardize_fit(matrix, tr)
            xtr = _design(matrix, tr, cols, med, mu, sd)
            xva = _design(matrix, va, cols, med, mu, sd)
            predict = _dual_ridge_fit(xtr, target[tr], alpha)
            errs.append(float(np.mean(np.abs(predict(xva) - target[va]))))
        err = float(np.mean(errs)) if errs else np.inf
        if err < best_err - 1e-12:
            best_err, best_alpha = err, alpha
    return best_alpha, best_err


def _cell_effect_mae(y, pred, compound_index, codes, rng_rows=None):
    """Compound-macro MAE of within-(compound,dose) cell deviations."""
    key = compound_index * 8 + codes
    uniq, inv = np.unique(key, return_inverse=True)
    counts = np.bincount(inv)
    sum_y = np.bincount(inv, weights=y)
    sum_p = np.bincount(inv, weights=pred)
    mean_y = sum_y / counts
    mean_p = sum_p / counts
    keep = counts[inv] >= 2
    dev_y = y - mean_y[inv]
    dev_p = pred - mean_p[inv]
    abs_err = np.abs(dev_y - dev_p)
    comp = compound_index
    from collections import defaultdict
    per_compound = defaultdict(list)
    for i in np.flatnonzero(keep):
        per_compound[int(comp[i])].append(abs_err[i])
    if not per_compound:
        return float("nan"), 0
    return float(np.mean([np.mean(v) for v in per_compound.values()])), len(per_compound)


def _rank_correlation(y, pred, compound_index, codes, min_cells=3):
    key = compound_index * 8 + codes
    cors = []
    for g in np.unique(key):
        sel = key == g
        if sel.sum() < min_cells:
            continue
        a, b = y[sel], pred[sel]
        if a.std() == 0 or b.std() == 0:
            continue
        ra = np.argsort(np.argsort(a)).astype(float)
        rb = np.argsort(np.argsort(b)).astype(float)
        cors.append(float(np.corrcoef(ra, rb)[0, 1]))
    if not cors:
        return float("nan"), 0
    return float(np.mean(cors)), len(cors)


def _compound_macro_mae(y, pred, compound_index):
    from collections import defaultdict
    per = defaultdict(list)
    for i in range(y.size):
        per[int(compound_index[i])].append(abs(y[i] - pred[i]))
    return float(np.mean([np.mean(v) for v in per.values()])), len(per)


def run_diagnostic(warehouse=None, n_boot=300, seed=1904, output_dir=None):
    started = time.perf_counter()
    config, frame, partition = load_frame_and_partition(warehouse)
    responses = np.asarray(frame["responses"], dtype=np.float64)
    cell_index = np.asarray(frame["cell_index"], dtype=np.int64)
    compound_index = np.asarray(frame["compound_index"], dtype=np.int64)
    codes = response_model.dose_codes(frame["doses"])
    donor_groups = frame["donor_groups"]
    n_cells = len(frame["cell_labels"])

    # documented dose-alignment exclusion
    audit = dose_alignment_audit(warehouse)
    excluded = set(audit["excluded_broad_ids"])
    compound_excluded = np.array([lab in excluded for lab in frame["compound_labels"]])
    row_excluded = compound_excluded[compound_index]

    on_grid = (codes >= 0) & (codes < 8) & np.isfinite(responses) & (~row_excluded)
    train_mask = partition["masks"]["train"] & on_grid
    eval_mask = partition["masks"][EVAL_SLICE] & on_grid
    train_rows = np.flatnonzero(train_mask)
    eval_rows = np.flatnonzero(eval_mask)

    table, dose_table = _compound_dose_table(responses, compound_index, codes, train_mask)
    m_train = _predict_compound_dose(train_rows, compound_index, codes, table, dose_table)
    m_eval = _predict_compound_dose(eval_rows, compound_index, codes, table, dose_table)
    dev_train = responses[train_rows] - m_train

    # per-cell training sensitivity (donor main effect)
    s_cell = np.full(n_cells, np.nan)
    for c in np.unique(cell_index[train_rows]):
        s_cell[c] = float(np.mean(dev_train[cell_index[train_rows] == c]))
    train_cells = np.flatnonzero(np.isfinite(s_cell))
    eval_cells = np.unique(cell_index[eval_rows])

    matrix = np.asarray(frame["cell_matrix"], dtype=np.float64)
    gene_ids = frame["gene_ids"]
    selected = set(inet.fit_gene_schema(frame["cell_matrix"], train_cells, gene_ids, config.gene_keep).gene_ids)
    cols_all = np.arange(len(gene_ids))
    cols_256 = np.array([i for i, g in enumerate(gene_ids) if g in selected])
    biomarker_symbols = {sym for entry in PANEL for sym in entry["genes"]}
    cols_bio = np.array([i for i, g in enumerate(gene_ids) if gene_symbol(g) in biomarker_symbols])

    alphas_dense = [1.0, 10.0, 100.0, 1000.0, 10000.0]
    alphas_compact = [0.01, 0.1, 1.0, 10.0, 100.0]

    predictions = {"compound_dose_median": m_eval.copy()}

    # tissue-aware baseline (training only; unseen tissue -> 0)
    catalog = {r["depmap_id_exact"]: (r.get("oncotree_lineage") or "NA")
               for r in response_model.load_catalog()}
    cell_tissue = np.array([catalog.get(lab, "NA") for lab in frame["cell_labels"]], dtype=object)
    tissue_mean = {}
    for tt in np.unique(cell_tissue[train_cells]):
        tissue_mean[tt] = float(np.mean(s_cell[train_cells[cell_tissue[train_cells] == tt]]))
    s_tissue = np.zeros(n_cells)
    unseen_tissue_cells = 0
    for c in eval_cells:
        if cell_tissue[c] in tissue_mean:
            s_tissue[c] = tissue_mean[cell_tissue[c]]
        else:
            unseen_tissue_cells += 1
    predictions["tissue_aware"] = m_eval + s_tissue[cell_index[eval_rows]]

    chosen_alpha = {}
    for name, cols, alphas in (
        ("expression_ridge_broad", cols_all, alphas_dense),
        ("expression_ridge_256", cols_256, alphas_dense),
        ("biomarker_compact", cols_bio, alphas_compact),
    ):
        alpha, cv_err = _select_alpha(matrix, train_cells, cols, s_cell, donor_groups,
                                      alphas, n_folds=5, seed=seed)
        chosen_alpha[name] = {"alpha": alpha, "cv_mae": cv_err, "n_features": int(cols.size)}
        med, mu, sd = _standardize_fit(matrix, train_cells)
        predict = _dual_ridge_fit(_design(matrix, train_cells, cols, med, mu, sd),
                                  s_cell[train_cells], alpha)
        s_hat = np.full(n_cells, np.nan)
        s_hat[eval_cells] = predict(_design(matrix, eval_cells, cols, med, mu, sd))
        predictions[name] = m_eval + s_hat[cell_index[eval_rows]]

    # identical eligible rows: finite label and finite under every model
    keep = np.isfinite(responses[eval_rows])
    for pred in predictions.values():
        keep &= np.isfinite(pred)
    y = responses[eval_rows][keep]
    cpd = compound_index[eval_rows][keep]
    cel = cell_index[eval_rows][keep]
    cod = codes[eval_rows][keep]
    predictions = {k: v[keep] for k, v in predictions.items()}

    # point metrics
    metrics = {}
    for name, pred in predictions.items():
        row_mae = float(np.mean(np.abs(y - pred)))
        comp_mae, n_comp = _compound_macro_mae(y, pred, cpd)
        cell_eff, n_ce = _cell_effect_mae(y, pred, cpd, cod)
        rho, n_rho = _rank_correlation(y, pred, cpd, cod)
        metrics[name] = {
            "row_mae": row_mae,
            "compound_macro_mae": comp_mae,
            "n_compounds": n_comp,
            "cell_effect_mae": cell_eff,
            "n_compounds_cell_effect": n_ce,
            "within_group_rank_spearman": rho,
            "n_groups_rank": n_rho,
        }

    # paired donor resampling (cluster bootstrap over eval donor groups);
    # donor-dependent group centering is recomputed inside each resample.
    eval_donor_of_cell = {int(c): donor_groups[int(c)] for c in eval_cells}
    donor_labels = sorted(set(eval_donor_of_cell.values()))
    rows_by_donor = {d: [] for d in donor_labels}
    for i in range(y.size):
        rows_by_donor[eval_donor_of_cell[int(cel[i])]].append(i)
    rows_by_donor = {d: np.array(v, dtype=np.int64) for d, v in rows_by_donor.items()}
    rng = np.random.default_rng(seed)
    model_names = list(predictions.keys())
    boot = {name: {"cell_effect_mae": [], "compound_macro_mae": [], "row_mae": []}
            for name in model_names}
    diff_vs_tissue = {name: [] for name in model_names}
    diff_vs_cdm = {name: [] for name in model_names}
    for _ in range(int(n_boot)):
        picked = rng.choice(len(donor_labels), size=len(donor_labels), replace=True)
        idx = np.concatenate([rows_by_donor[donor_labels[p]] for p in picked])
        yb, cpb, cob = y[idx], cpd[idx], cod[idx]
        ce = {}
        for name in model_names:
            pb = predictions[name][idx]
            ce[name], _ = _cell_effect_mae(yb, pb, cpb, cob)
            boot[name]["cell_effect_mae"].append(ce[name])
            cm, _ = _compound_macro_mae(yb, pb, cpb)
            boot[name]["compound_macro_mae"].append(cm)
            boot[name]["row_mae"].append(float(np.mean(np.abs(yb - pb))))
        for name in model_names:
            diff_vs_tissue[name].append(ce[name] - ce["tissue_aware"])
            diff_vs_cdm[name].append(ce[name] - ce["compound_dose_median"])

    def interval(values):
        arr = np.array(values, dtype=np.float64)
        arr = arr[np.isfinite(arr)]
        if arr.size == 0:
            return [None, None]
        return [float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))]

    uncertainty = {}
    for name in model_names:
        uncertainty[name] = {
            "cell_effect_mae_ci": interval(boot[name]["cell_effect_mae"]),
            "compound_macro_mae_ci": interval(boot[name]["compound_macro_mae"]),
            "cell_effect_minus_tissue_aware_ci": interval(diff_vs_tissue[name]),
            "cell_effect_minus_compound_dose_median_ci": interval(diff_vs_cdm[name]),
        }

    payload = {
        "experiment_id": EXPERIMENT_ID,
        "role": "exploratory_development_slice_already_inspected",
        "compute": "cpu_linear",
        "endpoint": inet.ENDPOINT,
        "exposure_time": None,
        "patient_response_inference": "unavailable",
        "eval_slice": EVAL_SLICE,
        "eval_slice_description": "training scaffolds, unseen donor groups (the unseen-donor development slice)",
        "split_manifest_locked": "reproduced from the pilot partition; the frozen holdout is not reopened",
        "n_eligible_eval_rows": int(y.size),
        "n_train_rows": int(train_rows.size),
        "n_train_cells": int(train_cells.size),
        "n_eval_cells": int(eval_cells.size),
        "n_eval_donor_groups": len(donor_labels),
        "unseen_tissue_eval_cells": int(unseen_tissue_cells),
        "excluded_broad_ids_dose_alignment": sorted(excluded),
        "chosen_alpha": chosen_alpha,
        "metrics": metrics,
        "uncertainty_paired_donor_resampling": uncertainty,
        "n_boot": int(n_boot),
        "measurement_noise_floor": replicate_agreement().get("noise_floor_on_donor_difference"),
        "seconds": time.perf_counter() - started,
        "peak_rss_mib": inet.peak_rss_mib(),
        "hardware": inet.hardware_record(),
        "sources": frame["sources"],
        "interpretation_guard": (
            "A cell-constant expression model captures a donor's global "
            "sensitivity, not compound-specific donor effects. Beating the "
            "tissue-aware baseline on cell-effect MAE, with a resampling interval "
            "below zero, is the signal of interest. This is not proof of "
            "mechanism and the heads are not uniquely identified biological "
            "effects."
        ),
    }
    if output_dir is not None:
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        (out / "metrics.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return payload


# ----------------------------------------------------------------------------
# Stage 4: stricter, versioned expression claim rule
# ----------------------------------------------------------------------------
def strict_expression_claim_v2(report, permutation_multiplicity=3, permutation_z=None):
    """A stricter successor to the v1 expression claim in expression-contribution.md.

    The v1 rule (preserved and unchanged in that document) requires, on both
    unseen-scaffold development slices: the full ensemble below the drug-plus-dose
    ensemble with a one-sided resampled interval below zero; the same against the
    constant-cell network; both seeds agreeing on sign vs drug-plus-dose; and a
    positive expression-permutation effect.

    v2 is stricter and is for FUTURE experiments only. It does not restate the v1
    result. It additionally requires, per qualifying slice:

    * both seeds beat BOTH the drug-plus-dose AND the constant-cell networks
      (v1 only required both-seed agreement against drug-plus-dose);
    * the resampled 97.5th percentile of the full-minus-constant-cell MAE
      difference is below zero (v1 checked only the point estimate against the
      constant-cell control on the joint slice);
    * the expression-permutation MAE increase stays above zero after a
      multiplicity correction for running the permutation diagnostic on several
      slices: the lower confidence bound is taken at a Bonferroni-adjusted level,
      i.e. the interval is widened for ``permutation_multiplicity`` diagnostics.

    ``report`` is the payload written by ``expression_contribution.run``. Returns
    a dict with the per-slice booleans and an overall verdict. It never mutates
    the stored v1 result.
    """
    slices = ("val_scaffold", "val_both")
    dev = report.get("development", report)
    out = {"rule_version": "v2", "slices": {}, "preserves_v1": True}
    overall = True
    for name in slices:
        block = dev.get(name, {})
        seeds = block.get("seed_mae", {})
        both_beat_drug = all(
            seeds.get("full", [None, None])[i] is not None
            and seeds["full"][i] < seeds.get("drug_dose", [math.inf, math.inf])[i]
            for i in range(len(seeds.get("full", [])))
        ) if seeds.get("full") else False
        both_beat_constant = all(
            seeds["full"][i] < seeds.get("constant_cell", [math.inf, math.inf])[i]
            for i in range(len(seeds.get("full", [])))
        ) if seeds.get("full") else False
        ci_vs_constant = block.get("full_minus_constant_cell_mae_ci", [None, None])
        constant_ci_negative = ci_vs_constant[1] is not None and ci_vs_constant[1] < 0
        perm = block.get("permutation", {})
        perm_ci = perm.get("mae_increase_ci", [None, None])
        # multiplicity-adjusted lower bound: widen by Bonferroni factor
        perm_positive = False
        if perm_ci[0] is not None and perm.get("mae_increase") is not None:
            est = perm["mae_increase"]
            half = est - perm_ci[0]
            adj = 1.0 + math.log(max(permutation_multiplicity, 1)) / math.log(2)
            perm_positive = (est - adj * half) > 0
        passed = bool(both_beat_drug and both_beat_constant
                      and constant_ci_negative and perm_positive)
        out["slices"][name] = {
            "both_seeds_beat_drug_dose": both_beat_drug,
            "both_seeds_beat_constant_cell": both_beat_constant,
            "constant_cell_ci_negative": constant_ci_negative,
            "permutation_positive_after_multiplicity": perm_positive,
            "passed": passed,
        }
        overall = overall and passed
    out["expression_adds_value"] = overall
    return out


# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------
def _audit_report(warehouse=None):
    return {"dose_alignment": dose_alignment_audit(warehouse),
            "replicate_agreement": replicate_agreement()}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("audit", help="measurement alignment + replicate agreement")
    sub.add_parser("panel", help="positive-control panel from the PRISM publication")
    run = sub.add_parser("run", help="train and evaluate the donor-signal diagnostic")
    run.add_argument("--n-boot", type=int, default=300)
    run.add_argument("--output-dir", default=str(ARTIFACT_ROOT))
    args = parser.parse_args(argv)
    if args.command == "audit":
        print(json.dumps(_audit_report(), indent=2))
    elif args.command == "panel":
        print(json.dumps(positive_control_panel(), indent=2))
    elif args.command == "run":
        payload = run_diagnostic(n_boot=args.n_boot, output_dir=args.output_dir)
        print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
