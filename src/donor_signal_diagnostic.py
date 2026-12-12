"""Can pretreatment expression predict donor (cell-line) differences for known compounds?

Version 0.2.0. A bounded, CPU-only, *linear* diagnostic. It does not enlarge or
retrain the interaction network. It reuses the locked pilot partition
(``src/interaction_network.py``), checks it against the recorded split-manifest
SHA-256, and analyses development data only: rows whose scaffold and donor
group both belong to the development side of the outer split. Exploratory model
evaluation uses the existing unseen-donor development slice (``val_donor``). The
previously inspected frozen holdout is never scored, and its replicate
measurements are not read by this version.

Results recorded by version 0.1.0 of this diagnostic are superseded. See
``SUPERSEDED_RESULTS`` for what changed and why.

Subcommands:

``audit``
    Measurement alignment. Dose alignment per nominal bin, and a replicate
    reconstruction that applies the aggregation in Broad's
    ``secondary_processing_script.R``: a median, with missing values removed, of
    the ComBat-corrected log2 viability over replicate wells that share cell,
    screen, compound plate, compound, and concentration. It validates replicate
    identity, missingness, and agreement with the published replicate-collapsed
    values, and reports replicate variability directly. It does not convert
    replicate variability into a noise floor for a model metric.

``panel``
    The declared positive-control panel from the PRISM publication (Corsello et
    al., 2020, PMC7328899), with descriptive per-compound Spearman correlations
    on development rows. Every member is reported, including exclusions.

``run``
    The retained global cell-offset ridge comparison: a compound-and-dose median
    plus one cell-constant expression offset. Every label-derived artifact is
    refit inside each donor-grouped inner fold.

``known-drug``
    The known-drug test. For each eligible panel compound, separate dose-
    conditioned regularized models, so a gene's coefficient can differ between
    compounds: the compound-dose median, a drug-specific tissue baseline, a
    compact biomarker model, and a bounded broader-expression model, compared
    with the retained global cell-offset ridge on identical eligible rows.

``claim-v2``
    Apply ``strict_expression_claim_v2`` to an expression-contribution report
    (the ``metrics.json`` written by ``src/expression_contribution.py``).

Patient-response inference stays unavailable. Exposure duration is undocumented
for this screen and is not predicted. The output is a PRISM log2 fold change
relative to DMSO, not a clinical effect.
"""

import argparse
import copy
import csv
import hashlib
import json
import math
import sys
import time
import warnings
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prism_loader  # noqa: E402
import response_model  # noqa: E402
import interaction_network as inet  # noqa: E402


ROOT = Path(__file__).resolve().parents[1]
ARTIFACT_ROOT = ROOT / ".data-cache" / "donor-signal-diagnostic"
REPLICATE_CACHE = ROOT / ".data-cache" / "prism-19q4-replicate"
EXPERIMENT_ID = "qhl-hts002-donor-signal-diagnostic-0.2.0"
EVAL_SLICE = "val_donor"  # training scaffolds, unseen donor groups
DEVELOPMENT_MASKS = ("train", "val_scaffold", "val_donor", "val_both")
LOCKED_SPLIT_SHA256 = "5cbb860268f4be2e6b301b663d1271761e64da0cc5ecbb2244c0b554ffbcdd78"

SUPERSEDED_RESULTS = {
    "qhl-hts002-donor-signal-diagnostic-0.1.0": {
        "status": "superseded",
        "superseded_by": EXPERIMENT_ID,
        "reasons": [
            "The replicate audit averaged replicates with a mean. Broad's "
            "secondary_processing_script.R collapses them with a median over "
            "cell, screen, compound plate, compound, and concentration.",
            "The 'noise floor' (MAE 0.31) was a Gaussian two-cell difference of "
            "mean-aggregated replicates. The scored cell-effect metric is a "
            "deviation from a (compound, dose) group mean, so the number does "
            "not bound that metric and is withdrawn.",
            "The replicate audit read every HTS002 row, including frozen-holdout "
            "donors and scaffolds, as descriptive QC. Frozen-holdout model "
            "predictions were never scored.",
            "Within-group Spearman broke ties by sort order. Groups with a "
            "constant prediction (every compound-dose median group) received "
            "an arbitrary correlation instead of being undefined.",
            "Ridge penalty selection reused a per-cell target computed from all "
            "training rows, so inner validation labels leaked into inner "
            "training targets.",
            "strict_expression_claim_v2 read a schema that the expression-"
            "contribution report does not write, and widened intervals with an "
            "arbitrary multiplier.",
        ],
    },
}

# The documented dose-alignment rule. A nominal-dose bin is on-grid when the
# published concentration is within a factor of two of the nominal 10/4**k grid
# (``response_model.MAX_LOG_DISTANCE`` == log10(2)). Harmless decimal formatting
# (tiny |log10| deviation) is retained. A (compound, bin) that resolves to more
# than one distinct published concentration, or to an off-grid concentration, is
# a genuine mismatch and is excluded from donor contrasts.
FORMATTING_LOG_TOLERANCE = 1e-3  # |log10(a)-log10(b)| below this is formatting, not a dose change

# Official replicate-level files (Figshare 9393293 v4) and the aggregation that
# produced the published replicate-collapsed matrix.
REPLICATE_FILES = (
    {
        "role": "replicate_treatment",
        "name": "secondary-screen-replicate-treatment-info.csv",
        "file_id": 20237760,
        "md5": "bd7bd6f2ab7b99abf1f2d4167f40e43a",
        "size": 15690740,
    },
    {
        "role": "replicate_logfold_change",
        "name": "secondary-screen-logfold-change.csv",
        "file_id": 20237730,
        "md5": "75ec978029df82b128f989d25923a693",
        "size": 237567060,
    },
)
BROAD_COLLAPSE = {
    "script": "secondary_processing_script.R",
    "repository": "https://github.com/broadinstitute/repurposing",
    "commit": "8494cdc5876a7631afa6115a7263fda55e54e15d",
    "grouping": ["row_name", "perturbation_type", "screen_id", "compound_plate", "broad_id", "dose"],
    "statistic": "median(log2.Viability.cb, na.rm = TRUE)",
    "value": (
        "ComBat-corrected log2 viability (log2.Viability.cb). The script writes "
        "it per replicate well as secondary_logfold_change.csv and, after the "
        "median collapse, as secondary_replicate_collapsed_logfold_change.csv."
    ),
}
COLLAPSE_KEY = ("row_name", "screen_id", "compound_plate", "broad_id", "dose")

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

# Known-drug test settings, fixed before any known-drug result was computed.
KNOWN_DRUG_RULES = {
    "min_train_cells": 30,
    "min_eval_cells": 10,
    "min_train_donor_groups": 10,
    "inner_folds": 5,
    # Strongest penalty first. A later setting must be strictly better to win,
    # so ties go to stronger shrinkage and the smaller gene count.
    "alphas": (1e5, 1e4, 1e3, 1e2, 1e1, 1e0),
    "bounded_expression_gene_counts": (50, 200),
    "selection_metric": "pooled inner-fold row MAE",
    "n_boot": 1000,
}
GLOBAL_ALPHAS = {
    "expression_ridge_broad": (1e5, 1e4, 1e3, 1e2, 1e1, 1e0),
    "expression_ridge_256": (1e5, 1e4, 1e3, 1e2, 1e1, 1e0),
    "biomarker_compact": (1e3, 1e2, 1e1, 1e0, 1e-1, 1e-2),
}
GLOBAL_INNER_FOLDS = 5


# ----------------------------------------------------------------------------
# Ranks, Spearman, and metrics
# ----------------------------------------------------------------------------
TIE_RELATIVE_TOLERANCE = 1e-12


def _tie_tolerance(values):
    values = np.asarray(values, dtype=np.float64)
    finite = values[np.isfinite(values)]
    scale = float(np.max(np.abs(finite))) if finite.size else 1.0
    return TIE_RELATIVE_TOLERANCE * max(1.0, scale)


def is_constant(values):
    """True when every finite value agrees to within floating-point noise.

    ``np.std(x) == 0`` is not robust: three copies of 0.1 have a nonzero
    floating-point standard deviation. The range is compared with a tolerance
    relative to the magnitude of the values instead.
    """
    x = np.asarray(values, dtype=np.float64).ravel()
    x = x[np.isfinite(x)]
    if x.size == 0:
        return True
    return float(x.max() - x.min()) <= _tie_tolerance(x)


def average_ranks(values):
    """1-based ranks; tied values (to within floating-point noise) share their mean rank."""
    x = np.asarray(values, dtype=np.float64).ravel()
    if not np.all(np.isfinite(x)):
        raise ValueError("Ranks need finite values")
    n = x.size
    if n == 0:
        return np.empty(0, dtype=np.float64)
    order = np.argsort(x, kind="mergesort")
    ordered = x[order]
    new_group = np.r_[True, np.diff(ordered) > _tie_tolerance(x)]
    group = np.cumsum(new_group) - 1
    positions = np.arange(1, n + 1, dtype=np.float64)
    mean_rank = np.bincount(group, weights=positions) / np.bincount(group)
    ranks = np.empty(n, dtype=np.float64)
    ranks[order] = mean_rank[group]
    return ranks


def spearman_details(a, b, min_pairs=3):
    """Spearman correlation with averaged tied ranks, or an undefined reason.

    Returns ``{"rho", "n", "n_nonfinite_dropped", "reason"}``. ``rho`` is None
    and ``reason`` names the cause when the correlation is undefined:
    ``fewer_than_3_pairs``, ``constant_first_input`` or ``constant_second_input``.
    """
    a = np.asarray(a, dtype=np.float64).ravel()
    b = np.asarray(b, dtype=np.float64).ravel()
    if a.shape != b.shape:
        raise ValueError("Spearman inputs differ in length")
    finite = np.isfinite(a) & np.isfinite(b)
    a = a[finite]
    b = b[finite]
    out = {"rho": None, "n": int(a.size), "n_nonfinite_dropped": int((~finite).sum()), "reason": None}
    if a.size < int(min_pairs):
        out["reason"] = "fewer_than_3_pairs"
        return out
    if is_constant(a):
        out["reason"] = "constant_first_input"
        return out
    if is_constant(b):
        out["reason"] = "constant_second_input"
        return out
    ra = average_ranks(a)
    rb = average_ranks(b)
    ra -= ra.mean()
    rb -= rb.mean()
    denominator = math.sqrt(float(np.dot(ra, ra)) * float(np.dot(rb, rb)))
    if denominator <= 0.0:  # defensive; a non-constant input has non-constant ranks
        out["reason"] = "constant_first_input" if float(np.dot(ra, ra)) <= 0 else "constant_second_input"
        return out
    out["rho"] = float(min(1.0, max(-1.0, float(np.dot(ra, rb)) / denominator)))
    return out


def _spearman(a, b):
    """Spearman rho, or NaN when undefined (see ``spearman_details`` for the reason)."""
    rho = spearman_details(a, b)["rho"]
    return float("nan") if rho is None else rho


def _rank_correlation(y, pred, compound_index, codes, min_cells=3):
    """Mean within-(compound, dose) Spearman between labels and predictions.

    Undefined groups are counted by reason and never contribute a value.
    """
    y = np.asarray(y, dtype=np.float64)
    pred = np.asarray(pred, dtype=np.float64)
    key = np.asarray(compound_index, dtype=np.int64) * 8 + np.asarray(codes, dtype=np.int64)
    order = np.argsort(key, kind="mergesort")
    key_sorted = key[order]
    starts = np.r_[0, np.flatnonzero(np.diff(key_sorted)) + 1] if key.size else np.array([], dtype=np.int64)
    ends = np.r_[starts[1:], key.size] if key.size else np.array([], dtype=np.int64)
    rename = {"constant_first_input": "constant_label", "constant_second_input": "constant_prediction",
              "fewer_than_3_pairs": "fewer_than_3_pairs"}
    reasons = Counter()
    values = []
    for start, end in zip(starts, ends):
        rows = order[start:end]
        result = spearman_details(y[rows], pred[rows], min_pairs=min_cells)
        if result["rho"] is None:
            reasons[rename[result["reason"]]] += 1
        else:
            values.append(result["rho"])
    return {
        "mean_spearman": float(np.mean(values)) if values else None,
        "n_groups_defined": len(values),
        "n_groups_total": int(starts.size),
        "n_groups_undefined": {name: int(reasons.get(name, 0))
                               for name in ("fewer_than_3_pairs", "constant_label", "constant_prediction")},
        "undefined_reason": None if values else "no_group_with_a_defined_correlation",
        "ties": "averaged ranks; values equal to within 1e-12 relative are tied",
    }


def _group_starts(*columns):
    """Start offsets of runs in lexicographically sorted integer columns."""
    n = columns[0].size
    if n == 0:
        return np.array([], dtype=np.int64)
    change = np.zeros(n - 1, dtype=bool)
    for column in columns:
        change |= np.diff(column) != 0
    return np.r_[0, np.flatnonzero(change) + 1]


def _cell_effect_mae(y, pred, compound_index, codes, cell_key=None):
    """Compound-macro MAE of within-(compound, dose) cell deviations.

    Matches the expression-contribution definition: duplicate rows of one cell
    at one compound and dose (for example two compound plates) are averaged
    first; each cell's deviation from the (compound, dose) group mean is
    compared between label and prediction; groups with one cell drop out; the
    mean over cells, then over doses, then over compounds is returned with the
    compound count. ``cell_key`` defaults to one key per row; pass the cell
    index (or a cell-and-resample-copy key) to average duplicates.
    """
    y = np.asarray(y, dtype=np.float64)
    pred = np.asarray(pred, dtype=np.float64)
    compound = np.asarray(compound_index, dtype=np.int64)
    dose = np.asarray(codes, dtype=np.int64)
    cell = np.arange(y.size, dtype=np.int64) if cell_key is None else np.asarray(cell_key, dtype=np.int64)
    if y.size == 0:
        return float("nan"), 0
    order = np.lexsort((cell, dose, compound))
    compound, dose, cell = compound[order], dose[order], cell[order]
    observed, expected = y[order], pred[order]
    starts = _group_starts(compound, dose, cell)
    counts = np.diff(np.r_[starts, observed.size])
    observed = np.add.reduceat(observed, starts) / counts
    expected = np.add.reduceat(expected, starts) / counts
    compound, dose = compound[starts], dose[starts]
    starts = _group_starts(compound, dose)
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
    per_compound = np.add.reduceat(effect, cstarts) / ccounts
    return float(per_compound.mean()), int(cstarts.size)


def _compound_macro_mae(y, pred, compound_index):
    y = np.asarray(y, dtype=np.float64)
    pred = np.asarray(pred, dtype=np.float64)
    _uniq, inverse = np.unique(np.asarray(compound_index, dtype=np.int64), return_inverse=True)
    if inverse.size == 0:
        return float("nan"), 0
    per = np.bincount(inverse, weights=np.abs(y - pred)) / np.bincount(inverse)
    return float(per.mean()), int(per.size)


# ----------------------------------------------------------------------------
# Shared frame / partition
# ----------------------------------------------------------------------------
def split_manifest_sha256(partition):
    """SHA-256 of the split manifest exactly as ``interaction_network.run_pilot`` writes it."""
    text = json.dumps({
        "train_scaffolds": sorted(partition["train_scaffolds"]),
        "val_scaffolds": sorted(partition["val_scaffolds"]),
        "frozen_test_scaffolds": sorted(partition["frozen_test_scaffolds"]),
        "train_donors": sorted(partition["train_donors"]),
        "val_donors": sorted(partition["val_donors"]),
        "frozen_test_donors": sorted(partition["frozen_test_donors"]),
    })
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def load_frame_and_partition(warehouse=None, require_locked=True):
    config = inet.TrainConfig()
    frame = inet.load_frame(config, warehouse=warehouse)
    partition = inet.assign_partitions(
        frame["scaffolds"], frame["donor_groups"],
        frame["cell_index"], frame["compound_index"], config,
    )
    inet.assert_split_separation(partition, frame["cell_index"], frame["compound_index"])
    digest = split_manifest_sha256(partition)
    if require_locked and digest != LOCKED_SPLIT_SHA256:
        raise AssertionError(f"Partition does not reproduce the locked pilot split manifest ({digest})")
    partition["manifest_sha256"] = digest
    return config, frame, partition


def development_scope(frame, partition):
    """Development cells, compounds, and rows. The frozen holdout is outside it."""
    development_donors = partition["train_donors"] | partition["val_donors"]
    development_scaffolds = partition["train_scaffolds"] | partition["val_scaffolds"]
    cells = np.array([d in development_donors for d in frame["donor_groups"]])
    compounds = np.array([s in development_scaffolds for s in frame["scaffolds"]])
    rows = np.zeros(frame["responses"].shape[0], dtype=bool)
    for name in DEVELOPMENT_MASKS:
        rows |= partition["masks"][name]
    expected = cells[frame["cell_index"]] & compounds[frame["compound_index"]]
    if not np.array_equal(rows, expected):
        raise AssertionError("Development masks do not equal development cells x compounds")
    return {"cells": cells, "compounds": compounds, "rows": rows}


def gene_symbol(gene_id):
    """DepMap ids look like ``SYMBOL (ENTREZ)``. Return the leading symbol."""
    return str(gene_id).split(" (")[0]


def _symbol_columns(gene_ids):
    lookup = {}
    for index, gene in enumerate(gene_ids):
        lookup.setdefault(gene_symbol(gene), index)
    return lookup


# ----------------------------------------------------------------------------
# Stage 1: measurement alignment audit
# ----------------------------------------------------------------------------
def dose_alignment_audit(warehouse=None):
    """Range of published concentrations per nominal bin, and the exclusion set.

    Reads treatment metadata only (concentrations), not responses.
    """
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
    max_fold = max((b.get("fold_range", 1.0) for b in bins), default=1.0)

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
            "Within a compound the columns form a 4-fold series; decimal "
            "differences such as 0.00061034 vs 0.000610352 are formatting of one "
            "concentration. Across compounds one nominal bin spans up to %.2f-fold "
            "because each compound's series is centred on its own top dose; that "
            "spread does not change the concentration two donors see within one "
            "compound's shared column." % max_fold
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


def _parse_float_tokens(tokens):
    """Published matrix text to float; ``NA``, ``NaN`` and blanks become NaN."""
    values = np.asarray(tokens, dtype=object)
    text = values.astype(str)
    missing = (text == "") | (text == "NA") | (text == "NaN") | (text == "None")
    text = np.where(missing, "nan", text)
    return text.astype(np.float64)


def verify_replicate_files(cache=REPLICATE_CACHE, check_md5=True):
    cache = Path(cache)
    status = []
    for item in REPLICATE_FILES:
        path = cache / item["name"]
        record = {"name": item["name"], "file_id": item["file_id"], "expected_md5": item["md5"],
                  "present": path.exists()}
        if path.exists():
            record["size_ok"] = path.stat().st_size == item["size"]
            if check_md5:
                record["md5"] = prism_loader.file_md5(path)
                record["md5_ok"] = record["md5"] == item["md5"]
        status.append(record)
    ok = all(r["present"] and r.get("size_ok") and (r.get("md5_ok", True)) for r in status)
    return ok, status


def read_replicate_treatments(path, screen=None):
    """Replicate-well metadata for one screen's experimental treatments."""
    screen = screen or response_model.HTS_SCREEN
    columns = {}
    perturbations = Counter()
    duplicates = 0
    with Path(path).open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row["screen_id"] != screen:
                continue
            perturbations[row["perturbation_type"]] += 1
            if row["perturbation_type"] != "experimental_treatment":
                continue
            if row["column_name"] in columns:
                duplicates += 1
            columns[row["column_name"]] = {
                key: row[key] for key in
                ("broad_id", "dose", "screen_id", "compound_plate", "detection_plate", "well",
                 "perturbation_type")
            }
    return columns, {"perturbation_types": dict(perturbations), "duplicate_column_names": duplicates}


def read_replicate_matrix(path, keep_columns, keep_rows=None):
    """Rows (cell ``row_name``) x replicate columns of the replicate-level matrix."""
    keep_columns = set(keep_columns)
    with Path(path).open(encoding="utf-8") as handle:
        header = next(csv.reader([handle.readline()]))
        names = header[1:]
        positions = np.array([i for i, name in enumerate(names) if name in keep_columns], dtype=np.int64)
        kept_names = [names[i] for i in positions]
        take = positions + 1
        row_ids = []
        blocks = []
        n_rows_total = 0
        for line in handle:
            n_rows_total += 1
            parts = line.rstrip("\r\n").split(",")
            if len(parts) != len(header):
                raise ValueError("Replicate matrix row has an unexpected number of fields")
            row_id = parts[0].strip('"')
            if keep_rows is not None and row_id not in keep_rows:
                continue
            row_ids.append(row_id)
            blocks.append(_parse_float_tokens(np.asarray(parts, dtype=object)[take]))
    matrix = np.vstack(blocks) if blocks else np.empty((0, len(kept_names)))
    if len(set(row_ids)) != len(row_ids):
        raise ValueError("Replicate matrix row ids are duplicated")
    return row_ids, kept_names, matrix, {"n_rows_in_file": n_rows_total, "n_columns_in_file": len(names)}


def _collapsed_hts002(warehouse, development_depmap_ids, development_broad_ids):
    """Published collapsed values with full identifiers, restricted to development."""
    con = prism_loader.connect(warehouse)
    con.execute("CREATE TEMP TABLE dev_cell(depmap_id VARCHAR)")
    con.executemany("INSERT INTO dev_cell VALUES (?)", [(d,) for d in sorted(development_depmap_ids)])
    con.execute("CREATE TEMP TABLE dev_compound(broad_id VARCHAR)")
    con.executemany("INSERT INTO dev_compound VALUES (?)", [(b,) for b in sorted(development_broad_ids)])
    treatments = con.execute("""
        SELECT t.column_name, t.screen_id, t.compound_plate, t.broad_id, t.dose
        FROM treatment t JOIN dev_compound d ON d.broad_id = t.broad_id
        WHERE t.screen_id = ?
        ORDER BY t.column_name
    """, [response_model.HTS_SCREEN]).fetchall()
    cells = con.execute("""
        SELECT c.row_name, c.depmap_id FROM cell_line c JOIN dev_cell d ON d.depmap_id = c.depmap_id
        ORDER BY c.row_name
    """).fetchall()
    values = con.execute(f"""
        SELECT m.matrix_row_id, m.matrix_column_id, m.response_text
        FROM measurement m
        JOIN treatment t ON t.column_name = m.matrix_column_id
        JOIN dev_compound dc ON dc.broad_id = t.broad_id
        JOIN cell_line c ON c.row_name = m.matrix_row_id
        JOIN dev_cell d ON d.depmap_id = c.depmap_id
        WHERE m.assay_id = {prism_loader.sql_literal(response_model.SECONDARY_ASSAY)}
          AND t.screen_id = {prism_loader.sql_literal(response_model.HTS_SCREEN)}
    """).fetchnumpy()
    con.close()
    return treatments, cells, values


def match_collapsed_to_replicates(collapsed_treatments, replicate_columns):
    """Map each collapsed column to its replicate wells by the full matching key.

    The key is (screen, compound plate, compound, concentration). Exact text
    matches first. A concentration that differs only by decimal formatting
    (|log10 difference| < ``FORMATTING_LOG_TOLERANCE``) on the same screen,
    plate, and compound is a formatting match and is counted separately.
    """
    replicate_by_key = defaultdict(list)
    for name, meta in replicate_columns.items():
        replicate_by_key[(meta["screen_id"], meta["compound_plate"], meta["broad_id"], meta["dose"])].append(name)
    by_prefix = defaultdict(list)
    for key in replicate_by_key:
        by_prefix[key[:3]].append(key)
    collapsed_keys = Counter()
    mapping = {}
    routes = Counter()
    formatting_examples = []
    used = set()
    for column, screen, plate, broad, dose in collapsed_treatments:
        key = (screen, plate, broad, dose)
        collapsed_keys[key] += 1
        if key in replicate_by_key:
            mapping[column] = {"key": key, "replicate_key": key, "replicates": sorted(replicate_by_key[key])}
            routes["exact_text"] += 1
            used.add(key)
            continue
        candidates = []
        for other in by_prefix.get(key[:3], []):
            try:
                gap = abs(math.log10(float(other[3])) - math.log10(float(dose)))
            except (TypeError, ValueError):
                continue
            if gap < FORMATTING_LOG_TOLERANCE:
                candidates.append((gap, other))
        if len(candidates) == 1:
            other = candidates[0][1]
            mapping[column] = {"key": key, "replicate_key": other, "replicates": sorted(replicate_by_key[other])}
            route = "numeric_equal_text_differs" if float(other[3]) == float(dose) else "decimal_formatting"
            routes[route] += 1
            used.add(other)
            example = {"collapsed_dose": dose, "replicate_dose": other[3], "route": route}
            if example not in formatting_examples and len(formatting_examples) < 6:
                formatting_examples.append(example)
        elif len(candidates) > 1:
            routes["ambiguous"] += 1
        else:
            routes["no_replicate_wells"] += 1
    relevant = {k for k in replicate_by_key if k[2] in {t[3] for t in collapsed_treatments}}
    plates = defaultdict(set)
    for _column, screen, plate, broad, dose in collapsed_treatments:
        plates[(screen, broad, float(dose))].add(plate)
    return mapping, {
        "match_key": list(COLLAPSE_KEY),
        "n_collapsed_columns": len(collapsed_treatments),
        "n_collapsed_columns_with_duplicate_key": int(sum(v - 1 for v in collapsed_keys.values() if v > 1)),
        "n_compound_concentrations_on_more_than_one_plate": sum(1 for v in plates.values() if len(v) > 1),
        "routes": {name: int(routes.get(name, 0)) for name in
                   ("exact_text", "numeric_equal_text_differs", "decimal_formatting", "ambiguous",
                    "no_replicate_wells")},
        "formatting_examples": formatting_examples,
        "n_replicate_keys_for_these_compounds": len(relevant),
        "n_replicate_keys_unused": len(relevant - used),
    }


def collapse_replicates(rep_matrix, entry_rows, slots):
    """Broad's collapse for each (cell, key) entry: median of finite replicate wells.

    ``slots`` holds, per entry, the replicate-matrix column of each well of the
    entry's key (``-1`` pads keys with fewer wells). Returns the replicate
    values, wells per entry, finite wells per entry, the median (NaN when no
    well is finite, like ``median(..., na.rm = TRUE)`` collapsing to NA), and,
    for contrast only, the mean.
    """
    slots = np.asarray(slots, dtype=np.int64)
    entry_rows = np.asarray(entry_rows, dtype=np.int64)
    if slots.ndim != 2 or slots.shape[0] != entry_rows.size:
        raise ValueError("Each entry needs one row of replicate slots")
    reps = np.where(slots >= 0, rep_matrix[entry_rows[:, None], np.maximum(slots, 0)], np.nan)
    n_wells = (slots >= 0).sum(axis=1)
    n_finite = np.isfinite(reps).sum(axis=1)
    median = np.full(entry_rows.size, np.nan)
    mean = np.full(entry_rows.size, np.nan)
    some = n_finite > 0
    if np.any(some):
        median[some] = np.nanmedian(reps[some], axis=1)
        mean[some] = np.nanmean(reps[some], axis=1)
    return reps, n_wells, n_finite, median, mean


def _quantiles(values, points=(5, 25, 50, 75, 95)):
    values = np.asarray(values, dtype=np.float64)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return None
    out = {"n": int(values.size), "mean": float(values.mean())}
    for p in points:
        out[f"p{p}"] = float(np.percentile(values, p))
    out["max"] = float(values.max())
    return out


def replicate_reconstruction(warehouse=None, replicate_cache=REPLICATE_CACHE, frame=None, partition=None,
                             output_dir=None, check_md5=True):
    """Reconstruct published collapsed labels from replicate wells (development rows only).

    Applies Broad's aggregation (median, missing values removed) over replicate
    wells that share cell, screen, compound plate, compound, and concentration.
    Reports identity checks, missingness, agreement with the published values,
    and replicate variability. A metric-specific noise estimate is marked
    unknown; see ``metric_specific_noise``.
    """
    warehouse = warehouse or prism_loader.DEFAULT_WAREHOUSE
    cache = Path(replicate_cache)
    ok, file_status = verify_replicate_files(cache, check_md5=check_md5)
    if not ok:
        return {
            "available": False,
            "files": file_status,
            "reason": (
                "Official replicate-level PRISM files are missing or do not match "
                f"the Figshare 9393293 v4 checksums under {cache}."
            ),
        }
    if frame is None or partition is None:
        _config, frame, partition = load_frame_and_partition(warehouse)
    scope = development_scope(frame, partition)
    dev_cells = {frame["cell_labels"][i] for i in np.flatnonzero(scope["cells"])}
    dev_compounds = {frame["compound_labels"][i] for i in np.flatnonzero(scope["compounds"])}

    treatments, cell_rows, values = _collapsed_hts002(warehouse, dev_cells, dev_compounds)
    replicate_columns, treatment_checks = read_replicate_treatments(cache / REPLICATE_FILES[0]["name"])
    mapping, match_report = match_collapsed_to_replicates(treatments, replicate_columns)

    # replicate identity: each replicate well belongs to one key, and the wells
    # of one key sit in distinct (detection plate, well) positions
    identity = Counter({"keys": 0, "keys_with_repeated_plate_well": 0, "keys_with_mixed_identity": 0})
    for item in mapping.values():
        wells = [(replicate_columns[c]["detection_plate"], replicate_columns[c]["well"]) for c in item["replicates"]]
        identity["keys"] += 1
        if len(set(wells)) != len(wells):
            identity["keys_with_repeated_plate_well"] += 1
        metas = {(replicate_columns[c]["compound_plate"], replicate_columns[c]["broad_id"],
                  replicate_columns[c]["screen_id"]) for c in item["replicates"]}
        if len(metas) != 1:
            identity["keys_with_mixed_identity"] += 1
    owner = Counter(c for item in mapping.values() for c in item["replicates"])
    identity["replicate_wells_in_more_than_one_key"] = sum(1 for v in owner.values() if v > 1)
    replicates_per_key = Counter(len(item["replicates"]) for item in mapping.values())

    row_to_depmap = {row: depmap for row, depmap in cell_rows}
    needed_columns = {c for item in mapping.values() for c in item["replicates"]}
    rep_rows, rep_names, rep_matrix, rep_file = read_replicate_matrix(
        cache / REPLICATE_FILES[1]["name"], needed_columns, keep_rows=set(row_to_depmap))
    rep_row_pos = {r: i for i, r in enumerate(rep_rows)}
    rep_col_pos = {c: i for i, c in enumerate(rep_names)}

    collapsed_row = np.asarray(values["matrix_row_id"], dtype=object)
    collapsed_col = np.asarray(values["matrix_column_id"], dtype=object)
    published = _parse_float_tokens(np.asarray(values["response_text"], dtype=object))
    mapped = np.array([c in mapping for c in collapsed_col])
    in_replicate_rows = np.array([r in rep_row_pos for r in collapsed_row])

    # wells listed in the replicate metadata but absent from the replicate matrix
    # (no column was written for them) count as missing replicate values
    absent_wells = sorted(needed_columns - set(rep_col_pos))
    identity["metadata_wells_absent_from_replicate_matrix"] = len(absent_wells)
    identity["keys_with_a_well_absent_from_matrix"] = sum(
        1 for item in mapping.values() if any(c not in rep_col_pos for c in item["replicates"]))
    width = max((len(item["replicates"]) for item in mapping.values()), default=1)
    column_list = sorted(mapping)
    column_pos = {c: i for i, c in enumerate(column_list)}
    index = np.full((len(column_list), width), -1, dtype=np.int64)
    for c, item in mapping.items():
        idx = [rep_col_pos[name] for name in item["replicates"] if name in rep_col_pos]
        index[column_pos[c], :len(idx)] = idx

    usable = mapped & in_replicate_rows
    entry_rows = np.array([rep_row_pos[r] for r in collapsed_row[usable]], dtype=np.int64)
    entry_cols = np.array([column_pos[c] for c in collapsed_col[usable]], dtype=np.int64)
    reps, n_wells, n_finite, median, mean = collapse_replicates(rep_matrix, entry_rows, index[entry_cols])
    pub = published[usable]

    both = np.isfinite(pub) & np.isfinite(median)
    abs_gap = np.abs(median - pub)
    abs_gap_mean = np.abs(mean - pub)
    tolerance = 1e-6
    agreement = {
        "n_entries_compared": int(both.sum()),
        "median_reconstruction_abs_difference": _quantiles(abs_gap[both], (50, 99, 99.9)),
        "fraction_within_1e-6": float(np.mean(abs_gap[both] <= tolerance)) if both.any() else None,
        "n_outside_1e-6": int(np.sum(abs_gap[both] > tolerance)),
        "mean_aggregation_abs_difference_for_contrast": _quantiles(abs_gap_mean[both], (50, 99, 99.9)),
        "mean_aggregation_fraction_within_1e-6": (float(np.mean(abs_gap_mean[both] <= tolerance))
                                                  if both.any() else None),
        "tolerance_note": "1e-6 absolute; published CSV values are printed to at least 6 decimals.",
    }
    missingness = {
        "n_collapsed_entries_development": int(published.size),
        "n_entries_column_without_replicate_key": int((~mapped).sum()),
        "n_entries_cell_missing_from_replicate_matrix": int((mapped & ~in_replicate_rows).sum()),
        "n_entries_reconstructable": int(usable.sum()),
        "published_finite_reconstruction_finite": int(both.sum()),
        "published_missing_reconstruction_finite": int(np.sum(~np.isfinite(pub) & np.isfinite(median))),
        "published_finite_reconstruction_missing": int(np.sum(np.isfinite(pub) & ~np.isfinite(median))),
        "both_missing": int(np.sum(~np.isfinite(pub) & ~np.isfinite(median))),
        "finite_replicates_per_entry": {str(k): int(v) for k, v in sorted(Counter(n_finite.tolist()).items())},
    }

    multi = n_finite >= 2
    finite_reps = np.where(np.isfinite(reps), reps, np.nan)
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        sd = np.nanstd(finite_reps[multi], axis=1, ddof=1)
        spread = np.nanmax(finite_reps[multi], axis=1) - np.nanmin(finite_reps[multi], axis=1)
        abs_dev_from_median = np.abs(finite_reps - median[:, None])[np.isfinite(finite_reps)]
    by_n = {}
    for k in sorted(set(n_finite[multi].tolist())):
        sel = n_finite[multi] == k
        by_n[str(k)] = {"sample_sd": _quantiles(sd[sel], (25, 50, 75, 90)),
                        "range": _quantiles(spread[sel], (25, 50, 75, 90))}
    # dose bins of the compared entries
    dose_text = np.array([mapping[c]["key"][3] for c in collapsed_col[usable]], dtype=object)
    entry_codes = response_model.dose_codes(np.array([float(d) for d in dose_text], dtype=np.float64))
    by_dose = {}
    for code in range(8):
        sel = (entry_codes[multi] == code)
        if sel.any():
            by_dose[str(code)] = _quantiles(sd[sel], (25, 50, 75, 90))
    variability = {
        "scope": "development entries with at least two finite replicate wells",
        "n_entries": int(multi.sum()),
        "sample_sd_log2fc": _quantiles(sd, (25, 50, 75, 90)),
        "range_log2fc": _quantiles(spread, (25, 50, 75, 90)),
        "abs_replicate_minus_median_log2fc": _quantiles(abs_dev_from_median, (25, 50, 75, 90)),
        "by_finite_replicate_count": by_n,
        "sample_sd_by_nominal_dose_code": by_dose,
    }

    payload = {
        "available": True,
        "files": file_status,
        "aggregation": BROAD_COLLAPSE,
        "scope": (
            "Development rows only: cells in train or validation donor groups and "
            "compounds in train or validation scaffolds of the locked partition. "
            "Frozen-holdout donors and scaffolds are not read."
        ),
        "previous_audit_scope": (
            "Version 0.1.0 read every HTS002 replicate well, including frozen-"
            "holdout donors and scaffolds, as descriptive QC. No frozen-holdout "
            "model prediction was scored."
        ),
        "split_manifest_sha256": partition.get("manifest_sha256"),
        "n_development_cells": len(dev_cells),
        "n_development_compounds": len(dev_compounds),
        "replicate_file": rep_file,
        "replicate_treatment_checks": treatment_checks,
        "matching": match_report,
        "identity": {**{k: int(v) for k, v in identity.items()},
                     "replicate_wells_per_key": {str(k): int(v) for k, v in sorted(replicates_per_key.items())}},
        "missingness": missingness,
        "agreement_with_published_collapsed": agreement,
        "replicate_variability": variability,
        "metric_specific_noise": metric_specific_noise(),
    }
    if output_dir is not None:
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        rows_used = collapsed_row[usable]
        np.savez_compressed(
            out / "replicate_reconstruction.npz",
            row_name=np.asarray(rows_used, dtype=str),
            depmap_id=np.asarray([row_to_depmap[r] for r in rows_used], dtype=str),
            collapsed_column=np.asarray(collapsed_col[usable], dtype=str),
            screen_id=np.asarray([mapping[c]["key"][0] for c in collapsed_col[usable]], dtype=str),
            compound_plate=np.asarray([mapping[c]["key"][1] for c in collapsed_col[usable]], dtype=str),
            broad_id=np.asarray([mapping[c]["key"][2] for c in collapsed_col[usable]], dtype=str),
            dose=np.asarray(dose_text, dtype=str),
            replicate_columns=np.asarray(["|".join(mapping[c]["replicates"]) for c in collapsed_col[usable]],
                                         dtype=str),
            replicate_values=reps,
            n_replicate_wells=n_wells,
            n_finite_replicates=n_finite,
            published=pub,
            median_reconstruction=median,
        )
        payload["private_table"] = str(out / "replicate_reconstruction.npz")
    return payload


def metric_specific_noise():
    """Replicate noise in the scored cell-effect metric is not estimated."""
    return {
        "status": "unknown",
        "reasons": [
            "The cell-effect metric is a compound-macro mean of absolute "
            "differences between label and predicted deviations from a "
            "(compound, dose) group mean. Its expected value under replicate "
            "noise depends on group size, on the unknown true deviations, and on "
            "the model error; noise and error do not add inside an absolute value.",
            "Collapsed labels are medians of one to three wells, so their noise is "
            "not the single-well SD divided by sqrt(n) and is not Gaussian.",
            "Replicate variability differs by compound, dose, and cell, so a "
            "pooled SD weights the eligible population arbitrarily.",
            "Wells share detection plates and pools and are ComBat-corrected per "
            "condition across cells, so replicate errors are not independent "
            "across cells within a group.",
            "No uncertainty for such an estimate has been derived.",
        ],
        "reported_instead": "replicate_variability (direct, development entries)",
    }


# ----------------------------------------------------------------------------
# Stage 2: positive-control panel (descriptive)
# ----------------------------------------------------------------------------
def _resolve_panel_names(warehouse):
    con = prism_loader.connect(warehouse or prism_loader.DEFAULT_WAREHOUSE)
    resolved = {}
    for entry in PANEL:
        for name in entry["compound_names"]:
            rows = con.execute(
                "SELECT DISTINCT t.broad_id FROM treatment t "
                "WHERE t.screen_id = ? AND lower(t.name) = lower(?) ORDER BY t.broad_id",
                [response_model.HTS_SCREEN, name],
            ).fetchall()
            resolved[name] = [r[0] for r in rows]
    con.close()
    return resolved


def panel_members(frame, partition, warehouse=None, excluded_broad_ids=()):
    """Every declared panel member with its partition status. Nothing is dropped."""
    resolved = _resolve_panel_names(warehouse)
    position = {label: i for i, label in enumerate(frame["compound_labels"])}
    members = []
    for entry in PANEL:
        for name in entry["compound_names"]:
            ids = resolved.get(name, [])
            if not ids:
                members.append({"example": entry["example"], "name": name, "broad_id": None,
                                "status": "excluded", "reason": "not_in_hts002"})
                continue
            for broad_id in ids:
                member = {"example": entry["example"], "name": name, "broad_id": broad_id}
                if broad_id not in position:
                    member.update(status="excluded", reason="structure_not_in_modeled_frame")
                elif broad_id in set(excluded_broad_ids):
                    member.update(status="excluded", reason="dose_alignment_rule")
                else:
                    scaffold = frame["scaffolds"][position[broad_id]]
                    member["compound_position"] = position[broad_id]
                    if scaffold in partition["train_scaffolds"]:
                        member.update(status="candidate", scaffold_partition="train")
                    elif scaffold in partition["val_scaffolds"]:
                        member.update(status="excluded", scaffold_partition="validation",
                                      reason="scaffold_in_validation_partition_no_val_donor_rows")
                    else:
                        member.update(status="excluded", scaffold_partition="frozen_holdout",
                                      reason="scaffold_in_frozen_holdout_not_reopened")
                members.append(member)
    return members


def positive_control_panel(warehouse=None):
    config, frame, partition = load_frame_and_partition(warehouse)
    scope = development_scope(frame, partition)
    train_cells = np.flatnonzero([d in partition["train_donors"] for d in frame["donor_groups"]])
    schema = inet.fit_gene_schema(frame["cell_matrix"], train_cells, frame["gene_ids"], config.gene_keep)
    selected = set(schema.gene_ids)
    gene_ids = frame["gene_ids"]
    symbol_col = _symbol_columns(gene_ids)
    matrix = np.asarray(frame["cell_matrix"], dtype=np.float64)
    responses = np.asarray(frame["responses"], dtype=np.float64)
    codes = response_model.dose_codes(frame["doses"])

    train_matrix = matrix[train_cells]
    median = np.nanmedian(train_matrix, axis=0)
    imputed = np.where(np.isfinite(train_matrix), train_matrix, median)
    variance = imputed.var(axis=0)
    order = np.argsort(-variance, kind="mergesort")
    rank_of = {int(order[i]): i for i in range(order.size)}

    members = panel_members(frame, partition, warehouse)
    genes_by_example = {entry["example"]: entry for entry in PANEL}
    for member in members:
        entry = genes_by_example[member["example"]]
        member["correlations_development_rows"] = {}
        if "compound_position" not in member or member.get("scaffold_partition") == "frozen_holdout":
            continue
        sel = (frame["compound_index"] == member["compound_position"]) & scope["rows"] \
            & (codes >= 0) & (codes < 8) & np.isfinite(responses)
        if not sel.any():
            continue
        cells = frame["cell_index"][sel]
        uniq, inverse = np.unique(cells, return_inverse=True)
        per_cell = np.bincount(inverse, weights=responses[sel]) / np.bincount(inverse)
        for sym in entry["genes"]:
            if sym not in symbol_col:
                continue
            result = spearman_details(matrix[uniq, symbol_col[sym]], per_cell)
            rho = result["rho"]
            member["correlations_development_rows"][sym] = {
                **result,
                "expected_sign": entry["expected_corr_sign"],
                "sign_matches_published": (None if rho is None else bool(np.sign(rho) == entry["expected_corr_sign"])),
            }
    genes = []
    for sym in sorted({g for entry in PANEL for g in entry["genes"]}):
        col = symbol_col.get(sym)
        genes.append({
            "symbol": sym,
            "depmap_gene_id": gene_ids[col] if col is not None else None,
            "in_256_selection": (gene_ids[col] in selected) if col is not None else False,
            "training_variance_rank": rank_of.get(col) if col is not None else None,
        })
    return {
        "publication": PRISM_PUBLICATION,
        "disclaimer": (
            "Literature-informed diagnostics on previously studied data. Not "
            "independent validation and not novel discoveries. Examples were "
            "fixed before inspecting any new response result and are reported in "
            "full, including exclusions. Correlations use development rows only "
            "(train and validation donors, train and validation scaffolds); a "
            "compound whose scaffold is in the frozen holdout is not analysed."
        ),
        "split_manifest_sha256": partition["manifest_sha256"],
        "statistic": "Spearman with averaged tied ranks between gene expression and each cell's mean on-grid log2FC",
        "n_selected_genes": config.gene_keep,
        "n_total_genes": len(gene_ids),
        "members": members,
        "genes": genes,
    }


# ----------------------------------------------------------------------------
# Shared linear building blocks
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
    dose_table = {}
    for c in range(8):
        sel = on & (codes == c)
        if np.any(sel):
            dose_table[c] = float(np.median(responses[sel]))
    return table, dose_table


def _predict_compound_dose(rows, compound_index, codes, table, dose_table):
    out = np.empty(rows.size, dtype=np.float64)
    for i, r in enumerate(rows):
        out[i] = table.get(int(compound_index[r] * 8 + codes[r]),
                           dose_table.get(int(codes[r]), np.nan))
    return out


class CompoundDoseMedian:
    """Training median per (compound, nominal dose); per-dose median fallback."""

    def fit(self, responses, compound_index, codes, rows, n_compounds):
        rows = np.asarray(rows, dtype=np.int64)
        rows = rows[(codes[rows] >= 0) & (codes[rows] < 8) & np.isfinite(responses[rows])]
        key = compound_index[rows] * 8 + codes[rows]
        order = np.argsort(key, kind="mergesort")
        key = key[order]
        values = responses[rows][order]
        self.table = np.full(int(n_compounds) * 8, np.nan)
        starts = _group_starts(key)
        ends = np.r_[starts[1:], key.size]
        for a, b in zip(starts, ends):
            self.table[key[a]] = np.median(values[a:b])
        self.dose_fallback = np.full(8, np.nan)
        for c in range(8):
            sel = codes[rows] == c
            if np.any(sel):
                self.dose_fallback[c] = np.median(responses[rows][sel])
        self.n_rows = int(rows.size)
        return self

    def predict(self, compound_index, codes, rows):
        rows = np.asarray(rows, dtype=np.int64)
        out = np.full(rows.size, np.nan)
        on = (codes[rows] >= 0) & (codes[rows] < 8)
        key = compound_index[rows[on]] * 8 + codes[rows[on]]
        value = self.table[key]
        missing = ~np.isfinite(value)
        value[missing] = self.dose_fallback[codes[rows[on]][missing]]
        out[on] = value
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


def donor_fold_plan(cells, donor_of_cell, n_folds, seed):
    """Assign donor groups (not cells) to folds, round-robin after a seeded shuffle."""
    cells = np.unique(np.asarray(cells, dtype=np.int64))
    donors = sorted({donor_of_cell[int(c)] for c in cells})
    if len(donors) < n_folds:
        raise ValueError("Fewer donor groups than inner folds")
    order = np.random.default_rng(seed).permutation(len(donors))
    fold_of_donor = {donors[p]: i % n_folds for i, p in enumerate(order)}
    return {int(c): fold_of_donor[donor_of_cell[int(c)]] for c in cells}


def inner_folds(rows, cell_index, donor_of_cell, n_folds, seed):
    """(fit_rows, validation_rows) pairs; a donor group never spans both sides."""
    rows = np.asarray(rows, dtype=np.int64)
    cells = cell_index[rows]
    fold_of_cell = donor_fold_plan(cells, donor_of_cell, n_folds, seed)
    fold = np.array([fold_of_cell[int(c)] for c in cells], dtype=np.int64)
    plan = []
    for f in range(n_folds):
        fit_rows, val_rows = rows[fold != f], rows[fold == f]
        fit_donors = {donor_of_cell[int(c)] for c in np.unique(cell_index[fit_rows])}
        val_donors = {donor_of_cell[int(c)] for c in np.unique(cell_index[val_rows])}
        if fit_donors & val_donors:
            raise AssertionError("A donor group spans an inner fit and validation fold")
        plan.append((fit_rows, val_rows))
    return plan


def _select_setting(plan, data, fitters, ordered_settings):
    """Pooled inner-fold row MAE for each setting; the first strictly best wins.

    ``fitters(setting_group)`` returns a fresh model; ``ordered_settings`` is a
    list of (group, predict_kwargs). Each model is fit only on the fold's fit
    rows, so every label-derived artifact is refit inside every inner fold.
    """
    totals = {i: [0.0, 0] for i in range(len(ordered_settings))}
    groups = []
    for group, _kw in ordered_settings:
        if group not in groups:
            groups.append(group)
    for fit_rows, val_rows in plan:
        if val_rows.size == 0:
            continue
        for group in groups:
            model = fitters(group).fit(data, fit_rows)
            y = data["responses"][val_rows]
            for i, (g, kwargs) in enumerate(ordered_settings):
                if g != group:
                    continue
                pred = model.predict(data, val_rows, **kwargs)
                finite = np.isfinite(pred) & np.isfinite(y)
                totals[i][0] += float(np.abs(pred[finite] - y[finite]).sum())
                totals[i][1] += int(finite.sum())
    scores = [totals[i][0] / totals[i][1] if totals[i][1] else np.inf for i in range(len(ordered_settings))]
    best = 0
    for i in range(1, len(scores)):
        if scores[i] < scores[best] - 1e-12:
            best = i
    return best, scores


# ----------------------------------------------------------------------------
# Retained baseline: global cell-offset ridge (refit inside every inner fold)
# ----------------------------------------------------------------------------
class GlobalCellOffsetRidge:
    """Compound-dose median plus one cell-constant expression offset.

    ``fit`` computes, from the given rows only: the compound-dose median table,
    the per-cell mean residual target, the gene set (variance selection for
    ``variance_256``), imputation medians, scaling, and the kernel
    eigendecomposition. ``predict`` takes the ridge penalty.
    """

    def __init__(self, feature_set, gene_keep=256, biomarker_cols=None):
        if feature_set not in ("broad", "variance_256", "biomarker"):
            raise ValueError(feature_set)
        self.feature_set = feature_set
        self.gene_keep = int(gene_keep)
        self.biomarker_cols = None if biomarker_cols is None else np.asarray(biomarker_cols, dtype=np.int64)

    def fit(self, data, rows):
        rows = np.asarray(rows, dtype=np.int64)
        responses, compound_index, cell_index, codes = (
            data["responses"], data["compound_index"], data["cell_index"], data["codes"])
        self.cdm = CompoundDoseMedian().fit(responses, compound_index, codes, rows, data["n_compounds"])
        resid = responses[rows] - self.cdm.predict(compound_index, codes, rows)
        ok = np.isfinite(resid)
        cells = cell_index[rows][ok]
        uniq, inverse = np.unique(cells, return_inverse=True)
        self.train_cells = uniq
        self.target = np.bincount(inverse, weights=resid[ok]) / np.bincount(inverse)
        matrix = data["matrix"]
        if self.feature_set == "broad":
            cols = np.arange(matrix.shape[1])
        elif self.feature_set == "variance_256":
            cols = inet.fit_gene_schema(matrix, uniq, data["gene_ids"], self.gene_keep).gene_index
        else:
            cols = self.biomarker_cols
        self.cols = np.asarray(cols, dtype=np.int64)
        sub = matrix[:, self.cols]
        self.med, self.mu, self.sd = _standardize_fit(sub, uniq)
        local = np.arange(self.cols.size)
        self.x = _design(sub, uniq, local, self.med, self.mu, self.sd)
        gram = self.x @ self.x.T
        self.eigval, self.eigvec = np.linalg.eigh(gram)
        self.eigval = np.clip(self.eigval, 0.0, None)
        self.projected_target = self.eigvec.T @ self.target
        return self

    def cell_offsets(self, data, cells, alpha):
        coef = self.eigvec @ (self.projected_target / (self.eigval + float(alpha)))
        sub = data["matrix"][:, self.cols]
        local = np.arange(self.cols.size)
        x_new = _design(sub, np.asarray(cells, dtype=np.int64), local, self.med, self.mu, self.sd)
        return (x_new @ self.x.T) @ coef

    def predict(self, data, rows, alpha):
        rows = np.asarray(rows, dtype=np.int64)
        base = self.cdm.predict(data["compound_index"], data["codes"], rows)
        cells, inverse = np.unique(data["cell_index"][rows], return_inverse=True)
        return base + self.cell_offsets(data, cells, alpha)[inverse]


def fit_global_ridge(data, train_rows, feature_set, alphas, donor_of_cell, seed, biomarker_cols=None):
    plan = inner_folds(train_rows, data["cell_index"], donor_of_cell, GLOBAL_INNER_FOLDS, seed)

    def fitter(_group):
        return GlobalCellOffsetRidge(feature_set, biomarker_cols=biomarker_cols)

    settings = [("only", {"alpha": a}) for a in alphas]
    best, scores = _select_setting(plan, data, fitter, settings)
    model = GlobalCellOffsetRidge(feature_set, biomarker_cols=biomarker_cols).fit(data, train_rows)
    alpha = settings[best][1]["alpha"]
    return model, {
        "alpha": alpha,
        "inner_cv_row_mae": {str(a): s for (_g, kw), s in zip(settings, scores) for a in [kw["alpha"]]},
        "n_features": int(model.cols.size),
        "inner_folds": GLOBAL_INNER_FOLDS,
        "refit_inside_each_inner_fold": [
            "compound-dose median", "per-cell residual target", "gene selection",
            "imputation", "scaling",
        ],
    }


# ----------------------------------------------------------------------------
# Known-drug test: drug-specific, dose-conditioned models
# ----------------------------------------------------------------------------
class DrugSpecificModel:
    """One compound. Every label-derived artifact is fit inside ``fit``.

    The prediction is ``m_d + f(cell, dose)`` where ``m_d`` is the training
    median at the nominal dose and ``f`` is a ridge on ``[x, x * z]``: the
    standardized cell features ``x`` and their interaction with the
    standardized log10 concentration ``z``. Design columns and the target are
    centred on the training rows, so ``f`` carries cell deviations only and
    the level stays the compound-dose median for every model.

    kinds:
      ``compound_dose_median``  ``f = 0``
      ``drug_tissue``           ``x`` = one-hot OncoTree lineage of the training cells
      ``biomarker``             ``x`` = the declared biomarker genes
      ``bounded_expression``    ``x`` = the ``n_genes`` genes with the largest
                                |Pearson r| with the training cells' mean
                                residual (screened inside ``fit``)
    """

    KINDS = ("compound_dose_median", "drug_tissue", "biomarker", "bounded_expression")

    def __init__(self, kind, gene_cols=None, n_genes=None):
        if kind not in self.KINDS:
            raise ValueError(kind)
        self.kind = kind
        self.gene_cols = None if gene_cols is None else np.asarray(gene_cols, dtype=np.int64)
        self.n_genes = None if n_genes is None else int(n_genes)

    def _raw_features(self, data, cells):
        if self.kind == "drug_tissue":
            tissue = data["cell_tissue"][cells]
            return np.stack([(tissue == level).astype(np.float64) for level in self.levels], axis=1)
        return data["matrix"][np.ix_(cells, self.cols)]

    def _design(self, data, rows):
        cells = data["cell_index"][rows]
        uniq, inverse = np.unique(cells, return_inverse=True)
        raw = self._raw_features(data, uniq)
        filled = np.where(np.isfinite(raw), raw, self.med)
        x = ((filled - self.mu) / self.sd)[inverse]
        z = ((np.log10(data["doses"][rows]) - self.z_mu) / self.z_sd)[:, None]
        return np.hstack([x, x * z]), cells

    def fit(self, data, rows):
        rows = np.asarray(rows, dtype=np.int64)
        y = data["responses"][rows]
        codes = data["codes"][rows]
        ok = np.isfinite(y) & (codes >= 0) & (codes < 8)
        rows, y, codes = rows[ok], y[ok], codes[ok]
        self.train_rows = rows
        self.dose_median = np.full(8, np.nan)
        for c in np.unique(codes):
            self.dose_median[c] = np.median(y[codes == c])
        if self.kind == "compound_dose_median":
            return self
        resid = y - self.dose_median[codes]
        logdose = np.log10(data["doses"][rows])
        self.z_mu = float(logdose.mean())
        self.z_sd = float(logdose.std()) if logdose.std() > 1e-12 else 1.0
        cells = data["cell_index"][rows]
        uniq, inverse = np.unique(cells, return_inverse=True)
        self.train_cells = uniq
        if self.kind == "drug_tissue":
            self.levels = sorted({str(t) for t in data["cell_tissue"][uniq]})
            self.cols = None
        elif self.kind == "biomarker":
            self.cols = self.gene_cols
        else:
            matrix = data["matrix"]
            raw = matrix[uniq]
            med = np.nanmedian(raw, axis=0)
            med = np.where(np.isfinite(med), med, 0.0)
            filled = np.where(np.isfinite(raw), raw, med)
            centred = filled - filled.mean(axis=0)
            scale = np.sqrt((centred ** 2).sum(axis=0))
            cell_resid = np.bincount(inverse, weights=resid) / np.bincount(inverse)
            target = cell_resid - cell_resid.mean()
            tnorm = math.sqrt(float(np.dot(target, target)))
            with np.errstate(invalid="ignore", divide="ignore"):
                r = (centred.T @ target) / (scale * tnorm)
            r = np.where((scale > 1e-8) & np.isfinite(r), np.abs(r), -1.0)
            order = np.argsort(-r, kind="mergesort")
            self.cols = np.sort(order[: self.n_genes])
            self.screen_abs_r = r[self.cols]
        raw = self._raw_features(data, uniq)
        med = np.nanmedian(raw, axis=0) if raw.size else np.zeros(raw.shape[1])
        self.med = np.where(np.isfinite(med), med, 0.0)
        filled = np.where(np.isfinite(raw), raw, self.med)
        self.mu = filled.mean(axis=0)
        sd = filled.std(axis=0)
        self.sd = np.where(sd < 1e-8, 1.0, sd)
        design, _cells = self._design(data, rows)
        self.col_mean = design.mean(axis=0)
        centred = design - self.col_mean
        target = resid - resid.mean()
        gram = centred.T @ centred
        self.eigval, self.eigvec = np.linalg.eigh(gram)
        self.eigval = np.clip(self.eigval, 0.0, None)
        self.projected = self.eigvec.T @ (centred.T @ target)
        return self

    def coefficients(self, alpha):
        return self.eigvec @ (self.projected / (self.eigval + float(alpha)))

    def predict(self, data, rows, alpha=None):
        rows = np.asarray(rows, dtype=np.int64)
        codes = data["codes"][rows]
        base = np.full(rows.size, np.nan)
        on = (codes >= 0) & (codes < 8)
        base[on] = self.dose_median[codes[on]]
        if self.kind == "compound_dose_median":
            return base
        design, cells = self._design(data, rows)
        deviation = (design - self.col_mean) @ self.coefficients(alpha)
        if self.kind == "drug_tissue":
            unseen = np.array([str(t) not in set(self.levels) for t in data["cell_tissue"][cells]])
            deviation[unseen] = 0.0
        return base + deviation

    def artifacts(self):
        """Everything fit from training rows, for provenance tests."""
        out = {"dose_median": self.dose_median.copy()}
        if self.kind != "compound_dose_median":
            out.update(z_mu=self.z_mu, z_sd=self.z_sd, med=self.med.copy(), mu=self.mu.copy(),
                       sd=self.sd.copy(), col_mean=self.col_mean.copy(), projected=self.projected.copy(),
                       cols=None if self.cols is None else self.cols.copy())
        return out


def select_drug_specific(kind, data, train_rows, donor_of_cell, seed, gene_cols=None,
                         rules=KNOWN_DRUG_RULES):
    """Nested selection on training donors only; returns the refit model and its record."""
    if kind == "compound_dose_median":
        return DrugSpecificModel(kind).fit(data, train_rows), {"alpha": None, "inner_cv_row_mae": None}
    plan = inner_folds(train_rows, data["cell_index"], donor_of_cell, rules["inner_folds"], seed)
    if kind == "bounded_expression":
        settings = [(k, {"alpha": a}) for k in rules["bounded_expression_gene_counts"] for a in rules["alphas"]]
    else:
        settings = [(None, {"alpha": a}) for a in rules["alphas"]]

    def fitter(group):
        return DrugSpecificModel(kind, gene_cols=gene_cols, n_genes=group)

    best, scores = _select_setting(plan, data, fitter, settings)
    group, kwargs = settings[best]
    model = DrugSpecificModel(kind, gene_cols=gene_cols, n_genes=group).fit(data, train_rows)
    record = {
        "alpha": kwargs["alpha"],
        "n_genes": group,
        "inner_cv_row_mae": [{"n_genes": g, "alpha": kw["alpha"], "row_mae": s}
                             for (g, kw), s in zip(settings, scores)],
        "inner_folds": rules["inner_folds"],
    }
    model.selected_alpha = kwargs["alpha"]
    return model, record


def _cluster_draws(groups, n_boot, seed):
    rng = np.random.default_rng(seed)
    labels = sorted(groups)
    for _ in range(int(n_boot)):
        picked = rng.integers(0, len(labels), size=len(labels))
        idx = []
        copy_id = []
        for copy_number, p in enumerate(picked):
            rows = groups[labels[p]]
            idx.append(rows)
            copy_id.append(np.full(rows.size, copy_number, dtype=np.int64))
        yield np.concatenate(idx), np.concatenate(copy_id)


def _interval(values):
    arr = np.asarray(values, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return None
    return {"percentile_2_5": float(np.percentile(arr, 2.5)),
            "percentile_97_5": float(np.percentile(arr, 97.5)),
            "n_finite_draws": int(arr.size)}


def known_drug_test(warehouse=None, n_boot=None, seed=1904, output_dir=None, rules=KNOWN_DRUG_RULES,
                    keep_fitted=False):
    """Drug-specific models on the eligible panel compounds.

    ``keep_fitted=True`` also returns the fitted models, the scored rows and
    their predictions under ``payload["_fitted"]`` (never written to JSON), so
    ``known_drug_bundle`` can save exactly the models that were evaluated.
    """
    started = time.perf_counter()
    n_boot = int(rules["n_boot"] if n_boot is None else n_boot)
    config, frame, partition = load_frame_and_partition(warehouse)
    responses = np.asarray(frame["responses"], dtype=np.float64)
    cell_index = np.asarray(frame["cell_index"], dtype=np.int64)
    compound_index = np.asarray(frame["compound_index"], dtype=np.int64)
    codes = response_model.dose_codes(frame["doses"])
    donor_of_cell = list(frame["donor_groups"])
    catalog = {r["depmap_id_exact"]: (r.get("oncotree_lineage") or "NA") for r in response_model.load_catalog()}
    data = {
        "responses": responses, "cell_index": cell_index, "compound_index": compound_index,
        "codes": codes, "doses": np.asarray(frame["doses"], dtype=np.float64),
        "matrix": np.asarray(frame["cell_matrix"], dtype=np.float64), "gene_ids": frame["gene_ids"],
        "n_compounds": len(frame["compound_labels"]),
        "cell_tissue": np.array([catalog.get(lab, "NA") for lab in frame["cell_labels"]], dtype=object),
    }
    audit = dose_alignment_audit(warehouse)
    excluded = set(audit["excluded_broad_ids"])
    on_grid = (codes >= 0) & (codes < 8) & np.isfinite(responses)
    compound_excluded = np.array([lab in excluded for lab in frame["compound_labels"]])
    usable = on_grid & ~compound_excluded[compound_index]
    train_mask = partition["masks"]["train"] & usable
    eval_mask = partition["masks"][EVAL_SLICE] & usable
    symbol_col = _symbol_columns(frame["gene_ids"])
    example_of = {entry["example"]: entry for entry in PANEL}

    # retained baseline: the global cell-offset ridge on the 256 variance-selected
    # genes, fit on every training compound with refits inside each inner fold
    global_model, global_record = fit_global_ridge(
        data, np.flatnonzero(train_mask), "variance_256", GLOBAL_ALPHAS["expression_ridge_256"],
        donor_of_cell, seed)

    members = panel_members(frame, partition, warehouse, excluded)
    eligible = []
    for member in members:
        if member["status"] != "candidate":
            continue
        pos = member["compound_position"]
        tr = np.flatnonzero(train_mask & (compound_index == pos))
        ev = np.flatnonzero(eval_mask & (compound_index == pos))
        n_train_cells = int(np.unique(cell_index[tr]).size)
        n_train_donors = len({donor_of_cell[c] for c in np.unique(cell_index[tr])})
        n_eval_cells = int(np.unique(cell_index[ev]).size)
        member.update(n_train_rows=int(tr.size), n_train_cells=n_train_cells,
                      n_train_donor_groups=n_train_donors, n_eval_rows=int(ev.size), n_eval_cells=n_eval_cells)
        missing_genes = [g for g in example_of[member["example"]]["genes"] if g not in symbol_col]
        if n_train_cells < rules["min_train_cells"]:
            member.update(status="excluded", reason="fewer_training_cells_than_rule")
        elif n_train_donors < rules["min_train_donor_groups"]:
            member.update(status="excluded", reason="fewer_training_donor_groups_than_rule")
        elif n_eval_cells < rules["min_eval_cells"]:
            member.update(status="excluded", reason="fewer_unseen_donor_cells_than_rule")
        elif missing_genes:
            member.update(status="excluded", reason=f"biomarker_gene_missing:{','.join(missing_genes)}")
        else:
            member.update(status="eligible")
            eligible.append((member, tr, ev))

    model_names = ("compound_dose_median", "drug_tissue", "biomarker", "bounded_expression",
                   "global_cell_offset_ridge_256")
    per_compound = []
    fitted_store = []
    pooled_rows = {name: [] for name in ("y", "compound", "codes", "cell", "donor")}
    pooled_pred = {name: [] for name in model_names}
    for member, tr, ev in eligible:
        entry = example_of[member["example"]]
        gene_cols = np.array([symbol_col[g] for g in entry["genes"]], dtype=np.int64)
        fitted = {}
        records = {}
        compound_seed = seed + int(member["compound_position"])
        for kind in DrugSpecificModel.KINDS:
            fitted[kind], records[kind] = select_drug_specific(
                kind, data, tr, donor_of_cell, compound_seed, gene_cols=gene_cols, rules=rules)
        predictions = {kind: fitted[kind].predict(data, ev, alpha=getattr(fitted[kind], "selected_alpha", None))
                       for kind in DrugSpecificModel.KINDS}
        predictions["global_cell_offset_ridge_256"] = global_model.predict(data, ev, global_record["alpha"])
        keep = np.isfinite(responses[ev])
        for pred in predictions.values():
            keep &= np.isfinite(pred)
        rows = ev[keep]
        y = responses[rows]
        if keep_fitted:
            fitted_store.append({
                "broad_id": member["broad_id"], "example": member["example"], "genes": list(entry["genes"]),
                "expected_corr_sign": entry["expected_corr_sign"], "models": fitted, "selection": records,
                "train_rows": tr, "scored_rows": rows,
                "predictions": {name: predictions[name][keep] for name in DrugSpecificModel.KINDS},
            })
        metrics = {}
        for name in model_names:
            pred = predictions[name][keep]
            cell_effect, _n = _cell_effect_mae(y, pred, compound_index[rows], codes[rows], cell_index[rows])
            metrics[name] = {
                "row_mae": float(np.mean(np.abs(y - pred))),
                "cell_effect_mae": cell_effect,
                "within_dose_spearman": _rank_correlation(y, pred, compound_index[rows], codes[rows]),
            }
            pooled_pred[name].append(pred)
        pooled_rows["y"].append(y)
        pooled_rows["compound"].append(compound_index[rows])
        pooled_rows["codes"].append(codes[rows])
        pooled_rows["cell"].append(cell_index[rows])
        pooled_rows["donor"].append(np.array([donor_of_cell[c] for c in cell_index[rows]], dtype=object))
        bio = fitted["biomarker"]
        coef = bio.coefficients(bio.selected_alpha)
        q = gene_cols.size
        biomarker_coefficients = [{
            "gene": g,
            "main_effect_per_sd_at_mean_log_dose": float(coef[i]),
            "dose_interaction_per_sd_log_dose": float(coef[q + i]),
            "expected_sign": entry["expected_corr_sign"],
            "main_effect_sign_matches_published": bool(np.sign(coef[i]) == entry["expected_corr_sign"]),
        } for i, g in enumerate(entry["genes"])]
        per_compound.append({
            **{k: v for k, v in member.items() if k != "compound_position"},
            "n_scored_rows": int(rows.size),
            "n_scored_cells": int(np.unique(cell_index[rows]).size),
            "n_rows_dropped_nonfinite": int((~keep).sum()),
            "selection": records,
            "bounded_expression_genes": [frame["gene_ids"][c] for c in fitted["bounded_expression"].cols],
            "biomarker_coefficients_training": biomarker_coefficients,
            "metrics": metrics,
        })

    pooled = None
    if per_compound:
        y = np.concatenate(pooled_rows["y"])
        comp = np.concatenate(pooled_rows["compound"])
        cod = np.concatenate(pooled_rows["codes"])
        cel = np.concatenate(pooled_rows["cell"])
        donor = np.concatenate(pooled_rows["donor"])
        preds = {name: np.concatenate(v) for name, v in pooled_pred.items()}
        point = {}
        for name in model_names:
            ce, n_c = _cell_effect_mae(y, preds[name], comp, cod, cel)
            cm, _ = _compound_macro_mae(y, preds[name], comp)
            point[name] = {"cell_effect_mae_compound_macro": ce, "row_mae_compound_macro": cm, "n_compounds": n_c}
        groups = defaultdict(list)
        for i, d in enumerate(donor):
            groups[d].append(i)
        groups = {d: np.asarray(v, dtype=np.int64) for d, v in groups.items()}
        comparisons = [(m, ref) for m in model_names for ref in ("compound_dose_median", "drug_tissue",
                                                                  "global_cell_offset_ridge_256") if m != ref]
        draws = {f"{m}_minus_{ref}": {"cell_effect_mae": [], "row_mae": []} for m, ref in comparisons}
        per_compound_draws = {(int(c), m, ref): [] for c in np.unique(comp) for m, ref in comparisons}
        for idx, copy_id in _cluster_draws(groups, n_boot, seed):
            key = cel[idx] * (len(groups) + 1) + copy_id
            ce = {}
            rm = {}
            for name in model_names:
                ce[name], _ = _cell_effect_mae(y[idx], preds[name][idx], comp[idx], cod[idx], key)
                rm[name], _ = _compound_macro_mae(y[idx], preds[name][idx], comp[idx])
            for m, ref in comparisons:
                draws[f"{m}_minus_{ref}"]["cell_effect_mae"].append(ce[m] - ce[ref])
                draws[f"{m}_minus_{ref}"]["row_mae"].append(rm[m] - rm[ref])
            for c in np.unique(comp[idx]):
                sel = comp[idx] == c
                values = {name: _cell_effect_mae(y[idx][sel], preds[name][idx][sel], comp[idx][sel],
                                                 cod[idx][sel], key[sel])[0] for name in model_names}
                for m, ref in comparisons:
                    per_compound_draws[(int(c), m, ref)].append(values[m] - values[ref])
        pooled = {
            "n_compounds": len(per_compound),
            "n_rows": int(y.size),
            "point": point,
            "differences_paired_donor_resampling": {
                label: {"cell_effect_mae": {"estimate": point[label.split("_minus_")[0]]["cell_effect_mae_compound_macro"]
                                            - point[label.split("_minus_")[1]]["cell_effect_mae_compound_macro"],
                                            **(_interval(v["cell_effect_mae"]) or {})},
                        "row_mae": {"estimate": point[label.split("_minus_")[0]]["row_mae_compound_macro"]
                                    - point[label.split("_minus_")[1]]["row_mae_compound_macro"],
                                    **(_interval(v["row_mae"]) or {})}}
                for label, v in draws.items()
            },
            "n_boot": n_boot,
            "resampling": (
                "Unseen donor groups are resampled with replacement, jointly for "
                "every compound and model. A drawn copy of a cell is its own cell "
                "and group means are recomputed in every draw. Intervals are "
                "percentile intervals; negative means the first model has lower error."
            ),
        }
        position_member = {m["broad_id"]: m for m in per_compound}
        for item in per_compound:
            pos = frame["compound_labels"].index(item["broad_id"])
            item["cell_effect_differences_paired_donor_resampling"] = {
                f"{m}_minus_{ref}": {
                    "estimate": item["metrics"][m]["cell_effect_mae"] - item["metrics"][ref]["cell_effect_mae"],
                    **(_interval(per_compound_draws[(pos, m, ref)]) or {}),
                } for m, ref in comparisons
            }
        del position_member

    payload = {
        "experiment_id": EXPERIMENT_ID,
        "test": "known_drug_drug_specific_models",
        "role": "exploratory_development_slice_already_inspected",
        "compute": "cpu_linear",
        "endpoint": inet.ENDPOINT,
        "exposure_time": None,
        "patient_response_inference": "unavailable",
        "eval_slice": EVAL_SLICE,
        "eval_slice_description": "training scaffolds, unseen donor groups (the unseen-donor development slice)",
        "split_manifest_sha256": partition["manifest_sha256"],
        "frozen_holdout": "not scored and not read",
        "rules": {k: (list(v) if isinstance(v, tuple) else v) for k, v in rules.items()},
        "model_form": DrugSpecificModel.__doc__,
        "retained_global_baseline": {"name": "global_cell_offset_ridge_256", **global_record},
        "panel_members": [{k: v for k, v in m.items() if k != "compound_position"} for m in members],
        "per_compound": per_compound,
        "pooled_panel": pooled,
        "excluded_broad_ids_dose_alignment": sorted(excluded),
        "seconds": time.perf_counter() - started,
        "peak_rss_mib": inet.peak_rss_mib(),
        "hardware": inet.hardware_record(),
        "interpretation_guard": (
            "Exploratory: the unseen-donor development slice has been inspected "
            "by earlier experiments. Coefficient signs are in-sample training "
            "descriptions, not mechanism. Patient-response inference stays unavailable."
        ),
    }
    if output_dir is not None:
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        (out / "known_drug_metrics.json").write_text(json.dumps(inet._jsonable(payload), indent=2), encoding="utf-8")
    if keep_fitted:
        payload["_fitted"] = {"compounds": fitted_store, "frame": frame, "data": data,
                              "donor_of_cell": donor_of_cell, "partition": partition}
    return payload


# ----------------------------------------------------------------------------
# Retained global comparison over every development compound
# ----------------------------------------------------------------------------
def run_diagnostic(warehouse=None, n_boot=300, seed=1904, output_dir=None):
    started = time.perf_counter()
    config, frame, partition = load_frame_and_partition(warehouse)
    responses = np.asarray(frame["responses"], dtype=np.float64)
    cell_index = np.asarray(frame["cell_index"], dtype=np.int64)
    compound_index = np.asarray(frame["compound_index"], dtype=np.int64)
    codes = response_model.dose_codes(frame["doses"])
    donor_groups = list(frame["donor_groups"])
    n_cells = len(frame["cell_labels"])
    data = {
        "responses": responses, "cell_index": cell_index, "compound_index": compound_index,
        "codes": codes, "matrix": np.asarray(frame["cell_matrix"], dtype=np.float64),
        "gene_ids": frame["gene_ids"], "n_compounds": len(frame["compound_labels"]),
    }

    audit = dose_alignment_audit(warehouse)
    excluded = set(audit["excluded_broad_ids"])
    compound_excluded = np.array([lab in excluded for lab in frame["compound_labels"]])
    on_grid = (codes >= 0) & (codes < 8) & np.isfinite(responses) & ~compound_excluded[compound_index]
    train_rows = np.flatnonzero(partition["masks"]["train"] & on_grid)
    eval_rows = np.flatnonzero(partition["masks"][EVAL_SLICE] & on_grid)
    eval_cells = np.unique(cell_index[eval_rows])

    cdm = CompoundDoseMedian().fit(responses, compound_index, codes, train_rows, data["n_compounds"])
    m_eval = cdm.predict(compound_index, codes, eval_rows)
    predictions = {"compound_dose_median": m_eval.copy()}

    # tissue-aware baseline (outer training only; unseen tissue -> 0)
    resid = responses[train_rows] - cdm.predict(compound_index, codes, train_rows)
    uniq, inverse = np.unique(cell_index[train_rows], return_inverse=True)
    s_cell = np.full(n_cells, np.nan)
    s_cell[uniq] = np.bincount(inverse, weights=resid) / np.bincount(inverse)
    catalog = {r["depmap_id_exact"]: (r.get("oncotree_lineage") or "NA") for r in response_model.load_catalog()}
    cell_tissue = np.array([catalog.get(lab, "NA") for lab in frame["cell_labels"]], dtype=object)
    tissue_mean = {tt: float(np.mean(s_cell[uniq[cell_tissue[uniq] == tt]])) for tt in np.unique(cell_tissue[uniq])}
    s_tissue = np.zeros(n_cells)
    unseen_tissue_cells = 0
    for c in eval_cells:
        if cell_tissue[c] in tissue_mean:
            s_tissue[c] = tissue_mean[cell_tissue[c]]
        else:
            unseen_tissue_cells += 1
    predictions["tissue_aware"] = m_eval + s_tissue[cell_index[eval_rows]]

    symbol_col = _symbol_columns(frame["gene_ids"])
    biomarker_cols = np.array(sorted({symbol_col[g] for entry in PANEL for g in entry["genes"] if g in symbol_col}))
    chosen = {}
    for name, feature_set in (("expression_ridge_broad", "broad"), ("expression_ridge_256", "variance_256"),
                              ("biomarker_compact", "biomarker")):
        model, record = fit_global_ridge(data, train_rows, feature_set, GLOBAL_ALPHAS[name], donor_groups,
                                         seed, biomarker_cols=biomarker_cols)
        chosen[name] = record
        predictions[name] = model.predict(data, eval_rows, record["alpha"])

    keep = np.isfinite(responses[eval_rows])
    for pred in predictions.values():
        keep &= np.isfinite(pred)
    y = responses[eval_rows][keep]
    cpd = compound_index[eval_rows][keep]
    cel = cell_index[eval_rows][keep]
    cod = codes[eval_rows][keep]
    predictions = {k: v[keep] for k, v in predictions.items()}

    metrics = {}
    for name, pred in predictions.items():
        comp_mae, n_comp = _compound_macro_mae(y, pred, cpd)
        cell_eff, n_ce = _cell_effect_mae(y, pred, cpd, cod, cel)
        metrics[name] = {
            "row_mae": float(np.mean(np.abs(y - pred))),
            "compound_macro_mae": comp_mae,
            "n_compounds": n_comp,
            "cell_effect_mae": cell_eff,
            "n_compounds_cell_effect": n_ce,
            "within_group_rank_spearman": _rank_correlation(y, pred, cpd, cod),
        }

    groups = defaultdict(list)
    for i, c in enumerate(cel):
        groups[donor_groups[int(c)]].append(i)
    groups = {d: np.asarray(v, dtype=np.int64) for d, v in groups.items()}
    model_names = list(predictions)
    diff_vs_tissue = {name: [] for name in model_names}
    diff_vs_cdm = {name: [] for name in model_names}
    for idx, copy_id in _cluster_draws(groups, n_boot, seed):
        key = cel[idx] * (len(groups) + 1) + copy_id
        ce = {name: _cell_effect_mae(y[idx], predictions[name][idx], cpd[idx], cod[idx], key)[0]
              for name in model_names}
        for name in model_names:
            diff_vs_tissue[name].append(ce[name] - ce["tissue_aware"])
            diff_vs_cdm[name].append(ce[name] - ce["compound_dose_median"])
    uncertainty = {name: {"cell_effect_minus_tissue_aware": _interval(diff_vs_tissue[name]),
                          "cell_effect_minus_compound_dose_median": _interval(diff_vs_cdm[name])}
                   for name in model_names}

    payload = {
        "experiment_id": EXPERIMENT_ID,
        "test": "retained_global_cell_offset_ridge",
        "role": "exploratory_development_slice_already_inspected",
        "compute": "cpu_linear",
        "endpoint": inet.ENDPOINT,
        "exposure_time": None,
        "patient_response_inference": "unavailable",
        "eval_slice": EVAL_SLICE,
        "split_manifest_sha256": partition["manifest_sha256"],
        "n_eligible_eval_rows": int(y.size),
        "n_train_rows": int(train_rows.size),
        "n_train_cells": int(uniq.size),
        "n_eval_cells": int(eval_cells.size),
        "n_eval_donor_groups": len(groups),
        "unseen_tissue_eval_cells": int(unseen_tissue_cells),
        "excluded_broad_ids_dose_alignment": sorted(excluded),
        "chosen_alpha": chosen,
        "metrics": metrics,
        "uncertainty_paired_donor_resampling": uncertainty,
        "n_boot": int(n_boot),
        "metric_specific_noise": metric_specific_noise(),
        "seconds": time.perf_counter() - started,
        "peak_rss_mib": inet.peak_rss_mib(),
        "hardware": inet.hardware_record(),
        "sources": frame["sources"],
        "interpretation_guard": (
            "A cell-constant offset captures a donor's global sensitivity and "
            "averages opposite drug-specific effects into one target; see the "
            "known-drug test for drug-specific models. Not proof of mechanism."
        ),
    }
    if output_dir is not None:
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        (out / "metrics.json").write_text(json.dumps(inet._jsonable(payload), indent=2), encoding="utf-8")
    return payload


# ----------------------------------------------------------------------------
# Stage 4: stricter, versioned expression claim rule
# ----------------------------------------------------------------------------
CLAIM_V2_ALPHA = 0.025  # one-sided, the level of the v1 97.5th-percentile gate
CLAIM_V2_SLICES = ("val_scaffold", "val_both")
CLAIM_V2_FAMILIES = ("full", "drug_dose", "constant_cell")
CLAIM_V2_TESTS = (
    # (report section, difference label, alternative)
    ("development", "full_minus_drug_dose", "less"),
    ("development", "full_minus_constant_cell", "less"),
    ("expression_permutation", "permuted_minus_full", "greater"),
)
CLAIM_V2_PROCEDURE = (
    "Each gate is a one-sided test on an MAE difference: full minus drug-plus-"
    "dose < 0, full minus constant-cell < 0, and permuted minus full > 0, on "
    "each of the two unseen-scaffold development slices (m = 6 tests). The "
    "p-value is either a reported one-sided p-value for the same alternative or "
    "the bootstrap p-value (1 + #draws on the null side of zero) / (B + 1) "
    "computed from the report's stored resampling draws. Each test must reject "
    "at the Bonferroni level 0.025 / m, and its estimate must have the "
    "alternative's sign. Bonferroni controls the familywise error of the six "
    "gate decisions; because the claim needs every gate, the claim itself is "
    "an intersection-union test and is conservative. Both declared seeds must "
    "have lower MAE than both comparator families for the same seed. Any "
    "missing seed, non-finite comparator, missing interval, or missing "
    "resamples/p-value returns 'insufficient_evidence'."
)


def bootstrap_p_value(draws, alternative):
    """One-sided bootstrap p-value with the +1 finite-resample correction."""
    draws = np.asarray(draws, dtype=np.float64)
    if draws.size == 0 or not np.all(np.isfinite(draws)):
        raise ValueError("Bootstrap draws must be finite and nonempty")
    if alternative == "less":
        null_side = int(np.sum(draws >= 0.0))
    elif alternative == "greater":
        null_side = int(np.sum(draws <= 0.0))
    else:
        raise ValueError(alternative)
    return (1.0 + null_side) / (draws.size + 1.0)


def _finite_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(float(value))


def _declared_seeds():
    return tuple(int(s) for s in inet.TrainConfig().seeds)


def strict_expression_claim_v2(report, declared_seeds=None, alpha=CLAIM_V2_ALPHA):
    """A stricter successor to the v1 expression claim in expression-contribution.md.

    ``report`` is the payload written by ``expression_contribution.run_experiment``
    (``metrics.json``): ``development[slice]["models"][family]["per_seed"]``,
    ``development[slice]["differences"][label]["mae"]`` and
    ``expression_permutation["slices"][slice]["differences"]["permuted_minus_full"]["mae"]``.
    The procedure is ``CLAIM_V2_PROCEDURE``. It never mutates ``report`` and
    never restates the v1 result; the v1 conclusion is echoed read-only.

    Returns ``verdict`` in {"supported", "not_supported", "insufficient_evidence"}
    and ``expression_adds_value``, which is True only for "supported".
    """
    seeds = tuple(int(s) for s in (declared_seeds or _declared_seeds()))
    m = len(CLAIM_V2_SLICES) * len(CLAIM_V2_TESTS)
    level = float(alpha) / m
    min_draws = int(math.ceil(1.0 / level - 1.0))
    missing = []
    out = {
        "rule_version": "v2",
        "procedure": CLAIM_V2_PROCEDURE,
        "alpha_one_sided": float(alpha),
        "n_tests": m,
        "per_test_level": level,
        "min_bootstrap_draws": min_draws,
        "declared_seeds": list(seeds),
        "slices": {},
        "preserves_v1": True,
    }
    if not isinstance(report, dict):
        missing.append("report is not a mapping")
        report = {}
    conclusion = report.get("conclusion")
    out["v1_result_read_only"] = (conclusion.get("expression_adds_reproducible_value")
                                  if isinstance(conclusion, dict) else None)
    protocol = report.get("protocol")
    protocol_seeds = protocol.get("seeds") if isinstance(protocol, dict) else None
    if protocol_seeds is None:
        missing.append("protocol.seeds absent")
    elif [int(s) for s in protocol_seeds] != list(seeds):
        missing.append(f"protocol.seeds {protocol_seeds} differ from declared {list(seeds)}")
    development = report.get("development") if isinstance(report.get("development"), dict) else {}
    permutation = report.get("expression_permutation")
    permutation_slices = permutation.get("slices") if isinstance(permutation, dict) else None
    permutation_slices = permutation_slices if isinstance(permutation_slices, dict) else {}
    gates = []
    for name in CLAIM_V2_SLICES:
        detail = {"seed_checks": {}, "tests": {}}
        block = development.get(name)
        if not isinstance(block, dict):
            missing.append(f"development.{name} absent")
            out["slices"][name] = detail
            gates.append(False)
            continue
        models = block.get("models") if isinstance(block.get("models"), dict) else {}
        seed_mae = {}
        for family in CLAIM_V2_FAMILIES:
            per_seed = (models.get(family) or {}).get("per_seed")
            if not isinstance(per_seed, dict):
                missing.append(f"development.{name}.models.{family}.per_seed absent")
                continue
            expected = {f"{family}/{s}" for s in seeds}
            if set(per_seed) != expected:
                missing.append(f"development.{name}.models.{family} seeds {sorted(per_seed)} != {sorted(expected)}")
                continue
            values = {s: (per_seed[f"{family}/{s}"] or {}).get("mae") for s in seeds}
            if not all(_finite_number(v) for v in values.values()):
                missing.append(f"development.{name}.models.{family} has a non-finite per-seed MAE")
                continue
            seed_mae[family] = values
        seed_ok = None
        if len(seed_mae) == len(CLAIM_V2_FAMILIES):
            beats_drug = all(seed_mae["full"][s] < seed_mae["drug_dose"][s] for s in seeds)
            beats_constant = all(seed_mae["full"][s] < seed_mae["constant_cell"][s] for s in seeds)
            detail["seed_checks"] = {"every_seed_beats_drug_dose": beats_drug,
                                     "every_seed_beats_constant_cell": beats_constant}
            seed_ok = beats_drug and beats_constant
        test_ok = []
        for section, label, alternative in CLAIM_V2_TESTS:
            if section == "development":
                container = block.get("differences")
            else:
                container = (permutation_slices.get(name) or {}).get("differences")
            difference = ((container or {}).get(label) or {}).get("mae") if isinstance(container, dict) else None
            where = f"{section}.{name}.{label}.mae"
            if not isinstance(difference, dict):
                missing.append(f"{where} absent")
                test_ok.append(False)
                continue
            interval_fields = ("estimate", "percentile_2_5", "percentile_97_5")
            if not all(_finite_number(difference.get(k)) for k in interval_fields):
                missing.append(f"{where} interval incomplete or non-finite")
                test_ok.append(False)
                continue
            estimate = float(difference["estimate"])
            p_value, source = None, None
            draws = difference.get("draws")
            if draws is not None:
                arr = np.asarray(draws, dtype=np.float64)
                if arr.ndim == 1 and arr.size >= min_draws and np.all(np.isfinite(arr)):
                    p_value, source = bootstrap_p_value(arr, alternative), f"bootstrap_draws(B={arr.size})"
                else:
                    missing.append(f"{where} draws unusable (need >= {min_draws} finite draws)")
            elif "p_value_one_sided" in difference:
                p = difference.get("p_value_one_sided")
                if _finite_number(p) and 0.0 <= float(p) <= 1.0 and difference.get("p_value_alternative") == alternative:
                    p_value, source = float(p), "reported_one_sided_p_value"
                else:
                    missing.append(f"{where} p-value invalid or for another alternative")
            else:
                missing.append(f"{where} has neither resampling draws nor a one-sided p-value")
            if p_value is None:
                test_ok.append(False)
                detail["tests"][label] = {"estimate": estimate, "p_value": None, "source": None}
                continue
            direction = estimate < 0 if alternative == "less" else estimate > 0
            rejected = bool(p_value <= level and direction)
            detail["tests"][label] = {"estimate": estimate, "alternative": alternative, "p_value": p_value,
                                      "source": source, "level": level, "rejected": rejected}
            test_ok.append(rejected)
        detail["passed"] = bool(seed_ok) and all(test_ok) and len(test_ok) == len(CLAIM_V2_TESTS)
        gates.append(detail["passed"])
        out["slices"][name] = detail
    out["missing_evidence"] = missing
    if missing:
        out["verdict"] = "insufficient_evidence"
    elif all(gates):
        out["verdict"] = "supported"
    else:
        out["verdict"] = "not_supported"
    out["expression_adds_value"] = out["verdict"] == "supported"
    return out


def evaluate_claim_v2_file(path):
    path = Path(path)
    if not path.exists():
        result = strict_expression_claim_v2({})
        result["missing_evidence"].insert(0, f"report file not found: {path}")
        return result
    report = json.loads(path.read_text(encoding="utf-8"))
    original = copy.deepcopy(report)
    result = strict_expression_claim_v2(report)
    if report != original:
        raise AssertionError("strict_expression_claim_v2 mutated the report")
    return result


# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------
def _audit_report(warehouse=None, output_dir=None):
    return {"experiment_id": EXPERIMENT_ID,
            "superseded": SUPERSEDED_RESULTS,
            "dose_alignment": dose_alignment_audit(warehouse),
            "replicate_reconstruction": replicate_reconstruction(warehouse, output_dir=output_dir)}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    audit = sub.add_parser("audit", help="dose alignment + median replicate reconstruction (development rows)")
    audit.add_argument("--output-dir", default=str(ARTIFACT_ROOT))
    sub.add_parser("panel", help="positive-control panel (descriptive, development rows)")
    run = sub.add_parser("run", help="retained global cell-offset ridge comparison")
    run.add_argument("--n-boot", type=int, default=300)
    run.add_argument("--output-dir", default=str(ARTIFACT_ROOT))
    known = sub.add_parser("known-drug", help="drug-specific dose-conditioned models for the panel")
    known.add_argument("--n-boot", type=int, default=KNOWN_DRUG_RULES["n_boot"])
    known.add_argument("--output-dir", default=str(ARTIFACT_ROOT))
    claim = sub.add_parser("claim-v2", help="apply strict_expression_claim_v2 to an expression-contribution report")
    claim.add_argument("--report", default=str(ROOT / ".data-cache" / "expression-ablation" / "metrics.json"))
    args = parser.parse_args(argv)
    if args.command == "audit":
        payload = _audit_report(output_dir=args.output_dir)
        Path(args.output_dir).mkdir(parents=True, exist_ok=True)
        (Path(args.output_dir) / "audit.json").write_text(json.dumps(inet._jsonable(payload), indent=2),
                                                          encoding="utf-8")
    elif args.command == "panel":
        payload = positive_control_panel()
    elif args.command == "run":
        payload = run_diagnostic(n_boot=args.n_boot, output_dir=args.output_dir)
    elif args.command == "known-drug":
        payload = known_drug_test(n_boot=args.n_boot, output_dir=args.output_dir)
    else:
        payload = evaluate_claim_v2_file(args.report)
    print(json.dumps(inet._jsonable(payload), indent=2))


if __name__ == "__main__":
    main()
