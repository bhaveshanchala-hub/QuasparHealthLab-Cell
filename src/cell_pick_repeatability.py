#!/usr/bin/env python3
"""cell-pick-3: a repeatability-weighted RNA correction (the challenger).

Pre-registered in experiments/cell-pick-3/plan.json BEFORE fitting. On the
already-open PRISM HTS002 + DepMap development data, three predictors share the
same frozen 10-compound panels and the same 3-test budget on the held-out
val_donor cells:

  baseline (drug & dose)  pred = dose_median[code]            (FROZEN comparator)
  rna      (existing)     pred = dose_median[code] + contrib  (FROZEN comparator)
  challenger              pred = dose_median[code] + lambda[compound] * contrib

``contrib`` is the frozen cell-pick E2 correction learned from pretreatment RNA
(expr_pred - dose_pred, read from the frozen run -- NOT refit). The ONLY new
ingredient is ``lambda[compound]`` in [0, 1], a per-compound reliability (ICC(1))
estimated from agreement between TRAINING replicate wells; when a compound's
training measurements do not repeat, lambda -> 0 and the correction shrinks
toward zero (the prediction falls back to drug & dose). The challenger with
``lambda == 1`` is identical to the rna model -- that is the weighting-off
ablation, so (challenger - rna) isolates the contribution of repeatability.

Development evidence; research use only; not a treatment recommendation.
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cell_pick as cp  # noqa: E402

OUT = cp.ROOT / "experiments" / "cell-pick-3"
MIN_WELLS = 2                     # a cell needs this many finite replicate wells
MIN_CELLS_WITH_REPLICATES = 5     # a compound needs this many such cells to estimate ICC
METHODS3 = ("baseline", "rna", "challenger")


# --------------------------------------------------------------------------
# frozen held-out predictions / panels / donors
# --------------------------------------------------------------------------
def load_frozen(dose):
    run_dir = cp.OUT_DIR if dose == cp.DOSE_CODE else cp.OUT_DIR / f"dose-{dose}"
    with np.load(run_dir / "verify_predictions.npz") as vp:
        measured = {(int(a), int(b)): float(y) for a, b, y in zip(vp["cells"], vp["comps"], vp["measured"])}
        expr = {(int(a), int(b)): float(e) for a, b, e in zip(vp["cells"], vp["comps"], vp["expr_pred"])}
        dose_p = {(int(a), int(b)): float(d) for a, b, d in zip(vp["cells"], vp["comps"], vp["dose_pred"])}
    with np.load(run_dir / "scored.npz", allow_pickle=True) as sc:
        donor_of = {int(c): str(dn) for c, dn in zip(sc["cells"], sc["donor"])}
    panels = {int(k): [list(map(int, p)) for p in v]
              for k, v in json.loads((run_dir / "panels.json").read_text()).items()}
    return measured, expr, dose_p, donor_of, panels, run_dir


# --------------------------------------------------------------------------
# per-compound reliability (ICC(1)) from TRAINING replicate wells
# --------------------------------------------------------------------------
def _icc1(cell_well_lists):
    """One-way random-effects ICC(1) over cells, each a list of replicate wells.

    Returns (icc, n_cells) or (None, n_cells) when fewer than
    MIN_CELLS_WITH_REPLICATES cells carry >= MIN_WELLS finite wells."""
    groups = [np.asarray(w, dtype=np.float64) for w in cell_well_lists if len(w) >= MIN_WELLS]
    k = len(groups)
    if k < MIN_CELLS_WITH_REPLICATES:
        return None, k
    n_i = np.array([g.size for g in groups], dtype=np.float64)
    N = float(n_i.sum())
    means = np.array([g.mean() for g in groups])
    grand = float(np.concatenate(groups).mean())
    ss_w = float(sum(((g - g.mean()) ** 2).sum() for g in groups))
    ss_b = float((n_i * (means - grand) ** 2).sum())
    df_w, df_b = N - k, k - 1
    ms_w = ss_w / df_w if df_w > 0 else 0.0
    ms_b = ss_b / df_b if df_b > 0 else 0.0
    n0 = (N - (n_i ** 2).sum() / N) / df_b if df_b > 0 else 0.0
    sigma_a = max(0.0, (ms_b - ms_w) / n0) if n0 > 0 else 0.0
    denom = sigma_a + ms_w
    icc = (sigma_a / denom) if denom > 0 else 0.0
    return float(min(1.0, max(0.0, icc))), k


def training_replicate_wells(dose, cells, positions):
    """{position: {train cell index: sorted finite replicate wells}} for the given
    TRAINING cells at this dose, matched by the full key and accepted only when the
    reconstructed well-median equals the published collapsed training value."""
    import equation_benchmark as eb
    import donor_signal_diagnostic as dsd
    frame, _part, data, _masks, _exc = eb.load_data()
    comp_label = list(frame["compound_labels"])
    cell_label = list(frame["cell_labels"])

    sel = (data["codes"] == dose) & np.isfinite(data["responses"])
    code_um = defaultdict(list)
    collapsed = {}
    cset = set(int(c) for c in cells)
    pset = set(int(p) for p in positions)
    for p, d, c, y in zip(data["compound_index"][sel], data["doses"][sel],
                          data["cell_index"][sel], data["responses"][sel]):
        p = int(p)
        code_um[p].append(float(d))
        if int(c) in cset and p in pset:
            collapsed[(int(c), p)] = float(y)
    code_um = {p: float(np.median(v)) for p, v in code_um.items()}

    dev_depmap = {cell_label[c] for c in cells}
    dev_broad = {comp_label[p] for p in positions}
    treatments, cell_rows, _values = dsd._collapsed_hts002(
        dsd.prism_loader.DEFAULT_WAREHOUSE, dev_depmap, dev_broad)
    depmap_to_row = {dep: row for row, dep in cell_rows}
    rep_cols, _checks = dsd.read_replicate_treatments(dsd.REPLICATE_CACHE / dsd.REPLICATE_FILES[0]["name"])
    mapping, _match = dsd.match_collapsed_to_replicates(treatments, rep_cols)
    cols_by_broad = defaultdict(list)
    for column, _screen, _plate, broad, dose_txt in treatments:
        if column in mapping:
            cols_by_broad[broad].append((column, float(dose_txt)))
    needed = {w for col in mapping for w in mapping[col]["replicates"]}
    rep_rows, rep_names, rep_matrix, _rf = dsd.read_replicate_matrix(
        dsd.REPLICATE_CACHE / dsd.REPLICATE_FILES[1]["name"], needed, keep_rows=set(depmap_to_row.values()))
    rrow = {r: i for i, r in enumerate(rep_rows)}
    rcol = {c: i for i, c in enumerate(rep_names)}

    def wells(cell, pos):
        row = depmap_to_row.get(cell_label[cell])
        if row is None or row not in rrow:
            return []
        broad = comp_label[pos]
        target = collapsed.get((cell, pos))
        want_um = code_um.get(pos)
        best, best_gap = [], np.inf
        for column, dose_txt in cols_by_broad.get(broad, []):
            if want_um is not None and abs(dose_txt - want_um) > 1e-6 * max(1.0, want_um):
                continue
            vals = [rep_matrix[rrow[row], rcol[w]] for w in mapping[column]["replicates"] if w in rcol]
            vals = [float(v) for v in vals if np.isfinite(v)]
            if not vals:
                continue
            gap = abs(float(np.median(vals)) - target) if target is not None and np.isfinite(target) else 0.0
            if gap < best_gap:
                best, best_gap = sorted(vals), gap
        return best if best_gap <= 1e-5 else []

    out = defaultdict(dict)
    for pos in sorted(pset):
        for cell in cells:
            w = wells(int(cell), int(pos))
            if len(w) >= MIN_WELLS:
                out[int(pos)][int(cell)] = w
    return out, comp_label


def reliability_table(dose, train_cells, positions):
    """lambda[position] = ICC(1) from training replicate wells (0 when inestimable)."""
    wells_by_pos, comp_label = training_replicate_wells(dose, train_cells, positions)
    lam, detail = {}, {}
    for pos in positions:
        cell_wells = list(wells_by_pos.get(int(pos), {}).values())
        icc, k = _icc1(cell_wells)
        lam[int(pos)] = float(icc) if icc is not None else 0.0
        detail[int(pos)] = {"broad_id": comp_label[int(pos)], "icc": icc,
                            "lambda": lam[int(pos)], "n_train_cells_with_replicates": k,
                            "estimable": icc is not None}
    return lam, detail, comp_label


# --------------------------------------------------------------------------
# scoring the three methods on the frozen panels (same 3-pick budget)
# --------------------------------------------------------------------------
def score_three(panels, measured, preds):
    """preds[method][(cell,pos)] -> prediction. Returns cell_scores[method][cell]
    (mean over panels of the mean measured log2FC of the 3 picks), per-panel hit
    flags per method, and the per-panel picks for the change analysis."""
    cell_scores = {m: {} for m in METHODS3}
    hits = {m: 0 for m in METHODS3}
    n_panels = 0
    detail = []  # (cell, {method: {"picks":set, "score":float, "hit":bool}})
    for cell, cps in panels.items():
        acc = {m: [] for m in METHODS3}
        for panel in cps:
            n_panels += 1
            yv = np.array([measured[(cell, c)] for c in panel], dtype=np.float64)
            row = {}
            for m in METHODS3:
                pv = np.array([preds[m][(cell, c)] for c in panel], dtype=np.float64)
                idx = cp.pick_indices(pv)
                sc = float(yv[idx].mean())
                hit = bool(yv[idx].min() <= cp.ACTIVE_LOG2FC)
                acc[m].append(sc)
                hits[m] += int(hit)
                row[m] = {"picks": set(panel[i] for i in idx), "score": sc, "hit": hit}
            detail.append((cell, row))
        for m in METHODS3:
            cell_scores[m][cell] = float(np.mean(acc[m]))
    hit_frac = {m: hits[m] / n_panels for m in METHODS3}
    return cell_scores, hit_frac, n_panels, detail


def gained_lost(detail, a="challenger", b="rna"):
    """Per panel, did method a gain an active pick where b had none (gained) or
    lose one where b had it (lost), among panels where a and b picked differently."""
    gained = lost = changed = 0
    for _cell, row in detail:
        if row[a]["picks"] == row[b]["picks"]:
            continue
        changed += 1
        if row[a]["hit"] and not row[b]["hit"]:
            gained += 1
        elif row[b]["hit"] and not row[a]["hit"]:
            lost += 1
    return {"compared": f"{a} vs {b}", "n_panels_picks_differ": changed,
            "panels_gained_active_pick": gained, "panels_lost_active_pick": lost,
            "net": gained - lost}


def nested_lambda_stability(dose, train_cells, donor_of_train, positions, seed=cp.SEED):
    """Split the training donors into two halves, estimate lambda on each, and
    report their agreement on positions estimable in both halves (reliability is
    chosen only inside training folds; no eval data touches it)."""
    donors = sorted(set(donor_of_train.values()))
    rng = np.random.default_rng(seed)
    rng.shuffle(donors)
    half = set(donors[: len(donors) // 2])
    a_cells = [c for c in train_cells if donor_of_train[int(c)] in half]
    b_cells = [c for c in train_cells if donor_of_train[int(c)] not in half]
    lam_a, _da, _c = reliability_table(dose, a_cells, positions)
    lam_b, _db, _c2 = reliability_table(dose, b_cells, positions)
    both = [p for p in positions
            if _da[p]["estimable"] and _db[p]["estimable"]]
    if len(both) < 3:
        return {"n_positions_estimable_in_both_halves": len(both),
                "note": "too few positions estimable in both halves to correlate"}
    xa = np.array([lam_a[p] for p in both])
    xb = np.array([lam_b[p] for p in both])
    r = float(np.corrcoef(xa, xb)[0, 1]) if xa.std() > 0 and xb.std() > 0 else None
    med = float(np.median(np.concatenate([xa, xb])))
    concord = float(np.mean((xa >= med) == (xb >= med)))
    return {"n_positions_estimable_in_both_halves": len(both),
            "lambda_pearson_r_between_halves": r,
            "sign_concordance_above_median": concord,
            "mean_lambda_half_a": float(xa.mean()), "mean_lambda_half_b": float(xb.mean())}


# --------------------------------------------------------------------------
# driver
# --------------------------------------------------------------------------
def run(dose=2, n_boot=cp.N_BOOT, seed=cp.SEED, write=True):
    import equation_benchmark as eb
    frame, _part, data, masks, _exc = eb.load_data()
    donor_of_cell = list(frame["donor_groups"])
    comp_label = list(frame["compound_labels"])
    train_cells = sorted(int(c) for c in np.unique(data["cell_index"][np.flatnonzero(masks["train"])]))
    donor_of_train = {c: donor_of_cell[c] for c in train_cells}

    measured, expr, dose_p, donor_of_eval, panels, run_dir = load_frozen(dose)
    eval_cells = sorted(panels)
    positions = sorted({c for cell in eval_cells for pan in panels[cell] for c in pan})

    # leakage guard: no eval donor appears among the training cells used for lambda
    eval_donors = {donor_of_eval[c] for c in eval_cells}
    train_donors = {donor_of_train[c] for c in train_cells}
    assert not (eval_donors & train_donors), "eval donor leaked into training reliability"

    lam, lam_detail, _cl = reliability_table(dose, train_cells, positions)

    # three predictors on the held-out cells
    preds = {m: {} for m in METHODS3}
    for cell in eval_cells:
        for pos in {c for pan in panels[cell] for c in pan}:
            base = dose_p[(cell, pos)]
            contrib = expr[(cell, pos)] - base
            preds["baseline"][(cell, pos)] = base
            preds["rna"][(cell, pos)] = base + contrib            # == expr
            preds["challenger"][(cell, pos)] = base + lam[pos] * contrib

    cell_scores, hit_frac, n_panels, detail = score_three(panels, measured, preds)
    macro = {m: cp.donor_macro(cell_scores[m], donor_of_cell)[1] for m in METHODS3}
    comparisons = {
        "challenger_vs_baseline": ("challenger", "baseline"),
        "challenger_vs_rna": ("challenger", "rna"),
        "rna_vs_baseline": ("rna", "baseline"),
    }
    contrasts = cp.paired_bootstrap(cell_scores, donor_of_cell, comparisons, n_boot=n_boot, seed=seed)

    # abstention is a My-case property; benchmark panels are all-eligible
    n_abstained = sum(1 for cell in eval_cells for pan in panels[cell]
                      if sum(1 for c in pan if (cell, c) in measured) < cp.PICKS)

    lam_vals = np.array([lam[p] for p in positions])
    estimable = [p for p in positions if lam_detail[p]["estimable"]]
    repeat = contrasts["challenger_vs_rna"]
    beats_base = contrasts["challenger_vs_baseline"]
    decision = {
        "repeatability_helps": bool(repeat["below_zero"] and abs(repeat["estimate"]) >= 0.02),
        "challenger_beats_baseline": bool(beats_base["below_zero"]),
        "repeatability_contribution_estimate": repeat["estimate"],
        "mcid_log2fc": 0.02,
        "verdict": None,
    }
    if decision["repeatability_helps"]:
        decision["verdict"] = "repeatability gives a worthwhile, statistically clear improvement over the RNA model"
    elif repeat["below_zero"]:
        decision["verdict"] = ("repeatability helps directionally but below the 0.02 MCID: no worthwhile benefit "
                               "distinguishable from replicate noise (inconclusive = completed)")
    else:
        decision["verdict"] = ("repeatability does not give a statistically clear improvement over the RNA model "
                               "on development data (inconclusive = completed)")

    out = {
        "experiment_id": "qhl-cell-pick-3",
        "what": "repeatability-weighted RNA correction vs drug-and-dose and the existing RNA model",
        "research_use_only": "development data (PRISM HTS002 + DepMap); not a treatment recommendation",
        "role": "development result; production default unchanged pending independent evidence",
        "dose_code": dose,
        "n_train_donor_groups": len(train_donors),
        "n_eval_donor_groups": len(eval_donors),
        "n_eval_cells": len(eval_cells),
        "n_panels": n_panels,
        "n_compounds": len(positions),
        "n_compounds_lambda_estimable": len(estimable),
        "n_compounds_lambda_zero_weak_evidence": int(sum(1 for p in positions if not lam_detail[p]["estimable"])),
        "lambda_summary": {"mean": float(lam_vals.mean()), "median": float(np.median(lam_vals)),
                           "min": float(lam_vals.min()), "max": float(lam_vals.max()),
                           "p25": float(np.percentile(lam_vals, 25)), "p75": float(np.percentile(lam_vals, 75))},
        "mean_measured_log2fc_of_3_picks": macro,
        "active_pick_fraction": hit_frac,
        "gained_lost_active_pick_challenger_vs_rna": gained_lost(detail, "challenger", "rna"),
        "gained_lost_active_pick_challenger_vs_baseline": gained_lost(detail, "challenger", "baseline"),
        "contrasts_donor_bootstrap_95": contrasts,
        "n_abstained_panels": n_abstained,
        "abstention_note": ("benchmark panels are all-eligible so there are no abstentions here; the My-case "
                            "path abstains rather than fill a shortlist with unsupported compounds"),
        "nested_lambda_stability": nested_lambda_stability(dose, train_cells, donor_of_train, positions, seed),
        "decision": decision,
        "primary_metric": "donor-macro mean measured log2FC of the 3 picks (lower = stronger kill)",
    }
    if write:
        OUT.mkdir(parents=True, exist_ok=True)
        (OUT / f"result-dose{dose}.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
        # committable lambda table (aggregate per-compound reliabilities) for reproduction
        lam_table = {"experiment_id": "qhl-cell-pick-3", "dose_code": dose,
                     "estimator": "one-way random-effects ICC(1) from training replicate wells",
                     "min_wells": MIN_WELLS, "min_cells_with_replicates": MIN_CELLS_WITH_REPLICATES,
                     "lambda_by_broad_id": {comp_label[p]: lam[p] for p in positions},
                     "detail_by_broad_id": {comp_label[p]: lam_detail[p] for p in positions}}
        (OUT / f"lambda-table-dose{dose}.json").write_text(json.dumps(lam_table, indent=2), encoding="utf-8")
        # challenger picks per panel for the fresh-process reproduction check
        picks = {}
        for cell in eval_cells:
            rows = []
            for pan in panels[cell]:
                pv = np.array([preds["challenger"][(cell, c)] for c in pan], dtype=np.float64)
                rows.append([int(pan[i]) for i in cp.pick_indices(pv)])
            picks[str(cell)] = rows
        (OUT / f"challenger-picks-dose{dose}.json").write_text(json.dumps(picks), encoding="utf-8")
    return out


def replicate_rescore(dose=2, n_boot=cp.N_BOOT, seed=cp.SEED):
    """Keep each method's frozen picks and rescore their mean-of-3 on two disjoint
    replicate wells from the PRISM replicate-level release. lambda is read from the
    committed table (not recomputed). Reports coverage (panels with every pick of
    all three methods measured on >= 2 wells) and whether any pairwise advantage
    repeats across the two independent draws."""
    import equation_benchmark as eb
    import donor_signal_diagnostic as dsd
    ok, files = dsd.verify_replicate_files(check_md5=False)
    if not ok:
        return {"available": False, "files": files}
    lam_table = json.loads((OUT / f"lambda-table-dose{dose}.json").read_text())
    lam_by_broad = lam_table["lambda_by_broad_id"]

    frame, _part, data, _masks, _exc = eb.load_data()
    comp_label = list(frame["compound_labels"])
    cell_label = list(frame["cell_labels"])
    measured, expr, dose_p, donor_of_eval, panels, _rd = load_frozen(dose)
    cells = sorted(panels)
    positions = sorted({c for cell in cells for pan in panels[cell] for c in pan})
    lam = {p: float(lam_by_broad.get(comp_label[p], 0.0)) for p in positions}

    # method predictions on eval cells
    preds = {m: {} for m in METHODS3}
    for cell in cells:
        for pos in {c for pan in panels[cell] for c in pan}:
            base = dose_p[(cell, pos)]
            contrib = expr[(cell, pos)] - base
            preds["baseline"][(cell, pos)] = base
            preds["rna"][(cell, pos)] = base + contrib
            preds["challenger"][(cell, pos)] = base + lam[pos] * contrib

    # eval replicate wells (same matching rule as scrutiny)
    sel = (data["codes"] == dose) & np.isfinite(data["responses"])
    code_um = defaultdict(list)
    for p, d in zip(data["compound_index"][sel], data["doses"][sel]):
        code_um[int(p)].append(float(d))
    code_um = {p: float(np.median(v)) for p, v in code_um.items()}
    dev_depmap = {cell_label[c] for c in cells}
    dev_broad = {comp_label[p] for p in positions}
    treatments, cell_rows, _values = dsd._collapsed_hts002(
        dsd.prism_loader.DEFAULT_WAREHOUSE, dev_depmap, dev_broad)
    depmap_to_row = {dep: row for row, dep in cell_rows}
    rep_cols, _checks = dsd.read_replicate_treatments(dsd.REPLICATE_CACHE / dsd.REPLICATE_FILES[0]["name"])
    mapping, _match = dsd.match_collapsed_to_replicates(treatments, rep_cols)
    cols_by_broad = defaultdict(list)
    for column, _screen, _plate, broad, dose_txt in treatments:
        if column in mapping:
            cols_by_broad[broad].append((column, float(dose_txt)))
    needed = {w for col in mapping for w in mapping[col]["replicates"]}
    rep_rows, rep_names, rep_matrix, _rf = dsd.read_replicate_matrix(
        dsd.REPLICATE_CACHE / dsd.REPLICATE_FILES[1]["name"], needed, keep_rows=set(depmap_to_row.values()))
    rrow = {r: i for i, r in enumerate(rep_rows)}
    rcol = {c: i for i, c in enumerate(rep_names)}

    def wells(cell, pos):
        row = depmap_to_row.get(cell_label[cell])
        if row is None or row not in rrow:
            return []
        broad = comp_label[pos]
        target = measured.get((cell, pos))
        want_um = code_um.get(pos)
        best, best_gap = [], np.inf
        for column, dose_txt in cols_by_broad.get(broad, []):
            if want_um is not None and abs(dose_txt - want_um) > 1e-6 * max(1.0, want_um):
                continue
            vals = [rep_matrix[rrow[row], rcol[w]] for w in mapping[column]["replicates"] if w in rcol]
            vals = [float(v) for v in vals if np.isfinite(v)]
            if not vals:
                continue
            gap = abs(float(np.median(vals)) - target) if target is not None and np.isfinite(target) else 0.0
            if gap < best_gap:
                best, best_gap = sorted(vals), gap
        return best if best_gap <= 1e-5 else []

    wcache = {}
    def W(cell, pos):
        if (cell, pos) not in wcache:
            wcache[(cell, pos)] = wells(cell, pos)
        return wcache[(cell, pos)]

    picks = {m: {} for m in METHODS3}
    for cell in cells:
        for j, pan in enumerate(panels[cell]):
            for m in METHODS3:
                pv = np.array([preds[m][(cell, c)] for c in pan], dtype=np.float64)
                picks[m][(cell, j)] = [pan[i] for i in cp.pick_indices(pv)]

    def macro_on_draw(method, r):
        by = defaultdict(list)
        for cell in cells:
            vals = []
            for j, _pan in enumerate(panels[cell]):
                we = [W(cell, c) for c in picks[method][(cell, j)]]
                if any(len(w) <= r for w in we):
                    continue
                vals.append(float(np.mean([w[r] for w in we])))
            if vals:
                by[donor_of_eval[cell]].append(float(np.mean(vals)))
        return by

    def contrast_on_draw(a, b, r):
        ba, bb = macro_on_draw(a, r), macro_on_draw(b, r)
        donors = sorted(set(ba) & set(bb))
        if not donors:
            return None
        diff = np.array([np.mean(ba[d]) - np.mean(bb[d]) for d in donors])
        rng = np.random.default_rng(seed)
        draws = np.array([float(diff[rng.integers(0, len(donors), len(donors))].mean()) for _ in range(int(n_boot))])
        return {"estimate": float(diff.mean()),
                "interval_95": [float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))],
                "below_zero": bool(np.percentile(draws, 97.5) < 0.0), "n_donor_groups": len(donors)}

    # coverage: every pick of all three methods measured on >= 2 wells
    n_panels = n_sufficient = 0
    for cell in cells:
        for j, _pan in enumerate(panels[cell]):
            n_panels += 1
            allp = {c for m in METHODS3 for c in picks[m][(cell, j)]}
            if allp and min(len(W(cell, c)) for c in allp) >= 2:
                n_sufficient += 1

    pairs = {"challenger_vs_rna": ("challenger", "rna"),
             "challenger_vs_baseline": ("challenger", "baseline"),
             "rna_vs_baseline": ("rna", "baseline")}
    out = {"available": True, "dose_code": dose,
           "source": "PRISM 19Q4 secondary replicate-level release (Figshare 9393293 v4)",
           "n_panels": n_panels, "n_panels_sufficient_repeats": n_sufficient,
           "coverage_fraction": (n_sufficient / n_panels) if n_panels else None,
           "draws": {}}
    for name, (a, b) in pairs.items():
        out["draws"][name] = {"draw_1": contrast_on_draw(a, b, 0), "draw_2": contrast_on_draw(a, b, 1)}
    (OUT / f"replicate-rescore-dose{dose}.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def active_learning_replay(dose=2, n_boot=cp.N_BOOT, seed=cp.SEED):
    """Retrospective one-reveal active learning at budget 3 per panel.

    All ten panel compounds have a stored measured value, so the replay is
    well-defined. Every arm spends the SAME 3 measurements and shares the SAME
    first pick (the rna top-1); they differ only in how the remaining two are
    chosen, so any difference is attributable to using the first result:
      A STATIC (rna)      : the remaining two are the rna next-2 (ignore reveal).
      B ADAPTIVE (model)  : REVEAL the first pick's measured value and test whether
                            the model's predicted direction was right for this cell
                            -- sign(contrib_1) == sign(measured_1 - base_1). If the
                            correction pointed the right way, trust rna for the
                            remaining two; if it pointed the wrong way, distrust the
                            RNA correction and fall back to drug-and-dose. A bounded,
                            interpretable one-observation reliability gate.
      C SIMPLE-ADAPTIVE   : the remaining two are the drug-and-dose next-2 (same
                            budget and the same revealed value, but never using the
                            RNA correction for the tail).
    Question: does seeing the first result improve the remaining two choices, i.e.
    does B beat A (and the simple C)? Metric: donor-macro mean-of-3 measured."""
    import equation_benchmark as eb
    frame, _part, data, masks, _exc = eb.load_data()
    donor_of_cell = list(frame["donor_groups"])
    measured, expr, dose_p, donor_of_eval, panels, _rd = load_frozen(dose)
    cells = sorted(panels)

    def tail_two(order_key, first, panel):
        """indices of the two strongest by order_key excluding `first`, in panel order."""
        idx = [i for i in cp.pick_indices(np.where(np.arange(len(panel)) == first, np.inf, order_key))][:2]
        return idx

    A, B, C = {}, {}, {}
    n_panels = n_B_eq_static = n_B_eq_simple = n_gate_trust = 0
    for cell in cells:
        aa, bb, cc = [], [], []
        for pan in panels[cell]:
            n_panels += 1
            base = np.array([dose_p[(cell, c)] for c in pan], dtype=np.float64)
            contrib = np.array([expr[(cell, c)] - dose_p[(cell, c)] for c in pan], dtype=np.float64)
            y = np.array([measured[(cell, c)] for c in pan], dtype=np.float64)
            rna = base + contrib
            p1 = int(cp.pick_indices(rna)[0])            # shared first pick
            a_tail = tail_two(rna, p1, pan)
            c_tail = tail_two(base, p1, pan)
            # one-observation reliability gate: did the correction point the right way?
            trust = (np.sign(contrib[p1]) == np.sign(y[p1] - base[p1])) and abs(contrib[p1]) > 0
            n_gate_trust += int(bool(trust))
            b_tail = a_tail if trust else c_tail
            aa.append(float(y[[p1] + a_tail].mean()))
            bb.append(float(y[[p1] + b_tail].mean()))
            cc.append(float(y[[p1] + c_tail].mean()))
            n_B_eq_static += int(set(b_tail) == set(a_tail))
            n_B_eq_simple += int(set(b_tail) == set(c_tail))
        A[cell], B[cell], C[cell] = float(np.mean(aa)), float(np.mean(bb)), float(np.mean(cc))

    cell_scores = {"static_rna": A, "adaptive_model": B, "simple_adaptive_baseline": C}
    macro = {m: cp.donor_macro(cell_scores[m], donor_of_cell)[1] for m in cell_scores}
    comparisons = {"adaptive_minus_static": ("adaptive_model", "static_rna"),
                   "adaptive_minus_simple": ("adaptive_model", "simple_adaptive_baseline"),
                   "static_minus_simple": ("static_rna", "simple_adaptive_baseline")}
    contrasts = cp.paired_bootstrap(cell_scores, donor_of_cell, comparisons, n_boot=n_boot, seed=seed)
    seeing_helps = bool(contrasts["adaptive_minus_static"]["below_zero"]
                        and abs(contrasts["adaptive_minus_static"]["estimate"]) >= 0.02)
    out = {"what": "one-reveal active-learning replay at budget 3 (retrospective, development)",
           "research_use_only": "development data; not a treatment recommendation",
           "dose_code": dose, "n_panels": n_panels,
           "n_panels_gate_trusted_rna": n_gate_trust,
           "n_panels_adaptive_tail_equals_static": n_B_eq_static,
           "n_panels_adaptive_tail_equals_simple": n_B_eq_simple,
           "mean_measured_log2fc_of_3_picks": macro,
           "contrasts_donor_bootstrap_95": contrasts,
           "seeing_first_result_helps": seeing_helps,
           "verdict": ("seeing the first result improves the remaining two choices by a worthwhile, "
                       "statistically clear margin" if seeing_helps else
                       "seeing the first result does NOT improve the remaining two choices beyond noise "
                       "(inconclusive = completed)")}
    (OUT / f"active-learning-dose{dose}.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="cell-pick-3 repeatability-weighted challenger")
    ap.add_argument("--dose-code", type=int, default=2)
    ap.add_argument("--n-boot", type=int, default=cp.N_BOOT)
    ap.add_argument("--rescore", action="store_true", help="rescore frozen picks on replicate wells")
    ap.add_argument("--replay", action="store_true", help="one-reveal active-learning replay")
    args = ap.parse_args(argv)
    if args.rescore:
        print(json.dumps(replicate_rescore(args.dose_code, n_boot=args.n_boot), indent=2))
        return 0
    if args.replay:
        print(json.dumps(active_learning_replay(args.dose_code, n_boot=args.n_boot), indent=2))
        return 0
    out = run(args.dose_code, n_boot=args.n_boot)
    print(json.dumps({k: out[k] for k in (
        "dose_code", "mean_measured_log2fc_of_3_picks", "active_pick_fraction",
        "contrasts_donor_bootstrap_95", "lambda_summary", "n_compounds_lambda_estimable",
        "nested_lambda_stability", "decision")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
