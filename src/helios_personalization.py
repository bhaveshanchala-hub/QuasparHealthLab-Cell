"""helios-personalization-1 — when is personalization possible, and is it reproducible?

Computes the §3 question registered in experiments/helios-personalization-1/plan.json, on the opened
Tahoe-100M development cache (git-ignored). Nothing here is fitted; it reads frozen measured effects and the
committed model predictions and counts. Two analyses, both using the same registered reproducibility gate:

  A. cross-line winner change (measured data only): for the same gene, dose and an outcome-blind candidate
     panel, how often does the measured winning compound change across cell lines, and how often does that
     change survive the gate that independent repeat wells (plates) would agree it is real?

  B. does the cell profile help choose better (on the reproducible subset): on the committed ten-to-three
     panels, gated to reproducible winners, compare the frozen cell-blind model (candidate_only), the
     reorder-capable cell-aware model (cell_interaction) and the strongest simple training-data baseline
     (per-compound training-mean effect), by strict / tie-aware / effect-lost / abstention, cluster-
     bootstrapped over cell lines, familiar vs unfamiliar chemistry split by the panel's leave-out category.

Only aggregates are written to experiments/; per-condition effects and winner lists stay under .data-cache.
"""
from __future__ import annotations

import json
from collections import OrderedDict, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
S1 = ROOT / ".data-cache" / "helios-shortlist-1"
S2 = ROOT / ".data-cache" / "helios-shortlist-2"
EXP = ROOT / "experiments" / "helios-personalization-1"
PLAN = EXP / "plan.json"


def _plan():
    return json.loads(PLAN.read_text())


def available():
    return (S1 / "rows.npz").exists() and (S1 / "predictions.npz").exists() and (S2 / "predictions.npz").exists()


# --------------------------------------------------------------------------- measured condition means + noise

def _condition_means(rows):
    """Mean measured effect per (line, drug, dose) condition over its usable plate rows, plus the per-gene
    replicate SD calibrated on conditions with >=2 plates (the independent-well scale a winner must beat)."""
    line, drug, dose = rows["t_line"], rows["t_drug"], rows["t_dose"]
    eff, ok = rows["t_effect"], rows["t_ok"].astype(bool)
    n_g = eff.shape[1]
    keys = list(zip(line.tolist(), drug.tolist(), [float(x) for x in dose.tolist()]))
    cond_index = {}
    cidx = np.empty(len(keys), dtype=np.int64)
    rows_by_cond = defaultdict(list)
    for i, k in enumerate(keys):
        j = cond_index.get(k)
        if j is None:
            j = cond_index[k] = len(cond_index)
        cidx[i] = j
        rows_by_cond[j].append(i)
    n_c = len(cond_index)
    csum = np.zeros((n_c, n_g), dtype=np.float64)
    ccnt = np.zeros((n_c, n_g), dtype=np.float64)
    np.add.at(csum, cidx, np.where(ok, eff, 0.0))
    np.add.at(ccnt, cidx, ok.astype(np.float64))
    with np.errstate(invalid="ignore", divide="ignore"):
        cmean = np.where(ccnt > 0, csum / ccnt, np.nan)
    # per-gene replicate SD from conditions with >=2 plates
    sd_cols = [[] for _ in range(n_g)]
    n_multi = 0
    for j, rlist in rows_by_cond.items():
        if len(rlist) < 2:
            continue
        n_multi += 1
        sub = eff[rlist]                      # (plates, genes)
        subok = ok[rlist]
        cnt = subok.sum(0)
        good = cnt >= 2
        if not good.any():
            continue
        m = np.where(subok, sub, np.nan)
        with np.errstate(invalid="ignore"):
            sd = np.nanstd(m, axis=0, ddof=1)
        for g in np.where(good)[0]:
            if np.isfinite(sd[g]):
                sd_cols[g].append(sd[g])
    s_g = np.array([np.median(v) if v else np.nan for v in sd_cols])
    # fill any gene with no replicate estimate by the global median
    glob = np.nanmedian(s_g)
    s_g = np.where(np.isfinite(s_g), s_g, glob)
    info = {"n_conditions": n_c, "n_multi_plate_conditions": n_multi,
            "replicate_sd_median_over_genes": float(np.nanmedian(s_g)),
            "s_g_global_fill": float(glob)}
    return cond_index, cmean, ccnt, s_g, info


# --------------------------------------------------------------------------- A. cross-line winner change

def cross_line(rows, cond_index, cmean, ccnt, s_g, const):
    direction = const["DIRECTION_PRIMARY"]
    sign = -1.0 if direction == "decrease" else 1.0
    panel_n, z_rep, min_lines = const["PANEL"], const["Z_REP"], const["MIN_LINES"]
    bench = rows["bench_symbols"]
    # compound -> {dose -> {line -> cond_row}}
    by = defaultdict(lambda: defaultdict(dict))
    for (line, drug, dose), j in cond_index.items():
        by[drug][dose][line] = j
    doses = sorted({d for drug in by for d in by[drug]})
    out_rows = []
    per_dose = OrderedDict()
    for dose in doses:
        # compounds measured in >= min_lines lines at this dose
        comps = sorted([c for c in by if dose in by[c] and len(by[c][dose]) >= min_lines])
        n_panels = len(comps) // panel_n
        dose_stat = {"compounds_eligible": len(comps), "panels": n_panels,
                     "panel_gene_units": 0, "reproducible_units": 0,
                     "winner_changes": 0, "reproducible_changes": 0}
        for p in range(n_panels):
            panel = comps[p * panel_n:(p + 1) * panel_n]
            # lines measured for all panel compounds at this dose
            linesets = [set(by[c][dose]) for c in panel]
            common = set.intersection(*linesets)
            if len(common) < 2:
                continue
            common = sorted(common)
            # effect matrix (lines x compounds x genes) via condition means; eligibility needs usable gene
            rowsidx = {c: {ln: by[c][dose][ln] for ln in common} for c in panel}
            for g in range(len(bench)):
                # gather per line the panel effects for gene g
                eff = np.full((len(common), panel_n), np.nan)
                for ci, c in enumerate(panel):
                    for li, ln in enumerate(common):
                        j = rowsidx[c][ln]
                        if ccnt[j, g] > 0:
                            eff[li, ci] = cmean[j, g]
                good_line = ~np.isnan(eff).any(axis=1)
                if good_line.sum() < 2:
                    continue
                dose_stat["panel_gene_units"] += 1
                se = sign * eff
                winners, reprod = [], []
                for li in range(len(common)):
                    if not good_line[li]:
                        continue
                    order = np.argsort(-se[li])
                    w, r = order[0], order[1]
                    margin = se[li, w] - se[li, r]
                    winners.append(int(w))
                    reprod.append(margin >= z_rep * s_g[g])
                wins_rep = [w for w, rp in zip(winners, reprod) if rp]
                if len(set(winners)) >= 2:
                    dose_stat["winner_changes"] += 1
                if any(reprod):
                    dose_stat["reproducible_units"] += 1
                if len(set(wins_rep)) >= 2:
                    dose_stat["reproducible_changes"] += 1
        per_dose[str(dose)] = dose_stat
    return per_dose


# ------------------------------------------------------ A'. repeat-plate check (direct, model-free agreement)

def _plate_split(idxs, plate):
    """Split a condition's measured rows into two independent plate groups A and B (first vs second half of
    its distinct plates). Returns (rowsA, rowsB) or None when the condition has <2 plates."""
    pls = sorted(set(plate[i] for i in idxs))
    if len(pls) < 2:
        return None
    half = len(pls) // 2 or 1
    Aset, Bset = set(pls[:half]), set(pls[half:])
    rowsA = [i for i in idxs if plate[i] in Aset]
    rowsB = [i for i in idxs if plate[i] in Bset]
    return rowsA, rowsB


def repeat_plate(rows, const, gene_stride=1):
    """The registered per-plate agreement check (plan.md §5), done directly on independent repeat plates with
    NO noise model. For a (line, dose), split each condition's plates into two independent halves A and B and
    take the mean effect of each half. Cut outcome-blind ten-candidate panels from the compounds that have
    >=2 plates in >= MIN_LINES lines (sorted lexicographically, consecutive tens). For each eligible
    (line, panel, gene):
      * winner_A, winner_B = strongest signed effect on split A, on split B;
      * 'agree' when winner_A == winner_B (same cell, independent plates pick the same winner);
    and for each pair of eligible lines on the same panel+gene:
      * the full-data winner (both halves pooled) 'changes' when it differs between the two lines;
      * that change 'repeats' when the winners differ on BOTH independent splits (not a one-plate artifact).
    The same-cell disagreement rate (1 - agreement) is the plate-noise floor the cross-line change-repeat
    rate must beat to be read as real personalization."""
    direction = const["DIRECTION_PRIMARY"]
    sign = -1.0 if direction == "decrease" else 1.0
    panel_n, min_lines = const["PANEL"], const["MIN_LINES"]
    line, drug, dose = rows["t_line"], rows["t_drug"], rows["t_dose"]
    eff, ok, plate = rows["t_effect"], rows["t_ok"].astype(bool), rows["t_plate"]
    n_g = eff.shape[1]
    by_cond = defaultdict(list)
    for i in range(len(line)):
        by_cond[(line[i], drug[i], float(dose[i]))].append(i)

    # per-condition independent half-means (A, B), kept only where the condition has >=2 plates
    halfmean = {}       # (line,drug,dose) -> (mA, cA, mB, cB)
    for k, idxs in by_cond.items():
        sp = _plate_split(idxs, plate)
        if sp is None:
            continue
        rowsA, rowsB = sp

        def _mean(rl):
            e, o = eff[rl], ok[rl]
            cnt = o.sum(0)
            m = np.where(cnt > 0, np.where(o, e, 0.0).sum(0) / np.maximum(cnt, 1), np.nan)
            return m, cnt
        mA, cA = _mean(rowsA)
        mB, cB = _mean(rowsB)
        halfmean[k] = (mA, cA, mB, cB)

    doses = sorted({d for (_l, _d, d) in halfmean})
    per_dose = OrderedDict()
    tot = {"panel_gene_line_units": 0, "winner_agree": 0, "line_pairs_changed": 0,
           "line_pairs_change_repeat": 0, "panels": 0}
    for dose in doses:
        drug_lines = defaultdict(set)
        for (l, d, dd) in halfmean:
            if dd == dose:
                drug_lines[d].add(l)
        univ = sorted([d for d, ls in drug_lines.items() if len(ls) >= min_lines])
        n_panels = len(univ) // panel_n
        ds = {"repeat_eligible_compounds": len(univ), "panels": n_panels,
              "panel_gene_line_units": 0, "winner_agree": 0,
              "line_pairs_changed": 0, "line_pairs_change_repeat": 0}
        genes = np.arange(0, n_g, gene_stride)
        for p in range(n_panels):
            panel = univ[p * panel_n:(p + 1) * panel_n]
            common = sorted(set.intersection(*[drug_lines[c] for c in panel]))
            if len(common) < 2:
                continue
            L, P, G = len(common), panel_n, len(genes)
            # gather half-means and usability for this panel: arrays [L, P, G] (only L*P python iterations)
            A = np.empty((L, P, G)); B = np.empty((L, P, G))
            valid = np.empty((L, P, G), dtype=bool)
            for li, ln in enumerate(common):
                for ci, c in enumerate(panel):
                    mA, cA, mB, cB = halfmean[(ln, c, dose)]
                    A[li, ci] = mA[genes]; B[li, ci] = mB[genes]
                    valid[li, ci] = (cA[genes] > 0) & (cB[genes] > 0)
            elig = valid.all(axis=1)                             # [L, G] — all 10 compounds usable
            wA = np.argmax(sign * A, axis=1)                     # [L, G]
            wB = np.argmax(sign * B, axis=1)
            wF = np.argmax(sign * (A + B) / 2.0, axis=1)
            ds["panel_gene_line_units"] += int(elig.sum())
            ds["winner_agree"] += int(((wA == wB) & elig).sum())
            # cross-line winner change, per gene, over that gene's eligible lines
            for gi in range(G):
                lo = np.where(elig[:, gi])[0]
                if lo.size < 2:
                    continue
                wf, wa, wb = wF[lo, gi], wA[lo, gi], wB[lo, gi]
                iu = np.triu_indices(lo.size, 1)
                dF = (wf[:, None] != wf[None, :])[iu]
                dA = (wa[:, None] != wa[None, :])[iu]
                dB = (wb[:, None] != wb[None, :])[iu]
                ds["line_pairs_changed"] += int(dF.sum())
                ds["line_pairs_change_repeat"] += int((dF & dA & dB).sum())
        u = ds["panel_gene_line_units"]
        ds["winner_agreement_rate"] = (ds["winner_agree"] / u) if u else None
        ds["same_cell_disagreement_rate"] = (1 - ds["winner_agree"] / u) if u else None
        lp = ds["line_pairs_changed"]
        ds["cross_line_change_repeat_rate"] = (ds["line_pairs_change_repeat"] / lp) if lp else None
        per_dose[str(dose)] = ds
        for key in ("panels", "panel_gene_line_units", "winner_agree",
                    "line_pairs_changed", "line_pairs_change_repeat"):
            tot[key] += ds[key]
    u = tot["panel_gene_line_units"]
    lp = tot["line_pairs_changed"]
    overall = OrderedDict([
        ("complete_repeat_plate_panels", tot["panels"]),
        ("panel_gene_line_units", u),
        ("winner_agreement_rate", (tot["winner_agree"] / u) if u else None),
        ("same_cell_disagreement_rate", (1 - tot["winner_agree"] / u) if u else None),
        ("line_pairs_changed", lp),
        ("cross_line_change_repeat_rate", (tot["line_pairs_change_repeat"] / lp) if lp else None)])
    return OrderedDict([
        ("method", "independent plate-split winners; no noise model; outcome-blind panels on the >=2-plate subset"),
        ("plate_depth_note", "most replicated conditions have exactly 2 plates, so each split half is a single "
                             "plate — the noisiest honest independent estimate"),
        ("per_dose", per_dose), ("overall", overall)])


# --------------------------------------------------------------------------- B. does the cell profile help

def _topk_hits(pred, measured, ok, sign, s_g_panel, picks, z_rep):
    """Given per-compound predictions and measured effects for one (panel,gene,line), return strict hit,
    tie-aware hit, effect lost vs best, and whether the method abstains (nothing beats zero by the margin)."""
    valid = ok & np.isfinite(pred) & np.isfinite(measured)
    if valid.sum() < 2:
        return None
    sm = sign * measured
    sp = sign * pred
    sm = np.where(valid, sm, -np.inf)
    sp = np.where(valid, sp, -np.inf)
    best = int(np.argmax(sm))
    best_val = sm[best]
    runner = np.sort(sm[np.isfinite(sm)])[::-1]
    margin = best_val - (runner[1] if runner.size > 1 else -np.inf)
    reproducible = margin >= z_rep * s_g_panel
    top = np.argsort(-sp)[:picks]
    tied = set(np.where(sm >= best_val - z_rep * s_g_panel)[0].tolist())
    strict = best in set(top.tolist())
    tie = bool(tied & set(top.tolist()))
    eff_lost = float(best_val - max(sm[t] for t in top))
    # abstain: method's best pick does not beat zero change by the margin
    abstain = sp[top[0]] < z_rep * s_g_panel
    return {"reproducible": bool(reproducible), "strict": bool(strict), "tie": bool(tie),
            "eff_lost": eff_lost, "abstain": bool(abstain), "line_best": best}


def method_comparison(rows, preds1, preds2, s_g, const, gene_stride=1):
    direction = const["DIRECTION_PRIMARY"]
    sign = -1.0 if direction == "decrease" else 1.0
    picks, z_rep = const["PICKS"], const["Z_REP"]
    panel = preds1["panel"]; line = preds1["line"]; cat = preds1["category"]; comps = preds1["compounds"]
    co = preds1["pred_candidate_only"]; ca2 = preds2["pred_cell_interaction"]
    p_eff = rows["p_effect"]; p_ok = rows["p_ok"].astype(bool)
    n_panel, n_g, n_c = co.shape
    bench = rows["bench_symbols"]
    # per-compound training-mean baseline: mean measured effect per (drug,dose,gene) over all lines
    base = _baseline_means(rows)
    dose_arr = preds1["dose"]
    methods = ["candidate_only", "cell_interaction", "baseline"]
    agg = {m: defaultdict(lambda: defaultdict(list)) for m in methods}  # regime -> metric -> per-line values
    counts = {"reproducible_units": 0, "units": 0}
    genes = range(0, n_g, gene_stride)
    for i in range(n_panel):
        ln = line[i]; regime = _regime(cat[i]); dose = float(dose_arr[i])
        base_g = base.get((tuple(comps[i].tolist()), dose))
        for g in genes:
            meas = p_eff[i * n_c:(i + 1) * n_c, g]
            ok = p_ok[i * n_c:(i + 1) * n_c, g]
            res = _topk_hits(co[i, g], meas, ok, sign, s_g[g], picks, z_rep)
            if res is None:
                continue
            counts["units"] += 1
            if not res["reproducible"]:
                continue
            counts["reproducible_units"] += 1
            # candidate_only
            for m, pred in (("candidate_only", co[i, g]), ("cell_interaction", ca2[i, g]),
                            ("baseline", base_g[:, g] if base_g is not None else None)):
                if pred is None:
                    continue
                r = _topk_hits(pred, meas, ok, sign, s_g[g], picks, z_rep)
                if r is None:
                    continue
                for reg in ("all", regime):
                    agg[m][reg]["strict"].append((ln, 1.0 if r["strict"] else 0.0))
                    agg[m][reg]["tie"].append((ln, 1.0 if r["tie"] else 0.0))
                    agg[m][reg]["eff_lost"].append((ln, r["eff_lost"]))
                    agg[m][reg]["abstain"].append((ln, 1.0 if r["abstain"] else 0.0))
    return _summarize(agg, counts, const)


def registered_improvement(rows, preds1, preds2, s_g, const, gene_stride=1):
    """Step 8: one hypothesis from the measured failure. The cell-aware model does not beat the cell-blind
    one on reproducible winners, yet the winner reproducibly changes across lines — so the cell signal is
    real but under-used. Hypothesis (registered): a fixed scalar blend p = (1-L)*candidate_only +
    L*cell_interaction, with L fit on a development half of the cell lines, improves reproducible-winner
    recovery on the held-out half. Fit on development lines only; evaluate on held-out lines; compare on the
    same strict metric. If the chosen L is 0 or the held-out gain's CI includes 0, keep candidate_only."""
    direction = const["DIRECTION_PRIMARY"]
    sign = -1.0 if direction == "decrease" else 1.0
    picks, z_rep, seed = const["PICKS"], const["Z_REP"], const["SEED"]
    panel, line, cat = preds1["panel"], preds1["line"], preds1["category"]
    co, ci = preds1["pred_candidate_only"], preds2["pred_cell_interaction"]
    p_eff, p_ok = rows["p_effect"], rows["p_ok"].astype(bool)
    n_panel, n_g, n_c = co.shape
    lines = sorted(set(line.tolist()))
    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(lines))
    dev = set(lines[i] for i in perm[: len(lines) // 2])
    grid = [round(x, 2) for x in np.linspace(0.0, 1.0, 11)]
    # collect reproducible units once: (line, measured vector, ok, co vec, ci vec, best)
    units = []
    for i in range(n_panel):
        for g in range(0, n_g, gene_stride):
            meas = p_eff[i * n_c:(i + 1) * n_c, g]; ok = p_ok[i * n_c:(i + 1) * n_c, g]
            base = _topk_hits(co[i, g], meas, ok, sign, s_g[g], picks, z_rep)
            if base is None or not base["reproducible"]:
                continue
            units.append((line[i], meas, ok, co[i, g], ci[i, g], base["line_best"], g))

    def strict_at(L, subset):
        pairs = []
        for ln, meas, ok, c0, c1, best, g in subset:
            pred = (1 - L) * c0 + L * c1
            r = _topk_hits(pred, meas, ok, sign, s_g[g], picks, z_rep)
            if r is None:
                continue
            pairs.append((ln, 1.0 if best in _topset(pred, ok, sign, picks) else 0.0))
        return pairs

    dev_units = [u for u in units if u[0] in dev]
    ev_units = [u for u in units if u[0] not in dev]
    dev_score = {L: float(np.mean([v for _, v in strict_at(L, dev_units)])) for L in grid}
    best_L = max(grid, key=lambda L: dev_score[L])
    ev_best = strict_at(best_L, ev_units)
    ev_cb = strict_at(0.0, ev_units)
    diff = [(ln, b - a) for (ln, b), (_, a) in zip(ev_best, ev_cb)]
    pt, lo, hi, L = _cluster_bootstrap(diff, const["BOOTSTRAP"], seed)
    return OrderedDict([
        ("hypothesis", "blend p=(1-L)*candidate_only + L*cell_interaction; L fit on development lines"),
        ("development_lines", len(dev)), ("held_out_lines", len(lines) - len(dev)),
        ("dev_scores_by_L", {str(k): v for k, v in dev_score.items()}),
        ("chosen_L", best_L),
        ("held_out_gain_vs_candidate_only", OrderedDict([("mean", pt), ("ci_lo", lo), ("ci_hi", hi), ("n_lines", L)])),
        ("adopt", bool(best_L > 0 and lo > 0)),
        ("decision", "keep candidate_only as default" if not (best_L > 0 and lo > 0)
         else "cell-aware blend earns adoption on held-out lines")])


def _topset(pred, ok, sign, picks):
    sp = np.where(ok & np.isfinite(pred), sign * pred, -np.inf)
    return set(np.argsort(-sp)[:picks].tolist())


def _regime(category):
    if category.startswith("familiar_compound"):
        return "familiar"
    return "unfamiliar"


def worked_case(rows, preds1, preds2, const, gene="FOS", dose=5.0, category="familiar_compound_unseen_line"):
    """A metadata-chosen case (chosen by category/dose/gene, not by its outcome): all ten candidates of one
    committed panel, with the measured effect beside the cell-blind and cell-aware predictions for one gene.
    Labelled development evidence. Returns None if the metadata selection matches nothing."""
    sign = -1.0 if const["DIRECTION_PRIMARY"] == "decrease" else 1.0
    bench = list(rows["bench_symbols"])
    if gene not in bench:
        return None
    g = bench.index(gene)
    panel, line, cat, comps, dose_arr = (preds1["panel"], preds1["line"], preds1["category"],
                                         preds1["compounds"], preds1["dose"])
    co, ci = preds1["pred_candidate_only"], preds2["pred_cell_interaction"]
    p_eff, p_ok = rows["p_effect"], rows["p_ok"].astype(bool)
    n_c = co.shape[2]
    cand = [i for i in range(len(panel)) if cat[i] == category and abs(float(dose_arr[i]) - dose) < 1e-9]
    # metadata choice: the first eligible panel (lowest panel id) with all ten measured for this gene
    for i in sorted(cand, key=lambda k: panel[k]):
        meas = p_eff[i * n_c:(i + 1) * n_c, g]; ok = p_ok[i * n_c:(i + 1) * n_c, g]
        if not ok.all():
            continue
        order_m = np.argsort(-sign * meas)
        rank_co = {int(s): r + 1 for r, s in enumerate(np.argsort(-sign * co[i, g]))}
        rank_ci = {int(s): r + 1 for r, s in enumerate(np.argsort(-sign * ci[i, g]))}
        table = []
        for slot in order_m:
            table.append(OrderedDict([
                ("compound", str(comps[i][slot])),
                ("measured_effect", round(float(meas[slot]), 4)),
                ("measured_rank", int(np.where(order_m == slot)[0][0]) + 1),
                ("candidate_only_pred", round(float(co[i, g][slot]), 4)),
                ("candidate_only_rank", rank_co[int(slot)]),
                ("cell_interaction_pred", round(float(ci[i, g][slot]), 4)),
                ("cell_interaction_rank", rank_ci[int(slot)])]))
        return OrderedDict([
            ("label", "DEVELOPMENT evidence (Tahoe-100M); not an independent confirmation"),
            ("panel_id", str(panel[i])), ("cell_line", str(line[i])), ("category", category),
            ("gene", gene), ("dose_uM", dose), ("direction", const["DIRECTION_PRIMARY"]),
            ("effect_unit", "difference in log2(1 + counts per 10,000), treated minus plate vehicle mean"),
            ("rows", table)])
    return None


def _baseline_means(rows):
    """Per (compound-set at a dose) this returns per-compound, per-gene training-mean effect, aligned to the
    panel's 10 compound slots — the strongest simple training-data baseline (ignores the cell line)."""
    t_drug, t_dose = rows["t_drug"], rows["t_dose"]
    eff, ok = rows["t_effect"], rows["t_ok"].astype(bool)
    n_g = eff.shape[1]
    # mean per (drug,dose) over all lines/plates
    key = list(zip(t_drug.tolist(), [float(x) for x in t_dose.tolist()]))
    idx = {}
    kidx = np.empty(len(key), dtype=np.int64)
    for i, k in enumerate(key):
        j = idx.get(k)
        if j is None:
            j = idx[k] = len(idx)
        kidx[i] = j
    s = np.zeros((len(idx), n_g)); c = np.zeros((len(idx), n_g))
    np.add.at(s, kidx, np.where(ok, eff, 0.0))
    np.add.at(c, kidx, ok.astype(np.float64))
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(c > 0, s / c, np.nan)
    comps = rows  # placeholder; built below per panel
    # return a lookup keyed by (compound-tuple, dose) -> (10, n_g) matrix
    drug_dose_mean = {k: mean[j] for k, j in idx.items()}
    return _PanelBaseline(drug_dose_mean)


class _PanelBaseline:
    def __init__(self, drug_dose_mean):
        self.m = drug_dose_mean

    def get(self, comps_dose):
        comps, dose = comps_dose
        mats = []
        for c in comps:
            v = self.m.get((c, dose))
            if v is None:
                return None
            mats.append(v)
        return np.vstack(mats)  # (10, n_g) ; indexed [slot, gene] -> transpose when used as pred[g] per slot


def _cluster_bootstrap(pairs, n_boot, seed, stat="mean"):
    if not pairs:
        return (float("nan"), float("nan"), float("nan"), 0)
    lines = sorted({ln for ln, _ in pairs})
    by = defaultdict(list)
    for ln, v in pairs:
        by[ln].append(v)
    rng = np.random.default_rng(seed)
    point = float(np.mean([v for _, v in pairs]))
    boots = []
    L = len(lines)
    for _ in range(n_boot):
        pick = rng.integers(0, L, L)
        vals = []
        for p in pick:
            vals.extend(by[lines[p]])
        if vals:
            boots.append(np.mean(vals))
    lo, hi = np.percentile(boots, [2.5, 97.5]) if boots else (float("nan"), float("nan"))
    return (point, float(lo), float(hi), L)


def _summarize(agg, counts, const):
    out = OrderedDict([("units_scored", counts["units"]),
                       ("reproducible_units", counts["reproducible_units"]),
                       ("methods", OrderedDict())])
    nb, seed = const["BOOTSTRAP"], const["SEED"]
    for m in ("candidate_only", "cell_interaction", "baseline"):
        mo = OrderedDict()
        for reg in ("all", "familiar", "unfamiliar"):
            d = agg[m].get(reg)
            if not d:
                continue
            row = OrderedDict()
            for metric in ("strict", "tie", "eff_lost", "abstain"):
                pt, lo, hi, L = _cluster_bootstrap(d[metric], nb, seed)
                row[metric] = OrderedDict([("mean", pt), ("ci_lo", lo), ("ci_hi", hi), ("n_lines", L),
                                           ("n", len(d[metric]))])
            mo[reg] = row
        out["methods"][m] = mo
    return out


# --------------------------------------------------------------------------- run

def run(gene_stride=1):
    const = _plan()["constants"]
    rows = np.load(S1 / "rows.npz", allow_pickle=True)
    cond_index, cmean, ccnt, s_g, noise = _condition_means(rows)
    cl = cross_line(rows, cond_index, cmean, ccnt, s_g, const)
    rp = repeat_plate(rows, const, gene_stride=gene_stride)
    p1 = np.load(S1 / "predictions.npz", allow_pickle=True)
    p2 = np.load(S2 / "predictions.npz", allow_pickle=True)
    mc = method_comparison(rows, p1, p2, s_g, const, gene_stride=gene_stride)
    imp = registered_improvement(rows, p1, p2, s_g, const, gene_stride=gene_stride)
    result = OrderedDict([
        ("format", "qhl-helios-personalization-result/1"),
        ("plan_sha256", _plan().get("sha256")),
        ("development_benchmark", "Tahoe-100M (opened in earlier QHL work); development evidence, not an independent confirmation"),
        ("effect_unit", _plan()["effect_unit"]),
        ("constants", const),
        ("replicate_noise", noise),
        ("cross_line_winner_change", cl),
        ("repeat_plate_check", rp),
        ("method_comparison", mc),
        ("registered_improvement", imp),
        ("gene_stride", gene_stride)])
    return result


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="helios-personalization-1 analysis")
    ap.add_argument("--gene-stride", type=int, default=1, help="subsample bench genes (1 = all 1001)")
    ap.add_argument("--out", default=str(EXP / "result.json"))
    args = ap.parse_args(argv)
    if not available():
        raise SystemExit("Tahoe development cache is not present (.data-cache/helios-shortlist-{1,2}); "
                         "this analysis runs only where the opened data is cached.")
    res = run(gene_stride=args.gene_stride)
    Path(args.out).write_text(json.dumps(res, indent=1) + "\n")
    print("wrote", args.out)
    cl = res["cross_line_winner_change"]
    for dose, s in cl.items():
        print(f"dose {dose}: panels={s['panels']} units={s['panel_gene_units']} "
              f"winner_changes={s['winner_changes']} reproducible_changes={s['reproducible_changes']}")
    rp = res["repeat_plate_check"]["overall"]
    print(f"repeat-plate: complete panels={rp['complete_repeat_plate_panels']} "
          f"units={rp['panel_gene_line_units']} "
          f"winner_agreement={rp['winner_agreement_rate']} "
          f"cross_line_change_repeat={rp['cross_line_change_repeat_rate']}")
    print("method units scored:", res["method_comparison"]["units_scored"],
          "reproducible:", res["method_comparison"]["reproducible_units"])


if __name__ == "__main__":
    main()
