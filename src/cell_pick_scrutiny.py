#!/usr/bin/env python3
"""cell-pick-2 Part 3: does the middle-dose gain survive scrutiny?

Three stress tests on the dose-2 (~0.625 uM) result, reading the saved tables
and the exported bundle (no refit):

  (a) replicate rescoring -- honestly report that the ingested warehouse holds
      only PRISM's replicate-COLLAPSED matrix (one value per cell x treatment),
      so no independent repeat exists locally; name the exact missing file.
  (b) leverage -- leave-one-donor-out and leave-one-drug-out jackknife of the
      cell RNA's advantage over the drug-and-dose baseline, to see whether one
      donor or one drug accounts for most of the gain.
  (c) wrong-donor control audit -- the shuffle pools singleton lineages, so some
      swaps are cross-lineage. Count how many eval cells actually received a
      DIFFERENT donor of the SAME lineage, and re-run expression vs wrong-donor
      on that genuine subset (wrong-donor predictions recomputed from the bundle
      using the swapped-in profile -- identical to the run's control).

Development data; research use only; not a treatment recommendation.
"""
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cell_pick as cp          # noqa: E402
import cell_pick_predict as cpp  # noqa: E402

WAREHOUSE = cp.ROOT / ".data-cache" / "warehouse"
# PRISM 19Q4 secondary files that carry independent per-replicate measurements,
# NOT ingested into this warehouse (which took only the collapsed matrix):
MISSING_REPLICATE_FILES = ["secondary-screen-logfold-change.csv (per-replicate matrix)",
                           "secondary-screen-replicate-treatment-info.csv"]


def replicate_availability():
    import duckdb
    con = duckdb.connect()
    files = [r[0] for r in con.execute(
        f"SELECT name FROM read_parquet('{WAREHOUSE}/source_file.parquet')").fetchall()]
    dup = con.execute(f"""
        SELECT max(c) FROM (
          SELECT matrix_row_id, matrix_column_id, count(*) c
          FROM read_parquet('{WAREHOUSE}/measurement.parquet')
          GROUP BY 1, 2)""").fetchone()[0]
    has_per_replicate = any("replicate" in f and "collapsed" not in f for f in files)
    return {
        "ingested_source_files": files,
        "max_measurements_per_cell_treatment": int(dup),
        "independent_repeats_available_locally": bool(dup and dup > 1),
        "has_per_replicate_file": bool(has_per_replicate),
        "note": ("the duckdb WAREHOUSE ingested PRISM's replicate-COLLAPSED matrix (one value per "
                 "cell x treatment). The independent per-replicate wells live in the separate "
                 "replicate-level cache (.data-cache/prism-19q4-replicate, Figshare 9393293 v4) and "
                 "ARE used for the fixed-pick rescoring in replicate_rescore below."),
        "replicate_level_cache": str((cp.ROOT / ".data-cache" / "prism-19q4-replicate")),
    }


def replicate_rescore(dose=2, n_boot=cp.N_BOOT, seed=cp.SEED):
    """Keep each panel's three picks FIXED (chosen from the predictions) and
    rescore their mean measured log2FC on INDEPENDENT replicate wells from the
    official PRISM 19Q4 replicate-level release. Reports how many panels have
    sufficient repeats (every pick measured on >= 2 wells for both methods) and
    whether the cell-RNA advantage over the drug-and-dose baseline repeats on two
    disjoint replicate draws. Picks come from predictions, so they do not depend
    on which replicate is scored -- only the measured score does."""
    import equation_benchmark as eb
    import donor_signal_diagnostic as dsd
    ok, files = dsd.verify_replicate_files(check_md5=False)
    if not ok:
        return {"available": False, "files": files, "missing_per_replicate_files": MISSING_REPLICATE_FILES}

    frame, _part, data, masks, _exc = eb.load_data()
    comp_label = list(frame["compound_labels"])
    cell_label = list(frame["cell_labels"])
    donor_of_cell = list(frame["donor_groups"])

    # code-`dose` uM per compound position (deterministic per code)
    sel = (data["codes"] == dose) & np.isfinite(data["responses"])
    code_um = defaultdict(list)
    for p, d in zip(data["compound_index"][sel], data["doses"][sel]):
        code_um[int(p)].append(float(d))
    code_um = {p: float(np.median(v)) for p, v in code_um.items()}

    per_cell, donor_of, panels = _load_dose_scores(dose)
    run_dir = cp.OUT_DIR if dose == cp.DOSE_CODE else cp.OUT_DIR / f"dose-{dose}"
    with np.load(run_dir / "verify_predictions.npz") as vp:
        measured = {(int(a), int(b)): float(y) for a, b, y in zip(vp["cells"], vp["comps"], vp["measured"])}
        exprp = {(int(a), int(b)): float(e) for a, b, e in zip(vp["cells"], vp["comps"], vp["expr_pred"])}
        dosep = {(int(a), int(b)): float(e) for a, b, e in zip(vp["cells"], vp["comps"], vp["dose_pred"])}
    cells = sorted(int(c) for c in panels)
    dev_depmap = {cell_label[c] for c in cells}
    dose_pos = sorted({int(c) for cell in cells for pan in panels[str(cell)] for c in pan})
    dev_broad = {comp_label[p] for p in dose_pos}

    # replicate wells for the development HTS002 columns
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
        """Sorted finite replicate wells for (cell, pos) at this dose, picking the
        column whose well-median matches the published collapsed value."""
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
        # accept only when the reconstructed median matches the published value
        return best if best_gap <= 1e-5 else []

    well_cache = {}
    def W(cell, pos):
        if (cell, pos) not in well_cache:
            well_cache[(cell, pos)] = wells(cell, pos)
        return well_cache[(cell, pos)]

    # fixed picks per panel, then score mean-of-3 on replicate draw r (0, 1)
    def advantage_on_draw(r):
        e_by, d_by = defaultdict(list), defaultdict(list)
        for cell in cells:
            es, ds = [], []
            for pan in panels[str(cell)]:
                ev = np.array([exprp[(cell, c)] for c in pan])
                dv = np.array([dosep[(cell, c)] for c in pan])
                ei = [pan[i] for i in cp.pick_indices(ev)]
                di = [pan[i] for i in cp.pick_indices(dv)]
                ewe = [W(cell, c) for c in ei]
                dwe = [W(cell, c) for c in di]
                if any(len(w) <= r for w in ewe) or any(len(w) <= r for w in dwe):
                    continue
                es.append(float(np.mean([w[r] for w in ewe])))
                ds.append(float(np.mean([w[r] for w in dwe])))
            if es:
                e_by[donor_of[cell]].append(float(np.mean(es)))
                d_by[donor_of[cell]].append(float(np.mean(ds)))
        donors = sorted(e_by)
        if not donors:
            return None, 0
        diff = np.array([np.mean(e_by[dn]) - np.mean(d_by[dn]) for dn in donors])
        rng = np.random.default_rng(seed)
        draws = np.array([float(diff[rng.integers(0, len(donors), len(donors))].mean())
                          for _ in range(int(n_boot))])
        return ({"estimate": float(diff.mean()),
                 "interval_95": [float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))],
                 "below_zero": bool(np.percentile(draws, 97.5) < 0.0),
                 "n_donor_groups": len(donors)}, len(donors))

    # panel sufficiency: every pick (both methods) measured on >= 2 wells
    n_panels = n_sufficient = 0
    pair_wells = []
    for cell in cells:
        for pan in panels[str(cell)]:
            n_panels += 1
            ev = np.array([exprp[(cell, c)] for c in pan])
            dv = np.array([dosep[(cell, c)] for c in pan])
            picks = {pan[i] for i in cp.pick_indices(ev)} | {pan[i] for i in cp.pick_indices(dv)}
            ws = [len(W(cell, c)) for c in picks]
            if ws and min(ws) >= 2:
                n_sufficient += 1
    for cell in cells:
        for c in {x for pan in panels[str(cell)] for x in pan}:
            pair_wells.append(len(W(cell, c)))
    draw0, nd0 = advantage_on_draw(0)
    draw1, nd1 = advantage_on_draw(1)
    wells_hist = {str(k): int(v) for k, v in sorted(Counter(pair_wells).items())}
    return {
        "available": True,
        "source": "PRISM 19Q4 secondary replicate-level release (Figshare 9393293 v4)",
        "dose_code": dose,
        "n_cell_compound_pairs": len(pair_wells),
        "wells_per_pair_histogram": wells_hist,
        "n_pairs_with_2plus_wells": int(sum(1 for w in pair_wells if w >= 2)),
        "n_panels": n_panels,
        "n_panels_sufficient_repeats": n_sufficient,
        "advantage_replicate_draw_1": draw0,
        "advantage_replicate_draw_2": draw1,
        "repeats_below_zero_on_both_draws": bool(draw0 and draw1 and draw0["below_zero"] and draw1["below_zero"]),
        "note": ("picks are fixed from the predictions; only the measured mean-of-3 is rescored. "
                 "Draw 1 uses each pick's first replicate well, draw 2 the second (disjoint), so the "
                 "two advantages are independent rescorings of the same fixed selections."),
    }


def _load_dose_scores(dose=2):
    """Per cell: list of (panel compound set, expr mean-of-3, dose mean-of-3,
    expr_hit, dose_hit). Plus the donor map."""
    run_dir = cp.OUT_DIR if dose == cp.DOSE_CODE else cp.OUT_DIR / f"dose-{dose}"
    with np.load(run_dir / "verify_predictions.npz") as vp:
        tbl = {(int(a), int(b)): (float(y), float(e), float(d))
               for a, b, y, e, d in zip(vp["cells"], vp["comps"], vp["measured"],
                                        vp["expr_pred"], vp["dose_pred"])}
    with np.load(run_dir / "scored.npz", allow_pickle=True) as sc:
        donor_of = {int(c): str(dn) for c, dn in zip(sc["cells"], sc["donor"])}
    panels = json.loads((run_dir / "panels.json").read_text(encoding="utf-8"))
    per_cell = {}
    for scell, plist in panels.items():
        cell = int(scell)
        rows = []
        for panel in plist:
            yv = np.array([tbl[(cell, c)][0] for c in panel])
            ev = np.array([tbl[(cell, c)][1] for c in panel])
            dv = np.array([tbl[(cell, c)][2] for c in panel])
            ei = cp.pick_indices(ev)
            di = cp.pick_indices(dv)
            rows.append((frozenset(panel),
                         float(yv[ei].mean()), float(yv[di].mean()),
                         bool(yv[ei].min() <= cp.ACTIVE_LOG2FC),
                         bool(yv[di].min() <= cp.ACTIVE_LOG2FC)))
        per_cell[cell] = rows
    return per_cell, donor_of, panels


def _advantage(per_cell, donor_of, cells, drug_exclude=None):
    """donor-macro(expr mean-of-3) - donor-macro(dose mean-of-3) over `cells`,
    optionally excluding panels that contain `drug_exclude`."""
    by_donor_e, by_donor_d = defaultdict(list), defaultdict(list)
    for cell in cells:
        es, ds = [], []
        for panel, e, d, _eh, _dh in per_cell[cell]:
            if drug_exclude is not None and drug_exclude in panel:
                continue
            es.append(e); ds.append(d)
        if not es:
            continue
        dn = donor_of[cell]
        by_donor_e[dn].append(float(np.mean(es)))
        by_donor_d[dn].append(float(np.mean(ds)))
    donors = [dn for dn in by_donor_e if by_donor_e[dn]]
    if not donors:
        return None
    e_macro = float(np.mean([np.mean(by_donor_e[dn]) for dn in donors]))
    d_macro = float(np.mean([np.mean(by_donor_d[dn]) for dn in donors]))
    return e_macro - d_macro


def leverage_jackknife(dose=2):
    per_cell, donor_of, _panels = _load_dose_scores(dose)
    cells = sorted(per_cell)
    donors = sorted({donor_of[c] for c in cells})
    full = _advantage(per_cell, donor_of, cells)

    # leave-one-donor-out
    donor_jack = []
    for drop in donors:
        keep = [c for c in cells if donor_of[c] != drop]
        adv = _advantage(per_cell, donor_of, keep)
        donor_jack.append({"donor_dropped": drop, "advantage": adv,
                           "delta_vs_full": (adv - full) if adv is not None else None})
    donor_jack_vals = [d["advantage"] for d in donor_jack if d["advantage"] is not None]
    worst_donor = max(donor_jack, key=lambda d: abs(d["delta_vs_full"]))

    # leave-one-drug-out (exclude panels containing the drug)
    drugs = sorted({c for cell in cells for panel, *_ in per_cell[cell] for c in panel})
    drug_jack = []
    for c in drugs:
        adv = _advantage(per_cell, donor_of, cells, drug_exclude=c)
        if adv is None:
            continue
        drug_jack.append({"drug_position": int(c), "advantage": adv, "delta_vs_full": adv - full})
    worst_drug = max(drug_jack, key=lambda d: abs(d["delta_vs_full"]))

    return {
        "dose_code": dose, "full_advantage": full,
        "reading": "advantage < 0 means the cell RNA helps; a jackknife estimate >= 0 means that single "
                   "donor/drug accounts for the whole gain",
        "n_donors": len(donors), "n_drugs": len(drugs),
        "leave_one_donor_out": {
            "min_advantage": float(min(donor_jack_vals)), "max_advantage": float(max(donor_jack_vals)),
            "any_single_donor_removal_flips_sign": bool(max(donor_jack_vals) >= 0),
            "most_influential_donor": worst_donor},
        "leave_one_drug_out": {
            "min_advantage": float(min(d["advantage"] for d in drug_jack)),
            "max_advantage": float(max(d["advantage"] for d in drug_jack)),
            "any_single_drug_removal_flips_sign": bool(max(d["advantage"] for d in drug_jack) >= 0),
            "most_influential_drug": worst_drug,
            "fraction_of_gain_from_most_influential_drug": (
                float(worst_drug["delta_vs_full"] / full) if full else None)},
    }


def wrong_donor_audit(dose=2, bundle_dir=None, n_boot=cp.N_BOOT, seed=cp.SEED):
    import equation_benchmark as eb
    bundle_dir = Path(bundle_dir) if bundle_dir else (cp.OUT_DIR / "bundle")
    bundle = cpp.load_bundle(bundle_dir)
    frame, _partition, data, masks, _excluded = eb.load_data()
    donor_of_cell = list(frame["donor_groups"])
    lineage = data["cell_tissue"]
    eval_cells = np.unique(data["cell_index"][np.flatnonzero(masks["eval"])])

    # reconstruct the wrong-donor Sattolo permutation exactly as the run did
    by_lineage = defaultdict(list)
    for c in sorted(int(c) for c in eval_cells):
        by_lineage[str(lineage[c])].append(c)
    singles = [cells[0] for cells in by_lineage.values() if len(cells) == 1]
    groups = {k: v for k, v in by_lineage.items() if len(v) > 1}
    singleton_members = set(singles)
    if len(singles) > 1:
        groups["__singleton_lineages__"] = singles
    perm = eb.sattolo_within(groups, seed)

    def classify(cell):
        target = perm.get(cell, cell)
        same_lineage = str(lineage[cell]) == str(lineage[target])
        via_singleton = cell in singleton_members
        diff_donor = donor_of_cell[cell] != donor_of_cell[target]
        genuine = same_lineage and diff_donor and not via_singleton
        return target, genuine, via_singleton

    genuine_cells, singleton_cells = [], []
    for c in (int(x) for x in eval_cells):
        _t, genuine, via_singleton = classify(c)
        if via_singleton:
            singleton_cells.append(c)
        elif genuine:
            genuine_cells.append(c)

    # dose-2 scored panels + saved expression predictions
    per_cell, donor_of, panels = _load_dose_scores(dose)
    run_dir = cp.OUT_DIR if dose == cp.DOSE_CODE else cp.OUT_DIR / f"dose-{dose}"
    with np.load(run_dir / "verify_predictions.npz") as vp:
        measured = {(int(a), int(b)): float(y) for a, b, y in zip(vp["cells"], vp["comps"], vp["measured"])}
        expr_pred = {(int(a), int(b)): float(e) for a, b, e in zip(vp["cells"], vp["comps"], vp["expr_pred"])}
    pos_to_broad = {rec["position"]: bid for bid, rec in bundle["compounds"].items()}

    def wrong_pred(cell, pos):
        tgt = perm.get(cell, cell)
        row = np.asarray(data["matrix"][tgt], dtype=np.float64)
        model = bundle["compounds"].get(pos_to_broad.get(pos))
        if model is None:
            return np.nan
        e, _d, supported = cpp._predict_one(model, row, np.isfinite(row), dose)
        return e if supported else np.nan

    # score expression vs wrong-donor per cell (mean-of-3 measured) on the dose-2 panels
    def method_cellscores(cell_set):
        expr_s, wrong_s = {}, {}
        for cell in cell_set:
            es, ws = [], []
            for panel in panels[str(cell)]:
                yv = np.array([measured[(cell, c)] for c in panel])
                ev = np.array([expr_pred[(cell, c)] for c in panel])
                wv = np.array([wrong_pred(cell, c) for c in panel])
                es.append(float(yv[cp.pick_indices(ev)].mean()))
                ws.append(float(yv[cp.pick_indices(wv)].mean()))
            expr_s[cell] = float(np.mean(es)); wrong_s[cell] = float(np.mean(ws))
        return expr_s, wrong_s

    def paired(expr_s, wrong_s):
        by = defaultdict(lambda: [[], []])
        for cell in expr_s:
            by[donor_of[cell]][0].append(expr_s[cell]); by[donor_of[cell]][1].append(wrong_s[cell])
        donors = sorted(by)
        diff = np.array([np.mean(by[d][0]) - np.mean(by[d][1]) for d in donors])
        rng = np.random.default_rng(seed)
        draws = [float(diff[rng.integers(0, len(donors), len(donors))].mean()) for _ in range(int(n_boot))]
        arr = np.array(draws)
        return {"estimate": float(diff.mean()),
                "interval_95": [float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))],
                "below_zero": bool(np.percentile(arr, 97.5) < 0.0), "n_donor_groups": len(donors)}

    scorable = set(int(c) for c in panels)
    genuine_scorable = [c for c in genuine_cells if c in scorable]
    full_scorable = [c for c in (int(x) for x in eval_cells) if c in scorable]
    e_full, w_full = method_cellscores(full_scorable)
    e_gen, w_gen = method_cellscores(genuine_scorable)
    return {
        "dose_code": dose,
        "n_eval_cells": int(eval_cells.size),
        "n_singleton_lineage_cells_pooled": len(singleton_cells),
        "n_genuine_same_lineage_different_donor_swaps": len(genuine_cells),
        "n_genuine_scorable": len(genuine_scorable),
        "expression_vs_wrong_donor_full": paired(e_full, w_full),
        "expression_vs_wrong_donor_genuine_subset": paired(e_gen, w_gen),
        "note": ("the pre-registered control pools singleton lineages into a cross-lineage swap; the "
                 "genuine subset keeps only cells given a DIFFERENT donor of the SAME lineage. Below zero "
                 "means the real profile still beats the wrong-donor profile on that subset."),
    }


def run(dose=2):
    out = {
        "what": "does the middle-dose gain survive scrutiny?",
        "research_use_only": "development data; not a treatment recommendation",
        "replicate_availability": replicate_availability(),
        "replicate_rescore": replicate_rescore(dose),
        "leverage": leverage_jackknife(dose),
        "wrong_donor_audit": wrong_donor_audit(dose),
    }
    path = cp.OUT_DIR / "scrutiny.json"
    path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out, path


def main(argv=None):
    out, path = run(2)
    rr = out["replicate_rescore"]
    print(json.dumps({"full_advantage": out["leverage"]["full_advantage"],
                      "donor_flip": out["leverage"]["leave_one_donor_out"]["any_single_donor_removal_flips_sign"],
                      "drug_flip": out["leverage"]["leave_one_drug_out"]["any_single_drug_removal_flips_sign"],
                      "replicate_panels_sufficient": f'{rr.get("n_panels_sufficient_repeats")}/{rr.get("n_panels")}',
                      "replicate_draw1": rr.get("advantage_replicate_draw_1"),
                      "replicate_draw2": rr.get("advantage_replicate_draw_2"),
                      "repeats_below_zero_on_both_draws": rr.get("repeats_below_zero_on_both_draws"),
                      "genuine_swaps": out["wrong_donor_audit"]["n_genuine_same_lineage_different_donor_swaps"],
                      "wrong_donor_genuine": out["wrong_donor_audit"]["expression_vs_wrong_donor_genuine_subset"]},
                     indent=2))
    print("wrote", path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
