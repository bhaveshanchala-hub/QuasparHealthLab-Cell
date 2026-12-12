#!/usr/bin/env python3
"""cell-pick-2 Part 2 (POST HOC): does the middle dose really differ?

On the already-open development data, this restricts to the (cell, compound)
pairs measured at ALL THREE doses, builds ONE set of ten-compound panels from
that common pool (identical donors and identical panels across doses), and asks
directly whether the cell RNA's advantage over the drug-and-dose baseline is
LARGER at the middle dose (code 2) than at each other dose (codes 0 and 4). It
reports the coverage cost of the matching, keeps the mean-of-3 response separate
from the fraction of panels with an active pick, and, for that fraction, counts
how many panels gained vs lost a hit when RNA changed the picks.

This is POST HOC: the three-dose contrast was not in the pre-registered plan;
it is reported with paired uncertainty over donor groups and a multiplicity
adjustment for the two comparisons. Research use only; not a treatment
recommendation. Reads only the saved per-dose tables (no refit, no raw RNA).
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cell_pick as cp  # noqa: E402  (constants + build_panels + donor_macro; numpy-only import)

DOSES = (0, 2, 4)
DOSE_UM = {0: 10.0, 2: 0.625, 4: 0.039}


def _run_dir(dose):
    return cp.OUT_DIR if dose == cp.DOSE_CODE else cp.OUT_DIR / f"dose-{dose}"


def load_dose(dose):
    run_dir = _run_dir(dose)
    with np.load(run_dir / "verify_predictions.npz") as vp:
        cells, comps = vp["cells"].astype(int), vp["comps"].astype(int)
        measured, expr, dose_pred = vp["measured"], vp["expr_pred"], vp["dose_pred"]
    table = {}
    for a, b, y, e, d in zip(cells, comps, measured, expr, dose_pred):
        table[(int(a), int(b))] = (float(y), float(e), float(d))
    with np.load(run_dir / "scored.npz", allow_pickle=True) as sc:
        donor_of = {int(c): str(dn) for c, dn in zip(sc["cells"], sc["donor"])}
    return table, donor_of


def _donor_macro(per_cell, donor_of):
    by = defaultdict(list)
    for cell, v in per_cell.items():
        by[donor_of[int(cell)]].append(v)
    dmeans = {d: float(np.mean(vs)) for d, vs in by.items()}
    return dmeans


def _active(y):
    return y <= cp.ACTIVE_LOG2FC


def matched_analysis(n_boot=cp.N_BOOT, seed=cp.SEED):
    tables, donor_maps = {}, {}
    for d in DOSES:
        tables[d], donor_maps[d] = load_dose(d)
    donor_of = {}
    for d in DOSES:
        donor_of.update(donor_maps[d])

    # pairs measured (finite) at all three doses
    common_pairs = set(tables[DOSES[0]])
    for d in DOSES[1:]:
        common_pairs &= set(tables[d])
    common_pairs = {p for p in common_pairs
                    if all(np.isfinite(tables[d][p][0]) for d in DOSES)}

    # one matched pool and one panel set (seeded exactly like the main run)
    cell_to_compounds = defaultdict(set)
    for (cell, pos) in common_pairs:
        cell_to_compounds[cell].add(pos)
    cell_positions = {int(c): int(c) for c in cell_to_compounds}
    panels = cp.build_panels(cell_to_compounds, cell_positions)

    # coverage cost: matched vs each dose's own scorable set
    full_cov = {}
    for d in DOSES:
        c2c = defaultdict(set)
        for (cell, pos), (y, _e, _dp) in tables[d].items():
            if np.isfinite(y):
                c2c[cell].add(pos)
        scorable = [c for c in c2c if len(c2c[c]) >= cp.PANEL_SIZE]
        full_cov[d] = {
            "n_scorable_cells": len(scorable),
            "n_scorable_compounds": len({p for c in scorable for p in c2c[c]}),
            "n_donor_groups": len({donor_of[c] for c in scorable}),
        }
    matched_cells = sorted(panels)
    matched_cov = {
        "n_cells": len(matched_cells),
        "n_compounds": len({p for c in matched_cells for p in cell_to_compounds[c]}),
        "n_donor_groups": len({donor_of[c] for c in matched_cells}),
        "n_panels": sum(len(v) for v in panels.values()),
    }

    # per dose: score the SAME matched panels; keep mean-of-3 separate from hit-fraction
    per_dose = {}
    advantage_by_donor = {}        # dose -> {donor: expr_mean3 - dose_mean3}
    for d in DOSES:
        tbl = tables[d]
        expr_cell, dose_cell = {}, {}
        n_panels = 0
        hit_expr = hit_dose = 0
        gained = lost = both = neither = changed = 0
        for cell in matched_cells:
            e_scores, d_scores = [], []
            for panel in panels[cell]:
                yv = np.array([tbl[(cell, c)][0] for c in panel])
                ev = np.array([tbl[(cell, c)][1] for c in panel])
                dv = np.array([tbl[(cell, c)][2] for c in panel])
                e_idx = cp.pick_indices(ev)
                d_idx = cp.pick_indices(dv)
                e_scores.append(float(yv[e_idx].mean()))
                d_scores.append(float(yv[d_idx].mean()))
                n_panels += 1
                e_hit = bool(yv[e_idx].min() <= cp.ACTIVE_LOG2FC)
                d_hit = bool(yv[d_idx].min() <= cp.ACTIVE_LOG2FC)
                hit_expr += int(e_hit)
                hit_dose += int(d_hit)
                if set(panel[i] for i in e_idx) != set(panel[i] for i in d_idx):
                    changed += 1
                    if e_hit and not d_hit:
                        gained += 1
                    elif d_hit and not e_hit:
                        lost += 1
                    elif e_hit and d_hit:
                        both += 1
                    else:
                        neither += 1
            expr_cell[cell] = float(np.mean(e_scores))
            dose_cell[cell] = float(np.mean(d_scores))
        expr_dm = _donor_macro(expr_cell, donor_of)
        dose_dm = _donor_macro(dose_cell, donor_of)
        advantage_by_donor[d] = {dn: expr_dm[dn] - dose_dm[dn] for dn in expr_dm}
        per_dose[d] = {
            "dose_uM": DOSE_UM[d],
            "mean_of_3_expression": float(np.mean(list(expr_dm.values()))),
            "mean_of_3_drug_and_dose": float(np.mean(list(dose_dm.values()))),
            "rna_advantage_mean": float(np.mean(list(advantage_by_donor[d].values()))),
            "activity_hit_fraction_expression": hit_expr / n_panels if n_panels else None,
            "activity_hit_fraction_drug_and_dose": hit_dose / n_panels if n_panels else None,
            "n_panels": n_panels,
            "when_rna_changed_picks": {
                "n_changed": changed, "gained_a_hit": gained, "lost_a_hit": lost,
                "kept_a_hit_both": both, "no_hit_either": neither,
                "net_hits_gained": gained - lost},
        }

    # paired contrast of the advantage: is it more negative (larger) at the
    # middle dose than at each other dose? cluster bootstrap over donor groups,
    # with a Bonferroni adjustment for the two comparisons.
    donors = sorted(set(advantage_by_donor[2]) & set(advantage_by_donor[0]) & set(advantage_by_donor[4]))
    rng = np.random.default_rng(seed)
    contrasts = {}
    for other in (0, 4):
        diff = np.array([advantage_by_donor[2][dn] - advantage_by_donor[other][dn] for dn in donors])
        draws = []
        D = len(donors)
        for _ in range(int(n_boot)):
            idx = rng.integers(0, D, size=D)
            draws.append(float(diff[idx].mean()))
        arr = np.array(draws)
        contrasts[f"advantage_dose2_minus_dose{other}"] = {
            "estimate": float(diff.mean()),
            "interval_95": [float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))],
            "interval_bonferroni_2": [float(np.percentile(arr, 1.25)), float(np.percentile(arr, 98.75))],
            "below_zero_95": bool(np.percentile(arr, 97.5) < 0.0),
            "below_zero_bonferroni": bool(np.percentile(arr, 98.75) < 0.0),
            "reading": "negative => the cell RNA's advantage is LARGER (more negative) at the middle dose",
        }

    return {
        "what": "post hoc: is the RNA advantage larger at the middle dose, on matched donors and panels?",
        "post_hoc": True,
        "research_use_only": "development data (val_donor inspected earlier); not a treatment recommendation",
        "doses": {str(d): DOSE_UM[d] for d in DOSES},
        "matched_pairs": len(common_pairs),
        "coverage_cost": {
            "matched": matched_cov,
            "per_dose_full": {str(d): full_cov[d] for d in DOSES},
            "note": "matching to pairs measured at all three doses restricts the pool; the loss is shown here",
        },
        "n_donor_groups_in_contrast": len(donors),
        "per_dose": {str(d): per_dose[d] for d in DOSES},
        "advantage_contrasts": contrasts,
        "n_boot": int(n_boot),
    }


def main(argv=None):
    out = matched_analysis()
    out_path = cp.OUT_DIR / "dose-matched.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps({"matched_pairs": out["matched_pairs"],
                      "coverage": out["coverage_cost"]["matched"],
                      "per_dose": {d: {"rna_advantage_mean": v["rna_advantage_mean"],
                                       "hit_expr": v["activity_hit_fraction_expression"],
                                       "net_hits_gained": v["when_rna_changed_picks"]["net_hits_gained"]}
                                   for d, v in out["per_dose"].items()},
                      "contrasts": out["advantage_contrasts"]}, indent=2))
    print("wrote", out_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
