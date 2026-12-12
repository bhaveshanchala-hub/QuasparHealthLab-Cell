#!/usr/bin/env python3
"""Plate repeatability of the Tahoe-100M cell-state changes (post hoc, descriptive).

Computed after the cell-state task 1 benchmark had been read, to explain it and to bound what any predictor
can achieve. Nothing here changes the registered analysis or its result.

Questions:

1. Vehicle against vehicle. How far apart are the two DMSO wells of one plate for the same cell line, and how
   much of that is cell sampling?
2. Replicate agreement. When the same drug, dose and cell line was measured on two plates, how well do the two
   changes agree? This is reported for the designed replicate pair (plates 6 and 14, 5 µM), for plate 13
   against a partner plate (the multi-dose set), and for every condition measured twice (its first two plates).
3. Shared offsets. How much of a measured change is shared by every treatment of one plate and cell line
   (the vehicle reference and plate handling), estimated as an intraclass correlation.
4. Ceiling. If a predictor knew the reproducible part of each change exactly, its error would be the
   unreproducible part. Under a symmetric model the expected absolute unreproducible part is
   mean |Δ1 − Δ2| / √2. Comparing that with predicting no change bounds the improvement any model can show.

Inputs are the local files of ``python src/cell_state.py run`` (row-level; never committed). The output is
aggregate: ``experiments/tahoe-cell-state-1/plate-repeatability.json`` and ``.md``.
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
from collections import OrderedDict, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
LOCAL_DIR = ROOT / ".data-cache" / "tahoe-cell-state-1"
EXP_DIR = ROOT / "experiments" / "tahoe-cell-state-1"
OUT_JSON = EXP_DIR / "plate-repeatability.json"
OUT_MD = EXP_DIR / "plate-repeatability.md"
MIN_CELLS = 100
MIN_GROUP = 10            # treatments per (plate, line) for the shared-offset estimate
N_BOOT = 1000
SEED = 20261204
STATUS = ("post hoc and descriptive: computed after the cell-state task 1 benchmark had been read; it explains "
          "that result and bounds later models, and changes nothing registered")


def cycling(block):
    return (block["S"] + block["G2M"]) / block["n"]


def vehicle_pairs(rows, min_cells=MIN_CELLS):
    """Per (plate, line): 100 × (cycling in the first DMSO well − cycling in the second), with sampling SD."""
    by = defaultdict(list)
    for r in rows:
        if r["vehicle"] and r["n"] >= min_cells:
            by[(r["plate"], r["cell_line"])].append(r)
    out = []
    for (plate, line), vs in sorted(by.items()):
        if len(vs) != 2:
            continue
        a, b = sorted(vs, key=lambda v: v["sample"])
        pa, pb = cycling(a), cycling(b)
        p = (pa * a["n"] + pb * b["n"]) / (a["n"] + b["n"])
        out.append(dict(plate=plate, cell_line=line, delta_pp=100 * (pa - pb),
                        sampling_sd_pp=100 * float(np.sqrt(p * (1 - p) * (1 / a["n"] + 1 / b["n"])))))
    return out


def summarize_vehicle(pairs):
    d = np.array([p["delta_pp"] for p in pairs])
    s = np.array([p["sampling_sd_pp"] for p in pairs])
    if not len(d):
        return None
    sd, samp = float(d.std()), float(np.sqrt((s ** 2).mean()))
    return OrderedDict(
        pairs=len(d), plates=len({p["plate"] for p in pairs}), mean_absolute_difference_pp=float(np.abs(d).mean()),
        sd_pp=sd, sampling_sd_pp=samp, well_to_well_sd_beyond_sampling_pp=float(np.sqrt(max(sd ** 2 - samp ** 2, 0))),
        reading="two DMSO wells of the same plate and line differ by this much with no drug at all")


def replicate_sets(preds):
    """{set name: [(treatment, Δ on plate a, Δ on plate b)]} for conditions measured on two plates."""
    by = defaultdict(dict)
    for p in preds:
        by[(p["drug"], float(p["dose_uM"]), p["cell_line"])][p["plate"]] = p["measured_delta_pp"]
    order = lambda s: int("".join(ch for ch in s if ch.isdigit()) or 0)  # noqa: E731
    sets = OrderedDict([("plates 6 and 14 (designed replicate pair, 5 uM)", []),
                        ("plate 13 against a partner plate (multi-dose set)", []),
                        ("every condition measured twice (first two plates)", [])])
    for (drug, dose, line), v in sorted(by.items()):
        t = (drug, dose)
        if "plate6" in v and "plate14" in v:
            sets["plates 6 and 14 (designed replicate pair, 5 uM)"].append((t, v["plate6"], v["plate14"]))
        if "plate13" in v and len(v) >= 2:
            other = sorted((q for q in v if q != "plate13"), key=order)[0]
            sets["plate 13 against a partner plate (multi-dose set)"].append((t, v["plate13"], v[other]))
        if len(v) >= 2:
            a, b = sorted(v, key=order)[:2]
            sets["every condition measured twice (first two plates)"].append((t, v[a], v[b]))
    return sets


def agreement(pairs):
    x = np.array([p[1] for p in pairs], float)
    y = np.array([p[2] for p in pairs], float)
    v = (x.var() + y.var()) / 2
    c = float(np.cov(x, y)[0, 1]) if len(x) > 1 else float("nan")
    no_change = float((np.abs(x).mean() + np.abs(y).mean()) / 2)
    ceiling = float(np.abs(x - y).mean() / np.sqrt(2))
    return dict(r=float(np.corrcoef(x, y)[0, 1]) if len(x) > 1 else float("nan"),
                mean_absolute_replicate_difference_pp=float(np.abs(x - y).mean()),
                reproducible_sd_pp=float(np.sqrt(max(c, 0))), unreproducible_sd_pp=float(np.sqrt(max(v - c, 0))),
                no_change_mae_pp=no_change, ceiling_mae_pp=ceiling, room_pp=no_change - ceiling)


def bootstrap(pairs, n_boot=N_BOOT, seed=SEED):
    """Intervals by resampling treatments (all lines of a treatment together)."""
    groups = defaultdict(list)
    for p in pairs:
        groups[p[0]].append(p)
    keys = sorted(groups)
    rng = np.random.default_rng(seed)
    draws = defaultdict(list)
    for _ in range(n_boot):
        pick = rng.integers(0, len(keys), len(keys))
        sample = [p for i in pick for p in groups[keys[i]]]
        a = agreement(sample)
        for k in ("r", "ceiling_mae_pp", "room_pp"):
            draws[k].append(a[k])
    return {k: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))] for k, v in draws.items()}


def shared_offset(preds, min_group=MIN_GROUP):
    """One-way random-effects intraclass correlation of changes within (plate, line) across treatments."""
    by = defaultdict(list)
    for p in preds:
        by[(p["plate"], p["cell_line"])].append(p["measured_delta_pp"])
    g = [np.array(v) for v in by.values() if len(v) >= min_group]
    if len(g) < 2:
        return None
    n_total, k = sum(len(x) for x in g), len(g)
    grand = np.concatenate(g).mean()
    msb = sum(len(x) * (x.mean() - grand) ** 2 for x in g) / (k - 1)
    msw = sum(((x - x.mean()) ** 2).sum() for x in g) / (n_total - k)
    n0 = (n_total - sum(len(x) ** 2 for x in g) / n_total) / (k - 1)
    between = max((msb - msw) / n0, 0.0)
    return OrderedDict(groups=k, conditions=n_total, icc=float(between / (between + msw)),
                       between_sd_pp=float(np.sqrt(between)), within_sd_pp=float(np.sqrt(msw)),
                       reading="share of a change's variance common to every treatment of one plate and cell line")


def offset_removed_pairs(preds, pairs_set, min_group=MIN_GROUP):
    """Plates 6/14 agreement after subtracting each (plate, line)'s mean change over the other treatments.

    Descriptive only: the offset uses other treated wells of the same plate, which no before-treatment
    predictor may use."""
    by = defaultdict(list)
    for p in preds:
        by[(p["plate"], p["cell_line"])].append(p)
    adj = {}
    for ps in by.values():
        if len(ps) < min_group:
            continue
        s = sum(q["measured_delta_pp"] for q in ps)
        for q in ps:
            adj[(q["drug"], float(q["dose_uM"]), q["cell_line"], q["plate"])] = \
                q["measured_delta_pp"] - (s - q["measured_delta_pp"]) / (len(ps) - 1)
    out = []
    keys = {(p["drug"], float(p["dose_uM"]), p["cell_line"]) for p in preds}
    for drug, dose, line in sorted(keys):
        a, b = adj.get((drug, dose, line, "plate6")), adj.get((drug, dose, line, "plate14"))
        if a is not None and b is not None:
            out.append(((drug, dose), a, b))
    return out


def analyze(rows, preds, n_boot=N_BOOT):
    sets = replicate_sets(preds)
    rep = OrderedDict()
    for name, pairs in sets.items():
        if len(pairs) < 3:
            continue
        a = agreement(pairs)
        rep[name] = OrderedDict(conditions=len(pairs), treatments=len({p[0] for p in pairs}),
                                **{k: a[k] for k in a}, interval_95=bootstrap(pairs, n_boot))
    plates = defaultdict(list)
    for p in preds:
        plates[p["plate"]].append(p["measured_delta_pp"])
    off = offset_removed_pairs(preds, sets)
    return OrderedDict(
        format="qhl-plate-repeatability/1", status=STATUS,
        created_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        source="local cell-state run (.data-cache/tahoe-cell-state-1); release 349e2a5 of Tahoe-100M",
        vehicle_against_vehicle=summarize_vehicle(vehicle_pairs(rows)),
        replicate_agreement=rep,
        shared_plate_line_offset=shared_offset(preds),
        plates_6_14_offset_removed=(OrderedDict(conditions=len(off), **agreement(off),
                                                note="descriptive: the offset uses other treated wells of the "
                                                     "same plate, which no before-treatment predictor may use")
                                    if len(off) >= 3 else None),
        median_change_by_plate_pp=OrderedDict((k, float(np.median(v))) for k, v in
                                              sorted(plates.items(), key=lambda kv: int(kv[0][5:]))),
        ceiling_definition=("ceiling MAE = mean |Δ1 − Δ2| / √2 over conditions measured on two plates: the error "
                            "left to a predictor that knew each condition's reproducible change exactly; room = "
                            "no-change MAE − ceiling MAE"))


def markdown(res):
    v = res["vehicle_against_vehicle"]
    lines = ["# Plate repeatability of the cell-state changes (post hoc)", "",
             f"Status: {res['status']}.", "",
             "## Vehicle against vehicle", ""]
    if v:
        lines += [f"Two DMSO wells of the same plate and cell line ({v['pairs']} pairs on {v['plates']} plates) differ "
                  f"by {v['mean_absolute_difference_pp']:.2f} pp on average (SD {v['sd_pp']:.2f} pp). Cell sampling "
                  f"alone explains an SD of {v['sampling_sd_pp']:.2f} pp; the well-to-well remainder is "
                  f"{v['well_to_well_sd_beyond_sampling_pp']:.2f} pp.", ""]
    lines += ["## Same condition on two plates", "",
              "| Set | Conditions | Treatments | r | Mean abs. replicate difference (pp) | No change MAE (pp) | Ceiling MAE (pp) | Room (pp) |",
              "|---|---:|---:|---|---:|---:|---:|---|"]
    for name, a in res["replicate_agreement"].items():
        ci = a["interval_95"]
        lines.append(f"| {name} | {a['conditions']:,} | {a['treatments']:,} | {a['r']:.2f} ({ci['r'][0]:.2f} to "
                     f"{ci['r'][1]:.2f}) | {a['mean_absolute_replicate_difference_pp']:.2f} | {a['no_change_mae_pp']:.2f} | "
                     f"{a['ceiling_mae_pp']:.2f} | {a['room_pp']:.2f} ({ci['room_pp'][0]:.2f} to {ci['room_pp'][1]:.2f}) |")
    lines += ["", res["ceiling_definition"] + ". Intervals resample treatments.", ""]
    s = res["shared_plate_line_offset"]
    if s:
        lines += ["## Offsets shared within a plate and cell line", "",
                  f"Intraclass correlation {s['icc']:.2f} over {s['groups']} (plate, line) groups with at least "
                  f"{MIN_GROUP} treatments: an SD of {s['between_sd_pp']:.2f} pp is common to every treatment of a "
                  f"plate and line, against {s['within_sd_pp']:.2f} pp within it.", ""]
    o = res["plates_6_14_offset_removed"]
    if o:
        before = res["replicate_agreement"].get("plates 6 and 14 (designed replicate pair, 5 uM)", {}).get("r")
        lines += [f"After removing that offset (descriptive only), plates 6 and 14 agree at r = {o['r']:.2f}"
                  + (f" ({before:.2f} before)" if before is not None else "")
                  + ": part of their agreement is a shift of a cell line shared by many treatments on both plates.",
                  ""]
    lines += ["Median change by plate (pp): " + ", ".join(f"{k} {v:+.2f}" for k, v in
                                                         res["median_change_by_plate_pp"].items()), ""]
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--boot", type=int, default=N_BOOT)
    args = ap.parse_args(argv)
    cond, pred = LOCAL_DIR / "conditions.json.gz", LOCAL_DIR / "predictions.json.gz"
    if not (cond.exists() and pred.exists()):
        print("run python src/cell_state.py run first (local files missing)", file=sys.stderr)
        return 2
    with gzip.open(cond, "rt") as f:
        rows = json.load(f)["rows"]
    with gzip.open(pred, "rt") as f:
        preds = json.load(f)
    res = analyze(rows, preds, args.boot)
    OUT_JSON.write_text(json.dumps(res, indent=1) + "\n")
    OUT_MD.write_text(markdown(res))
    print(markdown(res))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
