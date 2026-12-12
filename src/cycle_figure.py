"""The scaling figure of cycle-response-1: development error against depth and against breadth.

    python src/cycle_figure.py                       # from experiments/cycle-response-1/development.json
    python src/cycle_figure.py --curves FILE --out FILE.svg

Four panels on one y axis (development treatment-macro MAE, percentage points): more cells from the same
wells, then more independent training drugs, cell lines and plates. Every point is an aggregate already in
development.json; the figure adds nothing and smooths nothing. Written as plain SVG, no plotting library.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[1]
DEVELOPMENT = ROOT / "experiments" / "cycle-response-1" / "development.json"
OUT = ROOT / "docs" / "images" / "cycle-response-scaling.svg"

LIGHT = {"surface": "#ffffff", "text": "#191919", "muted": "#666666", "grid": "#e6e6e6",
         "series": ["#257de0", "#f47230", "#00b894", "#f2a600"]}
DARK = {"surface": "#191919", "text": "#efefef", "muted": "#9c9c9c", "grid": "#333333",
        "series": ["#338ced", "#e76624", "#00a888", "#d28e05"]}
NAMES = {"no_change": "no change", "dose_mean": "dose mean", "structure_dose": "structure and dose",
         "structure_expression": "structure and expression", "gbm_structure_expression": "boosted trees",
         "plus_pathway": "plus pathway", "plus_dose_by_pathway": "plus dose by pathway",
         "baseline_encoder": "single-cell encoder", "morphology_pretraining": "morphology pretraining"}
PANELS = (("cells_per_well", "cells_per_well_cap", "Cells per well (cap)", "more cells, same wells"),
          ("training_drugs", "level", "Training drugs", "more independent drugs"),
          ("training_lines", "level", "Training cell lines", "more independent cell lines"),
          ("training_plates", "level", "Training plates", "more independent plates"))
W, H = 1040, 452
LEFT, TOP, PANEL_W, PANEL_H, GAP = 62, 118, 214, 240, 30


def marker(shape, x, y, cls):
    r = 4.5
    if shape == 0:
        return f'<circle class="{cls} ring" cx="{x:.1f}" cy="{y:.1f}" r="{r}"/>'
    if shape == 1:
        return f'<rect class="{cls} ring" x="{x - r + 0.5:.1f}" y="{y - r + 0.5:.1f}" width="{2 * r - 1}" height="{2 * r - 1}"/>'
    if shape == 2:
        pts = f"{x:.1f},{y - r - 0.5:.1f} {x + r + 0.5:.1f},{y + r - 0.5:.1f} {x - r - 0.5:.1f},{y + r - 0.5:.1f}"
    else:
        pts = f"{x:.1f},{y - r - 1:.1f} {x + r + 1:.1f},{y:.1f} {x:.1f},{y + r + 1:.1f} {x - r - 1:.1f},{y:.1f}"
    return f'<polygon class="{cls} ring" points="{pts}"/>'


def nice_ticks(lo, hi, target=5):
    span = max(hi - lo, 1e-9)
    step = 10 ** math.floor(math.log10(span / target))
    for m in (1, 2, 5, 10):
        if span / (step * m) <= target:
            step *= m
            break
    first = math.floor(lo / step) * step
    ticks = []
    v = first
    while v <= hi + step * 0.999:
        ticks.append(round(v, 10))
        v += step
    return ticks, step


def build(curves, title_note=""):
    models = [m for m in curves["models"]][:4]
    values = [row["macro_mae_pp"][m] for key, *_ in PANELS for row in curves[key] for m in models]
    ticks, step = nice_ticks(min(values), max(values))
    lo, hi = ticks[0], ticks[-1]
    decimals = max(0, -int(math.floor(math.log10(step)))) if step < 1 else 0

    def y_of(v):
        return TOP + PANEL_H - (v - lo) / (hi - lo) * PANEL_H

    css = [f"text{{font-family:system-ui,-apple-system,'Segoe UI',sans-serif;font-size:12px;fill:{LIGHT['text']}}}",
           f".bg{{fill:{LIGHT['surface']}}} .muted{{fill:{LIGHT['muted']}}} .grid{{stroke:{LIGHT['grid']};stroke-width:1}}",
           f".ring{{stroke:{LIGHT['surface']};stroke-width:2}} .line{{fill:none;stroke-width:2;stroke-linejoin:round;stroke-linecap:round}}",
           ".title{font-size:15px;font-weight:600} .panel{font-weight:600}"]
    for i, c in enumerate(LIGHT["series"]):
        css.append(f".s{i}{{fill:{c}}} .l{i}{{stroke:{c}}}")
    dark = [f"text{{fill:{DARK['text']}}} .bg{{fill:{DARK['surface']}}} .muted{{fill:{DARK['muted']}}} "
            f".grid{{stroke:{DARK['grid']}}} .ring{{stroke:{DARK['surface']}}}"]
    for i, c in enumerate(DARK["series"]):
        dark.append(f".s{i}{{fill:{c}}} .l{i}{{stroke:{c}}}")
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" role="img" '
           f'aria-labelledby="t d">',
           '<title id="t">Development error against cells per well and against independent drugs, cell lines and plates</title>',
           '<desc id="d">Four line panels sharing one vertical axis: treatment-macro mean absolute error in percentage '
           'points on the development folds. The numbers are in experiments/cycle-response-1/development.json.</desc>',
           "<style>" + " ".join(css) + " @media (prefers-color-scheme: dark){" + " ".join(dark) + "}</style>",
           f'<rect class="bg" width="{W}" height="{H}"/>',
           f'<text class="title" x="{LEFT}" y="28">Depth against breadth: development error as training data grows</text>',
           f'<text class="muted" x="{LEFT}" y="48">{escape("Treatment-macro MAE, percentage points; lower is better. " + title_note)}</text>']
    x = LEFT
    for i, m in enumerate(models):
        label = NAMES.get(m, m.replace("_", " "))
        out.append(f'<line class="line l{i}" x1="{x}" y1="70" x2="{x + 22}" y2="70"/>' + marker(i, x + 11, 70, f"s{i}"))
        out.append(f'<text x="{x + 30}" y="74">{escape(label)}</text>')
        x += 44 + 7.2 * len(label)
    for p, (key, level_key, axis, head) in enumerate(PANELS):
        x0 = LEFT + p * (PANEL_W + GAP)
        rows = curves[key]
        out.append(f'<text class="panel" x="{x0}" y="{TOP - 12}">{escape(head)}</text>')
        for t in ticks:
            y = y_of(t)
            out.append(f'<line class="grid" x1="{x0}" y1="{y:.1f}" x2="{x0 + PANEL_W}" y2="{y:.1f}"/>')
            if p == 0:
                out.append(f'<text class="muted" x="{x0 - 8}" y="{y + 4:.1f}" text-anchor="end">{t:.{decimals}f}</text>')
        xs = [x0 + 14 + j * (PANEL_W - 28) / max(1, len(rows) - 1) for j in range(len(rows))]
        for xj, row in zip(xs, rows):
            level = row[level_key]
            out.append(f'<text class="muted" x="{xj:.1f}" y="{TOP + PANEL_H + 18}" text-anchor="middle">'
                       f'{"all" if level is None else level}</text>')
        out.append(f'<text class="muted" x="{x0 + PANEL_W / 2:.1f}" y="{TOP + PANEL_H + 40}" text-anchor="middle">{escape(axis)}</text>')
        for i, m in enumerate(models):
            pts = [(xj, y_of(row["macro_mae_pp"][m])) for xj, row in zip(xs, rows)]
            out.append(f'<polyline class="line l{i}" points="' + " ".join(f"{a:.1f},{b:.1f}" for a, b in pts) + '"/>')
        for i, m in enumerate(models):                       # markers above every line
            for xj, row in zip(xs, rows):
                v = row["macro_mae_pp"][m]
                out.append(marker(i, xj, y_of(v), f"s{i}").replace(
                    "/>", f'><title>{escape(NAMES.get(m, m))}, {escape(axis.lower())} '
                          f'{"all" if row[level_key] is None else row[level_key]}: {v:.3f} pp</title>', 1)
                    + ("</circle>" if i == 0 else "</rect>" if i == 1 else "</polygon>"))
    out.append(f'<text class="muted" x="{LEFT}" y="{H - 14}">Each point: mean of {curves.get("seeds", 3)} random subsets, '
               f'scored on the same five held-out fold cells (of the 25 behind the comparison table). '
               f'"all" is every training row of the fold.</text>')
    out.append("</svg>")
    return "\n".join(out) + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--curves", help="a curves.json; default: the curves in the committed development.json")
    parser.add_argument("--out", default=str(OUT))
    parser.add_argument("--note", default="Tahoe-100M development block.")
    args = parser.parse_args(argv)
    if args.curves:
        curves = json.loads(Path(args.curves).read_text(encoding="utf-8"))
    else:
        curves = json.loads(DEVELOPMENT.read_text(encoding="utf-8")).get("scaling_curves")
        if not curves:
            raise SystemExit("development.json has no curves: run develop --stage curves, then report")
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(build(curves, args.note), encoding="utf-8")
    print(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
