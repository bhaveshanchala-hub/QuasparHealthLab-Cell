"""Committed two-line example for the workspace's Compare tab (RNA-defined cycling fraction, Tahoe-100M).

A fresh clone holds one committed Tahoe condition in one cell line (``experiments/tahoe-cell-state-1/example.json``),
which cannot show a comparison of two cell models. This module writes a second, separate example: one drug at one
dose in two cell lines, with every eligible treated well, the same-plate DMSO wells, the held-out cell-state
predictions and the literature records of the compound. It holds aggregates only (cell counts per phase and score
histograms per well), copied from this machine's import of the pinned Tahoe-100M release and the frozen literature
corpus. The registered experiment files are read, never changed.

Pair rule (fixed before any value of the pair was looked at):

- drug and dose: Topotecan (hydrochloride) at 0.5 µM, the condition of the committed literature example
  ``helped_or_misled`` (experiments/literature-evidence-1/example.json);
- cell model A: BT-474 (CVCL_0179), that example's cell line;
- cell model B: among the other lines at the same drug and dose whose every eligible treated well has a covered
  held-out prediction, the one with the most treated cells (ties: lowest Cellosaurus id). A data-completeness rule.

Commands:

    python src/compare_example.py build    # needs the local caches; writes examples/compare/<name>.json
    python src/compare_example.py check    # fresh clone: recomputes every measured change from the stored counts
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "examples" / "compare"
OUT_PATH = OUT_DIR / "tahoe-topotecan-bt474-sw480.json"
CELL_DIR = ROOT / ".data-cache" / "tahoe-cell-state-1"
LIT_DIR = ROOT / ".data-cache" / "literature-evidence-1"
LIT_EXAMPLE = ROOT / "experiments" / "literature-evidence-1" / "example.json"
CELL_EXAMPLE = ROOT / "experiments" / "tahoe-cell-state-1" / "example.json"
FORMAT = "qhl-compare-example/1"
RELEASE = "https://huggingface.co/datasets/tahoebio/Tahoe-100M/tree/349e2a55f5538a3e73b32a06c6bdd8e9e87011e8"
DRUG, DOSE, LINE_A = "Topotecan (hydrochloride)", 0.5, "CVCL_0179"
RULE = ("Drug and dose: the condition of the committed literature example 'helped_or_misled'. Cell model A: that "
        "example's cell line. Cell model B: among the other lines at the same drug and dose whose every eligible "
        "treated well has a covered held-out prediction, the one with the most treated cells (ties: lowest "
        "Cellosaurus id). The rule uses counts only; no measured change or prediction of the pair was read to choose.")
PHASES = ("G1", "S", "G2M", "Undecided")


def _digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _cycling(rows):
    n = sum(int(r["n"]) for r in rows)
    return (sum(int(r["S"]) + int(r["G2M"]) for r in rows) / n) if n else None


def recompute(example):
    """Measured change (pp) of every prediction record, from the stored phase counts alone."""
    out = []
    for line in example["lines"]:
        treated = {r["sample"]: r for r in line["rows"] if not r["vehicle"]}
        for p in line["predictions"]:
            vehicle = [r for r in line["rows"] if r["vehicle"] and r["plate"] == p["plate"]]
            ct, cv = _cycling([treated[p["sample"]]]), _cycling(vehicle)
            out.append(OrderedDict(cell_line=line["cell_line"], plate=p["plate"], sample=p["sample"],
                                   stored=p["measured_delta_pp"],
                                   recomputed=None if ct is None or cv is None else 100.0 * (ct - cv)))
    return out


def build(cell_dir=CELL_DIR, lit_dir=LIT_DIR, out_path=OUT_PATH):
    lit_example = json.loads(LIT_EXAMPLE.read_text(encoding="utf-8"))["helped_or_misled"]
    assert (lit_example["drug"], float(lit_example["dose_uM"]), lit_example["cell_line"]) == (DRUG, DOSE, LINE_A)
    with gzip.open(cell_dir / "conditions.json.gz", "rt", encoding="utf-8") as f:
        rows = json.load(f)["rows"]
    with gzip.open(cell_dir / "predictions.json.gz", "rt", encoding="utf-8") as f:
        preds = json.load(f)
    at = [p for p in preds if p["drug"] == DRUG and float(p["dose_uM"]) == DOSE]
    by_line = {}
    for p in at:
        by_line.setdefault(p["cell_line"], []).append(p)
    eligible = {line: ps for line, ps in by_line.items() if line != LINE_A and all(p.get("covered") for p in ps)}
    cells = {line: sum(int(p.get("n_treated") or 0) for p in ps) for line, ps in eligible.items()}
    line_b = sorted(cells, key=lambda line: (-cells[line], line))[0]
    names = {}
    for path in sorted((ROOT / ".data-cache" / "studies" / "tahoe-100m").glob("*/metadata/cell_line_metadata.parquet")):
        import pyarrow.parquet as pq
        for r in pq.read_table(path, columns=["cell_name", "Cell_ID_Cellosaur"]).to_pylist():
            names.setdefault(r["Cell_ID_Cellosaur"], r["cell_name"])
    lines = []
    for line in (LINE_A, line_b):
        ps = sorted(by_line[line], key=lambda p: p["plate"])
        treated = [r for r in rows if not r["vehicle"] and r["drug"] == DRUG and float(r["dose_uM"]) == DOSE
                   and r["cell_line"] == line]
        plates = sorted({r["plate"] for r in treated})
        vehicle = [r for r in rows if r["vehicle"] and r["cell_line"] == line and r["plate"] in plates]
        lines.append(OrderedDict(cell_line=line, cell_name=names.get(line), role="A" if line == LINE_A else "B",
                                 rows=sorted(treated, key=lambda r: (r["plate"], r["sample"]))
                                 + sorted(vehicle, key=lambda r: (r["plate"], r["sample"])),
                                 predictions=ps))
    with gzip.open(lit_dir / "evidence-index.json.gz", "rt", encoding="utf-8") as f:
        index = json.load(f)
    with gzip.open(lit_dir / "predictions.json.gz", "rt", encoding="utf-8") as f:
        lit_preds = [p for p in json.load(f) if p["drug"] == DRUG and float(p["dose_uM"]) == DOSE
                     and p["cell_line"] in (LINE_A, line_b)]
    key = lit_example["compound_key"]
    example = OrderedDict(
        format=FORMAT, endpoint="cycling", synthetic=False,
        title=f"{DRUG} at {DOSE} µM in {names.get(LINE_A)} and {names.get(line_b)} (Tahoe-100M)",
        drug=DRUG, dose_uM=DOSE, release=RELEASE,
        selection=OrderedDict(rule=RULE, a=LINE_A, b=line_b, lines_considered=len(eligible) + 1,
                              treated_cells_b=cells[line_b]),
        what=("Aggregates only: cells per RNA-derived phase and S and G2/M score histograms per well, the same-plate "
              "DMSO wells, the held-out cell-state predictions, and the compound's literature records. No "
              "single-cell profile."),
        histogram_edges=json.loads(CELL_EXAMPLE.read_text(encoding="utf-8"))["histogram_edges"],
        lines=lines,
        literature=OrderedDict(compound_key=key, entry=index[key], predictions=sorted(
            lit_preds, key=lambda p: (p["cell_line"] != LINE_A, p["plate"]))),
    )
    for check in recompute(example):
        assert check["recomputed"] is not None and abs(check["recomputed"] - check["stored"]) < 1e-9, check
    example["sha256"] = OrderedDict(lines=_digest(example["lines"]), literature=_digest(example["literature"]))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(example, indent=1) + "\n", encoding="utf-8")
    return example


def check(path=OUT_PATH, cell_dir=CELL_DIR):
    example = json.loads(Path(path).read_text(encoding="utf-8"))
    problems = []
    if example.get("format") != FORMAT:
        problems.append(f"format is {example.get('format')}")
    for part in ("lines", "literature"):
        if _digest(example[part]) != example["sha256"][part]:
            problems.append(f"{part} do not hash to the recorded digest")
    rows = recompute(example)
    for r in rows:
        if r["recomputed"] is None or abs(r["recomputed"] - r["stored"]) > 1e-9:
            problems.append(f"{r['cell_line']} {r['plate']}: stored {r['stored']} recomputed {r['recomputed']}")
    against_local = None
    if (cell_dir / "predictions.json.gz").exists():
        with gzip.open(cell_dir / "predictions.json.gz", "rt", encoding="utf-8") as f:
            local = {(p["sample"], p["cell_line"]): p for p in json.load(f)
                     if p["drug"] == example["drug"] and float(p["dose_uM"]) == example["dose_uM"]}
        stored = [(p["sample"], line["cell_line"], p) for line in example["lines"] for p in line["predictions"]]
        against_local = all(local.get((s, c)) == p for s, c, p in stored)
        if not against_local:
            problems.append("the stored predictions differ from this machine's local import")
    return OrderedDict(file=str(Path(path).relative_to(ROOT)), ok=not problems, problems=problems,
                       measured_changes=rows, matches_local_import=against_local)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="command", required=True)
    sub.add_parser("build", help="write the example from this machine's local caches")
    sub.add_parser("check", help="verify the committed example (works in a fresh clone)")
    args = ap.parse_args(argv)
    if args.command == "build":
        ex = build()
        print(json.dumps({"written": str(OUT_PATH.relative_to(ROOT)), "selection": ex["selection"],
                          "sha256": ex["sha256"]}, indent=1))
        return 0
    result = check()
    print(json.dumps(result, indent=1))
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
