"""Read-only cell-state view for the workspace (Tahoe-100M cell-state task 1).

The workspace shows, for a chosen compound, dose and cell line:

- the control (matched DMSO vehicle, same plate and line) and treated distributions of the RNA-derived
  state: phase composition and S and G2/M score histograms;
- the measured change in cycling fraction (percentage points) next to the held-out predictions of the
  frozen cell-state models, each labelled as measured or predicted;
- the cells and the independently treated wells (replicate experiments) behind every number.

Data come from this machine only. After ``python src/cell_state.py run`` the view reads every eligible
condition from ``.data-cache/tahoe-cell-state-1``; in a fresh clone it shows the committed, source-linked
example (``experiments/tahoe-cell-state-1/example.json``) and the commands that import the rest. Nothing
here fits or refits a model, and no request leaves the machine.
"""

from __future__ import annotations

import gzip
import json
from collections import OrderedDict, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP_DIR = ROOT / "experiments" / "tahoe-cell-state-1"
EXAMPLE_PATH = EXP_DIR / "example.json"
COMPARE_DIR = ROOT / "examples" / "compare"     # committed two-line examples (src/compare_example.py)
RESULT_PATH = EXP_DIR / "result.json"
LOCAL_DIR = ROOT / ".data-cache" / "tahoe-cell-state-1"
CONDITIONS_PATH = LOCAL_DIR / "conditions.json.gz"
PREDICTIONS_PATH = LOCAL_DIR / "predictions.json.gz"
LINE_META = ROOT / ".data-cache" / "studies" / "tahoe-100m"

MODELS = ("M0_no_change", "M1_drug_dose", "M2_drug_dose_composition", "M2b_slope")
MODEL_LABELS = {"M0_no_change": "No change", "M1_drug_dose": "Drug and dose",
                "M2_drug_dose_composition": "Drug, dose and baseline state",
                "M2b_slope": "Drug, dose and baseline (slope)"}
PHASES = ("G1", "S", "G2M", "Undecided")
STATE_LABEL = ("RNA-derived state estimate: cycling = S or G2/M phase by the Tirosh et al. 2016 signature "
               "(Seurat cell-cycle scoring) in single-cell RNA; not a direct cell-cycle measurement")
IMPORT_COMMANDS = [
    "python src/cell_state.py select",
    "python src/cell_state.py reference --workers 6",
    "python src/cell_state.py stream --workers 6",
    "python src/cell_state.py run",
    "python src/cell_state.py example",
]


MIN_CELLS = 100           # registered eligibility: profiles per treated (well, line) and per vehicle pool
MIN_TRAINING = 5          # registered coverage: training conditions behind a held-out prediction
FROZEN_STATUS = ("the frozen checkpoint was refitted on every selected plate, so the compound, the cell line and "
                 "this condition are all in its training; a value from it here would be in-sample and is not shown")


class ViewRefused(ValueError):
    pass


def _relative(path):
    try:
        return str(Path(path).resolve().relative_to(ROOT))
    except ValueError:
        return Path(path).name


def _status(model, covered, p):
    if covered:
        return "held-out prediction"
    if model == "M0_no_change":
        return ("no change (0 pp) needs no training; shown for reference, outside the registered benchmark because "
                "the condition is not covered")
    n = int(p.get("training_conditions") or 0)
    return f"withheld: {n} training condition(s) remained (at least {MIN_TRAINING} needed)"


def _training_status(p):
    n = int(p.get("training_conditions") or 0)
    return OrderedDict(
        compound_and_dose=(f"in training: {n} conditions of the same drug and dose in "
                           f"{p.get('training_cell_lines', 0)} other cell lines, {p.get('training_wells', 0)} wells "
                           f"on {p.get('training_plates', 0)} other plate(s)" if n else
                           "not in training: no eligible condition of this drug and dose on another plate"),
        cell_line=("not in the training conditions of its own prediction (left out); its baseline comes from "
                   "parallel vehicle controls on the other plates" if not p.get("target_line_in_training")
                   else "IN TRAINING (should not happen)"),
        condition="not in training (its own plate and its own cell line were left out)",
        frozen_checkpoint=FROZEN_STATUS)


def _combined_status(experiments):
    status = [e["training_status"] for e in experiments]
    if len({json.dumps(s, sort_keys=True) for s in status}) == 1:
        return status[0]
    return OrderedDict(
        compound_and_dose="differs by plate; see each treated well: in training when other plates hold eligible "
                          "conditions of the same drug and dose",
        cell_line=status[0]["cell_line"], condition=status[0]["condition"], frozen_checkpoint=FROZEN_STATUS)


def _cycling(block):
    return (block["S"] + block["G2M"]) / block["n"] if block and block.get("n") else None


def _sum_blocks(blocks):
    if not blocks:
        return None
    out = {k: sum(b[k] for b in blocks) for k in ("n",) + PHASES}
    for key in ("hist_s", "hist_g2m"):
        width = len(blocks[0][key])
        out[key] = [sum(b[key][i] for b in blocks) for i in range(width)]
    return out


def _cell_names():
    names = {}
    for path in sorted(LINE_META.glob("*/metadata/cell_line_metadata.parquet")):
        try:
            import pyarrow.parquet as pq
            for r in pq.read_table(path, columns=["cell_name", "Cell_ID_Cellosaur"]).to_pylist():
                names.setdefault(r["Cell_ID_Cellosaur"], r["cell_name"])
        except Exception:                      # names are a convenience; identifiers are always shown
            pass
    return names


class CellStateData:
    """Every eligible Tahoe condition from local files, or the committed example in a fresh clone."""

    def __init__(self, conditions_path=CONDITIONS_PATH, predictions_path=PREDICTIONS_PATH,
                 example_path=EXAMPLE_PATH, result_path=RESULT_PATH, *, compare_dir=None):
        self.paths = dict(conditions=Path(conditions_path), predictions=Path(predictions_path),
                          example=Path(example_path), result=Path(result_path))
        # The committed two-line examples sit beside the committed example; a custom example path gets none.
        self.compare_dir = Path(compare_dir) if compare_dir is not None else \
            (COMPARE_DIR if Path(example_path) == EXAMPLE_PATH else None)
        self.examples = []
        self._loaded = False

    # -- loading -----------------------------------------------------------------
    def _load(self):
        if self._loaded:
            return
        self.rows, self.preds, self.edges, self.names = [], [], None, {}
        self.result = json.loads(self.paths["result"].read_text(encoding="utf-8")) if self.paths["result"].exists() else None
        if self.paths["conditions"].exists() and self.paths["predictions"].exists():
            with gzip.open(self.paths["conditions"], "rt", encoding="utf-8") as f:
                self.rows = json.load(f)["rows"]
            with gzip.open(self.paths["predictions"], "rt", encoding="utf-8") as f:
                self.preds = json.load(f)
            self.source = "local"
            self.names = _cell_names()
            if self.paths["example"].exists():
                self.edges = json.loads(self.paths["example"].read_text(encoding="utf-8")).get("histogram_edges")
        elif self.paths["example"].exists() or self._compare_examples():
            if self.paths["example"].exists():
                self._from_example(json.loads(self.paths["example"].read_text(encoding="utf-8")))
                self.examples.append(_relative(self.paths["example"]))
            self._add_compare_examples()
            self.source = "example"
        else:
            self.source = "none"
        if self.edges is None:
            self.edges = [round(-0.6 + 0.05 * i, 10) for i in range(41)]
        self._index()
        self._loaded = True

    def _from_example(self, ex):
        """Rows and predictions for the example's wells, rebuilt from the committed example file."""
        self.edges = ex.get("histogram_edges")
        self.names = {ex["cell_line"]: ex["cell_name"]}
        for e in ex["experiments"]:
            if e.get("held_out_prediction"):
                e["held_out_prediction"].setdefault("target_line_in_training", False)
            if e.get("treated"):
                self.rows.append({"sample": e["treated_well"], "plate": e["plate"], "drug": ex["drug"],
                                  "dose_uM": ex["dose_uM"], "vehicle": False, "cell_line": ex["cell_line"],
                                  **e["treated"]})
            if e.get("vehicle"):
                self.rows.append({"sample": "+".join(e["vehicle_wells"]), "vehicle_wells": e["vehicle_wells"],
                                  "plate": e["plate"], "drug": "DMSO_TF", "dose_uM": 0.0, "vehicle": True,
                                  "cell_line": ex["cell_line"], **e["vehicle"]})
            p = e.get("held_out_prediction")
            if p:
                self.preds.append({"sample": e["treated_well"], "plate": e["plate"], "drug": ex["drug"],
                                   "dose_uM": ex["dose_uM"], "cell_line": ex["cell_line"],
                                   "n_treated": e["treated"]["n"] if e.get("treated") else None,
                                   "n_vehicle": e["vehicle"]["n"] if e.get("vehicle") else None, **p})

    def _compare_examples(self):
        if self.compare_dir is None or not self.compare_dir.is_dir():
            return []
        out = []
        for path in sorted(self.compare_dir.glob("*.json")):
            ex = json.loads(path.read_text(encoding="utf-8"))
            if ex.get("endpoint") == "cycling":
                out.append((path, ex))
        return out

    def _add_compare_examples(self):
        """Rows and predictions of the committed two-line examples, already in the local import's format."""
        for path, ex in self._compare_examples():
            for line in ex["lines"]:
                self.rows.extend(line["rows"])
                self.preds.extend(line["predictions"])
                if line.get("cell_name"):
                    self.names.setdefault(line["cell_line"], line["cell_name"])
            if self.edges is None:
                self.edges = ex.get("histogram_edges")
            self.examples.append(_relative(path))

    def _index(self):
        self.vehicle = defaultdict(list)                     # (plate, line) -> vehicle rows
        self.treated = {}                                     # (sample, line) -> row
        self.treated_rows = defaultdict(list)                 # (drug, dose, line) -> treated rows, eligible or not
        self.well_cells = defaultdict(int)                    # sample -> profiles across every line (local only)
        self.well_lines = defaultdict(int)
        for r in self.rows:
            if r["vehicle"]:
                self.vehicle[(r["plate"], r["cell_line"])].append(r)
            else:
                self.treated[(r["sample"], r["cell_line"])] = r
                self.treated_rows[(r["drug"], float(r["dose_uM"]), r["cell_line"])].append(r)
                self.well_cells[r["sample"]] += int(r["n"])
                self.well_lines[r["sample"]] += 1
        self.by_condition = defaultdict(list)                 # (drug, dose, line) -> prediction records
        for p in self.preds:
            self.by_condition[(p["drug"], float(p["dose_uM"]), p["cell_line"])].append(p)

    # -- public ------------------------------------------------------------------
    def options(self):
        self._load()
        out = []
        for (drug, dose, line), ps in sorted(self.by_condition.items()):
            covered = [p for p in ps if p.get("covered")]
            out.append(OrderedDict(drug=drug, dose_uM=dose, cell_line=line, cell_name=self.names.get(line),
                                   treated_wells=len(ps), plates=len({p["plate"] for p in ps}),
                                   supported=bool(covered),
                                   treated_cells=sum(int(p.get("n_treated") or 0) for p in ps)))
        return OrderedDict(
            source=self.source, state_label=STATE_LABEL, model_labels=MODEL_LABELS, conditions=out,
            n_conditions=len(out), n_supported=sum(1 for o in out if o["supported"]),
            import_commands=IMPORT_COMMANDS if self.source != "local" else [],
            note=("Every eligible condition from this machine's import of Tahoe-100M." if self.source == "local"
                  else "A fresh clone holds committed, source-linked examples (per-well aggregates only: "
                       f"{', '.join(self.examples)}). Run the import commands to load every eligible condition "
                       "(about 100 GB is read from the release; nothing is uploaded)."
                  if self.source == "example" else "No cell-state data on this machine."),
            examples=list(self.examples),
            benchmark=self._benchmark())

    def _benchmark(self):
        if not self.result:
            return None
        r = self.result
        p = r.get("primary", {})
        return OrderedDict(
            decision=p.get("decision"), metric="treatment-macro mean absolute error, percentage points",
            mae={m: (p.get(m) or {}).get("value") for m in MODELS},
            interval_95={m: (p.get(m) or {}).get("interval_95") for m in MODELS},
            covered_conditions=r.get("counts", {}).get("covered_conditions"),
            profiles_analyzed=r.get("profiles", {}).get("analyzed"),
            source="experiments/tahoe-cell-state-1/result.json")

    def view(self, drug, dose_uM, cell_line):
        self._load()
        try:
            dose = float(dose_uM)
        except (TypeError, ValueError):
            raise ViewRefused("The dose must be a number in µM") from None
        key = (drug, dose, cell_line)
        preds = self.by_condition.get(key)
        if not preds:
            raise ViewRefused("This compound, dose and cell line is not an eligible condition on this machine. "
                              "Pick one from the list; a condition needs at least 100 treated and 100 vehicle "
                              "profiles.")
        experiments = []
        for p in sorted(preds, key=lambda q: q["plate"]):
            t = self.treated.get((p["sample"], cell_line))
            vrows = self.vehicle.get((p["plate"], cell_line), [])
            v = _sum_blocks(vrows)
            vehicle_wells = sorted({w for r in vrows for w in (r.get("vehicle_wells") or [r["sample"]])})
            ct, cv = _cycling(t), _cycling(v)
            covered, measured = bool(p.get("covered")), p.get("measured_delta_pp")
            predicted = {m: p.get(m) for m in MODELS}
            if not covered and measured is not None:
                predicted["M0_no_change"] = 0.0        # needs no training; shown, but outside the benchmark
            experiments.append(OrderedDict(
                plate=p["plate"], treated_well=p["sample"], vehicle_wells=vehicle_wells,
                treated={k: t[k] for k in ("n",) + PHASES + ("hist_s", "hist_g2m")} if t else None,
                vehicle={k: v[k] for k in ("n",) + PHASES + ("hist_s", "hist_g2m")} if v else None,
                cycling_treated=ct, cycling_vehicle=cv,
                measured_delta_pp=measured,
                predicted_delta_pp=predicted,
                absolute_error_pp={m: (abs(predicted[m] - measured) if predicted[m] is not None
                                       and measured is not None else None) for m in MODELS},
                prediction_status={m: _status(m, covered, p) for m in MODELS},
                covered=covered, training_conditions=p.get("training_conditions"),
                training=OrderedDict(conditions=p.get("training_conditions"), wells=p.get("training_wells"),
                                     plates=p.get("training_plates"), cell_lines=p.get("training_cell_lines"),
                                     treated_profiles=p.get("training_treated_profiles"),
                                     target_line_in_training=bool(p.get("target_line_in_training"))),
                training_status=_training_status(p),
                baseline_cycling_fraction=p.get("baseline"),
                replicate_delta_pp=p.get("replicate_delta_pp")))
        used = {e["treated_well"] for e in experiments}
        not_eligible = []
        for r in sorted(self.treated_rows.get(key, []), key=lambda q: (q["plate"], q["sample"])):
            if r["sample"] in used:
                continue
            vrows = self.vehicle.get((r["plate"], cell_line), [])
            v_n = sum(int(x["n"]) for x in vrows)
            reasons = []
            if int(r["n"]) < MIN_CELLS:
                reasons.append(f"{int(r['n'])} treated profile(s) of this line in the well (at least {MIN_CELLS} needed)")
            if v_n < MIN_CELLS:
                reasons.append(f"{v_n} vehicle profile(s) of this line on the plate (at least {MIN_CELLS} needed)")
            not_eligible.append(OrderedDict(
                plate=r["plate"], treated_well=r["sample"], treated_cells=int(r["n"]),
                well_profiles_all_lines=self.well_cells.get(r["sample"]) if self.source == "local" else None,
                well_cell_lines=self.well_lines.get(r["sample"]) if self.source == "local" else None,
                vehicle_wells=sorted({w for x in vrows for w in (x.get("vehicle_wells") or [x["sample"]])}),
                vehicle_cells=v_n,
                reason="; ".join(reasons) or "not an eligible condition"))
        treated_cells = sum(e["treated"]["n"] for e in experiments if e["treated"])
        vehicle_cells = sum(e["vehicle"]["n"] for e in experiments if e["vehicle"])
        measured = [e["measured_delta_pp"] for e in experiments if e["measured_delta_pp"] is not None]
        mean = lambda xs: sum(xs) / len(xs) if xs else None  # noqa: E731
        predicted = {m: mean([e["predicted_delta_pp"][m] for e in experiments
                              if e["covered"] and e["predicted_delta_pp"][m] is not None]) for m in MODELS}
        abs_err = {m: mean([e["absolute_error_pp"][m] for e in experiments
                            if e["covered"] and e["absolute_error_pp"][m] is not None]) for m in MODELS}
        return OrderedDict(
            drug=drug, dose_uM=dose, cell_line=cell_line, cell_name=self.names.get(cell_line),
            source=self.source, state_label=STATE_LABEL, histogram_edges=self.edges,
            supported=any(e["covered"] for e in experiments),
            experiments=experiments,
            not_eligible=not_eligible,
            summary=OrderedDict(
                treated_wells=len(experiments), plates=len({e["plate"] for e in experiments}),
                vehicle_wells=len({w for e in experiments for w in e["vehicle_wells"]}),
                treated_cells=treated_cells, vehicle_cells=vehicle_cells,
                covered_treated_wells=sum(1 for e in experiments if e["covered"]),
                not_eligible_treated_wells=len(not_eligible),
                measured_delta_pp_mean=mean(measured), predicted_delta_pp_mean=predicted,
                absolute_error_pp_mean=abs_err,
                means_over="covered held-out predictions only (the registered benchmark)"),
            training_status=_combined_status(experiments),
            vehicle_label="parallel vehicle controls: DMSO wells of the same plate and cell line, profiled at the same "
                          "24 h endpoint",
            model_labels=MODEL_LABELS,
            how_predicted=("Held out: each prediction was made with the condition's own plate and its own cell "
                           "line removed from training. Inputs are the drug, the dose and the line's cycling "
                           "fraction in vehicle wells of the other plates (before treatment); the treated "
                           "expression is only the outcome."),
            release_link="https://huggingface.co/datasets/tahoebio/Tahoe-100M/tree/"
                         "349e2a55f5538a3e73b32a06c6bdd8e9e87011e8",
            reproduce=IMPORT_COMMANDS)


def _strip_histograms(obj):
    if isinstance(obj, dict):
        return OrderedDict((k, _strip_histograms(v)) for k, v in obj.items()
                           if k not in ("hist_s", "hist_g2m", "histogram_edges"))
    if isinstance(obj, list):
        return [_strip_histograms(x) for x in obj]
    return obj


def main(argv=None):
    """Print the same JSON the workspace tab receives, from this machine's files only."""
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--drug", help="compound name as in the release, e.g. Abemaciclib")
    ap.add_argument("--dose", help="dose in µM, e.g. 0.05")
    ap.add_argument("--line", help="Cellosaurus id, e.g. CVCL_0023 (A549)")
    ap.add_argument("--options", action="store_true", help="list the eligible conditions instead")
    ap.add_argument("--histograms", action="store_true", help="include the score histograms")
    args = ap.parse_args(argv)
    data = CellStateData()
    if args.options:
        out = data.options()
    else:
        if not (args.drug and args.dose and args.line):
            ap.error("give --drug, --dose and --line, or --options")
        try:
            out = data.view(args.drug, args.dose, args.line)
        except ViewRefused as exc:
            print(json.dumps({"refused": str(exc)}, indent=1))
            return 2
    print(json.dumps(out if args.histograms else _strip_histograms(out), indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
