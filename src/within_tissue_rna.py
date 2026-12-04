"""Within-tissue RNA experiment: does baseline RNA order two same-tissue cell lines at one known drug and dose?

The question (experiments/within-tissue-rna-1/plan.json): for two cell lines
from the same tissue that receive the same known drug at the same dose, does a
model that reads the lines' baseline RNA (E2) order their measured responses
better than a model that knows only the drug, the dose and the tissue (E1)?
E1 gives every line of one tissue the same value at a drug and dose, so it
ties every such pair; what E2 orders correctly beyond a tie is what RNA adds.

    python src/within_tissue_rna.py plates     # local: per-plate values from the GDSC2 raw archive, for the
                                               # replicate ceiling; every saved label must be reproduced
    python src/within_tissue_rna.py run        # the planned analysis on the saved labels; writes the aggregate
                                               # result (experiments/within-tissue-rna-1/result.json and .md)
    python src/within_tissue_rna.py rehearse   # the same analysis on synthetic labels; needs no data

Nothing is fitted. Labels are read from external test 1's saved file; its
one-time scoring command is not run. Only aggregates are written to the
repository; per-plate values stay in .data-cache/within-tissue-rna-1.
"""

import argparse
import csv
import gzip
import hashlib
import json
import math
import subprocess
import sys
from collections import Counter, OrderedDict, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import external_test as xt  # noqa: E402

EXP_DIR = ROOT / "experiments" / "within-tissue-rna-1"
PLAN_PATH = EXP_DIR / "plan.json"
RESULT_PATH = EXP_DIR / "result.json"
RESULT_MD = EXP_DIR / "result.md"
LOCAL_DIR = ROOT / ".data-cache" / "within-tissue-rna-1"
PLATES_PATH = LOCAL_DIR / "plate-values.csv.gz"
LABELS_PATH = xt.LOCAL_DIR / "labels.csv.gz"
MODEL_CSV = ROOT / ".data-cache" / "depmap-24q4" / "model" / "Model.csv"
PLAN_FORMAT = "qhl-within-tissue-rna-plan/1"
RESULT_FORMAT = "qhl-within-tissue-rna-result/1"

MODELS = ("E0_dose_median", "E1_tissue", "E2_expression", "E3a_full_without_dose_expression")
RNA, COMPARATOR = "E2_expression", "E1_tissue"
FLOORS = (-10, -5)
TIE = 1e-9
SIZE_BINS = ((0.0, 0.25), (0.25, 1.0), (1.0, math.inf))
PUBLISHED_PAIR = {"gdsc_drug_id": "1259", "gdsc_conc_uM": "0.0100052698506632",
                  "cells": {"SIDM00652": "NCI-H1105", "SIDM00698": "NCI-H146"}}


def sha256_file(path):
    return xt.sha256_file(path)


def utc_now():
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def load_plan(path=PLAN_PATH):
    plan = json.loads(Path(path).read_text(encoding="utf-8"))
    if plan.get("format") != PLAN_FORMAT:
        raise ValueError(f"{path} is not a plan of format {PLAN_FORMAT}")
    return plan


# ---------------------------------------------------------------------------
# Rows, strata and pairs
# ---------------------------------------------------------------------------
def stratum_key(row):
    return xt.group_key(row) + (row["oncotree_lineage"],)


class Table:
    """Scored rows as arrays: labels per floor, predictions per model, donor, compound and stratum indices."""

    def __init__(self, cohort, predictions, labels, disease=None, plates=None):
        disease = disease or {}
        keep = [r for r in cohort if r["row_id"] in labels[FLOORS[0]] and r["row_id"] in predictions
                and all(_finite(predictions[r["row_id"]].get(m)) for m in MODELS)]
        self.excluded = len(cohort) - len(keep)
        self.rows = keep
        self.ids = [r["row_id"] for r in keep]
        self.y = {f: np.array([labels[f][i] for i in self.ids], dtype=np.float64) for f in FLOORS if f in labels}
        self.pred = {m: np.array([float(predictions[i][m]) for i in self.ids], dtype=np.float64) for m in MODELS}
        self.donors = sorted({r["donor_group"] for r in keep})
        self.compounds = sorted({r["prism_broad_id"] for r in keep})
        keys = sorted({stratum_key(r) for r in keep})
        index = {k: n for n, k in enumerate(keys)}
        self.strata = keys
        donor_ix = {d: n for n, d in enumerate(self.donors)}
        compound_ix = {c: n for n, c in enumerate(self.compounds)}
        self.donor = np.array([donor_ix[r["donor_group"]] for r in keep], dtype=np.int64)
        self.compound = np.array([compound_ix[r["prism_broad_id"]] for r in keep], dtype=np.int64)
        self.stratum = np.array([index[stratum_key(r)] for r in keep], dtype=np.int64)
        self.dose_code = np.array([r["dose_code"] for r in keep])
        self.lineage = np.array([r["oncotree_lineage"] for r in keep])
        self.role = np.array([r["prism_role_of_donor"] for r in keep])
        self.disease = np.array([disease.get(r["depmap_id"], "") for r in keep])
        self.plates = plates            # {row_id: [(barcode, [normalized well values])]} or None

    def pairs(self):
        """All pairs of rows within a stratum whose donor groups differ: ``(I, J, same_donor_skipped)``."""
        order = np.argsort(self.stratum, kind="stable")
        bounds = np.flatnonzero(np.diff(self.stratum[order])) + 1
        I, J, skipped = [], [], 0
        for members in np.split(order, bounds):
            if len(members) < 2:
                continue
            a, b = np.triu_indices(len(members), k=1)
            i, j = members[a], members[b]
            different = self.donor[i] != self.donor[j]
            skipped += int((~different).sum())
            I.append(i[different])
            J.append(j[different])
        if not I:
            return np.zeros(0, np.int64), np.zeros(0, np.int64), skipped
        return np.concatenate(I), np.concatenate(J), skipped


def _finite(text):
    try:
        return math.isfinite(float(text))
    except (TypeError, ValueError):
        return False


def pair_scores(p, y, I, J, tie=TIE):
    """``(score, scored)``: 1 same order, 0 opposite, 0.5 predicted tie; pairs with equal labels are not scored."""
    dy = y[I] - y[J]
    dp = p[I] - p[J]
    score = np.where(np.abs(dp) <= tie, 0.5, (np.sign(dp) == np.sign(dy)).astype(np.float64))
    return score, dy != 0


def macro(score, weight, compound, n_compounds):
    """Mean over a compound's pairs (weighted), then over compounds with positive weight: ``(value, compounds)``."""
    den = np.bincount(compound, weights=weight, minlength=n_compounds)
    num = np.bincount(compound, weights=weight * score, minlength=n_compounds)
    ok = den > 0
    return (float(np.mean(num[ok] / den[ok])) if ok.any() else math.nan), int(ok.sum())


def per_compound(score, weight, compound, n_compounds):
    den = np.bincount(compound, weights=weight, minlength=n_compounds)
    num = np.bincount(compound, weights=weight * score, minlength=n_compounds)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / np.where(den > 0, den, 1.0), np.nan)


def interval(draws):
    draws = np.asarray([d for d in draws if math.isfinite(d)], dtype=np.float64)
    if not len(draws):
        return None
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return [float(lo), float(hi)]


class Subset:
    """A set of scored pairs and the score series to bootstrap on it."""

    def __init__(self, name, mask, I, J, table, series, n_compounds):
        self.name = name
        self.dI = table.donor[I[mask]]
        self.dJ = table.donor[J[mask]]
        self.compound = table.compound[I[mask]]
        self.series = {k: v[mask] for k, v in series.items()}
        self.n_compounds = n_compounds
        self.pairs = int(mask.sum())
        self.compounds_with_pairs = int(len(np.unique(self.compound)))
        self.donors_with_pairs = int(len(np.unique(np.concatenate([self.dI, self.dJ])))) if self.pairs else 0
        self.draws = defaultdict(list)
        self.compound_draws = []

    def point(self):
        w = np.ones(self.pairs)
        return {k: macro(s, w, self.compound, self.n_compounds)[0] for k, s in self.series.items()}

    def draw(self, counts, keep_per_compound=None):
        w = (counts[self.dI] * counts[self.dJ]).astype(np.float64)
        den = np.bincount(self.compound, weights=w, minlength=self.n_compounds)
        ok = den > 0
        for k, s in self.series.items():
            num = np.bincount(self.compound, weights=w * s, minlength=self.n_compounds)
            self.draws[k].append(float(np.mean(num[ok] / den[ok])) if ok.any() else math.nan)
        if keep_per_compound:
            self.compound_draws.append(per_compound(self.series[keep_per_compound], w, self.compound,
                                                    self.n_compounds))

    def summary(self):
        point = self.point()
        out = {"pairs": self.pairs, "compounds": self.compounds_with_pairs, "donor_groups": self.donors_with_pairs}
        for k, v in point.items():
            out[k] = {"value": v, "interval_95": interval(self.draws[k]) if self.draws[k] else None}
        return out


def series_for(table, I, J, floor, models=MODELS):
    """Pair scores of each model and the E2 - E1, E3a - E1 and E0 - E1 differences, plus the scored mask."""
    y = table.y[floor]
    scores, scored = {}, None
    for m in models:
        scores[m], scored = pair_scores(table.pred[m], y, I, J)
    series = OrderedDict((m, scores[m]) for m in models)
    for m in ("E2_expression", "E3a_full_without_dose_expression", "E0_dose_median"):
        if m in scores and COMPARATOR in scores:
            series[f"{m}_minus_{COMPARATOR}"] = scores[m] - scores[COMPARATOR]
    return series, scored


def decision(primary, plan):
    rule = plan["primary"]["decision"]
    diff = primary["E2_expression_minus_E1_tissue"]
    lo, hi = diff["interval_95"] or (math.nan, math.nan)
    reasons = []
    if primary["compounds"] < rule["minimum_compounds"]:
        reasons.append(f"{primary['compounds']} compounds contribute a scored pair (minimum {rule['minimum_compounds']})")
    if primary["donor_groups"] < rule["minimum_donor_groups"]:
        reasons.append(f"{primary['donor_groups']} donor groups contribute a scored pair "
                       f"(minimum {rule['minimum_donor_groups']})")
    if reasons:
        return "insufficient evidence", reasons
    if lo > 0:
        return "RNA helps order same-tissue pairs", [f"95% interval {lo:+.4f} to {hi:+.4f} lies above 0"]
    if hi < 0:
        return "RNA orders same-tissue pairs worse than a tie", [f"95% interval {lo:+.4f} to {hi:+.4f} lies below 0"]
    return "not demonstrated", [f"95% interval {lo:+.4f} to {hi:+.4f} includes 0"]


# ---------------------------------------------------------------------------
# Replicate plates
# ---------------------------------------------------------------------------
def build_plate_values(raw_path, cohort_rows, plan_labels):
    """Per-plate normalized well values of each cohort row, by external test 1's label rule.

    The same rule as ``external_test.build_labels`` (plate metadata check, NC-1 and B means over at least
    ``min_control_wells`` wells each, NC-1 above B, back-fill conflicts dropped), kept per plate:
    ``{row_id: [(barcode, [values])]}``.
    """
    min_wells = plan_labels["min_control_wells"]
    wanted = {(r["sanger_model_id"], r["gdsc_drug_id"], float(r["gdsc_conc_uM"]), r["assay"], r["duration_days"]):
              r["row_id"] for r in cohort_rows}
    drug_ids = {r["gdsc_drug_id"] for r in cohort_rows}
    models = {r["sanger_model_id"] for r in cohort_rows}
    out = defaultdict(list)
    for barcode, plate, wells in xt.iter_plates(raw_path, read_intensity=True):
        if xt.plate_problem(plate) is not None:
            continue
        model = next(iter(plate["SANGER_MODEL_ID"]))
        if model not in models:
            continue
        assay, duration = next(iter(plate["ASSAY"])), next(iter(plate["DURATION"]))
        negative, blank, drug_wells = [], [], []
        for rows in wells.values():
            kind, row = xt.classify_well(rows)
            if kind in ("negative_control", "blank"):
                value = xt._intensity(row[3])
                if value is not None:
                    (negative if kind == "negative_control" else blank).append(value)
            elif kind == "drug" and row[1] in drug_ids:
                conc = xt.parse_conc(row[2])
                key = (model, row[1], conc, assay, duration)
                if conc is None or key not in wanted:
                    continue
                value = xt._intensity(row[3])
                if value is None:
                    continue
                others = {xt._intensity(r[3]) for r in rows if r is not row}
                if any(o is not None and o != value for o in others):
                    continue
                drug_wells.append((wanted[key], value))
        if not drug_wells or len(negative) < min_wells or len(blank) < min_wells:
            continue
        negative_mean, blank_mean = sum(negative) / len(negative), sum(blank) / len(blank)
        if not negative_mean > blank_mean:
            continue
        span = negative_mean - blank_mean
        on_plate = defaultdict(list)
        for row_id, value in drug_wells:
            on_plate[row_id].append((value - blank_mean) / span)
        for row_id, values in on_plate.items():
            out[row_id].append((barcode, values))
    return dict(out)


def plate_log2(values, floor_log2):
    floor = 2.0 ** floor_log2
    return xt._median([math.log2(max(v, floor)) for v in values])


def label_from_plates(plates, floor_log2):
    return xt._median([plate_log2(values, floor_log2) for _barcode, values in plates])


def halves(plates, floor_log2):
    """Half A (1st, 3rd, ... plate by barcode) and half B (2nd, 4th, ...) values, or ``None`` for one plate."""
    if len(plates) < 2:
        return None
    ordered = sorted(plates, key=lambda p: (len(p[0]), p[0]))
    a = xt._median([plate_log2(v, floor_log2) for _b, v in ordered[0::2]])
    b = xt._median([plate_log2(v, floor_log2) for _b, v in ordered[1::2]])
    return a, b


def check_plates(plates, labels):
    """Largest difference between the per-plate rebuild and the saved labels, per floor, and rows missing."""
    out = {}
    for f, saved in labels.items():
        missing = [r for r in saved if r not in plates]
        diffs = [abs(label_from_plates(plates[r], f) - v) for r, v in saved.items() if r in plates]
        out[str(f)] = {"rows_compared": len(diffs), "rows_missing": len(missing),
                       "largest_difference": max(diffs) if diffs else None}
    return out


def write_plate_values(plates, path=PLATES_PATH):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["row_id", "barcode", "values"])
        for row_id in sorted(plates):
            for barcode, values in plates[row_id]:
                writer.writerow([row_id, barcode, ";".join(repr(v) for v in values)])


def read_plate_values(path=PLATES_PATH):
    out = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            out[row["row_id"]].append((row["barcode"], [float(v) for v in row["values"].split(";")]))
    return dict(out)


def read_primary_disease(path=MODEL_CSV):
    if not Path(path).exists():
        return None
    with open(path, encoding="utf-8", newline="") as handle:
        return {r["ModelID"]: r["OncotreePrimaryDisease"] for r in csv.DictReader(handle)
                if r.get("OncotreePrimaryDisease")}


# ---------------------------------------------------------------------------
# The analysis
# ---------------------------------------------------------------------------
def shuffled_within_strata(values, stratum, rng):
    out = values.copy()
    order = np.lexsort((rng.random(len(values)), stratum))
    by_stratum = np.argsort(stratum, kind="stable")
    out[by_stratum] = values[order]
    return out


def standardized_within_strata(values, stratum):
    out = np.zeros_like(values)
    for s in np.unique(stratum):
        idx = np.flatnonzero(stratum == s)
        sd = values[idx].std()
        out[idx] = (values[idx] - values[idx].mean()) / sd if sd > 0 else 0.0
    return out


def analyze(table, plan, n_boot=None, seed=None, log=print):
    """Every number of the result, from a ``Table``. Point estimates use each pair once; intervals use the
    donor bootstrap of the plan."""
    quiet = log is None
    log = log or (lambda *a, **k: None)
    boot = plan["primary"]["uncertainty"]
    n_boot = boot["draws"] if n_boot is None else n_boot
    seed = boot["seed"] if seed is None else seed
    I, J, same_donor = table.pairs()
    n_c = len(table.compounds)
    primary_floor = FLOORS[0]
    series, scored = series_for(table, I, J, primary_floor)
    dy = table.y[primary_floor][I] - table.y[primary_floor][J]
    subsets = OrderedDict()

    secondary_keys = (RNA, COMPARATOR, f"{RNA}_minus_{COMPARATOR}")

    def add(name, mask, s=None, keys=secondary_keys):
        chosen = s if s is not None else OrderedDict((k, series[k]) for k in keys)
        subsets[name] = Subset(name, mask, I, J, table, chosen, n_c)

    add("primary", scored, keys=tuple(series))
    for lo, hi in SIZE_BINS:
        add(f"size:{lo:g}-{hi:g}", scored & (np.abs(dy) >= lo) & (np.abs(dy) < hi))
    dose0 = table.dose_code[I] == "0"
    add("dose:code 0", scored & dose0)
    add("dose:other codes", scored & ~dose0)
    for lineage in sorted(set(table.lineage[I])):
        mask = scored & (table.lineage[I] == lineage)
        if len(np.unique(np.concatenate([table.donor[I[mask]], table.donor[J[mask]]]))) >= 10:
            add(f"lineage:{lineage}", mask)
    has_disease = (table.disease[I] != "") & (table.disease[J] != "")
    if has_disease.any():
        add("same primary disease", scored & has_disease & (table.disease[I] == table.disease[J]))
        add("different primary disease", scored & has_disease & (table.disease[I] != table.disease[J]))
    for role in ("frozen_holdout", "not_in_prism_split"):
        add(f"donors:{role}", scored & (table.role[I] == role) & (table.role[J] == role))
    if -5 in table.y:
        series5, scored5 = series_for(table, I, J, -5)
        add("floor -5", scored5, OrderedDict((k, series5[k]) for k in secondary_keys))

    rng = np.random.default_rng(seed)
    # Controls on the real predictions: shuffled E2 (no signal) and planted labels (known signal).
    shuffles = []
    for _ in range(20):
        p = shuffled_within_strata(table.pred[RNA], table.stratum, rng)
        s, ok = pair_scores(p, table.y[primary_floor], I, J)
        shuffles.append(macro(s[ok], np.ones(int(ok.sum())), table.compound[I[ok]], n_c)[0])
    planted_y = standardized_within_strata(table.pred[RNA], table.stratum) + rng.normal(0.0, 1.0, len(table.ids))
    ps, pok = pair_scores(table.pred[RNA], planted_y, I, J)
    add("control:planted", pok, {RNA: ps, f"{RNA}_minus_0.5": ps - 0.5})

    # Replicate ceiling: rows with two or more plates, half A against half B.
    ceiling = None
    if table.plates is not None:
        ya = np.full(len(table.ids), np.nan)
        yb = np.full(len(table.ids), np.nan)
        for n, row_id in enumerate(table.ids):
            h = halves(table.plates.get(row_id, []), primary_floor)
            if h is not None:
                ya[n], yb[n] = h
        both = np.isfinite(ya[I]) & np.isfinite(yb[I]) & np.isfinite(ya[J]) & np.isfinite(yb[J])
        da, db = ya[I] - ya[J], yb[I] - yb[J]
        unequal_halves = both & (np.nan_to_num(da) != 0) & (np.nan_to_num(db) != 0)
        mask = unequal_halves & scored
        agree = (np.sign(da) == np.sign(db)).astype(np.float64)
        e2a, _ = pair_scores(table.pred[RNA], np.nan_to_num(ya), I, J)
        e2b, _ = pair_scores(table.pred[RNA], np.nan_to_num(yb), I, J)
        e2_full = series[RNA]
        add("ceiling", mask, {"half_agreement": agree, "E2_against_one_half": (e2a + e2b) / 2.0,
                              "E2_against_full_label": e2_full})
        ceiling = {"rows_with_two_or_more_plates": int(np.isfinite(ya).sum()),
                   "pairs_dropped_for_equal_full_labels": int((unequal_halves & ~scored).sum())}

    log(f"{len(I):,} pairs; {int(scored.sum()):,} scored; {len(subsets)} subsets; {n_boot} draws")
    D = len(table.donors)
    for b in range(n_boot):
        counts = np.bincount(rng.integers(0, D, D), minlength=D)
        for name, subset in subsets.items():
            subset.draw(counts, keep_per_compound=f"{RNA}_minus_{COMPARATOR}" if name == "primary" else None)
        if not quiet and (b + 1) % 500 == 0:
            log(f"  draw {b + 1}/{n_boot}")

    primary = subsets["primary"].summary()
    verdict, reasons = decision({"compounds": primary["compounds"], "donor_groups": primary["donor_groups"],
                                 "E2_expression_minus_E1_tissue": primary["E2_expression_minus_E1_tissue"]}, plan)
    e1_untied = int((np.abs(table.pred[COMPARATOR][I] - table.pred[COMPARATOR][J]) > TIE)[scored].sum())

    p_point = per_compound(series[f"{RNA}_minus_{COMPARATOR}"][scored], np.ones(int(scored.sum())),
                           table.compound[I[scored]], n_c)
    stacked = np.array(subsets["primary"].compound_draws) if subsets["primary"].compound_draws else None
    rows = []
    for c, name in enumerate(table.compounds):
        if not math.isfinite(p_point[c]):
            continue
        iv = interval(stacked[:, c]) if stacked is not None else None
        rows.append({"prism_broad_id": name, "pairs": int((table.compound[I[scored]] == c).sum()),
                     "difference": float(p_point[c]), "interval_95": iv})
    per = {"comparison": f"{RNA}_minus_{COMPARATOR}", "rows": rows,
           "point_above_zero": sum(r["difference"] > 0 for r in rows),
           "point_below_zero": sum(r["difference"] < 0 for r in rows),
           "interval_above_zero": sum(1 for r in rows if r["interval_95"] and r["interval_95"][0] > 0),
           "interval_below_zero": sum(1 for r in rows if r["interval_95"] and r["interval_95"][1] < 0)}

    if ceiling is not None:
        c = subsets["ceiling"]
        ceiling.update(c.summary())
        r_draws = np.asarray(c.draws["half_agreement"])
        to_c = (lambda r: (1.0 + math.sqrt(max(0.0, 2.0 * r - 1.0))) / 2.0 if math.isfinite(r) else math.nan)
        r_point = ceiling["half_agreement"]["value"]
        ceiling["ceiling"] = {"value": to_c(r_point), "interval_95": interval([to_c(r) for r in r_draws]),
                              "formula": "(1 + sqrt(max(0, 2r - 1))) / 2"}

    published = published_pair(table, I, J, series, scored)
    secondary = OrderedDict((name, s.summary()) for name, s in subsets.items()
                            if name not in ("primary", "ceiling", "control:planted"))
    return {
        "rows": len(table.ids), "rows_excluded_without_label_or_prediction": table.excluded,
        "strata": len(table.strata), "compounds_in_rows": n_c, "donor_groups_in_rows": len(table.donors),
        "pairs": {"formed": int(len(I)), "same_donor_not_formed": same_donor,
                  "equal_labels_not_scored": int((~scored).sum()), "scored": int(scored.sum())},
        "primary": {**primary, "decision": verdict, "decision_reasons": reasons, "draws": n_boot, "seed": seed},
        "e1_pairs_not_tied": e1_untied,
        "per_compound": per,
        "secondary": secondary,
        "replicate_ceiling": ceiling,
        "controls": {"shuffled_E2": {"shuffles": len(shuffles), "mean": float(np.mean(shuffles)),
                                     "min": float(np.min(shuffles)), "max": float(np.max(shuffles))},
                     "planted": subsets["control:planted"].summary()},
        "published_pair": published,
    }


def published_pair(table, I, J, series, scored):
    want = PUBLISHED_PAIR
    ix = {r["sanger_model_id"]: n for n, r in enumerate(table.rows)
          if r["gdsc_drug_id"] == want["gdsc_drug_id"] and r["gdsc_conc_uM"] == want["gdsc_conc_uM"]}
    a, b = (ix.get(m) for m in want["cells"])
    if a is None or b is None:
        return None
    hit = np.flatnonzero(((I == a) & (J == b)) | ((I == b) & (J == a)))
    if not len(hit):
        return None
    k = int(hit[0])
    return {"cells": list(want["cells"].values()), "drug": "talazoparib", "concentration_uM": want["gdsc_conc_uM"],
            "scored": bool(scored[k]),
            "pair_score": {m: float(series[m][k]) for m in MODELS}}


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------
def git_head():
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                              check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def command_plates(args):
    plan_labels = json.loads(xt.PLAN_PATH.read_text(encoding="utf-8"))["labels"]
    cohort = xt.read_table(xt.COHORT_CSV)
    labels, _ = xt.load_labels(Path(args.labels))
    print(f"Reading {args.raw} ...", flush=True)
    plates = build_plate_values(Path(args.raw), cohort, plan_labels)
    check = check_plates(plates, labels)
    write_plate_values(plates, Path(args.out))
    (Path(args.out).parent / "plate-check.json").write_text(json.dumps(check, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({"rows_with_plates": len(plates), "check": check, "wrote": str(args.out)}, indent=1))
    return 0 if all(v["largest_difference"] == 0.0 and v["rows_missing"] == 0 for v in check.values()) else 1


def load_real(labels_path=LABELS_PATH, plates_path=PLATES_PATH, model_csv=MODEL_CSV):
    cohort = xt.read_table(xt.COHORT_CSV)
    predictions = {r["row_id"]: r for r in xt.read_table(xt.PREDICTIONS_CSV)}
    labels, _ = xt.load_labels(labels_path)
    plates, plate_check = None, None
    if Path(plates_path).exists():
        plates = read_plate_values(plates_path)
        plate_check = check_plates(plates, labels)
        if not all(v["largest_difference"] == 0.0 and v["rows_missing"] == 0 for v in plate_check.values()):
            plates = None           # the plan: the ceiling is not reported unless every label is reproduced
    return Table(cohort, predictions, labels, read_primary_disease(model_csv), plates), plate_check


def command_run(args):
    plan = load_plan()
    table, plate_check = load_real(Path(args.labels), Path(args.plates))
    result = analyze(table, plan, n_boot=args.draws)
    if result["replicate_ceiling"] is not None:
        result["replicate_ceiling"]["check"] = plate_check
    else:
        result["replicate_ceiling"] = {"not_reported": "no per-plate values reproducing every saved label",
                                       "check": plate_check}
    inputs = {"plan": PLAN_PATH, "labels": Path(args.labels), "cohort": xt.COHORT_CSV,
              "predictions": xt.PREDICTIONS_CSV, "primary_disease": MODEL_CSV}
    record = OrderedDict([
        ("format", RESULT_FORMAT), ("experiment_id", plan["experiment_id"]), ("run_utc", utc_now()),
        ("git_head", git_head()), ("code_sha256", sha256_file(Path(__file__))),
        ("inputs_sha256", {k: sha256_file(p) if Path(p).exists() else None for k, p in inputs.items()}),
        ("question", plan["question"]), ("development_note", plan["limits"][0])])
    record.update(result)
    record = xt._json_safe(record)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(record, indent=1, allow_nan=False) + "\n", encoding="utf-8")
    Path(args.md).write_text(markdown(record), encoding="utf-8")
    print(json.dumps({"decision": record["primary"]["decision"], "reasons": record["primary"]["decision_reasons"],
                      "concordance": {m: record["primary"][m]["value"] for m in MODELS},
                      "wrote": [str(out), str(args.md)]}, indent=1))
    return 0


def _v(entry, digits=3):
    if not entry or entry.get("value") is None:
        return "–"
    iv = entry.get("interval_95")
    return f"{entry['value']:.{digits}f}" + (f" ({iv[0]:.{digits}f} to {iv[1]:.{digits}f})" if iv else "")


def _d(entry, digits=3):
    if not entry or entry.get("value") is None:
        return "–"
    iv = entry.get("interval_95")
    return f"{entry['value']:+.{digits}f}" + (f" ({iv[0]:+.{digits}f} to {iv[1]:+.{digits}f})" if iv else "")


def markdown(r):
    p = r["primary"]
    lines = [f"# Within-tissue RNA experiment: result", "",
             f"Question: {r['question']}", "",
             f"**Decision (pre-registered rule): {p['decision']}.** " + "; ".join(p["decision_reasons"]) + ".", "",
             f"Rows {r['rows']:,}; strata (drug, dose, lineage) {r['strata']:,}; pairs scored {r['pairs']['scored']:,} "
             f"({r['pairs']['same_donor_not_formed']:,} same-donor pairs not formed, "
             f"{r['pairs']['equal_labels_not_scored']:,} with equal labels not scored); {p['compounds']} compounds; "
             f"{p['donor_groups']} donor groups. Intervals: {p['draws']} donor-bootstrap draws, 95% percentile.", "",
             "## Primary: within-tissue pair concordance", "",
             "| Model | Concordance (0.5 = tie or chance) |", "|---|---|"]
    for m in MODELS:
        lines.append(f"| {m} | {_v(p[m])} |")
    lines += ["", f"E2 minus E1: **{_d(p['E2_expression_minus_E1_tissue'], 4)}**. "
              f"E3a minus E1: {_d(p['E3a_full_without_dose_expression_minus_E1_tissue'], 4)}. "
              f"E1 pairs not tied: {r['e1_pairs_not_tied']}.", "",
              "## Secondary (descriptive)", "", "| Subset | Pairs | Compounds | Donor groups | E2 | E2 − E1 |",
              "|---|---:|---:|---:|---|---|"]
    for name, s in r["secondary"].items():
        lines.append(f"| {name} | {s['pairs']:,} | {s['compounds']} | {s['donor_groups']} | {_v(s.get(RNA))} | "
                     f"{_d(s.get(f'{RNA}_minus_{COMPARATOR}'))} |")
    pc = r["per_compound"]
    lines += ["", f"Per compound (E2 − E1): point above 0 in {pc['point_above_zero']}, below 0 in "
              f"{pc['point_below_zero']}; interval above 0 in {pc['interval_above_zero']}, below 0 in "
              f"{pc['interval_below_zero']} (unadjusted).", ""]
    c = r.get("replicate_ceiling") or {}
    lines += ["## Replicate ceiling", ""]
    if "ceiling" in c:
        lines += [f"Rows with two or more plates: {c['rows_with_two_or_more_plates']:,}; pairs where both rows have "
                  f"two or more plates: {c['pairs']:,} ({c['compounds']} compounds, {c['donor_groups']} donor groups).",
                  "", "| | Value |", "|---|---|",
                  f"| Half A and half B give the same order (r) | {_v(c['half_agreement'])} |",
                  f"| Ceiling for a perfect ordering against one half | {_v(c['ceiling'])} |",
                  f"| E2 against one half (same pairs) | {_v(c['E2_against_one_half'])} |",
                  f"| E2 against the full label (same pairs) | {_v(c['E2_against_full_label'])} |",
                  "", f"Per-plate rebuild check: {json.dumps(c.get('check'))}.", ""]
    else:
        lines += [f"Not reported: {c.get('not_reported')}.", ""]
    ctl = r["controls"]
    lines += ["## Controls", "",
              f"- Shuffled E2 within each stratum ({ctl['shuffled_E2']['shuffles']} shuffles): mean "
              f"{ctl['shuffled_E2']['mean']:.4f} (range {ctl['shuffled_E2']['min']:.4f} to "
              f"{ctl['shuffled_E2']['max']:.4f}).",
              f"- Planted signal (E2 standardized plus noise of SD 1): {_v(ctl['planted'].get(RNA))}.", ""]
    pp = r.get("published_pair")
    if pp:
        lines += ["## The published pair", "",
                  f"{pp['cells'][0]} and {pp['cells'][1]}, talazoparib {pp['concentration_uM']} µM: pair score "
                  + ", ".join(f"{m} {v:g}" for m, v in pp["pair_score"].items()) + " (1 right, 0 wrong, 0.5 tie).", ""]
    lines += ["## Reading", "", r["development_note"], ""]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Synthetic rehearsal (no data)
# ---------------------------------------------------------------------------
def synthetic_inputs(scenario, seed=0, compounds=12, doses=2, lineages=("Lung", "Breast", "Skin"), per_lineage=14,
                     shared_donors=2):
    """A cohort, predictions and labels in the real files' layout, with invented values.

    ``scenario``: ``"rna"`` (labels follow E2 within tissue), ``"none"`` (labels unrelated to E2),
    ``"reversed"`` (labels follow minus E2). E1 is constant within a tissue, as in the real checkpoint.
    """
    rng = np.random.default_rng(seed)
    cells = []
    for lineage in lineages:
        for k in range(per_lineage):
            donor = f"donor:{lineage[:2]}{k}" if k >= shared_donors else f"donor:{lineage[:2]}shared"
            cells.append({"model": f"SIDM{len(cells):05d}", "lineage": lineage, "donor": donor,
                          "rna": rng.normal()})
    cohort, predictions, labels = [], {}, {f: {} for f in FLOORS}
    for c in range(compounds):
        tissue_effect = {lin: rng.normal(0, 0.3) for lin in lineages}
        for d in range(doses):
            conc = f"{0.01 * 10 ** d:.6g}"
            for cell in cells:
                row_id = f"SYN|{c}|{conc}|{cell['model']}"
                cohort.append({"row_id": row_id, "prism_broad_id": f"BRD-SYN{c:03d}", "gdsc_drug_id": str(1000 + c),
                               "gdsc_conc_uM": conc, "dose_code": str(d * 5), "sanger_model_id": cell["model"],
                               "depmap_id": "ACH-" + cell["model"][4:], "donor_group": cell["donor"],
                               "prism_role_of_donor": "frozen_holdout" if cell["model"] < "SIDM00010" else
                               "not_in_prism_split", "oncotree_lineage": cell["lineage"], "assay": "Glo",
                               "duration_days": "4"})
                e2 = -0.5 + tissue_effect[cell["lineage"]] + 0.3 * cell["rna"] + rng.normal(0, 0.05)
                predictions[row_id] = {"E0_dose_median": "-0.5", "E1_tissue": repr(-0.5 + tissue_effect[cell["lineage"]]),
                                       "E2_expression": repr(e2), "E3a_full_without_dose_expression": repr(e2 * 0.9)}
                signal = {"rna": 0.3 * cell["rna"], "none": 0.0, "reversed": -0.3 * cell["rna"]}[scenario]
                value = -0.4 + tissue_effect[cell["lineage"]] + signal + rng.normal(0, 0.15)
                for f in FLOORS:
                    labels[f][row_id] = max(value, float(f))
    return cohort, predictions, labels


def command_rehearse(args):
    plan = load_plan()
    out = {}
    for scenario in ("rna", "none", "reversed"):
        # Large enough to pass the plan's minimums (30 compounds, 200 donor groups).
        cohort, predictions, labels = synthetic_inputs(scenario, seed=args.seed, compounds=30, doses=1,
                                                       per_lineage=70)
        result = analyze(Table(cohort, predictions, labels), plan, n_boot=args.draws, seed=args.seed, log=None)
        p = result["primary"]
        out[scenario] = {"E2": p[RNA]["value"], "E2_minus_E1": p[f"{RNA}_minus_{COMPARATOR}"],
                         "decision": p["decision"]}
    print(json.dumps(out, indent=1))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("plates", help="per-plate values from the raw archive (local), checked against the labels")
    p.add_argument("--raw", default=str(xt.RAW_ZIP))
    p.add_argument("--labels", default=str(LABELS_PATH))
    p.add_argument("--out", default=str(PLATES_PATH))
    p = sub.add_parser("run", help="the planned analysis on the saved labels")
    p.add_argument("--labels", default=str(LABELS_PATH))
    p.add_argument("--plates", default=str(PLATES_PATH))
    p.add_argument("--draws", type=int, default=None, help="bootstrap draws (default: the plan's)")
    p.add_argument("--out", default=str(RESULT_PATH))
    p.add_argument("--md", default=str(RESULT_MD))
    p = sub.add_parser("rehearse", help="the analysis on synthetic labels")
    p.add_argument("--draws", type=int, default=200)
    p.add_argument("--seed", type=int, default=1)
    args = parser.parse_args(argv)
    return {"plates": command_plates, "run": command_run, "rehearse": command_rehearse}[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
