"""Conversion check 2 of blind-comparison-1: one within-Tahoe check of a three-parameter conversion.

    python src/blind_conversion_check2.py freeze    # select wells (metadata), fit on inspected rows, write the record
    python src/blind_conversion_check2.py stream    # refuses unless the frozen record is committed and pushed
    python src/blind_conversion_check2.py score     # once

Check 1 (conversion.json, conversion-diagnostics.json, lock.json) failed and is kept as it is; nothing here
changes it. This check is separately versioned under experiments/blind-comparison-1/conversion-check-2/.

The conversion: predicted change (pp) = a + b_S x dS + b_G2M x dG, where dS and dG are the treated-minus-vehicle
changes of the S and G2/M signature scores computed on pseudobulk profiles in the decoder's form (scaled to a
total of 1,543, log1p). Its three numbers are fitted by ordinary least squares on the 2,378 development rows
already inspected in check 1, and on nothing else. They are written, with this code, the well-selection rule
and the scoring rule, and committed and pushed before any fresh treated well is streamed.

Fresh rows come from Tahoe-100M development treated wells that check 1 did not use, chosen from metadata by a
written rule. They share plates, cell lines (donors) and vehicle wells with check 1, so this is a within-Tahoe
check, not an independent study. MIX-Seq is not read here.
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
from collections import OrderedDict, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import blind_compare as bc  # noqa: E402

VERSION = "conversion-check-2"
OUT = bc.EXP_DIR / VERSION
PLAN = OUT / "plan.json"
FROZEN = OUT / "conversion.json"
WELLS = OUT / "wells.json"
RESULT = OUT / "result.json"
LOCAL = bc.LOCAL / VERSION
PARTS = LOCAL / "parts"
BRANCH = "claude/qhl-blind-comparison"
WELLS_PER_PLATE = 6
MIN_CELLS = bc.CONV_MIN_CELLS          # 100, as in check 1
PEARSON_MIN = 0.80
MAE_SHARE_MAX = 0.5
DRAWS = 2000
SEED = 20261206
FEATURES = ("log_score_s", "log_score_g2m")


# --------------------------------------------------------------------------- well selection (metadata only)

def select_wells(samples, splits, check1_treated, per_plate=WELLS_PER_PLATE):
    """Previously unused development treated wells, chosen from metadata.

    Per plate, in ascending order of sha256('blind-comparison-1|conversion-check-2|' + sample), the first
    ``per_plate`` treated wells that (1) check 1 did not use, (2) have a drug in a development scaffold fold,
    (3) have a drug that is not among check 1's drugs, (4) have a scaffold group that is not among check 1's
    scaffold groups, and (5) have a drug not already selected (each drug at most once)."""
    used_drugs = {samples[s]["drug"] for s in check1_treated}
    used_scaffolds = {splits["drugs"][d]["scaffold_group"] for d in used_drugs}
    by_plate = defaultdict(list)
    for name, s in samples.items():
        if s["vehicle"] or name in set(check1_treated):
            continue
        rec = splits["drugs"].get(s["drug"], {})
        if rec.get("split", "").startswith("dev"):
            by_plate[s["plate"]].append(name)
    chosen, taken = [], set()
    for plate in sorted(by_plate, key=lambda p: int(p.replace("plate", ""))):
        order = sorted(by_plate[plate], key=lambda n: bc.sha256_bytes(f"{bc.EXPERIMENT}|{VERSION}|{n}".encode()))
        k = 0
        for n in order:
            d = samples[n]["drug"]
            if d in used_drugs or d in taken or splits["drugs"][d]["scaffold_group"] in used_scaffolds:
                continue
            chosen.append(n)
            taken.add(d)
            k += 1
            if k == per_plate:
                break
    return sorted(chosen)


# --------------------------------------------------------------------------- rows and fitting

def gene_slots():
    """Index sets of the S, G2/M and control genes inside check 1's kept-gene layout (the parts' columns)."""
    genes, _ = bc.decoder_genes()
    sets = bc.signature_sets(genes)
    keep = bc.read_json(bc.CONV_DIR / "wells.json")["kept_genes"]
    pos = {g: i for i, g in enumerate(keep)}
    return len(keep), {k: (np.array([pos[g] for g in sets[k]]), np.array([pos[g] for g in sets[k + "_control"]]))
                       for k in ("S", "G2M")}


def aggregate(parts_dir, samples_wanted, width):
    """{(sample, cell line): [cells, cycling, total, counts]} summed over the part files."""
    import pyarrow.parquet as pq
    agg = {}
    for f in sorted(Path(parts_dir).glob("*.parquet")):
        t = pq.read_table(f)
        counts = t.column("counts").combine_chunks().flatten().to_numpy(zero_copy_only=False).reshape(-1, width)
        cols = [t.column(k).to_pylist() for k in ("sample", "cell_line", "cells", "cycling", "total")]
        for i, (sample, line, cells, cycling, total) in enumerate(zip(*cols)):
            if sample not in samples_wanted:
                continue
            a = agg.setdefault((sample, line), [0, 0, 0.0, np.zeros(width)])
            a[0] += cells
            a[1] += cycling
            a[2] += total
            a[3] += counts[i]
    return agg


def vehicle_pools(samples, width):
    """Vehicle wells pooled per (plate, cell line): the same pools check 1 used (shared, disclosed)."""
    vehicle = bc.read_json(bc.CONV_DIR / "wells.json")["vehicle"]
    pools = {}
    for (s, c), a in aggregate(bc.CONV_DIR / "parts", set(vehicle), width).items():
        v = pools.setdefault((samples[s]["plate"], c), [0, 0, 0.0, np.zeros(width)])
        for i in range(3):
            v[i] += a[i]
        v[3] += a[3]
    return pools


def make_rows(treated_agg, pools, samples, splits, slots):
    """One row per (treated well, development cell line) with at least MIN_CELLS cells in the well and the pool."""
    dev_lines = {c for c, v in splits["cell_lines"].items() if v["split"].startswith("dev")}

    def x_of(a):
        return np.log1p(bc.LIBRARY_TOTAL * a[3] / a[2])

    rows = []
    for (s, c), a in sorted(treated_agg.items()):
        if c not in dev_lines:
            continue
        v = pools.get((samples[s]["plate"], c))
        if v is None or a[0] < MIN_CELLS or v[0] < MIN_CELLS:
            continue
        xt, xv = x_of(a), x_of(v)
        pt, pv = a[1] / a[0], v[1] / v[0]
        d = {k: float((xt[i].mean() - xt[j].mean()) - (xv[i].mean() - xv[j].mean())) for k, (i, j) in slots.items()}
        drug = samples[s]["drug"]
        rows.append({"sample": s, "cell_line": c, "plate": samples[s]["plate"], "drug": drug,
                     "dose_uM": samples[s]["dose_uM"], "scaffold_group": splits["drugs"][drug]["scaffold_group"],
                     "cells": int(a[0]), "vehicle_cells": int(v[0]), "delta_pp": 100.0 * (pt - pv),
                     "counting_sd_pp": 100.0 * math.sqrt(pt * (1 - pt) / a[0] + pv * (1 - pv) / v[0]),
                     "log_score_s": d["S"], "log_score_g2m": d["G2M"]})
    return rows


def fit(rows):
    """OLS of the measured change on (1, dS, dG)."""
    x = np.array([[1.0] + [r[f] for f in FEATURES] for r in rows])
    y = np.array([r["delta_pp"] for r in rows])
    beta, *_ = np.linalg.lstsq(x, y, rcond=None)
    return OrderedDict(intercept_pp=float(beta[0]), slope_s_pp_per_unit=float(beta[1]),
                       slope_g2m_pp_per_unit=float(beta[2]))


def predict(coef, rows):
    return np.array([coef["intercept_pp"] + coef["slope_s_pp_per_unit"] * r["log_score_s"]
                     + coef["slope_g2m_pp_per_unit"] * r["log_score_g2m"] for r in rows])


# --------------------------------------------------------------------------- scoring rule

def weighted_pearson(a, b, w):
    w = w / w.sum()
    ma, mb = (w * a).sum(), (w * b).sum()
    cov = (w * (a - ma) * (b - mb)).sum()
    va, vb = (w * (a - ma) ** 2).sum(), (w * (b - mb) ** 2).sum()
    return float(cov / math.sqrt(va * vb)) if va > 0 and vb > 0 else float("nan")


def evaluate(pred, rows, draws=DRAWS, seed=SEED):
    """The pre-specified result: both errors, their ratio, Pearson, pass/fail, with cluster-bootstrap intervals."""
    y = np.array([r["delta_pp"] for r in rows])
    sd = np.array([r["counting_sd_pp"] for r in rows])
    err, zero = np.abs(pred - y), np.abs(y)
    mae, zmae = float(err.mean()), float(zero.mean())
    r = float(np.corrcoef(pred, y)[0, 1])
    weights = bc.boot_weights(np.array([x["drug"] for x in rows]), np.array([x["cell_line"] for x in rows]),
                              draws=draws, seed=seed)
    keep = weights.sum(1) > 0
    weights = weights[keep]
    tot = weights.sum(1)
    b_mae, b_zero = (weights @ err) / tot, (weights @ zero) / tot
    b_ratio = b_mae / b_zero
    b_r = np.array([weighted_pearson(pred, y, w) for w in weights])

    def ci(v):
        lo, hi = np.nanpercentile(v, [2.5, 97.5])
        return [round(float(lo), 4), round(float(hi), 4)]

    passed = r >= PEARSON_MIN and mae <= MAE_SHARE_MAX * zmae
    return OrderedDict(
        rows=len(rows),
        conversion_mae_pp=OrderedDict(value=round(mae, 4), ci95=ci(b_mae)),
        zero_change_mae_pp=OrderedDict(value=round(zmae, 4), ci95=ci(b_zero)),
        ratio_conversion_to_zero_change=OrderedDict(value=round(mae / zmae, 4), ci95=ci(b_ratio)),
        pearson=OrderedDict(value=round(r, 4), ci95=ci(b_r)),
        allowed_mae_pp=round(MAE_SHARE_MAX * zmae, 4),
        criteria=OrderedDict(pearson_at_least=PEARSON_MIN, mae_at_most_share_of_zero_change=MAE_SHARE_MAX,
                             applied_to="the point estimates on all fresh rows"),
        pearson_passes=bool(r >= PEARSON_MIN), mae_passes=bool(mae <= MAE_SHARE_MAX * zmae), passed=bool(passed),
        bootstrap_share_passing_both=round(float(np.mean((b_r >= PEARSON_MIN) & (b_ratio <= MAE_SHARE_MAX))), 4),
        counting_floor_mae_pp=round(float(np.mean(math.sqrt(2 / math.pi) * sd)), 4),
        share_within_5_pp=round(float((err <= 5).mean()), 4), share_within_10_pp=round(float((err <= 10).mean()), 4),
        uncertainty=f"two-way cluster bootstrap over drugs and cell lines, {draws} draws, seed {seed}; percentile "
                    "intervals")


# --------------------------------------------------------------------------- commands

def code_digests():
    return OrderedDict((f, bc.sha256_file(ROOT / f)) for f in ("src/blind_conversion_check2.py", "src/blind_compare.py",
                                                               "src/cell_state.py", "src/tahoe_release.py"))


def check1_records():
    return OrderedDict(conversion_json=bc.sha256_file(bc.CONVERSION_PATH),
                       conversion_diagnostics_json=bc.sha256_file(bc.DIAGNOSTICS_PATH),
                       lock_json=bc.sha256_file(bc.LOCK_PATH))


def command_freeze(args):
    if FROZEN.exists():
        raise SystemExit(f"{FROZEN.relative_to(ROOT)} exists; check 2 is frozen once")
    if bc.read_json(bc.CONVERSION_PATH)["passed"]:
        raise SystemExit("check 1 passed; there is no reason for check 2")
    if PARTS.exists() and any(PARTS.iterdir()):
        raise SystemExit("fresh parts exist before the freeze")
    check1_treated, check1_vehicle, samples, splits = bc.conversion_wells()
    wells = select_wells(samples, splits, check1_treated)
    used_drugs = {samples[s]["drug"] for s in check1_treated}
    used_scaffolds = {splits["drugs"][d]["scaffold_group"] for d in used_drugs}
    drugs = sorted({samples[s]["drug"] for s in wells})
    scaffolds = sorted({splits["drugs"][d]["scaffold_group"] for d in drugs})
    plates = sorted({samples[s]["plate"] for s in wells}, key=lambda p: int(p.replace("plate", "")))
    doses = defaultdict(int)
    for s in wells:
        doses[f"{samples[s]['dose_uM']:g}"] += 1

    rows = bc.conversion_rows()                                 # the 2,378 rows check 1 inspected; nothing else
    dev_lines = sorted({r["cell_line"] for r in rows})          # development lines that are on Tahoe's plates
    dev_donors = sorted({splits["cell_lines"][c]["donor_group"] for c in dev_lines})
    coef = fit(rows)
    in_sample = predict(coef, rows)
    y = np.array([r["delta_pp"] for r in rows])

    bc.write_json(WELLS, OrderedDict(
        format="qhl-conversion-check-wells/1", experiment_id=bc.EXPERIMENT, version=VERSION, made_utc=bc.utc_now(),
        rule=select_wells.__doc__.split("\n\n", 1)[1].strip().replace("\n    ", " "),
        selected_from="Tahoe-100M sample metadata and cycle-response-1 splits.json only; no expression or cell count",
        treated_wells=[OrderedDict(sample=s, plate=samples[s]["plate"], drug=samples[s]["drug"],
                                   dose_uM=samples[s]["dose_uM"],
                                   scaffold_group=splits["drugs"][samples[s]["drug"]]["scaffold_group"],
                                   qhl_fold=splits["drugs"][samples[s]["drug"]]["split"]) for s in wells],
        vehicle_wells_shared_with_check_1=check1_vehicle))
    plan = OrderedDict(
        format="qhl-conversion-check-plan/1", experiment_id=bc.EXPERIMENT, version=VERSION, made_utc=bc.utc_now(),
        status="Written, fitted and committed before any fresh treated well was streamed. Check 1 (conversion.json, "
               "conversion-diagnostics.json, lock.json) failed and is preserved unchanged; its sha256 values are "
               "recorded below.",
        kind="A within-Tahoe check. The fresh rows are new treated wells, drugs and scaffold groups, but they share "
             "Tahoe-100M's plates, assay, cell lines (donors) and vehicle wells with the rows the conversion was "
             "fitted on. Passing it says the conversion carries to new drugs in the same experiment; it says nothing "
             "about a new study, assay or cell population such as MIX-Seq.",
        check_1=check1_records(),
        conversion=OrderedDict(
            form="predicted change (pp) = intercept + slope_S x dS + slope_G2M x dG",
            features="dS = [mean x over the S genes - mean x over their frozen control genes](treated) - the same for "
                     "the vehicle pool; dG the same for the G2/M genes and their controls; x = log1p(1,543 x count / "
                     "total) over the tahoe decoder's genes, from counts summed over the cells of a (well, line)",
            fitted_on="ordinary least squares on all 2,378 development rows check 1 inspected (84 treated wells, 14 "
                      "plates, 77 drugs, 29 cell lines); no other row",
            why_this_form="Looked at after check 1 failed (conversion-diagnostics.json, post hoc): on those rows its "
                          "out-of-fold error was 1.92 pp against an allowed 1.86 pp. It was chosen with that "
                          "knowledge, which is why it is checked on rows not yet seen.",
            coefficients=coef,
            in_sample_on_fitting_rows=OrderedDict(mae_pp=round(float(np.abs(in_sample - y).mean()), 4),
                                                  zero_change_mae_pp=round(float(np.abs(y).mean()), 4),
                                                  pearson=round(float(np.corrcoef(in_sample, y)[0, 1]), 4))),
        fresh_rows=OrderedDict(
            wells_rule="wells.json ('rule'); metadata only",
            rows="each (selected treated well, development cell line) with at least 100 cells in the well and at least "
                 "100 in the plate's pooled vehicle wells, exactly as in check 1",
            outcome="100 x (cycling fraction in the treated well - in the plate's pooled vehicle wells for that line), "
                    "the frozen rule of tahoe-cell-state-1, as in check 1",
            vehicle="the same 28 vehicle wells check 1 pooled; their counts are reused from check 1's parts, not "
                    "re-streamed"),
        disclosure=OrderedDict(
            new_treated_wells=len(wells), wells_per_plate=WELLS_PER_PLATE,
            new_drugs=len(drugs), drugs_shared_with_check_1=len(set(drugs) & used_drugs),
            new_scaffold_groups=len(set(scaffolds) - used_scaffolds),
            scaffold_groups_shared_with_check_1=len(set(scaffolds) & used_scaffolds),
            doses_uM=dict(sorted(doses.items(), key=lambda kv: float(kv[0]))),
            plates=len(plates), plates_shared_with_check_1=len(plates),
            cell_lines_eligible=len(dev_lines), donors_eligible=len(dev_donors),
            cell_lines_and_donors_shared_with_check_1=f"all: fresh rows can only use the {len(dev_lines)} development "
                                                      f"cell lines ({len(dev_donors)} donors) of check 1's rows",
            vehicle_wells_shared_with_check_1=len(check1_vehicle),
            vehicle_note="every fresh row is compared with a vehicle pool whose cycling fraction and profile were "
                         "already inspected in check 1, so fresh rows on one plate and line share that pool's error",
            qhl_folds="every selected drug is in a QHL development scaffold fold; no reserved drug or line is used"),
        scoring=OrderedDict(
            rule=f"Run once. Pass when the Pearson correlation of predicted and measured change is at least "
                 f"{PEARSON_MIN} and the conversion's mean absolute error is at most {MAE_SHARE_MAX} x the mean "
                 f"absolute error of predicting zero, both on all fresh rows: the rule of check 1, unchanged.",
            reported="both mean absolute errors in pp, their ratio, the Pearson correlation, each with a 95% interval "
                     f"from a two-way cluster bootstrap over drugs and cell lines ({DRAWS} draws, seed {SEED}); the "
                     "counting floor; the share of bootstrap draws that pass both criteria",
            code="evaluate() in src/blind_conversion_check2.py"),
        then=OrderedDict(
            if_missed="The result is recorded; no conversion is used; MIX-Seq stays sealed; CellGemma is not run.",
            if_passed="The conversion is the one CellGemma's output would pass through. An eight-case GPU timing run is "
                      "proposed for approval; nothing is rented without it; MIX-Seq stays sealed until the lock is "
                      "complete."),
        code_sha256=code_digests(),
        wells_sha256=bc.sha256_file(WELLS))
    bc.write_json(PLAN, plan)
    bc.write_json(FROZEN, OrderedDict(
        format="qhl-blind-conversion/2", experiment_id=bc.EXPERIMENT, version=VERSION, made_utc=bc.utc_now(),
        plan_sha256=bc.sha256_file(PLAN), features=list(FEATURES), coefficients=coef, frozen=True,
        status="frozen before the check; becomes usable only if result.json records a pass"))
    print(json.dumps(OrderedDict(coefficients=coef, disclosure=plan["disclosure"],
                                 in_sample=plan["conversion"]["in_sample_on_fitting_rows"]), indent=1))
    return 0


def committed_and_pushed(paths):
    """True when every path is tracked, unchanged against HEAD, and HEAD is on the pushed branch."""
    rel = [str(Path(p).relative_to(ROOT)) for p in paths]
    run = lambda *a: subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True)  # noqa: E731
    if run("ls-files", "--error-unmatch", *rel).returncode != 0:
        return False
    if run("diff", "--quiet", "HEAD", "--", *rel).returncode != 0:
        return False
    return run("merge-base", "--is-ancestor", "HEAD", f"origin/{BRANCH}").returncode == 0


def command_stream(args):
    """Stream the selected treated wells only; the reducer is check 1's, so the parts have the same layout."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    import cell_state as cs
    import tahoe_release as tr
    frozen = [PLAN, FROZEN, WELLS, ROOT / "src" / "blind_conversion_check2.py"]
    if not committed_and_pushed(frozen):
        raise SystemExit("the plan, coefficients, wells and code must be committed and pushed before streaming")
    plan = bc.read_json(PLAN)
    if plan["code_sha256"]["src/blind_conversion_check2.py"] != bc.sha256_file(ROOT / "src/blind_conversion_check2.py"):
        raise SystemExit("the code changed after the freeze")
    wanted = {w["sample"] for w in bc.read_json(WELLS)["treated_wells"]}
    genes, _ = bc.decoder_genes()
    sets = bc.signature_sets(genes)
    by_symbol, _ = cs.gene_tokens()
    upper = defaultdict(list)
    for sym, toks in by_symbol.items():
        upper[sym.upper()] += toks
    token_gene = np.full(70000, -1, dtype=np.int64)
    for i, g in enumerate(genes):
        if len(upper.get(g, ())) == 1:
            token_gene[upper[g][0]] = i
    keep = np.union1d(sets["cycle"], sets["control"])
    if keep.tolist() != bc.read_json(bc.CONV_DIR / "wells.json")["kept_genes"]:
        raise SystemExit("the kept-gene layout differs from check 1's")
    slot = np.full(len(genes), -1, dtype=np.int64)
    slot[keep] = np.arange(len(keep))
    scorer, _ = cs.load_scorer()
    shards = tr.list_shards()
    footers = tr.read_footers(shards)
    reads = tr.plan_reads(footers, wanted)
    print(f"treated wells {len(wanted)}; files {len(reads)}; row groups {sum(map(len, reads.values()))}", flush=True)

    def reduce(table):
        g_col = table.column("genes").combine_chunks()
        e_col = table.column("expressions").combine_chunks()
        n, row, tokens, counts, _ = cs.Scorer.flatten(g_col, e_col)
        phase = scorer.score(g_col, e_col)["phase"]
        key = pc.binary_join_element_wise(pc.cast(table.column("sample").combine_chunks(), pa.string()),
                                          pc.cast(table.column("cell_line_id").combine_chunks(), pa.string()), "|")
        codes = key.dictionary_encode()
        group = codes.indices.to_numpy(zero_copy_only=False).astype(np.int64)
        labels = [dict(zip("sc", x.split("|"))) for x in codes.dictionary.to_pylist()]
        k = len(labels)
        gi = token_gene[tokens]
        ok = gi >= 0
        total = np.bincount(group[row[ok]], weights=counts[ok], minlength=k)
        si = slot[gi[ok]]
        sel = si >= 0
        mat = np.zeros((k, len(keep)))
        np.add.at(mat, (group[row[ok]][sel], si[sel]), counts[ok][sel])
        cells = np.bincount(group, minlength=k)
        cycling = np.bincount(group, weights=((phase == 1) | (phase == 2)).astype(np.float64), minlength=k)
        return pa.table({"sample": [x["s"] for x in labels], "cell_line": [x["c"] for x in labels],
                         "cells": cells, "cycling": cycling.astype(np.int64), "total": total,
                         "counts": pa.array(list(mat), type=pa.list_(pa.float64()))})

    def handle(path, table):
        target = PARTS / (Path(path).stem + ".parquet")
        target.parent.mkdir(parents=True, exist_ok=True)
        if table is None:
            target.with_suffix(".empty").write_text("")
            return
        tmp = target.with_suffix(".tmp")
        pq.write_table(table, tmp, compression="zstd")
        tmp.replace(target)

    def done(p):
        stem = PARTS / Path(p).stem
        return stem.with_suffix(".parquet").exists() or stem.with_suffix(".empty").exists()

    cs.stream_files(reads, footers, wanted, handle, workers=args.workers, done=done, per_batch=reduce, batch_size=2)
    n = len(list(PARTS.glob("*.parquet"))) + len(list(PARTS.glob("*.empty")))
    if n != len(reads):
        raise SystemExit(f"{n} of {len(reads)} files done; run again to resume")
    (LOCAL / "stream-complete.json").write_text(json.dumps({"files": len(reads), "utc": bc.utc_now()}))
    return 0


def command_score(args):
    if RESULT.exists():
        raise SystemExit("result.json exists; check 2 is scored once")
    if not (LOCAL / "stream-complete.json").exists():
        raise SystemExit("the stream is not complete")
    plan = bc.read_json(PLAN)
    if bc.sha256_file(WELLS) != plan["wells_sha256"] or plan["code_sha256"] != code_digests():
        raise SystemExit("the wells or the code changed after the freeze")
    if check1_records() != plan["check_1"]:
        raise SystemExit("check 1's records changed")
    frozen = bc.read_json(FROZEN)
    _, _, samples, splits = bc.conversion_wells()
    width, slots = gene_slots()
    wanted = {w["sample"] for w in bc.read_json(WELLS)["treated_wells"]}
    rows = make_rows(aggregate(PARTS, wanted, width), vehicle_pools(samples, width), samples, splits, slots)
    pred = predict(frozen["coefficients"], rows)
    res = evaluate(pred, rows)
    used = {samples[s]["drug"] for s in bc.conversion_wells()[0]}
    covered = OrderedDict(
        treated_wells=len({r["sample"] for r in rows}), drugs=len({r["drug"] for r in rows}),
        drugs_new_to_check_1=len({r["drug"] for r in rows} - used),
        scaffold_groups=len({r["scaffold_group"] for r in rows}), plates=len({r["plate"] for r in rows}),
        cell_lines=len({r["cell_line"] for r in rows}),
        donors=len({splits["cell_lines"][r["cell_line"]]["donor_group"] for r in rows}),
        selected_wells_without_a_row=sorted(wanted - {r["sample"] for r in rows}))
    by_dose = OrderedDict()
    for dose in sorted({r["dose_uM"] for r in rows}):
        m = np.array([r["dose_uM"] == dose for r in rows])
        y = np.array([r["delta_pp"] for r in rows])[m]
        by_dose[f"{dose:g}"] = OrderedDict(rows=int(m.sum()), conversion_mae_pp=round(float(np.abs(pred[m] - y).mean()), 3),
                                           zero_change_mae_pp=round(float(np.abs(y).mean()), 3))
    out = OrderedDict(format="qhl-conversion-check-result/1", experiment_id=bc.EXPERIMENT, version=VERSION,
                      scored_utc=bc.utc_now(), kind=plan["kind"], frozen_sha256=bc.sha256_file(FROZEN),
                      plan_sha256=bc.sha256_file(PLAN), coefficients=frozen["coefficients"], covered=covered,
                      **res, by_dose=by_dose,
                      consequence=plan["then"]["if_passed" if res["passed"] else "if_missed"],
                      mixseq="sealed: no MIX-Seq expression matrix was fetched or read")
    bc.write_json(RESULT, out)
    print(json.dumps(out, indent=1))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("freeze", help="select wells from metadata, fit on inspected rows, write plan and coefficients")
    p = sub.add_parser("stream", help="stream the selected treated wells (after the freeze is pushed)")
    p.add_argument("--workers", type=int, default=4)
    sub.add_parser("score", help="score the frozen conversion once on the fresh rows")
    args = parser.parse_args(argv)
    return {"freeze": command_freeze, "stream": command_stream, "score": command_score}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
