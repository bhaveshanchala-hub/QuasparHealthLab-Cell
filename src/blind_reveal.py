"""blind-reveal-1: two evaluations on MIX-Seq, locked before one reveal. Separately registered from blind-comparison-1.

    python src/blind_reveal.py register        # gene score, carried-forward predictions, plan (no expression read)
    python src/blind_reveal.py stream          # Tahoe-100M development wells -> per-half pseudobulk (refuses unless
                                               #   the plan and this file are committed and pushed)
    python src/blind_reveal.py develop         # development comparison, feasibility, frozen qhl-cycle-score-1
    python src/blind_reveal.py predict         # qhl-cycle-score-1, zero change, CellGemma reference only (CPU)
    python src/blind_reveal.py cellgemma-import FILE   # generations made on a GPU -> gene-score predictions
    python src/blind_reveal.py lock            # hash every prediction, abstention, version and scoring rule
    python src/blind_reveal.py open            # write-once opening receipt naming the pushed lock
    python src/blind_reveal.py reveal          # reads MIX-Seq expression for the first time; runs once

Evaluation 1 (cycling fraction). QHL's existing model, cycle-response-1, unchanged: its locked predictions and
abstentions for the 318 MIX-Seq cases of blind-comparison-1 are carried forward byte for byte and compared with
the measured 24-hour change in RNA-defined cycling fraction (percentage points against the same-experiment
vehicle) and with predicting zero change.

Evaluation 2 (one gene-expression score for both systems). The 24-hour treated-minus-vehicle change in a fixed
cell-cycle score, computed the same way from CellGemma's decoded expression, from QHL's separately named
predictor ``qhl-cycle-score-1`` (trained on Tahoe-100M development rows only) and from the eventual MIX-Seq
counts. Gene list, normalization, units and formula are frozen in ``gene-score.json`` from gene lists alone.

MIX-Seq expression is read by ``reveal`` only, through blind_mixseq.open_matrix, which refuses until this study's
lock is complete. No result here is a treatment recommendation.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import subprocess
import sys
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import blind_compare as bc  # noqa: E402

STUDY = "blind-reveal-1"
EXP = ROOT / "experiments" / STUDY
LOCAL = ROOT / ".data-cache" / STUDY
PARTS = LOCAL / "parts"
AGG = LOCAL / "aggregate.npz"
BRANCH = "claude/qhl-blind-reveal"
PLAN = EXP / "plan.json"
GENES = EXP / "gene-score.json"
CYC = EXP / "cycling"
SCORE = EXP / "gene-score"
CARRIED = OrderedDict(qhl=(bc.QHL_PRED, CYC / "predictions-qhl.json"),
                      zero_change=(bc.ZERO_PRED, CYC / "predictions-zero-change.json"))
SCORE_PRED = OrderedDict(qhl_cycle_score_1=SCORE / "predictions-qhl-cycle-score-1.json",
                         zero_change=SCORE / "predictions-zero-change.json",
                         cellgemma_reference_only=SCORE / "predictions-cellgemma-reference-only.json",
                         cellgemma=SCORE / "predictions-cellgemma.json")
DEVELOPMENT = SCORE / "development.json"
FEASIBILITY = SCORE / "feasibility.json"
CHECKPOINT_RECORD = SCORE / "checkpoint.json"
CHECKPOINT = LOCAL / "checkpoint" / "qhl-cycle-score-1.npz"
LOCK = EXP / "lock.json"
RESULT = {"cycling": EXP / "result-cycling.json", "gene_score": EXP / "result-gene-score.json"}
TABLE = {"cycling": EXP / "result-cycling-table.csv", "gene_score": EXP / "result-gene-score-table.csv"}

MODEL_NAME = "qhl-cycle-score-1"
LIBRARY_TOTAL = bc.LIBRARY_TOTAL       # 1,543: the total CellGemma's tahoe decoder profiles carry
POINTS = 100.0                          # 1 score point = 0.01 in mean log1p expression
MIN_CELLS = 100                         # as in cycle-response-1's development rows
TOLERANCE_PP = bc.TOLERANCE_PP          # 10 pp, already specified in blind-comparison-1
TIE = {"cycling": bc.TIE_PP, "gene_score": 0.001}
DRAWS = 2000
SEED = 20261207
CELL_DRAWS = 200
FEASIBLE = OrderedDict(min_signature_coverage=0.90, min_control_coverage=0.80, min_split_half_reliability=0.80,
                       max_noise_to_signal=0.50)
SCORER_FILES = ("src/blind_reveal.py", "src/blind_compare.py", "src/blind_mixseq.py", "src/cell_state.py",
                "src/cycle_response.py", "src/cycle_models.py", "experiments/tahoe-cell-state-1/control-genes.json",
                "experiments/tahoe-cell-state-1/plan.json")

write_json, read_json, sha256_file, utc_now = bc.write_json, bc.read_json, bc.sha256_file, bc.utc_now


# --------------------------------------------------------------------------- the gene score (gene lists only)

def gene_universe(decoder, mixseq_symbols, tahoe_tokens_per_symbol, signature, renamed, controls):
    """The frozen gene score from gene lists alone.

    Universe U: decoder genes with exactly one Tahoe token and exactly one MIX-Seq row (matched by symbol; a
    signature gene renamed since 2016 may match its old symbol). Cycle genes C: S and G2/M signature genes in U.
    Control genes K: the frozen controls of tahoe-cell-state-1 in U, minus C."""
    count = Counter(s.upper() for s in mixseq_symbols)
    old = {new.upper(): o.upper() for o, new in renamed.items()}
    sig = {k: {g.upper() for g in v} for k, v in signature.items()}
    cyc = sig["S"] | sig["G2M"]
    genes, mix = [], []
    for g in decoder:
        if tahoe_tokens_per_symbol.get(g, 0) != 1:
            continue
        if count.get(g, 0) == 1:
            genes.append(g)
            mix.append(g)
        elif count.get(g, 0) == 0 and g in cyc and count.get(old.get(g, ""), 0) == 1:
            genes.append(g)
            mix.append(old[g])
    if len(set(mix)) != len(mix):
        raise ValueError("two universe genes match one MIX-Seq row")
    where = {g: i for i, g in enumerate(genes)}
    c = sorted(where[g] for g in cyc if g in where)
    ctrl = {g.upper() for v in controls.values() for g in v}
    k = sorted(where[g] for g in ctrl if g in where and where[g] not in set(c))
    coverage = OrderedDict(
        (name, [sum(g in where for g in members), len(members)])
        for name, members in (("S", sig["S"]), ("G2M", sig["G2M"]),
                              ("S_control", {g.upper() for g in controls["S"]}),
                              ("G2M_control", {g.upper() for g in controls["G2M"]})))
    return genes, mix, c, k, coverage


def build_gene_score():
    import cell_state as cs
    plan = read_json(ROOT / "experiments" / "tahoe-cell-state-1" / "plan.json")
    rec = read_json(ROOT / "experiments" / "tahoe-cell-state-1" / "control-genes.json")
    sig = plan["state"]["signature"]
    decoder, _ = bc.decoder_genes()
    lists = {p.name: tuple(line.split("\t")[1] for line in p.read_text().splitlines())
             for p in sorted((bc.MIXSEQ / "genes").glob("*.tsv"))}
    if len(set(lists.values())) != 1:
        raise SystemExit("MIX-Seq archives differ in their gene lists")
    by_symbol, _ = cs.gene_tokens()
    tokens = Counter()
    for s, t in by_symbol.items():
        tokens[s.upper()] += len(t)
    genes, mix, c, k, coverage = gene_universe(decoder, next(iter(lists.values())), tokens,
                                               {"S": sig["s_genes"], "G2M": sig["g2m_genes"]},
                                               sig["renamed_from_2016"], rec["control_symbols"])
    return OrderedDict(
        format="qhl-gene-score/1", study=STUDY, made_utc=utc_now(),
        made_from=("gene lists only: CellGemma's tahoe decoder genes, the Tahoe-100M gene metadata, the genes.tsv "
                   "member of every MIX-Seq archive (identical in all 19), the cell-cycle signature and frozen "
                   "control genes of tahoe-cell-state-1. No expression value was read."),
        definition=OrderedDict(
            universe="decoder genes with exactly one Tahoe-100M token and exactly one MIX-Seq genes.tsv row",
            profile="nonnegative abundances v over the universe U (counts summed over a group's cells, or "
                    "expm1 of a decoder-form prediction)",
            normalization=f"x_g = log1p({LIBRARY_TOTAL:g} * v_g / sum over U of v)",
            score="mean of x over the cycle genes C minus mean of x over the control genes K",
            change="score(treated) - score(vehicle of the same experiment), times 100",
            unit="score points; 1 point = 0.01 in mean log1p expression at 1,543 per profile",
            pseudobulk="a cell line's arm is the sum of its QC-passing cells' counts; a case measured in more "
                       "than one experiment takes the mean of its experiments' changes",
            cellgemma="predicted = reconstruct(generated genes) in the decoder's form; vehicle = the DepMap-based "
                      "baseline in the same form; both mapped to U by expm1, restriction and renormalization"),
        coverage=coverage, sizes={"universe": len(genes), "cycle": len(c), "control": len(k),
                                  "decoder_genes": len(decoder)},
        genes=genes, mixseq_symbols=mix, cycle_index=c, control_index=k)


def score_of(v, total, cyc, ctl):
    """Score of abundance rows ``v`` (..., genes) with row totals over the universe ``total``."""
    v = np.asarray(v, dtype=np.float64)
    x = np.log1p(LIBRARY_TOTAL * v / np.maximum(np.asarray(total, dtype=np.float64), 1e-300)[..., None])
    return x[..., cyc].mean(-1) - x[..., ctl].mean(-1)


def profile_score(values_u, gs):
    v = np.asarray(values_u, dtype=np.float64)
    return float(score_of(v, v.sum(-1), gs["cycle_index"], gs["control_index"]))


def kept(gs):
    """Universe positions streamed per group (C then K), and the score's positions within them."""
    keep = list(gs["cycle_index"]) + list(gs["control_index"])
    return np.array(keep, dtype=np.int64), np.arange(len(gs["cycle_index"])), \
        np.arange(len(gs["cycle_index"]), len(keep))


# --------------------------------------------------------------------------- registration

def development_rows():
    import gzip
    import cycle_response as cr
    with gzip.open(cr.ROWS_DEV, "rt", encoding="utf-8") as handle:
        rows = json.load(handle)
    if any(r["block"] != "development" for r in rows):
        raise SystemExit("a sealed row is in the development file")
    return rows


def command_register(args):
    if PLAN.exists():
        raise SystemExit("plan.json exists: the study is registered once")
    bc_lock = read_json(bc.LOCK_PATH)
    for name, (src, dst) in CARRIED.items():
        digest = sha256_file(src)
        if digest != bc_lock["predictions"][name]["sha256"]:
            raise SystemExit(f"{src.name} differs from its blind-comparison-1 lock")
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
        if sha256_file(dst) != digest:
            raise SystemExit(f"{dst.name}: copy differs")
    gs = build_gene_score()
    write_json(GENES, gs)
    panel = bc.load_panel()
    rows = development_rows()
    final = read_json(bc.EXP_DIR / "conversion-final.json")
    qhl = read_json(CARRIED["qhl"][1])
    plan = OrderedDict(
        format="qhl-blind-reveal-plan/1", study=STUDY, registered_utc=utc_now(), branch=BRANCH,
        status="registered before any Tahoe-100M or MIX-Seq expression was read for this study",
        relation_to_blind_comparison_1=OrderedDict(
            note="separately registered; blind-comparison-1's records are unchanged and its conversion result is "
                 "final (no conversion to cycling fraction is used here)",
            conversion_final_sha256=sha256_file(bc.EXP_DIR / "conversion-final.json"),
            conversion_final_decision=final.get("decision"),
            lock_sha256=sha256_file(bc.LOCK_PATH), panel_sha256=sha256_file(bc.PANEL_PATH),
            cases_sha256=panel["cases_sha256"], cases=len(panel["cases"])),
        sealed=OrderedDict(
            mixseq="no MIX-Seq expression matrix fetched or read; reveal reads it once, after the lock is complete",
            other="sci-Plex 3 and CTRPv2 are not downloaded or read; cycle-response-1's reserved test is not "
                  "rescored; QHL's cycle-response-1 checkpoint is not refitted"),
        cases=OrderedDict(source="blind-comparison-1 panel.json, unchanged", eligible=len(panel["cases"]),
                          drugs=len({c["drug"] for c in panel["cases"]}),
                          cell_lines=len({c["depmap_model"] for c in panel["cases"]}),
                          qhl_strata=dict(Counter(c["qhl_stratum"] for c in panel["cases"])),
                          cellgemma_strata=dict(Counter(c["cellgemma_stratum"] for c in panel["cases"])),
                          pretreatment_inputs="drug name and structure, dose, 24 h, the line's DepMap 24Q4 profile"),
        evaluation_1=OrderedDict(
            name="cycling fraction",
            outcome="100 x (treated cycling fraction - same-experiment DMSO cycling fraction), percentage points; "
                    "cycling = S or G2/M by the frozen tahoe-cell-state-1 rule on MIX-Seq counts "
                    "(blind_compare.cell_phases and mixseq_sets, unchanged); mean over a case's experiments",
            models=OrderedDict(
                qhl=OrderedDict(file="cycling/predictions-qhl.json", carried_from="blind-comparison-1",
                                sha256=sha256_file(CARRIED["qhl"][1]), answered=qhl["answered"],
                                abstained=qhl["abstained"], checkpoint_sha256=qhl["model_version"]["checkpoint_sha256"],
                                rule="cycle_response.predict_one, unchanged; abstentions as locked"),
                zero_change=OrderedDict(file="cycling/predictions-zero-change.json",
                                        sha256=sha256_file(CARRIED["zero_change"][1]))),
            metrics=[
                "average absolute error (case mean, and mean of per-drug means) on the cases QHL answered, for QHL "
                "and for zero change on the same cases, with the paired difference; 95% intervals from a two-way "
                f"cluster bootstrap over drugs and cell lines, {DRAWS} draws, seed {SEED}",
                f"share of answered cases within the already specified tolerance of {TOLERANCE_PP:g} pp, for QHL "
                "and for zero change on the same cases",
                "fraction of the 318 cases answered (zero change answers all)",
                "zero change on all 318 cases",
                "the same, broken out for QHL's stratum new_scaffold_and_new_donor, and for each other stratum",
                "case table: drug, dose, cell line, QHL prediction or abstention reason, measured change, "
                "absolute errors",
                "cell-line ordering (below)"]),
        evaluation_2=OrderedDict(
            name="cell-cycle gene-expression score",
            outcome="the change in the frozen score (gene-score.json), score points, treated minus same-experiment "
                    "vehicle, 24 h, from MIX-Seq pseudobulk counts per cell line and arm",
            gene_score_sha256=sha256_file(GENES), gene_score_sizes=gs["sizes"], coverage=gs["coverage"],
            models=OrderedDict(
                qhl_cycle_score_1=OrderedDict(
                    what=f"{MODEL_NAME}: a separately named QHL predictor of the score change, trained on "
                         "Tahoe-100M development rows only (the same 28,302 rows, 1,000 wells, 290 drugs and 29 "
                         "cell lines that trained cycle-response-1; only the endpoint differs)",
                    rows=len(rows), wells=len({r["sample"] for r in rows}), drugs=len({r["drug"] for r in rows}),
                    cell_lines=len({r["cell_line"] for r in rows}),
                    candidates=list(("no_change", "dose_mean", "structure_dose", "structure_expression",
                                     "gbm_structure_expression")),
                    grids="cycle_response.LAMBDAS, KRON_GRID, GBM_GRID, unchanged",
                    validation="out of fold over cycle-response-1's 5 x 5 development scaffold and donor folds: each "
                               "prediction has its scaffold fold and its donor fold unseen",
                    selection="each family's setting and then the family with the lowest out-of-fold treatment-"
                              "macro mean absolute error; the setting choice uses the same folds, so the selected "
                              "error is slightly optimistic, and this is reported",
                    reported="out-of-fold error of every candidate, and the selected model minus zero change and "
                             f"minus the dose mean, with two-way cluster bootstrap intervals ({DRAWS} draws)",
                    frozen="the selected family refitted on every development row, written to one checkpoint in "
                           "cycle-response's format with its own withholding thresholds and split-conformal "
                           "widths; abstentions by cycle_response.predict_one's rule (dose outside 0.05 to 5 uM, "
                           "no similar training drug, cell profile far from training)",
                    strata="training drugs and cell lines are those of cycle-response-1, so the panel's QHL strata "
                           "apply unchanged"),
                cellgemma=OrderedDict(
                    what="google/cellgemma-e4b at the pinned revision with its tahoe decoder; the prompts locked in "
                         "blind-comparison-1 (sha256 below), unchanged; three samples per case, a case is answered "
                         "when at least two end within max_new_tokens, and the prediction is their mean",
                    prompts_sha256=read_json(bc.PROMPTS_RECORD)["prompts"]["sha256"],
                    pins=read_json(bc.PROMPTS_RECORD)["pins"],
                    training_overlap="unknown wherever it cannot be verified: the panel marks 295 cases unknown "
                                     "and 23 familiar_components"),
                cellgemma_reference_only=OrderedDict(
                    what="the score change of max(0, baseline + mean_delta_global) against the baseline; no "
                         "generation; computed on CPU"),
                zero_change=OrderedDict(what="0 for every case")),
            metrics=[
                "average absolute error, score points: on each model's own answered cases, and on the cases both "
                "QHL and CellGemma answered (with zero change and the reference-only control on the same cases); "
                "paired differences with two-way cluster bootstrap intervals",
                "fraction of the 318 cases answered",
                "the same for QHL's stratum new_scaffold_and_new_donor and the other strata",
                "no tolerance: none was specified for this unit, and none is set here",
                "case table and cell-line ordering (below)"],
            feasibility=OrderedDict(
                rule="checked on Tahoe-100M development rows and MIX-Seq metadata before any prediction is locked; "
                     "if any criterion fails, evaluation 2 is dropped, CellGemma is not run, and evaluation 1 is "
                     "revealed alone",
                criteria=OrderedDict(
                    signature_coverage=f"S and G2/M signature genes in U: each at least "
                                       f"{FEASIBLE['min_signature_coverage']:.0%}",
                    control_coverage=f"frozen control genes in U: each set at least "
                                     f"{FEASIBLE['min_control_coverage']:.0%}",
                    split_half_reliability=f"Spearman-Brown corrected correlation of the score change from two "
                                           f"halves of each row's cells (treated and vehicle each split by cell "
                                           f"position), across development rows: at least "
                                           f"{FEASIBLE['min_split_half_reliability']:.2f}",
                    noise_to_signal=f"median over the 318 MIX-Seq cases of the projected counting SD (per-cell "
                                    f"variance estimated from the Tahoe half differences, at each case's MIX-Seq "
                                    f"cell counts from metadata) divided by the SD of the Tahoe development signal "
                                    f"(variance of the change minus the mean counting variance): at most "
                                    f"{FEASIBLE['max_noise_to_signal']:.2f}"),
                caveat="MIX-Seq reads more molecules per cell than Tahoe-100M on average, so the projection from "
                       "Tahoe's per-cell variance is expected to be conservative; this is not verified")),
        ordering=OrderedDict(
            pairs="every pair of cell lines given the same drug at the same dose in the same MIX-Seq experiment",
            responds_differently=("cycling: absolute measured difference at least twice its counting standard "
                                  "error (as blind-comparison-1); gene score: at least twice its standard error "
                                  f"from a per-cell bootstrap of each arm's pseudobulk ({CELL_DRAWS} draws, seed "
                                  f"{SEED})"),
            counted="correct, wrong, tied, not answered, for each model; ties are predictions within "
                    f"{TIE['cycling']} pp or {TIE['gene_score']} points; accuracy with ties counted as not correct, "
                    "and without ties; primary over pairs that respond differently, also over all pairs; by drug",
            note="QHL's carried-forward cycling predictions give one value per dose, so its cycling pairs are all "
                 "tied; this is reported as it is"),
        reveal=OrderedDict(
            order=["register (this plan, committed and pushed)", "stream Tahoe development wells", "develop: "
                   "development comparison, feasibility, frozen checkpoint", "predict (CPU)",
                   "CellGemma on a rented GPU, only after approval", "cellgemma-import", "lock (complete)",
                   "reveal, once"],
            lock="every prediction file, abstention, model version, checkpoint digest, the gene score, this plan "
                 "and the scorer files are hashed in lock.json and pushed before the reveal",
            single="reveal refuses unless the lock is complete and unchanged, refuses to run twice, and writes the "
                   "cycling and gene-score results to separate files and tables"),
        code_sha256_at_registration=OrderedDict(
            (f, sha256_file(ROOT / f)) for f in SCORER_FILES))
    write_json(PLAN, plan)
    print(json.dumps({"eligible": plan["cases"]["eligible"], "gene_score": gs["sizes"], "coverage": gs["coverage"],
                      "carried": {k: v["sha256"] for k, v in plan["evaluation_1"]["models"].items()}}, indent=1))
    return 0


def committed_and_pushed(paths):
    rel = [str(Path(p).relative_to(ROOT)) for p in paths]
    run = lambda *a: subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True)  # noqa: E731
    if run("ls-files", "--error-unmatch", *rel).returncode != 0:
        return False
    if run("diff", "--quiet", "HEAD", "--", *rel).returncode != 0:
        return False
    return run("merge-base", "--is-ancestor", "HEAD", f"origin/{BRANCH}").returncode == 0


# --------------------------------------------------------------------------- Tahoe development stream

def stream_wells():
    import tahoe_release as tr
    rows = development_rows()
    samples = tr.sample_table()
    treated = sorted({r["sample"] for r in rows})
    vehicle = sorted(n for n, s in samples.items() if s["vehicle"])
    lines = sorted({r["cell_line"] for r in rows})
    return treated, vehicle, lines, samples


def make_reducer(token_u, slot, n_keep, lines, scorer):
    """Per (well, cell line, half): cells, cycling cells, universe total and sparse counts over the kept genes."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import cell_state as cs
    schema = pa.schema([("sample", pa.string()), ("cell_line", pa.string()), ("half", pa.int8()),
                        ("cells", pa.int64()), ("cycling", pa.int64()), ("total", pa.float64()),
                        ("idx", pa.list_(pa.uint16())), ("val", pa.list_(pa.float32()))])
    line_set = pa.array(sorted(lines))

    def reduce(table):
        table = table.filter(pc.is_in(table.column("cell_line_id"), value_set=line_set))
        if table.num_rows == 0:
            return schema.empty_table()
        g_col = table.column("genes").combine_chunks()
        e_col = table.column("expressions").combine_chunks()
        n, row, tokens, counts, _ = cs.Scorer.flatten(g_col, e_col)
        phase = scorer.score(g_col, e_col)["phase"]
        key = pc.binary_join_element_wise(pc.cast(table.column("sample").combine_chunks(), pa.string()),
                                          pc.cast(table.column("cell_line_id").combine_chunks(), pa.string()), "|")
        codes = key.dictionary_encode()
        labels = [x.split("|") for x in codes.dictionary.to_pylist()]
        group = codes.indices.to_numpy(zero_copy_only=False).astype(np.int64) * 2 + (np.arange(n) % 2)
        k = 2 * len(labels)
        u = token_u[tokens]
        ok = u >= 0
        total = np.bincount(group[row[ok]], weights=counts[ok], minlength=k)
        s = slot[u[ok]]
        sel = s >= 0
        gk = group[row[ok]][sel] * n_keep + s[sel]
        uniq, inv = np.unique(gk, return_inverse=True)
        sums = np.bincount(inv, weights=counts[ok][sel])
        grp = uniq // n_keep
        offsets = np.searchsorted(grp, np.arange(k + 1)).astype(np.int32)
        cells = np.bincount(group, minlength=k)
        cycling = np.bincount(group, weights=((phase == 1) | (phase == 2)).astype(np.float64), minlength=k)
        out = pa.table({"sample": [labels[i // 2][0] for i in range(k)],
                        "cell_line": [labels[i // 2][1] for i in range(k)],
                        "half": pa.array(np.arange(k) % 2, type=pa.int8()), "cells": cells,
                        "cycling": cycling.astype(np.int64), "total": total,
                        "idx": pa.ListArray.from_arrays(pa.array(offsets), pa.array((uniq % n_keep).astype(np.uint16))),
                        "val": pa.ListArray.from_arrays(pa.array(offsets), pa.array(sums.astype(np.float32)))},
                       schema=schema)
        return out.filter(pc.greater(out.column("cells"), 0))

    return reduce


class Accumulator:
    """Running sums per (well, line, half), kept in memory and saved with the list of files already added, so a
    restarted stream resumes exactly (a file is either wholly in a saved total or re-read). No per-file parts are
    kept: they would need about 15 GB."""

    def __init__(self, groups, n_keep, path):
        import threading
        self.where = {g: i for i, g in enumerate(groups)}
        self.n_keep, self.path, self.lock = n_keep, Path(path), threading.Lock()
        if self.path.exists():
            z = np.load(self.path)
            if z["counts"].shape != (len(groups), n_keep):
                raise SystemExit(f"{self.path.name} was made for other groups")
            self.cells, self.cycling, self.total, self.counts = (z[k].copy() for k in ("cells", "cycling", "total",
                                                                                         "counts"))
            self.done = set(z["done"].tolist())
        else:
            self.cells, self.cycling, self.total = (np.zeros(len(groups)) for _ in range(3))
            self.counts = np.zeros((len(groups), n_keep))
            self.done = set()

    def add(self, name, table):
        with self.lock:
            if name in self.done:
                return
            if table is not None and table.num_rows:
                key = zip(table.column("sample").to_pylist(), table.column("cell_line").to_pylist(),
                          table.column("half").to_pylist())
                gid = np.array([self.where.get(k, -1) for k in key], dtype=np.int64)
                ok = gid >= 0
                for arr, col in ((self.cells, "cells"), (self.cycling, "cycling"), (self.total, "total")):
                    np.add.at(arr, gid[ok], table.column(col).to_numpy()[ok])
                idx_col, val_col = table.column("idx").combine_chunks(), table.column("val").combine_chunks()
                rep = np.repeat(gid, np.diff(idx_col.offsets.to_numpy()))
                idx = idx_col.flatten().to_numpy().astype(np.int64)
                val = val_col.flatten().to_numpy().astype(np.float64)
                m = rep >= 0
                np.add.at(self.counts.reshape(-1), rep[m] * self.n_keep + idx[m], val[m])
            self.done.add(name)

    def save(self):
        with self.lock:
            tmp = self.path.with_name(self.path.stem + ".tmp.npz")
            np.savez(tmp, cells=self.cells, cycling=self.cycling, total=self.total, counts=self.counts,
                     done=np.array(sorted(self.done)))
            tmp.replace(self.path)


def command_stream(args):
    import pyarrow.parquet as pq
    import cell_state as cs
    import tahoe_release as tr
    if not committed_and_pushed([PLAN, GENES, ROOT / "src" / "blind_reveal.py"]):
        raise SystemExit("the plan, gene score and this file must be committed and pushed before streaming")
    gs = read_json(GENES)
    treated, vehicle, lines, _ = stream_wells()
    by_symbol, _ = cs.gene_tokens()
    upper = defaultdict(list)
    for sym, toks in by_symbol.items():
        upper[sym.upper()] += toks
    token_u = np.full(max(70000, max(max(t) for t in by_symbol.values()) + 1), -1, dtype=np.int64)
    for i, g in enumerate(gs["genes"]):
        token_u[upper[g][0]] = i
    keep, _, _ = kept(gs)
    slot = np.full(len(gs["genes"]), -1, dtype=np.int64)
    slot[keep] = np.arange(len(keep))
    scorer, _ = cs.load_scorer()
    footers = tr.read_footers(tr.list_shards())
    wanted = set(treated) | set(vehicle)
    reads = tr.plan_reads(footers, wanted)
    print(f"wells {len(treated)} treated + {len(vehicle)} vehicle, lines {len(lines)}, files {len(reads)}, "
          f"row groups {sum(map(len, reads.values()))}", flush=True)
    reduce = make_reducer(token_u, slot, len(keep), lines, scorer)
    acc = Accumulator(stream_groups(treated, vehicle, lines), len(keep), AGG)
    for f in sorted(PARTS.glob("*.parquet")) if PARTS.exists() else []:   # parts written before the accumulator
        acc.add(f.stem, pq.read_table(f))
    for f in sorted(PARTS.glob("*.empty")) if PARTS.exists() else []:
        acc.add(f.stem, None)
    acc.save()
    if PARTS.exists():
        shutil.rmtree(PARTS)
    print(f"resuming with {len(acc.done)} files already added", flush=True)
    import time
    last = [time.time()]

    def handle(path, table):
        acc.add(Path(path).stem, table)
        if time.time() - last[0] > 600:
            last[0] = time.time()
            acc.save()

    progress = cs.stream_files(reads, footers, wanted, handle, workers=args.workers,
                               done=lambda p: Path(p).stem in acc.done, per_batch=reduce, batch_size=2)
    acc.save()
    missing = [p for p in reads if Path(p).stem not in acc.done]
    if missing:
        raise SystemExit(f"{len(missing)} files were not added")
    write_json(LOCAL / "stream-complete.json", {"utc": utc_now(), "files": len(reads), "files_added": len(acc.done),
                                                "rows_this_run": int(progress["rows"]) if progress else None})
    return 0


def stream_groups(treated, vehicle, lines):
    return [(s, c, h) for s in treated + vehicle for c in lines for h in (0, 1)]


# --------------------------------------------------------------------------- development

def aggregate(parts_dir, groups, n_keep):
    """Sum the parts into one row per (well, line, half) in ``groups`` (a list of keys)."""
    import pyarrow.parquet as pq
    where = {g: i for i, g in enumerate(groups)}
    cells = np.zeros(len(groups))
    cycling = np.zeros(len(groups))
    total = np.zeros(len(groups))
    counts = np.zeros((len(groups), n_keep))
    flat = counts.reshape(-1)
    for f in sorted(Path(parts_dir).glob("*.parquet")):
        t = pq.read_table(f)
        key = list(zip(t.column("sample").to_pylist(), t.column("cell_line").to_pylist(),
                       t.column("half").to_pylist()))
        gid = np.array([where.get(k, -1) for k in key], dtype=np.int64)
        ok = gid >= 0
        np.add.at(cells, gid[ok], t.column("cells").to_numpy()[ok])
        np.add.at(cycling, gid[ok], t.column("cycling").to_numpy()[ok])
        np.add.at(total, gid[ok], t.column("total").to_numpy()[ok])
        idx_col, val_col = t.column("idx").combine_chunks(), t.column("val").combine_chunks()
        lengths = np.diff(idx_col.offsets.to_numpy())
        rep = np.repeat(gid, lengths)
        idx = idx_col.flatten().to_numpy().astype(np.int64)
        val = val_col.flatten().to_numpy().astype(np.float64)
        m = rep >= 0
        np.add.at(flat, rep[m] * n_keep + idx[m], val[m])
    return cells, cycling, total, counts


def score_rows(rows, samples, cells, cycling, total, counts, where, cyc, ctl, min_cells=MIN_CELLS):
    """Development rows with the score change (full and per half) and the cycling change from the same cells."""
    vehicle = defaultdict(lambda: [np.zeros(2), np.zeros(2), np.zeros(2), np.zeros((2, counts.shape[1]))])
    for (s, c, h), i in where.items():
        if samples[s]["vehicle"]:
            v = vehicle[(samples[s]["plate"], c)]
            v[0][h] += cells[i]
            v[1][h] += cycling[i]
            v[2][h] += total[i]
            v[3][h] += counts[i]
    out, skipped = [], Counter()
    for r in rows:
        ia, ib = where.get((r["sample"], r["cell_line"], 0)), where.get((r["sample"], r["cell_line"], 1))
        v = vehicle.get((r["plate"], r["cell_line"]))
        if ia is None or ib is None or v is None:
            skipped["missing"] += 1
            continue
        n_t = cells[ia] + cells[ib]
        n_v = v[0].sum()
        if n_t < min_cells or n_v < min_cells or min(cells[ia], cells[ib], *v[0]) < 1:
            skipped["cells"] += 1
            continue
        t_half = np.stack([counts[ia], counts[ib]])
        t_tot = np.array([total[ia], total[ib]])
        s_t = score_of(t_half.sum(0), t_tot.sum(), cyc, ctl)
        s_v = score_of(v[3].sum(0), v[2].sum(), cyc, ctl)
        halves = score_of(t_half, t_tot, cyc, ctl) - score_of(v[3], v[2], cyc, ctl)
        k_t, k_v = cycling[ia] + cycling[ib], v[1].sum()
        out.append(dict(r, n=int(n_t), vehicle_n=int(n_v), cycling=int(k_t), vehicle_cycling=int(k_v),
                        delta_pp=float(POINTS * (s_t - s_v)), half_a=float(POINTS * halves[0]),
                        half_b=float(POINTS * halves[1]),
                        half_cells=[int(cells[ia]), int(cells[ib]), int(v[0][0]), int(v[0][1])],
                        cycling_pp=float(100.0 * (k_t / n_t - k_v / n_v)), cycling_pp_frozen=r["delta_pp"]))
    return out, dict(skipped)


def feasibility(rows, gs, panel_cases):
    """The four pre-registered criteria from development rows and MIX-Seq metadata."""
    y = np.array([r["delta_pp"] for r in rows])
    a, b = np.array([r["half_a"] for r in rows]), np.array([r["half_b"] for r in rows])
    r_ab = float(np.corrcoef(a, b)[0, 1])
    reliability = 2 * r_ab / (1 + r_ab)
    hc = np.array([r["half_cells"] for r in rows], dtype=np.float64)
    inv_half = 1 / hc[:, 0] + 1 / hc[:, 1] + 1 / hc[:, 2] + 1 / hc[:, 3]   # var(a - b) = k * this
    k = float(np.mean((a - b) ** 2 / inv_half))
    n_t = np.array([r["n"] for r in rows], dtype=np.float64)
    n_v = np.array([r["vehicle_n"] for r in rows], dtype=np.float64)
    noise_var = k * (1 / n_t + 1 / n_v)
    signal_sd = math.sqrt(max(0.0, float(y.var()) - float(noise_var.mean())))
    proj = []
    for c in panel_cases:
        e = list(c["cells"].values())
        proj.append(math.sqrt(sum(k * (1 / x["treated"] + 1 / x["vehicle"]) for x in e)) / len(e))
    proj = np.array(proj)
    ratio = float(np.median(proj) / signal_sd) if signal_sd > 0 else float("inf")
    cov = gs["coverage"]
    checks = OrderedDict(
        signature_coverage=OrderedDict(value={k_: round(v[0] / v[1], 4) for k_, v in cov.items()
                                              if k_ in ("S", "G2M")},
                                       passes=all(cov[x][0] / cov[x][1] >= FEASIBLE["min_signature_coverage"]
                                                  for x in ("S", "G2M"))),
        control_coverage=OrderedDict(value={k_: round(v[0] / v[1], 4) for k_, v in cov.items()
                                            if k_.endswith("control")},
                                     passes=all(cov[x][0] / cov[x][1] >= FEASIBLE["min_control_coverage"]
                                                for x in ("S_control", "G2M_control"))),
        split_half_reliability=OrderedDict(half_correlation=round(r_ab, 4), value=round(reliability, 4),
                                           passes=bool(reliability >= FEASIBLE["min_split_half_reliability"])),
        noise_to_signal=OrderedDict(
            per_cell_variance_points2=round(k, 4), tahoe_signal_sd_points=round(signal_sd, 4),
            tahoe_change_sd_points=round(float(y.std()), 4),
            tahoe_mean_counting_sd_points=round(float(np.sqrt(noise_var).mean()), 4),
            mixseq_projected_sd_points={"p10": round(float(np.percentile(proj, 10)), 4),
                                        "median": round(float(np.median(proj)), 4),
                                        "p90": round(float(np.percentile(proj, 90)), 4)},
            value=round(ratio, 4), passes=bool(ratio <= FEASIBLE["max_noise_to_signal"])))
    return checks, all(c["passes"] for c in checks.values())


def boot_rows(rows, values, draws=DRAWS, seed=SEED):
    w = bc.boot_weights(np.array([r["drug"] for r in rows]), np.array([r["cell_line"] for r in rows]), draws, seed)
    return bc.interval(values, w)


def develop_models(X, K, log=print, grids=None):
    """Out-of-fold predictions of every candidate over its grid; returns {family: (setting, P, macro)}.
    ``grids`` replaces cycle-response's grids in tests only."""
    import cycle_response as cr
    lambdas, kron, gbm = grids or (cr.LAMBDAS, cr.KRON_GRID, cr.GBM_GRID)
    cands = OrderedDict()

    def keep(family, setting, P):
        m = cr.macro(X, cr.row_abs_error(X, P))
        log(f"  {family} {setting}: {m:.4f} points (treatment macro)")
        if family not in cands or m < cands[family][2]:
            cands[family] = (setting, P, m)

    keep("no_change", None, np.zeros(X.Y.shape))
    keep("dose_mean", None, cr.oof(X, lambda tt, tc, st, sc: np.repeat(
        cr.dose_means(X.Y, X.M, X.dose, tt, tc)[st][:, None], int(sc.sum()), 1)))
    for lam in lambdas:
        keep("structure_dose", {"lambda": lam},
             cr.oof(X, lambda tt, tc, st, sc: cr.fit_predict_structure(X, K, lam, tt, tc, st, int(sc.sum()))))
    for lam, w in kron:
        keep("structure_expression", {"lambda": lam, "cell_weight": w},
             cr.oof(X, lambda tt, tc, st, sc: cr.fit_predict_kron(X, K, "structure_expression", lam, w,
                                                                   tt, tc, st, sc)[0]))
    for params in gbm:
        keep("gbm_structure_expression", dict(params),
             cr.oof(X, lambda tt, tc, st, sc: cr.fit_predict_gbm(X, params, tt, tc, st, sc)))
    return cands


def build_checkpoint(path, X, K, arrays, meta, splits, selected, settings, selected_error):
    """The frozen predictor in cycle-response's checkpoint format, so cycle_response.predict_one can read it."""
    import cycle_models as cm
    import cycle_response as cr
    import tahoe_release as tr
    names = list(dict.fromkeys(["no_change", "dose_mean", selected]))
    payload = {"train_fp": X.fp, "train_dose": X.dose, "train_pcs": X.pcs, "train_act": X.act,
               "train_y": X.Y, "train_mask": X.M,
               "train_drug_fp": X.fp[[np.flatnonzero(X.drug == d)[0] for d in np.unique(X.drug)]],
               "gene_mean": arrays["gene_mean"], "gene_sd": arrays["gene_sd"], "components": arrays["components"],
               "pc_sd": arrays["pc_sd"], "activity_mean": arrays["activity_mean"],
               "activity_sd": arrays["activity_sd"]}
    models = {}
    for name in names:
        for k, v in cr.fit_final(X, K, name, settings[name]).items():
            payload[f"{name}/{k}"] = np.asarray(v)
            if k == "dose_levels":
                payload["dose_levels"] = np.asarray(v)
        models[name] = {"family": name, "setting": settings[name]}
    conformal = {}
    for d in np.unique(X.dose):
        e = selected_error[X.dose[X.rt] == d]
        conformal[str(d)] = {"n": int(len(e)), "half_width_80_pp": cm.conformal_quantile(e, 0.80),
                             "half_width_95_pp": cm.conformal_quantile(e, 0.95)}
    info = {"format": cr.CHECKPOINT_FORMAT, "experiment_id": STUDY, "model_name": MODEL_NAME, "made_utc": utc_now(),
            "synthetic": False, "selected": selected, "strongest_baseline": "dose_mean", "models": models,
            "endpoint": "change in the frozen cell-cycle score (gene-score.json), score points; the checkpoint "
                        "format names values *_pp, read them as score points",
            "supported": {"exposure_h": cr.EXPOSURE_H, "dose_uM": [float(X.dose.min()), float(X.dose.max())],
                          "expression": "log2(TPM+1), human gene symbols", "min_gene_coverage": 0.8},
            "conformal_by_dose": conformal, "withholding": cr.withholding_thresholds(X),
            "panel_genes": meta["panel_genes"], "pathways": meta["pathways"],
            "pathway_members": meta["pathway_members"],
            "train_treatments": [[d, float(x)] for d, x in X.treatments], "train_lines": X.lines,
            "train_line_names": [splits["cell_lines"][c]["name"] for c in X.lines],
            "plan_sha256": sha256_file(PLAN), "gene_score_sha256": sha256_file(GENES),
            "tahoe_revision": tr.REVISION}
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, meta=np.array(json.dumps(info, ensure_ascii=False)), **payload)
    return info, sha256_file(path)


def command_develop(args):
    import cycle_response as cr
    if CHECKPOINT_RECORD.exists():
        raise SystemExit("the predictor is frozen (gene-score/checkpoint.json exists)")
    if not committed_and_pushed([PLAN, GENES, ROOT / "src" / "blind_reveal.py"]):
        raise SystemExit("the plan and this file must be committed and pushed before development")
    if not (LOCAL / "stream-complete.json").exists():
        raise SystemExit("the development stream is not complete")
    gs = read_json(GENES)
    keep, cyc, ctl = kept(gs)
    treated, vehicle, lines, samples = stream_wells()
    groups = stream_groups(treated, vehicle, lines)
    acc = Accumulator(groups, len(keep), AGG)
    if len(acc.done) != read_json(LOCAL / "stream-complete.json")["files"]:
        raise SystemExit("the saved totals do not cover every planned file")
    cells, cycling, total, counts = acc.cells, acc.cycling, acc.total, acc.counts
    where = {g: i for i, g in enumerate(groups) if cells[i] > 0}
    rows, skipped = score_rows(development_rows(), samples, cells, cycling, total, counts, where, cyc, ctl)
    panel = bc.load_panel()
    checks, feasible = feasibility(rows, gs, panel["cases"])
    y = np.array([r["delta_pp"] for r in rows])
    cyc_pp = np.array([r["cycling_pp"] for r in rows])
    frozen_pp = np.array([r["cycling_pp_frozen"] for r in rows])
    integrity = OrderedDict(rows=len(rows), skipped=skipped,
                            cycling_change_max_abs_difference_from_cycle_response_1_pp=round(
                                float(np.abs(cyc_pp - frozen_pp).max()), 6))
    write_json(FEASIBILITY, OrderedDict(
        format="qhl-blind-reveal-feasibility/1", study=STUDY, made_utc=utc_now(), plan_sha256=sha256_file(PLAN),
        gene_score_sha256=sha256_file(GENES), criteria=FEASIBLE, checks=checks, feasible=feasible,
        development_rows=integrity,
        informative=OrderedDict(
            pearson_score_change_vs_cycling_change=round(float(np.corrcoef(y, cyc_pp)[0, 1]), 4),
            score_change_points={"mean_abs": round(float(np.abs(y).mean()), 4), "sd": round(float(y.std()), 4),
                                 "p5_p95": [round(float(q), 3) for q in np.percentile(y, [5, 95])]}),
        consequence="evaluation 2 proceeds" if feasible else
        "evaluation 2 is dropped: CellGemma is not run and evaluation 1 is revealed alone"))
    print(json.dumps({"feasible": feasible, "checks": checks, "integrity": integrity}, indent=1), flush=True)
    arrays, meta = cr.load_features()
    splits = cr.read_json(cr.SPLITS_PATH)
    X = cr.Matrix(rows, arrays, meta, splits)
    K = cr.kernels(X)
    cands = develop_models(X, K)
    selected = min(cands, key=lambda f: cands[f][2])
    err = {f: cr.row_abs_error(X, cands[f][1]) for f in cands}
    fam = OrderedDict()
    for f, (setting, P, m) in cands.items():
        e = err[f]
        fam[f] = OrderedDict(selected_setting=setting, oof_treatment_macro_mae_points=round(m, 4),
                             oof_row_mae_points=boot_rows(rows, e),
                             by_dose={str(d): round(float(e[X.dose[X.rt] == d].mean()), 4) for d in np.unique(X.dose)})
    comparisons = OrderedDict(
        (f"{selected}_minus_{b}", boot_rows(rows, err[selected] - err[b])) for b in ("no_change", "dose_mean")
        if b != selected)
    sd = np.array([math.sqrt(checks["noise_to_signal"]["per_cell_variance_points2"] * (1 / r["n"] + 1 / r["vehicle_n"]))
                   for r in rows])
    dev = OrderedDict(
        format="qhl-blind-reveal-development/1", study=STUDY, model_name=MODEL_NAME, made_utc=utc_now(),
        plan_sha256=sha256_file(PLAN), gene_score_sha256=sha256_file(GENES),
        data=OrderedDict(rows=len(rows), wells=len({r["sample"] for r in rows}), drugs=len({r["drug"] for r in rows}),
                         treatments=len(X.treatments), cell_lines=len(X.lines),
                         plates=len({r["plate"] for r in rows}), profiles=int(sum(r["n"] for r in rows))),
        unit="score points", validation="5 x 5 scaffold-fold x donor-fold out of fold (cycle_response.oof)",
        families=fam, selected=selected, selection_rule="lowest out-of-fold treatment-macro MAE",
        selected_minus_baselines=comparisons,
        counting_floor_points=round(float(np.mean(math.sqrt(2 / math.pi) * sd)), 4),
        note="settings were chosen on the same folds that report the error, so the selected model's error is "
             "slightly optimistic")
    write_json(DEVELOPMENT, dev)
    settings = {f: cands[f][0] for f in ("no_change", "dose_mean", selected)}
    info, digest = build_checkpoint(CHECKPOINT, X, K, arrays, meta, splits, selected, settings, err[selected])
    P = cr.Predictor(CHECKPOINT).predict(selected, X.fp, X.dose, X.pcs, X.act)
    training_drugs, cr_drugs = set(X.drug), {r["drug"] for r in development_rows()}
    write_json(CHECKPOINT_RECORD, OrderedDict(
        format="qhl-blind-reveal-checkpoint-record/1", study=STUDY, model_name=MODEL_NAME, frozen_utc=info["made_utc"],
        file=CHECKPOINT.name, bytes=CHECKPOINT.stat().st_size, sha256=digest, selected=selected, models=info["models"],
        conformal_by_dose_points=info["conformal_by_dose"], withholding=info["withholding"],
        training=OrderedDict(rows=len(rows), drugs_subset_of_cycle_response_1=training_drugs <= cr_drugs,
                             lines_subset_of_cycle_response_1=set(X.lines) <= {r["cell_line"] for r in development_rows()}),
        reload_check=OrderedDict(fit_macro_mae_points=round(cr.macro(X, cr.row_abs_error(X, P)), 4),
                                 finite=bool(np.isfinite(P).all())),
        where="the checkpoint stays local (.data-cache/blind-reveal-1/checkpoint/); it holds aggregated Tahoe-100M "
              "development changes and model arrays, no cell-level data"))
    print(json.dumps({"selected": selected, "families": {f: v["oof_treatment_macro_mae_points"] for f, v in fam.items()},
                      "comparisons": comparisons, "checkpoint": digest}, indent=1))
    return 0


# --------------------------------------------------------------------------- predictions (labels never read)

def prediction_file(model, version, rows, unit, extra=None):
    out = OrderedDict(format="qhl-blind-reveal-predictions/1", study=STUDY, model=model, made_utc=utc_now(),
                      unit=unit, model_version=version, cases_sha256=bc.load_panel()["cases_sha256"])
    out.update(extra or {})
    out["answered"] = sum(r["prediction"] is not None for r in rows)
    out["abstained"] = sum(r["prediction"] is None for r in rows)
    out["predictions"] = rows
    return out


UNIT_SCORE = "change in the frozen cell-cycle score, score points, treated minus same-experiment vehicle, 24 h"


def to_universe(x_decoder, u_index):
    """A decoder-form log profile -> nonnegative abundances over the universe."""
    return np.maximum(np.expm1(np.asarray(x_decoder, dtype=np.float64)), 0.0)[..., u_index]


def decoder_universe_index(gs):
    genes, _ = bc.decoder_genes()
    where = {g: i for i, g in enumerate(genes)}
    return np.array([where[g] for g in gs["genes"]], dtype=np.int64)


def command_predict(args):
    import cycle_response as cr
    if LOCK.exists():
        raise SystemExit("predictions are locked")
    feas = read_json(FEASIBILITY)
    if not feas["feasible"]:
        raise SystemExit("evaluation 2 was dropped by the feasibility check; nothing to predict")
    rec = read_json(CHECKPOINT_RECORD)
    if sha256_file(CHECKPOINT) != rec["sha256"]:
        raise SystemExit("checkpoint digest differs from its record")
    gs = read_json(GENES)
    panel = bc.load_panel()
    P = cr.Predictor(CHECKPOINT)
    profiles = bc.depmap_profiles(sorted({c["depmap_model"] for c in panel["cases"]}))
    rows = []
    for c in panel["cases"]:
        smiles = panel["drugs"][c["drug"]]["smiles"]
        out = cr.predict_one(smiles, c["dose_uM"], c["exposure_h"], profiles[c["depmap_model"]], checkpoint=P)
        value = None
        if not out["withheld"]:
            fp = cr.fingerprints([cr.structure_record(smiles)["parent_smiles"]])
            pcs, act, _ = P.cell_features({k.upper(): v for k, v in profiles[c["depmap_model"]].items()})
            value = round(float(P.predict(P.meta["selected"], fp, np.array([float(c["dose_uM"])]), pcs, act)[0, 0]), 6)
        rows.append(OrderedDict(case_id=c["case_id"], prediction=value, abstained=value is None,
                                reasons=out["withheld_reasons"],
                                nearest_training_drug_similarity=out.get("nearest_training_drug_similarity"),
                                cell_distance_to_training=out.get("cell_distance_to_training")))
    version = OrderedDict(model_name=MODEL_NAME, checkpoint_sha256=rec["sha256"], frozen_utc=rec["frozen_utc"],
                          selected_model=rec["selected"], abstention="cycle_response.predict_one's rule, with this "
                          "checkpoint's own thresholds")
    write_json(SCORE_PRED["qhl_cycle_score_1"], prediction_file("qhl_cycle_score_1", version, rows, UNIT_SCORE))
    write_json(SCORE_PRED["zero_change"], prediction_file("zero_change", {"rule": "0 for every case"}, [
        OrderedDict(case_id=c["case_id"], prediction=0.0, abstained=False, reasons=[]) for c in panel["cases"]],
        UNIT_SCORE))
    genes, shift = bc.decoder_genes()
    u_index = decoder_universe_index(gs)
    ref_rows = []
    for c in panel["cases"]:
        ctrl, ref = bc.cellgemma_baseline(profiles[c["depmap_model"]], genes, shift)
        value = POINTS * (profile_score(to_universe(ref, u_index), gs) - profile_score(to_universe(ctrl, u_index), gs))
        ref_rows.append(OrderedDict(case_id=c["case_id"], prediction=round(float(value), 6), abstained=False,
                                    reasons=[]))
    pins = read_json(bc.PROMPTS_RECORD)["pins"]
    write_json(SCORE_PRED["cellgemma_reference_only"], prediction_file(
        "cellgemma_reference_only", pins, ref_rows, UNIT_SCORE,
        {"rule": "score(max(0, baseline + mean_delta_global)) - score(baseline), both mapped to the universe"}))
    ans = [r["prediction"] for r in rows if r["prediction"] is not None]
    print(json.dumps({"qhl_cycle_score_1": {"answered": len(ans), "abstained": len(rows) - len(ans),
                                            "first_reason": dict(Counter(r["reasons"][0].split(":")[0]
                                                                         for r in rows if r["reasons"])),
                                            "range": [min(ans), max(ans)] if ans else None},
                      "reference_only_range": [min(r["prediction"] for r in ref_rows),
                                               max(r["prediction"] for r in ref_rows)]}, indent=1))
    return 0


def command_cellgemma_import(args):
    path = SCORE_PRED["cellgemma"]
    if path.exists():
        raise SystemExit("CellGemma's predictions exist; they are imported once")
    panel = bc.load_panel()
    gs = read_json(GENES)
    record = read_json(bc.PROMPTS_RECORD)
    genes, shift = bc.decoder_genes()
    u_index = decoder_universe_index(gs)
    decoder = bc.ExpressionDecoder(bc.CG_DIR / "decoders/tahoe/model.safetensors",
                                   read_json(bc.CG_DIR / "decoders/tahoe/config.json"))
    profiles = bc.depmap_profiles(sorted({c["depmap_model"] for c in panel["cases"]}))
    gens, run = {}, None
    for line in Path(args.file).read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        if r.get("kind") == "run":
            run = r
        else:
            gens[r["case_id"]] = r
    if run is None or run["prompts_sha256"] != record["prompts"]["sha256"]:
        raise SystemExit("the generations were not made from the locked prompts")
    if run["revision"] != bc.CELLGEMMA["revision"] or run["weights_sha256"] != record["pins"]["weights_sha256"]:
        raise SystemExit("the generations were not made with the pinned weights")
    rows = []
    for c in panel["cases"]:
        g = gens.get(c["case_id"])
        if g is None:
            rows.append(OrderedDict(case_id=c["case_id"], prediction=None, abstained=True,
                                    reasons=["generation: the case was not run"], samples=[]))
            continue
        ctrl, ref = bc.cellgemma_baseline(profiles[c["depmap_model"]], genes, shift)
        base = profile_score(to_universe(ctrl, u_index), gs)
        samples = []
        for s in g["samples"]:
            if not s["finished"]:
                samples.append({"valid": False, "new_tokens": s["new_tokens"]})
                continue
            pred, n_up, n_down = bc.reconstruct(s["text"], genes, ref, decoder)
            samples.append({"valid": True, "new_tokens": s["new_tokens"], "genes_up": n_up, "genes_down": n_down,
                            "prediction": round(POINTS * (profile_score(to_universe(pred, u_index), gs) - base), 6)})
        valid = [s["prediction"] for s in samples if s["valid"]]
        ok = len(valid) >= 2
        rows.append(OrderedDict(case_id=c["case_id"], prediction=round(float(np.mean(valid)), 6) if ok else None,
                                abstained=not ok,
                                reasons=[] if ok else [f"generation: {len(valid)} of {len(samples)} samples ended "
                                                       f"within max_new_tokens; two are needed"], samples=samples))
    version = OrderedDict(record["pins"], generations_sha256=sha256_file(args.file), run=run)
    write_json(path, prediction_file("cellgemma", version, rows, UNIT_SCORE))
    print(json.dumps({"answered": sum(not r["abstained"] for r in rows),
                      "abstained": sum(r["abstained"] for r in rows)}, indent=1))
    return 0


# --------------------------------------------------------------------------- lock

def required_files():
    files = OrderedDict((f"cycling/{k}", v[1]) for k, v in CARRIED.items())
    if FEASIBILITY.exists() and read_json(FEASIBILITY)["feasible"]:
        files.update((f"gene_score/{k}", v) for k, v in SCORE_PRED.items())
    return files


def command_lock(args):
    import cycle_response as cr
    old = read_json(LOCK) if LOCK.exists() else None
    if old and old.get("complete"):
        raise SystemExit("the lock is complete")
    panel = bc.load_panel()
    if not FEASIBILITY.exists():
        raise SystemExit("run develop first: the feasibility check decides which files the lock needs")
    feas = read_json(FEASIBILITY)
    entries = OrderedDict(cases_sha256=panel["cases_sha256"], panel_sha256=sha256_file(bc.PANEL_PATH),
                          plan_sha256=sha256_file(PLAN), gene_score_sha256=sha256_file(GENES),
                          feasibility_sha256=sha256_file(FEASIBILITY), feasible=feas["feasible"],
                          cycle_response_1_checkpoint_sha256=cr.read_json(cr.CHECKPOINT_RECORD)["sha256"],
                          tolerance_pp=TOLERANCE_PP, ties=TIE)
    entries["evaluations"] = ["cycling", "gene_score"] if feas["feasible"] else ["cycling"]
    entries["addenda_sha256"] = OrderedDict((p.name, sha256_file(p)) for p in sorted(EXP.glob("addendum-*.json")))
    if DEVELOPMENT.exists():
        entries["development_sha256"] = sha256_file(DEVELOPMENT)
        entries["qhl_cycle_score_1_checkpoint_sha256"] = read_json(CHECKPOINT_RECORD)["sha256"]
    if feas["feasible"]:
        entries["cellgemma"] = read_json(bc.PROMPTS_RECORD)["pins"]
        entries["cellgemma_prompts_sha256"] = read_json(bc.PROMPTS_RECORD)["prompts"]["sha256"]
    else:
        entries["evaluation_2"] = ("dropped by the registered feasibility rule: no gene-score prediction is locked, "
                                   "CellGemma is not run, and reveal computes no gene score")
    entries["scoring_rule_sha256"] = OrderedDict((f, sha256_file(ROOT / f)) for f in SCORER_FILES)
    preds = OrderedDict()
    for name, path in required_files().items():
        if path.exists():
            rec = read_json(path)
            if rec["cases_sha256"] != panel["cases_sha256"] or len(rec["predictions"]) != len(panel["cases"]):
                raise SystemExit(f"{path.name} was not made for this case list")
            preds[name] = OrderedDict(file=str(path.relative_to(EXP)), sha256=sha256_file(path),
                                      answered=rec["answered"], abstained=rec["abstained"],
                                      model_version=rec.get("model_version"))
    if old:
        for key, value in old["entries"].items():
            if key != "scoring_rule_sha256" and entries.get(key) != value:
                raise SystemExit(f"{key} changed after it was locked")
        for name, value in old["predictions"].items():
            if preds.get(name, {}).get("sha256") != value["sha256"]:
                raise SystemExit(f"predictions of {name} changed after they were locked")
    history = (old or {}).get("history", [])
    history.append(OrderedDict(utc=utc_now(), predictions=sorted(preds),
                               scoring_rule_sha256=entries["scoring_rule_sha256"]))
    missing = [n for n in required_files() if n not in preds]
    lock = OrderedDict(format="qhl-blind-reveal-lock/1", study=STUDY,
                       first_locked_utc=(old or {}).get("first_locked_utc", utc_now()), updated_utc=utc_now(),
                       complete=not missing, missing=missing,
                       outcomes="sealed: no MIX-Seq expression matrix has been fetched or read",
                       entries=entries, predictions=preds, history=history)
    write_json(LOCK, lock)
    print(json.dumps({"complete": lock["complete"], "missing": missing,
                      "predictions": {k: v["sha256"] for k, v in preds.items()}}, indent=1))
    return 0


# --------------------------------------------------------------------------- reveal (reads MIX-Seq once)

def arm_measure(barcodes, symbols, data, cells, gs=None, seed=SEED, draws=CELL_DRAWS):
    """Per cell line of one arm: cells and cycling cells; with ``gs``, also the score of its pseudobulk and that
    score's bootstrap SE. Without ``gs`` (evaluation 2 dropped) no gene score is computed at all."""
    g, c, v, n_genes, n_cells = bc.parse_matrix(data)
    if n_cells != len(barcodes) or n_genes != len(symbols):
        raise SystemExit("matrix.mtx does not match barcodes.tsv or genes.tsv")
    sets, coverage = bc.mixseq_sets(symbols)
    phase, _ = bc.cell_phases(g, c, v, n_cells, sets)
    if gs is None:
        where = {b: i for i, b in enumerate(barcodes)}
        missing = [b for b, _ in cells if b not in where]
        if missing:
            raise SystemExit(f"{len(missing)} classified barcodes are not in barcodes.tsv")
        by_line = defaultdict(list)
        for b, a in cells:
            by_line[a].append(where[b])
        return {a: {"cells": len(idx), "cycling": int(((phase[idx] == 1) | (phase[idx] == 2)).sum())}
                for a, idx in sorted(by_line.items())}, coverage
    from scipy import sparse
    row_of = defaultdict(list)
    for i, s in enumerate(symbols):
        row_of[s.upper()].append(i)
    u_of_row = np.full(n_genes, -1, dtype=np.int64)
    for j, s in enumerate(gs["mixseq_symbols"]):
        hit = row_of.get(s.upper(), [])
        if len(hit) != 1:
            raise SystemExit(f"{s}: not exactly one MIX-Seq row")
        u_of_row[hit[0]] = j
    keep, cyc, ctl = kept(gs)
    slot = np.full(len(gs["genes"]), -1, dtype=np.int64)
    slot[keep] = np.arange(len(keep))
    u = u_of_row[g]
    ok = u >= 0
    total = np.bincount(c[ok], weights=v[ok], minlength=n_cells)
    s = slot[u[ok]]
    sel = s >= 0
    mat = sparse.csr_matrix((v[ok][sel], (c[ok][sel], s[sel])), shape=(n_cells, len(keep)))
    where = {b: i for i, b in enumerate(barcodes)}
    missing = [b for b, _ in cells if b not in where]
    if missing:
        raise SystemExit(f"{len(missing)} classified barcodes are not in barcodes.tsv")
    by_line = defaultdict(list)
    for b, a in cells:
        by_line[a].append(where[b])
    rng = np.random.default_rng(seed)
    out = {}
    for a in sorted(by_line):
        idx = np.array(sorted(by_line[a]))
        sub, tot = mat[idx], total[idx]
        point = float(score_of(np.asarray(sub.sum(0)).ravel(), tot.sum(), cyc, ctl))
        w = rng.multinomial(len(idx), np.full(len(idx), 1 / len(idx)), size=draws).astype(np.float64)
        boot = score_of(np.asarray(sub.T @ w.T).T, w @ tot, cyc, ctl)
        cyc_cells = int(((phase[idx] == 1) | (phase[idx] == 2)).sum())
        out[a] = {"cells": len(idx), "cycling": cyc_cells, "score": point, "score_se": float(np.std(boot, ddof=1))}
    return out, coverage


def measure(panel, gs=None, log=print, opener=None):
    """Every case's measured change in cycling fraction and, with ``gs``, in the gene score. Reads expression;
    only through an opener that checks this lock."""
    import blind_mixseq as mx
    opener = opener or (lambda archive: mx.open_matrix(bc.MIXSEQ, archive, LOCK))
    arms, coverage = {}, None

    def arm(experiment, archive, treated):
        nonlocal coverage
        key = (experiment, archive, treated)
        if key not in arms:
            barcodes, gene_rows, data = opener(archive)
            cells = [(b, a) for b, _, a in mx.arm_cells(bc.MIXSEQ, experiment, archive, treated)]
            arms[key], coverage = arm_measure(barcodes, [r[1] for r in gene_rows], data, cells, gs)
            log(f"measured {archive} ({'treated' if treated else 'vehicle'}): {len(cells):,} cells")
        return arms[key]

    archive_of = {(e, d): (t, v) for e, d, t, v in mx.ARMS}
    measured = {}
    for c in panel["cases"]:
        rows = []
        for e in c["experiments"]:
            t_arch, v_arch = archive_of[(e, c["drug"])]
            t, v = arm(e, t_arch, True)[c["depmap_model"]], arm(e, v_arch, False)[c["depmap_model"]]
            pt, pv = t["cycling"] / t["cells"], v["cycling"] / v["cells"]
            row = {"experiment": e, "n_treated": t["cells"], "n_vehicle": v["cells"],
                   "cycling": {"value": 100 * (pt - pv),
                               "var": 1e4 * (pt * (1 - pt) / t["cells"] + pv * (1 - pv) / v["cells"])}}
            if gs is not None:
                row["gene_score"] = {"value": POINTS * (t["score"] - v["score"]),
                                     "var": POINTS ** 2 * (t["score_se"] ** 2 + v["score_se"] ** 2)}
            rows.append(row)
        measured[c["case_id"]] = rows
    return measured, coverage


def summarize(cases, y, preds, primary, others, tolerance=None):
    """Errors on one set of cases. ``preds``: {model: array, nan = abstained}. ``primary``: the models whose
    jointly answered cases define the same-case comparison."""
    out = OrderedDict(cases=len(cases))
    if not len(cases):
        return out
    drugs = np.array([c["drug"] for c in cases])
    lines = np.array([c["depmap_model"] for c in cases])
    out["drugs"], out["cell_lines"] = len(set(drugs)), len(set(lines))
    out["answered_share"] = {m: round(float(np.isfinite(p).mean()), 4) for m, p in preds.items()}
    own = OrderedDict()
    for m, p in preds.items():
        a = np.isfinite(p)
        if a.any():
            e = np.abs(p[a] - y[a])
            own[m] = OrderedDict(cases=int(a.sum()), mae=round(float(e.mean()), 4))
            if tolerance is not None:
                own[m]["within_tolerance_share"] = round(float((e <= tolerance).mean()), 4)
    out["own_answered"] = own
    both = np.logical_and.reduce([np.isfinite(preds[m]) for m in primary])
    out["same_cases"] = OrderedDict(definition="answered by " + " and ".join(primary), cases=int(both.sum()))
    if both.sum() >= 2:
        w = bc.boot_weights(drugs[both], lines[both], DRAWS, SEED)
        err = {m: np.abs(preds[m][both] - y[both]) for m in preds if np.isfinite(preds[m][both]).all()}
        for m, e in err.items():
            row = OrderedDict(mae=bc.interval(e, w), drug_macro_mae=bc.macro(e, drugs[both]))
            if tolerance is not None:
                row["within_tolerance_share"] = round(float((e <= tolerance).mean()), 4)
            out["same_cases"][m] = row
        out["paired_difference_in_mae"] = OrderedDict(
            (f"{a}_minus_{b}", bc.interval(err[a] - err[b], w)) for a, b in others if a in err and b in err)
    return out


def pairs(cases, measured, preds, endpoint):
    """Same drug, same dose, same experiment: how each model orders two cell lines (ties shown)."""
    index = {c["case_id"]: i for i, c in enumerate(cases)}
    by_arm = defaultdict(list)
    for c in cases:
        for r in measured[c["case_id"]]:
            by_arm[(c["drug"], c["dose_uM"], r["experiment"])].append((c["case_id"], r[endpoint]))
    obs = defaultdict(list)
    for members in by_arm.values():
        members.sort(key=lambda m: m[0])
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                (a, ra), (b, rb) = members[i], members[j]
                obs[(a, b)].append((ra["value"] - rb["value"], ra["var"] + rb["var"]))
    tally = {"responding_differently": {m: Counter() for m in preds}, "all_pairs": {m: Counter() for m in preds}}
    by_drug = defaultdict(lambda: {m: Counter() for m in preds})
    n_diff = 0
    for (a, b), o in obs.items():
        diff = float(np.mean([x[0] for x in o]))
        se = math.sqrt(sum(x[1] for x in o)) / len(o)
        different = diff != 0 and abs(diff) >= 2 * se
        n_diff += different
        for m, p in preds.items():
            pa_, pb_ = p[index[a]], p[index[b]]
            if not (np.isfinite(pa_) and np.isfinite(pb_)):
                kind = "not_answered"
            elif abs(pa_ - pb_) < TIE[endpoint]:
                kind = "tied"
            elif diff == 0:
                kind = "measured_tie"
            else:
                kind = "correct" if (pa_ - pb_) * diff > 0 else "wrong"
            tally["all_pairs"][m][kind] += 1
            if different:
                tally["responding_differently"][m][kind] += 1
                by_drug[cases[index[a]]["drug"]][m][kind] += 1

    def rate(c):
        scored = c["correct"] + c["wrong"] + c["tied"]
        return OrderedDict(correct=c["correct"], wrong=c["wrong"], tied=c["tied"], not_answered=c["not_answered"],
                           accuracy_ties_not_correct=round(c["correct"] / scored, 4) if scored else None,
                           accuracy_excluding_ties=round(c["correct"] / (c["correct"] + c["wrong"]), 4)
                           if c["correct"] + c["wrong"] else None)

    return OrderedDict(pairs=len(obs), responding_differently=n_diff,
                       rule="same drug, same dose, same experiment; responds differently when the absolute measured "
                            "difference is at least twice its standard error",
                       primary={m: rate(t) for m, t in tally["responding_differently"].items()},
                       all_pairs={m: rate(t) for m, t in tally["all_pairs"].items()},
                       by_drug={d: {m: rate(v[m]) for m in preds} for d, v in sorted(by_drug.items())})


def evaluate(panel, measured, files, endpoint):
    """One evaluation's result and case table. Pure: no file is read here."""
    cases = panel["cases"]
    y = np.array([np.mean([r[endpoint]["value"] for r in measured[c["case_id"]]]) for c in cases])
    sd = np.array([math.sqrt(sum(r[endpoint]["var"] for r in measured[c["case_id"]])) / len(measured[c["case_id"]])
                   for c in cases])
    key = "prediction_pp" if endpoint == "cycling" else "prediction"
    preds, reasons = OrderedDict(), {}
    for m, rec in files.items():
        by = {r["case_id"]: r for r in rec["predictions"]}
        preds[m] = np.array([np.nan if by[c["case_id"]][key] is None else by[c["case_id"]][key] for c in cases],
                            dtype=np.float64)
        reasons[m] = {c["case_id"]: by[c["case_id"]]["reasons"] for c in cases}
    if endpoint == "cycling":
        primary, others, tol, unit = ("qhl",), (("qhl", "zero_change"),), TOLERANCE_PP, "percentage points"
    else:
        primary = ("qhl_cycle_score_1", "cellgemma")
        others = (("qhl_cycle_score_1", "cellgemma"), ("qhl_cycle_score_1", "zero_change"),
                  ("cellgemma", "zero_change"), ("cellgemma", "cellgemma_reference_only"),
                  ("qhl_cycle_score_1", "cellgemma_reference_only"))
        tol, unit = None, "score points"
    res = OrderedDict(format="qhl-blind-reveal-result/1", study=STUDY, endpoint=endpoint, unit=unit,
                      tolerance=tol, revealed_utc=utc_now())
    res["measured"] = OrderedDict(mean_abs_change=round(float(np.abs(y).mean()), 4), sd=round(float(y.std()), 4),
                                  measurement_floor=round(float(np.mean(math.sqrt(2 / math.pi) * sd)), 4),
                                  p5_p50_p95=[round(float(q), 3) for q in np.percentile(y, [5, 50, 95])])
    res["all_cases"] = summarize(cases, y, preds, primary, others, tol)
    sub = OrderedDict()
    for q in sorted({c["qhl_stratum"] for c in cases}):
        sel = [i for i, c in enumerate(cases) if c["qhl_stratum"] == q]
        sub[f"QHL {q}"] = summarize([cases[i] for i in sel], y[sel], {m: p[sel] for m, p in preds.items()},
                                    primary, others, tol)
    if endpoint == "gene_score":
        for g in sorted({c["cellgemma_stratum"] for c in cases}):
            sel = [i for i, c in enumerate(cases) if c["cellgemma_stratum"] == g]
            sub[f"CellGemma {g}"] = summarize([cases[i] for i in sel], y[sel], {m: p[sel] for m, p in preds.items()},
                                              primary, others, tol)
    sel = [i for i, c in enumerate(cases) if c["at_least_100_cells"]]
    sub["at least 100 cells in every arm"] = summarize([cases[i] for i in sel], y[sel],
                                                       {m: p[sel] for m, p in preds.items()}, primary, others, tol)
    res["subsets"] = sub
    res["by_drug"] = OrderedDict()
    for d in sorted({c["drug"] for c in cases}):
        sel = np.array([c["drug"] == d for c in cases])
        row = OrderedDict(cases=int(sel.sum()), dose_uM=next(c["dose_uM"] for c in cases if c["drug"] == d),
                          measured_mean=round(float(y[sel].mean()), 4), measured_sd=round(float(y[sel].std()), 4))
        for m, p in preds.items():
            a = np.isfinite(p[sel])
            row[m] = {"answered": int(a.sum()),
                      "mae": round(float(np.abs(p[sel][a] - y[sel][a]).mean()), 4) if a.any() else None}
        res["by_drug"][d] = row
    res["pairs"] = pairs(cases, measured, preds, endpoint)
    table = []
    for i, c in enumerate(cases):
        row = OrderedDict(drug=c["drug"], dose_uM=c["dose_uM"], cell_line=c["cell_line"], depmap_model=c["depmap_model"],
                          experiments="+".join(c["experiments"]),
                          cells_treated=sum(r["n_treated"] for r in measured[c["case_id"]]),
                          cells_vehicle=sum(r["n_vehicle"] for r in measured[c["case_id"]]),
                          qhl_stratum=c["qhl_stratum"], cellgemma_stratum=c["cellgemma_stratum"],
                          measured=round(float(y[i]), 4), measurement_sd=round(float(sd[i]), 4))
        for m, p in preds.items():
            ok = np.isfinite(p[i])
            row[f"{m}_prediction"] = round(float(p[i]), 4) if ok else ""
            row[f"{m}_abs_error"] = round(float(abs(p[i] - y[i])), 4) if ok else ""
            if m != "zero_change":
                row[f"{m}_abstained_because"] = "" if ok else "; ".join(reasons[m][c["case_id"]])
        table.append(row)
    return res, table


OPENING = EXP / "opening.json"
ATTEMPTS = EXP / "reveal-attempts.jsonl"


def write_once(path, data: bytes):
    """Create ``path`` with ``data`` and flush it to disk; fails if the file exists. Never overwrites."""
    import os
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    with os.fdopen(fd, "wb") as fh:
        fh.write(data)
        fh.flush()
        os.fsync(fh.fileno())
    d = os.open(Path(path).parent, os.O_RDONLY)
    try:
        os.fsync(d)
    finally:
        os.close(d)


def append_durable(path, obj):
    import os
    with open(path, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(obj, ensure_ascii=False) + "\n")
        fh.flush()
        os.fsync(fh.fileno())


def replace_atomic(path, data: bytes):
    import os
    tmp = Path(path).with_name(Path(path).name + ".tmp")
    with open(tmp, "wb") as fh:
        fh.write(data)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def write_opening(lock_sha256, lock_commit, endpoints, dropped):
    """The opening receipt: written once, before the first outcome read, naming the pushed lock it opens under."""
    record = OrderedDict(
        format="qhl-blind-reveal-opening/1", study=STUDY, opened_utc=utc_now(), lock_sha256=lock_sha256,
        lock_commit=lock_commit, endpoints=list(endpoints), dropped=list(dropped),
        statement="Written once, immediately before the first MIX-Seq expression read of this study. It is never "
                  "rewritten: a run that is interrupted after this point resumes under this same record, and every "
                  "start is appended to reveal-attempts.jsonl.")
    try:
        write_once(OPENING, (json.dumps(record, indent=1, ensure_ascii=False) + "\n").encode("utf-8"))
    except FileExistsError:
        old = read_json(OPENING)
        raise SystemExit(f"opening.json exists (opened {old['opened_utc']}); it is preserved, not rewritten")
    return record


def verify_lock():
    """The complete lock, checked against every file it names. Returns (lock, panel, {endpoint: {model: file}})."""
    lock = read_json(LOCK) if LOCK.exists() else {}
    if not lock.get("complete"):
        raise SystemExit("outcomes are sealed: the lock is not complete (missing: "
                         + ", ".join(lock.get("missing", ["lock.json"])) + ")")
    panel = bc.load_panel()
    e = lock["entries"]
    now = OrderedDict(cases_sha256=panel["cases_sha256"], panel_sha256=sha256_file(bc.PANEL_PATH),
                      plan_sha256=sha256_file(PLAN), gene_score_sha256=sha256_file(GENES),
                      feasibility_sha256=sha256_file(FEASIBILITY),
                      addenda_sha256=OrderedDict((p.name, sha256_file(p)) for p in sorted(EXP.glob("addendum-*.json"))))
    changed = [k for k, v in now.items() if e.get(k) != v]
    changed += [f for f, d in e["scoring_rule_sha256"].items() if sha256_file(ROOT / f) != d]
    if changed:
        raise SystemExit("changed after the lock: " + ", ".join(changed))
    if set(required_files()) != set(lock["predictions"]):
        raise SystemExit("the lock does not name exactly the required prediction files")
    files = defaultdict(OrderedDict)
    for name, path in required_files().items():
        if sha256_file(path) != lock["predictions"][name]["sha256"]:
            raise SystemExit(f"{path.name} changed after the lock")
        endpoint, model = name.split("/")
        files[endpoint][model] = read_json(path)
    if sorted(files) != sorted(e["evaluations"]):
        raise SystemExit("the locked evaluations do not match the prediction files")
    return lock, panel, files


def git_head():
    return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def command_open(args):
    """Write the opening receipt. It is then committed and pushed; reveal refuses until it is."""
    if any(p.exists() for p in RESULT.values()):
        raise SystemExit("the reveal has happened; it runs once")
    lock, _, files = verify_lock()
    if not committed_and_pushed([LOCK]):
        raise SystemExit("the complete lock must be committed and pushed before the opening receipt is written")
    record = write_opening(sha256_file(LOCK), git_head(), sorted(files),
                           [] if lock["entries"]["feasible"] else ["gene_score"])
    print(json.dumps(record, indent=1))
    print("commit and push opening.json, then run reveal")
    return 0


def reveal(panel, files, lock_sha256, gs=None, opener=None, log=print):
    """Read the outcomes and write each evaluation's result. Requires the opening receipt; safe to run again after
    an interruption (the receipt is kept as it is and the new start is logged); refuses once a result exists."""
    if any(p.exists() for p in RESULT.values()):
        raise SystemExit("the reveal has happened; it runs once")
    if not OPENING.exists():
        raise SystemExit("no opening receipt: run open, then commit and push opening.json")
    opening = read_json(OPENING)
    if opening["lock_sha256"] != lock_sha256:
        raise SystemExit("the opening receipt names another lock; nothing is read")
    if sorted(opening["endpoints"]) != sorted(files):
        raise SystemExit("the opening receipt names other evaluations; nothing is read")
    opening_sha = sha256_file(OPENING)
    earlier = [json.loads(x) for x in ATTEMPTS.read_text(encoding="utf-8").splitlines()] if ATTEMPTS.exists() else []
    starts = [a for a in earlier if a["event"] == "start"]
    append_durable(ATTEMPTS, OrderedDict(event="start", attempt=len(starts) + 1, utc=utc_now(),
                                         kind="first" if not starts else "resumed after an interrupted run",
                                         opening_sha256=opening_sha, lock_sha256=lock_sha256))
    measured, coverage = measure(panel, gs if "gene_score" in files else None, log=log, opener=opener)
    done = utc_now()
    for endpoint in sorted(files):
        res, table = evaluate(panel, measured, files[endpoint], endpoint)
        res["revealed_utc"] = done
        res["lock_sha256"] = lock_sha256
        res["opening"] = OrderedDict(sha256=opening_sha, opened_utc=opening["opened_utc"],
                                     lock_commit=opening["lock_commit"], starts=len(starts) + 1,
                                     interrupted_starts=len(starts))
        res["signature_gene_coverage_in_mixseq"] = coverage
        import io
        buf = io.StringIO(newline="")
        w = csv.DictWriter(buf, fieldnames=list(table[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(table)
        replace_atomic(TABLE[endpoint], buf.getvalue().encode("utf-8"))
        replace_atomic(RESULT[endpoint], (json.dumps(res, indent=1, ensure_ascii=False) + "\n").encode("utf-8"))
    append_durable(ATTEMPTS, OrderedDict(event="complete", attempt=len(starts) + 1, utc=done,
                                         opening_sha256=opening_sha))
    return {e: read_json(RESULT[e]) for e in sorted(files)}


def command_reveal(args):
    if any(p.exists() for p in RESULT.values()):
        raise SystemExit("the reveal has happened; it runs once")
    lock, panel, files = verify_lock()
    if not OPENING.exists():
        raise SystemExit("no opening receipt: run open, then commit and push opening.json")
    if not committed_and_pushed([LOCK, OPENING]):
        raise SystemExit("the lock and the opening receipt must be committed and pushed before any outcome is read")
    gs = read_json(GENES) if "gene_score" in files else None
    results = reveal(panel, files, sha256_file(LOCK), gs)
    for endpoint, res in results.items():
        print(json.dumps({endpoint: {k: res[k] for k in ("measured", "all_cases", "opening")}}, indent=1)[:6000])
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("register", help="gene score, carried-forward predictions and the plan; no expression read")
    p = sub.add_parser("stream", help="Tahoe-100M development wells -> per-half pseudobulk parts")
    p.add_argument("--workers", type=int, default=4)
    sub.add_parser("develop", help="development comparison, feasibility and the frozen qhl-cycle-score-1")
    sub.add_parser("predict", help="qhl-cycle-score-1, zero change and CellGemma reference only")
    p = sub.add_parser("cellgemma-import", help="generations made on a GPU -> gene-score predictions")
    p.add_argument("file")
    sub.add_parser("lock", help="hash predictions, versions and scoring rule")
    sub.add_parser("open", help="write the opening receipt (once), tied to the pushed lock")
    sub.add_parser("reveal", help="read MIX-Seq once; refuses until the lock and the opening receipt are pushed")
    args = parser.parse_args(argv)
    return {"register": command_register, "stream": command_stream, "develop": command_develop,
            "predict": command_predict, "cellgemma-import": command_cellgemma_import, "lock": command_lock,
            "open": command_open, "reveal": command_reveal}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
