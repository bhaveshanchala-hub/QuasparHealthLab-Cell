"""helios-shortlist-2: a cell term that can reorder the ten, reported by cancer type, with a transfer test.

Why a second experiment. helios-shortlist-1 found that its cell-aware model picked the same three candidates
as the cell-blind model in every held-out panel. The reason was structural: its cell terms were either the same
for all ten candidates or an order-preserving rescale. So that experiment could not answer "does the cell's
profile help". This experiment registers a cell term that can change the order - a compound-specific
sensitivity to the cell's pretreatment profile - and scores it against the same baselines on the same panels.

What is new here
  * cell_interaction: cell_aware (helios-shortlist-1) plus, for each compound and dose, a ridge slope on the
    line's pretreatment principal components and on the line's own baseline level of the gene, fitted to
    training residuals and shared across similar structures. Different compounds have different slopes, so the
    order of the ten can change from one cell line to the next.
  * results by cancer type and by sample source, with sample counts and abstentions;
  * a transfer test: every training line of one cancer type is removed, the models are refitted, and the
    held-out lines of that cancer type are scored;
  * a checked order reliability: how often two candidates this far apart in prediction were measured in the
    predicted order;
  * one complete ten-row case per cancer type that has a held-out line.

Status. The held-out panels of Tahoe-100M were scored once in helios-shortlist-1, so this is a SECOND LOOK at
revealed panels and remains a DEVELOPMENT benchmark. Every setting is chosen inside the training block. An
independent confirmation needs a separate compatible study or blinded lab data.

    python src/helios_shortlist2.py plan       # plan.json and contexts.json, from metadata only
    python src/helios_shortlist2.py train      # tune and fit inside the training block
    python src/helios_shortlist2.py predict    # predictions for every panel; outcome labels are not opened
    python src/helios_shortlist2.py lock       # hashes; commit and push before scoring
    python src/helios_shortlist2.py score      # refuses unless the lock is committed and pushed; run once

Research use only. No treatment recommendation.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from collections import OrderedDict
from math import comb
from pathlib import Path

import numpy as np

import helios_shortlist as hs

ROOT = hs.ROOT
EXPERIMENT = "helios-shortlist-2"
EXP_DIR = ROOT / "experiments" / EXPERIMENT
LOCAL = ROOT / ".data-cache" / EXPERIMENT
SRC_EXP = hs.EXP_DIR            # panels.json, genes.json, model.json of helios-shortlist-1 (unchanged)
SRC_LOCAL = hs.LOCAL            # rows.npz, vehicle.npz, predictions.npz of helios-shortlist-1 (unchanged)
MODEL_CSV = hs.DEPMAP / "model" / "Model.csv"

K_GRID = (2, 4, 8)                      # pretreatment principal components a compound's slope may use
LAM_PC_GRID = (10.0, 100.0, 1000.0)     # ridge on those slopes (a treatment has about 29 training lines)
SLOPE_ID_WEIGHTS = (1.0, 4.0)           # how much a compound keeps its own slope versus its structural neighbours
LAM_Z_GRID = (30.0, 300.0, 3000.0)      # ridge on the own-gene slope; it is left out if no value lowers the error
TUNE_GENE_STEP = 5                      # tuning uses every fifth benchmark gene, the final error uses all
FOLDS = ("dev0", "dev1", "dev2", "dev3", "dev4")
REGIMES = OrderedDict([("line", "familiar_compound_unseen_line"), ("compound", "unseen_scaffold_familiar_line"),
                       ("joint", "unseen_scaffold_unseen_line")])
MODELS = ("ccm", "candidate_only", "cell_aware", "cell_interaction")
Z_BINS = (0.0, 0.5, 1.0, 2.0, np.inf)
Z_LABELS = ("under 0.5", "0.5 to 1", "1 to 2", "2 or more")
TRANSFER_MIN_LINES = 2
SAMPLE_SOURCE_CELL_LINE = "established cell line"
PRIMARY = "best_in_top3"


# --------------------------------------------------------------------------- contexts (metadata only)

def build_contexts():
    """Cancer type and sample source of every benchmark line, from the DepMap 24Q4 model table. No expression."""
    panels = hs.read_json(SRC_EXP / "panels.json")
    with open(MODEL_CSV, newline="", encoding="utf-8") as f:
        by_model = {r["ModelID"]: r for r in csv.DictReader(f)}
    lines = OrderedDict()
    for cvcl in sorted(panels["cell_lines"]):
        v = panels["cell_lines"][cvcl]
        r = by_model.get(v["depmap_model"], {})
        lines[cvcl] = OrderedDict([
            ("name", v["name"]), ("depmap_model", v["depmap_model"]),
            ("cancer_type", r.get("OncotreeLineage") or "unknown"),
            ("disease", r.get("OncotreePrimaryDisease") or "unknown"),
            ("sample_source", SAMPLE_SOURCE_CELL_LINE if r.get("ModelType") == "Cell Line" else (r.get("ModelType") or "unknown")),
            ("primary_or_metastasis", r.get("PrimaryOrMetastasis") or "unknown"),
            ("held_out", bool(v["held_out"])), ("fold", v["fold"])])
    types = OrderedDict()
    for t in sorted({v["cancer_type"] for v in lines.values()}):
        tr = sorted(c for c, v in lines.items() if v["cancer_type"] == t and not v["held_out"])
        ho = sorted(c for c, v in lines.items() if v["cancer_type"] == t and v["held_out"])
        types[t] = OrderedDict([("training_lines", len(tr)), ("held_out_lines", len(ho)), ("held_out", ho)])
    transfer = [t for t, v in types.items() if v["held_out_lines"] >= 1 and v["training_lines"] >= 1]
    return OrderedDict([
        ("format", "qhl-helios-shortlist-contexts/1"), ("experiment_id", EXPERIMENT),
        ("made_from", "experiments/helios-shortlist-1/panels.json and the DepMap 24Q4 model table (OncotreeLineage, "
                      "OncotreePrimaryDisease, ModelType, PrimaryOrMetastasis). Metadata only."),
        ("cancer_type_field", "OncotreeLineage"),
        ("sample_sources_present", sorted({v["sample_source"] for v in lines.values()})),
        ("sample_sources_absent", ["patient-derived tumor population", "blood cancer (Lymphoid or Myeloid lineage)"]),
        ("cancer_types", types),
        ("transfer_cancer_types", transfer),
        ("transfer_pooled", [t for t in transfer if types[t]["held_out_lines"] >= TRANSFER_MIN_LINES]),
        ("naturally_unseen_cancer_types", [t for t, v in types.items() if v["held_out_lines"] and not v["training_lines"]]),
        ("cell_lines", lines)])


def plan_document(contexts):
    return OrderedDict([
        ("format", "qhl-helios-shortlist-plan/2"), ("experiment_id", EXPERIMENT),
        ("status", "DEVELOPMENT benchmark and a SECOND LOOK. The held-out panels of Tahoe-100M were scored once in "
                   "helios-shortlist-1 (result.json, lock ee6e2077). The developer has seen that experiment's aggregate "
                   "metrics and two ten-row tables for A549. No held-out effect is read by plan, train, predict or lock "
                   "here, and every setting is chosen inside the training block. Nothing scored here is an independent "
                   "confirmation; that needs a separate compatible study or blinded lab data."),
        ("question", "Of ten compounds at one concentration and exposure time, which three most reduce the RNA of gene G "
                     "in cell line L relative to matched vehicle? Does a model that knows the line's pretreatment profile "
                     "choose better than the same model without it, and does that hold by cancer type and when a whole "
                     "cancer type is absent from training?"),
        ("written_before", "any helios-shortlist-2 model was fitted."),
        ("unchanged_from_helios_shortlist_1", OrderedDict([
            ("data", "Tahoe-100M at the pinned revision, 24 hours, 0.05 / 0.5 / 5 uM, DMSO_TF vehicle wells"),
            ("panels", "experiments/helios-shortlist-1/panels.json: the same 2,186 ten-candidate panels"),
            ("genes", "experiments/helios-shortlist-1/genes.json: FOS plus 1000 training-selected genes; any of them may be chosen"),
            ("measurement", hs.EFFECT_UNIT), ("direction", "decrease is primary; increase is reported in brief"),
            ("assay_resolution_and_ties", "two measured effects closer than 1.96 x the line-and-gene resolution are not resolved"),
            ("splits", "experiments/cycle-response-1/splits.json: reserved scaffold groups and reserved donor groups"),
            ("experiment_unit", "one well and one cell line; cells of a line in a well are pooled into one value; plate, "
                                "well, vehicle-well and replicate identifiers are kept in panels.json and rows.npz"),
            ("baselines", "zero_change (three picks at random), cross_cell_mean, candidate_only, cell_aware - the fitted "
                          "helios-shortlist-1 models and their locked predictions, unchanged"),
        ])),
        ("new_model", OrderedDict([
            ("name", "cell_interaction"),
            ("definition", "cell_aware plus, for each training treatment (compound, dose): a ridge slope W on the first K "
                           "pretreatment principal components of the line and a ridge slope s on the line's own "
                           "standardized baseline level of the gene, both fitted to that treatment's cell_aware residuals "
                           "over training lines. Principal components and baseline levels are centred on the training "
                           "lines. Missing residuals count as zero. Slopes are then shared across compounds of one dose by "
                           "the same Tanimoto kernel ridge as candidate_only, so a compound absent from training takes "
                           "the slopes of its structural neighbours."),
            ("why_it_can_reorder", "the slope differs between candidates, so the added term differs between candidates "
                                   "within a panel"),
            ("inputs_at_prediction_time", "compound structure and identity, dose, exposure time, the training block and "
                                          "the line's DepMap 24Q4 pretreatment profile. No Tahoe value of a held-out line "
                                          "or held-out compound."),
            ("grid", OrderedDict([("K", list(K_GRID)), ("ridge_on_component_slopes", list(LAM_PC_GRID)),
                                  ("identity_weight_of_slope_kernel", list(SLOPE_ID_WEIGHTS)),
                                  ("ridge_on_own_gene_slope", list(LAM_Z_GRID) + ["left out"]),
                                  ("slope_kernel_ridge", "the candidate_only value of helios-shortlist-1")])),
            ("tuning", "Five training folds. Two regimes: a fold of training lines held out, and a fold of training "
                       "compounds held out; the base models are refitted without the fold each time. Criterion: the "
                       "within-context squared error - the error left after removing, per gene, the mean error over the "
                       "treatments of one line, plate and dose - because only that part can reorder candidates. Each "
                       "regime's criterion is divided by the same criterion for cell_aware; the setting with the lowest "
                       "mean ratio over the two regimes is used. The component setting is chosen first, then the own-gene "
                       "ridge. cell_interaction always uses the best setting, even if its ratio is above 1, so the "
                       "held-out comparison is a real test. Tuning uses every fifth benchmark gene."),
        ])),
        ("withholding", "A panel and gene is withheld when the ten cell_interaction predictions span less than 1.96 x the "
                        "gene's resolution, taken as the median over training lines (helios-shortlist-1 used the line's own "
                        "vehicle wells for this, which its plan did not allow; the registered rule is applied here). "
                        "Accuracy is reported on every eligible panel with the forced ranking and on answered panels."),
        ("order_reliability", OrderedDict([
            ("definition", "For two candidates in one panel and gene, z = |difference of predictions| / (sqrt(2) x the "
                           "within-context error of that gene in the matching regime, estimated inside the training block)."),
            ("check", "At scoring, pairs whose measured difference the assay resolves are binned by z "
                      "(under 0.5, 0.5 to 1, 1 to 2, 2 or more); the share measured in the predicted order is reported per "
                      "bin and category. The prediction command reports that share for a pair, never an unchecked probability."),
            ("tie", "A candidate is 'not distinguished from the leader' when its z against the first-ranked candidate is under 1.96."),
        ])),
        ("scoring", OrderedDict([
            ("unit", "one panel and one eligible benchmark gene"),
            ("metrics", ["best_in_top3: the measured best candidate, or one the assay cannot separate from it, is among the three picks",
                         "best_in_top3_strict: the single measured best candidate is among the three picks (no tie allowance; reference 0.3)",
                         "recovered: how many of the three picks are in the measured top-three set, 0 to 3",
                         "regret: measured effect lost by testing the first-ranked candidate instead of the measured best, in effect units",
                         "absolute error of the predicted effect",
                         "changed: cell_interaction and candidate_only pick different sets of three, and whether that helped",
                         "answered and withheld shares; pairs, panels and cell lines"]),
            ("primary", "best_in_top3, decrease, familiar_compound_unseen_line: cell_interaction minus candidate_only, paired, "
                        "2000-draw bootstrap that resamples cell lines (each held-out line is its own donor group)"),
            ("baseline_per_split", "every category is compared with zero_change, cross_cell_mean and candidate_only, all "
                                   "available at prediction time; the stronger of cross_cell_mean and candidate_only is named"),
            ("by_cancer_type", "the same metrics, sample counts and abstentions for each cancer type (OncotreeLineage) and "
                               "sample source within each category; an interval only where at least two lines exist"),
            ("sample_source", "every Tahoe line is an established cell line. Patient-derived tumor populations and blood "
                              "cancers have no rows; they are reported with zero and are not covered by any result here."),
        ])),
        ("transfer_test", OrderedDict([
            ("definition", "For each cancer type with at least one held-out line and one training line, every training "
                           "line of that type is removed, cross_cell_mean, candidate_only, cell_aware and cell_interaction "
                           "are refitted at the chosen settings, and the familiar_compound_unseen_line panels of that "
                           "type's held-out lines are scored. The same panels scored by the full models give the comparison."),
            ("cancer_types", contexts["transfer_cancer_types"]),
            ("pooled", contexts["transfer_pooled"]),
            ("naturally_unseen", contexts["naturally_unseen_cancer_types"]),
            ("criterion", "Transfer is supported when, pooled over the cancer types with at least two held-out lines, the "
                          "type-excluded served model's best_in_top3 minus the zero-change reference has a 95% interval "
                          "above 0 (bootstrap over cell lines)."),
        ])),
        ("served_model", "The prediction command serves cell_interaction only if the primary paired difference has a 95% "
                         "interval above 0. Otherwise it serves candidate_only, the simpler model, and shows the "
                         "cell_interaction order beside it as a comparison."),
        ("ranking_gate", OrderedDict([
            ("endpoint", "RNA of a benchmark gene, 24 hours, a Tahoe dose, decrease or increase. Any other readout, gene, "
                         "time or dose: Insufficient evidence to rank, naming what is missing."),
            ("sample_source", "established cell line only. A patient-derived tumor profile is imported, shown and kept "
                              "with its label, and answered with Insufficient evidence to rank: the missing comparison is "
                              "held-out patients with a pretreatment profile and measured RNA change after these compounds."),
            ("cancer_type", "validated: the type has a held-out line here and the served model's best_in_top3 for it is "
                            "above the zero-change reference. transfer: any other cancer type among cell lines, ranked only "
                            "if the transfer criterion is met, and labelled as not directly validated. Otherwise insufficient."),
            ("candidates", "two to ten, each with a usable structure; a candidate without one is listed and not ranked"),
        ])),
        ("demonstration_cases", OrderedDict([
            ("rule", "For each cancer type with a held-out line: the held-out line with the lowest Cellosaurus accession; "
                     "FOS, decrease, 5 uM; the lowest-numbered plate on which FOS is eligible for that line; the first "
                     "panel of that line, plate and dose in panels.json order. Chosen from metadata and vehicle counts only."),
            ("fallback", "no eligible FOS panel for a cancer type: the first eligible benchmark gene in alphabetical order"),
        ])),
        ("sealed", "sci-Plex 3 and CTRPv2 are not read. No GPU is used."),
        ("expected_from_metadata", OrderedDict([
            ("cancer_types", {t: {"training_lines": v["training_lines"], "held_out_lines": v["held_out_lines"]}
                              for t, v in contexts["cancer_types"].items()}),
            ("panels", 2186)])),
    ])


def command_plan(args):
    if (EXP_DIR / "plan.json").exists() and not args.force:
        raise SystemExit("plan.json exists; it is written once, before any model is fitted")
    contexts = build_contexts()
    hs.write_json(EXP_DIR / "contexts.json", contexts)
    hs.write_json(EXP_DIR / "plan.json", plan_document(contexts))
    print(json.dumps({"cancer_types": {t: [v["training_lines"], v["held_out_lines"]] for t, v in contexts["cancer_types"].items()},
                      "transfer": contexts["transfer_cancer_types"], "pooled": contexts["transfer_pooled"],
                      "plan_sha256": hs.sha256_file(EXP_DIR / "plan.json")}, indent=1))
    return 0


# --------------------------------------------------------------------------- pretreatment projection

def reference_projection():
    """Everything needed to turn a pretreatment profile into the model's cell features.

    Same construction as helios_shortlist.line_features: genes standardized on the DepMap 24Q4 models that are
    not Tahoe lines, principal components from those reference models."""
    splits = hs.read_json(hs.CYCLE_SPLITS)
    bench = [g["symbol"] for g in hs.read_json(SRC_EXP / "genes.json")["genes"]]
    ids = hs.read_json(hs.DEPMAP / "expression_ids.json")
    dep_genes = [g.split(" (")[0] for g in hs.read_json(hs.DEPMAP / "expression_genes.json")]
    x = np.load(hs.DEPMAP / "expression.npy", mmap_mode="r")
    col_of = {g: i for i, g in enumerate(dep_genes)}
    tahoe_models = {c["depmap_model"] for c in splits["cell_lines"].values() if c.get("depmap_model")}
    ref = np.array([i for i, m in enumerate(ids) if m not in tahoe_models])
    allref = np.asarray(x[ref], dtype=np.float64)
    gmean, gsd = allref.mean(0), allref.std(0) + 1e-9
    zref = (allref - gmean) / gsd
    _, _, vt = np.linalg.svd(zref, full_matrices=False)
    comps = vt[:hs.N_CELL_PCS]
    pcsd = np.std(zref @ comps.T, axis=0) + 1e-9
    bcol = np.array([col_of.get(g, -1) for g in bench])
    return {"dep_genes": np.array(dep_genes), "gmean": gmean, "gsd": gsd, "comps": comps, "pcsd": pcsd,
            "bcol": bcol, "reference_models": int(len(ref))}


def project_values(proj, values):
    """(pc, own-gene z per benchmark gene, genes used) for a vector aligned to proj['dep_genes']; NaN = not measured."""
    v = np.asarray(values, dtype=np.float64)
    seen = np.isfinite(v)
    z = np.where(seen, (v - proj["gmean"]) / proj["gsd"], 0.0)      # an unmeasured gene sits at the reference mean
    pc = (z @ proj["comps"].T) / proj["pcsd"]
    bcol = proj["bcol"]
    zb = np.where(bcol >= 0, z[np.maximum(bcol, 0)], 0.0)
    measured_bench = (bcol >= 0) & seen[np.maximum(bcol, 0)]
    return pc, zb, int(seen.sum()), measured_bench


# --------------------------------------------------------------------------- the interaction model

def base_rows(by_dose, B, a, cgm, pc, zpre, fp_of, drug, dose, line_idx):
    """candidate_only and cell_aware predictions for rows (compound, dose, line)."""
    n = len(drug)
    cand = np.empty((n, B.shape[1]))
    cache = {}
    for i in range(n):
        k = (drug[i], float(dose[i]))
        if k not in cache:
            cache[k] = hs.cand_predict(by_dose, drug[i], float(dose[i]), fp_of)
            if cache[k] is None:
                raise ValueError(f"no training treatment at dose {dose[i]}")
        cand[i] = cache[k]
    cell = cand + pc[line_idx] @ B + a[None, :] * (cand - cgm[None, :]) * zpre[line_idx]
    return cand, cell


def _treatment_groups(drug, dose):
    key = np.char.add(np.char.add(np.asarray(drug).astype(str), "|"), np.asarray(dose, dtype=np.float64).astype(str))
    keys, inv = np.unique(key, return_inverse=True)
    order = np.argsort(inv, kind="stable")
    bounds = np.searchsorted(inv[order], np.arange(len(keys) + 1))
    meta = [(k.rsplit("|", 1)[0], float(k.rsplit("|", 1)[1])) for k in keys]
    return meta, order, bounds


def fit_slopes(resid, ok, drug, dose, P, Z, K, lam_pc, lam_z):
    """Per training treatment: slopes W (K, gene) on the centred components and s (gene) on the centred own-gene level.

    resid: cell_aware residual per row and gene; ok: measured mask; a missing residual counts as zero.
    lam_z None leaves the own-gene slope out."""
    meta, order, bounds = _treatment_groups(drug, dose)
    n_gene = resid.shape[1]
    W = np.zeros((len(meta), K, n_gene)); S = np.zeros((len(meta), n_gene))
    eye = np.eye(K)
    for t in range(len(meta)):
        idx = order[bounds[t]:bounds[t + 1]]
        m = ok[idx]
        Pt = P[idx, :K]
        Rt = np.where(m, resid[idx], 0.0)
        Wt = np.linalg.solve(Pt.T @ Pt + lam_pc * eye, Pt.T @ Rt)
        W[t] = Wt
        if lam_z is not None:
            R2 = np.where(m, Rt - Pt @ Wt, 0.0)
            Zt = np.where(m, Z[idx], 0.0)
            S[t] = (Zt * R2).sum(0) / ((Zt * Zt).sum(0) + lam_z)
    return W, S, meta


def smooth_slopes(W, S, meta, fp_of, id_weight, lam_scale):
    """Share slopes across the compounds of one dose with the candidate_only kernel (Tanimoto plus identity)."""
    out = {}
    K, n_gene = W.shape[1], W.shape[2]
    for dose in sorted({d for _, d in meta}):
        idx = [i for i, (_, do) in enumerate(meta) if do == dose]
        drugs = [meta[i][0] for i in idx]
        fp = np.array([fp_of[d] for d in drugs], dtype=np.float64)
        inter = fp @ fp.T
        union = fp.sum(1)[:, None] + fp.sum(1)[None, :] - inter
        T = np.where(union > 0, inter / np.maximum(union, 1), 0.0)
        G = id_weight * np.eye(len(idx)) + T
        lam = lam_scale * np.trace(G) / len(idx)
        Y = np.concatenate([W[idx].reshape(len(idx), K * n_gene), S[idx]], axis=1)
        out[dose] = {"drugs": drugs, "fp": fp, "alpha": np.linalg.solve(G + lam * np.eye(len(idx)), Y),
                     "id_weight": id_weight, "K": K, "n_gene": n_gene}
    return out


def slope_predict(sl, drug, dose, fp_of):
    """(W, s) for any compound with a structure at a trained dose; None if the dose was never trained."""
    m = sl.get(dose)
    if m is None:
        return None
    a = fp_of[drug].astype(np.float64)
    inter = m["fp"] @ a
    union = m["fp"].sum(1) + a.sum() - inter
    t = np.where(union > 0, inter / np.maximum(union, 1), 0.0)
    same = np.array([1.0 if d == drug else 0.0 for d in m["drugs"]])
    v = (m["id_weight"] * same + t) @ m["alpha"]
    K, n_gene = m["K"], m["n_gene"]
    return v[:K * n_gene].reshape(K, n_gene), v[K * n_gene:]


def interaction_rows(sl, fp_of, drug, dose, Pc, Zc, cols=None):
    """The added term for rows: centred components @ W + s x centred own-gene level."""
    meta, order, bounds = _treatment_groups(drug, dose)
    n_gene = Zc.shape[1]
    out = np.zeros((len(drug), n_gene))
    for t, (d, do) in enumerate(meta):
        idx = order[bounds[t]:bounds[t + 1]]
        W, s = slope_predict(sl, d, do, fp_of)
        if cols is not None:
            W, s = W[:, cols], s[cols]
        out[idx] = Pc[idx, :W.shape[0]] @ W + Zc[idx] * s[None, :]
    return out


def within_context(err, ok, line, plate, dose):
    """Per gene: squared error left after removing the mean error of a (line, plate, dose) context, and its degrees of freedom."""
    key = np.char.add(np.char.add(np.asarray(line).astype(str), "|"),
                      np.char.add(np.asarray(plate).astype(str), np.char.add("|", np.asarray(dose).astype(str))))
    _, inv = np.unique(key, return_inverse=True)
    order = np.argsort(inv, kind="stable")
    bounds = np.searchsorted(inv[order], np.arange(inv.max() + 2))
    sse = np.zeros(err.shape[1]); dof = np.zeros(err.shape[1])
    for g in range(len(bounds) - 1):
        idx = order[bounds[g]:bounds[g + 1]]
        m = ok[idx]
        cnt = m.sum(0)
        e = np.where(m, err[idx], 0.0)
        mu = e.sum(0) / np.maximum(cnt, 1)
        ec = np.where(m, err[idx] - mu[None, :], 0.0)
        sse += (ec ** 2).sum(0); dof += np.maximum(cnt - 1, 0)
    return sse, dof


def cv_masks(regime, fold, line_fold, drug_fold):
    if regime == "line":
        return line_fold != fold, line_fold == fold
    if regime == "compound":
        return drug_fold != fold, drug_fold == fold
    return (line_fold != fold) & (drug_fold != fold), (line_fold == fold) & (drug_fold == fold)


def centres(pc, zpre, line_idx_kept):
    used = np.unique(line_idx_kept)
    return pc[used].mean(0), zpre[used].mean(0)


def training_frame():
    rows = hs.load_rows()
    panels = hs.read_json(SRC_EXP / "panels.json")
    line_order = list(rows["line_order"]); li = {c: i for i, c in enumerate(line_order)}
    f = {"rows": rows, "panels": panels, "line_order": line_order, "li": li,
         "drug": rows["t_drug"], "dose": rows["t_dose"].astype(np.float64), "line": rows["t_line"],
         "plate": rows["t_plate"], "ok": rows["t_ok"].astype(bool)}
    f["line_idx"] = np.array([li[c] for c in f["line"]])
    f["line_fold"] = np.array([panels["cell_lines"][c]["fold"] for c in f["line"]])
    f["drug_fold"] = np.array([panels["compounds"][d]["fold"] for d in f["drug"]])
    return f


def _tick(t0, msg):
    print(f"  [{(time.time() - t0) / 60:5.1f} min] {msg}", flush=True)


def command_train(args):
    if not (EXP_DIR / "plan.json").exists():
        raise SystemExit("no plan.json; run: python src/helios_shortlist2.py plan, and commit it first")
    t0 = time.time()
    f = training_frame()
    rows = f["rows"]; eff = rows["t_effect"]; ok = f["ok"]
    fp_of = hs.drug_fingerprints()
    pc, zpre, bench = hs.line_features(f["line_order"])
    proj = reference_projection()
    v1 = hs.read_json(SRC_EXP / "model.json")
    best_cand = (v1["candidate_only"]["id_weight"], v1["candidate_only"]["lam_scale"])
    best_int = (v1["cell_aware"]["lam_cell_main"], v1["cell_aware"]["lam_own_gene"])
    n_gene = eff.shape[1]
    gsub = np.arange(0, n_gene, TUNE_GENE_STEP)
    _tick(t0, f"training rows {len(f['drug'])}, genes {n_gene}; refitting the base models without each fold")

    fits = {}
    for regime in REGIMES:
        for fold in FOLDS:
            keep, ev = cv_masks(regime, fold, f["line_fold"], f["drug_fold"])
            by_dose, mean, meta, B, a, cgm = hs._refit(rows, keep, best_cand, best_int, fp_of, pc, zpre, f["li"])
            pcc, zc = centres(pc, zpre, f["line_idx"][keep])
            cand, cell = base_rows(by_dose, B, a, cgm, pc, zpre, fp_of, f["drug"], f["dose"], f["line_idx"])
            fits[(regime, fold)] = {"keep": keep, "ev": ev, "pcc": pcc, "zc": zc,
                                    "cand": cand.astype(np.float32), "cell": cell.astype(np.float32)}
        _tick(t0, f"base refits done for regime '{regime}'")

    P_all = pc[f["line_idx"]]; Z_all = zpre[f["line_idx"]]

    def criterion(regime, fold, K, lam_pc, idw, lam_z, cols):
        ft = fits[(regime, fold)]
        keep, ev = ft["keep"], ft["ev"]
        P = P_all - ft["pcc"][None, :]; Z = Z_all[:, cols] - ft["zc"][cols][None, :]
        resid = eff[keep][:, cols].astype(np.float64) - ft["cell"][keep][:, cols]
        W, S, meta = fit_slopes(resid, ok[keep][:, cols], f["drug"][keep], f["dose"][keep], P[keep], Z[keep], K, lam_pc, lam_z)
        return [(idw_i, _wc(ft, smooth_slopes(W, S, meta, fp_of, idw_i, best_cand[1]), P, Z, ev, cols)) for idw_i in idw]

    def _wc(ft, sl, P, Z, ev, cols):
        inter = interaction_rows(sl, fp_of, f["drug"][ev], f["dose"][ev], P[ev], Z[ev])
        err = ft["cell"][ev][:, cols] + inter - eff[ev][:, cols]
        return within_context(err, ok[ev][:, cols], f["line"][ev], f["plate"][ev], f["dose"][ev])

    def base_wc(regime, fold, cols, which="cell"):
        ft = fits[(regime, fold)]; ev = ft["ev"]
        return within_context(ft[which][ev][:, cols].astype(np.float64) - eff[ev][:, cols], ok[ev][:, cols],
                              f["line"][ev], f["plate"][ev], f["dose"][ev])

    tune_regimes = ("line", "compound")
    base = {r: sum(base_wc(r, fo, gsub)[0].sum() for fo in FOLDS) for r in tune_regimes}
    table = []
    scores = {}
    for K in K_GRID:
        for lam_pc in LAM_PC_GRID:
            acc = {(idw, r): 0.0 for idw in SLOPE_ID_WEIGHTS for r in tune_regimes}
            for r in tune_regimes:
                for fo in FOLDS:
                    for idw, (sse, _) in criterion(r, fo, K, lam_pc, SLOPE_ID_WEIGHTS, None, gsub):
                        acc[(idw, r)] += sse.sum()
            for idw in SLOPE_ID_WEIGHTS:
                ratios = {r: acc[(idw, r)] / base[r] for r in tune_regimes}
                scores[(K, lam_pc, idw)] = float(np.mean(list(ratios.values())))
                table.append(OrderedDict([("K", K), ("ridge_components", lam_pc), ("identity_weight", idw), ("own_gene_ridge", None),
                                          ("ratio_line_folds", round(ratios["line"], 5)),
                                          ("ratio_compound_folds", round(ratios["compound"], 5)),
                                          ("mean_ratio", round(scores[(K, lam_pc, idw)], 5))]))
            _tick(t0, f"  K={K} ridge={lam_pc}: " + ", ".join(f"idw {i}: {scores[(K, lam_pc, i)]:.4f}" for i in SLOPE_ID_WEIGHTS))
    best_pc = min(scores, key=scores.get)
    K, lam_pc, idw = best_pc
    z_scores = {None: scores[best_pc]}
    for lam_z in LAM_Z_GRID:
        acc = {r: 0.0 for r in tune_regimes}
        for r in tune_regimes:
            for fo in FOLDS:
                acc[r] += criterion(r, fo, K, lam_pc, (idw,), lam_z, gsub)[0][1][0].sum()
        ratios = {r: acc[r] / base[r] for r in tune_regimes}
        z_scores[lam_z] = float(np.mean(list(ratios.values())))
        table.append(OrderedDict([("K", K), ("ridge_components", lam_pc), ("identity_weight", idw), ("own_gene_ridge", lam_z),
                                  ("ratio_line_folds", round(ratios["line"], 5)),
                                  ("ratio_compound_folds", round(ratios["compound"], 5)),
                                  ("mean_ratio", round(z_scores[lam_z], 5))]))
        _tick(t0, f"  own-gene ridge {lam_z}: {z_scores[lam_z]:.4f}")
    lam_z = min(z_scores, key=z_scores.get)
    _tick(t0, f"chosen: K={K}, ridge={lam_pc}, identity weight={idw}, own-gene ridge={lam_z}; ratio {z_scores[lam_z]:.4f} (cell_aware = 1)")

    # within-context error of every model, per gene and regime, at the chosen setting, on all genes
    allg = np.arange(n_gene)
    sd = {m: np.zeros((len(REGIMES), n_gene)) for m in ("candidate_only", "cell_aware", "cell_interaction")}
    cv_summary = OrderedDict()
    for ri, regime in enumerate(REGIMES):
        tot = {m: [np.zeros(n_gene), np.zeros(n_gene)] for m in sd}
        for fo in FOLDS:
            for m, which in (("candidate_only", "cand"), ("cell_aware", "cell")):
                s, d = base_wc(regime, fo, allg, which)
                tot[m][0] += s; tot[m][1] += d
            s, d = criterion(regime, fo, K, lam_pc, (idw,), lam_z, allg)[0][1]
            tot["cell_interaction"][0] += s; tot["cell_interaction"][1] += d
        for m in sd:
            sd[m][ri] = np.sqrt(tot[m][0] / np.maximum(tot[m][1], 1))
        cv_summary[regime] = OrderedDict([
            ("corresponds_to", REGIMES[regime]),
            ("within_context_error_ratio_to_cell_aware", OrderedDict(
                (m, round(float(tot[m][0].sum() / tot["cell_aware"][0].sum()), 5)) for m in sd)),
            ("median_within_context_sd", OrderedDict((m, round(float(np.median(sd[m][ri])), 5)) for m in sd))])
        _tick(t0, f"within-context error, regime '{regime}': " + json.dumps(cv_summary[regime]["within_context_error_ratio_to_cell_aware"]))
    del fits

    # final fit on the whole training block
    keep = np.ones(len(f["drug"]), bool)
    by_dose, mean, meta, B, a, cgm = hs._refit(rows, keep, best_cand, best_int, fp_of, pc, zpre, f["li"])
    v1m = dict(np.load(SRC_LOCAL / "model.npz", allow_pickle=True))
    same_base = bool(np.allclose(B, v1m["B"]) and np.allclose(a, v1m["a"]))
    pcc, zc = centres(pc, zpre, f["line_idx"])
    cand, cell = base_rows(by_dose, B, a, cgm, pc, zpre, fp_of, f["drug"], f["dose"], f["line_idx"])
    W, S, smeta = fit_slopes(eff.astype(np.float64) - cell, ok, f["drug"], f["dose"], P_all - pcc[None, :],
                             Z_all - zc[None, :], K, lam_pc, lam_z)
    sl = smooth_slopes(W, S, smeta, fp_of, idw, best_cand[1])
    train_lines = sorted(set(f["line"]))
    res_train = np.nanmedian(rows["resolution"][[f["li"][c] for c in train_lines]].astype(np.float64), axis=0)
    LOCAL.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        LOCAL / "model.npz", B=B, a=a, cgm=cgm, bench=np.array(bench), line_order=np.array(f["line_order"]), pc=pc, zpre=zpre,
        ccm_mean=mean, ccm_drug=np.array([m[0] for m in meta]), ccm_dose=np.array([m[1] for m in meta], dtype=np.float64),
        K=np.array(K), pc_centre=pcc, z_centre=zc, resolution_training_median=res_train,
        sd_candidate_only=sd["candidate_only"], sd_cell_aware=sd["cell_aware"], sd_cell_interaction=sd["cell_interaction"],
        train_lines=np.array(train_lines), train_drugs=np.array(sorted(set(f["drug"]))),
        proj_genes=proj["dep_genes"], proj_gmean=proj["gmean"], proj_gsd=proj["gsd"], proj_comps=proj["comps"],
        proj_pcsd=proj["pcsd"], proj_bcol=proj["bcol"],
        **{f"alpha_{d:g}": by_dose[d]["alpha"] for d in by_dose},
        **{f"drugs_{d:g}": np.array(by_dose[d]["drugs"]) for d in by_dose},
        **{f"fp_{d:g}": by_dose[d]["fp"].astype(np.uint8) for d in by_dose},
        **{f"idw_{d:g}": np.array(by_dose[d]["id_weight"]) for d in by_dose},
        **{f"salpha_{d:g}": sl[d]["alpha"].astype(np.float32) for d in sl},
        **{f"sdrugs_{d:g}": np.array(sl[d]["drugs"]) for d in sl},
        **{f"sfp_{d:g}": sl[d]["fp"].astype(np.uint8) for d in sl},
        sidw=np.array(idw))
    model = OrderedDict([
        ("format", "qhl-helios-shortlist-model/2"), ("experiment_id", EXPERIMENT), ("made_utc", hs.utc_now()),
        ("version", "helios-shortlist-0.2.0"),
        ("inputs", OrderedDict(rows_sha256=hs.sha256_file(SRC_LOCAL / "rows.npz"),
                               plan_sha256=hs.sha256_file(EXP_DIR / "plan.json"),
                               genes_sha256=hs.sha256_file(SRC_EXP / "genes.json"),
                               panels_sha256=hs.sha256_file(SRC_EXP / "panels.json"),
                               base_model_json_sha256=hs.sha256_file(SRC_EXP / "model.json"))),
        ("base_models_reproduce_helios_shortlist_1", same_base),
        ("cell_interaction", OrderedDict([("K", K), ("ridge_components", lam_pc), ("identity_weight", idw),
                                          ("own_gene_ridge", lam_z), ("slope_kernel_ridge", best_cand[1]),
                                          ("tuning_mean_ratio", round(z_scores[lam_z], 5)),
                                          ("note", "ratio of within-context squared error to cell_aware, mean over line folds and "
                                                   "compound folds, every fifth gene; below 1 means the added term helped inside training")])),
        ("tuning_table", table),
        ("within_context_error_all_genes", cv_summary),
        ("training_rows", int(len(f["drug"]))), ("training_lines", len(train_lines)), ("benchmark_genes", int(n_gene)),
        ("note", "Fitted on the training block only (development scaffolds x development cell lines). No held-out effect was read."),
    ])
    hs.write_json(EXP_DIR / "model.json", model)
    _tick(t0, "model written")
    print(json.dumps({"cell_interaction": model["cell_interaction"], "within_context_error": cv_summary,
                      "base_models_reproduce_helios_shortlist_1": same_base}, indent=1))
    return 0


# --------------------------------------------------------------------------- predict (labels held out)

def load_model(path=None):
    m = dict(np.load(path or (LOCAL / "model.npz"), allow_pickle=True))
    doses = sorted({float(k.split("_", 1)[1]) for k in m if k.startswith("alpha_")})
    by_dose, sl = {}, {}
    K = int(m["K"]); n_gene = len(m["bench"])
    for d in doses:
        key = f"{d:g}"
        by_dose[d] = {"drugs": list(m[f"drugs_{key}"]), "fp": m[f"fp_{key}"].astype(np.float64),
                      "alpha": m[f"alpha_{key}"], "id_weight": float(m[f"idw_{key}"])}
        sl[d] = {"drugs": list(m[f"sdrugs_{key}"]), "fp": m[f"sfp_{key}"].astype(np.float64),
                 "alpha": m[f"salpha_{key}"].astype(np.float64), "id_weight": float(m["sidw"]), "K": K, "n_gene": n_gene}
    ccm_meta = list(zip([str(x) for x in m["ccm_drug"]], [float(x) for x in m["ccm_dose"]]))
    return m, by_dose, sl, ccm_meta


def _panel_interaction(sl, fp_of, drugs, dose, pcc_line, zc_line, cache):
    out = np.zeros((len(zc_line), len(drugs)))
    for j, dr in enumerate(drugs):
        k = (dr, dose)
        if k not in cache:
            cache[k] = slope_predict(sl, dr, dose, fp_of)
        W, s = cache[k]
        out[:, j] = pcc_line[:W.shape[0]] @ W + s * zc_line
    return out


def command_predict(args):
    t0 = time.time()
    panels = hs.read_json(SRC_EXP / "panels.json")
    contexts = hs.read_json(EXP_DIR / "contexts.json")
    v1lock = hs.read_json(SRC_EXP / "lock.json")
    if hs.sha256_file(SRC_LOCAL / "predictions.npz") != v1lock["local_inputs_sha256"]["predictions.npz"]:
        raise SystemExit("helios-shortlist-1 predictions.npz does not match its lock")
    P1 = dict(np.load(SRC_LOCAL / "predictions.npz", allow_pickle=True))
    m, by_dose, sl, ccm_meta = load_model()
    fp_of = hs.drug_fingerprints()
    bench = list(m["bench"]); nb = len(bench)
    line_order = list(m["line_order"]); li = {c: i for i, c in enumerate(line_order)}
    pc, zpre = m["pc"], m["zpre"]
    plist = panels["panels"]
    assert [p["panel"] for p in plist] == list(P1["panel"])
    inter = np.zeros((len(plist), nb, hs.PANEL_SIZE), dtype=np.float32)
    cache = {}
    for pi, pan in enumerate(plist):
        l = li[pan["cell_line"]]
        inter[pi] = _panel_interaction(sl, fp_of, pan["compounds"], float(pan["dose_uM"]), pc[l] - m["pc_centre"],
                                       zpre[l] - m["z_centre"], cache)
    pred = P1["pred_cell_aware"] + inter
    span = pred.max(-1) - pred.min(-1)
    withhold = span < (hs.TIE_Z * m["resolution_training_median"])[None, :]
    _tick(t0, f"cell_interaction predictions for {len(plist)} panels")

    # transfer: remove every training line of one cancer type, refit, predict that type's held-out lines
    f = training_frame()
    v1 = hs.read_json(SRC_EXP / "model.json"); m2 = hs.read_json(EXP_DIR / "model.json")["cell_interaction"]
    best_cand = (v1["candidate_only"]["id_weight"], v1["candidate_only"]["lam_scale"])
    best_int = (v1["cell_aware"]["lam_cell_main"], v1["cell_aware"]["lam_own_gene"])
    ctype = {c: v["cancer_type"] for c, v in contexts["cell_lines"].items()}
    row_type = np.array([ctype[c] for c in f["line"]])
    eff = f["rows"]["t_effect"]
    lo_idx, lo_type, lo = [], [], {k: [] for k in ("ccm", "candidate_only", "cell_aware", "cell_interaction")}
    for T in contexts["transfer_cancer_types"]:
        keep = row_type != T
        bd, mean, meta, B, a, cgm = hs._refit(f["rows"], keep, best_cand, best_int, fp_of, pc, zpre, f["li"])
        pcc, zc = centres(pc, zpre, f["line_idx"][keep])
        cand, cell = base_rows(bd, B, a, cgm, pc, zpre, fp_of, f["drug"][keep], f["dose"][keep], f["line_idx"][keep])
        W, S, smeta = fit_slopes(eff[keep].astype(np.float64) - cell, f["ok"][keep], f["drug"][keep], f["dose"][keep],
                                 pc[f["line_idx"][keep]] - pcc[None, :], zpre[f["line_idx"][keep]] - zc[None, :],
                                 m2["K"], m2["ridge_components"], m2["own_gene_ridge"])
        slT = smooth_slopes(W, S, smeta, fp_of, m2["identity_weight"], m2["slope_kernel_ridge"])
        scache, n = {}, 0
        for pi, pan in enumerate(plist):
            if pan["category"] != "familiar_compound_unseen_line" or ctype[pan["cell_line"]] != T:
                continue
            l = li[pan["cell_line"]]; dose = float(pan["dose_uM"]); drugs = pan["compounds"]
            cand_c = np.stack([hs.cand_predict(bd, dr, dose, fp_of) for dr in drugs], axis=1)             # (gene, 10)
            ccm_c = np.stack([np.nan_to_num(hs.ccm_predict(mean, meta, dr, dose, fp_of)[0]) for dr in drugs], axis=1)
            cell_c = cand_c + (pc[l] @ B)[:, None] + a[:, None] * (cand_c - cgm[:, None]) * zpre[l][:, None]
            ci_c = cell_c + _panel_interaction(slT, fp_of, drugs, dose, pc[l] - pcc, zpre[l] - zc, scache)
            lo_idx.append(pi); lo_type.append(T); n += 1
            for k, v in (("ccm", ccm_c), ("candidate_only", cand_c), ("cell_aware", cell_c), ("cell_interaction", ci_c)):
                lo[k].append(v.astype(np.float32))
        _tick(t0, f"transfer refit without training lines of '{T}': {n} panels")
    np.savez_compressed(
        LOCAL / "predictions.npz", panel=P1["panel"], pred_cell_interaction=pred, withhold=withhold,
        lo_idx=np.array(lo_idx), lo_type=np.array(lo_type),
        **{f"lo_pred_{k}": np.stack(v) for k, v in lo.items()})
    elig = P1["elig"]
    audit = OrderedDict([
        ("panels", len(plist)), ("benchmark_genes", nb), ("panel_gene_pairs_eligible", int(elig.sum())),
        ("eligible_pairs_withheld_by_cell_interaction", int((withhold & elig).sum())),
        ("transfer_panels", OrderedDict((T, int(sum(1 for t in lo_type if t == T))) for T in contexts["transfer_cancer_types"])),
        ("model_version", hs.read_json(EXP_DIR / "model.json")["version"]),
        ("labels_read", "none: predict uses pretreatment inputs, training effects and training-line resolution only"),
    ])
    hs.write_json(EXP_DIR / "predict-audit.json", audit)
    print(json.dumps(audit, indent=1))
    return 0


LOCK_LOCAL = ("model.npz", "predictions.npz")
LOCK_EXP = ("plan.json", "contexts.json", "model.json", "predict-audit.json")


def command_lock(args):
    doc = OrderedDict([
        ("format", "qhl-helios-shortlist-lock/2"), ("experiment_id", EXPERIMENT), ("made_utc", hs.utc_now()),
        ("model_version", hs.read_json(EXP_DIR / "model.json")["version"]),
        ("statement", "The cell_interaction model, its predictions and the transfer predictions are fixed here. No "
                      "held-out effect was read to make them. The held-out panels were scored once before, in "
                      "helios-shortlist-1; this is a second look and a DEVELOPMENT benchmark."),
        ("local_inputs_sha256", OrderedDict((n, hs.sha256_file(LOCAL / n)) for n in LOCK_LOCAL)),
        ("committed_sha256", OrderedDict((n, hs.sha256_file(EXP_DIR / n)) for n in LOCK_EXP)),
        ("helios_shortlist_1_lock_sha256", hs.sha256_file(SRC_EXP / "lock.json")),
    ])
    hs.write_json(EXP_DIR / "lock.json", doc)
    print(json.dumps({"lock_sha256": hs.sha256_file(EXP_DIR / "lock.json"),
                      "predictions_sha256": doc["local_inputs_sha256"]["predictions.npz"]}, indent=1))
    return 0


# --------------------------------------------------------------------------- score (vectorized)

_REF_BEST = np.array([1 - (comb(hs.PANEL_SIZE - k, hs.PICKS) / comb(hs.PANEL_SIZE, hs.PICKS) if hs.PANEL_SIZE - k >= hs.PICKS else 0.0)
                      for k in range(hs.PANEL_SIZE + 1)])


def measured_tensor(rows, panel_names, compounds):
    """Measured effect and mask as (panel, gene, candidate), in each panel's candidate order."""
    at = {(str(p), str(d)): i for i, (p, d) in enumerate(zip(rows["p_panel"], rows["p_drug"]))}
    n, nb = len(panel_names), rows["p_effect"].shape[1]
    meas = np.full((n, nb, hs.PANEL_SIZE), np.nan); mok = np.zeros((n, nb, hs.PANEL_SIZE), bool)
    pe, po = rows["p_effect"], rows["p_ok"]
    for pi, pan in enumerate(panel_names):
        for j, dr in enumerate(compounds[pi]):
            i = at.get((str(pan), str(dr)))
            if i is not None:
                meas[pi, :, j] = pe[i]; mok[pi, :, j] = po[i].astype(bool)
    return meas, mok


def truth(meas, mok, elig, tol, direction):
    """What was measured, per (panel, gene): desirability, validity, tie-aware sets and the zero-change reference."""
    valid = mok.all(-1) & elig
    s = np.where(valid[..., None], -meas if direction == "decrease" else meas, 0.0)
    srt = -np.sort(-s, axis=-1)
    best, third = srt[..., 0], srt[..., 2]
    best_set = s >= (best - tol - 1e-12)[..., None]
    top3_set = s >= (third - tol - 1e-12)[..., None]
    order = np.argsort(-s, axis=-1, kind="stable")
    strict3 = np.zeros(s.shape, bool)
    np.put_along_axis(strict3, order[..., :hs.PICKS], True, axis=-1)
    return {"valid": valid, "s": s, "best": best, "best_set": best_set, "top3_set": top3_set,
            "strict_best": order[..., 0], "strict3": strict3,
            "ref": {"best_in_top3": _REF_BEST[best_set.sum(-1)], "recovered": hs.PICKS * top3_set.sum(-1) / hs.PANEL_SIZE,
                    "regret": best - s.mean(-1),
                    "best_in_top3_strict": np.full(valid.shape, hs.PICKS / hs.PANEL_SIZE),
                    "recovered_strict": np.full(valid.shape, hs.PICKS * hs.PICKS / hs.PANEL_SIZE)}}


def model_metrics(tr, pred, meas, direction):
    """Per (panel, gene) metrics of one model's three picks. Ties in prediction keep panel order (stable sort)."""
    sp = -pred if direction == "decrease" else pred
    picks = np.argsort(-sp, axis=-1, kind="stable")[..., :hs.PICKS]
    first = picks[..., :1]
    return {"picks": np.sort(picks, axis=-1).astype(np.int8), "first": first[..., 0].astype(np.int8),
            "best_in_top3": np.take_along_axis(tr["best_set"], picks, -1).any(-1).astype(np.float64),
            "recovered": np.take_along_axis(tr["top3_set"], picks, -1).sum(-1).astype(np.float64),
            "regret": tr["best"] - np.take_along_axis(tr["s"], first, -1)[..., 0],
            "best_in_top3_strict": (picks == tr["strict_best"][..., None]).any(-1).astype(np.float64),
            "recovered_strict": np.take_along_axis(tr["strict3"], picks, -1).sum(-1).astype(np.float64),
            "abs_error": np.nanmean(np.abs(pred - meas), axis=-1)}


METRICS = ("best_in_top3", "best_in_top3_strict", "recovered", "recovered_strict", "regret")


def group_boot(group, num_a, num_b, den, draws=hs.BOOT_DRAWS, seed=0):
    """Means of two per-panel sums over a common denominator, and their paired difference, resampling groups.

    group: one label per panel; groups are ordered by first appearance, as in helios-shortlist-1."""
    use = den > 0
    labels, first = [], {}
    for g in np.asarray(group)[use]:
        if g not in first:
            first[g] = len(labels); labels.append(g)
    gi = np.array([first[g] for g in np.asarray(group)[use]], dtype=int)
    nk = len(labels)
    if nk == 0:
        return None
    ga = np.bincount(gi, weights=num_a[use], minlength=nk); gb = np.bincount(gi, weights=num_b[use], minlength=nk)
    gn = np.bincount(gi, weights=den[use], minlength=nk)
    out = OrderedDict([("groups", nk), ("a", float(ga.sum() / gn.sum())), ("b", float(gb.sum() / gn.sum())),
                       ("difference", float((ga.sum() - gb.sum()) / gn.sum()))])
    if nk < 2:
        out["interval"] = None; out["note"] = "one independent group: no interval"
        return out
    rng = np.random.default_rng(seed)
    A = np.empty(draws); Bv = np.empty(draws)
    for t in range(draws):
        cnt = np.bincount(rng.choice(nk, nk, replace=True), minlength=nk).astype(np.float64)
        d = cnt @ gn
        A[t] = (cnt @ ga) / d; Bv[t] = (cnt @ gb) / d
    q = lambda x: [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))]
    out.update([("a_interval", q(A)), ("b_interval", q(Bv)), ("interval", q(A - Bv)),
                ("share_of_draws_above_0", float(np.mean(A - Bv > 0)))])
    return out


def _mean(x, mask):
    n = int(mask.sum())
    return float(x[mask].mean()) if n else None


def summarize(mask, tr, mm, withhold, panel_line, panel_mask=None):
    """Counts, abstentions and every metric for the pairs in mask (panel, gene)."""
    n = int(mask.sum())
    if n == 0:
        return OrderedDict([("panel_gene_pairs", 0), ("note", "no rows: not evaluated")])
    panels_in = mask.any(1)
    answered = mask & ~withhold
    doc = OrderedDict([
        ("panel_gene_pairs", n), ("panels", int(panels_in.sum())), ("cell_lines", int(len(set(np.asarray(panel_line)[panels_in])))),
        ("answered_share", round(float(answered.sum() / n), 4)), ("withheld_share", round(1 - float(answered.sum() / n), 4)),
        ("zero_change_reference", OrderedDict((k, round(_mean(tr["ref"][k], mask), 4)) for k in METRICS))])
    for k in METRICS + ("abs_error",):
        doc[k] = OrderedDict((name, round(_mean(mm[name][k], mask), 4)) for name in mm)
    if answered.any():
        doc["answered_only"] = OrderedDict([("panel_gene_pairs", int(answered.sum()))] + [
            (k, OrderedDict([("zero_change_reference", round(_mean(tr["ref"][k], answered), 4))] +
                            [(name, round(_mean(mm[name][k], answered), 4)) for name in mm]))
            for k in ("best_in_top3", "recovered", "regret")])
    return doc


def changed_block(mask, mm, a="cell_interaction", b="candidate_only"):
    ch = mask & (mm[a]["picks"] != mm[b]["picks"]).any(-1)
    n = int(mask.sum()); c = int(ch.sum())
    if n == 0:
        return None
    out = OrderedDict([("share", round(c / n, 4)), ("pairs_changed", c),
                       ("first_pick_changed_share", round(float((mask & (mm[a]["first"] != mm[b]["first"])).sum() / n), 4))])
    for k in ("recovered", "best_in_top3"):
        d = mm[a][k][ch] - mm[b][k][ch]
        out[k] = OrderedDict([("helped", int((d > 0).sum())), ("hurt", int((d < 0).sum())), ("neutral", int((d == 0).sum())),
                              ("net_gain_per_changed_pair", round(float(d.mean()), 4) if c else 0.0)])
    d = mm[b]["regret"][ch] - mm[a]["regret"][ch]
    out["regret_saved_per_changed_pair"] = round(float(d.mean()), 4) if c else 0.0
    return out


def paired_block(mask, mm, panel_line, a="cell_interaction", others=("candidate_only", "ccm")):
    den = mask.sum(1).astype(np.float64)
    out = OrderedDict()
    for b in others:
        out[f"{a}_minus_{b}"] = OrderedDict(
            (k, group_boot(panel_line, np.where(mask, mm[a][k], 0).sum(1), np.where(mask, mm[b][k], 0).sum(1), den))
            for k in ("best_in_top3", "recovered", "regret"))
    return out


def versus_reference(mask, tr, mm, panel_line, model, metric="best_in_top3"):
    den = mask.sum(1).astype(np.float64)
    return group_boot(panel_line, np.where(mask, mm[model][metric], 0).sum(1), np.where(mask, tr["ref"][metric], 0).sum(1), den)


def order_reliability(tr, pred, sd_pair, tol, cat_idx, direction, n_cat):
    """Among pairs of candidates the assay resolves: share measured in the predicted order, by z bin and category."""
    sp = -pred if direction == "decrease" else pred
    nb_bins = len(Z_BINS) - 1
    agree = np.zeros((n_cat, nb_bins)); total = np.zeros((n_cat, nb_bins)); unresolved = np.zeros((n_cat, nb_bins))
    cat = np.broadcast_to(cat_idx[:, None], tr["valid"].shape)
    for i in range(hs.PANEL_SIZE):
        for j in range(i + 1, hs.PANEL_SIZE):
            dp = (sp[..., i] - sp[..., j]).astype(np.float64); dm = tr["s"][..., i] - tr["s"][..., j]
            z = np.abs(dp) / (np.sqrt(2.0) * sd_pair)
            b = np.clip(np.digitize(z, Z_BINS) - 1, 0, nb_bins - 1)
            res = tr["valid"] & (np.abs(dm) >= tol)
            ok_ = res & (np.sign(dp) == np.sign(dm))
            flat = cat * nb_bins + b
            total += np.bincount(flat[res], minlength=n_cat * nb_bins).reshape(n_cat, nb_bins)
            agree += np.bincount(flat[ok_], minlength=n_cat * nb_bins).reshape(n_cat, nb_bins)
            unresolved += np.bincount(flat[tr["valid"] & ~res], minlength=n_cat * nb_bins).reshape(n_cat, nb_bins)
    return agree, total, unresolved


def regression_check(valid, cats, lines, tr, mm):
    """Confirm the vectorized scorer reproduces helios-shortlist-1's committed category-A numbers for the
    three v1 models. If this fails, the rewrite is wrong and scoring must not proceed."""
    v1 = hs.read_json(SRC_EXP / "result.json")["directions"]["decrease"]
    a = v1["by_category"]["familiar_compound_unseen_line"]
    mask = valid & (cats == "familiar_compound_unseen_line")[:, None]
    rows = []
    ok_all = True

    def cmp(name, got, want, tol=1e-6):
        nonlocal ok_all
        passed = want is not None and abs(got - want) <= tol
        ok_all = ok_all and passed
        rows.append(OrderedDict([("check", name), ("got", round(float(got), 6)), ("want", want), ("ok", passed)]))

    for metric in ("best_in_top3", "recovered", "regret"):
        for model in ("ccm", "candidate_only", "cell_aware"):
            cmp(f"{metric}.{model}", _mean(mm[model][metric], mask), a[metric][model])
    for metric in ("best_in_top3", "recovered", "regret"):
        cmp(f"zero_ref.{metric}", _mean(tr["ref"][metric], mask), a["zero_change_reference"][metric])
    den = mask.sum(1).astype(np.float64)
    boot = group_boot(lines, np.where(mask, mm["cell_aware"]["recovered"], 0).sum(1),
                      np.where(mask, mm["candidate_only"]["recovered"], 0).sum(1), den)
    want = v1["primary"]["paired"]
    # the bootstrap draws are the guaranteed-equal quantities (same seed, same first-appearance group stream);
    # the point estimate v1 stored as paired_diff is the bootstrap mean, which is not exactly the observed mean.
    for got_key, want_key in (("a_interval", "cell_aware_ci"), ("b_interval", "candidate_only_ci"),
                              ("interval", "paired_diff_ci")):
        for k in (0, 1):
            cmp(f"recovered_bootstrap.{want_key}[{k}]", boot[got_key][k], want[want_key][k])
    cmp("scored_pairs", float(valid.sum()), float(sum(d["scored_panel_gene_pairs"]
        for d in hs.read_json(SRC_EXP / "result.json")["directions"].values()) / 2))
    return OrderedDict([("reproduces_helios_shortlist_1", ok_all), ("checks", rows)])


def _ranks(x):
    r = np.empty(len(x), int); r[np.argsort(-x, kind="stable")] = np.arange(1, len(x) + 1)
    return r


def demonstration_cases(contexts, P1, meas, mok, preds, sd_by_cat, reliability, direction="decrease"):
    """One complete ten-row table per cancer type with a held-out line, chosen by the registered metadata rule."""
    panels = list(P1["panel"]); bench = list(P1["bench"]); lines = list(P1["line"]); doses = P1["dose"]
    vline = {c: i for i, c in enumerate(P1["vline"])}
    cases = []
    for t, v in contexts["cancer_types"].items():
        if not v["held_out"]:
            continue
        line = v["held_out"][0]
        mine = [i for i, p in enumerate(panels) if lines[i] == line and doses[i] == 5.0 and str(p).startswith("A-")]
        g = bench.index(hs.NAMED_GENE)
        ok_pan = [i for i in mine if P1["elig"][i, g]]
        if not ok_pan:
            g = next((k for k in np.argsort(bench) if any(P1["elig"][i, k] for i in mine)), None)
            ok_pan = [i for i in mine if g is not None and P1["elig"][i, g]]
        if not ok_pan:
            cases.append(OrderedDict([("cancer_type", t), ("cell_line", line), ("note", "no eligible 5 uM panel")]))
            continue
        plate = lambda i: int(str(panels[i]).split("-")[1][1:])
        pi = min(ok_pan, key=lambda i: (plate(i), str(panels[i])))
        comps = list(P1["compounds"][pi])
        m_eff = meas[pi, g]; full = bool(mok[pi, g].all())
        rl = float(P1["resolution"][vline[line], g]); tol = hs.TIE_Z * rl
        sgn = -1.0 if direction == "decrease" else 1.0
        s_m = sgn * m_eff
        pr = {k: preds[k][pi, g].astype(np.float64) for k in preds}
        rk = {k: _ranks(sgn * pr[k]) for k in pr}
        rm = _ranks(s_m) if full else None
        sd = float(sd_by_cat["familiar_compound_unseen_line"][g])
        lead = int(np.argmin(rk["cell_interaction"]))
        rows = []
        for j, d in enumerate(comps):
            z_lead = abs(pr["cell_interaction"][j] - pr["cell_interaction"][lead]) / (np.sqrt(2) * sd)
            rows.append(OrderedDict([
                ("candidate", d), ("predicted_effect", round(float(pr["cell_interaction"][j]), 4)),
                ("predicted_rank", int(rk["cell_interaction"][j])),
                ("not_distinguished_from_leader", bool(j != lead and z_lead < hs.TIE_Z)),
                ("candidate_only_rank", int(rk["candidate_only"][j])), ("cross_cell_mean_rank", int(rk["ccm"][j])),
                ("measured_effect", round(float(m_eff[j]), 4) if full else None),
                ("measured_rank", int(rm[j]) if full else None),
                ("unresolved_from_neighbour", bool(np.sum(np.abs(s_m - s_m[j]) < tol) > 1) if full else None),
                ("compound_in_training", True), ("cell_line_in_training", False)]))
        rows.sort(key=lambda r: r["predicted_rank"])
        top = [r["candidate"] for r in rows[:hs.PICKS]]
        meas_top = [r["candidate"] for r in sorted(rows, key=lambda r: r["measured_rank"] or 99)[:hs.PICKS]] if full else None
        cases.append(OrderedDict([
            ("cancer_type", t), ("disease", contexts["cell_lines"][line]["disease"]), ("cell_line", line),
            ("cell_line_name", contexts["cell_lines"][line]["name"]), ("sample_source", contexts["cell_lines"][line]["sample_source"]),
            ("cancer_type_training_lines", v["training_lines"]),
            ("panel", str(panels[pi])), ("gene", bench[g]), ("readout", "RNA"), ("direction", direction), ("dose_uM", 5.0),
            ("exposure_hours", hs.EXPOSURE_H), ("unit", hs.EFFECT_UNIT), ("assay_resolution", round(rl, 4)),
            ("tie_tolerance", round(tol, 4)), ("within_context_prediction_sd", round(sd, 4)),
            ("predicted_top_three", top), ("measured_top_three", meas_top),
            ("recovered_strict", len(set(top) & set(meas_top)) if full else None),
            ("measured_best_in_predicted_top_three", (meas_top[0] in top) if full else None),
            ("rows", rows)]))
    return cases


def command_score(args):
    if not (EXP_DIR / "lock.json").exists():
        raise SystemExit("no lock.json; run: python src/helios_shortlist2.py lock, then commit and push it")
    if not args.allow_unpushed and not hs._committed_and_pushed(EXP_DIR / "lock.json"):
        raise SystemExit("lock.json is not committed and pushed. Commit and push it before scoring.")
    if (EXP_DIR / "result.json").exists() and not args.again:
        raise SystemExit("result.json exists; this experiment is scored once. Use --again only to reproduce it.")
    lock = hs.read_json(EXP_DIR / "lock.json")
    for n, h in lock["local_inputs_sha256"].items():
        if hs.sha256_file(LOCAL / n) != h:
            raise SystemExit(f"{n} changed since the lock. Scoring the locked predictions only.")
    t0 = time.time()
    contexts = hs.read_json(EXP_DIR / "contexts.json")
    P1 = dict(np.load(SRC_LOCAL / "predictions.npz", allow_pickle=True))
    P2 = dict(np.load(LOCAL / "predictions.npz", allow_pickle=True))
    m = dict(np.load(LOCAL / "model.npz", allow_pickle=True))
    rows = hs.load_rows()
    panels = list(P1["panel"]); lines = np.array([str(x) for x in P1["line"]]); cats = np.array([str(x) for x in P1["category"]])
    vline = {c: i for i, c in enumerate(P1["vline"])}
    tol = hs.TIE_Z * P1["resolution"][[vline[c] for c in lines]].astype(np.float64)      # (panel, gene)
    meas, mok = measured_tensor(rows, panels, P1["compounds"])
    preds = {"ccm": P1["pred_ccm"], "candidate_only": P1["pred_candidate_only"], "cell_aware": P1["pred_cell_aware"],
             "cell_interaction": P2["pred_cell_interaction"]}
    withhold = P2["withhold"]
    ctype = np.array([contexts["cell_lines"][c]["cancer_type"] for c in lines])
    source = np.array([contexts["cell_lines"][c]["sample_source"] for c in lines])
    cat_names = list(REGIMES.values()); cat_idx = np.array([cat_names.index(c) for c in cats])
    sd_ci = m["sd_cell_interaction"]; sd_co = m["sd_candidate_only"]
    sd_by_cat = {c: sd_ci[i] for i, c in enumerate(cat_names)}
    _tick(t0, "measured effects loaded")

    result = OrderedDict([
        ("format", "qhl-helios-shortlist-result/2"), ("experiment_id", EXPERIMENT), ("scored_utc", hs.utc_now()),
        ("status", "DEVELOPMENT benchmark on Tahoe-100M and a SECOND LOOK at panels first scored in helios-shortlist-1. "
                   "Not an independent confirmation."),
        ("model_version", hs.read_json(EXP_DIR / "model.json")["version"]), ("lock_sha256", hs.sha256_file(EXP_DIR / "lock.json")),
        ("effect_unit", hs.EFFECT_UNIT), ("tie_rule", f"two measured effects within {hs.TIE_Z} x assay resolution are unresolved"),
        ("models", OrderedDict([("ccm", "cross_cell_mean: the compound's mean effect over training lines"),
                                ("candidate_only", "structure and identity of the compound, no cell"),
                                ("cell_aware", "helios-shortlist-1 cell terms (cannot reorder a panel)"),
                                ("cell_interaction", "compound-specific slopes on the line's pretreatment profile (can reorder)")])),
        ("directions", OrderedDict())])

    keep_for_cases = None
    for direction in ("decrease", "increase"):
        tr = truth(meas, mok, P1["elig"], tol, direction)
        mm = {k: model_metrics(tr, preds[k], meas, direction) for k in MODELS}
        valid = tr["valid"]
        block = OrderedDict([("scored_panel_gene_pairs", int(valid.sum())), ("by_category", OrderedDict())])
        for c in cat_names:
            mask = valid & (cats == c)[:, None]
            doc = summarize(mask, tr, mm, withhold, lines)
            if doc["panel_gene_pairs"]:
                stronger = max(("ccm", "candidate_only"), key=lambda k: doc[PRIMARY][k])
                doc["stronger_simple_baseline"] = stronger
                doc["changed_top3_vs_candidate_only"] = changed_block(mask, mm)
                doc["paired"] = paired_block(mask, mm, lines)
                doc["cell_interaction_vs_zero_change"] = versus_reference(mask, tr, mm, lines, "cell_interaction")
                doc["candidate_only_vs_zero_change"] = versus_reference(mask, tr, mm, lines, "candidate_only")
            block["by_category"][c] = doc
        _tick(t0, f"{direction}: categories done")
        if direction == "decrease":
            reg = regression_check(valid, cats, lines, tr, mm)
            result["regression_vs_helios_shortlist_1"] = reg
            if not reg["reproduces_helios_shortlist_1"]:
                bad = [r for r in reg["checks"] if not r["ok"]]
                raise SystemExit("vectorized scorer does not reproduce helios-shortlist-1: "
                                 + json.dumps(bad))
            _tick(t0, "regression check vs helios-shortlist-1 passed")
            by_type = OrderedDict()
            for c in cat_names:
                by_type[c] = OrderedDict()
                for t in contexts["cancer_types"]:
                    mask = valid & ((cats == c) & (ctype == t))[:, None]
                    doc = summarize(mask, tr, mm, withhold, lines)
                    if doc["panel_gene_pairs"]:
                        doc["cancer_type_training_lines"] = contexts["cancer_types"][t]["training_lines"]
                        doc["changed_top3_vs_candidate_only"] = changed_block(mask, mm)
                        doc["cell_interaction_minus_candidate_only"] = paired_block(mask, mm, lines, others=("candidate_only",))["cell_interaction_minus_candidate_only"]
                        doc["cell_interaction_vs_zero_change"] = versus_reference(mask, tr, mm, lines, "cell_interaction")
                        doc["candidate_only_vs_zero_change"] = versus_reference(mask, tr, mm, lines, "candidate_only")
                        by_type[c][t] = doc
            block["by_cancer_type"] = by_type
            by_source = OrderedDict()
            for src in sorted(set(source)):
                by_source[src] = OrderedDict((c, summarize(valid & ((cats == c) & (source == src))[:, None], tr, mm, withhold, lines))
                                             for c in cat_names)
            for absent in contexts["sample_sources_absent"]:
                by_source[absent] = OrderedDict([("panel_gene_pairs", 0), ("note", "no rows in Tahoe-100M: not evaluated; no result here covers it")])
            block["by_sample_source"] = by_source
            _tick(t0, "cancer types and sample sources done")

            # order reliability, checked
            rel = OrderedDict()
            for name, sdm in (("cell_interaction", sd_ci), ("candidate_only", sd_co)):
                sd_pair = sdm[cat_idx]                                   # (panel, gene)
                ag, tot, unres = order_reliability(tr, preds[name], sd_pair, tol, cat_idx, direction, len(cat_names))
                rel[name] = OrderedDict()
                for ci, c in enumerate(cat_names):
                    rel[name][c] = [OrderedDict([("z", Z_LABELS[b]), ("resolved_pairs", int(tot[ci, b])),
                                                 ("measured_in_predicted_order", round(float(ag[ci, b] / tot[ci, b]), 4) if tot[ci, b] else None),
                                                 ("pairs_the_assay_could_not_resolve", int(unres[ci, b]))])
                                    for b in range(len(Z_LABELS))]
            block["order_reliability"] = rel
            _tick(t0, "order reliability done")

            # transfer: the same panels, scored by models refitted without the cancer type
            lo_idx = P2["lo_idx"].astype(int); lo_type = np.array([str(x) for x in P2["lo_type"]])
            sub = lambda x: x[lo_idx]
            tr_lo = {k: (sub(v) if isinstance(v, np.ndarray) else {kk: sub(vv) for kk, vv in v.items()}) for k, v in tr.items()}
            mm_in = {k: {kk: sub(vv) for kk, vv in mm[k].items()} for k in MODELS}
            mm_out = {k: model_metrics(tr_lo, P2[f"lo_pred_{k}"], meas[lo_idx], direction) for k in MODELS}
            lines_lo = lines[lo_idx]; v_lo = tr_lo["valid"]
            transfer = OrderedDict([("definition", "familiar_compound_unseen_line panels of a cancer type, scored by models "
                                                   "fitted with that type's training lines (included) and without them (excluded)"),
                                    ("by_cancer_type", OrderedDict())])

            def transfer_doc(mask):
                den = mask.sum(1).astype(np.float64)
                d = OrderedDict([("panel_gene_pairs", int(mask.sum())), ("cell_lines", int(len(set(lines_lo[mask.any(1)])))),
                                 ("zero_change_reference", OrderedDict((k, round(_mean(tr_lo["ref"][k], mask), 4)) for k in ("best_in_top3", "recovered", "regret")))])
                for k in ("best_in_top3", "recovered", "regret"):
                    d[k] = OrderedDict((name, OrderedDict([("included", round(_mean(mm_in[name][k], mask), 4)),
                                                           ("excluded", round(_mean(mm_out[name][k], mask), 4))])) for name in MODELS)
                d["excluded_minus_included"] = OrderedDict(
                    (name, group_boot(lines_lo, np.where(mask, mm_out[name][PRIMARY], 0).sum(1),
                                      np.where(mask, mm_in[name][PRIMARY], 0).sum(1), den)) for name in ("candidate_only", "cell_interaction"))
                d["excluded_vs_zero_change"] = OrderedDict(
                    (name, group_boot(lines_lo, np.where(mask, mm_out[name][PRIMARY], 0).sum(1),
                                      np.where(mask, tr_lo["ref"][PRIMARY], 0).sum(1), den)) for name in ("candidate_only", "cell_interaction"))
                d["excluded_cell_interaction_minus_candidate_only"] = group_boot(
                    lines_lo, np.where(mask, mm_out["cell_interaction"][PRIMARY], 0).sum(1),
                    np.where(mask, mm_out["candidate_only"][PRIMARY], 0).sum(1), den)
                return d

            for T in contexts["transfer_cancer_types"]:
                transfer["by_cancer_type"][T] = transfer_doc(v_lo & (lo_type == T)[:, None])
            pooled_mask = v_lo & np.isin(lo_type, contexts["transfer_pooled"])[:, None]
            transfer["pooled"] = OrderedDict([("cancer_types", contexts["transfer_pooled"])] + list(transfer_doc(pooled_mask).items()))
            nat = OrderedDict()
            for T in contexts["naturally_unseen_cancer_types"]:
                mask = valid & ((cats == "familiar_compound_unseen_line") & (ctype == T))[:, None]
                nat[T] = OrderedDict([("note", "no training line of this cancer type exists; the main models are already type-excluded"),
                                      ("cell_interaction_vs_zero_change", versus_reference(mask, tr, mm, lines, "cell_interaction")),
                                      ("candidate_only_vs_zero_change", versus_reference(mask, tr, mm, lines, "candidate_only"))])
            transfer["naturally_unseen"] = nat
            block["transfer"] = transfer
            _tick(t0, "transfer done")

            # the registered decisions
            A = block["by_category"]["familiar_compound_unseen_line"]
            prim = A["paired"]["cell_interaction_minus_candidate_only"][PRIMARY]
            served = "cell_interaction" if (prim["interval"] and prim["interval"][0] > 0) else "candidate_only"
            tv = transfer["pooled"]["excluded_vs_zero_change"][served]
            support = OrderedDict()
            for t, doc in block["by_cancer_type"]["familiar_compound_unseen_line"].items():
                vr = doc[f"{served}_vs_zero_change"]
                support[t] = OrderedDict([("held_out_lines", doc["cell_lines"]), ("panel_gene_pairs", doc["panel_gene_pairs"]),
                                          ("served_model_best_in_top3", round(vr["a"], 4)), ("zero_change_reference", round(vr["b"], 4)),
                                          ("interval_of_difference", vr.get("interval")),
                                          ("validated", bool(vr["difference"] > 0))])
            block["decisions"] = OrderedDict([
                ("primary", OrderedDict([("question", "best_in_top3, familiar_compound_unseen_line, cell_interaction minus candidate_only"),
                                         ("paired", prim)])),
                ("served_model", served),
                ("served_model_reason", "the primary paired interval is above 0" if served == "cell_interaction" else
                                        "the primary paired interval is not above 0, so the simpler model is served"),
                ("transfer_supported", bool(tv["interval"] and tv["interval"][0] > 0)),
                ("transfer_evidence", tv),
                ("cancer_type_support", support),
                ("sample_source_support", OrderedDict([(SAMPLE_SOURCE_CELL_LINE, True), ("patient-derived tumor population", False)])),
            ])
            keep_for_cases = (preds, sd_by_cat)
        result["directions"][direction] = block
    result["demonstration_cases"] = demonstration_cases(contexts, P1, meas, mok, preds, keep_for_cases[1], None)
    hs.write_json(EXP_DIR / "result.json", result)
    head = ["case_cancer_type", "cell_line", "panel", "gene", "candidate", "predicted_effect", "predicted_rank",
            "not_distinguished_from_leader", "candidate_only_rank", "cross_cell_mean_rank", "measured_effect", "measured_rank",
            "unresolved_from_neighbour"]
    out = [",".join(head)]
    for c in result["demonstration_cases"]:
        for r in c.get("rows", []):
            out.append(",".join(str(x) for x in [c["cancer_type"], c["cell_line_name"], c["panel"], c["gene"], '"' + r["candidate"].replace('"', "'") + '"',
                                                 r["predicted_effect"], r["predicted_rank"], r["not_distinguished_from_leader"],
                                                 r["candidate_only_rank"], r["cross_cell_mean_rank"], r["measured_effect"],
                                                 r["measured_rank"], r["unresolved_from_neighbour"]]))
    (EXP_DIR / "demonstration-cases.csv").write_text("\n".join(out) + "\n", encoding="utf-8")
    dec = result["directions"]["decrease"]["decisions"]
    print(json.dumps({"primary": dec["primary"], "served_model": dec["served_model"], "transfer_supported": dec["transfer_supported"],
                      "result_sha256": hs.sha256_file(EXP_DIR / "result.json")}, indent=1))
    return 0


# --------------------------------------------------------------------------- the research prediction command

VALID_DOSES = (0.05, 0.5, 5.0)


def _structure(token):
    """A candidate token is a Tahoe compound name or a SMILES string. Returns (fingerprint, scaffold_group,
    is_smiles, note). A name that is not a known Tahoe compound and does not parse as SMILES has no structure."""
    import cycle_response as cr
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    rec = cr.structure_record(token)                       # treats the token as SMILES
    if rec.get("eligible"):
        fp = cr.fingerprints([rec["parent_smiles"]])[0]
        return fp, rec["scaffold_group"], True, "parsed as a SMILES structure"
    return None, None, False, rec.get("reason", "no usable structure")


def _load_profile(path):
    """Read a coded pretreatment profile: JSON {gene_symbol: log2(TPM+1)} or a two-column TSV (symbol<TAB>value).
    Returns a dict symbol -> value. The researcher's own gene symbols are kept verbatim."""
    p = Path(path)
    text = p.read_text(encoding="utf-8")
    if p.suffix.lower() == ".json":
        raw = json.loads(text)
        return {str(k): float(v) for k, v in raw.items() if v is not None and str(v) != ""}
    out = {}
    for line in text.splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2 and parts[0] and parts[0].lower() not in ("gene", "symbol"):
            try:
                out[parts[0]] = float(parts[1])
            except ValueError:
                pass
    return out


def _reliability_table(result, model):
    """{regime -> [(z_upper, share)]} from the committed order-reliability calibration of a served model."""
    rel = result["directions"]["decrease"]["order_reliability"][model]
    out = {}
    for regime_cat, bins in rel.items():
        regime = {v: k for k, v in REGIMES.items()}[regime_cat]
        out[regime] = [(Z_BINS[i + 1], b["measured_in_predicted_order"]) for i, b in enumerate(bins)]
    return out


def _reliability_of(z, table, regime):
    for z_up, share in table.get(regime, []):
        if z < z_up:
            return share
    return table.get(regime, [(None, None)])[-1][1]


def command_rank(args):
    print(json.dumps(rank_case(args), indent=1))
    return 0


def rank_case(args):
    """Predict and rank candidates for one case. `args` carries cell_line/profile, cancer_type, sample_source,
    gene, readout, direction, dose, hours, candidates. Returns the result document (the CLI prints it; the
    workspace serves it)."""
    m, by_dose, sl, ccm_meta = load_model()
    contexts = hs.read_json(EXP_DIR / "contexts.json")
    result = hs.read_json(EXP_DIR / "result.json")
    dec = result["directions"]["decrease"]["decisions"]
    panels = hs.read_json(SRC_EXP / "panels.json")
    served = dec["served_model"]                                   # candidate_only unless the bar was cleared
    bench = list(m["bench"]); line_order = list(m["line_order"]); li = {c: i for i, c in enumerate(line_order)}
    train_lines = set(str(x) for x in m["train_lines"]); train_drugs = set(str(x) for x in m["train_drugs"])
    train_scaffolds = {v["scaffold_group"] for v in panels["compounds"].values()
                       if not v.get("held_out")} if "compounds" in panels else set()
    # keep a compound->scaffold map for named Tahoe compounds
    comp_scaffold = {d: v.get("scaffold_group") for d, v in panels.get("compounds", {}).items()}
    gene = args.gene
    readout = args.readout.upper()
    direction = args.direction
    dose = float(args.dose)
    hours = int(args.hours)
    sample_source = args.sample_source
    sgn = -1.0 if direction == "decrease" else 1.0

    # ----- resolve the cell context (a named line, or an uploaded coded profile)
    missing = []
    cancer_type = args.cancer_type
    name_to_cvcl = {v["name"]: c for c, v in panels["cell_lines"].items()}
    profile_genes = None
    profile_dict = getattr(args, "profile_dict", None)
    if args.profile or profile_dict is not None:
        prof = profile_dict if profile_dict is not None else _load_profile(args.profile)
        prof = {str(k): float(v) for k, v in prof.items()}
        profile_genes = len(prof)
        proj = {"gmean": m["proj_gmean"], "gsd": m["proj_gsd"], "comps": m["proj_comps"], "pcsd": m["proj_pcsd"],
                "bcol": m["proj_bcol"], "dep_genes": m["proj_genes"]}
        order = {g: i for i, g in enumerate(str(x) for x in m["proj_genes"])}
        vec = np.full(len(m["proj_genes"]), np.nan)
        for g_sym, val in prof.items():
            if g_sym in order:
                vec[order[g_sym]] = val
        pc_line, zb, n_seen, _mb = project_values(proj, vec)
        cell_label = f"uploaded coded profile ({profile_genes} genes, {n_seen} matched the reference)"
        line_in_training = False
        cell_cvcl = None
        if cancer_type is None:
            cancer_type = "unspecified"
    else:
        key = args.cell_line
        cell_cvcl = key if key in li else name_to_cvcl.get(key)
        if cell_cvcl is None or cell_cvcl not in li:
            raise SystemExit(f"cell line '{key}' is not a benchmark line; pass --profile for an uploaded profile")
        idx = li[cell_cvcl]
        pc_line = m["pc"][idx]; zb = m["zpre"][idx]
        cell_label = f"{panels['cell_lines'][cell_cvcl]['name']} ({cell_cvcl})"
        line_in_training = cell_cvcl in train_lines
        if cancer_type is None:
            cancer_type = contexts["cell_lines"].get(cell_cvcl, {}).get("cancer_type", "unspecified")

    # ----- the validation gate (endpoint, sample source, cancer type)
    gate = "rankable"
    if readout != "RNA":
        gate = "insufficient"; missing.append(f"a validated model for the '{readout}' readout (only RNA is validated)")
    if gene not in bench:
        gate = "insufficient"; missing.append(f"gene '{gene}' in the benchmark gene set (genes.json)")
    if hours != hs.EXPOSURE_H:
        gate = "insufficient"; missing.append(f"a {hours} h model (only {hs.EXPOSURE_H} h is validated)")
    if dose not in VALID_DOSES:
        gate = "insufficient"; missing.append(f"a dose model for {dose} uM (validated: {', '.join(str(d) for d in VALID_DOSES)} uM)")
    source_ok = sample_source == SAMPLE_SOURCE_CELL_LINE
    if not source_ok:
        gate = "insufficient"
        missing.append("held-out patients with a pretreatment profile and measured RNA change in patient-derived "
                       "tumor cells (no patient-derived sample is validated here; a cell-line result cannot establish that scope)")
    # cancer-type support
    ct_support = dec["cancer_type_support"].get(cancer_type)
    if source_ok:
        if ct_support and ct_support.get("validated"):
            cancer_scope = "validated"
        elif dec.get("transfer_supported"):
            cancer_scope = "transfer"                            # ranked, but labelled not directly validated
        else:
            cancer_scope = "insufficient"; gate = "insufficient"
            missing.append(f"held-out lines of cancer type '{cancer_type}', or a supported transfer result")
    else:
        cancer_scope = "not_evaluated"

    # ----- candidates
    toks = [c.strip() for c in args.candidates.split(",") if c.strip()] if args.candidates else []
    if not (2 <= len(toks) <= hs.PANEL_SIZE):
        raise SystemExit(f"give between 2 and {hs.PANEL_SIZE} candidates")
    fp_of = hs.drug_fingerprints()
    cand_rows = []
    for tok in toks:
        if tok in fp_of:
            fp, scaf, is_smiles, note = fp_of[tok], comp_scaffold.get(tok), False, "known Tahoe compound"
        else:
            fp, scaf, is_smiles, note = _structure(tok)
        row = OrderedDict([("candidate", tok), ("structure", note)])
        if fp is None:
            row["rankable"] = False
            cand_rows.append((row, None, None))
            continue
        fp_of_local = dict(fp_of); fp_of_local[tok] = fp
        cand = hs.cand_predict(by_dose, tok, dose, fp_of_local)
        if cand is None:
            row["rankable"] = False; row["structure"] = f"no training treatment at {dose} uM"
            cand_rows.append((row, None, None)); continue
        g = bench.index(gene) if gene in bench else None
        ce = float(cand[g]) if g is not None else None
        # cell_aware and cell_interaction (comparison only unless cell_interaction is served)
        if g is not None:
            cell_aware = cand[g] + pc_line @ m["B"][:, g] + m["a"][g] * (cand[g] - m["cgm"][g]) * zb[g]
            W, s = slope_predict(sl, tok, dose, fp_of_local)
            inter = (pc_line[:W.shape[0]] - m["pc_centre"][:W.shape[0]]) @ W[:, g] + (zb[g] - m["z_centre"][g]) * s[g]
            ci = float(cell_aware + inter)
        else:
            cell_aware = ci = None
        scaf_seen = scaf in train_scaffolds if scaf is not None else False
        row.update([("rankable", True),
                    ("candidate_in_training", tok in train_drugs),
                    ("scaffold_in_training", bool(scaf_seen)),
                    ("predicted_effect_candidate_only", round(ce, 4) if ce is not None else None),
                    ("predicted_effect_cell_interaction", round(ci, 4) if ci is not None else None)])
        cand_rows.append((row, ce, ci))

    # ----- biological ranking by the served model
    g = bench.index(gene) if gene in bench else None
    ranked = [r for r in cand_rows if r[0].get("rankable")]
    served_key = {"candidate_only": 1, "cell_interaction": 2}[served]
    def served_eff(r):
        return r[served_key]
    sd_gene = {"candidate_only": m["sd_candidate_only"], "cell_interaction": m["sd_cell_interaction"]}[served]
    rel_table = _reliability_table(result, served)
    ranked_sorted = sorted(ranked, key=lambda r: -sgn * (served_eff(r) if served_eff(r) is not None else 0.0))
    # regime for reliability: familiar line & all candidates known scaffold -> use 'line'; unseen scaffold -> 'compound'/'joint'
    def pair_regime(ra, rb):
        unseen = (not ra[0]["scaffold_in_training"]) or (not rb[0]["scaffold_in_training"])
        if unseen and not line_in_training:
            return "joint"
        if unseen:
            return "compound"
        return "line"
    out_candidates = []
    leader = ranked_sorted[0] if ranked_sorted else None
    for rank, r in enumerate(ranked_sorted, 1):
        row = r[0]
        row["served_predicted_effect"] = round(served_eff(r), 4) if served_eff(r) is not None else None
        row["rank"] = rank
        if leader is not None and g is not None and r is not leader:
            rg = pair_regime(leader, r)
            sd = float(sd_gene[list(REGIMES).index(rg)][g])
            dz = abs(served_eff(leader) - served_eff(r)) / (np.sqrt(2.0) * sd) if sd > 0 else np.inf
            row["not_distinguished_from_leader"] = bool(dz < hs.TIE_Z)
            row["reliability_vs_leader"] = _reliability_of(dz, rel_table, rg)
        else:
            row["not_distinguished_from_leader"] = False
            row["reliability_vs_leader"] = None
        out_candidates.append(row)
    unrankable = [r[0] for r in cand_rows if not r[0].get("rankable")]

    doc = OrderedDict([
        ("experiment", EXPERIMENT),
        ("status", "DEVELOPMENT model on Tahoe-100M; research use only; no treatment recommendation"),
        ("selection", OrderedDict([("cell_context", cell_label), ("cancer_type_as_entered", cancer_type),
                                   ("sample_source", sample_source), ("gene", gene), ("readout", readout),
                                   ("direction", direction), ("dose_uM", dose), ("exposure_hours", hours),
                                   ("unit", hs.EFFECT_UNIT), ("uploaded_profile_genes", profile_genes)])),
        ("served_model", served),
        ("served_model_note", "best_in_top3 paired interval did not clear 0 in the primary category, so the simpler "
                              "cell-blind model is served; the cell_interaction effect is shown as a comparison and "
                              "does not change the served ranking" if served == "candidate_only"
                              else "cell_interaction cleared the registered bar and is served"),
        ("validation", OrderedDict([("gate", gate), ("cancer_type_scope", cancer_scope),
                                    ("line_in_training", line_in_training),
                                    ("missing_comparison", missing or None)])),
    ])
    if gate == "rankable":
        doc["ranking"] = out_candidates
        doc["top_three"] = [r["candidate"] for r in out_candidates[:hs.PICKS]]
        doc["tie_note"] = ("rank by predicted biological effect; a candidate flagged not_distinguished_from_leader is "
                           "within the assay's resolving power of the top candidate")
    else:
        doc["ranking_withheld"] = "Insufficient evidence to rank"
        doc["displayed_candidates"] = [r[0] for r in cand_rows]      # still show the panel, with no ranks
    if unrankable:
        doc["candidates_without_usable_structure"] = unrankable
    return doc


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="command", required=True)
    p = sub.add_parser("plan"); p.add_argument("--force", action="store_true")
    sub.add_parser("train"); sub.add_parser("predict"); sub.add_parser("lock")
    sc = sub.add_parser("score")
    sc.add_argument("--allow-unpushed", action="store_true", help="development only")
    sc.add_argument("--again", action="store_true")
    rk = sub.add_parser("rank", help="predict and rank up to ten candidates for a case")
    rk.add_argument("--cell-line", help="a benchmark cell line (Cellosaurus id or name)")
    rk.add_argument("--profile", help="a coded pretreatment profile file (JSON {gene: log2(TPM+1)} or TSV)")
    rk.add_argument("--cancer-type", help="the researcher's cancer-type label (kept verbatim)")
    rk.add_argument("--sample-source", default=SAMPLE_SOURCE_CELL_LINE)
    rk.add_argument("--gene", required=True)
    rk.add_argument("--readout", default="RNA")
    rk.add_argument("--direction", default="decrease", choices=["decrease", "increase"])
    rk.add_argument("--dose", default="5.0")
    rk.add_argument("--hours", default="24")
    rk.add_argument("--candidates", required=True, help="comma-separated Tahoe names or SMILES, 2 to 10")
    args = ap.parse_args(argv)
    return {"plan": command_plan, "train": command_train, "predict": command_predict, "lock": command_lock,
            "score": command_score, "rank": command_rank}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
