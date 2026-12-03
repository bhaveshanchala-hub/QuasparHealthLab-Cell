#!/usr/bin/env python3
"""A reproducible search for better drug-cell response equations (QHL equation search 1).

Development experiment on GDSC2 8.5, a study QHL has already inspected. The
plan, the formula registry, the folds, the seeds, the CPU budget and the
biomarker panel are in ``experiments/equation-search-1/`` and were committed
before anything was fitted to a measured response.

Every candidate predicts a *cell effect*: the deviation of a cell's log2
viability from the mean of its drug-dose group. A candidate is a formula (a
set of terms and how their weights are indexed) with settings (shrinkage
strengths, gene counts, the loss). Terms are either parts of the frozen
PRISM-fitted checkpoints (E1 tissue, E2 expression, E3a) with weights fitted
on GDSC2 training donors, or new terms whose weights are fitted on GDSC2
training donors directly (lineage offsets, small gene signatures, a
proliferation index).

Selection is nested. The outer folds are the five donor folds of the E2 scale
experiment. Inside each outer training set, four inner donor folds choose the
setting of every formula and then one formula; the chosen formula is refitted
on the outer training donors and scored on the outer held-out donors with the
registered compound-macro cell-effect MAE, on the same rows as E0, E1, E2 and
the scaled E2 whose multiplier is refitted on the same training donors. The
same procedure runs on shuffled data and on data with a planted effect.

Subcommands: ``design``, ``registry``, ``pilot``, ``run``, ``example``,
``biomarkers``, ``check``. ``run`` is the only one that fits to measured
responses, and it refuses until the plan is committed.
"""

import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import os
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import e2_scale_experiment as e2s  # noqa: E402
import external_test as xt  # noqa: E402
import study_import as si  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EXPERIMENT_ID = "qhl-equation-search-1"
EXP_DIR = ROOT / "experiments" / "equation-search-1"
LOCAL_DIR = ROOT / ".data-cache" / "equation-search-1"
PLAN_PATH = EXP_DIR / "plan.json"
REGISTRY_PATH = EXP_DIR / "formula-registry.json"
PANEL_PATH = EXP_DIR / "biomarker-panel.json"
RESULT_PATH = EXP_DIR / "result.json"
TABLE_CSV = EXP_DIR / "equation-results.csv"
ATTEMPTS_CSV = EXP_DIR / "attempts.csv.gz"
CONTROLS_PATH = EXP_DIR / "controls.json"
FINALISTS_PATH = EXP_DIR / "finalists.json"
BIOMARKER_RESULT = EXP_DIR / "biomarker-check.json"
DESIGN_CACHE = LOCAL_DIR / "design.npz"
WEIGHTS_DIR = LOCAL_DIR / "weights"
OUTER_FOLDS = e2s.FOLDS_CSV
LABELS_PATH = e2s.LABELS_PATH

COMPARATOR = "E2_scaled_refit"
BASELINES = ("E0_dose_median", "E1_tissue", "E2_expression")
PROCEDURE = "search_procedure"
INNER_FOLDS = 4
INNER_SALT = EXPERIMENT_ID + "|inner"
MIN_GROUP = 10
DELTA = 0.004          # minimum worthwhile improvement, log2 units of cell-effect MAE
TIE = 0.001            # formulas this close to the best inner error count as tied
N_BOOT = 1000
N_BOOT_CONTROL = 300
SEED = 1904
SHUFFLE_SEED = 20261203
PLANT_SEED = 20261204
N_SHUFFLES = 100
PLANT_REPLICATES = 4
CPU_BUDGET_SECONDS = 5 * 3600
GENE_UNIVERSE = 5000
GENE_KMAX = 30
GENE_COUNTS = (1, 3, 10, 30)
GENE_ALPHAS = (0.3, 3.0, 30.0)
TAUS = (0.3, 1.0, 3.0, 10.0)
GROUP_TAUS = ((1.0, 1.0), (1.0, 10.0), (3.0, 3.0), (10.0, 10.0))
STEP_TAUS = (0.1, 1.0, 10.0)
TG_SETTINGS = tuple((t, k, a) for t in (1.0, 10.0) for k in (3, 10) for a in (3.0, 30.0))
MIN_LINEAGE_CELLS = 3
PROLIFERATION_GENES = ("BIRC5", "CCNB1", "CDC20", "NUF2", "CEP55", "NDC80", "MKI67", "PTTG1", "RRM2", "TYMS",
                       "UBE2C")
CHECKPOINT_OF = {"E1": "E1_tissue", "E2": "E2_expression", "E3a": "E3a_full_without_dose_expression"}

FEATURES = {
    "e2": ("E2", ("X", "Xz"), "dE2", "E2's expression term, X·w + (X·z)·v"),
    "e2x": ("E2", ("X",), "dE2x", "E2's dose-independent expression term, X·w"),
    "e2xz": ("E2", ("Xz",), "dE2xz", "E2's dose-dependent expression term, (X·z)·v"),
    "e1": ("E1", ("T", "Tz"), "dE1", "E1's tissue term, T·a + (T·z)·b"),
    "e1t": ("E1", ("T",), "dE1t", "E1's dose-independent tissue term, T·a"),
    "e1tz": ("E1", ("Tz",), "dE1tz", "E1's dose-dependent tissue term, (T·z)·b"),
    "e3": ("E3a", ("T", "Tz", "X"), "dE3a", "E3a's tissue and expression terms, T·a + (T·z)·b + X·w"),
    "e3x": ("E3a", ("X",), "dE3ax", "E3a's expression term, X·w"),
    "e3t": ("E3a", ("T", "Tz"), "dE3at", "E3a's tissue terms, T·a + (T·z)·b"),
    "g": ("E2", None, "G", "the cell's general expression score: the mean of dE2x over the 59 compounds"),
    "e2s": ("E2", None, "dE2x - G", "E2's dose-independent expression term minus the cell's general score"),
}
STRUCTURES = {
    "global": "one multiplier",
    "dose_linear": "a multiplier linear in log10 concentration: l0 + l1·zc",
    "dose_quadratic": "a multiplier quadratic in log10 concentration: l0 + l1·zc + l2·zc^2",
    "activity": "a multiplier linear in PRISM's median effect at that dose: l0 + l1·|E0|",
    "dose_step": "one multiplier per PRISM dose level, neighbouring levels pulled together",
    "per_drug": "one multiplier per drug, shrunk toward the shared multiplier",
    "per_drug_dose_linear": "per drug, linear in log10 concentration, shrunk toward the shared line",
    "per_group": "one multiplier per drug and dose, shrunk toward the drug's and the shared multiplier",
    "spread": "one multiplier on the term rescaled to the group's observed spread in the training donors",
    "per_lineage": "one multiplier per lineage, shrunk toward the shared multiplier",
    "support": "a multiplier linear in the support PRISM gave the drug's model: l0 + l1·s",
}
AMPLITUDES = {
    "flat": "the same at every dose of the drug",
    "spread": "scaled by the dose group's observed spread in the training donors, relative to the drug's mean",
    "activity": "scaled by PRISM's median effect |E0| at the dose, relative to the drug's mean",
}


def now_utc():
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()


def sha256_file(path):
    return xt.sha256_file(path)


def canonical_sha256(payload):
    return xt.canonical_sha256(payload)


# ---------------------------------------------------------------------------
# The formula registry: fixed before anything is fitted
# ---------------------------------------------------------------------------

def _term(feature, structure):
    return {"feature": feature, "structure": structure}


def _base_id(terms):
    return "+".join(f"{t['feature']}:{t['structure']}" for t in terms)


def _base_settings(terms):
    kinds = [t["structure"] for t in terms]
    if len(terms) == 1 and kinds[0] == "global":
        return [{"loss": "l2"}, {"loss": "l1"}]
    if "per_group" in kinds:
        return [{"tau": a, "tau_group": b} for a, b in GROUP_TAUS]
    if any(k in ("per_drug", "per_drug_dose_linear", "per_lineage") for k in kinds):
        return [{"tau": t} for t in TAUS]
    if "dose_step" in kinds:
        return [{"tau": t} for t in STEP_TAUS]
    return [{"loss": "l2"}]


def _stage_settings(kind):
    if kind in ("tissue", "tissue_pan", "prolif"):
        return [{"tau": t} for t in TAUS]
    if kind in ("genes", "genes_pan"):
        return [{"k": k, "alpha": a} for k in GENE_COUNTS for a in GENE_ALPHAS]
    if kind == "prolif_pan":
        return [{}]
    if kind == "tissue_genes":
        return [{"tau": t, "k": k, "alpha": a} for t, k, a in TG_SETTINGS]
    raise ValueError(kind)


def _term_text(term):
    symbol = FEATURES[term["feature"]][2]
    s = term["structure"]
    head = {"global": "l", "dose_linear": "(l0 + l1·zc)", "dose_quadratic": "(l0 + l1·zc + l2·zc^2)",
            "activity": "(l0 + l1·|E0|)", "dose_step": "l[dose level]", "per_drug": "l[drug]",
            "per_drug_dose_linear": "(l0[drug] + l1[drug]·zc)", "per_group": "l[drug, dose]",
            "spread": "l·r[drug, dose]", "per_lineage": "l[lineage]", "support": "(l0 + l1·s[drug])"}[s]
    return f"{head}·{symbol}"


def _stage_text(stage):
    amp = {"flat": "", "spread": "A[drug, dose]·", "activity": "A[drug, dose]·"}[stage["amplitude"]]
    body = {"tissue": "u[drug, lineage]", "tissue_pan": "u[lineage]", "genes": "sum_g b[drug, g]·x[g]",
            "genes_pan": "sum_g b[g]·x[g]", "prolif": "q[drug]·p", "prolif_pan": "q·p",
            "tissue_genes": "(u[drug, lineage] + sum_g b[drug, g]·x[g])"}[stage["kind"]]
    return amp + body


def build_registry():
    """Every formula of the search, in the order ties are broken. Deterministic; no data."""
    formulas = []

    def add(family, base, stage=None):
        base_id = _base_id(base) if base else None
        fid = family + "." + (base_id or "")
        if stage:
            fid = f"{family}.{stage['kind']}.{stage['amplitude']}" + (f"@{base_id}" if base_id else "")
        parts = [_term_text(t) for t in base] + ([_stage_text(stage)] if stage else [])
        formulas.append({
            "id": fid, "family": family, "base": base, "stage": stage,
            "equation": "cell effect = " + " + ".join(parts),
            "settings": _stage_settings(stage["kind"]) if stage else _base_settings(base),
            "weights_fitted_on": ("GDSC2 training donors (new terms)" if stage and not base else
                                  "GDSC2 training donors (new terms, on top of rescaled PRISM terms)" if stage else
                                  "GDSC2 training donors (multipliers on frozen PRISM-fitted terms)"),
            "same_formula_as_comparator": family == "S" and base_id == "e2:global",
        })

    for feature in ("e2", "e2x", "e1", "e3"):
        for structure in STRUCTURES:
            add("S", [_term(feature, structure)])
    for structure in ("global", "dose_linear", "activity", "per_drug", "spread"):
        add("S", [_term("g", structure)])
    for feature in ("e2s", "e2xz"):
        for structure in ("global", "per_drug"):
            add("S", [_term(feature, structure)])
    for pair in ((("e2x", "global"), ("e2xz", "global")), (("e2x", "per_drug"), ("e2xz", "global")),
                 (("e2x", "per_drug"), ("e2xz", "per_drug")), (("e2x", "activity"), ("e2xz", "global")),
                 (("e1t", "global"), ("e1tz", "global")), (("e1t", "per_drug"), ("e1tz", "global")),
                 (("e3x", "global"), ("e3t", "global")), (("e3x", "per_drug"), ("e3t", "per_drug")),
                 (("e3x", "dose_linear"), ("e3t", "dose_linear")), (("g", "global"), ("e2s", "global")),
                 (("g", "global"), ("e2s", "per_drug")), (("g", "per_drug"), ("e2s", "per_drug")),
                 (("g", "dose_linear"), ("e2s", "dose_linear")),
                 (("g", "global"), ("e2s", "global"), ("e2xz", "global")),
                 (("g", "activity"), ("e2s", "activity"))):
        add("P", [_term(f, s) for f, s in pair])
    for pair in ((("e2", "global"), ("e1", "global")), (("e2", "dose_linear"), ("e1", "dose_linear")),
                 (("e2", "per_drug"), ("e1", "per_drug")), (("e2", "per_drug"), ("e1", "global")),
                 (("e2", "global"), ("e1", "per_drug")), (("e2", "activity"), ("e1", "activity")),
                 (("e2", "spread"), ("e1", "spread")), (("e2x", "global"), ("e1t", "global")),
                 (("e2", "global"), ("e1", "global"), ("g", "global")),
                 (("e2", "per_lineage"), ("e1", "global")), (("e2", "support"), ("e1", "support")),
                 (("e2", "dose_step"), ("e1", "dose_step"))):
        add("B", [_term(f, s) for f, s in pair])
    none, scaled = [], [_term("e2", "global")]
    per_drug, blend = [_term("e2", "per_drug")], [_term("e2", "global"), _term("e1", "global")]
    for family, kind, bases in (("T", "tissue", (none, scaled, per_drug, blend)), ("T", "tissue_pan", (none, scaled)),
                                ("G", "genes", (none, scaled, per_drug, blend)), ("G", "genes_pan", (none, scaled)),
                                ("C", "prolif", (none, scaled)), ("C", "prolif_pan", (none, scaled)),
                                ("TG", "tissue_genes", (none, scaled))):
        for amplitude in AMPLITUDES:
            for base in bases:
                add(family, base, {"kind": kind, "amplitude": amplitude})
    ids = [f["id"] for f in formulas]
    if len(set(ids)) != len(ids):
        raise RuntimeError("formula ids are not unique")
    return formulas


def registry_summary(formulas):
    return {"formulas": len(formulas), "settings": sum(len(f["settings"]) for f in formulas),
            "by_family": dict(Counter(f["family"] for f in formulas)),
            "registry_sha256": canonical_sha256(formulas)}


# ---------------------------------------------------------------------------
# The label-free design: every cell with every drug-dose group
# ---------------------------------------------------------------------------

class Design:
    """Everything the equations may use that is not an outcome.

    ``blocks[name]`` is (cells x groups): one term of a frozen checkpoint for
    every cohort cell at every cohort drug-dose group, so that a shuffle can
    give a row the features of another cell. Rows are the cohort rows.
    """

    FIELDS = ("row_cell", "row_group", "cell_fold", "cell_lineage", "group_compound", "group_code", "group_zc",
              "group_e0", "support_E1", "support_E2", "support_E3a", "expr", "prolif")

    def __init__(self, arrays, labels):
        for key, value in arrays.items():
            setattr(self, key, value)
        self.labels = labels  # row_ids, cell_ids, group_keys, compounds, lineages, genes
        self.n_rows, self.n_cells = self.row_cell.size, self.cell_fold.size
        self.n_groups, self.n_compounds = self.group_compound.size, int(self.group_compound.max()) + 1
        self.n_lineages = int(self.cell_lineage.max()) + 1
        self.row_compound = self.group_compound[self.row_group]
        self.row_fold = self.cell_fold[self.row_cell]

    def block(self, model, names):
        return sum(self.blocks[f"{model}_{n}"] for n in names)

    def save(self, path=DESIGN_CACHE):
        import numpy as np

        path.parent.mkdir(parents=True, exist_ok=True)
        payload = {k: getattr(self, k) for k in self.FIELDS}
        payload.update({f"block_{k}": v for k, v in self.blocks.items()})
        np.savez(path, labels=np.array(json.dumps(self.labels)), **payload)

    @classmethod
    def load(cls, path=DESIGN_CACHE):
        import numpy as np

        with np.load(path, allow_pickle=False) as z:
            arrays = {k: z[k] for k in cls.FIELDS}
            blocks = {k[6:]: z[k] for k in z.files if k.startswith("block_")}
            labels = json.loads(str(z["labels"]))
        design = cls.__new__(cls)
        design.blocks = blocks
        cls.__init__(design, arrays, labels)
        return design


def _checkpoint_blocks(path, group_specs, cell_ids, frame, lineage_of):
    """Per-block contribution of one checkpoint for every (cell, group), as ``predict_requests`` computes it."""
    import numpy as np

    import equation_benchmark as eb

    manifest, arrays = eb.load_checkpoint(path)
    compounds = {c["broad_id"]: c for c in manifest["compounds"]}
    shared = eb.shared_entrez_ids(manifest["features"]["gene_ids"])
    n_cells, n_groups = len(cell_ids), len(group_specs)
    out, base = defaultdict(lambda: np.zeros((n_cells, n_groups))), np.zeros(n_groups)
    cache, support = {}, {}
    for gi, (broad, conc, code) in enumerate(group_specs):
        comp = compounds[broad]
        p, blocks = comp["prefix"], comp.get("blocks", {})
        base[gi] = arrays[f"{p}/dose_median"][code]
        support[broad] = 5.0 - math.log10(comp["choice"]["alpha"]) if comp.get("choice", {}).get("alpha") else 0.0
        if not blocks:
            continue
        if broad not in cache:
            x = None
            if "X" in blocks or "Xz" in blocks:
                positions = frame.positions(comp["screened_gene_ids"], shared)
                if positions is None:
                    raise ValueError(f"expression columns of {broad} cannot be identified")
                raw = np.vstack([frame.take(c, positions) for c in cell_ids])
                raw = np.where(np.isfinite(raw), raw, arrays[f"{p}/x_med"])
                x = (raw - arrays[f"{p}/x_mu"]) / arrays[f"{p}/x_sd"]
            levels = comp["levels"]
            lineage = [lineage_of[c] for c in cell_ids]
            onehot = np.array([[1.0 if lg == lv else 0.0 for lv in levels] for lg in lineage]).reshape(n_cells,
                                                                                                        len(levels))
            t = (onehot - arrays[f"{p}/t_mu"]) / arrays[f"{p}/t_sd"]
            unseen = np.array([lg not in levels for lg in lineage], dtype=bool)
            cache[broad] = (x, t, unseen)
        x, t, unseen = cache[broad]
        z = (math.log10(conc) - comp["z_mu"]) / comp["z_sd"]
        coef, col_mean = arrays[f"{p}/coef"], arrays[f"{p}/col_mean"]
        for block, info in blocks.items():
            idx = np.asarray(info["coef_index"], dtype=np.int64)
            values = {"T": lambda: t, "Tz": lambda: t * z, "X": lambda: x[:, info["gene_positions"]],
                      "Xz": lambda: x[:, info["gene_positions"]] * z}[block]()
            part = (values - col_mean[idx]) @ coef[idx]
            if block in ("T", "Tz"):
                part = np.where(unseen, 0.0, part)
            out[block][:, gi] = part
    return dict(out), base, support


def build_design(log=print):
    """Read the frozen cohort, checkpoints and expression (no outcome) and check them against the frozen predictions."""
    import numpy as np

    import equation_benchmark as eb

    cohort = xt.read_table(xt.COHORT_CSV)
    predictions = {r["row_id"]: r for r in xt.read_table(xt.PREDICTIONS_CSV)}
    folds = e2s.read_folds(OUTER_FOLDS)
    cells = sorted({r["depmap_id"] for r in cohort})
    info = {r["depmap_id"]: r for r in cohort}
    if len({r["donor_group"] for r in cohort}) != len(cells) or len({r["sanger_model_id"] for r in cohort}) != len(cells):
        raise RuntimeError("the cohort is expected to hold one cell model per donor group")
    group_keys = sorted({xt.group_key(r) for r in cohort}, key=lambda k: (int(k[0]), -float(k[1]), k[2], k[3]))
    first = {}
    for r in cohort:
        first.setdefault(xt.group_key(r), r)
    compounds = sorted({r["prism_broad_id"] for r in cohort})
    specs = [(first[k]["prism_broad_id"], float(first[k]["prism_tested_conc_uM"]), int(first[k]["dose_code"]))
             for k in group_keys]
    genes = json.loads((xt.DEPMAP_DIR / "expression_genes.json").read_text(encoding="utf-8"))
    ids = json.loads((xt.DEPMAP_DIR / "expression_ids.json").read_text(encoding="utf-8"))
    matrix = np.load(xt.DEPMAP_DIR / "expression.npy", mmap_mode="r")
    row_of = {c: i for i, c in enumerate(ids)}
    expr = np.vstack([np.asarray(matrix[row_of[c]], dtype=np.float32) for c in cells])
    frame = eb.ExpressionFrame(genes, {c: expr[i].astype(np.float64) for i, c in enumerate(cells)})
    lineage_of = {c: info[c]["oncotree_lineage"] for c in cells}
    lineages = sorted(set(lineage_of.values()))
    blocks, supports, e0 = {}, {}, None
    for short, equation in (("E0", "E0_dose_median"),) + tuple(CHECKPOINT_OF.items()):
        log(f"Terms of {equation}")
        parts, base, support = _checkpoint_blocks(xt.checkpoint_paths()[equation], specs, cells, frame, lineage_of)
        if short == "E0":
            e0 = base
            continue
        supports[short] = np.array([support[c] for c in compounds])
        for name, value in parts.items():
            blocks[f"{short}_{name}"] = value
    cell_of, group_of = {c: i for i, c in enumerate(cells)}, {k: i for i, k in enumerate(group_keys)}
    comp_of, lin_of = {c: i for i, c in enumerate(compounds)}, {l: i for i, l in enumerate(lineages)}
    row_cell = np.array([cell_of[r["depmap_id"]] for r in cohort])
    row_group = np.array([group_of[xt.group_key(r)] for r in cohort])
    symbols = [eb.gene_identifier(h)[0] for h in genes]
    found = [symbols.index(s) for s in PROLIFERATION_GENES if s in symbols]
    logc = np.log10(np.array([s[1] for s in specs]))
    arrays = {
        "row_cell": row_cell, "row_group": row_group,
        "cell_fold": np.array([folds[info[c]["donor_group"]] for c in cells]),
        "cell_lineage": np.array([lin_of[lineage_of[c]] for c in cells]),
        "group_compound": np.array([comp_of[s[0]] for s in specs]), "group_code": np.array([s[2] for s in specs]),
        "group_zc": logc - logc.mean(), "group_e0": e0,
        "support_E1": supports["E1"], "support_E2": supports["E2"], "support_E3a": supports["E3a"],
        "expr": expr, "prolif": expr[:, found].astype(np.float64).mean(axis=1),
    }
    labels = {"row_ids": [r["row_id"] for r in cohort], "cell_ids": cells,
              "sanger_ids": [info[c]["sanger_model_id"] for c in cells],
              "donors": [info[c]["donor_group"] for c in cells], "group_keys": ["|".join(k) for k in group_keys],
              "group_conc_uM": [s[1] for s in specs], "compounds": compounds,
              "compound_names": [next(r["gdsc_drug_name"] for r in cohort if r["prism_broad_id"] == c) for c in compounds],
              "lineages": lineages, "genes": genes, "proliferation_genes_found": [symbols[i] for i in found],
              "zc_origin_log10_uM": float(logc.mean())}
    design = Design.__new__(Design)
    design.blocks = blocks
    Design.__init__(design, arrays, labels)
    worst = {}
    for short, equation in CHECKPOINT_OF.items():
        names = [k.split("_", 1)[1] for k in blocks if k.startswith(short + "_")]
        total = e0[row_group] + design.block(short, names)[row_cell, row_group]
        frozen = np.array([float(predictions[r["row_id"]][equation]) for r in cohort])
        worst[equation] = float(np.max(np.abs(total - frozen)))
    frozen0 = np.array([float(predictions[r["row_id"]]["E0_dose_median"]) for r in cohort])
    worst["E0_dose_median"] = float(np.max(np.abs(e0[row_group] - frozen0)))
    if max(worst.values()) > 1e-9:
        raise RuntimeError(f"the rebuilt terms do not sum to the frozen predictions: {worst}")
    return design, worst


def synthetic_design(seed=0, n_cells=80, n_compounds=6, doses=3, n_genes=120, n_lineages=5):
    """A small random design in the same layout, for tests and timing. Nothing in it is real."""
    import numpy as np

    rng = np.random.default_rng(seed)
    n_groups = n_compounds * doses
    group_compound = np.repeat(np.arange(n_compounds), doses)
    blocks = {}
    for name, scale in (("E1_T", 0.3), ("E1_Tz", 0.1), ("E2_X", 0.5), ("E2_Xz", 0.2), ("E3a_T", 0.3), ("E3a_Tz", 0.1),
                        ("E3a_X", 0.4)):
        per_compound = rng.normal(0, scale, (n_cells, n_compounds))
        dose = rng.normal(1.0, 0.3, n_groups) if name.endswith("z") else np.ones(n_groups)
        blocks[name] = per_compound[:, group_compound] * dose
    present = rng.random((n_cells, n_groups)) < 0.9
    row_cell, row_group = np.nonzero(present)
    expr = rng.normal(3.0, 1.0, (n_cells, n_genes)).astype(np.float32)
    arrays = {"row_cell": row_cell, "row_group": row_group, "cell_fold": np.arange(n_cells) % 5,
              "cell_lineage": rng.integers(0, n_lineages, n_cells), "group_compound": group_compound,
              "group_code": np.tile(np.arange(doses), n_compounds),
              "group_zc": np.tile(np.linspace(-1, 1, doses), n_compounds), "group_e0": -rng.random(n_groups) * 2,
              "support_E1": rng.random(n_compounds) * 5, "support_E2": rng.random(n_compounds) * 5,
              "support_E3a": rng.random(n_compounds) * 5, "expr": expr,
              "prolif": expr[:, :5].astype(np.float64).mean(axis=1)}
    labels = {"row_ids": [f"SYN|{c}|{g}" for c, g in zip(row_cell, row_group)],
              "cell_ids": [f"SYN-CELL-{i}" for i in range(n_cells)], "sanger_ids": [f"SYN-{i}" for i in range(n_cells)],
              "donors": [f"SYN-DONOR-{i}" for i in range(n_cells)], "group_keys": [f"SYN-GROUP-{i}" for i in range(n_groups)],
              "group_conc_uM": [1.0] * n_groups, "compounds": [f"SYN-DRUG-{i}" for i in range(n_compounds)],
              "compound_names": [f"synthetic drug {i}" for i in range(n_compounds)],
              "lineages": [f"SYN-LINEAGE-{i}" for i in range(n_lineages)],
              "genes": [f"SYNGENE{i} ({i + 1})" for i in range(n_genes)], "proliferation_genes_found": [],
              "zc_origin_log10_uM": 0.0}
    design = Design.__new__(Design)
    design.blocks = blocks
    Design.__init__(design, arrays, labels)
    return design


# ---------------------------------------------------------------------------
# A dataset: outcomes on the cohort rows, with the features of a (possibly permuted) cell
# ---------------------------------------------------------------------------

class Dataset:
    def __init__(self, design, y, permutation=None):
        import numpy as np

        self.d, self.y = design, np.asarray(y, dtype=np.float64)
        self.permutation = np.arange(design.n_cells) if permutation is None else np.asarray(permutation)
        self.feat_cell = self.permutation[design.row_cell]
        self.lineage = design.cell_lineage[self.feat_cell]
        self._features = {}
        x = design.blocks["E2_X"]
        first_group = np.array([int(np.flatnonzero(design.group_compound == c)[0]) for c in range(design.n_compounds)])
        self.general = x[:, first_group].mean(axis=1)

    def feature(self, name):
        if name not in self._features:
            d = self.d
            if name == "g":
                value = self.general[self.feat_cell]
            elif name == "e2s":
                value = d.blocks["E2_X"][self.feat_cell, d.row_group] - self.general[self.feat_cell]
            else:
                model, parts = FEATURES[name][:2]
                value = d.block(model, parts)[self.feat_cell, d.row_group]
            self._features[name] = value
        return self._features[name]

    def baseline(self, name):
        d = self.d
        if name == "E0_dose_median":
            return d.group_e0[d.row_group]
        short = {"E1_tissue": "E1", "E2_expression": "E2"}[name]
        return d.group_e0[d.row_group] + self.feature(short.lower())


def shuffled_permutation(design, seed):
    """A permutation of the cells with no cell left in place (Sattolo's cycle)."""
    import numpy as np

    rng = np.random.default_rng(seed)
    perm = np.arange(design.n_cells)
    for i in range(design.n_cells - 1, 0, -1):
        j = int(rng.integers(0, i))
        perm[i], perm[j] = perm[j], perm[i]
    return perm


# ---------------------------------------------------------------------------
# The metric on a set of rows, and the quantities a fit needs
# ---------------------------------------------------------------------------

class Rows:
    """A set of cohort rows with the registered metric's centring and weights (one row per cell and group)."""

    def __init__(self, ds, index):
        import numpy as np

        d = ds.d
        self.ds, self.index = ds, np.asarray(index, dtype=np.int64)
        self.group, self.compound = d.row_group[self.index], d.row_compound[self.index]
        self.count = np.bincount(self.group, minlength=d.n_groups).astype(np.float64)
        self.keep = self.count >= MIN_GROUP
        per_compound = np.bincount(d.group_compound[self.keep], minlength=d.n_compounds)
        self.n_valid = int((per_compound > 0).sum())
        safe = np.maximum(self.count, 1.0)
        self.w = np.where(self.keep[self.group], 1.0 / safe[self.group] / np.maximum(per_compound[self.compound], 1)
                          / max(self.n_valid, 1), 0.0)
        self._safe = safe
        self._order = np.argsort(self.group, kind="stable")
        sorted_group = self.group[self._order]
        self._starts = np.flatnonzero(np.r_[True, np.diff(sorted_group) != 0]) if self.index.size else np.zeros(0, int)
        self._slot = np.zeros(d.n_groups, dtype=np.int64)
        self._slot[sorted_group[self._starts]] = np.arange(self._starts.size)
        self.y = ds.y[self.index]
        self.a = self.center(self.y)

    def center(self, values):
        import numpy as np

        values = np.asarray(values, dtype=np.float64)
        if values.ndim == 1:
            mean = np.bincount(self.group, weights=values, minlength=self._safe.size) / self._safe
            return values - mean[self.group]
        total = np.add.reduceat(values[self._order], self._starts, axis=0)
        mean = total / self.count[self.group[self._order][self._starts]][:, None]
        return values - mean[self._slot[self.group]]

    def error(self, predictions):
        """Compound-macro cell-effect MAE of each column of ``predictions`` (rows x candidates)."""
        import numpy as np

        predictions = np.asarray(predictions, dtype=np.float64)
        if predictions.ndim == 1:
            predictions = predictions[:, None]
        return np.abs(self.a[:, None] - self.center(predictions)).T @ self.w

    def group_sd(self, values):
        import numpy as np

        c = self.center(values)
        return np.sqrt(np.bincount(self.group, weights=c * c, minlength=self._safe.size) / self._safe)


def amplitude_table(kind, train):
    """A[group] for a stage: 1, the training spread, or |E0|, each relative to the drug's mean."""
    import numpy as np

    d = train.ds.d
    if kind == "flat":
        return np.ones(d.n_groups)
    raw = train.group_sd(train.y) if kind == "spread" else np.abs(d.group_e0)
    use = train.keep if kind == "spread" else np.ones(d.n_groups, dtype=bool)
    total = np.bincount(d.group_compound[use], weights=raw[use], minlength=d.n_compounds)
    n = np.bincount(d.group_compound[use], minlength=d.n_compounds)
    mean = np.where(n > 0, total / np.maximum(n, 1), 0.0)[d.group_compound]
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(use & (mean > 1e-9), raw / np.where(mean > 1e-9, mean, 1.0), 1.0)
    return out


# ---------------------------------------------------------------------------
# Base terms: multipliers on frozen PRISM-fitted terms, fitted jointly by penalized least squares
# ---------------------------------------------------------------------------

def _support(d, feature):
    return getattr(d, "support_" + FEATURES[feature][0])


def base_columns(term, rows, train):
    """Raw (uncentred) columns of one term on ``rows``: (label, values, unit, n_units, penalty class).

    A column's weight is indexed by ``unit``, which is constant within a
    drug-dose group; a weight that varies inside a group (per lineage) gets
    one column per level instead. ``train`` supplies training-only quantities.
    """
    import numpy as np

    d, ds = rows.ds.d, rows.ds
    f = ds.feature(term["feature"])[rows.index]
    g, c = rows.group, rows.compound
    zero, one = np.zeros(f.size, dtype=np.int64), 1
    zc, act = d.group_zc[g], np.abs(d.group_e0[g])
    name, s = term["feature"], term["structure"]
    if s == "global":
        return [(f"l[{name}]", f, zero, one, "free")]
    if s == "dose_linear":
        return [(f"l0[{name}]", f, zero, one, "free"), (f"l1[{name}]", f * zc, zero, one, "free")]
    if s == "dose_quadratic":
        return [(f"l0[{name}]", f, zero, one, "free"), (f"l1[{name}]", f * zc, zero, one, "free"),
                (f"l2[{name}]", f * zc * zc, zero, one, "free")]
    if s == "activity":
        return [(f"l0[{name}]", f, zero, one, "free"), (f"l1[{name}]", f * act, zero, one, "free")]
    if s == "support":
        return [(f"l0[{name}]", f, zero, one, "free"),
                (f"l1[{name}]", f * _support(d, name)[c], zero, one, "free")]
    if s == "dose_step":
        return [(f"l[{name}, dose level]", f, d.group_code[g], 8, "smooth")]
    if s == "per_drug":
        return [(f"l[{name}]", f, zero, one, "free"), (f"l[{name}, drug]", f, c, d.n_compounds, "unit")]
    if s == "per_drug_dose_linear":
        return [(f"l0[{name}]", f, zero, one, "free"), (f"l1[{name}]", f * zc, zero, one, "free"),
                (f"l0[{name}, drug]", f, c, d.n_compounds, "unit"),
                (f"l1[{name}, drug]", f * zc, c, d.n_compounds, "unit")]
    if s == "per_group":
        return [(f"l[{name}]", f, zero, one, "free"), (f"l[{name}, drug]", f, c, d.n_compounds, "unit"),
                (f"l[{name}, drug, dose]", f, g, d.n_groups, "unit_group")]
    if s == "spread":
        return [(f"l[{name}]", f * train.ratio(name)[g], zero, one, "free")]
    if s == "per_lineage":
        lin = ds.lineage[rows.index]
        return [(f"l[{name}]", f, zero, one, "free")] + [
            (f"l[{name}, lineage {k}]", np.where(lin == k, f, 0.0), zero, one, "level") for k in train.lineages()]
    raise ValueError(s)


class Train(Rows):
    """Training rows, with the training-only quantities terms may use."""

    def __init__(self, ds, index):
        super().__init__(ds, index)
        self._ratio, self._lineages, self._genes, self._amp = {}, None, None, {}

    def ratio(self, feature):
        """r[group]: observed spread over the term's spread among the training donors, clipped to [0, 5]."""
        import numpy as np

        if feature not in self._ratio:
            sd_f = self.group_sd(self.ds.feature(feature)[self.index])
            with np.errstate(invalid="ignore", divide="ignore"):
                r = np.where(self.keep & (sd_f > 1e-9), self.group_sd(self.y) / np.where(sd_f > 1e-9, sd_f, 1.0), np.nan)
            r = np.clip(r, 0.0, 5.0)
            fill = float(np.nanmedian(r)) if np.isfinite(r).any() else 0.0
            self._ratio[feature] = np.where(np.isfinite(r), r, fill)
        return self._ratio[feature]

    def lineages(self):
        import numpy as np

        if self._lineages is None:
            cells = np.unique(self.ds.feat_cell[self.index])
            n = np.bincount(self.ds.d.cell_lineage[cells], minlength=self.ds.d.n_lineages)
            self._lineages = [int(k) for k in np.flatnonzero(n >= MIN_LINEAGE_CELLS)]
        return self._lineages

    def amplitude(self, kind):
        if kind not in self._amp:
            self._amp[kind] = amplitude_table(kind, self)
        return self._amp[kind]

    def genes(self):
        """Gene universe and standardization from the training cells' expression only (no outcome)."""
        import numpy as np

        if self._genes is None:
            d = self.ds.d
            cells = np.unique(self.ds.feat_cell[self.index])
            x = d.expr[cells]
            universe = np.sort(np.argsort(-x.var(axis=0), kind="stable")[:GENE_UNIVERSE])
            mu, sd = x[:, universe].mean(axis=0), x[:, universe].std(axis=0)
            sd = np.where(sd < 1e-6, 1.0, sd)
            xs = ((d.expr[:, universe] - mu) / sd).astype(np.float32)
            self._genes = (universe, mu, sd, xs.astype(np.float64), xs, xs * xs)
        return self._genes


def _gram(columns, w, target):
    import numpy as np

    sizes = [c[3] for c in columns]
    offsets = np.r_[0, np.cumsum(sizes)]
    p = int(offsets[-1])
    gram, rhs = np.zeros((p, p)), np.zeros(p)
    for j, (_n, vj, uj, mj, _k) in enumerate(columns):
        wj = w * vj
        rhs[offsets[j]:offsets[j + 1]] = np.bincount(uj, weights=wj * target, minlength=mj)
        for k in range(j, len(columns)):
            _n2, vk, uk, mk, _k2 = columns[k]
            block = np.bincount(uj * mk + uk, weights=wj * vk, minlength=mj * mk).reshape(mj, mk)
            gram[offsets[j]:offsets[j + 1], offsets[k]:offsets[k + 1]] = block
            if k != j:
                gram[offsets[k]:offsets[k + 1], offsets[j]:offsets[j + 1]] = block.T
    return gram, rhs, offsets


def _penalty(columns, gram, offsets, setting):
    import numpy as np

    p = gram.shape[0]
    pen = np.zeros((p, p))
    diag = np.diag(gram)
    for j, (_n, _v, _u, m, kind) in enumerate(columns):
        lo, hi = int(offsets[j]), int(offsets[j + 1])
        own = diag[lo:hi]
        scale = float(own[own > 0].mean()) if (own > 0).any() else 1.0
        if kind in ("unit", "level"):
            pen[np.arange(lo, hi), np.arange(lo, hi)] += setting["tau"] * scale
        elif kind == "unit_group":
            pen[np.arange(lo, hi), np.arange(lo, hi)] += setting["tau_group"] * scale
        elif kind == "smooth":
            present = np.flatnonzero(own > 0)
            for a, b in zip(present[:-1], present[1:]):
                pen[lo + a, lo + a] += setting["tau"] * scale
                pen[lo + b, lo + b] += setting["tau"] * scale
                pen[lo + a, lo + b] -= setting["tau"] * scale
                pen[lo + b, lo + a] -= setting["tau"] * scale
    return pen


def fit_base(terms, train, settings):
    """Weights of the base terms for every setting: a list of ``{"columns": [...], "theta": [...]}``."""
    import numpy as np

    if not terms:
        return [{"terms": [], "theta": []} for _ in settings]
    raw = [c for t in terms for c in base_columns(t, train, train)]
    columns = [(n, train.center(v), u, m, k) for n, v, u, m, k in raw]
    gram, rhs, offsets = _gram(columns, train.w, train.a)
    out = []
    for setting in settings:
        if setting.get("loss") == "l1":
            theta = np.array([e2s.fit_multiplier(train.a, columns[0][1], train.w, lower=-1e9, upper=1e9)])
        else:
            pen = _penalty(columns, gram, offsets, setting)
            ridge = 1e-10 * max(float(np.trace(gram)) / gram.shape[0], 1e-300)
            theta = np.linalg.solve(gram + pen + ridge * np.eye(gram.shape[0]), rhs)
        if not np.all(np.isfinite(theta)):
            raise FloatingPointError("non-finite weights")
        out.append({"terms": terms, "theta": [theta[int(offsets[j]):int(offsets[j + 1])] for j in range(len(columns))],
                    "labels": [c[0] for c in columns],
                    "train_tables": {t["feature"]: train.ratio(t["feature"]) for t in terms
                                     if t["structure"] == "spread"},
                    "lineage_levels": train.lineages() if any(t["structure"] == "per_lineage" for t in terms) else []})
    return out


class _Frozen:
    """Stands in for the training rows when weights are applied: only stored tables are used."""

    def __init__(self, tables, levels):
        self._tables, self._levels = tables, levels

    def ratio(self, feature):
        import numpy as np

        return np.asarray(self._tables[feature], dtype=np.float64)

    def lineages(self):
        return [int(k) for k in self._levels]


def apply_base(weights, rows, parts=False):
    """The base terms' cell effect on ``rows`` from stored weights (before centring)."""
    import numpy as np

    total, detail = np.zeros(rows.index.size), []
    if not weights["terms"]:
        return (total, detail) if parts else total
    frozen = _Frozen(weights.get("train_tables", {}), weights.get("lineage_levels", []))
    j = 0
    for term in weights["terms"]:
        for label, values, unit, _m, _kind in base_columns(term, rows, frozen):
            theta = np.asarray(weights["theta"][j])
            contribution = values * theta[unit]
            total += contribution
            detail.append((label, values, theta[unit], contribution))
            j += 1
    return (total, detail) if parts else total


# ---------------------------------------------------------------------------
# New terms fitted on GDSC2 training donors: lineage offsets, gene signatures, proliferation
# ---------------------------------------------------------------------------

def _drug_units(train, pan):
    import numpy as np

    use = train.w > 0
    if pan:
        return [(None, np.flatnonzero(use))]
    return [(int(c), np.flatnonzero(use & (train.compound == c))) for c in range(train.ds.d.n_compounds)
            if (use & (train.compound == c)).any()]


def _centre_within(matrix, group):
    import numpy as np

    _u, local = np.unique(group, return_inverse=True)
    order = np.argsort(local, kind="stable")
    starts = np.flatnonzero(np.r_[True, np.diff(local[order]) != 0])
    total = np.add.reduceat(matrix[order], starts, axis=0)
    return matrix - (total / np.bincount(local)[:, None])[local]


def fit_tissue(train, residual, amplitude, taus, pan=False):
    """u[drug, lineage] (or u[lineage]) for each tau: ridge on lineage indicators, centred within group."""
    import numpy as np

    d = train.ds.d
    amp = train.amplitude(amplitude)[train.group]
    lin = train.ds.lineage[train.index]
    offsets = np.zeros((len(taus), 1 if pan else d.n_compounds, d.n_lineages))
    for unit, sel in _drug_units(train, pan):
        counts = np.bincount(lin[sel], minlength=d.n_lineages) if pan else \
            np.bincount(lin[sel][np.unique(train.ds.feat_cell[train.index[sel]], return_index=True)[1]],
                        minlength=d.n_lineages)
        levels = np.flatnonzero(counts >= MIN_LINEAGE_CELLS)
        if levels.size < 2:
            continue
        m = _centre_within(amp[sel, None] * (lin[sel, None] == levels[None, :]), train.group[sel])
        gram, rhs = m.T @ (train.w[sel, None] * m), m.T @ (train.w[sel] * residual[sel])
        scale = float(np.trace(gram)) / levels.size or 1.0
        for i, tau in enumerate(taus):
            offsets[i, 0 if pan else unit, levels] = np.linalg.solve(gram + (tau * scale + 1e-12) * np.eye(levels.size), rhs)
    return [{"kind": "tissue_pan" if pan else "tissue", "amplitude": amplitude, "amp": train.amplitude(amplitude),
             "offsets": offsets[i]} for i in range(len(taus))]


def fit_genes(train, residual, amplitude, pan=False):
    """Screen genes per drug on the training cells and fit ridge weights for every (K, alpha).

    The screen ranks the genes of the training universe by the absolute
    weighted correlation between standardized expression and each training
    cell's amplitude-normalized residual effect; the K best are fitted jointly.
    """
    import numpy as np

    d = train.ds.d
    universe, mu, sd, xs, xs32, xs32sq = train.genes()
    amp_g = train.amplitude(amplitude)
    amp = amp_g[train.group]
    cell = train.ds.feat_cell[train.index]
    n_units = 1 if pan else d.n_compounds
    unit_of_row = np.zeros(train.index.size, dtype=np.int64) if pan else train.compound
    use = train.w > 0
    key = (unit_of_row * d.n_cells + cell)[use]
    size = n_units * d.n_cells
    omega = np.bincount(key, weights=(train.w * amp * amp)[use], minlength=size).reshape(n_units, d.n_cells)
    num = np.bincount(key, weights=(train.w * amp * residual)[use], minlength=size).reshape(n_units, d.n_cells)
    with np.errstate(invalid="ignore", divide="ignore"):
        t = np.where(omega > 0, num / np.where(omega > 0, omega, 1.0), 0.0)
    total = omega.sum(axis=1, keepdims=True)
    wn = omega / np.where(total > 0, total, 1.0)
    tc = np.where(omega > 0, t - (wn * t).sum(axis=1, keepdims=True), 0.0)
    wn32 = wn.astype(np.float32)
    xbar = wn32 @ xs32
    cov = (wn32 * tc.astype(np.float32)) @ xs32
    var_x = wn32 @ xs32sq - xbar * xbar
    var_t = (wn * tc * tc).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = cov / np.sqrt(np.maximum(var_x, 0.0) * var_t[:, None].astype(np.float32))
    r = np.where(np.isfinite(r) & (var_x > 1e-6), np.abs(r), -1.0)
    genes = np.zeros((n_units, GENE_KMAX), dtype=np.int64)
    coef = np.zeros((len(GENE_COUNTS) * len(GENE_ALPHAS), n_units, GENE_KMAX))
    for unit, sel in _drug_units(train, pan):
        row = 0 if pan else unit
        if int((omega[row] > 0).sum()) < MIN_GROUP:
            continue
        top = np.argsort(-r[row], kind="stable")[:GENE_KMAX]
        genes[row] = top
        m = _centre_within(amp[sel, None] * xs[np.ix_(cell[sel], top)], train.group[sel])
        gram, rhs = m.T @ (train.w[sel, None] * m), m.T @ (train.w[sel] * residual[sel])
        i = 0
        for k in GENE_COUNTS:
            scale = float(np.trace(gram[:k, :k])) / k or 1.0
            for alpha in GENE_ALPHAS:
                coef[i, row, :k] = np.linalg.solve(gram[:k, :k] + (alpha * scale + 1e-12) * np.eye(k), rhs[:k])
                i += 1
    return [{"kind": "genes_pan" if pan else "genes", "amplitude": amplitude, "amp": amp_g, "universe": universe,
             "mu": mu, "sd": sd, "genes": genes, "coef": coef[i]} for i in range(coef.shape[0])]


def fit_prolif(train, residual, amplitude, taus, pan=False):
    import numpy as np

    d = train.ds.d
    amp_g = train.amplitude(amplitude)
    cells = np.unique(train.ds.feat_cell[train.index])
    mu, sd = float(d.prolif[cells].mean()), float(d.prolif[cells].std()) or 1.0
    col = train.center(amp_g[train.group] * (d.prolif[train.ds.feat_cell[train.index]] - mu) / sd)
    if pan:
        num, den = float(np.sum(train.w * col * residual)), float(np.sum(train.w * col * col))
        return [{"kind": "prolif_pan", "amplitude": amplitude, "amp": amp_g, "mu": mu, "sd": sd,
                 "q": np.array([num / den if den > 0 else 0.0])}]
    num = np.bincount(train.compound, weights=train.w * col * residual, minlength=d.n_compounds)
    den = np.bincount(train.compound, weights=train.w * col * col, minlength=d.n_compounds)
    scale = float(den[den > 0].mean()) if (den > 0).any() else 1.0
    return [{"kind": "prolif", "amplitude": amplitude, "amp": amp_g, "mu": mu, "sd": sd,
             "q": num / (den + tau * scale + 1e-300)} for tau in taus]


def apply_stage(weights, rows, parts=False):
    """A new term's cell effect on ``rows`` from stored weights (before centring)."""
    import numpy as np

    ds, d = rows.ds, rows.ds.d
    kind = weights["kind"]
    amp = np.asarray(weights["amp"])[rows.group]
    cell = ds.feat_cell[rows.index]
    if kind in ("tissue", "tissue_pan"):
        unit = rows.compound if kind == "tissue" else np.zeros(rows.index.size, dtype=np.int64)
        value = np.asarray(weights["offsets"])[unit, ds.lineage[rows.index]]
    elif kind in ("genes", "genes_pan"):
        unit = rows.compound if kind == "genes" else np.zeros(rows.index.size, dtype=np.int64)
        genes = np.asarray(weights["universe"])[np.asarray(weights["genes"])]  # units x K, absolute gene columns
        cols = genes[unit]
        x = (d.expr[cell[:, None], cols].astype(np.float64) - np.asarray(weights["mu"])[np.asarray(weights["genes"])[unit]]) \
            / np.asarray(weights["sd"])[np.asarray(weights["genes"])[unit]]
        value = np.sum(x * np.asarray(weights["coef"])[unit], axis=1)
    elif kind in ("prolif", "prolif_pan"):
        unit = rows.compound if kind == "prolif" else np.zeros(rows.index.size, dtype=np.int64)
        value = np.asarray(weights["q"])[unit] * (d.prolif[cell] - weights["mu"]) / weights["sd"]
    else:
        raise ValueError(kind)
    return (amp * value, amp, value) if parts else amp * value


def fit_stage(stage, train, residual):
    """Stage weights for every setting of ``_stage_settings(stage['kind'])``, in that order."""
    kind, amplitude = stage["kind"], stage["amplitude"]
    if kind in ("tissue", "tissue_pan"):
        return [[w] for w in fit_tissue(train, residual, amplitude, TAUS, pan=kind == "tissue_pan")]
    if kind in ("genes", "genes_pan"):
        return [[w] for w in fit_genes(train, residual, amplitude, pan=kind == "genes_pan")]
    if kind in ("prolif", "prolif_pan"):
        return [[w] for w in fit_prolif(train, residual, amplitude, TAUS, pan=kind == "prolif_pan")]
    if kind == "tissue_genes":
        out, by_tau = [], {}
        for tau in sorted({s[0] for s in TG_SETTINGS}):
            tissue = fit_tissue(train, residual, amplitude, (tau,))[0]
            genes = fit_genes(train, residual - train.center(apply_stage(tissue, train)), amplitude)
            by_tau[tau] = (tissue, genes)
        for tau, k, alpha in TG_SETTINGS:
            tissue, genes = by_tau[tau]
            out.append([tissue, genes[GENE_COUNTS.index(k) * len(GENE_ALPHAS) + GENE_ALPHAS.index(alpha)]])
        return out
    raise ValueError(kind)


def predict(weights, rows):
    """A fitted formula's cell effect on ``rows`` (before centring): base terms plus new terms."""
    total = apply_base(weights["base"], rows)
    for stage in weights["stages"]:
        total = total + apply_stage(stage, rows)
    return total


def count_weights(weights):
    import numpy as np

    n = sum(int(np.count_nonzero(np.asarray(t))) for t in weights["base"]["theta"])
    for stage in weights["stages"]:
        for key in ("offsets", "coef", "q"):
            if key in stage:
                n += int(np.count_nonzero(np.asarray(stage[key])))
    return n


def fit_formula(formula, train, base_setting=None):
    """All settings of one formula on ``train``: a list of fitted weights (base + stages)."""
    if formula["stage"] is None:
        return [{"base": b, "stages": []} for b in fit_base(formula["base"], train, formula["settings"])]
    setting = base_setting if base_setting is not None else \
        (_base_settings(formula["base"])[0] if formula["base"] else {"loss": "l2"})
    base = fit_base(formula["base"], train, [setting])[0]
    residual = train.a - train.center(apply_base(base, train))
    return [{"base": base, "stages": stages} for stages in fit_stage(formula["stage"], train, residual)]


def fit_comparator(train):
    """The scaled E2 of the E2 scale experiment, refitted on these training donors only."""
    b = train.center(train.ds.feature("e2")[train.index])
    return e2s.fit_multiplier(train.a, b, train.w)


# ---------------------------------------------------------------------------
# Nested selection on one outer fold
# ---------------------------------------------------------------------------

def inner_assignment(design, outer_fold, salt=INNER_SALT, n_folds=INNER_FOLDS):
    """Inner fold of every training cell: donors sorted by a hash of their identifier and dealt in turn."""
    donors = [design.labels["donors"][i] for i in range(design.n_cells) if design.cell_fold[i] != outer_fold]
    return e2s.assign_folds(donors, n_folds, salt)


def choose(inner_error, comparator_error, n_weights, order, same_as_comparator):
    """The selection rule: (selected formula or None for the comparator, the best formula, its margin)."""
    usable = [f for f in order if f in inner_error and math.isfinite(inner_error[f])]
    if not usable:
        return None, None, None
    best = min(inner_error[f] for f in usable)
    tied = [f for f in usable if inner_error[f] <= best + TIE]
    pick = min(tied, key=lambda f: (n_weights[f], order.index(f)))
    margin = comparator_error - inner_error[pick]
    if margin >= DELTA and pick not in same_as_comparator:
        return pick, pick, margin
    return None, pick, margin


def search_fold(ds, outer_fold, formulas, n_boot=N_BOOT, seed=SEED, detail=True):
    """Run the whole selection on one outer fold and score it on that fold's donors."""
    import numpy as np

    import equation_benchmark as eb

    d = ds.d
    started = time.process_time()
    outer_train = Train(ds, np.flatnonzero(d.row_fold != outer_fold))
    held = Rows(ds, np.flatnonzero(d.row_fold == outer_fold))
    inner = inner_assignment(d, outer_fold)
    cell_inner = np.array([inner.get(d.labels["donors"][i], -1) for i in range(d.n_cells)])
    row_inner = cell_inner[d.row_cell]
    order = [f["id"] for f in formulas]
    by_id = {f["id"]: f for f in formulas}
    base_of = {_base_id(f["base"]): f["id"] for f in formulas if f["stage"] is None}
    errors = {f["id"]: np.full((len(f["settings"]), INNER_FOLDS), np.nan) for f in formulas}
    failures, comparator_inner = defaultdict(list), np.zeros(INNER_FOLDS)
    staged = [f for f in formulas if f["stage"] is not None]
    plain = [f for f in formulas if f["stage"] is None]
    splits = []
    for j in range(INNER_FOLDS):
        tr = Train(ds, np.flatnonzero((d.row_fold != outer_fold) & (row_inner != j)))
        te = Rows(ds, np.flatnonzero((d.row_fold != outer_fold) & (row_inner == j)))
        splits.append((tr, te))
        comparator_inner[j] = float(te.error(fit_comparator(tr) * ds.feature("e2")[te.index])[0])
        for f in plain:
            try:
                fits = fit_formula(f, tr)
                errors[f["id"]][:, j] = te.error(np.column_stack([predict(w, te) for w in fits]))
            except (np.linalg.LinAlgError, FloatingPointError, ValueError) as problem:
                failures[f["id"]].append(f"inner fold {j}: {type(problem).__name__}: {problem}")
    best_setting = {}
    for f in plain:
        mean = errors[f["id"]].mean(axis=1)
        best_setting[f["id"]] = int(np.nanargmin(mean)) if np.isfinite(mean).any() else None
    for j, (tr, te) in enumerate(splits):
        for f in staged:
            try:
                base_setting = None
                if f["base"]:
                    parent = by_id[base_of[_base_id(f["base"])]]
                    if best_setting[parent["id"]] is None:
                        raise ValueError("the base formula failed")
                    base_setting = parent["settings"][best_setting[parent["id"]]]
                fits = fit_formula(f, tr, base_setting)
                errors[f["id"]][:, j] = te.error(np.column_stack([predict(w, te) for w in fits]))
            except (np.linalg.LinAlgError, FloatingPointError, ValueError) as problem:
                failures[f["id"]].append(f"inner fold {j}: {type(problem).__name__}: {problem}")
    for f in staged:
        mean = errors[f["id"]].mean(axis=1)
        best_setting[f["id"]] = int(np.nanargmin(mean)) if np.isfinite(mean).any() else None
    # refit every formula at its chosen setting on the outer training donors and predict the held-out donors
    inner_error, n_weights, outer_pred, fitted = {}, {}, {}, {}
    for f in formulas:
        s = best_setting[f["id"]]
        if s is None:
            continue
        try:
            base_setting = None
            if f["stage"] is not None and f["base"]:
                parent = by_id[base_of[_base_id(f["base"])]]
                base_setting = parent["settings"][best_setting[parent["id"]]]
            w = fit_formula(f, outer_train, base_setting)[s]
            p = predict(w, held)
            if not np.all(np.isfinite(p)):
                raise FloatingPointError("non-finite prediction")
            inner_error[f["id"]] = float(errors[f["id"]].mean(axis=1)[s])
            n_weights[f["id"]], outer_pred[f["id"]], fitted[f["id"]] = count_weights(w), p, w
        except (np.linalg.LinAlgError, FloatingPointError, ValueError) as problem:
            failures[f["id"]].append(f"outer refit: {type(problem).__name__}: {problem}")
    same = {f["id"] for f in formulas if f["same_formula_as_comparator"]}
    selected, best, margin = choose(inner_error, float(comparator_inner.mean()), n_weights, order, same)
    lam = fit_comparator(outer_train)
    e2_held = ds.feature("e2")[held.index]
    named = {COMPARATOR: lam * e2_held, "E0_dose_median": np.zeros(held.index.size),
             "E1_tissue": ds.feature("e1")[held.index], "E2_expression": e2_held}
    named[PROCEDURE] = outer_pred[selected] if selected is not None else named[COMPARATOR]
    ids = [f for f in order if f in outer_pred]
    outer_error = held.error(np.column_stack([outer_pred[f] for f in ids])) if ids else np.array([])
    scorer_rows = np.flatnonzero(held.keep[held.group])
    scorer = eb.PairedScorer(held.y[scorer_rows], held.compound[scorer_rows], held.group[scorer_rows],
                             d.row_cell[held.index][scorer_rows],
                             [d.labels["donors"][c] for c in d.row_cell[held.index][scorer_rows]])
    names = [PROCEDURE, COMPARATOR] + list(BASELINES)
    preds = [named[n][scorer_rows] for n in names]
    per, macro = scorer.cell_effect([scorer.aggregate(p) for p in preds])
    comparisons = {f"{PROCEDURE}_minus_{n}": (PROCEDURE, n) for n in names[1:]}
    comparisons[f"{COMPARATOR}_minus_E0_dose_median"] = (COMPARATOR, "E0_dose_median")
    draws, drug_draws = eb.paired_bootstrap(scorer, preds, names, comparisons, n_boot=n_boot, seed=seed + outer_fold,
                                            per_drug=detail)
    record = {
        "fold": int(outer_fold), "selected": selected, "best_inner_formula": best,
        "inner_margin_over_comparator": margin, "comparator_lambda": float(lam),
        "comparator_inner_error": float(comparator_inner.mean()),
        "cell_effect_mae": {n: float(macro[i]) for i, n in enumerate(names)},
        "fast_metric_check": float(abs(held.error(named[PROCEDURE])[0] - macro[0])),
        "draws": {k: np.asarray(v["cell_effect"]) for k, v in draws.items()},
        "held_out": {"rows": int(scorer_rows.size), "groups": int(held.keep.sum()),
                     "compounds": int(held.n_valid), "donors": int(np.unique(d.row_cell[held.index][scorer_rows]).size),
                     "rows_in_fold": int(held.index.size)},
        "formulas": {f: {"setting": best_setting[f], "inner_error": inner_error[f], "n_weights": n_weights[f],
                         "outer_error": float(outer_error[i])} for i, f in enumerate(ids)},
        "inner_errors": {f: errors[f].mean(axis=1).tolist() for f in order},
        "failures": dict(failures), "cpu_seconds": time.process_time() - started,
    }
    if detail:
        record["per_compound"] = {n: per[i].tolist() for i, n in enumerate(names)}
        record["per_compound_ids"] = [int(c) for c in scorer.compound_ids]
        record["drug_draws"] = {k: v for k, v in drug_draws.items()}
        record["spearman"] = _spearman(held, scorer_rows, dict(named, **{f: outer_pred[f] for f in ids}))
        record["fitted"] = fitted
        record["lineage_seen_rows"] = int(scorer_rows.size)
    return record


def _spearman(held, scorer_rows, predictions):
    """Compound-macro mean of the within-group Spearman correlation, for each named prediction."""
    import numpy as np

    y, group, compound = held.y[scorer_rows], held.group[scorer_rows], held.compound[scorer_rows]
    order = np.argsort(group, kind="stable")
    starts = np.flatnonzero(np.r_[True, np.diff(group[order]) != 0])
    ends = np.r_[starts[1:], order.size]
    out = {}
    for name, pred in predictions.items():
        pred = pred[scorer_rows]
        by_compound = defaultdict(list)
        for start, end in zip(starts, ends):
            members = order[start:end]
            value = xt._spearman(y[members], pred[members])
            if value is not None:
                by_compound[int(compound[members[0]])].append(value)
        out[name] = float(np.mean([np.mean(v) for v in by_compound.values()])) if by_compound else None
    return out


# ---------------------------------------------------------------------------
# Datasets: the real outcomes, shuffles, and planted effects
# ---------------------------------------------------------------------------

PLANTED = {
    "incumbent_only": "0.4·dE2: the truth is the comparator's formula; a new equation should not be selected",
    "activity_multiplier": "(0.15 + 0.25·|E0|)·dE2: the truth is S.e2:activity",
    "tissue_offsets": "0.4·dE2 + u[drug, lineage], u ~ Normal(0, 0.3): the truth is T.tissue.flat@e2:global",
}


def planted_signal(ds, scenario, magnitude, seed):
    """The planted cell effect on every row, from the dataset's (permuted) features."""
    import numpy as np

    d = ds.d
    e2 = ds.feature("e2")
    if scenario == "incumbent_only":
        signal = 0.4 * e2
    elif scenario == "activity_multiplier":
        signal = (0.15 + 0.25 * np.abs(d.group_e0[d.row_group])) * e2
    elif scenario == "tissue_offsets":
        u = np.random.default_rng(seed).normal(0.0, 0.3, (d.n_compounds, d.n_lineages))
        signal = 0.4 * e2 + u[d.row_compound, ds.lineage]
    else:
        raise ValueError(scenario)
    return magnitude * signal


def make_dataset(design, y, spec):
    """``("real",)``, ``("shuffle", i)`` or ``("planted", scenario, magnitude, replicate)``."""
    import numpy as np

    if spec[0] == "real":
        return Dataset(design, y)
    if spec[0] == "shuffle":
        return Dataset(design, y, shuffled_permutation(design, SHUFFLE_SEED + int(spec[1])))
    if spec[0] == "planted":
        scenario, magnitude, replicate = spec[1], float(spec[2]), int(spec[3])
        seed = PLANT_SEED + 1000 * sorted(PLANTED).index(scenario) + 10 * replicate + int(round(magnitude * 2))
        ds = Dataset(design, y, shuffled_permutation(design, seed))
        ds.y = np.asarray(y, dtype=np.float64) + planted_signal(ds, scenario, magnitude, seed)
        return ds
    raise ValueError(spec)


def control_specs():
    planted = [("planted", s, m, r) for s in sorted(PLANTED) for m in (1.0, 0.5) for r in range(PLANT_REPLICATES)]
    return planted + [("shuffle", i) for i in range(N_SHUFFLES)]


_STATE = {}


def _init_worker(design_path, labels):
    import numpy as np

    _STATE["design"] = Design.load(design_path) if isinstance(design_path, (str, Path)) else design_path
    _STATE["y"] = np.asarray(labels, dtype=np.float64)
    _STATE["formulas"] = build_registry()


def _job(job):
    spec, fold, n_boot, detail = job
    ds = make_dataset(_STATE["design"], _STATE["y"], spec)
    return spec, fold, search_fold(ds, fold, _STATE["formulas"], n_boot=n_boot, detail=detail)


def pool_folds(records):
    """Mean of the outer folds, with the pooled donor-bootstrap interval (mean of the fold draws)."""
    import numpy as np

    import equation_benchmark as eb

    records = sorted(records, key=lambda r: r["fold"])
    names = list(records[0]["cell_effect_mae"])
    out = {"cell_effect_mae": {n: float(np.mean([r["cell_effect_mae"][n] for r in records])) for n in names},
           "comparisons": {}, "selected": [r["selected"] for r in records],
           "best_inner_formula": [r["best_inner_formula"] for r in records],
           "comparator_lambda": [r["comparator_lambda"] for r in records]}
    for label in records[0]["draws"]:
        first, second = label.split("_minus_")
        diffs = [r["cell_effect_mae"][first] - r["cell_effect_mae"][second] for r in records]
        mean_draws = np.mean(np.vstack([r["draws"][label] for r in records]), axis=0)
        out["comparisons"][label] = {"difference": float(np.mean(diffs)),
                                     "interval_95": eb.percentile_interval(mean_draws, 95.0),
                                     "folds_below_zero": int(sum(x < 0 for x in diffs)),
                                     "folds_above_zero": int(sum(x > 0 for x in diffs)),
                                     "per_fold": [float(x) for x in diffs]}
    return out


def decide(pooled, shuffle_summary):
    """The plan's decision rule."""
    c = pooled["comparisons"][f"{PROCEDURE}_minus_{COMPARATOR}"]
    criteria = {
        "a_new_equation_was_selected_in_at_least_one_fold": any(s is not None for s in pooled["selected"]),
        "pooled_gain_over_scaled_E2_at_least_delta": c["difference"] <= -DELTA,
        "pooled_interval_below_zero": c["interval_95"][1] < 0,
        "below_scaled_E2_in_at_least_4_of_5_folds": c["folds_below_zero"] >= 4,
        "apparent_gain_in_at_most_5_percent_of_shuffles":
            shuffle_summary is not None and shuffle_summary["fraction_with_apparent_gain_over_E0"] <= 0.05,
    }
    verdict = "a new equation improves on scaled E2" if all(criteria.values()) else \
        "no new equation improves on scaled E2"
    return {"verdict": verdict, "criteria": criteria}


def summarize_controls(by_spec):
    """How often the procedure reports a gain on shuffled data, and what it does with a planted effect."""
    import numpy as np

    shuffles, planted = [], defaultdict(list)
    for spec, records in by_spec.items():
        if len(records) < 5:
            continue
        pooled = pool_folds(records)
        naive = [min(v["outer_error"] for v in r["formulas"].values()) - r["cell_effect_mae"]["E0_dose_median"]
                 for r in records]
        vs_e0 = pooled["comparisons"][f"{PROCEDURE}_minus_E0_dose_median"]
        vs_c = pooled["comparisons"][f"{PROCEDURE}_minus_{COMPARATOR}"]
        row = {"spec": list(spec), "procedure_minus_E0": vs_e0["difference"], "procedure_minus_E0_interval": vs_e0["interval_95"],
               "procedure_minus_scaled_E2": vs_c["difference"], "procedure_minus_scaled_E2_interval": vs_c["interval_95"],
               "folds_below_scaled_E2": vs_c["folds_below_zero"],
               "selected": pooled["selected"], "best_inner_formula": pooled["best_inner_formula"],
               "comparator_lambda": pooled["comparator_lambda"],
               "best_single_formula_by_held_out_error_minus_E0": float(np.mean(naive)),
               "new_equation_selected_in_any_fold": any(s is not None for s in pooled["selected"]),
               "passes_rule_against_scaled_E2": bool(vs_c["difference"] <= -DELTA and vs_c["interval_95"][1] < 0
                                                    and vs_c["folds_below_zero"] >= 4
                                                    and any(s is not None for s in pooled["selected"]))}
        (shuffles if spec[0] == "shuffle" else planted[(spec[1], float(spec[2]))]).append(row)
    out = {"shuffles": None, "planted": {}}
    if shuffles:
        n = len(shuffles)
        out["shuffles"] = {
            "runs": n,
            "fraction_with_apparent_gain_over_E0": sum(r["procedure_minus_E0"] <= -DELTA for r in shuffles) / n,
            "fraction_with_any_gain_over_E0_and_interval_below_zero":
                sum(r["procedure_minus_E0_interval"][1] < 0 for r in shuffles) / n,
            "fraction_selecting_a_new_equation_in_any_fold": sum(r["new_equation_selected_in_any_fold"] for r in shuffles) / n,
            "fraction_passing_rule_against_scaled_E2": sum(r["passes_rule_against_scaled_E2"] for r in shuffles) / n,
            "fraction_where_best_single_formula_by_held_out_error_gains_delta_over_E0":
                sum(r["best_single_formula_by_held_out_error_minus_E0"] <= -DELTA for r in shuffles) / n,
            "procedure_minus_E0": {"mean": float(np.mean([r["procedure_minus_E0"] for r in shuffles])),
                                   "min": float(np.min([r["procedure_minus_E0"] for r in shuffles])),
                                   "max": float(np.max([r["procedure_minus_E0"] for r in shuffles]))},
            "best_single_formula_by_held_out_error_minus_E0": {
                "mean": float(np.mean([r["best_single_formula_by_held_out_error_minus_E0"] for r in shuffles])),
                "min": float(np.min([r["best_single_formula_by_held_out_error_minus_E0"] for r in shuffles]))},
            "runs_detail": shuffles}
    for (scenario, magnitude), rows in sorted(planted.items()):
        n = len(rows)
        out["planted"][f"{scenario}@{magnitude}"] = {
            "truth": PLANTED[scenario], "magnitude": magnitude, "runs": n,
            "fraction_selecting_a_new_equation_in_any_fold": sum(r["new_equation_selected_in_any_fold"] for r in rows) / n,
            "fraction_passing_rule_against_scaled_E2": sum(r["passes_rule_against_scaled_E2"] for r in rows) / n,
            "mean_procedure_minus_E0": float(np.mean([r["procedure_minus_E0"] for r in rows])),
            "mean_procedure_minus_scaled_E2": float(np.mean([r["procedure_minus_scaled_E2"] for r in rows])),
            "selected_formulas": dict(Counter(s or COMPARATOR for r in rows for s in r["selected"])),
            "best_inner_formulas": dict(Counter(s for r in rows for s in r["best_inner_formula"])),
            "mean_comparator_lambda": float(np.mean([l for r in rows for l in r["comparator_lambda"]])),
            "runs_detail": rows}
    return out


def run_search(design, y, specs, workers=3, budget_seconds=CPU_BUDGET_SECONDS, n_boot=N_BOOT,
               n_boot_control=N_BOOT_CONTROL, log=print, design_path=None):
    """The real search first, then the controls in their declared order, until done or out of budget."""
    import multiprocessing as mp

    by_spec, used, stopped = defaultdict(list), 0.0, None
    init = (design_path if design_path is not None else design, y)
    ctx = mp.get_context("fork")
    with ctx.Pool(workers, initializer=_init_worker, initargs=init) as pool:
        position = 0
        while position < len(specs):
            if used >= budget_seconds:
                stopped = {"reason": "CPU budget reached", "datasets_not_attempted": [list(s) for s in specs[position:]]}
                break
            batch = specs[position:position + max(1, workers // 1)] if specs[position][0] != "real" else [specs[position]]
            position += len(batch)
            jobs = [(spec, fold, n_boot if spec[0] == "real" else n_boot_control, spec[0] == "real")
                    for spec in batch for fold in range(5)]
            for spec, _fold, record in pool.imap_unordered(_job, jobs):
                by_spec[spec].append(record)
                used += record["cpu_seconds"]
            log(f"{position}/{len(specs)} datasets, {used / 60:.1f} CPU-minutes used")
    return by_spec, used, stopped


# ---------------------------------------------------------------------------
# Results: the table of every formula, the attempts, finalists and worked examples
# ---------------------------------------------------------------------------

def formula_table(formulas, records):
    """One row per formula: inner and held-out error at the setting the inner folds chose, mean of the outer folds."""
    import numpy as np

    records = sorted(records, key=lambda r: r["fold"])
    comparator = float(np.mean([r["cell_effect_mae"][COMPARATOR] for r in records]))
    e0 = float(np.mean([r["cell_effect_mae"]["E0_dose_median"] for r in records]))
    rows = []
    for f in formulas:
        got = [r["formulas"].get(f["id"]) for r in records]
        failures = [m for r in records for m in r["failures"].get(f["id"], [])]
        row = {"formula": f["id"], "family": f["family"], "equation": f["equation"],
               "weights_fitted_on": f["weights_fitted_on"], "settings_tried": len(f["settings"]),
               "same_formula_as_comparator": f["same_formula_as_comparator"],
               "folds_fitted": sum(g is not None for g in got), "failures": len(failures)}
        if all(g is not None for g in got):
            outer = [g["outer_error"] for g in got]
            row.update({
                "inner_cv_error": float(np.mean([g["inner_error"] for g in got])),
                "held_out_error": float(np.mean(outer)),
                "held_out_minus_scaled_E2": float(np.mean(outer)) - comparator,
                "held_out_minus_E0": float(np.mean(outer)) - e0,
                "folds_below_scaled_E2": sum(o < r["cell_effect_mae"][COMPARATOR] for o, r in zip(outer, records)),
                "folds_below_E0": sum(o < r["cell_effect_mae"]["E0_dose_median"] for o, r in zip(outer, records)),
                "weights": int(round(float(np.mean([g["n_weights"] for g in got])))),
                "spearman": float(np.mean([r["spearman"][f["id"]] for r in records]))
                if all(r.get("spearman", {}).get(f["id"]) is not None for r in records) else None,
                "times_selected": sum(r["selected"] == f["id"] for r in records),
                "times_best_in_inner_folds": sum(r["best_inner_formula"] == f["id"] for r in records),
                "status": "ok"})
        else:
            row["status"] = "failed: " + (failures[0] if failures else "not fitted")
        rows.append(row)
    return rows


TABLE_FIELDS = ("formula", "family", "equation", "weights_fitted_on", "settings_tried", "weights", "inner_cv_error",
                "held_out_error", "held_out_minus_scaled_E2", "held_out_minus_E0", "folds_below_scaled_E2",
                "folds_below_E0", "spearman", "times_best_in_inner_folds", "times_selected",
                "same_formula_as_comparator", "folds_fitted", "failures", "status")


def write_table(rows, path=TABLE_CSV):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=TABLE_FIELDS, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f"{v:.6f}" if isinstance(v, float) else "" if v is None else v) for k, v in row.items()})


def write_attempts(formulas, records, path=ATTEMPTS_CSV):
    """Every formula, setting and outer fold that was tried on the real outcomes, with what happened."""
    import gzip

    with gzip.open(path, "wt", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["outer_fold", "formula", "setting_index", "setting", "inner_cv_error", "chosen_setting", "status"])
        for r in sorted(records, key=lambda r: r["fold"]):
            for f in formulas:
                chosen = r["formulas"].get(f["id"], {}).get("setting")
                problems = r["failures"].get(f["id"], [])
                for i, setting in enumerate(f["settings"]):
                    value = r["inner_errors"][f["id"]][i]
                    ok = value is not None and math.isfinite(value)
                    writer.writerow([r["fold"], f["id"], i, json.dumps(setting, sort_keys=True),
                                     f"{value:.6f}" if ok else "", int(chosen == i),
                                     "ok" if ok else "failed: " + "; ".join(problems or ["no finite error"])])


def _plain(value):
    import numpy as np

    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.floating, np.integer, np.bool_)):
        return value.item()
    return value


def pick_finalists(table, records, top=5):
    """The formulas selected in an outer fold, then the best by inner-fold error, up to ``top`` more."""
    chosen = []
    for r in sorted(records, key=lambda r: r["fold"]):
        for key in ("selected", "best_inner_formula"):
            if r[key] is not None and r[key] not in chosen:
                chosen.append(r[key])
    ranked = sorted((row for row in table if row["status"] == "ok"), key=lambda row: row["inner_cv_error"])
    for row in ranked:
        if len(chosen) >= top + 2:
            break
        if row["formula"] not in chosen:
            chosen.append(row["formula"])
    return chosen


def example_row(design, fold=0):
    """The worked example's row: the held-out row of ``fold`` with the smallest row id."""
    import numpy as np

    rows = np.flatnonzero(design.row_fold == fold)
    return int(min(rows, key=lambda i: design.labels["row_ids"][i]))


def worked_example(ds, formula, weights, row, fold):
    """Every term of one held-out cell's prediction, from the stored weights."""
    import numpy as np

    d = ds.d
    held = Rows(ds, np.flatnonzero(d.row_fold == fold))
    position = int(np.flatnonzero(held.index == row)[0])
    members = np.flatnonzero(held.group == held.group[position])
    one = Rows(ds, np.array([row]))
    terms = []
    _total, detail = apply_base(weights["base"], one, parts=True)
    for label, values, theta, contribution in detail:
        if values[0] != 0.0 or theta[0] != 0.0:
            terms.append({"term": label, "value": float(values[0]), "weight": float(theta[0]),
                          "product": float(contribution[0])})
    for stage in weights["stages"]:
        value, amp, inner = apply_stage(stage, one, parts=True)
        entry = {"term": {"tissue": "u[drug, lineage]", "tissue_pan": "u[lineage]", "genes": "sum_g b[drug, g]·x[g]",
                          "genes_pan": "sum_g b[g]·x[g]", "prolif": "q[drug]·p", "prolif_pan": "q·p"}[stage["kind"]],
                 "A[drug, dose]": float(amp[0]), "value": float(inner[0]), "product": float(value[0])}
        if stage["kind"] in ("genes", "genes_pan"):
            unit = int(one.compound[0]) if stage["kind"] == "genes" else 0
            local = np.asarray(stage["genes"])[unit]
            cols = np.asarray(stage["universe"])[local]
            coef = np.asarray(stage["coef"])[unit]
            cell = int(ds.feat_cell[row])
            entry["genes"] = [{"gene": d.labels["genes"][int(c)], "log2_tpm_plus_1": float(d.expr[cell, int(c)]),
                               "training_mean": float(np.asarray(stage["mu"])[int(l)]),
                               "training_sd": float(np.asarray(stage["sd"])[int(l)]),
                               "x": float((d.expr[cell, int(c)] - np.asarray(stage["mu"])[int(l)]) / np.asarray(stage["sd"])[int(l)]),
                               "b": float(b)} for c, l, b in zip(cols, local, coef) if b != 0.0]
        terms.append(entry)
    raw = predict(weights, held)
    group_mean = float(raw[members].mean())
    cell = int(d.row_cell[row])
    return {
        "row_id": d.labels["row_ids"][row], "outer_fold_of_the_cell": fold,
        "cell_model": d.labels["sanger_ids"][cell], "depmap_id": d.labels["cell_ids"][cell],
        "lineage": d.labels["lineages"][int(d.cell_lineage[cell])],
        "compound": d.labels["compound_names"][int(d.row_compound[row])],
        "prism_broad_id": d.labels["compounds"][int(d.row_compound[row])],
        "tested_concentration_uM": d.labels["group_conc_uM"][int(d.row_group[row])],
        "zc_log10_concentration_minus_origin": float(d.group_zc[d.row_group[row]]),
        "E0_log2_fold_change": float(d.group_e0[d.row_group[row]]),
        "terms": terms, "sum_of_terms": float(raw[position]),
        "reference": {"what": "mean of the same sum over the held-out cells of this drug-dose group",
                      "cells": int(members.size), "mean": group_mean},
        "predicted_cell_effect_log2": float(raw[position] - group_mean),
        "predicted_log2_fold_change": float(d.group_e0[d.row_group[row]] + raw[position] - group_mean),
        "note": "weights are those fitted without this cell's outer fold; the measured value of a single cell is not shown",
    }


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------

def load_design(log=print):
    if DESIGN_CACHE.exists():
        return Design.load(DESIGN_CACHE)
    design, worst = build_design(log)
    design.save(DESIGN_CACHE)
    log(f"Design saved; largest difference from the frozen predictions {max(worst.values()):.2e}")
    return design


def load_real_outcomes(design):
    """The saved GDSC2 labels at the registered floor, in cohort row order. The only place outcomes are read."""
    import numpy as np

    labels, _report = xt.load_labels(LABELS_PATH)
    key = f"log2_viability_floor_{e2s.PRIMARY_FLOOR}"
    table = labels[e2s.PRIMARY_FLOOR] if e2s.PRIMARY_FLOOR in labels else labels[key]
    return np.array([table[r] for r in design.labels["row_ids"]], dtype=np.float64)


def _git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=False)


def committed_unmodified(paths):
    problems = []
    for path in paths:
        rel = str(Path(path).resolve().relative_to(ROOT))
        if _git("ls-files", "--error-unmatch", rel).returncode != 0:
            problems.append(f"{rel} is not committed")
        elif _git("status", "--porcelain", "--", rel).stdout.strip():
            problems.append(f"{rel} differs from the commit")
    return problems


def git_head():
    return _git("rev-parse", "HEAD").stdout.strip()


def record_selection_use(registry_paths, when=None):
    """Record that GDSC2 8.5 outcomes are used to select an equation. It is development data already."""
    stamp = None
    for path in registry_paths:
        registry = si.load_registry(path)
        entry = registry["releases"].get("GDSC2@8.5")
        if entry is None or entry["role"] != "development":
            raise SystemExit(f"Refused: GDSC2 8.5 is not development data in {path}")
        done = [e for e in entry["events"] if e["event"] == "equation_selection"]
        if not done:
            stamp = stamp or when or now_utc()
            si.record_use(registry, "GDSC2", "8.5", "equation_selection", when=stamp)
            si.save_registry(registry, path)
        else:
            stamp = stamp or done[0]["utc"]
    return stamp


def published_comparator_check(records):
    """The refitted comparator and the baselines against the E2 scale experiment's published folds."""
    published = json.loads(e2s.RESULT_PATH.read_text(encoding="utf-8"))["cross_validation"]["folds"]
    names = {COMPARATOR: "E2_scaled", "E0_dose_median": "E0_dose_median", "E1_tissue": "E1_tissue",
             "E2_expression": "E2_expression"}
    worst = 0.0
    for r, p in zip(sorted(records, key=lambda r: r["fold"]), published):
        worst = max(worst, abs(r["comparator_lambda"] - p["lambda"]))
        for mine, theirs in names.items():
            worst = max(worst, abs(r["cell_effect_mae"][mine] - p["cell_effect_mae"][theirs]))
    return {"what": "largest difference in the comparator's multiplier and in the four baselines' held-out error, "
                    "per fold, from experiments/gdsc2-e2-scale-dev-1/result.json", "largest_difference": worst}


def command_pilot(args):
    """Time the search on random outcomes. Reads no measured response."""
    import numpy as np

    design = load_design()
    y = np.random.default_rng(args.seed).normal(0.0, 0.6, design.n_rows)
    formulas = build_registry()
    record = search_fold(Dataset(design, y), 0, formulas, n_boot=N_BOOT_CONTROL, detail=False)
    out = {"what": "one outer fold of the search on random numbers in place of outcomes; no measured response read",
           "cpu_seconds_one_outer_fold": record["cpu_seconds"],
           "estimated_cpu_minutes_per_dataset": 5 * record["cpu_seconds"] / 60,
           "formulas": len(formulas), "formulas_fitted": len(record["formulas"]),
           "failures": {k: v[:1] for k, v in record["failures"].items()},
           "selected": record["selected"], "fast_metric_check": record["fast_metric_check"]}
    print(json.dumps(out, indent=2))
    return out


def command_run(args):
    import numpy as np

    plan = json.loads(PLAN_PATH.read_text(encoding="utf-8"))
    formulas = build_registry()
    problems = committed_unmodified([PLAN_PATH, REGISTRY_PATH, PANEL_PATH, Path(__file__), OUTER_FOLDS]) \
        if not args.allow_uncommitted else []
    if registry_summary(formulas)["registry_sha256"] != plan["search"]["registry_sha256"]:
        problems.append("the formula registry differs from the plan")
    if canonical_sha256(json.loads(REGISTRY_PATH.read_text(encoding="utf-8"))) != plan["search"]["registry_sha256"]:
        problems.append("formula-registry.json differs from the plan")
    if sha256_file(LABELS_PATH) != plan["inputs"]["labels_sha256"]:
        problems.append("the saved labels differ from the plan")
    if RESULT_PATH.exists():
        problems.append("a result exists; the search is run once")
    if problems:
        raise SystemExit("Refusing to run:\n  " + "\n  ".join(problems))
    design = load_design()
    selection_event = record_selection_use([xt.REGISTRY_COMMITTED, si.REGISTRY_PATH]) \
        if not args.allow_uncommitted else None
    y = load_real_outcomes(design)
    specs = [("real",)] + control_specs()
    if args.limit_controls is not None:
        specs = specs[:1 + args.limit_controls]
    started, head = now_utc(), git_head()
    by_spec, used, stopped = run_search(design, y, specs, workers=args.workers, design_path=DESIGN_CACHE)
    LOCAL_DIR.mkdir(parents=True, exist_ok=True)
    real = sorted(by_spec[("real",)], key=lambda r: r["fold"])
    table = formula_table(formulas, real)
    write_table(table)
    write_attempts(formulas, real)
    controls = summarize_controls({k: v for k, v in by_spec.items() if k[0] != "real"})
    controls.update({"cpu_seconds_used": used, "stopped": stopped, "declared": {
        "shuffles": N_SHUFFLES, "planted_runs": len(PLANTED) * 2 * PLANT_REPLICATES, "bootstrap_draws": N_BOOT_CONTROL}})
    CONTROLS_PATH.write_text(json.dumps(_plain(controls), indent=1) + "\n", encoding="utf-8")
    pooled = pool_folds(real)
    finalists = pick_finalists(table, real)
    WEIGHTS_DIR.mkdir(parents=True, exist_ok=True)
    by_id = {f["id"]: f for f in formulas}
    row = example_row(design)
    ds = Dataset(design, y)
    cards = []
    for fid in finalists:
        weights = {str(r["fold"]): _plain(r["fitted"][fid]) for r in real if fid in r["fitted"]}
        path = WEIGHTS_DIR / (hashlib.sha256(fid.encode()).hexdigest()[:16] + ".json")
        path.write_text(json.dumps({"formula": by_id[fid], "weights_by_outer_fold": weights}) + "\n", encoding="utf-8")
        cards.append({"formula": fid, "equation": by_id[fid]["equation"], "terms": terms_defined(by_id[fid]),
                      "weights_file": str(path.relative_to(ROOT)), "weights_sha256": sha256_file(path),
                      "table_row": next(t for t in table if t["formula"] == fid),
                      "worked_example": worked_example(ds, by_id[fid], real[0]["fitted"][fid], row, 0)})
    FINALISTS_PATH.write_text(json.dumps(_plain({"finalists": cards}), indent=1) + "\n", encoding="utf-8")
    panel = biomarker_check(design, y, biomarker_predictions(
        ds, {fid: {r["fold"]: r["fitted"][fid] for r in real if fid in r["fitted"]} for fid in finalists}))
    BIOMARKER_RESULT.write_text(json.dumps(_plain(panel), indent=1) + "\n", encoding="utf-8")
    compounds = design.labels["compound_names"]
    worse = _drugs_worse(real, compounds)
    result = {
        "format": "qhl-equation-search-result/1", "experiment_id": EXPERIMENT_ID,
        "status": "development result on GDSC2 8.5, a study QHL has already inspected; not a confirmation",
        "run_started_utc": started, "run_finished_utc": now_utc(), "git_head_at_run": head,
        "plan_sha256": sha256_file(PLAN_PATH), "registry": registry_summary(formulas),
        "code_sha256": sha256_file(Path(__file__)), "labels_sha256": sha256_file(LABELS_PATH),
        "registry_event": {"gdsc2_8.5_equation_selection_utc": selection_event},
        "comparator_check": published_comparator_check(real),
        "budget": {"cpu_seconds_declared": CPU_BUDGET_SECONDS, "cpu_seconds_used": used, "stopped": stopped,
                   "datasets_completed": sum(len(v) == 5 for v in by_spec.values())},
        "attempts": {"formulas": len(formulas), "settings": sum(len(f["settings"]) for f in formulas),
                     "formula_settings_times_outer_folds": 5 * sum(len(f["settings"]) for f in formulas),
                     "formulas_with_a_failure": sum(t["failures"] > 0 for t in table),
                     "formulas_fitted_in_all_folds": sum(t["status"] == "ok" for t in table)},
        "folds": [{k: v for k, v in r.items() if k in ("fold", "selected", "best_inner_formula",
                                                        "inner_margin_over_comparator", "comparator_lambda",
                                                        "comparator_inner_error", "cell_effect_mae", "held_out",
                                                        "fast_metric_check")}
                  | {"spearman": {n: r["spearman"][n] for n in [PROCEDURE, COMPARATOR] + list(BASELINES)},
                     "selected_inner_error": r["formulas"].get(r["best_inner_formula"], {}).get("inner_error")}
                  for r in real],
        "pooled": pooled, "drugs": worse,
        "spearman": {n: float(np.mean([r["spearman"][n] for r in real])) if all(r["spearman"][n] is not None for r in real)
                     else None for n in [PROCEDURE, COMPARATOR] + list(BASELINES)},
        "coverage": {"cohort_rows": design.n_rows, "held_out_rows_scored": sum(r["held_out"]["rows"] for r in real),
                     "donors_scored": sum(r["held_out"]["donors"] for r in real),
                     "fewest_groups_in_a_fold": min(r["held_out"]["groups"] for r in real),
                     "fewest_compounds_in_a_fold": min(r["held_out"]["compounds"] for r in real)},
        "decision": decide(pooled, controls["shuffles"]),
        "controls_summary": {"shuffles": {k: v for k, v in (controls["shuffles"] or {}).items() if k != "runs_detail"},
                             "planted": {k: {a: b for a, b in v.items() if a != "runs_detail"}
                                         for k, v in controls["planted"].items()}},
        "finalists": finalists, "biomarker_panel": panel["summary"],
    }
    RESULT_PATH.write_text(json.dumps(_plain(result), indent=1) + "\n", encoding="utf-8")
    print(json.dumps({"verdict": result["decision"]["verdict"], "selected": pooled["selected"],
                      "cell_effect_mae": pooled["cell_effect_mae"], "cpu_minutes": used / 60}, indent=2))
    return result


def _drugs_worse(records, compound_names):
    """Per compound: procedure minus scaled E2 and minus E0, mean of the folds, with donor-bootstrap intervals."""
    import numpy as np

    import equation_benchmark as eb

    out = {}
    for other in (COMPARATOR, "E0_dose_median"):
        label = f"{PROCEDURE}_minus_{other}"
        n = len(compound_names)
        total, count, draws = np.zeros(n), np.zeros(n), np.zeros((n, records[0]["drug_draws"][label].shape[0]))
        for r in records:
            ids = np.asarray(r["per_compound_ids"])
            names = [PROCEDURE, COMPARATOR] + list(BASELINES)
            diff = np.asarray(r["per_compound"][PROCEDURE]) - np.asarray(r["per_compound"][other])
            ok = np.isfinite(diff)
            total[ids[ok]] += diff[ok]
            count[ids[ok]] += 1
            d = r["drug_draws"][label]
            draws[ids[ok]] += np.where(np.isfinite(d[:, ok]), d[:, ok], 0.0).T
            del names
        rows = []
        for c in range(n):
            if count[c] == 0:
                continue
            interval = eb.percentile_interval(draws[c] / count[c], 95.0)
            rows.append({"compound": compound_names[c], "difference": float(total[c] / count[c]),
                         "interval_95": interval, "folds": int(count[c])})
        rows.sort(key=lambda r: -r["difference"])
        out[label] = {"compounds": len(rows), "worse": sum(r["difference"] > 0 for r in rows),
                      "better": sum(r["difference"] < 0 for r in rows),
                      "interval_above_zero": [r["compound"] for r in rows if r["interval_95"][0] > 0],
                      "interval_below_zero": [r["compound"] for r in rows if r["interval_95"][1] < 0],
                      "per_compound": rows}
    return out


# ---------------------------------------------------------------------------
# What every symbol of an equation means, and its unit
# ---------------------------------------------------------------------------

LOG2 = "log2 units of viability (log2 of treated over vehicle signal)"
GLOSSARY = {
    "cell effect": ("a cell's log2 viability minus the mean log2 viability of the cells compared in the same drug-dose "
                    "group; an equation predicts this difference, never the group's level", LOG2),
    "zc": ("log10 of the tested concentration in uM, minus the mean of that quantity over the cohort's drug-dose groups",
           "log10 uM"),
    "|E0|": ("absolute value of PRISM's median log2 fold change at the drug and dose (the E0 prediction)", LOG2),
    "l": ("a multiplier fitted on GDSC2 training donors; l1 is per log10 uM beside zc, per log2 unit beside |E0| and per "
          "unit of s beside s", "dimensionless"),
    "r[drug, dose]": ("spread (SD) of the measured cell effects divided by the spread of the term, among the training "
                      "donors of the drug-dose group, clipped to 0..5", "dimensionless"),
    "s[drug]": ("5 minus log10 of the ridge penalty PRISM's inner cross-validation chose for the drug's model; larger "
                "when PRISM supported a less shrunk model", "dimensionless"),
    "u[drug, lineage]": (f"offset of a lineage for a drug, fitted for lineages with at least {MIN_LINEAGE_CELLS} "
                         "training cells and zero for the others", LOG2),
    "u[lineage]": (f"offset of a lineage shared by all drugs, fitted for lineages with at least {MIN_LINEAGE_CELLS} "
                   "training cells and zero for the others", LOG2),
    "x[g]": ("pretreatment expression of gene g, log2(TPM+1), minus its mean and divided by its SD over the training "
             "cells", "SD of log2(TPM+1)"),
    "b[drug, g]": (f"weight of gene g for the drug; the genes are the K (at most {GENE_KMAX}) of the "
                   f"{GENE_UNIVERSE} most variable genes that correlate most with the drug's training residual, chosen "
                   "inside the training fold", "log2 units per SD"),
    "b[g]": ("weight of gene g shared by all drugs; the genes are chosen inside the training fold", "log2 units per SD"),
    "p": ("proliferation index: the mean log2(TPM+1) of " + ", ".join(PROLIFERATION_GENES) + ", minus its mean and "
          "divided by its SD over the training cells", "SD of the index"),
    "q[drug]": ("weight of the proliferation index for the drug", "log2 units per SD"),
    "q": ("weight of the proliferation index shared by all drugs", "log2 units per SD"),
    "A[drug, dose]": ("amplitude of a new term at a dose: the group's measured spread among the training donors "
                      "(spread) or |E0| (activity), divided by the drug's mean of the same quantity", "dimensionless"),
}
GLOSSARY.update({FEATURES[k][2]: (FEATURES[k][3] + "; weights of the frozen PRISM-fitted checkpoint, unchanged", LOG2)
                 for k in FEATURES})


def terms_defined(formula):
    """The symbols of one formula's equation with their definitions and units."""
    names = ["cell effect"]
    for term in formula["base"]:
        names.append(FEATURES[term["feature"]][2])
        names.append("l")
        s = term["structure"]
        names += {"dose_linear": ["zc"], "dose_quadratic": ["zc"], "per_drug_dose_linear": ["zc"], "activity": ["|E0|"],
                  "spread": ["r[drug, dose]"], "support": ["s[drug]"]}.get(s, [])
    stage = formula["stage"]
    if stage:
        names += {"tissue": ["u[drug, lineage]"], "tissue_pan": ["u[lineage]"], "genes": ["b[drug, g]", "x[g]"],
                  "genes_pan": ["b[g]", "x[g]"], "prolif": ["q[drug]", "p"], "prolif_pan": ["q", "p"],
                  "tissue_genes": ["u[drug, lineage]", "b[drug, g]", "x[g]"]}[stage["kind"]]
        if stage["amplitude"] != "flat":
            names.append("A[drug, dose]")
    seen = []
    for n in names:
        if n not in seen:
            seen.append(n)
    out = [{"symbol": n, "definition": GLOSSARY[n][0], "unit": GLOSSARY[n][1]} for n in seen]
    for term in formula["base"]:
        out.append({"symbol": _term_text(term), "definition": STRUCTURES[term["structure"]], "unit": LOG2})
    if stage and stage["amplitude"] != "flat":
        out.append({"symbol": "A[drug, dose] (" + stage["amplitude"] + ")", "definition": AMPLITUDES[stage["amplitude"]],
                    "unit": "dimensionless"})
    return out


# ---------------------------------------------------------------------------
# Biological plausibility: the pre-recorded biomarker panel
# ---------------------------------------------------------------------------

def held_out_cell_effects(ds, weights_by_fold):
    """A formula's predicted cell effect on every cohort row, from the weights that never saw the row's donor."""
    import numpy as np

    d = ds.d
    out = np.full(d.n_rows, np.nan)
    for fold, weights in weights_by_fold.items():
        held = Rows(ds, np.flatnonzero(d.row_fold == int(fold)))
        out[held.index] = held.center(predict(weights, held))
    return out


def _rank(values):
    import numpy as np

    _u, inverse, counts = np.unique(values, return_inverse=True, return_counts=True)
    return (np.cumsum(counts) - (counts - 1) / 2.0)[inverse]


def _rho(a, b):
    import numpy as np

    ra, rb = _rank(a), _rank(b)
    sa, sb = ra.std(), rb.std()
    if sa == 0 or sb == 0:
        return None
    return float(np.mean((ra - ra.mean()) * (rb - rb.mean())) / (sa * sb))


def association(x, v, expected_sign, draws):
    """Spearman correlation of ``x`` with ``v``, its bootstrap interval over cells, and the panel's call."""
    import numpy as np

    ok = np.isfinite(x) & np.isfinite(v)
    out = {"cells": int(ok.sum())}
    if out["cells"] < MIN_GROUP:
        return dict(out, call="inconclusive", why=f"fewer than {MIN_GROUP} cells")
    rho = _rho(x[ok], v[ok])
    if rho is None:
        return dict(out, call="inconclusive", why="no variation between these cells")
    boot = [_rho(x[i], v[i]) for i in draws if ok[i].all()] if ok.all() else \
        [_rho(x[i][ok[i]], v[i][ok[i]]) for i in draws]
    boot = np.array([b for b in boot if b is not None])
    lo, hi = (float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))) if boot.size else (None, None)
    out.update({"spearman": rho, "interval_95": [lo, hi]})
    if lo is None or lo <= 0 <= hi:
        return dict(out, call="inconclusive", why="the interval includes zero")
    return dict(out, call="agreement" if (rho > 0) == (expected_sign > 0) else "contradiction")


def biomarker_check(design, y, predictions, panel=None, n_boot=N_BOOT, seed=SEED):
    """Score the pre-recorded panel. ``predictions`` maps a model name to its predicted cell effect on every row.

    Two things are reported side by side and never merged: the association
    the measured viability shows in these cells, and the association each
    model's prediction implies. Both concern viability only.
    """
    import numpy as np

    import equation_benchmark as eb

    panel = panel or json.loads(PANEL_PATH.read_text(encoding="utf-8"))
    d = design
    symbols = [eb.gene_identifier(h)[0] for h in d.labels["genes"]]
    names, lineages = d.labels["compound_names"], d.labels["lineages"]
    counts = np.bincount(d.row_group, minlength=d.n_groups)
    rows_out = []
    for number, a in enumerate(panel["associations"]):
        entry = {k: a[k] for k in ("id", "compound", "gene", "expected_direction", "role", "flags")}
        entry["measurement"] = "viability"
        if a["role"] != "testable":
            rows_out.append(dict(entry, status="context only: not scored", why=a.get("note")))
            continue
        if a["compound"] not in names or a["gene"] not in symbols:
            rows_out.append(dict(entry, status="inconclusive", why="the compound or the gene is not in the cohort data"))
            continue
        compound, column = names.index(a["compound"]), symbols.index(a["gene"])
        groups = np.flatnonzero(d.group_compound == compound)
        group = int(max(groups, key=lambda g: (counts[g], d.labels["group_conc_uM"][g])))
        rows = np.flatnonzero(d.row_group == group)
        context = a.get("context_lineages")
        matched = None
        if context:
            inside = np.isin(d.cell_lineage[d.row_cell[rows]], [lineages.index(l) for l in context if l in lineages])
            matched = bool(inside.sum() >= MIN_GROUP)
            if matched:
                rows = rows[inside]
        x = d.expr[d.row_cell[rows], column].astype(np.float64)
        draws = np.random.default_rng(seed + number).integers(0, rows.size, (n_boot, rows.size))
        sign = a["expected_sign_of_correlation_with_log2_viability"]
        entry.update({
            "tested_concentration_uM": d.labels["group_conc_uM"][group],
            "cell_context_used": ("the source's lineages: " + ", ".join(context)) if matched else
                                 ("all lineages; context not matched (fewer than 10 cells of the source's lineages)"
                                  if context else "all lineages"),
            "expected_sign_of_correlation_with_log2_viability": sign,
            "measured_in_gdsc2_development_data": association(x, y[rows], sign, draws) if y is not None else None,
            "model_implied": {name: association(x, values[rows], sign, draws) for name, values in predictions.items()},
            "status": "scored"})
        rows_out.append(entry)
    scored = [r for r in rows_out if r["status"] == "scored"]
    independent = [r for r in scored if not any("training screen" in f for f in r["flags"])]

    def tally(rows, pick):
        return dict(Counter(pick(r)["call"] for r in rows))

    summary = {"associations": len(rows_out), "scored": len(scored),
               "context_only": sum(r["status"].startswith("context only") for r in rows_out),
               "scored_with_a_source_independent_of_the_training_screen": len(independent)}
    if y is not None:
        summary["measured_in_gdsc2_development_data"] = {
            "all_scored": tally(scored, lambda r: r["measured_in_gdsc2_development_data"]),
            "independent_of_the_training_screen": tally(independent, lambda r: r["measured_in_gdsc2_development_data"])}
    summary["model_implied"] = {
        name: {"all_scored": tally(scored, lambda r, n=name: r["model_implied"][n]),
               "independent_of_the_training_screen": tally(independent, lambda r, n=name: r["model_implied"][n])}
        for name in predictions}
    return {"format": "qhl-biomarker-check/1", "experiment_id": EXPERIMENT_ID,
            "panel_sha256": sha256_file(PANEL_PATH) if PANEL_PATH.exists() else None,
            "what": "Spearman correlation between a gene's pretreatment expression and (a) measured log2 viability and "
                    "(b) each model's predicted cell effect, among the cohort cells of one drug-dose group. Predicted "
                    "effects of fitted formulas come from weights that never saw the cell's donor. E0 predicts no cell "
                    "difference and implies no association.",
            "rule": panel["rule"], "bootstrap": {"draws": n_boot, "seed": seed, "unit": "cells"},
            "summary": summary, "associations": rows_out}


def biomarker_predictions(ds, weights_by_formula):
    """Predicted cell effects for the panel: frozen E1 and E2, then each formula from its held-out weights."""
    import numpy as np

    every = Rows(ds, np.arange(ds.d.n_rows))
    out = {"E1_tissue": every.center(ds.feature("e1")), "E2_expression (scaled E2 has the same ranks)":
           every.center(ds.feature("e2"))}
    for fid, by_fold in weights_by_formula.items():
        out[fid] = held_out_cell_effects(ds, by_fold)
    return out


def command_example(args):
    """Recompute a finalist's worked example from its saved weights and compare with the committed numbers."""
    cards = json.loads(FINALISTS_PATH.read_text(encoding="utf-8"))["finalists"]
    design = load_design()
    import numpy as np

    ds = Dataset(design, np.zeros(design.n_rows))  # the prediction uses no outcome
    out = []
    for card in cards:
        if args.formula and card["formula"] != args.formula:
            continue
        path = ROOT / card["weights_file"]
        if not path.exists():
            out.append({"formula": card["formula"], "problem": f"{card['weights_file']} is not on this machine"})
            continue
        saved = json.loads(path.read_text(encoding="utf-8"))
        example = worked_example(ds, saved["formula"], saved["weights_by_outer_fold"]["0"], example_row(design), 0)
        out.append({"formula": card["formula"], "weights_sha256_matches": sha256_file(path) == card["weights_sha256"],
                    "recomputed_cell_effect": example["predicted_cell_effect_log2"],
                    "committed_cell_effect": card["worked_example"]["predicted_cell_effect_log2"],
                    "difference": abs(example["predicted_cell_effect_log2"]
                                      - card["worked_example"]["predicted_cell_effect_log2"])})
    print(json.dumps(out, indent=2))
    return out


def command_biomarkers(_args):
    """Recompute the biomarker check from the saved weights and labels and compare with the committed file."""
    design = load_design()
    y = load_real_outcomes(design)
    ds = Dataset(design, y)
    cards = json.loads(FINALISTS_PATH.read_text(encoding="utf-8"))["finalists"]
    weights = {}
    for card in cards:
        path = ROOT / card["weights_file"]
        if not path.exists():
            raise SystemExit(f"{card['weights_file']} is not on this machine")
        weights[card["formula"]] = json.loads(path.read_text(encoding="utf-8"))["weights_by_outer_fold"]
    again = _plain(biomarker_check(design, y, biomarker_predictions(ds, weights)))
    committed = json.loads(BIOMARKER_RESULT.read_text(encoding="utf-8"))
    worst, calls = 0.0, 0
    for mine, theirs in zip(again["associations"], committed["associations"]):
        if mine["status"] != "scored":
            continue
        pairs = [(mine["measured_in_gdsc2_development_data"], theirs["measured_in_gdsc2_development_data"])]
        pairs += [(mine["model_implied"][k], theirs["model_implied"][k]) for k in mine["model_implied"]]
        for a, b in pairs:
            calls += a["call"] != b["call"]
            if "spearman" in a:
                worst = max(worst, abs(a["spearman"] - b["spearman"]))
    out = {"associations": len(again["associations"]), "largest_difference_in_a_correlation": worst,
           "calls_that_differ": calls, "summary": again["summary"]}
    print(json.dumps(out, indent=2))
    return out


def command_check(_args):
    """Offline checks of the committed files: no data needed."""
    problems = []
    plan = json.loads(PLAN_PATH.read_text(encoding="utf-8"))
    formulas = build_registry()
    summary = registry_summary(formulas)
    if summary["registry_sha256"] != plan["search"]["registry_sha256"]:
        problems.append("the registry built by the code differs from the plan")
    if canonical_sha256(json.loads(REGISTRY_PATH.read_text(encoding="utf-8"))) != summary["registry_sha256"]:
        problems.append("formula-registry.json differs from the code")
    if sha256_file(PANEL_PATH) != plan["biomarker_panel"]["sha256"]:
        problems.append("the biomarker panel differs from the plan")
    out = {"registry": summary, "problems": problems}
    if RESULT_PATH.exists():
        result = json.loads(RESULT_PATH.read_text(encoding="utf-8"))
        if result["plan_sha256"] != sha256_file(PLAN_PATH):
            problems.append("the result was produced under a different plan")
        if result["registry"]["registry_sha256"] != summary["registry_sha256"]:
            problems.append("the result was produced with a different registry")
        with open(TABLE_CSV, encoding="utf-8") as handle:
            if sum(1 for _ in csv.DictReader(handle)) != summary["formulas"]:
                problems.append("the results table does not list every formula")
        out["result"] = result["decision"]["verdict"]
    out["matches"] = not problems
    print(json.dumps(out, indent=2))
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("design", help="build the label-free design from the frozen cohort and checkpoints")
    sub.add_parser("registry", help="write the formula registry")
    p = sub.add_parser("pilot", help="time one outer fold on random numbers in place of outcomes")
    p.add_argument("--seed", type=int, default=7)
    p = sub.add_parser("run", help="the search and its controls, once")
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--limit-controls", type=int, default=None)
    p.add_argument("--allow-uncommitted", action="store_true", help=argparse.SUPPRESS)
    p = sub.add_parser("example", help="recompute the worked examples from the saved weights")
    p.add_argument("--formula")
    sub.add_parser("biomarkers", help="recompute the biomarker check from the saved weights")
    sub.add_parser("check", help="check the committed files against each other")
    args = parser.parse_args(argv)
    if args.command == "design":
        design, worst = build_design()
        design.save(DESIGN_CACHE)
        print(json.dumps({"rows": design.n_rows, "cells": design.n_cells, "groups": design.n_groups,
                          "compounds": design.n_compounds, "lineages": design.n_lineages,
                          "largest_difference_from_frozen_predictions": worst,
                          "proliferation_genes_found": design.labels["proliferation_genes_found"]}, indent=2))
    elif args.command == "registry":
        formulas = build_registry()
        EXP_DIR.mkdir(parents=True, exist_ok=True)
        REGISTRY_PATH.write_text(json.dumps(formulas, indent=1) + "\n", encoding="utf-8")
        print(json.dumps(registry_summary(formulas), indent=2))
    elif args.command == "pilot":
        command_pilot(args)
    elif args.command == "run":
        command_run(args)
    elif args.command == "example":
        command_example(args)
    elif args.command == "biomarkers":
        command_biomarkers(args)
    elif args.command == "check":
        command_check(args)


if __name__ == "__main__":
    main()
