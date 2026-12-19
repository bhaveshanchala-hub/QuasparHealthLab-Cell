#!/usr/bin/env python3
"""Local experiment workspace: import a drug, samples and a plate, then inspect measured and predicted responses.

    python src/workspace.py serve                 http://127.0.0.1:8765, this machine only
    python src/workspace.py example --out DIR     write the example files for the loaded checkpoint
    python src/workspace.py predict --drug F --samples F --expression F --plate F [--outcomes F] --out DIR
    python src/workspace.py published --out DIR [--archive ZIP]   the published GDSC2 experiment, as the page shows it
    python src/workspace.py models                which checkpoint is loaded

The page (``src/workspace.html``) and the ``predict`` command go through the
same ``Session``, so they give the same numbers. Predictions come from the
saved checkpoints through ``equation_benchmark.predict_requests``; nothing is
fitted, refitted or tuned by an upload. The frozen E0, E1 and E2 checkpoints
under ``.data-cache/checkpoints`` are used when present. Without them (a fresh
clone, CI) a tiny SYNTHETIC demonstration checkpoint is built from a fixed
seed: random weights, fitted to nothing, labelled as such everywhere.

"Load published experiment" opens a public GDSC2 experiment
(``examples/published``). The repository holds its layout but no reading: the
user selects the official GDSC2 8.5 archive, which is checked by SHA-256 and
from which the experiment's wells are extracted into the local work folder
(``published_example.import_archive``). It never uses the synthetic
demonstration: without the frozen checkpoints its predictions read
"unavailable" and the measurements stay visible.

Uploads and session files stay under ``.data-cache/workspace`` (gitignored).
The server binds to loopback, refuses any other Host, and never makes an
outbound request. This is a research prototype: it describes assay response in
cell models and gives no treatment recommendation.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import secrets
import socketserver
import sys
import threading
import urllib.parse
from collections import OrderedDict, defaultdict
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import cell_state_view as csv_view  # noqa: E402
import compare_view  # noqa: E402
import cycle_view  # noqa: E402
import gene_response as gr_view  # noqa: E402
import literature_view as lit_view  # noqa: E402
import equation_benchmark as eb  # noqa: E402
import external_test as xt  # noqa: E402
import known_drug_bundle as kb  # noqa: E402
from intake_errors import IntakeError  # noqa: E402  (dependency-free; lets the server start NumPy-only)


class _LazyModule:
    """Defer a heavy import until first use, so the HTTP server starts with only the dependencies the
    requested feature needs. ``workspace_intake`` pulls DuckDB and RDKit (the experiment-intake tab); the
    tumour-vaccine researcher workflow needs neither, so importing it eagerly would force a researcher to
    install packages their workflow never touches. On first attribute access the real module is imported;
    if its dependencies are missing, a clear, catchable ``WorkspaceRefused`` names the install to run."""

    def __init__(self, name, needs):
        self._name, self._needs, self._mod = name, needs, None

    def __getattr__(self, attr):
        if self._mod is None:
            import importlib
            try:
                self._mod = importlib.import_module(self._name)
            except ImportError as error:
                raise WorkspaceRefused(
                    f"This feature needs the full workspace install ({self._needs}): {error}. "
                    f"Install it with: pip install -r requirements-workspace.txt") from error
        return getattr(self._mod, attr)


wi = _LazyModule("workspace_intake", "DuckDB and RDKit")  # noqa: E402  (experiment-intake tab only)
import helios_plan as hp  # noqa: E402
import helios_shortlist2 as h2  # noqa: E402
import helios_case as hcase  # noqa: E402
import helios_neo as hneo  # noqa: E402
import helios_biology as hbio  # noqa: E402
import helios_display_recognition as hdr  # noqa: E402
import helios_evidence as hev  # noqa: E402
import helios_review as hrev  # noqa: E402
import screen_case as sc  # noqa: E402
import vaccine_case as vcase  # noqa: E402
import sample_map as smap  # noqa: E402  (standard library only)


def _load_evidence2():
    """Evidence library 2 needs NumPy and the trained model file; say plainly what is missing."""
    try:
        import helios_evidence2 as he2
        he2._np()
    except ImportError as error:
        return None, f"Evidence library 2 needs NumPy ({error}). Install the workspace requirements."
    if not he2.MODEL_PATH.exists():
        return None, "Evidence library 2 has no trained model in this checkout: python src/helios_evidence2.py train"
    return he2, None


def _load_evidence2_retrieval():
    """Model-free surface of evidence library 2 (Part 7): structured literature retrieval and display.
    Unlike _load_evidence2, this does NOT need the trained decision model, so it works in a clean checkout.
    It still needs NumPy for the index."""
    try:
        import helios_evidence2 as he2
        he2._np()
    except ImportError as error:
        return None, f"Evidence library 2 needs NumPy ({error}). Install the workspace requirements."
    return he2, None

ROOT = Path(__file__).resolve().parents[1]
PAGE = Path(__file__).resolve().parent / "workspace.html"
REVIEW_PAGE = Path(__file__).resolve().parent / "review.html"
CASES_PAGE = Path(__file__).resolve().parent / "cases.html"
VACCINE_CASES_PAGE = Path(__file__).resolve().parent / "vaccine_cases.html"
WORK_DIR = ROOT / ".data-cache" / "workspace"
CHECKPOINT_ROOT = ROOT / ".data-cache" / "checkpoints"
FROZEN_VERSION = "qhl-hts002-equation-candidate-0.3.0-{equation}"
CANDIDATE_PATH = ROOT / "experiments" / "gdsc2-e2-scale-dev-1" / "candidate.json"
GDSC_IDENTITY = ROOT / "experiments" / "gdsc2-external-test-1" / "compound-identity.csv"
EXAMPLE_DIR = ROOT / "examples" / "workspace"
PUBLISHED_DIR = ROOT / "examples" / "published" / "gdsc2-talazoparib-sclc-1"
RULE_WORKSPACE, RULE_REGISTERED = "workspace", "gdsc2-registered"
MEASUREMENT_RULES = {
    RULE_WORKSPACE: ("Raw readouts are normalized as log2((value − blank) / (vehicle − blank)) with the median of the "
                     "same sample's vehicle wells and the median of the blank wells on the same plate; replicate "
                     "wells are averaged on the log2 scale."),
    RULE_REGISTERED: ("The source's own rule (Helios's registered GDSC2 rule): viability = (reading − mean of the "
                      "plate's blank wells) / (mean of the plate's DMSO wells − mean of its blank wells), at least "
                      "10 of each; log2 of that, floored at 2^−10; the median of a plate's wells, then the median "
                      "across plates."),
}
UNAVAILABLE_REASON = ("Research weights are not installed on this machine, so Helios makes no prediction here. The "
                      "synthetic demonstration model is never used in its place.")

E0, E1, E2, SCALED = "E0_dose_median", "E1_tissue", "E2_expression", "E2_scaled"
CHECKPOINT_MODELS = (E0, E1, E2)
MODELS = (E0, E1, E2, SCALED)
MODEL_LABELS = {E0: "E0 drug and dose", E1: "E1 tissue", E2: "E2 expression", SCALED: "Scaled E2"}
MODEL_FORMULAS = {
    E0: "m[drug, dose]: the training median at that dose; the same for every cell",
    E1: "m[drug, dose] + tissue term",
    E2: "m[drug, dose] + expression term",
    SCALED: "m_ref + lambda * (E2 - m_ref), where m_ref is the mean E2 prediction of the reference samples",
}
PREDICTED_UNIT = "log2 fold change in viability against vehicle (PRISM five-day pooled assay)"
MEASURED_UNIT = "log2(viability / vehicle) on the same plate"
SUPPORTED_DOMAIN = (
    "Cancer cell lines; compounds that have a fitted Helios model (exact structure or catalog match); "
    "concentrations within 1.10-fold of one the model was trained at; pretreatment expression as "
    "log2(TPM+1) with every gene the drug's model needs.")
SUPPORTED_SAMPLE_TYPE = "cell line"
MIN_REFERENCE_DONORS = 2
EVALUATED_MIN_MODELS = 10
EVALUATED_MIN_DONORS = 10
TRAINING_EXPOSURE_H = "120"
# E2 is withheld when its expression term (E2 - E0) is larger than this. The largest term seen for
# training or held-out DepMap cell lines is about 3 log2 units; an input that gives more than twice
# that is on a different scale from the data the model was fitted on.
MAX_EXPRESSION_TERM = 6.0
DEMO_NOTICE = "SYNTHETIC demonstration model: numbers are not predictions"
STRUCTURES_MISSING = ("the research weights are installed, but the public PRISM 19Q4 treatment table that matches "
                      "their compounds to structures is not on this machine (python src/prism_loader.py load), so no "
                      "structure can be matched to a model yet")
SYNTHETIC_EXAMPLE_NOTICE = ("SYNTHETIC EXAMPLE: every measurement, sample and expression value in this session was "
                            "generated by Helios to show the file formats; none comes from an experiment")
DEMO_SEED = 20261203
EXAMPLE_SEED = 1904
MAX_UPLOAD_BYTES = 64 * 1024 * 1024
MAX_ARCHIVE_BYTES = 256 * 1024 * 1024      # the official GDSC2 8.5 raw-data archive is 122,676,850 bytes
LOOPBACK_HOSTS = ("127.0.0.1", "localhost", "::1")
RECORD_FORMAT = "qhl-workspace-prediction-record/1"
SEAL_FORMAT = "qhl-workspace-seal/1"
STATE_FORMAT = "qhl-workspace-state/1"


class WorkspaceRefused(ValueError):
    """A request the workspace must not carry out (for example outcomes before the seal)."""


def sha256_file(path):
    return kb.sha256_file(path)


# ---------------------------------------------------------------------------
# Synthetic demonstration checkpoint (same format as the frozen ones; fitted to nothing)
# ---------------------------------------------------------------------------
DEMO_COMPOUNDS = (
    {"id": "QHL-DEMO-0001", "name": "Demo compound A (synthetic)", "smiles": "CCOC(=O)c1ccc(NC(=O)C2CC2)cc1"},
    {"id": "QHL-DEMO-0002", "name": "Demo compound B (synthetic)", "smiles": "O=C(Nc1ccccc1)C1CCN(Cc2ccncc2)CC1"},
)
DEMO_GENES = tuple(f"DEMOG{i:02d} ({9000000 + i})" for i in range(1, 13))
DEMO_LEVELS = ("Bowel", "Breast", "Lung", "Skin")
UNFAMILIAR_SMILES = "CC(C)(C)c1ccc(OCC(=O)N2CCC(n3ccnn3)CC2)c(F)c1"


def build_demo_checkpoints(root, seed=DEMO_SEED):
    """Write three tiny checkpoints with random weights. They are not fitted to any data."""
    root = Path(root)
    rng = np.random.default_rng(seed)
    concentrations = [10.0 / 4 ** k for k in range(8)]
    z_all = np.log10(concentrations)
    z_mu, z_sd = float(z_all.mean()), float(z_all.std())
    per_compound = []
    for index, compound in enumerate(DEMO_COMPOUNDS):
        genes = list(DEMO_GENES[index * 4:index * 4 + 8])
        per_compound.append({
            "prefix": f"c{index:04d}", "broad_id": compound["id"], "genes": genes,
            "dose_median": np.round(-2.2 * np.exp(-0.55 * np.arange(8)) + rng.normal(0, 0.03, 8), 6),
            "t_coef": np.round(rng.normal(0, 0.12, 2 * len(DEMO_LEVELS)), 6),
            "x_coef": np.round(rng.normal(0, 0.15, 16), 6),
            "x_mu": np.round(rng.uniform(2.5, 5.5, 8), 6), "x_sd": np.round(rng.uniform(0.8, 1.6, 8), 6),
        })
    t_mu = np.full(len(DEMO_LEVELS), 1.0 / len(DEMO_LEVELS))
    t_sd = np.sqrt(t_mu * (1.0 - t_mu))
    paths = {}
    for equation in CHECKPOINT_MODELS:
        path = root / f"qhl-workspace-SYNTHETIC-demo-1-{equation}"
        path.mkdir(parents=True, exist_ok=True)
        arrays, compounds = {}, []
        for item in per_compound:
            p = item["prefix"]
            arrays[f"{p}/dose_median"] = item["dose_median"]
            entry = {"broad_id": item["broad_id"], "prefix": p, "screened_gene_ids": [], "blocks": {},
                     "z_mu": z_mu, "z_sd": z_sd, "levels": list(DEMO_LEVELS)}
            if equation == E1:
                n = len(DEMO_LEVELS)
                entry["blocks"] = {"T": {"coef_index": list(range(n))}, "Tz": {"coef_index": list(range(n, 2 * n))}}
                arrays[f"{p}/coef"], arrays[f"{p}/col_mean"] = item["t_coef"], np.zeros(2 * n)
            if equation == E2:
                entry["screened_gene_ids"] = item["genes"]
                entry["blocks"] = {"X": {"coef_index": list(range(8)), "gene_positions": list(range(8))},
                                   "Xz": {"coef_index": list(range(8, 16)), "gene_positions": list(range(8))}}
                arrays[f"{p}/coef"], arrays[f"{p}/col_mean"] = item["x_coef"], np.zeros(16)
            if equation in (E1, E2):
                arrays[f"{p}/t_mu"], arrays[f"{p}/t_sd"] = t_mu, t_sd
                arrays[f"{p}/x_med"], arrays[f"{p}/x_mu"] = item["x_mu"], item["x_mu"]
                arrays[f"{p}/x_sd"] = item["x_sd"]
            compounds.append(entry)
        np.savez(path / "arrays.npz", **arrays)
        n_compounds = len(per_compound)
        np.savez(path / "reference_predictions.npz",
                 cells=np.array(["SYNTHETIC"]), broads=np.array([c["broad_id"] for c in per_compound]),
                 cell=np.zeros(n_compounds * 8, dtype=np.int32),
                 broad=np.repeat(np.arange(n_compounds, dtype=np.int32), 8),
                 conc=np.tile(np.array(concentrations), n_compounds),
                 code=np.tile(np.arange(8, dtype=np.int8), n_compounds),
                 prediction=np.concatenate([c["dose_median"] for c in per_compound]))
        manifest = {
            "checkpoint_format": eb.CHECKPOINT_FORMAT, "version": path.name,
            "status": "SYNTHETIC demonstration: random weights from a fixed seed, fitted to no data",
            "equation": equation,
            "equation_formula": {E0: "y = m[drug, dose]", E1: "y = m[drug, dose] + T(lineage) a + T(lineage) z b",
                                 E2: "y = m[drug, dose] + X w + (X z) v"}[equation],
            "seed": seed, "features": {"gene_ids": list(DEMO_GENES), "dose_unit": "uM", "dose_codes": "10/4**k uM"},
            "cells": {}, "compounds": compounds,
            "arrays_sha256": eb.file_sha256(path / "arrays.npz"),
            "reference_predictions_sha256": eb.file_sha256(path / "reference_predictions.npz"),
        }
        (path / "manifest.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")
        paths[equation] = path
    return paths


# ---------------------------------------------------------------------------
# The loaded models
# ---------------------------------------------------------------------------
class ModelSet:
    """Three saved checkpoints, the frozen scaled-E2 candidate and the identity of their compounds."""

    def __init__(self, kind, paths, identity):
        self.kind = kind  # "frozen" or "synthetic-demo"
        self.paths = {eq: Path(paths[eq]) for eq in CHECKPOINT_MODELS}
        self.manifests, self.compounds, self.doses = {}, {}, {}
        for eq, path in self.paths.items():
            manifest = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
            if manifest.get("checkpoint_format") != eb.CHECKPOINT_FORMAT or manifest.get("equation") != eq:
                raise ValueError(f"{path} is not a {eq} checkpoint")
            self.manifests[eq] = manifest
            self.compounds[eq] = {c["broad_id"]: c for c in manifest["compounds"]}
            self.doses[eq] = eb.checkpoint_dose_table(path, manifest)
        self.identity = identity
        self.structures_missing = bool(identity) and all(
            e.get("structure_status") == "treatment_table_absent" for e in identity.values())
        self.levels = sorted({lv for c in self.compounds[E1].values() for lv in c.get("levels", [])})
        self.shared_entrez = eb.shared_entrez_ids(self.manifests[E2]["features"]["gene_ids"])
        symbols = defaultdict(list)
        for header in self.manifests[E2]["features"]["gene_ids"]:
            symbol, entrez = eb.gene_identifier(header)
            if symbol and entrez:
                symbols[symbol].append(header)
        self.header_of_symbol = {s: hs[0] for s, hs in symbols.items() if len(hs) == 1}
        self.scaled = self._load_candidate()
        self._by_key = defaultdict(list)
        for compound_id, entry in identity.items():
            if entry.get("inchikey"):
                self._by_key[entry["inchikey"]].append(compound_id)

    def _load_candidate(self):
        if not CANDIDATE_PATH.exists():
            return None
        candidate = json.loads(CANDIDATE_PATH.read_text(encoding="utf-8"))
        note = None
        if self.kind != "frozen":
            note = ("The multiplier of the frozen candidate is applied to the SYNTHETIC demonstration model "
                    "only to show how scaled E2 is displayed.")
        return {"candidate_id": candidate["candidate_id"], "lambda": float(candidate["lambda"]),
                "candidate_sha256": candidate["candidate_sha256"], "status": candidate["status"],
                "base_model": candidate["base_model"], "formula": candidate["formula"], "note": note,
                "source": str(CANDIDATE_PATH.relative_to(ROOT))}

    @property
    def synthetic(self):
        return self.kind != "frozen"

    def checkpoint_id(self, model):
        if model == SCALED:
            base = self.manifests[E2]["version"]
            return f"{self.scaled['candidate_id']} on {base}" if self.scaled else base
        return self.manifests[model]["version"]

    def files(self):
        """Every checkpoint file with its SHA-256 (to show that a session changed none of them)."""
        out = {}
        for eq, path in self.paths.items():
            for name in ("manifest.json", "arrays.npz", "reference_predictions.npz"):
                out[f"{path.name}/{name}"] = sha256_file(path / name)
        return out

    def by_inchikey(self, key):
        return list(self._by_key.get(key, ())) if key else []

    def resolve_identifier(self, text):
        """``(compound ids, how)`` for a catalog identifier: Broad ID, exact name, or GDSC drug id."""
        query = str(text or "").strip()
        if not query:
            return [], None
        if query in self.identity:
            return [query], "catalog identifier (exact id)"
        folded = query.casefold()
        core = [c for c in self.identity if c.casefold().startswith(folded + "-")] if folded.startswith("brd-") else []
        if core:
            return sorted(core), "catalog identifier (Broad ID)"
        named = sorted(c for c, e in self.identity.items() if any(n.casefold() == folded for n in e.get("names", [])))
        if named:
            return named, "catalog identifier (exact compound name)"
        digits = folded.replace("gdsc", "").strip(" :#_-")
        if digits.isdigit() and (folded.startswith("gdsc") or folded.isdigit()):
            hits = sorted(c for c, e in self.identity.items() if digits in e.get("gdsc_drug_ids", []))
            if hits:
                return hits, "catalog identifier (GDSC drug id, structure-verified)"
        return [], None

    def support(self, compound_id):
        """Which models hold this compound and at which tested concentrations."""
        out = {}
        for eq in CHECKPOINT_MODELS:
            if compound_id in self.compounds[eq]:
                table = self.doses[eq].get(compound_id, {})
                out[eq] = {"checkpoint": self.checkpoint_id(eq),
                           "tested_concentrations_uM": [table[k] for k in sorted(table)],
                           "dose_codes": sorted(table)}
        if E2 in out and self.scaled:
            out[SCALED] = {"checkpoint": self.checkpoint_id(SCALED),
                           "tested_concentrations_uM": out[E2]["tested_concentrations_uM"],
                           "dose_codes": out[E2]["dose_codes"]}
        return out

    def required_genes(self, compound_id):
        entry = self.compounds[E2].get(compound_id)
        return list(entry["screened_gene_ids"]) if entry else []

    def describe(self):
        return {
            "kind": self.kind, "synthetic": self.synthetic,
            "notice": DEMO_NOTICE if self.synthetic else None,
            "label": ("SYNTHETIC demonstration checkpoint (random weights, fitted to no data)" if self.synthetic
                      else "Frozen Helios checkpoints fitted on PRISM HTS002 (329 donor groups)"),
            "checkpoints": [{"model": eq, "label": MODEL_LABELS[eq], "checkpoint": self.manifests[eq]["version"],
                             "formula": self.manifests[eq].get("equation_formula"),
                             "arrays_sha256": self.manifests[eq]["arrays_sha256"],
                             "n_compounds": len(self.compounds[eq])} for eq in CHECKPOINT_MODELS],
            "scaled_e2": self.scaled, "n_catalog_compounds": len(self.identity),
            "structures_missing": STRUCTURES_MISSING[0].upper() + STRUCTURES_MISSING[1:] + "."
            if self.structures_missing else None,
            "lineages": self.levels, "supported_domain": SUPPORTED_DOMAIN,
            "predicted_unit": PREDICTED_UNIT, "dose_tolerance_fold": eb.DOSE_MATCH_FACTOR,
            "training_assay": "PRISM Repurposing secondary screen (HTS002), five-day pooled viability",
        }


def frozen_paths(root=CHECKPOINT_ROOT):
    paths = {eq: Path(root) / FROZEN_VERSION.format(equation=eq) for eq in CHECKPOINT_MODELS}
    complete = all((p / name).exists() for p in paths.values()
                   for name in ("manifest.json", "arrays.npz", "reference_predictions.npz"))
    return paths if complete else None


def _gdsc_ids():
    out = defaultdict(list)
    if GDSC_IDENTITY.exists():
        for row in xt.read_table(GDSC_IDENTITY):
            if row.get("identity") == "verified" and row.get("prism_broad_id"):
                out[row["prism_broad_id"]].append(str(row["gdsc_drug_id"]))
    return out


def frozen_identity(paths, work_dir=WORK_DIR, treatments=xt.PRISM_TREATMENTS):
    """Names and parent InChIKeys of the checkpoint's compounds, from PRISM's own SMILES (local file, cached)."""
    manifest = json.loads((paths[E2] / "manifest.json").read_text(encoding="utf-8"))
    broads = [c["broad_id"] for c in manifest["compounds"]]
    cache = Path(work_dir) / f"identity-{manifest['arrays_sha256'][:16]}.json"
    if cache.exists():
        cached = json.loads(cache.read_text(encoding="utf-8"))
        stale = Path(treatments).exists() and cached and all(
            e.get("structure_status") == "treatment_table_absent" for e in cached.values())
        if not stale:  # an identity built before the treatment table arrived is rebuilt
            return cached
    gdsc = _gdsc_ids()
    if Path(treatments).exists():
        structures = xt.prism_structures(broads, treatments)
    else:
        structures = {b: {"names": [], "inchikey": None, "smiles": [], "status": "treatment_table_absent"}
                      for b in broads}
    identity = {b: {"names": s.get("names", []), "inchikey": s.get("inchikey"), "smiles": s.get("smiles", []),
                    "structure_status": s.get("status"), "gdsc_drug_ids": gdsc.get(b, [])}
                for b, s in structures.items()}
    if Path(treatments).exists():  # an identity without the table is not cached: it would outlive the table's arrival
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps(identity), encoding="utf-8")
    return identity


def demo_identity():
    out = {}
    for compound in DEMO_COMPOUNDS:
        parent = xt.parent_structure(compound["smiles"])
        out[compound["id"]] = {"names": [compound["name"]], "inchikey": parent["inchikey"],
                               "smiles": [compound["smiles"]], "structure_status": "resolved", "gdsc_drug_ids": []}
    return out


def load_models(prefer="auto", work_dir=WORK_DIR, checkpoint_root=CHECKPOINT_ROOT):
    """The frozen checkpoints when present (``auto``/``frozen``), otherwise the synthetic demonstration.

    The drug-response models resolve compound structures with RDKit. RDKit is not part of the
    documented minimal install for the vaccine-case pilot (numpy only), so when it is absent the
    drug-response models are reported unavailable and the server still starts: the ``/vaccine-cases``
    workflow needs no drug-response model. ``prefer="frozen"`` still raises, so the CLI drug-response
    commands fail loudly rather than silently degrade."""
    work_dir = Path(work_dir)
    paths = frozen_paths(checkpoint_root) if prefer in ("auto", "frozen") else None
    if paths:
        try:
            return ModelSet("frozen", paths, frozen_identity(paths, work_dir))
        except ModuleNotFoundError as exc:
            if prefer == "frozen":
                raise
            _warn_models_unavailable(exc)
            return UnavailableModels()
    if prefer == "frozen":
        raise WorkspaceRefused(f"The frozen checkpoints are not under {checkpoint_root}")
    demo_root = work_dir / "synthetic-demo-checkpoint"
    paths = {eq: demo_root / f"qhl-workspace-SYNTHETIC-demo-1-{eq}" for eq in CHECKPOINT_MODELS}
    try:
        for path in paths.values():
            eb.load_checkpoint(path)
    except (OSError, ValueError, KeyError):
        try:
            paths = build_demo_checkpoints(demo_root)
        except ModuleNotFoundError as exc:
            _warn_models_unavailable(exc)
            return UnavailableModels()
    try:
        return ModelSet("synthetic-demo", paths, demo_identity())
    except ModuleNotFoundError as exc:
        _warn_models_unavailable(exc)
        return UnavailableModels()


def _warn_models_unavailable(exc):
    """The drug-response models need an optional dependency (RDKit) that the minimal vaccine-pilot
    install omits. Say so once, on stderr, so the operator sees why Compare is unavailable."""
    missing = getattr(exc, "name", None) or str(exc)
    sys.stderr.write(
        f"[qhl] drug-response models unavailable: optional dependency {missing!r} is not installed. "
        "The vaccine-case workflow (/vaccine-cases) does not need it; the Compare tab does. "
        "Install the full workspace requirements (requirements-workspace.txt) to enable drug-response models.\n")
    sys.stderr.flush()


class UnavailableModels:
    """No checkpoint: every prediction is ``unavailable``. Used for real data when the frozen weights are absent."""

    kind = "unavailable"
    synthetic = False

    def __init__(self):
        self.paths, self.manifests, self.doses = {}, {}, {}
        self.compounds = {eq: {} for eq in CHECKPOINT_MODELS}
        self.identity, self.levels, self.shared_entrez, self.header_of_symbol = {}, [], set(), {}
        self.scaled = None

    def checkpoint_id(self, model):
        return None

    def files(self):
        return {}

    def by_inchikey(self, key):
        return []

    def resolve_identifier(self, text):
        return [], None

    def support(self, compound_id):
        return {}

    def required_genes(self, compound_id):
        return []

    def describe(self):
        return {"kind": self.kind, "synthetic": False, "notice": None,
                "label": "Research weights not installed: predictions unavailable", "checkpoints": [],
                "scaled_e2": None, "n_catalog_compounds": 0, "lineages": [], "supported_domain": SUPPORTED_DOMAIN,
                "predicted_unit": PREDICTED_UNIT, "dose_tolerance_fold": eb.DOSE_MATCH_FACTOR,
                "training_assay": "PRISM Repurposing secondary screen (HTS002), five-day pooled viability"}


# ---------------------------------------------------------------------------
# One experiment
# ---------------------------------------------------------------------------
REASONS = {
    "unknown_compound": "the checkpoint has no model for this compound",
    "concentration_not_a_number": "the concentration is not a number",
    "concentration_not_positive": "the concentration is not above zero",
    "compound_has_no_tested_dose": "the model has no tested concentration for this compound",
    "dose_code_without_training_rows": "the model has no training rows at this concentration",
    "missing_lineage": "the sample has no tissue, which the tissue model needs",
    "missing_expression": "there is no pretreatment expression row for this sample",
}


def explain(problem):
    """A sentence for a refusal code of ``predict_requests``."""
    code, _, detail = str(problem).partition(":")
    if code == "off_grid":
        return ("the concentration is not within "
                f"{eb.DOSE_MATCH_FACTOR:.2f}-fold of one the model was trained at ({detail.replace('_', ' ')}); "
                "predictions are not interpolated between doses")
    if code == "ambiguous_dose":
        return f"the concentration is within tolerance of two tested concentrations ({detail.replace('_', ' ')})"
    if code == "unit_not_accepted":
        return f"the unit '{detail}' is not one of {', '.join(sorted(set(eb.UNITS_TO_MICROMOLAR)))}"
    return REASONS.get(code, code.replace("_", " "))


class Session:
    """The uploads of one experiment and everything derived from them. Never writes to a checkpoint."""

    def __init__(self, models, directory, blinded=True):
        self.models = models
        self.directory = Path(directory)
        (self.directory / "uploads").mkdir(parents=True, exist_ok=True)
        self.blinded = bool(blinded)
        self.gene_key = "entrez"
        self.drugs = OrderedDict()          # label -> record
        self.samples = None                 # {"file":…, "rows": [...]}
        self.expression = None              # parse_expression result + "file"
        self.plate = None                   # {"file":…, "plates": [...]}
        self.outcomes = None                # {"file":…, "rows": [...]}
        self.seal = None
        self.sealed_inputs = None
        self.acceptance = None
        self.log = []
        self._cache = None
        self._counter = 0
        self.measurement_rule = RULE_WORKSPACE
        self.published = None               # the published-experiment record, when one is loaded
        self.published_receipt = None       # the local import receipt, once the archive has been imported
        self.published_work_dir = None
        self._published_view = None
        self.example = None                 # {"kind": "synthetic", ...} once the synthetic example is loaded
        self._note(f"Session started. Models: {models.describe()['label']}.")

    # -- bookkeeping ---------------------------------------------------------
    def _note(self, text):
        self.log.append({"utc": kb.utc_now(), "event": text})

    def _store(self, data, name):
        self._counter += 1
        safe = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in Path(str(name)).name)[:120] or "upload"
        path = self.directory / "uploads" / f"{self._counter:03d}-{safe}"
        path.write_bytes(data)
        return path

    def _file(self, path, name):
        return {"name": name, "sha256": sha256_file(path), "bytes": Path(path).stat().st_size,
                "stored": str(path)}

    def _changing_inputs(self):
        if self.outcomes is not None:
            raise WorkspaceRefused("Outcomes are loaded, so the inputs of this session are locked. "
                                   "Start a new session to change them.")
        self._cache = None

    def inputs_digest(self):
        parts = {"models": self.models.files() if self.models else {}, "gene_key": self.gene_key,
                 "drugs": [[d["label"], d["file"]["sha256"] if d.get("file") else d.get("identifier")]
                           for d in self.drugs.values()],
                 "samples": self.samples["file"]["sha256"] if self.samples else None,
                 "expression": self.expression["file"]["sha256"] if self.expression else None,
                 "plate": self.plate["file"]["sha256"] if self.plate else None}
        return kb.sha256_bytes(kb.canonical_json(parts).encode("utf-8"))

    # -- drug ----------------------------------------------------------------
    def _drug_record(self, label, structure, matches, how):
        if self.models.kind == "unavailable" and structure and structure.get("readable"):
            status = "weights_unavailable"
        elif getattr(self.models, "structures_missing", False) and structure and structure.get("readable") \
                and not matches:
            status = "structures_unavailable"
        elif matches and len(matches) == 1:
            status = "matched"
        elif matches:
            status = "ambiguous"
        elif structure and structure.get("readable"):
            status = "no_model"
        else:
            status = "unreadable"
        return {"label": label, "structure": structure, "matches": matches, "match_kind": how, "status": status,
                "catalog": [{"compound_id": m, "names": self.models.identity[m].get("names", []),
                             "parent_inchikey": self.models.identity[m].get("inchikey"),
                             "support": self.models.support(m)} for m in matches]}

    def add_drug_file(self, data, name):
        self._changing_inputs()
        path = self._store(data, name)
        parsed = wi.parse_drug_file(path, name)
        structure = parsed["structure"] or {"readable": False, "svg": None, "parent_inchikey": None}
        several = parsed["n_compounds"] > 1   # shown for inspection; never matched to a model
        matches = [] if several else self.models.by_inchikey(structure.get("parent_inchikey"))
        record = self._drug_record(parsed["label"], structure, matches,
                                   "exact structure (parent InChIKey equality)" if matches else None)
        if several:
            record["status"] = "several_compounds"
        record.update(kind="file", source=name, format=parsed["format"], text=parsed["text"],
                      truncated=parsed["truncated"], problem=parsed["problem"], file=self._file(path, name),
                      aliases=sorted({parsed["label"], Path(name).stem}))
        self.drugs[record["label"]] = record
        self._note(f"Drug file {name} read as {parsed['format']}: {record['status'].replace('_', ' ')}.")
        return record

    def add_drug_identifier(self, text):
        self._changing_inputs()
        query = str(text or "").strip()
        if not query:
            raise WorkspaceRefused("Type a catalog identifier first")
        record = self._identifier_record(query)
        self.drugs[record["label"]] = record
        self._note(f"Catalog identifier '{query}': {record['status'].replace('_', ' ')}.")
        return record

    def _identifier_record(self, query):
        matches, how = self.models.resolve_identifier(query)
        structure = None
        if len(matches) == 1 and self.models.identity[matches[0]].get("smiles"):
            structure = wi.describe_structure(smiles=self.models.identity[matches[0]]["smiles"][0])
        record = self._drug_record(query, structure, matches, how)
        if not matches:
            record["status"] = "not_in_catalog"
        record.update(kind="identifier", identifier=query, source="typed catalog identifier", format="identifier",
                      text=query, truncated=False, problem=None, file=None, aliases=[query])
        return record

    # -- samples and expression ---------------------------------------------
    def set_samples(self, data, name):
        self._changing_inputs()
        path = self._store(data, name)
        rows = wi.parse_samples(path)
        self.samples = {"file": self._file(path, name), "rows": rows}
        self._note(f"Sample metadata {name}: {len(rows)} samples.")
        if self.expression and self.expression.get("kind") == "expression":
            self._reparse_expression()

    def _reparse_expression(self):
        file = self.expression["file"]
        codes = [r["sample_code"] for r in self.samples["rows"]] if self.samples else ()
        self.expression = {**wi.parse_expression(file["stored"], file["name"], codes), "file": file}

    def set_expression(self, data, name):
        self._changing_inputs()
        path = self._store(data, name)
        codes = [r["sample_code"] for r in self.samples["rows"]] if self.samples else ()
        parsed = wi.parse_expression(path, name, codes)
        self.expression = {**parsed, "file": self._file(path, name)}
        if parsed["kind"] == "dna":
            self._note(f"{name} is a DNA variant file ({parsed['format']}): kept, not used for prediction.")
        else:
            self._note(f"Expression {name}: {parsed['n_samples']} samples, {parsed['n_genes']} genes, "
                       f"{parsed['orientation']}.")

    def set_gene_key(self, key):
        if key not in ("entrez", "symbol"):
            raise WorkspaceRefused("gene_key must be 'entrez' or 'symbol'")
        if key != self.gene_key:
            self._changing_inputs()
            self.gene_key = key
            self._note(f"Genes are matched by {'exact symbol' if key == 'symbol' else 'Entrez id'}.")

    # -- plate, seal and outcomes -------------------------------------------
    def set_plate(self, data, name):
        self._changing_inputs()
        path = self._store(data, name)
        plates = wi.parse_plate_map(path)
        self.plate = {"file": self._file(path, name), "plates": plates}
        self._note(f"Plate map {name}: {len(plates)} plate(s), "
                   f"{sum(len(p['wells']) for p in plates)} wells.")

    def set_mode(self, blinded):
        if self.outcomes is not None:
            raise WorkspaceRefused("Outcomes are loaded; the mode of this session can no longer change.")
        self.blinded = bool(blinded)
        self._note("Blinded mode on: outcomes are refused until predictions are sealed." if self.blinded
                   else "Blinded mode off: outcomes can be loaded without a seal.")

    def seal_predictions(self):
        """Write the prediction record and its receipt. Refused once outcomes are loaded."""
        if self.outcomes is not None:
            raise WorkspaceRefused("Outcomes are already loaded: predictions cannot be sealed after the fact.")
        if self.plate is None:
            raise WorkspaceRefused("Load a plate map first: there is nothing to seal.")
        computed = self.compute()
        rows = prediction_rows(computed)
        payload = kb.canonical_json(rows).encode("utf-8")
        (self.directory / "sealed_predictions.json").write_bytes(payload)
        body = {
            "record_format": RECORD_FORMAT, "created_utc": kb.utc_now(), "scoring_protocol": None,
            "models": {"kind": self.models.kind, "checkpoints": {eq: self.models.checkpoint_id(eq) for eq in MODELS},
                       "files": self.models.files(), "scaled_e2": self.models.scaled},
            "inputs": {"digest": self.inputs_digest(), "gene_key": self.gene_key,
                       "drugs": [{"label": d["label"], "sha256": d["file"]["sha256"] if d.get("file") else None,
                                  "identifier": d.get("identifier")} for d in self.drugs.values()],
                       "samples": self.samples["file"]["sha256"] if self.samples else None,
                       "expression": self.expression["file"]["sha256"] if self.expression else None,
                       "plate": self.plate["file"]["sha256"]},
            "outputs": {"predictions": {"file": "sealed_predictions.json", "sha256": kb.sha256_bytes(payload),
                                        "n_rows": len(rows),
                                        "n_predicted": sum(1 for r in rows if r["status"] == "predicted")}},
        }
        record = {**body, "record_sha256": kb.sha256_bytes(kb.canonical_json(body).encode("utf-8"))}
        record_path = self.directory / "prediction_record.json"
        record_path.write_text(json.dumps(record, indent=1), encoding="utf-8")
        receipt = kb.make_receipt(record_path)
        receipt["kept_by"] = "this workspace session"
        self.seal = {"seal_format": SEAL_FORMAT, "prediction_record_sha256": record["record_sha256"],
                     "predictions_sha256": body["outputs"]["predictions"]["sha256"],
                     "created_utc": record["created_utc"], "acknowledged_utc": receipt["acknowledged_utc"],
                     "n_rows": len(rows), "n_predicted": body["outputs"]["predictions"]["n_predicted"],
                     "checkpoints": body["models"]["checkpoints"], "record": str(record_path),
                     "receipt": receipt}
        (self.directory / "seal_receipt.json").write_text(json.dumps(self.seal, indent=1), encoding="utf-8")
        self.sealed_inputs = self.inputs_digest()
        self._note(f"Predictions sealed: record {record['record_sha256'][:16]}… at {record['created_utc']}.")
        return self.seal

    def set_outcomes(self, data, name):
        if self.outcomes is not None:
            raise WorkspaceRefused("Outcomes are already loaded. Start a new session to load other outcomes.")
        if self.plate is None:
            raise WorkspaceRefused("Load the plate map before the outcomes: wells are matched by plate and well.")
        sealed = self.seal is not None and self.sealed_inputs == self.inputs_digest()
        if self.blinded and self.seal is None:
            raise WorkspaceRefused("Blinded mode: seal the predictions before loading outcomes.")
        if self.blinded and not sealed:
            raise WorkspaceRefused("The inputs changed after the predictions were sealed. Seal again before "
                                   "loading outcomes.")
        if sealed:
            record, digest = kb.read_record(self.directory / "prediction_record.json")
            if digest != self.seal["prediction_record_sha256"]:
                raise WorkspaceRefused("The sealed prediction record on disk is not the one that was sealed.")
        path = self._store(data, name)
        rows = wi.parse_outcomes(path)
        self.outcomes = {"file": self._file(path, name), "rows": rows}
        self.acceptance = {"outcomes_sha256": self.outcomes["file"]["sha256"], "accepted_utc": kb.utc_now(),
                           "sealed_before_outcomes": bool(sealed),
                           "prediction_record_sha256": self.seal["prediction_record_sha256"] if sealed else None}
        (self.directory / "outcomes_acceptance.json").write_text(json.dumps(self.acceptance, indent=1),
                                                                 encoding="utf-8")
        if self._cache is not None:      # measurements are attached; no prediction is computed again
            self._measure(self._cache["conditions"])
        self._note(f"Outcomes {name}: {len(rows)} measurements. "
                   + ("Predictions were sealed first." if sealed else "No seal: this session is not blinded."))

    # -- everything derived ---------------------------------------------------
    def _plate_compound(self, name):
        folded = name.casefold()
        for record in self.drugs.values():
            if any(a.casefold() == folded for a in record.get("aliases", [record["label"]])):
                return record
        matches, _how = self.models.resolve_identifier(name)
        if matches:
            record = self._identifier_record(name)
            record["source"] = "identifier written in the plate map"
            return record
        return {"label": name, "status": "not_provided", "matches": [], "match_kind": None, "structure": None,
                "catalog": [], "kind": "plate", "source": "named in the plate map only"}

    def _frame(self):
        """``ExpressionFrame`` of the uploaded table; with ``gene_key='symbol'`` exact symbols become headers."""
        if not self.expression or self.expression.get("kind") != "expression":
            return eb.ExpressionFrame([], {}), [], 0
        headers = list(self.expression["gene_headers"])
        renamed = 0
        if self.gene_key == "symbol":
            for i, header in enumerate(headers):
                if wi.gene_id_format(header) == "symbol" and header in self.models.header_of_symbol:
                    headers[i] = self.models.header_of_symbol[header]
                    renamed += 1
        usable, seen = [], set()
        for i, header in enumerate(headers):          # a repeated identifier is dropped, never guessed
            key = eb.gene_identifier(header)
            if key[1] is not None and key in seen:
                continue
            seen.add(key)
            usable.append(i)
        matrix = self.expression["matrix"][:, usable]
        rows = {s: matrix[i] for i, s in enumerate(self.expression["samples"])}
        headers = [headers[i] for i in usable]
        return eb.ExpressionFrame(headers, rows), headers, renamed

    def _coverage(self, frame, compound_id):
        required = self.models.required_genes(compound_id)
        missing = [g for g in required if frame.positions([g], self.models.shared_entrez) is None]
        return {"compound_id": compound_id, "checkpoint": self.models.checkpoint_id(E2), "n_required": len(required),
                "n_found": len(required) - len(missing), "missing": missing}

    def compute(self):
        """Predictions, withheld reasons, reference sets and normalized measurements for the current inputs."""
        if self._cache is not None:
            return self._cache
        models = self.models
        samples = {r["sample_code"]: r for r in (self.samples["rows"] if self.samples else [])}
        frame, _headers, renamed = self._frame()
        detected = (self.expression or {}).get("normalization_detected") if self.expression and \
            self.expression.get("kind") == "expression" else None
        compounds, conditions = OrderedDict(), OrderedDict()
        wells_of = defaultdict(list)
        for plate in (self.plate["plates"] if self.plate else []):
            for well in plate["wells"]:
                if well["control"] != "" or not well["sample"] or not well["compound"]:
                    continue
                name = well["compound"]
                if name not in compounds:
                    compounds[name] = self._plate_compound(name)
                dose = repr(well["concentration_uM"]) if well["concentration_uM"] is not None \
                    else f"{well['concentration']} {well['unit']}"
                key = (well["sample"], name, dose, well["exposure_h"] or well["exposure_as_uploaded"])
                if key not in conditions:
                    conditions[key] = {
                        "condition_id": "|".join(str(k) for k in key), "sample": well["sample"], "compound": name,
                        "concentration": well["concentration"], "unit": well["unit"],
                        "concentration_uM": well["concentration_uM"], "exposure_h": well["exposure_h"],
                        "group_id": "|".join(str(k) for k in key[1:])}
                wells_of[key].append((well["plate"], well["well"]))
        lineage_lookup = {lv.casefold(): lv for lv in models.levels}
        lineage_of = {code: lineage_lookup.get(meta["tissue"].casefold(), meta["tissue"])
                      for code, meta in samples.items() if meta["tissue"]}
        coverage = {}
        for record in compounds.values():
            for compound_id in record["matches"]:
                if compound_id not in coverage:
                    coverage[compound_id] = self._coverage(frame, compound_id)

        def normalization_problem(meta):
            declared = meta.get("normalization_declared")
            if declared and declared != wi.NORMALIZATION_REQUIRED:
                return (f"the metadata declares the expression as {declared}; the model needs "
                        f"{wi.NORMALIZATION_REQUIRED} and nothing is transformed for you")
            if detected and not detected["compatible"]:
                return f"the expression values do not look like {wi.NORMALIZATION_REQUIRED}: {detected['summary']}"
            return None

        requests = {eq: [] for eq in CHECKPOINT_MODELS}
        owners = {eq: [] for eq in CHECKPOINT_MODELS}
        for key, condition in conditions.items():
            record, meta = compounds[condition["compound"]], samples.get(condition["sample"])
            condition.update(wells=wells_of[key], sample_type=meta["sample_type"] if meta else None,
                             sample_type_as_uploaded=meta["sample_type_as_uploaded"] if meta else None,
                             tissue=meta["tissue"] if meta else None, donor_code=meta["donor_code"] if meta else None,
                             compound_id=record["matches"][0] if len(record["matches"]) == 1 else None,
                             compound_status=record["status"], dose_code=None, tested_concentration_uM=None,
                             predicted={}, measured=None)
            if models.kind == "unavailable":
                for eq in CHECKPOINT_MODELS:
                    condition["predicted"][eq] = self._unavailable(eq)
                continue
            general = None
            if record["status"] == "ambiguous":
                general = ("no_single_model", f"the structure matches {len(record['matches'])} catalog entries "
                           f"({', '.join(record['matches'])}); name one of them in the plate map")
            elif record["status"] == "several_compounds":
                general = ("no_single_structure", "the uploaded file holds several compounds, so the well does not "
                           "map to one structure; upload one compound per file")
            elif record["status"] == "structures_unavailable":
                general = ("structures_unavailable", STRUCTURES_MISSING)
            elif record["status"] != "matched":
                general = ("no_model", "no Helios model for this structure: each drug has its own coefficients, so "
                           "nothing here predicts an unseen molecule" if record.get("structure")
                           else "no Helios model: this compound name has no uploaded structure and is not a catalog "
                                "identifier of the loaded checkpoint")
            elif meta is None:
                general = ("unknown_sample", "the sample is not in the sample metadata file")
            elif meta["sample_type"] != SUPPORTED_SAMPLE_TYPE:
                shown = meta["sample_type"] or f"'{meta['sample_type_as_uploaded']}'"
                general = ("unsupported_sample_type",
                           f"the models were fitted on cancer cell lines only and have no evidence for {shown} "
                           "samples; the upload and any measurement are shown, a research prediction is not")
            for eq in CHECKPOINT_MODELS:
                reason = general
                if reason is None and eq == E2:
                    problem = normalization_problem(meta)
                    if self.expression and self.expression.get("kind") == "dna":
                        reason = ("dna_only", "only a DNA variant file was uploaded; the expression model needs "
                                  "measured pretreatment RNA")
                    elif problem:
                        reason = ("normalization", problem)
                if reason is not None:
                    condition["predicted"][eq] = self._withheld(eq, *reason)
                    continue
                requests[eq].append({"cell_id": condition["sample"], "compound_id": condition["compound_id"],
                                     "concentration": condition["concentration"], "unit": condition["unit"]})
                owners[eq].append(key)
        for eq in CHECKPOINT_MODELS:
            if not requests[eq]:
                continue
            answers = eb.predict_requests(models.paths[eq], requests[eq], frame, lineage_of)
            for key, answer in zip(owners[eq], answers):
                condition = conditions[key]
                if answer["problem"]:
                    code = answer["problem"].split(":")[0]
                    text = explain(answer["problem"])
                    if code == "missing_genes":
                        cover = coverage[condition["compound_id"]]
                        shown = ", ".join(cover["missing"][:12]) + (" …" if len(cover["missing"]) > 12 else "")
                        text = (f"{len(cover['missing'])} of the {cover['n_required']} genes this drug's model "
                                f"needs are missing from the expression file ({shown}); the model is not run on "
                                "a partial gene set")
                    condition["predicted"][eq] = self._withheld(eq, code, text)
                    continue
                flags = []
                if eq == E1 and answer["lineage_seen"] is False:
                    flags.append(f"tissue '{condition['tissue']}' was not in training: the tissue term is zero, "
                                 "so this equals E0")
                if eq == E2:
                    meta = samples[condition["sample"]]
                    if not meta.get("normalization_declared"):
                        flags.append("normalization not declared in the metadata; the values are in the range of "
                                     "log2(TPM+1)")
                    if self.gene_key == "symbol" and renamed:
                        flags.append("genes matched by exact symbol against the checkpoint's gene table")
                if condition["exposure_h"] not in (TRAINING_EXPOSURE_H, None) and condition["exposure_h"] != "unknown":
                    flags.append(f"exposure {condition['exposure_h']} h differs from the training assay "
                                 f"({TRAINING_EXPOSURE_H} h)")
                condition["dose_code"] = answer["dose_code"]
                condition["tested_concentration_uM"] = answer["tested_concentration_uM"]
                condition["predicted"][eq] = {"status": "predicted", "value": float(answer["prediction"]),
                                              "checkpoint": models.checkpoint_id(eq), "unit": PREDICTED_UNIT,
                                              "label": "predicted", "flags": flags}
        for condition in conditions.values():
            e0, e2 = condition["predicted"].get(E0, {}), condition["predicted"].get(E2, {})
            if e0.get("status") == e2.get("status") == "predicted" \
                    and abs(e2["value"] - e0["value"]) > MAX_EXPRESSION_TERM:
                condition["predicted"][E2] = self._withheld(
                    E2, "outside_training_range",
                    f"the expression term of this prediction is {e2['value'] - e0['value']:+.1f} log2 units, "
                    f"beyond the {MAX_EXPRESSION_TERM:.0f} log2 units that bound what the model produced for "
                    "cell lines; the expression values are on a different scale from the training data "
                    "(check the normalization and the gene identifiers)")
        groups = self._scaled_and_groups(conditions, samples)
        self._measure(list(conditions.values()))
        self._cache = {"conditions": list(conditions.values()), "groups": groups,
                       "compounds": list(compounds.values()), "coverage": list(coverage.values()),
                       "symbols_renamed": renamed}
        return self._cache

    def _unavailable(self, model):
        return {"status": "unavailable", "reason_code": "weights_not_installed", "reason": UNAVAILABLE_REASON,
                "checkpoint": None, "supported_domain": SUPPORTED_DOMAIN, "label": "unavailable"}

    def _withheld(self, model, code, text):
        return {"status": "withheld", "reason_code": code, "reason": text[0].upper() + text[1:] + ".",
                "checkpoint": self.models.checkpoint_id(model), "supported_domain": SUPPORTED_DOMAIN,
                "label": "withheld"}

    def _scaled_and_groups(self, conditions, samples):
        by_group = OrderedDict()
        for condition in conditions.values():
            by_group.setdefault(condition["group_id"], []).append(condition)
        scaled, groups = self.models.scaled, []
        for group_id, members in by_group.items():
            reference = [c for c in members if c["predicted"].get(E2, {}).get("status") == "predicted"]
            donors = sorted({c["donor_code"] for c in reference if c["donor_code"]})
            mean = float(np.mean([c["predicted"][E2]["value"] for c in reference])) if reference else None
            usable = scaled is not None and len(donors) >= MIN_REFERENCE_DONORS
            in_domain = len(reference) >= EVALUATED_MIN_MODELS and len(donors) >= EVALUATED_MIN_DONORS
            caution = None
            if usable and not in_domain:
                caution = (f"The reference has {len(reference)} cell models from {len(donors)} donors. Scaled E2 "
                           f"was evaluated with at least {EVALUATED_MIN_MODELS} cell models from "
                           f"{EVALUATED_MIN_DONORS} donors per drug and dose, so this value is outside the "
                           "evaluated domain.")
            for condition in members:
                e2 = condition["predicted"].get(E2, {})
                if self.models.kind == "unavailable":
                    out = self._unavailable(SCALED)
                elif scaled is None:
                    out = self._withheld(SCALED, "no_candidate", "the frozen scaled-E2 candidate file is absent")
                elif e2.get("status") != "predicted":
                    why = (e2.get("reason") or "No E2 prediction.").rstrip(".")
                    text = ("scaled E2 rescales an E2 prediction, and E2 is withheld for this sample: "
                            + why[0].lower() + why[1:])
                    if condition["sample_type"] and condition["sample_type"] != SUPPORTED_SAMPLE_TYPE:
                        text += (". There is also no compatible reference: scaled E2 is centred on the mean E2 "
                                 "prediction of comparable samples at the same drug and dose, and cell lines "
                                 f"are not a reference for a {condition['sample_type']} sample")
                    out = self._withheld(SCALED, "no_e2", text)
                elif not usable:
                    out = self._withheld(
                        SCALED, "lone_sample",
                        "scaled E2 centres each prediction on the mean E2 prediction of the samples at the same "
                        f"drug and dose. The E2 predictions here come from {len(donors)} donor, so this sample "
                        "would be centred on itself and its cell effect would be zero by construction. That zero "
                        "is not a predicted response and is not shown. Add comparable samples from other donors")
                else:
                    value = mean + scaled["lambda"] * (e2["value"] - mean)
                    out = {"status": "predicted", "value": float(value),
                           "checkpoint": self.models.checkpoint_id(SCALED), "unit": PREDICTED_UNIT, "label": "predicted",
                           "flags": list(e2.get("flags", [])) + ([caution] if caution else []),
                           "in_evaluated_domain": in_domain}
                condition["predicted"][SCALED] = out
            first = members[0]
            groups.append({
                "group_id": group_id, "compound": first["compound"], "compound_id": first["compound_id"],
                "concentration": first["concentration"], "unit": first["unit"],
                "concentration_uM": first["concentration_uM"], "exposure_h": first["exposure_h"],
                "members": [c["condition_id"] for c in members],
                "scaled_reference": {
                    "samples": [{"sample": c["sample"], "donor_code": c["donor_code"],
                                 "E2": c["predicted"][E2]["value"]} for c in reference],
                    "n_cell_models": len(reference), "n_donors": len(donors), "mean_E2": mean,
                    "lambda": scaled["lambda"] if scaled else None, "usable": bool(usable),
                    "in_evaluated_domain": bool(usable and in_domain), "caution": caution,
                    "rule": (f"m_ref is the mean E2 prediction over these samples. At least "
                             f"{MIN_REFERENCE_DONORS} donors are needed; fewer than {EVALUATED_MIN_MODELS} cell "
                             f"models from {EVALUATED_MIN_DONORS} donors is outside the evaluated domain.")}})
        return groups

    def _measure(self, conditions):
        """Attach measurements. Viability is normalized to the same plate's vehicle wells; nothing else is compared."""
        if self.outcomes is None or self.plate is None:
            return
        if self.measurement_rule == RULE_REGISTERED:
            return self._measure_registered(conditions)
        by_well = defaultdict(list)
        for row in self.outcomes["rows"]:
            by_well[(row["plate"], row["well"])].append(row)
        wells = {(w["plate"], w["well"]): w for p in self.plate["plates"] for w in p["wells"]}

        def raw_values(keys, unit):
            return [m["value"] for k in keys for m in by_well.get(k, ())
                    if m["readout"] == "viability" and m["unit_kind"] == "raw" and m["value"] is not None
                    and m["unit"].casefold() == unit.casefold()]

        def log2_of(well_key, measurement):
            value, kind = measurement["value"], measurement["unit_kind"]
            if value is None:
                return None, "the value is not a number"
            if kind == "log2_fold_change":
                return value, "taken as uploaded"
            if kind == "fraction_of_vehicle":
                return (math.log2(value), "log2(value)") if value > 0 else (None, "not above zero")
            if kind == "percent_of_vehicle":
                return (math.log2(value / 100.0), "log2(value / 100)") if value > 0 else (None, "not above zero")
            if kind != "raw":
                return None, f"unit '{measurement['unit']}' is not one the workspace can put on the log2 scale"
            well = wells.get(well_key)
            if well is None:
                return None, "the well is not in the plate map"
            vehicle_keys = [k for k, w in wells.items() if w["plate"] == well["plate"]
                            and w["control"] == "vehicle" and w["sample"] == well["sample"]]
            blank_keys = [k for k, w in wells.items() if w["plate"] == well["plate"] and w["control"] == "blank"]
            vehicle = raw_values(vehicle_keys, measurement["unit"])
            if not vehicle:
                return None, "no measured vehicle well for this sample on this plate"
            blank = raw_values(blank_keys, measurement["unit"])
            background = float(np.median(blank)) if blank else 0.0
            top, bottom = value - background, float(np.median(vehicle)) - background
            if top <= 0 or bottom <= 0:
                return None, "signal at or below the blank wells"
            return math.log2(top / bottom), (f"log2((value - blank) / (vehicle - blank)); vehicle median of "
                                             f"{len(vehicle)} well(s), blank median of {len(blank)} well(s)")

        self._well_measurements = {}
        for key, rows in by_well.items():
            shown = []
            for m in rows:
                entry = {"readout": m["readout"], "readout_as_uploaded": m["readout_as_uploaded"],
                         "value": m["value"], "value_as_uploaded": m["value_as_uploaded"], "unit": m["unit"],
                         "label": "measured", "source": self.outcomes["file"]["name"]}
                if m["readout"] == "viability":
                    entry["log2_vs_vehicle"], entry["method"] = log2_of(key, m)
                shown.append(entry)
            self._well_measurements[key] = shown
        for condition in conditions:
            values, methods, units, others = [], set(), set(), defaultdict(list)
            for well_key in condition["wells"]:
                for entry in self._well_measurements.get(tuple(well_key), ()):
                    if entry["readout"] == "viability":
                        units.add(entry["unit"])
                        if entry["log2_vs_vehicle"] is not None:
                            values.append(entry["log2_vs_vehicle"])
                            methods.add(entry["method"])
                        else:
                            methods.add("not on the log2 scale: " + entry["method"])
                    elif entry["value"] is not None:
                        others[(entry["readout"], entry["readout_as_uploaded"], entry["unit"])].append(entry["value"])
            condition["measured"] = {
                "label": "measured", "source": self.outcomes["file"]["name"],
                "viability": ({"value": float(np.mean(values)), "n_wells": len(values), "unit": MEASURED_UNIT,
                               "unit_as_uploaded": sorted(units), "method": sorted(methods),
                               "summary": "mean of the replicate wells on the log2 scale"} if values else None),
                "viability_note": None if values else (sorted(methods)[0] if methods else "no viability measurement"),
                "other_readouts": [{"readout": k[0], "readout_as_uploaded": k[1], "unit": k[2],
                                    "mean": float(np.mean(v)), "n_wells": len(v),
                                    "note": "a different measurement from viability: shown, never compared with "
                                            "a viability prediction"} for k, v in sorted(others.items())]}

    def _measure_registered(self, conditions, min_wells=10, floor_log2=-10):
        """The GDSC2 rule registered for external test 1: plate means of DMSO and blank wells, median of medians."""
        raw = {(m["plate"], m["well"]): m for m in self.outcomes["rows"]
               if m["readout"] == "viability" and m["unit_kind"] == "raw"}
        wells = {(w["plate"], w["well"]): w for p in self.plate["plates"] for w in p["wells"]}
        controls = {}
        for plate in self.plate["plates"]:
            blank = [raw[k]["value"] for k, w in wells.items() if w["plate"] == plate["plate"]
                     and w["control"] == "blank" and k in raw and raw[k]["value"] is not None]
            for sample in {w["sample"] for w in plate["wells"] if w["control"] == "vehicle"}:
                vehicle = [raw[k]["value"] for k, w in wells.items() if w["plate"] == plate["plate"]
                           and w["control"] == "vehicle" and w["sample"] == sample and k in raw
                           and raw[k]["value"] is not None]
                entry = {"plate": plate["plate"], "sample": sample, "n_vehicle": len(vehicle), "n_blank": len(blank),
                         "vehicle_mean": float(np.mean(vehicle)) if vehicle else None,
                         "blank_mean": float(np.mean(blank)) if blank else None, "problem": None}
                if len(vehicle) < min_wells or len(blank) < min_wells:
                    entry["problem"] = f"fewer than {min_wells} DMSO or blank wells on the plate"
                elif not entry["vehicle_mean"] > entry["blank_mean"]:
                    entry["problem"] = "the DMSO mean is not above the blank mean"
                controls[(plate["plate"], sample)] = entry

        def normalized(key, m):
            well = wells.get(key)
            if m["value"] is None:
                return None, None, "the value is not a number"
            if m["unit_kind"] != "raw" or well is None:
                return None, None, "only raw readings are normalized by this rule"
            if well["control"]:
                return None, None, f"{well['control']} control well"
            c = controls.get((well["plate"], well["sample"]))
            if c is None or c["problem"]:
                return None, None, (c or {}).get("problem") or "no DMSO wells for this sample on this plate"
            fraction = (m["value"] - c["blank_mean"]) / (c["vehicle_mean"] - c["blank_mean"])
            return fraction, math.log2(max(fraction, 2.0 ** floor_log2)), (
                f"(reading − blank mean) / (DMSO mean − blank mean); DMSO mean of {c['n_vehicle']} wells "
                f"{c['vehicle_mean']:.1f}, blank mean of {c['n_blank']} wells {c['blank_mean']:.1f}")

        self._well_measurements = {}
        for key, m in raw.items():
            fraction, value, method = normalized(key, m)
            self._well_measurements[key] = [{
                "readout": m["readout"], "readout_as_uploaded": m["readout_as_uploaded"], "value": m["value"],
                "value_as_uploaded": m["value_as_uploaded"], "unit": m["unit"], "label": "measured",
                "source": self.outcomes["file"]["name"], "log2_vs_vehicle": value,
                "percent_of_vehicle": None if fraction is None else 100.0 * fraction,
                "method": method if value is not None else method}]
        for condition in conditions:
            per_plate = defaultdict(list)
            for key in condition["wells"]:
                key = tuple(key)
                entry = self._well_measurements.get(key, [None])[0]
                if entry and entry["log2_vs_vehicle"] is not None:
                    per_plate[key[0]].append((key[1], entry))
            plates = []
            for plate, items in per_plate.items():
                c = controls[(plate, condition["sample"])]
                plate_value = float(np.median([e["log2_vs_vehicle"] for _w, e in items]))
                plates.append({"plate": plate, "log2": plate_value, "percent_of_vehicle": 100.0 * 2.0 ** plate_value,
                               "wells": [{"well": w, "reading": e["value"], "percent_of_vehicle": e["percent_of_vehicle"],
                                          "log2": e["log2_vs_vehicle"]} for w, e in items],
                               "n_vehicle": c["n_vehicle"], "vehicle_mean": c["vehicle_mean"],
                               "n_blank": c["n_blank"], "blank_mean": c["blank_mean"]})
            viability = None
            if plates:
                value = float(np.median([p["log2"] for p in plates]))
                viability = {"value": value, "percent_of_vehicle": 100.0 * 2.0 ** value,
                             "n_wells": sum(len(p["wells"]) for p in plates), "n_plates": len(plates),
                             "unit": MEASURED_UNIT, "unit_as_uploaded": sorted({self._well_measurements[(p["plate"], w["well"])][0]["unit"] for p in plates for w in p["wells"]}),
                             "method": [MEASUREMENT_RULES[RULE_REGISTERED]], "plates": plates,
                             "summary": "median of the wells within a plate, then the median across plates"}
            condition["measured"] = {
                "label": "measured", "source": self.outcomes["file"]["name"], "viability": viability,
                "viability_note": None if viability else "no usable well under the source's rule",
                "other_readouts": []}

    # -- what the page shows --------------------------------------------------
    def state(self):
        computed = self.compute()
        samples = []
        expression = self.expression if self.expression and self.expression.get("kind") == "expression" else None
        rows_with_expression = set(expression["samples"]) if expression else set()
        used = defaultdict(int)
        for condition in computed["conditions"]:
            used[condition["sample"]] += 1
        for row in (self.samples["rows"] if self.samples else []):
            supported = row["sample_type"] == SUPPORTED_SAMPLE_TYPE
            samples.append({**row, "has_expression": row["sample_code"] in rows_with_expression,
                            "conditions_on_plate": used.get(row["sample_code"], 0),
                            "tissue_seen_in_training": row["tissue"].casefold() in
                            {lv.casefold() for lv in self.models.levels} if row["tissue"] else False,
                            "model_evidence": "supported" if supported else "none",
                            "model_evidence_note": None if supported else
                            "The models were fitted on cancer cell lines only. Everything uploaded for this "
                            "sample is shown; research predictions are withheld."})
        expression_view = None
        if self.expression:
            expression_view = {k: v for k, v in self.expression.items() if k not in ("matrix", "gene_headers")}
            if expression:
                declared = sorted({r["normalization_declared"] or "not declared"
                                   for r in (self.samples["rows"] if self.samples else [])})
                known = {r["sample_code"] for r in (self.samples["rows"] if self.samples else [])}
                expression_view.update(
                    gene_header_examples=expression["gene_headers"][:6],
                    normalization_declared=declared, normalization_required=wi.NORMALIZATION_REQUIRED,
                    samples_without_metadata=sorted(set(expression["samples"]) - known),
                    gene_key=self.gene_key, symbols_matched=computed["symbols_renamed"],
                    symbol_matching_available=expression["gene_id_format"] == "symbol",
                    identifier_note=self._identifier_note(expression))
        plates = []
        measurements = getattr(self, "_well_measurements", {}) if self.outcomes else {}
        condition_of = {}
        for condition in computed["conditions"]:
            for well in condition["wells"]:
                condition_of[tuple(well)] = condition["condition_id"]
        for plate in (self.plate["plates"] if self.plate else []):
            wells = []
            for well in plate["wells"]:
                key = (well["plate"], well["well"])
                wells.append({**well, "condition_id": condition_of.get(key),
                              "measurements": measurements.get(key, []) if self.outcomes else None})
            plates.append({**plate, "wells": wells})
        out = {
            "format": STATE_FORMAT, "models": self.models.describe(), "mode": {
                "blinded": self.blinded, "sealed": self.seal is not None,
                "seal_current": self.seal is not None and self.sealed_inputs == self.inputs_digest(),
                "outcomes_loaded": self.outcomes is not None, "inputs_locked": self.outcomes is not None,
                "acceptance": self.acceptance},
            "seal": {k: v for k, v in self.seal.items() if k != "record"} if self.seal else None,
            "uploads": {"drugs": [d["file"] for d in self.drugs.values() if d.get("file")],
                        "samples": self.samples["file"] if self.samples else None,
                        "expression": self.expression["file"] if self.expression else None,
                        "plate": self.plate["file"] if self.plate else None,
                        "outcomes": self.outcomes["file"] if self.outcomes else None},
            "drugs": list(self.drugs.values()), "plate_compounds": computed["compounds"],
            "samples": samples, "expression": expression_view, "coverage": computed["coverage"],
            "plates": plates, "conditions": computed["conditions"], "groups": computed["groups"],
            "model_labels": MODEL_LABELS, "model_formulas": MODEL_FORMULAS,
            "measured_unit": MEASURED_UNIT, "predicted_unit": PREDICTED_UNIT,
            "measurement_rule": {"id": self.measurement_rule, "text": MEASUREMENT_RULES[self.measurement_rule]},
            "log": self.log, "session_directory": str(self.directory), "published": None,
            "example": self.example,
        }
        if self.published is not None:
            if self._published_view is None:
                import published_example as pe
                self._published_view = (
                    pe.walkthrough(self.published, out, self._contributions(), self.published_receipt)
                    if self.published_receipt is not None else pe.preview(self.published, self.published_work_dir))
            out["published"] = self._published_view
        return out

    def _contributions(self):
        """Per-gene terms of the E2 difference of the published pair (frozen weights and expression needed)."""
        if self.models.kind != "frozen":
            return None
        import published_example as pe
        a, b = (c["name"] for c in self.published["cells"])
        conditions = {c["sample"]: c for c in self.compute()["conditions"]}
        if any(conditions.get(s, {}).get("predicted", {}).get(E2, {}).get("status") != "predicted" for s in (a, b)):
            return None
        frame, _headers, _renamed = self._frame()
        return pe.e2_pair_contributions(self.models.paths[E2], self.published["compound"]["prism_broad_id"],
                                        frame, a, b, conditions[a]["tested_concentration_uM"])

    def _identifier_note(self, expression):
        kind = expression["gene_id_format"]
        if kind in ("depmap", "entrez"):
            return "Genes are matched by Entrez id (and by symbol where an id is shared by two genes)."
        if kind == "ensembl":
            return ("Ensembl ids cannot be matched: the checkpoint lists genes by symbol and Entrez id, and no "
                    "outside identifier table is consulted. Supply Entrez ids or 'SYMBOL (ENTREZ)' headers.")
        return ("Gene symbols are not matched by default because symbols are renamed over time. You can match "
                "exact symbols against the checkpoint's own gene table; no outside lookup is made.")


def prediction_rows(computed):
    """One line per condition and model: the table that is sealed, written by the CLI and shown on the page."""
    rows = []
    for condition in computed["conditions"]:
        for model in MODELS:
            answer = condition["predicted"][model]
            rows.append({
                "condition_id": condition["condition_id"], "sample": condition["sample"],
                "sample_type": condition["sample_type"], "compound": condition["compound"],
                "compound_id": condition["compound_id"], "concentration": condition["concentration"],
                "unit": condition["unit"], "exposure_h": condition["exposure_h"],
                "tested_concentration_uM": condition["tested_concentration_uM"],
                "dose_code": condition["dose_code"], "model": model, "checkpoint": answer["checkpoint"],
                "status": answer["status"], "prediction": answer.get("value"),
                "prediction_unit": PREDICTED_UNIT if answer["status"] == "predicted" else None,
                "reason_code": answer.get("reason_code"), "reason": answer.get("reason")})
    return rows


def write_predictions_csv(rows, path):
    columns = ["condition_id", "sample", "sample_type", "compound", "compound_id", "concentration", "unit",
               "exposure_h", "tested_concentration_uM", "dose_code", "model", "checkpoint", "status", "prediction",
               "prediction_unit", "reason_code", "reason"]
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        for row in rows:
            writer.writerow(["" if row[c] is None else (repr(row[c]) if isinstance(row[c], float) else row[c])
                             for c in columns])


# ---------------------------------------------------------------------------
# Example experiment (synthetic values, coded identifiers)
# ---------------------------------------------------------------------------
EXAMPLE_FILES = OrderedDict([
    ("supported-drug.smi", "Drug: a compound the loaded checkpoint has a model for (SMILES and the lab's code)"),
    ("unfamiliar-compound.sdf", "Drug: a structure no Helios model knows (single-compound SDF)"),
    ("samples.csv", "Samples: coded metadata for 12 cell lines and one tumor-derived sample"),
    ("expression.csv", "Samples: synthetic pretreatment expression, log2(TPM+1), genes in columns"),
    ("plate-map.csv", "Plate: two 96-well plates, no outcomes"),
    ("outcomes.csv", "Outcomes: synthetic raw luminescence per well (loaded after the seal)"),
    ("expression-missing-genes.csv", "Samples: the same expression without three genes the drug's model needs"),
    ("dna-only.vcf", "Samples: a DNA variant file, to see what the workspace says about it"),
])
EXAMPLE_TISSUES = ("Lung", "Skin", "Breast", "Bowel")


def _frozen_example_compound(models):
    preferred = ("BRD-K37890730-001-15-1",)  # camptothecin: verified by structure in external test 1
    for compound_id in preferred + tuple(sorted(models.identity)):
        entry = models.identity.get(compound_id)
        if entry and entry.get("inchikey") and entry.get("smiles") and compound_id in models.compounds[E2] \
                and len(models.by_inchikey(entry["inchikey"])) == 1:
            return compound_id
    if getattr(models, "structures_missing", False):
        raise WorkspaceRefused("The synthetic example needs one compound of the loaded checkpoint with a known "
                               "structure: " + STRUCTURES_MISSING + ".")
    raise WorkspaceRefused("No compound of the loaded checkpoint has a readable structure")


def write_example(models, out_dir, seed=EXAMPLE_SEED):
    """Write the example files for ``models``. Values are synthetic; identifiers are coded."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    compound_id = DEMO_COMPOUNDS[0]["id"] if models.synthetic else _frozen_example_compound(models)
    smiles = models.identity[compound_id]["smiles"][0]
    if models.by_inchikey(xt.parent_structure(UNFAMILIAR_SMILES)["inchikey"]):
        raise WorkspaceRefused("The example's unfamiliar structure is in the loaded catalog")
    table = models.doses[E2][compound_id]
    codes = [c for c in (1, 2, 3) if c in table] or sorted(table)[:3]
    doses = [repr(float(table[c])) for c in codes]
    required = models.required_genes(compound_id)
    genome = models.manifests[E2]["features"]["gene_ids"]
    extra = [g for g in genome if g not in set(required)]
    picked = [extra[i] for i in sorted(rng.choice(len(extra), size=min(len(extra), 40), replace=False))] \
        if extra else []
    genes = sorted(set(required) | set(picked), key=genome.index)
    levels = [t for t in EXAMPLE_TISSUES if t in models.levels] or models.levels[:4]
    cell_lines = [{"code": f"CL-{i:02d}", "type": "cell line", "tissue": levels[(i - 1) % len(levels)],
                   "donor": f"D-{i:02d}"} for i in range(1, 13)]
    tumor = {"code": "PT-01", "type": "tumor-derived", "tissue": levels[0], "donor": "D-13"}
    samples = cell_lines + [tumor]

    def lines(rows):
        buffer = io.StringIO()
        csv.writer(buffer, lineterminator="\n").writerows(rows)
        return buffer.getvalue()

    files = {}
    files["supported-drug.smi"] = ("# One SMILES and the lab's own code for the compound. Synthetic example.\n"
                                   f"{smiles}\tCMPD-A\n")
    mol = Chem.AddHs(Chem.MolFromSmiles(UNFAMILIAR_SMILES))
    mol = Chem.RemoveHs(mol)
    AllChem.Compute2DCoords(mol)
    block = Chem.MolToMolBlock(mol).split("\n")
    block[0], block[1] = "CMPD-X", "  QHL workspace example (synthetic)"
    files["unfamiliar-compound.sdf"] = "\n".join(block) + "$$$$\n"
    files["samples.csv"] = lines([["sample_code", "sample_type", "tissue", "donor_code", "expression_normalization"]]
                                 + [[s["code"], s["type"], s["tissue"], s["donor"], "log2(TPM+1)"] for s in samples])
    _manifest, arrays = eb.load_checkpoint(models.paths[E2])
    prefix = models.compounds[E2][compound_id]["prefix"]
    centre = dict(zip(required, np.asarray(arrays[f"{prefix}/x_mu"], dtype=np.float64)))
    spread = dict(zip(required, np.asarray(arrays[f"{prefix}/x_sd"], dtype=np.float64)))
    baseline = np.array([centre[g] if g in centre else rng.uniform(1.0, 7.0) for g in genes])
    scale = np.array([spread[g] if g in spread else 1.0 for g in genes])
    expression = np.clip(baseline + scale * rng.normal(0, 1.0, (len(samples), len(genes))), 0, None).round(4)
    header = ["sample_code"] + genes
    body = [[s["code"]] + [repr(float(v)) for v in expression[i]] for i, s in enumerate(samples)]
    files["expression.csv"] = lines([header] + body)
    dropped = set(required[:3])
    keep = [i for i, g in enumerate(genes) if g not in dropped]
    files["expression-missing-genes.csv"] = lines([["sample_code"] + [genes[i] for i in keep]]
                                                  + [[row[0]] + [row[1 + i] for i in keep] for row in body])
    plate_rows = [["plate", "well", "sample", "compound", "concentration", "unit", "exposure", "control",
                   "replicate"]]
    outcome_rows = [["plate", "well", "value", "readout", "unit"]]
    dose_effect = [-2.0, -1.2, -0.5]
    for plate_name, members in (("P1", samples[:7]), ("P2", samples[7:])):
        for column in (9, 10, 11, 12):
            well = f"H{column:02d}"
            plate_rows.append([plate_name, well, "", "", "", "", "120", "blank", ""])
            outcome_rows.append([plate_name, well, str(int(rng.integers(380, 620))), "viability", "RLU"])
        for index, sample in enumerate(members):
            letter = "ABCDEFG"[index]
            vehicle = float(rng.uniform(38000, 62000))
            offset = float(rng.normal(0, 0.45))
            layout = [("vehicle", "", "", "", 1), ("vehicle", "", "", "", 2)]
            for dose, effect in zip(doses, dose_effect):
                layout += [("", "CMPD-A", dose, effect, 1), ("", "CMPD-A", dose, effect, 2)]
            layout += [("", "CMPD-X", "1.0", -0.3, 1), ("", "CMPD-X", "1.0", -0.3, 2)]
            for column, (control, compound, dose, effect, replicate) in enumerate(layout, start=1):
                well = f"{letter}{column:02d}"
                plate_rows.append([plate_name, well, sample["code"], compound or "DMSO", dose,
                                   "uM" if compound else "", "120", control, str(replicate)])
                level = vehicle * (2.0 ** (float(rng.normal(0, 0.05)) if not compound
                                           else effect + offset + float(rng.normal(0, 0.08))))
                outcome_rows.append([plate_name, well, str(int(round(level + 500))), "viability", "RLU"])
    files["plate-map.csv"] = lines(plate_rows)
    files["outcomes.csv"] = lines(outcome_rows)
    files["dna-only.vcf"] = ("##fileformat=VCFv4.2\n##source=QHL workspace example (synthetic, no real variant)\n"
                             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPT-01\n"
                             "1\t1000000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
                             "2\t2000000\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n")
    for name, text in files.items():
        (out_dir / name).write_text(text, encoding="utf-8", newline="")
    return {"directory": str(out_dir), "models": models.kind, "supported_compound": compound_id,
            "files": [{"name": n, "about": EXAMPLE_FILES[n], "sha256": sha256_file(out_dir / n)} for n in files]}


def example_dir(models, work_dir=WORK_DIR):
    """Where the example files for these models live; written on first use."""
    if models.synthetic and all((EXAMPLE_DIR / name).exists() for name in EXAMPLE_FILES):
        return EXAMPLE_DIR
    target = Path(work_dir) / f"example-{models.kind}"
    if not all((target / name).exists() for name in EXAMPLE_FILES):
        write_example(models, target)
    return target


def load_example(session, directory, variant="complete"):
    """Load the example in the order a blinded experiment runs: inputs, seal, then outcomes."""
    directory = Path(directory)
    expression = {"complete": "expression.csv", "missing-genes": "expression-missing-genes.csv",
                  "dna-only": "dna-only.vcf"}.get(variant)
    if expression is None:
        raise WorkspaceRefused(f"Unknown example '{variant}'")
    session.example = {"kind": "synthetic", "variant": variant, "directory": str(directory),
                       "notice": SYNTHETIC_EXAMPLE_NOTICE}
    for name in ("supported-drug.smi", "unfamiliar-compound.sdf"):
        session.add_drug_file((directory / name).read_bytes(), name)
    session.set_samples((directory / "samples.csv").read_bytes(), "samples.csv")
    session.set_expression((directory / expression).read_bytes(), expression)
    session.set_plate((directory / "plate-map.csv").read_bytes(), "plate-map.csv")
    if session.blinded:
        session.seal_predictions()
    session.set_outcomes((directory / "outcomes.csv").read_bytes(), "outcomes.csv")
    return session


def published_files(directory=None):
    """The committed files of the published experiment, for download. None of them holds a reading."""
    import published_example as pe
    experiment = pe.load_experiment(directory or PUBLISHED_DIR)
    return [{"name": e["name"], "about": e["about"]} for e in experiment["files"].values()] + [
        {"name": pe.EXPERIMENT_FILE, "about": "Record: source links, checksums, plate metadata, rule and the "
                                              "registered per-cell results (no readings)"}]


def load_published(models, session_dir, directory=None, work_dir=None):
    """A session with the published GDSC2 experiment. Never the synthetic model; never blinded (the data are public).

    Until the official archive has been imported on this machine the session holds the drug, the two cell lines
    and the plate layout, and shows the study and the import step. Once the local extract is there (and hashes to
    the recorded digest) its readings are loaded as the outcomes.
    """
    import published_example as pe
    directory = Path(directory or PUBLISHED_DIR)
    work_dir = Path(work_dir or WORK_DIR)
    experiment = pe.load_experiment(directory)
    use = models if models.kind == "frozen" else UnavailableModels()
    session = Session(use, session_dir, blinded=False)
    session.measurement_rule = RULE_REGISTERED
    session.published = experiment
    session.published_work_dir = work_dir
    files = experiment["files"]
    session.add_drug_file((directory / files["drug"]["name"]).read_bytes(), files["drug"]["name"])
    session.set_samples((directory / files["samples"]["name"]).read_bytes(), files["samples"]["name"])
    if use.kind == "frozen":
        genes = use.required_genes(experiment["compound"]["prism_broad_id"])
        local = pe.local_expression_csv(experiment, Path(session_dir) / "depmap-24q4-expression.csv", genes)
        if local is not None:
            session.set_expression(local.read_bytes(), "depmap-24q4-expression.csv")
            local.unlink()
        else:
            session._note("No local DepMap 24Q4 expression for these cell lines: E2 and scaled E2 are withheld.")
    session.set_plate((directory / files["plate"]["name"]).read_bytes(), files["plate"]["name"])
    extract = pe.local_extract(experiment, work_dir)
    if extract is None:
        session._note(f"Published experiment {experiment['experiment_id']} opened: {experiment['title']}. No "
                      "reading is stored in Helios; import the official GDSC2 8.5 archive to see the measurements.")
        return session
    session.set_outcomes(extract["path"].read_bytes(), pe.EXTRACT_FILE)
    session.published_receipt = extract["receipt"] or {"extract_sha256": experiment["extract"]["sha256"]}
    session._note(f"Published experiment {experiment['experiment_id']} loaded from the local extract of the official "
                  "archive. Outcomes were public before any prediction here, so this session is not blinded.")
    return session


def import_published_archive(models, archive, session_dir, work_dir=None, directory=None, sha256=None, name=None):
    """Check and extract the official archive on this machine, then open the published experiment with it."""
    import published_example as pe
    pe.import_archive(archive, work_dir or WORK_DIR, directory or PUBLISHED_DIR, sha256=sha256, name=name)
    return load_published(models, session_dir, directory, work_dir)


# ---------------------------------------------------------------------------
# Local server
# ---------------------------------------------------------------------------
def chembl_lookup():
    """Lookups in the local ChEMBL 37 index, when it has been built on this machine; None otherwise. No request."""
    import chembl_index as ci
    if not ci.INDEX_DB.exists():
        return None
    return lambda query: ci.lookup(query)


def compare_session(models, kind, session_dir, work_dir=WORK_DIR, archive=None, blinded=True):
    """The session the Compare CLI reads: empty, the synthetic example, or the published experiment."""
    if kind == "published":
        if archive:
            return import_published_archive(models, archive, session_dir, work_dir)
        return load_published(models, session_dir, work_dir=work_dir)
    session = Session(models, session_dir, blinded)
    if kind == "synthetic":
        load_example(session, example_dir(models, work_dir), "complete")
    return session


def new_session_dir(work_dir=WORK_DIR):
    name = kb.utc_now().replace(":", "").replace("+0000", "Z").replace("+00:00", "Z") + "-" + secrets.token_hex(3)
    return Path(work_dir) / "sessions" / name


class Workspace:
    """The state behind the server: one model set and the current session."""

    def __init__(self, models, work_dir=WORK_DIR, blinded=True):
        self.models, self.work_dir, self.default_blinded = models, Path(work_dir), blinded
        self.lock = threading.Lock()
        self.session = Session(models, new_session_dir(self.work_dir), blinded)
        self.cell_state = csv_view.CellStateData()   # read-only; never fits a model
        self.literature = lit_view.LiteratureData()  # read-only; never fits a model or makes a request
        self.gene_response = gr_view.GeneResponseData()  # measured values only; never fits or predicts

    def reset(self, blinded=None):
        self.session = Session(self.models, new_session_dir(self.work_dir),
                               self.default_blinded if blinded is None else blinded)
        self.gene_response.clear()                   # its uploads were stored with the session that just ended
        return self.session


def _host_name(value):
    value = (value or "").strip()
    if value.startswith("["):
        return value[1:value.index("]")] if "]" in value else value
    return value.rsplit(":", 1)[0] if ":" in value else value


SHORTLIST_DIR = ROOT / ".data-cache" / "helios-shortlist-1"
SHORTLIST_PUBLIC = ROOT / "experiments" / "helios-shortlist-1"


def cell_pick_live_comparison(dose_code=2):
    """Build the My-case two-column comparison from the EXPORTED bundle via the
    training-code-free predictor (cell_pick_predict), at the middle dose by
    default. Returns None when the git-ignored bundle/profiles are absent (a
    fresh checkout), so the caller falls back to the committed example. This is
    the same inference path a researcher's upload takes."""
    import numpy as np
    import cell_pick as cpk
    import cell_pick_predict as cpp
    bundle_dir = ROOT / ".data-cache" / "cell-pick-1" / "bundle"
    run_dir = ROOT / ".data-cache" / "cell-pick-1" / (
        f"dose-{dose_code}" if dose_code != cpk.DOSE_CODE else ".")
    if not (bundle_dir / "manifest.json").exists() or not (run_dir / "panels.json").exists():
        return None
    try:
        bundle = cpp.load_bundle(bundle_dir)
        panels = json.loads((run_dir / "panels.json").read_text(encoding="utf-8"))
        with np.load(bundle_dir / "profiles.npz", allow_pickle=True) as prof:
            prof_cells = [int(c) for c in prof["cells"]]
            labels = [str(x) for x in prof["cell_labels"]]
            matrix = np.asarray(prof["matrix"], dtype=np.float64)
        compounds_json = json.loads((bundle_dir / "compounds.json").read_text(encoding="utf-8"))
        broad_of_pos = {int(r["position"]): r["broad_id"] for r in compounds_json}
        with np.load(run_dir / "verify_predictions.npz") as vp:
            measured = {(int(a), int(b)): float(y)
                        for a, b, y in zip(vp["cells"], vp["comps"], vp["measured"])}
        cell = sorted(int(c) for c in panels if int(c) in prof_cells)[0]
        panel_pos = panels[str(cell)][0]
        compounds = [broad_of_pos[p] for p in panel_pos]
        headers = bundle["gene_ids"]
        values = matrix[prof_cells.index(cell)].tolist()
        out = cpp.predict_profile(bundle, headers, values, compounds, dose_code)
        pos_of_broad = {bid: p for p, bid in broad_of_pos.items()}
        panel_rows = [{"compound": rec["compound"],
                       "dose_median_pred": rec["dose_median_pred"],
                       "expression_pred": rec["expression_pred"],
                       "measured": measured.get((cell, pos_of_broad[rec["compound"]]))}
                      for rec in out["per_compound"]]
        label = labels[prof_cells.index(cell)]
        cmp = cpk.two_column_comparison(f"{label} (held-out, coded)", panel_rows)
        cmp["source"] = "exported model bundle via cell_pick_predict (development, fresh-process path)"
        cmp["dose_code"] = dose_code
        cmp["encoder_version"] = bundle["manifest"]["encoder_version"]
        cmp["genes_present_in_profile"] = out["encoding"]["n_present"]
        # abstention / personalization provenance (never invent a pick)
        cmp["cell_profile_personalized"] = out["cell_profile_personalized"]
        cmp["abstained"] = out["abstained"]
        cmp["n_picks_returned"] = out["n_picks_returned"]
        cmp["n_compounds_supported"] = out["n_compounds_supported"]
        cmp["n_compounds_personalized"] = out["n_compounds_personalized"]
        if out["notes"]:
            cmp["notes"] = out["notes"]
        return cmp
    except Exception:
        return None


def cell_pick_comparison():
    """The drug-response two-column comparison for the My case panel: three picks
    from drug and dose beside three using the cell's profile, with a reason for
    each substitution. Prefers the live bundle path (the same predictor a real
    upload uses), then the committed coded example, then the synthetic one.
    Always experimental and development-only; never a treatment recommendation."""
    import cell_pick as cpk
    live = cell_pick_live_comparison(dose_code=2)
    if live is not None:
        return live
    committed = ROOT / "experiments" / "cell-pick-1" / "workspace-comparison.json"
    if committed.exists():
        try:
            return json.loads(committed.read_text(encoding="utf-8"))
        except Exception:
            pass
    return cpk.synthetic_comparison_example()


def helios_case():
    """Assemble the Helios Lab case for the three views. The HX-014 planner case is synthetic and always
    present. The real ten-to-three benchmark summary and its one held-out ten-row table are included only
    once they have been scored and committed (experiments/helios-shortlist-1/result.json and
    worked-example.csv); until then the Results view says the reveal has not been run."""
    plan = hp.hx014_plan()
    lock = hp.lock_shortlist(plan["practical_shortlist"])
    outcome = hp.score_outcomes(plan["practical_shortlist"]["shortlist"], ["H01", "H06", "H07"])
    benchmark = None
    result_path = SHORTLIST_PUBLIC / "result.json"
    if result_path.exists():
        try:
            result = json.loads(result_path.read_text(encoding="utf-8"))
        except Exception:
            result = None
        worked = []
        wx = SHORTLIST_PUBLIC / "worked-example.csv"
        if wx.exists():
            rows = list(csv.reader(wx.read_text(encoding="utf-8").splitlines()))
            if rows:
                head = rows[0]
                worked = [dict(zip(head, r)) for r in rows[1:]]
        benchmark = {"result": result, "worked_example": worked} if result else None
    return {"synthetic": True, "case": "HX-014", "plan": plan, "lock": lock, "outcome": outcome,
            "benchmark": benchmark, "swap_margins": hp.swap_margins(plan, "decrease"),
            "exports": hp.exports(plan, outcome)}


class Handler(BaseHTTPRequestHandler):
    server_version = "HeliosWorkspace/1"
    protocol_version = "HTTP/1.1"

    def log_message(self, *_args):  # uploads are local: keep them out of the terminal
        return

    # -- plumbing ------------------------------------------------------------
    def _send(self, status, body, content_type, extra=()):
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        for key, value in extra:
            self.send_header(key, value)
        self.end_headers()
        self.wfile.write(body)

    def _json(self, status, payload):
        self._send(status, json.dumps(payload, allow_nan=False).encode("utf-8"), "application/json; charset=utf-8")

    def _allowed(self, write):
        if _host_name(self.headers.get("Host")) not in LOOPBACK_HOSTS:
            self._json(403, {"error": "This workspace answers only on this machine (loopback Host)."})
            return False
        if write:
            origin = self.headers.get("Origin")
            if origin and _host_name(urllib.parse.urlsplit(origin).netloc) not in LOOPBACK_HOSTS:
                self._json(403, {"error": "Requests from another site are refused."})
                return False
            if self.headers.get("X-QHL-Workspace") != "1":
                self._json(403, {"error": "Missing X-QHL-Workspace header."})
                return False
        return True

    def _body(self):
        length = int(self.headers.get("Content-Length") or 0)
        if length > MAX_UPLOAD_BYTES:
            raise WorkspaceRefused(f"The upload is larger than {MAX_UPLOAD_BYTES // (1024 * 1024)} MB")
        return self.rfile.read(length) if length else b""

    # -- routes ----------------------------------------------------------------
    def do_GET(self):  # noqa: N802
        if not self._allowed(False):
            return
        workspace = self.server.workspace
        url = urllib.parse.urlsplit(self.path)
        if url.path in ("/", "/index.html", "/review", "/cases", "/vaccine-cases"):
            nonce = secrets.token_urlsafe(16)
            source = {"/review": REVIEW_PAGE, "/cases": CASES_PAGE,
                      "/vaccine-cases": VACCINE_CASES_PAGE}.get(url.path, PAGE)
            studio = url.path == "/vaccine-cases" and urllib.parse.parse_qs(url.query).get("advanced") != ["1"]
            if studio:
                assets = VACCINE_CASES_PAGE.parent / "studio"
                source = assets / "index.html"
            page = source.read_text(encoding="utf-8").replace("__NONCE__", nonce)
            if studio:
                page = page.replace("<!--local-views-->", '<a class="nav" id="sampleMap" href="/sample-map" '
                                    'data-icon="grid">Sample map</a>')
                page = page.replace("__STUDIO_CSS__", (assets / "style.css").read_text(encoding="utf-8"))
                page = page.replace("__STUDIO_JS__", (assets / "studio.js").read_text(encoding="utf-8"))
            policy = ("default-src 'none'; script-src 'nonce-" + nonce + "'; style-src 'unsafe-inline'; "
                      "img-src 'self' data:; connect-src 'self'; base-uri 'none'; form-action 'none'; "
                      "frame-ancestors 'none'")
            if studio:
                policy += "; font-src 'self'"
            self._send(200, page.encode("utf-8"), "text/html; charset=utf-8", [("Content-Security-Policy", policy)])
        elif url.path == "/studio/dm-sans.woff2":
            self._send(200, (VACCINE_CASES_PAGE.parent / "studio" / "dm-sans.woff2").read_bytes(), "font/woff2")
        elif url.path == "/sample-map":
            # The optional Sample Map view. Its own page, style and script; nothing is shared with a case.
            nonce = secrets.token_urlsafe(16)
            assets = VACCINE_CASES_PAGE.parent / "studio"
            page = (assets / "sample-map.html").read_text(encoding="utf-8").replace("__NONCE__", nonce)
            page = page.replace("__SAMPLE_MAP_CSS__", (assets / "sample-map.css").read_text(encoding="utf-8"))
            page = page.replace("__SAMPLE_MAP_JS__", (assets / "sample-map.js").read_text(encoding="utf-8"))
            policy = ("default-src 'none'; script-src 'nonce-" + nonce + "'; style-src 'unsafe-inline'; "
                      "img-src 'self' data:; connect-src 'self'; font-src 'self'; base-uri 'none'; "
                      "form-action 'none'; frame-ancestors 'none'")
            self._send(200, page.encode("utf-8"), "text/html; charset=utf-8", [("Content-Security-Policy", policy)])
        elif url.path == "/api/sample-map" or url.path.startswith("/api/sample-map/"):
            self._sample_map("GET", url)
        elif url.path.startswith("/api/review/"):
            self._review(url, None)
        elif url.path == "/api/cases" or url.path.startswith("/api/cases/"):
            self._cases("GET", url)
        elif url.path == "/api/vaccine-cases" or url.path.startswith("/api/vaccine-cases/"):
            self._vaccine_cases("GET", url)
        elif url.path == "/api/vaccine-zhao-eval":
            self._vaccine_zhao_eval(url)
        elif url.path == "/api/vaccine-tg4050":
            self._vaccine_tg4050(url)
        elif url.path == "/api/vaccine-zhao-diag":
            self._vaccine_zhao_diag(url)
        elif url.path == "/api/state":
            with workspace.lock:
                self._json(200, workspace.session.state())
        elif url.path == "/api/helios/case":
            self._json(200, helios_case())
        elif url.path == "/api/helios/neo":
            self._json(200, hneo.demo_payload())
        elif url.path == "/api/helios/biology":
            self._json(200, hbio.biology_overview())
        elif url.path == "/api/helios/evidence":
            self._json(200, hev.overview())
        elif url.path == "/api/helios/evidence2":
            # Model-free: the overview (counts, specimens, benchmark tables) and the retrieval panel work in a
            # clean checkout. overview() reports whether the trained model the interpret panel needs is present.
            he2, err = _load_evidence2_retrieval()
            self._json(200, he2.overview()) if he2 else self._json(503, {"error": err})
        elif url.path == "/api/helios/display-recognition/cases":
            self._json(200, {"cases": hdr.published_index()})
        elif url.path == "/api/helios/display-recognition":
            key = (urllib.parse.parse_qs(url.query).get("case") or [hdr.CASE_ID])[0]
            try:
                self._json(200, hdr.product_payload(hdr.build_published_matrix(key)))
            except hdr.ImportRefused as error:
                self._json(404, {"error": str(error)})
        elif url.path == "/api/cell-pick/comparison":
            self._json(200, cell_pick_comparison())
        elif url.path == "/api/examples":
            with workspace.lock:
                directory = example_dir(workspace.models, workspace.work_dir)
            published = [{**f, "href": f"/published/{f['name']}",
                          "bytes": (PUBLISHED_DIR / f["name"]).stat().st_size} for f in published_files()]
            self._json(200, {"files": [{"name": n, "about": a, "href": f"/examples/{n}",
                                        "bytes": (directory / n).stat().st_size} for n, a in EXAMPLE_FILES.items()],
                             "synthetic_values": True, "published": published})
        elif url.path.startswith("/published/"):
            name = urllib.parse.unquote(url.path[len("/published/"):])
            if name not in {f["name"] for f in published_files()}:
                self._json(404, {"error": "No such published file"})
                return
            self._send(200, (PUBLISHED_DIR / name).read_bytes(), "application/octet-stream",
                       [("Content-Disposition", f'attachment; filename="{name}"')])
        elif url.path == "/api/cell-state/options":
            with workspace.lock:
                self._json(200, workspace.cell_state.options())
        elif url.path == "/api/cell-state/view":
            query = urllib.parse.parse_qs(url.query)
            pick = {k: (query.get(k) or [""])[0] for k in ("drug", "dose", "line")}
            try:
                with workspace.lock:
                    self._json(200, workspace.cell_state.view(pick["drug"], pick["dose"], pick["line"]))
            except csv_view.ViewRefused as error:
                self._json(404, {"error": str(error)})
        elif url.path == "/api/cell-state/literature":
            query = urllib.parse.parse_qs(url.query)
            pick = {k: (query.get(k) or [""])[0] for k in ("drug", "dose", "line")}
            try:
                with workspace.lock:
                    self._json(200, workspace.literature.view(pick["drug"], pick["dose"], pick["line"]))
            except lit_view.LiteratureRefused as error:
                self._json(404, {"error": str(error)})
        elif url.path == "/api/cycle/status":
            self._json(200, cycle_view.status(workspace.work_dir))
        elif url.path == "/api/gene-response/state":
            with workspace.lock:
                self._json(200, workspace.gene_response.state())
        elif url.path == "/api/gene-response/genes":
            query = urllib.parse.parse_qs(url.query)
            with workspace.lock:
                self._json(200, {"genes": workspace.gene_response.genes((query.get("q") or [""])[0])})
        elif url.path == "/api/gene-response/view":
            query = urllib.parse.parse_qs(url.query)
            pick = {k: (query.get(k) or [None])[0] for k in ("patient", "intervention", "time_point", "population",
                                                             "gene", "scope")}
            try:
                with workspace.lock:
                    self._json(200, workspace.gene_response.view(**pick))
            except gr_view.GeneResponseRefused as error:
                self._json(409, {"error": str(error)})
        elif url.path.startswith("/gene-response/example/"):
            name = urllib.parse.unquote(url.path[len("/gene-response/example/"):])
            if name not in gr_view.EXAMPLE_FILES or not (gr_view.EXAMPLE_DIR / name).exists():
                self._json(404, {"error": "No such example file"})
                return
            self._send(200, (gr_view.EXAMPLE_DIR / name).read_bytes(), "application/octet-stream",
                       [("Content-Disposition", f'attachment; filename="{name}"')])
        elif url.path in ("/api/compare/options", "/api/compare/view"):
            query = urllib.parse.parse_qs(url.query)
            pick = {k: (query.get(k) or [None])[0] for k in ("drug", "endpoint", "dose", "a", "b")}
            try:
                with workspace.lock:
                    state = workspace.session.state()
                    if url.path.endswith("options"):
                        self._json(200, compare_view.options(state, workspace.cell_state, workspace.literature))
                    else:
                        self._json(200, compare_view.view(state, workspace.cell_state, workspace.literature,
                                                          chembl=chembl_lookup(), **pick))
            except (compare_view.CompareRefused, csv_view.ViewRefused, lit_view.LiteratureRefused) as error:
                self._json(404, {"error": str(error)})
        elif url.path.startswith("/examples/"):
            name = urllib.parse.unquote(url.path[len("/examples/"):])
            if name not in EXAMPLE_FILES:
                self._json(404, {"error": "No such example file"})
                return
            with workspace.lock:
                data = (example_dir(workspace.models, workspace.work_dir) / name).read_bytes()
            self._send(200, data, "application/octet-stream",
                       [("Content-Disposition", f'attachment; filename="{name}"')])
        else:
            self._json(404, {"error": "Not found"})

    def _cycle_predict(self, workspace, query):
        """One prediction of the frozen cycle-response model. The upload is parsed in memory and not stored;
        nothing is fitted and the session is not changed."""
        def arg(key):
            return (query.get(key) or [""])[0]
        try:
            data = self._body()
            self._json(200, cycle_view.predict(workspace.work_dir, arg("smiles"), arg("dose"), arg("exposure"),
                                               arg("units") or "log2tpm1", data))
        except (cycle_view.CycleRefused, WorkspaceRefused) as error:
            self._json(400, {"error": str(error)})

    def _helios_rank(self):
        """Predict and rank a case with the frozen helios-shortlist-2 model. The request is parsed in memory and
        not stored; nothing is fitted and no session is changed. The served model is cell-blind (candidate_only);
        the cell_interaction effect rides along as a labelled comparison, and the validation gate may answer
        'Insufficient evidence to rank'. Degrades to a clear message when the fitted model is not present."""
        try:
            data = self._body()
            payload = json.loads(data.decode("utf-8")) if data else {}
        except (ValueError, WorkspaceRefused) as error:
            self._json(400, {"error": str(error)})
            return
        if not (h2.LOCAL / "model.npz").exists():
            self._json(200, {"model_built": False,
                             "message": "The helios-shortlist-2 model is not built in this checkout. Run "
                                        "`python src/helios_shortlist2.py train` to fit it locally; the fitted "
                                        "model stays under .data-cache (git-ignored)."})
            return
        cands = payload.get("candidates")
        if isinstance(cands, list):
            cands = ",".join(str(c) for c in cands)
        args = argparse.Namespace(
            cell_line=payload.get("cell_line") or None,
            profile=None, profile_dict=payload.get("profile") or None,
            cancer_type=payload.get("cancer_type") or None,
            sample_source=payload.get("sample_source") or h2.SAMPLE_SOURCE_CELL_LINE,
            gene=payload.get("gene") or "", readout=payload.get("readout") or "RNA",
            direction=payload.get("direction") or "decrease",
            dose=str(payload.get("dose", "5.0")), hours=str(payload.get("hours", "24")),
            candidates=cands or "")
        try:
            doc = h2.rank_case(args)
            doc["model_built"] = True
            self._json(200, doc)
        except SystemExit as error:
            self._json(400, {"error": str(error)})
        except Exception as error:  # a malformed request should not take the workspace down
            self._json(400, {"error": f"Could not rank this case: {error}"})

    def _helios_plan(self):
        """Recompute a study shortlist from the HX-014 case under scientist overrides, then return its
        feasibility, recomputed lock, swap margins, a replacement suggestion for the last removed candidate,
        and the three regenerated exports. The case is synthetic; nothing is stored and no session changes."""
        try:
            data = self._body()
            payload = json.loads(data.decode("utf-8")) if data else {}
        except (ValueError, WorkspaceRefused) as error:
            self._json(400, {"error": str(error)})
            return
        candidates, limits, control = hp.hx014_case()
        plan = hp.hx014_plan()
        direction = "decrease"
        base = payload.get("shortlist") or plan["practical_shortlist"]["shortlist"]
        overrides = payload.get("overrides") or []
        try:
            chosen = hp.apply_overrides(candidates, limits, control, base, overrides, direction)
        except ValueError as error:
            self._json(400, {"error": str(error)})
            return
        outcome = hp.score_outcomes(chosen["shortlist"], ["H01", "H06", "H07"])
        replacement = None
        removed = [o["id"] for o in overrides if o.get("action") == "remove"]
        if removed:
            replacement = hp.suggest_replacement(candidates, limits, control, base, removed[-1], direction)
        self._json(200, {
            "synthetic": True, "shortlist": chosen,
            "lock": hp.lock_shortlist({
                "shortlist": chosen["shortlist"], "shared_control": control["id"],
                "slots": limits["slots"], "material_units_budget": limits["material_units"],
                "money_budget": limits["money"]}),
            "swap_margins": hp.swap_margins(plan, direction),
            "replacement": replacement,
            "outcome": outcome,
            "exports": hp.exports(plan, outcome, chosen["shortlist"],
                                  override_plan=chosen if overrides else None)})

    def _helios_neo(self):
        """Neoantigen shortlist explanation (src/helios_neo.py): given a coded case with an existing list of
        candidate neoantigens, explain each candidate's tumor-derived inputs, the cross-patient evidence, why
        it was or was not shortlisted, what was missing, and what the assay later confirmed. The case is parsed
        in memory and not stored; coded data is not persisted server-side by this view."""
        try:
            data = self._body()
            payload = json.loads(data.decode("utf-8")) if data else {}
        except (ValueError, WorkspaceRefused) as error:
            self._json(400, {"error": str(error)})
            return
        text = payload.get("case_text")
        if text is not None:
            case, errors = hneo.parse_case_json(text)
            if errors and case is None:
                self._json(400, {"error": "The case could not be parsed", "case_errors": errors})
                return
            out = {"explain": hneo.explain(case), "case_errors": errors}
            self._json(200, out)
            return
        case = payload.get("case")
        if not isinstance(case, dict) or not isinstance(case.get("candidates"), list):
            self._json(400, {"error": "Provide 'case_text' (JSON) or a 'case' object with a candidates list"})
            return
        self._json(200, {"explain": hneo.explain(case), "case_errors": []})

    def _helios_biology(self):
        """Biology explainer (src/helios_biology.py): for the coded published case, answer one biological
        question about one candidate with a plain answer, what was measured in this patient, what comes from
        other research (a retrieved source passage), what remains unknown, and the exact source. Enforces the
        baseline and pooled-evidence rules. Read-only over committed artifacts; nothing is persisted."""
        try:
            data = self._body()
            payload = json.loads(data.decode("utf-8")) if data else {}
        except (ValueError, WorkspaceRefused) as error:
            self._json(400, {"error": str(error)})
            return
        cid = payload.get("candidate_id")
        qid = payload.get("question_id")
        if not cid or not qid:
            self._json(400, {"error": "Provide 'candidate_id' and 'question_id'"})
            return
        out = hbio.biology_answer(cid, qid)
        self._json(200 if "error" not in out else 400, out)

    def _helios_evidence2_interpret(self):
        """Evidence library 2 (src/helios_evidence2.py): interpret a researcher's question for a selected
        specimen. Shows supporting and contradicting evidence, applicability, other-context evidence that was
        not used, missing information and exact sources. A verdict is given only if the verdict method passed
        its pre-registered test. Read-only; nothing is persisted and nothing leaves the machine."""
        he2, err = _load_evidence2()
        if he2 is None:
            self._json(503, {"error": err})
            return
        try:
            data = self._body()
            payload = json.loads(data.decode("utf-8")) if data else {}
        except (ValueError, WorkspaceRefused) as error:
            self._json(400, {"error": str(error)})
            return
        if not isinstance(payload, dict):
            self._json(400, {"error": "Send a JSON object."})
            return
        question = payload.get("question")
        conclusion = payload.get("conclusion") or None
        specimen = payload.get("specimen") or ""
        if not isinstance(question, str) or not question.strip():
            self._json(400, {"error": "Provide a 'question' (in plain words)."})
            return
        if len(question) > 600 or (conclusion is not None and (not isinstance(conclusion, str) or len(conclusion) > 400)):
            self._json(400, {"error": "The question (600 characters) or conclusion (400 characters) is too long."})
            return
        if specimen not in he2.SPECIMEN_CHOICES:
            self._json(400, {"error": f"Unknown specimen {specimen!r}."})
            return
        try:
            out = he2.interpret(question.strip(), conclusion.strip() if conclusion else None, specimen)
        except SystemExit as error:
            self._json(503, {"error": str(error)})
            return
        self._json(200, out)

    def _helios_evidence2_retrieve(self):
        """Evidence library 2 model-free retrieval (Part 7). For one research question and selected specimen,
        returns the applicable publications and related other-context publications, each laid out with cancer
        type, study population, patient count, endpoint/assay, the quantitative finding, limitations, the
        immune-response phenomenon it speaks to, and its DOI/PMID; plus a map of patient cohorts shared across
        the retrieved publications. It makes no supported/contradicted verdict (that needs the gated model) and
        states that this literature is kept out of the numerical candidate ranking. Works in a clean checkout.
        Read-only; nothing is persisted and nothing leaves the machine."""
        he2, err = _load_evidence2_retrieval()
        if he2 is None:
            self._json(503, {"error": err})
            return
        try:
            data = self._body()
            payload = json.loads(data.decode("utf-8")) if data else {}
        except (ValueError, WorkspaceRefused) as error:
            self._json(400, {"error": str(error)})
            return
        if not isinstance(payload, dict):
            self._json(400, {"error": "Send a JSON object."})
            return
        question = payload.get("question")
        specimen = payload.get("specimen") or ""
        k = payload.get("k", 8)
        if not isinstance(question, str) or not question.strip():
            self._json(400, {"error": "Provide a 'question' (in plain words)."})
            return
        if len(question) > 600:
            self._json(400, {"error": "The question is too long (600 characters)."})
            return
        if specimen not in he2.SPECIMEN_CHOICES:
            self._json(400, {"error": f"Unknown specimen {specimen!r}."})
            return
        if not isinstance(k, int) or not (1 <= k <= 20):
            self._json(400, {"error": "'k' must be an integer from 1 to 20."})
            return
        try:
            out = he2.retrieve(question.strip(), specimen, k)
        except SystemExit as error:
            self._json(503, {"error": str(error)})
            return
        self._json(200, out)

    def _helios_evidence_search(self):
        """Evidence library (src/helios_evidence.py): answer a free-text question from the sourced claims, or
        say plainly that the library has no answer. Read-only over committed artifacts; nothing is persisted and
        nothing leaves the machine."""
        try:
            data = self._body()
            payload = json.loads(data.decode("utf-8")) if data else {}
        except (ValueError, WorkspaceRefused) as error:
            self._json(400, {"error": str(error)})
            return
        query = payload.get("query") if isinstance(payload, dict) else None
        if not isinstance(query, str) or not query.strip():
            self._json(400, {"error": "Provide a 'query' (a question in plain words)."})
            return
        if len(query) > 600:
            self._json(400, {"error": "The question is too long (600 characters at most)."})
            return
        domain = payload.get("domain") or None
        if domain is not None and domain not in hev.load_library()["domains"]:
            self._json(400, {"error": f"Unknown domain {domain!r}."})
            return
        self._json(200, hev.search(query, k=5, domain=domain, primary_only=payload.get("primary_only") is True))

    def _helios_display_recognition_import(self):
        """Display-vs-recognition import (src/helios_display_recognition.py): assemble an UPLOADED case
        (its own case id, patient, specimen and source) into the evidence matrix. Every measurement is
        bound to (patient, specimen, source); records that do not match are rejected, conflicts are
        reported, and foreign killing groups are dropped. Read-only; nothing is persisted."""
        try:
            data = self._body()
            bundle = json.loads(data.decode("utf-8")) if data else {}
        except (ValueError, WorkspaceRefused) as error:
            self._json(400, {"error": str(error)})
            return
        if not isinstance(bundle, dict) or not bundle:
            self._json(400, {"error": "Upload a JSON object with rna / display / tcell records."})
            return
        try:
            matrix = hdr.assemble_bundle(bundle)
            self._json(200, hdr.product_payload(matrix))
        except hdr.ImportRefused as error:
            self._json(400, {"error": str(error)})
        except (ValueError, KeyError, TypeError, AttributeError) as error:
            self._json(400, {"error": f"Could not assemble the uploaded case: {error}"})

    def _helios_case(self, action):
        """The real-case spine (src/helios_case.py): carry a researcher's own coded case through
        rank -> plan -> lock -> export -> score. Every request is parsed in memory and not stored; nothing is
        fitted and no session is changed. Unlike the HX-014 demo handler above, the case identity (case id,
        candidate ids, sample source, cancer type, gene, endpoint, dose, exposure, model version, units) is
        carried through every step, and export filenames are derived from the researcher's case id."""
        try:
            data = self._body()
            payload = json.loads(data.decode("utf-8")) if data else {}
        except (ValueError, WorkspaceRefused) as error:
            self._json(400, {"error": str(error)})
            return
        try:
            if action == "template":
                self._json(200, {
                    "candidates_csv": hcase.template_candidates_csv(),
                    "profile_json": hcase.template_profile_json(),
                    "sample_sources": list(hcase.SAMPLE_SOURCES),
                    "model_version": hcase.MODEL_VERSION, "effect_unit": hcase.EFFECT_UNIT,
                    "default_constraints": hcase.DEFAULT_CONSTRAINTS})
                return
            if action == "parse":
                # Turn uploaded candidate/profile text into case fields, reporting row-level errors, so the
                # browser can preview the parsed case before ranking. Nothing is ranked here.
                out = {}
                if "candidates_text" in payload:
                    rows, errs = hcase.parse_candidates_csv(payload["candidates_text"])
                    out["candidates"], out["candidate_errors"] = rows, errs
                if "profile_text" in payload:
                    prof, perrs = hcase.parse_profile(payload["profile_text"])
                    out["profile"], out["profile_errors"] = prof, perrs
                self._json(200, out)
                return

            case, errors = hcase.normalize_case(payload.get("case") or payload)
            if errors:
                self._json(400, {"error": "The case has problems", "case_errors": errors})
                return
            if not (h2.LOCAL / "model.npz").exists():
                # A fresh checkout has no fitted model. Ranking degrades to a clear message, but the manual
                # path (unsupported samples) still works, so plan/lock/export/score stay available.
                model_built = False
            else:
                model_built = True

            if action == "rank":
                doc = hcase.rank(case)
                doc["model_built"] = model_built
                self._json(200, doc)
                return
            if action == "plan":
                doc = hcase.rank(case)
                plan = hcase.plan(case, doc, overrides=payload.get("overrides"),
                                  base_shortlist=payload.get("base_shortlist"))
                self._json(200, {"model_built": model_built, "ranking": doc, "plan": plan})
                return
            if action == "lock":
                doc = hcase.rank(case)
                plan = hcase.plan(case, doc, overrides=payload.get("overrides"),
                                  base_shortlist=payload.get("base_shortlist"))
                lock = hcase.lock(case, plan, version=int(payload.get("version", 1)),
                                  previous=payload.get("previous"))
                exports = hcase.exports(case, doc, plan, lock_doc=lock)
                self._json(200, {"model_built": model_built, "plan": plan, "lock": lock, "exports": exports})
                return
            if action == "score":
                lock = payload.get("lock")
                if not lock:
                    self._json(400, {"error": "score needs the lock it is matched against"})
                    return
                self._json(200, hcase.score(case, lock, payload.get("outcomes") or {}))
                return
            self._json(404, {"error": "Not found"})
        except ValueError as error:
            self._json(400, {"error": str(error)})
        except Exception as error:  # a malformed request should not take the workspace down
            self._json(400, {"error": f"Could not process this case: {error}"})

    def _gene_response(self, workspace, path, query):
        """Uploads of the gene-response view. A file is stored with the session's uploads and parsed; nothing is
        fitted and the comparison session is not changed."""
        try:
            data = self._body()
            with workspace.lock:
                view, session = workspace.gene_response, workspace.session
                if path.endswith("/upload"):
                    kind = (query.get("kind") or [""])[0]
                    name = (query.get("name") or ["upload"])[0]
                    action = {"manifest": view.set_manifest, "expression": view.set_expression,
                              "candidates": view.set_candidates}.get(kind)
                    if action is None:
                        raise WorkspaceRefused(f"Unknown upload kind '{kind}'")
                    if not data:
                        raise WorkspaceRefused("The uploaded file is empty")
                    action(data, name)                       # a refused file is not kept
                    view.files[kind] = session._file(session._store(data, name), name)
                    session._note(f"Gene response: {kind} file {name} read.")
                elif path.endswith("/example"):
                    view.load_example()
                elif path.endswith("/clear"):
                    view.clear()
                else:
                    self._json(404, {"error": "Not found"})
                    return
                self._json(200, view.state())
        except (gr_view.GeneResponseRefused, WorkspaceRefused) as error:
            self._json(409, {"error": str(error)})

    # -- independent expert review (src/helios_review.py) ------------------------------------------------
    def _review_obj(self):
        server = self.server
        with server.review_lock:
            if server.review is None:
                server.review = server.review_factory()
            return server.review

    def _review(self, url, payload):
        """Expert review of the evidence-library-2 benchmark. Reviewers see one blinded packet at a time;
        automated answer keys are never served here. Writes go to the append-only, hash-chained history."""
        q = {k: v[0] for k, v in urllib.parse.parse_qs(url.query).items()}
        route = url.path[len("/api/review/"):]
        # Reviewer actions need the personal access code issued at registration (header X-QHL-Access-Code).
        # Coordinator actions are not served here at all: they are command-line only.
        rid = str(self.headers.get("X-QHL-Reviewer") or q.get("reviewer")
                  or (payload or {}).get("reviewer") or "").strip().lower()
        code = self.headers.get("X-QHL-Access-Code") or ""
        try:
            rv = self._review_obj()
            if payload is None:
                if route == "state":
                    st = rv.state()
                    out = {"study": rv.study, "progress": rv.progress(), "chain": st["chain"],
                           "reviewers": [{"reviewer_id": k, "name": r["name"], "field": r["field_of_expertise"],
                                          "verified": bool(r.get("verified"))} for k, r in st["reviewers"].items()],
                           "me": None, "guide": {"labels": hrev.LABEL_GUIDE, "verdict_rule": hrev.VERDICT_RULE,
                                                  "question_issues": list(hrev.QUESTION_ISSUES)}}
                    if rid and code:
                        me = rv.authenticate(rid, code)
                        out["me"] = {k: me.get(k) for k in ("reviewer_id", "name", "highest_degree",
                                                            "field_of_expertise", "verified")}
                        out["queue"] = rv.queue(rid, 25)
                        out["my_reviews"] = sorted(qid for qid, v in st["reviews"].items() if rid in v)
                        out["assigned_to_me"] = sorted(x for x, a in st["assigned"].items()
                                                       if a["adjudicator"] == rid
                                                       and rv.status(st, x) == "disagreement")
                    self._json(200, out)
                elif route == "packet":
                    rv.authenticate(rid, code)
                    self._json(200, rv.reviewer_view(rid, q.get("qid") or ""))
                elif route == "disagreements":
                    rv.authenticate(rid, code)
                    self._json(200, {"disagreements": rv.disagreements(rid)})
                elif route == "agreement":
                    self._json(200, rv.agreement_public())
                elif route == "history":
                    self._json(200, rv.history_view())
                else:
                    self._json(404, {"error": "Not found"})
                return
            if route == "register":
                self._json(200, {"registered": rv.register(payload)})
                return
            if route not in ("submit", "correct", "adjudicate"):
                self._json(404, {"error": "Not found"})
                return
            rv.authenticate(rid, code)
            action = {"submit": rv.submit, "correct": rv.correct, "adjudicate": rv.adjudicate}[route]
            self._json(200, {"recorded": action(rid, str(payload.get("qid") or ""), payload)["hash"]})
        except hrev.NotAuthorised as error:
            self._json(401, {"error": str(error)})
        except hrev.ReviewRefused as error:
            status = 503 if "consistent judging inputs" in str(error) else 409
            self._json(status, {"error": str(error)})
        except SystemExit as error:   # integrity module refusing (missing library or cache)
            self._json(503, {"error": str(error)})
        except FileNotFoundError as error:
            self._json(503, {"error": f"The review material is not in this checkout ({Path(str(error.filename)).name})."})

    # -- researcher cases (src/screen_case.py) ----------------------------------------------------------------
    def _cases(self, method, url):
        """Cases for partner validation 1. The role in use (header X-QHL-Role) decides what is shown: the laboratory
        and plate readers never receive the picks before the result exists (blinded-workflow.md)."""
        store = self.server.cases
        q = {k: v[0] for k, v in urllib.parse.parse_qs(url.query).items()}
        role = (self.headers.get("X-QHL-Role") or q.get("role") or "lab").strip()
        parts = [p for p in url.path[len("/api/cases"):].split("/") if p]
        try:
            if method == "GET":
                if not parts:
                    self._json(200, {"cases": store.list(), "bundle": store.bundle(), "roles": sc.ROLES,
                                     "hypothesis": sc.HYPOTHESIS, "site": store.site(), "sites": sc.SITES})
                elif parts == ["template.zip"]:
                    self._send(200, sc.example_template(), "application/zip",
                               [("Content-Disposition", 'attachment; filename="SYNTHETIC-practice-files.zip"')])
                elif len(parts) == 1:
                    with store.lock:
                        self._json(200, store.get(parts[0]).view(role, store.bundle()))
                elif len(parts) == 2 and parts[1] == "export":
                    with store.lock:
                        case = store.get(parts[0])
                        case.check_role(role)
                        name, data = case.export(role, store.bundle())
                    self._send(200, data, "application/zip", [("Content-Disposition", f'attachment; filename="{name}"')])
                elif len(parts) == 2 and parts[1] == "plate-map.csv":
                    with store.lock:
                        case = store.get(parts[0])
                        case.check_role(role)
                        name, data = case.plate_map_file()
                    self._send(200, data, "text/csv; charset=utf-8", [("Content-Disposition", f'attachment; filename="{name}"')])
                elif len(parts) == 2 and parts[1] == "practice-outcomes.csv":
                    with store.lock:
                        name, data = store.get(parts[0]).practice_outcomes(role)
                    self._send(200, data, "text/csv; charset=utf-8", [("Content-Disposition", f'attachment; filename="{name}"')])
                elif len(parts) == 3 and parts[1] == "transfer":
                    with store.lock:
                        case = store.get(parts[0])
                        case.check_role(role)
                        name, data = case.transfer(parts[2], role)
                    self._send(200, data, "application/zip", [("Content-Disposition", f'attachment; filename="{name}"')])
                else:
                    self._json(404, {"error": "Not found"})
                return
            raw = self._body()
            if parts == ["site"]:
                payload = json.loads(raw.decode("utf-8") or "{}")
                store.set_site(payload.get("site"))
                self._json(200, {"site": store.site(), "cases": store.list()})
                return
            if parts == ["import"] or (len(parts) == 2 and parts[1] == "import"):
                case, note = store.import_transfer(raw, parts[0] if len(parts) == 2 else None)
                with store.lock:
                    use = role if role in case.allowed_roles else case.allowed_roles[0]
                    self._json(200, dict(case.view(use, store.bundle()), notice=note))
                return
            if parts == ["new"] or parts == ["example"]:
                payload = json.loads(raw.decode("utf-8") or "{}")
                case = (store.create(payload.get("title"), payload.get("description"), bool(payload.get("synthetic"))) if parts == ["new"]
                        else store.example(bool(payload.get("fresh"))))
                with store.lock:
                    self._json(200, case.view(role, store.bundle()))
                return
            if len(parts) != 2:
                self._json(404, {"error": "Not found"})
                return
            action = parts[1]
            with store.lock:
                case = store.get(parts[0])
                case.check_role(role)
                bundle = store.bundle()
                if action == "upload":
                    case.upload(q.get("file") or "", raw, role)
                else:
                    payload = json.loads(raw.decode("utf-8") or "{}") if action != "release" else None
                    if action == "save":
                        case.save(payload.get("title"), payload.get("description"), payload.get("texts"))
                    elif action == "check":
                        case.check(bundle, role)
                    elif action == "lock":
                        case.make_lock(bundle, role)
                    elif action == "receipt":
                        case.receipt(role, payload.get("timestamp_ref"))
                    elif action == "release":
                        case.release(role, raw or None)
                    elif action == "score":
                        case.score(role)
                    else:
                        self._json(404, {"error": "Not found"})
                        return
                self._json(200, case.view(role, bundle))
        except sc.NotAllowed as error:
            self._json(403, {"error": str(error)})
        except sc.CaseError as error:
            self._json(409, {"error": str(error)})
        except (ValueError, UnicodeDecodeError, WorkspaceRefused) as error:
            self._json(400, {"error": f"Could not read the request: {error}"})

    # -- Zhao held-out evaluation (src/zhao_record.py; reads the IMMUTABLE record) ------------------------------
    def _vaccine_zhao_eval(self, url):
        """The pre-registered held-out evaluation (Zhao 2026), served from a persistent, fingerprinted record.
        Opening the page, switching patients or refreshing NEVER retrains or rescores: the first request builds
        the record once (if absent) and every request reads it. Returns the headline coverage@3 numbers, the
        exploratory diagnostics, the default method, the neutral patient table with category filters, and one
        selected patient's frozen shortlists with recovered outcomes and source-row traces. Degrades to the plan
        + 'data not present' when the licensed workbook is absent."""
        import zhao_record as zrec
        import zhao_eval as zeval
        q = urllib.parse.parse_qs(url.query)
        patient = (q.get("patient") or [None])[0]
        category = (q.get("category") or [None])[0]
        try:
            self._json(200, zrec.page_payload(patient=patient, category=category))
        except Exception as exc:  # pragma: no cover - importer/model guardrails return structured payloads
            self._json(200, {"available": False, "reason": f"evaluation unavailable: {exc}",
                             "plan": zeval.plan()})

    def _vaccine_tg4050(self, url):
        """Authentic TG4050 paired-vaccine measurements (Nat. Commun. 2026), served from Supplementary Data 1
        in the evidence viewer. Returns the reconciliation (387/13-MVA/374), the preserved Figure 3 '362'
        discrepancy, the baseline-vs-D64 evidence summary and per-patient targets, the pretreatment-join
        feasibility verdict, and the precise data request. No peptide sequences are returned. Degrades to the
        'pending — workbook not present' payload when the licensed workbook is absent."""
        import tg4050 as tg
        q = urllib.parse.parse_qs(url.query)
        patient = (q.get("patient") or [None])[0]
        try:
            self._json(200, tg.page_payload(patient=patient))
        except Exception as exc:  # pragma: no cover - importer guardrails return structured payloads
            self._json(200, {"available": False, "reason": f"TG4050 measurements unavailable: {exc}"})

    def _vaccine_zhao_diag(self, url):
        """Model diagnostics for the Zhao recognition ranker (Part 5): learned weights, zero-weight features,
        weight stability across dev folds, missing-data sensitivity, dev train-vs-validation, baselines, and
        the learning + immutability integrity tests. Built once and cached under .data-cache/ (git-ignored);
        the page reads the cache. All refitting uses development patients only — the held-out set stays closed."""
        import zhao_diag as zdiag
        try:
            self._json(200, zdiag.page_diagnostics())
        except Exception as exc:  # pragma: no cover - guardrails return structured payloads
            self._json(200, {"available": False, "reason": f"model diagnostics unavailable: {exc}"})

    # -- sample map (src/sample_map.py) -----------------------------------------------------------------------
    def _sample_map(self, method, url):
        """Compare two drafts across the specimens that were sampled. Synthetic records only. A comparison is
        its own object under the work folder; cases are read through their own view and never written."""
        maps, cases = self.server.sample_maps, self.server.vaccine_cases
        parts = [p for p in url.path[len("/api/sample-map"):].split("/") if p]
        try:
            if method == "GET":
                if not parts:
                    self._json(200, {"maps": maps.list(), "linkable_cases": smap.eligible_cases(cases)})
                elif parts == ["template.csv"]:
                    self._send(200, smap.example_csv().encode("utf-8"), "text/csv; charset=utf-8",
                               [("Content-Disposition", 'attachment; filename="Helios-Synthetic.csv"')])
                elif parts == ["crosswalk-template"]:
                    self._json(200, smap.crosswalk_template(cases))
                elif len(parts) == 1:
                    self._json(200, maps.view(parts[0], cases))
                else:
                    self._json(404, {"error": "Not found"})
                return
            payload = json.loads(self._body().decode("utf-8") or "{}")
            if parts == ["example"]:
                self._json(200, maps.view(maps.open_example()["map_id"], cases))
            elif parts == ["import"]:
                self._json(200, maps.view(maps.import_csv(payload)["map_id"], cases))
            elif parts == ["link"]:
                self._json(200, maps.view(maps.link(cases, payload)["map_id"], cases))
            elif len(parts) == 2 and parts[1] == "drafts":
                self._json(200, maps.save_draft(parts[0], payload))
            elif len(parts) == 2 and parts[1] == "export":
                self._json(200, maps.export(parts[0], payload))
            else:
                self._json(404, {"error": "Not found"})
        except smap.MapError as error:
            self._json(409, {"error": str(error)})
        except WorkspaceRefused as error:
            self._json(409, {"error": str(error)})
        except (ValueError, UnicodeDecodeError):
            # No detail: a parser message could repeat part of an upload.
            self._json(400, {"error": "Could not read the request."})

    # -- vaccine cases (src/vaccine_case.py) ------------------------------------------------------------------
    def _vaccine_cases(self, method, url):
        """Tumour-vaccine cases: open a real published example or a synthetic demo, create a coded case, import
        tumour-RNA / T-cell evidence, see the four immune questions per candidate, compare shortlists where
        supported, lock the picks and export. Private files live under the work dir; nothing is committed."""
        store = self.server.vaccine_cases
        parts = [p for p in url.path[len("/api/vaccine-cases"):].split("/") if p]
        try:
            if method == "GET":
                if not parts and url.query == "studio=1":
                    self._json(200, {"cases": store.list()})
                elif not parts:
                    self._json(200, {"cases": store.list(), "published": vcase.published_examples(),
                                     "authentic": vcase.authentic_examples(),
                                     "has_demo_model": bool(vcase.load_demo_model()),
                                     "has_real_model": bool(vcase.load_real_model()),
                                     "templates": vcase.templates_doc(),
                                     "questions": vcase.QUESTIONS})
                elif len(parts) == 2 and parts[1] == "studio":
                    import studio_drafts
                    self._json(200, studio_drafts.load(store.open(parts[0])))
                elif parts == ["templates"]:
                    self._json(200, {"templates": vcase.templates_doc()})
                elif len(parts) == 2 and parts[0] == "template":
                    # Downloadable template: /api/vaccine-cases/template/<kind>.<csv|json>
                    base, _, ext = parts[1].rpartition(".")
                    if ext not in ("csv", "json"):
                        self._json(404, {"error": "template must be .csv or .json"})
                        return
                    text = vcase.template_text(base, ext)
                    ctype = "text/csv" if ext == "csv" else "application/json"
                    self._send(200, text.encode("utf-8"), ctype,
                               [("Content-Disposition", f'attachment; filename="qhl-{base}-template.{ext}"')])
                elif len(parts) == 1:
                    self._json(200, store.open(parts[0]).view())
                elif len(parts) == 2 and parts[1] == "record":
                    case = store.open(parts[0])
                    data = json.dumps(case.export_record(), indent=1, default=str).encode("utf-8")
                    name = f"{case.case_id}-vaccine-case-record.json"
                    self._send(200, data, "application/json",
                               [("Content-Disposition", f'attachment; filename="{name}"')])
                else:
                    self._json(404, {"error": "Not found"})
                return
            raw = self._body()
            payload = json.loads(raw.decode("utf-8") or "{}")
            if parts == ["studio-import"]:
                import qhl_studio
                import studio_drafts
                self._json(200, studio_drafts.present(qhl_studio.ingest(store, payload)))
                return
            if len(parts) == 2 and parts[1] == "studio-drafts":
                import studio_drafts
                self._json(200, studio_drafts.save(store.open(parts[0]), payload))
                return
            if len(parts) == 2 and parts[1] == "studio-ask":
                # Literature retrieval and case-record questions for Studio. Retrieval has no weight in how
                # targets are ordered; this route never touches the ranking or the draft.
                import studio_research
                if not isinstance(payload, dict):
                    raise ValueError("Expected a Studio question.")
                # Keep the case existence check for every mode, but never recompute a
                # shortlist or pass a private case view to a public-library question.
                case = store.open(parts[0])
                view = {}
                ids = None
                if payload.get("kind") == "gaps":
                    view = case.view()
                    # Omitted or [] means the entire case. Never silently widen or truncate a draft.
                    ids = payload.get("ids", [])
                    if not isinstance(ids, list):
                        raise ValueError("Expected a list of target IDs.")
                    known = {row["candidate_id"] for row in view["matrix"]["candidates"]}
                    if (len(ids) > len(known) or any(not isinstance(i, str) or i not in known for i in ids)
                            or len(set(ids)) != len(ids)):
                        raise ValueError("Choose each target at most once from this case.")
                self._json(200, studio_research.ask(
                    view, payload.get("kind"), question=payload.get("question"), ids=ids))
                return
            if parts == ["create"]:
                case = store.create(title=payload.get("title") or "Untitled case",
                                    patient=payload.get("patient") or payload.get("title") or "patient",
                                    tumour_type=payload.get("tumour_type", ""),
                                    specimen=payload.get("specimen", ""),
                                    specimen_type=payload.get("specimen_type", ""),
                                    collection_time=payload.get("collection_time", ""),
                                    description=payload.get("description", ""),
                                    synthetic=bool(payload.get("synthetic")),
                                    study_mode=payload.get("study_mode"))
                self._json(200, case.view())
                return
            if len(parts) == 2 and parts[1] == "set-study-mode":
                case = store.open(parts[0])
                note = case.set_study_mode(payload.get("study_mode"))
                self._json(200, dict(case.view(), notice=note))
                return
            if parts == ["open-published"]:
                self._json(200, store.open_published(payload.get("key")).view())
                return
            if parts == ["open-demo"]:
                self._json(200, store.open_synthetic_demo().view())
                return
            if parts == ["open-authentic"]:
                # Open the authentic Sahin et al., 2026 post-vaccination case through the normal page. On a
                # clean install the licensed workbook is absent: return 200 with the documented pending steps
                # (available:false) rather than an error, so the researcher sees exactly how to supply it.
                import sahin2026 as _sahin
                try:
                    case, _report = _sahin.open_authentic(store, patient=payload.get("patient")
                                                           or _sahin.AUTHENTIC_PATIENT)
                    self._json(200, dict(case.view(), available=True))
                except _sahin.WorkbookUnavailable as exc:
                    self._json(200, exc.payload)
                return
            if len(parts) == 2 and parts[1] == "import":
                case = store.open(parts[0])
                note = case.import_json(payload.get("kind"), payload.get("data") or {},
                                        reason=payload.get("reason"))
                self._json(200, dict(case.view(), notice=note))
                return
            if len(parts) == 2 and parts[1] == "import-csv":
                case = store.open(parts[0])
                note = case.import_csv(payload.get("kind"), payload.get("text") or "",
                                       reason=payload.get("reason"))
                self._json(200, dict(case.view(), notice=note))
                return
            if len(parts) == 2 and parts[1] == "record-ranking":
                case = store.open(parts[0])
                note = case.record_ranking(payload.get("ranking") or payload.get("case_ranking") or [],
                                           note=payload.get("note"))
                self._json(200, dict(case.view(), notice=note))
                return
            if len(parts) == 2 and parts[1] == "freeze-ranking":
                case = store.open(parts[0])
                note = case.freeze_ranking(endpoint=payload.get("endpoint"),
                                           comparators=payload.get("comparators"))
                self._json(200, dict(case.view(), notice=note))
                return
            if len(parts) == 2 and parts[1] == "import-outcomes":
                case = store.open(parts[0])
                note = case.import_outcomes(payload.get("data") or {}, reason=payload.get("reason"))
                self._json(200, dict(case.view(), notice=note))
                return
            if len(parts) == 2 and parts[1] == "lock":
                case = store.open(parts[0])
                case.lock_shortlist()
                self._json(200, case.view())
                return
            self._json(404, {"error": "Not found"})
        except vcase.CaseError as error:
            self._json(409, {"error": str(error)})
        except (ValueError, UnicodeDecodeError) as error:
            self._json(400, {"error": f"Could not read the request: {error}"})

    def _receive_archive(self, folder):
        """Stream the request body to a file in the local work folder, hashing it on the way. Nothing else."""
        import hashlib
        length = int(self.headers.get("Content-Length") or 0)
        if length <= 0:
            raise WorkspaceRefused("No file was received")
        if length > MAX_ARCHIVE_BYTES:
            self.close_connection = True
            raise WorkspaceRefused(f"The file is larger than {MAX_ARCHIVE_BYTES // (1024 * 1024)} MB; the official "
                                   "GDSC2 8.5 archive is 117 MB")
        folder.mkdir(parents=True, exist_ok=True)
        path = folder / f"incoming-{secrets.token_hex(6)}.zip"
        digest, remaining = hashlib.sha256(), length
        with open(path, "wb") as handle:
            while remaining:
                block = self.rfile.read(min(remaining, 1 << 20))
                if not block:
                    break
                handle.write(block)
                digest.update(block)
                remaining -= len(block)
        if remaining:
            path.unlink(missing_ok=True)
            raise WorkspaceRefused("The file arrived incomplete")
        return path, digest.hexdigest()

    def _import_published(self, workspace, query):
        name = (query.get("name") or ["archive.zip"])[0]
        path = None
        try:
            path, digest = self._receive_archive(workspace.work_dir / "published" / "incoming")
            session_dir = new_session_dir(workspace.work_dir)
            session = import_published_archive(workspace.models, path, session_dir, workspace.work_dir,
                                               sha256=digest, name=Path(name).name)
            with workspace.lock:
                workspace.session = session
                self._json(200, workspace.session.state())
        except (WorkspaceRefused, ValueError) as error:
            import published_example as pe
            with workspace.lock:
                self._json(409 if isinstance(error, (WorkspaceRefused, pe.ImportRefused)) else 400,
                           {"error": str(error), "state": workspace.session.state()})
        finally:
            if path is not None:
                path.unlink(missing_ok=True)

    def do_POST(self):  # noqa: N802
        if not self._allowed(True):
            return
        workspace = self.server.workspace
        url = urllib.parse.urlsplit(self.path)
        query = urllib.parse.parse_qs(url.query)
        if url.path == "/api/published/import":
            self._import_published(workspace, query)
            return
        if url.path == "/api/cycle/predict":
            self._cycle_predict(workspace, query)
            return
        if url.path.startswith("/api/gene-response/"):
            self._gene_response(workspace, url.path, query)
            return
        if url.path == "/api/helios/rank":
            self._helios_rank()
            return
        if url.path == "/api/helios/plan":
            self._helios_plan()
            return
        if url.path.startswith("/api/helios/case/"):
            self._helios_case(url.path[len("/api/helios/case/"):])
            return
        if url.path == "/api/helios/neo/explain":
            self._helios_neo()
            return
        if url.path == "/api/helios/biology/answer":
            self._helios_biology()
            return
        if url.path == "/api/helios/evidence/search":
            self._helios_evidence_search()
            return
        if url.path == "/api/helios/evidence2/interpret":
            self._helios_evidence2_interpret()
            return
        if url.path == "/api/helios/evidence2/retrieve":
            self._helios_evidence2_retrieve()
            return
        if url.path == "/api/cases" or url.path.startswith("/api/cases/"):
            self._cases("POST", url)
            return
        if url.path == "/api/vaccine-cases" or url.path.startswith("/api/vaccine-cases/"):
            self._vaccine_cases("POST", url)
            return
        if url.path == "/api/sample-map" or url.path.startswith("/api/sample-map/"):
            self._sample_map("POST", url)
            return
        if url.path.startswith("/api/review/"):
            try:
                payload = json.loads(self._body().decode("utf-8") or "{}")
            except (ValueError, WorkspaceRefused):
                self._json(400, {"error": "Send a JSON object."})
                return
            self._review(url, payload if isinstance(payload, dict) else {})
            return
        if url.path == "/api/helios/display-recognition/import":
            self._helios_display_recognition_import()
            return
        try:
            data = self._body()
            with workspace.lock:
                session = workspace.session
                if url.path == "/api/upload":
                    kind = (query.get("kind") or [""])[0]
                    name = (query.get("name") or ["upload"])[0]
                    action = {"drug": session.add_drug_file, "samples": session.set_samples,
                              "expression": session.set_expression, "plate": session.set_plate,
                              "outcomes": session.set_outcomes}.get(kind)
                    if action is None:
                        raise WorkspaceRefused(f"Unknown upload kind '{kind}'")
                    if not data:
                        raise WorkspaceRefused("The uploaded file is empty")
                    action(data, name)
                else:
                    payload = json.loads(data.decode("utf-8")) if data else {}
                    if url.path == "/api/drug-id":
                        session.add_drug_identifier(payload.get("identifier"))
                    elif url.path == "/api/seal":
                        session.seal_predictions()
                    elif url.path == "/api/mode":
                        session.set_mode(bool(payload.get("blinded")))
                    elif url.path == "/api/gene-key":
                        session.set_gene_key(payload.get("gene_key"))
                    elif url.path == "/api/reset":
                        workspace.reset(None if session.published else session.blinded)
                    elif url.path == "/api/example":
                        fresh = workspace.reset(None if session.published else session.blinded)
                        load_example(fresh, example_dir(workspace.models, workspace.work_dir),
                                     payload.get("variant") or "complete")
                    elif url.path == "/api/published":
                        workspace.session = load_published(workspace.models, new_session_dir(workspace.work_dir),
                                                           work_dir=workspace.work_dir)
                    else:
                        self._json(404, {"error": "Not found"})
                        return
                self._json(200, workspace.session.state())
        except WorkspaceRefused as error:
            with workspace.lock:
                self._json(409, {"error": str(error), "state": workspace.session.state()})
        except (IntakeError, kb.BundleError, eb.InferenceRefused, ValueError) as error:
            with workspace.lock:
                self._json(400, {"error": str(error), "state": workspace.session.state()})


class LoopbackServer(ThreadingHTTPServer):
    """``ThreadingHTTPServer`` without the host-name lookup in ``server_bind``.

    ``http.server.HTTPServer.server_bind`` asks ``socket.getfqdn`` for the bound address's full name. On
    some macOS networks that reverse lookup waits for a timeout first: 35 s on GitHub's macOS runner, on
    every launch, before the page could load. Only CGI handlers use the name, and the workspace has none.
    """

    def server_bind(self):
        socketserver.TCPServer.server_bind(self)
        self.server_name, self.server_port = self.server_address[:2]


def review_factory(study="benchmark", store=None):
    """The review study the /review page serves: the benchmark (default) or the separate expert-review pilot."""
    if study == "pilot-1":
        import helios_review_pilot as pilot
        return lambda: pilot.PilotReview(store or pilot.STORE)
    return lambda: hrev.Review(store or hrev.STORE)


def make_server(models, host="127.0.0.1", port=8765, work_dir=WORK_DIR, blinded=True, review_study="benchmark",
                bundle=None, site=None):
    """A server bound to loopback. Any other host is refused before a socket is opened."""
    if host not in LOOPBACK_HOSTS:
        raise WorkspaceRefused(f"The workspace binds to loopback only; '{host}' is refused. Uploads stay on "
                               "this machine.")
    server = LoopbackServer(("127.0.0.1" if host == "localhost" else host, port), Handler)
    server.daemon_threads = True
    server.workspace = Workspace(models, work_dir, blinded)
    server.review_store = hrev.STORE
    server.review_factory = review_factory(review_study)
    server.review = None
    server.review_lock = threading.Lock()
    server.cases = sc.CaseStore(Path(work_dir) / "cases", bundle)
    if site:
        server.cases.set_site(site)
    server.vaccine_cases = vcase.VaccineCaseStore(Path(work_dir) / "vaccine-cases")
    # Comparisons across specimens live in their own folder and never write to a case.
    server.sample_maps = smap.SampleMapStore(Path(work_dir) / "sample-maps")
    return server


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------
def run_predict(models, drugs, samples, expression, plate, outcomes, out_dir, blinded=True, gene_key="entrez"):
    """The page's computation from the command line. Writes ``state.json`` and ``predictions.csv``."""
    out_dir = Path(out_dir)
    session = Session(models, out_dir, blinded)
    for item in drugs or ():
        if Path(item).exists():
            session.add_drug_file(Path(item).read_bytes(), Path(item).name)
        else:
            session.add_drug_identifier(item)
    if samples:
        session.set_samples(Path(samples).read_bytes(), Path(samples).name)
    if expression:
        session.set_expression(Path(expression).read_bytes(), Path(expression).name)
    session.set_gene_key(gene_key)
    if plate:
        session.set_plate(Path(plate).read_bytes(), Path(plate).name)
    if outcomes:
        if blinded:
            session.seal_predictions()
        session.set_outcomes(Path(outcomes).read_bytes(), Path(outcomes).name)
    state = session.state()
    rows = prediction_rows(session.compute())
    (out_dir / "state.json").write_text(json.dumps(state, indent=1, allow_nan=False), encoding="utf-8")
    write_predictions_csv(rows, out_dir / "predictions.csv")
    return session, state, rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--models", choices=("auto", "frozen", "synthetic-demo"), default="auto",
                        help="auto uses the frozen checkpoints when they are on this machine")
    parser.add_argument("--work-dir", default=str(WORK_DIR), help="where sessions and uploads are kept (local)")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("serve", help="start the local page")
    p.add_argument("--host", default="127.0.0.1", help="loopback only; anything else is refused")
    p.add_argument("--port", type=int, default=8765)
    p.add_argument("--open-mode", action="store_true", help="start with blinded mode off")
    p.add_argument("--review-study", choices=("benchmark", "pilot-1"), default="benchmark",
                   help="which expert-review study /review serves (pilot-1 never produces answer keys)")
    p.add_argument("--bundle", help="the frozen cell-pick model bundle for real cases (default "
                                    ".data-cache/cell-pick-1/bundle when present)")
    p.add_argument("--site", choices=("lab", "coordinator"),
                   help="which side of a two-install study this install is (it can also be chosen on /cases)")
    p = sub.add_parser("example", help="write the example files for the loaded checkpoint")
    p.add_argument("--out", required=True)
    p = sub.add_parser("published", help="the published GDSC2 experiment, computed as the page shows it")
    p.add_argument("--out", required=True)
    p.add_argument("--archive", help="the official GDSC2 8.5 raw-data archive, to import first (checked by SHA-256)")
    p = sub.add_parser("predict", help="the page's computation, from the command line")
    p.add_argument("--drug", action="append", default=[], help="SMILES/SDF file or catalog identifier; repeatable")
    p.add_argument("--samples")
    p.add_argument("--expression")
    p.add_argument("--plate")
    p.add_argument("--outcomes")
    p.add_argument("--gene-key", choices=("entrez", "symbol"), default="entrez")
    p.add_argument("--open-mode", action="store_true", help="do not seal before reading outcomes")
    p.add_argument("--out", required=True)
    sub.add_parser("models", help="describe the loaded checkpoint")
    p = sub.add_parser("compare", help="the Compare tab's JSON: one drug, two cell models at one dose")
    p.add_argument("--load", choices=("none", "synthetic", "published"), default="none",
                   help="the session to read viability from (cycling fraction needs none)")
    p.add_argument("--archive", help="with --load published: the official GDSC2 8.5 archive, imported first")
    p.add_argument("--options", action="store_true", help="list the drugs, endpoints and doses instead")
    p.add_argument("--drug")
    p.add_argument("--endpoint", choices=tuple(compare_view.ENDPOINTS))
    p.add_argument("--dose", help="the dose id the page shows (viability: compound|dose|exposure; cycling: µM)")
    p.add_argument("--a", help="cell model A (sample code or Cellosaurus id)")
    p.add_argument("--b", help="cell model B")
    p.add_argument("--svg", action="store_true", help="keep the 2D structure drawing in the output")
    args = parser.parse_args(argv)
    try:
        models = load_models(args.models, args.work_dir)
        if args.command == "serve":
            server = make_server(models, args.host, args.port, args.work_dir, blinded=not args.open_mode,
                                 review_study=args.review_study, bundle=args.bundle, site=args.site)
            port = server.server_address[1]
            side = server.cases.site()
            print(f"Helios researcher cases: http://127.0.0.1:{port}/cases  (start here; this machine only"
                  + (f"; {sc.SITES[side].lower()}'s install)" if side else ")"))
            print(f"Helios experiment workspace: http://127.0.0.1:{port}/")
            if side == "coordinator":                   # the coordinator needs the frozen model: say so at once
                b = server.cases.bundle()
                print(("Frozen model: verified (" + b["format"] + ")." if b["available"] else
                       "Frozen model: NOT FOUND at " + str(b["path"]) + ". Eligibility cannot be verified and no picks "
                       "can be made until it is there (or start with --bundle PATH)."), flush=True)
            else:
                threading.Thread(target=server.cases.bundle, daemon=True).start()   # verify the bundle once, early
            print(f"Models: {models.describe()['label']}")
            # Build the evidence-library index off the request path: it takes about 11 s once, and a
            # researcher should never wait for it. Studio works whether or not this succeeds.
            def _warm_library():
                import studio_research
                studio_research.warm()
            threading.Thread(target=_warm_library, daemon=True).start()
            print(f"Uploads stay in {Path(args.work_dir) / 'sessions'}. Press Ctrl+C to stop.", flush=True)
            try:
                server.serve_forever()
            except KeyboardInterrupt:
                pass
            finally:
                server.server_close()
            return 0
        if args.command == "example":
            result = write_example(models, args.out)
        elif args.command == "published":
            if args.archive:
                session = import_published_archive(models, args.archive, Path(args.out), args.work_dir)
            else:
                session = load_published(models, Path(args.out), work_dir=args.work_dir)
            state = session.state()
            rows = prediction_rows(session.compute())
            (Path(args.out) / "state.json").write_text(json.dumps(state, indent=1, allow_nan=False), encoding="utf-8")
            (Path(args.out) / "walkthrough.json").write_text(json.dumps(state["published"], indent=1, allow_nan=False),
                                                             encoding="utf-8")
            write_predictions_csv(rows, Path(args.out) / "predictions.csv")
            if not state["published"]["imported"]:
                print(json.dumps({"out": str(args.out), "imported": False,
                                  "import": state["published"]["import"]["steps"],
                                  "files": ["state.json", "walkthrough.json", "predictions.csv"]}, indent=2))
                return 0
            q2, q3 = state["published"]["q2"], state["published"]["q3"]
            result = {"out": str(args.out), "models": state["models"]["label"],
                      "measured": {q2[k]["name"]: {"log2": q2[k]["measured"]["value"],
                                                   "percent_of_vehicle": q2[k]["measured"]["percent_of_vehicle"]}
                                   for k in ("a", "b")},
                      "A_minus_B": q2["difference"], "sentence": q2["sentence"], "statements": q3["statements"],
                      "predictions": [{k: p.get(k) for k in ("model", "status", "a", "b", "difference", "ordering")}
                                      for p in q3["predictions"]],
                      "files": ["state.json", "walkthrough.json", "predictions.csv"]}
        elif args.command == "models":
            result = models.describe()
        elif args.command == "compare":
            session_dir = new_session_dir(args.work_dir)
            session = compare_session(models, args.load, session_dir, args.work_dir, args.archive)
            state = session.state()
            cell_state, literature = csv_view.CellStateData(), lit_view.LiteratureData()
            try:
                if args.options:
                    result = compare_view.options(state, cell_state, literature)
                else:
                    result = compare_view.view(state, cell_state, literature, args.drug, args.endpoint, args.dose,
                                               args.a, args.b, chembl=chembl_lookup())
                    if not args.svg and result.get("drug_evidence"):
                        result["drug_evidence"].pop("svg", None)
            except (compare_view.CompareRefused, csv_view.ViewRefused) as error:
                print(f"Refused: {error}", file=sys.stderr)
                return 2
            result["session_directory"] = str(session_dir)
        else:
            _session, state, rows = run_predict(models, args.drug, args.samples, args.expression, args.plate,
                                                args.outcomes, args.out, blinded=not args.open_mode,
                                                gene_key=args.gene_key)
            result = {"out": str(args.out), "models": state["models"]["label"],
                      "n_conditions": len(state["conditions"]),
                      "n_predicted": sum(1 for r in rows if r["status"] == "predicted"),
                      "n_withheld": sum(1 for r in rows if r["status"] == "withheld"),
                      "withheld_by_reason": dict(sorted(
                          (code, sum(1 for r in rows if r["reason_code"] == code))
                          for code in {r["reason_code"] for r in rows if r["reason_code"]})),
                      "sealed": state["seal"]["prediction_record_sha256"] if state["seal"] else None,
                      "files": ["state.json", "predictions.csv"]}
    except (WorkspaceRefused, IntakeError, kb.BundleError, eb.InferenceRefused) as error:
        print(f"Refused: {error}", file=sys.stderr)
        return 2
    except ValueError as error:
        import published_example as pe
        if not isinstance(error, pe.ImportRefused):
            raise
        print(f"Refused: {error}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
