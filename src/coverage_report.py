#!/usr/bin/env python3
"""Dataset coverage across QHL's releases, counted from the files themselves.

    python src/coverage_report.py            # writes experiments/dataset-coverage-1/{coverage.json,coverage.md,...}

For each release the report counts, at four stages (available in the release,
passed QC, entered training, held out):

- distinct verified compounds (one parent structure per source identifier;
  compounds listed by identifier are counted beside them),
- cell lines, known donors and cell lines whose donor is unknown,
- individual single-cell profiles,
- independently treated samples or wells,
- drug-dose-cell-line conditions,
- measured values of each endpoint.

Derived pair comparisons and model-generated predictions are counted in
their own columns and never added to measurements. Compounds, cell lines
and donors are deduplicated across releases (parent-structure connectivity,
DepMap model ID, DepMap patient ID), and the crosswalks keep every source
identifier. Only aggregate counts and public identifiers are written; no
outcome values leave .data-cache.

Reserved confirmation data stay sealed: CTRP v2 is counted from its
registration only (no file was obtained), and the GDSC2 8.4 release is
counted as a duplicate of 8.5.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from collections import Counter, OrderedDict, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

OUT_DIR = ROOT / "experiments" / "dataset-coverage-1"
COVERAGE_JSON = OUT_DIR / "coverage.json"
COVERAGE_MD = OUT_DIR / "coverage.md"
COMPOUND_CROSSWALK = OUT_DIR / "compound-crosswalk.csv"
CELL_CROSSWALK = OUT_DIR / "cell-line-crosswalk.csv"
FORMAT = "qhl-dataset-coverage/1"

CACHE = ROOT / ".data-cache"
PRISM = CACHE / "prism-19q4"
PRISM_REP = CACHE / "prism-19q4-replicate"
DEPMAP = CACHE / "depmap-24q4"
GDSC_META = CACHE / "studies" / "metadata-cache" / "gdsc2-raw-metadata-v2-7bc484eb0e859d58.json"
GDSC84_IDS = CACHE / "studies" / "metadata-cache" / "gdsc2-fitted-ids-GDSC2_fitted_dose_response_24Jul22-6757b6d2bda06d81.json"
GDSC85_IDS = CACHE / "studies" / "metadata-cache" / "gdsc2-fitted-ids-GDSC2_fitted_dose_response_27Oct23-f950a7027be265f8.json"
GDSC_COMPOUNDS = {"8.4": CACHE / "studies" / "gdsc" / "downloads" / "GDSC_release8.4" / "screened_compounds_rel_8.4.csv",
                  "8.5": CACHE / "studies" / "gdsc" / "downloads" / "GDSC_release8.5" / "screened_compounds_rel_8.5.csv"}
EXT = ROOT / "experiments" / "gdsc2-external-test-1"
E2_DEV = ROOT / "experiments" / "gdsc2-e2-scale-dev-1" / "result.json"
WITHIN = ROOT / "experiments" / "within-tissue-rna-1" / "result.json"
CHECKPOINT = CACHE / "checkpoints" / "qhl-hts002-equation-candidate-0.3.0-E2_expression" / "manifest.json"
CELL_STATE = ROOT / "experiments" / "tahoe-cell-state-1"
MANIFESTS = ROOT / "experiments" / "data-manifests"

STAGES = ("available", "passed_qc", "entered_training", "held_out")
COLUMNS = ("compounds_verified", "compounds_listed", "cell_lines", "donors_known", "donors_unknown",
           "single_cell_profiles", "treated_samples_or_wells", "conditions", "measured_values")
NA = "n/a"            # the quantity does not exist for this release (e.g. single-cell profiles of a bulk assay)
UNKNOWN = "unknown"   # it exists but QHL has not obtained the files to count it


def utc_now():
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def read_csv(path, opener=open):
    with opener(path, "rt", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def stage(**values):
    out = OrderedDict((c, values.get(c, NA)) for c in COLUMNS)
    extra = {k: v for k, v in values.items() if k not in COLUMNS}
    if extra:
        out["notes"] = extra
    return out


# --------------------------------------------------------------------------- shared identity

class Identity:
    """Parent structures, DepMap models and donors shared by all releases."""

    def __init__(self):
        import chembl_index as ci
        self._parent = ci.parent_inchikey
        self._cache = {}
        model = read_csv(DEPMAP / "model" / "Model.csv")
        self.patient = {r["ModelID"]: (r.get("PatientID") or "").strip() or None for r in model}
        self.rrid = {(r.get("RRID") or "").strip(): r["ModelID"] for r in model if (r.get("RRID") or "").strip()}
        self.name_of = {r["ModelID"]: r.get("CellLineName") for r in model}
        self.compounds = defaultdict(lambda: defaultdict(set))   # connectivity -> release -> {source ids}
        self.cells = defaultdict(lambda: defaultdict(set))       # depmap id (or source id) -> release -> ids

    def structure(self, smiles):
        if smiles not in self._cache:
            self._cache[smiles] = self._parent(smiles)
        return self._cache[smiles]

    def donors(self, depmap_ids, unmapped=0):
        """(known donors, cell lines whose donor is unknown) for a set of DepMap model IDs."""
        known = {self.patient.get(d) for d in depmap_ids} - {None}
        unknown = sum(1 for d in depmap_ids if not self.patient.get(d)) + unmapped
        return len(known), unknown

    def add_compound(self, connectivity, release, source_id):
        self.compounds[connectivity][release].add(source_id)

    def add_cell(self, key, release, source_id):
        self.cells[key][release].add(source_id)


# --------------------------------------------------------------------------- PRISM 19Q4 secondary (HTS002)

def prism(ident):
    import pyarrow.csv as pacsv
    release = "PRISM Repurposing secondary 19Q4 (HTS002)"
    info = read_csv(PRISM / "secondary-screen-replicate-collapsed-treatment-info.csv")
    smiles_of = {}
    for r in info:
        smiles_of.setdefault(r["broad_id"], r["smiles"])
    table = pacsv.read_csv(PRISM / "secondary-screen-replicate-collapsed-logfold-change.csv",
                           read_options=pacsv.ReadOptions(block_size=1 << 26))
    lines = [str(x) for x in table.column(0).to_pylist()]
    hts = [n for n in table.column_names[1:] if n.endswith("::HTS002")]
    values = np.column_stack([table.column(n).to_numpy(zero_copy_only=False).astype(float) for n in hts])
    measured = np.isfinite(values)
    broad_of_col = [n.split("::")[0] for n in hts]
    broad = sorted(set(broad_of_col))
    measured_lines = [l for l, any_ in zip(lines, measured.any(axis=1)) if any_]
    conn_of = {}
    for b in broad:
        key = ident.structure(smiles_of.get(b, ""))
        if key:
            conn_of[b] = key[:14]
            ident.add_compound(key[:14], release, b)
    for l in measured_lines:
        ident.add_cell(l, release, l)
    rep = read_csv(PRISM_REP / "secondary-screen-replicate-treatment-info.csv")
    rep_hts = [r for r in rep if r["screen_id"] == "HTS002"]
    treated = {r["column_name"] for r in rep_hts if r["perturbation_type"] == "experimental_treatment"}
    vehicle = {r["column_name"] for r in rep_hts if r["perturbation_type"] == "vehicle_control"}
    rep_path = PRISM_REP / "secondary-screen-logfold-change.csv"
    with open(rep_path, newline="", encoding="utf-8") as f:
        header = next(csv.reader(f))
    rep_table = pacsv.read_csv(rep_path, read_options=pacsv.ReadOptions(block_size=1 << 26),
                               convert_options=pacsv.ConvertOptions(
        include_columns=sorted(treated & set(header)),
        column_types={c: "float64" for c in treated & set(header)}))
    rep_values = sum(int(np.isfinite(rep_table.column(n).to_numpy(zero_copy_only=False).astype(float)).sum())
                     for n in rep_table.column_names)
    known, unknown = ident.donors(measured_lines)
    available = stage(
        compounds_verified=len(set(conn_of.values())), compounds_listed=len(broad), cell_lines=len(measured_lines),
        donors_known=known, donors_unknown=unknown, treated_samples_or_wells=len(treated),
        conditions=int(measured.sum()), measured_values=int(measured.sum()),
        vehicle_wells=len(vehicle), replicate_level_values=rep_values,
        wells_note="each well holds a pool of barcoded cell lines; a treated well is one compound at one dose")

    # QHL's eligible frame, the 0.3.0 checkpoints' fit masks and the frozen-test donor groups
    import equation_benchmark as eb
    frame, partition, data, masks, excluded = eb.load_data()
    codes, resp = data["codes"], data["responses"]
    usable = (codes >= 0) & (codes < 8) & np.isfinite(resp)
    comp_ex = np.array([lab in set(excluded) for lab in frame["compound_labels"]])
    usable &= ~comp_ex[data["compound_index"]]
    cell_labels = list(frame["cell_labels"])
    comp_labels = list(frame["compound_labels"])
    pm = partition["masks"]

    def summarize(mask):
        cells = sorted({cell_labels[i] for i in np.unique(data["cell_index"][mask])})
        comps = sorted({comp_labels[i] for i in np.unique(data["compound_index"][mask])})
        k, u = ident.donors(cells)
        broad_wells = {r["column_name"] for r in rep_hts if r["perturbation_type"] == "experimental_treatment"
                       and r["broad_id"] in set(comps)}
        return dict(compounds_verified=len({conn_of[c] for c in comps if c in conn_of}), compounds_listed=len(comps),
                    cell_lines=len(cells), donors_known=k, donors_unknown=u,
                    treated_samples_or_wells=len(broad_wells), conditions=int(mask.sum()),
                    measured_values=int(mask.sum()),
                    qhl_donor_groups=len({frame["donor_groups"][i] for i in np.unique(data["cell_index"][mask])}))
    eligible = np.ones(len(resp), dtype=bool)
    fit = (pm["train"] | pm["val_donor"]) & usable
    frozen_donor = (pm["exploratory_donor"] | pm["exploratory_both"]) & usable
    manifest = json.loads(CHECKPOINT.read_text())
    if int(manifest["split"]["n_development_donor_groups"]) != summarize(fit)["qhl_donor_groups"]:
        raise AssertionError("fit rows do not reproduce the checkpoint's development donor groups")
    if len(manifest["compounds"]) != summarize(fit)["compounds_listed"]:
        raise AssertionError("fit rows do not reproduce the checkpoint's compounds")
    return OrderedDict(
        release=release, role="development", source="doi:10.6084/m9.figshare.9393293.v4",
        identifiers={"compound": "Broad ID", "cell_line": "DepMap model ID", "donor": "DepMap patient ID"},
        assay="pooled barcoded cell lines, five-day exposure; viability as log2 fold change vs DMSO",
        endpoints=["viability: log2 fold change vs DMSO (replicate-collapsed, as published)"],
        stages=OrderedDict(
            available=available,
            passed_qc=stage(**summarize(eligible),
                            definition="QHL's eligible frame: cell lines that passed STR profiling and have DepMap "
                                       "24Q4 expression, compounds with a parsed structure, finite published value"),
            entered_training=stage(**summarize(fit),
                                   definition="rows fitted by the frozen viability checkpoints 0.3.0 (E0, E1, E2, "
                                              "E3a): masks train and val_donor, on-grid doses"),
            held_out=stage(**summarize(frozen_donor),
                           definition="rows of the 141 frozen-test donor groups: never fitted by any 0.3.0 "
                                      "checkpoint; already inspected by earlier pilots, so exploratory, not a "
                                      "confirmation set")),
        derived_pair_comparisons=OrderedDict(count=0, what="none derived from this release in this report"),
        model_predictions=OrderedDict(
            count=None, what="the 0.3.0 checkpoints predict any on-grid PRISM dose; no prediction file is counted "
                             "here because predictions are not measurements"))


# --------------------------------------------------------------------------- GDSC2 8.5 (and 8.4 as a duplicate)

def gdsc(ident):
    release = "GDSC2 8.5"
    meta = json.loads(GDSC_META.read_text())
    pairs = meta["pairs"]
    models = sorted(meta["models"])
    drug_ids = sorted({k.split("|")[1] for k in pairs})
    conditions = sum(len(v["conc"]) for v in pairs.values())
    wells = sum(v["n_wells"] for v in pairs.values())
    identity = {r["gdsc_drug_id"]: r for r in read_csv(EXT / "compound-identity.csv")}
    conn_of = {}
    for d in drug_ids:
        r = identity.get(d)
        if r and r["gdsc_structure_status"] == "resolved" and r["gdsc_parent_inchikey"]:
            conn_of[d] = r["gdsc_parent_inchikey"][:14]
            ident.add_compound(conn_of[d], release, "GDSC:" + d)
    cmi = {r["sanger_model_id"]: r for r in read_csv(EXT / "cell-model-identity.csv")}
    depmap_of = {m: (cmi.get(m) or {}).get("depmap_id") or None for m in models}
    for m in models:
        ident.add_cell(depmap_of[m] or m, release, m)

    def donors(model_ids):
        mapped = [depmap_of[m] for m in model_ids if depmap_of.get(m)]
        known = {ident.patient.get(d) for d in mapped} - {None}
        sanger_only = {(cmi.get(m) or {}).get("sanger_patient_id") for m in model_ids if not depmap_of.get(m)}
        sanger_only -= {None, ""}
        unknown = sum(1 for m in model_ids if not (depmap_of.get(m) and ident.patient.get(depmap_of[m]))
                      and not (cmi.get(m) or {}).get("sanger_patient_id"))
        return len(known) + len(sanger_only), unknown

    k, u = donors(models)
    available = stage(
        compounds_verified=len(set(conn_of.values())), compounds_listed=len(drug_ids), cell_lines=len(models),
        donors_known=k, donors_unknown=u, treated_samples_or_wells=wells, conditions=conditions,
        measured_values=wells, model_drug_pairs=len(pairs),
        donor_basis="DepMap patient ID where the model maps to DepMap, else Sanger patient ID; the two namespaces "
                    "are not linked, so a donor known under both could be counted twice",
        fitted_curves=len(fitted_keys(GDSC85_IDS)),
        verified_definition="a single structure resolved from PubChem for the release's drug name and synonyms, "
                            "with no conflict (the release itself carries names only)")
    cohort = read_csv(EXT / "cohort.csv.gz", opener=gzip.open)
    c_models = sorted({r["sanger_model_id"] for r in cohort})
    c_drugs = sorted({r["gdsc_drug_id"] for r in cohort})
    ck, cu = donors(c_models)
    cohort_stage = dict(
        compounds_verified=len({conn_of[d] for d in c_drugs if d in conn_of}), compounds_listed=len(c_drugs),
        cell_lines=len(c_models), donors_known=ck, donors_unknown=cu,
        treated_samples_or_wells=sum(int(r["n_wells"]) for r in cohort), conditions=len(cohort),
        measured_values=sum(int(r["n_wells"]) for r in cohort))
    preds = read_csv(EXT / "predictions.csv.gz", opener=gzip.open)
    models_predicted = [c for c in ("E0_dose_median", "E1_tissue", "E2_expression", "E3a_full_without_dose_expression")
                        if c in (preds[0] if preds else {})]
    dev = json.loads(E2_DEV.read_text())
    within = json.loads(WITHIN.read_text())
    return OrderedDict(
        release=release, role="development (confirmation opened once on 2026-12-03, then development)",
        source="https://www.cancerrxgene.org/downloads/bulk_download (release 8.5, 27Oct23 files)",
        identifiers={"compound": "GDSC DRUG_ID", "cell_line": "Sanger model ID (DepMap ID through Cell Model "
                                                               "Passports)", "donor": "DepMap or Sanger patient ID"},
        assay="single cell line per well, 96 h exposure, CellTiter-Glo luminescence",
        endpoints=["viability: luminescence per well, normalised to plate DMSO and blank wells"],
        stages=OrderedDict(
            available=available,
            passed_qc=stage(**cohort_stage,
                            definition="the external-test cohort: verified compound identity, DepMap expression, a "
                                       "dose within 2.5-fold of the PRISM grid, a donor never fitted, plate "
                                       "controls passing"),
            entered_training=stage(
                compounds_verified=0, compounds_listed=0, cell_lines=0, donors_known=0, donors_unknown=0,
                treated_samples_or_wells=0, conditions=0, measured_values=0,
                definition="frozen checkpoints: none (they never saw GDSC2)",
                development_after_the_one_time_test=OrderedDict(
                    rows=dev["cohort"]["rows"], compounds=dev["cohort"]["compounds"],
                    donor_groups=dev["cohort"]["donor_groups"],
                    what="one scale factor for E2 fitted by cross-fitting on these rows after the external test "
                         "(experiments/gdsc2-e2-scale-dev-1); not a frozen checkpoint")),
            held_out=stage(**cohort_stage,
                           definition="scored once by the four frozen checkpoints before any GDSC2 fitting "
                                      "(external test 1)")),
        derived_pair_comparisons=OrderedDict(
            count=within["pairs"]["scored"], formed=within["pairs"]["formed"],
            what="within-tissue pairs of cell lines with the same drug and dose (within-tissue RNA experiment 1); "
                 "each pair reuses two measured conditions"),
        model_predictions=OrderedDict(
            count=len(preds) * len(models_predicted), rows=len(preds), models=models_predicted,
            what="label-free predictions frozen before outcomes were opened (predictions.csv.gz)"))


def fitted_keys(path):
    """(Sanger model, drug id) of every fitted curve in a cached metadata-only copy of a GDSC2 fitted file.

    Only identifier columns are read; the cached rows carry no fitted values."""
    rows = json.loads(path.read_text())["rows"]
    return [(r["SANGER_MODEL_ID"], r["DRUG_ID"]) for r in rows if r.get("DATASET", "GDSC2") == "GDSC2"]


def gdsc84(ident):
    k84, k85 = fitted_keys(GDSC84_IDS), set(fitted_keys(GDSC85_IDS))
    drugs = sorted({d for _, d in k84})
    models = sorted({m for m, _ in k84})
    identity = {r["gdsc_drug_id"]: r for r in read_csv(EXT / "compound-identity.csv")}
    verified = {identity[d]["gdsc_parent_inchikey"][:14] for d in drugs
                if d in identity and identity[d]["gdsc_structure_status"] == "resolved"}
    for d in drugs:
        r = identity.get(d)
        if r and r["gdsc_structure_status"] == "resolved":
            ident.add_compound(r["gdsc_parent_inchikey"][:14], "GDSC2 8.4", "GDSC:" + d)
    cmi = {r["sanger_model_id"]: r for r in read_csv(EXT / "cell-model-identity.csv")}
    for m in models:
        ident.add_cell((cmi.get(m) or {}).get("depmap_id") or m, "GDSC2 8.4", m)
    shared = sum(1 for k in k84 if k in k85)
    mapped = [(cmi.get(m) or {}).get("depmap_id") for m in models]
    dk, du = ident.donors([d for d in mapped if d], unmapped=sum(1 for d in mapped if not d))
    zero = dict(compounds_verified=0, compounds_listed=0, cell_lines=0, donors_known=0, donors_unknown=0,
                treated_samples_or_wells=0, conditions=0, measured_values=0)
    return OrderedDict(
        release="GDSC2 8.4", role="superseded duplicate (counted once, under 8.5)",
        source="https://www.cancerrxgene.org/downloads/bulk_download (release 8.4, 24Jul22 files)",
        identifiers={"compound": "GDSC DRUG_ID", "cell_line": "Sanger model ID"},
        assay="fitted curves only (no raw wells in this release)",
        endpoints=["ln IC50 and AUC (fitted; not read)"],
        stages=OrderedDict(
            available=stage(compounds_verified=len(verified), compounds_listed=len(drugs), cell_lines=len(models),
                            donors_known=dk, donors_unknown=du, treated_samples_or_wells=NA,
                            conditions=len(k84), measured_values=len(k84), unit="fitted curves (model, drug)",
                            donor_basis="DepMap patient ID; models without a DepMap ID count as unknown"),
            passed_qc=stage(**zero, definition=f"none counted: {shared:,} of {len(k84):,} (model, drug) curves are "
                                               f"carried again by 8.5 and counted there; the other "
                                               f"{len(k84) - shared:,} are not used"),
            entered_training=stage(**zero),
            held_out=stage(**zero)),
        duplicates_with_8_5=OrderedDict(
            fitted_curves_8_4=len(k84), also_in_8_5=shared, only_in_8_4=len(k84) - shared,
            keys_compared="(Sanger model ID, DRUG_ID) of the fitted files; values differ between releases for some "
                          "curves (see experiments/data-manifests/GDSC2-8.4-v1.json)"),
        derived_pair_comparisons=OrderedDict(count=0, what="none"),
        model_predictions=OrderedDict(count=0, what="none"))


# --------------------------------------------------------------------------- CTRP v2 and sci-Plex 3 (reserved)

def ctrp():
    reg = json.loads((MANIFESTS / "CTRP-v2.0_2015_ctd2_expanded-v1.json").read_text())
    empty = stage(**{c: UNKNOWN for c in COLUMNS})
    zero = stage(**{c: 0 for c in COLUMNS})
    return OrderedDict(
        release="CTRP v2.0 (2015, CTD2 expanded)", role="reserved confirmation (sealed)",
        source=reg["source"]["canonical_url"], identifiers={"compound": "CTRP master_cpd_id",
                                                            "cell_line": "CCLE name"},
        assay=reg["assay"]["assay"] + f", {reg['assay']['exposure_h']} h", endpoints=["viability (reserved, unread)"],
        stages=OrderedDict(available=empty, passed_qc=empty, entered_training=zero, held_out=empty),
        status="registered before any file was read; the metadata tables could not be obtained from this "
               "environment, so nothing is counted, and no outcome has been read",
        derived_pair_comparisons=OrderedDict(count=0, what="none"),
        model_predictions=OrderedDict(count=0, what="none"))


def sciplex():
    plan = json.loads((CELL_STATE / "plan.json").read_text())
    ft = plan.get("frozen_test", {})
    empty = stage(**{c: UNKNOWN for c in COLUMNS})
    zero = stage(**{c: 0 for c in COLUMNS})
    return OrderedDict(
        release="sci-Plex 3 (Srivatsan et al. 2020, GEO GSE139944)",
        role="reserved frozen test for the cell-state checkpoint (not downloaded)",
        source="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139944",
        identifiers={"compound": "product name (matched by parent InChIKey block)", "cell_line": "A549, K562, MCF7"},
        assay="single-cell RNA (sci-RNA-seq3), 24 h exposure", endpoints=["single-cell RNA (reserved, unread)"],
        stages=OrderedDict(available=empty, passed_qc=empty, entered_training=zero, held_out=empty),
        status=ft.get("status") or "reserved; not downloaded, so nothing is counted",
        derived_pair_comparisons=OrderedDict(count=0, what="none"),
        model_predictions=OrderedDict(count=0, what="none"))


# --------------------------------------------------------------------------- DepMap 24Q4 expression (predictor)

def depmap(ident, prism_rec, gdsc_rec):
    ids = json.loads((DEPMAP / "expression_ids.json").read_text())
    ids = ids if isinstance(ids, list) else ids.get("ids", ids.get("model_ids", []))
    genes = json.loads((DEPMAP / "expression_genes.json").read_text())
    n_genes = len(genes if isinstance(genes, list) else genes.get("genes", []))
    x = np.load(DEPMAP / "expression.npy", mmap_mode="r")
    finite_rows = int(np.isfinite(np.asarray(x)).all(axis=1).sum())
    manifest = json.loads(CHECKPOINT.read_text())
    train_lines = sorted(manifest["cells"])
    for d in ids:
        ident.add_cell(d, "DepMap 24Q4 expression", d)
    k, u = ident.donors(ids)
    tk, tu = ident.donors(train_lines)
    held = prism_rec["stages"]["held_out"]
    return OrderedDict(
        release="DepMap 24Q4 expression (OmicsExpressionProteinCodingGenesTPMLogp1)", role="predictor source",
        source="doi:10.25452/figshare.plus.27993248.v1",
        identifiers={"cell_line": "DepMap model ID", "donor": "DepMap patient ID"},
        assay="bulk RNA-seq of untreated cell lines, log2(TPM+1)",
        endpoints=["pretreatment expression (an input, never an outcome)"],
        stages=OrderedDict(
            available=stage(cell_lines=len(ids), donors_known=k, donors_unknown=u, single_cell_profiles=NA,
                            measured_values=len(ids) * n_genes, genes=n_genes, compounds_verified=NA,
                            compounds_listed=NA, treated_samples_or_wells=NA, conditions=NA),
            passed_qc=stage(cell_lines=finite_rows, donors_known=k if finite_rows == len(ids) else UNKNOWN,
                            donors_unknown=u if finite_rows == len(ids) else UNKNOWN,
                            measured_values=finite_rows * n_genes, definition="profiles with every gene finite"),
            entered_training=stage(cell_lines=len(train_lines), donors_known=tk, donors_unknown=tu,
                                   measured_values=len(train_lines) * n_genes,
                                   definition="lines whose expression entered the 0.3.0 checkpoints' fit"),
            held_out=stage(cell_lines=f"{held['cell_lines']} (PRISM frozen-test) + "
                                      f"{gdsc_rec['stages']['held_out']['cell_lines']} (GDSC2 external test)",
                           definition="lines whose expression was read only to predict held-out outcomes")),
        derived_pair_comparisons=OrderedDict(count=0, what="none"),
        model_predictions=OrderedDict(count=0, what="none"))


# --------------------------------------------------------------------------- Tahoe-100M

def local_cell_state_predictions(path=ROOT / ".data-cache" / "tahoe-cell-state-1" / "predictions.json.gz"):
    """Per (well, cell line) records of the cell-state run on this machine (row-level; never committed)."""
    if not Path(path).exists():
        return None
    with gzip.open(path, "rt") as f:
        return json.load(f)


def tahoe(ident):
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    import tahoe_release as tr
    release = "Tahoe-100M"
    samples = tr.sample_table()
    drugs = pq.read_table(tr.META_DIR / "drug_metadata.parquet").to_pylist()
    lines_meta = pq.read_table(tr.META_DIR / "cell_line_metadata.parquet").to_pylist()
    depmap_of = {}
    for r in lines_meta:
        depmap_of.setdefault(r["Cell_ID_Cellosaur"], r.get("Cell_ID_DepMap"))
    conn_of = {}
    for r in drugs:
        name = r["drug"].strip()
        if name == tr.VEHICLE:
            continue
        key = ident.structure(r.get("canonical_smiles") or "")
        if key:
            conn_of[name] = key[:14]
            ident.add_compound(key[:14], release, "Tahoe:" + name)
    counts = defaultdict(lambda: [0, 0])          # (sample, line) -> [all, qc]
    obs = pq.ParquetFile(tr.META_DIR / "obs_metadata.parquet")
    for batch in obs.iter_batches(batch_size=4_000_000, columns=["sample", "cell_line", "pass_filter"]):
        t = pa.Table.from_batches([batch]).select(["sample", "cell_line", "pass_filter"])
        t = pa.table({c: t.column(c).cast(pa.string()) for c in t.column_names})
        g = t.group_by(["sample", "cell_line", "pass_filter"]).aggregate([("sample", "count")])
        for s, l, f, n in zip(g.column("sample").to_pylist(), g.column("cell_line").to_pylist(),
                              g.column("pass_filter").to_pylist(), g.column("sample_count").to_pylist()):
            counts[(s, l)][0] += n
            if f == "full":
                counts[(s, l)][1] += n
        del batch, t, g
    for l in {l for _, l in counts}:
        ident.add_cell(depmap_of.get(l) or l, release, l)

    def summarize(keys, qc):
        ss = {s for s, _ in keys}
        ls = {l for _, l in keys}
        treated = {s for s in ss if not samples[s]["vehicle"]}
        conds = {(samples[s]["drug"], samples[s]["dose_uM"], l) for s, l in keys if not samples[s]["vehicle"]}
        names = {samples[s]["drug"] for s in treated}
        mapped = [depmap_of.get(l) for l in ls if depmap_of.get(l)]
        k, u = ident.donors(mapped, unmapped=sum(1 for l in ls if not depmap_of.get(l)))
        profiles = sum(counts[x][1 if qc else 0] for x in keys)
        return dict(compounds_verified=len({conn_of[n] for n in names if n in conn_of}), compounds_listed=len(names),
                    cell_lines=len(ls), donors_known=k, donors_unknown=u, single_cell_profiles=profiles,
                    treated_samples_or_wells=len(treated), conditions=len(conds), measured_values=profiles,
                    vehicle_wells=len(ss) - len(treated))
    all_keys = [k for k, v in counts.items() if v[0] > 0]
    qc_keys = [k for k, v in counts.items() if v[1] > 0]
    stages = OrderedDict(
        available=stage(**summarize(all_keys, qc=False),
                        definition="every profile row in obs_metadata at the pinned revision"),
        passed_qc=stage(**summarize(qc_keys, qc=True), definition="pass_filter == 'full' (the release's QC)"))
    result_path = CELL_STATE / "result.json"
    derived = OrderedDict(count=0, what="none yet")
    predictions = OrderedDict(count=0, what="none yet")
    if result_path.exists():
        res = json.loads(result_path.read_text())
        cnt, prof = res["counts"], res["profiles"]
        sel = res["selection"]
        stages["selected_for_cell_state_task"] = stage(
            compounds_listed=sel["drugs"], single_cell_profiles=prof["qc_passing_in_selection"],
            treated_samples_or_wells=sel["treated_wells"], vehicle_wells=sel["vehicle_wells"], plates=sel["plates"],
            treatments=sel["treatments"],
            definition="complete experimental groups chosen from sample metadata before any expression was read "
                       "(plan.json, selection)")
        stages["analyzed"] = stage(
            single_cell_profiles=prof["analyzed"], treated_samples_or_wells=prof["treated_wells_behind_analyzed"],
            vehicle_wells=prof["vehicle_wells_behind_analyzed"], streamed=prof["streamed"],
            duplicates_removed=prof["duplicates_removed"],
            definition=prof["analyzed_definition"])
        preds = local_cell_state_predictions()
        recon = res.get("profile_reconciliation") or {}
        if preds is not None:
            def task_stage(records, definition, reconciled=None):
                ls = {r["cell_line"] for r in records}
                names = {r["drug"] for r in records}
                mapped = [depmap_of.get(l) for l in ls if depmap_of.get(l)]
                k, u = ident.donors(mapped, unmapped=sum(1 for l in ls if not depmap_of.get(l)))
                vehicle_groups = {(r["plate"], r["cell_line"]): r["n_vehicle"] for r in records}
                profiles = sum(r["n_treated"] for r in records) + sum(vehicle_groups.values())
                conditions = len(records)
                if reconciled:            # the run's own reconciliation: counts must agree, its profile total wins
                    if reconciled["conditions_well_by_line"] != conditions:
                        raise ValueError(f"{definition[:40]}: {conditions} conditions here, "
                                         f"{reconciled['conditions_well_by_line']} in result.json")
                    profiles = reconciled["profiles"]
                return stage(compounds_verified=len({conn_of[n] for n in names if n in conn_of}),
                             compounds_listed=len(names), cell_lines=len(ls), donors_known=k, donors_unknown=u,
                             single_cell_profiles=profiles,
                             treated_samples_or_wells=len({r["sample"] for r in records}),
                             conditions=len({(r["drug"], r["dose_uM"], r["cell_line"]) for r in records}),
                             measured_values=conditions,
                             treatments=len({(r["drug"], r["dose_uM"]) for r in records}),
                             plates=len({r["plate"] for r in records}),
                             vehicle_wells=(reconciled or {}).get("vehicle_wells"),
                             definition=definition)
            covered_at = defaultdict(set)                 # treatment -> (plate, line) of covered predictions
            for r in preds:
                if r["covered"]:
                    covered_at[(r["drug"], r["dose_uM"])].add((r["plate"], r["cell_line"]))
            trained = [r for r in preds if any(p != r["plate"] and l != r["cell_line"]
                                               for p, l in covered_at.get((r["drug"], r["dose_uM"]), ()))]
            stages["entered_training"] = task_stage(
                trained, "eligible (well, cell line) conditions that trained at least one covered held-out prediction "
                         "(same treatment, another plate, another cell line), with their reference vehicle pools and the "
                         "vehicle pools that supplied baselines. Leave one plate out, so a condition trains other folds "
                         "and is held out in its own. measured_values = (well, cell line) changes; conditions = distinct "
                         "drug, dose, cell line", recon.get("used_for_training"))
            analyzed = task_stage(preds, prof["analyzed_definition"], recon.get("analyzed"))
            analyzed["notes"].update(streamed=prof["streamed"], duplicates_removed=prof["duplicates_removed"])
            stages["analyzed"] = analyzed
            stages["held_out"] = task_stage(
                [r for r in preds if r["covered"]],
                "eligible (well, cell line) predicted with its plate and its cell line left out of training, and "
                "covered (at least five training conditions of the same treatment), with the reference vehicle pools "
                "of their own plates", recon.get("held_out"))
        else:
            stages["entered_training"] = stage(
                treatments=cnt["treatments_eligible"], cell_lines=cnt["cell_lines_eligible"],
                measured_values=cnt["eligible_conditions"],
                definition="counts from result.json (the local per-condition file is absent on this machine)")
            stages["held_out"] = stage(
                treatments=cnt["treatments_covered"], cell_lines=cnt["cell_lines_covered"],
                measured_values=cnt["covered_conditions"],
                definition="counts from result.json (the local per-condition file is absent on this machine)")
        derived = OrderedDict(count=cnt["eligible_conditions"],
                              what="treated-minus-matched-vehicle changes in cycling fraction (one per eligible "
                                   "condition; derived from two measured cell populations)")
        predictions = OrderedDict(count=cnt["covered_conditions"] * 4,
                                  what="held-out predictions of M0, M1, M2 and M2b for each covered condition")
    else:
        stages["entered_training"] = stage(definition="cell-state task not run yet")
        stages["held_out"] = stage(definition="cell-state task not run yet")
    return OrderedDict(
        release=release, role="development (cell-state task 1)", source=tr.PINNED_URL,
        identifiers={"compound": "drug name (structure from drug_metadata SMILES)", "cell_line": "Cellosaurus ID",
                     "donor": "DepMap patient ID through Cell_ID_DepMap", "profile": "BARCODE_SUB_LIB_ID"},
        assay="single-cell RNA (Parse GigaLab), 24 h exposure, 50 pooled cell lines per well",
        endpoints=["single-cell RNA counts; the cell-state task derives an RNA-based cycling-state estimate"],
        stages=stages, derived_pair_comparisons=derived, model_predictions=predictions)


# --------------------------------------------------------------------------- deduplication and output

def deduplicate(ident, releases_measured):
    comp = OrderedDict()
    by_release = Counter()
    combos = Counter()
    for conn, rels in ident.compounds.items():
        keys = tuple(sorted(r for r in rels if r in releases_measured))
        if not keys:
            continue
        for r in keys:
            by_release[r] += 1
        combos[" + ".join(keys)] += 1
    comp["distinct_parent_structures"] = sum(combos.values())
    comp["by_release"] = dict(sorted(by_release.items()))
    comp["sum_over_releases"] = sum(by_release.values())
    comp["release_combinations"] = dict(sorted(combos.items(), key=lambda kv: (-kv[1], kv[0])))
    cells = OrderedDict()
    cb, cc = Counter(), Counter()
    mapped = unmapped = 0
    donors = set()
    unknown_donor_lines = 0
    treated = {k: v for k, v in ident.cells.items() if set(v) & releases_measured}
    with_expression = sum(1 for v in treated.values() if "DepMap 24Q4 expression" in v)
    for key, rels in treated.items():
        keys = tuple(sorted(r for r in rels if r in releases_measured))
        for r in keys:
            cb[r] += 1
        cc[" + ".join(keys)] += 1
        if key.startswith("ACH-"):
            mapped += 1
            p = ident.patient.get(key)
            if p:
                donors.add(p)
            else:
                unknown_donor_lines += 1
        else:
            unmapped += 1
            unknown_donor_lines += 1
    cells["distinct_cell_lines"] = len(treated)
    cells["with_depmap_24q4_expression"] = with_expression
    cells["with_depmap_id"] = mapped
    cells["without_depmap_id"] = unmapped
    cells["by_release"] = dict(sorted(cb.items()))
    cells["release_combinations"] = dict(sorted(cc.items(), key=lambda kv: (-kv[1], kv[0])))
    donor = OrderedDict(distinct_known_donors=len(donors), cell_lines_with_unknown_donor=unknown_donor_lines,
                        basis="DepMap patient ID; GDSC2 lines without a DepMap ID count as unknown here even when "
                              "a Sanger patient ID exists, because the two donor namespaces are not linked")
    return OrderedDict(compounds=comp, cell_lines=cells, donors=donor,
                       conditions_and_wells="not merged across releases: different assays, exposures and readouts; "
                                            "GDSC2 8.4 curves are counted once, under 8.5")


def write_crosswalks(ident):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    releases = sorted({r for v in ident.compounds.values() for r in v})
    with open(COMPOUND_CROSSWALK, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["parent_connectivity"] + releases)
        for conn in sorted(ident.compounds):
            w.writerow([conn] + ["; ".join(sorted(ident.compounds[conn].get(r, ()))) for r in releases])
    rel_c = sorted({r for v in ident.cells.values() for r in v})
    with open(CELL_CROSSWALK, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["depmap_id_or_source_id", "depmap_patient_id"] + rel_c)
        for key in sorted(ident.cells):
            w.writerow([key, ident.patient.get(key) or ""] +
                       ["; ".join(sorted(ident.cells[key].get(r, ()))) for r in rel_c])


def fmt(v):
    if isinstance(v, bool) or v is None:
        return "—" if v is None else str(v)
    if isinstance(v, int):
        return f"{v:,}"
    return str(v)


def markdown(out):
    lines = ["# Dataset coverage", "",
             f"Generated {out['created_utc']} by `python src/coverage_report.py` from the release files. "
             "Counts only; no outcome values.", "",
             "`n/a`: the quantity does not exist for that release. `unknown`: it exists but the files were not "
             "obtained (reserved releases). Derived pair comparisons and model predictions are separate columns "
             "and are never counted as measurements.", "",
             "| Release | Stage | Verified compounds | Compounds listed | Cell lines | Known donors | Unknown donors | "
             "Single-cell profiles | Treated samples/wells | Conditions | Measured values |",
             "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in out["releases"]:
        for name, s in r["stages"].items():
            lines.append(f"| {r['release']} | {name.replace('_', ' ')} | " +
                         " | ".join(fmt(s[c]) for c in COLUMNS) + " |")
    lines += ["", "| Release | Derived pair comparisons | Model-generated predictions |", "|---|---:|---:|"]
    for r in out["releases"]:
        lines.append(f"| {r['release']} | {fmt(r['derived_pair_comparisons']['count'])} | "
                     f"{fmt(r['model_predictions']['count'])} |")
    d = out["deduplicated"]
    lines += ["", "## Deduplicated across releases", "",
              f"- Distinct parent structures measured in human cells: {d['compounds']['distinct_parent_structures']:,} "
              f"(sum over releases {d['compounds']['sum_over_releases']:,}).",
              f"- Distinct cell lines: {d['cell_lines']['distinct_cell_lines']:,} "
              f"({d['cell_lines']['with_depmap_id']:,} with a DepMap ID).",
              f"- Distinct known donors: {d['donors']['distinct_known_donors']:,}; cell lines with an unknown donor: "
              f"{d['donors']['cell_lines_with_unknown_donor']:,}.", "",
              "Compound release combinations:", ""]
    for k, v in d["compounds"]["release_combinations"].items():
        lines.append(f"- {k}: {v:,}")
    lines += ["", "Stage definitions:", ""]
    for r in out["releases"]:
        for name, s in r["stages"].items():
            notes = s.get("notes", {})
            if "definition" in notes:
                lines.append(f"- {r['release']}, {name.replace('_', ' ')}: {notes['definition']}")
    lines += ["", "Identifier crosswalks (public identifiers only): `compound-crosswalk.csv`, "
                  "`cell-line-crosswalk.csv`.", ""]
    return "\n".join(lines)


def build():
    ident = Identity()
    print("PRISM ...", flush=True)
    p = prism(ident)
    print("GDSC2 ...", flush=True)
    g = gdsc(ident)
    g84 = gdsc84(ident)
    print("Tahoe-100M ...", flush=True)
    t = tahoe(ident)
    print("DepMap ...", flush=True)
    d = depmap(ident, p, g)
    measured = {p["release"], g["release"], t["release"]}
    out = OrderedDict(
        format=FORMAT, created_utc=utc_now(), columns=list(COLUMNS), stages=list(STAGES),
        conventions={"n/a": "does not exist for this release", "unknown": "not obtained (reserved release)",
                     "compounds_verified": "distinct parent-structure connectivity (first InChIKey block) with one "
                                           "structure per source identifier",
                     "donors_unknown": "cell lines whose donor has no patient ID"},
        releases=[p, g, g84, d, t, ctrp(), sciplex()],
        deduplicated=deduplicate(ident, measured))
    write_crosswalks(ident)
    COVERAGE_JSON.write_text(json.dumps(out, indent=1, default=str) + "\n")
    COVERAGE_MD.write_text(markdown(out))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.parse_args(argv)
    out = build()
    print(json.dumps(out["deduplicated"], indent=1))
    print("wrote", COVERAGE_JSON, COVERAGE_MD, COMPOUND_CROSSWALK, CELL_CROSSWALK)
    return 0


if __name__ == "__main__":
    sys.exit(main())
