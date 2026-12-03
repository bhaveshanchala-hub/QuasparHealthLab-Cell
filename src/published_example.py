#!/usr/bin/env python3
"""A published experiment for the workspace: one drug, two cell lines of one tissue, one dose, from GDSC2 8.5.

    python src/published_example.py select     choose the example (metadata, expression and literature only)

The choice is made by a fixed rule from documented data completeness and
scientific relevance, and written to ``experiments/published-example-1/
selection.json`` before any outcome or prediction of the chosen pair is read.
``select`` reads the cohort metadata, the metadata-only well scan, the DepMap
model table and pretreatment expression, the biomarker panel and the gene list
of the E2 checkpoint. It never opens the saved labels, the committed
predictions, a raw intensity or a model weight.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import equation_benchmark as eb  # noqa: E402
import external_test as xt  # noqa: E402
import known_drug_bundle as kb  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EXP_DIR = ROOT / "experiments" / "published-example-1"
SELECTION_PATH = EXP_DIR / "selection.json"
PANEL_PATH = ROOT / "experiments" / "equation-search-1" / "biomarker-panel.json"
DEPMAP_DIR = ROOT / ".data-cache" / "depmap-24q4"
E2_CHECKPOINT = ROOT / ".data-cache" / "checkpoints" / "qhl-hts002-equation-candidate-0.3.0-E2_expression"
SELECTION_FORMAT = "qhl-published-example-selection/1"
STUDY = "GDSC2@8.5"

# Never opened by ``select``.
NOT_READ = {
    "saved GDSC2 labels": ".data-cache/external-test-1/labels.csv.gz",
    "committed predictions": "experiments/gdsc2-external-test-1/predictions.csv.gz",
    "raw intensities": "INTENSITY column of GDSC2_public_raw_data_27Oct23.csv.zip",
    "model weights": "arrays.npz of every checkpoint",
    "equation search results": "experiments/equation-search-1/*.csv, attempts and weights",
}

# Step 1. Which panel associations can anchor a teaching example. Every
# testable entry is listed with the reason it is or is not eligible. Eligible:
# the source states a numerical correlation between baseline mRNA and a
# viability measurement across a panel of cell lines, its response data do not
# come from GDSC, CTRP or PRISM, and the compound acts in culture as supplied.
PANEL_SCREEN = {
    "B01": "no correlation coefficient between baseline mRNA and viability in the checked text (Kelland: enzyme "
           "activity and protein; CCLE ranks NQO1 without a coefficient)",
    "B02": None,
    "B03": "irinotecan is a prodrug: cells must convert it to SN-38, so the response in culture also depends on "
           "that conversion",
    "B05": None,
    "B06": "flagged: one source uses GDSC drug response, the programme of the development study",
    "B07": "no mRNA coefficient in the checked text (Konecny abstract only; Daemen uses copy number)",
    "B10": "flagged: one source uses CTRP drug response; the context is blood lines, which PRISM did not include",
    "B11": "the evidence manipulates MCL-1 protein; it is not baseline expression across a panel",
    "B17": "enforced expression in one cell line, not a panel correlation",
    "B18": "the biomarker is copy number, checked from the abstract only",
    "B19": "the biomarker is copy number, checked from the abstract only",
    "B22": "the biomarker is protein, as a category, checked from the abstract only",
}

# Murai J et al. Oncotarget 2016;7:76534 (PMID 27708213, PMC5340226), Methods
# and Table S2: 36 small cell lung cancer lines plus DU145 and DD9, talazoparib
# at 2000, 400, 80, 16, 3.2 and 0.64 nM, CellTiter-Glo after 5 or 7 days.
SOURCE_CONTEXT = {
    "B05": {
        "source": "murai2016",
        "subtype": "Small Cell Lung Cancer",
        "lineage": "Lung",
        "tested_range_uM": [0.00064, 2.0],
        "tested_concentrations_nM": [2000, 400, 80, 16, 3.2, 0.64],
        "assay": "CellTiter-Glo, 5 or 7 days, 96-well plates, duplicate wells",
        "where": "Methods (cell viability assays) and Table S2 of the supplement",
        "cell_lines": [
            "COR-L88", "SBC-5", "DMS 114", "DMS 79", "NCI-H1836", "NCI-H1876", "NCI-H1963", "NCI-H69", "NCI-H1048",
            "NCI-H1341", "NCI-H146", "NCI-H196", "NCI-H2029", "NCI-H209", "NCI-H211", "NCI-H2141", "NCI-H2171",
            "NCI-H446", "NCI-H82", "NCI-H889", "SHP-77", "NCI-H1105", "NCI-H2066", "COR-L279", "DMS-153", "DMS-53",
            "NCI-H1092", "NCI-H1436", "NCI-H1618", "NCI-H1694", "NCI-H1930", "NCI-H2081", "SCLC-21H", "NCI-H524",
            "NCI-H526", "NCI-H841", "NCI-H2107", "NCI-H748", "HGC-27", "DU145", "DD9"],
    },
}
MIN_PLATES = 2               # independent plates at the chosen dose, per cell line
MIN_BIOMARKER_CONTRAST = 2.0  # log2(TPM+1): at least a fourfold difference in the biomarker


def line_key(name):
    return re.sub(r"[^A-Z0-9]", "", str(name).upper())


def read_cohort(path=xt.COHORT_CSV):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def eligible_entries(panel):
    testable = {a["id"]: a for a in panel["associations"] if a["role"] == "testable"}
    if set(testable) != set(PANEL_SCREEN):
        raise ValueError(f"The panel's testable entries changed: {sorted(set(testable) ^ set(PANEL_SCREEN))}")
    screen = [{"id": k, "compound": testable[k]["compound"], "gene": testable[k]["gene"],
               "eligible": PANEL_SCREEN[k] is None, "reason": PANEL_SCREEN[k] or "eligible"}
              for k in sorted(testable)]
    return testable, screen


def completeness(cohort, compound):
    """Cells per (dose, lineage) that are outside PRISM, in a lineage the models know and on two or more plates."""
    table = defaultdict(Counter)
    for row in cohort:
        if row["gdsc_drug_name"] != compound:
            continue
        key = (row["gdsc_conc_uM"], row["oncotree_lineage"])
        table[key]["cells"] += 1
        if (row["prism_role_of_donor"] == "not_in_prism_split" and row["lineage_seen_by_tissue_model"] == "yes"
                and int(row["n_plates"]) >= MIN_PLATES):
            table[key]["eligible"] += 1
    return [{"gdsc_conc_uM": k[0], "lineage": k[1], "cells": v["cells"], "eligible": v["eligible"]}
            for k, v in sorted(table.items(), key=lambda kv: (-kv[1]["eligible"], kv[0]))]


def load_expression(directory=DEPMAP_DIR):
    genes = json.loads((directory / "expression_genes.json").read_text(encoding="utf-8"))
    ids = json.loads((directory / "expression_ids.json").read_text(encoding="utf-8"))
    matrix = np.load(directory / "expression.npy", mmap_mode="r")
    return genes, {c: i for i, c in enumerate(ids)}, matrix


def e2_genes(compound_id, checkpoint=E2_CHECKPOINT):
    """Gene list of one compound's E2 model, from the manifest (no weight is read)."""
    manifest = json.loads((checkpoint / "manifest.json").read_text(encoding="utf-8"))
    for entry in manifest["compounds"]:
        if entry["broad_id"] == compound_id:
            return manifest["version"], list(entry["screened_gene_ids"])
    raise KeyError(compound_id)


def choose_pair(cells, minimum=MIN_BIOMARKER_CONTRAST):
    """Same plate layout, biomarker differing at least ``minimum``; most plates, then largest contrast, then names."""
    pairs = []
    for i, a in enumerate(cells):
        for b in cells[i + 1:]:
            if a["drugsets"] != b["drugsets"] or len(a["drugsets"]) != 1:
                continue
            contrast = abs(a["biomarker_log2_tpm1"] - b["biomarker_log2_tpm1"])
            if contrast < minimum:
                continue
            high, low = (a, b) if a["biomarker_log2_tpm1"] > b["biomarker_log2_tpm1"] else (b, a)
            pairs.append({"high": high["cell_line_name"], "low": low["cell_line_name"],
                          "drugset": a["drugsets"][0], "plates": a["n_plates"] + b["n_plates"],
                          "contrast": round(contrast, 6)})
    pairs.sort(key=lambda p: (-p["plates"], -p["contrast"], p["high"], p["low"]))
    return pairs


def command_select(args):
    panel = json.loads(PANEL_PATH.read_text(encoding="utf-8"))
    testable, screen = eligible_entries(panel)
    cohort = read_cohort()
    entries = [s for s in screen if s["eligible"]]
    by_entry = {}
    for s in entries:
        table = completeness(cohort, s["compound"])
        by_entry[s["id"]] = {"compound": s["compound"], "gene": s["gene"], "best": table[0], "table": table[:8]}
    chosen = sorted(by_entry, key=lambda k: (-by_entry[k]["best"]["eligible"], k))[0]
    entry = testable[chosen]
    context = SOURCE_CONTEXT[chosen]
    compound = entry["compound"]

    # Step 3. Dose: a dose the cohort supports (matched to a PRISM-tested dose) inside the source's tested range.
    doses = sorted({(r["gdsc_conc_uM"], r["prism_tested_conc_uM"], r["dose_code"], r["prism_broad_id"],
                     r["gdsc_drug_id"]) for r in cohort if r["gdsc_drug_name"] == compound}, key=lambda d: float(d[0]))
    low, high = context["tested_range_uM"]
    inside = [d for d in doses if low <= float(d[0]) <= high]
    if len(inside) != 1:
        raise ValueError(f"Expected one cohort dose inside the source's range, found {inside}")
    conc_text, prism_conc, dose_code, broad_id, drug_id = inside[0]

    # Step 4. Cells: the source's tissue and subtype, named by the source, outside PRISM, two or more plates,
    # every gene of the drug's E2 model present.
    models = {r["ModelID"]: r for r in csv.DictReader(open(xt.DEPMAP_MODEL, encoding="utf-8"))}
    scan = json.loads(xt.SCAN_CACHE.read_text(encoding="utf-8"))["experiments"]
    genes, row_of, matrix = load_expression()
    gene_col = genes.index(f"{entry['gene']} (91607)") if entry["gene"] == "SLFN11" else None
    if gene_col is None:
        raise ValueError("Only the SLFN11 biomarker is wired here")
    version, model_genes = e2_genes(broad_id)
    frame = eb.ExpressionFrame(genes, {})
    positions = frame.positions(model_genes, eb.shared_entrez_ids(genes))
    named = {line_key(n) for n in context["cell_lines"]}
    rows = [r for r in cohort if r["gdsc_drug_name"] == compound and r["gdsc_conc_uM"] == conc_text
            and r["oncotree_lineage"] == context["lineage"]]
    steps = Counter(rows_in_lineage=len(rows))
    cells = []
    for r in sorted(rows, key=lambda x: x["cell_line_name"]):
        model = models.get(r["depmap_id"], {})
        checks = {
            "subtype": model.get("OncotreeSubtype") == context["subtype"],
            "named_by_source": line_key(r["cell_line_name"]) in named,
            "outside_prism": r["prism_role_of_donor"] == "not_in_prism_split",
            "plates": int(r["n_plates"]) >= MIN_PLATES,
            "expression": r["depmap_id"] in row_of and positions is not None,
        }
        failed = [k for k, ok in checks.items() if not ok]
        steps["kept" if not failed else "excluded_first_by:" + failed[0]] += 1
        if failed:
            continue
        values = np.asarray(matrix[row_of[r["depmap_id"]]], dtype=np.float64)
        experiment = scan[f"{r['sanger_model_id']}|{drug_id}|{conc_text}|{r['assay']}|{r['duration_days']}"]
        cells.append({
            "cell_line_name": r["cell_line_name"], "sanger_model_id": r["sanger_model_id"],
            "depmap_id": r["depmap_id"], "rrid": model.get("RRID"), "cosmic_id": model.get("COSMICID"),
            "oncotree_lineage": r["oncotree_lineage"], "oncotree_subtype": model.get("OncotreeSubtype"),
            "donor_group": r["donor_group"], "prism_role_of_donor": r["prism_role_of_donor"], "row_id": r["row_id"],
            "n_plates": int(r["n_plates"]), "n_wells": int(r["n_wells"]), "plates": experiment["plates"],
            "drugsets": experiment["drugsets"], "projects": experiment["projects"],
            "biomarker_log2_tpm1": round(float(values[gene_col]), 6),
            "e2_genes_present": f"{len(model_genes)} of {len(model_genes)}",
            "e2_genes_without_a_value": int(np.sum(~np.isfinite(values[positions]))),
        })
    pairs = choose_pair(cells)
    if not pairs:
        raise ValueError("No pair meets the rule")
    pair = pairs[0]
    by_name = {c["cell_line_name"]: c for c in cells}
    files = {name: {"path": str(path.relative_to(ROOT)), "sha256": kb.sha256_file(path)} for name, path in (
        ("biomarker_panel", PANEL_PATH), ("cohort", xt.COHORT_CSV), ("well_scan_metadata_only", xt.SCAN_CACHE),
        ("depmap_model_table", xt.DEPMAP_MODEL), ("depmap_expression", DEPMAP_DIR / "expression.npy"),
        ("e2_manifest_gene_lists_only", E2_CHECKPOINT / "manifest.json"))}
    record = {
        "format": SELECTION_FORMAT,
        "experiment_id": "qhl-published-example-1",
        "status": ("chosen by the rule below before any outcome or prediction of the chosen pair was read; "
                   "the aggregate biomarker check of equation search 1 (biomarker-check.json, all lineages) was "
                   "already known"),
        "created_utc": kb.utc_now(),
        "git_head": xt.git_head(),
        "code_sha256": kb.sha256_file(Path(__file__)),
        "study": STUDY,
        "study_role": "development (opened once for external test 1, then used for development)",
        "reserved_confirmation_untouched": "CTRP@v2.0_2015_ctd2_expanded",
        "rule": [
            "1. Panel association: testable, unflagged, a numerical correlation between baseline mRNA and a "
            "viability measurement across a cell-line panel in the checked text, compound active as supplied.",
            "2. Data completeness: the association whose drug has the most cell lines at one model-supported dose "
            "and lineage that are outside PRISM, in a lineage the models know, and measured on two or more plates.",
            "3. Dose: the model-supported GDSC2 dose inside the concentration range the source tested.",
            "4. Cell lines: the source's lineage and subtype, named in the source's cell-line table, outside "
            "PRISM, two or more plates at that dose, every gene of the drug's E2 model present.",
            f"5. Pair: the same plate layout (drug set), biomarker differing by at least "
            f"{MIN_BIOMARKER_CONTRAST} log2(TPM+1); most plates in total, then the largest biomarker contrast.",
        ],
        "step1_panel_screen": screen,
        "step2_completeness": by_entry,
        "chosen_association": {k: entry[k] for k in ("id", "compound", "gene", "expected_direction",
                                                     "cell_context", "biomarker_measured_as", "evidence",
                                                     "sources")},
        "source_context": context,
        "step3_dose": {"cohort_doses_uM": [float(d[0]) for d in doses], "chosen_gdsc_conc_uM": float(conc_text),
                       "gdsc_conc_text": conc_text, "prism_tested_conc_uM": float(prism_conc),
                       "dose_code": int(dose_code), "why": f"the only cohort dose inside {low}-{high} uM"},
        "compound": {"name": compound, "gdsc_drug_id": drug_id, "prism_broad_id": broad_id},
        "step4_cells": {"counts": dict(steps), "eligible": cells},
        "e2_checkpoint_genes": {"checkpoint": version, "n_genes": len(model_genes)},
        "step5_pairs": pairs,
        "chosen_pair": {"high_biomarker": by_name[pair["high"]], "low_biomarker": by_name[pair["low"]],
                        "drugset": pair["drugset"], "biomarker": entry["gene"],
                        "biomarker_contrast_log2_tpm1": pair["contrast"]},
        "files_read": files,
        "not_read": NOT_READ,
    }
    EXP_DIR.mkdir(parents=True, exist_ok=True)
    SELECTION_PATH.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({"association": chosen, "compound": compound, "dose_uM": float(conc_text),
                      "pair": [pair["high"], pair["low"]], "drugset": pair["drugset"],
                      "biomarker_contrast": pair["contrast"], "wrote": str(SELECTION_PATH.relative_to(ROOT))},
                     indent=1))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("select", help="choose the example from metadata, expression and the literature panel")
    args = parser.parse_args(argv)
    return {"select": command_select}[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
