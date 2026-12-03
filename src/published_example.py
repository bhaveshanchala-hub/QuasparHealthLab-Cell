#!/usr/bin/env python3
"""A published experiment for the workspace: one drug, two cell lines of one tissue, one dose, from GDSC2 8.5.

    python src/published_example.py select     choose the example (metadata, expression and literature only)
    python src/published_example.py extract    write the source-linked example from the GDSC2 8.5 raw file
    python src/published_example.py check      recompute every displayed number from what this machine has

The choice is made by a fixed rule from documented data completeness and
scientific relevance, and written to ``experiments/published-example-1/
selection.json`` before any outcome or prediction of the chosen pair is read.
``select`` reads the cohort metadata, the metadata-only well scan, the DepMap
model table and pretreatment expression, the biomarker panel and the gene list
of the E2 checkpoint. It never opens the saved labels, the committed
predictions, a raw intensity or a model weight.

``extract`` runs after the selection is committed. It reads only the chosen
pair's plates from the public raw file and writes, under ``examples/published/
gdsc2-talazoparib-sclc-1``, the drug structure, the two cell lines, a plate map
of the drug well and every DMSO and blank well of those plates, and their raw
readings. These are public GDSC2 values; nothing private is written. The
workspace loads them with "Load published experiment".

``check`` needs only a fresh clone for its first step, and does more when the
local copies exist: (1) the committed readings give the committed numbers, by
the workspace's own computation and by an independent one; (2) every committed
reading equals the source file's; (3) the per-cell values equal QHL's saved
GDSC2 labels; (4) the predictions equal the ``workspace.py predict`` command and
the committed external-test predictions. A step whose input is absent is
reported as not run, never as passed.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import math
import re
import statistics
import sys
import tempfile
from collections import Counter, OrderedDict, defaultdict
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


# ---------------------------------------------------------------------------
# The published experiment: extract, files, walkthrough, check
# ---------------------------------------------------------------------------
EXAMPLE_DIR = ROOT / "examples" / "published" / "gdsc2-talazoparib-sclc-1"
EXPERIMENT_FILE = "experiment.json"
EXPERIMENT_FORMAT = "qhl-published-experiment/1"
FILES = OrderedDict([
    ("drug", ("talazoparib.smi", "Drug: talazoparib, one SMILES (PRISM structure, identity checked against GDSC)")),
    ("samples", ("samples.csv", "Samples: the two cell lines, with their public identifiers")),
    ("plate", ("plate-map.csv", "Plate: the talazoparib well and every DMSO and blank well of the five plates")),
    ("outcomes", ("outcomes.csv", "Outcomes: the raw CellTiter-Glo readings of those wells, as released")),
])
RAW_URL = "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_public_raw_data_27Oct23.csv.zip"
DICTIONARY_URL = "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC_Raw_Data_Description.pdf"
LABELS_PATH = xt.LOCAL_DIR / "labels.csv.gz"
PLATE_COLUMNS_1536 = 48
EXPOSURE_AS_WRITTEN = "4 d"
READOUT, UNIT = "CellTiter-Glo", "intensity"
PLATE_META = ("RESEARCH_PROJECT", "SCAN_ID", "DATE_CREATED", "SCAN_DATE", "CELL_ID", "MASTER_CELL_ID", "COSMIC_ID",
              "CELL_LINE_NAME", "SANGER_MODEL_ID", "SEEDING_DENSITY", "DRUGSET_ID", "ASSAY", "DURATION")
RULE_ID = "gdsc2-registered"
# Read from Table S3 of the supplement (page 9 of oncotarget-07-76534-s001.pdf) for the two lines of the pair.
PUBLISHED_TABLE_S3 = {
    "where": "Murai et al. 2016, supplementary Table S3 (page 9 of the supplement PDF)",
    "assay": "talazoparib alone, CellTiter-Glo after 5 or 7 days, 96-well plates (the paper's Methods)",
    "columns": {"ic50_nM": "IC50 of talazoparib (nM)",
                "slfn11_affymetrix_log2": "SLFN11 transcript (Affymetrix value, log2)"},
    "rows": {"NCI-H1105": {"ic50_nM": 6.54, "slfn11_affymetrix_log2": 8.92},
             "NCI-H146": {"ic50_nM": 12.07, "slfn11_affymetrix_log2": 4.43}},
}
LICENCE_NOTE = ("GDSC data are distributed by the Wellcome Sanger Institute; cite Iorio et al., Cell 2016 and "
                "Yang et al., Nucleic Acids Res 2013. The terms page could not be opened from the environment that "
                "wrote this file (the GDSC website now returns 410 Gone and points to Cell Model Passports), so "
                "check the current terms before reusing these values outside QHL.")
PUBCHEM_URL = "https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"
CMP_URL = "https://cellmodelpassports.sanger.ac.uk/passports/{sidm}"
CELLOSAURUS_URL = "https://www.cellosaurus.org/{rrid}"


def well_of_position(position, columns=PLATE_COLUMNS_1536):
    """Well name of a 1-based, row-wise POSITION (the raw-data dictionary): 1 -> A01, 49 -> B01, 1536 -> AF48."""
    import workspace_intake as wi
    index = int(position) - 1
    if index < 0 or index >= 32 * columns:
        raise ValueError(f"POSITION {position} is outside a 1536-well plate")
    row, column = divmod(index, columns)
    return f"{wi.row_name(row)}{column + 1:02d}"


def read_source_plates(raw_path, barcodes):
    """Every raw row of the given plates: ``{barcode: {"meta": {column: set}, "wells": {position: [rows]}}}``.

    Rows are ``(tag, drug_id, conc, intensity)`` as text, the form
    ``external_test.classify_well`` takes. Plates are contiguous in the file,
    so reading stops once each wanted plate has ended.
    """
    wanted, finished, out = set(barcodes), set(), {}
    with xt._open_raw(raw_path) as text:
        header = next(csv.reader([text.readline()]))
        if tuple(header) != xt.RAW_COLUMNS + (xt.RAW_RESERVED,):
            raise ValueError(f"Unexpected GDSC2 raw header {header}")
        ix = {name: i for i, name in enumerate(header)}
        last = None
        for line in text:
            parts = line.split(",", 2)
            if len(parts) < 3:
                continue
            barcode = parts[1]
            if barcode != last:
                if last in wanted:
                    finished.add(last)
                    if finished == wanted:
                        break
                last = barcode
            if barcode not in wanted:
                continue
            fields = next(csv.reader([line.rstrip("\r\n")]))
            plate = out.setdefault(barcode, {"meta": defaultdict(set), "wells": defaultdict(list)})
            for key in PLATE_META:
                plate["meta"][key].add(fields[ix[key]])
            plate["wells"][fields[ix["POSITION"]]].append(
                (fields[ix["TAG"]], fields[ix["DRUG_ID"]], fields[ix["CONC"]], fields[ix["INTENSITY"]]))
    missing = wanted - set(out)
    if missing:
        raise ValueError(f"Plates not in the raw file: {sorted(missing)}")
    return out


def summarize_plate(barcode, plate, drug_id, conc_text):
    """The plate's metadata, its control wells and the one drug well at the chosen dose (source text kept)."""
    meta = {}
    for key, values in plate["meta"].items():
        if len(values) != 1:
            raise ValueError(f"Plate {barcode}: {key} has several values {sorted(values)}")
        meta[key] = next(iter(values))
    vehicle, blank, drug, kinds, series = [], [], [], Counter(), {}
    for position, rows in plate["wells"].items():
        kind, row = xt.classify_well(rows)
        kinds[kind if kind != "other_tag" else "other_tag:" + "+".join(sorted({r[0] for r in rows}))] += 1
        if kind in ("negative_control", "blank"):
            (vehicle if kind == "negative_control" else blank).append(
                {"position": int(position), "well": well_of_position(position), "tag": row[0], "intensity": row[3]})
        elif kind == "drug" and row[1] == drug_id:
            series[row[0]] = row[2]
            if row[2] == conc_text:
                drug.append({"position": int(position), "well": well_of_position(position), "tag": row[0],
                             "conc": row[2], "intensity": row[3],
                             "backfill_rows": sum(1 for r in rows if r[0] == xt.BACKFILL_TAG)})
    if len(drug) != 1:
        raise ValueError(f"Plate {barcode}: expected one well of drug {drug_id} at {conc_text}, found {len(drug)}")
    return {"barcode": barcode, "meta": meta, "vehicle": sorted(vehicle, key=lambda w: w["position"]),
            "blank": sorted(blank, key=lambda w: w["position"]), "drug": drug[0],
            "well_kinds": dict(sorted(kinds.items())),
            "series_uM": sorted({float(v) for v in series.values()}, reverse=True),
            "series_tags": dict(sorted(series.items(), key=lambda kv: int(kv[0].split("-D")[1].split("-")[0])))}


def registered_rule():
    """The label rule of external test 1, as committed in its analysis plan."""
    plan = json.loads(xt.PLAN_PATH.read_text(encoding="utf-8"))["labels"]
    return {"id": RULE_ID, "source": str(xt.PLAN_PATH.relative_to(ROOT)), "normalization": plan["normalization"],
            "negative_control": plan["negative_control"], "blank": plan["blank"],
            "missing_controls": plan["missing_controls"], "floor_log2": plan["floor_log2"],
            "min_control_wells": plan["min_control_wells"], "replicate_wells": plan["replicate_wells"],
            "other_tags": plan["other_tags"]}


def _median(values):
    return float(statistics.median(values))


def measure_plates(plates, floor_log2):
    """Independent recompute of the registered rule from plate summaries (no workspace code)."""
    out = []
    for plate in plates:
        vehicle = [float(w["intensity"]) for w in plate["vehicle"]]
        blank = [float(w["intensity"]) for w in plate["blank"]]
        v_mean, b_mean = sum(vehicle) / len(vehicle), sum(blank) / len(blank)
        value = (float(plate["drug"]["intensity"]) - b_mean) / (v_mean - b_mean)
        out.append({"barcode": plate["barcode"], "n_vehicle": len(vehicle), "vehicle_mean": v_mean,
                    "vehicle_sd": statistics.stdev(vehicle), "n_blank": len(blank), "blank_mean": b_mean,
                    "blank_sd": statistics.stdev(blank), "viability": value,
                    "log2": math.log2(max(value, 2.0 ** floor_log2)), "floored": value < 2.0 ** floor_log2})
    return out


def collapse(per_plate):
    """Median of the wells within a plate (one well here), then the median across plates."""
    value = _median([p["log2"] for p in per_plate])
    return {"log2": value, "percent_of_vehicle": 100.0 * 2.0 ** value, "n_plates": len(per_plate)}


def _csv_text(rows):
    buffer = io.StringIO()
    csv.writer(buffer, lineterminator="\n").writerows(rows)
    return buffer.getvalue()


def command_extract(args):
    selection = json.loads(SELECTION_PATH.read_text(encoding="utf-8"))
    pair = selection["chosen_pair"]
    cells = [pair["high_biomarker"], pair["low_biomarker"]]          # A = high SLFN11, B = low SLFN11
    compound, dose = selection["compound"], selection["step3_dose"]
    conc_text, drug_id, broad = dose["gdsc_conc_text"], compound["gdsc_drug_id"], compound["prism_broad_id"]
    raw = Path(args.raw)
    source = read_source_plates(raw, [b for c in cells for b in c["plates"]])
    rule = registered_rule()
    identity = {r["gdsc_drug_id"]: r for r in xt.read_table(xt.IDENTITY_CSV)}[drug_id]
    structure = xt.prism_structures([broad])[broad]
    if structure["inchikey"] != identity["gdsc_parent_inchikey"] or identity["identity"] != "verified":
        raise ValueError("The PRISM structure and the GDSC compound do not agree")
    screened = xt.read_screened()[drug_id]
    cohort = {r["row_id"]: r for r in read_cohort()}
    files = {}
    files["drug"] = ("# Talazoparib (GDSC drug 1259, PRISM BRD-K95142244-001-01-5). SMILES from the PRISM 19Q4 "
                     "treatment table;\n# its parent InChIKey equals that of the GDSC compound "
                     f"({structure['inchikey']}, PubChem CID {identity['gdsc_pubchem_cids']}).\n"
                     f"{structure['smiles'][0]}\ttalazoparib\n")
    sample_rows = [["sample_code", "sample_type", "tissue", "donor_code", "expression_normalization", "notes"]]
    plate_rows = [["plate", "well", "sample", "compound", "concentration", "unit", "exposure", "control", "replicate",
                   "notes"]]
    outcome_rows = [["plate", "well", "value", "readout", "unit"]]
    plates_out, cells_out = [], []
    for role, cell in zip(("A", "B"), cells):
        name = cell["cell_line_name"]
        summaries = []
        for index, barcode in enumerate(cell["plates"], start=1):
            summary = summarize_plate(barcode, source[barcode], drug_id, conc_text)
            meta = summary["meta"]
            if meta["SANGER_MODEL_ID"] != cell["sanger_model_id"] or meta["DRUGSET_ID"] != pair["drugset"]:
                raise ValueError(f"Plate {barcode} is not {name} on drug set {pair['drugset']}")
            summaries.append(summary)
            drug = summary["drug"]
            plate_rows.append([barcode, drug["well"], name, "talazoparib", conc_text, "uM", EXPOSURE_AS_WRITTEN, "",
                               str(index), f"GDSC2 8.5 POSITION {drug['position']}, TAG {drug['tag']}"])
            outcome_rows.append([barcode, drug["well"], drug["intensity"], READOUT, UNIT])
            for kind, wells in (("vehicle", summary["vehicle"]), ("blank", summary["blank"])):
                for w in wells:
                    plate_rows.append([barcode, w["well"], name if kind == "vehicle" else "",
                                       "DMSO" if kind == "vehicle" else "", "", "", EXPOSURE_AS_WRITTEN, kind, "",
                                       f"GDSC2 8.5 POSITION {w['position']}, TAG {w['tag']}"])
                    outcome_rows.append([barcode, w["well"], w["intensity"], READOUT, UNIT])
        measured = measure_plates(summaries, rule["floor_log2"])
        for summary, m in zip(summaries, measured):
            meta = summary["meta"]
            plates_out.append({
                "barcode": summary["barcode"], "cell": name, "role": role, "replicate_plate": len(
                    [p for p in plates_out if p["cell"] == name]) + 1,
                "scan_id": meta["SCAN_ID"], "date_created": meta["DATE_CREATED"], "scan_date": meta["SCAN_DATE"],
                "research_project": meta["RESEARCH_PROJECT"], "drugset_id": meta["DRUGSET_ID"],
                "cell_id": meta["CELL_ID"], "seeding_density": meta["SEEDING_DENSITY"],
                "drug_well": summary["drug"], "dose_series_uM": summary["series_uM"],
                "dose_series_tags": summary["series_tags"], "well_kinds": summary["well_kinds"],
                "controls": {"vehicle_wells": m["n_vehicle"], "vehicle_mean": m["vehicle_mean"],
                             "vehicle_sd": m["vehicle_sd"], "blank_wells": m["n_blank"], "blank_mean": m["blank_mean"],
                             "blank_sd": m["blank_sd"]},
                "viability": m["viability"], "log2": m["log2"], "floored": m["floored"]})
        row = cohort[cell["row_id"]]
        first = summaries[0]["meta"]
        sample_rows.append([name, "cell line", cell["oncotree_lineage"], cell["donor_group"].split(":", 1)[-1],
                            "log2(TPM+1)", f"Sanger {cell['sanger_model_id']}; DepMap {cell['depmap_id']}; RRID "
                            f"{cell['rrid']}; COSMIC {cell['cosmic_id']}"])
        cells_out.append({
            "role": role, "name": name, "sanger_model_id": cell["sanger_model_id"], "depmap_id": cell["depmap_id"],
            "rrid": cell["rrid"], "cosmic_id": cell["cosmic_id"], "tissue": cell["oncotree_lineage"],
            "subtype": cell["oncotree_subtype"], "donor_code": cell["donor_group"].split(":", 1)[-1],
            "gdsc_cell_id": first["CELL_ID"], "seeding_density": first["SEEDING_DENSITY"],
            "prism_role_of_donor": row["prism_role_of_donor"], "cohort_row_id": cell["row_id"],
            "plates": cell["plates"], "slfn11_log2_tpm1_depmap_24q4": cell["biomarker_log2_tpm1"],
            "links": {"cell_model_passports": CMP_URL.format(sidm=cell["sanger_model_id"]),
                      "cellosaurus": CELLOSAURUS_URL.format(rrid=cell["rrid"])},
            "expected": collapse(measured)})
    a, b = cells_out
    difference = {"log2": a["expected"]["log2"] - b["expected"]["log2"],
                  "percentage_points": a["expected"]["percent_of_vehicle"] - b["expected"]["percent_of_vehicle"]}
    a_plates = [p["log2"] for p in plates_out if p["role"] == "A"]
    b_plates = [p["log2"] for p in plates_out if p["role"] == "B"]
    lower_b = sum(1 for x in a_plates for y in b_plates if y < x)
    experiment = {
        "format": EXPERIMENT_FORMAT, "experiment_id": "qhl-published-example-1",
        "title": "Talazoparib at 10 nM in two small cell lung cancer lines (GDSC2 release 8.5)",
        "created_utc": kb.utc_now(), "git_head": xt.git_head(), "code_sha256": kb.sha256_file(Path(__file__)),
        "selection": {"file": str(SELECTION_PATH.relative_to(ROOT)), "sha256": kb.sha256_file(SELECTION_PATH),
                      "status": selection["status"], "rule": selection["rule"]},
        "study": {
            "name": "Genomics of Drug Sensitivity in Cancer (GDSC2)", "release": "8.5", "registry_id": STUDY,
            "role": selection["study_role"], "reserved_confirmation_untouched": selection[
                "reserved_confirmation_untouched"],
            "file": raw.name, "file_sha256": kb.sha256_file(raw), "url": RAW_URL, "dictionary_url": DICTIONARY_URL,
            "how_to_find_a_well": ("Open the release file and filter BARCODE and POSITION: each committed well "
                                   "names both in plate-map.csv (notes column)."),
            "citation": ("Iorio F et al. A landscape of pharmacogenomic interactions in cancer. Cell "
                         "2016;166:740-754. Yang W et al. Genomics of Drug Sensitivity in Cancer (GDSC). Nucleic "
                         "Acids Res 2013;41:D955-D961."),
            "site_note": ("The GDSC website (cancerrxgene.org) now answers 410 Gone and says the data moved to "
                          "Cell Model Passports downloads and the Sanger DepMap; the release file above still "
                          "downloads."),
            "licence_note": LICENCE_NOTE},
        "compound": {"name": "talazoparib", "gdsc_name": screened["name"], "synonyms": ", ".join(screened["synonyms"]),
                     "gdsc_drug_id": drug_id, "prism_broad_id": broad, "target": screened["target"],
                     "target_pathway": screened["pathway"], "smiles": structure["smiles"][0],
                     "smiles_source": "PRISM 19Q4 secondary-screen treatment table",
                     "parent_inchikey": structure["inchikey"], "pubchem_cid": identity["gdsc_pubchem_cids"],
                     "pubchem_url": PUBCHEM_URL.format(cid=identity["gdsc_pubchem_cids"]),
                     "identity_check": (f"{identity['identity']}: {identity['reason'].replace('_', ' ')} "
                                        f"({xt.IDENTITY_CSV.relative_to(ROOT)})")},
        "cells": cells_out,
        "dose": {"concentration_as_released": conc_text, "unit": "uM", "nanomolar": float(conc_text) * 1000.0,
                 "dilution": f"{plates_out[0]['drug_well']['tag']} (D1 is the highest of the plate's "
                             f"{len(plates_out[0]['dose_series_uM'])} concentrations)",
                 "model_tested_concentration_uM": dose["prism_tested_conc_uM"], "model_dose_code": dose["dose_code"]},
        "assay": {"name": "CellTiter-Glo (Promega), ATP luminescence", "as_released": first["ASSAY"],
                  "readout_column": "INTENSITY", "readout_unit": "raw reading as released (no unit stated)",
                  "plate_format": 1536, "exposure": f"{first['DURATION']} days (DURATION column)",
                  "exposure_h": float(first["DURATION"]) * 24.0},
        "plates": plates_out,
        "rule": rule,
        "expected": {"A_minus_B": difference,
                     "cross_plate_pairs_with_B_lower": f"{lower_b} of {len(a_plates) * len(b_plates)}",
                     "source_releases": "every well's raw reading; no collapsed value is taken from the source"},
        "published_measurements": PUBLISHED_TABLE_S3,
        "biomarker": {"panel_id": selection["chosen_association"]["id"], "gene": "SLFN11", "entrez": "91607",
                      "panel_file": str(PANEL_PATH.relative_to(ROOT)),
                      "check_file": "experiments/equation-search-1/biomarker-check.json"},
        "files": {key: {"name": name, "about": about} for key, (name, about) in FILES.items()},
        "attribution": "Measurements: GDSC2 release 8.5 (Wellcome Sanger Institute). " + LICENCE_NOTE,
    }
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    texts = {"drug": files["drug"], "samples": _csv_text(sample_rows), "plate": _csv_text(plate_rows),
             "outcomes": _csv_text(outcome_rows)}
    for key, (name, _about) in FILES.items():
        (out / name).write_text(texts[key], encoding="utf-8", newline="")
        experiment["files"][key]["sha256"] = kb.sha256_file(out / name)
    (out / EXPERIMENT_FILE).write_text(json.dumps(experiment, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({"wrote": str(out.relative_to(ROOT)) if out.is_relative_to(ROOT) else str(out),
                      "plates": len(plates_out), "wells": len(plate_rows) - 1,
                      "A": {a["name"]: a["expected"]}, "B": {b["name"]: b["expected"]},
                      "A_minus_B": difference}, indent=1))
    return 0


def load_experiment(directory=EXAMPLE_DIR):
    directory = Path(directory)
    experiment = json.loads((directory / EXPERIMENT_FILE).read_text(encoding="utf-8"))
    if experiment.get("format") != EXPERIMENT_FORMAT:
        raise ValueError(f"{directory} does not hold a published experiment")
    for key, entry in experiment["files"].items():
        if kb.sha256_file(directory / entry["name"]) != entry["sha256"]:
            raise ValueError(f"{entry['name']} differs from the file the experiment record lists")
    return experiment


def local_expression_csv(experiment, out_path, genes_wanted, directory=DEPMAP_DIR):
    """Pretreatment expression of the two cells from the local DepMap 24Q4 copy, or ``None`` when it is absent.

    Written to a session folder only; DepMap expression is never committed.
    """
    try:
        genes, row_of, matrix = load_expression(directory)
    except (OSError, ValueError):
        return None
    wanted = list(dict.fromkeys(list(genes_wanted) + ["SLFN11 (91607)"]))
    frame = eb.ExpressionFrame(genes, {})
    positions = frame.positions(wanted, eb.shared_entrez_ids(genes))
    if positions is None or any(c["depmap_id"] not in row_of for c in experiment["cells"]):
        return None
    rows = [["sample_code"] + [genes[p] for p in positions]]
    for cell in experiment["cells"]:
        values = np.asarray(matrix[row_of[cell["depmap_id"]]], dtype=np.float64)[positions]
        rows.append([cell["name"]] + [repr(float(v)) for v in values])
    Path(out_path).write_text(_csv_text(rows), encoding="utf-8")
    return Path(out_path)


def e2_pair_contributions(checkpoint, compound_id, frame, a, b, tested_uM, top=6):
    """Per-gene terms of the E2 difference A - B for one drug and dose (the model is linear in each gene)."""
    manifest, arrays = eb.load_checkpoint(checkpoint)
    entry = {c["broad_id"]: c for c in manifest["compounds"]}[compound_id]
    genes = entry["screened_gene_ids"]
    positions = frame.positions(genes, eb.shared_entrez_ids(manifest["features"]["gene_ids"]))
    if positions is None:
        return None
    p = entry["prefix"]
    x = {}
    for cell in (a, b):
        raw = frame.take(cell, positions)
        raw = np.where(np.isfinite(raw), raw, arrays[f"{p}/x_med"])
        x[cell] = (raw - arrays[f"{p}/x_mu"]) / arrays[f"{p}/x_sd"]
    z = (math.log10(tested_uM) - entry["z_mu"]) / entry["z_sd"]
    coef = arrays[f"{p}/coef"]
    per_gene = np.zeros(len(genes))
    for block, info in entry["blocks"].items():
        if block not in ("X", "Xz"):
            continue
        idx = np.asarray(info["coef_index"], dtype=np.int64)
        cols = np.asarray(info["gene_positions"], dtype=np.int64)
        scale = 1.0 if block == "X" else z
        per_gene[cols] += (x[a][cols] - x[b][cols]) * scale * coef[idx]
    order = np.argsort(-np.abs(per_gene))
    raw_a, raw_b = frame.take(a, positions), frame.take(b, positions)
    return {"checkpoint": manifest["version"], "n_genes": len(genes), "total": float(per_gene.sum()),
            "biomarker_in_model": any(eb.gene_identifier(g)[1] == "91607" for g in genes),
            "top": [{"gene": genes[i], "contribution": float(per_gene[i]), "expression_a": float(raw_a[i]),
                     "expression_b": float(raw_b[i])} for i in order[:top]],
            "rule": "term of gene g = (x_A,g - x_B,g) * (w_g + z * v_g) on the model's standardized scale; the "
                    "terms add up to the E2 difference A - B"}


def _sign_word(value, tie=1e-12):
    return "tie" if abs(value) <= tie else ("A lower" if value < 0 else "B lower")


def walkthrough(experiment, state, contributions=None):
    """The four questions, answered from the session's own computation and the committed record."""
    cells = experiment["cells"]
    a, b = cells
    by_sample = {c["sample"]: c for c in state["conditions"] if c["compound"] == "talazoparib"}
    ca, cb = by_sample.get(a["name"]), by_sample.get(b["name"])
    if ca is None or cb is None:
        raise ValueError("The session does not hold both cells of the published experiment")
    va, vb = ca["measured"]["viability"], cb["measured"]["viability"]
    diff_log2 = va["value"] - vb["value"]
    diff_pp = va["percent_of_vehicle"] - vb["percent_of_vehicle"]
    lower, higher = (b, a) if diff_log2 > 0 else (a, b)
    nm = experiment["dose"]["nanomolar"]
    pct = {a["name"]: va["percent_of_vehicle"], b["name"]: vb["percent_of_vehicle"]}
    sentence = (f"At {nm:.0f} nM talazoparib for {experiment['assay']['exposure'].split(' (')[0]}, {lower['name']} "
                f"kept {pct[lower['name']]:.0f}% of its DMSO-control signal and {higher['name']} kept "
                f"{pct[higher['name']]:.0f}%, so {lower['name']} was inhibited more, by "
                f"{abs(diff_pp):.1f} percentage points.")
    models = state["models"]
    predictions = []
    for model in ("E0_dose_median", "E1_tissue", "E2_expression", "E2_scaled"):
        pa, pb = ca["predicted"][model], cb["predicted"][model]
        row = {"model": model, "label": state["model_labels"][model], "status": pa["status"],
               "checkpoint": pa.get("checkpoint"), "reason": pa.get("reason") if pa["status"] != "predicted" else
               (pb.get("reason") if pb["status"] != "predicted" else None)}
        if pa["status"] == pb["status"] == "predicted":
            d = pa["value"] - pb["value"]
            ordering = ("no cell term: the same value for both cells" if abs(d) <= 1e-12 else
                        "right" if (d < 0) == (diff_log2 < 0) else "wrong")
            row.update(a=pa["value"], b=pb["value"], difference=d, ordering=ordering)
        predictions.append(row)
    available = any(p["status"] == "predicted" for p in predictions)
    group = next((g for g in state["groups"] if g["group_id"] == ca["group_id"]), None)
    ref = group["scaled_reference"] if group else None
    panel = json.loads(PANEL_PATH.read_text(encoding="utf-8"))
    entry = {x["id"]: x for x in panel["associations"]}[experiment["biomarker"]["panel_id"]]
    check = json.loads((ROOT / experiment["biomarker"]["check_file"]).read_text(encoding="utf-8"))
    checked = {x["id"]: x for x in check["associations"]}[entry["id"]]
    sources = [{"citation": panel["sources"][s]["citation"], "pmid": panel["sources"][s]["pmid"],
                "doi": panel["sources"][s]["doi"], "response_data_from": panel["sources"][s]["response_data_from"],
                "checked_from": panel["sources"][s]["checked_from"],
                "links": {"pubmed": f"https://pubmed.ncbi.nlm.nih.gov/{panel['sources'][s]['pmid']}/",
                          "pmc": "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5340226/" if s == "murai2016" else None}}
               for s in entry["sources"]]
    published = experiment["published_measurements"]
    rows = published["rows"]
    expected_lower = a if a["slfn11_log2_tpm1_depmap_24q4"] > b["slfn11_log2_tpm1_depmap_24q4"] else b
    paper_lower = min(cells, key=lambda c: rows[c["name"]]["ic50_nM"])
    agrees = expected_lower["name"] == lower["name"]
    plates_a = [p["log2"] for p in experiment["plates"] if p["role"] == "A"]
    plates_b = [p["log2"] for p in experiment["plates"] if p["role"] == "B"]
    overlap = min(plates_a) < max(plates_b) if diff_log2 > 0 else min(plates_b) < max(plates_a)
    measured_check = checked["measured_in_gdsc2_development_data"]
    e2_check = next(v for k, v in checked["model_implied"].items() if k.startswith("E2_expression"))
    explain = []
    if agrees:
        explain.append(f"The published association expects {expected_lower['name']} (higher SLFN11) to be more "
                       f"sensitive, and here it was inhibited more.")
    else:
        explain.append(f"No. The published association expects {expected_lower['name']} (higher SLFN11) to be "
                       f"more sensitive, but in this GDSC2 measurement {lower['name']} was inhibited more. The "
                       "SLFN11 association does not explain this pair at this dose and exposure.")
    same = paper_lower["name"] == expected_lower["name"]
    explain.append(f"The source's own measurements for these two lines {'order them as the association does' if same else 'do not order them as the association does'}: "
                   f"IC50 {rows[a['name']]['ic50_nM']} nM for {a['name']} and {rows[b['name']]['ic50_nM']} nM for "
                   f"{b['name']} ({published['assay']}). GDSC2 used 4 days in 1536-well plates. A PARP inhibitor "
                   "kills over several rounds of DNA replication, so the shorter exposure is one possible reason "
                   "the two results differ; nothing here tests that.")
    if overlap:
        pa = sorted(100.0 * 2.0 ** v for v in plates_a)
        pb = sorted(100.0 * 2.0 ** v for v in plates_b)
        explain.append(f"The plates overlap: {a['name']} ranged {pa[0]:.0f}-{pa[-1]:.0f}% over {len(pa)} plates and "
                       f"{b['name']} {pb[0]:.0f}-{pb[-1]:.0f}% over {len(pb)}, and "
                       f"{experiment['expected']['cross_plate_pairs_with_B_lower']} plate pairs put {b['name']} "
                       "lower. The measured difference is small next to the plate-to-plate spread.")
    if contributions:
        top = ", ".join(f"{g['gene'].split(' (')[0]} {g['contribution']:+.3f}" for g in contributions["top"][:3])
        explain.append(("QHL's E2 model reads SLFN11 directly. " if contributions["biomarker_in_model"] else
                        f"SLFN11 is not one of the {contributions['n_genes']} genes in QHL's E2 model for this drug, "
                        "so the model did not use it. ")
                       + f"Its predicted difference ({contributions['total']:+.3f} log2) is a sum of many small gene "
                       f"terms; the largest are {top}.")
    return {
        "experiment_id": experiment["experiment_id"], "title": experiment["title"],
        "blinding": ("Not blinded: these outcomes were public before any prediction shown here was made. "
                     "New sessions start in blinded mode."),
        "selection": experiment["selection"],
        "q1": {"compound": experiment["compound"], "cells": cells, "dose": experiment["dose"],
               "assay": experiment["assay"], "study": experiment["study"]},
        "q2": {"a": {"name": a["name"], "measured": va}, "b": {"name": b["name"], "measured": vb},
               "difference": {"log2": diff_log2, "percentage_points": diff_pp, "direction": "A minus B"},
               "sentence": sentence, "plates": experiment["plates"], "rule": experiment["rule"],
               "controls": ("Each plate holds one cell line. Its 126 DMSO wells (tag NC-1) set 100% and its 28 "
                            "media-only blank wells (tag B, no cells) set 0%: viability = (reading - blank mean) / "
                            "(DMSO mean - blank mean). The 6 untreated wells (NC-0) are not used."),
               "replicates": (f"One talazoparib well per plate at this dose. {a['name']}: {len(plates_a)} plates "
                              f"seeded the same day; {b['name']}: {len(plates_b)} plates from separate runs. "
                              "QHL takes the median of a plate's wells, then the median across plates; with two "
                              "plates that median is the mean of their log2 values."),
               "collapsed": ("The source releases every well's raw reading, so nothing here is a collapsed value "
                             "from the source; GDSC's fitted IC50 and AUC are not used."),
               "cross_plate": experiment["expected"]["cross_plate_pairs_with_B_lower"],
               "seeding_note": (f"The lines were seeded at different densities ({a['seeding_density']} and "
                                f"{b['seeding_density']} per well) and scanned on different plates, so raw "
                                "readings are not compared across lines; only each line's own DMSO-normalized "
                                "value is.")},
        "q3": {"available": available, "models": models["label"], "kind": models["kind"],
               "predictions": predictions,
               "measured_difference_log2": diff_log2,
               "reference": ref,
               "unit": state["predicted_unit"],
               "training": [
                   "Drug: talazoparib was in the training data of E0, E1 and E2 (PRISM HTS002, five-day pooled "
                   "assay). Each drug has its own coefficients, so this is a known-drug prediction.",
                   "Cells and donors: neither line, nor any line from its donor, was in PRISM training or the "
                   "PRISM holdout (cohort role not_in_prism_split).",
                   "Scaled E2: its multiplier lambda was fitted on all 466 GDSC2 development donors, including "
                   "these two lines' measurements at this dose, so the scaled-E2 magnitude is not independent of "
                   "this pair.",
                   "Equation search 1 also used these GDSC2 measurements as development data."],
               "unavailable_note": None if available else (
                   "Research weights are not installed on this machine, so no QHL prediction is shown. The "
                   "measurements above are real. The synthetic demonstration model is a separate choice "
                   "('Load synthetic example') and is never used for this experiment.")},
        "q4": {"association": {k: entry[k] for k in ("id", "compound", "gene", "expected_direction", "cell_context",
                                                     "biomarker_measured_as", "evidence", "flags")},
               "sources": sources,
               "published_for_pair": {"where": published["where"], "assay": published["assay"],
                                      "columns": published["columns"], "rows": rows,
                                      "lower_ic50": paper_lower["name"]},
               "pair_expression": [{"name": c["name"], "slfn11_log2_tpm1": c["slfn11_log2_tpm1_depmap_24q4"],
                                    "source": "DepMap 24Q4 pretreatment RNA (log2(TPM+1)), as recorded at selection"}
                                   for c in cells],
               "aggregate_check": {"tested_concentration_uM": checked["tested_concentration_uM"],
                                   "cell_context": checked["cell_context_used"],
                                   "measured": measured_check, "e2_model_implied": e2_check,
                                   "file": experiment["biomarker"]["check_file"]},
               "model_use": contributions,
               "model_use_note": (None if contributions else
                                  "Which genes the model used for this pair needs the research weights, which are "
                                  "not installed here."),
               "explains_pair": agrees, "explanation": explain},
    }


def _read_committed(directory, experiment):
    """Plates rebuilt from the committed plate map and outcomes with the csv module only (no workspace code)."""
    directory = Path(directory)
    with open(directory / experiment["files"]["plate"]["name"], newline="", encoding="utf-8") as handle:
        layout = list(csv.DictReader(handle))
    with open(directory / experiment["files"]["outcomes"]["name"], newline="", encoding="utf-8") as handle:
        values = {(r["plate"], r["well"]): r["value"] for r in csv.DictReader(handle)}
    plates = OrderedDict()
    for row in layout:
        plate = plates.setdefault(row["plate"], {"barcode": row["plate"], "vehicle": [], "blank": [], "drug": None,
                                                 "sample": None})
        well = {"well": row["well"], "intensity": values[(row["plate"], row["well"])], "notes": row["notes"]}
        if row["control"] == "vehicle":
            plate["vehicle"].append(well)
        elif row["control"] == "blank":
            plate["blank"].append(well)
        else:
            if plate["drug"] is not None:
                raise ValueError(f"Plate {row['plate']} has two drug wells")
            plate["drug"], plate["sample"] = well, row["sample"]
    return list(plates.values()), layout, values


def _close(a, b, tolerance=1e-12):
    return a is not None and b is not None and abs(float(a) - float(b)) <= tolerance


def command_check(args):
    import workspace as ws
    directory = Path(args.dir)
    experiment = load_experiment(directory)
    report, failures = OrderedDict(), []

    def step(name, ok, detail):
        report[name] = {"result": "passed" if ok is True else "FAILED" if ok is False else "not run",
                        "detail": detail}
        if ok is False:
            failures.append(name)

    rule = experiment["rule"]
    plates, layout, values = _read_committed(directory, experiment)
    independent = {p["barcode"]: m for p, m in zip(plates, measure_plates(plates, rule["floor_log2"]))}
    recorded = {p["barcode"]: p for p in experiment["plates"]}
    plate_ok = all(_close(independent[b]["log2"], recorded[b]["log2"]) and
                   _close(independent[b]["vehicle_mean"], recorded[b]["controls"]["vehicle_mean"])
                   and _close(independent[b]["blank_mean"], recorded[b]["controls"]["blank_mean"])
                   and independent[b]["n_vehicle"] == recorded[b]["controls"]["vehicle_wells"]
                   and independent[b]["n_blank"] == recorded[b]["controls"]["blank_wells"] for b in recorded)
    by_cell = defaultdict(list)
    for p in plates:
        by_cell[p["sample"]].append(independent[p["barcode"]])
    cell_values = {name: collapse(rows) for name, rows in by_cell.items()}
    with tempfile.TemporaryDirectory() as tmp:
        session = ws.load_published(ws.UnavailableModels(), Path(tmp) / "no-weights", directory)
        state = session.state()
    shown = {c["sample"]: c["measured"]["viability"] for c in state["conditions"]}
    app_ok = all(_close(shown[c["name"]]["value"], c["expected"]["log2"]) and
                 _close(shown[c["name"]]["percent_of_vehicle"], c["expected"]["percent_of_vehicle"], 1e-9)
                 for c in experiment["cells"])
    unavailable = all(p["status"] == "unavailable" for c in state["conditions"] for p in c["predicted"].values())
    step("1. committed readings give the committed numbers", plate_ok and app_ok and unavailable and all(
        _close(cell_values[c["name"]]["log2"], c["expected"]["log2"]) for c in experiment["cells"]), {
        "independent_recompute": {n: v for n, v in cell_values.items()},
        "workspace_page_values": {n: {"log2": v["value"], "percent_of_vehicle": v["percent_of_vehicle"]}
                                  for n, v in shown.items()},
        "without_weights_every_prediction_is_unavailable": unavailable,
        "A_minus_B_log2": state["published"]["q2"]["difference"]["log2"]})

    raw = Path(args.raw)
    if raw.exists():
        digest = kb.sha256_file(raw)
        source = read_source_plates(raw, list(recorded))
        mismatches = 0
        for row in layout:
            found = re.match(r"GDSC2 8\.5 POSITION (\d+), TAG (\S+)$", row["notes"])
            rows = source[row["plate"]]["wells"].get(found.group(1), []) if found else []
            kind, picked = xt.classify_well(rows) if rows else (None, None)
            if (picked is None or picked[0] != found.group(2) or well_of_position(found.group(1)) != row["well"]
                    or picked[3] != values[(row["plate"], row["well"])]):
                mismatches += 1
        step("2. every committed reading equals the source file", digest == experiment["study"]["file_sha256"]
             and mismatches == 0, {"file": raw.name, "sha256_matches_record": digest == experiment["study"][
                 "file_sha256"], "wells_compared": len(layout), "mismatches": mismatches})
    else:
        step("2. every committed reading equals the source file", None, f"{raw} is not on this machine")

    if LABELS_PATH.exists():
        wanted = {c["cohort_row_id"]: c for c in experiment["cells"]}
        labels = {}
        with gzip.open(LABELS_PATH, "rt", encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                if row["row_id"] in wanted:
                    labels[row["row_id"]] = float(row[f"log2_viability_floor_{rule['floor_log2']}"])
        ok = len(labels) == 2 and all(_close(labels[k], c["expected"]["log2"]) for k, c in wanted.items())
        step("3. per-cell values equal QHL's saved GDSC2 labels", ok,
             {wanted[k]["name"]: {"saved_label": v, "shown": wanted[k]["expected"]["log2"]} for k, v in labels.items()})
    else:
        step("3. per-cell values equal QHL's saved GDSC2 labels", None, f"{LABELS_PATH} is not on this machine")

    if ws.frozen_paths():
        models = ws.load_models("frozen")
        with tempfile.TemporaryDirectory() as tmp:
            session = ws.load_published(models, Path(tmp) / "published", directory)
            state = session.state()
            page = {(c["sample"], m): p.get("value") for c in state["conditions"] for m, p in c["predicted"].items()}
            expression = Path(tmp) / "published" / "uploads"
            expression = next(iter(sorted(expression.glob("*expression*.csv"))), None)
            if expression is None:
                step("4. predictions equal the CLI and the committed predictions", None,
                     "no local DepMap 24Q4 expression for the two cells")
            else:
                _s, _state, rows = ws.run_predict(
                    models, [str(directory / experiment["files"]["drug"]["name"])],
                    str(directory / experiment["files"]["samples"]["name"]), str(expression),
                    str(directory / experiment["files"]["plate"]["name"]), None, Path(tmp) / "cli", blinded=True)
                cli = {(r["sample"], r["model"]): r["prediction"] for r in rows}
                committed = {}
                with gzip.open(xt.PREDICTIONS_CSV, "rt", encoding="utf-8", newline="") as handle:
                    for row in csv.DictReader(handle):
                        for c in experiment["cells"]:
                            if row["row_id"] == c["cohort_row_id"]:
                                for m in ("E0_dose_median", "E1_tissue", "E2_expression"):
                                    committed[(c["name"], m)] = float(row[m])
                same_cli = all(_close(page[k], cli[k]) for k in page if page[k] is not None) and \
                    set(k for k in page if page[k] is not None) == set(k for k in cli if cli[k] is not None)
                same_committed = all(_close(page[k], v, 1e-9) for k, v in committed.items())
                contributions = state["published"]["q4"]["model_use"]
                sums = contributions is not None and _close(
                    contributions["total"], page[(experiment["cells"][0]["name"], "E2_expression")] -
                    page[(experiment["cells"][1]["name"], "E2_expression")], 1e-9)
                step("4. predictions equal the CLI and the committed predictions", same_cli and same_committed
                     and sums, {"page": {f"{k[0]} {k[1]}": v for k, v in sorted(page.items())},
                                "workspace_predict_command": same_cli,
                                "committed_external_test_predictions": same_committed,
                                "e2_gene_terms_add_up_to_the_e2_difference": sums})
    else:
        step("4. predictions equal the CLI and the committed predictions", None,
             "the frozen research checkpoints are not on this machine")
    print(json.dumps(report, indent=1))
    if failures:
        print("FAILED: " + "; ".join(failures), file=sys.stderr)
        return 1
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("select", help="choose the example from metadata, expression and the literature panel")
    p = sub.add_parser("extract", help="write the source-linked example from the GDSC2 8.5 raw file")
    p.add_argument("--raw", default=str(xt.RAW_ZIP))
    p.add_argument("--out", default=str(EXAMPLE_DIR))
    p = sub.add_parser("check", help="recompute every displayed number from what this machine has")
    p.add_argument("--raw", default=str(xt.RAW_ZIP))
    p.add_argument("--dir", default=str(EXAMPLE_DIR))
    args = parser.parse_args(argv)
    return {"select": command_select, "extract": command_extract, "check": command_check}[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
