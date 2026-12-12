"""Parsers for the local experiment workspace: what a lab uploads, read without changing it.

Every function here reads one uploaded file and reports what it holds. Nothing
is fitted, nothing is transformed silently and nothing leaves the machine.
The readers reuse the existing QHL parsers: ``cell_contrast.read_smiles``,
``external_test.parent_structure`` (RDKit parent InChIKey),
``known_drug_bundle.read_csv`` (only the specified columns are accepted, so
outcomes cannot travel inside a plate map and names cannot travel inside coded
metadata), ``known_drug_bundle.to_micromolar`` and ``normalize_exposure``, and
``equation_benchmark.gene_identifier``.
"""

from __future__ import annotations

import csv
import io
import math
import re
import sys
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import cell_contrast as cc  # noqa: E402
import equation_benchmark as eb  # noqa: E402
import external_test as xt  # noqa: E402
import known_drug_bundle as kb  # noqa: E402


class IntakeError(ValueError):
    """An uploaded file that cannot be used as the kind of file it was uploaded as."""


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------
def read_text(path):
    return Path(path).read_bytes().decode("utf-8-sig", errors="replace")


def sniff_delimiter(text):
    """Tab when the first non-empty line has more tabs than commas, otherwise comma."""
    for line in text.splitlines():
        if line.strip() and not line.startswith("##"):
            return "\t" if line.count("\t") > line.count(",") else ","
    return ","


def read_strict(path, required, optional=(), name="file"):
    """``known_drug_bundle.read_csv`` for a comma- or tab-separated file.

    Unexpected columns are refused (``BundleError``): a plate map cannot carry
    outcomes, and sample metadata cannot carry anything but coded columns.
    """
    text = read_text(path)
    try:
        if sniff_delimiter(text) == "\t":
            rows = list(csv.reader(io.StringIO(text), delimiter="\t"))
            with tempfile.NamedTemporaryFile("w", suffix=".csv", newline="", encoding="utf-8",
                                             delete=False, dir=str(Path(path).parent)) as handle:
                csv.writer(handle).writerows(rows)
                converted = Path(handle.name)
            try:
                return kb.read_csv(converted, required, optional, name)
            finally:
                converted.unlink(missing_ok=True)
        return kb.read_csv(path, required, optional, name)
    except kb.BundleError as error:
        raise IntakeError(str(error)) from None


# ---------------------------------------------------------------------------
# DNA-only files
# ---------------------------------------------------------------------------
_MAF_COLUMNS = {"hugo_symbol", "variant_classification", "tumor_sample_barcode", "reference_allele",
                "tumor_seq_allele2", "tumor_seq_allele1"}
_VARIANT_COLUMNS = {"chrom", "chr", "chromosome", "pos", "position", "start_position", "ref", "alt",
                    "reference_allele", "alternate_allele", "hgvsp", "hgvsc", "protein_change",
                    "variant_classification", "hgvsp_short", "vaf", "zygosity", "genotype"}
DNA_EXPLANATION = (
    "This looks like a DNA variant file. It is kept and listed with this experiment, but the expression "
    "model reads measured pretreatment RNA only: one expression value per gene for each sample, as "
    "log2(TPM+1). No prediction can be made from DNA variants, and none is inferred from them. Upload a "
    "pretreatment expression CSV or TSV for these samples to continue.")


def detect_dna(name, text):
    """``{"format", "evidence"}`` when the file holds DNA variants rather than expression, else ``None``."""
    head = text[:20000]
    lines = [line for line in head.splitlines() if line.strip()]
    if not lines:
        return None
    if lines[0].startswith("##fileformat=VCF") or any(line.startswith("#CHROM\tPOS") for line in lines[:400]):
        return {"format": "VCF", "evidence": "VCF header (##fileformat=VCF / #CHROM POS)"}
    header_line = next((line for line in lines if not line.startswith("#")), "")
    delimiter = "\t" if header_line.count("\t") > header_line.count(",") else ","
    columns = {c.strip().strip('"').casefold() for c in header_line.split(delimiter)}
    if len(columns & _MAF_COLUMNS) >= 2:
        return {"format": "MAF", "evidence": "columns " + ", ".join(sorted(columns & _MAF_COLUMNS))}
    hits = columns & _VARIANT_COLUMNS
    if len(hits) >= 3:
        return {"format": "mutation table", "evidence": "columns " + ", ".join(sorted(hits))}
    if str(name).casefold().endswith((".vcf", ".vcf.gz", ".maf", ".bcf")):
        return {"format": "variant file", "evidence": "file extension"}
    return None


# ---------------------------------------------------------------------------
# Drug
# ---------------------------------------------------------------------------
def describe_structure(smiles=None, molblock=None, size=(340, 250)):
    """Identity and a 2D drawing of one structure, or why it cannot be read. No lookup of any kind."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, rdMolDescriptors
    from rdkit.Chem.Draw import rdMolDraw2D

    RDLogger.DisableLog("rdApp.*")
    out = {"readable": False, "canonical_smiles": None, "formula": None, "molecular_weight": None,
           "parent_inchikey": None, "n_fragments": None, "svg": None, "problem": None}
    try:
        mol = Chem.MolFromMolBlock(molblock) if molblock is not None else Chem.MolFromSmiles(str(smiles).strip())
    except Exception:  # noqa: BLE001 - an unreadable structure is reported, not raised
        mol = None
    if mol is None or mol.GetNumAtoms() == 0:
        out["problem"] = "RDKit cannot read this structure"
        return out
    canonical = Chem.MolToSmiles(mol)
    out.update(readable=True, canonical_smiles=canonical, formula=rdMolDescriptors.CalcMolFormula(mol),
               molecular_weight=round(float(Descriptors.MolWt(mol)), 3))
    parent = xt.parent_structure(canonical)
    if parent:
        out.update(parent_inchikey=parent["inchikey"], n_fragments=parent["n_fragments"])
    else:
        out["problem"] = "No InChIKey could be computed for this structure"
    try:
        drawer = rdMolDraw2D.MolDraw2DSVG(int(size[0]), int(size[1]))
        options = drawer.drawOptions()
        options.clearBackground = False
        options.bondLineWidth = 1.6
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
        drawer.FinishDrawing()
        svg = drawer.GetDrawingText()
        out["svg"] = svg[svg.index("<svg"):] if "<svg" in svg else None
    except Exception:  # noqa: BLE001 - a structure that cannot be drawn is still inspected as text
        out["svg"] = None
    return out


def parse_drug_file(path, name=None):
    """One compound from a SMILES file or a single-compound SDF/MOL file.

    Always returns a record, so an unfamiliar or unreadable file still opens
    for inspection: ``format``, ``label``, ``text`` (what was uploaded, capped),
    ``structure`` (``describe_structure``; the first compound when an SDF holds
    several), ``n_compounds`` and ``problem``.
    """
    name = name or Path(path).name
    text = read_text(path)
    record = {"source": name, "format": None, "label": Path(name).stem, "text": text[:4000],
              "truncated": len(text) > 4000, "structure": None, "problem": None, "smiles_as_uploaded": None,
              "n_compounds": 1}
    looks_sdf = "M  END" in text or "$$$$" in text or name.casefold().endswith((".sdf", ".mol", ".sd"))
    if looks_sdf:
        record["format"] = "SDF"
        blocks = [b for b in text.split("$$$$") if b.strip()]
        record["n_compounds"] = len(blocks)
        if len(blocks) != 1:
            record["problem"] = (f"The SDF holds {len(blocks)} compounds; upload one compound per file "
                                 "so each well maps to one structure")
            if not blocks:
                return record
        block = blocks[0]
        title = block.splitlines()[0].strip() if block.splitlines() else ""
        if title:
            record["label"] = title
        record["structure"] = describe_structure(molblock=block)
    else:
        record["format"] = "SMILES"
        try:
            line = cc.read_smiles(path)
        except (ValueError, UnicodeDecodeError) as error:
            record["problem"] = str(error)
            record["structure"] = {"readable": False, "problem": str(error), "svg": None,
                                   "parent_inchikey": None, "canonical_smiles": None}
            return record
        parts = line.split(None, 1)
        record["smiles_as_uploaded"] = parts[0]
        if len(parts) > 1 and parts[1].strip():
            record["label"] = parts[1].strip()
        record["structure"] = describe_structure(smiles=parts[0])
    if record["structure"] and not record["structure"]["readable"] and not record["problem"]:
        record["problem"] = record["structure"]["problem"]
    return record


# ---------------------------------------------------------------------------
# Samples
# ---------------------------------------------------------------------------
SAMPLE_TYPES = ("cell line", "primary human cells", "tumor-derived", "organoid")
_TYPE_WORDS = {
    "cell line": {"cell line", "cell_line", "cellline", "cell-line", "cancer cell line", "immortalized cell line"},
    "primary human cells": {"primary human cells", "primary cells", "primary_cells", "primary", "primary human cell",
                            "primary cell", "primary culture"},
    "tumor-derived": {"tumor-derived", "tumour-derived", "tumor derived", "tumor_derived", "tumor", "tumour",
                      "primary tumor", "primary tumour", "tumor sample", "tumor biopsy", "biopsy", "tumor tissue"},
    "organoid": {"organoid", "organoids", "pdo", "patient-derived organoid", "tumor organoid"},
}
SAMPLE_REQUIRED = ("sample_code", "sample_type", "tissue", "donor_code")
SAMPLE_OPTIONAL = ("expression_normalization", "notes")
NORMALIZATION_REQUIRED = "log2(TPM+1)"
_NORMALIZATION_WORDS = {
    "log2(TPM+1)": {"log2(tpm+1)", "log2 tpm+1", "log2(tpm + 1)", "log2tpm1", "log2_tpm_plus_1", "tpmlogp1",
                    "log2(tpm+1) protein coding"},
    "TPM": {"tpm", "unlogged tpm", "linear tpm"},
    "counts": {"counts", "raw counts", "read counts", "raw"},
    "FPKM": {"fpkm", "rpkm"},
}


def canonical_sample_type(text):
    folded = re.sub(r"\s+", " ", str(text or "").strip().casefold())
    for canonical, words in _TYPE_WORDS.items():
        if folded in words:
            return canonical
    return None


def canonical_normalization(text):
    """``(canonical or the text as given, recognised)``; blank is ``(None, True)``."""
    folded = re.sub(r"\s+", " ", str(text or "").strip().casefold())
    if not folded:
        return None, True
    for canonical, words in _NORMALIZATION_WORDS.items():
        if folded in words:
            return canonical, True
    return str(text).strip(), False


def parse_samples(path):
    """Coded sample metadata: ``sample_code, sample_type, tissue, donor_code`` (+ optional columns)."""
    rows = read_strict(path, SAMPLE_REQUIRED, SAMPLE_OPTIONAL, "The sample metadata file")
    if not rows:
        raise IntakeError("The sample metadata file has no rows")
    repeated = [c for c, n in Counter(r["sample_code"] for r in rows).items() if n > 1]
    if repeated:
        raise IntakeError("The sample metadata file repeats sample code(s): " + ", ".join(repeated[:10]))
    out = []
    for row in rows:
        if not row["sample_code"]:
            raise IntakeError("The sample metadata file has a row without a sample code")
        kind = canonical_sample_type(row["sample_type"])
        declared, recognised = canonical_normalization(row.get("expression_normalization", ""))
        problems = []
        if kind is None:
            problems.append(f"sample type '{row['sample_type']}' is not one of: " + ", ".join(SAMPLE_TYPES))
        if not row["donor_code"]:
            problems.append("donor code is blank: the sample cannot join a reference set")
        if not row["tissue"]:
            problems.append("tissue is blank")
        out.append({"sample_code": row["sample_code"], "sample_type": kind,
                    "sample_type_as_uploaded": row["sample_type"], "tissue": row["tissue"],
                    "donor_code": row["donor_code"], "normalization_declared": declared,
                    "normalization_recognised": recognised, "notes": row.get("notes", ""),
                    "problems": problems})
    return out


# ---------------------------------------------------------------------------
# Expression
# ---------------------------------------------------------------------------
_ENSEMBL = re.compile(r"^ENSG\d{9,}(\.\d+)?$", re.IGNORECASE)
_SAMPLE_HEADERS = {"sample", "sample_code", "sample_id", "cell_model_id", "model_id", "depmap_id", "sample code"}
_GENE_HEADERS = {"gene", "gene_id", "geneid", "symbol", "gene_symbol", "hugo_symbol", "ensembl", "ensembl_id",
                 "entrez", "entrez_id", "name", "gene name", "gene_name"}
GENE_FORMATS = {
    "depmap": "SYMBOL (ENTREZ), the DepMap header",
    "entrez": "Entrez gene id",
    "ensembl": "Ensembl gene id",
    "symbol": "gene symbol",
}


def gene_id_format(header):
    text = str(header).strip()
    symbol, entrez = eb.gene_identifier(text)
    if entrez is not None:
        return "depmap" if symbol else "entrez"
    if _ENSEMBL.match(text):
        return "ensembl"
    return "symbol"


def _strong_gene_fraction(values):
    values = [v for v in values if str(v).strip()]
    if not values:
        return 0.0
    return sum(1 for v in values if gene_id_format(v) != "symbol") / len(values)


def detect_normalization(values):
    """What the numbers look like. The models need log2(TPM+1); nothing is transformed here."""
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return {"verdict": "no_numbers", "compatible": False, "summary": "no numeric expression values",
                "min": None, "max": None, "median": None}
    low, high, mid = float(finite.min()), float(finite.max()), float(np.median(finite))
    integer_like = float(np.mean(np.abs(finite - np.round(finite)) < 1e-9))
    facts = {"min": low, "max": high, "median": mid, "fraction_integer": round(integer_like, 4)}
    if low < 0:
        return {**facts, "verdict": "negative_values", "compatible": False,
                "summary": "contains negative values, so it is not log2(TPM+1) (centred or z-scored values?)"}
    if high > 25:
        if integer_like >= 0.95:
            return {**facts, "verdict": "looks_like_counts", "compatible": False,
                    "summary": f"whole numbers up to {high:,.0f}: looks like raw read counts, not log2(TPM+1)"}
        return {**facts, "verdict": "looks_unlogged", "compatible": False,
                "summary": f"values up to {high:,.1f}: looks like unlogged TPM or FPKM, not log2(TPM+1)"}
    return {**facts, "verdict": "log_scale_range", "compatible": True,
            "summary": f"values from {low:.2f} to {high:.2f}: consistent with log2(TPM+1); other log "
                       "transforms cannot be told apart from the numbers alone"}


def parse_expression(path, name=None, sample_codes=()):
    """A pretreatment expression table with genes in columns or in rows, or a DNA-only notice.

    Returns ``{"kind": "expression", ...}`` with ``gene_headers``, ``samples``,
    ``matrix`` (samples x genes, NaN where a cell is not a number) and what was
    detected, or ``{"kind": "dna", ...}`` with the explanation.
    """
    name = name or Path(path).name
    text = read_text(path)
    dna = detect_dna(name, text)
    if dna:
        return {"kind": "dna", "source": name, **dna, "explanation": DNA_EXPLANATION}
    delimiter = sniff_delimiter(text)
    rows = [r for r in csv.reader(io.StringIO(text), delimiter=delimiter) if any(c.strip() for c in r)]
    if len(rows) < 2 or len(rows[0]) < 2:
        raise IntakeError("The expression file needs a header line, at least one more line and two columns")
    header = [c.strip() for c in rows[0]]
    first_column = [r[0].strip() for r in rows[1:]]
    known = {str(c) for c in sample_codes}
    in_rows = sum(1 for v in first_column if v in known)        # samples down the side: genes in columns
    in_header = sum(1 for v in header[1:] if v in known)        # samples across the top: genes in rows
    corner = header[0].casefold()
    if in_rows != in_header:
        genes_in_columns, why = in_rows > in_header, "sample codes of the metadata file"
    elif _strong_gene_fraction(header[1:]) != _strong_gene_fraction(first_column):
        genes_in_columns, why = _strong_gene_fraction(header[1:]) > _strong_gene_fraction(first_column), \
            "where the gene identifiers are"
    elif corner in _GENE_HEADERS:
        genes_in_columns, why = False, f"first header cell '{header[0]}'"
    elif corner in _SAMPLE_HEADERS:
        genes_in_columns, why = True, f"first header cell '{header[0]}'"
    else:
        genes_in_columns, why = len(header) - 1 >= len(first_column), "shape of the table (assumed)"
    width = len(header)
    body = np.full((len(rows) - 1, width - 1), np.nan)
    not_numbers = 0
    for i, row in enumerate(rows[1:]):
        for j in range(1, width):
            cell = row[j].strip() if j < len(row) else ""
            if cell.casefold() in ("", "na", "nan", "null", "none"):
                continue
            try:
                body[i, j - 1] = float(cell)
            except ValueError:
                not_numbers += 1
    if genes_in_columns:
        gene_headers, samples, matrix = header[1:], first_column, body
    else:
        gene_headers, samples, matrix = first_column, header[1:], body.T
    repeated = [s for s, n in Counter(samples).items() if n > 1]
    if repeated:
        raise IntakeError("The expression file repeats sample(s): " + ", ".join(repeated[:10]))
    formats = Counter(gene_id_format(h) for h in gene_headers)
    main = formats.most_common(1)[0][0] if formats else None
    return {
        "kind": "expression", "source": name, "delimiter": "tab" if delimiter == "\t" else "comma",
        "orientation": "genes in columns, one row per sample" if genes_in_columns
        else "genes in rows, one column per sample",
        "orientation_decided_by": why, "gene_headers": gene_headers, "samples": samples, "matrix": matrix,
        "n_genes": len(gene_headers), "n_samples": len(samples),
        "gene_id_format": main, "gene_id_format_label": GENE_FORMATS.get(main),
        "gene_id_format_counts": dict(formats), "cells_not_numbers": not_numbers,
        "cells_missing": int(np.isnan(matrix).sum()),
        "normalization_detected": detect_normalization(matrix),
    }


# ---------------------------------------------------------------------------
# Plate map and outcomes
# ---------------------------------------------------------------------------
PLATE_REQUIRED = ("plate", "well", "sample", "compound", "concentration", "unit", "exposure", "control",
                  "replicate")
PLATE_OPTIONAL = ("notes",)          # free text about the well, e.g. where it is in a source file
OUTCOME_REQUIRED = ("plate", "well", "value", "readout", "unit")
_WELL = re.compile(r"^([A-Za-z]{1,2})\s*0*(\d{1,2})$")
_CONTROL_WORDS = {
    "vehicle": {"vehicle", "dmso", "negative", "nc", "neg", "solvent", "vehicle control", "negative control"},
    "blank": {"blank", "media", "medium", "empty", "background", "no cells", "media only", "b"},
    "positive": {"positive", "pc", "pos", "positive control", "kill", "kill control"},
}
_TREATED_WORDS = {"", "no", "none", "false", "0", "treated", "sample", "test", "compound"}
FORMATS = {96: (8, 12), 384: (16, 24), 1536: (32, 48)}


def row_name(index):
    """Row letters of a plate: A-Z, then AA-AF on a 1536-well plate (32 rows)."""
    return chr(ord("A") + index) if index < 26 else "A" + chr(ord("A") + index - 26)


def parse_well(text):
    """``(row index, column index, canonical name)`` such as ``(1, 2, "B03")``, or ``None``.

    Rows A-P and columns 1-24 cover 96- and 384-well plates; a 1536-well plate
    adds rows Q-Z and AA-AF and columns up to 48.
    """
    found = _WELL.match(str(text).strip())
    if not found:
        return None
    letters = found.group(1).upper()
    if len(letters) == 1:
        row = ord(letters) - ord("A")
    elif letters[0] == "A" and "A" <= letters[1] <= "F":
        row = 26 + ord(letters[1]) - ord("A")
    else:
        return None
    column = int(found.group(2)) - 1
    if column < 0 or column >= 48:
        return None
    return row, column, f"{row_name(row)}{column + 1:02d}"


def canonical_control(text):
    folded = re.sub(r"\s+", " ", str(text or "").strip().casefold())
    if folded in _TREATED_WORDS:
        return "", True
    for canonical, words in _CONTROL_WORDS.items():
        if folded in words:
            return canonical, True
    return str(text).strip(), False


_EXPOSURE = re.compile(r"^([0-9.]+)\s*(h|hr|hrs|hour|hours|d|day|days)$", re.IGNORECASE)


def parse_exposure(text):
    """``(hours as canonical text, problem)``. A plain number is hours; ``72 h`` and ``5 d`` are also read."""
    found = _EXPOSURE.match(str(text or "").strip())
    if found:
        try:
            hours = float(found.group(1)) * (24.0 if found.group(2).casefold().startswith("d") else 1.0)
        except ValueError:
            return None, "exposure_not_a_number"
        return kb.normalize_exposure(repr(hours))
    return kb.normalize_exposure(text)


def parse_plate_map(path):
    """Plate map: one line per well. Outcome columns are refused (they belong in the outcomes file)."""
    rows = read_strict(path, PLATE_REQUIRED, PLATE_OPTIONAL, "The plate map")
    if not rows:
        raise IntakeError("The plate map has no rows")
    plates, seen = {}, set()
    for number, row in enumerate(rows, start=2):
        if not row["plate"]:
            raise IntakeError(f"Plate map line {number} has no plate")
        well = parse_well(row["well"])
        if well is None:
            raise IntakeError(f"Plate map line {number}: '{row['well']}' is not a well of a 96-, 384- or 1536-well "
                              "plate")
        r, c, canonical = well
        if (row["plate"], canonical) in seen:
            raise IntakeError(f"Plate map repeats well {canonical} on plate {row['plate']}")
        seen.add((row["plate"], canonical))
        control, recognised = canonical_control(row["control"])
        problems = []
        if not recognised:
            problems.append(f"control '{row['control']}' is not vehicle, blank or positive; kept as written")
        micromolar, exposure = None, None
        if control == "":
            if not row["sample"]:
                problems.append("no sample")
            if not row["compound"]:
                problems.append("no compound")
            micromolar, problem = kb.to_micromolar(row["concentration"], row["unit"])
            if problem:
                problems.append(problem.replace("_", " "))
        exposure, problem = parse_exposure(row["exposure"])
        if problem:
            problems.append(problem.replace("_", " "))
        plates.setdefault(row["plate"], []).append({
            "plate": row["plate"], "well": canonical, "row": r, "column": c, "sample": row["sample"],
            "compound": row["compound"], "concentration": row["concentration"], "unit": row["unit"],
            "concentration_uM": micromolar, "exposure_h": exposure, "exposure_as_uploaded": row["exposure"],
            "control": control, "replicate": row["replicate"], "notes": row.get("notes") or "",
            "problems": problems})
    out = []
    for plate, wells in plates.items():
        size = 1536 if any(w["row"] >= 16 or w["column"] >= 24 for w in wells) else \
            384 if any(w["row"] >= 8 or w["column"] >= 12 for w in wells) else 96
        n_rows, n_columns = FORMATS[size]
        out.append({"plate": plate, "format": size, "rows": n_rows, "columns": n_columns,
                    "wells": sorted(wells, key=lambda w: (w["row"], w["column"]))})
    return out


_READOUT_WORDS = {
    "viability": {"viability", "cell viability", "ctg", "celltiter-glo", "celltiter glo", "atp", "viable cells",
                  "cell count", "survival"},
    "rna": {"rna", "rna change", "expression", "gene expression", "qpcr", "rna-seq", "transcript"},
    "morphology": {"morphology", "imaging", "cell painting", "image", "phenotype"},
}
_UNIT_KINDS = {
    "raw": {"rlu", "raw", "luminescence", "intensity", "rfu", "fluorescence", "au", "absorbance", "od",
            "counts", "raw luminescence"},
    "percent_of_vehicle": {"percent_of_vehicle", "percent of vehicle", "% of vehicle", "percent of control",
                           "% of control", "percent_of_control", "% viability", "percent viability"},
    "fraction_of_vehicle": {"fraction_of_vehicle", "fraction of vehicle", "fraction of control",
                            "fraction_of_control", "relative viability"},
    "log2_fold_change": {"log2_fold_change", "log2 fold change", "log2fc", "log2 fold change vs vehicle", "lfc"},
}


def canonical_readout(text):
    folded = re.sub(r"\s+", " ", str(text or "").strip().casefold())
    for canonical, words in _READOUT_WORDS.items():
        if folded in words:
            return canonical
    return "other"


def unit_kind(text):
    folded = re.sub(r"\s+", " ", str(text or "").strip().casefold())
    for kind, words in _UNIT_KINDS.items():
        if folded in words:
            return kind
    return None


def parse_outcomes(path):
    """Measured outcomes, one line per well and readout: ``plate, well, value, readout, unit``."""
    rows = read_strict(path, OUTCOME_REQUIRED, (), "The outcomes file")
    if not rows:
        raise IntakeError("The outcomes file has no rows")
    out, seen = [], set()
    for number, row in enumerate(rows, start=2):
        well = parse_well(row["well"])
        if well is None or not row["plate"]:
            raise IntakeError(f"Outcomes line {number}: plate '{row['plate']}' well '{row['well']}' cannot be read")
        readout = canonical_readout(row["readout"])
        key = (row["plate"], well[2], row["readout"].strip().casefold(), row["unit"].strip().casefold())
        if key in seen:
            raise IntakeError(f"Outcomes repeat well {well[2]} on plate {row['plate']} for readout "
                              f"'{row['readout']}'")
        seen.add(key)
        try:
            value = float(row["value"])
        except ValueError:
            value = math.nan
        out.append({"plate": row["plate"], "well": well[2], "value": value if math.isfinite(value) else None,
                    "value_as_uploaded": row["value"], "readout": readout,
                    "readout_as_uploaded": row["readout"], "unit": row["unit"], "unit_kind": unit_kind(row["unit"])})
    return out
