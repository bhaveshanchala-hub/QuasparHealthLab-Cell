"""Local-only, explicit-schema expression intake. No patient inference is performed."""

import argparse
import csv
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class ExpressionProfile:
    genes: tuple
    values: np.ndarray
    metadata: dict


def load_profile(expression_path, metadata_path, expected_genes):
    """Require all checkpoint genes; never infer expression from DNA or missing genes.

    Input values must already be log2(TPM+1). This validates declarations and
    numbers, not whether a laboratory actually used the declared processing.
    Extra genes are allowed but not included in the returned vector.
    """
    expected = tuple(expected_genes)
    if not expected or len(set(expected)) != len(expected):
        raise ValueError("Checkpoint genes must be nonempty and unique")
    if any(not isinstance(g, str) or not g.strip() for g in expected):
        raise ValueError("Checkpoint gene identifiers must be nonempty strings")
    metadata = json.loads(Path(metadata_path).read_text())
    if not isinstance(metadata, dict):
        raise ValueError("Metadata must be a JSON object")
    if metadata.get("schema_version") != 1:
        raise ValueError("Unsupported metadata schema_version")
    if metadata.get("normalization") != "log2(TPM+1)":
        raise ValueError("Only declared log2(TPM+1) expression is supported")
    for field in ("gene_id_namespace", "tissue", "disease", "assay"):
        if not isinstance(metadata.get(field), str) or not metadata[field].strip():
            raise ValueError(f"Missing metadata field: {field}")
    if metadata["gene_id_namespace"] != "ensembl_gene_id_without_version":
        raise ValueError("Use explicit unversioned Ensembl gene IDs; no automatic mapping")
    values = {}
    with Path(expression_path).open(newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != ["gene_id", "value"]:
            raise ValueError("Expression CSV requires exactly gene_id,value columns")
        for row in reader:
            gene = row.get("gene_id")
            if None in row or not gene or not gene.startswith("ENSG") or not gene[4:].isdigit():
                raise ValueError("Invalid expression row or gene identifier")
            if gene in values:
                raise ValueError("Duplicate gene identifier")
            try:
                value = float(row["value"])
            except (TypeError, ValueError):
                raise ValueError("Expression values must be numeric") from None
            if not np.isfinite(value) or value < 0:
                raise ValueError("Expression values must be finite and nonnegative")
            values[gene] = value
    if any(g not in values for g in expected):
        raise ValueError("Missing required checkpoint genes; inference refused")
    aligned = np.asarray([values[g] for g in expected], dtype=float)
    if not np.any(aligned > 0):
        raise ValueError("All required genes are zero; profile refused")
    return ExpressionProfile(expected, aligned, metadata)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expression", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--genes", required=True, help="JSON list of expected checkpoint gene IDs")
    args = parser.parse_args()
    try:
        genes = json.loads(Path(args.genes).read_text())
        if not isinstance(genes, list):
            raise ValueError("Gene schema must be a JSON list")
        profile = load_profile(args.expression, args.metadata, genes)
    except (OSError, ValueError, TypeError):
        # Do not echo file names, IDs, values, or raw parsing exceptions to logs.
        parser.exit(2, "Profile rejected. Check the documented file and normalization requirements.\n")
    print(json.dumps({"status": "schema_validated_only", "genes_aligned": len(profile.genes),
                      "patient_prediction_available": False}))


if __name__ == "__main__":
    main()
