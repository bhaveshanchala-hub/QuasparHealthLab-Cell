"""Rebuild the offline liver-cell viewer using the published GSE191092 files."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import tempfile
from collections import defaultdict
from pathlib import Path
from statistics import median
from urllib.request import urlopen


ROOT = Path(__file__).resolve().parents[1]
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE191nnn/GSE191092/"
FILES = {
    "matrix/GSE191092_series_matrix.txt.gz":
        "b4057b1e9ca001a774a9c25e2911e41131554423d74cf08512199b7e297bb133",
    "suppl/GSE191092_PrimaryHepatocyteStatinResponseVarianceStabilized.txt.gz":
        "0448ffbf55afb961a99234a965d35fa23812e0a897f76c308550812b3e5f1af7",
}
GENES = {"ENSG00000113161": "HMGCR", "ENSG00000130164": "LDLR"}


def source(cache, name):
    path = cache / Path(name).name
    if path.exists():
        data = path.read_bytes()
    else:
        with urlopen(BASE + name, timeout=45) as stream:
            data = stream.read()
    if hashlib.sha256(data).hexdigest() != FILES[name]:
        raise ValueError(f"Source version differs from the pinned digest for {path.name}")
    if not path.exists():
        cache.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=cache, delete=False) as output:
            output.write(data)
        os.replace(output.name, path)
    return gzip.decompress(data).decode("utf-8")


def samples(metadata):
    rows = list(csv.reader(io.StringIO(metadata), delimiter="\t"))
    titles, = [r[1:] for r in rows if r and r[0] == "!Sample_title"]
    accessions, = [r[1:] for r in rows if r and r[0] == "!Sample_geo_accession"]
    pattern = r"(Control|(?:500|2000) nM simvastatin) Donor (\d+) \[([A-Z0-9]+)\]"
    mapped = {}
    for title, acc in zip(titles, accessions, strict=True):
        match = re.fullmatch(pattern, title)
        if not match or not re.fullmatch(r"GSM\d+", acc):
            raise ValueError(f"Unexpected sample record {title!r}, {acc!r}")
        treatment, donor, key = match.groups()
        if key in mapped:
            raise ValueError(f"Duplicate expression column {key}")
        mapped[key] = (donor, 0 if treatment == "Control" else int(treatment.split()[0]), acc)
    return mapped


def summarize(metadata, expression):
    mapping = samples(metadata)
    reader = csv.DictReader(io.StringIO(expression), delimiter="\t")
    fields = reader.fieldnames or []
    if len(fields) != len(mapping) + 1 or set(fields) != {"Gene", *mapping}:
        raise ValueError("Expression columns do not match the sample records")
    data = defaultdict(dict)
    for row in reader:
        gene = GENES.get(row["Gene"].split(".")[0])
        if not gene:
            continue
        if gene in data:
            raise ValueError(f"Multiple expression rows match {gene}")
        for column, (donor, dose, acc) in mapping.items():
            value = float(row[column])
            if not math.isfinite(value) or (donor, dose) in data[gene]:
                raise ValueError(f"Invalid or duplicate measurement at {acc}")
            data[gene][donor, dose] = (value, acc)
    if set(data) != set(GENES.values()):
        raise ValueError("Selected gene absent from the expression table")
    conditions = {}
    for dose in (500, 2000):
        genes = {}
        for gene, records in data.items():
            pairs = []
            for (donor, level), (value, acc) in sorted(records.items()):
                if level != dose:
                    continue
                if (donor, 0) not in records:
                    raise ValueError(f"Matched control missing for donor {donor}")
                control, control_acc = records[donor, 0]
                pairs.append({"donor": donor, "delta": round(value - control, 4),
                              "control": control_acc, "treated": acc})
            if not pairs:
                raise ValueError(f"No matched donors for {gene} at {dose} nM")
            genes[gene] = {"median": round(median(p["delta"] for p in pairs), 4),
                           "pairs": pairs}
        conditions[str(dose)] = genes
    return {"accession": "GSE191092", "hours": 24, "cell": "Primary human hepatocyte",
            "compound": "Activated simvastatin", "assay": "bulk RNA-seq",
            "unit": "difference in published variance-stabilized expression",
            "conditions_nM": conditions}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=ROOT / ".geo-cache")
    parser.add_argument("--output", type=Path, default=ROOT / "index.html")
    args = parser.parse_args()
    matrix, expression = FILES.keys()
    record = summarize(source(args.cache, matrix), source(args.cache, expression))
    template = (ROOT / "src" / "viewer.html").read_text(encoding="utf-8")
    marker = "__QHL_RECORD__"
    if template.count(marker) != 1:
        raise ValueError("Expected one record marker in the template")
    payload = json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False)
    args.output.write_text(template.replace(marker, payload.replace("<", "\\u003c")), encoding="utf-8")
    print(f"Wrote {args.output} from {record['accession']}")


if __name__ == "__main__":
    main()
