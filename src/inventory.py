"""Count the public human Open TG-GATEs assays before downloading expression matrices."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from urllib.request import urlopen

URL = ("https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/798/E-MTAB-798/"
       "Files/E-MTAB-798.sdrf.txt")
SHA256 = "811d8836def0866e370aced9ef49e9811c0f7b4893ba14736404af5e101456e6"


def inventory(data):
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError("Metadata snapshot has changed. Review its provenance and column definitions.")
    records = list(csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t"))
    for record in records:
        if (record["Characteristics[organism]"], record["Characteristics[cell type]"],
            record["Unit[time unit]"]) != ("Homo sapiens", "hepatocyte", "hour"):
            raise ValueError("Unexpected species, cell type or time unit")
    if len({r["Assay Name"] for r in records}) != len(records):
        raise ValueError("Assay IDs are duplicated")
    treatments = [r["Factor Value[compound]"].strip() for r in records]
    controls = treatments.count("none")
    return {"accession": "E-MTAB-798", "metadata_bytes": len(data), "sha256": SHA256,
            "assays": len(records), "control_assays": controls,
            "treated_assays": len(records) - controls,
            "unique_noncontrol_labels": len(set(treatments) - {"none"}),
            "sample_times_hours": sorted({int(r["Factor Value[time]"]) for r in records})}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--local", type=Path, help="Use a previously downloaded sample table")
    args = parser.parse_args()
    if args.local:
        content = args.local.read_bytes()
    else:
        with urlopen(URL, timeout=45) as response:
            content = response.read()
    print(json.dumps(inventory(content), indent=2))
