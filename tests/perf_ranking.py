"""What the engine spends reading a case and ranking it, measured out of the browser.

The browser harness (tests/perf_candidate_review.cjs) measures what a researcher waits through. This
one measures the two steps inside that wait which the browser cannot separate cleanly, because the
engine keeps the described view of a recent revision and a second request is served from it:

  * reading and validating the dropped files,
  * accepting them into a revision,
  * and computing the ranking and the review table, with that cache cleared before each repetition.

It runs the same generated 20, 100 and 1,000-target cases as the browser harness, through the same
Kernel the browser worker runs, so the figures can be compared between two trees. Nothing here
touches a network and nothing here is a scientific measurement: it is wall clock on one CPU.

  python -I tests/perf_ranking.py [--reps N] [--sizes 20,100,1000] [--out FILE] [--label NAME]
"""

import json
import os
import platform
import shutil
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import studio_local as local                                               # noqa: E402

ALLELES = ("HLA-A*02:01", "HLA-B*07:02")
ROLES = {"somatic_vcf": "paired.vcf", "rna_expression": "expression.csv",
         "epitope_predictions": "results.all_epitopes.tsv"}
MANIFEST = {"patient": "SYNTHETIC-017", "specimen": "BX-02",
            "tumor_dna": "T17", "normal_dna": "N17", "normal_source": "blood_cell_dna",
            "tumor_rna": "R17", "primary_site": "Skin", "biopsy_site": "Liver",
            "time_point": "unknown", "diagnosis": "unknown", "context_source": "SYNTHETIC-PERF-01",
            "build": "GRCh38", "hla": list(ALLELES), "predictor": "pVACseq",
            "predictor_version": "example-7.1.7", "binding_units": "nM",
            "data_origin": "synthetic", "confirmed": True}


def files(n):
    """The same generated processed export the browser harness drops, as upload payloads."""
    vcf = ["##fileformat=VCFv4.3", "##reference=GRCh38", "##contig=<ID=7>",
           '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tN17\tT17"]
    rna = ["patient,specimen,gene_id,tumor_expression,units,gene_expressed"]
    tsv = ["Chromosome\tStart\tStop\tReference\tVariant\tTranscript\tEnsembl Gene ID\tGene Name\t"
           "HLA Allele\tMT Epitope Seq\tMedian MT IC50 Score\tTumor RNA Depth\tTumor RNA VAF"]
    for i in range(n):
        pos, gene = 710001 + i, "EG-%04d" % (i + 1)
        vcf.append("7\t%d\t.\tC\tT\t.\tPASS\t.\tAD\t50,0\t%d,16" % (pos, 25 + i % 20))
        rna.append("SYNTHETIC-017,BX-02,%s,%d,TPM,%s" % (gene, i % 97 + 1, "yes" if i % 3 == 0 else ""))
        tsv.append("\t".join(str(v) for v in [
            7, pos - 1, pos, "C", "T", "TX-%04d" % (i + 1), gene, "GENE-%04d" % (i + 1),
            ALLELES[i % len(ALLELES)], "SYNTHETIC_%d" % (i + 1), 50 + i % 400, 40 + i % 20,
            "%.2f" % ((i % 50) / 100)]))
    return [{"name": "paired.vcf", "text": "\n".join(vcf) + "\n"},
            {"name": "expression.csv", "text": "\n".join(rna) + "\n"},
            {"name": "results.all_epitopes.tsv", "text": "\n".join(tsv) + "\n"}]


def quantile(values, q):
    kept = sorted(values)
    if not kept:
        return None
    at = (len(kept) - 1) * q
    low, high = int(at), min(int(at) + 1, len(kept) - 1)
    return round(kept[low] + (kept[high] - kept[low]) * (at - low), 1)


def main(argv):
    def flag(name, fallback):
        return argv[argv.index(name) + 1] if name in argv else fallback

    reps = int(flag("--reps", "5"))
    sizes = [int(s) for s in flag("--sizes", "20,100,1000").split(",")]
    out = flag("--out", None)
    label = flag("--label", "this tree")

    rows = []

    def record(what, size, spent):
        rows.append({"what": what, "targets": size, "n": len(spent),
                     "p50": quantile(spent, 0.5), "p95": quantile(spent, 0.95),
                     "max": round(max(spent), 1),
                     "samples": [round(v, 1) for v in spent]})
        last = rows[-1]
        print("%-44s %5d  n=%2d  p50 %9.1f  p95 %9.1f  max %9.1f"
              % (what, size, last["n"], last["p50"], last["p95"], last["max"]))

    workspace = Path(tempfile.mkdtemp(prefix="helios-perf-ranking-"))
    try:
        for size in sizes:
            drop = files(size)
            inspects, imports, ranks = [], [], []
            for rep in range(reps):
                # A fresh workspace for every repetition, so no two are measured on different states.
                kernel = local.Kernel(workspace / ("r%d-%d" % (size, rep)))
                began = time.perf_counter()
                status, seen = kernel.handle("POST", "/api/vaccine-cases/processed-inspect",
                                             {"files": drop})
                inspects.append((time.perf_counter() - began) * 1000)
                assert status == 200, seen
                manifest = dict(MANIFEST, context_source="SYNTHETIC-PERF-%02d" % (rep + 1))
                began = time.perf_counter()
                status, held = kernel.handle("POST", "/api/vaccine-cases/processed-import",
                                             {"files": drop, "roles": dict(ROLES),
                                              "manifest": manifest})
                imports.append((time.perf_counter() - began) * 1000)
                assert status == 200, held
                key = (held.get("local") or {}).get("key") or held.get("key")
                assert key, sorted(held)
                kernel._views.clear()                    # the ranking is computed, not served warm
                began = time.perf_counter()
                kernel._described(key)
                ranks.append((time.perf_counter() - began) * 1000)
            record("read and validate the dropped files", size, inspects)
            record("accept the files into a revision", size, imports)
            record("rank the case and build the review table", size, ranks)
    finally:
        shutil.rmtree(workspace, ignore_errors=True)

    report = {
        "format": "helios-engine-timings/1",
        "tree": label,
        "measured": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "machine": {"cpus": os.cpu_count(), "platform": platform.platform(),
                    "python": platform.python_version()},
        "repetitions": reps,
        "sizes": sizes,
        "note": "Wall clock in one container on one CPU, in the same engine the browser worker runs. "
                "No learned model is Studio's default ordering, so the ranking figure here is the "
                "binding order the engine computes, not a learned-model inference.",
        "measurements": rows,
    }
    if out:
        Path(out).write_text(json.dumps(report, indent=1), encoding="utf-8")
        print("\nwrote " + out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
