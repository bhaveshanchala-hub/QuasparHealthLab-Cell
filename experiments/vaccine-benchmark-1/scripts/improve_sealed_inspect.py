#!/usr/bin/env python3
"""Sealed inspector for IMPROVE CV partition file.

Reads ONLY structural + Patient/cohort columns. Never reads, prints, or
aggregates the recognition-outcome columns (response / identity / validation):
those column VALUES are skipped so the cohort stays usable as a blind test.
"""
import sys, csv
from collections import Counter, defaultdict

path = sys.argv[1]
SEALED = {"response", "identity", "validation"}  # outcome columns — never read values

with open(path, newline="") as fh:
    rdr = csv.reader(fh, delimiter="\t")
    header = next(rdr)
    print("N_COLUMNS:", len(header))
    print("COLUMNS (index: name  [SEALED] marks outcome cols we will not read):")
    for i, c in enumerate(header):
        tag = "  <-- SEALED (not read)" if c in SEALED else ""
        print(f"  {i:2d}: {c}{tag}")
    idx_patient = header.index("Patient")
    idx_cohort = header.index("cohort")
    idx_sample = header.index("Sample") if "Sample" in header else None
    idx_mut = header.index("Mut_peptide") if "Mut_peptide" in header else None
    idx_hla = header.index("HLA_allele") if "HLA_allele" in header else None
    sealed_idx = {header.index(c) for c in SEALED if c in header}

    n_rows = 0
    per_patient = Counter()
    patient_cohort = defaultdict(set)
    cohort_rows = Counter()
    patient_samples = defaultdict(set)
    # missingness on a few selection-time feature columns (NOT outcomes)
    feat_check = [c for c in ("RankEL","RankBA","Expression","Stability","Prime",
                              "DAI_4.1","Foreigness","PrioScore","CelPrev","VarAlFreq",
                              "HydroCore","mcp_counter_MHC","CYT") if c in header]
    feat_idx = {c: header.index(c) for c in feat_check}
    feat_missing = Counter()
    feat_examples = {}

    for row in rdr:
        if not row or all(x == "" for x in row):
            continue
        n_rows += 1
        pat = row[idx_patient]
        coh = row[idx_cohort]
        per_patient[pat] += 1
        patient_cohort[pat].add(coh)
        cohort_rows[coh] += 1
        if idx_sample is not None:
            patient_samples[pat].add(row[idx_sample])
        for c, ci in feat_idx.items():
            v = row[ci] if ci < len(row) else ""
            if v.strip() in ("", "NA", "NaN", "nan", "None"):
                feat_missing[c] += 1
            elif c not in feat_examples:
                feat_examples[c] = v

print("\n==== COUNTS (Patient + cohort only; outcomes sealed) ====")
print("TOTAL_DATA_ROWS:", n_rows)
print("N_DISTINCT_PATIENTS:", len(per_patient))
print("\nROWS_PER_COHORT:")
for coh, n in sorted(cohort_rows.items()):
    pats = sorted(p for p, cs in patient_cohort.items() if coh in cs)
    print(f"  cohort={coh!r}: rows={n}  patients={len(pats)}")

print("\nPATIENTS_IN_MULTIPLE_COHORTS (should be none):")
multi = {p: cs for p, cs in patient_cohort.items() if len(cs) > 1}
print("  ", multi if multi else "none")

print("\nPER_PATIENT_CANDIDATE_COUNTS (min/median/max):")
counts = sorted(per_patient.values())
import statistics
print(f"  min={counts[0]}  median={int(statistics.median(counts))}  max={counts[-1]}")

print("\nSELECTION-TIME FEATURE MISSINGNESS (non-outcome columns):")
for c in feat_check:
    print(f"  {c}: missing {feat_missing[c]}/{n_rows}  example_value={feat_examples.get(c,'(all missing)')!r}")

print("\nPATIENT_ID_SAMPLE (first 25 sorted):")
print("  ", sorted(per_patient)[:25])
print("\nCOHORT_LABELS_SEEN:", sorted(cohort_rows))
