"""helios-response-1: which genes changed in which tumor cells after vaccination, and could baseline RNA
have anticipated the change?

Public study GSE243545 (Szymura et al., Nat Commun 2024): bone marrow single-cell RNA and B-cell receptor
sequencing of nine lymphoplasmacytic lymphoma patients before and after a personalized idiotype DNA vaccine.

Order of work, enforced by the commands:

    python src/helios_study.py fetch       # public GEO files, checked against recorded sha256
    python src/helios_study.py labels      # per-cell labels (local) and label counts; no before/after comparison
    python src/helios_study.py rehearsal   # the whole analysis on baseline cells only (a no-change control)
    python src/helios_study.py register    # write the plan from the constants in this file
    python src/helios_study.py freeze      # hash plan, code, inputs, labels and the rehearsal
    python src/helios_study.py run         # once, after the freeze is committed and pushed
    python src/helios_study.py verify      # recompute the held-out test from the committed aggregates
    python src/helios_report.py            # the one-page results table, from the committed records

`run` is the first step that compares follow-up with baseline expression. Per-cell data stays under
.data-cache/. Research use only; nothing here is a treatment recommendation.
"""
import argparse
import csv
import gzip
import hashlib
import json
import subprocess
import tarfile
import time
from collections import Counter, OrderedDict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
STUDY = "helios-response-1"
EXP = ROOT / "experiments" / STUDY
LOCAL = ROOT / ".data-cache" / STUDY
GEO = LOCAL / "geo"
RAW = LOCAL / "raw"
MTX = LOCAL / "mtx"
CELLS = LOCAL / "cells"                          # per-cell labels; stay local
EXAMPLE = ROOT / "examples" / "gene-response" / "gse243545"
BRANCH = "claude/helios-gene-response"

PLAN = EXP / "plan.json"
LABELS = EXP / "labels.json"
REHEARSAL = EXP / "rehearsal.json"
FREEZE = EXP / "freeze.json"
REPRODUCTION = EXP / "reproduction-igf1.json"
PREDICTION = EXP / "prediction-result.json"
PREDICTION_PATIENTS = EXP / "prediction-patients.csv"
PREDICTION_INPUTS = EXP / "prediction-inputs-{key}.csv"
TRACE = EXP / "trace.json"
SCORER_FILES = ("src/helios_study.py",)

SERIES = "GSE243545"
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE243nnn/GSE243545/suppl/"
SOURCES = OrderedDict([
    ("GSE243545_RAW.tar", "188703c21abc6f7aa128bd18a3d3be81d6cdb7c9cbb2f0cd9fb165cec7fd6f21"),
    ("GSE243545_LPL8_barcodes.tsv.gz", "08449b4a408819a3c2a76f728ea53d3f5915d6a7e40a79b43c1795a51b8bd767"),
    ("GSE243545_LPL8_features.tsv.gz", "1817eb2e29df3b4c49a312196ee9bebff6df786657601675b375cd87276f48d9"),
    ("GSE243545_LPL8_matrix.mtx.gz", "6e18069fb380c5ab31a10ac1fa69509c401a91d7ec363495b7835136cb0c9ab2"),
    ("GSE243545_HTO_details_README.txt", "e087e095fb5d9bbecfbcc273f8a5230ae13c5be33ed402b99f2961348d8eabb4"),
])
PAPER = OrderedDict([
    ("citation", "Szymura SJ et al. Personalized neoantigen vaccines as early intervention in untreated patients "
                 "with lymphoplasmacytic lymphoma: a non-randomized phase 1 trial. Nat Commun 2024;15:6874."),
    ("pmid", "39128904"), ("pmcid", "PMC11317512"), ("doi", "10.1038/s41467-024-50880-2"),
    ("trial", "NCT01209871"), ("geo", SERIES),
])

# One row per GEO gene-expression file. geo_time is GEO's own "treatment" field.
SAMPLES = [
    # patient, GEO time, GEX accession, file prefix, BCR accession, BCR file prefix
    ("LPL-001", "Post", "GSM7790713", "GSM7790713_LPL1_Post", "GSM8337932", "GSM8337932_Post1"),
    ("LPL-001", "Pre", "GSM7790714", "GSM7790714_LPL1_Pre", "GSM8337933", "GSM8337933_Pre1"),
    ("LPL-002", "Post", "GSM7790715", "GSM7790715_LPL2_Post", "GSM8337934", "GSM8337934_Post2"),
    ("LPL-002", "Pre", "GSM7790716", "GSM7790716_LPL2_Pre", "GSM8337935", "GSM8337935_Pre2"),
    ("LPL-003", "Post", "GSM7790717", "GSM7790717_LPL3_Post", "GSM8337936", "GSM8337936_Post3"),
    ("LPL-003", "Pre", "GSM7790718", "GSM7790718_LPL3_Pre", "GSM8337937", "GSM8337937_Pre3"),
    ("LPL-004", "Post", "GSM7790719", "GSM7790719_LPL4_Post", "GSM8337938", "GSM8337938_Post4"),
    ("LPL-004", "Pre", "GSM7790720", "GSM7790720_LPL4_Pre", "GSM8337939", "GSM8337939_Pre4"),
    ("LPL-005", "Post", "GSM7790721", "GSM7790721_LPL5_Post", "GSM8337940", "GSM8337940_Post5"),
    ("LPL-005", "Pre", "GSM7790722", "GSM7790722_LPL5_Pre", "GSM8337941", "GSM8337941_Pre5"),
    ("LPL-006", "Pre", "GSM7790723", "GSM7790723_LPL6", "GSM8337942", "GSM8337942_Pre6"),
    ("LPL-007", "Post", "GSM7790724", "GSM7790724_LPL7_Post", "GSM8337943", "GSM8337943_Post7"),
    ("LPL-007", "Pre", "GSM7790725", "GSM7790725_LPL7_Pre", "GSM8337944", "GSM8337944_Pre7"),
    ("LPL-008", "Pre, Post", "GSM7790726", "GSE243545_LPL8", "GSM8337945", "GSM8337945_PrePost8"),
    ("LPL-009", "Post", "GSM7790728", "GSM7790728_LPL9_Post", "GSM8337946", "GSM8337946_Post9"),
    ("LPL-009", "Pre", "GSM7790729", "GSM7790729_LPL9_Pre", "GSM8337947", "GSM8337947_Pre9"),
]
PATIENTS = sorted({s[0] for s in SAMPLES})
TIME_OF = {"Pre": "baseline", "Post": "follow-up"}
HASHTAG_TIME = ("baseline", "follow-up")        # GSE243545_HTO_details_README: Hashtag_1 Pre, Hashtag_2 Post
GENES_IN_REFERENCE = 32738

# ---- label rules (fixed before any before/after comparison)
MIN_GENES = 200
MAX_MITO = 0.20
OTSU_RANGE = (1.5, 4.0, 0.01)                    # log10(count + 1) thresholds searched for each hashtag
PLASMA_GENES = ("SDC1", "TNFRSF17", "CD38", "XBP1", "PRDM1", "IRF4", "MZB1", "IGJ")
B_GENES = ("MS4A1", "CD19", "PAX5", "BANK1", "HLA-DRA")
SCORE_MARGIN = 0.5
SCORE_FLOOR = 1.0
MATURE_B, PLASMA_LIKE, INTERMEDIATE, ALL_TUMOR = ("tumor mature B", "tumor plasma-like", "tumor intermediate",
                                                  "tumor clone (all)")
POPULATIONS = (MATURE_B, PLASMA_LIKE, ALL_TUMOR)
LPL002_PUBLISHED_TARGET = "CGKHYYDSSSHNLGFDYW"   # Supplementary Fig. S2E "Clone 1 (Target)", with the leading C
LPL002_TARGET_MOTIFS = ("GFTFSHSV", "ITARGGDS")  # its CDR1 and CDR2 in that figure

# ---- expression values
UNIT = "log2(1 + counts per 10,000), counts pooled over the population's cells"
REFERENCE_GENES = ("IGF1", "IGF1R", "FOS", "JUN", "ATF3", "ATF4", "NFKBIA", "MAP3K8", "EIF4A1", "EIF4A2",
                   "HLA-DMA", "HLA-DMB", "HLA-DPA1", "HLA-DPB1", "HLA-DRA", "CD274", "PDCD1LG2", "CD47", "IL6",
                   "MS4A1", "CD79A", "CD19", "SDC1", "TNFRSF17", "CD38", "XBP1", "PRDM1", "IRF4", "MZB1", "IGJ")

# ---- held-out prediction test (fixed before fitting)
SEED = 20261206
MIN_CELLS = 25                                   # in baseline half A, baseline half B and follow-up
MIN_PATIENTS = 4
MIN_COUNTS = 10                                  # UMIs of a gene in baseline half A, in every evaluable patient
NOISE_FLOOR = 0.5                                # log2 units
NOISE_QUANTILE = 95
CALL_THRESHOLD = 0.1                             # log2 units; smaller predictions make no direction call
DRAWS = 10000
PREDICTORS = ("zero_change", "cohort_mean_change", "personal_baseline")
TEST_POPULATIONS = OrderedDict([("primary", MATURE_B), ("secondary", ALL_TUMOR)])

IGF1_PUBLISHED = OrderedDict([
    ("text", "Our scRNAseq data confirmed increased expression of IGF1 among clonal tumor cells post-vaccine in "
             "both plasma cell-like clusters (clusters 5 and 10) but not in any B-cell clusters (0, 1, and 2). We "
             "also observed an increased proportion of clonal tumor cells expressing IGF1 in cluster 10 "
             "(Supplementary Fig. 4P)."),
    ("figure", "Supplementary Fig. 4P, a dot plot of the 12 B-lineage clusters before and after vaccine, cells "
               "pooled over patients. Read from the figure, so approximate: IGF1 is drawn only in clusters 5 and "
               "10 (roughly 20% to 30% of cells); cluster 10 is larger and darker after vaccine and is marked "
               "P = 0.018 (Wilcoxon rank-sum); cluster 5 looks similar before and after; clusters 0, 1 and 2 are "
               "drawn at about 0%."),
    ("not_public", "The authors' per-cell cluster labels and the idiotype sequences of eight of nine patients "
                   "are not in GEO or the supplement. No numeric IGF1 value is published."),
])


def utc_now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, indent=1, allow_nan=False)
        f.write("\n")


def read_json(path):
    with open(path) as f:
        return json.load(f, object_pairs_hook=OrderedDict)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def committed_and_pushed(paths):
    rel = [str(Path(p).resolve().relative_to(ROOT)) for p in paths]
    run = lambda *a: subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True)  # noqa: E731
    if run("ls-files", "--error-unmatch", *rel).returncode != 0:
        return False
    if run("diff", "--quiet", "HEAD", "--", *rel).returncode != 0:
        return False
    return run("merge-base", "--is-ancestor", "HEAD", f"origin/{BRANCH}").returncode == 0


def r(x, digits=4):
    """A float rounded for a record; None when it is not a number."""
    if x is None:
        return None
    x = float(x)
    return round(x, digits) if np.isfinite(x) else None


# --------------------------------------------------------------------------- pure rules

def otsu(values, search=OTSU_RANGE, min_side=20):
    """The threshold that best separates `values` into two groups (largest between-group variance)."""
    values = np.asarray(values, float)
    best = None
    for t in np.arange(search[0], search[1], search[2]):
        low, high = values[values < t], values[values >= t]
        if len(low) < min_side or len(high) < min_side:
            continue
        v = len(low) * len(high) * (low.mean() - high.mean()) ** 2
        if best is None or v > best[0]:
            best = (v, float(t))
    if best is None:
        raise ValueError("the hashtag counts do not form two groups")
    return round(best[1], 2)


def demux(hashtag_1, hashtag_2):
    """Time point of each cell of a hashed mix: positive for one hashtag only; otherwise 'both' or 'neither'."""
    logs = [np.log10(np.asarray(h, float) + 1) for h in (hashtag_1, hashtag_2)]
    cuts = [otsu(x) for x in logs]
    first, second = logs[0] >= cuts[0], logs[1] >= cuts[1]
    out = np.full(len(first), "neither", dtype="U10")
    out[first & ~second] = HASHTAG_TIME[0]
    out[~first & second] = HASHTAG_TIME[1]
    out[first & second] = "both"
    return out, cuts


def best_contigs(rows):
    """{barcode: {'IGH': row, 'L': row}}: the productive contig with most UMIs for heavy and for light chain."""
    cells = {}
    for row in rows:
        if str(row["productive"]).lower() != "true":
            continue
        chain = "IGH" if row["chain"] == "IGH" else "L" if row["chain"] in ("IGK", "IGL") else None
        if chain is None:
            continue
        cell = cells.setdefault(row["barcode"], {})
        if chain not in cell or int(row["umis"]) > int(cell[chain]["umis"]):
            cell[chain] = row
    return cells


def light_key(row):
    return (row["v_gene"], row["j_gene"], row["cdr3_nt"])


def dominant_clone(cells):
    """The most frequent heavy-chain CDR3 among `cells`, and the light chain most often paired with it."""
    heavy = Counter(c["IGH"]["cdr3"] for c in cells if "IGH" in c)
    if not heavy:
        return None
    top, n = heavy.most_common(1)[0]
    light = Counter(light_key(c["L"]) for c in cells if "L" in c and "IGH" in c and c["IGH"]["cdr3"] == top)
    v = Counter(c["IGH"]["v_gene"] for c in cells if "IGH" in c and c["IGH"]["cdr3"] == top)
    return OrderedDict([
        ("heavy_cdr3", top), ("heavy_v_gene", v.most_common(1)[0][0]), ("cells_with_this_heavy_chain", n),
        ("cells_with_any_heavy_chain", sum(heavy.values())), ("share_of_heavy_chain_cells", r(n / sum(heavy.values()))),
        ("second_heavy_cdr3", heavy.most_common(2)[1][0] if len(heavy) > 1 else None),
        ("second_heavy_cells", heavy.most_common(2)[1][1] if len(heavy) > 1 else 0),
        ("light", list(light.most_common(1)[0][0]) if light else None),
    ])


def receptor_kind(cell, heavy_cdr3, light):
    """How a cell's receptor relates to the patient's tumor clone."""
    if not cell:
        return "none"
    light_match = "L" in cell and light is not None and light_key(cell["L"]) == tuple(light)
    if "IGH" in cell:
        if cell["IGH"]["cdr3"] != heavy_cdr3:
            return "other"
        return "heavy+light" if light_match else "heavy"
    return "light only" if light_match else "other"


def is_tumor(kind, strict=False):
    kind = np.asarray(kind)
    return kind == "heavy+light" if strict else np.isin(kind, ("heavy+light", "heavy", "light only"))


def marker_score(counts, total):
    """Mean over the marker genes of ln(1 + counts per 10,000). counts: genes x cells."""
    return np.log1p(np.asarray(counts, float) / np.maximum(total, 1) * 1e4).mean(0)


def population(plasma, b, margin=SCORE_MARGIN, floor=SCORE_FLOOR):
    plasma, b = np.asarray(plasma, float), np.asarray(b, float)
    out = np.full(len(plasma), INTERMEDIATE, dtype="U20")
    out[(b - plasma >= margin) & (b >= floor)] = MATURE_B
    out[(plasma - b >= margin) & (plasma >= floor)] = PLASMA_LIKE
    return out


def in_population(name, pop):
    return np.ones(len(pop), bool) if name == ALL_TUMOR else np.asarray(pop) == name


def log2cp10k(counts, total=None):
    counts = np.asarray(counts, float)
    total = counts.sum() if total is None else total
    return np.log2(1 + counts / max(float(total), 1.0) * 1e4)


def split_cells(n, parts, seed_key):
    """A fixed random assignment of n cells (in sorted-barcode order) to `parts` equal groups 0..parts-1."""
    order = np.random.default_rng([SEED, *seed_key]).permutation(n)
    group = np.full(n, -1)
    size = n // parts
    for k in range(parts):
        group[order[k * size:(k + 1) * size]] = k
    return group                                                  # cells left over (n % parts) are -1 and unused


def eligible_genes(counts_a, excluded, min_counts=MIN_COUNTS):
    """Genes with at least min_counts UMIs in baseline half A of every patient. counts_a: patients x genes."""
    return (np.asarray(counts_a).min(0) >= min_counts) & ~np.asarray(excluded, bool)


def predict(x, y):
    """Held-out predictions. x, y: patients x genes (baseline half A; measured change).

    For patient p nothing of p's change is used: the cohort mean and the slope come from the other patients."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    out = {k: np.zeros_like(y) for k in PREDICTORS}
    slopes = []
    for p in range(n):
        train = [q for q in range(n) if q != p]
        num = den = 0.0
        for q in train:
            others = [t for t in train if t != q]
            d = x[q] - x[others].mean(0)
            num += float(d @ (y[q] - y[others].mean(0)))
            den += float(d @ d)
        slope = num / den if den > 0 else 0.0
        slopes.append(slope)
        out["cohort_mean_change"][p] = y[train].mean(0)
        out["personal_baseline"][p] = y[train].mean(0) + slope * (x[p] - x[train].mean(0))
    return out, slopes


def noise_threshold(half_a, half_b, floor=NOISE_FLOOR, quantile=NOISE_QUANTILE):
    """Per patient: how far two halves of the same baseline cells disagree, never below the floor."""
    return max(floor, float(np.percentile(np.abs(np.asarray(half_a) - np.asarray(half_b)), quantile)))


def score_patient(y, predictions, noise, call=CALL_THRESHOLD):
    changed = np.abs(y) > noise
    row = OrderedDict([("genes", int(len(y))), ("noise_threshold", r(noise)), ("genes_changed", int(changed.sum())),
                       ("share_changed", r(changed.mean())), ("mean_absolute_change", r(np.abs(y).mean()))])
    for name in PREDICTORS:
        p = predictions[name]
        called = changed & (np.abs(p) >= call)
        correct = called & (np.sign(p) == np.sign(y))
        row[name] = OrderedDict([
            ("mean_absolute_error", r(np.abs(p - y).mean())),
            ("direction_calls", int(called.sum())),
            ("coverage", r(called.sum() / changed.sum()) if changed.sum() else None),
            ("direction_accuracy", r(correct.sum() / called.sum()) if called.sum() else None),
            ("correct_share_of_changed", r(correct.sum() / changed.sum()) if changed.sum() else None),
        ])
    return row


def mean_or_none(values):
    values = [v for v in values if v is not None]
    return r(np.mean(values)) if values else None


def summarize(rows, draws=DRAWS, seed=SEED):
    """Every patient counts once. rows: {patient: score_patient(...)}."""
    patients = list(rows)
    out = OrderedDict([("patients", len(patients))])
    for name in PREDICTORS:
        out[name] = OrderedDict(
            (k, mean_or_none([rows[p][name][k] for p in patients]))
            for k in ("mean_absolute_error", "coverage", "direction_accuracy", "correct_share_of_changed"))
        out[name]["patients_with_a_direction_call"] = sum(rows[p][name]["direction_calls"] > 0 for p in patients)
    mae = {k: np.array([rows[p][k]["mean_absolute_error"] for p in patients]) for k in PREDICTORS}
    rng = np.random.default_rng(seed)
    picks = rng.integers(0, len(patients), size=(draws, len(patients)))
    out["paired_difference_in_error"] = OrderedDict()
    for other in ("zero_change", "cohort_mean_change"):
        d = mae["personal_baseline"] - mae[other]
        low, high = np.percentile(d[picks].mean(1), [2.5, 97.5])
        out["paired_difference_in_error"][f"personal_baseline_minus_{other}"] = OrderedDict([
            ("mean", r(d.mean())), ("interval_95", [r(low), r(high)]),
            ("patients_where_personal_is_lower", int((d < 0).sum())), ("patients", len(patients))])
    means = {k: float(mae[k].mean()) for k in PREDICTORS}
    best = min(PREDICTORS, key=lambda k: means[k])
    best_baseline = min(("zero_change", "cohort_mean_change"), key=lambda k: means[k])
    high = out["paired_difference_in_error"][f"personal_baseline_minus_{best_baseline}"]["interval_95"][1]
    out["lowest_error"] = best
    out["best_baseline"] = best_baseline
    out["personal_model_beats_both_baselines"] = bool(best == "personal_baseline" and high < 0)
    if out["personal_model_beats_both_baselines"]:
        out["reading"] = "personal_model_lower_error_than_both_baselines"
    elif best == "personal_baseline":
        out["reading"] = f"personal_model_not_separable_from_{best_baseline}"
    else:
        out["reading"] = f"personal_model_lost_to_{best}"
    return out


def held_out_test(x, half_b, follow, patients):
    """x, half_b, follow: patients x genes in log2 units. Returns per-patient rows, the summary and the slopes."""
    y = np.asarray(follow, float) - np.asarray(half_b, float)
    predictions, slopes = predict(x, y)
    rows = OrderedDict()
    for i, p in enumerate(patients):
        rows[p] = score_patient(y[i], {k: v[i] for k, v in predictions.items()}, noise_threshold(x[i], half_b[i]))
        rows[p]["personal_slope"] = r(slopes[i])
    return rows, summarize(rows), predictions


def rank_sum(a, b):
    """Two-sided Wilcoxon rank-sum (Mann-Whitney) p-value; None when a group is empty or all values are equal."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) == 0 or len(b) == 0 or len(np.unique(np.concatenate([a, b]))) < 2:
        return None
    from scipy.stats import mannwhitneyu
    return float(mannwhitneyu(a, b, alternative="two-sided").pvalue)


def igf1_verdict(plasma, mature):
    """The agreement rule, fixed beforehand. plasma, mature: pooled summaries of the two populations."""
    if min(plasma[w]["cells"] for w in ("baseline", "follow_up")) == 0 or min(
            mature[w]["cells"] for w in ("baseline", "follow_up")) == 0:
        return "not_evaluable_no_cells"
    up = (plasma["follow_up"]["percent_expressing"] > plasma["baseline"]["percent_expressing"]
          and plasma["follow_up"]["mean_ln1p_cp10k"] > plasma["baseline"]["mean_ln1p_cp10k"])
    significant = plasma["p_value"] is not None and plasma["p_value"] < 0.05
    quiet = (max(mature["baseline"]["percent_expressing"], mature["follow_up"]["percent_expressing"]) < 2.0
             and not (mature["p_value"] is not None and mature["p_value"] < 0.05
                      and mature["follow_up"]["mean_ln1p_cp10k"] > mature["baseline"]["mean_ln1p_cp10k"]))
    if up and significant and quiet:
        return "reproduced"
    if up and quiet:
        return "same_direction_not_significant"
    if quiet:
        return "not_reproduced_in_plasma_like"
    return "not_reproduced_mature_b_differs"


# --------------------------------------------------------------------------- inputs

def fetch(log=print):
    import requests
    GEO.mkdir(parents=True, exist_ok=True)
    for name, digest in SOURCES.items():
        path = GEO / name
        if not path.exists():
            with requests.get(BASE + name, stream=True, timeout=600) as response:
                response.raise_for_status()
                with open(path, "wb") as f:
                    for block in response.iter_content(1 << 20):
                        f.write(block)
        if sha256_file(path) != digest:
            raise SystemExit(f"{name} differs from the recorded file")
        log(f"{name}  {path.stat().st_size:,} bytes  sha256 ok")
    if not (RAW / "GSM7790713_LPL1_Post_matrix.mtx.gz").exists():
        RAW.mkdir(parents=True, exist_ok=True)
        with tarfile.open(GEO / "GSE243545_RAW.tar") as tar:
            for member in tar.getmembers():
                if member.isfile() and "/" not in member.name and not member.name.startswith("."):
                    with open(RAW / member.name, "wb") as f:
                        f.write(tar.extractfile(member).read())
    return {name: sha256_file(GEO / name) for name in SOURCES}


def sample_path(prefix, suffix):
    return (GEO if prefix.startswith("GSE") else RAW) / f"{prefix}_{suffix}"


def read_features(prefix):
    with gzip.open(sample_path(prefix, "features.tsv.gz"), "rt") as f:
        return [line.rstrip("\n").split("\t") for line in f]


def read_barcodes(prefix):
    with gzip.open(sample_path(prefix, "barcodes.tsv.gz"), "rt") as f:
        return [line.strip() for line in f]


def read_counts(prefix):
    """genes x cells sparse counts (plus hashtag rows for the hashed mix), cached locally."""
    import scipy.io
    import scipy.sparse as sp
    cache = MTX / f"{prefix}.npz"
    if cache.exists():
        return sp.load_npz(cache)
    matrix = scipy.io.mmread(str(sample_path(prefix, "matrix.mtx.gz"))).tocsc().astype(np.int32)
    MTX.mkdir(parents=True, exist_ok=True)
    sp.save_npz(cache, matrix)
    return matrix


def read_bcr(prefix):
    with gzip.open(RAW / f"{prefix}_BCR_filtered_contig_annotations.csv.gz", "rt") as f:
        return best_contigs(csv.DictReader(f))


def read_fasta(prefix):
    path = RAW / f"{prefix}_BCR_filtered_contig.fasta.gz"
    if not path.exists():
        path = RAW / f"{prefix}_BCRfiltered_contig.fasta.gz"      # GEO's name for one file
    out, name = {}, None
    with gzip.open(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = ""
            elif name:
                out[name] += line
    return out


CODONS = {a + b + c: aa for (a, b, c), aa in zip(
    [(a, b, c) for a in "TCAG" for b in "TCAG" for c in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def translate(sequence):
    return ["".join(CODONS.get(sequence[i:i + 3], "X") for i in range(frame, len(sequence) - 2, 3))
            for frame in range(3)]


def geo_records():
    """GEO's own sample records: {accession: {title, individual, treatment}}."""
    records, current = OrderedDict(), None
    with open(GEO / "samples.txt") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("^SAMPLE"):
                current = records.setdefault(line.split("=")[1].strip(), OrderedDict(files=[]))
            elif current is None:
                continue
            elif line.startswith("!Sample_title"):
                current["title"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1"):
                key, _, value = line.split("=", 1)[1].strip().partition(":")
                if key in ("individual", "treatment"):
                    current[key] = value.strip()
            elif line.startswith("!Sample_supplementary_file"):
                current["files"].append(line.split("=", 1)[1].strip().rsplit("/", 1)[-1])
    return records


def fetch_geo_records():
    """GEO sample records as text (the series' SOFT 'samples' view)."""
    import requests
    path = GEO / "samples.txt"
    if not path.exists():
        url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={SERIES}&targ=gsm&form=text&view=brief"
        response = requests.get(url, timeout=300)
        response.raise_for_status()
        path.write_text(response.text)
    return path


# --------------------------------------------------------------------------- labels

def label_sample(sample, clone, gene_index, mito):
    """Per-cell labels of one GEO file. No comparison between time points happens here."""
    patient, geo_time, _, prefix, _, bcr_prefix = sample
    counts = read_counts(prefix)
    barcodes = read_barcodes(prefix)
    gex = counts[:GENES_IN_REFERENCE]
    total = np.asarray(gex.sum(0)).ravel()
    genes = np.asarray((gex > 0).sum(0)).ravel()
    mito_share = np.asarray(gex[mito].sum(0)).ravel() / np.maximum(total, 1)
    qc = (genes >= MIN_GENES) & (mito_share <= MAX_MITO)
    hashtags = None
    if counts.shape[0] > GENES_IN_REFERENCE:
        tags = counts[GENES_IN_REFERENCE:].toarray()
        when, cuts = demux(tags[0], tags[1])
        hashtags = OrderedDict([("log10_thresholds", cuts)] + [(k, int((when == k).sum())) for k in
                                                               (*HASHTAG_TIME, "both", "neither")])
    else:
        when = np.full(len(barcodes), TIME_OF[geo_time], dtype="U10")
    receptors = read_bcr(bcr_prefix)
    kind = np.array([receptor_kind(receptors.get(b), clone["heavy_cdr3"], clone["light"]) for b in barcodes])
    plasma = marker_score(gex[[gene_index[g] for g in PLASMA_GENES]].toarray(), total)
    b = marker_score(gex[[gene_index[g] for g in B_GENES]].toarray(), total)
    b_like = np.asarray((gex[[gene_index[g] for g in ("CD79A", "MS4A1", "CD79B")]] > 0).sum(0)).ravel() >= 2
    sex = OrderedDict((g, r((np.asarray(gex[gene_index[g]].toarray()).ravel()[qc] > 0).mean()))
                      for g in ("XIST", "RPS4Y1"))
    return OrderedDict(barcode=np.array(barcodes), qc=qc, when=when, kind=kind, plasma=plasma, b=b, total=total,
                       b_like=b_like, receptors=len(receptors), hashtags=hashtags, sex=sex,
                       published_target=np.array([b_ in receptors and "IGH" in receptors[b_]
                                                  and receptors[b_]["IGH"]["cdr3"] == LPL002_PUBLISHED_TARGET
                                                  for b_ in barcodes]))


def group_counts(cells, when):
    """Cell counts of one sample at one time point."""
    keep = cells["qc"] & (cells["when"] == when)
    tumor = keep & is_tumor(cells["kind"])
    pop = population(cells["plasma"], cells["b"])
    out = OrderedDict([
        ("cells_in_file_at_this_time_point", int((cells["when"] == when).sum())),
        ("cells_passing_quality_filter", int(keep.sum())),
        ("b_like_cells_by_rna", int((keep & cells["b_like"]).sum())),
        ("b_like_cells_without_a_receptor_sequence", int((keep & cells["b_like"] & (cells["kind"] == "none")).sum())),
        ("cells_with_a_receptor_sequence", int((keep & (cells["kind"] != "none")).sum())),
        ("tumor_clone_cells", int(tumor.sum())),
        ("tumor_clone_cells_by_evidence", OrderedDict((k, int((keep & (cells["kind"] == k)).sum()))
                                                      for k in ("heavy+light", "heavy", "light only"))),
        ("other_receptor_cells", int((keep & (cells["kind"] == "other")).sum())),
    ])
    for name in (MATURE_B, PLASMA_LIKE, INTERMEDIATE):
        out[name] = int((tumor & (pop == name)).sum())
    return out


def evaluable(counts, minimum=MIN_CELLS):
    """{population: [patients]} with enough cells for two baseline halves and a follow-up."""
    out = OrderedDict()
    for name in POPULATIONS:
        key = "tumor_clone_cells" if name == ALL_TUMOR else name
        out[name] = [p for p in PATIENTS if "follow-up" in counts[p]
                     and counts[p]["baseline"][key] // 2 >= minimum and counts[p]["follow-up"][key] >= minimum]
    return out


def command_labels(args):
    for name, digest in SOURCES.items():
        if sha256_file(GEO / name) != digest:
            raise SystemExit(f"{name} differs from the recorded file")
    fetch_geo_records()
    features = read_features(SAMPLES[0][3])
    symbols = [f[1] for f in features]
    gene_index = {s: i for i, s in enumerate(symbols)}
    mito = np.array([s.startswith("MT-") for s in symbols])
    records = geo_records()
    # the tumor clone of each patient: the dominant heavy chain over the patient's receptor libraries
    clones, per_library = OrderedDict(), OrderedDict()
    for patient in PATIENTS:
        cells = []
        for s in SAMPLES:
            if s[0] == patient:
                library = list(read_bcr(s[5]).values())
                per_library[s[4]] = dominant_clone(library)
                cells += library
        clones[patient] = dominant_clone(cells)
    CELLS.mkdir(parents=True, exist_ok=True)
    counts, files, sexes, total_qc = OrderedDict((p, OrderedDict()) for p in PATIENTS), [], OrderedDict(), 0
    hashtags = None
    for s in SAMPLES:
        patient, geo_time, accession, prefix, bcr_accession, bcr_prefix = s
        if [f[:2] for f in read_features(prefix)[:GENES_IN_REFERENCE]] != [f[:2] for f in features]:
            raise SystemExit(f"{prefix}: gene rows differ from the other files")
        cells = label_sample(s, clones[patient], gene_index, mito)
        np.savez_compressed(CELLS / f"{accession}.npz", **{k: cells[k] for k in
                                                           ("barcode", "qc", "when", "kind", "plasma", "b", "total",
                                                            "published_target")})
        record = records.get(accession, {})
        files.append(OrderedDict([
            ("patient", patient), ("geo_accession", accession), ("geo_title", record.get("title")),
            ("geo_individual", record.get("individual")), ("geo_treatment", record.get("treatment")),
            ("file", prefix), ("cells_in_file", len(cells["barcode"])),
            ("cells_passing_quality_filter", int(cells["qc"].sum())),
            ("receptor_accession", bcr_accession), ("receptor_file", bcr_prefix),
            ("receptor_geo_title", records.get(bcr_accession, {}).get("title")),
            ("receptor_geo_treatment", records.get(bcr_accession, {}).get("treatment")),
            ("receptor_barcodes", cells["receptors"]),
            ("receptor_barcodes_among_cells", int((cells["kind"] != "none").sum())),
            ("geo_record_matches_file_name", bool(
                record.get("individual", "").endswith(patient.replace("-00", "")) and
                record.get("treatment") == geo_time)),
        ]))
        sexes[accession] = cells["sex"]
        total_qc += int((cells["qc"] & np.isin(cells["when"], HASHTAG_TIME)).sum())
        hashtags = cells["hashtags"] or hashtags
        for when in HASHTAG_TIME:
            if (cells["when"] == when).any():
                counts[patient][when] = OrderedDict([("geo_accession", accession)] + list(
                    group_counts(cells, when).items()))
        if patient == "LPL-002":
            for when in HASHTAG_TIME:
                if when == TIME_OF.get(geo_time):
                    counts[patient][when]["cells_with_the_published_target_heavy_chain"] = int(
                        (cells["qc"] & cells["published_target"]).sum())
    # LPL-002: do cells carrying the published CDR3 also carry the published CDR1 and CDR2?
    motif = OrderedDict()
    for s in SAMPLES:
        if s[0] != "LPL-002":
            continue
        fasta, hits, n = read_fasta(s[5]), 0, 0
        for cell in read_bcr(s[5]).values():
            if "IGH" in cell and cell["IGH"]["cdr3"] == LPL002_PUBLISHED_TARGET:
                n += 1
                frames = translate(fasta.get(cell["IGH"]["contig_id"], ""))
                hits += all(any(m in frame for frame in frames) for m in LPL002_TARGET_MOTIFS)
        motif[s[4]] = OrderedDict([("cells_with_published_cdr3", n), ("of_these_with_published_cdr1_and_cdr2", hits)])
    same_clone = OrderedDict()
    for patient in PATIENTS:
        libraries = [per_library[s[4]] for s in SAMPLES if s[0] == patient]
        same_clone[patient] = libraries[0]["heavy_cdr3"] == libraries[1]["heavy_cdr3"] if len(libraries) == 2 else None
    pairs_sample = [p for p in PATIENTS if {"baseline", "follow-up"} <= set(counts[p])]
    ok = evaluable(counts)
    labels = OrderedDict([
        ("format", "helios-response-labels/1"), ("study", STUDY), ("made_utc", utc_now()),
        ("note", "Cell counts and label checks only. No expression was compared between time points to make this "
                 "file. Per-cell labels stay local."),
        ("rules", OrderedDict([
            ("quality_filter", f"at least {MIN_GENES} genes detected and at most {MAX_MITO:.0%} mitochondrial counts"),
            ("time_point", "GEO's treatment field for each file; LPL-008 by hashtag (Hashtag_1 Pre, Hashtag_2 Post), "
                           "a cell is assigned when it is above the two-group threshold for exactly one hashtag"),
            ("tumor_clone", "the patient's most frequent productive heavy-chain CDR3 across the patient's receptor "
                            "libraries; a cell without a productive heavy chain counts when its light chain has the "
                            "V gene, J gene and CDR3 nucleotides most often paired with that heavy chain"),
            ("populations", f"scores are the mean ln(1 + counts per 10,000) over marker genes; plasma-like when "
                            f"plasma score - B score >= {SCORE_MARGIN} and plasma score >= {SCORE_FLOOR}; mature B "
                            f"when B score - plasma score >= {SCORE_MARGIN} and B score >= {SCORE_FLOOR}; otherwise "
                            f"intermediate"),
            ("plasma_genes", list(PLASMA_GENES)), ("b_genes", list(B_GENES)),
        ])),
        ("files", files),
        ("geo_patients", len(PATIENTS)),
        ("patients_with_both_time_points", pairs_sample),
        ("baseline_only", [p for p in PATIENTS if set(counts[p]) == {"baseline"}]),
        ("lpl008_hashtags", hashtags),
        ("cells_in_geo_files", sum(f["cells_in_file"] for f in files)),
        ("cells_passing_quality_filter_with_a_time_point", total_qc),
        ("cells_in_the_authors_dataset", 36777),
        ("tumor_clone", clones),
        ("tumor_clone_per_receptor_library", per_library),
        ("same_dominant_heavy_chain_before_and_after", same_clone),
        ("sex_gene_detection_per_file", sexes),
        ("lpl002_published_target", OrderedDict([
            ("published_cdr3", LPL002_PUBLISHED_TARGET), ("source", "Supplementary Fig. S2E, 'Clone 1 (Target)'"),
            ("dominant_cdr3_in_geo", clones["LPL-002"]["heavy_cdr3"]),
            ("agrees", clones["LPL-002"]["heavy_cdr3"] == LPL002_PUBLISHED_TARGET),
            ("motif_check_per_library", motif),
        ])),
        ("geo_label_quirks", [
            f"{f['receptor_accession']} is titled {f['receptor_geo_title']} (treatment {f['receptor_geo_treatment']}) "
            f"but its files are named {f['receptor_file']}" for f in files
            if f["receptor_geo_treatment"] and f["geo_treatment"] and f["receptor_geo_treatment"].replace(", ", "")
            != f["geo_treatment"].replace(", ", "")]),
        ("counts", counts),
        ("minimum_cells", MIN_CELLS),
        ("pairs_with_enough_cells", OrderedDict((name, OrderedDict([("patients", ok[name]), ("pairs", len(ok[name]))]))
                                                for name in POPULATIONS)),
    ])
    write_json(LABELS, labels)
    print(json.dumps(OrderedDict((k, labels[k]) for k in (
        "patients_with_both_time_points", "baseline_only", "lpl008_hashtags", "cells_in_geo_files",
        "cells_passing_quality_filter_with_a_time_point", "same_dominant_heavy_chain_before_and_after",
        "lpl002_published_target", "geo_label_quirks", "pairs_with_enough_cells")), indent=1))
    for p in PATIENTS:
        for when, c in counts[p].items():
            print(p, when, {k: c[k] for k in ("cells_passing_quality_filter", "tumor_clone_cells", MATURE_B,
                                              PLASMA_LIKE, INTERMEDIATE)})


# --------------------------------------------------------------------------- analysis

class Cohort:
    """Pooled counts of every patient, time point and population, from the local per-cell labels."""

    def __init__(self, rehearsal=False, margin=SCORE_MARGIN, floor=SCORE_FLOOR, strict=False, lpl002_published=False):
        self.rehearsal = rehearsal
        features = read_features(SAMPLES[0][3])
        self.symbols, self.ensembl = [f[1] for f in features], [f[0] for f in features]
        self.index = {s: i for i, s in enumerate(self.symbols)}
        self.groups = OrderedDict()                 # (patient, when) -> dict
        for number, patient in enumerate(PATIENTS):
            for s in SAMPLES:
                if s[0] != patient:
                    continue
                cells = np.load(CELLS / f"{s[2]}.npz")
                counts = read_counts(s[3])[:GENES_IN_REFERENCE]
                tumor = cells["published_target"] if (lpl002_published and patient == "LPL-002") else is_tumor(
                    cells["kind"], strict)
                pop = population(cells["plasma"], cells["b"], margin, floor)
                for when in HASHTAG_TIME:
                    keep = np.where(cells["qc"] & (cells["when"] == when))[0]
                    if not len(keep):
                        continue
                    if rehearsal and when != "baseline":
                        continue                    # the rehearsal never reads a follow-up cell
                    keep = keep[np.argsort(cells["barcode"][keep])]
                    self.groups[(patient, when)] = OrderedDict(
                        number=number, accession=s[2], receptor_accession=s[4], prefix=s[3], receptor_prefix=s[5],
                        counts=counts[:, keep].tocsc(),
                        total=cells["total"][keep], tumor=tumor[keep], pop=pop[keep], cells=len(keep))
        self.patients = [p for p in PATIENTS if (p, "baseline") in self.groups]

    def mask(self, patient, when, name):
        g = self.groups[(patient, when)]
        return g["tumor"] & in_population(name, g["pop"])

    def pooled(self, patient, when, name, part=None, parts=2):
        """(gene counts, cells) of a population; part selects one random share of its cells."""
        g = self.groups[(patient, when)]
        cells = np.where(self.mask(patient, when, name))[0]
        if part is not None:
            group = split_cells(len(cells), parts, (g["number"], POPULATIONS.index(name)))
            cells = cells[group == part]
        return np.asarray(g["counts"][:, cells].sum(1)).ravel(), len(cells)

    def triple(self, patient, name):
        """Baseline half A, baseline half B and follow-up. In the rehearsal all three are baseline thirds."""
        if self.rehearsal:
            return [self.pooled(patient, "baseline", name, part, 3) for part in (0, 1, 2)]
        return [self.pooled(patient, "baseline", name, 0), self.pooled(patient, "baseline", name, 1),
                self.pooled(patient, "follow-up", name)]

    def has_follow_up(self, patient):
        return self.rehearsal or (patient, "follow-up") in self.groups


def run_test(cohort, name):
    """The held-out test in one population. Returns (record, inputs for the committed aggregate file)."""
    excluded = np.array([s.startswith("MT-") or s in PLASMA_GENES or s in B_GENES for s in cohort.symbols])
    triples, patients, short = OrderedDict(), [], OrderedDict()
    for p in cohort.patients:
        if not cohort.has_follow_up(p):
            short[p] = "follow-up unavailable"
            continue
        t = cohort.triple(p, name)
        if min(n for _, n in t) < MIN_CELLS:
            short[p] = f"too few cells (baseline halves {t[0][1]} and {t[1][1]}, follow-up {t[2][1]}; minimum {MIN_CELLS})"
            continue
        triples[p] = t
        patients.append(p)
    paired = len(patients) + sum(v != "follow-up unavailable" for v in short.values())
    record = OrderedDict([("population", name), ("patients_evaluable", patients), ("patients_not_evaluable", short),
                          ("patients_with_both_time_points", paired),
                          ("coverage", r(len(patients) / paired) if paired else None)])
    if len(patients) < MIN_PATIENTS:
        record["status"] = f"not run: fewer than {MIN_PATIENTS} evaluable patients"
        return record, None
    keep = eligible_genes(np.array([triples[p][0][0] for p in patients]), excluded)
    genes = [s for s, k in zip(cohort.symbols, keep) if k]
    values = [np.array([log2cp10k(triples[p][part][0])[keep] for p in patients]) for part in range(3)]
    rows, summary, predictions = held_out_test(values[0], values[1], values[2], patients)
    for p in patients:
        rows[p]["cells"] = OrderedDict(zip(("baseline_half_a", "baseline_half_b", "follow_up"),
                                           (int(n) for _, n in triples[p])))
    record.update([("status", "run"), ("eligible_genes", len(genes)), ("patients", rows), ("summary", summary)])
    return record, OrderedDict(genes=genes, patients=patients, values=values, predictions=predictions)


def write_inputs(path, inputs):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["gene"] + [f"{p}|{part}" for p in inputs["patients"]
                               for part in ("baseline_half_a", "baseline_half_b", "follow_up")])
        for j, gene in enumerate(inputs["genes"]):
            w.writerow([gene] + [f"{inputs['values'][part][i, j]:.5f}" for i in range(len(inputs["patients"]))
                                 for part in range(3)])


def read_inputs(path):
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    patients = list(OrderedDict.fromkeys(c.split("|")[0] for c in rows[0][1:]))
    data = np.array([[float(v) for v in row[1:]] for row in rows[1:]])
    values = [data[:, part::3].T for part in range(3)]
    return OrderedDict(genes=[row[0] for row in rows[1:]], patients=patients, values=values)


def igf1_cells(cohort, patient, when, name):
    """Per-cell ln(1 + IGF1 counts per 10,000) of one population."""
    g = cohort.groups[(patient, when)]
    cells = np.where(cohort.mask(patient, when, name))[0]
    counts = np.asarray(g["counts"][cohort.index["IGF1"], cells].toarray()).ravel()
    return counts, g["total"][cells]


def igf1_summary(counts, total):
    counts, total = np.asarray(counts, float), np.asarray(total, float)
    n = len(counts)
    return OrderedDict([
        ("cells", int(n)), ("cells_expressing", int((counts > 0).sum())),
        ("percent_expressing", r(100 * (counts > 0).mean(), 2) if n else None),
        ("igf1_umis", int(counts.sum())),
        ("mean_ln1p_cp10k", r(np.log1p(counts / np.maximum(total, 1) * 1e4).mean()) if n else None),
        ("pooled_log2_cp10k", r(np.log2(1 + counts.sum() / total.sum() * 1e4)) if n else None),
    ])


def igf1_reproduction(cohort):
    paired = [p for p in cohort.patients if (p, "follow-up") in cohort.groups]
    out = OrderedDict()
    for name in (PLASMA_LIKE, MATURE_B, INTERMEDIATE, ALL_TUMOR):
        pooled, per_patient = {w: ([], []) for w in HASHTAG_TIME}, OrderedDict()
        for p in paired:
            row = OrderedDict()
            for when in HASHTAG_TIME:
                counts, total = igf1_cells(cohort, p, when, name)
                pooled[when][0].append(counts)
                pooled[when][1].append(total)
                row[when.replace("-", "_")] = igf1_summary(counts, total)
            both = row["baseline"]["cells"] >= MIN_CELLS and row["follow_up"]["cells"] >= MIN_CELLS
            row["enough_cells_at_both_time_points"] = bool(both)
            row["change_in_percent_expressing"] = r(
                row["follow_up"]["percent_expressing"] - row["baseline"]["percent_expressing"], 2) if both else None
            row["change_in_pooled_log2_cp10k"] = r(
                row["follow_up"]["pooled_log2_cp10k"] - row["baseline"]["pooled_log2_cp10k"]) if both else None
            per_patient[p] = row
        cat = {w: (np.concatenate(pooled[w][0]), np.concatenate(pooled[w][1])) for w in HASHTAG_TIME}
        ln = {w: np.log1p(cat[w][0] / np.maximum(cat[w][1], 1) * 1e4) for w in HASHTAG_TIME}
        usable = [p for p in paired if per_patient[p]["enough_cells_at_both_time_points"]]
        ups = [p for p in usable if per_patient[p]["change_in_percent_expressing"] > 0]
        downs = [p for p in usable if per_patient[p]["change_in_percent_expressing"] < 0]
        out[name] = OrderedDict([
            ("pooled_over_patients", OrderedDict([
                ("baseline", igf1_summary(*cat["baseline"])), ("follow_up", igf1_summary(*cat["follow-up"])),
                ("p_value", r(rank_sum(ln["baseline"], ln["follow-up"]), 5)),
                ("test", "two-sided Wilcoxon rank-sum on per-cell ln(1 + counts per 10,000), cells pooled over "
                         "patients as the authors did; cells of one patient are not independent"),
            ])),
            ("patients_with_enough_cells", usable),
            ("patients_percent_expressing_up", ups), ("patients_percent_expressing_down", downs),
            ("per_patient", per_patient),
        ])
    return out


def reproduction_record(cohort, make=None):
    make = make or Cohort
    main = igf1_reproduction(cohort)
    verdict = igf1_verdict(main[PLASMA_LIKE]["pooled_over_patients"], main[MATURE_B]["pooled_over_patients"])
    sensitivity = OrderedDict()
    for key, kwargs in (("margin_0.25", dict(margin=0.25)), ("margin_1.0", dict(margin=1.0)),
                        ("tumor_needs_heavy_and_light_chain", dict(strict=True)),
                        ("lpl002_published_target_clone", dict(lpl002_published=True))):
        alt = igf1_reproduction(make(**kwargs))
        sensitivity[key] = OrderedDict([
            ("verdict", igf1_verdict(alt[PLASMA_LIKE]["pooled_over_patients"], alt[MATURE_B]["pooled_over_patients"])),
            (PLASMA_LIKE, alt[PLASMA_LIKE]["pooled_over_patients"]), (MATURE_B, alt[MATURE_B]["pooled_over_patients"]),
        ])
    return OrderedDict([
        ("format", "helios-response-reproduction/1"), ("study", STUDY), ("made_utc", utc_now()),
        ("label", "REPRODUCTION of a published result. The finding was known before this analysis."),
        ("gene", "IGF1"), ("published", IGF1_PUBLISHED), ("verdict", verdict),
        ("how_the_populations_differ_from_the_authors",
         "The authors compared Seurat clusters 5 and 10 (plasma cell-like) and 0, 1 and 2 (mature B) of an "
         "integrated B-lineage embedding; those per-cell labels are not public. Here plasma-like and mature B are "
         "marker-score groups of tumor-clone cells, so the cell sets are not the authors' cell sets."),
        ("result", main), ("sensitivity", sensitivity),
    ])


def example_files(cohort, test_genes, out_dir=None):
    """The public example for the workspace: aggregates only."""
    out_dir = Path(out_dir or EXAMPLE)
    genes = [s for s in cohort.symbols if s in test_genes or s in REFERENCE_GENES]
    rows_of = [cohort.index[g] for g in genes]
    manifest, columns, number = [], [], 0
    for p in cohort.patients:
        for when in HASHTAG_TIME:
            if (p, when) not in cohort.groups:
                continue
            g = cohort.groups[(p, when)]
            for name in POPULATIONS:
                number += 1
                counts, n = cohort.pooled(p, when, name)
                mid = f"M{number:03d}"
                manifest.append(OrderedDict([
                    ("measurement_id", mid), ("patient_id", p), ("intervention", "idiotype DNA vaccine"),
                    ("time_point", "pre-vaccine" if when == "baseline" else "post-vaccine"),
                    ("baseline", "yes" if when == "baseline" else "no"), ("cell_population", name),
                    ("cells", n), ("sample_id", f"{g['accession']}" + (" hashtag" if p == "LPL-008" else "")),
                    ("sample_cells", g["cells"]), ("unit", UNIT),
                    ("source", f"GEO {g['accession']} RNA; {g['receptor_accession']} B-cell receptor"),
                ]))
                if n:
                    columns.append((mid, log2cp10k(counts)[rows_of]))
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "manifest.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(manifest[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(manifest)
    with open(out_dir / "expression.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["gene"] + [c[0] for c in columns])
        for j, gene in enumerate(genes):
            w.writerow([gene] + [f"{c[1][j]:.4f}" for c in columns])
    return OrderedDict([("measurements", len(manifest)), ("measurements_with_cells", len(columns)), ("genes", len(genes))])


def trace_row(cohort, patient, gene, name):
    """One patient-and-gene row followed back to the GEO files it was computed from."""
    out = OrderedDict([("patient", patient), ("gene", gene), ("ensembl_id", cohort.ensembl[cohort.index[gene]]),
                       ("population", name), ("unit", UNIT)])
    for when in HASHTAG_TIME:
        g = cohort.groups[(patient, when)]
        counts, n = cohort.pooled(patient, when, name)
        out[when.replace("-", "_")] = OrderedDict([
            ("geo_rna_sample", g["accession"]), ("rna_files", [f"{g['prefix']}_{x}" for x in
                                                               ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz")]),
            ("geo_receptor_sample", g["receptor_accession"]),
            ("receptor_file", f"{g['receptor_prefix']}_BCR_filtered_contig_annotations.csv.gz"),
            ("cells_in_sample_after_quality_filter", g["cells"]), ("cells_in_population", n),
            ("gene_umis_in_population", int(counts[cohort.index[gene]])), ("all_umis_in_population", int(counts.sum())),
            ("value", r(log2cp10k(counts)[cohort.index[gene]])),
        ])
    out["signed_change"] = r(out["follow_up"]["value"] - out["baseline"]["value"])
    out["arithmetic"] = "value = log2(1 + 10,000 x gene UMIs / all UMIs); change = follow-up value - baseline value"
    return out


# --------------------------------------------------------------------------- plan, freeze, run

def plan_record():
    return OrderedDict([
        ("format", "helios-response-plan/1"), ("study", STUDY),
        ("status", "exploratory; written before any follow-up expression was compared with baseline"),
        ("question", "For this patient, which genes changed in which tumor cells after vaccination, and could the "
                     "change have been anticipated from baseline?"),
        ("data", OrderedDict([("paper", PAPER), ("geo_files", SOURCES)])),
        ("seen_before_this_plan", [
            "GEO sample records, the paper and its supplementary figures",
            "cell counts per file, quality metrics, hashtag counts of LPL-008, receptor sequences",
            "marker-gene scores of tumor-clone cells pooled over time points (to set the population rule)",
            "the rehearsal: the full analysis on baseline cells only, where no real change exists",
            "NOT seen: any comparison of follow-up with baseline expression, for IGF1 or any other gene",
        ]),
        ("labels", OrderedDict([
            ("quality_filter", OrderedDict(min_genes=MIN_GENES, max_mitochondrial_share=MAX_MITO)),
            ("time_point", "GEO treatment field per file. LPL-008: log10(count + 1) of each hashtag is split in two "
                           "by the threshold with the largest between-group variance; positive for Hashtag_1 only "
                           "is baseline, for Hashtag_2 only is follow-up; both or neither is excluded."),
            ("tumor_clone", "Authors' evidence: the B-cell receptor of the tumor idiotype. The idiotype sequences "
                            "are not public, so the clone is the patient's most frequent productive heavy-chain CDR3 "
                            "(amino acids) over the patient's receptor libraries, which is how the authors say the "
                            "idiotype was identified. A cell with no productive heavy chain counts when its light "
                            "chain matches the V gene, J gene and CDR3 nucleotides most often paired with it."),
            ("populations", OrderedDict(plasma_genes=list(PLASMA_GENES), b_genes=list(B_GENES),
                                        margin=SCORE_MARGIN, floor=SCORE_FLOOR,
                                        rule="score = mean ln(1 + counts per 10,000) over the genes; plasma-like: "
                                             "plasma - B >= margin and plasma >= floor; mature B: B - plasma >= "
                                             "margin and B >= floor; otherwise intermediate")),
        ])),
        ("expression_value", OrderedDict(unit=UNIT, change="follow-up value minus baseline value, in log2 units")),
        ("reproduction", OrderedDict([
            ("label", "reproduction of a published result"), ("gene", "IGF1"), ("published", IGF1_PUBLISHED),
            ("measures", ["percent of cells with at least one IGF1 UMI", "mean ln(1 + counts per 10,000)",
                          "pooled log2(1 + counts per 10,000)", "two-sided Wilcoxon rank-sum, cells pooled over the "
                          "patients with both time points", "the same per patient, where a patient has at least "
                          f"{MIN_CELLS} cells of the population at both time points"]),
            ("verdict_rule", OrderedDict([
                ("reproduced", "plasma-like: percent expressing and mean both higher after vaccine, rank-sum "
                               "p < 0.05; mature B: under 2% expressing at both time points and no significant "
                               "increase"),
                ("same_direction_not_significant", "as above without p < 0.05"),
                ("not_reproduced_in_plasma_like", "plasma-like not higher after vaccine"),
                ("not_reproduced_mature_b_differs", "mature B expresses IGF1 in 2% of cells or more, or rises"),
            ])),
            ("sensitivity", ["population margin 0.25 and 1.0", "tumor cells need matching heavy and light chain",
                             "LPL-002 with the published target heavy chain in place of the dominant one"]),
        ])),
        ("held_out_test", OrderedDict([
            ("populations", TEST_POPULATIONS),
            ("minimum_evidence", f"a patient is evaluable in a population with at least {MIN_CELLS} cells in each of "
                                 f"baseline half A, baseline half B and follow-up; the test runs with at least "
                                 f"{MIN_PATIENTS} evaluable patients"),
            ("baseline_split", f"baseline cells of the population are split at random into halves A and B "
                               f"(seed {SEED}, cells in sorted-barcode order). The predictor sees half A only. The "
                               f"measured change is follow-up minus half B. So an error in the baseline measurement "
                               f"cannot appear on both sides."),
            ("normalization", UNIT + ", computed separately for half A, half B and follow-up"),
            ("eligible_genes", f"at least {MIN_COUNTS} UMIs in baseline half A of every evaluable patient; "
                               f"mitochondrial genes and the {len(PLASMA_GENES) + len(B_GENES)} population marker "
                               f"genes are excluded. The reference has no immunoglobulin genes. Chosen from "
                               f"baseline half A only, so the rows are the same for every predictor."),
            ("split", "by whole patient (leave one patient out). Nothing from the held-out patient's follow-up is "
                      "used for training, preprocessing or model selection. There is no model selection: the "
                      "personal model has one slope and no setting to tune."),
            ("predictors", OrderedDict([
                ("zero_change", "0 for every gene"),
                ("cohort_mean_change", "the gene's mean change in the other patients"),
                ("personal_baseline", "cohort mean change + slope x (this patient's baseline half A - the other "
                                      "patients' mean baseline half A). The slope is one number, fitted by least "
                                      "squares through the origin on the other patients, each of them described "
                                      "relative to the remaining ones."),
            ])),
            ("scoring", OrderedDict([
                ("absolute_error", "mean over eligible genes of |predicted - measured change|, per patient"),
                ("noise_threshold", f"per patient: the larger of {NOISE_FLOOR} log2 units and the "
                                    f"{NOISE_QUANTILE}th percentile over eligible genes of |half A - half B|"),
                ("direction_accuracy", f"among genes whose measured change exceeds the patient's noise threshold "
                                       f"and for which the predictor calls a direction (|prediction| >= "
                                       f"{CALL_THRESHOLD}): share with the right sign"),
                ("coverage", "share of the genes above the noise threshold for which the predictor calls a direction"),
                ("weighting", "every patient counts once; results are also listed patient by patient"),
                ("comparison", f"paired difference in absolute error, personal minus each alternative, with a 95% "
                               f"interval from {DRAWS} resamples of patients"),
                ("reading", "the personal model beats both alternatives only if its patient-mean error is the "
                            "lowest and the interval against the better alternative lies below 0; otherwise the "
                            "record names the predictor with the lowest error"),
            ])),
            ("rehearsal", "before the freeze the whole test is run on baseline cells only, split in thirds (half A, "
                          "half B, a pretend follow-up). No real change exists there, so zero change should win."),
        ])),
        ("limits", [
            "Eight pairs at most, one cohort, one vaccine, no control arm: a before/after difference is not a "
            "vaccine effect.",
            "Follow-up marrows were taken 1 to 13 months after vaccine.",
            "The populations are marker-score groups, not the authors' clusters.",
        ]),
    ])


def command_register(args):
    if FREEZE.exists():
        raise SystemExit("already frozen")
    write_json(PLAN, plan_record())
    print(f"wrote {PLAN.relative_to(ROOT)}")


def rehearsal_record():
    cohort = Cohort(rehearsal=True)
    out = OrderedDict([
        ("format", "helios-response-rehearsal/1"), ("study", STUDY), ("made_utc", utc_now()),
        ("what", "The held-out test run on baseline cells only. Each patient's baseline cells of the population are "
                 "split at random into thirds: half A, half B and a pretend follow-up. No follow-up cell is read. "
                 "No real change exists, so a sound test should find that predicting zero change is best."),
    ])
    for key, name in TEST_POPULATIONS.items():
        record, _ = run_test(cohort, name)
        out[key] = record
    return out


def command_rehearsal(args):
    if FREEZE.exists():
        raise SystemExit("already frozen")
    record = rehearsal_record()
    write_json(REHEARSAL, record)
    for key in TEST_POPULATIONS:
        print(key, json.dumps(record[key].get("summary", record[key]["status"]), indent=1))


def scorer_digests():
    return OrderedDict((f, sha256_file(ROOT / f)) for f in SCORER_FILES)


def command_freeze(args):
    if FREEZE.exists():
        raise SystemExit("already frozen")
    if read_json(PLAN) != json.loads(json.dumps(plan_record())):
        raise SystemExit("plan.json does not match this code: run register")
    write_json(FREEZE, OrderedDict([
        ("format", "helios-response-freeze/1"), ("study", STUDY), ("frozen_utc", utc_now()),
        ("plan_sha256", sha256_file(PLAN)), ("labels_sha256", sha256_file(LABELS)),
        ("rehearsal_sha256", sha256_file(REHEARSAL)),
        ("inputs_sha256", OrderedDict((name, sha256_file(GEO / name)) for name in SOURCES)),
        ("scoring_code_sha256", scorer_digests()),
        ("cell_labels_sha256", OrderedDict((s[2], sha256_file(CELLS / f"{s[2]}.npz")) for s in SAMPLES)),
        ("note", "Made before any follow-up expression was compared with baseline. `run` refuses unless this file "
                 "is committed and pushed, and refuses to run twice."),
    ]))
    print(f"wrote {FREEZE.relative_to(ROOT)}")


def verify_freeze(local=True):
    freeze = read_json(FREEZE)
    if freeze["plan_sha256"] != sha256_file(PLAN) or freeze["labels_sha256"] != sha256_file(LABELS):
        raise SystemExit("the plan or the labels changed after the freeze")
    if freeze["rehearsal_sha256"] != sha256_file(REHEARSAL):
        raise SystemExit("the rehearsal changed after the freeze")
    changed = [f for f, h in freeze["scoring_code_sha256"].items() if sha256_file(ROOT / f) != h]
    if changed:
        raise SystemExit(f"scoring code changed after the freeze: {changed}")
    if local:
        for name, digest in freeze["inputs_sha256"].items():
            if sha256_file(GEO / name) != digest:
                raise SystemExit(f"{name} differs from the frozen file")
        for accession, digest in freeze["cell_labels_sha256"].items():
            if sha256_file(CELLS / f"{accession}.npz") != digest:
                raise SystemExit(f"cell labels of {accession} differ from the frozen labels")
    return freeze


def write_patient_table(tests):
    with open(PREDICTION_PATIENTS, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["test", "population", "patient", "cells_baseline_half_a", "cells_baseline_half_b",
                    "cells_follow_up", "eligible_genes", "noise_threshold", "genes_changed", "mean_absolute_change",
                    "personal_slope"] + [f"{p}|{m}" for p in PREDICTORS for m in
                                         ("mean_absolute_error", "coverage", "direction_accuracy")])
        for key, t in tests.items():
            for patient, row in t.get("patients", {}).items():
                w.writerow([key, t["population"], patient, *row["cells"].values(), row["genes"],
                            row["noise_threshold"], row["genes_changed"], row["mean_absolute_change"],
                            row["personal_slope"]] + [row[p][m] if row[p][m] is not None else "" for p in PREDICTORS
                                                      for m in ("mean_absolute_error", "coverage",
                                                                "direction_accuracy")])


def analyse(cohort, freeze, make=None):
    """Everything `run` computes, before anything is written."""
    tests, inputs = OrderedDict(), OrderedDict()
    for key, name in TEST_POPULATIONS.items():
        tests[key], inputs[key] = run_test(cohort, name)
    reproduction = reproduction_record(cohort, make)
    reproduction["freeze_sha256"] = freeze["sha256"]
    paired = [p for p in cohort.patients if (p, "follow-up") in cohort.groups]
    most_plasma = max(paired, key=lambda p: int(cohort.mask(p, "baseline", PLASMA_LIKE).sum()))
    trace = OrderedDict([
        ("format", "helios-response-trace/1"), ("study", STUDY),
        ("rows", [trace_row(cohort, paired[0], "FOS", MATURE_B), trace_row(cohort, most_plasma, "IGF1", PLASMA_LIKE)]),
    ])
    prediction = OrderedDict([
        ("format", "helios-response-prediction/1"), ("study", STUDY), ("made_utc", utc_now()),
        ("status", "EXPLORATORY: at most eight pairs from one cohort"),
        ("freeze_sha256", freeze["sha256"]), ("frozen_utc", freeze["frozen_utc"]),
        ("unit", "log2 units of " + UNIT), ("tests", tests),
    ])
    return prediction, inputs, reproduction, trace


def command_run(args):
    if not committed_and_pushed([PLAN, LABELS, REHEARSAL, FREEZE, *(ROOT / f for f in SCORER_FILES)]):
        raise SystemExit("commit and push the plan, labels, rehearsal, freeze and code before the run")
    if REPRODUCTION.exists() or PREDICTION.exists():
        raise SystemExit("already run")
    freeze = verify_freeze()
    freeze["sha256"] = sha256_file(FREEZE)
    cohort = Cohort()
    prediction, inputs, reproduction, trace = analyse(cohort, freeze)
    for record in (prediction, reproduction, trace):
        json.dumps(record, allow_nan=False)                                   # fail before anything is written
    test_genes = set().union(*(set(i["genes"]) for i in inputs.values() if i))
    write_json(PREDICTION, prediction)
    write_patient_table(prediction["tests"])
    for key, value in inputs.items():
        if value:
            write_inputs(Path(str(PREDICTION_INPUTS).format(key=key)), value)
    write_json(REPRODUCTION, reproduction)
    trace["example"] = example_files(cohort, test_genes)
    write_json(TRACE, trace)
    tests = prediction["tests"]
    print(json.dumps(OrderedDict([
        ("igf1_verdict", reproduction["verdict"]),
        ("primary", tests["primary"].get("summary", tests["primary"]["status"])),
        ("secondary", tests["secondary"].get("summary", tests["secondary"]["status"])), ("example", trace["example"]),
    ]), indent=1))


def command_verify(args):
    """Recompute the held-out test from the committed aggregate inputs and compare with the committed result."""
    verify_freeze(local=False)
    result = read_json(PREDICTION)
    for key in TEST_POPULATIONS:
        t = result["tests"][key]
        if t["status"] != "run":
            continue
        inputs = read_inputs(Path(str(PREDICTION_INPUTS).format(key=key)))
        rows, summary, _ = held_out_test(*inputs["values"], inputs["patients"])
        for name in PREDICTORS:
            a, b = summary[name]["mean_absolute_error"], t["summary"][name]["mean_absolute_error"]
            if abs(a - b) > 2e-4:
                raise SystemExit(f"{key} {name}: recomputed {a}, committed {b}")
        if summary["reading"] != t["summary"]["reading"]:
            raise SystemExit(f"{key}: recomputed reading {summary['reading']}, committed {t['summary']['reading']}")
        print(f"{key}: {len(inputs['patients'])} patients, {len(inputs['genes'])} genes, reading {summary['reading']} (matches)")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("fetch", "labels", "rehearsal", "register", "freeze", "run", "verify"):
        sub.add_parser(name)
    args = parser.parse_args()
    if args.command == "fetch":
        fetch()
    else:
        globals()[f"command_{args.command}"](args)


if __name__ == "__main__":
    main()
