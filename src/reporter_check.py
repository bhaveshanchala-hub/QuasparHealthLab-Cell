"""reporter-check-1: when QHL calls a cell S or G2/M from its RNA, how often does a fluorescent reporter agree?

Data: GSE146773 (Mahdessian et al., Nature 2021). 1,152 U-2 OS FUCCI cells were index sorted into three 384-well
plates and sequenced with SMART-seq2. The authors recorded each cell's FUCCI fluorescence at the sort and gated it
into G1, S-ph and G2M. QHL's cell-cycle rule (tahoe-cell-state-1, unchanged) is applied to each cell's RNA counts and
compared with that gate.

    python src/reporter_check.py register       # plan and rule genes, from identifiers and labels only
    python src/reporter_check.py freeze         # hash the plan, the rule genes, the inputs and the scoring code
    python src/reporter_check.py run            # refuses unless the freeze is committed and pushed; reads expression
    python src/reporter_check.py shared-lines   # exploratory: Tahoe-100M against MIX-Seq vehicle, shared lines only

No expression value of GSE146773 is read before ``run``. Per-cell calls stay in .data-cache; only aggregates are
written to experiments/reporter-check-1. Research use only.
"""
import argparse
import csv
import gzip
import json
import math
import os
import re
import subprocess
import sys
import time
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blind_compare as bc  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
STUDY = "reporter-check-1"
EXP = ROOT / "experiments" / STUDY
LOCAL = ROOT / ".data-cache" / STUDY
GEO = LOCAL / "geo"
BRANCH = "claude/qhl-reporter-check"

PLAN = EXP / "plan.json"
GENES = EXP / "rule-genes.json"
FREEZE = EXP / "freeze.json"
RESULT = EXP / "result.json"
PLATES = EXP / "result-plates.csv"
SHARED = EXP / "exploratory-shared-lines.json"
CALLS = LOCAL / "calls.csv"                      # per cell; stays local

SERIES = "GSE146773"
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/GSE146773/suppl/"
SOURCES = OrderedDict(
    counts=("GSE146773_Counts.csv.gz", BASE + "GSE146773_Counts.csv.gz"),
    tpm=("GSE146773_Tpms.csv.gz", BASE + "GSE146773_Tpms.csv.gz"),
    fucci=("GSE146773_fucci_coords.csv.gz", BASE + "GSE146773_fucci_coords.csv.gz"),
    samples=("samples.txt", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146773&targ=gsm&form=text"
                            "&view=brief"),
)
PLATE_IDS = ("355", "356", "357")
CELL_ID = re.compile(r"([A-P])([1-9]|1[0-9]|2[0-4])_(355|356|357)")
REPORTER = ("G1", "S-ph", "G2M")                 # the authors' three gates
NOT_GATED = {"N/A", "NotAssigned"}
REPORTER_CYCLING = {"G1": False, "S-ph": True, "G2M": True}
QHL = ("G1", "S", "G2M", "Undecided")            # codes 0..3 of the frozen rule
QHL_CYCLING = (False, True, True, False)
MIN_GENES = 500                                  # the authors' own cell filter (scanpy filter_cells(min_genes=500))
TOLERANCE_PP = 10.0
DRAWS, SEED = 2000, 20261208
SCORER_FILES = ("src/reporter_check.py", "src/blind_compare.py", "experiments/tahoe-cell-state-1/plan.json",
                "experiments/tahoe-cell-state-1/control-genes.json")
LARGE_PP = 20.0                                  # exploratory: a "large" Tahoe-MIX-Seq vehicle difference
MIN_CELLS = bc.MIN_CELLS                         # exploratory: cells of a line in a MIX-Seq vehicle arm


def utc_now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def committed_and_pushed(paths):
    rel = [str(Path(p).resolve().relative_to(ROOT)) for p in paths]
    run = lambda *a: subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True)  # noqa: E731
    if run("ls-files", "--error-unmatch", *rel).returncode != 0:
        return False
    if run("diff", "--quiet", "HEAD", "--", *rel).returncode != 0:
        return False
    return run("merge-base", "--is-ancestor", "HEAD", f"origin/{BRANCH}").returncode == 0


# --------------------------------------------------------------------------- inputs

def fetch(log=print):
    import requests
    GEO.mkdir(parents=True, exist_ok=True)
    for name, url in SOURCES.values():
        path = GEO / name
        if not path.exists():
            log(f"downloading {name}")
            with requests.get(url, stream=True, timeout=600) as r:
                r.raise_for_status()
                with path.open("wb") as out:
                    for chunk in r.iter_content(1 << 20):
                        out.write(chunk)
    return {k: GEO / name for k, (name, _) in SOURCES.items()}


def read_geo_labels(path):
    """{cell id: the 'cell cycle phase' characteristic} from the GEO sample records of the series."""
    out = {}
    for block in Path(path).read_text(encoding="utf-8").split("^SAMPLE = ")[1:]:
        title = re.search(r"!Sample_title = Single U2OS cell (\S+)", block)
        phase = re.search(r"!Sample_characteristics_ch1 = cell cycle phase: (.*)", block)
        if not title or not phase:
            raise SystemExit("a GEO sample record has no cell title or no cell cycle phase")
        cell = title.group(1).strip()
        if cell in out:
            raise SystemExit(f"{cell}: two GEO sample records")
        out[cell] = phase.group(1).strip()
    return out


def read_fucci(path):
    """{cell id: phase_by_facs_gating} from the authors' fluorescence file."""
    out = {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            cell = r["cell"].strip()
            if cell in out:
                raise SystemExit(f"{cell}: twice in the fluorescence file")
            out[cell] = r["phase_by_facs_gating"].strip()
    return out


def read_ids(path):
    """Gene ids (header) and cell ids (first column) of an expression file. Reads no value."""
    with gzip.open(path, "rt", encoding="utf-8") as f:
        genes = f.readline().rstrip("\n").split(",")[1:]
        cells = [line.split(",", 1)[0].strip() for line in f]
    return genes, cells


def read_matrix(path):
    """cells x genes values of an expression file, with its gene ids and cell ids."""
    with gzip.open(path, "rt", encoding="utf-8") as f:
        genes = f.readline().rstrip("\n").split(",")[1:]
        cells, rows = [], []
        for line in f:
            head, rest = line.split(",", 1)
            cells.append(head.strip())
            rows.append(np.array(rest.split(","), dtype=np.float64))
    return genes, cells, np.vstack(rows)


def labels_digest(labels):
    return bc.sha256_bytes("".join(f"{c}\t{labels[c]}\n" for c in sorted(labels)).encode())


# --------------------------------------------------------------------------- the rule, unchanged

def rule_genes():
    """The frozen rule's four gene sets as Ensembl gene ids, through the Tahoe-100M token table the rule was
    defined on. A signature gene is its token; a control gene is its token in control-genes.json."""
    import pyarrow.parquet as pq
    import tahoe_release as tr
    plan = read_json(ROOT / "experiments" / "tahoe-cell-state-1" / "plan.json")
    rec = read_json(ROOT / "experiments" / "tahoe-cell-state-1" / "control-genes.json")
    rows = pq.read_table(tr.META_DIR / "gene_metadata.parquet").to_pylist()
    ensembl = {r["token_id"]: r["ensembl_id"] for r in rows}
    if sorted(rec["signature"]) != ["G2M", "S"]:
        raise SystemExit("control-genes.json: unexpected signature record")
    sets = OrderedDict()
    for name, tokens in (("S", rec["signature"]["S"]), ("G2M", rec["signature"]["G2M"]),
                         ("S_control", rec["controls"]["S"]), ("G2M_control", rec["controls"]["G2M"])):
        ids = [ensembl[t] for t in tokens]
        if any(not i or not i.startswith("ENSG") for i in ids) or len(set(ids)) != len(ids):
            raise SystemExit(f"{name}: a token without one Ensembl gene id")
        sets[name] = ids
    sig = plan["state"]["signature"]
    if (len(sets["S"]), len(sets["G2M"])) != (len(sig["s_genes"]), len(sig["g2m_genes"])):
        raise SystemExit("the signature differs from tahoe-cell-state-1")
    return sets


def gene_sets(genes, rule):
    """Index sets of the rule's genes in a list of Ensembl gene ids; a gene counts only if it has exactly one
    column. Returns the sets (as blind_compare.cell_phases takes them) and the coverage."""
    where = defaultdict(list)
    for i, g in enumerate(genes):
        where[g.split(".")[0]].append(i)
    sets, coverage = {}, OrderedDict()
    for name in ("S", "G2M", "S_control", "G2M_control"):
        idx = sorted({where[g][0] for g in rule[name] if len(where.get(g, ())) == 1})
        sets[name] = np.array(idx, dtype=np.int64)
        coverage[name] = [len(idx), len(rule[name])]
    return sets, coverage


def call_cells(values, sets):
    """The frozen rule on a cells x genes matrix of counts: phase code per cell (0 G1, 1 S, 2 G2/M, 3 undecided),
    the S and G2/M scores, the total and the number of genes detected.

    The phase comes from blind_compare.cell_phases, the function used at the MIX-Seq reveal. The scores are
    computed here by the same formula for the threshold-free secondary analysis, and must reproduce that phase."""
    n_cells = values.shape[0]
    c, g = np.nonzero(values)
    v = values[c, g]
    phase, total = bc.cell_phases(g, c, v, n_cells, sets)
    with np.errstate(divide="ignore", invalid="ignore"):
        x = np.log1p(1e4 * values / values.sum(axis=1, keepdims=True))
    mean = {k: (x[:, i].sum(axis=1) / max(1, len(i))) for k, i in sets.items()}
    s, g2m = mean["S"] - mean["S_control"], mean["G2M"] - mean["G2M_control"]
    ok = total > 0
    mine = np.where((s < 0) & (g2m < 0), 0, np.where(s > g2m, 1, np.where(g2m > s, 2, 3)))
    if not np.array_equal(mine[ok], phase[ok]):
        raise SystemExit("the scores computed here do not reproduce blind_compare.cell_phases")
    return phase, s, g2m, total, (values > 0).sum(axis=1)


# --------------------------------------------------------------------------- matching and exclusions

EXCLUSIONS = OrderedDict(
    no_geo_record="in the count matrix but without a GEO sample record, or the reverse",
    bad_cell_id="cell id is not <well A1..P24>_<plate 355|356|357>",
    no_fluorescence="not in the authors' fluorescence file (they dropped cells without a recorded intensity)",
    not_gated="outside the authors' three gates (N/A or NotAssigned)",
    labels_disagree="the GEO sample record and the fluorescence file give different gates",
    no_counts="the cell's counts sum to zero, so the rule is undefined",
    few_genes=f"fewer than {MIN_GENES} genes detected (the authors' own cell filter)",
)


def match_cells(rna_cells, geo, fucci, genes_detected=None, total=None, min_genes=MIN_GENES):
    """Apply the frozen matching and exclusion rules, in order. Returns {cell: reporter gate} for the cells kept,
    the count of each exclusion, and the exclusion of each dropped cell. A cell id matches only by exact equality."""
    if len(set(rna_cells)) != len(rna_cells):
        raise SystemExit("a cell id occurs twice in the count matrix")
    index = {c: i for i, c in enumerate(rna_cells)}
    kept, dropped = OrderedDict(), OrderedDict()
    for cell in sorted(set(rna_cells) | set(geo)):
        if cell not in index or cell not in geo:
            why = "no_geo_record"
        elif not CELL_ID.fullmatch(cell):
            why = "bad_cell_id"
        elif cell not in fucci:
            why = "no_fluorescence"
        elif fucci[cell] in NOT_GATED or geo[cell] in NOT_GATED:
            why = "labels_disagree" if (fucci[cell] in NOT_GATED) != (geo[cell] in NOT_GATED) else "not_gated"
        elif fucci[cell] != geo[cell]:
            why = "labels_disagree"
        elif fucci[cell] not in REPORTER:
            raise SystemExit(f"{cell}: unknown gate {fucci[cell]!r}")
        elif total is not None and not total[index[cell]] > 0:
            why = "no_counts"
        elif genes_detected is not None and genes_detected[index[cell]] < min_genes:
            why = "few_genes"
        else:
            kept[cell] = fucci[cell]
            continue
        dropped[cell] = why
    counts = OrderedDict((k, 0) for k in EXCLUSIONS)
    counts.update(Counter(dropped.values()))
    return kept, counts, dropped


# --------------------------------------------------------------------------- scoring

def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return [None, None]
    p = k / n
    d = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [round(max(0.0, mid - half), 4), round(min(1.0, mid + half), 4)]


def share(k, n):
    return OrderedDict(value=None if n == 0 else round(k / n, 4), count=int(k), of=int(n), ci95=wilson(k, n))


def auroc(score, positive):
    """Probability that a positive cell scores above a negative one; ties count half."""
    score, positive = np.asarray(score, dtype=float), np.asarray(positive, dtype=bool)
    n1, n0 = int(positive.sum()), int((~positive).sum())
    if n1 == 0 or n0 == 0:
        return None
    order = np.argsort(score, kind="mergesort")
    ranks = np.empty(len(score))
    s = score[order]
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2 + 1
        i = j + 1
    return round(float((ranks[positive].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)), 4)


def confusion(reporter, phase):
    """Rows: reporter gate. Columns: QHL phase. Counts."""
    table = OrderedDict((r, OrderedDict((q, 0) for q in QHL)) for r in REPORTER)
    for r, p in zip(reporter, phase):
        table[r][QHL[int(p)]] += 1
    return table


def summarize(reporter, phase):
    """Sensitivity, specificity and agreement of QHL's S/G2M call against the reporter's, on one set of cells."""
    rep = np.array([REPORTER_CYCLING[r] for r in reporter], dtype=bool)
    qhl = np.array([QHL_CYCLING[int(p)] for p in phase], dtype=bool)
    tp, fn = int((rep & qhl).sum()), int((rep & ~qhl).sum())
    tn, fp = int((~rep & ~qhl).sum()), int((~rep & qhl).sum())
    n = len(rep)
    sens, spec = share(tp, tp + fn), share(tn, tn + fp)
    out = OrderedDict(
        cells=n,
        sensitivity=sens, specificity=spec,
        agreement=share(tp + tn, n),
        balanced_accuracy=(None if sens["value"] is None or spec["value"] is None
                           else round((sens["value"] + spec["value"]) / 2, 4)),
        when_qhl_calls_s_g2m_reporter_agrees=share(tp, tp + fp),
        when_qhl_calls_g1_reporter_agrees=share(tn, tn + fn),
        qhl_s_g2m_fraction=None if n == 0 else round(float(qhl.mean()), 4),
        reporter_s_g2m_fraction=None if n == 0 else round(float(rep.mean()), 4),
        difference_pp=None if n == 0 else round(100 * float(qhl.mean() - rep.mean()), 2),
        confusion=confusion(reporter, phase))
    return out


def plate_rows(cells, reporter, phase, draws=DRAWS, seed=SEED):
    """Per plate: QHL's and the reporter's S/G2M fraction on the same cells and their difference in percentage
    points, with a 95% interval from a paired bootstrap over the plate's cells."""
    plate = np.array([c.split("_")[1] for c in cells])
    rep = np.array([REPORTER_CYCLING[r] for r in reporter], dtype=float)
    qhl = np.array([QHL_CYCLING[int(p)] for p in phase], dtype=float)
    rng = np.random.default_rng(seed)
    rows = []
    for p in sorted(set(plate)):
        m = plate == p
        n = int(m.sum())
        d = qhl[m] - rep[m]
        boot = d[rng.integers(0, n, size=(draws, n))].mean(axis=1)
        s = summarize([r for r, k in zip(reporter, m) if k], phase[m])
        rows.append(OrderedDict(
            plate=p, cells=n, qhl_s_g2m_fraction=round(float(qhl[m].mean()), 4),
            reporter_s_g2m_fraction=round(float(rep[m].mean()), 4),
            difference_pp=round(100 * float(d.mean()), 2),
            difference_ci95_pp=[round(100 * float(np.percentile(boot, 2.5)), 2),
                                round(100 * float(np.percentile(boot, 97.5)), 2)],
            sensitivity=s["sensitivity"], specificity=s["specificity"], confusion=s["confusion"]))
    return rows


def score_summary(reporter, s, g2m):
    """Threshold-free: does the larger of the two scores separate reporter S/G2M from reporter G1, and where do
    the scores sit in each gate? The rule's threshold is 0."""
    rep = np.array([REPORTER_CYCLING[r] for r in reporter], dtype=bool)
    top = np.maximum(s, g2m)
    q = lambda x: [round(float(v), 4) for v in np.percentile(x, [5, 25, 50, 75, 95])]  # noqa: E731
    by_gate = OrderedDict()
    for gate in REPORTER:
        m = np.array([r == gate for r in reporter])
        if m.any():
            by_gate[gate] = OrderedDict(cells=int(m.sum()), s_score_p5_p25_p50_p75_p95=q(s[m]),
                                        g2m_score_p5_p25_p50_p75_p95=q(g2m[m]),
                                        larger_score_p5_p25_p50_p75_p95=q(top[m]),
                                        share_with_larger_score_above_0=round(float((top[m] >= 0).mean()), 4))
    two = np.array([r != "S-ph" for r in reporter], dtype=bool)
    return OrderedDict(auroc_larger_score_reporter_s_g2m_vs_g1=auroc(top, rep),
                       auroc_larger_score_reporter_g2m_vs_g1=auroc(top[two], rep[two]),
                       scores_by_reporter_gate=by_gate)


def reading(primary, plates, scores, tolerance=TOLERANCE_PP):
    """The reading guide of the plan, applied mechanically."""
    sens, spec = primary["sensitivity"]["value"], primary["specificity"]["value"]
    within = all(abs(r["difference_pp"]) <= tolerance for r in plates)
    auc = scores["auroc_larger_score_reporter_s_g2m_vs_g1"]
    if sens >= 0.80 and spec >= 0.80 and within:
        label = "rule_agrees_with_reporter_here"
    elif auc is not None and auc >= 0.90:
        label = "scores_separate_but_the_threshold_misplaces_cells"
    elif auc is not None and auc < 0.80:
        label = "scores_do_not_track_the_reporter_here"
    else:
        label = "partial"
    return OrderedDict(label=label, sensitivity_at_least_0_80=bool(sens >= 0.80),
                       specificity_at_least_0_80=bool(spec >= 0.80),
                       every_plate_within_tolerance=bool(within), auroc=auc)


def evaluate(cells, reporter, phase, s, g2m):
    out = OrderedDict(all_plates=summarize(reporter, phase))
    out["by_plate"] = plate_rows(cells, reporter, phase)
    out["scores"] = score_summary(reporter, s, g2m)
    return out


# --------------------------------------------------------------------------- commands

PLAN_TEXT = OrderedDict(
    question="When QHL's frozen RNA rule calls a cell S or G2/M, how often does an independent fluorescent "
             "reporter of the same cell agree?",
    data=OrderedDict(
        series=SERIES, pubmed_id="33627808",
        cells="1,152 U-2 OS FUCCI cells, index sorted by FACS into three 384-well plates (355, 356, 357), "
              "SMART-seq2, RSEM expected counts on GRCh38.98 Ensembl gene ids",
        reporter="FUCCI: mKO2-hCdt1 (red, G1) and mAG-hGeminin (green, S/G2/M). The authors recorded each "
                 "cell's fluorescence at the sort and gated it into G1, S-ph (both colours, the G1/S transition) "
                 "and G2M (green only)",
        labels="the authors' gate per well and plate: phase_by_facs_gating in GSE146773_fucci_coords.csv.gz, "
               "which also holds the recorded intensities, cross-checked against the 'cell cycle phase' "
               "characteristic of each GEO sample record",
        not_reachable="the three index-sort export files the gates were made from are published only in the "
                      "authors' input archive on Google Drive, which this environment cannot reach; the GEO "
                      "files carry the same per-cell gate and the intensities",
        sort_design="cells were sorted by gate, so a plate's reporter fraction reflects the sort, not the "
                    "culture; the plate comparison is between two measurements of the same cells"),
    read_before_the_freeze=[
        "the GEO series and sample records (titles and the cell cycle phase characteristic)",
        "the fluorescence file (labels; the two label sources were compared with each other, labels only)",
        "the header and the first column of the count and TPM files (gene ids and cell ids)",
        "the authors' data-preparation code (their cell filter)",
        "no expression value; no QHL score or call was computed for any GSE146773 cell",
    ],
    cell_id_matching=OrderedDict(
        cell_id="<well>_<plate>: well A1 to P24 without zero padding, plate 355, 356 or 357",
        rna="first column of GSE146773_Counts.csv.gz",
        geo="the GEO sample title 'Single U2OS cell <cell id>'",
        fluorescence="column 'cell' of GSE146773_fucci_coords.csv.gz",
        rule="exact string equality after trimming white space; no fuzzy or positional matching; a cell id "
             "that occurs twice in any source stops the run"),
    exclusions=OrderedDict(order="applied in this order; each cell is counted under the first that applies",
                           rules=EXCLUSIONS),
    phase_mapping=OrderedDict(
        reporter={"G1": "not S/G2M", "S-ph": "S/G2M", "G2M": "S/G2M"},
        qhl={"G1": "not S/G2M", "S": "S/G2M", "G2M": "S/G2M",
             "Undecided": "not S/G2M, as in the frozen rule (it stays in the denominator)"},
        note="FUCCI's green-only gate spans S, G2 and M, and its two-colour gate is the G1/S transition, so the "
             "three-class table is descriptive: QHL 'S' in a reporter 'G2M' cell is not necessarily an error. "
             "The registered comparison is the two-class one."),
    rna_rule=OrderedDict(
        rule="tahoe-cell-state-1, unchanged: per cell x = ln(1 + 10,000 x count / total); S and G2/M scores = "
             "mean x over the signature genes minus mean x over the frozen control genes; G1 when both are "
             "below 0, else the larger; computed by blind_compare.cell_phases, the function used at the "
             "MIX-Seq reveal",
        genes="the rule's Tahoe-100M tokens mapped to Ensembl gene ids through Tahoe-100M's own gene table "
              "(rule-genes.json); a gene is used when it has exactly one column in the count file",
        input="RSEM expected counts of GSE146773_Counts.csv.gz; total = the sum over all its gene columns "
              "(ERCC spike-ins are in a separate file and are not read)",
        caveat="SMART-seq2 reads cover the whole transcript, so counts grow with gene length; Tahoe-100M and "
               "MIX-Seq count one end. The rule is applied unchanged all the same, and TPM is a labelled "
               "sensitivity analysis"),
    primary=[
        "cells matched and cells excluded, by reason",
        "sensitivity = share of reporter S/G2M cells that QHL calls S or G2M; specificity = share of reporter "
        "G1 cells that QHL does not; Wilson 95% intervals",
        "how often the reporter agrees when QHL calls S/G2M, and when it calls G1",
        "per plate: QHL's S/G2M fraction, the reporter's fraction on the same cells and the difference in "
        f"percentage points, with a 95% interval from a paired bootstrap over the plate's cells ({DRAWS} draws, "
        f"seed {SEED})",
        "the confusion matrix: reporter gate (G1, S-ph, G2M) by QHL phase (G1, S, G2M, Undecided), overall and "
        "per plate",
    ],
    secondary=OrderedDict(
        tpm="the same on GSE146773_Tpms.csv.gz in place of counts (length-corrected)",
        no_gene_filter=f"the same without the {MIN_GENES}-gene filter",
        without_s_ph="the same on reporter G1 and G2M cells only (the two-colour transition gate left out)",
        scores="threshold-free: AUROC of the larger of the two scores for reporter S/G2M against G1, and the "
               "score quantiles in each gate"),
    reading_guide=OrderedDict(
        set="before any call was compared with a label",
        rule_agrees_with_reporter_here=f"sensitivity and specificity both at least 0.80 and every plate's "
                                       f"fraction within {TOLERANCE_PP:g} pp of the reporter's",
        scores_separate_but_the_threshold_misplaces_cells="not the above, and the AUROC is at least 0.90: the "
                                                          "genes carry the signal but the fixed cut at 0 does "
                                                          "not sit where the reporter's does",
        scores_do_not_track_the_reporter_here="AUROC below 0.80",
        partial="anything else",
        limits="one cell line, one platform that is neither Tahoe-100M's nor MIX-Seq's, sorted cells. It can "
               "show whether the rule tracks a reporter in U-2 OS; it cannot show that the rule's fraction is "
               "comparable across cell lines or platforms"),
    exploratory_shared_lines=OrderedDict(
        label="EXPLORATORY. MIX-Seq outcomes are open (blind-reveal-1), and the pooled vehicle fractions of "
              "both studies were already seen. Nothing here is a registered test",
        question="Is the Tahoe-100M to MIX-Seq difference in vehicle cycling fraction still there within the "
                 "same cell lines?",
        tahoe="each line's vehicle cycling fraction in tahoe-cell-state-1's frozen checkpoint",
        mixseq=f"each line's cycling fraction in each MIX-Seq DMSO arm where it has at least {MIN_CELLS} "
               "QC-passing cells (same frozen rule, same lock-checked opener); a line's value is the mean of "
               "its experiments",
        shared="lines with the same DepMap model id in both",
        weighting="each shared line counts once",
        reported="per line: both fractions and the difference in pp; the mean and median difference with a "
                 "bootstrap interval over lines; the rank correlation across lines; the lines whose absolute "
                 f"difference is at least {LARGE_PP:g} pp"),
)


def command_register(args):
    if PLAN.exists():
        raise SystemExit(f"{PLAN} exists: the plan is not rewritten")
    paths = fetch()
    geo, fucci = read_geo_labels(paths["samples"]), read_fucci(paths["fucci"])
    genes, cells = read_ids(paths["counts"])
    tpm_genes, tpm_cells = read_ids(paths["tpm"])
    if (tpm_genes, tpm_cells) != (genes, cells):
        raise SystemExit("the TPM file has other genes or cells than the count file")
    rule = rule_genes()
    _, coverage = gene_sets(genes, rule)
    kept, counts, _ = match_cells(cells, geo, fucci)
    write_json(GENES, OrderedDict(
        format="qhl-reporter-check-rule-genes/1", study=STUDY,
        source="tahoe-cell-state-1 signature and control tokens, mapped to Ensembl gene ids by Tahoe-100M "
               "gene_metadata.parquet", sets=rule))
    plan = OrderedDict(format="qhl-reporter-check-plan/1", study=STUDY, registered_utc=utc_now(), branch=BRANCH,
                       status="registered before any GSE146773 expression value was read")
    plan.update(PLAN_TEXT)
    plan["inputs"] = OrderedDict(
        (k, OrderedDict(file=name, url=url, sha256=bc.sha256_file(GEO / name), bytes=(GEO / name).stat().st_size))
        for k, (name, url) in SOURCES.items())
    plan["inputs"]["samples"]["note"] = ("GEO renders this text on request, so its bytes may change; the labels "
                                         "taken from it are fixed by geo_labels_sha256")
    plan["known_before_expression"] = OrderedDict(
        cells_in_count_file=len(cells), genes_in_count_file=len(genes), geo_sample_records=len(geo),
        cells_in_fluorescence_file=len(fucci), geo_labels_sha256=labels_digest(geo),
        fluorescence_labels_sha256=labels_digest(fucci),
        rule_gene_coverage_in_count_file=coverage,
        reporter_gates_by_plate={p: dict(Counter(v for c, v in sorted(kept.items()) if c.endswith("_" + p)))
                                 for p in PLATE_IDS},
        cells_with_a_gate_before_rna_exclusions=len(kept),
        exclusions_knowable_from_labels={k: v for k, v in counts.items() if k not in ("no_counts", "few_genes")})
    plan["rule_genes_sha256"] = bc.sha256_file(GENES)
    write_json(PLAN, plan)
    print(json.dumps(plan["known_before_expression"], indent=1))


def scorer_digests():
    return OrderedDict((f, bc.sha256_file(ROOT / f)) for f in SCORER_FILES)


def command_freeze(args):
    if FREEZE.exists():
        raise SystemExit(f"{FREEZE} exists: the freeze is not rewritten")
    if RESULT.exists():
        raise SystemExit("a result exists")
    plan = read_json(PLAN)
    if plan["rule_genes_sha256"] != bc.sha256_file(GENES):
        raise SystemExit("rule-genes.json changed after registration")
    for k, rec in plan["inputs"].items():
        if k != "samples" and bc.sha256_file(GEO / rec["file"]) != rec["sha256"]:
            raise SystemExit(f"{rec['file']} differs from the registered file")
    write_json(FREEZE, OrderedDict(
        format="qhl-reporter-check-freeze/1", study=STUDY, frozen_utc=utc_now(),
        outcomes="no GSE146773 expression value has been read; no call has been compared with a label",
        plan_sha256=bc.sha256_file(PLAN), rule_genes_sha256=bc.sha256_file(GENES),
        inputs_sha256={k: rec["sha256"] for k, rec in plan["inputs"].items() if k != "samples"},
        geo_labels_sha256=plan["known_before_expression"]["geo_labels_sha256"],
        fluorescence_labels_sha256=plan["known_before_expression"]["fluorescence_labels_sha256"],
        scoring_code_sha256=scorer_digests()))
    print(FREEZE.read_text())
    print("commit and push plan.json, rule-genes.json, freeze.json and the code, then run")


def verify_freeze():
    freeze, plan = read_json(FREEZE), read_json(PLAN)
    if freeze["plan_sha256"] != bc.sha256_file(PLAN) or freeze["rule_genes_sha256"] != bc.sha256_file(GENES):
        raise SystemExit("the plan or the rule genes changed after the freeze")
    changed = [f for f, h in freeze["scoring_code_sha256"].items() if bc.sha256_file(ROOT / f) != h]
    if changed:
        raise SystemExit(f"scoring code changed after the freeze: {changed}")
    paths = {k: GEO / name for k, (name, _) in SOURCES.items()}
    for k, h in freeze["inputs_sha256"].items():
        if bc.sha256_file(paths[k]) != h:
            raise SystemExit(f"{paths[k].name} differs from the frozen file")
    geo, fucci = read_geo_labels(paths["samples"]), read_fucci(paths["fucci"])
    if labels_digest(geo) != freeze["geo_labels_sha256"] or labels_digest(fucci) != freeze["fluorescence_labels_sha256"]:
        raise SystemExit("the labels differ from the frozen labels")
    return freeze, plan, paths, geo, fucci


def analyse(path, rule, geo, fucci, min_genes=MIN_GENES, only=None):
    """One full pass on an expression file: calls, matching, exclusions and scores."""
    genes, cells, values = read_matrix(path)
    sets, coverage = gene_sets(genes, rule)
    phase, s, g2m, total, detected = call_cells(values, sets)
    kept, counts, dropped = match_cells(cells, geo, fucci, detected, total, min_genes)
    if only is not None:
        kept = OrderedDict((c, r) for c, r in kept.items() if r in only)
    index = {c: i for i, c in enumerate(cells)}
    ids = list(kept)
    i = np.array([index[c] for c in ids], dtype=np.int64)
    reporter = [kept[c] for c in ids]
    out = OrderedDict(cells_in_file=len(cells), matched=len(ids), excluded=int(sum(counts.values())),
                      exclusions=counts, rule_gene_coverage=coverage)
    out.update(evaluate(ids, reporter, phase[i], s[i], g2m[i]))
    per_cell = [OrderedDict(cell=c, plate=c.split("_")[1], reporter=kept[c], qhl=QHL[int(phase[index[c]])],
                            s_score=round(float(s[index[c]]), 5), g2m_score=round(float(g2m[index[c]]), 5),
                            genes_detected=int(detected[index[c]])) for c in ids]
    return out, per_cell, dropped


def command_run(args):
    if RESULT.exists():
        raise SystemExit(f"{RESULT} exists: the comparison was made once")
    freeze, plan, paths, geo, fucci = verify_freeze()
    if not committed_and_pushed([PLAN, GENES, FREEZE] + [ROOT / f for f in SCORER_FILES]):
        raise SystemExit("the plan, the rule genes, the freeze and the scoring code must be committed and pushed "
                         "before any call is compared with a label")
    rule = read_json(GENES)["sets"]
    primary, per_cell, dropped = analyse(paths["counts"], rule, geo, fucci)
    res = OrderedDict(format="qhl-reporter-check-result/1", study=STUDY, made_utc=utc_now(),
                      freeze_sha256=bc.sha256_file(FREEZE), series=SERIES)
    res["primary"] = primary
    res["reading"] = reading(primary["all_plates"], primary["by_plate"], primary["scores"])
    res["secondary"] = OrderedDict(
        tpm=analyse(paths["tpm"], rule, geo, fucci)[0],
        no_gene_filter=analyse(paths["counts"], rule, geo, fucci, min_genes=0)[0],
        without_s_ph=analyse(paths["counts"], rule, geo, fucci, only=("G1", "G2M"))[0])
    for k in res["secondary"]:
        res["secondary"][k]["label"] = "secondary, registered; not the primary"
    LOCAL.mkdir(parents=True, exist_ok=True)
    with CALLS.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(per_cell[0]))
        w.writeheader()
        w.writerows(per_cell)
    with PLATES.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["plate", "cells", "qhl_s_g2m_fraction", "reporter_s_g2m_fraction", "difference_pp",
                    "difference_ci95_low_pp", "difference_ci95_high_pp", "sensitivity", "specificity"]
                   + [f"reporter_{r}_qhl_{q}" for r in REPORTER for q in QHL])
        for r in primary["by_plate"]:
            w.writerow([r["plate"], r["cells"], r["qhl_s_g2m_fraction"], r["reporter_s_g2m_fraction"],
                        r["difference_pp"], *r["difference_ci95_pp"], r["sensitivity"]["value"],
                        r["specificity"]["value"]] + [r["confusion"][a][b] for a in REPORTER for b in QHL])
    write_json(RESULT, res)
    print(json.dumps(OrderedDict(matched=primary["matched"], excluded=primary["exclusions"],
                                 all_plates=primary["all_plates"], reading=res["reading"]), indent=1))


# --------------------------------------------------------------------------- exploratory: shared cell lines

def spearman(a, b):
    def rank(x):
        x = np.asarray(x, dtype=float)
        order = np.argsort(x, kind="mergesort")
        r = np.empty(len(x))
        i = 0
        while i < len(x):
            j = i
            while j + 1 < len(x) and x[order[j + 1]] == x[order[i]]:
                j += 1
            r[order[i:j + 1]] = (i + j) / 2 + 1
            i = j + 1
        return r
    if len(a) < 3:
        return None
    ra, rb = rank(a), rank(b)
    if ra.std() == 0 or rb.std() == 0:
        return None
    return round(float(np.corrcoef(ra, rb)[0, 1]), 4)


def shared_lines(tahoe, mixseq, names=None, large=LARGE_PP, draws=DRAWS, seed=SEED):
    """``tahoe``: {DepMap id: vehicle cycling fraction}. ``mixseq``: {DepMap id: {experiment: (cycling, cells)}}.
    Each shared line counts once; its MIX-Seq value is the mean of its experiments' fractions."""
    rows = []
    for ach in sorted(set(tahoe) & set(mixseq)):
        arms = mixseq[ach]
        fr = {e: k / n for e, (k, n) in sorted(arms.items())}
        m = float(np.mean(list(fr.values())))
        se = math.sqrt(sum(p * (1 - p) / arms[e][1] for e, p in fr.items())) / len(fr)
        d = 100 * (m - tahoe[ach])
        rows.append(OrderedDict(
            depmap_model=ach, name=(names or {}).get(ach), tahoe_vehicle_fraction=round(tahoe[ach], 4),
            mixseq_vehicle_fraction=round(m, 4), difference_pp=round(d, 2),
            mixseq_counting_se_pp=round(100 * se, 2),
            mixseq_experiments={e: OrderedDict(cells=arms[e][1], fraction=round(p, 4)) for e, p in fr.items()},
            large=bool(abs(d) >= large)))
    out = OrderedDict(shared_lines=len(rows), tahoe_lines=len(tahoe), mixseq_lines=len(mixseq))
    if rows:
        d = np.array([r["difference_pp"] for r in rows])
        rng = np.random.default_rng(seed)
        boot = d[rng.integers(0, len(d), size=(draws, len(d)))]
        out.update(
            mean_tahoe_fraction=round(float(np.mean([r["tahoe_vehicle_fraction"] for r in rows])), 4),
            mean_mixseq_fraction=round(float(np.mean([r["mixseq_vehicle_fraction"] for r in rows])), 4),
            mean_difference_pp=OrderedDict(
                value=round(float(d.mean()), 2),
                ci95=[round(float(np.percentile(boot.mean(axis=1), q)), 2) for q in (2.5, 97.5)]),
            median_difference_pp=round(float(np.median(d)), 2),
            lines_higher_in_mixseq=int((d > 0).sum()),
            lines_with_a_large_difference=int(sum(r["large"] for r in rows)),
            large_means=f"absolute difference of at least {large:g} pp",
            rank_correlation_across_lines=spearman([r["tahoe_vehicle_fraction"] for r in rows],
                                                   [r["mixseq_vehicle_fraction"] for r in rows]))
    out["lines"] = sorted(rows, key=lambda r: -abs(r["difference_pp"]))
    return out


def command_shared_lines(args):
    import blind_mixseq as mx
    import blind_reveal as br
    import cycle_response as cr
    if SHARED.exists():
        raise SystemExit(f"{SHARED} exists")
    if not PLAN.exists() or not committed_and_pushed([PLAN]):
        raise SystemExit("the plan (which describes this exploratory analysis) must be committed and pushed first")
    if not br.RESULT["cycling"].exists():
        raise SystemExit("MIX-Seq is not open: blind-reveal-1 has no result")
    br.verify_lock()
    table = cr.line_table()
    ck = read_json(ROOT / "experiments" / "tahoe-cell-state-1" / "frozen-checkpoint.json")
    tahoe, names = {}, {}
    for r in ck["cell_lines"]:
        rec = table.get(r["cell_line"])
        if rec and rec["depmap_model"]:
            tahoe[rec["depmap_model"]] = float(r["baseline_cycling_fraction"])
            names[rec["depmap_model"]] = rec["name"]
    mixseq = defaultdict(dict)
    for experiment, archive in sorted({(e, v) for e, _, _, v in mx.ARMS}):
        barcodes, gene_rows, data = mx.open_matrix(bc.MIXSEQ, archive, br.LOCK)
        cells = [(b, a) for b, _, a in mx.arm_cells(bc.MIXSEQ, experiment, archive, False)]
        arm, _ = br.arm_measure(barcodes, [r[1] for r in gene_rows], data, cells, None)
        for ach, v in arm.items():
            if v["cells"] >= MIN_CELLS:
                mixseq[ach][experiment] = (v["cycling"], v["cells"])
        print(f"vehicle arm of experiment {experiment}: {len(arm)} lines")
    out = OrderedDict(format="qhl-reporter-check-shared-lines/1", study=STUDY, made_utc=utc_now(),
                      label=PLAN_TEXT["exploratory_shared_lines"]["label"],
                      plan_sha256=bc.sha256_file(PLAN),
                      tahoe_lines_without_a_depmap_id=len(ck["cell_lines"]) - len(tahoe))
    out.update(shared_lines(tahoe, dict(mixseq), names))
    write_json(SHARED, out)
    print(json.dumps({k: v for k, v in out.items() if k != "lines"}, indent=1))
    for r in out["lines"]:
        print(f"  {r['name'] or r['depmap_model']:<14} Tahoe {r['tahoe_vehicle_fraction']:.3f}  "
              f"MIX-Seq {r['mixseq_vehicle_fraction']:.3f}  {r['difference_pp']:+.1f} pp")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    for name, fn in (("register", command_register), ("freeze", command_freeze), ("run", command_run),
                     ("shared-lines", command_shared_lines)):
        sub.add_parser(name).set_defaults(fn=fn)
    args = p.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
