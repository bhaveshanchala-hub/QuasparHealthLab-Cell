#!/usr/bin/env python3
"""Cell-state prediction task 1 on Tahoe-100M: the change in the cycling fraction after a known drug and dose.

Plan, committed before any outcome: experiments/tahoe-cell-state-1/plan.json.

    python src/cell_state.py select      # metadata only: the planned wells, plates, treatments and QC counts
    python src/cell_state.py reference   # stream the vehicle wells; fix the control genes of the signature
    python src/cell_state.py stream      # stream every selected well; per-cell S, G2/M scores and phase
    python src/cell_state.py run         # aggregate, hold out plates, score M0/M1/M2, scale and controls
    python src/cell_state.py example     # stream only the example's wells and reproduce its numbers
    python src/cell_state.py rehearse    # the whole analysis on synthetic counts; needs no data

Every number is an RNA-derived state estimate: a profile is "cycling" when
the Tirosh et al. (2016) S-phase or G2/M signature, scored as Seurat does,
says so. Prediction inputs are pre-treatment only: the drug, the dose, the
line's composition in vehicle wells of other plates, and other lines'
measured changes on other plates. Post-treatment expression stays on the
outcome side.

Per-cell scores, per-condition counts and held-out predictions stay in
.data-cache/tahoe-cell-state-1. Only aggregates, the control gene list, the
example's numbers and the frozen checkpoint are written to the repository.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import subprocess
import sys
import threading
import time
from collections import Counter, OrderedDict, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import tahoe_release as tr  # noqa: E402

EXP_DIR = ROOT / "experiments" / "tahoe-cell-state-1"
PLAN_PATH = EXP_DIR / "plan.json"
ADDENDUM_PATH = EXP_DIR / "addendum-1.json"
RESULT_PATH = EXP_DIR / "result.json"
RESULT_MD = EXP_DIR / "result.md"
CONTROLS_PATH = EXP_DIR / "control-genes.json"
EXAMPLE_PATH = EXP_DIR / "example.json"
CHECKPOINT_PATH = EXP_DIR / "frozen-checkpoint.json"
LOCAL_DIR = ROOT / ".data-cache" / "tahoe-cell-state-1"
CELLS_DIR = LOCAL_DIR / "cells"
REF_DIR = LOCAL_DIR / "vehicle-reference"
CONDITIONS_PATH = LOCAL_DIR / "conditions.json.gz"
PREDICTIONS_PATH = LOCAL_DIR / "predictions.json.gz"
EXAMPLE_LOCAL = LOCAL_DIR / "example-cells"

PLAN_FORMAT = "qhl-cell-state-plan/1"
RESULT_FORMAT = "qhl-cell-state-result/1"
CHECKPOINT_FORMAT = "qhl-cell-state-checkpoint/1"
PHASES = ("G1", "S", "G2M", "Undecided")
MARKER_TOKEN = 1
NBIN, CTRL, SEED = 24, 43, 20261204
MIN_CELLS, MIN_TRAIN = 100, 5
KS = (10, 25, 50, 100, 200, 400, None)
NS = (2, 4, 8, 16, 32, None)
SCALE_SEEDS = 5
PERMUTATIONS = 20
HIST_EDGES = np.round(np.linspace(-0.6, 1.4, 41), 3)
MODELS = ("M0_no_change", "M1_drug_dose", "M2_drug_dose_composition", "M2b_slope")
PRIMARY, COMPARATOR, NULL = "M2_drug_dose_composition", "M1_drug_dose", "M0_no_change"
EXAMPLE = {"drug": "Abemaciclib", "dose_uM": 0.05, "cell_line": "CVCL_0023", "cell_name": "A549",
           "wells": {"plate1": "smp_1499", "plate13": "smp_2647"}}


def utc_now():
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def load_plan(path=PLAN_PATH):
    plan = json.loads(Path(path).read_text(encoding="utf-8"))
    if plan.get("format") != PLAN_FORMAT:
        raise ValueError(f"{path}: not a {PLAN_FORMAT} plan")
    return plan


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def git_head():
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception:
        return None


# --------------------------------------------------------------------------- selection

def select_wells(samples):
    """The planned selection from sample metadata: returns {sample: group} (A, B or vehicle)."""
    on13 = {(s["drug"], s["dose_uM"]) for s in samples.values() if s["plate"] == "plate13"}
    chosen = {}
    for name, s in samples.items():
        if s["vehicle"]:
            continue
        if s["plate"] in ("plate6", "plate14"):
            chosen[name] = "A"
        elif s["plate"] == "plate13" or (s["drug"], s["dose_uM"]) in on13:
            chosen[name] = "B"
    plates = {samples[n]["plate"] for n in chosen}
    for name, s in samples.items():
        if s["vehicle"] and s["plate"] in plates:
            chosen[name] = "vehicle"
    return chosen


def selection_summary(samples, chosen, qc=None):
    treated = [n for n, g in chosen.items() if g != "vehicle"]
    treatments = Counter((samples[n]["drug"], samples[n]["dose_uM"]) for n in treated)
    plates_per = defaultdict(set)
    for n in treated:
        plates_per[(samples[n]["drug"], samples[n]["dose_uM"])].add(samples[n]["plate"])
    out = OrderedDict(
        wells=len(chosen), treated_wells=len(treated), vehicle_wells=len(chosen) - len(treated),
        plates=len({samples[n]["plate"] for n in chosen}), treatments=len(treatments),
        drugs=len({d for d, _ in treatments}), doses_uM=sorted({c for _, c in treatments}),
        treatments_on_two_or_more_selected_wells=sum(1 for v in treatments.values() if v >= 2),
        treatments_on_two_or_more_plates=sum(1 for v in plates_per.values() if len(v) >= 2),
        wells_by_group=dict(Counter(chosen.values())))
    if qc is not None:
        out["qc_passing_profiles"] = sum(sum(qc.get(n, {}).values()) for n in chosen)
    return out


# --------------------------------------------------------------------------- signature and scoring

def gene_tokens():
    import pyarrow.parquet as pq
    rows = pq.read_table(tr.META_DIR / "gene_metadata.parquet").to_pylist()
    by_symbol = defaultdict(list)
    for r in rows:
        by_symbol[r["gene_symbol"]].append(int(r["token_id"]))
    universe = np.array(sorted(int(r["token_id"]) for r in rows), dtype=np.int64)
    return by_symbol, universe


def signature_tokens(plan, by_symbol):
    out = {}
    for key, name in (("s_genes", "S"), ("g2m_genes", "G2M")):
        tokens = []
        for gene in plan["state"]["signature"][key]:
            hits = by_symbol.get(gene, [])
            if len(hits) != 1:
                raise ValueError(f"signature gene {gene}: {len(hits)} tokens")
            tokens.append(hits[0])
        out[name] = tokens
    return out


def control_genes(mean_x, universe, signature, seed=SEED, nbin=NBIN, ctrl=CTRL):
    """Seurat AddModuleScore control genes: equal-size expression bins over the universe, ctrl draws per gene."""
    avg = mean_x[universe]
    order = np.lexsort((universe, avg))                 # by mean, ties by token id
    bins = np.empty(len(universe), dtype=np.int64)
    bins[order] = (np.arange(len(universe)) * nbin) // len(universe)
    bin_of = dict(zip(universe.tolist(), bins.tolist()))
    members = defaultdict(list)
    for tok, b in zip(universe[order].tolist(), bins[order].tolist()):
        members[b].append(tok)
    rng = np.random.default_rng(seed)
    out = {}
    for name in ("S", "G2M"):
        drawn = []
        for tok in signature[name]:
            pool = np.array(members[bin_of[tok]], dtype=np.int64)
            drawn.extend(rng.choice(pool, size=min(ctrl, len(pool)), replace=False).tolist())
        out[name] = sorted(set(drawn))
    return out, {"bins": nbin, "per_gene": ctrl, "seed": seed}


class Scorer:
    """Per-cell Seurat-style S and G2/M scores and phase from a row group's sparse raw counts."""

    def __init__(self, signature, controls, vocab=70000):
        self.sets = []
        for tokens in (signature["S"], controls["S"], signature["G2M"], controls["G2M"]):
            look = np.zeros(vocab, dtype=bool)
            look[np.asarray(tokens, dtype=np.int64)] = True
            self.sets.append((look, len(tokens)))

    @staticmethod
    def flatten(genes, expressions):
        import pyarrow.compute as pc
        lengths = pc.list_value_length(genes).to_numpy(zero_copy_only=False).astype(np.int64)
        tokens = pc.list_flatten(genes).to_numpy(zero_copy_only=False)
        counts = pc.list_flatten(expressions).to_numpy(zero_copy_only=False).astype(np.float64)
        n = len(lengths)
        starts = np.cumsum(lengths) - lengths
        if n and (np.any(lengths < 1) or np.any(tokens[starts] != MARKER_TOKEN)):
            raise ValueError("a row does not start with the marker token")
        row = np.repeat(np.arange(n, dtype=np.int32), lengths)
        keep = np.ones(len(tokens), dtype=bool)
        keep[starts] = False
        return n, row[keep], tokens[keep], counts[keep], lengths - 1

    @staticmethod
    def normalized(n, row, counts):
        total = np.bincount(row, weights=counts, minlength=n)
        x = np.log1p(1e4 * counts / total[row])
        return total, x

    def score(self, genes, expressions):
        n, row, tokens, counts, n_genes = self.flatten(genes, expressions)
        total, x = self.normalized(n, row, counts)
        means = []
        for look, size in self.sets:
            m = look[tokens]
            means.append(np.bincount(row[m], weights=x[m], minlength=n) / size)
        s = means[0] - means[1]
        g2m = means[2] - means[3]
        phase = np.where((s < 0) & (g2m < 0), 0, np.where(s > g2m, 1, np.where(g2m > s, 2, 3))).astype(np.int8)
        return {"n_genes": n_genes.astype(np.int32), "total": total.astype(np.int32),
                "s_score": s.astype(np.float32), "g2m_score": g2m.astype(np.float32), "phase": phase}


BARCODE_PATTERN = r"^\d\d_\d\d\d_\d\d\d-lib_\d{3,4}$"


def barcode_codes(barcodes):
    """'NN_NNN_NNN-lib_LLLL' or '...-lib_LLL' -> int64, reversible; refuses any other format.

    The release writes the sublibrary with four digits on some plates and three on others; the code keeps
    the width, so 'lib_123' and 'lib_0123' stay distinct identifiers."""
    import pyarrow as pa
    import pyarrow.compute as pc
    if len(barcodes) and not pc.all(pc.match_substring_regex(barcodes, BARCODE_PATTERN)).as_py():
        raise ValueError("unexpected cell barcode format")
    rounds = pc.cast(pc.replace_substring(pc.utf8_slice_codeunits(barcodes, 0, 10), "_", ""), pa.int64())
    lib_text = pc.utf8_slice_codeunits(barcodes, 15)
    lib = pc.cast(lib_text, pa.int64()).to_numpy(zero_copy_only=False)
    three = (pc.utf8_length(lib_text).to_numpy(zero_copy_only=False) == 3).astype(np.int64)
    return rounds.to_numpy(zero_copy_only=False).astype(np.int64) * 100000 + three * 10000 + lib


def barcode_text(code):
    code = int(code)
    field, code = code % 100000, code // 100000
    lib = field % 10000
    c, code = code % 1000, code // 1000
    b, a = code % 1000, code // 1000
    return f"{a:02d}_{b:03d}_{c:03d}-lib_" + (f"{lib:03d}" if field >= 10000 else f"{lib:04d}")


# --------------------------------------------------------------------------- streaming

def _rss_gb():
    try:
        return int(Path("/proc/self/statm").read_text().split()[1]) * os.sysconf("SC_PAGE_SIZE") / 1e9
    except (OSError, ValueError):
        return float("nan")


def _batches(groups, size=6):
    for i in range(0, len(groups), size):
        yield groups[i:i + size]


def stream_files(reads, footers, wanted, handle, http=None, workers=6, log=print, done=None, per_batch=None,
                 batch_size=6):
    """Fetch the planned row groups of each file, keep rows of wanted wells, pass them to handle(path, table).

    With ``per_batch``, each batch of row groups is reduced as soon as it is decoded (for example to per-cell
    scores), so a file's full expression never sits in memory at once; handle then receives the reduced
    tables, concatenated."""
    import pyarrow as pa
    import pyarrow.compute as pc
    http = http or tr.Http()
    wanted_arr = pa.array(sorted(wanted))
    todo = [p for p in sorted(reads) if not (done and done(p))]
    lock = threading.Lock()
    progress = {"files": 0, "rows": 0, "t0": time.time()}

    def one(path):
        rows = 0
        parts = []
        for batch in _batches(reads[path], batch_size):
            table = tr.read_groups(http, path, footers[path], batch)
            table = table.filter(pc.is_in(table.column("sample"), value_set=wanted_arr))
            if table.num_rows:
                rows += table.num_rows
                parts.append(per_batch(table) if per_batch else table)
            del table
        handle(path, pa.concat_tables(parts) if parts else None)
        with lock:
            progress["files"] += 1
            progress["rows"] += rows
            if progress["files"] % 50 == 0 or progress["files"] == len(todo):
                el = time.time() - progress["t0"]
                log(f"  {progress['files']}/{len(todo)} files, {progress['rows']:,} rows, "
                    f"{http.bytes / 1e9:.1f} GB in {el / 60:.1f} min, rss {_rss_gb():.1f} GB")
        return rows

    pool = ThreadPoolExecutor(workers)
    try:
        futures = [pool.submit(one, p) for p in todo]
        for f in as_completed(futures):
            error = f.exception()
            if error is not None:              # stop at the first failure; queued files are not read
                raise error
    finally:
        pool.shutdown(wait=True, cancel_futures=True)
    return progress


def _prepare(plan, log=print):
    samples = tr.sample_table()
    chosen = select_wells(samples)
    shards = tr.list_shards()
    footers = tr.read_footers(shards, log=log)
    return samples, chosen, footers


def command_select(args):
    plan = load_plan()
    tr.fetch_metadata()                  # pinned revision, sha256-checked; files already present are only checked
    samples = tr.sample_table()
    chosen = select_wells(samples)
    qc = tr.qc_counts()
    summary = selection_summary(samples, chosen, qc["by_sample_cell_line"])
    expected = plan["selection"]["expected_from_metadata"]
    mismatch = {k: (summary.get(k), v) for k, v in expected.items() if summary.get(k) != v}
    print(json.dumps({"summary": summary, "matches_plan": not mismatch, "mismatch": mismatch}, indent=1))
    return 0 if not mismatch else 1


def command_reference(args):
    """Pass 1: mean normalized expression of every gene over every selected vehicle profile."""
    import pyarrow.parquet as pq  # noqa: F401
    plan = load_plan()
    samples, chosen, footers = _prepare(plan)
    vehicle = {n for n, g in chosen.items() if g == "vehicle"}
    reads = tr.plan_reads(footers, vehicle)
    REF_DIR.mkdir(parents=True, exist_ok=True)
    print(f"vehicle wells {len(vehicle)}; files {len(reads)}; row groups {sum(map(len, reads.values()))}")

    def handle(path, table):
        name = REF_DIR / (Path(path).stem + ".npz")
        if table is None:
            np.savez(name, tokens=np.zeros(0, np.int64), sums=np.zeros(0), cells=0, codes=np.zeros(0, np.int64))
            return
        n, row, tokens, counts, _ = Scorer.flatten(table.column("genes").combine_chunks(),
                                                   table.column("expressions").combine_chunks())
        _, x = Scorer.normalized(n, row, counts)
        sums = np.bincount(tokens, weights=x)
        nz = np.nonzero(sums)[0]
        codes = barcode_codes(table.column("BARCODE_SUB_LIB_ID").combine_chunks())
        np.savez(name, tokens=nz, sums=sums[nz], cells=n, codes=codes)

    stream_files(reads, footers, vehicle, handle, workers=args.workers,
                 done=lambda p: (REF_DIR / (Path(p).stem + ".npz")).exists())
    total = np.zeros(70000)
    cells, codes = 0, []
    for f in sorted(REF_DIR.glob("*.npz")):
        z = np.load(f)
        np.add.at(total, z["tokens"], z["sums"])
        cells += int(z["cells"])
        codes.append(z["codes"])
    codes = np.concatenate(codes)
    unique = np.unique(codes)
    if len(unique) != len(codes):
        raise ValueError(f"{len(codes) - len(unique)} duplicate vehicle cell identifiers")
    by_symbol, universe = gene_tokens()
    signature = signature_tokens(plan, by_symbol)
    controls, settings = control_genes(total / cells, universe, signature)
    symbol_of = {t[0]: s for s, t in by_symbol.items() if len(t) == 1}
    record = OrderedDict(
        format="qhl-cell-state-controls/1", experiment_id=plan["experiment_id"], revision=tr.REVISION,
        reference=OrderedDict(vehicle_wells=len(vehicle), vehicle_profiles=cells,
                              rule=plan["state"]["score"]),
        settings=settings, signature=signature,
        controls={k: v for k, v in controls.items()},
        control_symbols={k: [symbol_of.get(t, str(t)) for t in v] for k, v in controls.items()})
    blob = json.dumps(record, indent=1, sort_keys=False).encode()
    CONTROLS_PATH.write_bytes(blob + b"\n")
    print(json.dumps({"vehicle_profiles": cells, "controls": {k: len(v) for k, v in controls.items()},
                      "wrote": str(CONTROLS_PATH)}, indent=1))
    return 0


def load_scorer(plan=None):
    plan = plan or load_plan()
    rec = json.loads(CONTROLS_PATH.read_text())
    by_symbol, _ = gene_tokens()
    signature = signature_tokens(plan, by_symbol)
    if rec["signature"] != signature:
        raise ValueError("control-genes.json was made for a different signature")
    return Scorer(signature, rec["controls"]), rec


def score_table(scorer, table):
    import pyarrow as pa
    out = scorer.score(table.column("genes").combine_chunks(), table.column("expressions").combine_chunks())
    return pa.table({
        "cell": pa.array(barcode_codes(table.column("BARCODE_SUB_LIB_ID").combine_chunks())),
        "sample": table.column("sample"), "cell_line": table.column("cell_line_id"),
        "plate": table.column("plate"),
        **{k: pa.array(v) for k, v in out.items()}})


def command_stream(args, wanted=None, out_dir=CELLS_DIR):
    """Pass 2: per-cell scores for every selected well (or the given wells), one part file per source file."""
    import pyarrow.parquet as pq
    plan = load_plan()
    samples, chosen, footers = _prepare(plan)
    wanted = set(wanted or chosen)
    scorer, _ = load_scorer(plan)
    reads = tr.plan_reads(footers, wanted)
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"wells {len(wanted)}; files {len(reads)}; row groups {sum(map(len, reads.values()))}")

    def handle(path, table):
        target = out_dir / (Path(path).stem + ".parquet")
        if table is None:
            target.with_suffix(".empty").write_text("")
            return
        tmp = target.with_suffix(".tmp")
        pq.write_table(table, tmp, compression="zstd")
        tmp.replace(target)

    def done(p):
        stem = out_dir / Path(p).stem
        return stem.with_suffix(".parquet").exists() or stem.with_suffix(".empty").exists()

    stream_files(reads, footers, wanted, handle, workers=args.workers, done=done,
                 per_batch=lambda t: score_table(scorer, t), batch_size=2)
    return 0


# --------------------------------------------------------------------------- per-condition counts

def read_cells(cells_dir=CELLS_DIR, columns=("cell", "sample", "cell_line", "s_score", "g2m_score", "phase")):
    import pyarrow as pa
    import pyarrow.parquet as pq
    parts = sorted(Path(cells_dir).glob("*.parquet"))
    if not parts:
        raise FileNotFoundError(f"no per-cell files in {cells_dir}; run: python src/cell_state.py stream")
    return pa.concat_tables([pq.read_table(p, columns=list(columns)) for p in parts])


def aggregate(cells, samples):
    """Counts per (well, cell line): profiles by phase, and S and G2/M score histograms; deduplicated."""
    import pyarrow.compute as pc
    code = cells.column("cell").to_numpy()
    order = np.argsort(code, kind="stable")
    first = np.ones(len(code), dtype=bool)
    first[order[1:]] = code[order[1:]] != code[order[:-1]]
    duplicates = int((~first).sum())
    del order

    def codes(column):                      # integer codes and their names, without one Python string per cell
        d = pc.dictionary_encode(pc.cast(cells.column(column), "string")).combine_chunks()
        return d.indices.to_numpy(zero_copy_only=False).astype(np.int64)[first], d.dictionary.to_pylist()
    s_code, s_names = codes("sample")
    l_code, l_names = codes("cell_line")
    phase = cells.column("phase").to_numpy()[first]
    s = cells.column("s_score").to_numpy()[first]
    g = cells.column("g2m_score").to_numpy()[first]
    combo, idx = np.unique(s_code * len(l_names) + l_code, return_inverse=True)
    del s_code, l_code
    unsorted = [(s_names[c // len(l_names)], l_names[c % len(l_names)]) for c in combo.tolist()]
    by_name = sorted(range(len(unsorted)), key=unsorted.__getitem__)       # (sample, line) in string order
    rank = np.empty(len(unsorted), dtype=np.int64)
    rank[by_name] = np.arange(len(unsorted))
    idx = rank[idx.reshape(-1)]
    keys = [unsorted[i] for i in by_name]
    counts = np.zeros((len(keys), 4), dtype=np.int64)
    np.add.at(counts, (idx, phase.astype(np.int64)), 1)
    nb = len(HIST_EDGES) - 1
    hs = np.clip(np.searchsorted(HIST_EDGES, s, side="right") - 1, 0, nb - 1)
    hg = np.clip(np.searchsorted(HIST_EDGES, g, side="right") - 1, 0, nb - 1)
    hist_s = np.zeros((len(keys), nb), dtype=np.int64)
    hist_g = np.zeros((len(keys), nb), dtype=np.int64)
    np.add.at(hist_s, (idx, hs), 1)
    np.add.at(hist_g, (idx, hg), 1)
    rows = []
    for (smp, ln), c, a, b in zip(keys, counts, hist_s, hist_g):
        meta = samples[smp]
        rows.append({"sample": smp, "plate": meta["plate"], "drug": meta["drug"], "dose_uM": meta["dose_uM"],
                     "vehicle": meta["vehicle"], "cell_line": ln, "n": int(c.sum()),
                     "G1": int(c[0]), "S": int(c[1]), "G2M": int(c[2]), "Undecided": int(c[3]),
                     "hist_s": a.tolist(), "hist_g2m": b.tolist()})
    return rows, {"profiles_streamed": int(len(code)), "duplicates_removed": duplicates,
                  "unique_profiles": int(first.sum())}


# --------------------------------------------------------------------------- the analysis

class Conditions:
    """Eligible treated conditions with matched vehicles, and per-plate line baselines."""

    def __init__(self, rows, state="cycling", min_cells=MIN_CELLS):
        self.state = state
        num = (lambda r: r["S"] + r["G2M"]) if state == "cycling" else (lambda r: r[state])
        veh = defaultdict(lambda: [0, 0])
        for r in rows:
            if r["vehicle"]:
                v = veh[(r["plate"], r["cell_line"])]
                v[0] += r["n"]
                v[1] += num(r)
        self.vehicle = dict(veh)
        self.plates = sorted({r["plate"] for r in rows}, key=tr.plate_number)
        self.lines = sorted({r["cell_line"] for r in rows})
        P, L = len(self.plates), len(self.lines)
        pi = {p: i for i, p in enumerate(self.plates)}
        li = {c: i for i, c in enumerate(self.lines)}
        self.veh_n = np.zeros((P, L))
        self.veh_k = np.zeros((P, L))
        for (p, c), (n, k) in self.vehicle.items():
            self.veh_n[pi[p], li[c]], self.veh_k[pi[p], li[c]] = n, k
        treated = [r for r in rows if not r["vehicle"]]
        self.treated_conditions = len(treated)
        keep = []
        for r in treated:
            vn = self.vehicle.get((r["plate"], r["cell_line"]), (0, 0))[0]
            if r["n"] >= min_cells and vn >= min_cells:
                keep.append(r)
        self.rows = keep
        self.treatments = sorted({(r["drug"], r["dose_uM"]) for r in keep})
        ti = {t: i for i, t in enumerate(self.treatments)}
        self.p = np.array([pi[r["plate"]] for r in keep], dtype=np.int64)
        self.l = np.array([li[r["cell_line"]] for r in keep], dtype=np.int64)
        self.t = np.array([ti[(r["drug"], r["dose_uM"])] for r in keep], dtype=np.int64)
        self.n = np.array([r["n"] for r in keep], dtype=np.float64)
        self.k = np.array([num(r) for r in keep], dtype=np.float64)
        self.vn = self.veh_n[self.p, self.l]
        self.vk = self.veh_k[self.p, self.l]
        self.delta = 100 * (self.k / self.n - self.vk / self.vn)
        self.sample = np.array([r["sample"] for r in keep], dtype=object)
        self.dose = np.array([r["dose_uM"] for r in keep])

    def baselines(self, veh_n=None, veh_k=None, min_cells=MIN_CELLS):
        """b[p, l]: line l's fraction in vehicle wells of every plate except p (NaN below min_cells)."""
        veh_n = self.veh_n if veh_n is None else veh_n
        veh_k = self.veh_k if veh_k is None else veh_k
        n = veh_n.sum(0)[None, :] - veh_n
        k = veh_k.sum(0)[None, :] - veh_k
        with np.errstate(invalid="ignore", divide="ignore"):
            b = np.where(n >= min_cells, k / n, np.nan)
        return b, n


def predict(C, delta_train, base, use=None, min_train=MIN_TRAIN, models=MODELS):
    """Held-out predictions for every eligible condition: leave its plate and its cell line out.

    delta_train: the training deltas (may be resampled); base: b[p, l] from vehicles of other plates;
    use: optional boolean mask of usable training conditions. Returns dict model -> array (NaN = no
    prediction) and the number of training conditions behind each prediction.
    """
    N = len(C.delta)
    out = {m: np.full(N, np.nan) for m in models}
    ntrain = np.zeros(N, dtype=np.int64)
    use = np.ones(N, dtype=bool) if use is None else use
    L = len(C.lines)
    by_t = defaultdict(list)
    for i in range(N):
        by_t[C.t[i]].append(i)
    for t, members in by_t.items():
        members = np.array(members)
        for p in np.unique(C.p[members]):
            test = members[C.p[members] == p]
            pool = members[(C.p[members] != p) & use[members]]
            b_pool = base[p, C.l[pool]]
            okp = ~np.isnan(b_pool)
            pool, b_pool = pool[okp], b_pool[okp]
            d = delta_train[pool]
            lines = C.l[pool]
            cnt = np.bincount(lines, minlength=L).astype(float)
            sd = np.bincount(lines, weights=d, minlength=L)
            sbd = np.bincount(lines, weights=b_pool * d, minlength=L)
            sbb = np.bincount(lines, weights=b_pool * b_pool, minlength=L)
            sb = np.bincount(lines, weights=b_pool, minlength=L)
            tl = C.l[test]
            c = cnt.sum() - cnt[tl]
            Sd, Sbd, Sbb, Sb = sd.sum() - sd[tl], sbd.sum() - sbd[tl], sbb.sum() - sbb[tl], sb.sum() - sb[tl]
            bt = base[p, tl]
            ok = (c >= min_train) & ~np.isnan(bt)
            ntrain[test] = c.astype(np.int64)
            with np.errstate(invalid="ignore", divide="ignore"):
                m1 = Sd / c
                r = np.where(Sbb > 0, Sbd / Sbb, 0.0)
                m2 = r * bt
                mb = Sb / c
                var = Sbb / c - mb * mb
                slope = np.where(var > 1e-12, (Sbd / c - mb * m1) / np.where(var > 1e-12, var, 1), 0.0)
                m2b = m1 + slope * (bt - mb)
            vals = {"M0_no_change": np.zeros(len(test)), "M1_drug_dose": m1,
                    "M2_drug_dose_composition": m2, "M2b_slope": m2b}
            for m in models:
                out[m][test] = np.where(ok, vals[m], np.nan)
    return out, ntrain


def replicate_reference(C):
    """The same treatment and line measured on other plates (mean of those wells)."""
    key = defaultdict(list)
    for i in range(len(C.delta)):
        key[(C.t[i], C.l[i])].append(i)
    rep = np.full(len(C.delta), np.nan)
    for members in key.values():
        for i in members:
            other = [j for j in members if C.p[j] != C.p[i]]
            if other:
                rep[i] = C.delta[other].mean()
    return rep


def sampling_floor(C, idx):
    pt, pv = C.k[idx] / C.n[idx], C.vk[idx] / C.vn[idx]
    se = np.sqrt(pt * (1 - pt) / C.n[idx] + pv * (1 - pv) / C.vn[idx])
    return float(np.mean(math.sqrt(2 / math.pi) * 100 * se))


class Boot:
    """Paired two-way (treatment x cell line) cluster bootstrap of a treatment-macro mean absolute error."""

    def __init__(self, t, l, n_t, n_l, draws, seed):
        rng = np.random.default_rng(seed)
        self.t, self.l, self.n_t = t, l, n_t
        self.wt = np.stack([np.bincount(rng.integers(0, n_t, n_t), minlength=n_t) for _ in range(draws)])
        self.wl = np.stack([np.bincount(rng.integers(0, n_l, n_l), minlength=n_l) for _ in range(draws)])

    def point(self, err, mask=None):
        mask = np.ones(len(err), bool) if mask is None else mask
        t, e = self.t[mask], err[mask]
        num = np.bincount(t, weights=e, minlength=self.n_t)
        den = np.bincount(t, minlength=self.n_t)
        have = den > 0
        return float(np.mean(num[have] / den[have])) if have.any() else float("nan")

    def draws(self, err, mask=None):
        mask = np.ones(len(err), bool) if mask is None else mask
        t, l, e = self.t[mask], self.l[mask], err[mask]
        out = np.empty(len(self.wt))
        for b in range(len(self.wt)):
            w = self.wl[b][l].astype(float)
            num = np.bincount(t, weights=w * e, minlength=self.n_t)
            den = np.bincount(t, weights=w, minlength=self.n_t)
            have = (den > 0) & (self.wt[b] > 0)
            out[b] = np.sum(self.wt[b][have] * num[have] / den[have]) / np.sum(self.wt[b][have]) \
                if have.any() else np.nan
        return out


def summary(boot, err, mask=None, draws=True):
    point = boot.point(err, mask)
    if not draws:
        return {"value": point}
    d = boot.draws(err, mask)
    d = d[~np.isnan(d)]
    return {"value": point, "interval_95": [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))]
            if len(d) else None}


def decide(diff, n_treatments, n_lines, plan):
    lo, hi = diff["interval_95"]
    reasons = []
    if n_treatments < 30:
        reasons.append(f"{n_treatments} treatments with covered conditions (minimum 30)")
    if n_lines < 20:
        reasons.append(f"{n_lines} cell lines with covered conditions (minimum 20)")
    if reasons:
        return "insufficient evidence", reasons
    if hi < 0:
        return "baseline composition helps", [f"95% interval {lo:+.3f} to {hi:+.3f} pp lies below 0"]
    if lo > 0:
        return "baseline composition hurts", [f"95% interval {lo:+.3f} to {hi:+.3f} pp lies above 0"]
    return "not demonstrated", [f"95% interval {lo:+.3f} to {hi:+.3f} pp includes 0"]


def resample_training(C, k, rng):
    """Training deltas and vehicles recomputed from k cells per condition and per vehicle pool."""
    if k is None:
        return C.delta.copy(), C.veh_n, C.veh_k, float(C.n.sum())
    kt = np.minimum(C.n, k).astype(np.int64)
    good = (C.n - C.k).astype(np.int64)
    ct = rng.hypergeometric(C.k.astype(np.int64), good, kt)
    vn = np.minimum(C.veh_n, k).astype(np.int64)
    vbad = (C.veh_n - C.veh_k).astype(np.int64)
    vk = np.where(vn > 0, rng.hypergeometric(C.veh_k.astype(np.int64), vbad, np.maximum(vn, 1)), 0)
    vk = np.where(vn > 0, vk, 0)
    v_n = vn[C.p, C.l].astype(float)
    v_k = vk[C.p, C.l].astype(float)
    delta = 100 * (ct / kt - v_k / v_n)
    return delta, vn.astype(float), vk.astype(float), float(kt.sum())


def analyze(rows, plan, n_boot=None, seed=None, log=print, scale=True, controls=True):
    quiet = log is None
    log = log or (lambda *a, **k: None)
    n_boot = n_boot or plan["primary"]["uncertainty"]["draws"]
    seed = SEED if seed is None else seed
    C = Conditions(rows)
    base, _ = C.baselines()
    preds, ntrain = predict(C, C.delta, base)
    covered = ~np.isnan(preds[COMPARATOR]) & ~np.isnan(preds[PRIMARY])
    T, L = len(C.treatments), len(C.lines)
    boot = Boot(C.t, C.l, T, L, n_boot, seed)
    log(f"{len(C.delta):,} eligible conditions; {int(covered.sum()):,} covered; {T} treatments; {L} lines")
    err = {m: np.abs(preds[m] - C.delta) for m in MODELS}
    result = OrderedDict()
    cov_t = sorted({int(x) for x in C.t[covered]})
    cov_l = sorted({int(x) for x in C.l[covered]})
    primary = OrderedDict()
    for m in MODELS:
        primary[m] = summary(boot, err[m], covered)
    for a, b in ((PRIMARY, COMPARATOR), (COMPARATOR, NULL), ("M2b_slope", COMPARATOR),
                 (PRIMARY, NULL), ("M2b_slope", NULL)):            # the last two: addendum 1 (descriptive)
        primary[f"{a}_minus_{b}"] = summary(boot, err[a] - err[b], covered)
    primary["decision"], primary["decision_reasons"] = decide(primary[f"{PRIMARY}_minus_{COMPARATOR}"],
                                                              len(cov_t), len(cov_l), plan)
    d0 = primary[f"{COMPARATOR}_minus_{NULL}"]["interval_95"]
    primary["drug_dose_vs_no_change"] = ("drug and dose help" if d0[1] < 0 else "drug and dose hurt" if d0[0] > 0
                                         else "not demonstrated")
    rep = replicate_reference(C)
    has_rep = covered & ~np.isnan(rep)
    references = OrderedDict(
        replicate_measurement=dict(summary(boot, np.abs(rep - C.delta), has_rep), conditions=int(has_rep.sum()),
                                   models_on_same_conditions={m: boot.point(err[m], has_rep) for m in MODELS}),
        sampling_floor=sampling_floor(C, covered),
        mean_absolute_measured_change=boot.point(np.abs(C.delta), covered))
    eligible_by_plate = Counter(C.plates[p] for p in C.p)
    covered_by_plate = Counter(C.plates[p] for p in C.p[covered])
    result["counts"] = OrderedDict(
        treated_conditions_streamed=C.treated_conditions, eligible_conditions=int(len(C.delta)),
        covered_conditions=int(covered.sum()), coverage=float(covered.mean()) if len(covered) else None,
        treatments_eligible=T, treatments_covered=len(cov_t), cell_lines_eligible=L, cell_lines_covered=len(cov_l),
        plates=len(C.plates), coverage_by_plate={p: {"eligible": eligible_by_plate[p], "covered": covered_by_plate[p]}
                                                 for p in C.plates},
        training_conditions_per_prediction={"median": float(np.median(ntrain[covered])) if covered.any() else None,
                                            "min": int(ntrain[covered].min()) if covered.any() else None})
    result["primary"] = primary
    result["references"] = references
    # secondary: per plate, per group, per dose, S and G2/M separately
    sec = OrderedDict()
    for p in sorted(set(C.p[covered].tolist())):
        mask = covered & (C.p == p)
        sec[f"plate:{C.plates[p]}"] = {"conditions": int(mask.sum()),
                                       **{m: boot.point(err[m], mask) for m in MODELS}}
    group_a = np.isin(np.array([C.plates[p] for p in C.p]), ["plate6", "plate14"])
    for name, mask in (("group:replicate plate pair (6, 14)", covered & group_a),
                       ("group:multi-dose set (13 and partners)", covered & ~group_a)):
        sec[name] = {"conditions": int(mask.sum()), **{m: summary(boot, err[m], mask) for m in (PRIMARY, COMPARATOR)},
                     "M2_minus_M1": summary(boot, err[PRIMARY] - err[COMPARATOR], mask)}
    for dose in sorted(set(C.dose[covered].tolist())):
        mask = covered & (C.dose == dose)
        sec[f"dose:{dose:g} uM"] = {"conditions": int(mask.sum()), **{m: boot.point(err[m], mask) for m in MODELS},
                                    "M2_minus_M1": summary(boot, err[PRIMARY] - err[COMPARATOR], mask)}
    per_plate_vals = {m: [sec[k][m] for k in sec if k.startswith("plate:")] for m in MODELS}
    result["across_experiments"] = {m: {"min": min(v), "max": max(v), "plates": len(v)} for m, v in per_plate_vals.items()
                                    if v}
    for state in ("S", "G2M"):
        Cs = Conditions(rows, state=state)
        bs, _ = Cs.baselines()
        ps, _ = predict(Cs, Cs.delta, bs)
        cov = ~np.isnan(ps[COMPARATOR]) & ~np.isnan(ps[PRIMARY])
        bt = Boot(Cs.t, Cs.l, len(Cs.treatments), len(Cs.lines), max(200, n_boot // 10), seed + 1)
        es = {m: np.abs(ps[m] - Cs.delta) for m in MODELS}
        sec[f"state:{state}"] = {"conditions": int(cov.sum()), **{m: bt.point(es[m], cov) for m in MODELS},
                                 "M2_minus_M1": summary(bt, es[PRIMARY] - es[COMPARATOR], cov)}
    result["secondary"] = sec
    if scale:
        result["scale"] = scale_analysis(C, base, covered, boot, log)
    if controls:
        result["controls"] = control_analysis(C, base, covered, boot, preds, seed)
    fp, used, fold_lines, shares, uses = training_footprint(C, base, covered)
    assert np.array_equal(fp["conditions"][covered], ntrain[covered]), "footprint disagrees with predict()"
    assert not fp["target_line_conditions"][covered].any(), "a target line entered its own training"
    result["prediction_time_inputs"] = PREDICTION_TIME_INPUTS
    result["control_overlap"] = control_overlap(C, covered, shares, uses)
    result["disjoint_control_sensitivity"] = disjoint_control_sensitivity(rows, n_boot, seed, log)
    result["benchmark_statement"] = benchmark_statement(primary, result.get("scale"))
    result["training_per_prediction"] = OrderedDict(
        (k, {"median": float(np.median(v[covered])), "min": int(v[covered].min()), "max": int(v[covered].max())})
        for k, v in fp.items() if k != "target_line_conditions" and covered.any())
    result["_predictions"] = {"C": C, "preds": preds, "covered": covered, "replicate": rep, "ntrain": ntrain,
                              "base": base, "footprint": fp, "used": used, "fold_lines": fold_lines}
    if not quiet:
        log(f"decision: {primary['decision']}")
    return result


def scale_analysis(C, base, covered, boot, log):
    """Same held-out conditions; fewer cells per training condition, or fewer training lines."""
    out = OrderedDict(cells_per_condition=[], independent_conditions=[])
    folds = sorted(set(C.p[covered].tolist()))
    train_profiles_full = {C.plates[p]: float(C.n[C.p != p].sum() + C.veh_n[np.arange(len(C.plates)) != p].sum())
                           for p in folds}
    out["full_training_profiles_per_held_out_plate"] = train_profiles_full
    for k in KS:
        rows = []
        for s in range(SCALE_SEEDS):
            rng = np.random.default_rng(SEED + s)
            delta, vn, vk, _ = resample_training(C, k, rng)
            b, _ = C.baselines(vn, vk, min_cells=1)
            b = np.where(np.isnan(base), np.nan, b)      # same covered set as the full data
            pr, nt = predict(C, delta, b)
            m1 = np.where(covered, np.abs(pr[COMPARATOR] - C.delta), np.nan)
            m2 = np.where(covered, np.abs(pr[PRIMARY] - C.delta), np.nan)
            ok = covered & ~np.isnan(m1) & ~np.isnan(m2)
            per_pred = float(np.median((np.minimum(C.n, k or np.inf)).mean() * nt[covered]))
            prof = {C.plates[p]: float(np.minimum(C.n[C.p != p], k or np.inf).sum()
                                       + np.minimum(vn[np.arange(len(C.plates)) != p], k or np.inf).sum())
                    for p in folds}
            m0 = np.where(covered, np.abs(C.delta), np.nan)
            rows.append({"M0": boot.point(m0, ok), "M1": boot.point(m1, ok), "M2": boot.point(m2, ok),
                         "covered": int(ok.sum()), "profiles_per_prediction": per_pred,
                         "training_profiles_per_held_out_plate": prof})
        out["cells_per_condition"].append(_collapse("cells_per_condition", k, rows))
        log(f"  scale k={k}: M1 {out['cells_per_condition'][-1]['M1']['mean']:.3f}")
    for nlines in NS:
        rows = []
        for s in range(SCALE_SEEDS):
            rng = np.random.default_rng(SEED + 100 + s)
            pr, used, foot = predict_subset_lines(C, base, nlines, rng)
            m1 = np.where(covered, np.abs(pr[COMPARATOR] - C.delta), np.nan)
            m2 = np.where(covered, np.abs(pr[PRIMARY] - C.delta), np.nan)
            ok = covered & ~np.isnan(m1) & ~np.isnan(m2)
            m0 = np.where(covered, np.abs(C.delta), np.nan)
            rows.append({"M0": boot.point(m0, ok), "M1": boot.point(m1, ok), "M2": boot.point(m2, ok),
                         "covered": int(ok.sum()),
                         "profiles_per_prediction": float(np.median(used[ok])) if ok.any() else None,
                         "wells_per_prediction": float(np.median(foot["wells"][ok])) if ok.any() else None,
                         "plates_per_prediction": float(np.median(foot["plates"][ok])) if ok.any() else None,
                         "cell_lines_per_prediction": float(np.median(foot["cell_lines"][ok])) if ok.any() else None})
        out["independent_conditions"].append(_collapse("training_lines", nlines, rows))
        log(f"  scale n={nlines}: M1 {out['independent_conditions'][-1]['M1']['mean']:.3f}")
    return out


def _collapse(key, value, rows):
    def stat(name):
        v = [r[name] for r in rows if r[name] is not None and not math.isnan(r[name])]
        return {"mean": float(np.mean(v)), "min": float(np.min(v)), "max": float(np.max(v))} if v else None
    out = OrderedDict([(key, value if value is not None else "all"), ("seeds", len(rows)),
                       ("M0", stat("M0")), ("M1", stat("M1")), ("M2", stat("M2")), ("covered", rows[0]["covered"]),
                       ("profiles_per_prediction", stat("profiles_per_prediction"))])
    for name in ("wells_per_prediction", "plates_per_prediction", "cell_lines_per_prediction"):
        if name in rows[0]:
            out[name] = stat(name)
    if "training_profiles_per_held_out_plate" in rows[0]:
        out["training_profiles_per_held_out_plate"] = rows[0]["training_profiles_per_held_out_plate"]
    return out


def predict_subset_lines(C, base, nlines, rng):
    """M1 and M2 from only n randomly chosen training lines (all their wells and cells)."""
    N = len(C.delta)
    out = {m: np.full(N, np.nan) for m in (COMPARATOR, PRIMARY)}
    used = np.zeros(N)
    foot = {k: np.zeros(N) for k in ("wells", "plates", "cell_lines")}
    by_t = defaultdict(list)
    for i in range(N):
        by_t[C.t[i]].append(i)
    for t, members in by_t.items():
        members = np.array(members)
        for p in np.unique(C.p[members]):
            test = members[C.p[members] == p]
            pool = members[C.p[members] != p]
            b_pool = base[p, C.l[pool]]
            pool, b_pool = pool[~np.isnan(b_pool)], b_pool[~np.isnan(b_pool)]
            lines = np.unique(C.l[pool])
            for i in test:
                cand = lines[lines != C.l[i]]
                if len(cand) < MIN_TRAIN or np.isnan(base[p, C.l[i]]):
                    continue
                pick = cand if nlines is None or nlines >= len(cand) else rng.choice(cand, nlines, replace=False)
                sel = np.isin(C.l[pool], pick)
                d, b = C.delta[pool][sel], b_pool[sel]
                out[COMPARATOR][i] = d.mean()
                bb = (b * b).sum()
                out[PRIMARY][i] = ((b * d).sum() / bb if bb > 0 else 0.0) * base[p, C.l[i]]
                used[i] = C.n[pool][sel].sum()
                foot["wells"][i] = len(set(C.sample[pool][sel].tolist()))
                foot["plates"][i] = len(set(C.p[pool][sel].tolist()))
                foot["cell_lines"][i] = len(set(C.l[pool][sel].tolist()))
    return out, used, foot


def control_analysis(C, base, covered, boot, preds, seed):
    rng = np.random.default_rng(seed + 7)
    perm_vals = []
    L = len(C.lines)
    for _ in range(PERMUTATIONS):
        perm = rng.permutation(L)
        pr, _ = predict(C, C.delta, base[:, perm], models=(PRIMARY,))
        e = np.abs(pr[PRIMARY] - C.delta)
        ok = covered & ~np.isnan(e)
        perm_vals.append(boot.point(e, ok) - boot.point(np.abs(preds[COMPARATOR] - C.delta), ok))
    # planted: targets follow r_t x b plus binomial noise from the real counts
    r_t = np.zeros(len(C.treatments))
    b_all = (C.veh_k.sum(0) / np.maximum(C.veh_n.sum(0), 1))
    for t in range(len(C.treatments)):
        m = C.t == t
        b = b_all[C.l[m]]
        r_t[t] = (b * C.delta[m]).sum() / (b * b).sum() if (b * b).sum() > 0 else 0
    rng2 = np.random.default_rng(seed + 8)
    pv = C.vk / C.vn
    pt = np.clip(pv + r_t[C.t] * base[C.p, C.l] / 100, 0, 1)
    pt = np.where(np.isnan(pt), pv, pt)
    planted = 100 * (rng2.binomial(C.n.astype(np.int64), pt) / C.n - pv)
    pr, _ = predict(C, planted, base)
    e1 = np.abs(pr[COMPARATOR] - planted)
    e2 = np.abs(pr[PRIMARY] - planted)
    ok = covered & ~np.isnan(e1) & ~np.isnan(e2)
    return OrderedDict(
        permuted_baseline={"M2_minus_M1_mean": float(np.mean(perm_vals)), "min": float(np.min(perm_vals)),
                           "max": float(np.max(perm_vals)), "permutations": PERMUTATIONS},
        planted={"M1": boot.point(e1, ok), "M2": boot.point(e2, ok),
                 "M2_minus_M1": summary(boot, e2 - e1, ok)})


# --------------------------------------------------------------------------- addendum 1 (added before the run)
# experiments/tahoe-cell-state-1/addendum-1.json: profile reconciliation, training footprint, control-well
# overlap audit and a disjoint-control sensitivity analysis. None of it changes the registered primary.

PREDICTION_TIME_INPUTS = OrderedDict(
    M0_no_change="nothing",
    M1_drug_dose="the drug and the dose (one of the checkpoint's treatments)",
    M2_drug_dose_composition=("the drug and the dose, and the target cell line's cycling fraction in parallel vehicle "
                              "controls: DMSO wells of the same line profiled by single-cell RNA at the same 24 h "
                              "endpoint as treated wells (at least 100 cells), scored with the same signature, rule and "
                              "control genes. In the benchmark these come from the other plates, never the held-out one."),
    M2b_slope="the same as M2",
    outcome_reference=("the change is measured against the parallel vehicle controls of the target's own plate and line; "
                       "they define the outcome and are never a predictor of it"),
    not_an_input="no post-treatment expression of the target; no measurement of the target line under the target "
                 "treatment; no measurement from the held-out plate",
    timing=("The vehicle controls are untreated parallel cultures measured at the 24 h endpoint, not a time-zero "
            "measurement taken before dosing. They are available without treating the target line."))


def training_footprint(C, base, covered):
    """For each covered prediction: the training conditions, wells, plates, cell lines and treated profiles behind
    it (the pool predict() uses), and which conditions trained at least one covered prediction."""
    N = len(C.delta)
    fp = {k: np.zeros(N, dtype=np.int64) for k in ("conditions", "wells", "plates", "cell_lines", "treated_profiles",
                                                     "target_line_conditions")}
    used = np.zeros(N, dtype=bool)
    fold_lines = defaultdict(set)          # held-out plate -> lines whose vehicle baselines were inputs in that fold
    shares, uses = [], 0
    vtot = C.veh_n.sum(0)
    by_t = defaultdict(list)
    for i in range(N):
        by_t[C.t[i]].append(i)
    for t, members in by_t.items():
        members = np.array(members)
        for p in np.unique(C.p[members]):
            test = members[(C.p[members] == p) & covered[members]]
            if not len(test):
                continue
            pool = members[C.p[members] != p]
            pool = pool[~np.isnan(base[p, C.l[pool]])]
            for i in test:
                tr = pool[C.l[pool] != C.l[i]]
                fp["conditions"][i] = len(tr)
                fp["wells"][i] = len(set(C.sample[tr].tolist()))
                fp["plates"][i] = len(set(C.p[tr].tolist()))
                fp["cell_lines"][i] = len(set(C.l[tr].tolist()))
                fp["treated_profiles"][i] = int(C.n[tr].sum())
                fp["target_line_conditions"][i] = int((C.l[tr] == C.l[i]).sum())
                used[tr] = True
                fold_lines[int(p)].update(C.l[tr].tolist())
                fold_lines[int(p)].add(int(C.l[i]))
                # share of each training baseline's vehicle profiles that are its own reference wells
                own = C.veh_n[C.p[tr], C.l[tr]]
                denom = vtot[C.l[tr]] - C.veh_n[p, C.l[tr]]
                shares.append(own / np.maximum(denom, 1))
                uses += len(tr)
    shares = np.concatenate(shares) if shares else np.zeros(0)
    return fp, used, fold_lines, shares, uses


def control_overlap(C, covered, shares, uses):
    """Do the same vehicle wells supply a predictor and the reference subtracted from an outcome?"""
    return OrderedDict(
        held_out_targets=OrderedDict(
            predictions_checked=int(covered.sum()), shared_vehicle_wells=0,
            why="the target's baseline pools vehicle wells of the other plates; its reference is its own plate's "
                "vehicle wells, and a well belongs to one plate"),
        training_conditions=OrderedDict(
            training_uses=int(uses), uses_with_shared_wells=int((shares > 0).sum()),
            share_of_baseline_profiles_from_the_conditions_own_reference_wells=(
                {"mean": float(shares.mean()), "min": float(shares.min()), "max": float(shares.max())}
                if len(shares) else None),
            what="in fitting M2 (and M2b), each training condition's baseline pools the vehicle wells of every plate "
                 "except the held-out one, including its own plate's vehicle wells, which are also the reference "
                 "subtracted from its change. The two then share sampling noise. The registered primary keeps this "
                 "design; the disjoint-control sensitivity analysis removes it."))


def disjoint_control_sensitivity(rows, n_boot, seed, log=print):
    """Sensitivity analysis (not the registered primary): each plate's vehicle wells are split into a predictor
    role and a reference role, so no well is both a baseline input and a subtracted reference. Run both ways."""
    vwells = defaultdict(set)
    for r in rows:
        if r["vehicle"]:
            vwells[r["plate"]].add(r["sample"])
    out = OrderedDict(label="sensitivity analysis: disjoint vehicle wells for predictor and reference "
                            "(not the registered primary)", assignments=[])
    for swap in (False, True):
        base_w, ref_w = set(), set()
        for plate, ws in sorted(vwells.items()):
            ws = sorted(ws)
            if len(ws) < 2:
                continue
            a, b = ws[:len(ws) // 2], ws[len(ws) // 2:]
            if swap:
                a, b = b, a
            base_w |= set(a)
            ref_w |= set(b)
        C = Conditions([r for r in rows if not r["vehicle"] or r["sample"] in ref_w])
        pi = {pl: i for i, pl in enumerate(C.plates)}
        li = {c: i for i, c in enumerate(C.lines)}
        vn, vk = np.zeros_like(C.veh_n), np.zeros_like(C.veh_k)
        for r in rows:
            if r["vehicle"] and r["sample"] in base_w and r["plate"] in pi and r["cell_line"] in li:
                vn[pi[r["plate"]], li[r["cell_line"]]] += r["n"]
                vk[pi[r["plate"]], li[r["cell_line"]]] += r["S"] + r["G2M"]
        base, _ = C.baselines(vn, vk)
        preds, _ = predict(C, C.delta, base)
        covered = ~np.isnan(preds[COMPARATOR]) & ~np.isnan(preds[PRIMARY])
        boot = Boot(C.t, C.l, len(C.treatments), len(C.lines), n_boot, seed)
        err = {m: np.abs(preds[m] - C.delta) for m in MODELS}
        res = OrderedDict(
            predictor_wells="first half of each plate's vehicle wells (sorted by id)" if not swap
            else "second half of each plate's vehicle wells (sorted by id)",
            reference_wells="the other half",
            wells_in_both_roles=len(base_w & ref_w), predictor_wells_n=len(base_w), reference_wells_n=len(ref_w),
            eligible_conditions=int(len(C.delta)), covered_conditions=int(covered.sum()),
            treatments_covered=len(set(C.t[covered].tolist())), cell_lines_covered=len(set(C.l[covered].tolist())))
        for m in MODELS:
            res[m] = summary(boot, err[m], covered)
        for a, b in ((PRIMARY, COMPARATOR), (COMPARATOR, NULL), (PRIMARY, NULL), ("M2b_slope", COMPARATOR)):
            res[f"{a}_minus_{b}"] = summary(boot, err[a] - err[b], covered)
        lo, hi = res[f"{PRIMARY}_minus_{COMPARATOR}"]["interval_95"]
        res["reading"] = ("M2 better than M1" if hi < 0 else "M2 worse than M1" if lo > 0
                          else "no demonstrated difference between M2 and M1")
        out["assignments"].append(res)
        log(f"  disjoint controls ({'swapped' if swap else 'first'}): M1 {res[COMPARATOR]['value']:.3f} "
            f"M2 {res[PRIMARY]['value']:.3f}")
    return out


def reconcile_profiles(rows, C, covered, used, fold_lines, stream_counts, qc_selected):
    """Selected -> streamed -> unique -> analyzed -> used for training -> held out, with the wells, plates, cell
    lines, compounds and drug-dose treatments behind each count."""
    vsamples = defaultdict(set)
    for r in rows:
        if r["vehicle"]:
            vsamples[(r["plate"], r["cell_line"])].add(r["sample"])
    P = len(C.plates)

    def block(idx, vpools, definition):
        idx = np.flatnonzero(idx) if idx.dtype == bool else idx
        vpools = {(p, l) for p, l in vpools if C.veh_n[p, l] > 0}
        tw = set(C.sample[idx].tolist())
        vw = set().union(*[vsamples[(C.plates[p], C.lines[l])] for p, l in vpools]) if vpools else set()
        tp, vp = int(C.n[idx].sum()), int(sum(C.veh_n[p, l] for p, l in vpools))
        return OrderedDict(
            profiles=tp + vp, treated_profiles=tp, vehicle_profiles=vp,
            treated_wells=len(tw), vehicle_wells=len(vw),
            plates=len(set(C.p[idx].tolist()) | {p for p, _ in vpools}),
            cell_lines=len(set(C.l[idx].tolist()) | {l for _, l in vpools}),
            compounds=len({C.treatments[t][0] for t in set(C.t[idx].tolist())}),
            drug_dose_treatments=len(set(C.t[idx].tolist())),
            conditions_well_by_line=int(len(idx)),
            conditions_drug_dose_line=len({(int(C.t[i]), int(C.l[i])) for i in idx}),
            definition=definition)

    treated_rows = [r for r in rows if not r["vehicle"]]
    all_samples = {r["sample"] for r in rows}
    out = OrderedDict()
    out["selected"] = OrderedDict(
        profiles=int(qc_selected), wells=len(all_samples),
        treated_wells=len({r["sample"] for r in treated_rows}),
        vehicle_wells=len({r["sample"] for r in rows if r["vehicle"]}),
        plates=len({r["plate"] for r in rows}), cell_lines=len({r["cell_line"] for r in rows}),
        compounds=len({r["drug"] for r in treated_rows}),
        drug_dose_treatments=len({(r["drug"], r["dose_uM"]) for r in treated_rows}),
        definition="QC-passing profiles (pass_filter == full) in the selected wells, from obs_metadata")
    out["streamed"] = OrderedDict(profiles=int(stream_counts["profiles_streamed"]),
                                  definition="profile rows read from the expression files for the selected wells")
    out["unique_processed"] = OrderedDict(
        profiles=int(stream_counts["unique_profiles"]),
        duplicates_removed=int(stream_counts["duplicates_removed"]),
        treated_profiles=int(sum(r["n"] for r in treated_rows)),
        vehicle_profiles=int(sum(r["n"] for r in rows if r["vehicle"])),
        definition="distinct cell identifiers scored (signature scores and phase computed)")
    elig_pools = set(zip(C.p.tolist(), C.l.tolist()))
    out["analyzed"] = block(np.ones(len(C.delta), bool), elig_pools,
                            "eligible (well, cell line) conditions (at least 100 treated cells and 100 matched vehicle "
                            "cells) and their matched vehicle pools: every profile here entered a computed change")
    base_pools = {(q, l) for p, ls in fold_lines.items() for l in ls for q in range(P) if q != p}
    ref_pools = set(zip(C.p[used].tolist(), C.l[used].tolist()))
    out["used_for_training"] = block(used, base_pools | ref_pools,
                                     "treated conditions that trained at least one covered held-out prediction, their "
                                     "reference vehicle pools, and the vehicle pools that supplied baselines")
    out["held_out"] = block(covered, set(zip(C.p[covered].tolist(), C.l[covered].tolist())),
                            "covered held-out conditions (scored) and the reference vehicle pools of their own plates")
    out["note"] = ("Leave one plate out: a condition is held out in its own plate's fold and can train the other "
                   "folds, so 'used for training' and 'held out' overlap across folds; within a fold they never do.")
    out["excluded_from_analysis"] = OrderedDict(
        profiles=out["unique_processed"]["profiles"] - out["analyzed"]["profiles"],
        why="in (well, cell line) groups or vehicle pools with fewer than 100 profiles")
    return out


def benchmark_statement(primary, scale):
    """Plain reading: does the model beat the strongest baseline, and does the full data beat less data?"""
    m0, m1, m2 = (primary[m]["value"] for m in (NULL, COMPARATOR, PRIMARY))
    strongest = NULL if m0 <= m1 else COMPARATOR
    lo, hi = primary[f"{PRIMARY}_minus_{strongest}"]["interval_95"]
    vs = ("M2 beats the strongest baseline" if hi < 0 else
          "M2 does not beat the strongest baseline" + (" (it is worse)" if lo > 0 else " (no demonstrated difference)"))
    out = OrderedDict(strongest_baseline=strongest, M2_minus_strongest=primary[f"{PRIMARY}_minus_{strongest}"],
                      reading=vs)
    if scale:
        full = [r for r in scale["cells_per_condition"] if r["cells_per_condition"] == "all"][0]
        small = scale["cells_per_condition"][0]
        lines_full = [r for r in scale["independent_conditions"] if r["training_lines"] == "all"][0]
        lines_small = scale["independent_conditions"][0]
        out["cells_per_condition"] = OrderedDict(
            smallest=small["cells_per_condition"], M2_smallest=small["M2"]["mean"], M2_full=full["M2"]["mean"],
            M1_smallest=small["M1"]["mean"], M1_full=full["M1"]["mean"])
        out["independent_conditions"] = OrderedDict(
            fewest_lines=lines_small["training_lines"], M2_fewest=lines_small["M2"]["mean"],
            M2_full=lines_full["M2"]["mean"], M1_fewest=lines_small["M1"]["mean"], M1_full=lines_full["M1"]["mean"])
    return out


def freeze_checkpoint(rows):
    """M1 means and M2 coefficients per treatment on every plate; line baselines over every vehicle."""
    C = Conditions(rows)
    b_all = C.veh_k.sum(0) / np.maximum(C.veh_n.sum(0), 1)
    treat = []
    for t, (drug, dose) in enumerate(C.treatments):
        m = C.t == t
        b = b_all[C.l[m]]
        bb = (b * b).sum()
        treat.append({"drug": drug, "dose_uM": dose, "conditions": int(m.sum()),
                      "M1_mean_delta_pp": float(C.delta[m].mean()),
                      "M2_r_pp_per_unit_fraction": float((b * C.delta[m]).sum() / bb) if bb > 0 else 0.0})
    lines = [{"cell_line": c, "baseline_cycling_fraction": float(b_all[i]), "vehicle_profiles": int(C.veh_n[:, i].sum())}
             for i, c in enumerate(C.lines)]
    return OrderedDict(format=CHECKPOINT_FORMAT, experiment_id="qhl-tahoe-cell-state-1", revision=tr.REVISION,
                       state="cycling (S or G2/M), Tirosh 2016 signature, Seurat rule",
                       models={"M1": "predicted delta = M1_mean_delta_pp",
                               "M2": "predicted delta = M2_r_pp_per_unit_fraction x baseline_cycling_fraction"},
                       treatments=treat, cell_lines=lines)


# --------------------------------------------------------------------------- run and report

def _strip(result):
    return {k: v for k, v in result.items() if not k.startswith("_")}


def _json_safe(x):
    if isinstance(x, dict):
        return {str(k): _json_safe(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_json_safe(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return None if math.isnan(float(x)) or math.isinf(float(x)) else float(x)
    if isinstance(x, np.integer):
        return int(x)
    return x


def write_local_conditions(rows, meta):
    LOCAL_DIR.mkdir(parents=True, exist_ok=True)
    with gzip.open(CONDITIONS_PATH, "wt") as f:
        json.dump({"meta": meta, "rows": rows}, f)


def read_local_conditions(path=CONDITIONS_PATH):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def write_local_predictions(res, samples):
    out = prediction_records(res)
    with gzip.open(PREDICTIONS_PATH, "wt") as f:
        json.dump(out, f)
    return out


def prediction_records(res):
    P = res["_predictions"]
    C, preds, covered, rep, ntrain = P["C"], P["preds"], P["covered"], P["replicate"], P["ntrain"]
    out = []
    for i in range(len(C.delta)):
        out.append({"sample": C.sample[i], "plate": C.plates[C.p[i]], "drug": C.treatments[C.t[i]][0],
                    "dose_uM": C.treatments[C.t[i]][1], "cell_line": C.lines[C.l[i]],
                    "n_treated": int(C.n[i]), "n_vehicle": int(C.vn[i]), "measured_delta_pp": float(C.delta[i]),
                    "covered": bool(covered[i]), "training_conditions": int(ntrain[i]),
                    "training_wells": int(P["footprint"]["wells"][i]), "training_plates": int(P["footprint"]["plates"][i]),
                    "training_cell_lines": int(P["footprint"]["cell_lines"][i]),
                    "training_treated_profiles": int(P["footprint"]["treated_profiles"][i]),
                    "target_line_in_training": bool(P["footprint"]["target_line_conditions"][i]),
                    "baseline": _json_safe(P["base"][C.p[i], C.l[i]]),
                    "replicate_delta_pp": _json_safe(rep[i]),
                    **{m: _json_safe(preds[m][i]) for m in MODELS}})
    return out


def verify_against_obs(rows, qc):
    """Streamed profiles per (well, cell line) must equal the QC-passing counts in obs_metadata."""
    got = defaultdict(int)
    for r in rows:
        got[(r["sample"], r["cell_line"])] += r["n"]
    bad = []
    for (s, c), n in got.items():
        want = qc.get(s, {}).get(c, 0)
        if want != n:
            bad.append((s, c, n, want))
    missing = [(s, c) for s in {k[0] for k in got} for c, n in qc.get(s, {}).items() if (s, c) not in got and n]
    return {"conditions_checked": len(got), "mismatched": len(bad), "missing": len(missing),
            "examples": bad[:5] + missing[:5]}


def phase_agreement(cells_dir=CELLS_DIR):
    """Share of streamed profiles whose phase equals the provider's obs_metadata phase (implementation check)."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    mine = read_cells(cells_dir, columns=("cell", "sample", "phase"))
    wanted = pa.array(sorted(set(pc.cast(mine.column("sample"), "string").to_pylist())))
    codes, phases = [], []
    f = pq.ParquetFile(tr.META_DIR / "obs_metadata.parquet")
    for g in range(f.num_row_groups):
        t = f.read_row_group(g, columns=["sample", "BARCODE_SUB_LIB_ID", "phase", "pass_filter"])
        keep = pc.and_(pc.is_in(t.column("sample"), value_set=wanted),
                       pc.equal(pc.cast(t.column("pass_filter"), "string"), "full"))
        t = t.filter(keep)
        if t.num_rows:
            codes.append(barcode_codes(t.column("BARCODE_SUB_LIB_ID").combine_chunks()))
            # G1 -> 0, S -> 1, G2M -> 2, anything else -> 3, without materialising Python strings
            idx = pc.index_in(pc.cast(t.column("phase"), "string"), value_set=pa.array(["G1", "S", "G2M"]))
            phases.append(pc.fill_null(idx, 3).to_numpy(zero_copy_only=False).astype(np.int8))
        del t
    codes, theirs = np.concatenate(codes), np.concatenate(phases)
    del phases
    order = np.argsort(codes)
    codes, theirs = codes[order], theirs[order]
    mc = mine.column("cell").to_numpy()
    pos = np.searchsorted(codes, mc)
    found = (pos < len(codes)) & (codes[np.minimum(pos, len(codes) - 1)] == mc)
    same = theirs[pos[found]] == mine.column("phase").to_numpy()[found]
    cyc_m = np.isin(mine.column("phase").to_numpy()[found], (1, 2))
    cyc_t = np.isin(theirs[pos[found]], (1, 2))
    return {"profiles_compared": int(found.sum()), "not_found_in_obs": int((~found).sum()),
            "same_phase": float(same.mean()), "same_cycling_call": float((cyc_m == cyc_t).mean())}


def command_run(args):
    import pyarrow.compute as pc  # noqa: F401
    plan = load_plan()
    samples = tr.sample_table()
    chosen = select_wells(samples)
    qc = tr.qc_counts()["by_sample_cell_line"]
    print("reading per-cell scores ...")
    cells = read_cells()
    rows, stream_counts = aggregate(cells, samples)
    del cells
    rows = [r for r in rows if r["sample"] in chosen]
    check = verify_against_obs(rows, qc)
    if check["mismatched"] or check["missing"]:
        raise SystemExit(f"streamed profiles do not match obs_metadata: {check}")
    write_local_conditions(rows, {"revision": tr.REVISION, **stream_counts})
    res = analyze(rows, plan, n_boot=args.draws, log=print)
    preds = write_local_predictions(res, samples)
    profiles, reconciliation = profile_counts(rows, res, stream_counts,
                                              sum(sum(qc.get(n, {}).values()) for n in chosen), check)
    print("phase agreement with the provider's labels ...")
    agreement = phase_agreement()
    checkpoint = freeze_checkpoint(rows)
    ck_blob = json.dumps(_json_safe(checkpoint), indent=1).encode() + b"\n"
    CHECKPOINT_PATH.write_bytes(ck_blob)
    out = OrderedDict(
        format=RESULT_FORMAT, experiment_id=plan["experiment_id"], run_utc=utc_now(), git_head=git_head(),
        plan_sha256=sha256_bytes(PLAN_PATH.read_bytes()),
        addendum_sha256=sha256_bytes(ADDENDUM_PATH.read_bytes()),
        code_sha256={f: sha256_bytes((ROOT / "src" / f).read_bytes()) for f in ("cell_state.py", "tahoe_release.py")},
        release={"repository": tr.DATASET_URL, "revision": tr.REVISION, "license": tr.LICENSE},
        control_genes_sha256=sha256_bytes(CONTROLS_PATH.read_bytes()),
        selection=selection_summary(samples, chosen, qc), profiles=profiles,
        profile_reconciliation=reconciliation, **_strip(res),
        phase_agreement_with_provider=agreement,
        frozen_checkpoint={"path": str(CHECKPOINT_PATH.relative_to(ROOT)), "sha256": sha256_bytes(ck_blob)},
        example=example_from_predictions(rows, preds))
    out = _json_safe(out)
    RESULT_PATH.write_text(json.dumps(out, indent=1) + "\n")
    RESULT_MD.write_text(markdown(out, plan))
    EXAMPLE_PATH.write_text(json.dumps(out["example"], indent=1) + "\n")
    print(json.dumps({"decision": out["primary"]["decision"], "profiles_analyzed": profiles["analyzed"],
                      "wrote": [str(RESULT_PATH), str(RESULT_MD), str(EXAMPLE_PATH), str(CHECKPOINT_PATH)]}, indent=1))
    return 0


def profile_counts(rows, res, stream_counts, qc_selected, check):
    """The registered profile counts and the addendum's reconciliation (they must agree)."""
    C = res["_predictions"]["C"]
    eligible_wells = set(C.sample.tolist())
    eligible_vehicle = {(C.plates[p], C.lines[l]) for p, l in zip(C.p, C.l)}
    analyzed_treated = int(C.n.sum())
    analyzed_vehicle = int(sum(r["n"] for r in rows if r["vehicle"] and (r["plate"], r["cell_line"]) in eligible_vehicle))
    plates_per_treatment = defaultdict(set)
    for i in range(len(C.delta)):
        plates_per_treatment[C.treatments[C.t[i]]].add(C.plates[C.p[i]])
    profiles = OrderedDict(
        qc_passing_in_selection=int(qc_selected),
        streamed=stream_counts["profiles_streamed"], duplicates_removed=stream_counts["duplicates_removed"],
        unique_scored=stream_counts["unique_profiles"],
        analyzed=analyzed_treated + analyzed_vehicle, analyzed_treated=analyzed_treated,
        analyzed_vehicle=analyzed_vehicle,
        analyzed_definition="unique QC-passing profiles whose state entered an eligible condition's treated or "
                            "matched-vehicle fraction, and so a computed change",
        treated_wells_behind_analyzed=len(eligible_wells),
        vehicle_wells_behind_analyzed=len({r["sample"] for r in rows if r["vehicle"]
                                           and (r["plate"], r["cell_line"]) in eligible_vehicle}),
        plates=len({C.plates[p] for p in C.p}),
        treatments_on_two_or_more_plates=sum(1 for v in plates_per_treatment.values() if len(v) >= 2),
        obs_check=check)
    P = res["_predictions"]
    reconciliation = reconcile_profiles(rows, C, P["covered"], P["used"], P["fold_lines"], stream_counts, qc_selected)
    assert reconciliation["analyzed"]["profiles"] == profiles["analyzed"], "reconciliation disagrees"
    assert reconciliation["unique_processed"]["profiles"] == stream_counts["unique_profiles"]
    return profiles, reconciliation


def example_from_predictions(rows, preds):
    """The pre-registered example's measured counts, distributions and held-out predictions."""
    ex = EXAMPLE
    plates = list(ex["wells"])
    out = OrderedDict(drug=ex["drug"], dose_uM=ex["dose_uM"], cell_line=ex["cell_line"], cell_name=ex["cell_name"],
                      source=tr.PINNED_URL, experiments=[])
    for plate in plates:
        smp = ex["wells"][plate]
        t = [r for r in rows if r["sample"] == smp and r["cell_line"] == ex["cell_line"]]
        v = [r for r in rows if r["plate"] == plate and r["vehicle"] and r["cell_line"] == ex["cell_line"]]
        p = [q for q in preds if q["sample"] == smp and q["cell_line"] == ex["cell_line"]]
        out["experiments"].append(OrderedDict(
            plate=plate, treated_well=smp, vehicle_wells=sorted(r["sample"] for r in v),
            treated={k: t[0][k] for k in ("n", "G1", "S", "G2M", "Undecided", "hist_s", "hist_g2m")} if t else None,
            vehicle={k: (sum(r[k] for r in v) if k not in ("hist_s", "hist_g2m")
                         else np.sum([r[k] for r in v], axis=0).tolist()) for k in
                     ("n", "G1", "S", "G2M", "Undecided", "hist_s", "hist_g2m")} if v else None,
            held_out_prediction=({k: p[0].get(k) for k in ("measured_delta_pp", "covered", "training_conditions",
                                                            "training_wells", "training_plates", "training_cell_lines",
                                                            "training_treated_profiles", "target_line_in_training",
                                                            "baseline", "replicate_delta_pp") + MODELS}
                                 if p else None),
            absolute_error_pp=({m: (abs(p[0][m] - p[0]["measured_delta_pp"]) if p[0][m] is not None else None)
                                for m in MODELS} if p else None),
            training_status=(OrderedDict(
                compound_and_dose=(f"in training: {p[0].get('training_conditions', 0)} conditions of the same drug "
                                   f"and dose in {p[0].get('training_cell_lines', 0)} other cell lines, "
                                   f"{p[0].get('training_wells', 0)} wells on {p[0].get('training_plates', 0)} other "
                                   "plate(s)") if p[0].get("training_conditions") else "not in training",
                cell_line=("not in training conditions for this treatment (left out); its baseline comes from "
                           "parallel vehicle controls on the other plates" if not p[0].get("target_line_in_training")
                           else "IN TRAINING (should not happen)"),
                condition="not in training (its own plate and its own cell line were left out)",
                frozen_checkpoint="the frozen checkpoint was refitted on every selected plate, so the compound, the "
                                  "cell line and this condition are all in its training") if p else None)))
    out["histogram_edges"] = HIST_EDGES.tolist()
    blob = json.dumps(out["experiments"], sort_keys=True).encode()
    out["measured_sha256"] = sha256_bytes(json.dumps([{k: e[k] for k in ("plate", "treated", "vehicle")}
                                                      for e in out["experiments"]], sort_keys=True).encode())
    out["all_sha256"] = sha256_bytes(blob)
    return out


def _f(x, d=2):
    return "n/a" if x is None else f"{x:.{d}f}"


def _iv(s, d=2):
    if not s or s.get("interval_95") is None:
        return _f(s.get("value") if s else None, d)
    lo, hi = s["interval_95"]
    return f"{s['value']:.{d}f} ({lo:.{d}f} to {hi:.{d}f})"


def markdown(r, plan):
    c, p, ref = r["counts"], r["primary"], r["references"]
    pr = r["profiles"]
    lines = [
        "# Tahoe-100M cell-state task 1: result (development)", "",
        f"Question: {plan['question']}", "",
        f"**Decision (pre-registered rule): {p['decision']}.** {'; '.join(p['decision_reasons'])}.", "",
        f"Release: [{tr.REPO} at {tr.REVISION[:7]}]({tr.PINNED_URL}) (CC0). State: RNA-derived cycling fraction "
        "(S or G2/M; Tirosh et al. 2016 signature, Seurat rule). Change: treated minus matched vehicle, in "
        "percentage points (pp).", "",
        "## Profiles", "",
        f"QC-passing profiles in the selection {pr['qc_passing_in_selection']:,}; streamed {pr['streamed']:,}; "
        f"duplicates removed {pr['duplicates_removed']:,}; **analyzed {pr['analyzed']:,}** "
        f"({pr['analyzed_treated']:,} treated, {pr['analyzed_vehicle']:,} vehicle) from "
        f"{pr['treated_wells_behind_analyzed']} treated wells and {pr['vehicle_wells_behind_analyzed']} vehicle wells "
        f"on {pr['plates']} plates; {pr['treatments_on_two_or_more_plates']} treatments were repeated on two or more "
        "plates.", "",
        "## Profile reconciliation", "",
        "| Stage | Profiles | Treated / vehicle profiles | Treated / vehicle wells | Plates | Cell lines | Compounds | "
        "Drug-dose treatments | Conditions (well x line) |", "|---|---:|---|---|---:|---:|---:|---:|---:|"]
    rec = r["profile_reconciliation"]
    for name in ("selected", "streamed", "unique_processed", "analyzed", "used_for_training", "held_out"):
        b = rec[name]
        g = lambda k: f"{b[k]:,}" if isinstance(b.get(k), int) else "—"  # noqa: E731
        tv = (f"{b['treated_profiles']:,} / {b['vehicle_profiles']:,}" if "treated_profiles" in b else "—")
        tw = (f"{b['treated_wells']:,} / {b['vehicle_wells']:,}" if "treated_wells" in b else "—")
        lines.append(f"| {name.replace('_', ' ')} | {g('profiles')} | {tv} | {tw} | {g('plates')} | {g('cell_lines')} "
                     f"| {g('compounds')} | {g('drug_dose_treatments')} | {g('conditions_well_by_line')} |")
    lines += ["", rec["note"], f"Excluded from analysis: {rec['excluded_from_analysis']['profiles']:,} profiles "
              f"({rec['excluded_from_analysis']['why']}).", "",
        "## Primary: held-out plates", "",
        f"Eligible conditions {c['eligible_conditions']:,}; covered {c['covered_conditions']:,} "
        f"(coverage {100 * c['coverage']:.1f}%); {c['treatments_covered']} treatments; {c['cell_lines_covered']} cell "
        "lines. Mean absolute error in pp (treatment-macro; 95% two-way bootstrap interval):", "",
        "| Model | MAE (pp) |", "|---|---|"]
    lines[-2:] = ["| Model | MAE (pp) | minus no change (M0) | minus drug and dose (M1) |", "|---|---|---|---|"]
    for m in MODELS:
        d0 = "—" if m == NULL else _iv(p.get(f"{m}_minus_{NULL}"), 3) if p.get(f"{m}_minus_{NULL}") else "—"
        d1 = "—" if m in (NULL, COMPARATOR) else _iv(p.get(f"{m}_minus_{COMPARATOR}"), 3)
        if m == COMPARATOR:
            d0 = _iv(p[f"{COMPARATOR}_minus_{NULL}"], 3)
        lines.append(f"| {m} | {_iv(p[m])} | {d0} | {d1} |")
    bs = r.get("benchmark_statement", {})
    lines += ["", f"Same {c['covered_conditions']:,} held-out conditions for every model. Strongest baseline: "
              f"{bs.get('strongest_baseline')}. **{bs.get('reading', '')}.**"]
    lines += ["",
              f"M2 minus M1: **{_iv(p[f'{PRIMARY}_minus_{COMPARATOR}'], 3)}**. "
              f"M1 minus M0: {_iv(p[f'{COMPARATOR}_minus_{NULL}'], 3)} ({p['drug_dose_vs_no_change']}). "
              f"M2b minus M1: {_iv(p[f'M2b_slope_minus_{COMPARATOR}'], 3)}.", "",
              f"References: the same condition measured on another plate {_iv(ref['replicate_measurement'])} pp "
              f"on {ref['replicate_measurement']['conditions']:,} conditions (models there: "
              + ", ".join(f"{m.split('_')[0]} {_f(v)}" for m, v in
                          ref["replicate_measurement"]["models_on_same_conditions"].items())
              + f"); sampling floor {_f(ref['sampling_floor'])} pp; mean absolute measured change "
              f"{_f(ref['mean_absolute_measured_change'])} pp.", "",
              "## Inputs at prediction time", ""]
    for k, v in r["prediction_time_inputs"].items():
        lines.append(f"- {k.replace('_', ' ')}: {v}")
    tp = r["training_per_prediction"]
    lines += ["", "Training behind one held-out prediction (median, min to max): "
              + "; ".join(f"{k.replace('_', ' ')} {v['median']:,.0f} ({v['min']:,} to {v['max']:,})"
                          for k, v in tp.items()) + ".", "",
              "## Do the same control wells supply a predictor and the subtracted reference?", ""]
    co = r["control_overlap"]
    tc = co["training_conditions"]
    sh = tc["share_of_baseline_profiles_from_the_conditions_own_reference_wells"]
    lines += [f"- Held-out targets: no. {co['held_out_targets']['why']} "
              f"({co['held_out_targets']['predictions_checked']:,} predictions checked).",
              f"- Training conditions: yes. {tc['what']} {tc['uses_with_shared_wells']:,} of {tc['training_uses']:,} "
              f"training uses; the shared wells are {100 * sh['mean']:.1f}% of a baseline's vehicle profiles on "
              f"average ({100 * sh['min']:.1f}% to {100 * sh['max']:.1f}%)." if sh else "- Training conditions: none.",
              "", f"**{r['disjoint_control_sensitivity']['label']}**", "",
              "| Predictor wells | Covered | M0 | M1 | M2 | M2b | M2 - M1 | M2 - M0 |", "|---|---:|---|---|---|---|---|---|"]
    for a in r["disjoint_control_sensitivity"]["assignments"]:
        lines.append(f"| {a['predictor_wells']} | {a['covered_conditions']:,} | {_f(a[NULL]['value'])} | "
                     f"{_f(a[COMPARATOR]['value'])} | {_f(a[PRIMARY]['value'])} | {_f(a['M2b_slope']['value'])} | "
                     f"{_iv(a[f'{PRIMARY}_minus_{COMPARATOR}'], 3)} | {_iv(a[f'{PRIMARY}_minus_{NULL}'], 3)} |")
    lines += ["", "Wells in both roles: " + ", ".join(str(a["wells_in_both_roles"])
                                                     for a in r["disjoint_control_sensitivity"]["assignments"]) + ".",
              "",
              "## Across experiments (held-out plates)", "",
              "| Plate | Conditions | M0 | M1 | M2 |", "|---|---:|---|---|---|"]
    for k, v in r["secondary"].items():
        if k.startswith("plate:"):
            lines.append(f"| {k[6:]} | {v['conditions']:,} | {_f(v[MODELS[0]])} | {_f(v[MODELS[1]])} | "
                         f"{_f(v[MODELS[2]])} |")
    lines += ["", "## Scale", "", "Cells per training condition (same held-out conditions; mean of 5 seeds; wells, "
              "plates and lines unchanged):", "",
              "| Cells per condition | Treated profiles behind a prediction | M0 | M1 | M2 |", "|---|---:|---|---|---|"]
    for row in r["scale"]["cells_per_condition"]:
        lines.append(f"| {row['cells_per_condition']} | {_f(row['profiles_per_prediction']['mean'], 0)} | "
                     f"{_f(row['M0']['mean'])} | {_f(row['M1']['mean'])} | {_f(row['M2']['mean'])} |")
    lines += ["", "Independent training conditions (cell lines per treatment, all their cells):", "",
              "| Training lines | Treated profiles | Wells | Plates | Lines | M0 | M1 | M2 |",
              "|---|---:|---:|---:|---:|---|---|---|"]
    for row in r["scale"]["independent_conditions"]:
        lines.append(f"| {row['training_lines']} | {_f(row['profiles_per_prediction']['mean'], 0)} | "
                     f"{_f((row.get('wells_per_prediction') or {}).get('mean'), 0)} | "
                     f"{_f((row.get('plates_per_prediction') or {}).get('mean'), 0)} | "
                     f"{_f((row.get('cell_lines_per_prediction') or {}).get('mean'), 0)} | "
                     f"{_f(row['M0']['mean'])} | {_f(row['M1']['mean'])} | {_f(row['M2']['mean'])} |")
    full = r["scale"]["full_training_profiles_per_held_out_plate"]
    lines += ["", f"Full training set per held-out plate: {min(full.values()):,.0f} to {max(full.values()):,.0f} "
              "profiles.", "", "## Secondary (descriptive)", "", "| Subset | Conditions | M1 | M2 | M2 - M1 |",
              "|---|---:|---|---|---|"]
    for k, v in r["secondary"].items():
        if k.startswith("plate:"):
            continue
        m1 = v[COMPARATOR]["value"] if isinstance(v[COMPARATOR], dict) else v[COMPARATOR]
        m2 = v[PRIMARY]["value"] if isinstance(v[PRIMARY], dict) else v[PRIMARY]
        lines.append(f"| {k} | {v['conditions']:,} | {_f(m1)} | {_f(m2)} | {_iv(v['M2_minus_M1'], 3)} |")
    ctl = r["controls"]
    lines += ["", "## Controls", "",
              f"- Baselines permuted among lines ({ctl['permuted_baseline']['permutations']}): M2 minus M1 "
              f"{ctl['permuted_baseline']['M2_minus_M1_mean']:+.3f} pp (range {ctl['permuted_baseline']['min']:+.3f} "
              f"to {ctl['permuted_baseline']['max']:+.3f}).",
              f"- Planted composition effect: M1 {_f(ctl['planted']['M1'])}, M2 {_f(ctl['planted']['M2'])}; M2 minus "
              f"M1 {_iv(ctl['planted']['M2_minus_M1'], 3)} pp.",
              f"- Phase agreement with the provider's labels: {100 * r['phase_agreement_with_provider']['same_phase']:.1f}% "
              f"same phase, {100 * r['phase_agreement_with_provider']['same_cycling_call']:.1f}% same cycling call "
              f"({r['phase_agreement_with_provider']['profiles_compared']:,} profiles).", "",
              "## Example (chosen before outcomes)", ""]
    ex = r.get("example") or {}
    lines.append(f"{ex.get('drug')} at {ex.get('dose_uM')} uM in {ex.get('cell_name')} ({ex.get('cell_line')}); "
                 f"[pinned release]({ex.get('source')}).")
    lines += ["", "| Plate | Treated well | Treated cells | Vehicle wells | Vehicle cells | Measured (pp) | "
              "M1 (pp) | M2 (pp) | abs. error M0 / M1 / M2 (pp) | Training behind it |", "|---|---|---:|---|---:|---|---|---|---|---|"]
    for e in ex.get("experiments", []):
        h, a = e.get("held_out_prediction") or {}, e.get("absolute_error_pp") or {}
        lines.append(f"| {e['plate']} | {e['treated_well']} | {(e.get('treated') or {}).get('n', 0):,} | "
                     f"{', '.join(e['vehicle_wells'])} | {(e.get('vehicle') or {}).get('n', 0):,} | "
                     f"{_f(h.get('measured_delta_pp'))} | {_f(h.get(COMPARATOR))} | {_f(h.get(PRIMARY))} | "
                     f"{_f(a.get(NULL))} / {_f(a.get(COMPARATOR))} / {_f(a.get(PRIMARY))} | "
                     f"{h.get('training_conditions', 0)} conditions, {h.get('training_wells', '—')} wells, "
                     f"{h.get('training_plates', '—')} plate(s), {h.get('training_cell_lines', '—')} lines |")
    st = next((e["training_status"] for e in ex.get("experiments", []) if e.get("training_status")), None)
    if st:
        lines += ["", "Training status of the held-out predictions:", ""] + [f"- {k.replace('_', ' ')}: {v}"
                                                                          for k, v in st.items()]
    lines += ["",
              "## Reading", "",
              "Development result on one study. Frozen checkpoint: "
              f"`{r['frozen_checkpoint']['path']}` (sha256 {r['frozen_checkpoint']['sha256'][:12]}…), reserved for "
              "the independent test named in the plan.", ""]
    return "\n".join(lines)


# --------------------------------------------------------------------------- example import

def example_wells(samples):
    wells = set(EXAMPLE["wells"].values())
    for plate in EXAMPLE["wells"]:
        wells |= {n for n, s in samples.items() if s["plate"] == plate and s["vehicle"]}
    return wells


def command_example(args):
    """Stream only the example's wells from the pinned release and reproduce its measured numbers."""
    plan = load_plan()
    tr.fetch_metadata()
    samples = tr.sample_table()
    wells = example_wells(samples)
    command_stream(args, wanted=wells, out_dir=EXAMPLE_LOCAL)
    cells = read_cells(EXAMPLE_LOCAL)
    rows, counts = aggregate(cells, samples)
    record = json.loads(EXAMPLE_PATH.read_text()) if EXAMPLE_PATH.exists() else None
    preds = []
    if record:
        for e in record["experiments"]:
            if e.get("held_out_prediction"):
                preds.append({"sample": e["treated_well"], "cell_line": EXAMPLE["cell_line"],
                              **e["held_out_prediction"]})
    mine = example_from_predictions(rows, preds)
    ok = record is not None and mine["measured_sha256"] == record["measured_sha256"]
    (LOCAL_DIR / "example-local.json").write_text(json.dumps(_json_safe(mine), indent=1))
    print(json.dumps({"wells": sorted(wells), "profiles": counts, "measured_matches_committed": ok,
                      "measured_sha256": mine["measured_sha256"]}, indent=1))
    return 0 if ok else 1


# --------------------------------------------------------------------------- synthetic rehearsal

def synthetic_rows(scenario="composition", seed=0, plates=4, treatments=40, lines=30, cells=400, noise=1.0):
    """Counts for a design like Tahoe's: every treatment on two plates, all lines in every well, 2 vehicle wells.

    composition: delta = r_t x b_l (composition matters); additive: delta = a_t (it does not); none: 0.
    """
    rng = np.random.default_rng(seed)
    base = rng.uniform(0.15, 0.6, lines)
    rows = []
    for p in range(plates):
        for w in range(2):
            for l in range(lines):
                n = int(rng.integers(cells // 2, cells * 2))
                k = rng.binomial(n, base[l])
                rows.append({"sample": f"v{p}_{w}", "plate": f"plate{p + 1}", "drug": tr.VEHICLE, "dose_uM": 0.0,
                             "vehicle": True, "cell_line": f"L{l:02d}", "n": n, "G1": n - k, "S": k // 3,
                             "G2M": k - k // 3, "Undecided": 0})
    effect = rng.uniform(-0.8, 0.3, treatments)
    for t in range(treatments):
        for p in (t % plates, (t + 1) % plates):
            for l in range(lines):
                if scenario == "composition":
                    pt = base[l] * (1 + effect[t])
                elif scenario == "additive":
                    pt = base[l] + 0.4 * effect[t] * 0.4
                else:
                    pt = base[l]
                pt = float(np.clip(pt + rng.normal(0, 0.01 * noise), 0.01, 0.99))
                n = int(rng.integers(cells // 2, cells * 2))
                k = rng.binomial(n, pt)
                rows.append({"sample": f"t{t}_{p}", "plate": f"plate{p + 1}", "drug": f"D{t:02d}", "dose_uM": 0.5,
                             "vehicle": False, "cell_line": f"L{l:02d}", "n": n, "G1": n - k, "S": k // 2,
                             "G2M": k - k // 2, "Undecided": 0})
    return rows


def command_rehearse(args):
    plan = load_plan()
    out = {}
    for scenario in ("composition", "additive", "none"):
        r = analyze(synthetic_rows(scenario, seed=1), plan, n_boot=args.draws, log=None, scale=False,
                    controls=False)
        out[scenario] = {"decision": r["primary"]["decision"],
                         "M2_minus_M1": r["primary"][f"{PRIMARY}_minus_{COMPARATOR}"],
                         "M1_minus_M0": r["primary"][f"{COMPARATOR}_minus_{NULL}"]}
    print(json.dumps(_json_safe(out), indent=1))
    ok = (out["composition"]["decision"] == "baseline composition helps"
          and out["additive"]["decision"] != "baseline composition helps")
    return 0 if ok else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("select")
    for name in ("reference", "stream", "example"):
        s = sub.add_parser(name)
        s.add_argument("--workers", type=int, default=6)
    s = sub.add_parser("run")
    s.add_argument("--draws", type=int, default=None)
    s = sub.add_parser("rehearse")
    s.add_argument("--draws", type=int, default=300)
    args = ap.parse_args(argv)
    return {"select": command_select, "reference": command_reference, "stream": command_stream,
            "run": command_run, "example": command_example, "rehearse": command_rehearse}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
