"""Profile-level stage of cycle-response-1: a denoising autoencoder trained on streamed single-cell profiles.

One command, the same on a CPU or a GPU:

    python src/cycle_pretrain.py train --shards 64 --out runs/pilot          # first 64 files of the fixed order
    python src/cycle_pretrain.py train --hours 1 --device cuda --out runs/gpu   # as many files as fit in an hour
    python src/cycle_pretrain.py train --shards 256 --out runs/pilot         # resumes: files 65-256 only

What it measures, written to <out>/report.json and into every checkpoint: unique profiles trained, wall
time, data-loading and optimiser time separately, profiles per hour, peak memory (GPU and host), and, with
--usd-per-hour, cost per million profiles including data loading.

Data. Tahoe-100M expression files at the pinned revision, read over HTTPS in bounded chunks (two row groups
at a time); nothing but the checkpoint is written to disk. Files are taken in a fixed pseudo-random order,
so any prefix is a representative slice and a longer run continues a shorter one. Profiles of reserved
scaffolds or reserved donors are skipped, so the encoder never sees a held-out drug or cell line.

Counting. A profile is counted once, when the file that holds it has been trained on; a second pass over
the same file adds to ``profile_passes`` and not to ``unique_profiles``.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import resource
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import tahoe_release as tr  # noqa: E402

EXPERIMENT = "cycle-response-1"
EXP_DIR = ROOT / "experiments" / EXPERIMENT
SPEC_PATH = EXP_DIR / "pretrain.json"
SPLITS_PATH = EXP_DIR / "splits.json"
FORMAT = "qhl-cycle-pretrain-checkpoint/1"
PANEL_SIZE, HIDDEN, LATENT = 2048, 512, 64
BATCH, MASK_SHARE, LR = 2048, 0.25, 1e-3
GROUP = 8                      # default files decoded in parallel; a checkpoint is written between groups
VALIDATION_MOD = 50            # one profile in 50 (by cell identifier) is held out of training for the loss
COLUMNS = ("genes", "expressions", "sample", "BARCODE_SUB_LIB_ID", "cell_line_id")


def utc_now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def shard_rank(path: str) -> str:
    return hashlib.sha256(f"{EXPERIMENT}|shard|{path}".encode("utf-8")).hexdigest()


def peak_rss_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


# --------------------------------------------------------------------------- the specification

def command_spec(args):
    """Write experiments/cycle-response-1/pretrain.json: the gene panel and the fixed file order."""
    import cell_state as cs
    feats = json.loads(Path(args.features).read_text(encoding="utf-8"))
    arrays = np.load(Path(args.features).with_suffix(".npz"))
    by_symbol, _ = cs.gene_tokens()
    union = sorted({i for members in feats["pathway_members"].values() for i in members})
    usable = [(float(arrays["gene_sd"][i]), feats["panel_genes"][i]) for i in union
              if len(by_symbol.get(feats["panel_genes"][i], [])) == 1]
    usable.sort(key=lambda t: (-t[0], t[1]))
    panel = sorted(g for _, g in usable[:PANEL_SIZE])
    shards = sorted(tr.list_shards(), key=lambda s: shard_rank(s["path"]))
    footers = json.loads((tr.CACHE / "footers.json").read_text())
    spec = {
        "format": "qhl-cycle-pretrain-spec/1", "experiment_id": EXPERIMENT,
        "study": "Tahoe-100M", "revision": tr.REVISION, "license": tr.LICENSE,
        "panel": {"rule": f"the {PANEL_SIZE} MSigDB Hallmark genes with the largest standard deviation across "
                          "DepMap 24Q4 models that are not Tahoe cell lines, among genes with one Tahoe token",
                  "genes": panel, "tokens": [by_symbol[g][0] for g in panel]},
        "input": "log1p(10,000 x count / total counts of the cell) on the panel genes",
        "model": {"kind": "denoising autoencoder", "layers": [PANEL_SIZE, HIDDEN, LATENT, HIDDEN, PANEL_SIZE],
                  "mask_share": MASK_SHARE, "batch": BATCH, "optimiser": "AdamW", "learning_rate": LR},
        "order": {"rule": "expression files sorted by sha256('cycle-response-1|shard|<path>')",
                  "files_in_release": len(shards), "rows_in_release": tr.N_ROWS,
                  "benchmark_slice": "the first 256 files of this order (listed below); a timed run takes as "
                                     "long a prefix as fits",
                  "first_256": [{"path": s["path"], "bytes": s["size"], "sha256": s["sha256"],
                                 "rows": footers[s["path"]]["rows"]} for s in shards[:256]]},
        "filter": "profiles of reserved scaffolds or reserved donors (splits.json) are skipped; one profile in "
                  f"{VALIDATION_MOD}, by cell identifier, is held out to measure the loss",
    }
    first = spec["order"]["first_256"]
    spec["order"]["first_256_rows"] = sum(s["rows"] for s in first)
    spec["order"]["first_256_bytes"] = sum(s["bytes"] for s in first)
    SPEC_PATH.write_text(json.dumps(spec, indent=1) + "\n", encoding="utf-8")
    print(f"panel {len(panel)} genes; first 256 files: {spec['order']['first_256_rows']:,} rows, "
          f"{spec['order']['first_256_bytes'] / 1e9:.1f} GB")
    return 0


def ordered_shards(spec, need):
    """The first ``need`` files of the fixed order (from the spec, or the whole release list beyond 256)."""
    first = [{"path": s["path"], "size": s["bytes"], "sha256": s["sha256"]} for s in spec["order"]["first_256"]]
    if need is not None and need <= len(first):
        return first[:need]
    shards = sorted(tr.list_shards(), key=lambda s: shard_rank(s["path"]))
    if [s["path"] for s in shards[:len(first)]] != [s["path"] for s in first]:
        raise ValueError("the release's file list does not reproduce the frozen order")
    return shards if need is None else shards[:need]


# --------------------------------------------------------------------------- data

class Source:
    """Decodes expression files into sparse panel features for the profiles that may be trained on."""

    def __init__(self, spec, splits):
        http = tr.Http()
        tr.META_DIR.mkdir(parents=True, exist_ok=True)
        name = "sample_metadata.parquet"
        sha, size = tr.METADATA[name]
        http.download(f"metadata/{name}", tr.META_DIR / name, sha, size)
        self.http = http
        samples = tr.sample_table()
        drug_split = {n: d["split"] for n, d in splits["drugs"].items()}
        line_split = {n: c["split"] for n, c in splits["cell_lines"].items()}
        self.sample_ok = {n: bool(s["vehicle"] or drug_split.get(s["drug"], "excluded").startswith("dev"))
                          for n, s in samples.items()}
        self.line_ok = {n: s.startswith("dev") for n, s in line_split.items()}
        tokens = np.asarray(spec["panel"]["tokens"], dtype=np.int64)
        self.lookup = np.full(int(max(70000, tokens.max() + 1)), -1, dtype=np.int32)
        self.lookup[tokens] = np.arange(len(tokens), dtype=np.int32)
        self.lock = threading.Lock()
        self.seconds = 0.0             # thread-seconds spent downloading, decoding and featurising
        self.footer_cache = {}

    def footer(self, shard):
        size = shard["size"]
        tail = self.http.get(shard["path"], max(0, size - 262144), size)
        out = tr.parse_footer(tail, size)
        if isinstance(out, int):
            out = tr.parse_footer(self.http.get(shard["path"], size - out, size), size)
        return out

    def featurise(self, table):
        import cell_state as cs
        import pyarrow as pa
        import pyarrow.compute as pc
        n_all = table.num_rows
        keep = np.array([self.sample_ok.get(s, False) for s in table.column("sample").to_pylist()]) & \
            np.array([self.line_ok.get(c, False) for c in table.column("cell_line_id").cast(pa.string()).to_pylist()])
        table = table.filter(pa.array(keep))
        n = table.num_rows
        if n == 0:
            return None, n_all
        genes = table.column("genes").combine_chunks()
        lengths = pc.list_value_length(genes).to_numpy(zero_copy_only=False).astype(np.int64)
        tokens = pc.list_flatten(genes).to_numpy(zero_copy_only=False)
        counts = pc.list_flatten(table.column("expressions").combine_chunks()).to_numpy(zero_copy_only=False)
        starts = np.cumsum(lengths) - lengths
        row = np.repeat(np.arange(n, dtype=np.int32), lengths)
        real = np.ones(len(tokens), dtype=bool)
        real[starts] = False                                   # each row starts with a marker token
        total = np.bincount(row[real], weights=counts[real].astype(np.float64), minlength=n)
        col = self.lookup[tokens]
        m = real & (col >= 0)
        value = np.log1p(1e4 * counts[m].astype(np.float64) / total[row[m]]).astype(np.float32)
        codes = cs.barcode_codes(table.column("BARCODE_SUB_LIB_ID").combine_chunks())
        return {"n": n, "row": row[m], "col": col[m], "value": value, "code": codes}, n_all

    def read(self, shard):
        """All trainable profiles of one file as a list of sparse chunks, plus the rows read."""
        t0 = time.time()
        footer = self.footer(shard)
        chunks, rows_read = [], 0
        groups = list(range(len(footer["groups"])))
        for i in range(0, len(groups), 2):
            table = tr.read_groups(self.http, shard["path"], footer, groups[i:i + 2], columns=COLUMNS)
            chunk, n_all = self.featurise(table)
            rows_read += n_all
            if chunk is not None:
                chunks.append(chunk)
            del table
        with self.lock:
            self.seconds += time.time() - t0
        return chunks, rows_read


# --------------------------------------------------------------------------- model

def build_model(torch):
    nn = torch.nn
    return nn.Sequential(nn.Linear(PANEL_SIZE, HIDDEN), nn.GELU(), nn.Linear(HIDDEN, LATENT), nn.GELU(),
                         nn.Linear(LATENT, HIDDEN), nn.GELU(), nn.Linear(HIDDEN, PANEL_SIZE))


def encode(model, x):
    """The 64-number embedding of standardised panel inputs (after the second activation)."""
    for layer in list(model)[:4]:
        x = layer(x)
    return x


def held_out(codes):
    """One profile in VALIDATION_MOD, chosen by a hash of the cell identifier (never trained on)."""
    mixed = (codes.astype(np.uint64) * np.uint64(0x9E3779B97F4A7C15)) >> np.uint64(40)
    return (mixed % np.uint64(VALIDATION_MOD)) == 0


def dense(chunk, lo, hi, torch, device):
    sel = (chunk["row"] >= lo) & (chunk["row"] < hi)
    x = torch.zeros((hi - lo, PANEL_SIZE), dtype=torch.float32)
    x[torch.from_numpy(chunk["row"][sel].astype(np.int64) - lo), torch.from_numpy(chunk["col"][sel].astype(np.int64))] = \
        torch.from_numpy(chunk["value"][sel])
    return x.to(device, non_blocking=True)


class Trainer:
    def __init__(self, out, device, seed=0):
        import torch
        self.torch = torch
        self.out = Path(out)
        self.out.mkdir(parents=True, exist_ok=True)
        self.device = torch.device(device)
        torch.manual_seed(seed)
        self.model = build_model(torch).to(self.device)
        self.opt = torch.optim.AdamW(self.model.parameters(), lr=LR)
        self.gen = torch.Generator().manual_seed(seed)
        self.state = {"files_done": [], "unique_profiles": 0, "profile_passes": 0, "validation_profiles": 0,
                      "rows_read": 0, "steps": 0, "identifier_sum": 0,
                      "seconds": {"wall": 0.0, "optimiser": 0.0, "loader_wait": 0.0, "loader_thread": 0.0,
                                  "checkpoint": 0.0},
                      "loss_trace": [], "segments": []}

    # -- checkpoint

    @property
    def path(self):
        return self.out / "checkpoint.pt"

    def save(self, extra):
        t0 = time.time()
        torch = self.torch
        blob = {"format": FORMAT, "model": self.model.state_dict(), "optimiser": self.opt.state_dict(),
                "generator": self.gen.get_state(), "state": self.state, "extra": extra}
        tmp = self.path.with_suffix(".tmp")
        torch.save(blob, tmp)
        tmp.replace(self.path)
        self.state["seconds"]["checkpoint"] += time.time() - t0

    def load(self):
        torch = self.torch
        blob = torch.load(self.path, map_location=self.device, weights_only=False)
        if blob["format"] != FORMAT:
            raise ValueError("not a cycle-pretrain checkpoint")
        self.model.load_state_dict(blob["model"])
        self.opt.load_state_dict(blob["optimiser"])
        self.gen.set_state(blob["generator"])
        self.state = blob["state"]
        return blob["extra"]

    # -- one file

    def step(self, x):
        torch = self.torch
        mask = (torch.rand(x.shape, generator=self.gen) < MASK_SHARE).to(self.device)
        pred = self.model(x.masked_fill(mask, 0.0))
        loss = ((pred - x) ** 2)[mask].mean()
        self.opt.zero_grad(set_to_none=True)
        loss.backward()
        self.opt.step()
        return loss.detach()

    def validate(self, x):
        torch = self.torch
        with torch.no_grad():
            g = torch.Generator().manual_seed(12345)
            mask = (torch.rand(x.shape, generator=g) < MASK_SHARE).to(self.device)
            pred = self.model(x.masked_fill(mask, 0.0))
            return float(((pred - x) ** 2)[mask].mean()), float((x ** 2)[mask].mean())

    def train_file(self, shard, chunks, rows_read):
        torch = self.torch
        t0 = time.time()
        used = held = 0
        id_sum = 0
        losses, val = [], []
        for chunk in chunks:
            hold = held_out(chunk["code"])
            for lo in range(0, chunk["n"], BATCH):
                hi = min(chunk["n"], lo + BATCH)
                x = dense(chunk, lo, hi, torch, self.device)
                h = torch.from_numpy(hold[lo:hi]).to(self.device)
                if bool(h.any()):
                    val.append(self.validate(x[h]))
                    held += int(h.sum())
                if bool((~h).any()):
                    losses.append(self.step(x[~h]))
                    used += int((~h).sum())
                    self.state["steps"] += 1
            id_sum = (id_sum + int(chunk["code"][~hold].astype(np.uint64).sum())) % (1 << 64)
        if self.device.type == "cuda":
            torch.cuda.synchronize()
        s = self.state
        first_pass = shard["path"] not in s["files_done"]
        s["profile_passes"] += used
        s["rows_read"] += rows_read
        if first_pass:
            s["files_done"].append(shard["path"])
            s["unique_profiles"] += used
            s["validation_profiles"] += held
            s["identifier_sum"] = (s["identifier_sum"] + id_sum) % (1 << 64)
        s["seconds"]["optimiser"] += time.time() - t0
        if losses:
            rec = {"files": len(s["files_done"]), "unique_profiles": s["unique_profiles"],
                   "train_loss": round(float(torch.stack(losses).mean()), 5)}
            if val:
                rec["validation_loss"] = round(float(np.mean([v[0] for v in val])), 5)
                rec["validation_zero_prediction_loss"] = round(float(np.mean([v[1] for v in val])), 5)
            s["loss_trace"].append(rec)


def run(args):
    import torch
    spec = json.loads(SPEC_PATH.read_text(encoding="utf-8"))
    splits = json.loads(SPLITS_PATH.read_text(encoding="utf-8"))
    if args.threads:
        torch.set_num_threads(args.threads)
    device = args.device or ("cuda" if torch.cuda.is_available() else "cpu")
    trainer = Trainer(args.out, device)
    resumed = trainer.path.exists()
    if resumed:
        trainer.load()
    shards = ordered_shards(spec, args.shards)
    todo = [s for s in shards if s["path"] not in trainer.state["files_done"]]
    source = Source(spec, splits)
    deadline = time.time() + args.hours * 3600 if args.hours else None
    start = time.time()
    before = dict(trainer.state["seconds"], unique=trainer.state["unique_profiles"])
    if device == "cuda":
        torch.cuda.reset_peak_memory_stats()
    print(f"{utc_now()} device {device}; resumed {resumed}; files to train {len(todo)} "
          f"(done {len(trainer.state['files_done'])}); time limit {args.hours} h", flush=True)
    stopped = "all requested files trained"
    pool = ThreadPoolExecutor(args.workers)
    try:
        for g in range(0, len(todo), args.workers):
            if deadline and time.time() > deadline:
                stopped = "time limit reached"
                break
            group = todo[g:g + args.workers]
            futures = [pool.submit(source.read, s) for s in group]
            for shard, future in zip(group, futures):          # in the fixed order, so a run is reproducible
                t0 = time.time()
                chunks, rows_read = future.result()
                trainer.state["seconds"]["loader_wait"] += time.time() - t0
                trainer.train_file(shard, chunks, rows_read)
                del chunks
            s = trainer.state
            s["seconds"]["wall"] = before["wall"] + time.time() - start
            s["seconds"]["loader_thread"] = before["loader_thread"] + source.seconds
            trainer.save({"spec_sha256": hashlib.sha256(SPEC_PATH.read_bytes()).hexdigest(), "saved_utc": utc_now()})
            last = s["loss_trace"][-1] if s["loss_trace"] else {}
            print(f"{utc_now()} files {len(s['files_done'])}/{len(shards)} unique profiles {s['unique_profiles']:,} "
                  f"wall {s['seconds']['wall'] / 60:.1f} min loss {last.get('train_loss')} "
                  f"val {last.get('validation_loss')}", flush=True)
    finally:
        pool.shutdown(wait=True, cancel_futures=True)
    s = trainer.state
    s["seconds"]["wall"] = before["wall"] + time.time() - start
    s["seconds"]["loader_thread"] = before["loader_thread"] + source.seconds
    seg_wall = time.time() - start
    seg_unique = s["unique_profiles"] - before["unique"]
    segment = {
        "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(start)), "resumed": resumed,
        "device": device,
        "device_name": torch.cuda.get_device_name(0) if device == "cuda" else f"{os.cpu_count()} CPU threads",
        "torch": torch.__version__, "loader_workers": args.workers, "stopped": stopped,
        "unique_profiles": seg_unique, "wall_seconds": round(seg_wall, 1),
        "optimiser_seconds": round(s["seconds"]["optimiser"] - before["optimiser"], 1),
        "loader_wait_seconds": round(s["seconds"]["loader_wait"] - before["loader_wait"], 1),
        "loader_thread_seconds": round(source.seconds, 1),
        "bytes_downloaded": source.http.bytes,
        "unique_profiles_per_hour": round(seg_unique / seg_wall * 3600) if seg_wall > 0 else None,
        "peak_host_memory_gb": round(peak_rss_gb(), 2),
        "peak_gpu_memory_gb": round(torch.cuda.max_memory_allocated() / 1e9, 3) if device == "cuda" else None,
    }
    if args.usd_per_hour and seg_unique:
        segment["usd_per_hour"] = args.usd_per_hour
        segment["usd_per_million_unique_profiles"] = round(args.usd_per_hour * seg_wall / 3600 / (seg_unique / 1e6), 4)
    s["segments"].append(segment)
    trainer.save({"spec_sha256": hashlib.sha256(SPEC_PATH.read_bytes()).hexdigest(), "saved_utc": utc_now()})
    report = {"format": "qhl-cycle-pretrain-report/1", "experiment_id": EXPERIMENT, "made_utc": utc_now(),
              "modality": "single-cell RNA profiles", "study": "Tahoe-100M", "revision": tr.REVISION,
              "files_trained": len(s["files_done"]), "rows_read": s["rows_read"],
              "unique_profiles_trained": s["unique_profiles"], "profile_passes": s["profile_passes"],
              "validation_profiles_held_out": s["validation_profiles"],
              "identifier_sum_mod_2_64": str(s["identifier_sum"]), "optimiser_steps": s["steps"],
              "seconds": {k: round(v, 1) for k, v in s["seconds"].items()},
              "parameters": sum(p.numel() for p in trainer.model.parameters()),
              "checkpoint_sha256": tr.sha256_file(trainer.path), "checkpoint_bytes": trainer.path.stat().st_size,
              "loss_first": s["loss_trace"][0] if s["loss_trace"] else None,
              "loss_last": s["loss_trace"][-1] if s["loss_trace"] else None,
              "segments": s["segments"]}
    (Path(args.out) / "report.json").write_text(json.dumps(report, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({k: report[k] for k in ("files_trained", "unique_profiles_trained", "seconds",
                                              "checkpoint_sha256")}, indent=1))
    print(json.dumps(segment, indent=1))
    return 0


def command_embed(args):
    """Embeddings of bulk untreated profiles (DepMap log2(TPM+1)) with a trained encoder, for the response model."""
    import torch
    spec = json.loads(SPEC_PATH.read_text(encoding="utf-8"))
    trainer = Trainer(args.out, "cpu")
    trainer.load()
    depmap = ROOT / ".data-cache" / "depmap-24q4"
    ids = json.loads((depmap / "expression_ids.json").read_text())
    genes = [g.split(" (")[0] for g in json.loads((depmap / "expression_genes.json").read_text())]
    x = np.load(depmap / "expression.npy", mmap_mode="r")
    feats = json.loads(Path(args.features).read_text(encoding="utf-8"))
    splits = json.loads(SPLITS_PATH.read_text(encoding="utf-8"))
    rows = [ids.index(splits["cell_lines"][c]["depmap_model"]) for c in feats["lines"]]
    tpm = np.exp2(np.asarray(x[rows], dtype=np.float64)) - 1.0
    pos = {g: i for i, g in enumerate(genes)}
    cols = [pos[g] for g in spec["panel"]["genes"]]
    inp = np.log1p(1e4 * tpm[:, cols] / tpm.sum(1, keepdims=True)).astype(np.float32)
    with torch.no_grad():
        emb = encode(trainer.model, torch.from_numpy(inp)).numpy()
    np.savez(Path(args.features).parent / "encoder-embedding.npz", embedding=emb, lines=np.array(feats["lines"]),
             unique_profiles=trainer.state["unique_profiles"])
    print(f"embedded {len(rows)} lines with the encoder trained on {trainer.state['unique_profiles']:,} profiles")
    return 0


BUNDLE_FILES = ("src/cycle_pretrain.py", "src/tahoe_release.py", "src/cell_state.py",
                "experiments/cycle-response-1/pretrain.json", "experiments/cycle-response-1/splits.json",
                "experiments/cycle-response-1/plan.json", "experiments/tahoe-cell-state-1/plan.json",
                "experiments/tahoe-cell-state-1/control-genes.json", "requirements-pretrain.txt")


def command_bundle(args):
    """A small archive with exactly the files the trainer needs, for a machine without the repository."""
    import tarfile
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(out, "w:gz") as tar:
        for name in BUNDLE_FILES:
            tar.add(ROOT / name, arcname=f"qhl-cycle-pretrain/{name}")
    print(f"{out} {out.stat().st_size / 1e3:.0f} kB sha256 {tr.sha256_file(out)}")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("spec", help="write the gene panel and the fixed file order")
    p.add_argument("--features", default=str(ROOT / ".data-cache" / EXPERIMENT / "features.json"))
    p.set_defaults(func=command_spec)
    p = sub.add_parser("train", help="train (or resume) on a prefix of the fixed file order")
    p.add_argument("--out", required=True, help="directory for checkpoint.pt and report.json")
    p.add_argument("--shards", type=int, help="train until this many files of the order are done (default: all)")
    p.add_argument("--hours", type=float, help="stop starting new files after this many hours")
    p.add_argument("--device", choices=("cpu", "cuda"))
    p.add_argument("--workers", type=int, default=GROUP)
    p.add_argument("--threads", type=int, help="torch CPU threads")
    p.add_argument("--usd-per-hour", type=float, help="the machine's price, to report cost per million profiles")
    p.set_defaults(func=run)
    p = sub.add_parser("bundle", help="archive the files the trainer needs on another machine")
    p.add_argument("--out", required=True)
    p.set_defaults(func=command_bundle)
    p = sub.add_parser("embed", help="embed the cell lines' untreated profiles with a trained encoder")
    p.add_argument("--out", required=True)
    p.add_argument("--features", default=str(ROOT / ".data-cache" / EXPERIMENT / "features.json"))
    p.set_defaults(func=command_embed)
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
