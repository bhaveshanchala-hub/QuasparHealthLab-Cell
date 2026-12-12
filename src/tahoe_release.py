#!/usr/bin/env python3
"""Pinned access to the official Tahoe-100M release on Hugging Face, read by streaming.

Tahoe-100M (Tahoe Therapeutics, formerly Vevo; CC0 1.0) holds 95,624,334
quality-passing single-cell RNA profiles: 50 cancer cell lines pooled in each
well of fourteen 96-well plates, 379 drugs at 0.05, 0.5 and 5 uM, and two
DMSO_TF vehicle wells per plate. Every file is read at one pinned revision
(``REVISION``); file checksums come from the Hub's own records and are checked
on every download.

Nothing here keeps expression data. ``Shards`` lists the 3,388 expression
files at the pinned revision; ``read_footers`` reads only the last bytes of
each file (row groups, row counts and the min/max sample of each row group);
``stream_rows`` fetches just the row groups that can hold a selected well,
decodes them in memory and yields the rows of the selected wells. Within a
file the rows are sorted by the first barcode round, which is the well, so a
1,000-row group holds two or three wells and a well can be fetched without
its neighbours.

Standard library plus numpy, pyarrow and requests.
"""

from __future__ import annotations

import ast
import hashlib
import io
import json
import os
import threading
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = "tahoebio/Tahoe-100M"
REVISION = "349e2a55f5538a3e73b32a06c6bdd8e9e87011e8"
DATASET_URL = f"https://huggingface.co/datasets/{REPO}"
PINNED_URL = f"{DATASET_URL}/tree/{REVISION}"
PAPER_URL = "https://www.biorxiv.org/content/10.1101/2025.02.20.639398v1"
LICENSE = "CC0 1.0 Universal"
CACHE = ROOT / ".data-cache" / "studies" / "tahoe-100m" / REVISION
META_DIR = CACHE / "metadata"

# sha256 of each metadata file at REVISION, as the Hub records it (LFS oid).
METADATA = {
    "sample_metadata.parquet": ("33167f0ce28cff8357c503cda67d1c7fea200bff6918ee1de3c4f3549175b9d3", 65636),
    "drug_metadata.parquet": ("7a04c7a6611e74c92253163b994ff0a47191928ee7511f1c2ca508cee0e79f28", 40475),
    "cell_line_metadata.parquet": ("67641f5bdd3fb077978ff1fec4d0d617490674bcd42850515ae3997194c29d4d", 19040),
    "gene_metadata.parquet": ("d6104d1ca570d94832be0d27ffe8b7e4e54cfd366c9080239219f9c406eb751c", 1326799),
    "obs_metadata.parquet": ("e51b24f3666f5f433c59ff01dd6fa33934627091455e89d929f2c1ddc87401fe", 2293981573),
}
N_SHARDS = 3388
N_ROWS = 95_624_334            # expression rows at REVISION (all pass_filter == "full")
VEHICLE = "DMSO_TF"
NEEDED_COLUMNS = ("genes", "expressions", "sample", "BARCODE_SUB_LIB_ID", "cell_line_id", "plate")


def resolve_url(path: str) -> str:
    return f"{DATASET_URL}/resolve/{REVISION}/{path}"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


class Http:
    """A thread-safe requests session that caches the CDN redirect of each file."""

    def __init__(self, timeout=120):
        import requests
        self._requests = requests
        self.timeout = timeout
        self._local = threading.local()
        self._cdn = {}
        self._lock = threading.Lock()
        self.bytes = 0
        self.calls = 0

    def session(self):
        s = getattr(self._local, "s", None)
        if s is None:
            s = self._requests.Session()
            self._local.s = s
        return s

    def hub(self, url, allow_redirects=True):
        """A request to huggingface.co that waits out the Hub's fixed-window rate limits (HTTP 429)."""
        for attempt in range(12):
            r = self.session().get(url, allow_redirects=allow_redirects, timeout=self.timeout)
            if r.status_code != 429:
                return r
            wait = 30
            for part in r.headers.get("ratelimit", "").split(";"):
                if part.strip().startswith("t="):
                    wait = int(part.strip()[2:]) + 2
            time.sleep(min(wait, 310))
        raise IOError(f"{url}: still rate-limited")

    def _target(self, path, refresh=False):
        with self._lock:
            hit = self._cdn.get(path)
        if hit and not refresh and hit[1] > time.time() + 120:
            return hit[0]
        r = self.hub(resolve_url(path), allow_redirects=False)
        if r.status_code in (301, 302, 307, 308):
            url = r.headers["location"]
        elif r.status_code == 200:
            url = resolve_url(path)
        else:
            raise IOError(f"{path}: HTTP {r.status_code}")
        expires = time.time() + 1800
        for part in url.split("?", 1)[-1].split("&"):
            if part.startswith("Expires="):
                expires = float(part.split("=", 1)[1])
        with self._lock:
            self._cdn[path] = (url, expires)
        return url

    def get(self, path, start=None, end=None, tries=5):
        """Bytes [start, end) of ``path`` (the whole file when start is None)."""
        last = None
        for attempt in range(tries):
            try:
                url = self._target(path, refresh=attempt > 0)
                headers = {} if start is None else {"Range": f"bytes={start}-{end - 1}"}
                r = self.session().get(url, headers=headers, timeout=self.timeout)
                if r.status_code not in (200, 206):
                    raise IOError(f"{path}: HTTP {r.status_code}")
                data = r.content
                if start is not None and len(data) != end - start:
                    raise IOError(f"{path}: got {len(data)} bytes, wanted {end - start}")
                with self._lock:
                    self.bytes += len(data)
                    self.calls += 1
                return data
            except Exception as error:            # network hiccups: retry with backoff
                last = error
                time.sleep(min(30, 2 ** attempt))
        raise IOError(f"{path}: {last}")

    def download(self, path, target: Path, sha256: str, size: int):
        """Download a whole file once, checking size and sha256."""
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists() and target.stat().st_size == size and sha256_file(target) == sha256:
            return target
        tmp = target.with_suffix(target.suffix + ".part")
        url = self._target(path)
        with self.session().get(url, stream=True, timeout=self.timeout) as r, open(tmp, "wb") as out:
            r.raise_for_status()
            for block in r.iter_content(1 << 22):
                out.write(block)
        got = sha256_file(tmp)
        if tmp.stat().st_size != size or got != sha256:
            tmp.unlink()
            raise IOError(f"{path}: checksum {got} does not match the pinned {sha256}")
        tmp.replace(target)
        return target


def fetch_metadata(http=None):
    http = http or Http()
    out = {}
    for name, (sha, size) in METADATA.items():
        out[name] = str(http.download(f"metadata/{name}", META_DIR / name, sha, size))
    return out


def check_metadata():
    """Each pinned metadata file present with the right size and checksum."""
    report = {}
    for name, (sha, size) in METADATA.items():
        path = META_DIR / name
        ok = path.exists() and path.stat().st_size == size and sha256_file(path) == sha
        report[name] = {"sha256": sha, "size": size, "present_and_verified": bool(ok)}
    return report


def list_shards(http=None):
    """All expression files at REVISION with size and sha256, from the Hub tree API."""
    http = http or Http()
    path = CACHE / "shards.json"
    if path.exists():
        return json.loads(path.read_text())
    url = f"https://huggingface.co/api/datasets/{REPO}/tree/{REVISION}/data?expand=false"
    shards = []
    while url:
        r = http.hub(url)
        r.raise_for_status()
        for item in r.json():
            if item["path"].endswith(".parquet"):
                shards.append({"path": item["path"], "size": item["size"], "sha256": item["lfs"]["oid"]})
        url = r.links.get("next", {}).get("url")
    shards.sort(key=lambda s: s["path"])
    if len(shards) != N_SHARDS:
        raise IOError(f"expected {N_SHARDS} expression files at {REVISION}, found {len(shards)}")
    CACHE.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(shards))
    return shards


def parse_footer(tail: bytes, file_size: int):
    """Row groups of a parquet file from its last bytes: rows, sample range, plate, column byte spans."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    if tail[-4:] != b"PAR1":
        raise ValueError("not a parquet footer")
    footer_len = int.from_bytes(tail[-8:-4], "little")
    if footer_len + 8 > len(tail):
        return footer_len + 8
    meta = pq.read_metadata(pa.BufferReader(tail))
    names = [meta.schema.column(i).path.split(".")[0] for i in range(meta.num_columns)]
    groups = []
    for g in range(meta.num_row_groups):
        rg = meta.row_group(g)
        cols, info = {}, {"rows": rg.num_rows}
        for c in range(rg.num_columns):
            col = rg.column(c)
            name = names[c]
            start = col.dictionary_page_offset if col.has_dictionary_page and col.dictionary_page_offset else col.data_page_offset
            cols.setdefault(name, [start, start + col.total_compressed_size])
            cols[name] = [min(cols[name][0], start), max(cols[name][1], start + col.total_compressed_size)]
            if name in ("sample", "plate") and col.statistics is not None and col.statistics.has_min_max:
                lo, hi = col.statistics.min, col.statistics.max
                lo = lo.decode() if isinstance(lo, bytes) else lo
                hi = hi.decode() if isinstance(hi, bytes) else hi
                info[name] = [lo, hi]
        info["spans"] = {n: cols[n] for n in NEEDED_COLUMNS if n in cols}
        groups.append(info)
    return {"rows": meta.num_rows, "size": file_size, "groups": groups, "footer_len": footer_len}


def read_footers(shards, http=None, workers=16, log=print):
    """Footer of every expression file (cached locally): ~3,388 small range requests."""
    http = http or Http()
    path = CACHE / "footers.json"
    cached = json.loads(path.read_text()) if path.exists() else {}
    todo = [s for s in shards if s["path"] not in cached]

    def one(s):
        size = s["size"]
        tail = http.get(s["path"], max(0, size - 262144), size)
        out = parse_footer(tail, size)
        if isinstance(out, int):
            tail = http.get(s["path"], size - out, size)
            out = parse_footer(tail, size)
        return s["path"], out

    with ThreadPoolExecutor(workers) as pool:
        for k, (p, out) in enumerate(pool.map(one, todo), 1):
            cached[p] = out
            if k % 250 == 0:
                log(f"  footers {k}/{len(todo)}")
                path.write_text(json.dumps(cached))
    path.write_text(json.dumps(cached))
    rows = sum(v["rows"] for v in cached.values())
    if len(cached) == N_SHARDS and rows != N_ROWS:
        raise IOError(f"footers count {rows} rows, the release card says {N_ROWS}")
    return cached


# --------------------------------------------------------------------------- metadata tables

def sample_table():
    """One record per well: sample id, plate, drug, dose (uM), vehicle flag."""
    import pyarrow.parquet as pq
    out = {}
    for r in pq.read_table(META_DIR / "sample_metadata.parquet").to_pylist():
        (drug, conc, unit), = ast.literal_eval(r["drugname_drugconc"])
        if unit != "uM":
            raise ValueError(f"{r['sample']}: unit {unit}")
        out[r["sample"]] = {"sample": r["sample"], "plate": r["plate"], "drug": drug.strip(),
                            "dose_uM": float(conc), "vehicle": drug.strip() == VEHICLE}
    return out


def plate_number(plate: str) -> int:
    return int(plate.replace("plate", ""))


def qc_counts(columns=("sample", "cell_line", "pass_filter")):
    """Per-well and per-(well, cell line) counts of QC-passing cells from obs_metadata (no expression)."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    obs = pq.read_table(META_DIR / "obs_metadata.parquet", columns=list(columns))
    total = obs.num_rows
    keep = pc.equal(obs.column("pass_filter").cast(pa.string()), "full")
    full = obs.filter(keep)
    g = full.group_by(["sample", "cell_line"]).aggregate([("pass_filter", "count")])
    by = defaultdict(dict)
    for s, c, n in zip(g.column("sample").to_pylist(), g.column("cell_line").cast(pa.string()).to_pylist(),
                       g.column("pass_filter_count").to_pylist()):
        by[s][c] = n
    return {"profiles_in_obs": total, "qc_passing": full.num_rows, "by_sample_cell_line": by}


# --------------------------------------------------------------------------- streaming

class SparseFile(io.RawIOBase):
    """A read-only file of known size whose bytes come from prefetched ranges, fetched on demand otherwise."""

    def __init__(self, size, chunks, fetch):
        self.size, self.pos, self.fetch = size, 0, fetch
        self.chunks = sorted(chunks)           # [(start, bytes)]
        self.misses = 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = offset if whence == 0 else self.pos + offset if whence == 1 else self.size + offset
        return self.pos

    def _bytes(self, start, end):
        for s, data in self.chunks:
            if s <= start and end <= s + len(data):
                return data[start - s:end - s]
        self.misses += 1
        data = self.fetch(start, end)
        self.chunks.append((start, data))
        return data

    def read(self, n=-1):
        end = self.size if n is None or n < 0 else min(self.size, self.pos + n)
        if end <= self.pos:
            return b""
        out = self._bytes(self.pos, end)
        self.pos = end
        return out

    def readinto(self, b):
        data = self.read(len(b))
        b[:len(data)] = data
        return len(data)


def plan_reads(footers, wanted_samples):
    """For each file, the row groups that can hold a wanted well (by the row group's sample range)."""
    wanted = sorted(wanted_samples)
    reads = {}
    for path, f in footers.items():
        groups = []
        for g, info in enumerate(f["groups"]):
            lo, hi = info.get("sample", [None, None])
            if lo is None:
                groups.append(g)               # no statistics: read it to be safe
                continue
            if any(lo <= s <= hi for s in wanted):
                groups.append(g)
        if groups:
            reads[path] = groups
    return reads


def read_groups(http, path, footer, groups, columns=NEEDED_COLUMNS):
    """Decode the given row groups of one file, fetching only their needed column chunks."""
    import pyarrow.parquet as pq
    size = footer["size"]
    spans = []
    for g in groups:
        for name in columns:
            spans.append(tuple(footer["groups"][g]["spans"][name]))
    spans.sort()
    merged = []
    for s, e in spans:                         # merge ranges closer than 1 MB into one request
        if merged and s - merged[-1][1] < (1 << 20):
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    tail_start = size - footer["footer_len"] - 8
    chunks = [(s, http.get(path, s, e)) for s, e in merged]
    chunks.append((tail_start, http.get(path, tail_start, size)))
    f = pq.ParquetFile(SparseFile(size, chunks, lambda a, b: http.get(path, a, b)))
    return f.read_row_groups(groups, columns=list(columns))
