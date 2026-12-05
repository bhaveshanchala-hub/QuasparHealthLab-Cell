"""MIX-Seq (McFarland, Paolella et al., Nat Commun 2020) access for blind-comparison-1.

Two kinds of read, kept apart on purpose:

  metadata   The figshare record, its README and supplementary tables, and from each archive only
             ``classifications.csv`` (per-cell barcode, cell line, quality flag) and ``genes.tsv``. They are
             fetched by byte range, so no expression value reaches this machine. This is all the panel
             selection uses.
  outcomes   ``matrix.mtx`` of the treated and vehicle archives. ``open_matrix`` refuses unless the caller
             passes the path of a complete lock record (see blind_compare.py).

Nothing here fits a model.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import zipfile
from pathlib import Path

ARTICLE_ID = 10298696
ARTICLE_VERSION = 3
ARTICLE_API = f"https://api.figshare.com/v2/articles/{ARTICLE_ID}/versions/{ARTICLE_VERSION}"
DOI = "10.6084/m9.figshare.10298696.v3"
PAPER = "McFarland JM, Paolella BR, Warren A, et al. Nat Commun 11, 4296 (2020). doi:10.1038/s41467-020-17440-w"
BLOCK = 1 << 20

# 24-hour small-molecule arms and their same-experiment 24-hour vehicle arm, from Supplementary Table 2 and the
# file names of the record. Experiment 5 (time course, cell hashing) is one archive holding every arm.
ARMS = (
    # experiment, drug (as named in Supplementary Table 3), treated archive, vehicle archive
    ("1", "Bortezomib", "Bortezomib_24hr_expt1.zip", "DMSO_24hr_expt1.zip"),
    ("1", "Idasanutlin", "Idasanutlin_24hr_expt1.zip", "DMSO_24hr_expt1.zip"),
    ("1", "Trametinib", "Trametinib_24hr_expt1.zip", "DMSO_24hr_expt1.zip"),
    ("3", "BRD-3379", "BRD3379_24hr_expt3.zip", "DMSO_24hr_expt3.zip"),
    ("3", "Dabrafenib", "Dabrafenib_24hr_expt3.zip", "DMSO_24hr_expt3.zip"),
    ("3", "Navitoclax", "Navitoclax_24hr_expt3.zip", "DMSO_24hr_expt3.zip"),
    ("3", "Trametinib", "Trametinib_24hr_expt3.zip", "DMSO_24hr_expt3.zip"),
    ("10", "Afatinib", "Afatinib_expt10.zip", "DMSO_expt10.zip"),
    ("10", "AZD5991", "AZD5591_expt10.zip", "DMSO_expt10.zip"),
    ("10", "Everolimus", "Everolimus_expt10.zip", "DMSO_expt10.zip"),
    ("10", "Gemcitabine", "Gemcitabine_expt10.zip", "DMSO_expt10.zip"),
    ("10", "JQ1", "JQ1_expt10.zip", "DMSO_expt10.zip"),
    ("10", "Prexasertib", "Prexasertib_expt10.zip", "DMSO_expt10.zip"),
    ("10", "Taselisib", "Taselisib_expt10.zip", "DMSO_expt10.zip"),
    ("10", "Trametinib", "Trametinib_expt10.zip", "DMSO_expt10.zip"),
    ("5", "Trametinib", "trametinib_tc_expt5.zip", "trametinib_tc_expt5.zip"),
)
EXPT5_TREATED, EXPT5_VEHICLE = "Tram_24hr", "DMSO_24hr"      # hash_assignment values; checked against the file


class RangeFile:
    """A seekable view of a remote file that fetches only the blocks that are read."""

    def __init__(self, url, session=None):
        import requests
        self.s = session or requests.Session()
        r = self.s.get(url, headers={"Range": "bytes=0-0"}, allow_redirects=True, timeout=60)
        r.raise_for_status()
        self.url = r.url
        self.size = int(r.headers["Content-Range"].split("/")[1])
        self.pos, self.fetched, self.blocks = 0, 0, {}

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos

    def _block(self, b):
        if b not in self.blocks:
            lo, hi = b * BLOCK, min(self.size, (b + 1) * BLOCK) - 1
            r = self.s.get(self.url, headers={"Range": f"bytes={lo}-{hi}"}, timeout=120)
            r.raise_for_status()
            self.blocks[b] = r.content
            self.fetched += len(r.content)
        return self.blocks[b]

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        end = min(self.size, self.pos + n)
        out = bytearray()
        while self.pos < end:
            b = self.pos // BLOCK
            chunk = self._block(b)[self.pos - b * BLOCK: end - b * BLOCK]
            out += chunk
            self.pos += len(chunk)
        return bytes(out)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def fetch_article(dest: Path):
    import requests
    dest.mkdir(parents=True, exist_ok=True)
    path = dest / "figshare-article.json"
    if not path.exists():
        r = requests.get(ARTICLE_API, timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    return json.loads(path.read_text(encoding="utf-8"))


def fetch_metadata(dest: Path, log=print):
    """README, supplementary tables, and classifications.csv + genes.tsv of every archive in ARMS.

    Returns a manifest: for each file its figshare id, size, md5 as published, and for each member read its
    size and sha256. Expression matrices are not fetched."""
    import requests
    article = fetch_article(dest)
    by_name = {f["name"]: f for f in article["files"]}
    manifest = {"doi": DOI, "paper": PAPER, "article_version": article.get("version"), "files": {}}
    for name in ("README.txt", "Supplementary Tables.xlsx"):
        f = by_name[name]
        path = dest / name.replace(" ", "_")
        if not path.exists():
            r = requests.get(f["download_url"], timeout=120)
            r.raise_for_status()
            path.write_bytes(r.content)
        data = path.read_bytes()
        if hashlib.md5(data).hexdigest() != f["computed_md5"]:
            raise SystemExit(f"{name}: md5 differs from the figshare record")
        manifest["files"][name] = {"figshare_file_id": f["id"], "bytes": f["size"], "md5": f["computed_md5"],
                                   "sha256": sha256_bytes(data)}
    archives = sorted({a for arm in ARMS for a in arm[2:]})
    for name in archives:
        f = by_name[name]
        stem = name[:-4]
        out = dest / "classifications" / f"{stem}.csv"
        genes = dest / "genes" / f"{stem}.tsv"
        entry = {"figshare_file_id": f["id"], "bytes": f["size"], "md5": f["computed_md5"], "members_read": {}}
        if not (out.exists() and genes.exists()):
            rf = RangeFile(f["download_url"])
            z = zipfile.ZipFile(rf)
            for member, path in (("classifications.csv", out), ("genes.tsv", genes)):
                info = [i for i in z.infolist() if i.filename.endswith("/" + member)][0]
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(z.read(info))
            log(f"{name}: read {rf.fetched:,} of {rf.size:,} bytes")
        for member, path in (("classifications.csv", out), ("genes.tsv", genes)):
            data = path.read_bytes()
            entry["members_read"][member] = {"bytes": len(data), "sha256": sha256_bytes(data)}
        entry["members_not_read"] = ["matrix.mtx"]
        manifest["files"][name] = entry
    return manifest


def read_classifications(dest: Path, archive: str):
    path = dest / "classifications" / f"{archive[:-4]}.csv"
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def arm_cells(dest: Path, experiment: str, archive: str, treated: bool):
    """QC-passing singlets of one arm: [(barcode, CCLE name, DepMap id)]."""
    rows = read_classifications(dest, archive)
    if experiment == "5":
        want = EXPT5_TREATED if treated else EXPT5_VEHICLE
        rows = [r for r in rows if r.get("hash_assignment") == want]
    return [(r["barcode"], r["singlet_ID"], r["DepMap_ID"]) for r in rows if r["cell_quality"] == "normal"]


def open_matrix(dest: Path, archive: str, lock_path: Path):
    """The expression matrix of one archive. Refuses unless the lock record is complete."""
    lock = json.loads(Path(lock_path).read_text(encoding="utf-8")) if Path(lock_path).exists() else {}
    if not lock.get("complete"):
        raise SystemExit("outcomes are sealed: the lock record is not complete (every model's predictions must be "
                         "hashed and pushed first)")
    import requests
    article = fetch_article(dest)
    f = {x["name"]: x for x in article["files"]}[archive]
    path = dest / "archives" / archive
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with requests.get(f["download_url"], stream=True, timeout=600) as r:
            r.raise_for_status()
            h = hashlib.md5()
            with path.open("wb") as out:
                for chunk in r.iter_content(1 << 20):
                    out.write(chunk)
                    h.update(chunk)
        if h.hexdigest() != f["computed_md5"]:
            path.unlink()
            raise SystemExit(f"{archive}: md5 differs from the figshare record")
    z = zipfile.ZipFile(path)
    stem = [i.filename for i in z.infolist() if i.filename.endswith("/matrix.mtx")][0].rsplit("/", 1)[0]
    barcodes = z.read(f"{stem}/barcodes.tsv").decode().split()
    genes = [line.split("\t") for line in z.read(f"{stem}/genes.tsv").decode().splitlines()]
    return barcodes, genes, io.TextIOWrapper(z.open(f"{stem}/matrix.mtx"), encoding="ascii")
