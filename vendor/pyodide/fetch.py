"""Fetch the Python runtime the browser workspace runs on, and check every byte.

The workspace runs the Helios engine on Pyodide (CPython compiled to WebAssembly) with NumPy. Those files
are not kept in Git; this script downloads the pinned release and refuses anything whose SHA-256 differs
from ``pins.json``. A release package already carries the checked files, so building from a package needs
no network.

    python vendor/pyodide/fetch.py            # into vendor/pyodide/runtime
    python vendor/pyodide/fetch.py --check    # verify what is there, download nothing
"""
import argparse
import hashlib
import io
import json
import sys
import tarfile
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
PINS = json.loads((HERE / "pins.json").read_text(encoding="utf-8"))


def _sha(body):
    return hashlib.sha256(body).hexdigest()


def check(folder):
    """The names that are missing or wrong in ``folder``."""
    bad = []
    for name, pin in PINS["files"].items():
        path = Path(folder) / name
        if not path.is_file() or _sha(path.read_bytes()) != pin["sha256"]:
            bad.append(name)
    return bad




def _core(folder):
    """The interpreter itself: the npm package of the pinned release."""
    with urllib.request.urlopen(PINS["npm_tarball"], timeout=600) as response:
        archive = tarfile.open(fileobj=io.BytesIO(response.read()), mode="r:gz")
    for member in archive.getmembers():
        name = member.name.split("/")[-1]
        if name in PINS["files"] and PINS["files"][name]["from"] == "npm":
            (folder / name).write_bytes(archive.extractfile(member).read())


def _wheels(folder):
    """NumPy for that interpreter: first as a single file, else from the release archive."""
    wanted = [n for n, pin in PINS["files"].items() if pin["from"] == "release"]
    for name in list(wanted):
        try:
            with urllib.request.urlopen(PINS["cdn"] + name, timeout=600) as response:
                (folder / name).write_bytes(response.read())
            wanted.remove(name)
        except Exception:
            pass
    if not wanted:
        return
    with urllib.request.urlopen(PINS["release_tarball"], timeout=3600) as response:
        archive = tarfile.open(fileobj=response, mode="r|bz2")
        for member in archive:
            name = member.name.split("/")[-1]
            if name in wanted:
                (folder / name).write_bytes(archive.extractfile(member).read())
                wanted.remove(name)
                if not wanted:
                    break


def _licences(folder):
    """The licence each part is distributed under: the upstream file at the pinned tag, or the copy inside
    the wheel. They travel with the runtime so every copy of the workspace carries them."""
    import zipfile
    for name, pin in PINS["files"].items():
        if pin["from"] == "url":
            with urllib.request.urlopen(pin["url"], timeout=120) as response:
                (folder / name).write_bytes(response.read())
        elif pin["from"] == "wheel" and (folder / pin["wheel"]).is_file():
            with zipfile.ZipFile(folder / pin["wheel"]) as wheel:
                (folder / name).write_bytes(wheel.read(pin["member"]))


def fetch(folder):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    if not check(folder):
        return []
    _core(folder)
    if check(folder):
        _wheels(folder)
    if check(folder):
        _licences(folder)
    return check(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", default=str(HERE / "runtime"))
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    wrong = check(args.out) if args.check else fetch(args.out)
    if wrong:
        sys.exit("Missing or not matching pins.json: " + ", ".join(wrong))
    print(f"Runtime {PINS['pyodide']} verified in {args.out}: {len(PINS['files'])} files")
