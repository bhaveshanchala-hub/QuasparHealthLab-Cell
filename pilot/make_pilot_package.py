"""Build the versioned Helios researcher-pilot package.

    python -I pilot/make_pilot_package.py --out <dir>

Assembles a self-contained, offline, NumPy-only package from the CURRENT git
checkout: the application (``src/``), the synthetic pilot inputs
(``examples/vaccine-cases/``), the participant and coordinator materials
(``docs/pilot/``) and the cross-platform launchers (``pilot/``). Only
git-tracked files are copied, so private or licensed artifacts (which are not
tracked) are never included. A ``MANIFEST.json`` records the exact commit and a
SHA-256 for every file; ``SHA256SUMS.txt`` lets anyone re-verify.

The build refuses to produce a package if an expected-answer file or a forbidden
artifact would land in it, so the participant materials never leak the answers.

Standard library only; safe to run with ``python -I``.
"""
import argparse
import hashlib
import json
import subprocess
import sys
import zipfile
from datetime import datetime, timezone
from pathlib import Path

# Trees that make up the package. Everything else in the repo is left out.
INCLUDE = ("src", "examples/vaccine-cases", "docs/pilot", "pilot")

# Defence-in-depth: none of these may ever appear in the package, whatever the
# include list says. (They are not git-tracked, so this should never fire.)
FORBIDDEN_SUBSTR = (".data-cache", "evidence-library-2/model.json")
FORBIDDEN_SUFFIX = (".npz", ".npy", ".pt", ".ckpt", ".xlsx", ".xls")

# The expected results live only with the coordinator. No participant-facing
# file may contain these literal answer lines.
ANSWER_LINES = ("A = HIT", "B = INDETERMINATE", "Task A = HIT", "Task B = INDETERMINATE")
PARTICIPANT_PREFIXES = ("docs/pilot/participant/", "docs/pilot/studio/participant/")
ANSWER_KEY = "docs/pilot/coordinator/answer-key.md"

# The Studio pilot instrument holds the marked-statement answers in its source. The
# coordinator runs it from the Helios checkout; it never ships to a participant.
EXCLUDE_FILES = ("src/studio_pilot.py",)


def _run(root, *args):
    return subprocess.run(args, cwd=str(root), check=True, capture_output=True, text=True).stdout


def _tracked_files(root):
    out = _run(root, "git", "ls-files", "--", *INCLUDE)
    return sorted(p for p in out.splitlines() if p.strip() and p not in EXCLUDE_FILES)


def _commit(root):
    sha = _run(root, "git", "rev-parse", "--short", "HEAD").strip()
    # Dirty only with respect to the trees we package.
    diff = _run(root, "git", "status", "--porcelain", "--", *INCLUDE).strip()
    return sha, bool(diff)


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build(root, out_dir):
    root = Path(root).resolve()
    out_dir = Path(out_dir).resolve()
    files = _tracked_files(root)
    if not files:
        raise SystemExit("no tracked files found under the include list — run from the repo root")
    sha, dirty = _commit(root)
    version = sha + ("-dirty" if dirty else "")
    pkg_name = "qhl-pilot-" + version
    staging = out_dir / pkg_name
    if staging.exists():
        raise SystemExit(f"{staging} already exists; choose a clean --out directory")

    # Safety gates, evaluated on the source tree before anything is copied.
    bad = [f for f in files
           if any(s in f for s in FORBIDDEN_SUBSTR) or f.endswith(FORBIDDEN_SUFFIX)]
    if bad:
        raise SystemExit("refusing to package forbidden artifact(s): " + ", ".join(bad))
    if ANSWER_KEY.replace("coordinator", "participant") in files:
        raise SystemExit("the answer key must not live under participant/")
    leaks = []
    for f in files:
        if f.startswith(PARTICIPANT_PREFIXES):
            text = (root / f).read_text(encoding="utf-8", errors="replace")
            for line in ANSWER_LINES:
                if line in text:
                    leaks.append(f"{f}: contains {line!r}")
    if leaks:
        raise SystemExit("participant materials leak answers:\n  " + "\n  ".join(leaks))

    # Copy every tracked file, preserving layout.
    manifest_files = []
    for f in files:
        src = root / f
        dst = staging / f
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(src.read_bytes())
        # Keep the executable bit on the launchers.
        dst.chmod(src.stat().st_mode)
        manifest_files.append({"path": f, "bytes": dst.stat().st_size, "sha256": _sha256(dst)})

    # Top-level START-HERE copied from the versioned quickstart.
    (staging / "START-HERE.md").write_text(
        (root / "pilot/QUICKSTART.md").read_text(encoding="utf-8"), encoding="utf-8")

    manifest = {
        "package": pkg_name,
        "commit": sha,
        "dirty": dirty,
        "built_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "python": "3.12",
        "dependencies": ["numpy==1.26.4"],
        "entry_point": "pilot/launch.sh (macOS/Linux), pilot/launch-windows.bat (Windows)",
        "page": "http://127.0.0.1:8787/vaccine-cases",
        "file_count": len(manifest_files),
        "files": manifest_files,
        "note": ("Research use only. No probability of patient benefit and no efficacy claim. "
                 "Participant materials contain no expected answers; the answer key ships only "
                 "under docs/pilot/coordinator/."),
    }
    (staging / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    sums = "".join(f"{e['sha256']}  {e['path']}\n" for e in manifest_files)
    (staging / "SHA256SUMS.txt").write_text(sums, encoding="utf-8")

    # Zip it (stable order; START-HERE/MANIFEST/SHA256SUMS included).
    zip_path = out_dir / (pkg_name + ".zip")
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(staging.rglob("*")):
            if p.is_file():
                z.write(p, p.relative_to(out_dir))
    return {"version": version, "staging": str(staging), "zip": str(zip_path),
            "file_count": len(manifest_files)}


def main(argv=None):
    ap = argparse.ArgumentParser(description="Build the versioned Helios researcher-pilot package.")
    ap.add_argument("--out", required=True, help="output directory (must not already contain the package)")
    ns = ap.parse_args(argv)
    info = build(Path.cwd(), ns.out)
    print("built", info["version"], "with", info["file_count"], "files")
    print("staging:", info["staging"])
    print("zip:    ", info["zip"])


if __name__ == "__main__":
    main()
