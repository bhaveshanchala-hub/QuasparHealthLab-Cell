#!/usr/bin/env python3
"""Check that a copy of the repository still holds everything the scientific records point to.

Run it in the present repository before a move and in the new one after it. It reads only; it changes nothing.

    python docs/independence/check_provenance.py            # human-readable
    python docs/independence/check_provenance.py --json     # machine-readable, for comparing two copies

It checks three things:

1. Every commit a record names (any JSON key containing "commit" or "head" whose value is a 7 to 40
   character hexadecimal string) exists in this copy as a commit.
2. Every file listed in `hash-bound-files.json` (files whose SHA-256 is stored inside a record) still
   has that SHA-256. The list is rebuilt with `--write-baseline`, which looks for every tracked file
   whose present SHA-256 appears as a value in a tracked JSON record.
3. A fingerprint of history: number of commits reachable from any branch, the branches, the tags, and the
   list of authors. Two copies with the same fingerprint hold the same history.
"""
import argparse
import hashlib
import json
import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
RECORD_DIRS = ("experiments", "examples", "docs", "catalog")
HEX = re.compile(r"^[0-9a-f]{7,40}$")
SHA = re.compile(r"\b[0-9a-f]{64}\b")
BASELINE = pathlib.Path(__file__).with_name("hash-bound-files.json")


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def baseline():
    """Every tracked file whose SHA-256 is written inside a tracked JSON record, with the records naming it."""
    named = {}
    for name in tracked(RECORD_DIRS):
        try:
            text = (ROOT / name).read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        for value in set(SHA.findall(text)):
            named.setdefault(value, set()).add(name)
    rows = []
    for name in git("ls-files", "-z").stdout.split("\0"):
        path = ROOT / name
        if not name or not path.is_file() or path == BASELINE:
            continue
        value = sha256(path)
        records = sorted(named.get(value, set()) - {name})
        if records:
            rows.append({"file": name, "sha256": value, "records": records})
    return rows


def git(*args):
    return subprocess.run(("git", "-C", str(ROOT)) + args, capture_output=True, text=True)


def tracked(prefixes):
    out = git("ls-files", "-z", "--", *prefixes).stdout
    return [name for name in out.split("\0") if name.endswith(".json")]


def walk(node, path, found):
    if isinstance(node, dict):
        for key, value in node.items():
            low = str(key).lower()
            if isinstance(value, str) and ("commit" in low or low.endswith("head")) and HEX.match(value):
                found.append((path, str(key), value))
            walk(value, path, found)
    elif isinstance(node, list):
        for value in node:
            walk(value, path, found)


def references():
    found = []
    for name in tracked(RECORD_DIRS):
        try:
            walk(json.loads((ROOT / name).read_text(encoding="utf-8")), name, found)
        except (ValueError, UnicodeDecodeError):
            continue
    return found


def check():
    commits, files = {}, []
    for path, key, value in references():
        commits.setdefault(value, []).append(path)
    for row in (json.loads(BASELINE.read_text(encoding="utf-8"))["files"] if BASELINE.is_file() else []):
        target = ROOT / row["file"]
        files.append({"file": row["file"], "recorded": row["sha256"], "records": row["records"],
                      "matches": target.is_file() and sha256(target) == row["sha256"]})
    missing = sorted(sha for sha in commits if git("cat-file", "-e", sha + "^{commit}").returncode != 0)
    refs = git("for-each-ref", "--format=%(refname)", "refs/heads", "refs/remotes", "refs/tags").stdout.split()
    branches = sorted({ref.split("/", 3)[-1] if ref.startswith("refs/remotes/") else ref.split("/", 2)[-1]
                       for ref in refs if not ref.startswith("refs/tags/") and not ref.endswith("/HEAD")})
    authors = sorted(set(git("log", "--all", "--format=%an").stdout.splitlines()))
    return {
        "commits_named_in_records": len(commits),
        "commits_missing": missing,
        "missing_named_by": {sha: sorted(set(commits[sha])) for sha in missing},
        "hash_bound_files": files,
        "history": {
            "commits_reachable": int(git("rev-list", "--all", "--count").stdout or 0),
            "branches": branches,
            "tags": sorted(ref.split("/", 2)[-1] for ref in refs if ref.startswith("refs/tags/")),
            "authors": authors,
            "shallow": git("rev-parse", "--is-shallow-repository").stdout.strip() == "true",
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--write-baseline", action="store_true",
                        help="rebuild hash-bound-files.json from this copy (do this only on a verified copy)")
    args = parser.parse_args()
    if args.write_baseline:
        rows = baseline()
        BASELINE.write_text(json.dumps({"files": rows}, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        print(f"wrote {BASELINE.name}: {len(rows)} files")
        return 0
    report = check()
    ok = not report["commits_missing"] and all(item["matches"] for item in report["hash_bound_files"])
    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        history = report["history"]
        print(f"commits named in records: {report['commits_named_in_records']}, "
              f"missing here: {len(report['commits_missing'])}")
        for sha in report["commits_missing"]:
            print(f"  missing {sha}  named by {', '.join(report['missing_named_by'][sha])}")
        bound = report["hash_bound_files"]
        changed = [item for item in bound if not item["matches"]]
        print(f"files whose SHA-256 a record stores: {len(bound)}, changed or missing here: {len(changed)}")
        for item in changed:
            print(f"  CHANGED {item['file']}  (recorded in {', '.join(item['records'])})")
        print(f"history: {history['commits_reachable']} commits, {len(history['branches'])} branches, "
              f"{len(history['tags'])} tags, authors: {', '.join(history['authors'])}"
              + ("  [shallow copy: fetch full history first]" if history["shallow"] else ""))
        print("ok" if ok else "NOT OK")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
