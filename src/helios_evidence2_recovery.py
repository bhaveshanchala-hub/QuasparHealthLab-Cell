#!/usr/bin/env python3
"""Recovery tools for the private evidence-2 build cache (.data-cache/evlib2).

The build cache holds the private research material of the evidence-2 benchmark: question-writer and
judge instructions, written questions, blinded judging inputs, the judging map (which neutral label is
which library entry), completed answer keys and audit files. None of it is committed to Git.

Commands (all read the cache; none of them change it):

    inventory          list every file with size and SHA-256, and check what each kind of file holds
    backup             write a compressed archive of the whole cache plus a SHA-256 manifest, outside the cache
    verify-backup A    unpack archive A into a temporary folder and check every file against its manifest
                       and against the live cache
    check-vectors      independently recount the committed question-vectors.npz against the question files

Nothing here invents a missing file, label or study assignment: a file that is missing is reported as
missing.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import sys
import tarfile
import tempfile
import time
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / ".data-cache" / "evlib2"
BACKUPS = ROOT / ".data-cache" / "backups"
QVEC_PATH = ROOT / "experiments" / "evidence-library-2" / "question-vectors.npz"
V1_QUESTIONS = ROOT / "experiments" / "evidence-library-1" / "questions.json"


def sha256_file(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def kind_of(rel):
    """What a cache file is, from its name (the pipeline's own naming)."""
    name = rel.split("/")[-1]
    if "/" in rel:
        return "agent_scratch (helper scripts and views written by an automated writer or judge)"
    table = [("judge_in_", "judging_input (blinded candidates per question)"),
             ("judge_map_", "judging_map (neutral label -> library entry)"),
             ("judge_", "answer_key (automated judge decisions)"),
             ("write_in_", "writer_input (library entries given to question writers)"),
             ("questions_", "written_questions"),
             ("review_in_", "claim_review_input"), ("review_", "claim_review_output"),
             ("claims_", "drafted_claims"), ("abstracts_", "harvested_abstracts (restricted source text)"),
             ("v1ctx_", "library1_context_annotation"), ("v1_in_", "library1_context_input"),
             ("audit_in", "claim_audit_input"), ("audit_out", "claim_audit_output"),
             ("harvest", "harvest_log")]
    for prefix, label in table:
        if name.startswith(prefix):
            return label
    if name.endswith(".md"):
        return "agent_instructions"
    if name.endswith(".py"):
        return "build_helper_script"
    return "other"


def _json_count(path):
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (ValueError, UnicodeDecodeError) as error:
        return {"valid_json": False, "error": str(error)[:120]}
    if isinstance(data, list):
        return {"valid_json": True, "items": len(data)}
    if isinstance(data, dict):
        return {"valid_json": True, "keys": len(data)}
    return {"valid_json": True}


def inventory(build=BUILD):
    build = Path(build)
    if not build.is_dir():
        return {"build_dir": str(build), "exists": False, "files": []}
    files = []
    for p in sorted(x for x in build.rglob("*") if x.is_file()):
        rel = p.relative_to(build).as_posix()
        row = {"path": rel, "bytes": p.stat().st_size, "sha256": sha256_file(p), "kind": kind_of(rel),
               "modified_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(p.stat().st_mtime))}
        if p.suffix == ".json":
            row.update(_json_count(p))
        files.append(row)
    by_kind = Counter(f["kind"] for f in files)
    return {"format": "qhl-evlib2-inventory/1", "build_dir": str(build), "exists": True,
            "taken_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "n_files": len(files), "total_bytes": sum(f["bytes"] for f in files),
            "by_kind": dict(sorted(by_kind.items())), "files": files}


def _manifest_text(rows):
    return "".join(f"{r['sha256']}  evlib2/{r['path']}\n" for r in rows)


def backup(build=BUILD, out_dir=BACKUPS, stamp=None):
    """Archive the whole cache (deterministic member order and metadata) with a SHA-256 manifest inside
    and next to it. Writes only into out_dir."""
    inv = inventory(build)
    if not inv["exists"] or not inv["files"]:
        raise SystemExit(f"nothing to back up in {build}")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    stamp = stamp or time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    archive = out_dir / f"evlib2-backup-{stamp}.tar.gz"
    manifest = _manifest_text(inv["files"]).encode()
    inv_bytes = (json.dumps(inv, indent=1) + "\n").encode()
    with tarfile.open(archive, "w:gz", format=tarfile.PAX_FORMAT) as tar:
        def add_bytes(name, data):
            ti = tarfile.TarInfo(name)
            ti.size, ti.mtime, ti.mode = len(data), 0, 0o644
            tar.addfile(ti, io.BytesIO(data))
        add_bytes("MANIFEST.sha256", manifest)
        add_bytes("INVENTORY.json", inv_bytes)
        for row in inv["files"]:
            src = Path(build) / row["path"]
            ti = tar.gettarinfo(str(src), arcname=f"evlib2/{row['path']}")
            ti.uid = ti.gid = 0
            ti.uname = ti.gname = ""
            with open(src, "rb") as f:
                tar.addfile(ti, f)
    (out_dir / f"{archive.name}.MANIFEST.sha256").write_bytes(manifest)
    digest = sha256_file(archive)
    (out_dir / f"{archive.name}.sha256").write_text(f"{digest}  {archive.name}\n", encoding="utf-8")
    return {"archive": str(archive), "archive_sha256": digest, "archive_bytes": archive.stat().st_size,
            "files": inv["n_files"], "source_bytes": inv["total_bytes"]}


def verify_backup(archive, build=BUILD):
    """Restore into a temporary folder; every file must match the manifest, the manifest must list every
    restored file, and (when the live cache exists) every live file must match the restored copy."""
    archive = Path(archive)
    side = archive.with_name(archive.name + ".sha256")
    problems = []
    if side.exists():
        want = side.read_text(encoding="utf-8").split()[0]
        if sha256_file(archive) != want:
            problems.append("archive SHA-256 differs from its .sha256 file")
    with tempfile.TemporaryDirectory() as tmp:
        with tarfile.open(archive, "r:gz") as tar:
            for m in tar.getmembers():
                if m.name.startswith("/") or ".." in Path(m.name).parts or not (m.isfile() or m.isdir()):
                    raise SystemExit(f"refusing unsafe archive member {m.name!r}")
            tar.extractall(tmp, filter="data")
        tmp = Path(tmp)
        listed = {}
        for line in (tmp / "MANIFEST.sha256").read_text(encoding="utf-8").splitlines():
            digest, name = line.split("  ", 1)
            listed[name] = digest
        restored = {p.relative_to(tmp).as_posix() for p in (tmp / "evlib2").rglob("*") if p.is_file()}
        for name, digest in listed.items():
            p = tmp / name
            if not p.exists():
                problems.append(f"missing after restore: {name}")
            elif sha256_file(p) != digest:
                problems.append(f"checksum mismatch after restore: {name}")
        problems += [f"restored but not in manifest: {n}" for n in sorted(restored - set(listed))]
        live_diff = None
        if Path(build).is_dir():
            live = {f"evlib2/{r['path']}": r["sha256"] for r in inventory(build)["files"]}
            live_diff = {"only_in_live_cache": sorted(set(live) - set(listed)),
                         "only_in_backup": sorted(set(listed) - set(live)),
                         "changed_since_backup": sorted(n for n in set(live) & set(listed) if live[n] != listed[n])}
    return {"archive": str(archive), "files_in_manifest": len(listed), "files_restored": len(restored),
            "restore_ok": not problems, "problems": problems, "compared_with_live_cache": live_diff}


def check_vectors(build=BUILD, qvec=QVEC_PATH):
    """Recount question-vectors.npz independently: which texts it holds, and whether they are exactly the
    texts the pipeline encodes from the question files (question + conclusion, each conclusion, and the
    library-1 questions)."""
    import numpy as np
    z = np.load(qvec, allow_pickle=False)
    texts = [str(t) for t in z["texts"]]
    vec = z["vectors"]
    out = {"file": str(qvec.relative_to(ROOT)), "file_sha256": sha256_file(qvec), "n_texts": len(texts),
           "n_unique_texts": len(set(texts)), "vector_shape": list(vec.shape), "vector_dtype": str(vec.dtype)}
    v1 = json.loads(V1_QUESTIONS.read_text(encoding="utf-8"))["questions"]
    legacy = [q["question"] for q in v1]
    written = {}
    for split in ("dev", "test"):
        rows = []
        for p in sorted(Path(build).glob(f"questions_{split}_*.json")):
            rows += json.loads(p.read_text(encoding="utf-8"))
        written[split] = rows
    out["legacy_questions"] = {"n": len(legacy), "n_unique": len(set(legacy))}
    out["written_questions"] = {s: len(r) for s, r in written.items()}
    combined, conclusions = [], []
    for split in ("dev", "test"):
        for w in written[split]:
            q = " ".join(w["question"].split())
            c = " ".join(w["conclusion"].split())
            combined.append(q + " " + c)
            conclusions.append(c)
    expected = set(legacy) | set(combined) | set(conclusions)
    have = set(texts)
    out["expected_breakdown"] = {"legacy_question_texts": len(set(legacy)),
                                 "written_question_plus_conclusion_texts": len(set(combined)),
                                 "written_conclusion_texts": len(set(conclusions)),
                                 "overlaps_between_groups": len(set(legacy)) + len(set(combined))
                                 + len(set(conclusions)) - len(expected),
                                 "expected_unique_texts": len(expected)}
    out["texts_in_file_not_expected"] = len(have - expected)
    out["expected_texts_missing_from_file"] = len(expected - have)
    out["matches_question_files_exactly"] = have == expected
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("inventory").add_argument("--out")
    b = sub.add_parser("backup")
    b.add_argument("--out-dir", default=str(BACKUPS))
    v = sub.add_parser("verify-backup")
    v.add_argument("archive")
    sub.add_parser("check-vectors")
    a = ap.parse_args(argv)
    if a.cmd == "inventory":
        inv = inventory()
        if a.out:
            Path(a.out).write_text(json.dumps(inv, indent=1) + "\n", encoding="utf-8")
        print(json.dumps({k: inv[k] for k in inv if k != "files"}, indent=1))
    elif a.cmd == "backup":
        print(json.dumps(backup(out_dir=a.out_dir), indent=1))
    elif a.cmd == "verify-backup":
        r = verify_backup(a.archive)
        print(json.dumps(r, indent=1))
        return 0 if r["restore_ok"] else 1
    elif a.cmd == "check-vectors":
        print(json.dumps(check_vectors(), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
