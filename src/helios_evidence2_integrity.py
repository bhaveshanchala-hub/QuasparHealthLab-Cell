#!/usr/bin/env python3
"""Strict integrity checks for the evidence-2 benchmark. Evaluation stops on any problem.

The benchmark is a chain of private files in the build cache (.data-cache/evlib2) plus committed artifacts:

    write_in_{split}_{n}.json   library entries handed to question writers
    questions_{split}_{n}.json  written questions (one per writer-input entry)
    judge_in_{split}_{n}.json   blinded judging inputs: candidates under neutral labels C1..Ck
    judge_map_{split}.json      which library entry each neutral label is
    judge_{split}_{n}.json      completed answer keys, one file per judging input
    keys-ledger-{split}.json    SHA-256 of every file above, frozen when a split's keys are accepted

This module re-derives everything from those files and the committed library; it trusts no stored count,
flag or digest. Each stage requires the earlier ones:

    questions      exact counts (360 new development, 126 legacy development, 400 reserved test), unique ids,
                   no duplicated questions, every seed in the library and on the question's side of the
                   split, the seed's own study family, no study family on both sides, writer inputs matched
    judging:<s>    every question of split s in exactly one judging input; the map covers exactly those
                   questions and labels; every mapped entry exists and is the text the judge saw; the
                   writer's seed entry is in the pool
    keys:<s>       one complete, valid answer-key file per judging input
    frozen:<s>     the key ledger exists and every recorded file still has its recorded SHA-256
    train          questions + judging:dev + keys:dev + frozen:dev + library/embedding digests
    score          train + judging:test + keys:test + frozen:test + the frozen model's digest recomputed
                   from its content + the pre-registration's library, model and test-question digests

Answer-key policy. Whether keys must come from independent expert review (not automated judges) is decided
by the strictest of: the experiment manifest (experiments/evidence-library-2/key-policy.json, committed), a key
ledger or pre-registration that recorded the policy, the QHL_REQUIRE_HUMAN_KEYS=1 environment variable and the
--require-human-keys flag. An environment variable or argument can only strengthen it; once recorded, it cannot
be weakened without editing a committed or frozen file, which the checks then report.

Command line: python src/helios_evidence2_integrity.py check [--stage STAGE] [--require-human-keys]
              python src/helios_evidence2_integrity.py freeze-keys dev|test [--require-human-keys]
              python src/helios_evidence2_integrity.py set-policy --require-human-keys --by NAME
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / ".data-cache" / "evlib2"
EXP = ROOT / "experiments" / "evidence-library-2"
REVIEW_STORE = ROOT / ".data-cache" / "expert-review"
V1_QUESTIONS = ROOT / "experiments" / "evidence-library-1" / "questions.json"

EXPECTED = {"dev_written": 360, "dev_legacy": 126, "test_written": 400}
WRITE_FILES = 4
LABELS = ("supports", "contradicts", "related_not_applicable", "irrelevant")
VERDICTS = ("supported", "contradicted", "insufficient")
STAGES = ("questions", "judging:dev", "keys:dev", "frozen:dev", "train",
          "judging:test", "keys:test", "frozen:test", "score")
NO_FAMILY = "none: legacy question with no source entry (each is its own group)"


def sha_obj(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()


def sha_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _norm(text):
    return " ".join(str(text).lower().split())


class Ctx:
    """Inputs of one check: build dir, library claims, legacy questions, expected counts, artifact paths."""

    def __init__(self, build=None, library=None, legacy=None, expected=None, exp=None, write_files=None,
                 review_store=None):
        # defaults are read when the check runs (not when this module loads), so a rehearsal can redirect them
        self.build = Path(build or BUILD)
        self.exp = Path(exp or EXP)
        self.review_store = Path(review_store or REVIEW_STORE)
        self.library = library if library is not None else json.loads((self.exp / "library.json").read_text(encoding="utf-8"))
        self.claims = self.library["claims"]
        self.pos = {c["id"]: c for c in self.claims}
        self.legacy = legacy if legacy is not None else json.loads(V1_QUESTIONS.read_text(encoding="utf-8"))["questions"]
        self.expected = dict(EXPECTED, **(expected or {}))
        self.write_files = write_files or WRITE_FILES
        self.problems = []
        self.info = {}

    def bad(self, msg):
        self.problems.append(msg)

    def load(self, path, what):
        try:
            return json.loads(Path(path).read_text(encoding="utf-8"))
        except FileNotFoundError:
            self.bad(f"missing {what}: {Path(path).name}")
        except ValueError as error:
            self.bad(f"{what} is not valid JSON: {Path(path).name} ({str(error)[:80]})")
        return None


# ------------------------------------------------------------------------------------------------ questions

def questions(ctx):
    """Re-derive every question with its split and study family. Returns {qid: question} (also on failure)."""
    out = {}
    texts = defaultdict(list)
    for q in ctx.legacy:
        qid = "v1_" + str(q["id"])
        if qid in out:
            ctx.bad(f"duplicated question id {qid}")
        gold = [g for g in (q.get("gold_claims") or [])]
        fams = sorted({ctx.pos[g]["study_family"] for g in gold if g in ctx.pos})
        missing_gold = [g for g in gold if g not in ctx.pos]
        if missing_gold:
            ctx.bad(f"{qid}: legacy gold entries not in the library: {missing_gold[:3]}")
        if gold and not fams:
            ctx.bad(f"{qid}: no study family can be assigned")
        sides = {ctx.pos[g]["split"] for g in gold if g in ctx.pos}
        if sides - {"dev"}:
            ctx.bad(f"{qid}: a legacy (development) question cites reserved-test entries")
        out[qid] = {"id": qid, "set": "dev", "origin": "legacy", "question": q["question"], "conclusion": None,
                    "seed": None, "families": fams or [NO_FAMILY]}
        texts[_norm(q["question"])].append(qid)
    for split in ("dev", "test"):
        files = sorted(ctx.build.glob(f"questions_{split}_*.json"))
        names = {p.name for p in files}
        want = {f"questions_{split}_{n}.json" for n in range(ctx.write_files)}
        for n in sorted(want - names):
            ctx.bad(f"missing written-question file {n}")
        for n in sorted(names - want):
            ctx.bad(f"unexpected written-question file {n}")
        for n in range(ctx.write_files):
            rows = ctx.load(ctx.build / f"questions_{split}_{n}.json", "written-question file")
            winp = ctx.load(ctx.build / f"write_in_{split}_{n}.json", "writer-input file")
            if rows is None:
                continue
            if not isinstance(rows, list):
                ctx.bad(f"questions_{split}_{n}.json is not a list")
                continue
            seeds_in = [w.get("id") for w in winp] if isinstance(winp, list) else []
            seeds_q = []
            for w in rows:
                qid = w.get("qid")
                if not qid or not isinstance(qid, str):
                    ctx.bad(f"questions_{split}_{n}.json: a question has no id")
                    continue
                if not qid.startswith(f"{split}_{n}_"):
                    ctx.bad(f"{qid}: id does not belong to questions_{split}_{n}.json")
                if qid in out:
                    ctx.bad(f"duplicated question id {qid}")
                for field in ("question", "conclusion", "seed", "intended"):
                    if not w.get(field):
                        ctx.bad(f"{qid}: missing {field}")
                if w.get("intended") and w["intended"] not in VERDICTS:
                    ctx.bad(f"{qid}: unknown intended answer {w['intended']!r}")
                seed = w.get("seed")
                seeds_q.append(seed)
                c = ctx.pos.get(seed)
                fams = []
                if c is None:
                    ctx.bad(f"{qid}: seed entry {seed!r} is not in the library")
                else:
                    if c.get("split") != split:
                        ctx.bad(f"{qid}: seed entry is a {c.get('split')} entry, question is {split}")
                    if not c.get("study_family"):
                        ctx.bad(f"{qid}: seed entry has no study family")
                    else:
                        fams = [c["study_family"]]
                out[qid] = {"id": qid, "set": split, "origin": "written", "question": w.get("question"),
                            "conclusion": w.get("conclusion"), "seed": seed, "families": fams,
                            "file": n, "intended": w.get("intended")}
                texts[_norm(w.get("question", ""))].append(qid)
            if isinstance(winp, list):
                if Counter(seeds_q) != Counter(seeds_in):
                    extra = sorted(set(seeds_q) - set(seeds_in))
                    lost = sorted(set(seeds_in) - set(seeds_q))
                    dup = sorted(s for s, k in Counter(seeds_q).items() if k > 1)
                    ctx.bad(f"questions_{split}_{n}.json does not match write_in_{split}_{n}.json "
                            f"(not in writer input: {extra[:3]}; no question: {lost[:3]}; seed twice: {dup[:3]})")
    for t, ids in texts.items():
        if len(ids) > 1:
            ctx.bad(f"duplicated question text in {sorted(ids)[:4]}")
    counts = {"dev_written": sum(1 for q in out.values() if q["set"] == "dev" and q["origin"] == "written"),
              "dev_legacy": sum(1 for q in out.values() if q["origin"] == "legacy"),
              "test_written": sum(1 for q in out.values() if q["set"] == "test")}
    for k, want in ctx.expected.items():
        if counts[k] != want:
            ctx.bad(f"expected {want} {k.replace('_', ' ')} questions, found {counts[k]}")
    fam_side = defaultdict(set)
    for q in out.values():
        for f in q["families"]:
            if f != NO_FAMILY:
                fam_side[f].add(q["set"])
    both = sorted(f for f, s in fam_side.items() if len(s) > 1)
    if both:
        ctx.bad(f"study families on both sides of the split: {both[:5]}")
    ctx.info["question_counts"] = counts
    ctx.info["questions_without_study_family"] = sum(1 for q in out.values() if q["families"] == [NO_FAMILY])
    ctx.info["question_digest"] = {s: sha_obj(sorted((q["id"], " ".join(str(q["question"]).split()),
                                                      " ".join(str(q["conclusion"]).split()) if q["conclusion"] else None)
                                                     for q in out.values() if q["set"] == s))
                                   for s in ("dev", "test")}
    return out


# -------------------------------------------------------------------------------------------- judging, keys

def judging_files(ctx, split):
    files = sorted(ctx.build.glob(f"judge_in_{split}_*.json"), key=lambda p: int(p.stem.rsplit("_", 1)[1]))
    nums = [int(p.stem.rsplit("_", 1)[1]) for p in files]
    if nums != list(range(len(nums))):
        ctx.bad(f"judging inputs for {split} are not numbered 0..{len(nums) - 1}: {nums}")
    return files


def judging(ctx, split, qs):
    files = judging_files(ctx, split)
    if not files:
        ctx.bad(f"no judging inputs for {split}")
        return {}
    mapping = ctx.load(ctx.build / f"judge_map_{split}.json", f"judging map for {split}")
    want = {qid for qid, q in qs.items() if q["set"] == split}
    seen = Counter()
    items_by_q = {}
    for p in files:
        items = ctx.load(p, "judging input") or []
        for it in items:
            qid = it.get("qid")
            seen[qid] += 1
            items_by_q[qid] = (p.name, it)
    for qid, k in seen.items():
        if k > 1:
            ctx.bad(f"{qid} appears in {k} judging inputs")
    for qid in sorted(set(seen) - want)[:10]:
        ctx.bad(f"{qid} is in the {split} judging inputs but is not a {split} question")
    for qid in sorted(want - set(seen))[:10]:
        ctx.bad(f"{qid} has no {split} judging input")
    if len(want - set(seen)) > 10:
        ctx.bad(f"... {len(want - set(seen)) - 10} more {split} questions without judging input")
    if mapping is None:
        return items_by_q
    if set(mapping) != set(seen):
        lost = sorted(set(seen) - set(mapping))
        extra = sorted(set(mapping) - set(seen))
        ctx.bad(f"judging map for {split} does not match its inputs (no mapping: {lost[:4]}; mapping only: {extra[:4]})")
    for qid, (fname, it) in items_by_q.items():
        q = qs.get(qid)
        labels = {c.get("label") for c in it.get("candidates", [])}
        m = mapping.get(qid)
        if m is None:
            continue
        if labels != set(m):
            ctx.bad(f"{qid}: candidate labels in {fname} differ from the judging map")
            continue
        if q is not None and " ".join(str(it.get("question", "")).split()) != " ".join(str(q["question"]).split()):
            ctx.bad(f"{qid}: question text in {fname} differs from the written question")
        if q is not None and (it.get("conclusion") or None) and q["conclusion"] and \
                " ".join(it["conclusion"].split()) != " ".join(str(q["conclusion"]).split()):
            ctx.bad(f"{qid}: conclusion in {fname} differs from the written question")
        for c in it.get("candidates", []):
            entry = ctx.pos.get(m[c["label"]])
            if entry is None:
                ctx.bad(f"{qid}: {c['label']} maps to {m[c['label']]!r}, which is not in the library")
            elif c.get("statement") != entry["statement"]:
                ctx.bad(f"{qid}: {c['label']} text is not the statement of the mapped entry {entry['id']}")
        if q is not None and q.get("seed") and q["seed"] not in m.values():
            ctx.bad(f"{qid}: the writer's seed entry is missing from its judging pool")
    ctx.info[f"judging_{split}"] = {"inputs": len(files), "questions": len(seen)}
    return items_by_q


def judge_problems(items, judged):
    probs = []
    if not isinstance(judged, list) or [i["qid"] for i in items] != [j.get("qid") for j in judged]:
        return ["one object per item, same qids, same order"]
    for i, j in zip(items, judged):
        labs = j.get("labels") or {}
        if set(labs) != {c["label"] for c in i["candidates"]}:
            probs.append(f"{i['qid']}: labels must cover every candidate exactly once")
        if any(v not in LABELS for v in labs.values()):
            probs.append(f"{i['qid']}: unknown label")
        if j.get("verdict") not in VERDICTS:
            probs.append(f"{i['qid']}: unknown verdict")
            continue
        vals = set(labs.values())
        if j["verdict"] == "supported" and "supports" not in vals:
            probs.append(f"{i['qid']}: supported needs a supports label")
        if j["verdict"] == "contradicted" and "contradicts" not in vals:
            probs.append(f"{i['qid']}: contradicted needs a contradicts label")
    return probs


def keys(ctx, split):
    files = judging_files(ctx, split)
    done, missing, invalid = 0, [], []
    for p in files:
        kp = ctx.build / p.name.replace("judge_in_", "judge_")
        items = ctx.load(p, "judging input") or []
        if not kp.exists():
            missing.append(kp.name)
            continue
        judged = ctx.load(kp, "answer key")
        if judged is None:
            invalid.append(kp.name)
            continue
        probs = judge_problems(items, judged)
        if probs:
            invalid.append(kp.name)
            ctx.bad(f"{kp.name}: {probs[:3]}")
        else:
            done += len(items)
    if missing:
        ctx.bad(f"answer keys missing for {split}: {missing}")
    total = ctx.info.get(f"judging_{split}", {}).get("questions")
    key_sources(ctx, split, files)
    ctx.info[f"keys_{split}"] = {"files_present": len(files) - len(missing), "files_expected": len(files),
                                 "questions_with_valid_keys": done, "questions": total,
                                 "missing_files": missing, "invalid_files": invalid}


HUMAN = "human_expert_review"
AUTOMATED = "automated_judge"


def sources_path(ctx, split):
    return ctx.build / f"key-sources-{split}.json"


def key_sources(ctx, split, files=None):
    """Where each answer-key file came from. Pools without an entry in key-sources-<split>.json are automated.
    A pool recorded as human expert review must still be the exact file the review export produced."""
    files = files if files is not None else judging_files(ctx, split)
    rec = {}
    if sources_path(ctx, split).exists():
        rec = ctx.load(sources_path(ctx, split), f"key sources for {split}") or {}
    out, counts = {}, Counter()
    for p in files:
        pool = p.stem.replace("judge_in_", "")
        kp = ctx.build / f"judge_{pool}.json"
        n = len(ctx.load(p, "judging input") or [])
        r = rec.get(pool)
        if r is None:
            out[pool] = AUTOMATED if kp.exists() else None
        else:
            out[pool] = r.get("source")
            if r.get("source") != HUMAN:
                ctx.bad(f"key sources for {split}: {pool} has unknown source {r.get('source')!r}")
            elif not kp.exists() or sha_file(kp) != r.get("key_sha256"):
                ctx.bad(f"{kp.name} is recorded as human expert review but is not the exported file")
            elif not (ctx.build / "key-provenance" / f"provenance_{pool}.json").exists():
                ctx.bad(f"{kp.name} is recorded as human expert review but its provenance file is missing")
        if out[pool]:
            counts[out[pool]] += n
    for pool in sorted(set(rec) - set(out)):
        ctx.bad(f"key sources for {split} name {pool}, which has no judging input")
    ctx.info[f"key_sources_{split}"] = {"questions_by_source": dict(counts), "pools": out}
    return out


def ledger_path(ctx, split):
    return ctx.build / f"keys-ledger-{split}.json"


def ledger_files(ctx, split):
    names = [p.name for p in judging_files(ctx, split)]
    names += [n.replace("judge_in_", "judge_") for n in names]
    names += [f"judge_map_{split}.json"]
    names += [f"questions_{split}_{n}.json" for n in range(ctx.write_files)]
    names += [f"write_in_{split}_{n}.json" for n in range(ctx.write_files)]
    if sources_path(ctx, split).exists():
        names.append(sources_path(ctx, split).name)
        names += sorted(f"key-provenance/{p.name}" for p in (ctx.build / "key-provenance").glob(f"provenance_{split}_*.json"))
    return sorted(names)


def verify_human_keys(ctx, split):
    """Human key files must be what the review history yields now, not just what an export once produced."""
    pools = [p for p, src in ctx.info.get(f"key_sources_{split}", {}).get("pools", {}).items() if src == HUMAN]
    if not pools:
        return
    if not (ctx.review_store / "history.jsonl").exists():
        ctx.bad(f"{split} keys recorded as human expert review cannot be checked: the review history "
                f"({ctx.review_store.name}) is not available")
        return
    import helios_review as hr     # imported here: helios_review itself builds on this module
    try:
        review = hr.Review(ctx.review_store, packets=hr.Packets(split, ctx), split=split)
        for msg in review.verify_installed(ctx.build, pools):
            ctx.bad(msg)
    except hr.ReviewRefused as error:
        ctx.bad(f"{split} human keys could not be checked against the review history: {error}")


def freeze_keys(ctx, split, qs=None, require_human=None):
    """Accept a split's keys: only after every earlier check passes, under the effective key policy, and never
    over an existing ledger. Records the SHA-256 of each file and the policy in force."""
    if ledger_path(ctx, split).exists():
        return {"frozen": False, "problems": [f"the {split} keys are already frozen ({ledger_path(ctx, split).name}); "
                                              "a frozen ledger is never overwritten"]}
    qs = qs if qs is not None else questions(ctx)
    judging(ctx, split, qs)
    keys(ctx, split)
    pol = policy(ctx, require_human)
    enforce_policy(ctx, split, pol)
    if not ctx.problems:
        verify_human_keys(ctx, split)
    if ctx.problems:
        return {"frozen": False, "problems": ctx.problems, "policy": pol}
    led = {"format": "qhl-evidence-keys-ledger/2", "split": split,
           "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "files": {n: sha_file(ctx.build / n) for n in ledger_files(ctx, split)},
           "question_digest": ctx.info["question_digest"][split],
           "key_sources": ctx.info[f"key_sources_{split}"]["questions_by_source"],
           "policy": {"human_keys_required": pol["human_keys_required"], "because": pol["because"]},
           "basis": "per pool, see key_sources: automated judges, or exported independent expert review"}
    fd = os.open(ledger_path(ctx, split), os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)   # never overwrite
    with os.fdopen(fd, "w") as fh:
        fh.write(json.dumps(led, indent=1) + "\n")
    return {"frozen": True, "ledger": str(ledger_path(ctx, split)), "files": len(led["files"]), "policy": pol}


def frozen(ctx, split):
    led = ctx.load(ledger_path(ctx, split), f"key ledger for {split} (run freeze-keys after the keys are complete)")
    if led is None:
        return
    now = set(ledger_files(ctx, split))
    if set(led["files"]) != now:
        ctx.bad(f"key ledger for {split} lists different files than the build directory holds")
    for name, digest in led["files"].items():
        p = ctx.build / name
        if not p.exists():
            ctx.bad(f"{name} was in the {split} key ledger and is now missing")
        elif sha_file(p) != digest:
            ctx.bad(f"{name} changed after the {split} keys were frozen")


# ------------------------------------------------------------------------------------------------- digests

def library_digests(ctx):
    lib_sha = sha_obj(ctx.claims)
    ctx.info["library_sha256"] = lib_sha
    emb = ctx.exp / "embeddings.npz"
    if emb.exists():
        import numpy as np
        z = np.load(emb, allow_pickle=False)
        if str(z["library_sha256"]) != lib_sha:
            ctx.bad("embeddings.npz was computed for a different library")
        if [str(x) for x in z["ids"]] != [c["id"] for c in ctx.claims]:
            ctx.bad("embeddings.npz entry order differs from the library")
    return lib_sha


def model_digest(ctx, model):
    """Recompute the model's digest from its content; never trust the stored field alone."""
    recomputed = sha_obj({k: v for k, v in model.items() if k != "sha256"})
    if model.get("sha256") != recomputed:
        ctx.bad("model.json content does not match its recorded digest (weights or settings were altered)")
    if model.get("library_sha256") != ctx.info.get("library_sha256"):
        ctx.bad("model.json was trained on a different library")
    return recomputed


# ---------------------------------------------------------------------------------------------------- run

def human_keys_required():
    """Environment switch: QHL_REQUIRE_HUMAN_KEYS=1 (it can only strengthen the recorded policy).
    HELIOS_REQUIRE_HUMAN_KEYS=1 is the same switch under the current name; either one turns it on."""
    return "1" in (os.environ.get("QHL_REQUIRE_HUMAN_KEYS", ""), os.environ.get("HELIOS_REQUIRE_HUMAN_KEYS", ""))


def manifest_path(ctx):
    return ctx.exp / "key-policy.json"


def policy(ctx, require_human=None):
    """Effective answer-key policy: the strictest of every place it can be recorded. An environment variable or
    argument can strengthen it; nothing at run time can weaken it."""
    because = []
    if require_human:
        because.append("requested for this run (argument or --require-human-keys)")
    if human_keys_required():
        because.append("environment QHL_REQUIRE_HUMAN_KEYS=1")
    mp = manifest_path(ctx)
    if mp.exists():
        man = ctx.load(mp, "key policy manifest")
        if man is not None:
            if man.get("format") != "qhl-evidence-key-policy/1" or not isinstance(man.get("human_keys_required"), bool):
                ctx.bad(f"{mp.name} is not a valid key policy manifest")
            elif man["human_keys_required"]:
                because.append(f"experiment manifest {mp.name} (set by {man.get('set_by')}, {man.get('set_utc')})")
    for split in ("dev", "test"):
        lp = ledger_path(ctx, split)
        if lp.exists():
            try:
                led = json.loads(lp.read_text(encoding="utf-8"))
            except ValueError:
                continue                       # frozen() reports an unreadable ledger
            if (led.get("policy") or {}).get("human_keys_required"):
                because.append(f"recorded in the frozen {split} key ledger")
    pp = ctx.exp / "preregistration.json"
    if pp.exists():
        try:
            if json.loads(pp.read_text(encoding="utf-8")).get("human_keys_required"):
                because.append("recorded in the pre-registration")
        except ValueError:
            pass
    return {"human_keys_required": bool(because), "because": because}


def enforce_policy(ctx, split, pol):
    auto = ctx.info.get(f"key_sources_{split}", {}).get("questions_by_source", {}).get(AUTOMATED, 0)
    if pol["human_keys_required"] and auto:
        ctx.bad(f"{auto} {split} questions have automated answer keys; the policy requires keys from independent "
                f"expert review ({'; '.join(pol['because'])})")


def set_policy(ctx, human_keys_required=True, by=""):
    """Record the answer-key policy in the experiment manifest. It can be made stricter, never weaker."""
    if not str(by).strip():
        raise SystemExit("say who sets the policy (--by)")
    mp = manifest_path(ctx)
    old = json.loads(mp.read_text(encoding="utf-8")) if mp.exists() else None
    if old and old.get("human_keys_required") and not human_keys_required:
        raise SystemExit(f"{mp.name} requires human answer keys; the policy is never weakened by this command")
    if not human_keys_required:
        raise SystemExit("only the stricter policy (--require-human-keys) can be recorded")
    if old and old.get("human_keys_required"):
        return old
    rec = {"format": "qhl-evidence-key-policy/1", "human_keys_required": True, "set_by": str(by).strip(),
           "set_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "meaning": "Every answer key used to freeze, ingest, train, cross-validate, pre-register or score must "
                      "come from independent expert review; automated judge keys are refused.",
           "how_to_change": "Only by editing this committed file, which version control records."}
    mp.parent.mkdir(parents=True, exist_ok=True)
    mp.write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8")
    return rec


def check(stage="questions", ctx=None, model=None, prereg=None, require_human=None):
    """Run every check up to `stage`. Returns {"ok", "stage", "problems", "info"}."""
    if stage not in STAGES:
        raise ValueError(f"unknown stage {stage!r}; one of {STAGES}")
    ctx = ctx or Ctx()
    pol = policy(ctx, require_human)
    upto = STAGES[:STAGES.index(stage) + 1]
    qs = questions(ctx)
    library_digests(ctx)
    for st in upto[1:]:
        if st.startswith("judging:"):
            judging(ctx, st.split(":")[1], qs)
        elif st.startswith("keys:"):
            keys(ctx, st.split(":")[1])
            enforce_policy(ctx, st.split(":")[1], pol)
        elif st.startswith("frozen:"):
            frozen(ctx, st.split(":")[1])
    if stage == "score":
        model = model if model is not None else ctx.load(ctx.exp / "model.json", "frozen model")
        prereg = prereg if prereg is not None else ctx.load(ctx.exp / "preregistration.json", "pre-registration")
        if model is not None:
            m_sha = model_digest(ctx, model)
            if prereg is not None:
                if prereg.get("frozen_model_sha256") != m_sha:
                    ctx.bad("the model is not the pre-registered frozen model")
                if prereg.get("library_sha256") != ctx.info["library_sha256"]:
                    ctx.bad("the library is not the pre-registered library")
                if prereg.get("test_questions_sha256") != ctx.info["question_digest"]["test"]:
                    ctx.bad("the reserved test questions are not the pre-registered set")
    ctx.info["policy"] = pol
    return {"ok": not ctx.problems, "stage": stage, "problems": ctx.problems, "info": ctx.info}


def require(stage, **kw):
    """Stop (SystemExit) unless every check up to `stage` passes."""
    r = check(stage, **kw)
    if not r["ok"]:
        head = "\n  - ".join(r["problems"][:25])
        more = f"\n  ... and {len(r['problems']) - 25} more" if len(r["problems"]) > 25 else ""
        raise SystemExit(f"benchmark integrity check '{stage}' failed; evaluation stopped:\n  - {head}{more}")
    return r


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check")
    c.add_argument("--stage", default="score", choices=STAGES)
    c.add_argument("--require-human-keys", action="store_true", help="refuse automated answer keys")
    f = sub.add_parser("freeze-keys")
    f.add_argument("split", choices=["dev", "test"])
    f.add_argument("--require-human-keys", action="store_true", help="refuse automated answer keys")
    sp = sub.add_parser("set-policy", help="record the stricter answer-key policy in the experiment manifest")
    sp.add_argument("--require-human-keys", action="store_true", required=True)
    sp.add_argument("--by", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "set-policy":
        print(json.dumps(set_policy(Ctx(), True, a.by), indent=1))
        return 0
    if a.cmd == "check":
        r = check(a.stage, require_human=a.require_human_keys or None)
        print(json.dumps(r, indent=1))
        return 0 if r["ok"] else 1
    r = freeze_keys(Ctx(), a.split, require_human=a.require_human_keys or None)
    print(json.dumps(r, indent=1))
    return 0 if r["frozen"] else 1


if __name__ == "__main__":
    sys.exit(main())
