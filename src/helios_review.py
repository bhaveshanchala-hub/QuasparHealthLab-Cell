"""Independent scientific review of the evidence-library-2 benchmark by qualified researchers.

Researchers read one question at a time: the research question, the proposed conclusion, each candidate
library entry (plain statement, verbatim supporting passage from the source abstract, study population,
experimental context, limitations, contradicting findings) and links to the original source. Each reviewer
labels every candidate and records a verdict without seeing anyone else's review or any automated
assessment. Two independent reviews from verified reviewers are needed per question; when they disagree a
third verified reviewer, who did not review that question, adjudicates with a written rationale.

Everything is recorded in an append-only, hash-chained history (`history.jsonl`): each event carries the
SHA-256 of the previous one, so editing, deleting or reordering any past event breaks the chain and every
later write is refused. A correction is a new event; nothing is overwritten.

Automated and human assessments stay separate:
  * reviewers are never shown the automated answer keys, the writer's intended answer or other reviews;
  * human keys are exported to their own folder (`keys/`) with provenance, never into the automated files;
  * `compare-automated` writes a separately labelled report and is not part of the review page.

Identity is self-declared on this local, single-machine tool: qualifications are attested at registration
and must be confirmed by the study coordinator from the command line (`verify-reviewer`) before a
reviewer's work counts. A multi-site study would need authenticated accounts; nothing here is deployed.

Data stay local in the git-ignored `.data-cache/expert-review/` folder.

    python src/helios_review.py status
    python src/helios_review.py verify-chain
    python src/helios_review.py verify-reviewer REVIEWER_ID --by COORDINATOR_NAME --evidence "CV checked"
    python src/helios_review.py agreement
    python src/helios_review.py export-keys --split dev
    python src/helios_review.py install-keys --split dev [--replace-automated]
    python src/helios_review.py compare-automated --split dev
"""
import argparse
import hashlib
import json
import os
import random
import re
import sys
import threading
import time
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helios_evidence2_integrity as hi  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
STORE = ROOT / ".data-cache" / "expert-review"
LABELS = hi.LABELS
VERDICTS = hi.VERDICTS
DIRECTNESS = ("measured", "inferred")
CONFIDENCE = ("low", "medium", "high")
REQUIRED_REVIEWS = 2
EVENT_TYPES = ("reviewer_registered", "qualification_verified", "review_submitted", "adjudication_submitted",
               "keys_installed")
MAX_TEXT = 4000
ID_RE = re.compile(r"^[a-z0-9][a-z0-9_-]{2,39}$")

LABEL_GUIDE = {
    "supports": "Bears directly on the question in the same biological context and agrees with the proposed "
                "conclusion (for a question without a conclusion: answers it).",
    "contradicts": "Same context, and the finding goes against the proposed conclusion (opposite direction, or "
                   "no effect where one is claimed).",
    "related_not_applicable": "Same topic, but the context differs in a way that matters: species or model "
                              "system, specimen, immune-cell source, measurement, cancer type, primary vs "
                              "metastasis, association offered as causation, cohort average for one patient.",
    "irrelevant": "A different topic.",
}
VERDICT_RULE = ("supported: at least one supports and none contradicts; contradicted: at least one contradicts "
                "and none supports; insufficient: neither, or applicable entries disagree with each other.")


class ReviewRefused(ValueError):
    pass


def sha_obj(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, ensure_ascii=False).encode()).hexdigest()


def now_utc():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def derived_verdict(labels):
    vals = set(labels.values())
    if "supports" in vals and "contradicts" not in vals:
        return "supported"
    if "contradicts" in vals and "supports" not in vals:
        return "contradicted"
    return "insufficient"


# ------------------------------------------------------------------------------------------------- history

class History:
    """Append-only JSON-lines log; event n stores the hash of event n-1 and its own hash."""

    def __init__(self, store=STORE):
        self.store = Path(store)
        self.path = self.store / "history.jsonl"
        self.lock = threading.Lock()

    def events(self):
        if not self.path.exists():
            return []
        out = []
        for n, line in enumerate(self.path.read_text(encoding="utf-8").splitlines()):
            try:
                out.append(json.loads(line))
            except ValueError:
                out.append({"_unreadable_line": n})
        return out

    def verify(self, events=None):
        events = self.events() if events is None else events
        prev = "0" * 64
        for n, e in enumerate(events):
            body = {k: v for k, v in e.items() if k != "hash"}
            if "_unreadable_line" in e:
                return {"ok": False, "events": len(events), "first_problem": f"event {n} is not valid JSON"}
            if e.get("seq") != n:
                return {"ok": False, "events": len(events),
                        "first_problem": f"position {n} holds event {e.get('seq')} (events deleted, inserted or "
                                         "reordered; the chain no longer follows)"}
            if e.get("prev") != prev:
                return {"ok": False, "events": len(events),
                        "first_problem": f"event {n} does not follow event {n - 1} (deleted, inserted or reordered)"}
            if e.get("type") not in EVENT_TYPES:
                return {"ok": False, "events": len(events), "first_problem": f"event {n} has unknown type"}
            if sha_obj(body) != e.get("hash"):
                return {"ok": False, "events": len(events), "first_problem": f"event {n} was edited after it was written"}
            prev = e["hash"]
        return {"ok": True, "events": len(events), "head": prev, "first_problem": None}

    def append(self, etype, actor, payload):
        if etype not in EVENT_TYPES:
            raise ReviewRefused(f"unknown event type {etype}")
        with self.lock:
            events = self.events()
            chk = self.verify(events)
            if not chk["ok"]:
                raise ReviewRefused(f"the review history failed its integrity check ({chk['first_problem']}); "
                                    "nothing more can be recorded until it is restored from a backup")
            body = {"seq": len(events), "time_utc": now_utc(), "type": etype, "actor": actor,
                    "payload": payload, "prev": events[-1]["hash"] if events else "0" * 64}
            event = dict(body, hash=sha_obj(body))
            self.store.mkdir(parents=True, exist_ok=True)
            fd = os.open(self.path, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o600)
            try:
                os.write(fd, (json.dumps(event, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8"))
                os.fsync(fd)
            finally:
                os.close(fd)
            return event


# ------------------------------------------------------------------------------------------------- packets

def _links(src):
    links = []
    if src.get("pmid"):
        links.append({"label": f"PubMed {src['pmid']}", "url": f"https://pubmed.ncbi.nlm.nih.gov/{src['pmid']}/"})
    if src.get("doi"):
        links.append({"label": f"DOI {src['doi']}", "url": f"https://doi.org/{src['doi']}"})
    if src.get("pmcid"):
        links.append({"label": f"Full text {src['pmcid']}", "url": f"https://pmc.ncbi.nlm.nih.gov/articles/{src['pmcid']}/"})
    if src.get("reactome_id"):
        links.append({"label": f"Reactome {src['reactome_id']}",
                      "url": f"https://reactome.org/content/detail/{src['reactome_id']}"})
    return links


def _candidate(label, e):
    src = e.get("source") or {}
    return {"label": label, "statement": e["statement"], "passage": e.get("quote"),
            "passage_basis": "verbatim sentence from the source abstract" if src.get("database") == "PubMed"
            else "curated database record",
            "study_population": e.get("study_population"), "cancer_type": e.get("cancer_type"),
            "measurement_type": e.get("measurement_type"), "context": e.get("context") or {},
            "limitations": e.get("limitations") or [], "contradictory_findings": e.get("contradictory_findings") or [],
            "publication_type": e.get("publication_type"), "primary_research": e.get("is_primary_research"),
            "publication_year": e.get("publication_year"), "evidence_strength": e.get("evidence_strength"),
            "strength_rationale": e.get("strength_rationale"),
            "source": {"citation": src.get("citation"), "title": src.get("title"), "journal": src.get("journal"),
                       "database": src.get("database"), "links": _links(src)}}


class Packets:
    """Review packets built only from judging inputs that pass the benchmark integrity checks.

    A packet never contains library entry ids, the writer's intended answer or any automated label."""

    def __init__(self, split="dev", ctx=None):
        self.split = split
        ctx = ctx or hi.Ctx()
        result = hi.check(f"judging:{split}", ctx)
        if not result["ok"]:
            raise ReviewRefused("review packets are built only from consistent judging inputs: "
                                + "; ".join(result["problems"][:5]))
        mapping = json.loads((ctx.build / f"judge_map_{split}.json").read_text())
        self.items, self.pool_of, self.pools = {}, {}, {}
        for p in hi.judging_files(ctx, split):
            pool = p.stem.replace("judge_in_", "")
            items = json.loads(p.read_text())
            self.pools[pool] = items
            for it in items:
                self.items[it["qid"]] = (it, mapping[it["qid"]])
                self.pool_of[it["qid"]] = pool
        self.pos = ctx.pos
        self.order = list(self.items)
        self.question_digest = result["info"]["question_digest"][split]

    def labels(self, qid):
        return [c["label"] for c in self.items[qid][0]["candidates"]]

    def packet(self, qid):
        if qid not in self.items:
            raise ReviewRefused(f"unknown question {qid}")
        it, m = self.items[qid]
        return {"qid": qid, "split": self.split, "position": self.order.index(qid) + 1, "of": len(self.order),
                "question": it["question"], "conclusion": it.get("conclusion") or None,
                "candidates": [_candidate(c["label"], self.pos[m[c["label"]]]) for c in it["candidates"]]}


# -------------------------------------------------------------------------------------------------- state

class Review:
    def __init__(self, store=STORE, packets=None, split="dev", required=REQUIRED_REVIEWS):
        self.history = History(store)
        self.store = Path(store)
        self._packets = packets
        self.split = split
        self.required = required

    @property
    def packets(self):
        if self._packets is None:
            self._packets = Packets(self.split)
        return self._packets

    # ---- derived state
    def state(self):
        events = self.history.events()
        chain = self.history.verify(events)
        reviewers, reviews, adjudications = {}, defaultdict(dict), {}
        for e in events if chain["ok"] else []:
            p = e["payload"]
            if e["type"] == "reviewer_registered":
                reviewers[p["reviewer_id"]] = dict(p, registered_utc=e["time_utc"], verified=None)
            elif e["type"] == "qualification_verified" and p["reviewer_id"] in reviewers:
                reviewers[p["reviewer_id"]]["verified"] = {"by": p["by"], "evidence": p["evidence"],
                                                           "time_utc": e["time_utc"]}
            elif e["type"] == "review_submitted":
                reviews[p["qid"]][p["reviewer_id"]] = dict(p, hash=e["hash"], time_utc=e["time_utc"])
            elif e["type"] == "adjudication_submitted":
                adjudications[p["qid"]] = dict(p, hash=e["hash"], time_utc=e["time_utc"])
        return {"chain": chain, "reviewers": reviewers, "reviews": reviews, "adjudications": adjudications}

    def counted(self, st, qid):
        """Latest non-recused review of each verified reviewer, in submission order."""
        out = [r for rid, r in st["reviews"].get(qid, {}).items()
               if not r.get("recused") and (st["reviewers"].get(rid) or {}).get("verified")]
        return sorted(out, key=lambda r: r["time_utc"] + r["hash"])

    @staticmethod
    def key_of(r):
        return {"labels": r["labels"], "verdict": r["verdict"], "directness": r.get("directness")}

    def status(self, st, qid):
        revs = self.counted(st, qid)
        adj = st["adjudications"].get(qid)
        if adj and sorted(adj["considered"]) == sorted(r["hash"] for r in revs):
            return "adjudicated"
        if len(revs) < self.required:
            return "awaiting_reviews"
        keys = [self.key_of(r) for r in revs]
        return "agreed" if all(k == keys[0] for k in keys) else "disagreement"

    # ---- actions
    def register(self, payload):
        rid = str(payload.get("reviewer_id") or "").strip().lower()
        if not ID_RE.match(rid):
            raise ReviewRefused("reviewer id: 3-40 lower-case letters, digits, '-' or '_'")
        st = self.state()
        if rid in st["reviewers"]:
            raise ReviewRefused(f"reviewer {rid} is already registered")
        rec = {"reviewer_id": rid}
        for f in ("name", "highest_degree", "field_of_expertise", "conflicts_of_interest"):
            v = str(payload.get(f) or "").strip()
            if not v or len(v) > 400:
                raise ReviewRefused(f"{f.replace('_', ' ')} is required (at most 400 characters)")
            rec[f] = v
        try:
            rec["years_research_experience"] = int(payload.get("years_research_experience"))
        except (TypeError, ValueError):
            raise ReviewRefused("years of research experience must be a whole number") from None
        if not 0 <= rec["years_research_experience"] <= 70:
            raise ReviewRefused("years of research experience must be between 0 and 70")
        if payload.get("attestation") is not True:
            raise ReviewRefused("the qualification and independence attestation must be accepted")
        rec["attestation"] = ("I hold the stated qualifications, will review independently without consulting "
                              "other reviewers, automated assessments or the question writers, and will recuse "
                              "myself from any question where I have a conflict of interest.")
        self.history.append("reviewer_registered", rid, rec)
        return rec

    def verify_reviewer(self, rid, by, evidence):
        st = self.state()
        if rid not in st["reviewers"]:
            raise ReviewRefused(f"unknown reviewer {rid}")
        if not str(by).strip() or not str(evidence).strip():
            raise ReviewRefused("say who verified the qualifications and on what evidence")
        return self.history.append("qualification_verified", f"coordinator:{by}",
                                   {"reviewer_id": rid, "by": str(by).strip(), "evidence": str(evidence).strip()})

    def _check_key(self, qid, payload):
        want = set(self.packets.labels(qid))
        labels = payload.get("labels") or {}
        if set(labels) != want:
            raise ReviewRefused("label every candidate exactly once")
        if any(v not in LABELS for v in labels.values()):
            raise ReviewRefused(f"labels must be one of {', '.join(LABELS)}")
        verdict = payload.get("verdict")
        if verdict not in VERDICTS:
            raise ReviewRefused(f"verdict must be one of {', '.join(VERDICTS)}")
        if verdict != derived_verdict(labels):
            raise ReviewRefused(f"the verdict does not follow from the labels ({VERDICT_RULE})")
        directness = payload.get("directness") or None
        if verdict == "insufficient":
            if directness is not None:
                raise ReviewRefused("directness applies only to supported or contradicted verdicts")
        elif directness not in DIRECTNESS:
            raise ReviewRefused("directness must be measured or inferred")
        missing = str(payload.get("missing") or "").strip() or None
        if verdict == "insufficient" and not missing:
            raise ReviewRefused("for an insufficient verdict, say what evidence would be needed")
        if missing and len(missing) > MAX_TEXT:
            raise ReviewRefused("the note on missing evidence is too long")
        return {"labels": {k: labels[k] for k in self.packets.labels(qid)}, "verdict": verdict,
                "directness": directness, "missing": missing}

    def submit(self, rid, qid, payload):
        st = self.state()
        if rid not in st["reviewers"]:
            raise ReviewRefused("register before reviewing")
        if qid not in self.packets.items:
            raise ReviewRefused(f"unknown question {qid}")
        if qid in st["adjudications"]:
            raise ReviewRefused("this question has been adjudicated; reviews can no longer change")
        prior = st["reviews"].get(qid, {}).get(rid)
        if payload.get("recused"):
            reason = str(payload.get("reason") or "").strip()
            if not reason:
                raise ReviewRefused("give the reason for recusal")
            rec = {"qid": qid, "reviewer_id": rid, "recused": True, "reason": reason[:MAX_TEXT]}
        else:
            rec = dict(self._check_key(qid, payload), qid=qid, reviewer_id=rid, recused=False)
            conf = payload.get("confidence")
            if conf not in CONFIDENCE:
                raise ReviewRefused("confidence must be low, medium or high")
            rec["confidence"] = conf
            rec["comment"] = (str(payload.get("comment") or "").strip() or None)
            if rec["comment"] and len(rec["comment"]) > MAX_TEXT:
                raise ReviewRefused("the comment is too long")
        rec["packet_sha256"] = sha_obj(self.packets.packet(qid))
        rec["supersedes"] = prior["hash"] if prior else None
        return self.history.append("review_submitted", rid, rec)

    def adjudicate(self, rid, qid, payload):
        st = self.state()
        rev = st["reviewers"].get(rid)
        if not rev or not rev.get("verified"):
            raise ReviewRefused("only a verified reviewer can adjudicate")
        if self.status(st, qid) != "disagreement":
            raise ReviewRefused("only questions whose independent reviews disagree are adjudicated")
        if rid in st["reviews"].get(qid, {}):
            raise ReviewRefused("an adjudicator must not have reviewed the same question")
        rationale = str(payload.get("rationale") or "").strip()
        if len(rationale) < 20:
            raise ReviewRefused("give a rationale for the decision (at least 20 characters)")
        rec = dict(self._check_key(qid, payload), qid=qid, reviewer_id=rid, rationale=rationale[:MAX_TEXT],
                   considered=[r["hash"] for r in self.counted(st, qid)],
                   packet_sha256=sha_obj(self.packets.packet(qid)))
        return self.history.append("adjudication_submitted", rid, rec)

    # ---- views
    def queue(self, rid, limit=None):
        """Questions this reviewer has not reviewed, fewest counted reviews first, then benchmark order."""
        st = self.state()
        todo = [q for q in self.packets.order if rid not in st["reviews"].get(q, {})
                and self.status(st, q) in ("awaiting_reviews",)]
        todo.sort(key=lambda q: (-len(self.counted(st, q)), self.packets.order.index(q)))
        return todo[:limit] if limit else todo

    def reviewer_view(self, rid, qid):
        """The packet plus this reviewer's own latest review; never anyone else's or an automated one."""
        st = self.state()
        own = st["reviews"].get(qid, {}).get(rid)
        return {"packet": self.packets.packet(qid), "own_review": own,
                "locked": qid in st["adjudications"],
                "guide": {"labels": LABEL_GUIDE, "verdict_rule": VERDICT_RULE}}

    def disagreements(self, rid):
        st = self.state()
        out = []
        for q in self.packets.order:
            if self.status(st, q) != "disagreement":
                continue
            revs = self.counted(st, q)
            out.append({"qid": q, "eligible": rid not in st["reviews"].get(q, {}),
                        "reviews": [dict(self.key_of(r), confidence=r.get("confidence"), missing=r.get("missing"),
                                         comment=r.get("comment"), name=f"Review {n + 1}")
                                    for n, r in enumerate(revs)],
                        "differs_on": sorted({lab for lab in self.packets.labels(q)
                                              if len({r["labels"][lab] for r in revs}) > 1}
                                             | ({"verdict"} if len({r["verdict"] for r in revs}) > 1 else set())
                                             | ({"directness"} if len({r.get("directness") for r in revs}) > 1
                                                else set()))})
        return out

    def progress(self):
        st = self.state()
        counts = Counter(self.status(st, q) for q in self.packets.order)
        pools_ready = [p for p, items in self.packets.pools.items()
                       if all(self.status(st, it["qid"]) in ("agreed", "adjudicated") for it in items)]
        return {"questions": len(self.packets.order), "by_status": dict(counts),
                "reviews_recorded": sum(len(v) for v in st["reviews"].values()),
                "reviewers": len(st["reviewers"]),
                "verified_reviewers": sum(1 for r in st["reviewers"].values() if r.get("verified")),
                "pools_complete": sorted(pools_ready), "pools": len(self.packets.pools),
                "required_independent_reviews": self.required}

    def history_view(self, limit=200):
        events = self.history.events()
        rows = [{"seq": e.get("seq"), "time_utc": e.get("time_utc"), "type": e.get("type"), "actor": e.get("actor"),
                 "qid": (e.get("payload") or {}).get("qid"), "hash": e.get("hash"), "prev": e.get("prev")}
                for e in events[-limit:]]
        return {"chain": self.history.verify(events), "events": list(reversed(rows))}

    # ---- agreement
    def agreement(self, seed=0, boot=1000):
        st = self.state()
        units_v, units_l, pairs = {}, {}, defaultdict(list)
        for q in self.packets.order:
            revs = self.counted(st, q)
            if len(revs) < 2:
                continue
            units_v[q] = {r["reviewer_id"]: r["verdict"] for r in revs}
            for lab in self.packets.labels(q):
                units_l[(q, lab)] = {r["reviewer_id"]: r["labels"][lab] for r in revs}
            for a, b in combinations(sorted(units_v[q]), 2):
                pairs[(a, b)].append((units_v[q][a], units_v[q][b]))
        return {"basis": "independent reviews of verified reviewers (latest per reviewer, recusals excluded), "
                         "before adjudication",
                "verdict": summarise(units_v, VERDICTS, seed, boot),
                "candidate_labels": summarise(units_l, LABELS, seed, boot),
                "verdict_by_reviewer_pair": [{"reviewers": list(k), "questions": len(v),
                                              "percent_agreement": _pct(sum(a == b for a, b in v), len(v)),
                                              "cohen_kappa": cohen_kappa(v)} for k, v in sorted(pairs.items())]}

    # ---- export
    def export_keys(self, out_dir=None):
        """Human answer keys, one file per judging pool in which every question is agreed or adjudicated,
        in the same format as the automated keys, written to the review folder (never the build folder)."""
        st = self.state()
        if not st["chain"]["ok"]:
            raise ReviewRefused("history failed its integrity check")
        out_dir = Path(out_dir or self.store / "keys")
        written, waiting = [], {}
        for pool, items in self.packets.pools.items():
            stat = {it["qid"]: self.status(st, it["qid"]) for it in items}
            open_q = [q for q, s in stat.items() if s not in ("agreed", "adjudicated")]
            if open_q:
                waiting[pool] = len(open_q)
                continue
            judged, prov = [], []
            for it in items:
                q = it["qid"]
                if stat[q] == "adjudicated":
                    a = st["adjudications"][q]
                    judged.append({"qid": q, "labels": a["labels"], "verdict": a["verdict"],
                                   "directness": a["directness"], "missing": a["missing"]})
                    prov.append({"qid": q, "basis": "adjudicated", "events": a["considered"] + [a["hash"]]})
                else:
                    revs = self.counted(st, q)
                    notes = [r["missing"] for r in revs if r.get("missing")]
                    judged.append(dict(self.key_of(revs[0]), qid=q, missing=" | ".join(notes) or None))
                    prov.append({"qid": q, "basis": "independent reviewers agreed",
                                 "events": [r["hash"] for r in revs]})
            probs = hi.judge_problems(items, judged)
            if probs:
                raise ReviewRefused(f"{pool}: {probs[:3]}")
            out_dir.mkdir(parents=True, exist_ok=True)
            kp = out_dir / f"judge_{pool}.json"
            kp.write_text(json.dumps(judged, indent=1) + "\n")
            (out_dir / f"provenance_{pool}.json").write_text(json.dumps(
                {"format": "qhl-human-key-provenance/1", "source": "independent expert review (human)",
                 "pool": pool, "key_file_sha256": hi.sha_file(kp), "history_head": st["chain"]["head"],
                 "question_digest": self.packets.question_digest, "questions": prov}, indent=1) + "\n")
            written.append(kp.name)
        return {"written": written, "pools_waiting": waiting, "out_dir": str(out_dir)}


    # ---- install into the benchmark
    def install_keys(self, build=None, replace_automated=False, by="coordinator"):
        """Copy exported human key files into the benchmark build folder, pool by pool, and record their source
        in key-sources-<split>.json. An automated key file is replaced only on request and is then archived in
        automated-keys/, never deleted. Refused once the split's keys are frozen."""
        build = Path(build or hi.BUILD)
        split = self.split
        if (build / f"keys-ledger-{split}.json").exists():
            raise ReviewRefused(f"the {split} keys are frozen; installing would break the key ledger")
        st = self.state()
        if not st["chain"]["ok"]:
            raise ReviewRefused("history failed its integrity check")
        hashes = {e["hash"] for e in self.history.events()}
        src = self.store / "keys"
        sp = build / f"key-sources-{split}.json"
        sources = json.loads(sp.read_text()) if sp.exists() else {}
        installed, skipped, archived = [], {}, []
        for kp in sorted(src.glob(f"judge_{split}_*.json")):
            pool = kp.stem.replace("judge_", "")
            prov_p = src / f"provenance_{pool}.json"
            prov = json.loads(prov_p.read_text()) if prov_p.exists() else None
            if not prov or prov.get("key_file_sha256") != hi.sha_file(kp) or prov.get("history_head") not in hashes:
                raise ReviewRefused(f"{kp.name}: its provenance does not match the file or the review history")
            if prov.get("question_digest") != self.packets.question_digest:
                raise ReviewRefused(f"{kp.name} was exported for different questions")
            dest = build / kp.name
            if dest.exists() and dest.read_bytes() != kp.read_bytes() and sources.get(pool, {}).get("source") != hi.HUMAN:
                if not replace_automated:
                    skipped[pool] = "an automated key file exists (use --replace-automated to archive and replace it)"
                    continue
                arch = build / "automated-keys" / kp.name
                if arch.exists() and arch.read_bytes() != dest.read_bytes():
                    raise ReviewRefused(f"{arch} already holds a different automated file")
                arch.parent.mkdir(parents=True, exist_ok=True)
                arch.write_bytes(dest.read_bytes())
                archived.append(kp.name)
            dest.write_bytes(kp.read_bytes())
            (build / "key-provenance").mkdir(parents=True, exist_ok=True)
            (build / "key-provenance" / prov_p.name).write_bytes(prov_p.read_bytes())
            sources[pool] = {"source": hi.HUMAN, "key_sha256": hi.sha_file(dest), "history_head": prov["history_head"]}
            installed.append(kp.name)
        if installed:
            sp.write_text(json.dumps(sources, indent=1, sort_keys=True) + "\n")
            self.history.append("keys_installed", f"coordinator:{by}",
                                {"split": split, "installed": installed, "archived_automated": archived})
        return {"installed": installed, "skipped": skipped, "archived_automated": archived}


# --------------------------------------------------------------------------------------------- statistics

def _pct(a, b):
    return round(a / b, 4) if b else None


def cohen_kappa(pairs):
    n = len(pairs)
    if not n:
        return None
    po = sum(a == b for a, b in pairs) / n
    ca, cb = Counter(a for a, _ in pairs), Counter(b for _, b in pairs)
    pe = sum(ca[c] * cb[c] for c in set(ca) | set(cb)) / (n * n)
    return None if pe >= 1 else round((po - pe) / (1 - pe), 4)


def krippendorff_alpha(units):
    """Nominal Krippendorff's alpha; units = list of value lists (one value per rater, two or more)."""
    o = Counter()
    for vals in units:
        m = len(vals)
        if m < 2:
            continue
        for i, a in enumerate(vals):
            for j, b in enumerate(vals):
                if i != j:
                    o[(a, b)] += 1 / (m - 1)
    nc = Counter()
    for (a, _), v in o.items():
        nc[a] += v
    n = sum(nc.values())
    disagree = sum(v for (a, b), v in o.items() if a != b)
    expected = sum(nc[a] * nc[b] for a in nc for b in nc if a != b)
    if n <= 1 or expected == 0:
        return None
    return round(1 - (n - 1) * disagree / expected, 4)


def summarise(units, categories, seed=0, boot=1000):
    vals = [list(u.values()) for u in units.values()]
    if not vals:
        return {"units": 0, "percent_all_agree": None, "krippendorff_alpha": None, "alpha_95ci": None,
                "distribution": {}}
    rng = random.Random(seed)
    alphas = []
    for _ in range(boot if len(vals) >= 10 else 0):
        a = krippendorff_alpha([vals[rng.randrange(len(vals))] for _ in vals])
        if a is not None:
            alphas.append(a)
    alphas.sort()
    ci = [alphas[int(0.025 * len(alphas))], alphas[int(0.975 * len(alphas)) - 1]] if alphas else None
    dist = Counter(v for u in vals for v in u)
    return {"units": len(vals), "percent_all_agree": _pct(sum(len(set(u)) == 1 for u in vals), len(vals)),
            "krippendorff_alpha": krippendorff_alpha(vals), "alpha_95ci": ci,
            "alpha_ci_method": "percentile bootstrap over units, 1,000 resamples" if ci else
            "not computed (fewer than 10 units)",
            "distribution": {c: dist.get(c, 0) for c in categories}}


# ---------------------------------------------------------------------------------- automated comparison

def compare_automated(review, build=None):
    """Separate report: human (exported) keys versus automated keys for the same pools. Not shown to reviewers
    and not used to make any key."""
    build = Path(build or hi.BUILD)
    hdir = review.store / "keys"
    rows_v, rows_l, pools = [], [], []
    for kp in sorted(hdir.glob(f"judge_{review.split}_*.json")):
        ap = build / kp.name
        if not ap.exists():
            continue
        human = {j["qid"]: j for j in json.loads(kp.read_text())}
        auto = {j["qid"]: j for j in json.loads(ap.read_text())}
        pools.append(kp.stem.replace("judge_", ""))
        for q in sorted(set(human) & set(auto)):
            rows_v.append((human[q]["verdict"], auto[q]["verdict"]))
            rows_l += [(human[q]["labels"][c], auto[q]["labels"].get(c)) for c in human[q]["labels"]]
    return {"report": "human expert keys compared with automated keys (separate; never used to build a key)",
            "pools_compared": pools, "questions": len(rows_v),
            "verdict": {"percent_agreement": _pct(sum(a == b for a, b in rows_v), len(rows_v)),
                        "cohen_kappa": cohen_kappa(rows_v),
                        "confusion_human_by_automated": {h: {a: sum(1 for x, y in rows_v if (x, y) == (h, a))
                                                             for a in VERDICTS} for h in VERDICTS}},
            "candidate_labels": {"percent_agreement": _pct(sum(a == b for a, b in rows_l), len(rows_l)),
                                 "cohen_kappa": cohen_kappa(rows_l), "units": len(rows_l)}}


# ------------------------------------------------------------------------------------------------------ cli

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--store", default=str(STORE))
    ap.add_argument("--split", default="dev", choices=("dev", "test"))
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("status")
    sub.add_parser("verify-chain")
    v = sub.add_parser("verify-reviewer")
    v.add_argument("reviewer_id")
    v.add_argument("--by", required=True)
    v.add_argument("--evidence", required=True)
    sub.add_parser("agreement")
    sub.add_parser("export-keys")
    ik = sub.add_parser("install-keys")
    ik.add_argument("--replace-automated", action="store_true")
    ik.add_argument("--by", default="coordinator")
    sub.add_parser("compare-automated")
    args = ap.parse_args(argv)
    r = Review(args.store, split=args.split)
    if args.cmd == "verify-chain":
        out = r.history.verify()
    elif args.cmd == "status":
        out = dict(r.progress(), chain=r.history.verify())
    elif args.cmd == "verify-reviewer":
        out = r.verify_reviewer(args.reviewer_id, args.by, args.evidence)
    elif args.cmd == "agreement":
        out = r.agreement()
    elif args.cmd == "export-keys":
        out = r.export_keys()
    elif args.cmd == "install-keys":
        out = r.install_keys(replace_automated=args.replace_automated, by=args.by)
    else:
        out = compare_automated(r)
        rp = r.store / "reports" / f"human-vs-automated-{args.split}.json"
        rp.parent.mkdir(parents=True, exist_ok=True)
        rp.write_text(json.dumps(out, indent=1) + "\n")
        out["written"] = str(rp)
    print(json.dumps(out, indent=1))
    return 0 if out.get("ok", True) else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ReviewRefused as error:
        sys.exit(f"refused: {error}")
