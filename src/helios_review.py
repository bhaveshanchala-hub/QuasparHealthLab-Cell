"""Independent scientific review of the evidence-library-2 benchmark by qualified researchers.

Researchers read one question at a time: the research question, the proposed conclusion, each candidate
library entry (plain statement, verbatim supporting passage from the source abstract, study population,
experimental context, limitations, contradicting findings) and links to the original source. Each reviewer
labels every candidate (relevance and stance) and records a verdict (sufficiency) without seeing anyone
else's review or any automated assessment. Two independent reviews from verified reviewers are needed per
question; when they disagree, the coordinator assigns a third verified reviewer who neither reviewed nor
recused from that question, and only that adjudicator sees the anonymised reviews and decides, with a
written rationale.

Independence: a reviewer's first submission is their ORIGINAL review and is never replaced. A correction is a
separate event with a reason, accepted only while nobody else has reviewed that question. Agreement and
agreement statistics use the original reviews; a question with a corrected review goes to adjudication.

Everything is recorded in an append-only, hash-chained history (`history.jsonl`): each event carries the
SHA-256 of the previous one, so editing, deleting or reordering any past event breaks the chain and every
later write is refused. Nothing is overwritten.

Automated and human assessments stay separate:
  * reviewers are never shown the automated answer keys, the writer's intended answer or other reviews;
  * human keys are exported to their own folder (`keys/`) with provenance, never into the automated files;
  * `compare-automated` writes a separately labelled report and is not part of the review page.

Identity and authorisation (limits): registration issues a personal access code (only its hash is stored)
that every reviewer action must present; qualifications are self-declared and count only after the study
coordinator confirms them from the command line (`verify-reviewer`). Coordinator actions (verification,
adjudicator assignment, code reissue, key export and installation) are command-line only and rely on whoever
can run commands on this machine: there are no coordinator accounts. The page is served to this computer
only; codes travel unencrypted over the local connection. A multi-site study would need institutional
sign-in, encrypted transport and role-based access; nothing here is deployed.

Data stay local in the git-ignored `.data-cache/expert-review/` folder.

    python src/helios_review.py status
    python src/helios_review.py verify-chain
    python src/helios_review.py verify-reviewer REVIEWER_ID --by COORDINATOR_NAME --evidence "CV checked"
    python src/helios_review.py reissue-code REVIEWER_ID --by COORDINATOR_NAME
    python src/helios_review.py disagreements
    python src/helios_review.py assign-adjudicator QID REVIEWER_ID --by COORDINATOR_NAME
    python src/helios_review.py assign-open --by COORDINATOR_NAME
    python src/helios_review.py agreement
    python src/helios_review.py history
    python src/helios_review.py export-keys --split dev
    python src/helios_review.py install-keys --split dev [--replace-automated]
    python src/helios_review.py compare-automated --split dev
"""
import argparse
import hashlib
import hmac
import json
import os
import random
import re
import secrets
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
EVENT_TYPES = ("reviewer_registered", "qualification_verified", "access_code_reissued", "review_submitted",
               "review_corrected", "adjudicator_assigned", "adjudication_submitted", "keys_installed",
               "reviewer_feedback")
# Optional flag a reviewer can raise about the question itself (used by the pilot to find badly posed questions).
QUESTION_ISSUES = ("none", "question_ambiguous", "conclusion_not_testable", "context_missing_from_entries",
                   "entries_misdescribed", "other")
MIN_UNITS_SHOWN = 10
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
VERDICT_RULE = ("Three separate judgements. Relevance: is each entry applicable (supports or contradicts) or not "
                "(related but not applicable, irrelevant)? Stance: does each applicable entry support or contradict "
                "the conclusion? Sufficiency: is the applicable evidence, taken together, enough for a verdict? "
                "supported needs at least one supporting entry and contradicted at least one contradicting entry; "
                "insufficient is always allowed (say what is missing) and keeps every entry's stance, so applicable "
                "conflicting evidence stays relevant. Reaching supported or contradicted over applicable entries "
                "that disagree needs a written explanation.")


class ReviewRefused(ValueError):
    pass


class NotAuthorised(ReviewRefused):
    """Reviewer id and access code do not match."""


def _code_sha(code):
    return hashlib.sha256(("qhl-review-access:" + str(code or "")).encode()).hexdigest()


def sha_obj(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, ensure_ascii=False).encode()).hexdigest()


def now_utc():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def derived_verdict(labels):
    """Suggested verdict from the labels alone (the reviewer decides sufficiency separately)."""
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
        mapping = json.loads((ctx.build / f"judge_map_{split}.json").read_text(encoding="utf-8"))
        self.items, self.pool_of, self.pools = {}, {}, {}
        for p in hi.judging_files(ctx, split):
            pool = p.stem.replace("judge_in_", "")
            items = json.loads(p.read_text(encoding="utf-8"))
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
    """Derived state of the review history and the actions reviewers and the coordinator can take.

    Independence rules (enforced here, not only in the page):
      * a reviewer's first submission for a question is the ORIGINAL independent review; it is never replaced;
      * a correction is a separate event with a reason, accepted only while the reviewer is the only one to
        have reviewed that question (before anyone else's decision exists, so it cannot be a reaction to one);
      * whether reviews agree, and the agreement statistics, use the original reviews; a question whose
        reviewer corrected an original goes to adjudication even if the originals agree;
      * disagreement details (the anonymised original reviews and any corrections) are shown only to the
        adjudicator the coordinator assigned to that question, who has not reviewed or recused from it."""

    study = {"id": "evidence-library-2", "title": "Evidence library 2 benchmark",
             "note": "Agreed and adjudicated reviews become the benchmark's answer keys."}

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
        reviewers, reviews, adjudications, assigned = {}, defaultdict(dict), {}, {}
        for e in events if chain["ok"] else []:
            p, t = e["payload"], e["type"]
            if t == "reviewer_registered":
                reviewers[p["reviewer_id"]] = dict(p, registered_utc=e["time_utc"], verified=None)
            elif t == "qualification_verified" and p["reviewer_id"] in reviewers:
                reviewers[p["reviewer_id"]]["verified"] = {"by": p["by"], "evidence": p["evidence"],
                                                           "time_utc": e["time_utc"]}
            elif t == "access_code_reissued" and p["reviewer_id"] in reviewers:
                reviewers[p["reviewer_id"]]["access_code_sha256"] = p["access_code_sha256"]
            elif t == "review_submitted":
                rec = dict(p, hash=e["hash"], time_utc=e["time_utc"])
                reviews[p["qid"]][p["reviewer_id"]] = {"original": rec, "corrections": [], "current": rec}
            elif t == "review_corrected":
                entry = reviews[p["qid"]].get(p["reviewer_id"])
                if entry:
                    rec = dict(p, hash=e["hash"], time_utc=e["time_utc"])
                    entry["corrections"].append(rec)
                    entry["current"] = rec
            elif t == "adjudicator_assigned":
                assigned[p["qid"]] = dict(p, time_utc=e["time_utc"], hash=e["hash"])
            elif t == "adjudication_submitted":
                adjudications[p["qid"]] = dict(p, hash=e["hash"], time_utc=e["time_utc"])
        return {"chain": chain, "reviewers": reviewers, "reviews": reviews, "adjudications": adjudications,
                "assigned": assigned}

    def _entries(self, st, qid):
        """Reviews that count: verified reviewer, original not a recusal, not recused since."""
        out = [e for rid, e in st["reviews"].get(qid, {}).items()
               if not e["original"].get("recused") and not e["current"].get("recused")
               and (st["reviewers"].get(rid) or {}).get("verified")]
        return sorted(out, key=lambda e: e["original"]["time_utc"] + e["original"]["hash"])

    def counted(self, st, qid):
        """The ORIGINAL independent reviews that count, in submission order."""
        return [e["original"] for e in self._entries(st, qid)]

    @staticmethod
    def key_of(r):
        return {"labels": r["labels"], "verdict": r["verdict"], "directness": r.get("directness")}

    def corrected(self, st, qid):
        """Counted reviewers who changed their decision with a correction (before anyone else reviewed)."""
        return [e for e in self._entries(st, qid) if e["corrections"]
                and self.key_of(e["current"]) != self.key_of(e["original"])]

    def status(self, st, qid):
        if qid in st["adjudications"]:
            return "adjudicated"
        revs = self.counted(st, qid)
        if len(revs) < self.required:
            return "awaiting_reviews"
        keys = [self.key_of(r) for r in revs]
        if all(k == keys[0] for k in keys) and not self.corrected(st, qid):
            return "agreed"
        return "disagreement"

    def others_reviewed(self, st, qid, rid):
        """Has anyone else submitted a (non-recused) review of this question, verified or not?"""
        return any(o != rid and not e["original"].get("recused") for o, e in st["reviews"].get(qid, {}).items())

    # ---- identity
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
        code = secrets.token_urlsafe(18)
        rec["access_code_sha256"] = _code_sha(code)
        self.history.append("reviewer_registered", rid, rec)
        return dict(rec, access_code=code)

    def authenticate(self, rid, code):
        """Reviewer actions need the personal access code issued at registration (only its hash is stored)."""
        rev = self.state()["reviewers"].get(str(rid or "").strip().lower())
        if not rev or not code or not hmac.compare_digest(rev.get("access_code_sha256") or "", _code_sha(code)):
            raise NotAuthorised("reviewer id and access code do not match")
        return rev

    def reissue_code(self, rid, by):
        st = self.state()
        if rid not in st["reviewers"]:
            raise ReviewRefused(f"unknown reviewer {rid}")
        if not str(by).strip():
            raise ReviewRefused("say who reissued the access code")
        code = secrets.token_urlsafe(18)
        self.history.append("access_code_reissued", f"coordinator:{str(by).strip()}",
                            {"reviewer_id": rid, "access_code_sha256": _code_sha(code), "by": str(by).strip()})
        return {"reviewer_id": rid, "access_code": code}

    def verify_reviewer(self, rid, by, evidence):
        st = self.state()
        if rid not in st["reviewers"]:
            raise ReviewRefused(f"unknown reviewer {rid}")
        if not str(by).strip() or not str(evidence).strip():
            raise ReviewRefused("say who verified the qualifications and on what evidence")
        return self.history.append("qualification_verified", f"coordinator:{by}",
                                   {"reviewer_id": rid, "by": str(by).strip(), "evidence": str(evidence).strip()})

    # ---- decisions
    def _check_key(self, qid, payload, explanation=None):
        """Three separate judgements: is each entry applicable (relevance), does it support or contradict the
        conclusion (stance), and is the evidence taken together sufficient for a verdict (sufficiency)."""
        want = set(self.packets.labels(qid))
        labels = payload.get("labels") or {}
        if set(labels) != want:
            raise ReviewRefused("label every candidate exactly once")
        if any(v not in LABELS for v in labels.values()):
            raise ReviewRefused(f"labels must be one of {', '.join(LABELS)}")
        verdict = payload.get("verdict")
        if verdict not in VERDICTS:
            raise ReviewRefused(f"verdict must be one of {', '.join(VERDICTS)}")
        vals = set(labels.values())
        if verdict == "supported" and "supports" not in vals:
            raise ReviewRefused(f"a supported verdict needs at least one supporting entry ({VERDICT_RULE})")
        if verdict == "contradicted" and "contradicts" not in vals:
            raise ReviewRefused(f"a contradicted verdict needs at least one contradicting entry ({VERDICT_RULE})")
        if verdict != "insufficient" and {"supports", "contradicts"} <= vals and len(str(explanation or "").strip()) < 20:
            raise ReviewRefused("applicable entries disagree: explain in the comment (at least 20 characters) why "
                                "the evidence still reaches this verdict, or choose insufficient")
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

    def _decision(self, qid, rid, payload):
        if payload.get("recused"):
            reason = str(payload.get("reason") or "").strip()
            if not reason:
                raise ReviewRefused("give the reason for recusal")
            return {"qid": qid, "reviewer_id": rid, "recused": True, "reason": reason[:MAX_TEXT]}
        comment = str(payload.get("comment") or "").strip() or None
        if comment and len(comment) > MAX_TEXT:
            raise ReviewRefused("the comment is too long")
        rec = dict(self._check_key(qid, payload, comment), qid=qid, reviewer_id=rid, recused=False)
        conf = payload.get("confidence")
        if conf not in CONFIDENCE:
            raise ReviewRefused("confidence must be low, medium or high")
        rec["confidence"], rec["comment"] = conf, comment
        issue = payload.get("question_issue") or None
        if issue is not None and issue not in QUESTION_ISSUES:
            raise ReviewRefused(f"question_issue must be one of {', '.join(QUESTION_ISSUES)}")
        rec["question_issue"] = issue
        secs = payload.get("seconds_spent")
        if secs is not None:
            try:
                secs = int(secs)
            except (TypeError, ValueError):
                secs = None
            rec["seconds_spent"] = secs if secs is not None and 0 <= secs <= 24 * 3600 else None
        return rec

    def submit(self, rid, qid, payload):
        """Record a reviewer's ORIGINAL independent review (or recusal). Once only per reviewer and question."""
        st = self.state()
        if rid not in st["reviewers"]:
            raise ReviewRefused("register before reviewing")
        if qid not in self.packets.items:
            raise ReviewRefused(f"unknown question {qid}")
        if qid in st["adjudications"]:
            raise ReviewRefused("this question has been adjudicated; reviews can no longer change")
        if rid in st["reviews"].get(qid, {}):
            raise ReviewRefused("your review of this question is already recorded; it stays as your original "
                                "independent review (a correction is possible only while nobody else has "
                                "reviewed this question)")
        if (st["assigned"].get(qid) or {}).get("adjudicator") == rid:
            raise ReviewRefused("you are the assigned adjudicator for this question and cannot also review it")
        if not payload.get("recused") and len(self.counted(st, qid)) >= self.required:
            raise ReviewRefused("this question already has its independent reviews")
        rec = self._decision(qid, rid, payload)
        rec["packet_sha256"] = sha_obj(self.packets.packet(qid))
        return self.history.append("review_submitted", rid, rec)

    def correct(self, rid, qid, payload):
        """A correction is a separate event with a reason; the original review is kept and still counts for
        agreement. Accepted only while no other reviewer has reviewed the question."""
        st = self.state()
        entry = st["reviews"].get(qid, {}).get(rid)
        if not entry:
            raise ReviewRefused("there is no review of yours to correct")
        if qid in st["adjudications"]:
            raise ReviewRefused("this question has been adjudicated; reviews can no longer change")
        if entry["original"].get("recused"):
            raise ReviewRefused("a recusal is final for that question")
        if self.others_reviewed(st, qid, rid):
            raise ReviewRefused("another reviewer has reviewed this question, so your original review is final; "
                                "any disagreement goes to an independent adjudicator")
        reason = str(payload.get("reason") or "").strip()
        if len(reason) < 10:
            raise ReviewRefused("say why you are correcting your review (at least 10 characters)")
        rec = self._decision(qid, rid, payload)
        rec.update(correction_reason=reason[:MAX_TEXT], corrects=entry["original"]["hash"],
                   supersedes=entry["current"]["hash"], packet_sha256=sha_obj(self.packets.packet(qid)))
        return self.history.append("review_corrected", rid, rec)

    def record_feedback(self, rid, text, by):
        """Free-text feedback from a reviewer (for example at the end of a pilot), recorded by the coordinator.
        Kept in the private history; never shown on the page."""
        st = self.state()
        if rid not in st["reviewers"]:
            raise ReviewRefused("unknown reviewer")
        text, by = str(text or "").strip(), str(by or "").strip()
        if not text or not by:
            raise ReviewRefused("feedback text and the coordinator's name are required")
        if len(text) > 4 * MAX_TEXT:
            raise ReviewRefused("feedback is too long")
        self.history.append("reviewer_feedback", f"coordinator:{by}", {"reviewer_id": rid, "text": text})
        return {"recorded": True}

    def feedback(self):
        return [dict(e["payload"], time_utc=e["time_utc"]) for e in self.history.events()
                if e["type"] == "reviewer_feedback"]

    def eligible_adjudicators(self, st, qid):
        """Verified reviewers who neither reviewed nor recused from this question."""
        return sorted(r for r, rev in st["reviewers"].items()
                      if rev.get("verified") and r not in st["reviews"].get(qid, {}))

    def assign_adjudicator(self, qid, rid, by):
        """Coordinator action (command line only): who may see and resolve one disagreement."""
        st = self.state()
        if self.status(st, qid) != "disagreement":
            raise ReviewRefused("only questions whose independent reviews disagree are assigned for adjudication")
        if rid not in self.eligible_adjudicators(st, qid):
            raise ReviewRefused("an adjudicator must be a verified reviewer who did not review or recuse from "
                                "this question")
        if not str(by).strip():
            raise ReviewRefused("say who assigned the adjudicator")
        return self.history.append("adjudicator_assigned", f"coordinator:{str(by).strip()}",
                                   {"qid": qid, "adjudicator": rid, "by": str(by).strip()})

    def assign_open(self, by):
        """Assign every unassigned disagreement to the eligible verified reviewer with the fewest open
        assignments (ties: reviewer id). Deterministic; recorded per question."""
        st = self.state()
        load = Counter(a["adjudicator"] for q, a in st["assigned"].items()
                       if self.status(st, q) == "disagreement")
        done, unassignable = [], []
        for q in self.packets.order:
            if self.status(st, q) != "disagreement" or q in st["assigned"]:
                continue
            pool = self.eligible_adjudicators(st, q)
            if not pool:
                unassignable.append(q)
                continue
            pick = min(pool, key=lambda r: (load[r], r))
            self.assign_adjudicator(q, pick, by)
            load[pick] += 1
            done.append({"qid": q, "adjudicator": pick})
        return {"assigned": done, "no_eligible_adjudicator": unassignable}

    def adjudicate(self, rid, qid, payload):
        st = self.state()
        rev = st["reviewers"].get(rid)
        if not rev or not rev.get("verified"):
            raise ReviewRefused("only a verified reviewer can adjudicate")
        if self.status(st, qid) != "disagreement":
            raise ReviewRefused("only questions whose independent reviews disagree are adjudicated")
        if rid in st["reviews"].get(qid, {}):
            raise ReviewRefused("an adjudicator must not have reviewed the same question")
        if (st["assigned"].get(qid) or {}).get("adjudicator") != rid:
            raise ReviewRefused("only the adjudicator the coordinator assigned to this question can resolve it")
        rationale = str(payload.get("rationale") or "").strip()
        if len(rationale) < 20:
            raise ReviewRefused("give a rationale for the decision (at least 20 characters)")
        entries = self._entries(st, qid)
        rec = dict(self._check_key(qid, payload, rationale), qid=qid, reviewer_id=rid, rationale=rationale[:MAX_TEXT],
                   considered=[e["original"]["hash"] for e in entries]
                   + [c["hash"] for e in entries for c in e["corrections"]],
                   packet_sha256=sha_obj(self.packets.packet(qid)))
        secs = payload.get("seconds_spent")
        if isinstance(secs, int) and 0 <= secs <= 24 * 3600:
            rec["seconds_spent"] = secs
        return self.history.append("adjudication_submitted", rid, rec)

    # ---- views
    def queue(self, rid, limit=None):
        """Questions this reviewer has not reviewed and is not adjudicating, half-reviewed first."""
        st = self.state()
        todo = [q for q in self.packets.order if rid not in st["reviews"].get(q, {})
                and (st["assigned"].get(q) or {}).get("adjudicator") != rid
                and self.status(st, q) == "awaiting_reviews"]
        todo.sort(key=lambda q: (-len(self.counted(st, q)), self.packets.order.index(q)))
        return todo[:limit] if limit else todo

    def reviewer_view(self, rid, qid):
        """The packet plus this reviewer's own original review and corrections; never anyone else's or an
        automated one."""
        st = self.state()
        own = st["reviews"].get(qid, {}).get(rid)
        locked = qid in st["adjudications"]
        final = bool(own) and (locked or own["original"].get("recused") or self.others_reviewed(st, qid, rid))
        return {"packet": self.packets.packet(qid),
                "own_review": own["current"] if own else None,
                "own_original": own["original"] if own else None,
                "own_corrections": own["corrections"] if own else [],
                "can_correct": bool(own) and not final,
                "locked": locked,
                "guide": {"labels": LABEL_GUIDE, "verdict_rule": VERDICT_RULE}}

    def disagreements(self, rid):
        """Details of open disagreements, ONLY for the questions assigned to this reviewer as adjudicator."""
        st = self.state()
        out = []
        for q in self.packets.order:
            if self.status(st, q) != "disagreement" or (st["assigned"].get(q) or {}).get("adjudicator") != rid:
                continue
            if rid in st["reviews"].get(q, {}):
                continue                       # never show a reviewer the decisions on a question they reviewed
            entries = self._entries(st, q)
            revs = [e["original"] for e in entries]
            out.append({"qid": q,
                        "reviews": [dict(self.key_of(r), confidence=r.get("confidence"), missing=r.get("missing"),
                                         comment=r.get("comment"), name=f"Review {n + 1} (original)")
                                    for n, r in enumerate(revs)],
                        "corrections": [dict(self.key_of(c), name=f"Review {n + 1} (correction)",
                                             reason=c.get("correction_reason"), missing=c.get("missing"),
                                             comment=c.get("comment"))
                                        for n, e in enumerate(entries) for c in e["corrections"]],
                        "differs_on": sorted({lab for lab in self.packets.labels(q)
                                              if len({r["labels"][lab] for r in revs}) > 1}
                                             | ({"verdict"} if len({r["verdict"] for r in revs}) > 1 else set())
                                             | ({"directness"} if len({r.get("directness") for r in revs}) > 1
                                                else set())
                                             | ({"corrected after submission"} if self.corrected(st, q) else set()))})
        return out

    def open_disagreements(self):
        """Coordinator summary (no decisions): which questions need adjudication and who is assigned."""
        st = self.state()
        return [{"qid": q, "adjudicator": (st["assigned"].get(q) or {}).get("adjudicator"),
                 "eligible": self.eligible_adjudicators(st, q)}
                for q in self.packets.order if self.status(st, q) == "disagreement"]

    def progress(self):
        st = self.state()
        counts = Counter(self.status(st, q) for q in self.packets.order)
        pools_ready = [p for p, items in self.packets.pools.items()
                       if all(self.status(st, it["qid"]) in ("agreed", "adjudicated") for it in items)]
        return {"questions": len(self.packets.order), "by_status": dict(counts),
                "reviews_recorded": sum(len(v) for v in st["reviews"].values()),
                "corrections_recorded": sum(len(e["corrections"]) for v in st["reviews"].values() for e in v.values()),
                "reviewers": len(st["reviewers"]),
                "verified_reviewers": sum(1 for r in st["reviewers"].values() if r.get("verified")),
                "pools_complete": sorted(pools_ready), "pools": len(self.packets.pools),
                "required_independent_reviews": self.required}

    def history_view(self, limit=200, redact=True):
        """For the page, events are shown by role (reviewer, adjudicator, coordinator) without question ids, so
        the history cannot be used to find out who else reviewed a question. The command line shows all."""
        events = self.history.events()
        rows = []
        for e in events[-limit:]:
            actor, qid = e.get("actor"), (e.get("payload") or {}).get("qid")
            if redact:
                actor = "coordinator" if str(actor).startswith("coordinator:") else (
                    "adjudicator" if e.get("type") == "adjudication_submitted" else "reviewer")
                qid = None
            rows.append({"seq": e.get("seq"), "time_utc": e.get("time_utc"), "type": e.get("type"), "actor": actor,
                         "qid": qid, "hash": e.get("hash"), "prev": e.get("prev")})
        return {"chain": self.history.verify(events), "events": list(reversed(rows)),
                "redacted": bool(redact)}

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
        return {"basis": "ORIGINAL independent reviews of verified reviewers (first submission per reviewer, "
                         "recusals excluded), before any correction or adjudication",
                "verdict": summarise(units_v, VERDICTS, seed, boot),
                "candidate_labels": summarise(units_l, LABELS, seed, boot),
                "verdict_by_reviewer_pair": [{"reviewers": list(k), "questions": len(v),
                                              "percent_agreement": _pct(sum(a == b for a, b in v), len(v)),
                                              "cohen_kappa": cohen_kappa(v)} for k, v in sorted(pairs.items())]}

    def agreement_public(self, minimum=MIN_UNITS_SHOWN):
        """What the page shows: pooled statistics only, and only once enough questions have two reviews that
        no individual decision can be inferred. Per-pair statistics stay on the coordinator's command line."""
        ag = self.agreement()
        if ag["verdict"]["units"] < minimum:
            return {"basis": ag["basis"], "withheld": True, "units": ag["verdict"]["units"], "minimum": minimum,
                    "reason": f"shown once at least {minimum} questions have two independent reviews, so that no "
                              "reviewer can infer another's decision"}
        return {"basis": ag["basis"], "withheld": False, "verdict": ag["verdict"],
                "candidate_labels": ag["candidate_labels"]}

    # ---- answer keys from the history
    def pool_keys(self, st, items):
        """The answer key the CURRENT accepted history gives for one judging pool, or None while any question
        is still open. Agreed: the original reviews (identical). Adjudicated: the adjudicator's decision."""
        judged, prov = [], []
        for it in items:
            q = it["qid"]
            s = self.status(st, q)
            if s == "adjudicated":
                a = st["adjudications"][q]
                judged.append({"qid": q, "labels": a["labels"], "verdict": a["verdict"],
                               "directness": a["directness"], "missing": a["missing"]})
                prov.append({"qid": q, "basis": "adjudicated", "events": a["considered"] + [a["hash"]]})
            elif s == "agreed":
                revs = self.counted(st, q)
                notes = [r["missing"] for r in revs if r.get("missing")]
                judged.append(dict(self.key_of(revs[0]), qid=q, missing=" | ".join(notes) or None))
                prov.append({"qid": q, "basis": "independent reviewers agreed (original reviews)",
                             "events": [r["hash"] for r in revs]})
            else:
                return None
        return judged, prov

    def export_keys(self, out_dir=None):
        """Human answer keys, one file per judging pool in which every question is agreed or adjudicated,
        in the same format as the automated keys, written to the review folder (never the build folder)."""
        st = self.state()
        if not st["chain"]["ok"]:
            raise ReviewRefused("history failed its integrity check")
        out_dir = Path(out_dir or self.store / "keys")
        written, waiting = [], {}
        for pool, items in self.packets.pools.items():
            got = self.pool_keys(st, items)
            if got is None:
                waiting[pool] = sum(self.status(st, it["qid"]) not in ("agreed", "adjudicated") for it in items)
                continue
            judged, prov = got
            probs = hi.judge_problems(items, judged)
            if probs:
                raise ReviewRefused(f"{pool}: {probs[:3]}")
            out_dir.mkdir(parents=True, exist_ok=True)
            kp = out_dir / f"judge_{pool}.json"
            kp.write_text(json.dumps(judged, indent=1) + "\n", encoding="utf-8")
            (out_dir / f"provenance_{pool}.json").write_text(json.dumps(
                {"format": "qhl-human-key-provenance/1", "source": "independent expert review (human)",
                 "pool": pool, "key_file_sha256": hi.sha_file(kp), "history_head": st["chain"]["head"],
                 "question_digest": self.packets.question_digest, "questions": prov}, indent=1) + "\n")
            written.append(kp.name)
        return {"written": written, "pools_waiting": waiting, "out_dir": str(out_dir)}

    def _matches_history(self, st, pool, key_file, prov):
        """Problems if a key file is not exactly what the current history yields for its pool."""
        items = self.packets.pools.get(pool)
        if items is None:
            return [f"{key_file.name}: no judging pool {pool}"]
        got = self.pool_keys(st, items)
        if got is None:
            return [f"{key_file.name}: the review history no longer has every {pool} question agreed or adjudicated"]
        try:
            content = json.loads(key_file.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return [f"{key_file.name} is not readable"]
        probs = []
        if content != got[0]:
            probs.append(f"{key_file.name} does not match what the current review history gives for {pool} "
                         "(stale or altered export)")
        hashes = {e["hash"] for e in self.history.events()}
        if not prov or any(h not in hashes for q in prov.get("questions", []) for h in q.get("events", [])):
            probs.append(f"{key_file.name}: its provenance names events that are not in the review history")
        return probs

    def verify_installed(self, build, pools):
        """Check installed human key files against the current review history (used when freezing)."""
        st = self.state()
        if not st["chain"]["ok"]:
            return [f"the review history failed its integrity check ({st['chain']['first_problem']})"]
        probs = []
        for pool in pools:
            pv = Path(build) / "key-provenance" / f"provenance_{pool}.json"
            prov = json.loads(pv.read_text(encoding="utf-8")) if pv.exists() else None
            probs += self._matches_history(st, pool, Path(build) / f"judge_{pool}.json", prov)
        return probs

    # ---- install into the benchmark
    def install_keys(self, build=None, replace_automated=False, by="coordinator"):
        """Copy exported human key files into the benchmark build folder, pool by pool, and record their source
        in key-sources-<split>.json. Each file must be exactly what the current review history gives. An
        automated key file is replaced only on request and is then archived in automated-keys/, never deleted.
        Refused once the split's keys are frozen."""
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
        sources = json.loads(sp.read_text(encoding="utf-8")) if sp.exists() else {}
        installed, skipped, archived = [], {}, []
        for kp in sorted(src.glob(f"judge_{split}_*.json")):
            pool = kp.stem.replace("judge_", "")
            prov_p = src / f"provenance_{pool}.json"
            prov = json.loads(prov_p.read_text(encoding="utf-8")) if prov_p.exists() else None
            if not prov or prov.get("key_file_sha256") != hi.sha_file(kp) or prov.get("history_head") not in hashes:
                raise ReviewRefused(f"{kp.name}: its provenance does not match the file or the review history")
            if prov.get("question_digest") != self.packets.question_digest:
                raise ReviewRefused(f"{kp.name} was exported for different questions")
            stale = self._matches_history(st, pool, kp, prov)
            if stale:
                raise ReviewRefused("; ".join(stale) + " - export the keys again")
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
            sp.write_text(json.dumps(sources, indent=1, sort_keys=True) + "\n", encoding="utf-8")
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
        human = {j["qid"]: j for j in json.loads(kp.read_text(encoding="utf-8"))}
        auto = {j["qid"]: j for j in json.loads(ap.read_text(encoding="utf-8"))}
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
    ap.add_argument("--study", default="benchmark", choices=("benchmark", "pilot-1"),
                    help="pilot-1: the separate expert-review pilot (its own history; never answer keys)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("status")
    sub.add_parser("verify-chain")
    v = sub.add_parser("verify-reviewer")
    v.add_argument("reviewer_id")
    v.add_argument("--by", required=True)
    v.add_argument("--evidence", required=True)
    rc = sub.add_parser("reissue-code")
    rc.add_argument("reviewer_id")
    rc.add_argument("--by", required=True)
    sub.add_parser("disagreements", help="open disagreements and their adjudicators (no decisions shown)")
    aa = sub.add_parser("assign-adjudicator")
    aa.add_argument("qid")
    aa.add_argument("reviewer_id")
    aa.add_argument("--by", required=True)
    ao = sub.add_parser("assign-open")
    ao.add_argument("--by", required=True)
    sub.add_parser("agreement")
    hs = sub.add_parser("history")
    hs.add_argument("--limit", type=int, default=200)
    sub.add_parser("export-keys")
    ik = sub.add_parser("install-keys")
    ik.add_argument("--replace-automated", action="store_true")
    ik.add_argument("--by", default="coordinator")
    sub.add_parser("compare-automated")
    args = ap.parse_args(argv)
    if args.study == "pilot-1":
        import helios_review_pilot as pilot
        r = pilot.PilotReview(args.store if args.store != str(STORE) else pilot.STORE)
    else:
        r = Review(args.store, split=args.split)
    if args.cmd == "verify-chain":
        out = r.history.verify()
    elif args.cmd == "status":
        out = dict(r.progress(), chain=r.history.verify())
    elif args.cmd == "verify-reviewer":
        out = r.verify_reviewer(args.reviewer_id, args.by, args.evidence)
    elif args.cmd == "reissue-code":
        out = r.reissue_code(args.reviewer_id, args.by)
    elif args.cmd == "disagreements":
        out = {"open_disagreements": r.open_disagreements()}
    elif args.cmd == "assign-adjudicator":
        out = r.assign_adjudicator(args.qid, args.reviewer_id, args.by)
    elif args.cmd == "assign-open":
        out = r.assign_open(args.by)
    elif args.cmd == "agreement":
        out = r.agreement()
    elif args.cmd == "history":
        out = r.history_view(args.limit, redact=False)
    elif args.cmd == "export-keys":
        out = r.export_keys()
    elif args.cmd == "install-keys":
        out = r.install_keys(replace_automated=args.replace_automated, by=args.by)
    else:
        out = compare_automated(r)
        rp = r.store / "reports" / f"human-vs-automated-{args.split}.json"
        rp.parent.mkdir(parents=True, exist_ok=True)
        rp.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
        out["written"] = str(rp)
    print(json.dumps(out, indent=1))
    return 0 if out.get("ok", True) else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ReviewRefused as error:
        sys.exit(f"refused: {error}")
