"""The paperwork for testing a shortlist in a laboratory, and for scoring it honestly afterwards.

    python -I src/candidate_validation.py vocabulary
    python -I src/candidate_validation.py contribution

Helios can order candidates. Whether that order is *better* than binding alone for a particular
researcher's case is a question only their laboratory can answer, by assaying candidates and reporting
what happened. This module builds the two files that exchange makes necessary, and refuses to turn the
answers into a claim the answers do not support.

What it does NOT do, on purpose:

* It collects nothing. There is no endpoint, no upload, no telemetry. Both files are written locally
  and read back locally, by the researcher, on their own computer.
* It never becomes training data. An outcome imported here scores a comparison and nothing else. No
  weight anywhere in Helios is fitted from a researcher's file, click, saved draft or imported result.
* The contribution process a future validation programme would need is described by `CONTRIBUTION` and
  is disabled. Turning it on is not a code change; it waits on explicit permission from the researcher,
  institutional authorization, and independent review.

The two files are deliberately separate:

* The **testing manifest** names what to assay. It carries the locked shortlist, the comparator the
  product's own binding order would have chosen, and the candidates that were in neither — because a
  comparison that assays only the picks of one method cannot say the other method was worse.
* The **outcome template** carries no prediction, no rank, no method and no order: its rows are sorted
  by candidate identifier. Whoever fills it in cannot tell from it which candidates Helios preferred.
  That is what keeps the readout blinded, and it is why the two files are not one file.

Freezing is reused rather than reinvented: the shortlist is locked through the case engine's own
`record_ranking` / `freeze_ranking`, which refuses outcomes until the freeze has happened and records
the digest of the design inputs at that moment. This module's manifest carries that digest with it, so
a manifest can be checked against the freeze it claims to come from.

Research use only. Nothing here predicts a clinical response, and a recognized candidate is not a
treated patient.
"""
import csv
import hashlib
import io
import json
import sys
from collections import OrderedDict

PROFILE = "helios-candidate-validation/1"
BUDGET = 3

# One row per candidate to assay. No method, no rank, no order: see the module docstring.
TEMPLATE_COLUMNS = (
    "candidate_id", "target_id", "hla_allele", "tested", "call", "time_point", "specimen_source",
    "assay", "assay_definition", "quality_flag", "prior_exposure", "provenance", "note",
)

# Closed vocabularies. A value outside one of these is refused rather than guessed at, because
# "blood" and "tumor" are not the same evidence and "" and "negative" are not the same answer.
TESTED = ("yes", "no")
CALLS = ("positive", "negative", "indeterminate")
TIME_POINTS = ("baseline", "on_treatment", "follow_up", "not_stated")
SPECIMENS = ("tumor", "blood", "lymph_node", "other", "not_stated")
QUALITY = ("ok", "low_cells", "failed_control", "high_background", "other")
EXPOSURE = ("none", "candidate_seen_before", "assay_repeated", "not_stated")

NOT_ASSAYED = "This candidate was not assayed, so it is neither a positive nor a negative."
LIMITED = ("Only the candidates one method chose were assayed, so this says what that method found. "
           "It does not establish that the other method would have found less.")
COMPARABLE = ("Every candidate both methods chose was assayed, so the two orders can be compared at "
              "this budget on this case.")


class Refused(Exception):
    """A manifest or a returned template that Helios will not read."""


def _digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode("utf-8")).hexdigest()


def _target_key(row):
    return (row.get("chromosome"), row.get("position"), row.get("reference"), row.get("alternate"))


def _target_label(key):
    chrom, position, ref, alt = key
    return f"{chrom}:{position} {ref}>{alt}"


def _row(record):
    """What the manifest says about one candidate. Coded identifiers and reported numbers only."""
    return OrderedDict([
        ("candidate_id", str(record.get("candidate_id"))),
        ("target_id", _target_label(_target_key(record))),
        ("gene", record.get("gene")),
        ("transcript", record.get("transcript")),
        ("hla_allele", record.get("allele")),
        ("predicted_affinity", record.get("predicted_affinity")),
        ("predicted_affinity_units", record.get("predicted_affinity_units")),
        ("predictor", record.get("predictor")),
        ("predictor_version", record.get("predictor_version")),
    ])


def check(ledger, chosen):
    """The shortlist, checked against the record behind this revision. Returns (rows by id, ids).

    This is separate from `plan` on purpose: a freeze is write-once, so a shortlist that cannot be
    assayed has to be refused *before* it is frozen, not after. The caller runs this first, then
    freezes, then builds the manifest.
    """
    if not isinstance(ledger, dict) or not ledger.get("candidates"):
        raise Refused("This revision has no reconciliation record behind it, so there is nothing to "
                      "assay. A case opened as a candidate table carries the table only.")
    by_id = {str(c["candidate_id"]): c for c in ledger["candidates"]}
    chosen = [str(c) for c in (chosen or [])]
    if not chosen:
        raise Refused("Lock a shortlist before exporting a testing manifest.")
    unknown = [c for c in chosen if c not in by_id]
    if unknown:
        raise Refused("These identifiers are not in the record stored with this revision: "
                      + ", ".join(sorted(unknown)))
    if len(set(chosen)) != len(chosen):
        raise Refused("A shortlist names each candidate once.")
    targets = {c: _target_label(_target_key(by_id[c])) for c in chosen}
    if len(set(targets.values())) != len(chosen):
        raise Refused("Two of these rows are the same mutation. A shortlist of three slots is three "
                      "distinct targets; the comparison screen folds the rest in behind them.")
    return by_id, chosen


def plan(ledger, ordering, chosen, lock, endpoint, budget=BUDGET, ledger_sha256=None):
    """The coded local testing manifest for one locked shortlist and its comparator.

    `chosen` is the researcher's locked shortlist. The comparator is `ordering["starting_set"]` — the
    shortlist the product's own binding order proposed, recorded here as it stood at the freeze, never
    recomputed once an outcome exists. `lock` is the case engine's frozen ranking record; its
    `ranking_sha256` travels with the manifest so the two can be checked against each other.

    The counterfactual pool is every other candidate in the record. It is listed because a researcher
    who assays only the picks can never learn what the other order would have found, and the file that
    goes to the bench is the only place that choice can still be made.
    """
    if not isinstance(lock, dict) or not lock.get("frozen"):
        raise Refused("Freeze the recorded shortlist before exporting a testing manifest. Outcomes must "
                      "not be collectable while the shortlist is still open.")
    by_id, chosen = check(ledger, chosen)
    comparator = [str(c) for c in (ordering or {}).get("starting_set") or []]
    union = list(chosen) + [c for c in comparator if c not in chosen]
    rest = [c for c in by_id if c not in union]
    manifest = OrderedDict([
        ("profile", PROFILE),
        ("purpose", "Coded local testing manifest. Research use only; nothing here predicts a clinical "
                    "response."),
        ("case_id", lock.get("case_id")),
        ("patient", lock.get("patient")),
        ("specimen", (ledger.get("manifest") or {}).get("specimen")),
        ("endpoint", endpoint),
        ("budget", budget),
        ("study_mode", lock.get("study_mode")),
        ("blinding_verifiable", lock.get("blinding_verifiable")),
        ("outcome_exposed_before_freeze", lock.get("outcome_exposed_before_freeze")),
        ("ranking_sha256", lock.get("ranking_sha256")),
        ("frozen_at", lock.get("frozen_at")),
        # The digest of the reconciliation record this manifest was built from. It is what lets a
        # manifest kept on disk be checked against a revision later instead of merely believed.
        ("ledger_sha256", ledger_sha256),
        ("selections", OrderedDict([
            ("locked_shortlist", chosen),
            ("binding_order_shortlist", comparator),
            ("method_of_comparator", (ordering or {}).get("method_label")),
            ("binder_threshold", (ordering or {}).get("binder_threshold")),
            ("binding_scale", (ordering or {}).get("scale")),
            ("note", "Both selections were recorded at the freeze and are never recomputed once an "
                     "outcome exists."),
        ])),
        ("to_assay", [_row(by_id[c]) for c in union]),
        ("counterfactual_pool", [_row(by_id[c]) for c in rest]),
        ("counterfactual_note", "Assaying only the rows above answers what the chosen order found. To "
                                "compare two orders at this budget, every candidate both orders chose "
                                "must be assayed; the pool names what else could be."),
        ("contains_no_sequences", True),
        ("stays_local", "Write this file where your institution keeps coded study records. Helios sends "
                        "it nowhere and has no endpoint to send it to."),
    ])
    manifest["manifest_sha256"] = _digest(
        OrderedDict([(k, v) for k, v in manifest.items() if k != "manifest_sha256"]))
    return manifest


def template(manifest):
    """The blinded outcome template for one manifest: a CSV carrying no prediction and no order.

    Rows are sorted by candidate identifier, so the file itself says nothing about which candidates
    Helios preferred. Every column a reader has to fill in is here, including the ones that are easy to
    leave implicit and then impossible to recover: whether a candidate was tested at all, at which time
    point, from which specimen, under which assay definition, and whether the run passed its controls.
    """
    if not isinstance(manifest, dict) or manifest.get("profile") != PROFILE:
        raise Refused("An outcome template is built from a Helios testing manifest.")
    rows = {str(r["candidate_id"]): r for r in manifest.get("to_assay") or []}
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\r\n")
    writer.writerow(TEMPLATE_COLUMNS)
    for cid in sorted(rows):
        row = rows[cid]
        writer.writerow([cid, row.get("target_id") or "", row.get("hla_allele") or ""]
                        + [""] * (len(TEMPLATE_COLUMNS) - 3))
    return OrderedDict([
        ("filename", "helios-outcomes-%s.csv" % (manifest.get("case_id") or "case")),
        ("mime", "text/csv"),
        ("text", out.getvalue()),
        ("columns", list(TEMPLATE_COLUMNS)),
        ("vocabulary", vocabulary()),
        ("blinded", "This template carries no rank, no method and no ordering, and its rows are sorted "
                    "by identifier. Whoever fills it in cannot read a prediction out of it."),
        ("manifest_sha256", manifest.get("manifest_sha256")),
    ])


def vocabulary():
    return OrderedDict([("tested", list(TESTED)), ("call", list(CALLS)),
                        ("time_point", list(TIME_POINTS)), ("specimen_source", list(SPECIMENS)),
                        ("quality_flag", list(QUALITY)), ("prior_exposure", list(EXPOSURE))])


def _one(number, raw, by_id):
    """One template row, validated. Returns (record, reason). Exactly one of the two is None."""
    cid = str(raw.get("candidate_id") or "").strip()
    if not cid:
        return None, "row %d names no candidate" % number
    if cid not in by_id:
        # The identifier itself is not repeated back: it came from the returned file, and a value from a
        # file does not become part of a message. Every identifier named below is one of the manifest's.
        return None, "row %d names a candidate that is not in this manifest" % number
    tested = str(raw.get("tested") or "").strip().lower()
    if tested not in TESTED:
        return None, "%s: tested must be yes or no" % cid
    call = str(raw.get("call") or "").strip().lower()
    quality = str(raw.get("quality_flag") or "").strip().lower() or "ok"
    time_point = str(raw.get("time_point") or "").strip().lower() or "not_stated"
    specimen = str(raw.get("specimen_source") or "").strip().lower() or "not_stated"
    exposure = str(raw.get("prior_exposure") or "").strip().lower() or "not_stated"
    assay = str(raw.get("assay") or "").strip()
    definition = str(raw.get("assay_definition") or "").strip()
    provenance = str(raw.get("provenance") or "").strip()
    if tested == "no":
        if call:
            return None, ("%s: an untested candidate carries no call. %s" % (cid, NOT_ASSAYED))
        return OrderedDict([
            ("candidate_id", cid), ("tested", False), ("call", None), ("time_point", None),
            ("specimen_source", None), ("assay", None), ("assay_definition", None),
            ("quality_flag", None), ("prior_exposure", exposure), ("provenance", provenance or None),
            ("note", str(raw.get("note") or "").strip() or None)]), None
    if call not in CALLS:
        return None, "%s: a tested candidate needs a call of %s" % (cid, " or ".join(CALLS))
    if time_point not in TIME_POINTS:
        return None, "%s: time_point must be one of %s" % (cid, ", ".join(TIME_POINTS))
    if specimen not in SPECIMENS:
        return None, "%s: specimen_source must be one of %s" % (cid, ", ".join(SPECIMENS))
    if quality not in QUALITY:
        return None, "%s: quality_flag must be one of %s" % (cid, ", ".join(QUALITY))
    if exposure not in EXPOSURE:
        return None, "%s: prior_exposure must be one of %s" % (cid, ", ".join(EXPOSURE))
    if not assay:
        return None, "%s: a tested candidate names the assay it was tested in" % cid
    if not provenance:
        return None, "%s: a tested candidate names where its result came from" % cid
    return OrderedDict([
        ("candidate_id", cid), ("tested", True), ("call", call), ("time_point", time_point),
        ("specimen_source", specimen), ("assay", assay), ("assay_definition", definition or None),
        ("quality_flag", quality), ("prior_exposure", exposure), ("provenance", provenance),
        ("note", str(raw.get("note") or "").strip() or None)]), None


def read_outcomes(text, manifest, reason=None, previous=None):
    """Read a filled-in template back. Every row is validated before any row is accepted.

    A correction to an already-accepted set needs an explicit reason, for the same purpose the case
    engine demands one: the record has to say *why* a measured outcome changed, and a later reader has
    to be able to see that it did.
    """
    if not isinstance(manifest, dict) or manifest.get("profile") != PROFILE:
        raise Refused("Outcomes are read against the testing manifest they were exported for.")
    if not isinstance(text, str) or not text.strip():
        raise Refused("The outcome file is empty.")
    by_id = {str(r["candidate_id"]): r for r in manifest.get("to_assay") or []}
    rows = list(csv.DictReader(io.StringIO(text)))
    if not rows:
        raise Refused("The outcome file carries a header and no rows.")
    missing = [c for c in TEMPLATE_COLUMNS[:5] if c not in (rows[0].keys() if rows else ())]
    if missing:
        raise Refused("The outcome file is missing the column(s): " + ", ".join(missing))
    kept, rejected, seen = [], [], {}
    for number, raw in enumerate(rows, start=2):
        record, why = _one(number, raw, by_id)
        if why:
            rejected.append(why)
            continue
        other = seen.get(record["candidate_id"])
        if other is not None and other != record:
            rejected.append("%s: two rows disagree about the same candidate. Resolve them to one row "
                            "and re-import; Helios never picks a winner by row order."
                            % record["candidate_id"])
            continue
        if other is None:
            seen[record["candidate_id"]] = record
            kept.append(record)
    if rejected:
        raise Refused("The outcome file was refused and nothing was stored (%d of %d rows): %s"
                      % (len(rejected), len(rows), "; ".join(rejected[:12])))
    absent = [c for c in by_id if c not in seen]
    for cid in sorted(absent):
        kept.append(OrderedDict([
            ("candidate_id", cid), ("tested", False), ("call", None), ("time_point", None),
            ("specimen_source", None), ("assay", None), ("assay_definition", None),
            ("quality_flag", None), ("prior_exposure", "not_stated"), ("provenance", None),
            ("note", "No row for this candidate. " + NOT_ASSAYED)]))
    kept.sort(key=lambda r: r["candidate_id"])
    content = _digest(kept)
    version = 1 if not isinstance(previous, dict) else int(previous.get("version") or 0) + 1
    changed = not (isinstance(previous, dict) and previous.get("content_sha256") == content)
    if isinstance(previous, dict) and changed and not (isinstance(reason, str) and reason.strip()):
        raise Refused("These outcomes differ from the set already accepted, so this is a correction and "
                      "needs an explicit reason. Nothing was changed until you give one.")
    if not changed:
        version = int(previous.get("version") or 1)
    return OrderedDict([
        ("profile", PROFILE), ("manifest_sha256", manifest.get("manifest_sha256")),
        ("ranking_sha256", manifest.get("ranking_sha256")),
        ("records", kept), ("content_sha256", content), ("version", version),
        ("unchanged", not changed), ("reason", reason if changed else None),
        ("rows_in_file", len(rows)), ("rows_absent_from_file", sorted(absent)),
        ("note", "Outcomes score a comparison. They are never read as a prediction input and never "
                 "become training data."),
    ])


def _found(picks, calls):
    hit = [c for c in picks if calls.get(c) == "positive"]
    return OrderedDict([
        ("picks", list(picks)),
        ("tested", [c for c in picks if c in calls]),
        ("untested", [c for c in picks if c not in calls]),
        ("positives", hit), ("negatives", [c for c in picks if calls.get(c) == "negative"]),
        ("indeterminate", [c for c in picks if calls.get(c) == "indeterminate"]),
        ("any_positive", bool(hit)),
    ])


def score(manifest, outcomes):
    """What the assays say about the two orders, and whether they say anything about the comparison.

    A candidate with no result is untested, which is neither a positive nor a negative. An
    indeterminate call is its own state. The comparison is reported only where the outcomes support
    it: if the candidates one order chose were assayed and the other order's were not, the result
    describes the first order and names exactly what is missing before it can describe both.
    """
    if not isinstance(outcomes, dict) or outcomes.get("profile") != PROFILE:
        raise Refused("Scoring reads a set of outcomes imported against this manifest.")
    if outcomes.get("manifest_sha256") != manifest.get("manifest_sha256"):
        raise Refused("These outcomes were imported against a different testing manifest. They are not "
                      "scored against this one.")
    calls = OrderedDict()
    for record in outcomes.get("records") or []:
        if record.get("tested") and record.get("call"):
            calls[record["candidate_id"]] = record["call"]
    picked = manifest["selections"]
    chosen, comparator = picked["locked_shortlist"], picked["binding_order_shortlist"]
    methods = OrderedDict([("locked_shortlist", _found(chosen, calls)),
                           ("binding_order_shortlist", _found(comparator, calls))])
    missing = sorted(set(methods["locked_shortlist"]["untested"])
                     | set(methods["binding_order_shortlist"]["untested"]))
    comparable = not missing
    out = OrderedDict([
        ("profile", PROFILE), ("manifest_sha256", manifest.get("manifest_sha256")),
        ("ranking_sha256", manifest.get("ranking_sha256")), ("endpoint", manifest.get("endpoint")),
        ("budget", manifest.get("budget")), ("methods", methods),
        ("tested", len(calls)), ("tested_positive", sum(1 for v in calls.values() if v == "positive")),
        ("tested_negative", sum(1 for v in calls.values() if v == "negative")),
        ("indeterminate", sum(1 for v in calls.values() if v == "indeterminate")),
        ("untested", len([r for r in outcomes.get("records") or [] if not r.get("tested")])),
        ("comparable", comparable),
        ("missing_counterfactual", missing),
        ("claim", COMPARABLE if comparable else LIMITED),
    ])
    if comparable:
        a, b = methods["locked_shortlist"], methods["binding_order_shortlist"]
        out["difference"] = OrderedDict([
            ("locked_any_positive", a["any_positive"]),
            ("binding_any_positive", b["any_positive"]),
            ("locked_positives", len(a["positives"])),
            ("binding_positives", len(b["positives"])),
            ("note", "One case at one budget. A difference here is an observation about this case, not "
                     "a measured improvement: that needs patients, not candidates."),
        ])
    out["not_claimed"] = [
        "A recognized candidate is not a treated patient, and nothing here is a clinical outcome.",
        "No response probability is calculated for any candidate.",
        "One case cannot establish that either order is better in general.",
    ]
    return out


def induced_requirements():
    """What a future vaccine-induced response study needs before this workflow can serve it.

    The endpoint in the manifest above is pre-existing recognition: what a candidate's assay says
    before any vaccine. A vaccine-induced response is a different endpoint and cannot be read from the
    same file, which is why it is specified here and not quietly allowed.
    """
    return OrderedDict([
        ("endpoint", "a T-cell response newly detected or increased after vaccination"),
        ("distinct_from", "pre-existing recognition, which is the endpoint of the manifest this module "
                          "exports"),
        ("requires", [
            "a baseline assay and a follow-up assay of the same candidate, in the same assay family, "
            "read under the same definition of a positive",
            "the same specimen source at both time points, or an explicit statement that it changed",
            "both time points named in the record, not inferred from the order of the rows",
            "the pre-vaccination result preserved even when it is negative",
        ]),
        ("separates", OrderedDict([
            ("newly_detected", "negative at baseline, positive at follow-up"),
            ("amplified", "positive at baseline and larger at follow-up"),
            ("why", "They are different biological claims. Pooling them would let an amplified "
                    "pre-existing response be reported as a response the vaccine created."),
        ])),
        ("refused_without", "A single time point cannot support either claim, and Helios does not "
                            "report one from it."),
    ])


CONTRIBUTION = OrderedDict([
    ("enabled", False),
    ("what_it_would_be", "A way for a researcher to offer a coded, locked case and its measured "
                         "outcomes towards a shared evaluation of whether Helios's order helps."),
    ("why_it_is_disabled", "Nothing about it is ready to be switched on by a code change. It needs "
                           "three separate things that are not Helios's to grant."),
    ("waits_on", [
        "explicit, informed permission from the researcher, for a named purpose, revocable",
        "institutional authorization covering the records and their re-use",
        "independent review of the evaluation design and of what would be published from it",
    ]),
    ("meanwhile", [
        "There is no collection endpoint and no telemetry in this build.",
        "Files a researcher opens stay on their computer; Helios has nowhere to send them.",
        "No model weight is fitted from an upload, a click, a saved draft, retrieved literature or an "
        "inferred outcome.",
    ]),
])


def main(argv):
    if len(argv) == 2 and argv[1] == "vocabulary":
        print(json.dumps(OrderedDict([("columns", list(TEMPLATE_COLUMNS)),
                                      ("vocabulary", vocabulary()),
                                      ("induced", induced_requirements())]), indent=1))
        return 0
    if len(argv) == 2 and argv[1] == "contribution":
        print(json.dumps(CONTRIBUTION, indent=1))
        return 0
    print(__doc__.strip().splitlines()[0])
    print("usage: candidate_validation.py vocabulary | contribution")
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
