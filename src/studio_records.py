"""What a candidate table must show: the expectation behind the record-correctness scorecards.

Record correctness asks one question: does the application show, save, export and keep exactly what it was
given? It is a count of checked items and of defects. It is not a measure of scientific accuracy, of
literature retrieval, or of whether an order of targets is a good one; those are separate scorecards and
the three are never combined into one number.

The tables are written here from a seeded generator, and this file also writes down, from the same numbers
and by its own rules, what must be shown for them: every value, every evidence state, which targets are
within the binding threshold, the order and the starting set. The rules are deliberately stated here and
not imported from the engine, so a mistake in the engine cannot also be a mistake in the expectation:

    yes -> measured, positive      no -> measured, negative      blank -> unknown (never negative)
    one binding scale per case; nM and %Rank together -> no order is offered
    stronger supplied binding first; ties keep the order of the uploaded table; no binding value -> last
    within the threshold: nM <= 500, %Rank <= 2; the starting set is the first three within the threshold
    no target within the threshold, or no binding values -> an empty starting set, stated as such

Used by ``python src/studio_scorecard.py records`` (the local application) and by
``python -m hosted.bench.records`` (the hosted workspace). Synthetic values only.
"""
import hashlib
import json
import random

HEAD = ("candidate_id,patient,specimen,gene_expressed,displayed,peptide_ifn_gamma,predicted_binding_nm,"
        "predicted_binding_rank,tumor_expression,tumor_expression_units,mhc_allele,binding_stability,"
        "frac_hydrophobic,agretopicity,foreignness")
QUESTIONS = (("gene_expressed", "expressed"), ("displayed", "displayed"), ("peptide_ifn_gamma", "recognized_before"))
LATER = ("induced_after", "autologous_recognition", "killing")       # nothing in a candidate table answers these
CALL = {"yes": ("measured", "positive"), "no": ("measured", "negative"), "": ("unknown", None)}
THRESHOLD = {"nM": 500.0, "%Rank": 2.0}
ALLELES = ("HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:01")
OUTCOME_STATES = ("tested_positive", "tested_negative", "untested", "failed_qc", "withheld", "pooled",
                  "conflicting", "unknown")
CATEGORIES = (
    ("silent_omissions", "A target in the uploaded table is missing from, or repeated in, an answer."),
    ("changed_values", "A binding value, expression value, unit or allele differs from the uploaded table."),
    ("evidence_states", "An evidence state or call differs from the uploaded cell (a blank shown as a "
                        "negative counts here)."),
    ("order_and_starting_set", "The order, the within-threshold flags, the starting set or the stated "
                               "abstention differs from the rules written in this file."),
    ("scope_and_labels", "The stated method, scale, threshold, synthetic flag, source file or the statement "
                         "that no learned model contributed is wrong."),
    ("saved_drafts", "A saved draft read back differently, or a refused save changed something."),
    ("exported_rows", "The exported record differs from what was shown and saved."),
    ("outcome_labels", "A measured outcome was stored or exported with a different label, or a state other "
                       "than tested-negative was treated as a negative."),
    ("blinded_outcomes", "A measured outcome could be attached or seen before the order was frozen, the "
                         "frozen order moved, or the exposure record changed."),
    ("cross_case_joins", "A value, draft or outcome from another case, patient or lab appeared, or another "
                         "lab's case could be reached."),
    ("refused_inputs", "A malformed table was accepted in whole or in part, or was refused without naming "
                       "the row and field."),
    ("restart", "An answer after a restart of the service differs from the answer before it."),
)


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()


class Card:
    def __init__(self):
        self.count = {name: [0, 0] for name, _ in CATEGORIES}
        self.defects = []

    def check(self, category, ok, where, detail=""):
        self.count[category][0] += 1
        if not ok:
            self.count[category][1] += 1
            if len(self.defects) < 200:
                self.defects.append({"category": category, "where": where, "detail": str(detail)[:300]})
        return ok

    def equal(self, category, got, want, where):
        return self.check(category, got == want, where, f"got {got!r}, expected {want!r}")


# ---------------------------------------------------------------- tables and what they must show
def table(n, patient, seed, scale="nM", specimen="SYNTH-S1", prefix="SYNTHETIC-R"):
    """A candidate table and, per row in file order, what was written into it."""
    rng = random.Random(seed)
    rows, lines = [], [HEAD]
    for i in range(1, n + 1):
        kind = rng.random()
        if scale == "none" or kind < 0.08:
            value = None
        elif scale == "%Rank":
            value = rng.choice((0.4, 2.0, 2.1)) if kind < 0.35 else round(rng.uniform(0.01, 20), 2)
        else:
            value = rng.choice((37.5, 120.5, 500.0, 500.1)) if kind < 0.35 else round(rng.uniform(1, 3000), 1)
        row_scale = scale
        if scale == "mixed":
            row_scale = "nM" if i % 2 else "%Rank"
            value = round(rng.uniform(1, 400), 1) if row_scale == "nM" else round(rng.uniform(0.05, 1.9), 2)
        expression = None if rng.random() < 0.15 else round(rng.uniform(0, 80), 1)
        cells = {source: rng.choice(("yes", "no", "")) for source, _ in QUESTIONS}
        row = {"id": f"{prefix}{i:04d}", "scale": row_scale if value is not None else None, "value": value,
               "expression": expression, "units": "tpm" if expression is not None else None,
               "allele": rng.choice(ALLELES), "cells": cells}
        rows.append(row)
        text = lambda v: "" if v is None else str(v)
        lines.append(",".join((
            row["id"], patient, specimen, cells["gene_expressed"], cells["displayed"], cells["peptide_ifn_gamma"],
            text(value if row_scale == "nM" else None), text(value if row_scale == "%Rank" else None),
            text(expression), text(row["units"]), row["allele"], str(round(rng.uniform(0.2, 4), 2)),
            str(round(rng.uniform(0.2, 0.7), 2)), str(round(rng.uniform(0.05, 3), 2)),
            str(round(rng.uniform(0, 0.5), 2)))))
    return "\r\n".join(lines) + "\r\n", rows


def expected(rows):
    """What the workspace must show for a table, by the rules in the module text."""
    scales = {r["scale"] for r in rows if r["scale"]}
    if len(scales) != 1:
        return {"scale": None, "method": "case_order", "order": [r["id"] for r in rows], "eligible": set(),
                "start": [], "abstained": True, "threshold": None}
    scale = scales.pop()
    with_value = sorted((r for r in rows if r["value"] is not None), key=lambda r: r["value"])    # stable
    order = [r["id"] for r in with_value] + [r["id"] for r in rows if r["value"] is None]
    eligible = [r["id"] for r in with_value if r["value"] <= THRESHOLD[scale]]
    return {"scale": scale, "method": "binding_nm" if scale == "nM" else "binding_rank", "order": order,
            "eligible": set(eligible), "start": eligible[:3], "abstained": not eligible,
            "threshold": THRESHOLD[scale]}


def shown_states(row):
    out = {}
    for state, entries in row["evidence"]["by_state"].items():
        for e in entries:
            out[e["key"]] = (state, e.get("call"))
    return out


def check_view(card, data, rows, where, synthetic=True, file_name="candidates.csv"):
    """One answer of the studio (import, open, open after a restart) against the table."""
    want = expected(rows)
    by_id = {r["id"]: r for r in rows}
    shown = data["rows"]
    ids = [r["id"] for r in shown]
    card.check("silent_omissions", sorted(ids) == sorted(by_id), where,
               f"{len(ids)} shown, {len(set(ids))} distinct, {len(by_id)} uploaded")
    for r in shown:
        src = by_id.get(r["id"])
        if not card.check("cross_case_joins", src is not None, f"{where} {r['id']}", "not in this case's table"):
            continue
        nm = src["value"] if src["scale"] == "nM" else None
        rank = src["value"] if src["scale"] == "%Rank" else None
        card.check("changed_values", (r.get("binding_nm"), r.get("binding_rank"), r.get("expression"),
                                      r.get("expression_units"), r.get("allele"))
                   == (nm, rank, src["expression"], src["units"], src["allele"]), f"{where} {r['id']}",
                   f"shown {(r.get('binding_nm'), r.get('binding_rank'), r.get('expression'), r.get('expression_units'), r.get('allele'))}")
        states = shown_states(r)
        ok = all(states.get(key) == CALL[src["cells"][source]] for source, key in QUESTIONS)
        # Nothing in a candidate table answers the later questions. Once measured outcomes are attached the
        # induced-after column is checked against the outcome labels by the caller instead.
        later = LATER[1:] if data["view"].get("has_outcomes") else LATER
        ok = ok and all(states.get(key) == ("unknown", None) for key in later)
        counts = r["evidence"]["counts"]
        ok = ok and all(counts[s] == len(v) for s, v in r["evidence"]["by_state"].items())
        card.check("evidence_states", ok, f"{where} {r['id']}", f"shown {states}, cells {src['cells']}")
        card.equal("order_and_starting_set", bool(r["eligible"]), r["id"] in want["eligible"],
                   f"{where} {r['id']} within threshold")
    o = data["ordering"]
    card.equal("order_and_starting_set", o["order"], want["order"], f"{where} order")
    card.equal("order_and_starting_set", ids, want["order"], f"{where} rows in the stated order")
    card.equal("order_and_starting_set", o["starting_set"], want["start"], f"{where} starting set")
    card.equal("order_and_starting_set", bool(o["abstained"]), want["abstained"], f"{where} abstained")
    card.check("order_and_starting_set", bool(o.get("abstain_reason")) == want["abstained"], f"{where} reason",
               o.get("abstain_reason"))
    card.equal("scope_and_labels", (o["method"], o["scale"], o["binder_threshold"]),
               (want["method"], want["scale"], want["threshold"]), f"{where} method, scale, threshold")
    card.equal("scope_and_labels", o["model_used"], False, f"{where} model_used")
    card.check("scope_and_labels", bool(o.get("method_label")) and bool(o.get("limitations")), f"{where} labels")
    meta = data["view"]["meta"]
    card.equal("scope_and_labels", bool(meta.get("synthetic")), synthetic, f"{where} synthetic flag")
    card.check("scope_and_labels", file_name in json.dumps(data["files"]), f"{where} source file", data["files"])


def check_export(card, record, rows, drafts, where, location="hosted workspace"):
    by_id = {r["id"]: r for r in rows}
    listed = record["evidence_matrix"]["candidates"]
    card.check("silent_omissions", sorted(c["candidate_id"] for c in listed) == sorted(by_id), f"{where} export",
               f"{len(listed)} exported, {len(by_id)} uploaded")
    ok = True
    for c in listed:
        src = by_id.get(c["candidate_id"])
        if not card.check("cross_case_joins", src is not None, f"{where} export {c['candidate_id']}",
                          "not in this case's table"):
            continue
        row_ok = all((c[key]["state"], c[key].get("call")) == CALL[src["cells"][source]] for source, key in QUESTIONS)
        ok = ok and card.check("exported_rows", row_ok, f"{where} export {c['candidate_id']}",
                               {key: (c[key]["state"], c[key].get("call")) for _, key in QUESTIONS})
    if "drafts" in record:
        card.equal("exported_rows", [(d["ids"], d["name"], d["note"], d["revision"]) for d in record["drafts"]],
                   drafts, f"{where} exported drafts")
    if location:
        card.equal("exported_rows", record["hosted_export"]["location"], location, f"{where} location")
    return ok


# ---------------------------------------------------------------- hand-written cases, shared by both scorecards
def edge_cases():
    """Small tables whose expected order and starting set are written out by hand: (label, values, order, start)."""
    return [
        ("ties keep file order; no binding value is last",
         [("A", 120.5), ("B", 120.5), ("C", None), ("D", 9000.0), ("E", 37.5)], ["E", "A", "B", "D", "C"],
         ["E", "A", "B"]),
        ("exactly at the threshold is within it; just above is not",
         [("A", 500.0), ("B", 500.1), ("C", 0.5)], ["C", "A", "B"], ["C", "A"]),
        ("no target within the threshold starts empty", [("A", 900.0), ("B", 700.0)], ["B", "A"], []),
        ("one target", [("A", 42.0)], ["A"], ["A"]),
        ("more than three within the threshold starts with three",
         [("A", 5.0), ("B", 4.0), ("C", 3.0), ("D", 2.0), ("E", 1.0)], ["E", "D", "C", "B", "A"], ["E", "D", "C"]),
        ("a tie across the edge of the starting set is settled by file order",
         [("A", 8.2), ("B", 8.2), ("C", 8.2), ("D", 8.2)], ["A", "B", "C", "D"], ["A", "B", "C"]),
    ]


def edge_text(values, patient, evidence=False):
    """The table for one hand-written case. With ``evidence`` every second row carries an assay result, which
    must not change the order."""
    lines = [HEAD]
    for i, (name, v) in enumerate(values):
        cell = ("yes" if i % 4 == 1 else "no") if evidence and i % 2 else ""
        lines.append(f"SYNTHETIC-{name},{patient},SYNTH-S1,{cell},,,{'' if v is None else v},,,,HLA-A*02:01,,,,")
    return "\r\n".join(lines) + "\r\n"


GOOD_ROW = "SYNTHETIC-G1,SYNTH-BAD,SYNTH-S1,yes,no,,120.5,,12.5,tpm,HLA-A*02:01,1.2,0.4,0.5,0.1"


def bad_tables():
    """Tables that must be refused whole: (label, text, row or None, field or None, hosted_only). The last
    flag marks checks only the hosted service makes: it restricts unit labels and refuses sequences, contact
    details and non-synthetic ids as a precaution, while the local application keeps a researcher's file on
    their own computer and shows a unit label exactly as supplied."""
    g = GOOD_ROW
    second = g.replace("G1", "G2")
    spec = [
        ("a value that is not yes, no or blank", [g, second.replace("yes", "maybe", 1)], 3, "gene_expressed", False),
        ("a negative binding value", [g, second.replace("120.5", "-4")], 3, "predicted_binding_nm", False),
        ("a binding value that is not a number", [g, second.replace("120.5", "strong")], 3, "predicted_binding_nm", False),
        ("a repeated target id", [g, g], 3, "candidate_id", False),
        ("a row for another patient", [g, second.replace("SYNTH-BAD", "SYNTH-OTHER")], 3, "patient", False),
        ("a row for another specimen", [g, second.replace("SYNTH-S1", "SYNTH-S2")], 3, "specimen", False),
        ("an unsupported expression unit", [g, second.replace("tpm", "parsecs")], 3, "tumor_expression_units", True),
        ("a percentile above 100", [g.replace("120.5,,", ",140,")], 2, "predicted_binding_rank", False),
        ("an amino-acid sequence in a cell", [g.replace("HLA-A*02:01", "SIINFEKLGILGFVFTL")], 2, None, True),
        ("an e-mail address in a cell", [g.replace("SYNTH-S1", "person@example.org")], 2, None, True),
        ("an id that is not synthetic in a synthetic-only workspace", [g.replace("SYNTHETIC-G1", "MRN-001")], None,
         "candidate_id", True),
    ]
    out = [(label, "\r\n".join([HEAD] + lines) + "\r\n", row, field, hosted) for label, lines, row, field, hosted in spec]
    out += [("no data rows", HEAD + "\r\n", None, None, False),
            ("an unknown column", HEAD + ",favourite\r\n" + g + ",x\r\n", None, None, False),
            ("a report instead of a table", "Pathology report\r\nPatient seen on 3 March.\r\n", None, None, False)]
    return out
