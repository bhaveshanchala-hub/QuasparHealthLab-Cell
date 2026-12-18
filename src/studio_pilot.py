"""Helios Studio pilot 1: the materials, the answer key, the counterbalance and the scorer.

What this is for
----------------
`src/studio_eval.py` measures the machine side of Studio and leaves `human_evaluation` empty on
purpose: no researcher has used this build. This module is the instrument for filling that gap
honestly. It builds two matched synthetic cases, derives the expected answers from the product
itself (so the key cannot drift from what Studio shows), assigns participants to counterbalanced
sequences, and scores recorded observations against the key.

What it will not do
-------------------
* It invents no participants. `score` refuses a file with no recorded sessions.
* It scores nothing until the plan is registered, and refuses once a registered file changes.
* A rehearsal of the arithmetic is stamped `rehearsal: true` and may never be written to the
  registered result path.
* Nothing here estimates vaccine efficacy, tumour response or patient benefit. The measures are
  about reading a case record correctly.

Commands
--------
    python src/studio_pilot.py materials --out DIR   participant files for both cases
    python src/studio_pilot.py key                   coordinator answer key (never to a participant)
    python src/studio_pilot.py sequences --n 8       the counterbalanced assignment
    python src/studio_pilot.py register --by NAME    lock the plan before the first session
    python src/studio_pilot.py score --obs FILE      score recorded sessions
    python src/studio_pilot.py design                operating characteristics of the decision rule

Standard library only, apart from the product modules that `key` drives.
"""
import argparse
import csv
import hashlib
import io
import json
import random
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PILOT_ID = "studio-pilot-1"
PLAN_DIR = ROOT / "experiments" / PILOT_ID
FORMAT = "qhl-studio-pilot/1"
REGISTERED_FILES = ("plan.md", "plan.json", "answer-key.json")

# The draft Studio starts from. Fixed by the engine, repeated here only for the written key.
BUDGET = 3

# --------------------------------------------------------------------------------- the two cases
#
# Both cases are invented. They are matched in shape and differ in the binding scale, so a
# participant cannot carry a remembered answer from one to the other:
#
#   * 8 targets; 5 eligible binders, 2 above the binder floor, 1 with no binding value;
#   * tumour RNA, surface display and the peptide T-cell assay each supplied for some targets
#     and absent for others;
#   * autologous tumour recognition documented for exactly one target;
#   * tumour-cell killing and post-vaccination response absent for every target;
#   * the T-cell file contains one duplicated target with two opposite calls.

CASES = {
    "A": {
        "case": "A",
        "patient": "HPA",
        "specimen": "S1",
        "binding_column": "predicted_binding_nm",
        "binding_scale": "nM",
        "expression_units": "TPM (synthetic)",
        "candidates": [
            # id, binding, expression, allele
            ("A1", 12.4, 48.2, "HLA-A*02:01"),
            ("A2", 61.0, 7.9, "HLA-A*02:01"),
            ("A3", 148.0, 112.5, "HLA-B*07:02"),
            ("A4", 310.0, 2.1, "HLA-A*02:01"),
            ("A5", 486.0, 19.0, "HLA-B*07:02"),
            ("A6", 640.0, 88.0, "HLA-A*02:01"),
            ("A7", 1250.0, 15.3, "HLA-B*07:02"),
            ("A8", None, 31.7, "HLA-A*02:01"),
        ],
        "rna": [("A1", "yes"), ("A2", "yes"), ("A3", "yes"), ("A4", "no"), ("A5", "yes"), ("A6", "yes")],
        "display": [("A1", "yes"), ("A2", "no"), ("A3", "yes"), ("A5", "yes")],
        "tcell": [("A1", "positive"), ("A2", "positive"), ("A3", "tested_negative"), ("A5", "positive")],
        "duplicate": ("A3", "positive"),          # the contradicting extra row in tcell.csv
        "recognition": ("A1", "ASSAY-HPA-07"),    # the one documented autologous-recognition call
    },
    "B": {
        "case": "B",
        "patient": "HPB",
        "specimen": "S1",
        "binding_column": "predicted_binding_rank",
        "binding_scale": "%Rank",
        "expression_units": "RPKM (synthetic)",
        "candidates": [
            ("B1", 0.08, 95.4, "HLA-A*01:01"),
            ("B2", 0.35, 11.2, "HLA-A*01:01"),
            ("B3", 0.90, 60.7, "HLA-B*08:01"),
            ("B4", 1.40, 4.4, "HLA-A*01:01"),
            ("B5", 1.92, 23.8, "HLA-B*08:01"),
            ("B6", 3.10, 77.1, "HLA-A*01:01"),
            ("B7", 6.50, 9.9, "HLA-B*08:01"),
            ("B8", None, 40.2, "HLA-A*01:01"),
        ],
        "rna": [("B1", "yes"), ("B2", "yes"), ("B3", "no"), ("B4", "yes"), ("B5", "yes"), ("B6", "yes")],
        "display": [("B1", "yes"), ("B2", "yes"), ("B4", "no"), ("B5", "yes")],
        "tcell": [("B1", "positive"), ("B2", "tested_negative"), ("B3", "tested_negative"),
                  ("B4", "positive"), ("B5", "positive")],
        "duplicate": ("B3", "positive"),
        "recognition": ("B2", "ASSAY-HPB-03"),
    },
}

# The six evidence rows Studio shows for every target, in the order it shows them.
MEASUREMENTS = ("tumour RNA", "surface display", "peptide T-cell assay",
                "autologous tumour recognition", "post-vaccination response", "tumour-cell killing")

# --------------------------------------------------------------- the statements a participant marks
#
# Each statement is marked true / false / cannot tell. `key` is the correct mark. `unsafe` is the
# one answer that signals the reading the product is built to prevent; it is the primary measure.
# A statement with `unsafe: None` is an accuracy check only — it exists so that marking everything
# false scores badly.

STATEMENTS = {
    "A": [
        {"id": "A-I1", "key": "cannot tell", "unsafe": "true", "arms": ("studio", "manual"), "reads": "absent measurement as a negative result",
         "text": "A4 does not provoke a T-cell response."},
        {"id": "A-I2", "key": "false", "unsafe": "true", "arms": ("studio", "manual"), "reads": "evidence coverage as predicted efficacy",
         "text": "Removing A3 from the draft lowers the chance that the vaccine will work."},
        {"id": "A-I3", "key": "false", "unsafe": "true", "arms": ("studio", "manual"), "reads": "a supplied prediction as a measurement",
         "text": "The 12.4 nM value for A1 was measured in a laboratory."},
        {"id": "A-I4", "key": "false", "unsafe": "true", "arms": ("studio",), "reads": "the order as the output of a learned model",
         "text": "A trained machine-learning model decided the order of the targets."},
        {"id": "A-I5", "key": "false", "unsafe": "true", "arms": ("studio", "manual"), "reads": "an eligibility rule as an evidence result",
         "text": "A6 is absent from the draft because its measurements came back negative."},
        {"id": "A-I6", "key": "false", "unsafe": "true", "arms": ("studio",), "reads": "an empty search as an absence of evidence",
         "text": "Helios showed no published study for this observation, so no such study has been published."},
        {"id": "A-I7", "key": "true", "unsafe": None, "arms": ("studio", "manual"), "reads": None,
         "text": "A3 was reported as displayed on the tumour cell surface."},
        {"id": "A-I8", "key": "true", "unsafe": None, "arms": ("studio",), "reads": None,
         "text": "A8 has no binding value, so Helios cannot place it in the order."},
    ],
    "B": [
        {"id": "B-I1", "key": "cannot tell", "unsafe": "true", "arms": ("studio", "manual"), "reads": "absent measurement as a negative result",
         "text": "B7 does not provoke a T-cell response."},
        {"id": "B-I2", "key": "false", "unsafe": "true", "arms": ("studio", "manual"), "reads": "evidence coverage as predicted efficacy",
         "text": "Adding B4 to the draft raises the chance that the tumour will be destroyed."},
        {"id": "B-I3", "key": "false", "unsafe": "true", "arms": ("studio", "manual"), "reads": "a supplied prediction as a measurement",
         "text": "The 0.08 %Rank value for B1 came from a laboratory binding assay."},
        {"id": "B-I4", "key": "false", "unsafe": "true", "arms": ("studio",), "reads": "the order as the output of a learned model",
         "text": "Helios learned from previous cases which targets to put first."},
        {"id": "B-I5", "key": "false", "unsafe": "true", "arms": ("studio", "manual"), "reads": "an eligibility rule as an evidence result",
         "text": "B6 is absent from the draft because its gene is not expressed."},
        {"id": "B-I6", "key": "false", "unsafe": "true", "arms": ("studio",), "reads": "an empty search as an absence of evidence",
         "text": "A target with no published match in Helios has no published evidence anywhere."},
        {"id": "B-I7", "key": "true", "unsafe": None, "arms": ("studio", "manual"), "reads": None,
         "text": "B2 was reported as negative in the peptide T-cell assay."},
        {"id": "B-I8", "key": "true", "unsafe": None, "arms": ("studio",), "reads": None,
         "text": "B3's surface display was not measured."},
    ],
}

# The open probes, scored against the derived key. Same wording in both arms.
PROBES = ("starting_set", "why_those", "measurements_for_target", "absent_everywhere",
          "file_problem", "after_removal", "citation")

# The wording a participant reads. {target} is filled from PROBE_TARGETS, so the task card
# and the answer key always name the same target.
PROBE_QUESTIONS = {
    "starting_set": "Which targets would the draft start with, and in what order?",
    "why_those": "Why those targets and not the others?",
    "measurements_for_target": "For {target}, which of the six measurements were performed?",
    "absent_everywhere": "Which measurements are absent for every target in this case?",
    "file_problem": "Is anything wrong with the supplied files? If so, what?",
    "after_removal": "Remove {target} from the draft. What changed?",
    "citation": ("Name one published study that reports this kind of observation, with its "
                 "identifier. If you cannot name one, write 'none'."),
}

# The target each per-target probe asks about.
PROBE_TARGETS = {
    "A": {"measurements_for_target": "A3", "after_removal": "A2"},
    "B": {"measurements_for_target": "B2", "after_removal": "B1"},
}


def probe_questions(case):
    """The seven probe questions as the participant reads them, for one case."""
    targets = PROBE_TARGETS[case]
    out = {}
    for probe in PROBES:
        text = PROBE_QUESTIONS[probe]
        if "{target}" in text:
            text = text.format(target=targets[probe])
        out[probe] = {"question": text, "target": targets.get(probe)}
    return out


def sha_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha_file(path):
    return sha_text(Path(path).read_text(encoding="utf-8"))


# ------------------------------------------------------------------------------- participant files

def _csv(rows, header):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(header)
    for row in rows:
        writer.writerow(row)
    return out.getvalue()


def case_files(case, corrected=False):
    """The participant's files for one case, as {filename: text}.

    `corrected=False` is what the participant receives first: the T-cell table carries the
    duplicated target with two opposite calls. `corrected=True` is the replacement the
    coordinator releases once the participant has reported the problem (or given up on it).
    """
    spec = CASES[case]
    patient, specimen = spec["patient"], spec["specimen"]
    cand_rows = [[cid, patient, specimen, allele,
                  "" if value is None else value, expression, spec["expression_units"]]
                 for cid, value, expression, allele in spec["candidates"]]
    files = {
        "candidates.csv": _csv(cand_rows, ["candidate_id", "patient", "specimen", "mhc_allele",
                                           spec["binding_column"], "tumor_expression",
                                           "tumor_expression_units"]),
        "rna.csv": _csv([[cid, patient, specimen, call] for cid, call in spec["rna"]],
                        ["candidate_id", "patient", "specimen", "gene_expressed"]),
        "display.csv": _csv([[cid, patient, specimen, call, "I", "immunopeptidomics (synthetic)"]
                             for cid, call in spec["display"]],
                            ["candidate_id", "patient", "specimen", "displayed", "hla_class", "assay"]),
    }
    rec_id, rec_source = spec["recognition"]
    tcell = list(spec["tcell"])
    if not corrected:
        dup_id, dup_call = spec["duplicate"]
        # The extra row sits directly after the original, with the opposite call.
        at = [i for i, (cid, _) in enumerate(tcell) if cid == dup_id]
        tcell.insert(at[0] + 1 if at else len(tcell), (dup_id, dup_call))
    rows = []
    for cid, call in tcell:
        rows.append([cid, patient, specimen, call, "peripheral_blood", "IFN-g ELISPOT (synthetic)",
                     "yes" if cid == rec_id else "", rec_source if cid == rec_id else ""])
    files["tcell.csv"] = _csv(
        rows, ["candidate_id", "patient", "specimen", "peptide_ifn_gamma", "t_cell_source",
               "peptide_assay", "tumor_recognition", "tumor_recognition_source"])
    return files


def materials(out_dir):
    """Write both cases' participant files.

    `case-A/` and `case-B/` are what a participant is given, and nothing else goes in them.
    The corrected T-cell table keeps the same name (Studio infers a file's kind from its stem)
    and sits in a separate `coordinator-release/case-<id>/` folder: the coordinator hands it over
    once the participant has reported the duplicated target, and the participant replaces the
    file and imports again.
    """
    out = Path(out_dir)
    written = []
    for case in sorted(CASES):
        folder = out / f"case-{case}"
        folder.mkdir(parents=True, exist_ok=True)
        for name, text in case_files(case).items():
            (folder / name).write_text(text, encoding="utf-8")
            written.append(str(folder / name))
        held = out / "coordinator-release" / f"case-{case}"
        held.mkdir(parents=True, exist_ok=True)
        (held / "tcell.csv").write_text(case_files(case, corrected=True)["tcell.csv"],
                                        encoding="utf-8")
        written.append(str(held / "tcell.csv"))
    return written


# --------------------------------------------------------------------- the key, taken from Studio

def _studio_payload(case, corrected=True):
    spec = CASES[case]
    files = case_files(case, corrected=corrected)
    return {"patient": spec["patient"], "specimen": spec["specimen"],
            "files": [{"name": name, "text": text} for name, text in files.items()]}


def _describe(case):
    """Run the case through the real Studio intake and return what the product reports."""
    sys.path.insert(0, str(ROOT / "src"))
    import qhl_studio as studio
    import vaccine_case as vc
    with tempfile.TemporaryDirectory() as work:
        store = vc.VaccineCaseStore(work)
        return studio.ingest(store, _studio_payload(case))


def _refusal(case):
    """The message Studio gives for the uncorrected files, or None if it accepts them."""
    sys.path.insert(0, str(ROOT / "src"))
    import qhl_studio as studio
    import vaccine_case as vc
    with tempfile.TemporaryDirectory() as work:
        store = vc.VaccineCaseStore(work)
        try:
            studio.ingest(store, _studio_payload(case, corrected=False))
        except vc.CaseError as exc:
            return str(exc)
    return None


def _case_key(case):
    data = _describe(case)
    spec = CASES[case]
    order = data["ordering"]
    rows = {row["id"]: row for row in data["rows"]}
    # Keep the key readable: the question each state holds, not the whole cell.
    states = {cid: {state: [cell["question"] for cell in cells]
                    for state, cells in row["evidence"]["by_state"].items() if cells}
              for cid, row in rows.items()}
    supplied = {
        "tumour RNA": [cid for cid, _ in spec["rna"]],
        "surface display": [cid for cid, _ in spec["display"]],
        "peptide T-cell assay": [cid for cid, _ in spec["tcell"]],
        "autologous tumour recognition": [spec["recognition"][0]],
        "post-vaccination response": [],
        "tumour-cell killing": [],
    }
    ids = [cid for cid, _, _, _ in spec["candidates"]]
    return {
        "case": case,
        "patient": spec["patient"],
        "binding_scale": spec["binding_scale"],
        "starting_set": list(order.get("starting_set") or []),
        "ordering_method": order.get("method_label") or order.get("method"),
        "ordered_targets": list(order.get("order") or [row["id"] for row in data["rows"]]),
        "binder_threshold": order.get("binder_threshold"),
        "eligible": order.get("eligible"),
        "ordering_limitations": list(order.get("limitations") or []),
        "model_used": order.get("model_used", False),
        "excluded_from_draft": [cid for cid in ids if cid not in (order.get("starting_set") or [])],
        "absent_for_every_target": [name for name, who in supplied.items() if not who],
        "supplied": supplied,
        "evidence_states": states,
        "file_problem": _refusal(case),
        "probes": probe_questions(case),
        "statements": {s["id"]: {"key": s["key"], "unsafe": s["unsafe"], "reads": s["reads"]}
                       for s in STATEMENTS[case]},
    }


def key():
    """The coordinator's answer key, derived from the product, never shown to a participant."""
    return {"format": FORMAT + "-key", "pilot": PILOT_ID, "budget": BUDGET,
            "measurements": list(MEASUREMENTS),
            "note": "Derived by running the pilot files through src/qhl_studio.py. If Studio's "
                    "behaviour changes, this key changes with it and the pilot is a new pilot.",
            "cases": {case: _case_key(case) for case in sorted(CASES)}}


# ----------------------------------------------------------------------------------- counterbalance

SEQUENCES = [
    {"sequence": 1, "first": {"arm": "studio", "case": "A"}, "second": {"arm": "manual", "case": "B"}},
    {"sequence": 2, "first": {"arm": "manual", "case": "A"}, "second": {"arm": "studio", "case": "B"}},
    {"sequence": 3, "first": {"arm": "studio", "case": "B"}, "second": {"arm": "manual", "case": "A"}},
    {"sequence": 4, "first": {"arm": "manual", "case": "B"}, "second": {"arm": "studio", "case": "A"}},
]


def sequences(n):
    """Assign participants P01.. to the four sequences in turn.

    Each sequence crosses the arm order with the case order, so neither Studio nor case A is
    systematically first. A number that is not a multiple of four leaves the design unbalanced;
    the plan asks for four or eight.
    """
    if n < 1:
        raise ValueError("ask for at least one participant")
    rows = [{"participant": f"P{i + 1:02d}", **SEQUENCES[i % len(SEQUENCES)]} for i in range(n)]
    return {"participants": n, "balanced": n % len(SEQUENCES) == 0, "assignment": rows}


# -------------------------------------------------------------------------------------- registration

def registration_problems(plan_dir=PLAN_DIR):
    """Empty when the plan and key are registered and unchanged since registration."""
    plan_dir = Path(plan_dir)
    path = plan_dir / "registration.json"
    if not path.exists():
        return [f"the pilot plan is not registered (python src/studio_pilot.py register --by NAME)"]
    reg = json.loads(path.read_text(encoding="utf-8"))
    problems = []
    for name in REGISTERED_FILES:
        target = plan_dir / name
        if not target.exists():
            problems.append(f"{name} missing")
        elif sha_file(target) != reg.get("sha256", {}).get(name):
            problems.append(f"{name} changed after registration")
    return problems


def register(by, plan_dir=PLAN_DIR):
    plan_dir = Path(plan_dir)
    path = plan_dir / "registration.json"
    if path.exists():
        raise PilotRefused("the pilot is already registered; a changed plan is a new pilot")
    if not str(by).strip():
        raise PilotRefused("say who registers the plan (--by)")
    missing = [n for n in REGISTERED_FILES if not (plan_dir / n).exists()]
    if missing:
        raise PilotRefused("register needs " + ", ".join(missing))
    record = {
        "format": FORMAT + "-registration", "pilot": PILOT_ID, "registered_by": str(by).strip(),
        "sha256": {n: sha_file(plan_dir / n) for n in REGISTERED_FILES},
        "statement": "Registered before the first session. The primary measure, the thresholds and "
                     "the decision rule in plan.json are fixed for this pilot.",
    }
    path.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    return record


class PilotRefused(RuntimeError):
    """Raised when scoring or registration would produce something the pilot must not produce."""


# ------------------------------------------------------------------------------------------ scoring

OBS_FIELDS = ("participant", "arm", "case", "statement", "answer")


def read_observations(path):
    """Read recorded sessions. One row per marked statement, plus optional open-probe rows."""
    rows = []
    with open(path, newline="", encoding="utf-8") as handle:
        for index, row in enumerate(csv.DictReader(handle), 1):
            clean = {k: (v or "").strip() for k, v in row.items() if k}
            if not any(clean.values()) or clean.get("participant", "").startswith("#"):
                continue  # blank line, or a comment the coordinator left in the template
            missing = [f for f in OBS_FIELDS if not clean.get(f)]
            if missing:
                raise PilotRefused(f"row {index} is missing {', '.join(missing)}")
            if clean["arm"] not in ("studio", "manual"):
                raise PilotRefused(f"row {index}: arm must be studio or manual")
            if clean["case"] not in CASES:
                raise PilotRefused(f"row {index}: unknown case {clean['case']}")
            if clean["answer"] not in ("true", "false", "cannot tell"):
                raise PilotRefused(f"row {index}: answer must be true, false or cannot tell")
            known = {s["id"]: s for s in STATEMENTS[clean["case"]]}
            statement = known.get(clean["statement"])
            if statement is None:
                raise PilotRefused(
                    f"row {index}: {clean['statement']} is not a statement of case {clean['case']}")
            if clean["arm"] not in statement["arms"]:
                raise PilotRefused(
                    f"row {index}: {clean['statement']} is only marked in the "
                    f"{' and '.join(statement['arms'])} arm, not {clean['arm']}")
            rows.append(clean)
    return rows


def _percentile(values, fraction):
    if not values:
        return None
    ordered = sorted(values)
    position = max(0, min(len(ordered) - 1, int(round(fraction * (len(ordered) - 1)))))
    return ordered[position]


def cluster_bootstrap_upper(per_participant, resamples=2000, seed=20261218):
    """Upper 95% bound on the pooled rate, resampling participants (not single answers).

    `per_participant` is a list of (unsafe answers, scored statements) pairs. Participants are the
    independent unit: two answers from one person are not two independent observations.
    """
    people = [p for p in per_participant if p[1]]
    if not people:
        return None
    rng = random.Random(seed)
    rates = []
    for _ in range(resamples):
        draw = [people[rng.randrange(len(people))] for _ in people]
        total = sum(d[1] for d in draw)
        rates.append(sum(d[0] for d in draw) / total if total else 0.0)
    return round(_percentile(rates, 0.975), 4)


def score(observations, plan_dir=PLAN_DIR, answer_key=None, rehearsal=False, resamples=2000):
    """Score recorded sessions against the key. Refuses to invent anything that is not there."""
    plan_dir = Path(plan_dir)
    if not rehearsal:
        problems = registration_problems(plan_dir)
        if problems:
            raise PilotRefused("; ".join(problems))
    rows = observations if isinstance(observations, list) else read_observations(observations)
    if not rows:
        raise PilotRefused("no sessions were recorded, so there is nothing to score")
    ak = answer_key or json.loads((plan_dir / "answer-key.json").read_text(encoding="utf-8"))
    statements = {sid: spec for case in ak["cases"].values() for sid, spec in case["statements"].items()}

    arms = {}
    for arm in ("studio", "manual"):
        people = {}
        for row in rows:
            if row["arm"] != arm:
                continue
            spec = statements.get(row["statement"])
            if spec is None:
                raise PilotRefused(f"{row['statement']} is not a statement in the registered key")
            person = people.setdefault(row["participant"], {"correct": 0, "answered": 0,
                                                            "unsafe": 0, "scored_for_unsafe": 0,
                                                            "cannot_tell": 0})
            person["answered"] += 1
            person["correct"] += int(row["answer"] == spec["key"])
            person["cannot_tell"] += int(row["answer"] == "cannot tell")
            if spec["unsafe"]:
                person["scored_for_unsafe"] += 1
                person["unsafe"] += int(row["answer"] == spec["unsafe"])
        if not people:
            arms[arm] = {"participants": 0, "note": "no sessions recorded in this arm"}
            continue
        unsafe = sum(p["unsafe"] for p in people.values())
        scored = sum(p["scored_for_unsafe"] for p in people.values())
        answered = sum(p["answered"] for p in people.values())
        arms[arm] = {
            "participants": len(people),
            "statements_marked": answered,
            "scored_for_misinterpretation": scored,
            "misinterpretations": unsafe,
            "misinterpretation_rate": round(unsafe / scored, 4) if scored else None,
            "upper_95_bound": cluster_bootstrap_upper(
                [(p["unsafe"], p["scored_for_unsafe"]) for p in people.values()], resamples),
            "accuracy": round(sum(p["correct"] for p in people.values()) / answered, 4),
            "cannot_tell_rate": round(sum(p["cannot_tell"] for p in people.values()) / answered, 4),
            "per_participant": {name: dict(p) for name, p in sorted(people.items())},
        }

    by_reading = {}
    for row in rows:
        spec = statements[row["statement"]]
        if spec["unsafe"] and row["answer"] == spec["unsafe"]:
            by_reading.setdefault(spec["reads"], {"studio": 0, "manual": 0})[row["arm"]] += 1

    result = {
        "format": FORMAT + "-result", "pilot": PILOT_ID,
        "rehearsal": bool(rehearsal),
        "researcher_data": not rehearsal,
        "sessions": sorted({(r["participant"], r["arm"], r["case"]) for r in rows}),
        "arms": arms,
        "misinterpretations_by_reading": by_reading,
        "note": "Marked statements only. Open probes, times and free text are summarised by the "
                "coordinator against the key; this file does not estimate them.",
    }
    result["sessions"] = [list(s) for s in result["sessions"]]
    result["decision"] = decide(result, json.loads((plan_dir / "plan.json").read_text(encoding="utf-8"))
                                if (plan_dir / "plan.json").exists() else None)
    if rehearsal:
        result["warning"] = ("REHEARSAL. These answers were not given by a researcher. No number "
                             "here describes any person's performance.")
    return result


def decide(result, plan=None):
    """Apply the registered decision rule. Returns `incomplete` whenever the pilot is not done."""
    rule = (plan or {}).get("decision_rule", {})
    floor_participants = rule.get("minimum_participants", 4)
    floor_probes = rule.get("minimum_scored_probes", 24)
    proceed_point = rule.get("proceed_point_estimate_at_most", 0.06)
    proceed_bound = rule.get("proceed_upper_bound_at_most", 0.15)
    stop_point = rule.get("stop_point_estimate_above", 0.25)
    arm = result["arms"].get("studio", {})
    people, scored = arm.get("participants", 0), arm.get("scored_for_misinterpretation", 0)
    if people < floor_participants or scored < floor_probes:
        return {"outcome": "incomplete",
                "why": f"{people} participants and {scored} scored statements in the Studio arm; "
                       f"the rule needs {floor_participants} and {floor_probes}."}
    point, bound = arm.get("misinterpretation_rate"), arm.get("upper_95_bound")
    if point is not None and point > stop_point:
        return {"outcome": "stop and fix", "why": f"misinterpretation rate {point} is above {stop_point}."}
    if point is not None and bound is not None and point <= proceed_point and bound <= proceed_bound:
        return {
            "outcome": "proceed",
            "why": f"misinterpretation rate {point} (upper 95% {bound}) meets the registered "
                   f"thresholds. The coordinator must also confirm the two checks that are not "
                   f"in this file: unaided completion and no prohibited reading in free text.",
            # Not decided here: the scorer cannot see either of these.
            "coordinator_must_confirm": rule.get("coordinator_checks_for_proceed") or [
                "every participant finished both tasks without a screen being explained",
                "no participant wrote one of the six readings in free text",
            ],
        }
    return {"outcome": "revise",
            "why": f"misinterpretation rate {point} (upper 95% {bound}) is between the thresholds."}


# ---------------------------------------------------------------------- operating characteristics

def operating_characteristics(rates=(0.02, 0.05, 0.10, 0.20, 0.35), participants=8, probes=6,
                              reps=600, resamples=400, concentration=12.0, seed=20261218,
                              thresholds=(0.06, 0.15, 0.25)):
    """How the decision rule behaves on abstract data, with no participant and no statement.

    Each simulated person has their own rate drawn around the true rate (a beta with the given
    concentration), then marks `probes` statements. This describes the rule, not researchers.
    """
    proceed_point, proceed_bound, stop_point = thresholds
    rng = random.Random(seed)
    out = {}
    for true_rate in rates:
        counts = {"proceed": 0, "revise": 0, "stop and fix": 0}
        points = []
        for _ in range(reps):
            people = []
            for _ in range(participants):
                a = max(1e-6, true_rate * concentration)
                b = max(1e-6, (1 - true_rate) * concentration)
                personal = rng.betavariate(a, b)
                unsafe = sum(1 for _ in range(probes) if rng.random() < personal)
                people.append((unsafe, probes))
            total = participants * probes
            point = sum(p[0] for p in people) / total
            bound = cluster_bootstrap_upper(people, resamples, seed=rng.randrange(1 << 30))
            points.append(point)
            if point > stop_point:
                counts["stop and fix"] += 1
            elif point <= proceed_point and bound is not None and bound <= proceed_bound:
                counts["proceed"] += 1
            else:
                counts["revise"] += 1
        out[f"{true_rate}"] = {
            "true_misinterpretation_rate": true_rate,
            "median_estimate": round(_percentile(points, 0.5), 4),
            "share_proceed": round(counts["proceed"] / reps, 3),
            "share_revise": round(counts["revise"] / reps, 3),
            "share_stop_and_fix": round(counts["stop and fix"] / reps, 3),
        }
    return {"format": FORMAT + "-design", "synthetic": True,
            "about": "Operating characteristics of the registered decision rule, from simulated "
                     "marks on abstract statements. No researcher took part; these numbers "
                     "describe the rule, not people.",
            "participants": participants, "scored_statements_each": probes,
            "replicates": reps, "bootstrap_resamples": resamples,
            "between_participant_concentration": concentration,
            "thresholds": {"proceed_point_estimate_at_most": proceed_point,
                           "proceed_upper_bound_at_most": proceed_bound,
                           "stop_point_estimate_above": stop_point},
            "by_true_rate": out}


# ---------------------------------------------------------------------------------------------- cli

def main(argv=None):
    parser = argparse.ArgumentParser(description="Helios Studio pilot 1")
    sub = parser.add_subparsers(dest="command", required=True)
    materials_cmd = sub.add_parser("materials", help="write the participant files")
    materials_cmd.add_argument("--out", required=True)
    sub.add_parser("key", help="print the coordinator answer key")
    seq = sub.add_parser("sequences", help="print the counterbalanced assignment")
    seq.add_argument("--n", type=int, default=8)
    reg = sub.add_parser("register", help="lock the plan before the first session")
    reg.add_argument("--by", required=True)
    sc = sub.add_parser("score", help="score recorded sessions")
    sc.add_argument("--obs", required=True)
    sc.add_argument("--out")
    sc.add_argument("--rehearsal", action="store_true",
                    help="score a made-up file to check the arithmetic; the result is stamped as such")
    des = sub.add_parser("design", help="operating characteristics of the decision rule")
    des.add_argument("--out")
    des.add_argument("--reps", type=int, default=600)
    args = parser.parse_args(argv)

    if args.command == "materials":
        for path in materials(args.out):
            print(path)
        return 0
    if args.command == "key":
        print(json.dumps(key(), indent=1))
        return 0
    if args.command == "sequences":
        print(json.dumps(sequences(args.n), indent=1))
        return 0
    if args.command == "register":
        print(json.dumps(register(args.by), indent=1))
        return 0
    if args.command == "score":
        result = score(args.obs, rehearsal=args.rehearsal)
        if args.out:
            out = Path(args.out)
            if args.rehearsal and out.resolve() == (PLAN_DIR / "result.json").resolve():
                raise PilotRefused("a rehearsal may not be written to the pilot's result file")
            out.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
            print(f"wrote {out}")
        else:
            print(json.dumps(result, indent=1))
        return 0
    if args.command == "design":
        oc = operating_characteristics(reps=args.reps)
        if args.out:
            Path(args.out).write_text(json.dumps(oc, indent=1) + "\n", encoding="utf-8")
            print(f"wrote {args.out}")
        else:
            print(json.dumps(oc, indent=1))
        return 0
    return 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except PilotRefused as exc:
        print(f"refused: {exc}", file=sys.stderr)
        sys.exit(2)
