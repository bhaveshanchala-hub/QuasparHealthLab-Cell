#!/usr/bin/env python3
"""Reproducible measurement of what Helios Studio actually does.

    python src/studio_eval.py run                     # prints the result and writes the JSON record
    python src/studio_eval.py run --out PATH

Every number here is produced by machine, on committed example cases and on the committed evidence
library. None of it involves a human researcher, and none of it is a claim about clinical benefit.

What is measured, and why each one is answerable without a participant:

  ordering_consistency      The table a researcher reads is the order the scientific engine computes,
                            over generated cases covering nM, %Rank, mixed scales, missing values and
                            ties. Ground truth: vaccine_benchmark, called independently.
  evidence_fidelity         Every measurement Studio shows for a candidate is the one in the case record,
                            with nothing invented, dropped or re-stated. Ground truth: the case record.
  missing_detection         Measurements deliberately removed from a case are reported as not measured.
  conflict_detection        Contradicting duplicate measurements are reported as conflicting, never
                            silently resolved to one value.
  comparison_accuracy       The gained/lost/coverage figures after an edit equal a recount done here.
  citation_integrity        Retrieved passages carry an identifier and a verified citation.
  retrieval_discrimination  On-topic questions return passages; off-topic questions are declined.
  system_latency            Machine time only: how long the steps take. NOT researcher time.

Deliberately NOT measured here: time a researcher takes, accuracy a researcher achieves, preference,
or any improvement over a manual workflow. Those need people. The protocol for that sits unrun in
experiments/evidence-review-pilot-1/ and pilot/; this file never substitutes for it.
"""
import argparse
import json
import statistics
import sys
import tempfile
import time
from collections import OrderedDict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "experiments" / "studio-usability-1" / "result.json"
FORMAT = "qhl-studio-usability/1"

ON_TOPIC = [
    "HLA class I immunopeptidomics identified mutated peptides on tumour cells",
    "interferon gamma ELISPOT response to vaccine peptides in peripheral blood",
    "single cell RNA sequencing of the tumour microenvironment in melanoma",
    "neoantigen specific CD8 T cells expand after vaccination",
    "tumour mutational burden predicts checkpoint inhibitor response",
    "loss of heterozygosity at the HLA locus in tumours",
    "mRNA vaccine encoding patient specific neoantigens",
    "regulatory T cells suppress antitumour immunity",
    "clonal neoantigens are better targets than subclonal ones",
    "peptide binding affinity predicted by netMHCpan",
]
OFF_TOPIC = [
    "What is the boiling point of toluene at standard pressure?",
    "Who won the 1998 world cup final and what was the score?",
    "How do I change a bicycle tyre inner tube?",
    "What is the orbital period of Jupiter in earth years?",
    "Recipe for sourdough bread with rye flour",
    "Which compiler flags enable link time optimisation?",
    "What is the average rainfall in Lisbon in October?",
    "How does a diesel engine turbocharger work?",
    "best route from Paris to Lyon by train",
    "how to tune a classical guitar",
]

# Generated ranking cases: (name, candidate rows). Each row is (id, nM, %Rank).
RANKING_CASES = [
    ("nanomolar", [("A1", 240, None), ("A2", 7.4, None), ("A3", 900, None), ("A4", 61, None)]),
    ("percentile", [("B1", None, 0.2), ("B2", None, 8.0), ("B3", None, 1.1)]),
    ("ties", [("C1", 100, None), ("C2", 100, None), ("C3", 100, None), ("C4", 50, None)]),
    ("some-missing", [("D1", 310, None), ("D2", None, None), ("D3", 12, None)]),
    ("none-eligible", [("E1", 900, None), ("E2", 1500, None)]),
    ("all-missing", [("F1", None, None), ("F2", None, None)]),
    ("mixed-scales", [("G1", 240, None), ("G2", None, 1.1)]),
    ("single", [("H1", 44, None)]),
]


def _rows_csv(rows, patient="EVAL1"):
    head = "candidate_id,patient,specimen,predicted_binding_nm,predicted_binding_rank"
    body = [f"{cid},{patient},S1,{'' if nm is None else nm},{'' if rk is None else rk}"
            for cid, nm, rk in rows]
    return "\n".join([head] + body)


def _case_from_csv(store, text, case_id, extra=None, patient="EVAL1"):
    import qhl_studio
    files = [{"name": "candidates.csv", "text": text}]
    if extra:
        files.append(extra)
    return qhl_studio.ingest(store, {"files": files, "patient": patient, "specimen": "S1",
                                     "title": case_id})


def ordering_consistency():
    """Studio's table order, recomputed from the engine, must match the engine on every shape of input."""
    import qhl_studio
    import vaccine_case as vc
    vb = vc._vb()
    store = vc.VaccineCaseStore(tempfile.mkdtemp())
    checks, failures = [], []
    for n, (name, rows) in enumerate(RANKING_CASES):
        who = f"EVAL{n:02d}"
        data = _case_from_csv(store, _rows_csv(rows, who), name, patient=who)
        shown = [r["id"] for r in data["rows"]]
        order = data["ordering"]
        case = store.open(data["view"]["meta"]["case_id"])
        patient = data["view"]["meta"]["patient"]
        feats, _ = vc.candidate_feature_rows(case.candidates_with_pretreatment(), patient)
        raw = vb.binding_scores(feats)
        score = {r["candidate"]: raw[(str(patient), r["candidate"])] for r in feats}
        # independent recomputation: sort by engine score, stable on file order
        pairs = sorted(range(len(feats)), key=lambda i: (-score[feats[i]["candidate"]], i))
        want = [feats[i]["candidate"] for i in pairs]
        picked, _abst = vb.ranked_pick(feats, score, budget=vc.BUDGET)
        picked = [p["candidate"] if isinstance(p, dict) else p for p in picked]
        if name == "mixed-scales":
            # nM and %Rank are different quantities with different binder thresholds. vaccine_benchmark's
            # raw score function would happily sort them together; Studio and the case engine must refuse.
            # The expectation here is the refusal, not the raw sort.
            want, picked = [cid for cid, _, _ in rows], []
        ok_order = shown == want
        ok_start = list(order["starting_set"]) == list(picked)
        checks.append(OrderedDict([("case", name), ("order_matches_engine", ok_order),
                                   ("starting_set_matches_engine", ok_start),
                                   ("method", order["method"]), ("abstained", order["abstained"])]))
        if not ok_order:
            failures.append(f"{name}: Studio showed {shown}, the engine ranks {want}")
        if not ok_start:
            failures.append(f"{name}: Studio starts {order['starting_set']}, the engine picks {list(picked)}")
    passed = sum(1 for c in checks if c["order_matches_engine"] and c["starting_set_matches_engine"])
    return OrderedDict([("cases", len(checks)), ("passed", passed), ("failures", failures),
                        ("detail", checks)])


def _cells(record, labels):
    return {k: record[k] for k in labels if isinstance(record.get(k), dict) and "state" in record[k]}


def evidence_fidelity():
    """Every state, call, assay and source Studio shows must be the one in the case record."""
    import qhl_studio
    import studio_research as sr
    import vaccine_case as vc
    store = vc.VaccineCaseStore(tempfile.mkdtemp())
    cases = [("synthetic demo", store.open_synthetic_demo())]
    for ex in vc.published_examples():
        cases.append((ex["key"], store.open_published(ex["key"])))
    total = mismatched = 0
    invented = []
    for name, case in cases:
        data = qhl_studio.describe(case)
        labels = sr.question_labels(data["view"]["matrix"])
        source = {c["candidate_id"]: c for c in data["view"]["matrix"]["candidates"]}
        for row in data["rows"]:
            truth = _cells(source[row["id"]], labels)
            shown = {i["key"]: i for group in row["evidence"]["by_state"].values() for i in group}
            for key, cell in truth.items():
                total += 1
                got = shown.get(key)
                if got is None:
                    mismatched += 1
                    invented.append(f"{name}/{row['id']}/{key}: dropped")
                    continue
                for field in ("state", "call", "result", "assay", "specimen", "time_point"):
                    if got.get(field) != cell.get(field):
                        mismatched += 1
                        invented.append(f"{name}/{row['id']}/{key}: {field} changed")
                        break
            for key in shown:
                if key not in truth:
                    invented.append(f"{name}/{row['id']}/{key}: not in the case record")
    return OrderedDict([("cases", len(cases)), ("measurements_checked", total),
                        ("mismatched", mismatched), ("problems", invented[:20]),
                        ("accuracy", round(1 - mismatched / total, 4) if total else None)])


def missing_detection():
    """Measurements removed from a case must be listed as not measured, for exactly those candidates."""
    import qhl_studio
    import studio_research as sr
    import vaccine_case as vc
    store = vc.VaccineCaseStore(tempfile.mkdtemp())
    rows = [("M1", 120, None), ("M2", 300, None), ("M3", 480, None)]
    calls = {"patient": "EVALM", "specimen": "S1", "source": {"citation": "Local assay"},
             "candidates": [{"candidate_id": "M1", "gene_expressed": "yes"},
                            {"candidate_id": "M2", "gene_expressed": "yes"}]}
    data = _case_from_csv(store, _rows_csv(rows, "EVALM"), "missing", patient="EVALM",
                          extra={"name": "rna.json", "text": json.dumps(calls)})
    answer = sr.gaps(data["view"])
    per = {c["candidate_id"]: [m["question"] for m in c["missing"]] for c in answer["candidates"]}
    expected_missing_rna = {"M3"}
    got_missing_rna = {cid for cid, qs in per.items() if any("xpressed in this tumour" in q for q in qs)}
    checks = OrderedDict([
        ("candidates", len(per)),
        ("rna_supplied_for", sorted(set(per) - got_missing_rna)),
        ("rna_reported_missing_for", sorted(got_missing_rna)),
        ("correct", got_missing_rna == expected_missing_rna),
        ("every_candidate_reports_the_absent_display_assay",
         all(any("isplayed" in q for q in qs) for qs in per.values())),
        ("never_called_negative", all("negative" not in (q or "").lower() for qs in per.values() for q in qs)),
    ])
    return checks


def conflict_detection():
    """Two contradicting measurements of the same thing must surface as a conflict."""
    import qhl_studio
    import vaccine_case as vc
    store = vc.VaccineCaseStore(tempfile.mkdtemp())
    rows = [("K1", 120, None)]
    clash = {"patient": "EVALK", "specimen": "S1", "source": {"citation": "Two reports"},
             "candidates": [{"candidate_id": "K1", "gene_expressed": "yes"},
                            {"candidate_id": "K1", "gene_expressed": "no"}]}
    try:
        data = _case_from_csv(store, _rows_csv(rows, "EVALK"), "conflict", patient="EVALK",
                              extra={"name": "rna.json", "text": json.dumps(clash)})
    except Exception as exc:                 # a refused import is also a correct, non-silent outcome
        return OrderedDict([("outcome", "import refused"), ("detail", str(exc)[:200]),
                            ("silently_resolved", False)])
    mx = data["view"]["matrix"]
    cell = mx["candidates"][0].get("expressed") or {}
    reported = bool(mx.get("conflicts")) or cell.get("state") == "conflicting" or bool(mx.get("rejected_records"))
    return OrderedDict([("outcome", "imported"), ("state", cell.get("state")),
                        ("case_conflicts", len(mx.get("conflicts") or [])),
                        ("rejected_records", len(mx.get("rejected_records") or [])),
                        ("reported_not_resolved", reported),
                        ("silently_resolved", not reported)])


def comparison_accuracy():
    """The evidence comparison after an edit must equal an independent recount."""
    import qhl_studio
    import vaccine_case as vc
    store = vc.VaccineCaseStore(tempfile.mkdtemp())
    rows = [("P1", 120, None), ("P2", 300, None), ("P3", 480, None), ("P4", 50, None)]
    calls = {"patient": "EVALP", "specimen": "S1", "source": {"citation": "Local assay"},
             "candidates": [{"candidate_id": "P1", "gene_expressed": "yes"},
                            {"candidate_id": "P2", "gene_expressed": "no"},
                            {"candidate_id": "P4", "gene_expressed": "yes"}]}
    data = _case_from_csv(store, _rows_csv(rows, "EVALP"), "compare", patient="EVALP",
                          extra={"name": "rna.json", "text": json.dumps(calls)})
    cells = {c["candidate_id"]: c for c in data["view"]["matrix"]["candidates"]}

    def positives(ids, key="expressed"):
        return sum(1 for i in ids if (cells[i].get(key) or {}).get("state") == "measured"
                   and (cells[i].get(key) or {}).get("call") == "positive")

    def resolved(ids, key="expressed"):
        return sum(1 for i in ids if (cells[i].get(key) or {}).get("state") == "measured"
                   and (cells[i].get(key) or {}).get("call") in ("positive", "negative"))

    base = list(data["ordering"]["starting_set"])
    edits = [("remove last", base[:-1]), ("add P3", base + ["P3"]), ("reorder", list(reversed(base)))]
    checks = []
    for name, after in edits:
        checks.append(OrderedDict([
            ("edit", name),
            ("added", sorted(set(after) - set(base))),
            ("removed", sorted(set(base) - set(after))),
            ("positive_before", positives(base)), ("positive_after", positives(after)),
            ("resolved_before", resolved(base)), ("resolved_after", resolved(after)),
            ("coverage_before", f"{resolved(base)} / {len(base)}"),
            ("coverage_after", f"{resolved(after)} / {len(after)}"),
            ("order_only", sorted(after) == sorted(base) and after != base),
        ]))
    return OrderedDict([("baseline", base), ("edits", checks),
                        ("note", "Counts are coverage of measurements. Nothing here estimates an immune "
                                 "response or tumour outcome.")])


def citation_integrity():
    """Retrieved passages must carry an identifier and the library's own verification."""
    import studio_research as sr
    seen, with_id, verified, primary, families = 0, 0, 0, 0, set()
    for q in ON_TOPIC:
        for m in sr.search(q)["matches"]:
            seen += 1
            src = m["source"]
            if src["doi"] or src["pmid"] or src["database"]:
                with_id += 1
            if m["verified"]:
                verified += 1
            if m["is_primary_research"]:
                primary += 1
            families.add(m["study_family"])
    return OrderedDict([("passages", seen), ("with_identifier", with_id), ("verified", verified),
                        ("primary_research", primary), ("distinct_study_families", len(families)),
                        ("identifier_rate", round(with_id / seen, 4) if seen else None),
                        ("verified_rate", round(verified / seen, 4) if seen else None)])


def retrieval_discrimination():
    """On-topic questions return passages; off-topic questions are declined instead of answered."""
    import studio_research as sr
    on = [sr.search(q) for q in ON_TOPIC]
    off = [sr.search(q) for q in OFF_TOPIC]
    on_cov = [r["question_coverage"] for r in on]
    off_cov = [r["question_coverage"] for r in off]
    answered_on = sum(1 for r in on if not r["below_floor"])
    declined_off = sum(1 for r in off if r["below_floor"])
    return OrderedDict([
        ("on_topic", len(on)), ("answered_on_topic", answered_on),
        ("off_topic", len(off)), ("declined_off_topic", declined_off),
        ("coverage_floor", sr.COVERAGE_FLOOR),
        ("on_topic_coverage", OrderedDict([("min", min(on_cov)), ("median", statistics.median(on_cov)),
                                           ("max", max(on_cov))])),
        ("off_topic_coverage", OrderedDict([("min", min(off_cov)), ("median", statistics.median(off_cov)),
                                            ("max", max(off_cov))])),
        ("separated", min(on_cov) > max(off_cov)),
        ("held_out_benchmark", "Retrieval quality has not been measured for the library searched here "
                               "(library 2 has no benchmark scored by people). It was measured once for "
                               "the earlier library, on experiments/evidence-library-1/benchmark.json: "
                               "lexical search ranked a correct passage first for 95.2% of the 42 "
                               "answerable questions, while the automatic verdict built on it was correct "
                               "for 63.5% and never abstained. That figure is the earlier library's, not "
                               "this one's. Studio therefore shows passages and does not answer."),
    ])


def system_latency():
    """Machine time for each step. This is not, and must never be reported as, researcher time."""
    import qhl_studio
    import studio_research as sr
    import vaccine_case as vc
    store = vc.VaccineCaseStore(tempfile.mkdtemp())
    text = _rows_csv([(f"L{i}", 50 + 37 * i, None) for i in range(20)], "EVALL")
    t0 = time.perf_counter()
    data = _case_from_csv(store, text, "latency", patient="EVALL")
    t_import = time.perf_counter() - t0
    case = store.open(data["view"]["meta"]["case_id"])
    t0 = time.perf_counter()
    qhl_studio.describe(case)
    t_describe = time.perf_counter() - t0
    t0 = time.perf_counter()
    sr.warm()
    t_warm = time.perf_counter() - t0
    t0 = time.perf_counter()
    sr.search(ON_TOPIC[0])
    t_first = time.perf_counter() - t0
    times = []
    for q in ON_TOPIC[1:6]:
        t0 = time.perf_counter()
        sr.search(q)
        times.append(time.perf_counter() - t0)
    return OrderedDict([
        ("import_20_candidates_s", round(t_import, 3)),
        ("reopen_and_order_s", round(t_describe, 3)),
        ("library_index_build_s", round(t_warm, 2)),
        ("first_search_after_build_s", round(t_first, 3)),
        ("median_search_s", round(statistics.median(times), 3)),
        ("note", "Machine time on one CPU container. The index build runs in a background thread at "
                 "server start, so a researcher does not wait for it. No human timing is recorded here."),
    ])


def run():
    import studio_research as sr
    result = OrderedDict([
        ("format", FORMAT),
        ("made_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
        ("python", sys.version.split()[0]),
        ("system_latency", system_latency()),          # first: the index build must be measured cold
        ("library", sr.library_status()),
        ("ordering_consistency", ordering_consistency()),
        ("evidence_fidelity", evidence_fidelity()),
        ("missing_detection", missing_detection()),
        ("conflict_detection", conflict_detection()),
        ("comparison_accuracy", comparison_accuracy()),
        ("citation_integrity", citation_integrity()),
        ("retrieval_discrimination", retrieval_discrimination()),
        ("human_evaluation", OrderedDict([
            ("run", False),
            ("participants", 0),
            ("statement", "No researcher has used this build. Time to review a case, accuracy a researcher "
                          "achieves, missing-evidence and conflict detection by a reader, and any "
                          "improvement over a manual workflow are all unmeasured. The protocols exist "
                          "unrun in experiments/evidence-review-pilot-1/ and pilot/; the protocol for "
                          "THIS block is experiments/studio-pilot-1/ with its materials in "
                          "docs/pilot/studio/, written, tested and registered to nobody."),
        ])),
    ])
    return result


def command_run(args):
    result = run()
    out = Path(args.out) if args.out else OUT
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=1))
    print(f"\nwrote {out}")
    oc = result["ordering_consistency"]
    return 0 if oc["passed"] == oc["cases"] and not result["evidence_fidelity"]["mismatched"] else 1


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    run_cmd = sub.add_parser("run", help="measure and write the record")
    run_cmd.add_argument("--out", default=None)
    run_cmd.set_defaults(func=command_run)
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
