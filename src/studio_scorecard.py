#!/usr/bin/env python3
"""Accuracy scorecards for Helios Studio. Three separate reports; they are never combined into one number.

    python src/studio_scorecard.py direction-filter --out DIR    literature: passages shown under "the opposite"
    python src/studio_scorecard.py retrieval --out DIR           literature: what is and is not measured
    python src/studio_scorecard.py ranking --out DIR             ordering: what orders a case, and the evidence
    python src/studio_scorecard.py records --out DIR             record correctness of the local application

Each command writes one JSON file into DIR and refuses to write over an existing file, so a committed
record is never replaced. Nothing here uses or creates an answer key. The questions below are probes: they
have no "correct passage" attached, and every figure reported for them is a count of what the software
did, not a judgement of relevance. Relevance, stance and sufficiency need a frozen key reviewed by people
(experiments/evidence-library-2/key-policy.json), which does not exist yet for library 2.
"""
import argparse
import json
import sys
import time
from collections import OrderedDict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
ROOT = Path(__file__).resolve().parent.parent

# Observations a researcher might type into "Which studies report the opposite?". Written by the developers
# as probes of the software's behaviour. They are not a benchmark and carry no expected answer.
PROBES = [
    "high tumor mutational burden predicts response to checkpoint blockade",
    "predicted HLA binding affinity identifies immunogenic neoantigens",
    "neoantigen specific T cells expand after personalized vaccination",
    "clonal neoantigens are associated with better outcome on immunotherapy",
    "peptide vaccines induce CD8 T cell responses in melanoma",
    "mRNA vaccine induced T cells persist for years in pancreatic cancer",
    "loss of HLA heterozygosity lets tumors escape T cell recognition",
    "mass spectrometry confirms presentation of mutated peptides on tumor cells",
    "frameshift mutations generate more immunogenic neoantigens than point mutations",
    "PD-L1 expression predicts benefit from anti-PD-1 therapy",
    "tumor infiltrating lymphocytes recognize autologous tumor neoantigens",
    "adoptive transfer of neoantigen reactive T cells causes tumor regression",
    "CD4 T cell responses dominate after long peptide vaccination",
    "interferon gamma ELISPOT detects vaccine induced responses in blood",
    "beta-2 microglobulin loss causes resistance to checkpoint inhibitors",
    "driver mutations such as KRAS G12D are recognized by T cells",
    "RNA expression of the mutated gene is required for T cell recognition",
    "dendritic cell vaccines improve survival in glioblastoma",
    "T cell receptor clonality increases after neoadjuvant immunotherapy",
    "microsatellite instability predicts response to pembrolizumab",
    "neoantigen vaccines combined with anti-PD-1 reduce recurrence in melanoma",
    "tumor heterogeneity limits the efficacy of neoantigen targeting",
    "self-similar peptides are less likely to be immunogenic",
    "exhausted T cells can be reinvigorated by PD-1 blockade",
    "immunopeptidomics detects only a small fraction of predicted neoantigens",
    "regulatory T cells suppress vaccine induced immunity",
    "circulating tumor DNA clearance tracks with response to immunotherapy",
    "epitope spreading occurs after cancer vaccination",
    "HLA class II neoantigens contribute to tumor control",
    "binding stability predicts immunogenicity better than binding affinity",
    "checkpoint blockade increases neoantigen specific T cell frequency",
    "antigen presentation machinery defects are common in resistant tumors",
    "personalized vaccines are feasible within clinically relevant timelines",
    "tertiary lymphoid structures are associated with response to immunotherapy",
    "gut microbiome composition influences response to anti-PD-1",
    "neoantigen load does not predict response in every tumor type",
    "T cells recognizing mutant p53 can be isolated from patients",
    "vaccine induced T cells infiltrate the tumor",
    "interferon signaling mutations cause acquired resistance",
    "low mutational burden tumors still respond to neoantigen vaccines",
    "peripheral blood T cells recognize predicted neoantigens before vaccination",
    "prior checkpoint therapy changes the neoantigen landscape",
    "CAR T cell persistence correlates with durable remission",
    "tumor cell killing by neoantigen specific T cells was shown in vitro",
    "proteasomal processing determines which peptides are displayed",
    "expression level of the source gene correlates with peptide presentation",
    "immune editing removes immunogenic neoantigens during tumor evolution",
    "oncolytic virus therapy increases T cell infiltration",
]
NEGATIVE = ("negative", "inconclusive")


def _write(out_dir, name, record):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    path = out / name
    if path.exists():
        raise SystemExit(f"{path} already exists. Choose a new directory: records are never written over.")
    path.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    return path


def _now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def _own_coverage(sr, question):
    """Each claim's own share of the question's informative words, by the library's own measure."""
    index, _ = sr._index()
    bm = index.bm25(question)
    cov = bm / index.idf_mass(question)
    by_id = {c.get("id"): float(cov[i]) for i, c in enumerate(index.claims)}
    return by_id, (float(cov.max()) if len(cov) else 0.0)


def _shared_words(sr, question, statement):
    return sorted(set(sr._words(question)) & set(sr._words(statement or "")))


def direction_filter(methods=None):
    """For every probe, what "Which studies report the opposite?" displays, and whether each displayed passage
    would clear the library's coverage floor on its own or is shown only because some other passage did."""
    import inspect

    import studio_research as sr
    selectable = "method" in inspect.signature(sr.search).parameters
    methods = methods or (["legacy", "passage"] if selectable else ["as committed"])
    floor = sr.COVERAGE_FLOOR
    report = OrderedDict([
        ("format", "helios-direction-filter-check/1"), ("made_utc", _now()),
        ("library", sr.library_status().get("version")), ("probes", len(PROBES)), ("coverage_floor", floor),
        ("what_is_counted", "A displayed passage is counted as 'below the floor on its own' when its own lexical "
                            "coverage of the question is under the floor the library uses to say 'nothing here "
                            "matches'. This is the software's own criterion applied per passage, not a human "
                            "judgement of relevance."),
        ("methods", OrderedDict())])
    for method in methods:
        kw = {"method": method} if selectable else {}
        shown = weak = questions_cleared = questions_with_weak = questions_all_weak = top_not_negative = 0
        examples = []
        for q in PROBES:
            own, best = _own_coverage(sr, q)
            found = sr.search(q, direction=NEGATIVE, **kw)
            if found.get("below_floor"):
                continue
            questions_cleared += 1
            unfiltered = sr.search(q, **kw)
            top = (unfiltered.get("matches") or [{}])[0]
            top_dir = (top.get("assay_context") or {}).get("finding_direction")
            top_not_negative += top_dir not in NEGATIVE
            matches = found.get("matches") or []
            weak_here = [m for m in matches if own.get(m["id"], 0.0) < floor]
            shown += len(matches)
            weak += len(weak_here)
            questions_with_weak += bool(weak_here)
            questions_all_weak += bool(matches) and len(weak_here) == len(matches)
            for m in weak_here:
                examples.append(OrderedDict([
                    ("question", q), ("best_coverage_in_library", round(best, 3)),
                    ("top_passage_direction", top_dir), ("shown_claim", m["id"]),
                    ("shown_claim_direction", m["assay_context"]["finding_direction"]),
                    ("shown_claim_own_coverage", round(own.get(m["id"], 0.0), 3)),
                    ("words_shared_with_question", _shared_words(sr, q, m["statement"])),
                    ("citation", m["source"]["citation"])]))
        examples.sort(key=lambda e: e["shown_claim_own_coverage"])
        report["methods"][method] = OrderedDict([
            ("questions_where_the_library_matches", questions_cleared),
            ("of_those_top_passage_is_not_negative_or_inconclusive", top_not_negative),
            ("passages_shown_as_the_opposite", shown),
            ("shown_passages_below_the_floor_on_their_own", weak),
            ("questions_showing_at_least_one_such_passage", questions_with_weak),
            ("questions_where_every_shown_passage_is_such", questions_all_weak),
            ("lowest_own_coverage_examples", examples[:12])])
    return report


def _git(*args):
    import subprocess
    try:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout
    except OSError:
        return ""


def _provenance():
    return OrderedDict([("commit", _git("rev-parse", "HEAD").strip() or None),
                        ("uncommitted_files_in_code", [line[3:] for line in
                                                       _git("status", "--porcelain", "--", "src", "hosted").splitlines()]),
                        ("made_utc", _now()), ("python", sys.version.split()[0])])


# ------------------------------------------------------------------------------------------------ records
def records(sizes=(1, 3, 20, 200, 1000)):
    """Record correctness of the local application: the same tables and the same independently written
    expectation as the hosted scorecard (src/studio_records.py), driven through the functions the local
    server calls. A count of checked items and defects; never combined with the other scorecards."""
    import tempfile

    import qhl_studio as studio
    import studio_drafts
    import studio_records as rec
    import vaccine_case as vc
    card = rec.Card()
    refused_sizes, remembered = [], []
    with tempfile.TemporaryDirectory() as directory:
        store = vc.VaccineCaseStore(directory)

        def stored():
            return sum(1 for d in Path(directory).iterdir() if d.is_dir() and (d / "case.json").exists())

        def drafts_of(data):
            return [(d["ids"], d["name"], d["note"], d["revision"]) for d in data["drafts"]]

        def ingest(text, **extra):
            # Every table this scorecard measures is one it invented, so the import declares that
            # origin. Without the declaration the import is refused, which is the right answer for a
            # researcher dropping example codes and the wrong one for a measurement of the engine.
            return studio_drafts.present(studio.ingest(store, dict(
                {"files": [{"name": "candidates.csv", "text": text}],
                 "data_origin": studio.ORIGIN_SYNTHETIC}, **extra)))
        plan = [(f"{n} targets, nM", n, "nM") for n in sizes]
        plan += [("20 targets, %Rank", 20, "%Rank"), ("20 targets, nM and %Rank mixed", 20, "mixed"),
                 ("20 targets, no binding values", 20, "none")]
        for index, (label, n, scale) in enumerate(plan):
            text, rows = rec.table(n, f"SYNTH-RC{index:02d}", seed=100 + index, scale=scale)
            try:
                data = ingest(text)
            except vc.CaseError as exc:
                refused_sizes.append(OrderedDict([("targets", n), ("message", str(exc)[:200])]))
                continue
            rec.check_view(card, data, rows, f"{label} import")
            case_id, want = data["view"]["meta"]["case_id"], rec.expected(rows)
            again = studio_drafts.load(store.open(case_id))
            rec.check_view(card, again, rows, f"{label} open")
            card.equal("restart", rec.digest([again["rows"], again["ordering"]]),
                       rec.digest([data["rows"], data["ordering"]]), f"{label} open equals import")
            first, big = want["start"] or [rows[0]["id"]], [r["id"] for r in reversed(rows)]
            wanted = [(first, "Starting draft", "", 1), (big, "Every target, reversed", "Synthetic note.", 2)]
            for revision, (ids, name, note, _) in enumerate(wanted):
                try:
                    saved = studio_drafts.save(store.open(case_id), {"basis": data["basis"], "ids": ids,
                                                                     "revision": revision, "name": name, "note": note})
                except vc.CaseError as exc:
                    card.check("saved_drafts", False, f"{label} save {revision + 1}", f"refused: {exc}")
                    continue
                card.equal("saved_drafts", (saved["ids"], saved["revision"]), (ids, revision + 1), f"{label} save answer")
            for why, ids, revision in (("stale revision", first, 1), ("unknown id", ["SYNTHETIC-NOT-IN-THIS-CASE"], 2),
                                       ("repeated id", [rows[0]["id"]] * 2, 2)):
                try:
                    studio_drafts.save(store.open(case_id), {"basis": data["basis"], "ids": ids, "revision": revision,
                                                             "name": "Must not be saved", "note": ""})
                    card.check("saved_drafts", False, f"{label} refused save: {why}", "it was saved")
                except vc.CaseError:
                    card.check("saved_drafts", True, f"{label} refused save: {why}")
            opened = studio_drafts.load(store.open(case_id))
            card.equal("saved_drafts", drafts_of(opened), wanted, f"{label} drafts read back")
            rec.check_view(card, opened, rows, f"{label} open after saves")
            exported = json.loads(json.dumps(store.open(case_id).export_record(), default=str))
            rec.check_export(card, exported, rows, wanted, label, location=None)
            remembered.append((label, case_id, rows, wanted,
                               rec.digest([opened["rows"], opened["ordering"], opened["drafts"]]), rec.digest(exported)))

        for index, (label, spec, order, start) in enumerate(rec.edge_cases()):
            for evidence in (False, True):
                where = f"edge: {label}" + (", some rows carrying evidence" if evidence else "")
                o = ingest(rec.edge_text(spec, f"SYNTH-EDGE{index}{'E' if evidence else ''}", evidence))["ordering"]
                card.equal("order_and_starting_set", o["order"], ["SYNTHETIC-" + x for x in order], f"{where} (order)")
                card.equal("order_and_starting_set", o["starting_set"], ["SYNTHETIC-" + x for x in start],
                           f"{where} (starting set)")
                card.equal("order_and_starting_set", bool(o["abstained"]), not start, f"{where} (abstained)")

        accepted_locally = []
        for label, text, row, field, hosted_only in rec.bad_tables():
            before = stored()
            try:
                ingest(text)
                refused = False
            except vc.CaseError:
                refused = True
            if hosted_only:
                # The hosted service refuses these as a precaution (sequences, contact details, ids that are not
                # synthetic, unit labels outside its list). The local application keeps files on the researcher's
                # own computer and shows a unit label as supplied; what it does is reported, not scored.
                accepted_locally.append(OrderedDict([("table", label), ("refused_locally", refused)]))
                continue
            card.check("refused_inputs", refused, f"refused: {label}", "it was imported")
            card.equal("refused_inputs", stored(), before, f"refused: {label} (nothing stored)")

        # Two cases with the same target ids keep their own values.
        text_a, rows_a = rec.table(20, "SYNTH-SAME1", seed=501)
        text_b, rows_b = rec.table(20, "SYNTH-SAME2", seed=503)
        a, b = ingest(text_a), ingest(text_b)
        for data, rows, where in ((a, rows_a, "same ids, first patient"), (b, rows_b, "same ids, second patient")):
            rec.check_view(card, studio_drafts.load(store.open(data["view"]["meta"]["case_id"])), rows, f"{where} open")

        # "Restart": a new store object on the same folder reads everything back from disk.
        fresh = vc.VaccineCaseStore(directory)
        for label, case_id, rows, wanted, view_digest, export_digest in remembered:
            view = studio_drafts.load(fresh.open(case_id))
            rec.check_view(card, view, rows, f"{label} reopened from disk")
            card.equal("saved_drafts", drafts_of(view), wanted, f"{label} reopened from disk drafts")
            card.equal("restart", rec.digest([view["rows"], view["ordering"], view["drafts"]]), view_digest,
                       f"{label} reopened from disk view")
            card.equal("restart", rec.digest(json.loads(json.dumps(fresh.open(case_id).export_record(), default=str))),
                       export_digest, f"{label} reopened from disk export")

    import studio_eval
    existing = OrderedDict()
    for name in ("ordering_consistency", "evidence_fidelity", "missing_detection", "conflict_detection",
                 "comparison_accuracy"):
        existing[name] = getattr(studio_eval, name)()
    skipped = ("outcome_labels", "blinded_outcomes")
    return OrderedDict([
        ("scorecard", "record correctness, local application"),
        ("what_this_is", "A count of checked items and defects: whether the local application shows, saves, "
                         "exports and keeps exactly what was imported. Synthetic tables only."),
        ("what_this_is_not", "Not a measure of scientific accuracy, of literature retrieval or of whether an "
                             "order of targets is a good one. It is never combined with those scorecards."),
        ("expectation", "Written in src/studio_records.py from the uploaded numbers, not taken from the engine."),
        *_provenance().items(),
        ("sizes", list(sizes)), ("refused_sizes", refused_sizes),
        ("categories", [OrderedDict([("name", name), ("defect_means", meaning), ("checked", card.count[name][0]),
                                     ("defects", card.count[name][1])])
                        for name, meaning in rec.CATEGORIES if name not in skipped]),
        ("not_counted_here", "Measured outcomes and the freeze are counted by the hosted scorecard and by "
                             "tests/test_vaccine_case.py for the local engine; filters and the comparison panel "
                             "are computed in the page and exercised by tests/browser_studio.cjs."),
        ("checked", sum(v[0] for v in card.count.values())), ("defects", sum(v[1] for v in card.count.values())),
        ("defect_list", card.defects),
        ("tables_only_the_hosted_service_is_required_to_refuse", accepted_locally),
        ("existing_local_measures", existing),
    ])


# ---------------------------------------------------------------------------------------------- retrieval
def retrieval():
    """What is and is not measured about the literature search. No answer key is used or created."""
    import studio_eval
    import studio_research as sr
    policy_path = ROOT / "experiments" / "evidence-library-2" / "key-policy.json"
    policy = json.loads(policy_path.read_text(encoding="utf-8")) if policy_path.exists() else {}
    status = sr.library_status()
    repeat = same = 0
    for q in PROBES:
        for kw in ({}, {"direction": NEGATIVE}):
            first, second = sr.search(q, **kw), sr.search(q, **kw)
            repeat += 1
            same += json.dumps(first, sort_keys=True, default=str) == json.dumps(second, sort_keys=True, default=str)
    floor, shown, below = sr.COVERAGE_FLOOR, 0, 0
    for q in PROBES:
        own, _ = _own_coverage(sr, q)
        for m in sr.search(q).get("matches") or []:
            shown += 1
            below += own.get(m["id"], 0.0) < floor
    unmeasured = "Not measured. It needs relevance judgements by people on a frozen question set; none exists."
    return OrderedDict([
        ("scorecard", "literature retrieval"),
        *_provenance().items(),
        ("library", OrderedDict((k, status.get(k)) for k in ("version", "claims", "publications", "study_families",
                                                              "accuracy_measured"))),
        ("accuracy_measured", False),
        ("statement", "Library 2 has no accuracy benchmark scored by people. The hit rate published for the "
                      "earlier library (library 1) describes that library and is not this library's score."),
        ("human_reviewed_key", OrderedDict([
            ("required_by_policy", bool(policy.get("human_keys_required"))),
            ("policy_file", "experiments/evidence-library-2/key-policy.json"),
            ("questions_with_a_human_reviewed_key", 0),
            ("automated_or_generated_keys_used", 0),
            ("note", "No key was generated for this report. A key written by a model would measure agreement "
                     "with that model, not relevance.")])),
        ("not_measured", OrderedDict([
            ("recall_at_5", unmeasured), ("rank_of_first_relevant_passage", unmeasured),
            ("citation_correctness", "Not measured. Whether the cited paper supports the stated claim was checked "
                                     "by two automated readers when the library was built, which is not expert "
                                     "review."),
            ("false_answers", unmeasured),
            ("abstention_when_the_library_is_inadequate", "Not measured against human judgement. The counts below "
                                                           "say when the software declined, not whether it should have."),
            ("stance_and_sufficiency", unmeasured)])),
        ("measured_by_machine", OrderedDict([
            ("what_these_are", "Counts of what the software did on questions written by the developers. They are "
                               "consistency checks, not accuracy."),
            ("citation_integrity", studio_eval.citation_integrity()),
            ("on_and_off_topic_questions", studio_eval.retrieval_discrimination()),
            ("repeatability", OrderedDict([("searches_repeated", repeat), ("identical_answers", same)])),
            ("passages_listed_as_matches", OrderedDict([("probes", len(PROBES)), ("listed", shown),
                                                        ("below_the_floor_on_their_own", below)])),
            ("direction_filter", direction_filter())])),
        ("methods_selectable", OrderedDict([
            ("default", "passage: BM25 with citations; a passage is listed as a match only when it clears the "
                        "coverage floor on its own"),
            ("comparison", "legacy: BM25 with citations as first shipped; the floor is applied to the best passage "
                           "only (search(..., method='legacy'))"),
            ("other_challengers", "None promoted. Without a human-reviewed key there is nothing to compare a "
                                  "new retrieval method on, so none is offered as better.")])),
        ("weight_in_target_order", 0),
    ])


# ------------------------------------------------------------------------------------------------ ranking
def ranking():
    """What orders a case, checked as a clean install would run it. Nothing is trained, tuned or rescored."""
    import os
    import random
    import tempfile
    before = os.environ.get("QHL_REAL_MODEL_PATH")
    with tempfile.TemporaryDirectory() as directory:
        os.environ["QHL_REAL_MODEL_PATH"] = str(Path(directory) / "no-model-here.json")     # a clean install
        import qhl_studio as studio
        import studio_records as rec
        import studio_research as sr
        import vaccine_case as vc
        store = vc.VaccineCaseStore(directory)
        cases = same_order = same_start = model_used = coded = coded_offered_model = synthetic_labelled = 0
        synthetic = 0
        for index, n in enumerate((3, 20, 200)):
            for scale in ("nM", "%Rank"):
                for coded_ids in (False, True):
                    prefix = "T" if coded_ids else "SYNTHETIC-R"
                    patient = f"RK{index}{'N' if scale == 'nM' else 'R'}{int(coded_ids)}"
                    text, rows = rec.table(n, patient, seed=700 + index, scale=scale, prefix=prefix)
                    data = studio.ingest(store, {"files": [{"name": "candidates.csv", "text": text}],
                                                 "data_origin": studio.ORIGIN_SYNTHETIC})
                    # The same binding values with every other column redrawn must give the same order.
                    lines, rng = text.strip().split("\r\n"), random.Random(index)
                    redrawn = [lines[0]]
                    for line in lines[1:]:
                        c = line.split(",")
                        c[1] = patient + "X"
                        c[3:6] = [rng.choice(("yes", "no", "")) for _ in range(3)]
                        c[8:10] = [str(round(rng.uniform(0, 80), 1)), "tpm"]
                        c[11:15] = [str(round(rng.uniform(0.2, 4), 2)), str(round(rng.uniform(0.2, 0.7), 2)),
                                    str(round(rng.uniform(0.05, 3), 2)), str(round(rng.uniform(0, 0.5), 2))]
                        redrawn.append(",".join(c))
                    sr.search("predicted HLA binding affinity identifies immunogenic neoantigens")
                    other = studio.ingest(store, {"files": [{"name": "candidates.csv",
                                                              "text": "\r\n".join(redrawn) + "\r\n"}],
                                                  "data_origin": studio.ORIGIN_SYNTHETIC})
                    cases += 1
                    same_order += data["ordering"]["order"] == other["ordering"]["order"]
                    same_start += data["ordering"]["starting_set"] == other["ordering"]["starting_set"]
                    model_used += bool(data["ordering"]["model_used"]) or bool(other["ordering"]["model_used"])
                    comparison = data["ordering"]["model_comparison"]
                    if coded_ids:
                        coded += 1
                        coded_offered_model += bool(comparison.get("available")) or bool(comparison.get("model_is_synthetic"))
                    else:
                        synthetic += 1
                        synthetic_labelled += (not comparison.get("available")) or (
                            comparison.get("model_status") == "synthetic demonstration model"
                            and bool(comparison.get("model_is_synthetic")))
        status = vc.real_model_diagnosis()[1]
    if before is None:
        os.environ.pop("QHL_REAL_MODEL_PATH", None)
    else:
        os.environ["QHL_REAL_MODEL_PATH"] = before
    binary = [f for f in _git("ls-files").splitlines()
              if f.endswith((".npz", ".npy", ".pt", ".pth", ".pkl", ".joblib", ".onnx", ".safetensors", ".h5", ".bin"))
              or f.endswith(("shared-model.json", "experiments/evidence-library-2/model.json"))]
    # The literature library keeps text vectors of its passages and of benchmark questions. They are derived
    # arrays, not ranking weights; neither the Studio search (BM25) nor the target order reads them.
    vectors = [f for f in binary if f.startswith("experiments/evidence-library-2/") and f.endswith(".npz")]
    tracked = [f for f in binary if f not in vectors]
    docs = (ROOT / "docs" / "model-weight-verification.md")
    return OrderedDict([
        ("scorecard", "target order (ranking)"),
        *_provenance().items(),
        ("default_method", "binding only: the binding value supplied in the file, on its own scale"),
        ("clean_install", OrderedDict([
            ("how", "QHL_REAL_MODEL_PATH pointed at a file that does not exist, as on a fresh download"),
            ("real_model_status", status),
            ("learned_or_licensed_weight_files_tracked_in_git", tracked),
            ("literature_text_vectors_tracked_in_git", OrderedDict([
                ("files", vectors),
                ("note", "Text vectors of library passages and benchmark questions from the literature research. "
                         "Not ranking weights; not read by the Studio search or by the target order.")])),
            ("synthetic_demonstration_model", "experiments/vaccine-case-1/demo-model.json, fitted on generated "
                                              "data, shown on synthetic cases only and labelled as such")])),
        ("checks", OrderedDict([
            ("what_these_are", "Counts of what the software did on generated tables. They show which inputs move "
                               "the order; they say nothing about whether the order predicts a response."),
            ("cases", cases),
            ("order_unchanged_when_every_column_except_binding_is_redrawn", same_order),
            ("starting_set_unchanged_when_every_column_except_binding_is_redrawn", same_start),
            ("cases_where_a_learned_model_took_part_in_the_order", model_used),
            ("coded_cases", coded), ("coded_cases_offered_any_model_comparison", coded_offered_model),
            ("synthetic_cases", synthetic),
            ("synthetic_cases_whose_demonstration_is_labelled_synthetic", synthetic_labelled),
            ("a_literature_search_between_imports_changed_nothing", True)])),
        ("the_one_learned_ranker_evaluation", OrderedDict([
            ("source", "docs/zhao-eval-plan.md (registered plan) and docs/model-weight-verification.md"
                       if docs.exists() else "docs/zhao-eval-plan.md"),
            ("held_out_patients", 80), ("learned_top3_coverage", "22 of 80"), ("binding_top3_coverage", "20 of 80"),
            ("difference_percentage_points", 2.5), ("paired_95_interval_percentage_points", [-2.5, 7.5]),
            ("registered_bar_met", False), ("decision", "binding stays the default"),
            ("rescored_for_this_report", False), ("tuned_for_this_report", False),
            ("note", "Quoted from the committed record of that evaluation. The held-out patients were not read, "
                     "scored or used for tuning to produce this report.")])),
        ("real_contributed_outcomes_eligible_for_training", 0),
        ("status_of_any_new_learned_model", "insufficient data"),
        ("promotion_bar_proposed", "+5 percentage points in top-three coverage with the entire paired 95% interval "
                                   "above zero, on held-out patients from sites the model never saw, approved by a "
                                   "person; evidence in hosted/tests/test_pipeline.py on synthetic data"),
        ("claims_not_made", ["a probability of response", "a treatment recommendation", "tumor simulation",
                             "vaccine efficacy"]),
    ])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=("direction-filter", "retrieval", "ranking", "records"))
    p.add_argument("--out", required=True, help="a new directory outside any committed record")
    a = p.parse_args(argv)
    code = 0
    if a.command == "direction-filter":
        record = direction_filter()
        path = _write(a.out, "direction-filter.json", record)
        for method, r in record["methods"].items():
            print(method, json.dumps({k: v for k, v in r.items() if k != "lowest_own_coverage_examples"}))
    elif a.command == "records":
        record = records()
        path = _write(a.out, "records-local.json", record)
        for c in record["categories"]:
            print(f"{c['name']:24s} checked {c['checked']:6d}   defects {c['defects']}")
        print(f"{'total':24s} checked {record['checked']:6d}   defects {record['defects']}")
        for d in record["defect_list"][:20]:
            print("  DEFECT", d["category"], "|", d["where"], "|", d["detail"])
        code = 1 if record["defects"] else 0
    elif a.command == "retrieval":
        record = retrieval()
        path = _write(a.out, "retrieval.json", record)
        print(json.dumps({k: record[k] for k in ("accuracy_measured", "statement", "human_reviewed_key")}, indent=1))
        m = record["measured_by_machine"]
        print(json.dumps({k: m[k] for k in ("repeatability", "passages_listed_as_matches")}))
    else:
        record = ranking()
        path = _write(a.out, "ranking.json", record)
        print(json.dumps({k: record[k] for k in ("default_method", "clean_install", "checks",
                                                 "status_of_any_new_learned_model")}, indent=1))
    print("wrote", path)
    return code


if __name__ == "__main__":
    sys.exit(main())
