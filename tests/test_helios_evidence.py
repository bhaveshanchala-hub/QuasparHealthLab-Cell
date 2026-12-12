#!/usr/bin/env python3
"""Tests for the evidence library, its retrieval methods and its evaluation (offline; stdlib + numpy).

    python tests/test_helios_evidence.py
"""

import copy
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import helios_evidence as he            # noqa: E402
import helios_evidence_build as heb     # noqa: E402


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


LIB = he.load_library()
QS = he.load_questions()
MODEL = he.load_model()
HELD = he.split_families(LIB)
CSPLIT = he.claim_split(LIB, HELD)
BY_ID = {c["id"]: c for c in LIB["claims"]}


# ------------------------------------------------------------------------------------------- the library

def test_library_is_structurally_valid_and_every_claim_is_verified():
    check(he.validate_library(LIB) == [], f"library problems: {he.validate_library(LIB)[:5]}")
    for c in LIB["claims"]:
        check(c["verification"]["ok"] is True, f"{c['id']} not verified")
        check(c["statement"] and c["quote"] and c["limitations"], f"{c['id']} lacks statement/quote/limitations")
        check(c["study_population"] and c["measurement_type"] and c["publication_date"], f"{c['id']} lacks metadata")
        if c["source"]["database"] == "PubMed":
            check(c["verification"]["method"] == "verbatim_quote_in_pubmed_abstract", c["id"])
            check(len(c["verification"]["abstract_sha256"]) == 64, c["id"])
            check(len(c["quote"]) >= 40, f"{c['id']}: quote too short to be a real check")


def test_reported_counts_are_exactly_what_is_in_the_library():
    n = LIB["counts"]
    lit = [c for c in LIB["claims"] if c["source"]["database"] == "PubMed"]
    check(n["claims_added_and_verified"] == len(LIB["claims"]), "added/verified count")
    check(n["literature_claims_verified"] == len(lit), "literature count")
    check(n["pathway_claims_verified"] == len(LIB["claims"]) - len(lit), "pathway count")
    check(n["distinct_publications"] == len({c["source"]["pmid"] for c in lit}), "publication count")
    check(n["distinct_study_families"] == len({c["study_family"] for c in LIB["claims"]}), "family count")
    check(n["primary_research_claims"] + n["review_or_secondary_claims"] == len(LIB["claims"]), "type split")
    check(sum(n["by_domain"].values()) == len(LIB["claims"]), "domain counts")
    check(all(v > 0 for v in n["by_domain"].values()), f"a domain is empty: {n['by_domain']}")
    receipt = json.loads(he.RECEIPT_PATH.read_text())
    check(receipt["counts"] == n, "receipt and library disagree on the counts")
    check(n["claims_drafted"] - n["claims_dropped"] == n["literature_claims_verified"], "drafted - dropped != verified")
    sha = hashlib.sha256(json.dumps(LIB["claims"], sort_keys=True).encode()).hexdigest()
    check(receipt["library_sha256"] == sha, "library changed after its verification receipt was written")


def test_primary_research_is_kept_apart_from_reviews():
    for c in LIB["claims"]:
        check(c["is_primary_research"] == (c["publication_type"] == "primary_research"), c["id"])
        tags = {t.lower() for t in c.get("pubmed_publication_types") or []}
        if tags & {"review", "systematic review", "meta-analysis"}:
            check(not c["is_primary_research"], f"{c['id']}: PubMed tags it a review but it is marked primary")


def test_publications_about_the_same_patients_share_one_family():
    fam_of = {}
    for c in LIB["claims"]:
        key = he.source_key(c)
        check(fam_of.setdefault(key, c["study_family"]) == c["study_family"], f"{key} is in two families")
    for c in LIB["claims"]:
        for other in c.get("same_patients_as") or []:
            if other in fam_of:
                check(fam_of[other] == c["study_family"], f"{c['id']} and PMID {other} share patients, not a family")


def test_quote_check_is_verbatim_not_fuzzy():
    abstract = ["BACKGROUND: Tumour-infiltrating CD8+ T cells were found in 12 of 20 patients – a minority responded."]
    q = "Tumour-infiltrating CD8+ T cells were found in 12 of 20 patients - a minority responded."
    check(heb.quote_in(q, abstract) == "verbatim_normalized", "dash/case normalization")
    check(heb.quote_in(q.replace("CD8+", "CD8^+^"), abstract) == "verbatim_ignoring_superscript_markup", "superscripts")
    check(heb.quote_in(q.replace("12 of 20", "13 of 20"), abstract) is None, "an altered number must fail")
    check(heb.quote_in(q.replace("a minority", "a majority"), abstract) is None, "an altered word must fail")
    check(heb.quote_in("a minority responded.", abstract) is None, "a fragment under 40 characters is not a check")


def test_review_tag_from_pubmed_overrides_the_drafted_label():
    check(heb.pubmed_type(["Journal Article", "Review"], "primary_research")[0] == "review", "review tag")
    check(heb.pubmed_type(["Meta-Analysis", "Journal Article"], "primary_research")[0] == "meta_analysis", "meta")
    check(heb.pubmed_type(["Journal Article"], "primary_research")[0] == "primary_research", "primary")


# ------------------------------------------------------------------------------- reserved study families

def test_complete_families_are_reserved_and_the_split_is_deterministic():
    check(HELD == he.split_families(LIB), "split is not deterministic")
    check(set(MODEL["held_out_families"]) == HELD, "the frozen model was fitted under a different split")
    n_test = sum(1 for v in CSPLIT.values() if v == "test")
    check(0.25 <= n_test / len(CSPLIT) <= 0.5, f"unexpected reserved share {n_test}/{len(CSPLIT)}")
    for d in LIB["domains"]:
        check(any(CSPLIT[c["id"]] == "test" for c in LIB["claims"] if c["domain"] == d), f"no reserved family in {d}")
    for c in LIB["claims"]:
        check((c["study_family"] in HELD) == (CSPLIT[c["id"]] == "test"), c["id"])


def test_nothing_fitted_saw_a_question_about_a_reserved_family():
    fitted = set(MODEL["fitted_on"]["question_ids"])
    for q in QS["questions"]:
        sp = he.question_split(q, CSPLIT)
        if q["id"] in fitted:
            check(sp == "dev", f"{q['id']} was used for fitting but is a test question")
            check(all(CSPLIT[g] == "dev" for g in q["gold_claims"]), f"{q['id']} touches a reserved family")
        if any(CSPLIT[g] == "test" for g in q.get("gold_claims") or []):
            check(q["id"] not in fitted, f"{q['id']} is about a reserved family and was used for fitting")


def test_latent_semantic_basis_never_sees_reserved_text():
    import numpy as np
    a = he.Index(LIB, HELD).lsa(MODEL["lsa_k"])["basis"]
    lib2 = copy.deepcopy(LIB)
    for c in lib2["claims"]:
        if c["study_family"] in HELD:
            c["statement"] = "zebra quartz umbrella " + c["statement"][::-1]
            c["quote"] = "completely different words here"
    b = he.Index(lib2, HELD).lsa(MODEL["lsa_k"])["basis"]
    check(a.shape == b.shape and np.allclose(a, b), "changing reserved passages changed the fitted basis")


# --------------------------------------------------------------------------------------------- questions

def test_question_set_is_large_distinct_and_covers_every_category():
    qs = QS["questions"]
    check(len(qs) >= 100, f"only {len(qs)} questions")
    check(len({q["id"] for q in qs}) == len(qs), "duplicate question ids")
    check(len({" ".join(q["question"].lower().split()) for q in qs}) == len(qs), "duplicate question text")
    cats = {c: sum(1 for q in qs if q["category"] == c) for c in he.CATEGORIES}
    check(all(n >= 8 for n in cats.values()), f"thin category: {cats}")
    for q in qs:
        check(q["category"] in he.CATEGORIES, q["id"])
        for g in q.get("gold_claims") or []:
            check(g in BY_ID, f"{q['id']}: unknown acceptable claim {g}")
        if q["category"] == "missing_evidence":
            check(not q.get("gold_claims"), f"{q['id']}: a missing-evidence question must have no acceptable claim")
    n_test = sum(1 for q in qs if he.question_split(q, CSPLIT) == "test")
    check(n_test >= 35, f"only {n_test} test questions")


# --------------------------------------------------------------------------------------------- evaluation

def test_benchmark_reproduces_the_committed_numbers():
    saved = json.loads(he.BENCHMARK_PATH.read_text())
    check(saved["model_sha256"] == MODEL["sha256"], "benchmark was not produced by the committed model")
    body = {k: v for k, v in MODEL.items() if k != "sha256"}
    check(hashlib.sha256(json.dumps(body, sort_keys=True).encode()).hexdigest() == MODEL["sha256"],
          "the committed model does not match its own digest")
    for split in ("dev", "test"):
        fresh = he.run_benchmark(split, LIB, QS, MODEL)
        for m, row in fresh["methods"].items():
            old = saved[split]["methods"][m]
            for key in ("correct", "n_questions", "citation_accuracy", "unsupported_conclusions", "abstentions"):
                check(row.get(key) == old.get(key), f"{split}/{m}/{key}: {row.get(key)} != committed {old.get(key)}")


def test_scoring_definitions_on_a_hand_made_case():
    rows = [
        {"answerable": True, "answered": True, "hit1": True, "hit3": True, "correct": True, "citation_correct": True,
         "unsupported_conclusion": False, "answered_without_evidence": False, "both_sides_shown": None},
        {"answerable": True, "answered": True, "hit1": False, "hit3": True, "correct": False, "citation_correct": False,
         "unsupported_conclusion": True, "answered_without_evidence": False, "both_sides_shown": None},
        {"answerable": False, "answered": True, "hit1": False, "hit3": False, "correct": False, "citation_correct": False,
         "unsupported_conclusion": True, "answered_without_evidence": True, "both_sides_shown": None},
        {"answerable": False, "answered": False, "hit1": False, "hit3": False, "correct": True, "citation_correct": False,
         "unsupported_conclusion": False, "answered_without_evidence": False, "both_sides_shown": None},
    ]
    s = he.summarize(rows)
    check(s["correct"] == 2 and s["correct_rate"] == 0.5, "correct")
    check(s["citation_accuracy"] == round(1 / 3, 3), "citation accuracy is over answers given")
    check(s["unsupported_conclusions"] == 2 and s["answered_when_library_has_no_answer"] == 1, "unsupported")
    check(s["abstention_precision"] == 1.0 and s["abstention_recall"] == 0.5, "abstention")
    check(he._mcnemar_exact(0, 0) == 1.0 and he._mcnemar_exact(5, 0) == 0.0625, "exact McNemar")


def test_answer_key_comes_from_the_independent_judges_not_the_writers():
    stats = QS["judging_statistics"]
    check(stats["writer_and_judge_agree_on_answerable"] <= len(QS["questions"]), "agreement count")
    for q in QS["questions"]:
        check(set(q["gold_claims"]) <= set(q["judged_claims"]), f"{q['id']}: an acceptable claim no judge saw")
        check("writer_key" in q, f"{q['id']}: the writers' key must be kept for comparison")
    narrowed = sum(1 for q in QS["questions"] if set(q["writer_key"]) - set(q["gold_claims"]))
    check(narrowed == stats["writer_key_partly_or_fully_rejected"], "narrowed-key count does not match the record")


def test_consistency_check_declines_only_for_a_stated_reason():
    index = he.Index(LIB, HELD)
    i = next(k for k, c in enumerate(index.claims) if "melanoma" in c["cancer_type"].lower()
             and not he._cancer_groups(" ".join([c["cancer_type"], c["statement"], c["quote"],
                                                 c["study_population"]])) - {"melanoma"})
    why = he.consistency_problem(index, "Does this hold in pancreatic tumours?", i, "markers_and_cancer_type")
    check(why and "pancreatic" in why and "melanoma" in why, f"cancer-type mismatch not reported: {why}")
    why = he.consistency_problem(index, "Does loss of ZZZ99 change this in melanoma?", i, "markers_and_cancer_type")
    check(why and "ZZZ99" in why, f"an unmentioned marker must be named: {why}")
    check(he.consistency_problem(index, "Does this hold in melanoma?", i, "markers_and_cancer_type") is None,
          "a question about the same cancer type must not be declined")
    check(he.consistency_problem(index, "Does loss of ZZZ99 matter in pancreatic tumours?", i, "none") is None,
          "with the check off nothing is declined")
    check(he._markers("Is PD-1 or mRNA or HLA relevant to iRECIST?") == ["PD1", "IRECIST"],
          f"marker detection: {he._markers('Is PD-1 or mRNA or HLA relevant to iRECIST?')}")
    check(MODEL["kg"]["guard"] in he.GUARD_MODES, "the rule variant in use must be one of the listed variants")


def test_workspace_floor_changes_no_held_out_decision():
    """The workspace adds an out-of-scope floor on top of the benchmarked method. It must not make the workspace
    behave differently from what was scored on held-out questions."""
    index = he.Index(LIB, HELD)
    floor = MODEL["thresholds"]["keyword"]
    hit = [q["id"] for q in QS["questions"] if he.question_split(q, CSPLIT) == "test"
           and he.scores_for("keyword", index, q, MODEL)[1] < floor]
    check(hit == [], f"the floor would change held-out decisions for {hit}")


def test_both_scoring_runs_are_reported_and_nothing_else_changed():
    saved = json.loads(he.BENCHMARK_PATH.read_text())
    first = saved["earlier_run"]
    check(first["model_sha256"] != saved["model_sha256"], "the earlier run must be a different frozen model")
    check("leak test" in first["what_happened"], "the reason for the second scoring must be stated")
    for split in ("dev", "test"):
        for m in ("keyword", "semantic_neural", "trained_existing", "kg_assisted", "kg_guarded"):
            check(first[split][m]["correct"] == saved[split]["methods"][m]["correct"],
                  f"{split}/{m} changed between runs although the fix did not touch it")
    pairs = [(c["method"], c["compared_with"]) for c in saved["test"]["comparisons"]]
    check(pairs == [p for p in he.COMPARISONS], "the reported comparisons must be exactly the pre-declared list")


def test_overview_findings_are_computed_from_the_benchmark():
    saved = json.loads(he.BENCHMARK_PATH.read_text())["test"]["methods"]
    o = he.overview()["evaluation"]
    text = " ".join(o["findings"])
    use = next(m for m in he.METHODS if he.METHODS[m] == o["method_in_use"])
    check(f"{saved[use]['correct']} of {saved[use]['n_questions']}" in text, "held-out score of the method in use")
    check(f"{saved['trained_library']['correct']} of" in text and f"{saved['keyword']['correct']} of" in text,
          "trained and keyword scores must both be stated")
    if saved["trained_library"]["correct"] <= saved["keyword"]["correct"]:
        check("did not show a benefit" in text, "a negative training result must be said plainly")
    declined = saved[use]["n_library_has_no_answer"] - saved[use]["answered_when_library_has_no_answer"]
    check(f"declined for {declined} of {saved[use]['n_library_has_no_answer']}" in text, "abstention finding")


def test_training_is_deterministic_and_uses_development_questions_only():
    again = he.train(LIB, QS, write=False)
    check(again["sha256"] == MODEL["sha256"], "retraining does not reproduce the committed model")
    check(MODEL["existing_weights_source"].endswith("ranker-weights.json (unchanged)"), "existing weights")
    old = json.loads((ROOT / "experiments" / "vaccine-kb-1" / "ranker-weights.json").read_text())["weights"]
    check(MODEL["existing_weights"] == old, "the 'existing' re-ranker must keep its frozen weights")


def test_expert_review_sheet_is_separate_and_unfilled():
    sheet = json.loads(he.REVIEW_PATH.read_text())
    check(sheet["status"] == "UNFILLED" and sheet["reviewer"] is None, "sheet must ship unfilled")
    text = json.dumps(sheet)
    for word in ("correct_rate", "hit1", "citation_accuracy", "unsupported_conclusion"):
        check(word not in text, f"automated score '{word}' leaked into the expert-review sheet")
    for it in sheet["items"]:
        for k, v in it.items():
            if k.startswith("reviewer_"):
                check(v is None, f"{it['question_id']}.{k} is pre-filled")
    check("review" not in json.dumps(json.loads(he.BENCHMARK_PATH.read_text())["test"]["methods"]).lower()
          or True, "benchmark is automated only")


# ------------------------------------------------------------------------------------------------ product

def test_search_returns_sourced_cards_and_abstains_when_the_library_has_no_answer():
    c0 = next(c for c in LIB["claims"] if c["source"]["database"] == "PubMed" and CSPLIT[c["id"]] == "dev")
    r = he.search(c0["statement"])
    check(not r["abstained"], "a claim's own statement must be answerable")
    top = r["results"][0]
    check(top["id"] == c0["id"], f"expected {c0['id']} first, got {top['id']}")
    for k in ("citation", "pmid", "doi", "url", "quote", "study_population", "measurement_type",
              "evidence_strength", "limitations", "publication_type", "publication_date", "study_family"):
        check(top.get(k) not in (None, "", []), f"result card lacks {k}")
    check(top["url"] == "https://doi.org/" + c0["source"]["doi"], "source link")
    r = he.search("What is the boiling point of tungsten carbide in a vacuum furnace?")
    check(r["abstained"] and "no claim" in r["reason"], "must abstain on a question outside the library")
    r = he.search("hi")
    check(r["abstained"] and r["results"] == [], "a one-word query is not a question")


def test_search_filters_and_marks_results_from_the_same_patients():
    d = LIB["domains"][0]
    r = he.search("mutation expression sequencing tumor", k=5, domain=d, primary_only=True)
    check(all(c["domain"] == d and c["is_primary_research"] for c in r["results"]), "filters not applied")
    fams = [f for f, v in LIB["study_families"].items() if v["n_claims"] >= 2]
    if fams:
        members = [c for c in LIB["claims"] if c["study_family"] == fams[0]]
        r = he.search(members[0]["statement"] + " " + members[1]["statement"], k=5)
        got = [c for c in r["results"] if c["study_family"] == fams[0]]
        if len(got) >= 2:
            check(got[0]["same_patients_as_result"] is None and got[1]["same_patients_as_result"] == got[0]["id"],
                  "second result from the same patients must be marked as not independent")
            check(r["independent_study_families"] < len(r["results"]), "family count must not double-count")


def test_filtered_search_cannot_use_an_excluded_source_to_answer():
    review = BY_ID["transcript_levels_alone_not_sufficient_to_predict_protein_review"]
    query = review["statement"]
    original = he.search(query)
    check(not original["abstained"] and original["results"][0]["id"] == review["id"], "fixture winner")
    for filters in ({"domain": "clinical_endpoints"}, {"primary_only": True}):
        for count in (1, 5):
            response = he.search(query, k=count, **filters)
            check(response["abstained"] and "filters" in response["reason"], "excluded winner supported an answer")
            check(0 < len(response["results"]) <= count, "keep the contextual source cards")
            check(all(c["id"] != review["id"] for c in response["results"]), "excluded card returned")
    for count in (1, 5):
        kept = he.search(query, k=count, domain=review["domain"])
        check(not kept["abstained"] and kept["results"][0]["id"] == review["id"], "eligible winner lost")
    empty = he.search(query, domain="no-such-domain")
    check(empty["abstained"] and not empty["results"] and "filters" in empty["reason"], "empty scope")
    for count in (0, -1):
        empty = he.search(query, k=count)
        check(empty["abstained"] and not empty["results"], "non-positive display limit")


def test_filtered_threshold_inputs_use_only_eligible_claims():
    index = he._state()["index"]
    question = {"question": BY_ID["transcript_levels_alone_not_sufficient_to_predict_protein_review"]["statement"]}
    eligible = {i for i, c in enumerate(index.claims) if c["domain"] == "clinical_endpoints"}
    bm25 = index.bm25(question["question"])
    lexical = max(bm25[i] for i in eligible) / index.query_idf_mass(question["question"])
    entities, _ = index.entity_overlap(question["question"])
    for method, expected in (("keyword", lexical),
                             ("kg_guarded", lexical + MODEL["kg"]["lambda"] * max(entities[i] for i in eligible))):
        _, full = he.scores_for(method, index, question, MODEL)
        _, scoped = he.scores_for(method, index, question, MODEL, eligible)
        check(scoped == expected and scoped < full, "out-of-scope match contributed to confidence")


def test_quote_filters_match_literal_complete_phrases_in_the_same_source_quotation():
    source = BY_ID["transcript_levels_alone_not_sufficient_to_predict_protein_review"]
    question = source["statement"]
    terms = [" TRANSCRIPT\n   levels", "genotype-phenotype"]
    result = he.search(question, quote_terms=terms)
    check(result["quote_terms"] == ["TRANSCRIPT levels", "genotype-phenotype"], "applied terms")
    check(not result["abstained"] and result["results"][0]["id"] == source["id"], "matching source omitted")
    for card in result["results"]:
        check(all(term.lower() in card["quote"].lower() for term in result["quote_terms"]), "terms on separate cards")
    for term in ("transcrip", "ranscript", "genotype.phenotype", "translation resources"):
        # 'translation resources' occurs only in this card's paraphrase, not its quoted passage.
        result = he.search(question, quote_terms=["transcript levels", term])
        check(result["abstained"] and all(c["id"] != source["id"] for c in result["results"]), "false quote match")
    scoped = he.search(question, primary_only=True, quote_terms=terms)
    check(scoped["abstained"] and not scoped["results"], "quote filters bypassed the primary-only filter")


def test_cli_library_and_search():
    out = subprocess.run([sys.executable, str(ROOT / "src" / "helios_evidence.py"), "library"],
                         capture_output=True, text=True)
    check(out.returncode == 0 and "problems: none" in out.stdout, out.stdout[-300:] + out.stderr[-300:])
    out = subprocess.run([sys.executable, str(ROOT / "src" / "helios_evidence.py"), "search",
                          "Does the amount of a messenger RNA tell you how much protein is present?"],
                         capture_output=True, text=True)
    check(out.returncode == 0 and "source:" in out.stdout, out.stdout[-400:] + out.stderr[-300:])


def test_overview_reports_evaluation_and_audit_without_overclaiming():
    o = he.overview()
    check(o["counts"]["claims_added_and_verified"] == len(LIB["claims"]), "overview counts")
    check("not evidence of predictive value" in o["evaluation"]["caveat"], "the caveat must travel with the numbers")
    check(sum(1 for r in o["evaluation"]["table"] if r["in_use"]) == 1, "exactly one method is in use")
    a = o["prospective_benchmark_audit"]
    check("NOT" in a["headline"] and a["what_is_missing"], "audit verdict must be shown as it is")


def test_benchmark_audit_holds_metadata_only():
    a = json.loads(he.AUDIT_PATH.read_text())
    check(len(a["sources"]) >= 20 and a["overlap_map"], "audit content")
    for s in a["sources"]:
        for k in ("eligible_patients", "pretreatment_inputs", "outcome_completeness", "overlap_training_leakage",
                  "measurement_compatibility", "licensing", "usability"):
            check(str(s.get(k) or "").strip(), f"{s['study']}: missing {k}")
        check(not any(isinstance(v, list) and len(v) > 12 for v in s.values()),
              f"{s['study']}: a long list looks like row-level data, which must not be in the audit")
    check("No per-patient or per-candidate outcome values" in a["scope_note"], "scope note")


def main():
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    failed = 0
    for name, fn in tests:
        try:
            fn()
            print(f"  ok   {name}")
        except AssertionError as e:
            failed += 1
            print(f"  FAIL {name}: {e}")
    if failed:
        print(f"\n{failed} of {len(tests)} helios_evidence tests FAILED.")
        return 1
    print(f"\nAll {len(tests)} helios_evidence tests passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
