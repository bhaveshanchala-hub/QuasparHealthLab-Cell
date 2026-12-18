"""Offline checks on evidence library 2 and the evidence-2 methods. NumPy only; no network, no encoder needed."""
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import helios_context as hc  # noqa: E402
import helios_evidence2 as he2  # noqa: E402

LIB = json.loads(he2.LIBRARY_PATH.read_text())
CLAIMS = LIB["claims"]


def test_library_shape_and_sources():
    assert len(CLAIMS) >= 1000, len(CLAIMS)
    ids = [c["id"] for c in CLAIMS]
    assert len(ids) == len(set(ids))
    for c in CLAIMS:
        assert "abstract" not in c, c["id"]                     # full abstracts never committed
        assert c["statement"] and c["quote"] and c["limitations"], c["id"]
        assert c["study_population"], c["id"]
        assert c["verification"]["ok"] is True, c["id"]
        src = c["source"]
        if src["database"] == "PubMed":
            assert src["pmid"] and src["pmid"].isdigit(), c["id"]
            assert c["verification"]["method"] == "verbatim_quote_in_pubmed_abstract"
            assert c["verification"]["europe_pmc"]["found"] is True
        else:
            assert src["database"] == "Reactome" and src["reactome_id"].startswith("R-HSA-"), c["id"]
        assert c["split"] in ("dev", "test"), c["id"]


def test_every_context_validates():
    for c in CLAIMS:
        assert hc.validate(c["context"]) == [], (c["id"], hc.validate(c["context"]))


def test_whole_families_and_publications_stay_on_one_side():
    fam_split = defaultdict(set)
    pmid_split = defaultdict(set)
    for c in CLAIMS:
        fam_split[c["study_family"]].add(c["split"])
        if c["source"]["pmid"]:
            pmid_split[c["source"]["pmid"]].add(c["split"])
    assert all(len(s) == 1 for s in fam_split.values())
    assert all(len(s) == 1 for s in pmid_split.values())
    test = [c for c in CLAIMS if c["split"] == "test"]
    assert len(test) >= 300
    # library-1 claims and curated pathway entries were used in earlier development: never in the fresh test
    assert not [c for c in test if c["origin"] == "library-1" or c["source"]["database"] == "Reactome"]


def test_negative_and_contradictory_findings_preserved():
    neg = [c for c in CLAIMS if c["context"]["finding_direction"] in ("negative", "inconclusive", "null")]
    assert len(neg) >= 50, len(neg)
    assert sum(1 for c in CLAIMS if c["contradictory_findings"]) >= 50


def test_model_system_outcomes_are_not_clinical():
    for c in CLAIMS:
        ctx = c["context"]
        if ctx["evidence_system"] in hc.MODEL_SYSTEMS:
            assert "clinical_outcome" not in ctx["measurement_classes"], c["id"]


def test_embeddings_match_library():
    np = he2._np()
    if not he2.EMBED_PATH.exists():
        return
    z = np.load(he2.EMBED_PATH, allow_pickle=False)
    assert list(z["ids"]) == [c["id"] for c in CLAIMS]
    assert z["vectors"].shape == (len(CLAIMS), 384)
    assert str(z["library_sha256"]) == he2.sha(CLAIMS)


def test_fit_logistic_separates():
    np = he2._np()
    rng = np.random.default_rng(0)
    X = rng.normal(size=(400, 3))
    y = (X[:, 0] - 0.5 * X[:, 1] > 0).astype(float)
    m = he2.fit_logistic(X, y)
    p = he2.predict_logistic(m, X)
    assert ((p > 0.5) == (y > 0.5)).mean() > 0.95


def test_wilson_interval():
    lo, hi = he2._wilson(50, 100)
    assert 0.39 < lo < 0.41 and 0.59 < hi < 0.61
    assert he2._wilson(0, 0) == [None, None]


def test_decision_scoring_rules():
    q_ins = {"key": {"verdict": "insufficient", "supports": [], "contradicts": []}}
    q_sup = {"key": {"verdict": "supported", "supports": ["a"], "contradicts": ["b"]}}
    assert he2.correct_decision(q_ins, {"decline": True, "cited": []})
    assert not he2.correct_decision(q_ins, {"decline": False, "cited": ["x"]})
    assert he2.correct_decision(q_sup, {"decline": False, "cited": ["b"]})
    assert not he2.correct_decision(q_sup, {"decline": False, "cited": ["x"]})
    assert not he2.correct_decision(q_sup, {"decline": True, "cited": []})


# ---- Part 7: model-free structured literature retrieval -----------------------------------------

_PHENOM_KEYS = {k for k, _ in he2.RESPONSE_PHENOMENA}


def test_response_phenomena_tags_are_from_the_fixed_vocabulary_and_grounded():
    # Every tag a claim gets must be one of the five registered phenomena, never an invented label.
    for c in CLAIMS:
        for k in he2.response_phenomena(c):
            assert k in _PHENOM_KEYS, (c["id"], k)
    # A baseline immune-recognition claim is tagged pre-existing, not post-vaccination.
    base = {"statement": "Pre-existing CD8 T cells recognised the neoantigen at baseline.",
            "quote": "spontaneous pre-existing recognition was detected before any vaccination",
            "context": {"measurement_classes": ["immune_cell_function"], "timing": "baseline"}}
    tags = he2.response_phenomena(base)
    assert "pre_existing_recognition" in tags and "post_vaccination_reactivity" not in tags, tags
    # A longitudinal immune claim that reports expansion is post-vaccination + amplified.
    post = {"statement": "Vaccine-induced responses expanded after immunisation.",
            "quote": "responses were boosted and expanded after vaccination",
            "context": {"measurement_classes": ["immune_cell_function"], "timing": "longitudinal"}}
    tags = he2.response_phenomena(post)
    assert "post_vaccination_reactivity" in tags and "amplified" in tags, tags
    # A pure survival claim with no immune assay is a clinical outcome and nothing immune.
    surv = {"statement": "Higher burden was associated with overall survival.",
            "quote": "overall survival differed between groups", "context": {"measurement_classes": ["clinical_outcome"]}}
    tags = he2.response_phenomena(surv)
    assert tags == ["clinical_outcome"], tags


def test_n_patients_is_parsed_or_none_never_fabricated():
    assert he2._n_patients({"study_population": "melanoma cohort, n=42 treated"}) == 42
    assert he2._n_patients({"study_population": "12 patients with NSCLC"}) == 12
    assert he2._n_patients({"study_population": "a panel of cell lines"}) is None
    assert he2._n_patients({"study_population": ""}) is None
    assert he2._n_patients({}) is None
    # On the real library the parse is always an int or None, never a float or a guess.
    for c in CLAIMS:
        n = he2._n_patients(c)
        assert n is None or (isinstance(n, int) and n > 0), (c["id"], n)


def test_sample_counts_are_not_reported_as_patient_counts():
    # A sample/specimen count is never attributed to patients ('patient' as an adjective before a specimen noun).
    sc = he2._study_counts({"study_population": "About 150,000 patient tumor samples with bulk RNA sequencing data"})
    assert sc["patients"] is None, sc
    assert sc["samples"] == 150000, sc
    # A genuine patient count still parses, and sits in 'patients' not 'samples'.
    sc2 = he2._study_counts({"study_population": "68 patients with advanced melanoma, sampled before and after therapy"})
    assert sc2["patients"] == 68 and sc2["samples"] is None, sc2
    # Specimens and cell lines are their own kinds.
    assert he2._study_counts({"study_population": "775 tumour specimens"})["specimens"] == 775
    assert he2._study_counts({"study_population": "a panel of 24 cell lines"})["cell_lines"] == 24


def test_pmid_42981429_150k_is_samples_not_patients():
    # Regression: the 150,000-genomics-sample study must not present 150,000 as a patient count.
    hits = [c for c in CLAIMS if c["source"].get("pmid") == "42981429"]
    assert hits, "PMID 42981429 claim missing from the library"
    for c in hits:
        assert he2._n_patients(c) != 150000, c["id"]
        s = he2._science_fields(c)
        assert s["n_patients"] != 150000
        # The sample count is still reported, under 'samples'.
        assert s["study_counts"].get("samples") == 150000 or "sample" in (c.get("study_population") or "").lower()


def test_pmid_29033130_nivolumab_not_tagged_vaccine_recognition():
    # Regression: a nivolumab mutation/neoantigen-load study (immune_cell_profile only, no recognition assay,
    # not a vaccine) must NOT carry vaccine-specific recognition/reactivity labels.
    hits = [c for c in CLAIMS if c["source"].get("pmid") == "29033130"
            and c["id"] == "nivolumab_melanoma_neoantigen_load_response"]
    assert hits, "nivolumab neoantigen-load claim missing"
    tags = he2.response_phenomena(hits[0])
    assert "pre_existing_recognition" not in tags and "post_vaccination_reactivity" not in tags, tags


def test_vaccine_labels_require_a_recognition_assay():
    # immune_cell_profile alone (bulk abundance) never licenses a recognition/reactivity label, even with
    # 'baseline' / longitudinal timing; a functional recognition assay does.
    profile_only = {"statement": "Immune infiltrate shifted during therapy from baseline.",
                    "quote": "the immune-cell profile changed on treatment compared with baseline",
                    "context": {"measurement_classes": ["immune_cell_profile"], "timing": "longitudinal"}}
    assert he2.response_phenomena(profile_only) == []
    # A non-vaccine recognition study at baseline is pre-existing but never post-vaccination.
    recog = {"statement": "Pre-existing recognition was present at baseline.",
             "quote": "pre-existing T-cell recognition was detected at baseline",
             "context": {"measurement_classes": ["immune_cell_function"], "timing": "baseline"}}
    t = he2.response_phenomena(recog)
    assert "pre_existing_recognition" in t and "post_vaccination_reactivity" not in t, t


def test_science_fields_present_and_quote_is_verbatim():
    for c in CLAIMS:
        s = he2._science_fields(c)
        assert set(s) == {"cancer_type", "study_population", "n_patients", "study_counts", "endpoint_or_assay",
                          "quantitative_finding", "limitations", "response_phenomena"}, c["id"]
        # The quantitative finding is the committed verbatim quote, not a paraphrase the code made up.
        assert s["quantitative_finding"] == c["quote"], c["id"]
        assert s["limitations"] == c["limitations"], c["id"]
        assert s["endpoint_or_assay"], c["id"]
        for p in s["response_phenomena"]:
            assert p["key"] in _PHENOM_KEYS and p["label"], (c["id"], p)


def test_cohort_overlap_flags_shared_cohorts_not_disjoint_ones():
    index = he2.state()["index"]
    # Collect claims whose cohort_keys include TCGA, from at least two distinct publications.
    tcga = []
    pubs = set()
    for c in CLAIMS:
        if "TCGA" in (c.get("cohort_keys") or []):
            pub = c["source"].get("pmid") or c["source"].get("doi") or c["source"].get("citation")
            tcga.append(c)
            pubs.add(pub)
        if len(pubs) >= 2 and len(tcga) >= 2:
            break
    assert len(pubs) >= 2, "fixture needs TCGA claims from >1 publication"
    cards = [{"id": c["id"]} for c in tcga]
    flagged = he2.cohort_overlap(cards, index)
    keys = {g["cohort"] for g in flagged}
    assert "TCGA" in keys, keys
    tcga_group = next(g for g in flagged if g["cohort"] == "TCGA")
    assert tcga_group["n_publications"] >= 2 and tcga_group["caution"]
    # A single publication's claims never produce an overlap flag (can't double-count one study against itself).
    one = CLAIMS[0]
    assert he2.cohort_overlap([{"id": one["id"]}], index) == []


def test_ranking_separation_keeps_literature_out_of_the_numerical_ranking():
    sep = he2._ranking_separation()
    assert sep["literature_in_ranking"] is False
    assert "NOT a feature" in sep["statement"] and sep["development_result"]


def test_retrieve_is_model_free_and_structured():
    # retrieve() must not need the trained decision model; it works in a clean checkout.
    r = he2.retrieve("neoantigen T-cell recognition in melanoma before vaccination", specimen="tumor_tissue", k=6)
    assert r["ranking_separation"]["literature_in_ranking"] is False
    assert "no_verdict_note" in r and "research_use_only" in r
    assert len(r["applicable_evidence"]) <= 6 and len(r["related_other_context"]) <= 4
    cards = r["applicable_evidence"] + r["related_other_context"]
    assert cards, "expected at least one retrieved card"
    for card in cards:
        # No supported/contradicted verdict is attached — this is retrieval + display only.
        assert "verdict" not in card and "supports" not in card, card.get("id")
        s = card["science"]
        assert set(s) >= {"cancer_type", "study_population", "n_patients", "endpoint_or_assay",
                          "quantitative_finding", "limitations", "response_phenomena"}, card.get("id")
        # Each card is sourced: a PMID, a DOI, or a citation.
        assert card.get("pmid") or card.get("doi") or card.get("citation"), card.get("id")
    assert r["response_phenomena_key"] and all(p["key"] in _PHENOM_KEYS for p in r["response_phenomena_key"])


def test_retrieve_rejects_unknown_specimen():
    try:
        he2.retrieve("anything", specimen="not_a_specimen")
    except ValueError as e:
        assert "specimen" in str(e)
    else:
        raise AssertionError("expected ValueError for unknown specimen")


def test_extraction_quality_audit_is_reproducible_and_clean():
    import helios_literature_audit as hla
    r1 = hla.audit_claims(CLAIMS, evidence_mod=he2)
    r2 = hla.audit_claims(CLAIMS, evidence_mod=he2)
    assert r1 == r2, "audit must be deterministic"
    # The whole point of the fix: no vaccine-specific response label is ever asserted without a recognition assay.
    assert r1["summary"]["response_labels_still_asserted_without_recognition_assay"] == 0
    # Both named defects are surfaced by the audit.
    assert any(x["pmid"] == "42981429" for x in r1["findings"]["number_is_samples_not_patients"])
    assert any(x["pmid"] == "29033130" for x in r1["findings"]["profile_only_no_response_label"])
    # It is explicitly NOT the human accuracy review.
    assert "NOT an accuracy judgement" in r1["about"]


def test_committed_audit_artifact_matches_a_fresh_run():
    import helios_literature_audit as hla
    if not hla.DEFAULT_OUT.exists():
        return
    committed = json.loads(hla.DEFAULT_OUT.read_text())
    fresh = hla.audit_claims(CLAIMS, evidence_mod=he2)
    assert committed["summary"] == fresh["summary"], "committed audit is stale — re-run helios_literature_audit --write"


if __name__ == "__main__":
    n = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            n += 1
    print(f"All {n} helios_evidence2 tests passed.")
