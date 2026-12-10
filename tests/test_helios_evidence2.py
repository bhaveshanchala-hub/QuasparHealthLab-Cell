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


if __name__ == "__main__":
    n = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            n += 1
    print(f"All {n} helios_evidence2 tests passed.")
