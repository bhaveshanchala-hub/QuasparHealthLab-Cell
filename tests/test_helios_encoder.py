#!/usr/bin/env python3
"""Tests for the optional local sentence encoder (helios_encoder) and the post-hoc record of evidence library 1.

Run: python tests/test_helios_encoder.py

The encoder is optional. Tests that need the model files are skipped, and say so, when it is not installed;
the tests of what happens WITHOUT it always run.
"""
import json
import os
import socket
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np                    # noqa: E402
import helios_encoder as enc          # noqa: E402
import helios_evidence as he          # noqa: E402

INSTALLED = enc.status()["installed"]
SKIPPED = []


def needs_encoder(fn):
    def wrapper():
        if not INSTALLED:
            SKIPPED.append(fn.__name__)
            return
        fn()
    wrapper.__name__ = fn.__name__
    return wrapper


# ------------------------------------------------------------------------------------------- always run

def test_posthoc_rule_reproduces_exactly_from_saved_records():
    """41 -> 49 of 63 on the held-out questions of library 1, from the saved per-question records alone."""
    r = he.posthoc_combined_abstention(write=False)
    t, d = r["splits"]["test"], r["splits"]["dev"]
    assert (t["kg_guarded_correct"], t["combined_correct"], t["n_questions"]) == (41, 49, 63)
    assert len(t["questions_gained"]) == 8 and t["questions_lost"] == []
    assert (d["kg_guarded_correct"], d["combined_correct"]) == (51, 51)      # no gain on the tuning questions
    assert len(d["questions_gained"]) == 2 and len(d["questions_lost"]) == 2
    # every gained held-out question is one the library cannot answer: the rule only adds refusals
    answerable = {q["id"]: q["answerable"] for q in t["per_question"]}
    assert not any(answerable[q] for q in t["questions_gained"])
    saved = json.loads(he.POSTHOC_PATH.read_text())
    assert saved == json.loads(json.dumps(r)), "posthoc-combined-abstention.json is stale"


def test_posthoc_rule_is_recorded_as_a_hypothesis_and_is_not_in_use():
    r = json.loads(he.POSTHOC_PATH.read_text())
    assert r["status"] == "post-hoc hypothesis; not promoted"
    assert "do not validate" in r["why_it_is_not_evidence"]
    model = he.load_model()
    bench = json.loads(he.BENCHMARK_PATH.read_text())
    assert he.product_method(model, bench) == "kg_guarded"          # library 1 keeps the method it registered
    assert "combined" not in " ".join(he.METHODS)


def test_missing_encoder_is_reported_not_fatal():
    st = enc.status("/nonexistent/helios-encoder")
    assert st["installed"] is False and "helios_encoder.py fetch" in st["reason"]
    assert enc.get("/nonexistent/helios-encoder") is None
    try:
        enc.Encoder("/nonexistent/helios-encoder")
    except FileNotFoundError as e:
        assert "not installed" in str(e)
    else:
        raise AssertionError("constructing the encoder without model files must fail clearly")
    # Without the encoder the search still works and uses a method that does not need it.
    env = dict(os.environ, HELIOS_ENCODER_DIR="/nonexistent/helios-encoder")
    r = subprocess.run([sys.executable, str(ROOT / "src" / "helios_evidence.py"), "search", "--json",
                        "Does loss of B2M stop HLA class I presentation?"], capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stderr[-400:]
    out = json.loads(r.stdout)
    assert out["results"] and out["method"] != "semantic_neural"


def test_neural_method_without_encoder_is_unavailable_for_new_text():
    lib = he.load_library()
    index = he.Index(lib, embeddings=he.load_embeddings())
    saved_dir = os.environ.get("HELIOS_ENCODER_DIR")
    os.environ["HELIOS_ENCODER_DIR"] = "/nonexistent/helios-encoder"
    try:
        assert index.neural_scores(None, "a question nobody saved a vector for") is None
        qid = sorted(index.embeddings["questions"])[0]
        assert index.neural_scores(qid, "ignored: a saved vector exists") is not None   # saved vectors still work
    finally:
        if saved_dir is None:
            del os.environ["HELIOS_ENCODER_DIR"]
        else:
            os.environ["HELIOS_ENCODER_DIR"] = saved_dir


def test_tokenizer_basics_need_no_model():
    assert enc.basic_tokens("Naïve CD8+ T-cells (β2m−/−)") == ["naive", "cd8", "+", "t", "-", "cells", "(", "β2m−", "/", "−", ")"]
    assert enc.basic_tokens("") == []


# ------------------------------------------------------------------------------- need the model files

@needs_encoder
def test_files_match_the_pinned_release():
    st = enc.status(verify=True)
    assert st["installed"], st["reason"]


@needs_encoder
def test_fresh_vectors_equal_the_saved_vectors():
    e = enc.get()
    saved = he.load_embeddings()
    qs = {q["id"]: q["question"] for q in he.load_questions()["questions"]}
    ids = sorted(saved["questions"])
    fresh = e.encode([qs[i] for i in ids])
    old = np.array([saved["questions"][i] for i in ids], dtype=np.float32)
    assert fresh.shape == old.shape == (len(ids), enc.DIM)
    assert float(np.abs(fresh - old).max()) < 2e-4            # saved vectors are rounded to four decimals
    assert np.allclose(np.linalg.norm(fresh, axis=1), 1.0, atol=1e-5)


@needs_encoder
def test_unseen_free_text_can_be_encoded_and_searched():
    e = enc.get()
    a, b, c = e.encode(["Tumours that lose beta-2-microglobulin stop showing peptides on HLA class I.",
                        "Does B2M loss abolish class I antigen presentation?",
                        "The stock market closed higher on Tuesday."])
    assert float(a @ b) > float(a @ c) + 0.2
    lib = he.load_library()
    index = he.Index(lib, embeddings=he.load_embeddings())
    s = index.neural_scores(None, "Does B2M loss abolish class I antigen presentation?")
    assert s is not None and len(s) == index.N
    top = index.claims[max(range(index.N), key=lambda i: s[i])]
    assert "B2M" in json.dumps(top) or "microglobulin" in json.dumps(top).lower()
    # The same text gives the same answer whether its vector was saved or computed now.
    q = he.load_questions()["questions"][0]
    model = he.load_model()
    cached = he.answer("semantic_neural", index, q, model)
    fresh = he.answer("semantic_neural", index, {"question": q["question"]}, model)
    assert cached["ranked"] == fresh["ranked"] and cached["abstain"] == fresh["abstain"]


@needs_encoder
def test_encoder_runs_with_the_network_cut_off():
    """Offline operation: every attempt to open a network connection fails, and encoding still works."""
    real = socket.socket.connect

    def refuse(self, *a, **k):
        raise OSError("network is cut off for this test")

    socket.socket.connect = refuse
    try:
        fresh = enc.Encoder(enc.encoder_dir())          # a new instance: loads from disk only
        v = fresh.encode(["Is tumour mutational burden measured the same way by panels and exomes?"])
    finally:
        socket.socket.connect = real
    assert v.shape == (1, enc.DIM)


@needs_encoder
def test_batching_and_order_do_not_change_vectors():
    e = enc.get()
    texts = ["short", "a much longer sentence about interferon gamma signalling in tumour cells and JAK1 loss",
             "medium length text about T cells", ""]
    one = np.vstack([e.encode([t])[0] for t in texts])
    many = e.encode(texts, batch=3)
    assert float(np.abs(one - many).max()) < 1e-5


def main():
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    failed = []
    for t in tests:
        print(f"- {t.__name__}")
        try:
            t()
        except Exception as e:          # report every failure, then exit non-zero
            failed.append(t.__name__)
            print(f"  FAIL: {type(e).__name__}: {e}")
    if SKIPPED and os.environ.get("HELIOS_REQUIRE_ENCODER") == "1":
        print("\nHELIOS_REQUIRE_ENCODER=1 but the encoder is not installed: " + enc.status()["reason"])
        return 1
    if SKIPPED:
        print(f"\nSKIPPED {len(SKIPPED)} tests that need the optional encoder (not installed): {', '.join(SKIPPED)}")
    if failed:
        print(f"\n{len(failed)} of {len(tests)} encoder tests FAILED: {', '.join(failed)}")
        return 1
    print(f"\nAll {len(tests) - len(SKIPPED)} encoder tests passed" + (f" ({len(SKIPPED)} skipped)." if SKIPPED else "."))
    return 0


if __name__ == "__main__":
    sys.exit(main())
