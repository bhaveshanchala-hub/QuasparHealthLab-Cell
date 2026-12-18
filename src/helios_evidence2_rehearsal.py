"""Synthetic end-to-end rehearsal of the evidence-library-2 evaluation pipeline.

SYNTHETIC: the library, the questions and the answer keys are generated here (made-up genes such as SYNG07
in made-up cohorts). Keys are derived from the synthetic writers' intended answers, which a real evaluation
must never do. The numbers this produces measure nothing about biology or about the methods; they only
show that every stage runs, in order, and that every gate refuses what it should.

The rehearsal runs the real pipeline code (src/helios_evidence2.py and src/helios_evidence2_integrity.py)
with every path redirected to a temporary folder, so nothing in experiments/ or .data-cache/ is read as
benchmark data or written:

  questions -> development pools -> incomplete keys refused -> keys -> automated keys refused under the
  human-only policy -> freeze -> second freeze refused -> ingest -> train
  -> family-grouped cross-validation -> pre-registration -> reserved-test pools (refused before it)
  -> test keys -> freeze -> ingest -> score once -> rescore reproduces -> altered weights refused
  -> edited test key refused

    python src/helios_evidence2_rehearsal.py            # prints the receipt
    python src/helios_evidence2_rehearsal.py --write    # also writes experiments/evidence-library-2/rehearsal-receipt.json
"""
import argparse
import contextlib
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import helios_evidence2 as he2  # noqa: E402
import helios_evidence2_integrity as hi  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RECEIPT = ROOT / "experiments" / "evidence-library-2" / "rehearsal-receipt.json"
CANCERS = ["melanoma", "lung", "breast", "colorectal", "kidney", "bladder"]
DRUGS = ["synthomab", "fictinib", "placebozumab", "imaginostat"]
N_DEV, N_TEST, LEGACY_N = 36, 24, 4
COUNTS = {"dev_written": 24, "dev_legacy": LEGACY_N, "test_written": 16}


def _claim(split, k):
    gene = f"SYNG{k:02d}" if split == "dev" else f"SYNT{k:02d}"
    cancer, drug = CANCERS[k % len(CANCERS)], DRUGS[k % len(DRUGS)]
    negative = k % 5 == 4
    verb = "was not different between" if negative else "was higher in responders than in"
    statement = (f"In {cancer} tumour tissue from patients treated with {drug}, {gene} RNA expression {verb} "
                 f"non-responders.")
    return {
        "id": f"syn_{split}_{k:02d}", "domain": "cancer_biology", "statement": statement,
        "quote": statement.replace(" non-responders", " non-responders (synthetic)"),
        "source": {"database": "PubMed", "pmid": f"synthetic-{split}-{k}", "doi": None, "pmcid": "",
                   "citation": f"Synthetic study {split}-{k}", "title": f"Synthetic cohort {k}", "journal": "Synthetic"},
        "publication_year": 2020, "publication_type": "primary_research", "is_primary_research": True,
        "study_population": f"Synthetic cohort of {cancer} patients", "cancer_type": cancer,
        "measurement_type": "RNA", "evidence_strength": "single_study", "strength_rationale": "synthetic",
        "limitations": ["synthetic entry"], "contradictory_findings": [], "cohort_keys": [],
        "entities": [gene, f"{cancer} cancer", drug],
        "context": {"cancer_type": cancer, "cancer_subtype": None, "evidence_system": "human_patients",
                    "species": "human", "specimen": "tumor_tissue", "collection_context": "biopsy",
                    "tumor_site": "primary", "immune_cell_source": "not_applicable",
                    "measurement_classes": ["rna_expression"], "timing": "baseline",
                    "observation_level": "pooled_cohort", "evidence_design": "observational",
                    "finding_direction": "negative" if negative else "positive", "context_note": None},
        "origin": "library-2", "study_family": f"synthetic_family_{split}_{k:02d}", "split": split,
        "_gene": gene, "_cancer": cancer, "_drug": drug, "_negative": negative}


def synthetic_library():
    claims = [_claim("dev", k) for k in range(N_DEV)] + [_claim("test", k) for k in range(N_TEST)]
    meta = {c["id"]: {k: c.pop(k) for k in ("_gene", "_cancer", "_drug", "_negative")} for c in claims}
    return {"format": "synthetic-rehearsal", "claims": claims}, meta


def synthetic_legacy(lib):
    dev = [c for c in lib["claims"] if c["split"] == "dev"]
    return {"questions": [{"id": f"s{n}", "question": f"Legacy synthetic question {n} about "
                           + (dev[-1 - n]["entities"][0] if n % 2 == 0 else "an entry the library lacks") + "?",
                           "gold_claims": [dev[-1 - n]["id"]] if n % 2 == 0 else []} for n in range(LEGACY_N)]}


def synthetic_writers(build, meta, split):
    """Stand-in for the question writers: one question per writer-input entry, cycling the intended answer."""
    for p in sorted(build.glob(f"write_in_{split}_*.json")):
        n = int(p.stem.rsplit("_", 1)[1])
        out = []
        for k, w in enumerate(json.loads(p.read_text(encoding="utf-8"))):
            m = meta[w["id"]]
            intended = ("supported", "contradicted", "insufficient")[k % 3]
            if intended == "insufficient":
                q = f"In blood from {m['_cancer']} patients, is {m['_gene']} protein level linked to {m['_drug']} response?"
                c = f"{m['_gene']} protein in blood predicts {m['_drug']} response."
            else:
                q = f"In {m['_cancer']} tumour tissue, is {m['_gene']} RNA expression higher in {m['_drug']} responders?"
                agrees = (intended == "supported") != m["_negative"]
                c = (f"{m['_gene']} RNA expression is higher in responders." if agrees
                     else f"{m['_gene']} RNA expression does not differ by response.")
                if m["_negative"]:
                    intended = "supported" if not agrees else "contradicted"
            out.append({"qid": f"{split}_{n}_{k + 1:03d}", "seed": w["id"], "question": q, "conclusion": c,
                        "intended": intended, "shift": None})
        (build / f"questions_{split}_{n}.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


def synthetic_judges(build, split, legacy, skip=()):
    """Stand-in for the judges: keys from the synthetic writers' intended answers (rehearsal only)."""
    mapping = json.loads((build / f"judge_map_{split}.json").read_text(encoding="utf-8"))
    written = {w["qid"]: w for p in build.glob(f"questions_{split}_*.json") for w in json.loads(p.read_text(encoding="utf-8"))}
    gold = {"v1_" + q["id"]: set(q["gold_claims"]) for q in legacy["questions"]}
    label_of = {"supported": "supports", "contradicted": "contradicts", "insufficient": "related_not_applicable"}
    for p in sorted(build.glob(f"judge_in_{split}_*.json")):
        if p.name in skip:
            continue
        out = []
        for it in json.loads(p.read_text(encoding="utf-8")):
            m, qid = mapping[it["qid"]], it["qid"]
            if qid in written:
                w = written[qid]
                labels = {lab: (label_of[w["intended"]] if cid == w["seed"] else "irrelevant") for lab, cid in m.items()}
            else:
                labels = {lab: ("supports" if cid in gold[qid] else "irrelevant") for lab, cid in m.items()}
            verdict = hi.derived = None
            vals = set(labels.values())
            verdict = ("supported" if "supports" in vals and "contradicts" not in vals else
                       "contradicted" if "contradicts" in vals and "supports" not in vals else "insufficient")
            out.append({"qid": qid, "labels": labels, "verdict": verdict,
                        "directness": None if verdict == "insufficient" else "measured",
                        "missing": "synthetic: no applicable entry" if verdict == "insufficient" else None})
        (build / p.name.replace("judge_in_", "judge_")).write_text(json.dumps(out, indent=1), encoding="utf-8")


@contextlib.contextmanager
def redirected(root, lib, legacy):
    exp, build = root / "exp", root / "build"
    exp.mkdir()
    build.mkdir()
    (exp / "library.json").write_text(json.dumps(lib), encoding="utf-8")
    (exp / "legacy-questions.json").write_text(json.dumps(legacy), encoding="utf-8")
    patches = [
        mock.patch.object(he2, "BUILD", build), mock.patch.object(he2, "EXP", exp),
        mock.patch.object(he2, "QUESTIONS_PATH", exp / "questions.json"),
        mock.patch.object(he2, "MODEL_PATH", exp / "model.json"), mock.patch.object(he2, "CV_PATH", exp / "cv.json"),
        mock.patch.object(he2, "PREREG_PATH", exp / "preregistration.json"),
        mock.patch.object(he2, "BENCH_PATH", exp / "benchmark.json"),
        mock.patch.object(he2, "QVEC_PATH", exp / "no-vectors.npz"),
        mock.patch.object(he2, "V1_QUESTIONS", exp / "legacy-questions.json"),
        mock.patch.object(he2, "WRITE_TARGET", {"dev": COUNTS["dev_written"], "test": COUNTS["test_written"]}),
        mock.patch.object(he2, "JUDGE_CHUNK", 10),
        mock.patch.object(he2, "load_library", lambda path=None: json.loads((exp / "library.json").read_text(encoding="utf-8"))),
        mock.patch.object(he2, "load_questions", lambda path=None: json.loads((exp / "questions.json").read_text(encoding="utf-8"))),
        mock.patch.object(he2, "question_vector", lambda text: None),        # no neural encoder in the rehearsal
        mock.patch.object(hi, "BUILD", build), mock.patch.object(hi, "EXP", exp),
        mock.patch.object(hi, "V1_QUESTIONS", exp / "legacy-questions.json"),
        mock.patch.object(hi, "EXPECTED", dict(COUNTS)),
        mock.patch.object(hi, "REVIEW_STORE", root / "expert-review"),
        mock.patch.dict(os.environ, {"QHL_REQUIRE_HUMAN_KEYS": ""}),
        mock.patch.dict(he2._STATE, {}, clear=True),
    ]
    with contextlib.ExitStack() as stack:
        for p in patches:
            stack.enter_context(p)
        he2._STATE.update(lib=lib, index=he2.Index(lib, None), model=None)
        yield exp, build


def _not_frozen(split, **env):
    with mock.patch.dict(os.environ, env):
        r = hi.freeze_keys(hi.Ctx(), split)
    return None if r["frozen"] else r["problems"][0][:200]


def _refused(fn, *a, **kw):
    try:
        fn(*a, **kw)
    except SystemExit as e:
        return str(e).splitlines()[0][:200] + (" | " + str(e).splitlines()[1].strip()[:160]
                                              if len(str(e).splitlines()) > 1 else "")
    return None


def rehearse():
    lib, meta = synthetic_library()
    legacy = synthetic_legacy(lib)
    stages, refusals = [], {}
    tmp = Path(tempfile.mkdtemp(prefix="qhl-rehearsal-"))
    try:
        with redirected(tmp, lib, legacy) as (exp, build):
            he2.export_writer_inputs(lib)
            synthetic_writers(build, meta, "dev")
            synthetic_writers(build, meta, "test")
            stages.append(("questions", hi.require("questions")["info"]["question_counts"]))
            refusals["test_pools_before_preregistration"] = _refused(he2.write_pools, "test", {"x": 1})
            stages.append(("development pools", he2.write_pools("dev")))
            first = sorted(build.glob("judge_in_dev_*.json"))[0].name
            synthetic_judges(build, "dev", legacy, skip=(first,))
            refusals["incomplete_development_keys"] = _refused(he2.ingest, "dev")
            synthetic_judges(build, "dev", legacy)
            refusals["training_before_keys_are_frozen"] = _refused(he2.train, False)
            refusals["automated_keys_frozen_under_human_only_policy"] = _not_frozen("dev", QHL_REQUIRE_HUMAN_KEYS="1")
            stages.append(("development keys frozen", hi.freeze_keys(hi.Ctx(), "dev")["frozen"]))
            refusals["frozen_ledger_overwritten"] = _not_frozen("dev")
            stages.append(("development keys ingested", he2.ingest("dev")))
            model = he2.train(write=True)
            stages.append(("trained", {"model_sha256": model["sha256"][:16]}))
            cv = he2.cross_validate(folds=4, write=True)
            stages.append(("family-grouped cross-validation", {"folds": cv["folds"], "questions": cv["n_questions"]}))
            pr = he2.preregister(write=True)
            stages.append(("pre-registered", {"model": pr["frozen_model_sha256"][:16],
                                              "test_questions": pr["n_test_questions"],
                                              "development_key_sources": pr["development_key_sources"]}))
            stages.append(("reserved-test pools", he2.write_pools("test", model)))
            refusals["score_before_test_keys"] = _refused(he2.score, False)
            synthetic_judges(build, "test", legacy)
            stages.append(("test keys frozen", hi.freeze_keys(hi.Ctx(), "test")["frozen"]))
            stages.append(("test keys ingested", he2.ingest("test")))
            res = he2.score(write=True)
            again = he2.score(write=True)
            stages.append(("scored once; rescoring reproduces", again["answers"] == res["answers"]))
            # tampering after the fact
            altered = json.loads((exp / "model.json").read_text(encoding="utf-8"))
            altered["thresholds"] = {k: (v or 0) + 0.01 for k, v in (altered.get("thresholds") or {}).items()}
            (exp / "model.json").write_text(json.dumps(altered), encoding="utf-8")
            he2._STATE["model"] = altered
            refusals["altered_model_weights"] = _refused(he2.score, False)
            (exp / "model.json").write_text(json.dumps(model), encoding="utf-8")
            he2._STATE["model"] = model
            kp = sorted(build.glob("judge_test_*.json"))[0]
            keys = json.loads(kp.read_text(encoding="utf-8"))
            keys[0]["missing"] = (keys[0].get("missing") or "") + " edited"
            kp.write_text(json.dumps(keys), encoding="utf-8")
            refusals["test_key_edited_after_freezing"] = _refused(he2.score, False)
            metrics = res["scientific_interpretation_and_retrieval"]
            synthetic = {m: {k: metrics[m][k]["rate"] for k in (
                "evidence_retrieval_top1", "evidence_retrieval_top3", "verdict_accuracy",
                "unsupported_conclusion_rate_among_delivered", "correct_abstention_rate",
                "citation_accuracy_among_delivered")} for m in he2.METHODS}
            measured = sorted(metrics["ensemble"])
            unseen = res["unseen_study_families"]["n"]
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    all_refused = all(v for v in refusals.values())
    return {"format": "qhl-evidence-rehearsal/1",
            "SYNTHETIC": "Made-up library, questions and keys. These numbers measure nothing about biology or the "
                         "methods; they show only that the pipeline runs and that its gates refuse.",
            "stages": [{"stage": s, "result": r} for s, r in stages],
            "refusals_expected_and_observed": refusals, "every_gate_refused": all_refused,
            "measures_reported_per_method": measured,
            "unseen_study_family_questions_in_synthetic_test": unseen,
            "synthetic_scores_not_evidence": synthetic,
            "ok": all_refused and all(r not in (False, None) for _, r in stages)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    r = rehearse()
    if a.write:
        RECEIPT.write_text(json.dumps(r, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(r, indent=1))
    return 0 if r["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
