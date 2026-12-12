"""Regression tests for the evidence-2 benchmark integrity checks (src/helios_evidence2_integrity.py).

Every test builds a small, self-consistent synthetic benchmark in a temporary folder (no private data),
breaks one thing, and checks that evaluation stops with a problem that names it."""
import copy
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import helios_evidence2_integrity as hi  # noqa: E402

EXPECTED = {"dev_written": 4, "dev_legacy": 2, "test_written": 4}


def claim(cid, split, family):
    return {"id": cid, "split": split, "study_family": family, "statement": f"Statement of {cid}."}


def make_library():
    claims = [claim(f"d{i}", "dev", f"fam_d{i}") for i in range(6)]
    claims += [claim(f"t{i}", "test", f"fam_t{i}") for i in range(6)]
    return {"claims": claims}


LEGACY = [{"id": "L1", "question": "Legacy question one about antigen presentation?", "gold_claims": ["d5"]},
          {"id": "L2", "question": "Legacy question two with no answer in the library?", "gold_claims": []}]


def build_fixture(root):
    lib = make_library()
    pos = {c["id"]: c for c in lib["claims"]}
    exp = root / "exp"
    exp.mkdir()
    (exp / "library.json").write_text(json.dumps(lib))
    b = root / "build"
    b.mkdir()
    for split, prefix in (("dev", "d"), ("test", "t")):
        seeds = [f"{prefix}{i}" for i in range(4)]
        (b / f"write_in_{split}_0.json").write_text(json.dumps([{"id": s} for s in seeds]))
        qs = [{"qid": f"{split}_0_{k + 1:03d}", "seed": s, "question": f"Question {k} for {split} about {s}?",
               "conclusion": f"Conclusion {k} for {s}.", "intended": "supported"} for k, s in enumerate(seeds)]
        (b / f"questions_{split}_0.json").write_text(json.dumps(qs))
        items, mapping = [], {}
        all_q = [(q["qid"], q["question"], q["conclusion"], q["seed"]) for q in qs]
        if split == "dev":
            all_q += [("v1_L1", LEGACY[0]["question"], None, "d5"), ("v1_L2", LEGACY[1]["question"], None, "d4")]
        for qid, qt, ct, seed in all_q:
            other = "d4" if split == "dev" and seed != "d4" else ("t4" if split == "test" else "d0")
            m = {"C1": seed, "C2": other}
            mapping[qid] = m
            items.append({"qid": qid, "question": qt, "conclusion": ct,
                          "candidates": [{"label": lab, "statement": pos[cid]["statement"]} for lab, cid in m.items()]})
        half = len(items) // 2
        for n, chunk in enumerate((items[:half], items[half:])):
            (b / f"judge_in_{split}_{n}.json").write_text(json.dumps(chunk))
            key = [{"qid": it["qid"], "labels": {"C1": "supports", "C2": "irrelevant"}, "verdict": "supported",
                    "directness": "measured", "missing": None} for it in chunk]
            (b / f"judge_{split}_{n}.json").write_text(json.dumps(key))
        (b / f"judge_map_{split}.json").write_text(json.dumps(mapping))
    return b, exp, lib


class IntegrityChecks(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.build, self.exp, self.lib = build_fixture(self.tmp)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def ctx(self, lib=None, legacy=None, expected=None):
        return hi.Ctx(build=self.build, library=lib or copy.deepcopy(self.lib), legacy=legacy or copy.deepcopy(LEGACY),
                      expected=expected or EXPECTED, exp=self.exp, write_files=1)

    def run_check(self, stage, **kw):
        return hi.check(stage, ctx=self.ctx(**kw))

    def assertStops(self, stage, needle, **kw):
        r = self.run_check(stage, **kw)
        self.assertFalse(r["ok"], f"expected '{stage}' to stop")
        self.assertTrue(any(needle in p for p in r["problems"]), (needle, r["problems"]))
        return r

    def edit(self, name, fn):
        p = self.build / name
        p.write_text(json.dumps(fn(json.loads(p.read_text()))))

    # --- the consistent fixture passes ------------------------------------------------------------
    def test_consistent_benchmark_passes_and_freezes(self):
        r = self.run_check("keys:dev")
        self.assertTrue(r["ok"], r["problems"])
        self.assertEqual(r["info"]["question_counts"], EXPECTED)
        self.assertEqual(r["info"]["questions_without_study_family"], 1)    # L2 has no source entry
        self.assertFalse(self.run_check("train")["ok"])                      # dev keys not frozen yet
        self.assertTrue(hi.freeze_keys(self.ctx(), "dev")["frozen"])
        self.assertTrue(self.run_check("keys:test")["ok"])
        self.assertTrue(hi.freeze_keys(self.ctx(), "test")["frozen"])
        self.assertTrue(self.run_check("frozen:test")["ok"])

    # --- counts ---------------------------------------------------------------------------------
    def test_wrong_counts_stop(self):
        self.assertStops("questions", "expected 360 dev written questions, found 4",
                         expected={"dev_written": 360})
        self.assertStops("questions", "expected 400 test written questions, found 4",
                         expected={"test_written": 400})
        self.assertStops("questions", "expected 126 dev legacy questions, found 2", expected={"dev_legacy": 126})

    # --- incomplete batches -----------------------------------------------------------------------
    def test_missing_answer_key_file_stops(self):
        (self.build / "judge_dev_1.json").unlink()
        r = self.assertStops("keys:dev", "answer keys missing for dev")
        self.assertEqual(r["info"]["keys_dev"]["missing_files"], ["judge_dev_1.json"])

    def test_truncated_answer_key_file_stops(self):
        self.edit("judge_dev_0.json", lambda rows: rows[:-1])
        self.assertStops("keys:dev", "one object per item")

    def test_unlabelled_candidate_stops(self):
        def drop(rows):
            rows[0]["labels"].pop("C2")
            return rows
        self.edit("judge_dev_0.json", drop)
        self.assertStops("keys:dev", "labels must cover every candidate")

    def test_question_without_judging_input_stops(self):
        self.edit("judge_in_dev_1.json", lambda rows: rows[:-1])
        self.assertStops("judging:dev", "has no dev judging input")

    def test_missing_written_question_file_stops(self):
        (self.build / "questions_test_0.json").unlink()
        self.assertStops("questions", "missing written-question file questions_test_0.json")

    def test_judging_inputs_must_be_numbered_without_gaps(self):
        (self.build / "judge_in_dev_1.json").rename(self.build / "judge_in_dev_2.json")
        self.assertStops("judging:dev", "not numbered 0..")

    # --- duplicated questions ---------------------------------------------------------------------
    def test_duplicated_question_id_stops(self):
        def dup(rows):
            rows[1]["qid"] = rows[0]["qid"]
            return rows
        self.edit("questions_dev_0.json", dup)
        self.assertStops("questions", "duplicated question id dev_0_001")

    def test_duplicated_question_text_stops(self):
        def dup(rows):
            rows[1]["question"] = rows[0]["question"].upper()
            return rows
        self.edit("questions_test_0.json", dup)
        self.assertStops("questions", "duplicated question text")

    def test_question_in_two_judging_inputs_stops(self):
        first = json.loads((self.build / "judge_in_dev_0.json").read_text())[0]
        self.edit("judge_in_dev_1.json", lambda rows: rows + [first])
        self.assertStops("judging:dev", "appears in 2 judging inputs")

    def test_writer_input_and_questions_must_match(self):
        def swap(rows):
            rows[0]["seed"] = "d5"
            return rows
        self.edit("questions_dev_0.json", swap)
        self.assertStops("questions", "does not match write_in_dev_0.json")

    # --- altered weights and digests --------------------------------------------------------------
    def test_altered_model_weights_are_detected(self):
        ctx = self.ctx()
        hi.library_digests(ctx)
        model = {"format": "qhl-evidence-model/2", "relevance": {"w": [0.1, 0.2]}, "library_sha256": ctx.info["library_sha256"]}
        model["sha256"] = hi.sha_obj({k: v for k, v in model.items() if k != "sha256"})
        hi.model_digest(ctx, model)
        self.assertEqual(ctx.problems, [])
        model["relevance"]["w"][0] = 0.9           # weights changed, recorded digest left as it was
        hi.model_digest(ctx, model)
        self.assertTrue(any("weights or settings were altered" in p for p in ctx.problems))

    def test_score_refuses_model_and_test_set_not_preregistered(self):
        for split in ("dev", "test"):
            hi.freeze_keys(self.ctx(), split)
        ctx = self.ctx()
        hi.library_digests(ctx)
        model = {"x": 1, "library_sha256": ctx.info["library_sha256"]}
        model["sha256"] = hi.sha_obj({k: v for k, v in model.items() if k != "sha256"})
        good = hi.check("questions", ctx=self.ctx())["info"]
        prereg = {"frozen_model_sha256": model["sha256"], "library_sha256": good["library_sha256"],
                  "test_questions_sha256": good["question_digest"]["test"]}
        self.assertTrue(hi.check("score", ctx=self.ctx(), model=model, prereg=prereg)["ok"])
        r = hi.check("score", ctx=self.ctx(), model=dict(model, x=2), prereg=prereg)
        self.assertTrue(any("altered" in p for p in r["problems"]))
        r = hi.check("score", ctx=self.ctx(), model=model, prereg=dict(prereg, test_questions_sha256="0" * 64))
        self.assertTrue(any("not the pre-registered set" in p for p in r["problems"]))
        lib2 = copy.deepcopy(self.lib)
        lib2["claims"][0]["statement"] += " (edited)"
        r = hi.check("score", ctx=self.ctx(lib=lib2), model=model, prereg=prereg)
        self.assertTrue(any("different library" in p or "pre-registered library" in p for p in r["problems"]))

    def test_keys_changed_after_freezing_are_detected(self):
        self.assertTrue(hi.freeze_keys(self.ctx(), "dev")["frozen"])
        self.assertTrue(self.run_check("frozen:dev")["ok"])

        def flip(rows):
            rows[0]["verdict"] = "insufficient"
            return rows
        self.edit("judge_dev_0.json", flip)
        self.assertStops("frozen:dev", "judge_dev_0.json changed after the dev keys were frozen")

    def test_freezing_refuses_incomplete_keys(self):
        (self.build / "judge_dev_1.json").unlink()
        r = hi.freeze_keys(self.ctx(), "dev")
        self.assertFalse(r["frozen"])
        self.assertFalse((self.build / "keys-ledger-dev.json").exists())

    # --- missing mappings -------------------------------------------------------------------------
    def test_missing_map_file_stops(self):
        (self.build / "judge_map_dev.json").unlink()
        self.assertStops("judging:dev", "missing judging map for dev")

    def test_question_missing_from_map_stops(self):
        def drop(m):
            m.pop("dev_0_002")
            return m
        self.edit("judge_map_dev.json", drop)
        self.assertStops("judging:dev", "does not match its inputs")

    def test_map_pointing_at_unknown_or_wrong_entry_stops(self):
        def bad(m):
            m["dev_0_001"]["C2"] = "no_such_entry"
            m["dev_0_002"]["C2"] = "d3"            # exists, but not the entry whose text the judge saw
            return m
        self.edit("judge_map_dev.json", bad)
        r = self.assertStops("judging:dev", "which is not in the library")
        self.assertTrue(any("not the statement of the mapped entry" in p for p in r["problems"]))

    def test_seed_missing_from_pool_stops(self):
        def bad(m):
            m["dev_0_003"]["C1"] = "d4"
            return m
        self.edit("judge_map_dev.json", bad)
        self.assertStops("judging:dev", "seed entry is missing from its judging pool")

    # --- incorrect study assignments --------------------------------------------------------------
    def test_seed_on_the_wrong_side_stops(self):
        lib = copy.deepcopy(self.lib)
        next(c for c in lib["claims"] if c["id"] == "t1")["split"] = "dev"
        self.assertStops("questions", "seed entry is a dev entry, question is test", lib=lib)

    def test_family_on_both_sides_stops(self):
        lib = copy.deepcopy(self.lib)
        next(c for c in lib["claims"] if c["id"] == "t2")["study_family"] = "fam_d0"
        self.assertStops("questions", "study families on both sides of the split", lib=lib)

    def test_seed_without_study_family_stops(self):
        lib = copy.deepcopy(self.lib)
        next(c for c in lib["claims"] if c["id"] == "d1")["study_family"] = ""
        self.assertStops("questions", "seed entry has no study family", lib=lib)

    def test_legacy_question_citing_test_entries_stops(self):
        legacy = copy.deepcopy(LEGACY)
        legacy[0]["gold_claims"] = ["t5"]
        self.assertStops("questions", "cites reserved-test entries", legacy=legacy)

    def test_unknown_seed_stops(self):
        def bad(rows):
            rows[0]["seed"] = "ghost"
            return rows
        self.edit("questions_dev_0.json", bad)
        self.edit("write_in_dev_0.json", lambda rows: [{"id": "ghost"}] + rows[1:])
        self.assertStops("questions", "seed entry 'ghost' is not in the library")

    def test_require_raises_systemexit(self):
        (self.build / "judge_dev_0.json").unlink()
        with self.assertRaises(SystemExit) as cm:
            hi.require("keys:dev", ctx=self.ctx())
        self.assertIn("evaluation stopped", str(cm.exception))


if __name__ == "__main__":
    unittest.main(verbosity=1)
