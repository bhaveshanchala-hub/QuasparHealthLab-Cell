"""Studio's literature retrieval: grounded, lexical-only, and never a verdict.

Run directly:  python tests/test_studio_research.py

These tests pin the behaviour the milestone asks for: citations are the library's own, nothing is
manufactured, retrieval carries no ranking weight, case questions never consult the library, and an
off-domain question is declined instead of answered with the nearest weak match.
"""
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import studio_research as sr  # noqa: E402

OFF_DOMAIN = [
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


class SearchCost(unittest.TestCase):
    def test_studio_search_does_not_compute_graph_or_embed_researchers_questions(self):
        from unittest.mock import patch
        ev = sr._lib()
        index, _ = sr._index()
        with patch.object(ev, "question_vector", side_effect=AssertionError("text reached encoder")), \
             patch.object(index, "propagate", side_effect=AssertionError("computed unused graph score")):
            found = sr.search("neoantigen presentation on HLA class I in melanoma tumour tissue")
        self.assertTrue(found["matches"])

    def test_first_visitors_share_one_index_even_during_warmup(self):
        from concurrent.futures import ThreadPoolExecutor
        from threading import Barrier
        from unittest.mock import patch
        import time
        ev = sr._lib()
        start = Barrier(6, timeout=10)

        def load():
            time.sleep(0.03)  # permit concurrent first callers while the first one is reading
            return {"claims": []}

        def open_once(_):
            start.wait()
            return sr._index()

        with patch.object(sr, "_CACHE", {}), patch.object(ev, "load_library", side_effect=load) as reads, \
             patch.object(ev, "Index", side_effect=lambda lib, v: object()) as builds, \
             ThreadPoolExecutor(max_workers=6) as workers:
            got = list(workers.map(open_once, range(6)))
        self.assertEqual(reads.call_count, 1)
        self.assertEqual(builds.call_count, 1)
        self.assertTrue(all(i is got[0][0] and lib is got[0][1] for i, lib in got))


class LibraryStatus(unittest.TestCase):
    def test_status_reports_the_committed_library_and_zero_ranking_weight(self):
        st = sr.library_status()
        self.assertTrue(st["available"])
        self.assertGreaterEqual(st["claims"], 1500)
        self.assertGreaterEqual(st["publications"], 1000)
        self.assertEqual(st["ranking_weight"], 0.0)
        self.assertIn("BM25", st["method"])
        self.assertIn("95.2%", st["benchmark"])          # the measured retrieval number, not a claim of truth

    def test_the_question_menu_needs_no_library(self):
        kinds = [q["kind"] for q in sr.menu()]
        self.assertEqual(kinds, ["support", "contradict", "replication", "gaps"])
        self.assertEqual([q["scope"] for q in sr.menu() if q["kind"] == "gaps"], ["case"])


class Retrieval(unittest.TestCase):
    def test_every_match_carries_its_own_citation_and_limitations(self):
        found = sr.search("neoantigen presentation on HLA class I in melanoma tumour tissue")
        self.assertFalse(found["below_floor"])
        self.assertTrue(found["matches"])
        for m in found["matches"]:
            self.assertTrue(m["statement"])
            self.assertTrue(m["quote"], "a passage must carry the library's recorded quote")
            self.assertTrue(m["source"]["citation"])
            if not (m["source"]["doi"] or m["source"]["pmid"]):
                # 27 of 1,582 claims are database releases (e.g. Reactome), identified by release + stable
                # id rather than by DOI. Nothing else may reach the researcher without an identifier.
                self.assertEqual(m["publication_type"], "database_resource")
                self.assertTrue(m["source"]["database"])
            self.assertIn(m["source"]["identifier"].split()[0],
                          ("DOI", "PMID", m["source"]["database"] or "none"))
            self.assertIsInstance(m["limitations"], list)
            self.assertTrue(m["limitations"], "the library records limitations for every claim")
            self.assertIn(m["assay_context"]["finding_direction"], ("positive", "negative", "inconclusive", None))
            self.assertTrue(m["verified"])

    def test_one_passage_per_study_family(self):
        found = sr.search("tumour mutational burden and response to immune checkpoint blockade")
        families = [m["study_family"] for m in found["matches"] if m["study_family"]]
        self.assertEqual(len(families), len(set(families)))

    def test_off_domain_questions_are_declined_not_answered(self):
        for q in OFF_DOMAIN:
            found = sr.search(q)
            self.assertTrue(found["below_floor"], f"should have declined: {q}")
            self.assertEqual(found["matches"], [])
            self.assertIn("not evidence that no such study exists", found["reason"])

    def test_the_floor_separates_on_domain_from_off_domain(self):
        """The calibration behind COVERAGE_FLOOR, re-measured on every run."""
        on = [sr.search(q)["question_coverage"] for q in (
            "HLA class I immunopeptidomics identified mutated peptides on tumour cells",
            "interferon gamma ELISPOT response to vaccine peptides in peripheral blood",
            "single cell RNA sequencing of the tumour microenvironment in melanoma",
            "neoantigen specific CD8 T cells expand after vaccination",
            "loss of heterozygosity at the HLA locus in tumours")]
        off = [sr.search(q)["question_coverage"] for q in OFF_DOMAIN]
        self.assertGreater(min(on), sr.COVERAGE_FLOOR)
        self.assertLess(max(off), sr.COVERAGE_FLOOR)

    def test_an_empty_question_asks_for_words_instead_of_guessing(self):
        self.assertTrue(sr.search("  ")["below_floor"])
        self.assertEqual(sr.search("  ")["matches"], [])

    def test_contradiction_search_returns_only_recorded_negative_findings(self):
        out = sr.ask({}, "contradict", "checkpoint inhibitor response biomarker did not predict survival")
        self.assertTrue(out["ok"])
        for m in out["answer"]["retrieval"]["matches"]:
            self.assertIn(m["assay_context"]["finding_direction"], ("negative", "inconclusive"))

    def test_replication_counts_study_families_and_says_what_that_means(self):
        out = sr.ask({}, "replication", "neoantigen specific T cells detected after peptide vaccination")
        rep = out["answer"].get("replication")
        self.assertIsNotNone(rep)
        self.assertGreaterEqual(rep["distinct_study_families"], 1)
        self.assertIn("not a systematic review", out["blurb"])


class CaseQuestions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import vaccine_case as vc
        cls.tmp = tempfile.mkdtemp()
        store = vc.VaccineCaseStore(cls.tmp)
        cls.demo = store.open_synthetic_demo().view()
        cls.published = store.open_published(vc.published_examples()[0]["key"]).view()

    def test_missing_measurements_come_from_the_case_not_the_library(self):
        out = sr.ask(self.published, "gaps")
        self.assertTrue(out["ok"])
        answer = out["answer"]
        self.assertEqual(answer["grounded_in"], "case record")
        self.assertNotIn("library", answer)
        per = {c["candidate_id"]: c for c in answer["candidates"]}
        self.assertTrue(per)
        # the published case has no post-vaccination assay: every candidate must report that gap
        for cid, block in per.items():
            questions = [m["question"] for m in block["missing"]]
            self.assertTrue(any("Induced after vaccination" in q for q in questions),
                            f"{cid} should report the missing post-vaccination measurement")

    def test_a_missing_measurement_is_never_reported_as_a_negative_result(self):
        answer = sr.ask(self.demo, "gaps")["answer"]
        self.assertIn("not a negative result", answer["note"])

    def test_gaps_can_be_limited_to_the_candidates_in_a_draft(self):
        ids = [self.published["matrix"]["candidates"][0]["candidate_id"]]
        answer = sr.ask(self.published, "gaps", ids=ids)["answer"]
        self.assertEqual([c["candidate_id"] for c in answer["candidates"]], ids)

    def test_candidate_terms_use_only_fields_the_case_states(self):
        cid = self.published["matrix"]["candidates"][0]["candidate_id"]
        terms = sr.candidate_terms(self.published, cid)
        self.assertTrue(terms)
        for word in terms.split():
            self.assertNotIn(cid, word, "a retrieval query must not carry the coded candidate id")

    def test_an_unknown_question_kind_is_refused(self):
        self.assertFalse(sr.ask(self.demo, "diagnose")["ok"])


class ReadsTheLibraryOnAnyMachine(unittest.TestCase):
    """The library is UTF-8. A machine whose default text encoding is not must still read it.

    Windows runners decode text files as cp1252 unless an encoding is given, which made every
    literature question fail there with UnicodeDecodeError while every Linux and macOS run passed.
    Starting Python with UTF-8 mode off under the C locale gives the same narrow default encoding
    here, so this reproduces that failure on any platform.
    """

    def test_the_library_loads_when_the_default_encoding_is_not_utf8(self):
        root = Path(__file__).resolve().parent.parent
        script = (
            "import sys, locale, json;"
            "sys.path.insert(0, %r);"
            "import studio_research as sr;"
            "found = sr.search('neoantigen presented on HLA class I in melanoma');"
            "print(json.dumps({'encoding': locale.getpreferredencoding(False),"
            " 'claims': sr.library_status()['claims'],"
            " 'matches': len(found.get('matches', []))}))"
        ) % str(root / "src")
        env = {**os.environ, "LC_ALL": "C", "LANG": "C"}   # Windows ignores these and uses its code page
        out = subprocess.run([sys.executable, "-I", "-X", "utf8=0", "-c", script],
                             capture_output=True, text=True, env=env, cwd=str(root))
        self.assertEqual(out.returncode, 0, out.stderr[-900:])
        got = json.loads(out.stdout.strip().splitlines()[-1])
        self.assertNotIn("UTF-8", got["encoding"].upper(),
                         "this check is only meaningful when the default encoding is not UTF-8")
        self.assertGreaterEqual(got["claims"], 1500)
        self.assertGreater(got["matches"], 0)


if __name__ == "__main__":
    unittest.main()
