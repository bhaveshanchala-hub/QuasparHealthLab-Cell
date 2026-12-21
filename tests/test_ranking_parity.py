"""One case, one order: the engine, the comparison screen and an independent recomputation agree.

    python tests/test_ranking_parity.py

A ranking that is right in the evaluation code and subtly different in the product is worse than no
ranking, because the researcher sees one thing and the report says another. So the order Helios
shows is checked here against an implementation written separately from it
(`candidate_ranking.studio_order`), on the same stored revision, through the same engine the
browser's worker runs.

Also here: the case the learned challenger **cannot** read. The shipped fixture reports binding as a
predicted affinity in nM. The challenger was fitted on an eluted-ligand percentile rank. Those are
different quantities, one is not read as the other, and the refusal has to say so while leaving the
evidence review entirely intact — which is the state a researcher actually meets, because the
challenger lost its development comparison and is not available for any case at all.
"""
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))

import candidate_ranking as ranking                                              # noqa: E402
import candidate_review as review                                                # noqa: E402
from test_processed_path import PathCase, ROLES, manifest, shipped               # noqa: E402


class Applicability(unittest.TestCase):
    """Which cases the development challenger could read, and whether it may read any. It may not."""

    def test_an_affinity_in_nm_is_not_read_as_a_percentile_rank(self):
        found = ranking.applies_to(manifest())
        self.assertIs(found["compatible"], False)
        self.assertEqual(found["case_units"], "nM")
        why = " ".join(found["why_not"])
        self.assertIn("predicted affinity in nM", why)
        self.assertIn("eluted-ligand percentile rank", why)
        self.assertIn("different quantities", why)

    def test_a_percentile_rank_case_is_readable_and_still_unavailable(self):
        found = ranking.applies_to(manifest(
            binding_units="%Rank", predictor="NetMHCpan", predictor_version="4.0"))
        self.assertIs(found["compatible"], True)
        self.assertEqual(found["why_not"], [])
        self.assertIs(found["available"], False, "compatible is not the same as promoted")
        self.assertIn("did not earn a place in the product", found["unavailable_reason"])
        self.assertIn("-8.3 points", found["unavailable_reason"])

    def test_another_predictor_is_named_rather_than_assumed_equivalent(self):
        found = ranking.applies_to(manifest(
            binding_units="%Rank", predictor="MHCflurry", predictor_version="2.1.4"))
        self.assertIs(found["compatible"], False)
        self.assertIn("MHCflurry 2.1.4", " ".join(found["why_not"]))
        self.assertIn("NetMHCpan 4.0", " ".join(found["why_not"]))

    def test_a_case_that_does_not_say_what_its_numbers_are_is_not_guessed_at(self):
        found = ranking.applies_to(manifest(binding_units=""))
        self.assertIs(found["compatible"], False)
        self.assertIn("does not record which quantity", " ".join(found["why_not"]))

    def test_the_evidence_review_is_never_withheld_with_the_model(self):
        for case in (manifest(), manifest(binding_units="%Rank", predictor="NetMHCpan")):
            found = ranking.applies_to(case)
            self.assertIn("Unaffected", found["evidence_review"])


class Parity(PathCase):
    """The same stored revision, read four ways."""

    def setUp(self):
        super(Parity, self).setUp()
        opened = self.open_case()
        self.key = opened["local"]["key"]
        self.ledger = self.ledger_of(self.key)["ledger"]
        self.candidates = self.ledger["candidates"]
        self.studio = self.ok("GET", "/api/vaccine-cases/%s/studio" % self.key)
        self.expected = ranking.studio_order(self.candidates)

    def unscored(self):
        return [str(row["candidate_id"]) for row in self.candidates
                if ranking._num_or_none(row.get("predicted_affinity")) is None]

    def test_the_independent_order_is_the_order_the_engine_produced(self):
        order = self.studio["ordering"]["order"]
        self.assertEqual(order[:len(self.expected)], self.expected)
        self.assertTrue(self.expected, "the fixture has scored candidates")
        self.assertEqual(self.studio["ordering"]["method"], "binding_nm")
        self.assertEqual(self.studio["ordering"]["scale"], "nM")

    def test_an_unscored_candidate_is_listed_last_and_called_unranked(self):
        order = self.studio["ordering"]["order"]
        missing = self.unscored()
        self.assertEqual(missing, [cid for cid in order[len(self.expected):]],
                         "the candidates with no prediction are exactly the tail")
        for cid in missing:
            out = review.compare(self.ledger, [cid])["targets"][0]["ordering"]
            self.assertTrue(out["unranked"])
            self.assertIsNone(out["place"], "last in a list is not a measured place")
            self.assertIn("no place in the binding order", out["text"])

    def test_the_shortlist_is_three_distinct_targets_from_that_same_order(self):
        start = self.studio["ordering"]["starting_set"]
        self.assertEqual(start, ranking.studio_shortlist(self.candidates))
        self.assertEqual(len(start), 3)
        rows = {str(r["candidate_id"]): r for r in self.candidates}
        self.assertEqual(len({review.target_key(rows[cid]) for cid in start}), 3,
                         "three slots are three mutations, not three rows")

    def test_two_rows_of_one_mutation_are_one_target_on_the_comparison_screen(self):
        rows = {str(r["candidate_id"]): r for r in self.candidates}
        groups = {}
        for cid, row in rows.items():
            groups.setdefault(review.target_key(row), []).append(cid)
        shared = [ids for ids in groups.values() if len(ids) > 1]
        self.assertTrue(shared, "this fixture has a mutation carrying more than one candidate row")
        for ids in shared:
            compared = review.compare(self.ledger, sorted(ids))
            self.assertEqual(len(compared["targets"]), 1, ids)
            folded = {m["candidate_id"] for m in compared["merged"]}
            self.assertEqual(len(folded), len(ids) - 1)
            for note in compared["merged"]:
                self.assertIn("another transcript or allele", note["why"])

    def test_the_comparison_screen_reports_the_place_of_a_targets_strongest_row(self):
        # `compare` answers about targets; `studio_order` ranks rows. A target's place is the place of
        # its strongest row, so the two are checked against each other rather than assumed identical.
        rows = {str(r["candidate_id"]): r for r in self.candidates}
        place = {cid: n for n, cid in enumerate(self.expected, start=1)}
        best = {}
        for cid in self.expected:
            best.setdefault(review.target_key(rows[cid]), cid)
        for cid in self.expected:
            out = review.compare(self.ledger, [cid])["targets"][0]["ordering"]
            self.assertEqual(out["place"], place[best[review.target_key(rows[cid])]], cid)
            self.assertEqual(out["of"], len(self.expected))
            self.assertEqual(out["units"], "nM")
            self.assertIsNone(out["model"], "no learned model takes part in this order")

    def test_the_values_the_order_rests_on_are_the_values_the_record_carries(self):
        rows = {str(row["id"]): row for row in self.studio["rows"]}
        for row in self.candidates:
            cid = str(row["candidate_id"])
            if cid not in rows:
                continue
            value = ranking._num_or_none(row.get("predicted_affinity"))
            self.assertEqual(rows[cid]["binding_nm"], value,
                             "%s: the table and the record disagree" % cid)

    def test_the_order_survives_a_save_and_a_reopen_unchanged(self):
        saved = self.ok("POST", "/api/project/save")
        self.ok("POST", "/api/project/clear")
        self.ok("POST", "/api/project/open", {"text": saved["text"]})
        again = self.ok("GET", "/api/vaccine-cases/%s/studio" % self.key)
        self.assertEqual(again["ordering"]["order"], self.studio["ordering"]["order"])
        self.assertEqual(again["ordering"]["starting_set"],
                         self.studio["ordering"]["starting_set"])
        ledger = self.ledger_of(self.key)["ledger"]
        self.assertEqual(ranking.studio_order(ledger["candidates"]), self.expected)

    def test_the_learned_model_refuses_this_case_and_the_comparison_still_works(self):
        found = ranking.applies_to(self.ledger["manifest"], self.candidates)
        self.assertIs(found["compatible"], False)
        self.assertIs(found["available"], False)
        self.assertEqual(found["candidates_with_a_prediction"], len(self.expected))
        compared = review.compare(self.ledger, self.expected[:3])
        self.assertEqual(len(compared["targets"]), 3)
        for target in compared["targets"]:
            self.assertIsNone(target["ordering"]["model"])
            self.assertTrue(target["ordering"]["place"])


class OneMutationNeverTakesTwoSlots(PathCase):
    """A second strong row of the same mutation must not cost the draft a third target.

    The shipped fixture does not raise this: its three strongest rows are three distinct mutations.
    The defect only appears when a mutation predicted on a second HLA outranks the third target, so
    the fixture is extended by exactly that row and nothing else.
    """

    @staticmethod
    def with_a_second_row_of_the_strongest_mutation():
        files = shipped()
        for entry in files:
            if entry["name"].endswith("all_epitopes.tsv"):
                lines = entry["text"].splitlines()
                rows = [line.split("\t") for line in lines[1:] if line.strip()]
                extra = list(rows[0])
                extra[8], extra[9], extra[10] = "HLA-B*07:02", "SYNTHETIC_9", "45"
                entry["text"] = "\n".join([lines[0]] + ["\t".join(r) for r in rows + [extra]]) + "\n"
        return files

    def setUp(self):
        super(OneMutationNeverTakesTwoSlots, self).setUp()
        opened = self.open_case(files=self.with_a_second_row_of_the_strongest_mutation())
        self.key = opened["local"]["key"]
        self.at_import = opened["ordering"]
        self.ledger = self.ledger_of(self.key)["ledger"]
        self.candidates = self.ledger["candidates"]
        self.rows = {str(r["candidate_id"]): r for r in self.candidates}

    def test_the_extra_row_is_a_second_row_of_a_mutation_already_in_the_file(self):
        groups = {}
        for cid, row in self.rows.items():
            groups.setdefault(review.target_key(row), []).append(cid)
        biggest = max(groups.values(), key=len)
        self.assertGreaterEqual(len(biggest), 3, "the crafted fixture carries the extra row")
        self.assertEqual(len(self.candidates), 7)

    def test_the_three_slots_hold_three_mutations(self):
        start = self.at_import["starting_set"]
        self.assertEqual(len(start), 3)
        self.assertEqual(len({review.target_key(self.rows[cid]) for cid in start}), 3)
        self.assertEqual(start, ranking.studio_shortlist(self.candidates))

    def test_the_row_that_lost_the_slot_is_named_and_kept_in_the_order(self):
        folded = self.at_import["folded_into_starting_set"]
        self.assertEqual(len(folded), 1)
        note = folded[0]
        self.assertIn(note["with"], self.at_import["starting_set"])
        self.assertEqual(note["target_id"],
                         review.target_label(review.target_key(self.rows[note["candidate_id"]])))
        self.assertIn(note["candidate_id"], self.at_import["order"],
                      "every underlying match stays in the table")
        self.assertEqual(sorted(self.at_import["order"]), sorted(self.rows))
        said = [line for line in self.at_import["limitations"] if "second slot" in line]
        self.assertEqual(len(said), 1, self.at_import["limitations"])
        self.assertIn(note["target_id"], said[0])

    def test_the_comparison_of_that_shortlist_really_holds_three_targets(self):
        compared = review.compare(self.ledger, self.at_import["starting_set"])
        self.assertEqual(len(compared["targets"]), 3)
        self.assertEqual(compared["merged"], [], "no slot is spent on a row that folds away")

    def test_a_reopened_revision_starts_the_same_draft(self):
        again = self.ok("GET", "/api/vaccine-cases/%s/studio" % self.key)
        self.assertEqual(again["ordering"]["starting_set"], self.at_import["starting_set"])
        self.assertEqual(again["ordering"]["folded_into_starting_set"],
                         self.at_import["folded_into_starting_set"])
        saved = self.ok("POST", "/api/project/save")
        self.ok("POST", "/api/project/clear")
        self.ok("POST", "/api/project/open", {"text": saved["text"]})
        back = self.ok("GET", "/api/vaccine-cases/%s/studio" % self.key)
        self.assertEqual(back["ordering"]["starting_set"], self.at_import["starting_set"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
