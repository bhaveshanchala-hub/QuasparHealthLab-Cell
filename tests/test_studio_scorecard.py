"""The accuracy scorecards must count honestly: find a planted defect, never write over a record, and never
report an accuracy figure for the literature library that nobody measured."""
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import qhl_studio as studio
import studio_records as rec
import studio_scorecard as card


def by_name(result):
    return {c["name"]: c for c in result["categories"]}


class ExpectationTests(unittest.TestCase):
    def test_the_expectation_is_written_from_the_table_alone(self):
        text, rows = rec.table(40, "SYNTH-X", seed=5)
        want = rec.expected(rows)
        values = {r["id"]: r["value"] for r in rows}
        ordered = [values[i] for i in want["order"] if values[i] is not None]
        self.assertEqual(ordered, sorted(ordered))
        self.assertTrue(all(values[i] is None for i in want["order"][len(ordered):]))
        self.assertTrue(all(values[i] <= 500 for i in want["eligible"]))
        self.assertEqual(want["start"], [i for i in want["order"] if i in want["eligible"]][:3])
        self.assertEqual(len(text.strip().split("\r\n")), 41)

    def test_two_scales_or_no_values_give_no_order(self):
        for scale in ("mixed", "none"):
            _, rows = rec.table(10, "SYNTH-X", seed=5, scale=scale)
            want = rec.expected(rows)
            self.assertEqual((want["order"], want["start"], want["abstained"]),
                             ([r["id"] for r in rows], [], True))


class RecordScorecardTests(unittest.TestCase):
    def test_the_local_application_has_no_record_defect_on_small_cases(self):
        result = card.records(sizes=(1, 3, 20))
        self.assertEqual(result["defects"], 0, result["defect_list"][:5])
        counts = by_name(result)
        for name in ("silent_omissions", "changed_values", "evidence_states", "order_and_starting_set",
                     "saved_drafts", "exported_rows", "cross_case_joins", "refused_inputs", "restart"):
            self.assertGreater(counts[name]["checked"], 0, name)
        self.assertNotIn("blinded_outcomes", counts)          # counted by the hosted scorecard, said so here
        self.assertIn("hosted", result["not_counted_here"])

    def test_a_changed_value_is_counted_as_a_defect(self):
        real = studio.describe

        def tampered(case, **kw):
            data = real(case, **kw)
            for row in data["rows"]:
                if row["binding_nm"] is not None:
                    row["binding_nm"] = round(row["binding_nm"] + 0.1, 3)
                    break
            return data
        with patch.object(studio, "describe", tampered):
            result = card.records(sizes=(3,))
        self.assertGreater(by_name(result)["changed_values"]["defects"], 0)

    def test_a_blank_shown_as_a_negative_is_counted_as_a_defect(self):
        real = studio.describe

        def tampered(case, **kw):
            data = real(case, **kw)
            for row in data["rows"]:
                unknown = row["evidence"]["by_state"]["unknown"]
                moved = [e for e in unknown if e["key"] == "expressed"]
                for e in moved:
                    unknown.remove(e)
                    row["evidence"]["by_state"]["measured"].append(dict(e, state="measured", call="negative"))
                    row["evidence"]["counts"]["unknown"] -= 1
                    row["evidence"]["counts"]["measured"] += 1
            return data
        with patch.object(studio, "describe", tampered):
            result = card.records(sizes=(20,))
        self.assertGreater(by_name(result)["evidence_states"]["defects"], 0)

    def test_an_order_that_ignores_the_file_on_ties_is_counted_as_a_defect(self):
        real = studio.describe

        def tampered(case, **kw):
            data = real(case, **kw)
            data["ordering"]["starting_set"] = list(reversed(data["ordering"]["starting_set"]))
            return data
        with patch.object(studio, "describe", tampered):
            result = card.records(sizes=(20,))
        self.assertGreater(by_name(result)["order_and_starting_set"]["defects"], 0)

    def test_a_dropped_target_is_counted_as_a_silent_omission(self):
        real = studio.describe

        def tampered(case, **kw):
            data = real(case, **kw)
            if len(data["rows"]) > 5:
                data["rows"].pop()
            return data
        with patch.object(studio, "describe", tampered):
            result = card.records(sizes=(20,))
        self.assertGreater(by_name(result)["silent_omissions"]["defects"], 0)


class RetrievalAndRankingTests(unittest.TestCase):
    def test_retrieval_reports_no_accuracy_figure_and_uses_no_generated_key(self):
        result = card.retrieval()
        self.assertFalse(result["accuracy_measured"])
        self.assertIn("not this library's score", result["statement"])
        key = result["human_reviewed_key"]
        self.assertTrue(key["required_by_policy"])
        self.assertEqual((key["questions_with_a_human_reviewed_key"], key["automated_or_generated_keys_used"]), (0, 0))
        for name in ("recall_at_5", "rank_of_first_relevant_passage", "citation_correctness", "false_answers",
                     "abstention_when_the_library_is_inadequate", "stance_and_sufficiency"):
            self.assertTrue(result["not_measured"][name].startswith("Not measured"), name)
        machine = result["measured_by_machine"]
        self.assertEqual(machine["repeatability"]["searches_repeated"], machine["repeatability"]["identical_answers"])
        self.assertEqual(machine["passages_listed_as_matches"]["below_the_floor_on_their_own"], 0)
        methods = machine["direction_filter"]["methods"]
        self.assertEqual(methods["passage"]["shown_passages_below_the_floor_on_their_own"], 0)
        self.assertGreater(methods["legacy"]["shown_passages_below_the_floor_on_their_own"], 0)   # the comparison
        self.assertEqual(result["weight_in_target_order"], 0)
        # No figure in the report is called accuracy, recall or precision.
        flat = str({k: v for k, v in result.items() if k != "not_measured"}).lower()
        for word in ("recall", "precision", "hit rate\": ", "accuracy\": 0."):
            self.assertNotIn(word, flat.replace("recall_at_5", ""), word)

    def test_ranking_is_binding_only_on_a_clean_install_and_quotes_the_one_evaluation_unchanged(self):
        result = card.ranking()
        checks = result["checks"]
        self.assertEqual(result["clean_install"]["real_model_status"], "absent")
        self.assertEqual(result["clean_install"]["learned_or_licensed_weight_files_tracked_in_git"], [])
        self.assertEqual(checks["order_unchanged_when_every_column_except_binding_is_redrawn"], checks["cases"])
        self.assertEqual(checks["starting_set_unchanged_when_every_column_except_binding_is_redrawn"], checks["cases"])
        self.assertEqual(checks["cases_where_a_learned_model_took_part_in_the_order"], 0)
        self.assertEqual(checks["coded_cases_offered_any_model_comparison"], 0)
        self.assertEqual(checks["synthetic_cases_whose_demonstration_is_labelled_synthetic"], checks["synthetic_cases"])
        zhao = result["the_one_learned_ranker_evaluation"]
        self.assertEqual((zhao["learned_top3_coverage"], zhao["binding_top3_coverage"], zhao["held_out_patients"]),
                         ("22 of 80", "20 of 80", 80))
        self.assertEqual((zhao["difference_percentage_points"], zhao["paired_95_interval_percentage_points"]),
                         (2.5, [-2.5, 7.5]))
        self.assertFalse(zhao["registered_bar_met"])
        self.assertFalse(zhao["rescored_for_this_report"])
        self.assertEqual(result["status_of_any_new_learned_model"], "insufficient data")

    def test_a_result_is_never_written_over(self):
        with tempfile.TemporaryDirectory() as d:
            card._write(d, "x.json", {"a": 1})
            with self.assertRaises(SystemExit):
                card._write(d, "x.json", {"a": 2})
            self.assertIn('"a": 1', (Path(d) / "x.json").read_text())


if __name__ == "__main__":
    unittest.main(verbosity=1)
