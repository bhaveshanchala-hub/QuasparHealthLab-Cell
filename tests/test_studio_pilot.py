"""Tests for the Helios Studio pilot instrument (src/studio_pilot.py).

These check the properties that make the pilot trustworthy rather than merely present:

* the committed answer key is what the current code derives, so it cannot silently go stale;
* no participant-facing file carries an answer, and the instrument itself ships to nobody;
* the counterbalance is what the plan says it is;
* the scorer refuses to score before registration, refuses an empty file, and refuses to pass a
  rehearsal off as a result;
* `decide` says `incomplete` while the pilot has not been run — which is the state it is in.

Run directly: python -I tests/test_studio_pilot.py
"""

import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import studio_pilot as sp  # noqa: E402

PLAN_DIR = ROOT / "experiments" / "studio-pilot-1"
PARTICIPANT_DIR = ROOT / "docs" / "pilot" / "studio" / "participant"
COORDINATOR_DIR = ROOT / "docs" / "pilot" / "studio" / "coordinator"


def _plan():
    return json.loads((PLAN_DIR / "plan.json").read_text(encoding="utf-8"))


class TheCommittedKeyIsWhatTheCodeDerives(unittest.TestCase):
    def test_the_answer_key_on_disk_matches_a_fresh_derivation(self):
        committed = json.loads((PLAN_DIR / "answer-key.json").read_text(encoding="utf-8"))
        self.assertEqual(committed, sp.key(),
                         "experiments/studio-pilot-1/answer-key.json is stale — regenerate it "
                         "with `python -I src/studio_pilot.py key` BEFORE registering the plan")

    def test_the_key_is_derived_from_the_real_studio_code(self):
        # Not a hand-written table: the starting set must be what qhl_studio actually orders.
        key = sp.key()["cases"]["A"]
        self.assertEqual(key["starting_set"], ["A1", "A2", "A3"])
        self.assertEqual(key["binder_threshold"], 500.0)
        self.assertFalse(key["model_used"], "no learned model may take part in the pilot ordering")

    def test_both_cases_still_carry_the_planted_file_problem(self):
        for case in ("A", "B"):
            problem = sp.key()["cases"][case]["file_problem"]
            self.assertIsNotNone(problem, f"case {case} no longer refuses its duplicate row")
            self.assertIn("tcell.csv", problem)

    def test_post_vaccination_and_killing_are_absent_for_every_target(self):
        for case in ("A", "B"):
            absent = sp.key()["cases"][case]["absent_for_every_target"]
            self.assertEqual(sorted(absent), ["post-vaccination response", "tumour-cell killing"])


class NoAnswerReachesAParticipant(unittest.TestCase):
    def test_the_answer_key_is_not_in_the_participant_folder(self):
        names = [p.name for p in PARTICIPANT_DIR.iterdir()]
        self.assertFalse([n for n in names if "answer-key" in n or "key.json" in n], names)

    def test_no_participant_file_states_an_expected_answer(self):
        # The one place a key could leak is a statement printed next to its answer.
        for path in sorted(PARTICIPANT_DIR.glob("*.md")):
            text = path.read_text(encoding="utf-8")
            for case in sp.CASES:
                for statement in sp.STATEMENTS[case]:
                    if statement["text"] not in text:
                        continue
                    line = next(ln for ln in text.splitlines() if statement["text"] in ln)
                    tail = line.split(statement["text"], 1)[1].lower()
                    for answer in ("true", "false", "cannot tell"):
                        self.assertNotIn(
                            answer, tail,
                            f"{path.name} prints an answer beside {statement['id']}")

    def test_no_participant_file_names_a_reading_under_test(self):
        readings = {s["reads"] for c in sp.CASES for s in sp.STATEMENTS[c] if s["reads"]}
        for path in sorted(PARTICIPANT_DIR.glob("*.md")):
            text = path.read_text(encoding="utf-8").lower()
            for reading in readings:
                self.assertNotIn(reading.lower(), text,
                                 f"{path.name} tells the participant what we are looking for")

    def test_the_instrument_is_excluded_from_both_participant_packages(self):
        for name in ("pilot/make_pilot_package.py", "pilot/build_studio.py"):
            text = (ROOT / name).read_text(encoding="utf-8")
            self.assertIn("src/studio_pilot.py", text,
                          f"{name} must exclude the instrument, which holds the answers")


class TheTaskCardsMatchTheInstrument(unittest.TestCase):
    def test_each_card_prints_exactly_the_statements_of_its_case_and_arm(self):
        for case in sorted(sp.CASES):
            for arm in ("studio", "manual"):
                card = (PARTICIPANT_DIR / f"task-case-{case}-{arm}.md").read_text(encoding="utf-8")
                for statement in sp.STATEMENTS[case]:
                    present = statement["text"] in card
                    self.assertEqual(present, arm in statement["arms"],
                                     f"{statement['id']} on the {case}/{arm} card: {present}")

    def test_each_card_prints_the_probe_questions_of_its_case(self):
        for case in sorted(sp.CASES):
            questions = [q["question"] for q in sp.probe_questions(case).values()]
            for arm in ("studio", "manual"):
                card = (PARTICIPANT_DIR / f"task-case-{case}-{arm}.md").read_text(encoding="utf-8")
                for question in questions:
                    self.assertIn(question, card)

    def test_no_card_mixes_the_two_cases(self):
        for case, other in (("A", "B"), ("B", "A")):
            for arm in ("studio", "manual"):
                card = (PARTICIPANT_DIR / f"task-case-{case}-{arm}.md").read_text(encoding="utf-8")
                for statement in sp.STATEMENTS[other]:
                    self.assertNotIn(statement["text"], card)


class TheCounterbalanceIsBalanced(unittest.TestCase):
    def test_four_participants_cross_arm_order_with_case_order(self):
        rows = sp.sequences(4)["assignment"]
        self.assertEqual(len(rows), 4)
        firsts = {(row["first"]["arm"], row["first"]["case"]) for row in rows}
        self.assertEqual(firsts, {("studio", "A"), ("manual", "A"),
                                  ("studio", "B"), ("manual", "B")})

    def test_every_participant_sees_both_cases_in_different_arms(self):
        for row in sp.sequences(8)["assignment"]:
            self.assertNotEqual(row["first"]["case"], row["second"]["case"])
            self.assertNotEqual(row["first"]["arm"], row["second"]["arm"])

    def test_a_count_that_is_not_a_multiple_of_four_is_reported_as_unbalanced(self):
        self.assertTrue(sp.sequences(8)["balanced"])
        self.assertFalse(sp.sequences(5)["balanced"])

    def test_the_plan_lists_the_same_sequences(self):
        self.assertEqual(_plan()["design"]["sequences"], sp.SEQUENCES)


class TheScorerRefusesWhatItShould(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp())

    def _obs(self, rows):
        path = self.dir / "obs.csv"
        lines = ["participant,arm,case,statement,answer"] + [",".join(r) for r in rows]
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return path

    def test_an_empty_observations_file_is_refused(self):
        path = self._obs([])
        with self.assertRaises(sp.PilotRefused):
            sp.score(sp.read_observations(path), PLAN_DIR, rehearsal=True)

    def test_scoring_is_refused_while_the_plan_is_unregistered(self):
        rows = [("P1", "studio", "A", "A-I1", "true")]
        with self.assertRaises(sp.PilotRefused):
            sp.score(sp.read_observations(self._obs(rows)), PLAN_DIR)

    def test_a_studio_only_statement_cannot_be_marked_in_the_manual_arm(self):
        with self.assertRaises(sp.PilotRefused) as caught:
            sp.read_observations(self._obs([("P1", "manual", "A", "A-I4", "false")]))
        self.assertIn("A-I4", str(caught.exception))

    def test_an_unknown_statement_is_refused_by_name(self):
        with self.assertRaises(sp.PilotRefused) as caught:
            sp.read_observations(self._obs([("P1", "studio", "A", "A-I9", "false")]))
        self.assertIn("A-I9", str(caught.exception))

    def test_an_answer_outside_the_three_marks_is_refused(self):
        with self.assertRaises(sp.PilotRefused):
            sp.read_observations(self._obs([("P1", "studio", "A", "A-I1", "probably")]))

    def test_comment_and_blank_lines_in_the_template_are_skipped(self):
        path = self.dir / "obs.csv"
        path.write_text("participant,arm,case,statement,answer\n"
                        "# a note the coordinator left in,,,,\n"
                        "\n"
                        "P1,studio,A,A-I1,cannot tell\n", encoding="utf-8")
        self.assertEqual(len(sp.read_observations(path)), 1)


class ARehearsalIsNeverAResult(unittest.TestCase):
    def setUp(self):
        self.dir = Path(tempfile.mkdtemp())
        rows = [("P1", "studio", "A", s["id"], "false") for s in sp.STATEMENTS["A"]
                if "studio" in s["arms"]]
        path = self.dir / "obs.csv"
        path.write_text("\n".join(["participant,arm,case,statement,answer"]
                                  + [",".join(r) for r in rows]) + "\n", encoding="utf-8")
        self.observations = sp.read_observations(path)

    def test_rehearsal_output_is_stamped_and_says_no_researcher_took_part(self):
        result = sp.score(self.observations, PLAN_DIR, rehearsal=True, resamples=50)
        self.assertTrue(result["rehearsal"])
        self.assertFalse(result["researcher_data"])
        self.assertIn("warning", result)

    def test_a_rehearsal_may_not_be_written_to_the_registered_result_path(self):
        # The CLI guards this; the guard is the thing under test.
        source = (ROOT / "src" / "studio_pilot.py").read_text(encoding="utf-8")
        self.assertIn("result.json", source)
        self.assertRegex(source, r"rehearsal[\s\S]{0,400}result\.json")

    def test_a_rehearsal_still_counts_participants_rather_than_answers(self):
        result = sp.score(self.observations, PLAN_DIR, rehearsal=True, resamples=50)
        arm = result["arms"]["studio"]
        self.assertEqual(arm["participants"], 1)
        self.assertEqual(len(arm["per_participant"]), 1)


class TheBootstrapResamplesPeople(unittest.TestCase):
    def test_one_participant_gives_a_bound_no_narrower_than_their_own_rate(self):
        upper = sp.cluster_bootstrap_upper([(6, 6)], resamples=200)
        self.assertEqual(upper, 1.0)

    def test_identical_participants_give_a_bound_equal_to_the_shared_rate(self):
        upper = sp.cluster_bootstrap_upper([(1, 6)] * 8, resamples=200)
        self.assertAlmostEqual(upper, 1 / 6, places=3)

    def test_no_participants_gives_no_bound(self):
        self.assertIsNone(sp.cluster_bootstrap_upper([], resamples=200))


class TheDecisionRuleIsTheRegisteredOne(unittest.TestCase):
    def test_an_empty_pilot_is_incomplete_not_passing(self):
        empty = {"arms": {"studio": {"participants": 0, "scored_for_misinterpretation": 0,
                                     "misinterpretation_rate": None, "upper_95_bound": None}}}
        self.assertEqual(sp.decide(empty, _plan())["outcome"], "incomplete")

    def test_the_committed_result_record_says_the_pilot_has_not_been_run(self):
        result = json.loads((PLAN_DIR / "result.json").read_text(encoding="utf-8"))
        self.assertFalse(result["run"])
        self.assertEqual(result["participants"], 0)
        self.assertEqual(result["decision"], "incomplete")

    def test_too_few_scored_statements_is_incomplete_even_with_enough_people(self):
        thin = {"arms": {"studio": {"participants": 8, "scored_for_misinterpretation": 10,
                                    "misinterpretation_rate": 0.0, "upper_95_bound": 0.0}}}
        self.assertEqual(sp.decide(thin, _plan())["outcome"], "incomplete")

    def test_a_clean_result_proceeds_and_names_the_coordinator_checks(self):
        clean = {"arms": {"studio": {"participants": 8, "scored_for_misinterpretation": 48,
                                     "misinterpretation_rate": 0.0, "upper_95_bound": 0.05}}}
        decision = sp.decide(clean, _plan())
        self.assertEqual(decision["outcome"], "proceed")
        self.assertTrue(decision.get("coordinator_must_confirm"))

    def test_a_high_rate_stops_and_fixes(self):
        bad = {"arms": {"studio": {"participants": 8, "scored_for_misinterpretation": 48,
                                   "misinterpretation_rate": 0.40, "upper_95_bound": 0.55}}}
        self.assertEqual(sp.decide(bad, _plan())["outcome"], "stop and fix")

    def test_a_borderline_result_revises_rather_than_proceeds(self):
        borderline = {"arms": {"studio": {"participants": 8,
                                          "scored_for_misinterpretation": 48,
                                          "misinterpretation_rate": 0.05,
                                          "upper_95_bound": 0.30}}}
        self.assertEqual(sp.decide(borderline, _plan())["outcome"], "revise")

    def test_the_plan_and_the_code_agree_on_the_thresholds(self):
        rule = _plan()["decision_rule"]
        clean = {"arms": {"studio": {
            "participants": rule["minimum_participants"],
            "scored_for_misinterpretation": rule["minimum_scored_probes"],
            "misinterpretation_rate": rule["proceed_point_estimate_at_most"],
            "upper_95_bound": rule["proceed_upper_bound_at_most"]}}}
        self.assertEqual(sp.decide(clean, _plan())["outcome"], "proceed")


class TheRegistrationGateIsReal(unittest.TestCase):
    def test_the_plan_is_not_registered_in_the_repository(self):
        problems = sp.registration_problems()
        self.assertTrue(problems, "the committed plan must ship unregistered")

    def test_registration_covers_the_plan_the_key_and_the_prose(self):
        self.assertEqual(sorted(sp.REGISTERED_FILES),
                         ["answer-key.json", "plan.json", "plan.md"])
        for name in sp.REGISTERED_FILES:
            self.assertTrue((PLAN_DIR / name).is_file(), name)


class TheDesignRecordIsHonest(unittest.TestCase):
    def test_the_operating_characteristics_are_marked_synthetic(self):
        design = json.loads(
            (PLAN_DIR / "design-operating-characteristics.json").read_text(encoding="utf-8"))
        self.assertTrue(design["synthetic"])
        self.assertIn("No researcher took part", design["about"])

    def test_the_design_was_measured_at_the_pilot_s_real_size(self):
        design = json.loads(
            (PLAN_DIR / "design-operating-characteristics.json").read_text(encoding="utf-8"))
        studio_scored = sum(1 for s in sp.STATEMENTS["A"]
                            if s["unsafe"] and "studio" in s["arms"])
        self.assertEqual(design["scored_statements_each"], studio_scored,
                         "each participant uses Studio on one case, so the simulation must use "
                         "one case's worth of scored statements")
        self.assertEqual(design["thresholds"], {
            k: v for k, v in _plan()["decision_rule"].items()
            if k in ("proceed_point_estimate_at_most", "proceed_upper_bound_at_most",
                     "stop_point_estimate_above")})

    def test_the_rule_rejects_a_badly_misread_product(self):
        measured = sp.operating_characteristics(rates=(0.35,), participants=8, probes=6,
                                                reps=60, resamples=60)
        self.assertEqual(measured["by_true_rate"]["0.35"]["share_proceed"], 0.0)


class ThePlanSaysWhatItCannotShow(unittest.TestCase):
    def test_the_plan_refuses_a_time_saving_and_an_efficacy_claim(self):
        text = (PLAN_DIR / "plan.md").read_text(encoding="utf-8").lower()
        self.assertIn("no time saving", text)
        self.assertIn("nothing about vaccines", text)
        self.assertIn("negative", text)

    def test_the_coordinator_guide_forbids_presenting_a_rehearsal_as_a_result(self):
        text = (COORDINATOR_DIR / "scoring-guide.md").read_text(encoding="utf-8").lower()
        self.assertIn("never present rehearsal output as a result", text)

    def test_no_pilot_document_promises_a_researcher_has_been_contacted(self):
        for path in sorted((PLAN_DIR).glob("*.md")) + sorted(COORDINATOR_DIR.glob("*.md")):
            text = path.read_text(encoding="utf-8").lower()
            self.assertNotIn("participants reported", text, path.name)
            self.assertNotIn("researchers told us", text, path.name)


if __name__ == "__main__":
    unittest.main(verbosity=2)
