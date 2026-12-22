"""Testing a locked shortlist in a laboratory, and scoring only what the answers support.

    python tests/test_candidate_validation.py

Helios can put three candidates in front of a researcher. Whether that order found more than binding
alone on *their* case is a question only their laboratory answers, and answering it needs two files: a
coded manifest saying what to assay, and a blinded template to fill in. What is checked here is that
the two files stay separate, that the blinded one really is blinded, that the readout is refused unless
it is complete and consistent, and - the point of the whole exercise - that a comparison is reported
only where the assays support one.

The records are the shipped synthetic example under `tests/fixtures/processed/`. No researcher's files
appear here, and nothing in this suite contacts anything.
"""
import csv
import io
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))

import candidate_validation as validation                                        # noqa: E402
from test_processed_path import PathCase                                          # noqa: E402

ENDPOINT = "pre-existing T-cell recognition by IFN-g ELISPOT, any sample"
FILLED = {"tested": "yes", "call": "negative", "time_point": "baseline", "specimen_source": "blood",
          "assay": "IFN-g ELISPOT", "assay_definition": ">=50 SFC per 1e6 over background",
          "quality_flag": "ok", "prior_exposure": "none", "provenance": "run 2026-12-21, plate 4"}


def filled(template, calls, **common):
    """The template handed back, with a call per candidate. `calls` maps candidate id -> overrides."""
    rows = list(csv.DictReader(io.StringIO(template["text"])))
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\r\n")
    writer.writerow(template["columns"])
    for row in rows:
        answer = calls.get(row["candidate_id"])
        if answer is None:
            continue
        values = dict(FILLED, **common)
        values.update(answer if isinstance(answer, dict) else {"call": answer})
        writer.writerow([row["candidate_id"], row["target_id"], row["hla_allele"]]
                        + [values.get(c, "") for c in template["columns"][3:]])
    return out.getvalue()


class ValidationCase(PathCase):
    """One opened case, and the shorthand for walking it to a locked, assayed shortlist."""

    def setUp(self):
        super().setUp()
        self.opened = self.open_case()
        self.key = self.opened["local"]["key"]
        self.order = self.opened["ordering"]
        self.binding = list(self.order["starting_set"])
        self.rows = {c["candidate_id"]: c for c in self.ledger_of(self.key)["ledger"]["candidates"]}

    def target_of(self, cid):
        row = self.rows[cid]
        return (row["chromosome"], row["position"], row["reference"], row["alternate"])

    def state(self):
        return self.ok("GET", f"/api/vaccine-cases/{self.key}/validation")

    def lock(self, ids=None, **extra):
        body = {"candidate_ids": list(self.binding if ids is None else ids), "endpoint": ENDPOINT}
        body.update(extra)
        return self.ok("POST", f"/api/vaccine-cases/{self.key}/validation-lock", body)

    def refuse_lock(self, ids, **extra):
        body = {"candidate_ids": list(ids), "endpoint": ENDPOINT}
        body.update(extra)
        return self.refused("POST", f"/api/vaccine-cases/{self.key}/validation-lock", body)["error"]

    def report(self, text, **extra):
        return self.ok("POST", f"/api/vaccine-cases/{self.key}/validation-outcomes",
                       dict({"text": text}, **extra))

    def refuse_report(self, text, **extra):
        return self.refused("POST", f"/api/vaccine-cases/{self.key}/validation-outcomes",
                            dict({"text": text}, **extra))["error"]

    def swapped(self):
        """A shortlist a researcher reached by swapping one of the binding picks for another target."""
        taken = {self.target_of(c) for c in self.binding[:2]}
        for cid in self.order["order"]:
            if cid not in self.binding and self.target_of(cid) not in taken:
                return self.binding[:2] + [cid]
        raise AssertionError("the fixture has no fourth distinct target to swap in")


class BeforeTheLock(ValidationCase):
    """What a case says before a shortlist is frozen, and what it refuses to do."""

    def test_an_opened_case_is_not_frozen_and_has_no_manifest(self):
        state = self.state()
        self.assertFalse(state["frozen"])
        self.assertIsNone(state["recorded"])
        self.assertIsNone(state["manifest"])
        self.assertIsNone(state["outcomes"])
        self.assertIsNone(state["score"], "there is nothing to score before anything was assayed")
        self.assertEqual(state["versions"], [])

    def test_outcomes_are_refused_before_a_shortlist_is_locked(self):
        error = self.refuse_report("candidate_id,target_id,hla_allele,tested,call\nX,Y,Z,no,\n")
        self.assertIn("Lock a shortlist", error)
        self.assertFalse(self.state()["frozen"])

    def test_a_locked_shortlist_must_name_candidates_of_this_record(self):
        self.assertIn("not in the record", self.refuse_lock(self.binding[:2] + ["SYN-NOT-A-CANDIDATE"]))
        self.assertFalse(self.state()["frozen"], "a refused lock freezes nothing")

    def test_a_locked_shortlist_names_each_candidate_once(self):
        self.assertIn("once", self.refuse_lock([self.binding[0], self.binding[0], self.binding[1]]))

    def test_two_rows_of_one_mutation_are_not_a_shortlist_of_two_targets(self):
        pair = [c for c in self.order["order"]
                if self.target_of(c) == self.target_of(self.binding[1])]
        self.assertGreaterEqual(len(pair), 2, "the fixture no longer has a mutation on two rows")
        error = self.refuse_lock([self.binding[0]] + pair[:2])
        self.assertIn("same mutation", error)

    def test_an_empty_shortlist_is_refused(self):
        self.assertIn("shortlist", self.refused(
            "POST", f"/api/vaccine-cases/{self.key}/validation-lock", {"candidate_ids": []})["error"])


class TheTestingManifest(ValidationCase):
    """The coded file that says what to assay, and what it carries with it."""

    def setUp(self):
        super().setUp()
        self.locked = self.lock()
        self.manifest = self.locked["manifest"]

    def test_locking_freezes_the_shortlist_through_the_case_engine(self):
        self.assertTrue(self.locked["lock"]["frozen"])
        self.assertEqual(self.locked["lock"]["case_ranking"], self.binding)
        self.assertEqual(self.manifest["ranking_sha256"], self.locked["lock"]["ranking_sha256"])
        self.assertTrue(self.state()["frozen"])
        self.assertEqual(self.state()["frozen_inputs"]["changed"], False)

    def test_the_manifest_carries_both_selections_and_the_method_behind_the_comparator(self):
        chosen = self.manifest["selections"]
        self.assertEqual(chosen["locked_shortlist"], self.binding)
        self.assertEqual(chosen["binding_order_shortlist"], self.order["starting_set"])
        self.assertEqual(chosen["method_of_comparator"], self.order["method_label"])
        self.assertEqual(chosen["binder_threshold"], self.order["binder_threshold"])
        self.assertEqual(chosen["binding_scale"], self.order["scale"])

    def test_the_manifest_names_the_counterfactual_pool_it_did_not_choose(self):
        assayed = {r["candidate_id"] for r in self.manifest["to_assay"]}
        pool = {r["candidate_id"] for r in self.manifest["counterfactual_pool"]}
        self.assertEqual(assayed, set(self.binding) | set(self.order["starting_set"]))
        self.assertEqual(assayed | pool, set(self.rows))
        self.assertEqual(assayed & pool, set())
        self.assertIn("compare two orders", self.manifest["counterfactual_note"])

    def test_the_manifest_carries_no_peptide_sequence_and_says_where_it_belongs(self):
        self.assertTrue(self.manifest["contains_no_sequences"])
        text = json.dumps(self.manifest)
        for row in self.rows.values():
            for field, value in row.items():
                if "peptide" in field or "sequence" in field:
                    self.assertTrue(isinstance(value, str) and value)
                    self.assertNotIn(value, text, field)
        for row in self.manifest["to_assay"] + self.manifest["counterfactual_pool"]:
            self.assertFalse([k for k in row if "peptide" in k or "sequence" in k], row)
        self.assertIn("Helios sends", self.manifest["stays_local"])

    def test_each_assayable_row_keeps_its_target_predictor_and_units(self):
        for row in self.manifest["to_assay"]:
            source = self.rows[row["candidate_id"]]
            self.assertEqual(row["target_id"], "%s:%s %s>%s" % (
                source["chromosome"], source["position"], source["reference"], source["alternate"]))
            self.assertEqual(row["hla_allele"], source["allele"])
            self.assertEqual(row["predicted_affinity"], source["predicted_affinity"])
            self.assertEqual(row["predicted_affinity_units"], source["predicted_affinity_units"])
            self.assertEqual(row["predictor"], source["predictor"])

    def test_the_manifest_is_not_replaced_by_a_second_lock_of_a_different_shortlist(self):
        error = self.refuse_lock(self.swapped())
        self.assertIn("already frozen", error)
        self.assertEqual(self.state()["manifest"]["manifest_sha256"], self.manifest["manifest_sha256"])

    def test_locking_the_same_shortlist_again_returns_the_same_manifest(self):
        self.assertEqual(self.lock()["manifest"], self.manifest)


class ASwappedShortlist(ValidationCase):
    """When the researcher's three are not the product's three, both sets have to be assayable."""

    def test_a_swapped_shortlist_puts_both_orders_picks_in_the_file(self):
        mine = self.swapped()
        self.assertNotEqual(mine, self.binding)
        manifest = self.lock(mine)["manifest"]
        assayed = [r["candidate_id"] for r in manifest["to_assay"]]
        self.assertEqual(assayed[:3], mine)
        self.assertEqual(set(assayed), set(mine) | set(self.binding))
        self.assertGreater(len(assayed), 3, "the comparator's own pick has to be assayable too")
        self.assertEqual(manifest["selections"]["binding_order_shortlist"], self.binding)


class TheBlindedTemplate(ValidationCase):
    """The file that goes to the bench carries no prediction and no order."""

    def setUp(self):
        super().setUp()
        self.locked = self.lock()
        self.template = self.locked["template"]
        self.header = self.template["text"].splitlines()[0]

    def test_the_template_has_a_row_for_every_candidate_to_assay(self):
        rows = list(csv.DictReader(io.StringIO(self.template["text"])))
        self.assertEqual({r["candidate_id"] for r in rows},
                         {r["candidate_id"] for r in self.locked["manifest"]["to_assay"]})

    def test_the_rows_are_sorted_by_identifier_not_by_rank(self):
        rows = [r["candidate_id"] for r in csv.DictReader(io.StringIO(self.template["text"]))]
        self.assertEqual(rows, sorted(rows))
        self.assertNotEqual(rows, self.binding, "sorted by identifier, not in the order Helios proposed")

    def test_the_template_says_nothing_about_binding_rank_or_method(self):
        text = self.template["text"].lower()
        for leak in ("rank", "affinity", "predict", "score", "method", "nm", "place", "shortlist"):
            self.assertNotIn(leak, text, "the blinded template must not carry %r" % leak)
        for row in csv.DictReader(io.StringIO(self.template["text"])):
            self.assertEqual([row[c] for c in validation.TEMPLATE_COLUMNS[3:]],
                             [""] * (len(validation.TEMPLATE_COLUMNS) - 3))

    def test_the_template_asks_for_everything_that_cannot_be_recovered_later(self):
        for column in ("tested", "call", "time_point", "specimen_source", "assay", "assay_definition",
                       "quality_flag", "prior_exposure", "provenance"):
            self.assertIn(column, self.header)
        self.assertEqual(set(self.template["vocabulary"]),
                         {"tested", "call", "time_point", "specimen_source", "quality_flag",
                          "prior_exposure"})
        self.assertIn("tumor", self.template["vocabulary"]["specimen_source"])
        self.assertIn("blood", self.template["vocabulary"]["specimen_source"])

    def test_the_template_is_tied_to_its_manifest(self):
        self.assertEqual(self.template["manifest_sha256"],
                         self.locked["manifest"]["manifest_sha256"])


class ReadingOutcomesBack(ValidationCase):
    """Every row is validated before any row is stored, and a correction says why."""

    def setUp(self):
        super().setUp()
        self.locked = self.lock()
        self.template = self.locked["template"]
        self.all_negative = {c: "negative" for c in self.binding}

    def test_a_complete_readout_is_accepted_and_versioned(self):
        read = self.report(filled(self.template, self.all_negative))["outcomes"]
        self.assertEqual(read["version"], 1)
        self.assertEqual(len(read["records"]), len(self.locked["manifest"]["to_assay"]))
        self.assertTrue(all(r["tested"] for r in read["records"]))
        self.assertEqual(self.state()["versions"][0]["version"], 1)

    def test_an_untested_candidate_may_not_carry_a_call(self):
        text = filled(self.template, dict(self.all_negative,
                                          **{self.binding[0]: {"tested": "no", "call": "negative"}}))
        error = self.refuse_report(text)
        self.assertIn("untested candidate carries no call", error)
        self.assertIsNone(self.state()["outcomes"], "a refused file stores nothing")

    def test_a_tested_candidate_needs_a_call_an_assay_and_a_provenance(self):
        for missing, expect in (("call", "needs a call"), ("assay", "names the assay"),
                                ("provenance", "where its result came from")):
            text = filled(self.template, dict(self.all_negative,
                                              **{self.binding[1]: {missing: ""}}))
            self.assertIn(expect, self.refuse_report(text), missing)

    def test_a_value_outside_the_vocabulary_is_refused_rather_than_guessed_at(self):
        for column, value in (("specimen_source", "serum"), ("time_point", "later"),
                              ("quality_flag", "fine"), ("prior_exposure", "maybe"),
                              ("tested", "probably"), ("call", "responder")):
            text = filled(self.template, dict(self.all_negative, **{self.binding[0]: {column: value}}))
            self.assertIn(column if column != "call" else "call", self.refuse_report(text), column)

    def test_a_row_for_a_candidate_outside_the_manifest_is_refused_without_repeating_it(self):
        text = filled(self.template, self.all_negative)
        text += '"=cmd|calc",7:1 A>T,HLA-A*02:01,yes,positive,baseline,blood,E,d,ok,none,p,\r\n'
        error = self.refuse_report(text)
        self.assertIn("not in this manifest", error)
        self.assertNotIn("=cmd", error, "a value read from a file does not come back in a message")

    def test_two_rows_that_disagree_about_one_candidate_are_refused_not_resolved_by_order(self):
        text = filled(self.template, self.all_negative)
        body = text.splitlines()[1]
        text += body.replace(",negative,", ",positive,") + "\r\n"
        error = self.refuse_report(text)
        self.assertIn("two rows disagree", error)
        self.assertIn("never picks a winner by row order", error)

    def test_two_identical_rows_for_one_candidate_are_accepted_as_one(self):
        text = filled(self.template, self.all_negative)
        text += text.splitlines()[1] + "\r\n"
        read = self.report(text)["outcomes"]
        self.assertEqual(len({r["candidate_id"] for r in read["records"]}), len(read["records"]))

    def test_a_candidate_with_no_row_at_all_is_untested_not_negative(self):
        text = filled(self.template, {c: "negative" for c in self.binding[:2]})
        read = self.report(text)["outcomes"]
        absent = [r for r in read["records"] if r["candidate_id"] == self.binding[2]]
        self.assertEqual(len(absent), 1)
        self.assertFalse(absent[0]["tested"])
        self.assertIsNone(absent[0]["call"])
        self.assertIn("neither a positive nor a negative", absent[0]["note"])
        self.assertEqual(read["rows_absent_from_file"], [self.binding[2]])

    def test_the_same_file_twice_is_not_a_second_version(self):
        text = filled(self.template, self.all_negative)
        first = self.report(text)["outcomes"]
        again = self.report(text)
        self.assertTrue(again["outcomes"]["unchanged"])
        self.assertEqual(again["outcomes"]["version"], first["version"])
        self.assertEqual(again["versions"], 1)

    def test_a_correction_needs_an_explicit_reason_and_keeps_the_record_it_corrects(self):
        text = filled(self.template, self.all_negative)
        self.report(text)
        changed = filled(self.template, dict(self.all_negative, **{self.binding[0]: "positive"}))
        self.assertIn("needs an explicit reason", self.refuse_report(changed))
        self.assertEqual(len(self.state()["versions"]), 1, "nothing changed until a reason was given")
        corrected = self.report(changed, reason="plate 4 was re-read against the correct control")
        self.assertEqual(corrected["outcomes"]["version"], 2)
        self.assertEqual(corrected["outcomes"]["reason"],
                         "plate 4 was re-read against the correct control")
        versions = self.state()["versions"]
        self.assertEqual([v["version"] for v in versions], [1, 2])
        self.assertNotEqual(versions[0]["content_sha256"], versions[1]["content_sha256"])

    def test_an_empty_file_is_refused(self):
        self.assertIn("empty", self.refuse_report("   "))
        self.assertIn("header and no rows", self.refuse_report(
            ",".join(validation.TEMPLATE_COLUMNS) + "\n"))

    def test_outcomes_are_never_read_as_a_prediction_input(self):
        read = self.report(filled(self.template, self.all_negative))["outcomes"]
        self.assertIn("never read as a prediction input", read["note"])
        after = self.ok("GET", f"/api/vaccine-cases/{self.key}/studio")
        self.assertEqual(after["ordering"]["order"], self.order["order"],
                         "an imported outcome changes no order anywhere")
        self.assertEqual(after["ordering"]["starting_set"], self.order["starting_set"])


class WhatTheOutcomesSupport(ValidationCase):
    """The comparison is reported only where the assays can carry it."""

    def test_assaying_only_one_orders_picks_limits_the_claim_and_names_what_is_missing(self):
        mine = self.swapped()
        locked = self.lock(mine)
        only_mine = {c: "negative" for c in mine}
        only_mine[mine[0]] = "positive"
        score = self.report(filled(locked["template"], only_mine))["score"]
        missing = sorted(set(self.binding) - set(mine))
        self.assertFalse(score["comparable"])
        self.assertEqual(score["missing_counterfactual"], missing)
        self.assertEqual(score["claim"], validation.LIMITED)
        self.assertNotIn("difference", score, "a limited readout reports no difference")
        self.assertTrue(score["methods"]["locked_shortlist"]["any_positive"])
        self.assertEqual(score["methods"]["binding_order_shortlist"]["untested"], missing)

    def test_assaying_both_orders_picks_supports_the_comparison(self):
        mine = self.swapped()
        locked = self.lock(mine)
        everything = {c: "negative" for c in set(mine) | set(self.binding)}
        everything[mine[2]] = "positive"
        score = self.report(filled(locked["template"], everything))["score"]
        self.assertTrue(score["comparable"])
        self.assertEqual(score["missing_counterfactual"], [])
        self.assertEqual(score["claim"], validation.COMPARABLE)
        self.assertTrue(score["difference"]["locked_any_positive"])
        self.assertFalse(score["difference"]["binding_any_positive"])
        self.assertIn("not a measured improvement", score["difference"]["note"])

    def test_an_indeterminate_call_is_neither_a_positive_nor_a_negative(self):
        locked = self.lock()
        calls = dict({c: "negative" for c in self.binding}, **{self.binding[0]: "indeterminate"})
        score = self.report(filled(locked["template"], calls))["score"]
        found = score["methods"]["locked_shortlist"]
        self.assertEqual(found["indeterminate"], [self.binding[0]])
        self.assertNotIn(self.binding[0], found["positives"])
        self.assertNotIn(self.binding[0], found["negatives"])
        self.assertEqual(score["indeterminate"], 1)

    def test_an_untested_candidate_is_never_counted_as_a_negative(self):
        locked = self.lock()
        score = self.report(filled(locked["template"], {self.binding[0]: "positive"}))["score"]
        found = score["methods"]["locked_shortlist"]
        self.assertEqual(found["untested"], self.binding[1:])
        self.assertEqual(found["negatives"], [])
        self.assertEqual(score["tested_negative"], 0)
        self.assertEqual(score["untested"], 2)

    def test_a_case_with_no_positive_anywhere_is_still_a_result(self):
        locked = self.lock()
        score = self.report(filled(locked["template"], {c: "negative" for c in self.binding}))["score"]
        self.assertTrue(score["comparable"])
        self.assertFalse(score["methods"]["locked_shortlist"]["any_positive"])
        self.assertEqual(score["difference"]["locked_positives"], 0)

    def test_the_score_says_what_it_is_not_claiming(self):
        locked = self.lock()
        score = self.report(filled(locked["template"], {c: "negative" for c in self.binding}))["score"]
        joined = " ".join(score["not_claimed"]).lower()
        self.assertIn("not a treated patient", joined)
        self.assertIn("no response probability", joined)
        self.assertIn("one case cannot establish", joined)
        self.assertEqual(score["endpoint"], ENDPOINT)

    def test_a_readout_for_another_manifest_is_not_scored_against_this_one(self):
        locked = self.lock()
        read = validation.read_outcomes(filled(locked["template"], {c: "negative" for c in self.binding}),
                                        locked["manifest"])
        other = dict(locked["manifest"], manifest_sha256="0" * 64)
        with self.assertRaises(validation.Refused) as caught:
            validation.score(other, read)
        self.assertIn("different testing manifest", str(caught.exception))

    def test_blood_and_tumor_stay_distinguishable_in_the_stored_record(self):
        locked = self.lock()
        calls = {self.binding[0]: {"call": "positive", "specimen_source": "tumor"},
                 self.binding[1]: {"call": "negative", "specimen_source": "blood"}}
        read = self.report(filled(locked["template"], calls))["outcomes"]
        got = {r["candidate_id"]: r["specimen_source"] for r in read["records"]}
        self.assertEqual(got[self.binding[0]], "tumor")
        self.assertEqual(got[self.binding[1]], "blood")
        self.assertIsNone(got[self.binding[2]], "the one with no row has no specimen either")


class AcrossARestart(ValidationCase):
    """A manifest the researcher kept is re-attachable; a manifest from elsewhere is not."""

    def test_a_kept_manifest_is_re_attached_to_the_same_revision_and_lock(self):
        kept = self.lock()["manifest"]
        text = filled(self.lock()["template"], {c: "negative" for c in self.binding})
        project = self.ok("POST", "/api/project/save")
        self.ok("POST", "/api/project/clear")
        self.ok("POST", "/api/project/open", {"text": project["text"]})
        self.assertFalse(self.state()["frozen"], "a reopened project carries no freeze of its own")
        again = self.lock(manifest=kept)
        self.assertEqual(again["manifest"]["manifest_sha256"], kept["manifest_sha256"])
        score = self.report(text)["score"]
        self.assertEqual(score["manifest_sha256"], kept["manifest_sha256"])

    def reopened(self, kept):
        """The same records, opened again in a workspace that holds no manifest of its own."""
        project = self.ok("POST", "/api/project/save")
        self.ok("POST", "/api/project/clear")
        self.ok("POST", "/api/project/open", {"text": project["text"]})
        self.assertIsNone(self.state()["manifest"])
        return kept

    def test_a_manifest_from_another_revision_is_refused(self):
        kept = self.reopened(dict(self.lock()["manifest"], ledger_sha256="0" * 64))
        self.assertIn("different evidence revision", self.refuse_lock(self.binding, manifest=kept))

    def test_a_manifest_from_another_lock_is_refused(self):
        kept = self.reopened(dict(self.lock()["manifest"], ranking_sha256="0" * 64))
        self.assertIn("different locked shortlist", self.refuse_lock(self.binding, manifest=kept))

    def test_something_that_is_not_a_manifest_is_refused(self):
        self.reopened(None)
        self.assertIn("not a Helios testing manifest",
                      self.refuse_lock(self.binding, manifest={"profile": "something-else"}))


class NothingIsCollected(unittest.TestCase):
    """The parts of this that are deliberately switched off, and stay off."""

    def test_the_contribution_process_is_disabled_and_says_what_it_waits_on(self):
        self.assertFalse(validation.CONTRIBUTION["enabled"])
        waits = " ".join(validation.CONTRIBUTION["waits_on"]).lower()
        self.assertIn("permission", waits)
        self.assertIn("institutional authorization", waits)
        self.assertIn("independent review", waits)
        meanwhile = " ".join(validation.CONTRIBUTION["meanwhile"]).lower()
        self.assertIn("no collection endpoint and no telemetry", meanwhile)
        self.assertIn("no model weight is fitted", meanwhile)

    def test_a_vaccine_induced_endpoint_is_specified_and_not_quietly_allowed(self):
        induced = validation.induced_requirements()
        self.assertIn("after vaccination", induced["endpoint"])
        self.assertIn("pre-existing recognition", induced["distinct_from"])
        self.assertIn("baseline", " ".join(induced["requires"]))
        self.assertEqual(set(induced["separates"]) - {"why"}, {"newly_detected", "amplified"})
        self.assertIn("single time point", induced["refused_without"])

    def test_the_module_opens_no_connection_and_reads_no_file_of_its_own(self):
        source = (ROOT / "src" / "candidate_validation.py").read_text(encoding="utf-8")
        for forbidden in ("import urllib", "import socket", "import requests", "open(", "Path("):
            self.assertNotIn(forbidden, source, forbidden)


if __name__ == "__main__":
    unittest.main(verbosity=2)
