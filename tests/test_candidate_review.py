"""Three targets, side by side: what a comparison shows, and what it refuses to show.

    python tests/test_candidate_review.py

The comparison answers "which three targets should a researcher review first?" from the reconciliation
record stored with one evidence revision. These tests hold it to the things that make that answer
trustworthy rather than merely present:

  * a target is a distinct variant, so three transcripts or alleles of one variant are one target with
    its rows inside it, never three targets that happen to agree, and no row is dropped to achieve that
  * predicted and measured stay apart: an affinity and a percentile are two quantities in two units, and
    neither is a measurement of presentation, recognition or killing
  * an assay this profile cannot read is reported as absent, never as a negative result
  * a reported zero stays a zero, and an absent value reads "not reported in these files"
  * DNA counts name their sample, and a blood normal is said to be blood
  * the order explained is the order the case already uses, with no learned model in it
  * fewer than three qualifying targets leaves the remaining slots empty and says why
  * the comparison is built from the verified ledger, and a case with no record is refused, not faked

The required demonstration from the shipped fixture is a test here: the 41 nM and 72 nM candidates, the
gene-level expression they share, the variant-specific RNA one of them has and the other does not, and
the third row's reported zero.
"""
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))

import candidate_review as review                                                # noqa: E402
import processed_intake as processed                                             # noqa: E402
from test_processed_path import PathCase, ROLES, manifest, shipped               # noqa: E402

FIXTURES = ROOT / "tests" / "fixtures" / "processed"
FILES = {role: (FIXTURES / name).read_bytes() for role, name in (
    (processed.VCF, "paired.vcf"), (processed.RNA, "expression.csv"),
    (processed.MANIFEST, "case.json"), (processed.EPITOPES, "results.all_epitopes.tsv"))}

# The five measured assays a researcher weighing a candidate would want, none of which this input
# profile reads. They are named here rather than imported so the test states its own expectation.
MEASURED_ASSAYS = ("surface_presentation", "t_cell_recognition", "tumor_recognition", "killing",
                   "post_vaccination")


def ledger_of_fixture():
    """The reconciliation record of the shipped fixture, shaped as the workspace stores it."""
    out = processed.reconcile(dict(FILES))
    answers = manifest()
    stored = dict(out)
    stored["manifest"] = {**{k: v for k, v in out["manifest"].items()}, **{
        "patient": answers["patient"], "specimen": answers["specimen"],
        "tumor_dna": answers["tumor_dna"], "normal_dna": answers["normal_dna"],
        "normal_source": answers["normal_source"], "tumor_rna": answers["tumor_rna"],
        "build": answers["build"], "predictor": answers["predictor"],
        "predictor_version": answers["predictor_version"],
        "binding_units": answers["binding_units"], "time_point": answers["time_point"]}}
    return stored


def by_affinity(ledger, wanted):
    """The candidate whose reported affinity is exactly this, as the record wrote it."""
    found = [c for c in ledger["candidates"] if str(c.get("predicted_affinity")) == wanted]
    assert len(found) == 1, f"{wanted}: {[c.get('predicted_affinity') for c in ledger['candidates']]}"
    return found[0]


class TheShippedFixture(unittest.TestCase):
    """The rows the demonstration is built on read the way the specification describes them."""

    def setUp(self):
        self.ledger = ledger_of_fixture()

    def test_the_two_candidates_the_demonstration_names_are_in_the_record(self):
        strong, weaker = by_affinity(self.ledger, "41"), by_affinity(self.ledger, "72")
        self.assertNotEqual(review.target_key(strong), review.target_key(weaker))
        self.assertEqual(strong["gene"], weaker["gene"])

    def test_a_candidate_with_no_reported_affinity_is_in_the_record_too(self):
        unscored = [c for c in self.ledger["candidates"]
                    if c.get("predicted_affinity") in (None, "")]
        self.assertTrue(unscored, "the fixture should carry a row with no predicted affinity")


class TheRequiredDemonstration(unittest.TestCase):
    """BUILD.md's demonstration, as a permanent test rather than a screenshot.

    The 41 nM prediction is the stronger one and its variant-specific RNA is missing; the 72 nM
    candidate reports a fraction of 0.25 at depth 40. Both facts, and their sources, must be on screen,
    and neither candidate has thereby been shown to raise a response.
    """

    def setUp(self):
        self.ledger = ledger_of_fixture()
        self.strong = by_affinity(self.ledger, "41")
        self.weaker = by_affinity(self.ledger, "72")
        self.out = review.compare(self.ledger,
                                  [self.strong["candidate_id"], self.weaker["candidate_id"]])
        self.a, self.b = self.out["targets"][0], self.out["targets"][1]

    def test_the_stronger_prediction_is_the_one_asked_for_first(self):
        self.assertEqual(self.a["asked_for"], self.strong["candidate_id"])
        self.assertEqual(self.a["predicted"]["rows"][0]["affinity"]["value"], "41")
        self.assertEqual(self.b["predicted"]["rows"][0]["affinity"]["value"], "72")

    def test_both_targets_share_the_same_gene_level_expression(self):
        self.assertEqual(self.a["variant"]["gene"], self.b["variant"]["gene"])
        self.assertEqual(self.a["rna"]["gene_level"]["value"],
                         self.b["rna"]["gene_level"]["value"])
        self.assertEqual(self.a["rna"]["gene_level"]["units"], self.b["rna"]["gene_level"]["units"])
        self.assertTrue(self.a["rna"]["gene_level"]["reported"])

    def test_the_stronger_prediction_has_no_variant_specific_rna_and_says_so(self):
        variant = self.a["rna"]["variant_specific"]
        self.assertFalse(variant["reported"])
        self.assertFalse(variant["depth"]["reported"])
        self.assertFalse(variant["fraction"]["reported"])
        self.assertEqual(variant["text"], review.NOT_REPORTED)
        self.assertIn("variant-specific RNA depth and fraction", self.a["missing"])

    def test_the_other_target_reports_a_fraction_of_its_own_depth(self):
        variant = self.b["rna"]["variant_specific"]
        self.assertTrue(variant["reported"])
        self.assertEqual(variant["depth"]["value"], "40")
        self.assertEqual(variant["fraction"]["value"], "0.25")
        self.assertEqual(variant["text"], "0.25 of 40 reads carry the variant")

    def test_each_reading_names_the_file_and_row_it_came_from(self):
        self.assertIsNotNone(self.b["rna"]["variant_specific"]["source"])
        self.assertIsNotNone(self.b["rna"]["gene_level"]["source"])
        self.assertIsNotNone(self.b["dna"]["source"])
        for target in (self.a, self.b):
            self.assertIsNotNone(target["predicted"]["rows"][0]["affinity"]["source"])

    def test_no_reading_claims_either_target_would_raise_a_response(self):
        for target in (self.a, self.b):
            keys = {a["key"] for a in target["not_in_this_profile"]}
            self.assertEqual(keys, set(MEASURED_ASSAYS))
            for assay in target["not_in_this_profile"]:
                # Each says what the assay would be and that this profile does not read it. None of
                # them is written as a result, and none says negative.
                self.assertIn("this profile reads", assay["why"].lower())
                self.assertNotIn("negative", assay["why"].lower())

    def test_a_reported_zero_fraction_stays_a_zero(self):
        # The third row of the fixture reports a variant RNA fraction of 0 at a real depth. Zero is a
        # measurement, and it must not be folded into "not reported".
        zero = [c for c in self.ledger["candidates"]
                if str(c.get("variant_rna_fraction")) == "0"]
        self.assertTrue(zero, "the fixture should carry a reported zero fraction")
        out = review.compare(self.ledger, [zero[0]["candidate_id"]])
        variant = out["targets"][0]["rna"]["variant_specific"]
        self.assertTrue(variant["reported"])
        self.assertTrue(variant["fraction"]["reported"])
        self.assertEqual(variant["fraction"]["value"], "0")
        self.assertNotEqual(variant["text"], review.NOT_REPORTED)
        self.assertNotIn("variant-specific RNA depth and fraction", out["targets"][0]["missing"])


class ATargetIsAVariant(unittest.TestCase):
    """Rows of one variant are one assay target, and every one of them is still shown."""

    def setUp(self):
        self.ledger = ledger_of_fixture()
        groups = {}
        for row in self.ledger["candidates"]:
            groups.setdefault(review.target_key(row), []).append(row)
        self.shared = [rows for rows in groups.values() if len(rows) > 1]

    def test_the_fixture_carries_one_variant_with_two_candidate_rows(self):
        self.assertTrue(self.shared, "the fixture should carry two alleles of one variant")

    def test_two_alleles_of_one_variant_make_one_target_not_two(self):
        rows = self.shared[0]
        out = review.compare(self.ledger, [r["candidate_id"] for r in rows])
        self.assertEqual(len(out["targets"]), 1)
        self.assertEqual(len(out["merged"]), len(rows) - 1)
        self.assertIn("already in the comparison", out["merged"][0]["why"])

    def test_the_folded_rows_are_kept_inside_the_target_they_belong_to(self):
        rows = self.shared[0]
        out = review.compare(self.ledger, [rows[0]["candidate_id"]])
        target = out["targets"][0]
        self.assertEqual(set(target["candidate_ids"]), {r["candidate_id"] for r in rows})
        self.assertEqual(len(target["all_rows_for_this_target"]), len(rows))
        self.assertEqual({r["allele"] for r in target["all_rows_for_this_target"]},
                         {r["allele"] for r in rows})

    def test_one_variant_reports_its_tumour_measurements_once(self):
        rows = self.shared[0]
        out = review.compare(self.ledger, [rows[0]["candidate_id"]])
        target = out["targets"][0]
        self.assertEqual(target["dna"]["tumor_alt_reads"], rows[0]["tumor_dna_alt_reads"])
        self.assertEqual(target["rna"]["gene_level"]["value"],
                         None if rows[0].get("gene_expression") in (None, "")
                         else str(rows[0]["gene_expression"]))


class PredictedIsNotMeasured(unittest.TestCase):
    def setUp(self):
        self.ledger = ledger_of_fixture()
        self.out = review.compare(self.ledger, [by_affinity(self.ledger, "72")["candidate_id"]])
        self.target = self.out["targets"][0]

    def test_an_affinity_and_a_percentile_are_two_readings_in_two_units(self):
        row = self.target["predicted"]["rows"][0]
        self.assertNotEqual(row["affinity"]["units"], row["percentile"]["units"])
        self.assertEqual(row["affinity"]["units"], "nM")
        self.assertIn("two different quantities", self.target["predicted"]["note"])

    def test_the_predictor_and_its_version_travel_with_the_prediction(self):
        self.assertEqual(self.target["predicted"]["predictor"], manifest()["predictor"])
        self.assertEqual(self.target["predicted"]["predictor_version"],
                         manifest()["predictor_version"])

    def test_no_measured_assay_of_presentation_or_recognition_is_claimed(self):
        text = json.dumps(self.target, default=str).lower()
        self.assertNotIn("\"negative\"", text)
        for assay in self.target["not_in_this_profile"]:
            self.assertIn(assay["key"], MEASURED_ASSAYS)


class TheSamplesAreNamed(unittest.TestCase):
    def setUp(self):
        self.ledger = ledger_of_fixture()
        self.target = review.compare(
            self.ledger, [by_affinity(self.ledger, "72")["candidate_id"]])["targets"][0]

    def test_tumour_and_matched_normal_counts_each_name_their_own_sample(self):
        dna = self.target["dna"]
        self.assertEqual(dna["tumor_sample"], manifest()["tumor_dna"])
        self.assertEqual(dna["normal_sample"], manifest()["normal_dna"])
        self.assertNotEqual(dna["tumor_sample"], dna["normal_sample"])

    def test_a_blood_normal_is_said_to_be_blood(self):
        dna = self.target["dna"]
        self.assertEqual(dna["normal_source"], "blood_cell_dna")
        self.assertEqual(dna["normal_source_text"], "blood cell DNA")
        self.assertIn("blood cell DNA", dna["note"])

    def test_one_case_is_one_specimen_and_the_target_says_which(self):
        self.assertEqual(self.target["patient"], manifest()["patient"])
        self.assertEqual(self.target["specimen"], manifest()["specimen"])


class TheOrderIsTheOrderTheCaseUses(unittest.TestCase):
    def setUp(self):
        self.ledger = ledger_of_fixture()

    def test_the_rule_is_named_and_no_learned_model_is_in_it(self):
        out = review.compare(self.ledger, [by_affinity(self.ledger, "41")["candidate_id"]])
        order = out["targets"][0]["ordering"]
        self.assertEqual(order["rule"], "predicted affinity, strongest first")
        self.assertIsNone(order["model"])
        self.assertIn("No learned model", order["model_text"])
        self.assertEqual(order["units"], "nM")

    def test_the_strongest_prediction_of_the_case_is_first_in_that_order(self):
        scored = sorted(c for c in (str(r.get("predicted_affinity")) for r in self.ledger["candidates"])
                        if c not in ("None", ""))
        self.assertTrue(scored)
        best = min(int(v) for v in scored)
        row = by_affinity(self.ledger, str(best))
        order = review.compare(self.ledger, [row["candidate_id"]])["targets"][0]["ordering"]
        self.assertEqual(order["place"], 1)
        self.assertFalse(order["unranked"])

    def test_a_row_with_no_affinity_has_no_place_rather_than_the_last_place(self):
        unscored = [c for c in self.ledger["candidates"]
                    if c.get("predicted_affinity") in (None, "")][0]
        order = review.compare(self.ledger, [unscored["candidate_id"]])["targets"][0]["ordering"]
        self.assertTrue(order["unranked"])
        self.assertIsNone(order["place"])
        self.assertIsNone(order["strongest_prediction"])
        self.assertIn("no place in the binding order", order["text"])


class FewerThanThree(unittest.TestCase):
    def setUp(self):
        self.ledger = ledger_of_fixture()

    def test_an_empty_shortlist_says_so_instead_of_showing_nothing(self):
        out = review.compare(self.ledger, [])
        self.assertEqual(out["targets"], [])
        self.assertEqual(out["slots_empty"], review.SLOTS)
        self.assertIn("No targets were chosen yet", out["why_empty"])

    def test_one_chosen_target_leaves_two_slots_and_explains_them(self):
        out = review.compare(self.ledger, [by_affinity(self.ledger, "41")["candidate_id"]])
        self.assertEqual(len(out["targets"]), 1)
        self.assertEqual(out["slots_empty"], 2)
        self.assertIn("fewer than 3 distinct targets", out["why_empty"])

    def test_a_case_with_fewer_targets_than_slots_says_that_instead(self):
        one = dict(self.ledger)
        keep = review.target_key(self.ledger["candidates"][0])
        one["candidates"] = [c for c in self.ledger["candidates"] if review.target_key(c) == keep]
        out = review.compare(one, [c["candidate_id"] for c in one["candidates"]])
        self.assertEqual(len(out["targets"]), 1)
        self.assertIn("nothing else to put there", out["why_empty"])

    def test_a_fourth_distinct_target_is_named_rather_than_dropped(self):
        ids, seen = [], set()
        for row in self.ledger["candidates"]:
            key = review.target_key(row)
            if key not in seen:
                seen.add(key)
                ids.append(row["candidate_id"])
        self.assertGreater(len(ids), review.SLOTS)
        out = review.compare(self.ledger, ids)
        self.assertEqual(len(out["targets"]), review.SLOTS)
        self.assertEqual([m["candidate_id"] for m in out["merged"]], ids[review.SLOTS:])
        self.assertIn("beyond that", out["merged"][0]["why"])

    def test_an_identifier_the_record_does_not_hold_is_reported_not_ignored(self):
        out = review.compare(self.ledger, ["NOT-A-CANDIDATE"])
        self.assertEqual(out["targets"], [])
        self.assertEqual(out["not_found"][0]["candidate_id"], "NOT-A-CANDIDATE")
        self.assertIn("not in the record", out["not_found"][0]["why"])

    def test_a_revision_with_no_reconciliation_record_is_refused(self):
        for empty in ({}, {"candidates": []}, None):
            with self.subTest(ledger=empty):
                with self.assertRaises(processed.ProfileError) as caught:
                    review.compare(empty, [])
                self.assertIn("nothing to compare", str(caught.exception))


class WhatASwapChanges(unittest.TestCase):
    def setUp(self):
        self.ledger = ledger_of_fixture()
        self.strong = by_affinity(self.ledger, "41")["candidate_id"]
        self.weaker = by_affinity(self.ledger, "72")["candidate_id"]

    def test_swapping_in_the_target_with_variant_rna_is_reported_as_a_gain(self):
        out = review.swap(self.ledger, [self.strong], self.strong, self.weaker)
        self.assertIn("variant-specific RNA", out["evidence_gained"])
        self.assertEqual(out["evidence_lost"], [])
        self.assertIn("gene-level tumour RNA", out["evidence_unchanged"])
        self.assertIn("a predicted affinity", out["evidence_unchanged"])

    def test_swapping_the_other_way_round_is_reported_as_a_loss(self):
        out = review.swap(self.ledger, [self.weaker], self.weaker, self.strong)
        self.assertIn("variant-specific RNA", out["evidence_lost"])
        self.assertEqual(out["evidence_gained"], [])

    def test_a_gain_is_not_called_an_improvement(self):
        out = review.swap(self.ledger, [self.strong], self.strong, self.weaker)
        self.assertIn("not which target is more likely", out["note"])

    def test_both_sides_of_a_swap_are_in_the_same_specimen_and_it_says_so(self):
        out = review.swap(self.ledger, [self.strong], self.strong, self.weaker)
        self.assertTrue(out["specimen"]["same_specimen"])
        self.assertEqual(out["specimen"]["patient"], manifest()["patient"])
        self.assertEqual(out["specimen"]["specimen"], manifest()["specimen"])
        self.assertIn("one case holds one specimen", out["specimen"]["text"])

    def test_the_shortlist_before_and_after_are_both_returned(self):
        out = review.swap(self.ledger, [self.strong], self.strong, self.weaker)
        self.assertEqual(out["before"]["targets"][0]["asked_for"], self.strong)
        self.assertEqual(out["after"]["targets"][0]["asked_for"], self.weaker)

    def test_swapping_out_a_target_that_is_not_in_the_shortlist_is_refused(self):
        with self.assertRaises(processed.ProfileError) as caught:
            review.swap(self.ledger, [self.strong], self.weaker, self.strong)
        self.assertIn("not in this shortlist", str(caught.exception))

    def test_swapping_in_a_target_the_record_does_not_hold_is_refused(self):
        with self.assertRaises(processed.ProfileError) as caught:
            review.swap(self.ledger, [self.strong], self.strong, "NOT-A-CANDIDATE")
        self.assertIn("not in the record", str(caught.exception))


class ThroughTheEngine(PathCase):
    """The same comparison reached the way the page reaches it, with the record verified first."""

    def opened(self):
        self.ok("POST", "/api/vaccine-cases/processed-inspect",
                {"files": shipped(), "data_origin": "synthetic"})
        self.ok("POST", "/api/vaccine-cases/processed-import", {
            "files": shipped(), "roles": ROLES, "manifest": manifest(),
            "data_origin": "synthetic", "title": "Comparison case"})
        return self.ok("GET", "/api/vaccine-cases")["cases"][0]["case_id"]

    def ids(self, key):
        stored = self.ok("GET", f"/api/vaccine-cases/{key}/ledger")["ledger"]
        return stored, [c["candidate_id"] for c in stored["candidates"]]

    def test_the_route_returns_the_comparison_and_stamps_the_revision_it_read(self):
        key = self.opened()
        stored, ids = self.ids(key)
        out = self.ok("POST", f"/api/vaccine-cases/{key}/compare", {"candidate_ids": ids[:2]})
        self.assertEqual(out["review"], review.REVIEW)
        self.assertEqual(out["key"], key)
        self.assertEqual(out["revision"], 1)
        self.assertTrue(out["ledger_sha256"])
        self.assertEqual([t["asked_for"] for t in out["targets"]][:1], ids[:1])

    def test_the_route_and_the_module_agree_on_the_same_record(self):
        key = self.opened()
        stored, ids = self.ids(key)
        direct = review.compare(stored, ids[:3])
        out = self.ok("POST", f"/api/vaccine-cases/{key}/compare", {"candidate_ids": ids[:3]})
        for field in ("targets", "merged", "not_found", "slots_empty", "why_empty"):
            self.assertEqual(json.dumps(out[field], default=str),
                             json.dumps(direct[field], default=str), field)

    def test_the_route_refuses_a_shortlist_it_was_not_given(self):
        key = self.opened()
        body = self.refused("POST", f"/api/vaccine-cases/{key}/compare", {})
        self.assertIn("candidate identifiers", body["error"])

    def test_the_route_refuses_a_revision_that_is_not_in_this_workspace(self):
        key = self.opened()
        _stored, ids = self.ids(key)
        body = self.refused("POST", f"/api/vaccine-cases/{key}/compare",
                            {"candidate_ids": ids[:1], "revision": 7})
        self.assertIn("evidence revision", body["error"])

    def test_the_swap_route_reports_the_same_gain_as_the_module(self):
        key = self.opened()
        stored, ids = self.ids(key)
        out = self.ok("POST", f"/api/vaccine-cases/{key}/swap",
                      {"candidate_ids": [ids[0]], "out": ids[0], "in": ids[1]})
        direct = review.swap(stored, [ids[0]], ids[0], ids[1])
        self.assertEqual(out["evidence_gained"], direct["evidence_gained"])
        self.assertEqual(out["evidence_lost"], direct["evidence_lost"])
        self.assertEqual(out["key"], key)
        # Both comparisons inside a swap name the case and revision they were read from.
        for side in ("before", "after"):
            self.assertEqual(out[side]["key"], key)
            self.assertEqual(out[side]["revision"], 1)
            self.assertEqual(out[side]["ledger_sha256"], out["before"]["ledger_sha256"])

    def test_the_swap_route_needs_all_three_of_its_parts(self):
        key = self.opened()
        _stored, ids = self.ids(key)
        for payload in ({"out": ids[0], "in": ids[1]},
                        {"candidate_ids": [ids[0]], "in": ids[1]},
                        {"candidate_ids": [ids[0]], "out": ids[0]}):
            with self.subTest(payload=sorted(payload)):
                body = self.refused("POST", f"/api/vaccine-cases/{key}/swap", payload)
                self.assertIn("shortlist", body["error"])

    def test_a_record_that_no_longer_matches_its_digest_is_not_compared(self):
        # The comparison is built from the verified ledger. A record that has drifted is refused here
        # exactly as it is refused on the review surface, rather than quietly compared anyway.
        key = self.opened()
        _stored, ids = self.ids(key)
        found = sorted(self.k.root.rglob("r1.ledger.json"))
        self.assertTrue(found, "the revision record should be on disk")
        drifted = json.loads(found[0].read_text())
        drifted["candidates"][0]["predicted_affinity"] = "999999"
        found[0].write_text(json.dumps(drifted))
        body = self.refused("POST", f"/api/vaccine-cases/{key}/compare", {"candidate_ids": ids[:1]})
        self.assertIn("digest", body["error"])

    def test_a_case_opened_as_a_candidate_table_has_nothing_to_compare(self):
        opened = self.ok("POST", "/api/vaccine-cases/studio-import", {
            "files": [{"name": "candidates.csv", "text":
                       "candidate_id,patient,specimen,mhc_allele,predicted_binding_nm\n"
                       "CR-1,CR-A,CR-A-T1,HLA-A*02:01,18\n"}],
            "data_origin": "synthetic"})
        key = opened["local"]["key"]
        body = self.refused("POST", f"/api/vaccine-cases/{key}/compare",
                            {"candidate_ids": ["CR-1"]})
        self.assertIn("reconciliation record", body["error"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
