#!/usr/bin/env python3
"""Tests for the biological-context schema: findings from different contexts must never silently become
interchangeable. Run: python tests/test_helios_context.py"""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import helios_context as hc  # noqa: E402


def ctx(**kw):
    base = {"cancer_type": "melanoma", "evidence_system": "human_patients", "species": "human",
            "specimen": "tumor_tissue", "collection_context": "biopsy", "tumor_site": "not_stated",
            "immune_cell_source": "not_applicable", "measurement_classes": ["rna_expression"], "timing": "baseline",
            "observation_level": "pooled_cohort", "evidence_design": "observational", "finding_direction": "positive"}
    base.update(kw)
    return base


class Validate(unittest.TestCase):
    def test_complete_context_is_valid(self):
        self.assertEqual(hc.validate(ctx()), [])

    def test_missing_and_unknown_values_are_reported(self):
        self.assertEqual(len(hc.validate({})), len(hc.DIMENSIONS))
        self.assertTrue(any("species" in p for p in hc.validate(ctx(species="not_stated"))))
        self.assertTrue(hc.validate(ctx(measurement_classes="rna_expression")))     # must be a list

    def test_cross_field_rules(self):
        self.assertTrue(hc.validate(ctx(species="mouse")))                            # human system, mouse species
        self.assertTrue(hc.validate(ctx(evidence_system="animal_model")))             # animal model, human species
        self.assertTrue(hc.validate(ctx(evidence_system="cell_line", species="human",
                                        evidence_design="interventional_randomized")))
        self.assertTrue(hc.validate(ctx(specimen="none_clinical_only")))              # needs clinical_outcome only
        self.assertEqual(hc.validate(ctx(specimen="none_clinical_only", measurement_classes=["clinical_outcome"])), [])

    def test_causal_designs(self):
        self.assertFalse(hc.is_causal(ctx()))
        self.assertTrue(hc.is_causal(ctx(evidence_design="experimental_perturbation")))
        self.assertTrue(hc.is_causal(ctx(evidence_design="interventional_randomized")))


class ReadQuestion(unittest.TestCase):
    def test_reads_species_specimen_measurement_and_cancer(self):
        q = hc.read_question("In patients with melanoma, is CXCL9 RNA in tumour tissue associated with response?")
        self.assertEqual(q["cancer_type"], ["melanoma"])
        self.assertIn("human_patients", q["evidence_system"])
        self.assertEqual(q["specimen"], ["tumor_tissue"])
        self.assertEqual(q["measurement_classes"], ["rna_expression"])

    def test_blood_versus_tumour_infiltrating_cells(self):
        blood = hc.read_question("In peripheral blood of lung cancer patients, is PD-1 protein higher on CD8 T cells?")
        self.assertEqual(blood["immune_cell_source"], ["peripheral_blood"])
        self.assertEqual(blood["measurement_classes"], ["protein_abundance"])
        til = hc.read_question("Do tumour-infiltrating T cells from mouse models of colorectal cancer recognise neoantigens?")
        self.assertEqual(til["immune_cell_source"], ["tumor_infiltrating"])
        self.assertEqual(til["evidence_system"], ["animal_model"])

    def test_cell_lines_are_not_animal_models(self):
        q = hc.read_question("Would blocking TGF-beta cause regression in pancreatic cancer cell lines?")
        self.assertEqual(q["evidence_system"], ["cell_line"])

    def test_question_without_context_cues_constrains_nothing(self):
        self.assertEqual(hc.read_question("What does this gene do?"), {})


class Applicability(unittest.TestCase):
    def test_same_context_applies(self):
        q = hc.read_question("In melanoma patients, is tumour RNA expression of CXCL9 linked to response?")
        self.assertTrue(hc.compare(q, ctx())["applies"])

    def test_mouse_evidence_does_not_answer_a_patient_question(self):
        q = hc.read_question("In melanoma patients, is tumour RNA expression of CXCL9 linked to response?")
        r = hc.compare(q, ctx(evidence_system="animal_model", species="mouse"))
        self.assertFalse(r["applies"])
        self.assertIn("species", r["mismatches"])

    def test_blood_t_cells_do_not_answer_a_tumour_infiltrating_question(self):
        q = hc.read_question("Do tumour-infiltrating lymphocytes from melanoma patients recognise the mutant peptide?")
        blood = ctx(specimen="blood_cells", immune_cell_source="peripheral_blood",
                    measurement_classes=["immune_cell_function"])
        r = hc.compare(q, blood)
        self.assertFalse(r["applies"])
        self.assertIn("immune_cell_source", r["mismatches"])
        til = ctx(immune_cell_source="tumor_infiltrating", measurement_classes=["immune_cell_function"])
        self.assertNotIn("immune_cell_source", hc.compare(q, til)["mismatches"])

    def test_rna_does_not_stand_in_for_protein(self):
        q = hc.read_question("Is the protein abundant in melanoma tumour tissue?")
        r = hc.compare(q, ctx(measurement_classes=["rna_expression"]))
        self.assertFalse(r["applies"])
        self.assertIn("measurement_classes", r["mismatches"])

    def test_different_cancer_type_and_metastasis(self):
        q = hc.read_question("In pancreatic cancer patients, is this found in tumour tissue?")
        self.assertIn("cancer_type", hc.compare(q, ctx())["mismatches"])
        q = hc.read_question("In melanoma liver metastases, is CXCL9 RNA high?")
        self.assertFalse(hc.compare(q, ctx(tumor_site="primary"))["applies"])

    def test_cancer_agnostic_evidence_is_not_a_mismatch(self):
        q = hc.read_question("In melanoma patients, is tumour RNA expression of CXCL9 linked to response?")
        self.assertNotIn("cancer_type", hc.compare(q, ctx(cancer_type="multiple_cancers"))["mismatches"])

    def test_every_mismatch_can_be_explained(self):
        q = hc.read_question("In melanoma patients, is tumour RNA expression of CXCL9 linked to response?")
        claim = ctx(evidence_system="animal_model", species="mouse")
        for dim in hc.compare(q, claim)["mismatches"]:
            self.assertIn("this evidence is from", hc.describe_mismatch(dim, q, claim))
        self.assertIn("measured", hc.summary_line(claim))


if __name__ == "__main__":
    result = unittest.main(exit=False, verbosity=1).result
    if result.wasSuccessful():
        print(f"All {result.testsRun} helios_context tests passed.")
    sys.exit(0 if result.wasSuccessful() else 1)
