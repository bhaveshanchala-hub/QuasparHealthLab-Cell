"""Tests of the CTRPv2 feasibility check on synthetic metadata. No CTRPv2 file and no outcome is read."""

import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import ctrp_feasibility as cf  # noqa: E402
import equation_search as es  # noqa: E402
import study_import as si  # noqa: E402


def write(directory, name, text):
    path = Path(directory) / name
    path.write_text(text, encoding="utf-8")
    return path


class ReservedTest(unittest.TestCase):
    def test_outcome_files_are_refused_by_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name in cf.RESERVED["files"] + ("v20.data.anything_else.txt",):
                path = write(tmp, name, "experiment_id\tmaster_cpd_id\n1\t2\n")
                with self.assertRaises(SystemExit):
                    cf.read_meta_table(path)

    def test_a_table_with_an_outcome_column_is_refused_whole(self):
        with tempfile.TemporaryDirectory() as tmp:
            for column in ("area_under_curve", "cpd_pred_pv", "apparent_ec50_umol", "AUC_mean", "viability_pct"):
                path = write(tmp, "table.txt", f"master_cpd_id\t{column}\n1\t0.5\n")
                with self.assertRaises(SystemExit):
                    cf.read_meta_table(path)

    def test_a_metadata_table_is_read(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(tmp, "v20.meta.per_compound.txt", "master_cpd_id\tcpd_name\ttop_test_conc_umol\n7\tSYN-A\t10\n")
            columns, rows = cf.read_meta_table(path)
        self.assertEqual(columns, ["master_cpd_id", "cpd_name", "top_test_conc_umol"])
        self.assertEqual(rows, [{"master_cpd_id": "7", "cpd_name": "SYN-A", "top_test_conc_umol": "10"}])

    def test_the_module_never_names_an_outcome_reader(self):
        source = (ROOT / "src" / "ctrp_feasibility.py").read_text(encoding="utf-8")
        for word in ("run_score", "build_labels", "OPEN_PHRASE", "record_use(", "zipfile", "urlopen", "requests."):
            self.assertNotIn(word, source, word)


class DoseTest(unittest.TestCase):
    def test_nominal_series_is_sixteen_twofold_steps(self):
        series = cf.nominal_doses(10.0)
        self.assertEqual(len(series), 16)
        self.assertAlmostEqual(series[0], 10.0)
        self.assertAlmostEqual(series[2], 2.5)
        self.assertAlmostEqual(series[-1], 10.0 / 2 ** 15)

    def test_doses_match_only_within_the_tolerance(self):
        prism = [10.0, 2.5, 0.625, 0.15625]
        self.assertEqual([m["prism_tested_uM"] for m in cf.match_doses(cf.nominal_doses(10.0), prism)], prism)
        self.assertEqual(cf.match_doses(cf.nominal_doses(33.0), prism), [])      # 8.25 against 10 is 1.21-fold
        near = cf.match_doses(cf.nominal_doses(9.2), [10.0])
        self.assertEqual(len(near), 1)
        self.assertLessEqual(near[0]["fold_difference"], cf.DOSE_TOLERANCE)
        self.assertEqual(cf.match_doses(cf.nominal_doses(8.9), [10.0]), [])


class CompoundTest(unittest.TestCase):
    def table(self, rows):
        keys = {"C1": "KEY-A", "C2": "KEY-B", "C3": "KEY-TWO", "bad": None}
        models = {"KEY-A": ["BRD-A"], "KEY-TWO": ["BRD-X", "BRD-Y"]}
        return cf.compound_table(rows, lambda k: models.get(k, []), lambda b: [10.0, 2.5],
                                 lambda smiles: {"inchikey": keys[smiles]})

    def test_identity_is_by_structure_and_never_by_name(self):
        rows = [{"master_cpd_id": "1", "cpd_name": "same name as a PRISM drug", "cpd_smiles": "C2", "top_test_conc_umol": "10"},
                {"master_cpd_id": "2", "cpd_name": "x", "cpd_smiles": "C1", "top_test_conc_umol": "10"},
                {"master_cpd_id": "3", "cpd_name": "y", "cpd_smiles": "C1", "top_test_conc_umol": "33"},
                {"master_cpd_id": "4", "cpd_name": "z", "cpd_smiles": "C3", "top_test_conc_umol": "10"},
                {"master_cpd_id": "5", "cpd_name": "w", "cpd_smiles": "", "top_test_conc_umol": "10"},
                {"master_cpd_id": "6", "cpd_name": "v", "cpd_smiles": "bad", "top_test_conc_umol": "10"},
                {"master_cpd_id": "7", "cpd_name": "u", "cpd_smiles": "C1", "top_test_conc_umol": ""}]
        status = [c["status"] for c in self.table(rows)]
        self.assertEqual(status, ["no_e2_model", "structure_verified_with_dose",
                                  "structure_verified_no_dose_within_tolerance", "several_e2_models", "no_structure",
                                  "structure_not_readable", "structure_verified_no_top_concentration"])
        self.assertEqual(self.table(rows)[1]["prism_broad_id"], "BRD-A")
        self.assertEqual(len(self.table(rows)[1]["matched_doses"]), 2)


class CellTest(unittest.TestCase):
    def setUp(self):
        self.depmap = {
            "ACH-1": {"name": "ALPHA1", "patient_id": "PT-1", "lineage": "Lung", "sanger": "SIDM1"},
            "ACH-2": {"name": "BETA2", "patient_id": "PT-2", "lineage": "Lung", "sanger": None},
            "ACH-3": {"name": "GAMMA3", "patient_id": "PT-3", "lineage": "Skin", "sanger": None},
            "ACH-4": {"name": "DELTA4", "patient_id": "PT-4", "lineage": "Skin", "sanger": None},
            "ACH-5": {"name": "EPS5", "patient_id": "PT-5", "lineage": "Skin", "sanger": None},
            "ACH-6": {"name": "TWIN", "patient_id": "PT-6", "lineage": "Skin", "sanger": None},
            "ACH-7": {"name": "TWIN", "patient_id": "PT-7", "lineage": "Skin", "sanger": None},
            "ACH-8": {"name": "ZETA8", "patient_id": "PT-2", "lineage": "Lung", "sanger": None},
            "ACH-9": {"name": "ETA9", "patient_id": None, "lineage": "Lung", "sanger": None},
        }
        self.dev = {"cells": {"ACH-2"}, "groups": set(), "depmap_patients": {"PT-2"}, "sanger_models": set()}
        self.args = (self.depmap, self.dev, {"ACH-3"}, {"PT-3"}, {"ACH-1", "ACH-2", "ACH-3", "ACH-5", "ACH-8"}, {})

    def status(self, name):
        return cf.cell_table([{"master_ccl_id": "1", "ccl_name": name}], *self.args)[0]["status"]

    def test_only_a_donor_outside_both_sets_with_expression_is_eligible(self):
        self.assertEqual(self.status("Alpha-1"), "eligible")                       # name folded to ALPHA1
        self.assertTrue(self.status("BETA2").startswith("prism_refit_donor"))
        self.assertTrue(self.status("ZETA8").startswith("prism_refit_donor"))     # another line of a refit donor
        self.assertEqual(self.status("GAMMA3"), "gdsc2_development_donor")
        self.assertEqual(self.status("DELTA4"), "no_pretreatment_expression_in_depmap_24q4")
        self.assertEqual(self.status("TWIN"), "unknown:no_single_depmap_model")
        self.assertEqual(self.status("NOWHERE"), "unknown:name_not_in_depmap")
        self.assertEqual(self.status("ETA9"), "unknown:no_depmap_patient_id")

    def test_the_verdict_needs_enough_donors_and_compounds(self):
        cells = [{"status": "eligible", "depmap_patient": f"PT-{i}", "lineage": "Lung"} for i in range(95)]
        compounds = [{"status": "structure_verified_with_dose", "matched_doses": [1, 2]} for _ in range(25)]
        self.assertEqual(cf.summarize(compounds, cells)["verdict"], "feasible from metadata")
        self.assertEqual(cf.summarize(compounds[:5], cells)["verdict"], "not feasible from metadata")
        self.assertEqual(cf.summarize(compounds, cells[:40])["verdict"], "not feasible from metadata")
        same_donor = [dict(c, depmap_patient="PT-0") for c in cells]
        out = cf.summarize(compounds, same_donor)
        self.assertEqual(out["cell_lines"]["eligible_donor_groups"], 1)           # donors are counted, not lines
        self.assertEqual(out["verdict"], "not feasible from metadata")


class RegistryTest(unittest.TestCase):
    def test_registration_is_idempotent_and_reserved(self):
        with tempfile.TemporaryDirectory() as tmp:
            registry, manifests = Path(tmp) / "registry.json", Path(tmp) / "manifests"
            first = cf.register(when="2026-12-03T00:00:00Z", registries=(registry,), manifest_dirs=(manifests,))
            again = cf.register(when="2026-12-04T00:00:00Z", registries=(registry,), manifest_dirs=(manifests,))
            self.assertEqual(first["manifest_sha256"], again["manifest_sha256"])
            entry = si.load_registry(registry)["releases"][si.release_key(cf.STUDY, cf.RELEASE)]
            self.assertEqual(entry["role"], "reserved_confirmation")
            self.assertEqual([e["event"] for e in entry["events"]], ["registered"])
            cf.require_reserved(registries=(registry,))
            reg = si.load_registry(registry)
            si.record_use(reg, cf.STUDY, cf.RELEASE, "fitting")
            si.save_registry(reg, registry)
            with self.assertRaises(SystemExit):
                cf.require_reserved(registries=(registry,))

    def test_an_unregistered_study_cannot_be_inspected(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(SystemExit):
                cf.require_reserved(registries=(Path(tmp) / "registry.json",))

    def test_committed_registry_keeps_ctrpv2_unopened(self):
        registry = si.load_registry(cf.REGISTRY_COMMITTED)
        entry = registry["releases"][si.release_key(cf.STUDY, cf.RELEASE)]
        self.assertEqual(entry["role"], "reserved_confirmation")
        self.assertEqual([e["event"] for e in entry["events"]], ["registered"])
        manifest = json.loads((cf.MANIFEST_COMMITTED / "CTRP-v2.0_2015_ctd2_expanded-v1.json").read_text())
        self.assertIs(manifest["outcomes_read"], False)
        self.assertEqual(manifest["files"], [])
        si.verify_manifest(manifest)

    def test_committed_report_reads_no_outcome_and_keeps_the_candidate(self):
        if not cf.REPORT_PATH.exists():
            self.skipTest("the report is not written yet")
        self.assertTrue(cf.command_check(None)["matches"])
        report = json.loads(cf.REPORT_PATH.read_text(encoding="utf-8"))
        self.assertIs(report["outcomes_read"], False)
        self.assertEqual(report["source_availability"]["files_read"], 0)
        self.assertEqual(report["frozen"]["lambda"], 0.4341666301573871)
        for word in ("SIDM", "ACH-", "GDSC2-8.5|"):
            self.assertNotIn(word, cf.REPORT_PATH.read_text(encoding="utf-8"))


class PrecisionTest(unittest.TestCase):
    def test_precision_table_is_deterministic_and_tightens_with_more_donors(self):
        design = es.synthetic_design(seed=3, n_cells=300, n_compounds=8)
        ds = es.Dataset(design, np.zeros(design.n_rows))
        rng = np.random.default_rng(5)
        y = 0.5 * ds.feature("e2") + rng.normal(0, 0.5, design.n_rows)
        kwargs = dict(donors=(40, 200), compounds=(4, 8), compound_sets=4, donor_sets=30)
        a = cf.precision_table(design, y, 0.5, **kwargs)
        b = cf.precision_table(design, y, 0.5, **kwargs)
        self.assertEqual(a, b)
        by = {(r["compounds"], r["donors"]): r for r in a}
        self.assertLess(by[(8, 200)]["standard_error"], by[(8, 40)]["standard_error"])
        self.assertLess(by[(8, 200)]["in_sample_difference_mean"], 0)
        for row in a:
            self.assertAlmostEqual(row["expected_interval_half_width_95"], 1.96 * row["standard_error"])


if __name__ == "__main__":
    unittest.main()
