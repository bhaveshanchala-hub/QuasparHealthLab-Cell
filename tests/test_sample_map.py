"""Sample Map: counting rule, synthetic imports, reviewed crosswalks, hidden data, exports and restart.

    python tests/test_sample_map.py [--pilot FOLDER] [--revisions FOLDER]

Everything here is a correctness check on fictional records. None of it measures research accuracy,
predictive performance, demand or time saved. With --pilot, the two participant cases of the Sample Map
kit are checked against the coordinator's answer key in that folder; the key is never stored in this
repository, so without the option that one check is reported as skipped. With --revisions, the kit's two
revision CSVs in that folder are compared against the outcomes its acceptance notes state, including the
row each changed record sits on; those files are external fixtures and are never stored here either.
"""
import csv
import hashlib
import http.client
import io
import itertools
import json
import os
import re
import sys
import tempfile
import threading
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import qhl_studio as studio  # noqa: E402
import sample_map as sm  # noqa: E402
import vaccine_case as vc  # noqa: E402

PILOT = None
if "--pilot" in sys.argv:
    at = sys.argv.index("--pilot")
    PILOT = Path(sys.argv[at + 1])
    del sys.argv[at:at + 2]

REVISIONS = None
if "--revisions" in sys.argv:
    at = sys.argv.index("--revisions")
    REVISIONS = Path(sys.argv[at + 1])
    del sys.argv[at:at + 2]

EXAMPLE = sm.example_csv()
ROWS = list(csv.DictReader(io.StringIO(EXAMPLE)))
SITES = list(dict.fromkeys(r["specimen"] for r in ROWS))
TARGETS = list(dict.fromkeys(r["candidate_id"] for r in ROWS))
KEY = {(r["specimen"], r["candidate_id"]): r for r in ROWS}
SUBSETS = [list(group) for n in range(4) for group in itertools.combinations(TARGETS, n)]


def file(text=EXAMPLE, name="example.csv"):
    return {"name": name, "text": text}


def oracle(table, ids, specimen, field):
    """The rule written a second time, straight from CSV text, sharing no code with the engine."""
    if not ids:
        return "empty"
    calls = [table.get((specimen, i), {}).get(field) for i in ids]
    return "yes" if "yes" in calls else "no" if all(c == "no" for c in calls) else "open"


def tree(folder):
    """Every file under a folder with its checksum, to show that something was not written to."""
    out = {}
    for path in sorted(Path(folder).rglob("*")):
        if path.is_file():
            out[path.relative_to(folder).as_posix()] = hashlib.sha256(path.read_bytes()).hexdigest()
    return out


def statuses(doc, ids, modality):
    return [sm.evaluate(doc, ids, i, modality)["status"] for i in range(len(doc["samples"]))]


class StoreCase(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)
        self.maps = sm.SampleMapStore(self.work / "sample-maps")
        self.cases = vc.VaccineCaseStore(self.work / "vaccine-cases")

    def load(self, *files):
        return self.maps.import_csv({"files": list(files), "confirmed": True})


class RuleTests(StoreCase):
    def test_example_is_the_kit_example(self):
        self.assertEqual(len(ROWS), 31)
        self.assertEqual((len(SITES), len(TARGETS), len(SUBSETS)), (4, 8, 93))
        doc = self.maps.open_example()
        self.assertEqual(doc["map_id"], sm.EXAMPLE_ID)
        self.assertEqual(doc["samples"], SITES)
        self.assertEqual([t["id"] for t in doc["targets"]], TARGETS)

    def test_all_93_selections_three_measurements_four_specimens(self):
        doc = self.maps.open_example()
        total = 0
        for modality, field in enumerate(sm.FIELDS):
            for ids in SUBSETS:
                for index, specimen in enumerate(SITES):
                    got = sm.evaluate(doc, ids, index, modality)
                    self.assertEqual(got["status"], oracle(KEY, ids, specimen, field), (field, specimen, ids))
                    calls = {i: KEY.get((specimen, i), {}).get(field) for i in ids}
                    self.assertEqual(got["positives"], [i for i in ids if calls[i] == "yes"])
                    self.assertEqual([u["target"] for u in got["unresolved"]],
                                     [i for i in ids if calls[i] not in ("yes", "no")])
                    total += 1
        self.assertEqual(total, 93 * 3 * 4)

    def test_the_swap(self):
        doc = self.maps.open_example()
        rows = sm.review(doc, list(sm.EXAMPLE_BASELINE), list(sm.EXAMPLE_SWAP), 1)
        before = [r["baseline"]["status"] for r in rows]
        after = [r["draft"]["status"] for r in rows]
        self.assertEqual(before, ["yes", "yes", "yes", "no"])       # Core, Margin, Node, Liver
        self.assertEqual(after, ["yes", "yes", "open", "yes"])
        self.assertEqual((before.count("yes"), after.count("yes")), (3, 3))  # the count hides the change
        node, liver = rows[2], rows[3]
        self.assertEqual(node["baseline"]["positives"], ["SYNTHETIC-C19"])
        self.assertEqual(node["draft"]["unresolved"], [{"target": "SYNTHETIC-C02", "state": "blank"}])
        self.assertEqual(liver["draft"]["positives"], ["SYNTHETIC-C08"])

    def test_incompleteness_is_reported_for_positive_specimens_too(self):
        doc = self.maps.open_example()
        got = sm.evaluate(doc, ["SYNTHETIC-C02", "SYNTHETIC-C19"], SITES.index("SYNTH-Node"), 1)
        self.assertEqual(got["status"], "yes")
        self.assertEqual(got["unresolved"], [{"target": "SYNTHETIC-C02", "state": "blank"}])

    def test_measurements_are_never_combined(self):
        changed = EXAMPLE.replace("SYNTHETIC-C06,SYNTH-101,SYNTH-Core,yes,yes,no",
                                  "SYNTHETIC-C06,SYNTH-101,SYNTH-Core,yes,no,no")
        self.assertNotEqual(changed, EXAMPLE)
        a, b = self.load(file()), self.load(file(changed))
        differs = False
        for ids in SUBSETS:
            self.assertEqual(statuses(a, ids, 0), statuses(b, ids, 0))
            self.assertEqual(statuses(a, ids, 2), statuses(b, ids, 2))
            differs = differs or statuses(a, ids, 1) != statuses(b, ids, 1)
        self.assertTrue(differs)

    def test_every_state_stays_distinct_and_only_yes_and_no_count(self):
        words = {"yes": "yes", "no": "no", "conflict": "conflict", "pooled": "pooled", "withheld": "withheld",
                 "not_tested": "not_tested", "failed_qc": "failed_qc", "blank": ""}
        lines = [",".join(sm.HEADER)]
        for name, word in words.items():
            lines.append(f"SYNTHETIC-{name.upper()},SYNTH-7,SYNTH-A,{word},{word},{word}")
        lines.append("SYNTHETIC-ONLYB,SYNTH-7,SYNTH-B,yes,yes,yes")
        doc = self.load(file("\n".join(lines)))
        seen = {}
        for name in words:
            target = f"SYNTHETIC-{name.upper()}"
            for modality in range(3):
                self.assertEqual(sm.cell_state(doc, target, 0, modality), name)
                got = sm.evaluate(doc, [target], 0, modality)
                want = name if name in ("yes", "no") else "open"
                self.assertEqual(got["status"], want, name)
            seen[name] = sm.STATES[name]
        self.assertEqual(sm.cell_state(doc, "SYNTHETIC-ONLYB", 0, 1), "absent")
        self.assertEqual(sm.evaluate(doc, ["SYNTHETIC-ONLYB"], 0, 1)["status"], "open")
        seen["absent"] = sm.STATES["absent"]
        self.assertEqual(len(set(seen.values())), 9)  # nine different labels, none shared with Negative
        # One explicit negative plus anything inadmissible is never a negative specimen.
        for name in words:
            if name not in ("yes", "no"):
                got = sm.evaluate(doc, ["SYNTHETIC-NO", f"SYNTHETIC-{name.upper()}"], 0, 1)
                self.assertEqual(got["status"], "open", name)
                self.assertEqual(got["unresolved"], [{"target": f"SYNTHETIC-{name.upper()}", "state": name}])

    def test_draft_limits(self):
        doc = self.maps.open_example()
        ok = {"baseline": TARGETS[:3], "draft": TARGETS[1:4], "modality": 1, "revision": 0}
        for bad in ({"draft": TARGETS[:4]}, {"draft": [TARGETS[0], TARGETS[0]]}, {"draft": ["SYNTHETIC-NOPE"]},
                    {"draft": "SYNTHETIC-C06"}, {"modality": 3}, {"modality": True}, {"modality": "1"},
                    {"baseline": TARGETS[:4]}, {"name": "x" * 81}, {"revision": 5}):
            with self.assertRaises(sm.MapError, msg=bad):
                self.maps.save_draft(doc["map_id"], {**ok, **bad})
        self.assertEqual(self.maps.drafts(doc["map_id"]), [])
        self.assertEqual(self.maps.save_draft(doc["map_id"], ok)["revision"], 1)


class ImportTests(StoreCase):
    BAD = {
        "second case in one file": EXAMPLE.replace("SYNTH-101", "SYNTH-222", 1),
        "repeated pair": EXAMPLE + EXAMPLE.splitlines()[1],
        "unknown word": EXAMPLE.replace("no", "unknown", 1),
        "not synthetic": EXAMPLE.replace("SYNTHETIC-", "REAL-", 1),
        "duplicate header": EXAMPLE.replace("displayed", "gene_expressed"),
        "unsupported column": EXAMPLE.replace("displayed", "other"),
        "markup in a label": EXAMPLE.replace("SYNTH-Core", "SYNTH-<s>", 1),
        "unclosed quote": EXAMPLE.replace("yes", '"yes', 1),
        "header only": EXAMPLE.splitlines()[0],
        "formula as a target": EXAMPLE.replace("SYNTHETIC-C06", "=SUM(A1)", 1),
        "ragged row": EXAMPLE + "SYNTHETIC-C99,SYNTH-101,SYNTH-Core,yes",
        "empty file": "",
    }

    def test_invalid_batches_change_nothing(self):
        first = self.load(file())
        before = tree(self.work)
        for name, text in self.BAD.items():
            with self.assertRaises(sm.MapError, msg=name):
                self.load(file(text))
            # A good file next to a bad one is refused with it.
            with self.assertRaises(sm.MapError, msg=name):
                self.load(file(), file(text, "second.csv"))
        for payload in ({"files": [file()]}, {"files": [file()], "confirmed": "yes"}, {"files": []},
                        {"files": [file()] * 9, "confirmed": True}, {"files": "x", "confirmed": True},
                        {"files": [{"name": "a.csv"}], "confirmed": True}, None):
            with self.assertRaises(sm.MapError):
                self.maps.import_csv(payload)
        self.assertEqual(tree(self.work), before)
        self.assertEqual([m["map_id"] for m in self.maps.list()], [first["map_id"]])

    def test_limits(self):
        head = ",".join(sm.HEADER)
        nine = "\n".join([head] + [f"SYNTHETIC-T1,SYNTH-9,SYNTH-S{j},yes,no,yes" for j in range(9)])
        many = "\n".join([head] + [f"SYNTHETIC-T{i},SYNTH-9,SYNTH-S1,yes,no,yes" for i in range(1001)])
        heavy = "\n".join([head] + [f"SYNTHETIC-T{i},SYNTH-9,SYNTH-S1,yes,no,yes" + " " * 5200 for i in range(1000)])
        for text in (nine, many, heavy):
            with self.assertRaises(sm.MapError):
                self.load(file(text))
        self.assertEqual(self.maps.list(), [])
        full = "\n".join([head] + [f"SYNTHETIC-T{i},SYNTH-9,SYNTH-S{j},yes,no,yes"
                                   for j in range(8) for i in range(1000)])
        doc = self.load(file(full))
        self.assertEqual((len(doc["samples"]), len(doc["targets"])), (8, 1000))

    def test_wrong_case_joins_are_refused(self):
        lines = EXAMPLE.splitlines()
        one = "\n".join(lines[:9])
        other = "\n".join([lines[0]] + [x.replace("SYNTH-101", "SYNTH-202") for x in lines[9:17]])
        with self.assertRaises(sm.MapError) as refusal:
            self.load(file(one, "one.csv"), file(other, "two.csv"))
        self.assertIn("different case", str(refusal.exception))
        self.assertIn("File 2", str(refusal.exception))
        self.assertEqual(self.maps.list(), [])

    def test_duplicates_across_files_are_refused(self):
        lines = EXAMPLE.splitlines()
        one = "\n".join(lines[:9])
        again = "\n".join([lines[0], lines[3]])
        with self.assertRaises(sm.MapError) as refusal:
            self.load(file(one, "one.csv"), file(again, "two.csv"))
        self.assertIn("repeats a target and specimen pair", str(refusal.exception))

    def test_inconsistent_identifiers_are_refused(self):
        head = ",".join(sm.HEADER) + ",mhc_allele"
        ok = "\n".join([head, "SYNTHETIC-T1,SYNTH-9,SYNTH-A,yes,no,yes,HLA-A*02:01",
                        "SYNTHETIC-T1,SYNTH-9,SYNTH-B,yes,no,yes,HLA-A*02:01"])
        self.assertEqual(self.load(file(ok))["targets"][0]["presentation"], "HLA-A*02:01")
        for second in ("HLA-B*07:02", ""):
            bad = ok.replace("SYNTH-B,yes,no,yes,HLA-A*02:01", "SYNTH-B,yes,no,yes," + second)
            with self.assertRaises(sm.MapError) as refusal:
                self.load(file(bad))
            self.assertIn("HLA", str(refusal.exception))
        # Same text in a different letter case is a different identifier, not a silent merge.
        mixed = "\n".join([",".join(sm.HEADER), "SYNTHETIC-T1,SYNTH-9,SYNTH-A,yes,no,yes",
                           "SYNTHETIC-t1,SYNTH-9,SYNTH-B,yes,no,yes"])
        self.assertEqual(len(self.load(file(mixed))["targets"]), 2)

    def test_refusals_never_repeat_a_reported_value(self):
        secret = "ZZSECRETRESULT"
        for text in (EXAMPLE.replace(",yes,yes,no", f",yes,{secret},no", 1),
                     EXAMPLE.replace("SYNTH-Core", f"SYNTH-{secret}!", 1),
                     EXAMPLE.replace("SYNTHETIC-C06", secret, 1),
                     EXAMPLE.replace("displayed", secret)):
            with self.assertRaises(sm.MapError) as refusal:
                self.load(file(text, secret + ".csv"))
            self.assertNotIn(secret, str(refusal.exception))

    def test_an_import_never_replaces_a_map_or_touches_a_case(self):
        studio.ingest(self.cases, {"files": [file("candidate_id,patient,specimen,gene_expressed,displayed,"
                                                  "peptide_ifn_gamma\nSYNTHETIC-C06,SYNTH-101,SYNTH-Core,"
                                                  "yes,yes,no\n", "case.csv")],
                                   "data_origin": "synthetic"})
        cases_before = tree(self.cases.root)
        lines = EXAMPLE.splitlines()
        parts = [file("\n".join(lines[:9]), "one.csv"), file("\n".join([lines[0]] + lines[9:17]), "two.csv")]
        first = self.load(*parts)
        kept = tree(self.maps.root)
        second = self.load(*parts)
        self.assertNotEqual(first["map_id"], second["map_id"])
        self.assertEqual(first["samples"], ["SYNTH-Core", "SYNTH-Margin"])
        for name, digest in kept.items():
            self.assertEqual(tree(self.maps.root)[name], digest)  # the first map is byte-identical
        self.assertEqual(tree(self.cases.root), cases_before)     # same patient code, case untouched
        self.assertEqual(self.cases.list()[0]["case_id"], "SYNTHETIC-SYNTH-101")
        # Row provenance survives a split over files: C08 in Margin is row 5 of the second file.
        entry = first["cells"]["SYNTHETIC-C08"][1]
        self.assertEqual((entry["f"], entry["r"]), (2, 5))
        self.assertEqual(first["sources"][1]["sha256"],
                         hashlib.sha256(parts[1]["text"].encode()).hexdigest())

    def test_only_two_files_per_map_are_ever_written(self):
        doc = self.load(file())
        self.maps.save_draft(doc["map_id"], {"baseline": [], "draft": TARGETS[:1], "modality": 0, "revision": 0})
        self.maps.export(doc["map_id"], {"baseline": [], "draft": TARGETS[:1], "modality": 0, "format": "csv"})
        self.maps.view(doc["map_id"], self.cases)
        self.assertEqual(sorted(tree(self.maps.root)),
                         [f"{doc['map_id']}/drafts.json", f"{doc['map_id']}/map.json"])


# Addresses named in a hosted file only to assert the server refuses them. The assertion is read as well.
CLOSED = {("smoke.py", "/api/sample-map/import")}
BASE = ("candidate_id,patient,specimen,gene_expressed,displayed,peptide_ifn_gamma,mhc_allele,"
        "tumor_expression,tumor_expression_units")
CORE = (("SYNTHETIC-C01", "yes", "yes", "positive", "HLA-A01"), ("SYNTHETIC-C02", "no", "no", "negative", "HLA-A02"),
        ("SYNTHETIC-C03", "yes", "", "not_tested", "HLA-B07"))
NODE = (("SYNTHETIC-C01", "yes", "no", "negative", "HLA-A01"), ("SYNTHETIC-C02", "yes", "yes", "positive", "HLA-A02"),
        ("SYNTHETIC-N77", "no", "yes", "positive", "HLA-B07"))


def make_case(store, patient, specimen, rows, units="TPM", **options):
    """One synthetic case. The example origin is declared, because example codes alone never establish it:
    the importer refuses files carrying them unless the caller says they are an example."""
    text = BASE + "\n" + "".join(f"{cid},{patient},{specimen},{rna},{shown},{seen},{allele},5,{units}\n"
                                 for cid, rna, shown, seen, allele in rows)
    options.setdefault("data_origin", "synthetic")
    return studio.ingest(store, {"files": [file(text, "case.csv")], **options})["view"]["meta"]["case_id"]


def signed(store, time_point="pre-treatment biopsy"):
    """The template completed the way a reviewer would: identities written, time point stated, signed."""
    cw = json.loads(json.dumps(sm.crosswalk_template(store)))
    cw["case"] = {"label": "SYNTH-101", "same_case_reviewed": True}
    for record in cw["records"]:
        record["time_point"] = time_point
    for target in cw["targets"]:
        target["identity"] = "fictional target " + target["target"][-3:]
    cw["review"] = {"reviewer": "REVIEWER-02", "reviewed_on": "2026-06-01",
                    "confirms_identity_time_point_and_assays": True}
    return cw


class LinkTests(StoreCase):
    def setUp(self):
        super().setUp()
        self.core = make_case(self.cases, "SYNTH-101-Core", "SYNTH-Core", CORE)
        self.node = make_case(self.cases, "SYNTH-101-Node", "SYNTH-Node", NODE)

    def link(self, crosswalk):
        return self.maps.link(self.cases, {"crosswalk": crosswalk})

    def refused(self, crosswalk, *words):
        before = tree(self.work)
        with self.assertRaises(sm.MapError) as refusal:
            self.link(crosswalk)
        for word in words:
            self.assertIn(word, str(refusal.exception))
        self.assertEqual(tree(self.work), before)

    def test_reviewed_crosswalk_links_cases_without_writing_to_them(self):
        before = tree(self.cases.root)
        cw = signed(self.cases)
        # C03 and N77 share nothing by name, but the reviewer states they are the same target.
        merged = [t for t in cw["targets"] if t["target"] not in ("SYNTHETIC-C03", "SYNTHETIC-N77")]
        merged.append({"target": "SYNTHETIC-T3", "identity": "fictional target three", "presentation": "HLA-B07",
                       "members": {self.core: "SYNTHETIC-C03", self.node: "SYNTHETIC-N77"}})
        cw["targets"] = merged
        doc = self.link(cw)
        self.assertEqual(doc["origin"], "studio_cases")
        self.assertEqual(doc["samples"], ["SYNTH-Core", "SYNTH-Node"])
        self.assertEqual(doc["case"], {"label": "SYNTH-101", "patients": ["SYNTH-101-Core", "SYNTH-101-Node"]})
        self.assertEqual(doc["crosswalk"]["kind"], "reviewed")
        self.assertEqual(doc["crosswalk"]["reviewer"], "REVIEWER-02")
        got = {t: [[sm.cell_state(doc, t, i, m) for i in (0, 1)] for m in (0, 1)] for t in doc["cells"]}
        self.assertEqual(got["SYNTHETIC-C01"], [["yes", "yes"], ["yes", "no"]])
        self.assertEqual(got["SYNTHETIC-C02"], [["no", "yes"], ["no", "yes"]])
        self.assertEqual(got["SYNTHETIC-T3"], [["yes", "no"], ["blank", "yes"]])
        self.assertEqual(doc["cells"]["SYNTHETIC-T3"][1]["m"], "SYNTHETIC-N77")
        # Each record is cited by case and by the revision of that case.
        import studio_drafts
        for record, case_id in zip(doc["records"], (self.core, self.node)):
            self.assertEqual(record["record_id"], case_id)
            self.assertEqual(record["revision"], studio_drafts.load(self.cases.open(case_id))["basis"])
        view = self.maps.view(doc["map_id"], self.cases)
        self.assertEqual([r["stale"] for r in view["records"]], [False, False])
        self.maps.save_draft(doc["map_id"], {"baseline": ["SYNTHETIC-C01"], "draft": ["SYNTHETIC-C02"],
                                             "modality": 1, "revision": 0})
        self.maps.export(doc["map_id"], {"baseline": ["SYNTHETIC-C01"], "draft": ["SYNTHETIC-C02"],
                                         "modality": 1, "format": "csv"})
        self.assertEqual(tree(self.cases.root), before)

    def test_t_cell_results_without_a_stated_specimen_source_count_for_no_specimen(self):
        doc = self.link(signed(self.cases))
        for index in (0, 1):
            self.assertEqual(sm.cell_state(doc, "SYNTHETIC-C01", index, 2), "unsourced")
            self.assertEqual(sm.evaluate(doc, ["SYNTHETIC-C01", "SYNTHETIC-C02"], index, 2)["status"], "open")
        cell = {"state": "measured", "call": "positive", "specimen": "SYNTH-Core"}
        self.assertEqual(sm._case_state(cell, "SYNTH-Core", 0), "yes")
        self.assertEqual(sm._case_state(cell, "SYNTH-Core", 2), "unsourced")
        self.assertEqual(sm._case_state({**cell, "t_cell_source": "not_stated"}, "SYNTH-Core", 2), "unsourced")
        self.assertEqual(sm._case_state({**cell, "t_cell_source": "tumor_infiltrating"}, "SYNTH-Core", 2), "yes")
        for elsewhere in ("peripheral_blood", "lymph_node", "engineered_or_expanded", "healthy_donor"):
            self.assertEqual(sm._case_state({**cell, "t_cell_source": elsewhere}, "SYNTH-Core", 2), "pooled")
        # A result recorded for another specimen, or for none, is not this specimen's result.
        self.assertEqual(sm._case_state({**cell, "specimen": "SYNTH-Other"}, "SYNTH-Core", 0), "pooled")
        self.assertEqual(sm._case_state({**cell, "specimen": None}, "SYNTH-Core", 1), "pooled")
        self.assertEqual(sm._case_state({"state": "group", "call": "positive"}, "SYNTH-Core", 1), "pooled")
        self.assertEqual(sm._case_state({"state": "predicted", "call": "positive", "specimen": "SYNTH-Core"},
                                        "SYNTH-Core", 1), "blank")
        self.assertEqual(sm._case_state({"state": "conflicting", "specimen": "SYNTH-Core"}, "SYNTH-Core", 1),
                         "conflict")
        # A withheld cell is reported as withheld whatever sits behind it.
        self.assertEqual(sm._case_state({"state": "withheld", "call": "positive", "specimen": "SYNTH-Core"},
                                        "SYNTH-Core", 1), "withheld")

    def test_an_id_match_alone_links_nothing(self):
        template = sm.crosswalk_template(self.cases)
        self.assertEqual(template["review"]["confirms_identity_time_point_and_assays"], False)
        self.assertTrue(all(t["identity"] == "" for t in template["targets"]))
        self.refused(template, "reviewed crosswalk")
        half = signed(self.cases)
        half["targets"][0]["identity"] = ""
        self.refused(half, "molecular identity")
        self.refused({"crosswalk": 1}, "crosswalk")
        with self.assertRaises(sm.MapError):
            self.maps.link(self.cases, {"crosswalk": "SYNTHETIC-C01"})

    def test_wrong_case_joins_are_refused(self):
        cw = signed(self.cases)
        cw["case"]["same_case_reviewed"] = False
        self.refused(cw, "different patient codes")
        cw = signed(self.cases)
        cw["records"][1]["patient"] = "SYNTH-101-Core"
        self.refused(cw, "does not match its case")
        cw = signed(self.cases)
        cw["records"][1]["specimen"] = "SYNTH-Core"
        self.refused(cw, "does not match its case")
        cw = signed(self.cases)
        cw["records"][1]["case_id"] = "SYNTHETIC-NOT-HERE"
        self.refused(cw, "does not name a case")
        cw = signed(self.cases)
        cw["records"].append(dict(cw["records"][0]))
        self.refused(cw, "lists a case twice")
        cw = signed(self.cases)
        cw["records"] = cw["records"][:1]            # a member from a case that is not among the records
        self.refused(cw, "not among its records")
        # A case of a researcher's own records: not an example, so this synthetic view never offers it.
        other = make_case(self.cases, "PILOT9", "S1", (("C01", "yes", "yes", "positive", "HLA-A01"),),
                          data_origin="research")
        self.assertNotIn(other, [c["case_id"] for c in sm.eligible_cases(self.cases)])
        cw = signed(self.cases)                      # the template never offers it; a hand-written one is refused
        self.assertEqual(len(cw["records"]), 2)
        cw["records"].append({"case_id": other, "patient": "PILOT9", "specimen": "S1",
                              "time_point": "pre-treatment biopsy"})
        self.refused(cw, "not a synthetic case")

    def test_ambiguous_links_are_refused(self):
        cw = signed(self.cases)
        cw["targets"][1]["members"][self.core] = "SYNTHETIC-C01"     # one candidate under two targets
        self.refused(cw, "ambiguous")
        cw = signed(self.cases)
        cw["targets"][1]["identity"] = cw["targets"][0]["identity"]
        cw["targets"][1]["presentation"] = cw["targets"][0]["presentation"]
        self.refused(cw, "ambiguous")
        cw = signed(self.cases)
        cw["targets"][1]["target"] = cw["targets"][0]["target"]
        self.refused(cw, "already used")
        cw = signed(self.cases)
        cw["targets"][0]["members"][self.node] = "SYNTHETIC-C99"
        self.refused(cw, "does not hold")
        cw = signed(self.cases)
        cw["extra"] = True
        self.refused(cw, "unsupported field")

    def test_two_absent_hla_labels_do_not_establish_a_match(self):
        for name, call in (("East", "yes"), ("West", "no")):
            make_case(self.cases, "SYNTH-101-" + name, "SYNTH-" + name,
                      (("SYNTHETIC-C77", "yes", call, "positive", ""),))
        cw = signed(self.cases)
        target = next(t for t in cw["targets"] if t["target"] == "SYNTHETIC-C77")
        self.assertEqual(target["presentation"], "")
        self.assertEqual(len(target["members"]), 2)
        self.refused(cw, "HLA")
        target["presentation"] = "HLA-A01"
        self.refused(cw, "presentation context")

    def test_template_must_be_reviewed_again_after_a_visible_correction(self):
        cw = signed(self.cases)
        original = self.link(cw)
        chosen = ["SYNTHETIC-C01"]
        self.assertEqual(statuses(original, chosen, 1), ["yes", "no"])
        case = self.cases.open(self.core)
        current = case._load_input("display.json")
        changed = {k: current[k] for k in ("patient", "specimen", "source", "records")}
        changed["records"][0]["displayed"] = False
        case.import_json("display", changed, reason="Correct the fictional call")
        old = self.maps.view(original["map_id"], self.cases)
        self.assertEqual([row["stale"] for row in old["records"]], [True, False])
        self.assertEqual(statuses(old, chosen, 1), ["yes", "no"])
        self.refused(cw, "revision")
        updated = self.link(signed(self.cases))
        self.assertNotEqual(updated["crosswalk"]["sha256"], original["crosswalk"]["sha256"])
        self.assertEqual(statuses(updated, chosen, 1), ["no", "no"])
        self.assertEqual(self.maps.load(original["map_id"]), original)

    def test_legacy_and_missing_revisions_cannot_create_new_maps(self):
        cw = signed(self.cases)
        cw["format"] = "helios-sample-map-crosswalk/1"
        for row in cw["records"]:
            row.pop("revision", None)
        self.refused(cw, "template")
        blank = signed(self.cases)
        blank["records"][0].pop("revision", None)
        self.refused(blank, "revision")
        invalid = signed(self.cases)
        invalid["records"][0]["revision"] = "0" * 64
        self.refused(invalid, "revision")

    def test_distinct_target_ids_stay_distinct_in_a_figure(self):
        cw = signed(self.cases)
        cw["targets"][1]["target"] = "C01"
        doc = self.link(cw)
        payload = {"baseline": ["SYNTHETIC-C01"], "draft": ["C01"], "modality": 1, "format": "svg"}
        svg = self.maps.export(doc["map_id"], payload)["text"]
        labels = [" ".join(x.text.split()) for x in ET.fromstring(svg).iter() if x.text]
        self.assertIn("Baseline SYNTHETIC-C01", labels)
        self.assertIn("Draft C01", labels)
        self.assertIn("SYNTHETIC-C01", labels)
        self.assertIn("C01", labels)

    def test_incompatible_records_are_refused(self):
        cw = signed(self.cases)
        cw["records"][1]["time_point"] = "after treatment"
        self.refused(cw, "different time points")
        cw = signed(self.cases)
        cw["records"][0]["time_point"] = ""
        self.refused(cw, "no time point")
        cw = signed(self.cases)
        cw["targets"][0]["presentation"] = "HLA-C05"
        self.refused(cw, "presentation context")
        cw = signed(self.cases)
        cw["review"]["reviewed_on"] = "2999-01-01"
        self.refused(cw, "future")
        cw = signed(self.cases)
        cw["synthetic"] = False
        self.refused(cw, "synthetic")
        cw = signed(self.cases)
        cw["format"] = "something/else"
        self.refused(cw, "format")
        # Same target ID, different HLA label in the two cases: the ID proves nothing.
        make_case(self.cases, "SYNTH-101-Liver", "SYNTH-Liver", (("SYNTHETIC-C01", "yes", "yes", "positive", "HLA-C05"),))
        self.refused(signed(self.cases), "presentation context")

    def test_units_and_assay_definitions_have_to_agree(self):
        make_case(self.cases, "SYNTH-101-Liver", "SYNTH-Liver", (("SYNTHETIC-C01", "yes", "yes", "positive", "HLA-A01"),),
                  units="FPKM")
        self.refused(signed(self.cases), "different units")
        real = sm.read_case

        def other_assay(case, *names):
            info = real(case, *names)
            if info["specimen"] == "SYNTH-Node":
                for cand in info["candidates"].values():
                    cand["assays"][1] = "another display assay"
                    cand["units"] = "TPM"
            if info["specimen"] == "SYNTH-Liver":
                for cand in info["candidates"].values():
                    cand["units"] = "TPM"
            return info
        with patch.object(sm, "read_case", other_assay):
            self.refused(signed(self.cases), "Surface display assay differently")

    def test_hidden_outcomes_cannot_be_seen_through_a_map(self):
        """Two workspaces that differ only in a blinded post-vaccination outcome give the same map."""
        def build(with_outcome):
            folder = tempfile.TemporaryDirectory()
            self.addCleanup(folder.cleanup)
            cases = vc.VaccineCaseStore(Path(folder.name) / "vaccine-cases")
            maps = sm.SampleMapStore(Path(folder.name) / "sample-maps")
            core = make_case(cases, "SYNTH-101-Core", "SYNTH-Core", CORE)
            make_case(cases, "SYNTH-101-Node", "SYNTH-Node", NODE)
            doc = maps.link(cases, {"crosswalk": signed(cases)})
            if with_outcome:
                cases.open(core).import_json("prepost", {
                    "patient": "SYNTH-101-Core", "specimen": "SYNTH-Core", "source": {"citation": "synthetic"},
                    "records": [{"candidate_id": "SYNTHETIC-C01", "patient": "SYNTH-101-Core",
                                 "specimen": "SYNTH-Core", "prevax": 0, "postvax": 987654, "units": "SFC",
                                 "assay": "ELISPOT", "t_cell_source": "peripheral_blood", "induced_call": "new"}]})
            again = maps.link(cases, {"crosswalk": signed(cases)})
            view = maps.view(doc["map_id"], cases)
            out = maps.export(doc["map_id"], {"baseline": ["SYNTHETIC-C01"], "draft": ["SYNTHETIC-C02"],
                                              "modality": 2, "format": "csv"})["text"]
            listing = json.dumps([sm.eligible_cases(cases), sm.crosswalk_template(cases)])
            return doc, again, view, out.replace(doc["map_id"], "ID"), listing
        plain, hidden = build(False), build(True)
        for a, b in zip(plain, hidden):
            if isinstance(a, dict):
                # The list of revisions repeats the map's own ID, date and digest; compare its shape.
                keep = lambda d: {k: v for k, v in d.items()
                                  if k not in ("map_id", "created", "digest", "drafts", "revisions")}
                self.assertEqual(json.dumps(keep(a)), json.dumps(keep(b)))
                self.assertEqual([r["revision"] for r in a.get("revisions", [])],
                                 [r["revision"] for r in b.get("revisions", [])])
        self.assertEqual(plain[4], hidden[4])
        strip = lambda text: re.sub(r"[0-9a-f]{64}", "DIGEST", text)
        self.assertEqual([r for r in csv.reader(io.StringIO(strip(plain[3])))],
                         [r for r in csv.reader(io.StringIO(strip(hidden[3])))])
        self.assertEqual([r["stale"] for r in hidden[2]["records"]], [False, False])
        for text in (json.dumps(hidden[2]), hidden[3], hidden[4]):
            self.assertNotIn("987654", text)
            self.assertNotIn("induced", text)
            self.assertNotIn("postvax", text)

    def test_a_changed_case_is_flagged_and_the_map_keeps_its_revision(self):
        doc = self.link(signed(self.cases))
        frozen = (self.maps.root / doc["map_id"] / "map.json").read_bytes()
        view = self.maps.view(doc["map_id"], self.cases)
        self.assertEqual((self.maps.root / doc["map_id"] / "map.json").read_bytes(), frozen)
        self.assertEqual(view["cells"], json.loads(frozen)["cells"])
        with patch.object(sm, "read_case", lambda case: {"revision": "moved-on"}):
            flagged = self.maps.view(doc["map_id"], self.cases)
        self.assertEqual([r["stale"] for r in flagged["records"]], [True, True])
        self.assertEqual(flagged["cells"], json.loads(frozen)["cells"])
        self.assertEqual((self.maps.root / doc["map_id"] / "map.json").read_bytes(), frozen)

    def test_single_specimen_makes_no_cross_site_statement(self):
        cw = signed(self.cases)
        cw["records"] = cw["records"][:1]
        cw["targets"] = [t for t in cw["targets"] if self.core in t["members"]]
        for target in cw["targets"]:
            target["members"] = {self.core: target["members"][self.core]}
        doc = self.link(cw)
        self.assertEqual(doc["samples"], ["SYNTH-Core"])
        svg = sm.figure_svg(doc, ["SYNTHETIC-C01"], ["SYNTHETIC-C03"], 1)
        ET.fromstring(svg)
        self.assertIn("in one specimen", svg)
        self.assertIn("Nothing here compares sites", svg)
        self.assertNotIn("across samples", svg)
        self.assertNotIn("/ 1", svg)


class ExportTests(StoreCase):
    def table(self, doc, baseline, draft, modality):
        text = self.maps.export(doc["map_id"], {"baseline": baseline, "draft": draft, "modality": modality,
                                                "format": "csv"})["text"]
        return list(csv.DictReader(io.StringIO(text)))

    def test_audit_table_round_trip(self):
        doc = self.maps.open_example()
        label = {"yes": "Positive", "no": "Negative", "open": "Unresolved", "empty": "Empty"}
        word = {"Positive": "yes", "Negative": "no"}
        for modality, field in enumerate(sm.FIELDS):
            for baseline, draft in ((list(sm.EXAMPLE_BASELINE), list(sm.EXAMPLE_SWAP)), ([], TARGETS[4:7]),
                                    (TARGETS[:1], [])):
                table = self.table(doc, baseline, draft, modality)
                self.assertEqual(len(table), 32)
                self.assertEqual(sum(r["call"] == "No row" for r in table), 1)
                rebuilt = {}
                for r in table:
                    self.assertEqual(r["data"], "Synthetic")
                    self.assertEqual((r["patient"], r["map_id"], r["map_revision"]),
                                     ("SYNTH-101", doc["map_id"], doc["digest"]))
                    self.assertEqual((r["rule_id"], r["rule"]), (sm.RULE_ID, sm.RULE_TEXT))
                    self.assertEqual(r["source_field"], field)
                    source = KEY.get((r["specimen"], r["candidate_id"]))
                    if source:
                        # The cited row of the cited file is the record itself.
                        self.assertEqual(ROWS[int(r["source_row"]) - 2], source)
                        self.assertEqual(r["source_sha256"], hashlib.sha256(EXAMPLE.encode()).hexdigest())
                        self.assertEqual(r["source_name"], "Helios-Synthetic.csv")
                        self.assertEqual(sm.CSV_VALUES[source[field]], [k for k, v in sm.STATES.items()
                                                                        if v == r["call"]][0])
                    else:
                        self.assertEqual((r["source"], r["source_row"], r["source_name"]), ("No row", "", ""))
                    self.assertEqual(r["admissible"], "yes" if r["call"] in word else "no")
                    self.assertEqual(r["baseline"], "true" if r["candidate_id"] in baseline else "false")
                    self.assertEqual(r["draft"], "true" if r["candidate_id"] in draft else "false")
                    rebuilt[(r["specimen"], r["candidate_id"])] = {field: word.get(r["call"])}
                # Statuses recomputed from the exported calls alone equal the exported statuses.
                for r in table:
                    self.assertEqual(r["baseline_sample_status"], label[oracle(rebuilt, baseline, r["specimen"], field)])
                    self.assertEqual(r["draft_sample_status"], label[oracle(rebuilt, draft, r["specimen"], field)])
        table = self.table(doc, list(sm.EXAMPLE_BASELINE), list(sm.EXAMPLE_SWAP), 1)
        node = [r for r in table if r["specimen"] == "SYNTH-Node"][0]
        self.assertEqual(node["draft_unresolved"], "SYNTHETIC-C02 (Unreported)")
        self.assertEqual(node["baseline_unresolved"], "SYNTHETIC-C02 (Unreported)")

    def test_spreadsheet_formulas_are_neutralised(self):
        for name in ("=1+1.csv", "+cmd.csv", "-2.csv", "@SUM(A1).csv", "\t=x.csv", '=HYPERLINK("x","y").csv'):
            doc = self.maps.import_csv({"files": [file(EXAMPLE, name)], "confirmed": True})
            text = self.maps.export(doc["map_id"], {"baseline": [], "draft": [], "modality": 0,
                                                    "format": "csv"})["text"]
            for row in csv.reader(io.StringIO(text)):
                for value in row:
                    self.assertNotIn(value[:1], ("=", "+", "-", "@", "\t", "\r"), (name, value))
            self.assertEqual(len(list(csv.reader(io.StringIO(text)))), 33)
        for value in ("=1", "+1", "-1", "@a", "\tx", "\rx"):
            self.assertTrue(sm._safe(value).startswith("'"))
        self.assertEqual(sm._safe("SYNTHETIC-C06"), "SYNTHETIC-C06")
        self.assertEqual(sm._safe(19), "19")

    def test_figure_is_escaped_and_well_formed(self):
        doc = self.maps.open_example()
        out = self.maps.export(doc["map_id"], {"baseline": list(sm.EXAMPLE_BASELINE), "draft": list(sm.EXAMPLE_SWAP),
                                               "modality": 1, "format": "svg"})
        root = ET.fromstring(out["text"])
        text = " ".join(root.itertext())
        for word in ("SYNTHETIC CASE", "C19", "C08", "3 / 4", "Still unknown in draft", sm.RULE_ID,
                     doc["digest"][:12], "No inference about tumor-wide coverage or vaccine response",
                     "File 1 · row 12", "File 1 " + hashlib.sha256(EXAMPLE.encode()).hexdigest()[:12]):
            self.assertIn(word, text)
        missing = " ".join(ET.fromstring(sm.figure_svg(doc, [], ["SYNTHETIC-C05"], 1)).itertext())
        self.assertIn("No row no row", missing)       # the Liver cell: the state, then where it came from
        self.assertEqual({el.tag.split("}")[1] for el in root.iter()}, {"svg", "title", "rect", "text"})
        # Defence in depth: even a label that the importer would refuse cannot become markup.
        nasty = json.loads(json.dumps(doc))
        nasty["samples"][0] = 'SYNTH-<script>alert(1)</script>"&'
        nasty["case"]["label"] = "<img src=x onerror=alert(1)>"
        for record in nasty["records"]:
            record["specimen"] = nasty["samples"][0] if record["specimen"] == "SYNTH-Core" else record["specimen"]
        svg = sm.figure_svg(nasty, list(sm.EXAMPLE_BASELINE), list(sm.EXAMPLE_SWAP), 1)
        parsed = ET.fromstring(svg)
        self.assertEqual({el.tag.split("}")[1] for el in parsed.iter()}, {"svg", "title", "rect", "text"})
        self.assertNotIn("<script", svg)
        self.assertNotIn("<img", svg)
        with self.assertRaises(sm.MapError):
            self.maps.export(doc["map_id"], {"baseline": [], "draft": [], "modality": 1, "format": "svg"})
        with self.assertRaises(sm.MapError):
            self.maps.export(doc["map_id"], {"baseline": [], "draft": [], "modality": 1, "format": "html"})

    def test_no_claim_words_in_anything_shown_or_exported(self):
        doc = self.maps.open_example()
        shown = [sm.RULE_TEXT, json.dumps(sm.WHY), json.dumps(sm.STATES),
                 sm.figure_svg(doc, list(sm.EXAMPLE_BASELINE), list(sm.EXAMPLE_SWAP), 1),
                 sm.audit_csv(doc, list(sm.EXAMPLE_BASELINE), list(sm.EXAMPLE_SWAP), 1)]
        shown += [(ROOT / "src" / "studio" / name).read_text(encoding="utf-8")
                  for name in ("sample-map.html", "sample-map.js")]
        for text in shown:
            for word in ("efficacy", "superior", "outperform", "accuracy", "responder", "predicted to",
                         "likely to", "recommend"):
                self.assertNotIn(word, text.lower())


class RestartTests(StoreCase):
    def test_maps_and_drafts_survive_a_restart(self):
        doc = self.load(file())
        one = self.maps.save_draft(doc["map_id"], {"baseline": TARGETS[:2], "draft": TARGETS[1:3], "modality": 2,
                                                   "revision": 0, "name": "First look"})
        fresh = sm.SampleMapStore(self.work / "sample-maps")
        self.assertEqual([m["map_id"] for m in fresh.list()], [doc["map_id"]])
        view = fresh.view(doc["map_id"], self.cases)
        self.assertEqual(view["digest"], doc["digest"])
        self.assertEqual(view["drafts"], [json.loads(json.dumps(one))])
        self.assertEqual(view["drafts"][0]["map_digest"], doc["digest"])
        with self.assertRaises(sm.MapError):       # a second window that has not seen revision 1
            fresh.save_draft(doc["map_id"], {"baseline": [], "draft": TARGETS[:1], "modality": 0, "revision": 0})
        two = fresh.save_draft(doc["map_id"], {"baseline": [], "draft": TARGETS[:1], "modality": 0, "revision": 1})
        self.assertEqual(two["revision"], 2)
        self.assertEqual(self.maps.drafts(doc["map_id"])[0], json.loads(json.dumps(one)))  # history only grows
        self.assertEqual(json.loads((self.maps.root / doc["map_id"] / "map.json").read_text())["digest"],
                         doc["digest"])

    def test_a_map_edited_on_disk_is_not_shown(self):
        doc = self.load(file())
        path = self.maps.root / doc["map_id"] / "map.json"
        path.write_text(path.read_text().replace('"no"', '"yes"', 1))
        with self.assertRaises(sm.MapError) as refusal:
            self.maps.load(doc["map_id"])
        self.assertIn("changed outside Helios", str(refusal.exception))
        self.assertEqual(self.maps.list(), [])
        for name in ("../vaccine-cases", "SM-", "sm-abcdef12", "SM-ABCDEF12/..", "", None, 7):
            with self.assertRaises(sm.MapError):
                self.maps.load(name)

    def test_the_example_is_opened_not_rebuilt(self):
        first = self.maps.open_example()
        self.maps.save_draft(sm.EXAMPLE_ID, {"baseline": [], "draft": TARGETS[:1], "modality": 0, "revision": 0})
        again = sm.SampleMapStore(self.work / "sample-maps").open_example()
        self.assertEqual(again["digest"], first["digest"])
        self.assertEqual(len(self.maps.drafts(sm.EXAMPLE_ID)), 1)


class PageTests(unittest.TestCase):
    """The page's own files, read as text."""

    def test_the_view_is_offered_only_where_its_boundary_holds(self):
        """Three places show the Sample Map, each with its own boundary, and nowhere else does.

        The local app adds its link when it serves the page. The browser workspace adds it from its own
        overlay and answers from the engine in the page. The hosted service has it under /demo only, on the
        built-in fictional example, in one temporary store per visitor. The public website and the static
        pilot preview do not have it at all."""
        home = (ROOT / "src" / "studio" / "index.html").read_text(encoding="utf-8")
        self.assertEqual(home.count("<!--local-views-->"), 1)
        self.assertNotIn("sample-map", home)
        builder = (ROOT / "pilot" / "build_studio.py").read_text(encoding="utf-8")
        self.assertNotIn("sample-map", builder)
        self.assertNotIn("local-views", builder)
        kinds = (".py", ".html", ".js", ".cjs", ".css", ".conf", ".yml")
        for path in (ROOT / "website").rglob("*"):
            if path.is_file() and path.suffix in kinds:
                self.assertNotIn("sample-map", path.read_text(encoding="utf-8", errors="ignore"), path)
        # Hosted: every address that names the view is under the tour, and nothing under a lab or the root is.
        mentions = set()
        for path in (ROOT / "hosted").rglob("*"):
            if path.is_file() and path.suffix in kinds and "__pycache__" not in path.parts:
                text = path.read_text(encoding="utf-8", errors="ignore")
                for found in re.findall(r"""["'`]((?:/[\w{}.$-]+)*/sample-map[^"'`\s]*)""", text):
                    mentions.add(found)
                    if (path.name, found) in CLOSED:
                        # Named only to prove the server refuses it; the check itself is verified below.
                        continue
                    # The tour's page and API; the frame file of the browser workspace, which is a static
                    # file with no API behind it; and the test that a lab address for it does not exist.
                    self.assertRegex(found, r"^(/api)?/demo/sample-map|^(/workspace)?/sample-map\.html$|"
                                            r"^/api/labs/\{?[^/]+\}?/sample-map$", f"{path.name}: {found}")
        self.assertIn("/demo/sample-map", mentions)
        self.assertIn("/api/demo/sample-map", mentions)
        # The one address named outside the tour is named to show it is closed, so read that check.
        smoke = (ROOT / "hosted" / "deploy" / "smoke.py").read_text(encoding="utf-8")
        closed = smoke.split('"/api/sample-map/import")')[1].split("\n\n")[0]
        self.assertIn("there is no address that accepts a record", closed)
        self.assertIn("code in (404, 405)", closed)
        app = (ROOT / "hosted" / "app.py").read_text(encoding="utf-8")
        routes = re.findall(r"""r\("([^"]*sample-map[^"]*)",\s*(\w+)""", app)
        self.assertEqual({handler for _, handler in routes}, {"demo_map", "demo_map_page"})
        for address, _ in routes:
            self.assertTrue(address.startswith(("/demo/sample-map", "/api/demo/sample-map")), address)
        self.assertNotRegex(app, r"""r\("/api/labs[^"]*sample-map""")       # a lab route would be server-side storage
        tour = (ROOT / "hosted" / "demo.py").read_text(encoding="utf-8")
        self.assertIn("SampleMapStore(root / \"sample-maps\", data=sample_map.SYNTHETIC)", tour)
        self.assertIn("sample_map.route(maps, None, method, parts, payload)", tour)   # no cases to link, ever
        # The workspace page never asks a server for the view: its calls go to the engine in the page.
        frame = (ROOT / "src" / "studio" / "local" / "sample-map-host.js").read_text(encoding="utf-8")
        self.assertIn("HELIOS_BRIDGE", frame)
        self.assertNotIn("fetch(", frame)
        self.assertIn("data:'research'", frame.replace(" ", ""))

    def test_one_router_serves_every_host_and_refuses_what_it_does_not_know(self):
        """The local app, the tour and the browser workspace reach the engine through the same router."""
        with tempfile.TemporaryDirectory() as folder:
            maps = sm.SampleMapStore(Path(folder) / "maps")
            self.assertEqual(sm.route(maps, None, "GET", [])["maps"], [])
            first = sm.route(maps, None, "POST", ["example"], {})
            second = sm.route(maps, None, "POST", ["example-revision"], {})
            self.assertNotEqual(first["map_id"], second["map_id"])
            ids = [t["id"] for t in second["targets"][:3]]
            changed = sm.route(maps, None, "POST", [second["map_id"], "changes"],
                                 {"against": first["map_id"], "ids": ids, "modality": 1})
            self.assertEqual(changed["comparison"], "What changed?")
            self.assertEqual((changed["before"]["map_id"], changed["after"]["map_id"]),
                             (first["map_id"], second["map_id"]))
            self.assertEqual(sorted(changed["selection"]), sorted(ids))
            report = sm.route(maps, None, "POST", [second["map_id"], "export"],
                                {"format": "changes", "against": first["map_id"], "ids": ids, "modality": 1})
            self.assertTrue(report["text"].startswith("comparison,data,"))
            self.assertIn("What changed?", report["text"])
            self.assertEqual(sm.route(maps, None, "GET", [first["map_id"]])["map_id"], first["map_id"])
            for method, parts in (("POST", ["nothing"]), ("GET", ["a", "b"]), ("DELETE", []),
                                  ("POST", [second["map_id"], "nothing"]), ("POST", ["a", "b", "c"])):
                self.assertIsNone(sm.route(maps, None, method, parts, {}), (method, parts))
            with self.assertRaises(sm.MapError):                       # no cases were offered, so none link
                sm.route(maps, None, "POST", ["link"], {"crosswalk": "x", "cases": ["a", "b"]})

    def test_no_telemetry_storage_or_outside_address(self):
        folder = ROOT / "src" / "studio"
        for name in ("sample-map.html", "sample-map.js", "sample-map.css"):
            text = (folder / name).read_text(encoding="utf-8")
            addresses = set(re.findall(r"https?://[^\s\"')]+", text)) - {"http://www.w3.org/2000/svg"}
            self.assertEqual(addresses, set(), name)
            for word in ("localStorage", "sessionStorage", "indexedDB", "sendBeacon", "WebSocket", "EventSource",
                         "XMLHttpRequest", "document.cookie", "navigator.", "eval("):
                self.assertNotIn(word, text, name)
        script = (folder / "sample-map.js").read_text(encoding="utf-8")
        # The page talks to one place: the address its host names, the local app's own by default. Inside the
        # browser workspace the host answers the calls itself and no request is made at all.
        self.assertEqual(set(re.findall(r"fetch\(([^,)]+)", script)), {"apiRoot+path", "apiRoot+'/template.csv'"})
        self.assertEqual(re.findall(r"apiRoot=([^,;]+)", script), ["host.mapApi||'/api/sample-map'"])
        self.assertIn("if(host.call){try{return await host.call(apiRoot+path,body)}", script)

    def test_the_engine_uses_the_standard_library_and_no_model(self):
        text = (ROOT / "src" / "sample_map.py").read_text(encoding="utf-8")
        import ast
        imports = set()
        for node in ast.walk(ast.parse(text)):
            if isinstance(node, ast.Import):
                imports |= {alias.name.split(".")[0] for alias in node.names}
            elif isinstance(node, ast.ImportFrom):
                imports.add(node.module.split(".")[0])
        self.assertEqual(imports, {"csv", "hashlib", "html", "io", "json", "re", "secrets", "threading",
                                   "collections", "datetime", "pathlib", "studio_drafts"})
        for word in ("numpy", "torch", "weights", "urllib", "socket", "requests", "subprocess"):
            self.assertNotIn(word, text)


class HTTPTests(unittest.TestCase):
    """The same refusals at the real local HTTP boundary."""

    @classmethod
    def setUpClass(cls):
        import workspace
        folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.work = Path(folder.name)
        cls.server = workspace.make_server(workspace.UnavailableModels(), port=0, work_dir=folder.name)
        cls.addClassCleanup(cls.server.server_close)
        thread = threading.Thread(target=cls.server.serve_forever, args=(0.02,), daemon=True)
        thread.start()
        cls.addClassCleanup(thread.join, 2)
        cls.addClassCleanup(cls.server.shutdown)

    def call(self, method, path, body=None, headers=None, raw=False):
        conn = http.client.HTTPConnection(*self.server.server_address, timeout=20)
        try:
            send = {"X-QHL-Workspace": "1"} if headers is None else headers
            if body is not None and not isinstance(body, (bytes, str)):
                body = json.dumps(body)
                send = {**send, "Content-Type": "application/json"}
            conn.request(method, path, body, send)
            response = conn.getresponse()
            data = response.read()
            return response.status, (data if raw else json.loads(data)), dict(response.getheaders())
        finally:
            conn.close()

    def test_page_is_served_locally_with_a_strict_policy(self):
        status, page, headers = self.call("GET", "/sample-map", raw=True)
        self.assertEqual(status, 200)
        policy = headers["Content-Security-Policy"]
        self.assertIn("default-src 'none'", policy)
        self.assertIn("connect-src 'self'", policy)
        self.assertNotIn("unsafe-eval", policy)
        self.assertNotIn(b"__SAMPLE_MAP", page)
        self.assertNotIn(b"__NONCE__", page)
        status, home, _ = self.call("GET", "/vaccine-cases", raw=True)
        self.assertIn(b'href="/sample-map"', home)
        self.assertNotIn(b"<!--local-views-->", home)

    def test_example_draft_export_and_restart_over_http(self):
        status, view, _ = self.call("POST", "/api/sample-map/example", {})
        self.assertEqual((status, view["map_id"], len(view["targets"])), (200, "SM-EXAMPLE", 8))
        self.assertEqual(view["example"], {"baseline": list(sm.EXAMPLE_BASELINE), "swap": list(sm.EXAMPLE_SWAP)})
        body = {"baseline": list(sm.EXAMPLE_BASELINE), "draft": list(sm.EXAMPLE_SWAP), "modality": 1}
        status, saved, _ = self.call("POST", "/api/sample-map/SM-EXAMPLE/drafts",
                                     {**body, "revision": len(view["drafts"])})
        self.assertEqual(status, 200)
        status, out, _ = self.call("POST", "/api/sample-map/SM-EXAMPLE/export", {**body, "format": "csv"})
        self.assertEqual(status, 200)
        self.assertEqual(out["text"], sm.audit_csv(sm.SampleMapStore(self.work / "sample-maps").load("SM-EXAMPLE"),
                                                   body["baseline"], body["draft"], 1))
        status, again, _ = self.call("GET", "/api/sample-map/SM-EXAMPLE")
        self.assertEqual(again["drafts"][-1]["revision"], saved["revision"])
        status, template, _ = self.call("GET", "/api/sample-map/template.csv", raw=True)
        self.assertEqual(template.decode(), EXAMPLE)

    def test_writes_need_the_local_header_and_refusals_carry_no_detail(self):
        status, _, _ = self.call("POST", "/api/sample-map/import", {"files": [file()], "confirmed": True}, headers={})
        self.assertEqual(status, 403)
        status, _, _ = self.call("POST", "/api/sample-map/import", {"files": [file()], "confirmed": True},
                                 headers={"X-QHL-Workspace": "1", "Origin": "https://elsewhere.example"})
        self.assertEqual(status, 403)
        status, _, _ = self.call("GET", "/api/sample-map", headers={"Host": "elsewhere.example"})
        self.assertEqual(status, 403)
        status, listing, _ = self.call("GET", "/api/sample-map")
        before = [m["map_id"] for m in listing["maps"]]
        secret = "ZZSECRETRESULT"
        status, data, _ = self.call("POST", "/api/sample-map/import",
                                    {"files": [file(EXAMPLE.replace(",yes,yes,no", f",yes,{secret},no", 1))],
                                     "confirmed": True})
        self.assertEqual(status, 409)
        self.assertNotIn(secret, json.dumps(data))
        status, data, _ = self.call("POST", "/api/sample-map/import", '{"files": [' + secret)
        self.assertEqual((status, data), (400, {"error": "Could not read the request."}))
        for path in ("/api/sample-map/SM-NOPE1234", "/api/sample-map/..%2Fvaccine-cases"):
            status, data, _ = self.call("GET", path)
            self.assertEqual((status, data), (409, {"error": "No such sample map."}))
        status, data, _ = self.call("POST", "/api/sample-map/link", {"crosswalk": {"format": sm.CROSSWALK_FORMAT}})
        self.assertEqual(status, 409)
        status, listing, _ = self.call("GET", "/api/sample-map")
        self.assertEqual([m["map_id"] for m in listing["maps"]], before)


@unittest.skipUnless(PILOT, "pass --pilot FOLDER to check the kit's two pilot cases against its answer key")
class PilotTests(StoreCase):
    def test_two_pilot_cases_match_the_coordinator_key(self):
        key = (PILOT / "coordinator" / "Answer-key.md").read_text(encoding="utf-8")
        for case in "AB":
            text = (PILOT / "participant" / f"Case-{case}.csv").read_text(encoding="utf-8")
            doc = self.load(file(text, f"Case-{case}.csv"))
            baseline = [f"SYNTHETIC-{case}0{n}" for n in (1, 2, 3)]
            draft = [f"SYNTHETIC-{case}0{n}" for n in (1, 2, 4)]
            table = list(csv.DictReader(io.StringIO(self.maps.export(
                doc["map_id"], {"baseline": baseline, "draft": draft, "modality": 1, "format": "csv"})["text"])))
            self.assertEqual(len(table), 32)
            pairs = []
            for specimen in sorted({r["specimen"] for r in table}):
                rows = [r for r in table if r["specimen"] == specimen]
                before, after = rows[0]["baseline_sample_status"], rows[0]["draft_sample_status"]
                pairs.append((before, after))
                line = "—" if before == after else ", ".join(
                    r["source_row"] + " (" + r["candidate_id"].split("-")[-1] + ")"
                    for r in rows if r["call"] == "Positive" and r["baseline"] != r["draft"])
                self.assertIn(f"| {specimen[6:]} | {before} | {after} | {line} |", key)
            self.assertEqual(sorted(pairs), sorted([("Positive", "Unresolved"), ("Negative", "Positive"),
                                                    ("Positive", "Positive"), ("Positive", "Positive")]))
            self.assertEqual(sum(a == "Positive" for a, _ in pairs), 3)
            self.assertEqual(sum(b == "Positive" for _, b in pairs), 3)


@unittest.skipUnless(REVISIONS, "pass --revisions FOLDER to check the kit's two revision CSVs")
class KitRevisionTests(StoreCase):
    """The kit's own acceptance scenarios, read from its files rather than from anything stored here.

    Scenario A holds the evidence still and changes the draft. Scenario B holds the draft still and
    changes the evidence. Both are written to look alike: three of four specimens stay positive in each,
    while two specimens move in opposite directions underneath that total."""

    def setUp(self):
        super().setUp()
        self.one = (REVISIONS / "fictional-review-1.csv").read_text(encoding="utf-8")
        self.two = (REVISIONS / "fictional-review-2.csv").read_text(encoding="utf-8")
        self.doc = self.load(file(self.one, "fictional-review-1.csv"))
        self.sites = {s.split("-")[-1]: i for i, s in enumerate(self.doc["samples"])}

    def ids(self, *codes):
        return [f"SYNTHETIC-{c}" for c in codes]

    def rows_of(self, map_id, baseline, draft, modality):
        return list(csv.DictReader(io.StringIO(self.maps.export(
            map_id, {"baseline": baseline, "draft": draft, "modality": modality, "format": "csv"})["text"])))

    def test_scenario_a_swapping_one_target_moves_two_specimens_and_keeps_the_total(self):
        display = sm.FIELDS.index("displayed")
        baseline, draft = self.ids("C06", "C02", "C19"), self.ids("C06", "C02", "C08")
        calls = {}
        for name, index in self.sites.items():
            calls[name] = (sm.evaluate(self.doc, baseline, index, display)["status"],
                           sm.evaluate(self.doc, draft, index, display)["status"])
        self.assertEqual(calls["Core"], ("yes", "yes"))
        self.assertEqual(calls["Margin"], ("yes", "yes"))
        self.assertEqual(calls["Node"], ("yes", "open"))
        self.assertEqual(calls["Liver"], ("no", "yes"))
        self.assertEqual(sum(a == "yes" for a, _ in calls.values()), 3)
        self.assertEqual(sum(b == "yes" for _, b in calls.values()), 3)
        self.assertEqual(len(calls), 4)
        # The records behind the two moves, cited by the row they sit on, header included.
        table = self.rows_of(self.doc["map_id"], baseline, draft, display)
        where = {(r["specimen"].split("-")[-1], r["candidate_id"]): r for r in table}
        self.assertEqual(where[("Node", "SYNTHETIC-C19")]["source_row"], "20")
        self.assertEqual(where[("Liver", "SYNTHETIC-C08")]["source_row"], "29")

    def test_scenario_b_a_corrected_revision_moves_two_specimens_under_an_unchanged_total(self):
        display = sm.FIELDS.index("displayed")
        later = self.maps.revise(self.doc["map_id"],
                                 {"files": [file(self.two, "fictional-review-2.csv")], "confirmed": True})
        held = self.ids("C06", "C02", "C19")
        result = self.maps.changes(later["map_id"], {"against": self.doc["map_id"], "ids": held,
                                                     "modality": display})
        self.assertTrue(result["comparable"], result["reasons"])
        self.assertFalse(result["identical"])
        moves = {c["specimen"].split("-")[-1]: (c["before"], c["after"]) for c in result["calls"]}
        self.assertEqual(moves, {"Core": ("yes", "yes"), "Margin": ("yes", "yes"),
                                 "Node": ("yes", "open"), "Liver": ("no", "yes")})
        self.assertEqual(result["totals"]["before"], {"positive": 3, "of": 4})
        self.assertEqual(result["totals"]["after"], {"positive": 3, "of": 4})
        self.assertEqual(sorted(c["specimen"].split("-")[-1] for c in result["calls"] if c["changed"]),
                         ["Liver", "Node"])
        # Each changed cell is traceable to the row it moved from and the row it moved to.
        seen = {}
        for r in result["records"]:
            seen[(r["specimen"].split("-")[-1], r["target"], r["measurement"])] = (
                (r["before_source"] or {}).get("row"), (r["after_source"] or {}).get("row"))
        self.assertEqual(seen[("Node", "SYNTHETIC-C19", "Surface display")], (20, 14))
        self.assertEqual(seen[("Liver", "SYNTHETIC-C06", "Surface display")], (26, 8))
        self.assertEqual(seen[("Core", "SYNTHETIC-C08", "Surface display")], (5, 29))
        self.assertEqual(seen[("Margin", "SYNTHETIC-C02", "Tumor RNA")], (11, 23))
        # The two records outside the held selection are reported, and marked as outside it.
        outside = {(r["target"], r["measurement"]) for r in result["records"] if not r["in_selection"]
                   or not r["this_measurement"]}
        self.assertIn(("SYNTHETIC-C08", "Surface display"), outside)
        self.assertIn(("SYNTHETIC-C02", "Tumor RNA"), outside)
        # Nothing was overwritten: the first revision still answers exactly as it did.
        again = sm.evaluate(self.maps.load(self.doc["map_id"]), held, self.sites["Liver"], display)
        self.assertEqual(again["status"], "no")

    def test_the_controls_a_narrower_selection_a_different_measurement_and_no_change_at_all(self):
        display, rna = sm.FIELDS.index("displayed"), sm.FIELDS.index("gene_expressed")
        later = self.maps.revise(self.doc["map_id"],
                                 {"files": [file(self.two, "fictional-review-2.csv")], "confirmed": True})
        pair = {"against": self.doc["map_id"]}
        only_c02 = self.maps.changes(later["map_id"], dict(pair, ids=self.ids("C02"), modality=display))
        self.assertEqual([c["specimen"] for c in only_c02["calls"] if c["changed"]], [])
        other = self.maps.changes(later["map_id"], dict(pair, ids=self.ids("C02"), modality=rna))
        moved = {c["specimen"].split("-")[-1]: (c["before"], c["after"]) for c in other["calls"] if c["changed"]}
        self.assertEqual(moved, {"Margin": ("yes", "open")})
        # A revision against itself, and a permutation of the same values, are not a scientific change.
        itself = self.maps.changes(self.doc["map_id"], {"against": self.doc["map_id"],
                                                         "ids": self.ids("C06", "C02", "C19"), "modality": display})
        self.assertTrue(itself["identical"])
        lines = self.one.strip().splitlines()
        shuffled = "\n".join([lines[0]] + list(reversed(lines[1:]))) + "\n"
        fresh = self.load(file(self.one, "fictional-review-1.csv"))
        same = self.maps.revise(fresh["map_id"], {"files": [file(shuffled, "fictional-review-1-reordered.csv")],
                                                  "confirmed": True})
        permuted = self.maps.changes(same["map_id"], {"against": fresh["map_id"],
                                                      "ids": self.ids("C06", "C02", "C19"), "modality": display})
        self.assertEqual([r for r in permuted["records"]], [])
        self.assertTrue(permuted["identical"])
        self.assertEqual([c["changed"] for c in permuted["calls"]], [False] * 4)

    def test_two_saved_comparisons_are_flagged_by_whether_the_correction_reaches_them(self):
        display = sm.FIELDS.index("displayed")
        self.maps.save_draft(self.doc["map_id"], {"baseline": self.ids("C06", "C02", "C19"),
                                                  "draft": self.ids("C06", "C02", "C08"),
                                                  "modality": display, "revision": 0, "name": "Held selection"})
        self.maps.save_draft(self.doc["map_id"], {"baseline": self.ids("C13"), "draft": self.ids("C21"),
                                                  "modality": display, "revision": 1, "name": "Untouched"})
        later = self.maps.revise(self.doc["map_id"],
                                 {"files": [file(self.two, "fictional-review-2.csv")], "confirmed": True})
        result = self.maps.changes(later["map_id"], {"against": self.doc["map_id"],
                                                     "ids": self.ids("C06", "C02", "C19"), "modality": display})
        flagged = {entry["name"]: entry for entry in result["saved"]}
        self.assertEqual(sorted(flagged), ["Held selection", "Untouched"])
        self.assertTrue(flagged["Held selection"]["needs_review"], flagged["Held selection"])
        self.assertFalse(flagged["Untouched"]["needs_review"], flagged["Untouched"])


if __name__ == "__main__":
    unittest.main(verbosity=1)
