"""Researcher cases (src/screen_case.py, /cases): stages, blinding by role, one-time lock/receipt/release/score,
recovery after a restart, and the plain-language check. Runs without private data; the real-model test is skipped
when the frozen bundle (kept outside Git) is absent. Every file written here is SYNTHETIC."""
import csv
import http.client
import io
import json
import random
import shutil
import sys
import tempfile
import threading
import unittest
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import partner_feasibility as pf  # noqa: E402
import partner_study as ps  # noqa: E402
import screen_case as sc  # noqa: E402

BUNDLE = ROOT / ".data-cache" / "cell-pick-1" / "bundle"
NO_BUNDLE = {"available": False, "path": "/nonexistent", "reason": "The frozen model bundle is not on this machine."}
MODELS_HEADER = ("model_code,donor_group_code,model_type,oncotree_lineage,site_band,donor_treatment_band,passage_band,"
                 "overlaps_training_donors,profile_planned\n")


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.store = sc.CaseStore(self.tmp / "cases", self.tmp / "no-bundle")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def walk_example(self):
        case = self.store.example()
        case.check(NO_BUNDLE, "lab")
        case.make_lock(NO_BUNDLE, "coordinator")
        case.receipt("lab")
        case.release("lab")
        case.score("coordinator")
        return case


class ExampleWalkthrough(Base):
    def test_stages_follow_the_files_and_survive_a_restart(self):
        case = self.store.example()
        seen = [case.stage()[0]]
        case.check(NO_BUNDLE, "lab")
        seen.append(case.stage()[0])
        case.make_lock(NO_BUNDLE, "coordinator")
        seen.append(case.stage()[0])
        case.receipt("lab")
        seen.append(case.stage()[0])
        case.release("lab")
        seen.append(case.stage()[0])
        case.score("coordinator")
        seen.append(case.stage()[0])
        self.assertEqual(seen, ["describe", "checked", "locked", "acknowledged", "released", "scored"])
        # a restart: a new store on the same folder recovers the same case and stage
        again = sc.CaseStore(self.tmp / "cases", self.tmp / "no-bundle")
        listed = again.list()
        self.assertEqual([(c["id"], c["stage"]) for c in listed], [(case.meta["id"], "scored")])
        self.assertEqual(again.example().meta["id"], case.meta["id"], "Try an example reopens, never duplicates")

    def test_example_check_is_could_not_verify_never_a_pass(self):
        case = self.store.example()
        feas = case.check({"available": True, "path": str(BUNDLE), "reason": "ok"}, "lab")
        self.assertEqual(feas["explained"]["status"], "could_not_verify")
        self.assertTrue(any(i["level"] == "cannot_verify" and "Compound coverage could not be verified" in i["what"]
                            for i in feas["explained"]["issues"]))
        self.assertIsNone(feas["report"]["summary"]["genes"].get("share_present"), "example never uses the bundle")

    def test_example_is_synthetic_and_replayed_everywhere(self):
        case = self.walk_example()
        record = json.loads((case.lock_dir / "record.json").read_text())
        self.assertTrue(record["synthetic"])
        self.assertIn("not made by the frozen model", record["replayed"])
        self.assertIsNone(record["bundle"])
        result = json.loads((case.dir / "result.json").read_text())
        self.assertTrue(result["synthetic"])
        self.assertIn("Not evidence", result["replayed"])
        for role in sc.ROLES:
            name, data = case.export(role, NO_BUNDLE)
            self.assertTrue(name.startswith("SYNTHETIC-"))
            z = zipfile.ZipFile(io.BytesIO(data))
            self.assertTrue(all(n.startswith("SYNTHETIC-") for n in z.namelist()), z.namelist())
            self.assertIn("SYNTHETIC EXAMPLE", z.read("SYNTHETIC-README.txt").decode())
        view = case.view("lab", NO_BUNDLE)
        self.assertIn("SYNTHETIC", view["synthetic_banner"])
        self.assertEqual({p["how"] for p in view["provenance"]},
                         {"synthetic inputs", "real code, synthetic inputs", "replayed"})

    def test_example_verdict_uses_the_registered_rules(self):
        case = self.walk_example()
        result = json.loads((case.dir / "result.json").read_text())
        self.assertEqual(result["primary"]["verdict"], "inconclusive")
        self.assertGreaterEqual(result["primary"]["rna_minus_drug_and_dose_95"]["n_donor_groups"], 20)
        explained = case.view("lab", NO_BUNDLE)["result"]
        self.assertEqual(explained["title"], "Inconclusive")
        self.assertIn("neither evidence for nor against", explained["meaning"])

    def test_example_inputs_are_fixed(self):
        case = self.store.example()
        with self.assertRaisesRegex(sc.CaseError, "fixed"):
            case.save(texts={"models.csv": "x"})


class OneTimeActions(Base):
    def test_lock_is_never_overwritten(self):
        case = self.store.example()
        case.check(NO_BUNDLE, "lab")
        case.make_lock(NO_BUNDLE, "coordinator")
        before = (case.lock_dir / "record.json").read_bytes()
        with self.assertRaisesRegex(sc.CaseError, "already locked"):
            case.make_lock(NO_BUNDLE, "coordinator")
        self.assertEqual((case.lock_dir / "record.json").read_bytes(), before)
        with self.assertRaisesRegex(sc.CaseError, "locked"):
            case.check(NO_BUNDLE, "lab")

    def test_concurrent_lock_clicks_make_one_lock(self):
        case = self.store.example()
        case.check(NO_BUNDLE, "lab")
        outcomes = []

        def click():
            try:
                with self.store.lock:
                    outcomes.append(("ok", sc.Case(case.dir).make_lock(NO_BUNDLE, "coordinator")))
            except sc.CaseError as error:
                outcomes.append(("refused", str(error)))
        threads = [threading.Thread(target=click) for _ in range(4)]
        [t.start() for t in threads]
        [t.join() for t in threads]
        self.assertEqual(sum(o[0] == "ok" for o in outcomes), 1, outcomes)
        self.assertFalse(list(case.dir.glob(".lock.*")), "no partial lock left behind")

    def test_unlocked_rename_race_is_refused_not_overwritten(self):
        """Two processes (no shared in-memory lock) both pass the existence check: the rename refuses the second."""
        case = self.store.example()
        case.check(NO_BUNDLE, "lab")
        case.make_lock(NO_BUNDLE, "coordinator")
        record = (case.lock_dir / "record.json").read_bytes()
        (case.lock_dir / "record.json").rename(case.lock_dir / "record.moved")   # simulate the check passing
        with self.assertRaisesRegex(sc.CaseError, "already locked"):
            case.make_lock(NO_BUNDLE, "coordinator")
        (case.lock_dir / "record.moved").rename(case.lock_dir / "record.json")
        self.assertEqual((case.lock_dir / "record.json").read_bytes(), record)

    def test_receipt_release_and_score_happen_once(self):
        case = self.walk_example()
        result = (case.dir / "result.json").read_bytes()
        receipt = (case.dir / "receipt.json").read_bytes()
        with self.assertRaisesRegex(sc.CaseError, "already been acknowledged"):
            case.receipt("lab")
        with self.assertRaisesRegex(sc.CaseError, "already released"):
            case.release("lab")
        with self.assertRaisesRegex(sc.CaseError, "already been scored"):
            case.score("coordinator")
        again = sc.CaseStore(self.tmp / "cases", self.tmp / "no-bundle").get(case.meta["id"])   # after a restart
        with self.assertRaisesRegex(sc.CaseError, "already been scored"):
            again.score("coordinator")
        self.assertEqual((case.dir / "result.json").read_bytes(), result)
        self.assertEqual((case.dir / "receipt.json").read_bytes(), receipt)

    def test_order_is_enforced(self):
        case = self.store.example()
        with self.assertRaisesRegex(sc.CaseError, "no lock"):
            case.receipt("lab")
        case.check(NO_BUNDLE, "lab")
        case.make_lock(NO_BUNDLE, "coordinator")
        with self.assertRaisesRegex(sc.CaseError, "only after the laboratory has acknowledged"):
            case.release("lab")
        with self.assertRaisesRegex(sc.CaseError, "not been released"):
            case.score("coordinator")

    def test_tampered_predictions_refuse_scoring_and_write_nothing(self):
        case = self.store.example()
        case.check(NO_BUNDLE, "lab")
        case.make_lock(NO_BUNDLE, "coordinator")
        case.receipt("lab")
        case.release("lab")
        with open(case.lock_dir / "predictions.csv", "a") as fh:
            fh.write("M1001,D501,rna,4,BRD-K00000000\n")
        with self.assertRaisesRegex(sc.CaseError, "predictions.csv changed"):
            case.score("coordinator")
        self.assertFalse((case.dir / "result.json").exists())
        self.assertIn("scoring refused", case.meta["history"][-1]["event"])

    def test_write_once_refuses_existing_file(self):
        p = self.tmp / "x.json"
        sc._write_once(p, b"1")
        with self.assertRaisesRegex(sc.CaseError, "never overwritten"):
            sc._write_once(p, b"2")
        self.assertEqual(p.read_bytes(), b"1")
        self.assertEqual([q.name for q in self.tmp.iterdir() if q.name.endswith(".tmp")], [])


class Blinding(Base):
    def test_roles_see_what_the_study_plan_allows(self):
        case = self.store.example()
        case.check(NO_BUNDLE, "lab")
        case.make_lock(NO_BUNDLE, "coordinator")
        for role in ("lab", "reader"):
            v = case.view(role, NO_BUNDLE)
            self.assertNotIn("picks", v)
            self.assertIn("picks_hidden", v)
            self.assertTrue(v["plate_map"])
            self.assertNotIn("rna", json.dumps(v["plate_map"]))
            names = zipfile.ZipFile(io.BytesIO(case.export(role, NO_BUNDLE)[1])).namelist()
            self.assertNotIn("SYNTHETIC-predictions.csv", names)
        reader = zipfile.ZipFile(io.BytesIO(case.export("reader", NO_BUNDLE)[1])).namelist()
        self.assertNotIn("SYNTHETIC-record.json", reader)
        coord = case.view("coordinator", NO_BUNDLE)
        self.assertEqual(len(coord["picks"]), coord["lock"]["n_models"])
        self.assertIn("SYNTHETIC-predictions.csv",
                      zipfile.ZipFile(io.BytesIO(case.export("coordinator", NO_BUNDLE)[1])).namelist())
        case.receipt("lab")
        case.release("lab")
        case.score("coordinator")
        self.assertIn("picks", case.view("lab", NO_BUNDLE), "picks are shown to everyone once the result exists")

    def test_each_action_belongs_to_one_role(self):
        case = self.store.example()
        case.check(NO_BUNDLE, "reader")
        with self.assertRaises(sc.NotAllowed):
            case.make_lock(NO_BUNDLE, "lab")
        case.make_lock(NO_BUNDLE, "coordinator")
        with self.assertRaises(sc.NotAllowed):
            case.receipt("coordinator")
        case.receipt("lab")
        with self.assertRaises(sc.NotAllowed):
            case.release("coordinator")
        case.release("lab")
        with self.assertRaises(sc.NotAllowed):
            case.score("lab")
        with self.assertRaises(sc.NotAllowed):
            case.view("someone", NO_BUNDLE)


class RealCaseWithoutBundle(Base):
    def test_incomplete_metadata_names_the_blocker_and_keeps_the_work(self):
        case = self.store.create("Incomplete", "two models")
        models = MODELS_HEADER + "M2001,D901,organoid,Bowel,primary,treatment_naive,<=5,no,yes\n" \
                                 "M2002,D902,organoid,Bowel,metastasis,pretreated,6-15,no,\n"
        case.save(texts={"models.csv": models})
        feas = case.check(NO_BUNDLE, "lab")["explained"]
        self.assertEqual(feas["status"], "ineligible")
        where = {i["where"] for i in feas["issues"] if i["level"] == "blocker"}
        self.assertIn("panel.csv", where)
        self.assertIn("profile_header.txt", where)
        self.assertIn("models.csv → profile_planned", where)
        for i in feas["issues"]:
            self.assertTrue(i["what"] and i["why"] and i["action"], i)
        again = sc.CaseStore(self.tmp / "cases", self.tmp / "no-bundle").get(case.meta["id"])
        v = again.view("lab", NO_BUNDLE)
        self.assertEqual(v["files"]["models.csv"]["text"], models)
        self.assertEqual(v["description"], "two models")
        self.assertEqual(again.stage()[1], "Fix the blocking issues, then check again.")

    def test_complete_metadata_without_bundle_is_could_not_verify_and_blocks_the_picks(self):
        case = self.store.create("Valid metadata, no bundle")
        src = self.tmp / "ex"
        pf.synthetic_example(src)
        case.save(texts={n: (src / n).read_text() for n in ("models.csv", "panel.csv")})
        case.upload("profile_header.txt", (src / "profile_header.txt").read_bytes())
        feas = case.check(NO_BUNDLE, "lab")["explained"]
        self.assertEqual(feas["status"], "could_not_verify")
        self.assertIn("could not be checked against the frozen model", feas["headline"])
        self.assertIn("Blocked", case.stage()[1])
        with self.assertRaises(sc.CaseError):
            case.upload("profiles.csv", b"model_code,1\nM1000,1\n", "coordinator")
        with self.assertRaises(sc.CaseError):
            case.make_lock(NO_BUNDLE, "coordinator")
        self.assertFalse(case.lock_dir.exists())

    def test_changed_inputs_need_a_new_check(self):
        case = self.store.create("Changes")
        src = self.tmp / "ex"
        pf.synthetic_example(src)
        case.save(texts={n: (src / n).read_text() for n in ("models.csv", "panel.csv")})
        case.upload("profile_header.txt", (src / "profile_header.txt").read_bytes())
        case.check(NO_BUNDLE, "lab")
        self.assertEqual(case.stage()[0], "checked")
        case.save(texts={"models.csv": (src / "models.csv").read_text().replace("Bowel", "Lung", 1)})
        self.assertEqual(case.stage(), ("describe", "The inputs changed since the last check: run the check again.", None))

    def test_profile_header_with_values_is_refused(self):
        case = self.store.create("Header")
        with self.assertRaisesRegex(sc.CaseError, "only the header line"):
            case.upload("profile_header.txt", b"model_code,TP53 (7157)\nM1000,4.2\n")
        self.assertFalse((case.inputs / "profile_header.txt").exists())

    def test_bundle_status_never_passes_a_missing_or_wrong_bundle(self):
        self.assertFalse(sc.bundle_status(self.tmp / "missing")["available"])
        fake = self.tmp / "fake"
        fake.mkdir()
        (fake / "manifest.json").write_text("{}")
        self.assertFalse(sc.bundle_status(fake)["available"])

    def test_practice_case_is_labelled_synthetic(self):
        case = self.store.create("Practice", synthetic=True)
        src = self.tmp / "ex"
        pf.synthetic_example(src)
        case.save(texts={n: (src / n).read_text() for n in ("models.csv", "panel.csv")})
        case.upload("profile_header.txt", (src / "profile_header.txt").read_bytes())
        self.assertTrue(case.check(NO_BUNDLE, "lab")["report"]["synthetic"])
        self.assertTrue(case.summary()["synthetic"])
        self.assertIn("PRACTICE", case.view("lab", NO_BUNDLE)["synthetic_banner"])


class ResultInWords(unittest.TestCase):
    def _result(self, verdict):
        c = {"n_donor_groups": 25, "estimate": -0.01, "lower": -0.05, "upper": 0.03, "level": 0.95, "sd": 0.1,
             "n_negative": 12, "n_positive": 10, "n_identical_picks_or_tie": 3}
        return {"primary": {"verdict": verdict, "rna_minus_drug_and_dose_95": c},
                "falsification": {"rna_minus_constant_profile": c, "rna_minus_wrong_donor": c},
                "models_excluded_incomplete_panel": 0, "rows_excluded_qc": 0}

    def test_every_registered_verdict_has_plain_words(self):
        for verdict in ("pilot only: report estimates, no conclusion", "RNA-guided picking is better",
                        "RNA-guided picking is better (statistically), but smaller than the minimum difference a "
                        "laboratory would act on",
                        "picks differ but the benefit is not shown to come from the donor's own profile",
                        "no practically meaningful benefit (equivalence)", "RNA-guided picking is worse",
                        "inconclusive"):
            out = sc.explain_result(self._result(verdict))
            self.assertEqual(out["verdict"], verdict)
            self.assertTrue(out["title"] and out["meaning"])
        self.assertIn("less than a laboratory would act on",
                      sc.explain_result(self._result("RNA-guided picking is better (statistically), but smaller "
                                                     "than the minimum difference a laboratory would act on"))["title"])

    def test_decision_rules_and_thresholds_are_unchanged(self):
        plan = ps.sap()
        self.assertEqual(plan["primary"]["mcid"], 0.05)
        self.assertEqual(plan["eligibility"]["min_gene_share"], 0.9)
        self.assertEqual(plan["frozen_model"]["arrays_sha256"],
                         "35f95bdb65d6f9dcf2d641042e7adbc82f9fedf60b965241f2dbd2ca78fba182")


class Server(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import workspace as ws
        cls.tmp = Path(tempfile.mkdtemp())
        cls.server = ws.make_server(ws.load_models("synthetic-demo", work_dir=cls.tmp), "127.0.0.1", 0,
                                    work_dir=cls.tmp, bundle=cls.tmp / "no-bundle")
        cls.thread = threading.Thread(target=cls.server.serve_forever, daemon=True)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.server.server_close()
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def call(self, method, path, body=None, role="lab", write=True, raw=False):
        port = self.server.server_address[1]
        conn = http.client.HTTPConnection("127.0.0.1", port, timeout=60)
        data = b"" if body is None else (body if isinstance(body, bytes) else json.dumps(body).encode())
        headers = {"X-QHL-Role": role, "Content-Length": str(len(data))}
        if write:
            headers["X-QHL-Workspace"] = "1"
        conn.request(method, path, body=data, headers=headers)
        r = conn.getresponse()
        payload = r.read()
        conn.close()
        return (r.status, dict(r.getheaders()), payload) if raw else (r.status, json.loads(payload))

    def test_retrospective_dose_comparison_without_a_bundle(self):
        status, _, page = self.call("GET", "/cases", raw=True)
        self.assertEqual(status, 200)
        self.assertIn(b"Does RNA improve the three picks?", page)
        status, result = self.call("GET", "/api/cases/prior-results", write=False)
        self.assertEqual(status, 200)
        self.assertEqual(result["partner_minimum_difference"], 0.05)
        self.assertEqual([d["dose_um"] for d in result["doses"]], [10, 0.625])
        for row, code in zip(result["doses"], [0, 2]):
            source = json.loads((ROOT / "experiments" / "cell-pick-3" / f"result-dose{code}.json").read_text())
            contrast = source["contrasts_donor_bootstrap_95"]["rna_vs_baseline"]
            self.assertEqual(row["difference"], contrast["estimate"])
            self.assertEqual(row["interval_95"], contrast["interval_95"])
            self.assertAlmostEqual(row["rna_mean"] - row["baseline_mean"], row["difference"])
            self.assertEqual((row["donors"], row["panels"]), (66, 1340))

    def test_page_api_and_blinding_over_http(self):
        status, headers, page = self.call("GET", "/cases", raw=True)
        self.assertEqual(status, 200)
        self.assertIn("script-src 'nonce-", headers["Content-Security-Policy"])
        self.assertIn(b"Try an example", page)
        self.assertIn(b"Create a case", page)
        status, listing = self.call("GET", "/api/cases")
        self.assertEqual(status, 200)
        self.assertFalse(listing["bundle"]["available"])
        self.assertEqual(self.call("POST", "/api/cases/example", {}, write=False)[0], 403)
        status, v = self.call("POST", "/api/cases/example", {})
        cid = v["case"]["id"]
        self.assertEqual(self.call("POST", f"/api/cases/{cid}/check", {})[0], 200)
        self.assertEqual(self.call("POST", f"/api/cases/{cid}/lock", {}, role="lab")[0], 403)
        status, v = self.call("POST", f"/api/cases/{cid}/lock", {}, role="coordinator")
        self.assertIn("picks", v)
        self.assertEqual(self.call("POST", f"/api/cases/{cid}/lock", {}, role="coordinator")[0], 409)
        status, v = self.call("GET", f"/api/cases/{cid}", role="lab")
        self.assertNotIn("picks", v)
        status, headers, data = self.call("GET", f"/api/cases/{cid}/export?role=reader", raw=True, write=False)
        self.assertEqual(status, 200)
        self.assertIn("SYNTHETIC-case-", headers["Content-Disposition"])
        self.assertNotIn("SYNTHETIC-predictions.csv", zipfile.ZipFile(io.BytesIO(data)).namelist())
        self.assertEqual(self.call("GET", "/api/cases/zzz", role="lab")[0], 409)
        status, headers, data = self.call("GET", "/api/cases/template.zip", raw=True, write=False)
        names = zipfile.ZipFile(io.BytesIO(data)).namelist()
        self.assertIn("SYNTHETIC-practice-files/models.csv", names)


@unittest.skipUnless((BUNDLE / "manifest.json").exists(), "frozen bundle not on this machine (kept outside Git)")
class WithFrozenBundle(Base):
    def test_real_model_path_matches_partner_study_predict(self):
        bundle = sc.bundle_status(BUNDLE)
        self.assertTrue(bundle["available"])
        src = self.tmp / "fx"
        pf.synthetic_example(src, n_donors=24, seed=11, bundle=BUNDLE)
        import cell_pick_predict as cpp
        genes = cpp.load_bundle(BUNDLE)["gene_ids"]
        rng = random.Random(11)
        models = [r["model_code"] for r in csv.DictReader(open(src / "models.csv"))]
        with open(src / "profiles.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["model_code"] + genes)
            for m in models:
                w.writerow([m] + [f"{max(0.0, rng.gauss(3, 2)):.3f}" for _ in genes])
        case = self.store.create("Practice with the frozen model", synthetic=True)
        case.save(texts={n: (src / n).read_text() for n in ("models.csv", "panel.csv")})
        case.upload("profile_header.txt", (src / "profile_header.txt").read_bytes())
        feas = case.check(bundle, "lab")["explained"]
        self.assertEqual(feas["status"], "eligible", feas)
        self.assertTrue(feas["bundle_verified"])
        with self.assertRaises(sc.NotAllowed):
            case.upload("profiles.csv", (src / "profiles.csv").read_bytes(), "lab")
        case.upload("profiles.csv", (src / "profiles.csv").read_bytes(), "coordinator")
        case.make_lock(bundle, "coordinator")
        record = json.loads((case.lock_dir / "record.json").read_text())
        self.assertTrue(record["synthetic"])
        self.assertEqual(record["bundle"]["arrays_sha256"], ps.sap()["frozen_model"]["arrays_sha256"])
        cli = self.tmp / "cli"
        cli.mkdir()
        for n in ("models.csv", "panel.csv", "profile_header.txt", "profiles.csv", pf.SYNTHETIC_MARKER):
            shutil.copyfile(src / n, cli / n)
        ps.predict(cli, BUNDLE, self.tmp / "cli-lock")
        self.assertEqual(ps.sha256_file(case.lock_dir / "predictions.csv"),
                         ps.sha256_file(self.tmp / "cli-lock" / "predictions.csv"))
        self.assertFalse(list(case.dir.glob(".predict-inputs.*")), "the copy of the profiles is removed")
        self.assertNotIn("profiles.csv", json.dumps(zipfile.ZipFile(io.BytesIO(
            case.export("coordinator", bundle)[1])).namelist()))


if __name__ == "__main__":
    unittest.main(verbosity=1)
