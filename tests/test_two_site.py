"""Two installs, one study (src/screen_case.py): the laboratory's install and the Helios coordinator's install share no
files; each hands the other only the transfer files its page names. These tests check that the laboratory's install
never holds the picks before the result, that a file for the wrong case, lock or install is refused with a specific
message and changes nothing, that repeated imports are harmless, and that both sides recover after a restart.

Runs without private data. Without the frozen bundle the coordinator cannot make real picks, so the tests below put a
REPLAYED lock (the SYNTHETIC example's fixed-seed picks, never model output) on the coordinator's case; the real-model
path is tested in WithFrozenBundle, skipped when the bundle is absent. Every file written here is SYNTHETIC."""
import io
import json
import shutil
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import partner_feasibility as pf  # noqa: E402
import partner_study as ps  # noqa: E402
import screen_case as sc  # noqa: E402

BUNDLE = ROOT / ".data-cache" / "cell-pick-1" / "bundle"
METHODS = ("drug_and_dose", "constant_profile", "wrong_donor", "pick_rank")


def rezip(data, change):
    """A transfer file with one of its files changed and the manifest re-fingerprinted (a well-formed file that
    belongs to something else)."""
    man, files = sc.read_transfer(data)
    change(man, files)
    man["files"] = {n: sc._sha(b) for n, b in files.items()}
    prefix = "SYNTHETIC-" if man["synthetic"] else ""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr(prefix + "transfer.json", json.dumps(man))
        for n, b in files.items():
            z.writestr(prefix + n, b)
    return buf.getvalue()


class Harness(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.fx = self.tmp / "lab-own-files"
        pf.synthetic_example(self.fx, n_donors=24, seed=sc.EXAMPLE_SEED)
        self.lab = self.store("lab")
        self.co = self.store("coordinator", bundle=self.tmp / "no-bundle")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def store(self, side, bundle=None):
        s = sc.CaseStore(self.tmp / side / "cases", bundle or self.tmp / "no-bundle")
        s.set_site(side)
        return s

    def reopen(self):
        """A restart: new store objects over the same folders."""
        self.lab = sc.CaseStore(self.tmp / "lab" / "cases", self.tmp / "no-bundle")
        self.co = sc.CaseStore(self.tmp / "coordinator" / "cases", self.tmp / "no-bundle")

    def lab_case(self, title="Two-site practice"):
        c = self.lab.create(title, synthetic=True)
        c.save(texts={n: (self.fx / n).read_text() for n in ("models.csv", "panel.csv")})
        c.upload("profile_header.txt", (self.fx / "profile_header.txt").read_bytes(), "lab")
        c.check(self.lab.bundle(), "lab")
        return c

    def replayed_lock(self, cc):
        """REPLAYED picks on the coordinator's case (no bundle in this test): the example's fixed-seed picks in the
        real lock format, marked synthetic and replayed. Not model output."""
        sc._example_lock(cc.inputs, cc.lock_dir, sc._now())

    def handed_over(self):
        c = self.lab_case()
        _, z = c.transfer("metadata", "lab")
        cc, _ = self.co.import_transfer(z)
        self.replayed_lock(cc)
        _, lock = cc.transfer("lock", "coordinator")
        return c, cc, lock


class TwoSites(Harness):
    # --------------------------------------------------------------------------------------------------------------
    def test_lab_check_without_bundle_says_what_it_checked_and_what_remains(self):
        c = self.lab_case()
        v = c.view("lab", self.lab.bundle())
        f = v["feasibility"]
        self.assertEqual(f["status"], "could_not_verify")
        self.assertTrue(f["checked_here"] and f["still_to_verify"])
        self.assertEqual([m["needed"] for m in f["milestones"]], [5, 20, 38])
        self.assertEqual(v["case"]["next_step"]["do"], "send")
        self.assertEqual(v["case"]["next_action"], "Send handoff to coordinator.")
        self.assertEqual(v["case"]["allowed_roles"], ["lab", "reader"])

    def test_handoff_keeps_the_case_id_and_the_synthetic_label(self):
        c = self.lab_case()
        name, z = c.transfer("metadata", "lab")
        self.assertTrue(name.startswith("SYNTHETIC-") and c.meta["id"] in name)
        self.assertTrue(all(n.startswith("SYNTHETIC-") for n in zipfile.ZipFile(io.BytesIO(z)).namelist()))
        self.assertEqual(c.summary()["next_action"], "Wait for the coordinator's verification report, then import it.")
        cc, note = self.co.import_transfer(z)
        self.assertEqual(cc.meta["id"], c.meta["id"])
        self.assertTrue(cc.meta["synthetic"])
        self.assertTrue((cc.inputs / pf.SYNTHETIC_MARKER).exists())
        self.assertEqual(cc.inputs_digest(), c.inputs_digest())
        self.assertEqual(cc.summary()["next_action"], "Verify eligibility with the frozen bundle.")
        self.assertEqual(self.co.import_transfer(z)[1][:16], "Already imported")

    def test_lab_install_never_holds_the_picks_before_the_result(self):
        c, cc, lock = self.handed_over()
        self.assertNotIn(b"predictions.csv\x00", lock)
        names = zipfile.ZipFile(io.BytesIO(lock)).namelist()
        self.assertFalse(any(n.endswith("predictions.csv") for n in names))
        self.lab.import_transfer(lock, c.meta["id"])
        self.assertEqual(c.summary()["next_action"], "Acknowledge this lock.")
        for p in c.dir.rglob("*"):
            if p.is_file():
                self.assertNotEqual(p.name, "predictions.csv")
                body = p.read_text(errors="replace")
                for w in METHODS:
                    self.assertNotIn(w, body, f"{p.name} mentions {w}")
        for role in ("lab", "reader"):
            v = c.view(role, self.lab.bundle())
            self.assertNotIn("picks", v)
            self.assertIn("not on this computer", v["picks_hidden"])
            _, z = c.export(role, self.lab.bundle())
            self.assertFalse(any(n.endswith("predictions.csv") for n in zipfile.ZipFile(io.BytesIO(z)).namelist()))
        with self.assertRaises(sc.NotAllowed):
            c.view("coordinator", self.lab.bundle())
        with self.assertRaises(sc.NotAllowed):
            c.check_role("coordinator")
        # the plate map still has what is needed to run every panel, sorted by compound (never pick order)
        rows = c._plate_map_rows()
        self.assertEqual(len(rows), 10 * json.loads((c.lock_dir / "record.json").read_text())["n_models"])
        self.assertTrue(all(r["exposure_h"] and r["replicate_wells"] and r["vehicle"] for r in rows))
        self.assertEqual(rows, sorted(rows, key=lambda r: (r["model_code"], r["compound_id"])))

    def test_full_study_both_sides_with_restarts(self):
        c, cc, lock = self.handed_over()
        cid = c.meta["id"]
        self.lab.import_transfer(lock, cid)
        self.reopen()
        c, cc = self.lab.get(cid), self.co.get(cid)
        self.assertEqual(c.summary()["next_action"], "Acknowledge this lock.")
        self.assertEqual(cc.summary()["next_action"], "Import the lab's acknowledgement when it arrives.")
        c.receipt("lab", "SYNTHETIC: no real timestamp")
        self.assertEqual(c.summary()["next_action"], "Send acknowledgement to coordinator.")
        _, ack = c.transfer("acknowledgement", "lab")
        self.co.import_transfer(ack, cid)
        self.assertEqual(cc.summary()["next_action"], "Import released outcomes when the laboratory sends them.")
        c.release("lab", sc._example_outcomes(cc.lock_dir / "predictions.csv"))
        with self.assertRaises(sc.CaseError):
            c.release("lab", sc._example_outcomes(cc.lock_dir / "predictions.csv"))
        self.assertTrue(json.loads((c.dir / "release" / "release.json").read_text())["synthetic"])
        _, rel = c.transfer("release", "lab")
        self.co.import_transfer(rel, cid)
        self.assertIn("Already imported", self.co.import_transfer(rel, cid)[1])
        self.assertEqual(cc.summary()["next_action"], "Score once.")
        cc.score("coordinator")
        with self.assertRaises(sc.CaseError):
            cc.score("coordinator")
        _, res = cc.transfer("result", "coordinator")
        self.assertIsNone(cc.summary()["next_role"])
        self.lab.import_transfer(res, cid)
        self.assertIn("Already imported", self.lab.import_transfer(res, cid)[1])
        self.reopen()
        c = self.lab.get(cid)
        self.assertEqual(c.summary()["stage"], "scored")
        v = c.view("lab", self.lab.bundle())
        self.assertIn("picks", v)
        self.assertTrue(v["result"]["raw"]["synthetic"])
        self.assertEqual((c.dir / "result.json").read_bytes(), (self.co.get(cid).dir / "result.json").read_bytes())

    def test_wrong_case_is_refused_and_changes_nothing(self):
        c, cc, lock = self.handed_over()
        other = self.lab_case("Another practice case")
        before = sorted(p.name for p in other.dir.rglob("*"))
        with self.assertRaisesRegex(sc.CaseError, "not for the case open here"):
            self.lab.import_transfer(lock, other.meta["id"])
        self.assertEqual(sorted(p.name for p in other.dir.rglob("*")), before)
        self.assertEqual(other.summary()["next_action"], "Send handoff to coordinator.")
        # the right case still imports it afterwards
        self.lab.import_transfer(lock, c.meta["id"])
        self.assertEqual(c.summary()["stage"], "locked")

    def test_a_case_missing_from_this_install_is_named(self):
        c, cc, lock = self.handed_over()
        elsewhere = sc.CaseStore(self.tmp / "lab-elsewhere" / "cases", self.tmp / "no-bundle")
        elsewhere.set_site("lab")
        with self.assertRaisesRegex(sc.CaseError, "is not on this install"):
            elsewhere.import_transfer(lock)

    def test_wrong_install_is_refused(self):
        c = self.lab_case()
        _, z = c.transfer("metadata", "lab")
        with self.assertRaisesRegex(sc.CaseError, "for the helios coordinator"):
            self.lab.import_transfer(z)
        one = sc.CaseStore(self.tmp / "one-machine" / "cases")
        with self.assertRaisesRegex(sc.CaseError, "not set up"):
            one.import_transfer(z)

    def test_wrong_lock_is_refused_on_both_sides(self):
        c, cc, lock = self.handed_over()
        cid = c.meta["id"]
        # a second, different lock record for the same case: the laboratory keeps the first
        self.lab.import_transfer(lock, cid)
        other_lock = rezip(lock, lambda m, f: f.__setitem__("record.json", f["record.json"].replace(b'"n_models"', b'"note": "x", "n_models"')))
        with self.assertRaisesRegex(sc.CaseError, "already holds lock"):
            self.lab.import_transfer(other_lock, cid)
        self.assertEqual(c.summary()["stage"], "locked")
        # an acknowledgement for a different lock: the coordinator refuses it and stays where it was
        c.receipt("lab")
        _, ack = c.transfer("acknowledgement", "lab")

        def other_record(m, f):
            rc = json.loads(f["receipt.json"])
            rc["record_sha256"] = "0" * 64
            f["receipt.json"] = json.dumps(rc).encode()
        with self.assertRaisesRegex(sc.CaseError, "is for lock 000000000000"):
            self.co.import_transfer(rezip(ack, other_record), cid)
        self.assertFalse((cc.dir / "receipt.json").exists())
        self.assertEqual(cc.summary()["next_action"], "Import the lab's acknowledgement when it arrives.")
        self.co.import_transfer(ack, cid)
        self.assertEqual(cc.summary()["stage"], "acknowledged")

    def test_lock_for_other_inputs_is_refused(self):
        c = self.lab_case()
        _, z = c.transfer("metadata", "lab")
        cc, _ = self.co.import_transfer(z)
        self.replayed_lock(cc)
        _, lock = cc.transfer("lock", "coordinator")
        panel = (c.inputs / "panel.csv").read_text()
        c.save(texts={"panel.csv": panel + panel.splitlines()[1].replace("0.625", "1.25") + "\n"})
        with self.assertRaisesRegex(sc.CaseError, "different panel.csv"):
            self.lab.import_transfer(lock, c.meta["id"])
        self.assertFalse((c.lock_dir).exists())

    def test_damaged_or_foreign_files_are_refused(self):
        c = self.lab_case()
        _, z = c.transfer("metadata", "lab")
        with self.assertRaisesRegex(sc.CaseError, "not a zip"):
            self.co.import_transfer(b"model_code,donor\n")
        _, record = c.export("lab", self.lab.bundle())
        with self.assertRaisesRegex(sc.CaseError, "no transfer.json"):
            self.co.import_transfer(record)
        bad = io.BytesIO()
        with zipfile.ZipFile(io.BytesIO(z)) as src, zipfile.ZipFile(bad, "w") as out:
            for n in src.namelist():
                b = src.read(n)
                out.writestr(n, b.replace(b"M1000", b"M9999") if n.endswith("models.csv") else b)
        with self.assertRaisesRegex(sc.CaseError, "does not match its fingerprint"):
            self.co.import_transfer(bad.getvalue())
        self.assertEqual(self.co.list(), [])

    def test_release_import_rejects_mismatched_outcomes_and_keeps_the_first(self):
        c, cc, lock = self.handed_over()
        cid = c.meta["id"]
        self.lab.import_transfer(lock, cid)
        c.receipt("lab")
        c.release("lab", sc._example_outcomes(cc.lock_dir / "predictions.csv"))
        _, rel = c.transfer("release", "lab")
        tampered = rezip(rel, lambda m, f: f.__setitem__("tumour_response.csv", f["tumour_response.csv"] + b"M1000,X,0.625,120,0,3,yes\n"))
        with self.assertRaisesRegex(sc.CaseError, "does not describe"):
            self.co.import_transfer(tampered, cid)
        self.assertFalse((cc.dir / "release").exists())
        self.co.import_transfer(rel, cid)
        self.assertEqual(cc.summary()["stage"], "released")

    def test_roles_and_sides(self):
        c, cc, _ = self.handed_over()
        with self.assertRaises(sc.NotAllowed):
            cc.check_role("lab")
        with self.assertRaises(sc.NotAllowed):
            cc.receipt(cc.check_role("coordinator"))
        with self.assertRaisesRegex(sc.CaseError, "arrive from a laboratory"):
            self.co.create("A coordinator case")
        with self.assertRaisesRegex(sc.CaseError, "already holds cases"):
            self.lab.set_site("coordinator")
        _, z2 = self.lab_case("Unlocked").transfer("metadata", "lab")
        unlocked, _ = self.co.import_transfer(z2)
        with self.assertRaisesRegex(sc.CaseError, "came from the laboratory's handoff"):
            unlocked.save(texts={"models.csv": "x"})
        with self.assertRaisesRegex(sc.CaseError, "sent by the"):
            c.transfer("lock", "lab")
        # the one-machine example still runs every role on a laboratory install
        ex = self.lab.example()
        ex.check(self.lab.bundle(), "lab")
        ex.make_lock(self.lab.bundle(), "coordinator")
        self.assertIn("picks", ex.view("coordinator", self.lab.bundle()))


class Servers(unittest.TestCase):
    """Two server processes' worth of state over HTTP: separate work folders, files passed only as request bodies."""

    def setUp(self):
        import threading
        import workspace as ws
        self.tmp = Path(tempfile.mkdtemp())
        self.servers = {}
        for side in ("lab", "coordinator"):
            work = self.tmp / side
            srv = ws.make_server(ws.load_models("synthetic-demo", work_dir=work), "127.0.0.1", 0, work_dir=work,
                                 bundle=self.tmp / "no-bundle", site=side)
            threading.Thread(target=srv.serve_forever, daemon=True).start()
            self.servers[side] = srv
        self.fx = self.tmp / "fx"
        pf.synthetic_example(self.fx, n_donors=24, seed=sc.EXAMPLE_SEED)

    def tearDown(self):
        for srv in self.servers.values():
            srv.shutdown()
            srv.server_close()
        shutil.rmtree(self.tmp, ignore_errors=True)

    def call(self, side, method, path, body=None, role="lab", raw=False):
        import http.client
        conn = http.client.HTTPConnection("127.0.0.1", self.servers[side].server_address[1], timeout=60)
        data = b"" if body is None else (body if isinstance(body, bytes) else json.dumps(body).encode())
        conn.request(method, path, body=data, headers={"X-QHL-Role": role, "X-QHL-Workspace": "1",
                                                       "Content-Length": str(len(data))})
        r = conn.getresponse()
        payload = r.read()
        conn.close()
        return (r.status, dict(r.getheaders()), payload) if raw else (r.status, json.loads(payload))

    def test_handoff_over_http(self):
        status, listing = self.call("lab", "GET", "/api/cases")
        self.assertEqual(listing["site"], "lab")
        status, v = self.call("lab", "POST", "/api/cases/new", {"title": "HTTP practice", "synthetic": True})
        cid = v["case"]["id"]
        self.call("lab", "POST", f"/api/cases/{cid}/save",
                  {"texts": {n: (self.fx / n).read_text() for n in ("models.csv", "panel.csv")}})
        self.call("lab", "POST", f"/api/cases/{cid}/upload?file=profile_header.txt",
                  (self.fx / "profile_header.txt").read_bytes())
        status, v = self.call("lab", "POST", f"/api/cases/{cid}/check", {})
        self.assertEqual(v["case"]["next_step"]["kind"], "metadata")
        self.assertEqual(self.call("lab", "GET", f"/api/cases/{cid}", role="coordinator")[0], 403)
        self.assertEqual(self.call("lab", "GET", f"/api/cases/{cid}/export?role=coordinator", role="coordinator")[0], 403)
        status, headers, z = self.call("lab", "GET", f"/api/cases/{cid}/transfer/metadata?role=lab", raw=True)
        self.assertEqual(status, 200)
        self.assertIn("SYNTHETIC-" + cid + "-step1-metadata-for-coordinator.zip", headers["Content-Disposition"])
        self.assertEqual(self.call("lab", "POST", "/api/cases/import", z)[0], 409)        # wrong install
        self.assertEqual(self.call("coordinator", "POST", "/api/cases/new", {"title": "x"})[0], 409)
        status, v = self.call("coordinator", "POST", "/api/cases/import", z, role="lab")
        self.assertEqual(status, 200)
        self.assertEqual((v["case"]["id"], v["role"]), (cid, "coordinator"))
        self.assertTrue(v["notice"].startswith("Imported"))
        self.assertTrue(self.call("coordinator", "POST", "/api/cases/import", z)[1]["notice"].startswith("Already"))
        self.assertEqual(self.call("coordinator", "POST", f"/api/cases/{cid}/receipt", {}, role="lab")[0], 403)
        status, v = self.call("coordinator", "POST", f"/api/cases/{cid}/check", {}, role="coordinator")
        self.assertIn("Blocked", v["case"]["next_action"])                               # no bundle here
        self.assertEqual(self.call("coordinator", "GET", f"/api/cases/{cid}/transfer/verification?role=coordinator",
                                   role="coordinator")[0], 409)
        self.assertEqual(self.call("lab", "POST", "/api/cases/site", {"site": "coordinator"})[0], 409)


@unittest.skipUnless((BUNDLE / "manifest.json").exists(), "frozen bundle not on this machine (kept outside Git)")
class WithFrozenBundle(Harness):
    """The coordinator verifies and locks with the real frozen model; its picks equal partner_study.predict's."""

    def test_coordinator_verifies_and_locks_with_the_frozen_model(self):
        fx = self.tmp / "fx24"
        pf.synthetic_example(fx, n_donors=24, seed=11, bundle=BUNDLE)
        import csv
        import random
        import cell_pick_predict as cpp
        genes = cpp.load_bundle(BUNDLE)["gene_ids"]
        rng = random.Random(11)       # invented untreated profiles
        with open(fx / "models.csv", newline="") as fh:
            models = [r["model_code"] for r in csv.DictReader(fh)]
        with open(fx / "profiles.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["model_code"] + genes)
            for m in models:
                w.writerow([m] + [f"{max(0.0, rng.gauss(3, 2)):.3f}" for _ in genes])
        co = sc.CaseStore(self.tmp / "co-real" / "cases", BUNDLE)
        co.set_site("coordinator")
        c = self.lab.create("Real-model practice", synthetic=True)
        c.save(texts={n: (fx / n).read_text() for n in ("models.csv", "panel.csv")})
        c.upload("profile_header.txt", (fx / "profile_header.txt").read_bytes(), "lab")
        c.check(self.lab.bundle(), "lab")
        _, z = c.transfer("metadata", "lab")
        cc, _ = co.import_transfer(z)
        cc.check(co.bundle(), "coordinator")
        self.assertEqual(cc.summary()["next_action"], "Send verification report to lab.")
        _, ver = cc.transfer("verification", "coordinator")
        self.lab.import_transfer(ver, c.meta["id"])
        self.assertEqual(c.summary()["stage_label"], "Verified: eligible")
        cc.upload("profiles.csv", (fx / "profiles.csv").read_bytes(), "coordinator")
        cc.make_lock(co.bundle(), "coordinator")
        src = self.tmp / "cli-in"
        src.mkdir()
        for n in ("models.csv", "panel.csv", "profile_header.txt", pf.SYNTHETIC_MARKER):
            shutil.copyfile(cc.inputs / n, src / n)
        shutil.copyfile(fx / "profiles.csv", src / "profiles.csv")
        ps.predict(src, BUNDLE, self.tmp / "cli-lock")
        self.assertEqual((cc.lock_dir / "predictions.csv").read_bytes(), (self.tmp / "cli-lock" / "predictions.csv").read_bytes())
        _, lock = cc.transfer("lock", "coordinator")
        self.lab.import_transfer(lock, c.meta["id"])
        self.assertFalse((c.lock_dir / "predictions.csv").exists())
        self.assertIsNotNone(json.loads((c.lock_dir / "record.json").read_text())["bundle"])


if __name__ == "__main__":
    unittest.main()
