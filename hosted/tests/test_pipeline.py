"""The contribution programme and the offline model pipeline, exercised end to end through the real API
with synthetic data from three labs.

Run:  python hosted/tests/test_pipeline.py     (needs the PostgreSQL variables in hosted/deploy/dev.env.example)

What is proved here:
  * a contribution is refused unless every condition holds (gate, frozen case with outcomes, explicit
    per-purpose answers, a second person in the lab, an authorisation the operator has verified);
  * the record that leaves a workspace is rebuilt from an allowlist and carries no local identifier;
  * untested, withheld, pooled, conflicting and failed-QC targets never become labels;
  * a duplicate, a correction and a withdrawal each do what the design says;
  * the offline fit reads training labels only; changing them changes the weights; changing held-out
    outcomes cannot change the picks that were frozen before those outcomes were read;
  * a model that misses the bar cannot be promoted; a synthetic model can never serve researchers;
  * rollback returns to binding only in one command; a tampered artifact is not served;
  * with no eligible real data the public status is "insufficient data" and the order stays binding only.

Every number these tests produce comes from seeded synthetic data with a planted effect. None of it is a
scientific result and none of it is reported as one.
"""
import contextlib
import io
import json
import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from hosted import cli, modeling, worker                      # noqa: E402
from hosted.tests.support import FIELDS, Stack, outcomes_csv   # noqa: E402

DATASET = "post_vaccination_readout"
NULL_DATASET = "baseline_recognition"
PURPOSES = {"quality_review": True, "model_evaluation": True, "model_training": True}


def planted_case(patient, seed, n=12, signal=True, specimen="SYNTH-S1"):
    """One synthetic patient. Most targets are confident binders, so the three picks are a real choice.
    With ``signal`` the recognised target is the one with the highest tumour abundance, which binding alone
    does not find. Without it the recognised target is simply the strongest binder, so binding alone is
    already right for every patient and no model can do better."""
    rng = random.Random(seed)
    rows, ids, abundance, binding = [FIELDS], [], [], []
    for i in range(1, n + 1):
        cid = f"SYNTHETIC-T{i:04d}"
        ids.append(cid)
        tpm = round(rng.uniform(1, 90), 1)
        abundance.append(tpm)
        nm = round(rng.uniform(20, 480), 1)
        binding.append(nm)
        rows.append(",".join(str(x) for x in (
            cid, patient, specimen, "", "", "", nm, tpm, "tpm", "HLA-A*02:01",
            round(rng.uniform(0.2, 4), 2), round(rng.uniform(0.2, 0.7), 2), round(rng.uniform(0.05, 3), 2),
            round(rng.uniform(0, 0.5), 2))))
    winner = max(range(n), key=lambda i: abundance[i]) if signal else min(range(n), key=lambda i: binding[i])
    states = ["tested_positive" if i == winner else "tested_negative" for i in range(n)]
    return "\r\n".join(rows) + "\r\n", ids, states


class Pipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stack = Stack(HELIOS_GATE_CONTRIBUTIONS="synthetic")
        s = cls.stack
        cls.people = {u: s.browser(u) for u in ("ada", "ben", "chen", "dana", "fay", "gus")}
        cls.labs = {}
        for owner, second, name in (("ada", "ben", "Lab one"), ("chen", "dana", "Lab two"), ("fay", "gus", "Lab three")):
            cls.labs[owner] = cls.people[owner].make_lab(name)
            cls.people[owner].invite(cls.people[second], "reviewer")
        cls.receipts = {}

    @classmethod
    def tearDownClass(cls):
        cls.stack.close()

    # ------------------------------------------------------------------ helpers
    def operator(self, *argv):
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            return cli.main(list(argv), settings=self.stack.settings)

    def worker_pass(self):
        with worker.connect(self.stack.settings) as conn:
            return worker.once(self.stack.settings, conn)

    def frozen_case(self, browser, patient, seed, dataset=DATASET, signal=True, states=None, n=12,
                    specimen="SYNTH-S1"):
        text, ids, truth = planted_case(patient, seed, n=n, signal=signal, specimen=specimen)
        r = browser.import_case(text)
        self.assertEqual(r.status_code, 200, r.text)
        data = r.json()
        case_id = data["view"]["meta"]["case_id"]
        saved = browser.post(browser.case(case_id, "/studio-drafts"), {
            "basis": data["basis"], "ids": data["ordering"]["starting_set"], "revision": 0, "name": "Draft", "note": ""})
        self.assertEqual(saved.status_code, 200, saved.text)
        frozen = browser.post(browser.case(case_id, "/freeze"), {
            "draft_revision": 1, "expect_version": saved.json()["case_version"], "endpoint_dataset": dataset})
        self.assertEqual(frozen.status_code, 200, frozen.text)
        time_point = "before first dose" if dataset == NULL_DATASET else "week 12 after first dose"
        out = browser.post(browser.case(case_id, "/outcomes"), {"file": {"name": "outcomes.csv", "text": outcomes_csv(
            ids, states or truth, patient=patient, specimen=specimen, dataset=dataset, time_point=time_point)}})
        self.assertEqual(out.status_code, 200, out.text)
        return case_id, ids, states or truth

    def prepare(self, browser, case_id, purposes=PURPOSES, **override):
        preview = browser.post(browser.case(case_id, "/contribution/preview"))
        self.assertEqual(preview.status_code, 200, preview.text)
        body = {"purposes": purposes, "terms_version": preview.json()["terms_version"], "reviewed_preview": True,
                "payload_sha256": preview.json()["payload_sha256"]}
        body.update(override)
        return browser.post(browser.case(case_id, "/contribution"), body), preview.json()

    def contribute(self, owner, second, patient, seed, **kw):
        a, b = self.people[owner], self.people[second]
        case_id, _, _ = self.frozen_case(a, patient, seed, **kw)
        prepared, _ = self.prepare(a, case_id)
        self.assertEqual(prepared.status_code, 200, prepared.text)
        done = b.post(b.lab_path(f"/contributions/{prepared.json()['request']}/review"),
                      {"decision": "approve", "confirm": True})
        self.assertEqual(done.status_code, 200, done.text)
        self.assertEqual(done.json()["status"], "quarantined")
        return done.json()["receipt"], case_id

    def authorise(self, owner, purposes=tuple(PURPOSES)):
        for purpose in purposes:
            r = self.people[owner].post(self.people[owner].lab_path("/authorizations"), {
                "purpose": purpose, "basis_ref": "Synthetic rehearsal agreement SR-01", "valid_days": 365})
            self.assertEqual(r.status_code, 200, r.text)
            self.assertFalse(r.json()["verified"])
            self.assertEqual(self.operator("verify-authorization", r.json()["id"], "--by", "Test operator",
                                           "--reason", "rehearsal document checked"), 0)

    def restricted(self, query, args=()):
        return self.stack.all(query, args)

    # ------------------------------------------------------------------ 1. refusal
    def test_01_the_gate_is_off_unless_switched_on(self):
        closed = Stack()                                   # default configuration: contributions off
        try:
            ada, ben = closed.browser("ada"), closed.browser("ben")
            ada.make_lab("Closed lab")
            ada.invite(ben, "reviewer")
            text, ids, truth = planted_case("SYNTH-GATE", 5)
            data = ada.import_case(text).json()
            case_id = data["view"]["meta"]["case_id"]
            saved = ada.post(ada.case(case_id, "/studio-drafts"), {"basis": data["basis"], "revision": 0,
                             "ids": data["ordering"]["starting_set"], "name": "Draft", "note": ""}).json()
            ada.post(ada.case(case_id, "/freeze"), {"draft_revision": 1, "expect_version": saved["case_version"],
                                                    "endpoint_dataset": DATASET})
            ada.post(ada.case(case_id, "/outcomes"), {"file": {"name": "o.csv", "text": outcomes_csv(
                ids, truth, patient="SYNTH-GATE")}})
            r = ada.post(ada.case(case_id, "/contribution/preview"))
            self.assertEqual(r.status_code, 409, r.text)
            self.assertIn("closed on this instance", r.json()["error"])
            self.assertEqual(closed.one("select count(*) as n from ws.contribution_requests")["n"], 0)
            self.assertEqual(closed.one("select count(*) as n from restricted.contributions")["n"], 0)
            self.assertFalse(ada.get(ada.case(case_id)).json()["hosted"]["contribution"]["available"])
        finally:
            closed.close()
            from hosted import logsafe
            logsafe.set_sink(self.stack.lines.append)

    def test_02_every_condition_is_required(self):
        ada, ben = self.people["ada"], self.people["ben"]
        # Not frozen, then frozen without outcomes: nothing to contribute.
        text, ids, truth = planted_case("SYNTH-COND", 11)
        data = ada.import_case(text).json()
        case_id = data["view"]["meta"]["case_id"]
        r = ada.post(ada.case(case_id, "/contribution/preview"))
        self.assertEqual(r.status_code, 409)
        self.assertIn("Freeze", r.json()["error"])
        saved = ada.post(ada.case(case_id, "/studio-drafts"), {"basis": data["basis"], "revision": 0,
                         "ids": data["ordering"]["starting_set"], "name": "Draft", "note": ""}).json()
        ada.post(ada.case(case_id, "/freeze"), {"draft_revision": 1, "expect_version": saved["case_version"],
                                                "endpoint_dataset": DATASET})
        r = ada.post(ada.case(case_id, "/contribution/preview"))
        self.assertIn("outcomes", r.json()["error"])
        ada.post(ada.case(case_id, "/outcomes"), {"file": {"name": "o.csv", "text": outcomes_csv(
            ids, truth, patient="SYNTH-COND")}})

        # Permission is asked per purpose and never assumed.
        none = dict.fromkeys(PURPOSES, False)
        for purposes, needle in ((none, "No reuse purpose"), ({"quality_review": True}, "each reuse purpose"),
                                 (dict(PURPOSES, model_training="yes"), "each reuse purpose"),
                                 (dict(none, model_training=True), "quality review"), (None, "each reuse purpose")):
            r, _ = self.prepare(ada, case_id, purposes)
            self.assertEqual(r.status_code, 409, r.text)
            self.assertIn(needle, r.json()["error"])
        for override, needle in (({"reviewed_preview": False}, "preview"), ({"terms_version": "older"}, "terms"),
                                 ({"payload_sha256": "0" * 64}, "changed")):
            r, _ = self.prepare(ada, case_id, **override)
            self.assertEqual(r.status_code, 409, r.text)
            self.assertIn(needle, r.json()["error"])
        self.assertEqual(self.stack.one("select count(*) as n from ws.contribution_requests")["n"], 0)

        prepared, preview = self.prepare(ada, case_id)
        self.assertEqual(prepared.status_code, 200, prepared.text)
        request = prepared.json()["request"]
        again, _ = self.prepare(ada, case_id)
        self.assertEqual(again.status_code, 409)                                   # the same record twice
        review = lambda who, **body: who.post(who.lab_path(f"/contributions/{request}/review"), body)
        self.assertEqual(review(ada, decision="approve").status_code, 409)         # approval not confirmed
        r = review(ada, decision="approve", confirm=True)                          # the preparer cannot approve
        self.assertEqual(r.status_code, 409)
        self.assertIn("different person", r.json()["error"])
        r = review(ben, decision="approve", confirm=True)                          # no authorisation on file
        self.assertEqual(r.status_code, 409)
        self.assertIn("no verified authorisation", r.json()["error"])
        for purpose in PURPOSES:                                                   # recorded but not verified
            self.assertEqual(ada.post(ada.lab_path("/authorizations"), {
                "purpose": purpose, "basis_ref": "Synthetic agreement SR-00", "valid_days": 30}).status_code, 200)
        self.assertEqual(ben.post(ben.lab_path("/authorizations"), {                # only an owner may record one
            "purpose": "quality_review", "basis_ref": "Synthetic agreement", "valid_days": 30}).status_code, 403)
        self.assertEqual(ada.post(ada.lab_path("/authorizations"), {                # identifying text is refused
            "purpose": "quality_review", "basis_ref": "ask jane@hospital.example", "valid_days": 30}).status_code, 409)
        self.assertIn("no verified authorisation", review(ben, decision="approve", confirm=True).json()["error"])
        self.assertEqual(self.stack.one("select count(*) as n from restricted.contributions")["n"], 0)
        # A lab member cannot mark its own authorisation verified: the web role has no such right.
        with self.stack.sql("helios_app") as conn:
            with self.assertRaises(Exception):
                conn.execute("update core.lab_authorizations set verified_at = now()")
        self.authorise("ada")
        done = review(ben, decision="approve", confirm=True)
        self.assertEqual(done.status_code, 200, done.text)
        self.assertEqual(done.json()["status"], "quarantined")
        type(self).first = (done.json()["receipt"], case_id, preview)
        self.assertEqual(review(ben, decision="approve", confirm=True).status_code, 409)   # already submitted
        row = self.stack.one("select state, review, purposes, prepared_by <> approved_by as two from "
                             "restricted.contributions where receipt_id = %s", (done.json()["receipt"],))
        self.assertEqual((row["state"], row["review"], row["two"]), ("quarantined", None, True))
        self.assertEqual(sorted(row["purposes"]), sorted(PURPOSES))

    def test_03_what_leaves_is_an_allowlist(self):
        receipt, case_id, preview = self.first
        stored = self.stack.one("select payload, lab_token, donor_token, case_token, lab_id from "
                                "restricted.contributions where receipt_id = %s", (receipt,))
        self.assertEqual(stored["payload"], preview["record"])
        blob = json.dumps(stored["payload"]) + stored["lab_token"] + stored["donor_token"] + stored["case_token"]
        for marker in ("SYNTH-COND", "SYNTHETIC-T", "SYNTH-S1", "HLA-", "o.csv", "candidates.csv", "ELISPOT",
                       "week 12", "Synthetic assay run", case_id, str(stored["lab_id"]), "ada@", "Lab one"):
            self.assertNotIn(marker, blob, marker)
        self.assertEqual(set(stored["payload"]), {"format", "synthetic", "endpoint_dataset", "assay_class",
                         "time_point_days", "threshold", "units", "selection_method", "outcome_table_version",
                         "frozen", "targets", "counts"})
        self.assertEqual(set(stored["payload"]["targets"][0]),
                         {"t", "frozen_position", "eligible", "inputs", "result_state", "value", "qc_status"})
        self.assertEqual((stored["payload"]["assay_class"], stored["payload"]["time_point_days"]), ("elispot", 84))
        self.assertTrue(stored["payload"]["synthetic"])
        self.assertEqual(len(preview["never_included"]), 7)
        self.assertEqual([p["id"] for p in preview["purposes"]], list(PURPOSES))
        # Receipts are visible to the lab's reviewers and to nobody in another lab.
        mine = self.people["ben"].get(self.people["ben"].lab_path("/contributions")).json()
        self.assertEqual([r["receipt_id"] for r in mine["receipts"]], [receipt])
        other = self.people["chen"].get(self.people["chen"].lab_path("/contributions")).json()
        self.assertEqual(other["receipts"], [])
        chen = self.people["chen"]
        self.assertEqual(chen.post(chen.lab_path(f"/receipts/{receipt}/withdraw"),
                                   {"reason": "submitted_in_error"}).status_code, 404)
        self.assertEqual(chen.get(f"/api/labs/{self.labs['ada']}/contributions").status_code, 404)

    # ------------------------------------------------------------------ 2. labelling
    def test_04_only_tested_quality_passed_calls_are_labels(self):
        states = ["tested_positive", "tested_negative", "untested", "failed_qc", "withheld", "pooled",
                  "conflicting", "unknown", "tested_negative", "tested_negative", "tested_negative", "tested_negative"]
        receipt, _ = self.contribute("ada", "ben", "SYNTH-LABEL", 21, states=states)
        payload = self.stack.one("select payload from restricted.contributions where receipt_id = %s",
                                 (receipt,))["payload"]
        self.assertEqual([t["result_state"] for t in payload["targets"]], states)
        rows = modeling.labeled_rows(payload, "d")
        self.assertEqual([r["tested"] for r in rows], [True, True] + [False] * 6 + [True] * 4)
        self.assertEqual(sum(r["recognized"] for r in rows), 1)
        self.assertTrue(all(r["recognized"] is None and r["tested"] is None for r in modeling.feature_rows(payload, "d")))
        # Nothing a researcher did in the page is in the record: no clicks, bookmarks, edits or answers.
        self.assertFalse(any(k in json.dumps(payload) for k in ("click", "bookmark", "note", "question", "answer")))
        type(self).label_receipt = receipt

    # ------------------------------------------------------------------ 3. rehearsal
    def test_05_insufficient_data_is_reported_as_such(self):
        first = self.worker_pass()
        by = {(d["endpoint_dataset"], d["synthetic"]): d for d in first["datasets"]}
        self.assertEqual(by[(DATASET, True)]["status"], "insufficient data")
        self.assertEqual(by[(DATASET, True)]["independent_donors"], 2)
        self.assertEqual(first["reviewed"], {"accepted": 2, "rejected": 0, "held": 0, "awaiting_operator": 0})
        for dataset in (DATASET, NULL_DATASET, "paired_newly_detected"):
            self.assertEqual(by[(dataset, False)]["status"], "insufficient data")      # no real data at all
        self.assertEqual(self.restricted("select count(*) as n from restricted.model_versions")[0]["n"], 0)
        public = self.stack.browser().get("/api/public/status").json()
        self.assertEqual(public["ranking"]["status"], "binding_only")
        self.assertEqual(public["contributions"]["status"], "insufficient data")
        self.assertEqual(public["contributions"]["accepted_records"], "fewer than 5")   # synthetic never counted

    def test_06_three_labs_contribute_and_one_evaluation_is_run(self):
        self.authorise("chen")
        self.authorise("fay")
        plan = (("ada", "ben", "A", 14), ("chen", "dana", "B", 16), ("fay", "gus", "C", 15))
        for owner, second, tag, count in plan:                      # lab three joins last: it is held out whole
            for i in range(count):
                receipt, case_id = self.contribute(owner, second, f"SYNTH-{tag}{i:02d}", 100 * ord(tag) + i)
                self.receipts.setdefault(owner, []).append((receipt, case_id))
        result = self.worker_pass()
        cycle = next(d for d in result["datasets"] if d["endpoint_dataset"] == DATASET and d["synthetic"])
        self.assertEqual(cycle["status"], "evaluated", cycle)
        self.assertEqual(cycle["independent_donors"], 47)
        model = self.stack.one("select * from restricted.model_versions")
        type(self).model = model["id"]
        self.assertTrue(model["id"].startswith("synthetic-"))
        self.assertTrue(model["synthetic"])
        record = model["record"]
        external_lab = self.stack.one("select distinct c.lab_id from restricted.evaluations e join "
                                      "restricted.snapshot_items i on i.snapshot_id = e.snapshot_id join "
                                      "restricted.contributions c on c.receipt_id = i.receipt_id")["lab_id"]
        self.assertEqual(str(external_lab), self.labs["fay"])
        # Whole donors, whole held-out lab: no donor and no lab on both sides.
        sets = {}
        for role, snap in (("training", model["training_snapshot"]), ("development", model["development_snapshot"])):
            sets[role] = self.restricted("select c.donor_token, c.lab_id from restricted.snapshot_items i join "
                                         "restricted.contributions c on c.receipt_id = i.receipt_id where "
                                         "i.snapshot_id = %s", (snap,))
        evaluation = self.stack.one("select * from restricted.evaluations")
        sets["external"] = self.restricted("select c.donor_token, c.lab_id from restricted.snapshot_items i join "
                                           "restricted.contributions c on c.receipt_id = i.receipt_id where "
                                           "i.snapshot_id = %s", (evaluation["snapshot_id"],))
        donors = {k: {r["donor_token"] for r in v} for k, v in sets.items()}
        self.assertFalse(donors["training"] & donors["development"])
        self.assertFalse(donors["training"] & donors["external"])
        self.assertFalse(donors["development"] & donors["external"])
        self.assertEqual({str(r["lab_id"]) for r in sets["external"]}, {self.labs["fay"]})
        self.assertNotIn(self.labs["fay"], {str(r["lab_id"]) for r in sets["training"] + sets["development"]})
        self.assertEqual(len(donors["external"]), 15)
        by_lab = {}
        for r in sets["training"]:
            by_lab[str(r["lab_id"])] = by_lab.get(str(r["lab_id"]), 0) + 1
        self.assertLessEqual(max(by_lab.values()) / sum(by_lab.values()), 0.5)       # no lab dominates the fit
        # The record that makes the fit reproducible.
        for key in ("code", "feature_definitions", "endpoint_dataset", "consent_snapshot", "input_hashes",
                    "selection", "weights", "seed", "artifact_sha256", "policy", "limitations"):
            self.assertIn(key, record)
        self.assertEqual(record["selection"]["chosen"], model["record"]["selection"]["chosen"])
        self.assertEqual(len(record["selection"]["alternatives"]), 3)
        self.assertGreater(record["weights"]["tumor_abundance"], 0)                  # the planted effect was found
        # The plan was locked before the result existed, and names the frozen picks.
        plan_, outcome = evaluation["plan"], evaluation["result"]
        self.assertLess(evaluation["plan_locked_at"], evaluation["decided_at"])
        self.assertEqual(plan_["artifact_sha256"], model["artifact_sha256"])
        self.assertEqual(plan_["bar"], {"minimum_rate_difference": 0.05,
                                        "interval": "entire paired 95% interval above zero"})
        self.assertEqual(outcome["plan_sha256"], evaluation["plan_sha256"])
        self.assertEqual(outcome["n_paired_patients"], 15)
        self.assertEqual(evaluation["decision"], "meets_bar")                        # synthetic, by construction
        self.assertGreater(outcome["ci95"][0], 0)
        with self.stack.sql() as conn:                                               # neither can be rewritten
            for statement in ("update restricted.evaluations set result = '{}'",
                              "update restricted.evaluations set plan = '{}'",
                              "update restricted.snapshots set counts = '{}'",
                              "delete from restricted.snapshot_items",
                              "update restricted.model_versions set artifact_sha256 = 'x'"):
                with self.assertRaises(Exception, msg=statement):
                    conn.execute(statement)
        # The artifact is a file outside the repository, readable by its owner only.
        path = Path(self.stack.settings.model_dir) / (model["id"] + ".json")
        self.assertTrue(path.exists())
        self.assertEqual(oct(path.stat().st_mode)[-3:], "600")
        self.assertNotIn(str(Path(__file__).resolve().parents[2]), str(path.resolve()))

    def test_07_labels_move_weights_and_withheld_outcomes_cannot_move_frozen_picks(self):
        settings = self.stack.settings
        with worker.connect(settings) as conn:
            rules = modeling.policy(settings, True)
            rows, _ = modeling.eligible(conn, DATASET, True, "model_training")
            eval_rows, _ = modeling.eligible(conn, DATASET, True, "model_evaluation")
            sets, _, problem = modeling.split(rows, eval_rows, rules)
            self.assertIsNone(problem)
            model, _ = modeling.fit(sets["training"], rules, DATASET, True)
            again, _ = modeling.fit(sets["training"], rules, DATASET, True)
            self.assertEqual(model["weights"], again["weights"])                     # deterministic
            stored, _ = modeling.load_artifact(conn, settings, self.model)
            self.assertEqual(stored["weights"], model["weights"])                    # served file == this fit

            def relabel(rows_, rng):
                out = []
                for r in rows_:
                    payload = json.loads(json.dumps(r["payload"]))
                    winner = rng.randrange(len(payload["targets"]))
                    for i, t in enumerate(payload["targets"]):
                        t["result_state"] = "tested_positive" if i == winner else "tested_negative"
                    out.append(dict(r, payload=payload))
                return out
            shuffled, _ = modeling.fit(relabel(sets["training"], random.Random(4)), rules, DATASET, True)
            self.assertNotEqual(shuffled["weights"], model["weights"])               # training labels matter
            feats = lambda rows_: [c for r in rows_ for c in modeling.feature_rows(r["payload"], r["donor_token"])]
            picks, abstain = modeling.picks_for(model, feats(sets["external"]))
            changed = relabel(sets["external"], random.Random(9))
            self.assertNotEqual([r["payload"] for r in changed], [r["payload"] for r in sets["external"]])
            picks2, abstain2 = modeling.picks_for(model, feats(changed))
            self.assertEqual((picks, abstain), (picks2, abstain2))                   # held-out outcomes cannot
            plan = self.stack.one("select plan from restricted.evaluations")["plan"]
            self.assertEqual(plan["picks_sha256"], modeling._sha({"picks": picks, "abstain": abstain}))
            # ... and they cannot reach the fit either: the fit never sees the external set.
            self.assertFalse({r["donor_token"] for r in sets["training"]} & {r["donor_token"] for r in sets["external"]})
            # A second pass with nothing new neither refits nor scores the held-out lab again.
        before = self.stack.one("select count(*) as n from restricted.evaluations")["n"]
        again = self.worker_pass()
        cycle = next(d for d in again["datasets"] if d["endpoint_dataset"] == DATASET and d["synthetic"])
        self.assertEqual(cycle["status"], "insufficient data")
        self.assertEqual(self.stack.one("select count(*) as n from restricted.evaluations")["n"], before)

    def test_08_duplicates_corrections_and_withdrawal(self):
        ada, ben = self.people["ada"], self.people["ben"]
        in_training = {str(r["receipt_id"]) for r in self.restricted(
            "select i.receipt_id from restricted.snapshot_items i join restricted.model_versions m on "
            "m.training_snapshot = i.snapshot_id where m.id = %s", (self.model,))}
        trained = [(r, c, i) for i, (r, c) in enumerate(self.receipts["ada"]) if r in in_training]
        receipt, _, _ = trained[0]                                   # to be withdrawn: the model was fitted on it
        _, case_id, index = trained[1]                               # to be corrected
        patient = f"SYNTH-A{index:02d}"
        # The same record again is refused at the door.
        again, _ = self.prepare(ada, case_id)
        self.assertEqual(again.status_code, 409)
        # A reasoned correction makes a new version; contributing it is a conflicting resubmission that a
        # person must decide, and it is used for nothing meanwhile.
        text, ids, truth = planted_case(patient, 100 * ord("A") + index)
        flipped = ["tested_negative"] * len(truth)
        flipped[(truth.index("tested_positive") + 1) % len(truth)] = "tested_positive"
        fixed = ada.post(ada.case(case_id, "/outcomes"), {"file": {"name": "o.csv", "text": outcomes_csv(
            ids, flipped, patient=patient)}, "reason": "Plate re-read after a gating error"})
        self.assertEqual((fixed.status_code, fixed.json()["version"]), (200, 2), fixed.text)
        prepared, _ = self.prepare(ada, case_id)
        self.assertEqual(prepared.status_code, 200, prepared.text)
        second = ben.post(ben.lab_path(f"/contributions/{prepared.json()['request']}/review"),
                          {"decision": "approve", "confirm": True}).json()["receipt"]
        # A lab can hold one case per patient code. Deleting a case and importing the patient again gives a
        # new case for the same donor; contributing it is a duplicate donor and is rejected.
        _, old_case, old_index = trained[2]
        self.assertEqual(ada.post(ada.case(old_case, "/delete")).status_code, 200)
        dup, _ = self.contribute("ada", "ben", f"SYNTH-A{old_index:02d}", 999)
        with worker.connect(self.stack.settings) as conn:
            modeling.review_quarantine(conn)
        state = lambda r: self.stack.one("select state, review from restricted.contributions where receipt_id = %s", (r,))
        self.assertEqual(state(second)["state"], "quarantined")
        self.assertEqual(state(second)["review"]["flags"], ["conflicting_resubmission"])
        self.assertEqual(state(dup)["state"], "rejected")
        self.assertEqual(state(dup)["review"]["flags"], ["duplicate_donor"])
        self.assertEqual(self.operator("accept", dup, "--by", "Test operator", "--reason", "try to force it"), 1)
        self.assertEqual(self.operator("reject", second, "--by", "Test operator",
                                       "--reason", "superseded by the earlier record"), 0)
        self.assertEqual(state(second)["state"], "rejected")
        self.assertEqual(state(second)["review"]["operator"]["accept"], False)
        # An unusually large batch from one lab is held for a person, who can accept it.
        limit, modeling.BATCH_PER_HOUR = modeling.BATCH_PER_HOUR, 3
        try:
            held, _ = self.contribute("chen", "dana", "SYNTH-BATCH", 4242)
            with worker.connect(self.stack.settings) as conn:
                self.assertEqual(modeling.review_quarantine(conn)["held"], 1)
        finally:
            modeling.BATCH_PER_HOUR = limit
        self.assertEqual((state(held)["state"], state(held)["review"]["flags"]), ("quarantined", ["suspicious_batch"]))
        with worker.connect(self.stack.settings) as conn:
            rows, _ = modeling.eligible(conn, DATASET, True, "model_training")
            self.assertNotIn(held, {str(r["receipt_id"]) for r in rows})                        # used for nothing
        self.assertEqual(self.operator("accept", held, "--by", "Test operator", "--reason", "cohort upload"), 0)
        self.assertEqual(state(held)["state"], "accepted")

        # Withdrawal: by the lab, at any time; a member of another lab cannot; it is remembered.
        self.assertEqual(ada.post(ada.lab_path(f"/receipts/{receipt}/withdraw"), {"reason": "because"}).status_code, 409)
        gone = ada.post(ada.lab_path(f"/receipts/{receipt}/withdraw"), {"reason": "permission_withdrawn"})
        self.assertEqual(gone.status_code, 200, gone.text)
        self.assertEqual(ada.post(ada.lab_path(f"/receipts/{receipt}/withdraw"),
                                  {"reason": "permission_withdrawn"}).status_code, 404)        # once
        self.assertEqual(state(receipt)["state"], "withdrawn")
        with worker.connect(self.stack.settings) as conn:
            rows, excluded = modeling.eligible(conn, DATASET, True, "model_training")
            self.assertNotIn(receipt, {str(r["receipt_id"]) for r in rows})                     # next snapshot
            self.assertEqual(excluded, {"withdrawn": 1, "rejected": 2})
        type(self).withdrawn = receipt

    # ------------------------------------------------------------------ 4. promotion and rollback
    def test_09_promotion_is_refused_unless_every_condition_holds(self):
        model = self.model
        serving = lambda: {r["channel"]: r["model_version"] for r in self.restricted("select * from restricted.serving")}
        self.assertEqual(serving(), {"production": None, "rehearsal": None})
        # Not yet a silent challenger; and never on the channel researchers see.
        self.assertEqual(self.operator("promote", model, "--channel", "rehearsal", "--by", "Op", "--reason",
                                       "rehearsal approval"), 1)
        self.assertEqual(self.operator("promote", model, "--channel", "production", "--by", "Op", "--reason",
                                       "rehearsal approval"), 1)
        # The withdrawn record was in its training snapshot, so it cannot be promoted without a refit ...
        self.assertEqual(self.operator("shadow", model, "--by", "Op"), 0)
        self.assertEqual(self.operator("promote", model, "--channel", "rehearsal", "--by", "Op", "--reason",
                                       "rehearsal approval"), 1)
        refusals = self.restricted("select reason from restricted.serving_history where action = 'refuse'")
        self.assertTrue(any("withdrawn" in r["reason"] for r in refusals))
        # ... and the worker takes it out of use.
        result = self.worker_pass()
        self.assertEqual(result["withdrawals"], {"retired": 1, "rolled_back": 0})
        self.assertEqual(self.stack.one("select status from restricted.model_versions where id = %s",
                                        (model,))["status"], "retired")
        self.assertEqual(serving(), {"production": None, "rehearsal": None})
        self.assertEqual(self.stack.browser().get("/api/public/status").json()["ranking"]["status"], "binding_only")

    def test_10_a_refit_can_be_promoted_on_the_rehearsal_channel_and_rolled_back(self):
        # Enough new donors from a new lab-three batch for another evaluation (earlier outcomes are spent).
        for i in range(15, 29):
            self.contribute("fay", "gus", f"SYNTH-C{i:02d}", 100 * ord("C") + i)
        result = self.worker_pass()
        cycle = next(d for d in result["datasets"] if d["endpoint_dataset"] == DATASET and d["synthetic"])
        self.assertEqual(cycle["status"], "evaluated", cycle)
        model = cycle["model_version"]
        self.assertNotEqual(model, self.model)
        self.assertEqual(cycle["decision"], "meets_bar")
        evaluations = self.restricted("select e.snapshot_id, e.result from restricted.evaluations e order by plan_locked_at")
        first, second = ({str(r["receipt_id"]) for r in self.restricted(
            "select receipt_id from restricted.snapshot_items where snapshot_id = %s", (e["snapshot_id"],))}
            for e in evaluations)
        self.assertFalse(first & second)                                             # no outcome scored twice
        self.assertEqual(evaluations[1]["result"]["n_paired_patients"], 14)
        record = self.stack.one("select record from restricted.model_versions where id = %s", (model,))["record"]
        self.assertEqual(record["weight_changes"]["compared_with"], self.model)
        self.assertEqual(set(record["weight_changes"]["delta"]), set(record["weights"]))

        promote = lambda channel, m=model: self.operator("promote", m, "--channel", channel, "--by", "Op",
                                                         "--reason", "rehearsal approval")
        self.assertEqual(promote("rehearsal"), 1)                                    # candidate, not yet shadow
        self.assertEqual(self.operator("shadow", model, "--by", "Op"), 0)
        self.assertEqual(promote("production"), 1)                                   # gate off, and synthetic
        self.assertEqual(self.operator("promote", model, "--channel", "rehearsal", "--by", "Op", "--reason", "ok"), 1)
        self.assertEqual(promote("rehearsal"), 0)
        settings = self.stack.settings
        with worker.connect(settings) as conn:
            served, version = modeling.served(conn, settings, "rehearsal")
            self.assertEqual(version, model)
            self.assertEqual(modeling._sha(modeling._canon(served)), record["artifact_sha256"])   # what was evaluated
            self.assertEqual(modeling.served(conn, settings, "production"), (None, None))
            # A tampered artifact is not served.
            path = Path(settings.model_dir) / (model + ".json")
            original = path.read_text()
            path.write_text(original.replace('"bias"', '"bias_"'))
            self.assertEqual(modeling.served(conn, settings, "rehearsal"), (None, model))
            path.write_text(original)
        # Even with the promotion gate switched on, a synthetic model cannot reach researchers.
        import dataclasses
        opened = dataclasses.replace(settings, gate_model_promotion="on")
        with self.stack.sql("helios_operator") as conn:
            with self.assertRaises(PermissionError) as refused:
                modeling.promote(conn, opened, model, "production", "Op", "rehearsal approval")
            self.assertIn("synthetic", str(refused.exception))
        public = self.stack.browser().get("/api/public/status").json()
        self.assertEqual(public["ranking"]["status"], "binding_only")                # researchers see no change
        # One command back to binding only.
        self.assertEqual(self.operator("rollback", "--channel", "rehearsal", "--by", "Op", "--reason", "drill"), 0)
        self.assertEqual(self.stack.one("select model_version from restricted.serving where channel = "
                                        "'rehearsal'")["model_version"], None)
        self.assertEqual(self.stack.one("select status from restricted.model_versions where id = %s",
                                        (model,))["status"], "retired")
        self.assertEqual(promote("rehearsal"), 1)                                    # a retired model stays retired
        history = [r["action"] for r in self.restricted("select action from restricted.serving_history order by id")]
        self.assertEqual(history.count("promote"), 1)
        self.assertEqual(history.count("rollback"), 1)
        self.assertGreaterEqual(history.count("refuse"), 4)

    def test_11_a_model_that_misses_the_bar_is_never_promoted(self):
        """A second endpoint dataset in which binding alone is already right, so the model cannot beat it."""
        for owner, second, tag, count in (("ada", "ben", "N", 13), ("chen", "dana", "O", 13), ("fay", "gus", "P", 14)):
            for i in range(count):
                self.contribute(owner, second, f"SYNTH-{tag}{i:02d}", 7000 + 100 * ord(tag) + i,
                                dataset=NULL_DATASET, signal=False)
        result = self.worker_pass()
        cycle = next(d for d in result["datasets"] if d["endpoint_dataset"] == NULL_DATASET and d["synthetic"])
        self.assertEqual(cycle["status"], "evaluated", cycle)
        self.assertEqual(cycle["decision"], "does_not_meet_bar")
        model = cycle["model_version"]
        self.assertEqual(self.operator("shadow", model, "--by", "Op"), 1)
        self.assertEqual(self.operator("promote", model, "--channel", "rehearsal", "--by", "Op", "--reason",
                                       "try anyway"), 1)
        self.assertEqual(self.stack.one("select status from restricted.model_versions where id = %s",
                                        (model,))["status"], "candidate")
        self.assertEqual(self.stack.one("select model_version from restricted.serving where channel = "
                                        "'rehearsal'")["model_version"], None)
        # The two endpoint datasets never share a snapshot.
        mixed = self.restricted(
            "select s.id from restricted.snapshots s join restricted.snapshot_items i on i.snapshot_id = s.id "
            "join restricted.contributions c on c.receipt_id = i.receipt_id where c.endpoint_dataset <> s.endpoint_dataset")
        self.assertEqual(mixed, [])

    # ------------------------------------------------------------------ 5. what is shown, and to whom
    def test_12_operator_view_and_public_view(self):
        with self.stack.sql("helios_operator") as conn:
            report = modeling.operator_report(conn, self.stack.settings)
        main = next(d for d in report["datasets"] if d["endpoint_dataset"] == DATASET)
        self.assertTrue(main["synthetic"])
        self.assertEqual(main["records_by_state"]["withdrawn"], 1)
        self.assertEqual(main["records_by_state"]["rejected"], 2)
        self.assertEqual(main["rejected_by_reason"], {"duplicate_donor": 1, "conflicting_resubmission": 1})
        self.assertEqual(main["accepted"]["labs"], 3)
        self.assertEqual(main["accepted"]["independent_donors"], 61)
        self.assertEqual(main["missing_outcomes_by_state"]["untested"], 1)
        self.assertEqual(main["exclusions_from_training_by_reason"], {"withdrawn": 1, "rejected": 2})
        self.assertLess(main["largest_lab_share_of_donors"], 0.5)
        self.assertIn(main["drift"]["status"], ("compared", "no accepted records outside the training snapshot"))
        self.assertEqual(len(report["evaluations"]), 3)
        self.assertEqual(self.operator("report"), 0)
        # The operator role sees the restricted store and no workspace.
        with self.stack.sql("helios_operator") as conn:
            for table in ("ws.cases", "ws.case_files", "ws.contribution_requests", "core.sessions"):
                with self.assertRaises(Exception, msg=table):
                    conn.execute(f"select 1 from {table} limit 1")
        with self.stack.sql("helios_worker") as conn:
            for table in ("ws.cases", "ws.case_files", "core.sessions", "core.users"):
                with self.assertRaises(Exception, msg=table):
                    conn.execute(f"select 1 from {table} limit 1")
        # The public page: synthetic rehearsal records are never counted, and small counts are not exact.
        public = self.stack.browser().get("/api/public/status").json()
        self.assertEqual(public["contributions"], {
            "status": "insufficient data", "labs": "fewer than 5", "independent_donors": "fewer than 5",
            "accepted_records": "fewer than 5", "note": public["contributions"]["note"]})
        self.assertEqual(public["ranking"], {"status": "binding_only", "learned_model_contributed": False,
                                             "model_version": None, "label": public["ranking"]["label"]})
        page = self.stack.browser().get("/api/public/status").text
        for word in ("synthetic-helios", "donor_token", "lab_token", "receipt"):
            self.assertNotIn(word, page)

    def test_13_no_ordinary_upload_ever_reached_training(self):
        """Cases that were imported, edited, frozen and given outcomes but never contributed are nowhere in
        the restricted store, and every record a model saw has an approved request behind it."""
        chen = self.people["chen"]
        for i in range(3):                                                           # ordinary use, no contribution
            self.frozen_case(chen, f"SYNTH-PRIVATE{i}", 5000 + i)
        before = self.stack.one("select count(*) as n from restricted.contributions")["n"]
        self.worker_pass()
        self.assertEqual(self.stack.one("select count(*) as n from restricted.contributions")["n"], before)
        approved = self.stack.one("select count(*) as n from ws.contribution_requests where state = 'submitted'")["n"]
        self.assertEqual(before, approved)
        orphans = self.restricted(
            "select c.receipt_id from restricted.contributions c where not exists (select 1 from "
            "ws.contribution_requests r where r.receipt_id = c.receipt_id and r.state = 'submitted' and "
            "r.payload_sha256 = c.payload_sha256 and r.reviewed_by = c.approved_by and r.prepared_by = c.prepared_by)")
        self.assertEqual(orphans, [])
        unreviewed = self.restricted(
            "select i.receipt_id from restricted.snapshot_items i join restricted.contributions c on "
            "c.receipt_id = i.receipt_id where c.review is null")
        self.assertEqual(unreviewed, [])
        cases = self.stack.one("select count(*) as n from ws.cases")["n"]
        self.assertGreater(cases, before)                                            # more cases than contributions
        # The web role cannot write a contribution except through the reviewed door.
        with self.stack.sql("helios_app") as conn:
            for statement in ("insert into restricted.contributions (lab_id) values (gen_random_uuid())",
                              "select * from restricted.contributions", "select * from restricted.model_versions",
                              "update restricted.serving set model_version = null"):
                with self.assertRaises(Exception, msg=statement):
                    conn.execute(statement)
        # Nothing from the pipeline wrote case data to the logs.
        blob = "\n".join(self.stack.lines)
        for marker in ("SYNTH-", "SYNTHETIC-T", "o.csv", "Plate re-read"):
            self.assertNotIn(marker, blob)


if __name__ == "__main__":
    unittest.main(verbosity=2)
