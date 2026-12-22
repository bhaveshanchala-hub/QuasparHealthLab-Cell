"""The hosted service end to end, on a throwaway database, with synthetic data and invented researchers.

    python hosted/tests/test_hosted.py

Covers the public demonstration, sign-in, two labs that use identical local identifiers, roles, revoked and
expired access, stale invitations, forged requests, intake refusals, drafts across a restart, simultaneous
saves, the write-once freeze, atomic outcome tables with reasoned corrections, export, deletion, what the
database roles can reach, and what reaches the logs.
"""
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import threading
import unittest
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import support                                                           # noqa: E402
from support import Stack, candidates_csv, outcomes_csv                   # noqa: E402

from hosted import config, intake                                         # noqa: E402
from hosted.engine import qhl_studio, vc                                  # noqa: E402

CASE = "SYNTH-P01"            # the case code both labs will use


def ids(n=20):
    return [f"SYNTHETIC-T{i:04d}" for i in range(1, n + 1)]


class Hosted(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stack = Stack(HELIOS_GATE_CONTRIBUTIONS="synthetic")
        s = cls.stack
        cls.ada, cls.ben, cls.chen, cls.dana = (s.browser(u) for u in ("ada", "ben", "chen", "dana"))
        cls.lab_one = cls.ada.make_lab("Lab one")
        cls.lab_two = cls.chen.make_lab("Lab two")
        cls.ada.invite(cls.ben, "member")
        cls.chen.invite(cls.dana, "reviewer")

    @classmethod
    def tearDownClass(cls):
        cls.stack.close()

    def fresh_case(self, browser, patient, n=20, seed=3):
        r = browser.import_case(candidates_csv(n, patient=patient, seed=seed))
        self.assertEqual(r.status_code, 200, r.text)
        return r.json()

    def save(self, browser, case_id, chosen, revision, basis, **extra):
        return browser.post(browser.case(case_id, "/studio-drafts"),
                            dict({"basis": basis, "ids": chosen, "revision": revision, "name": "Draft", "note": ""},
                                 **extra))

    # ------------------------------------------------------------------ configuration
    def test_01_production_configuration_fails_closed(self):
        base = dict(self.stack.env, HELIOS_ENV="production")
        with self.assertRaises(config.ConfigError) as caught:
            config.load(base)
        text = str(caught.exception)
        for expected in ("development sign-in fixture is refused", "https:// origin", "https:// issuer",
                         "HELIOS_CONTACT_EMAIL", "sslmode"):
            self.assertIn(expected, text)
        # The test database may itself run on the published example passwords; a production configuration
        # may not, so the addresses here carry generated ones. Nothing in this test connects with them.
        generated = {name: f"postgresql://role:{'g' * 40}@db:5432/helios" for name in base if name.endswith("DATABASE_URL")}
        good = dict(base, HELIOS_OIDC_DEV_FIXTURE="off", HELIOS_BASE_URL="https://helios.example",
                    HELIOS_OIDC_ISSUER="https://idp.example", HELIOS_CONTACT_EMAIL="ops@example.org",
                    HELIOS_OPERATOR_NAME="Example operator", HELIOS_DB_TLS="internal", HELIOS_GATE_CONTRIBUTIONS="off",
                    **generated)
        settings = config.load(good)
        self.assertTrue(settings.production and settings.secure_cookies)
        self.assertEqual((settings.gate_real_data, settings.gate_contributions, settings.gate_model_promotion),
                         ("off", "off", "off"))
        for gate, needs in (("HELIOS_GATE_REAL_DATA", "institutional, privacy, security, rights"),
                            ("HELIOS_GATE_MODEL_PROMOTION", "HELIOS_REVIEW_MODEL_PROMOTION")):
            with self.assertRaises(config.ConfigError) as caught:
                config.load(dict(good, **{gate: "on"}))
            self.assertIn(needs, str(caught.exception))
        with self.assertRaises(config.ConfigError) as caught:
            config.load(dict(good, HELIOS_GATE_CONTRIBUTIONS="on"))
        self.assertIn("requires HELIOS_GATE_REAL_DATA=on", str(caught.exception))
        with self.assertRaises(config.ConfigError):
            config.load(dict(good, HELIOS_SECRET_KEY=config.DEV_SECRET))
        # Every secret printed in dev.env.example is public, so production refuses each of them by name and
        # never repeats the value. The example file itself is read, so a new example cannot be missed.
        example = dict(line.split("=", 1) for line in (Path(__file__).resolve().parents[1] / "deploy/dev.env.example").read_text().splitlines()
                       if "=" in line and not line.startswith("#"))
        urls = {"HELIOS_DATABASE_URL": "HELIOS_APP_PASSWORD", "HELIOS_WORKER_DATABASE_URL": "HELIOS_WORKER_PASSWORD",
                "HELIOS_OPERATOR_DATABASE_URL": "HELIOS_OPERATOR_PASSWORD",
                "HELIOS_OWNER_DATABASE_URL": "HELIOS_OWNER_PASSWORD"}
        published = {"HELIOS_SECRET_KEY": example["HELIOS_SECRET_KEY"],
                     "HELIOS_OIDC_CLIENT_SECRET": example["HELIOS_OIDC_CLIENT_SECRET"],
                     "HELIOS_LINKAGE_KEY": example["HELIOS_SECRET_KEY"]}
        published.update({name: f"postgresql://role:{example[password]}@db:5432/helios" for name, password in urls.items()})
        self.assertEqual(sorted(k for k in example if k.endswith(("PASSWORD", "SECRET", "SECRET_KEY"))),
                         sorted(["HELIOS_SECRET_KEY", "HELIOS_OIDC_CLIENT_SECRET", "POSTGRES_PASSWORD",
                                 *urls.values()]), "a new example secret needs a refusal")
        for name, value in published.items():
            with self.assertRaises(config.ConfigError, msg=name) as caught:
                config.load(dict(good, **{name: value}))
            self.assertIn(name + " is a published development example", str(caught.exception))
            self.assertNotIn(value, str(caught.exception))
        self.assertEqual(config.load(dict(base, HELIOS_ENV="development", **published)).env, "development")
        # The one-time database set-up sees secrets the application never receives, and refuses them the same way.
        from hosted import migrate
        setup = {"HELIOS_SUPERUSER_DATABASE_URL": f"postgresql://postgres:{example['POSTGRES_PASSWORD']}@db:5432/helios",
                 **{password: example[password] for password in urls.values()}}
        self.assertEqual(sorted(migrate.published_examples(setup)), sorted(setup))
        self.assertEqual(migrate.published_examples({name: "g" * 40 for name in setup}), [])
        refused = subprocess.run([sys.executable, "-m", "hosted.migrate", "bootstrap"], capture_output=True, text=True,
                                 cwd=Path(__file__).resolve().parents[2], env=dict(os.environ, HELIOS_ENV="production", **setup))
        self.assertNotEqual(refused.returncode, 0)
        self.assertIn("Refused in production", refused.stderr)
        for value in setup.values():
            self.assertNotIn(value, refused.stderr + refused.stdout)
        from hosted import devidp
        with self.assertRaises(RuntimeError):
            devidp.DevIdP(settings, "https://idp.example", Path("/nonexistent"))

    def test_01a_production_may_run_the_public_demonstration_without_sign_in(self):
        generated = {name: f"postgresql://role:{'g' * 40}@db:5432/helios" for name in self.stack.env
                     if name.endswith("DATABASE_URL")}
        demo = dict(self.stack.env, HELIOS_ENV="production", HELIOS_OIDC_DEV_FIXTURE="off",
                    HELIOS_BASE_URL="https://helios.example", HELIOS_OIDC_ISSUER="", HELIOS_OIDC_CLIENT_ID="",
                    HELIOS_OIDC_CLIENT_SECRET="", HELIOS_CONTACT_EMAIL="ops@example.org",
                    HELIOS_OPERATOR_NAME="Example operator", HELIOS_DB_TLS="internal",
                    HELIOS_GATE_CONTRIBUTIONS="off", **generated)
        settings = config.load(demo)
        self.assertTrue(settings.production)
        self.assertFalse(settings.public()["sign_in"])
        # Half a sign-in configuration is a mistake, not a demonstration.
        for partial, expected in ((dict(HELIOS_OIDC_ISSUER="https://idp.example"), "HELIOS_OIDC_CLIENT_ID"),
                                  (dict(HELIOS_OIDC_CLIENT_ID="helios"), "https:// issuer"),
                                  (dict(HELIOS_OIDC_CLIENT_SECRET="s" * 40), "https:// issuer"),
                                  (dict(HELIOS_OIDC_ISSUER="http://idp.example", HELIOS_OIDC_CLIENT_ID="helios",
                                        HELIOS_OIDC_CLIENT_SECRET="s" * 40), "https:// issuer")):
            with self.assertRaises(config.ConfigError, msg=partial) as caught:
                config.load(dict(demo, **partial))
            self.assertIn(expected, str(caught.exception))
        # Without sign-in there are no lab workspaces, so nothing that needs one may be switched on, and an
        # instance with neither sign-in nor the demonstration would offer nothing at all.
        reviews = {"HELIOS_REVIEW_" + k.upper(): "REF-1" for k in config.REVIEW_KEYS}
        for change, expected in ((dict(reviews, HELIOS_GATE_REAL_DATA="on"), "HELIOS_GATE_REAL_DATA=on needs sign-in"),
                                 (dict(HELIOS_GATE_CONTRIBUTIONS="synthetic"), "HELIOS_GATE_CONTRIBUTIONS=synthetic needs sign-in"),
                                 (dict(HELIOS_GATE_PUBLIC_DEMO="off"), "neither sign-in nor the public demonstration")):
            with self.assertRaises(config.ConfigError, msg=change) as caught:
                config.load(dict(demo, **change))
            self.assertIn(expected, str(caught.exception))
        # The running instance: the demonstration works, and every door to a lab workspace is closed and says so.
        other = Stack(HELIOS_OIDC_DEV_FIXTURE="off", HELIOS_OIDC_ISSUER="", HELIOS_OIDC_CLIENT_ID="",
                      HELIOS_OIDC_CLIENT_SECRET="", HELIOS_GATE_CONTRIBUTIONS="off")
        try:
            self.assertIsNone(other.app.state.helios.provider)
            anon = other.browser()
            home = anon.get("/demo")
            self.assertEqual(home.status_code, 200)
            self.assertIn('"sign_in": false', home.text.replace('"sign_in":false', '"sign_in": false'))
            self.assertEqual(anon.get("/").status_code, 200)       # the browser workspace needs no account either
            self.assertEqual(anon.get("/auth/login").status_code, 404)
            self.assertEqual(anon.get("/auth/callback?state=x&code=y").status_code, 400)
            self.assertEqual(anon.get("/dev-idp/authorize").status_code, 404)
            app_page = anon.get("/app")
            self.assertEqual((app_page.status_code, app_page.headers.get("location")), (303, "/"))
            self.assertEqual(anon.get("/api/me").status_code, 401)
            self.assertIn(anon.post("/api/labs", {"name": "x"}).status_code, (401, 403))
            opened = anon.post("/api/demo/vaccine-cases/open-demo")
            self.assertEqual(opened.status_code, 200)
            for page in ("privacy", "limitations"):
                self.assertIn("not open on this instance", anon.get("/about/" + page).text, page)
            self.assertNotIn("not open on this instance", self.stack.browser().get("/about/privacy").text)
        finally:
            other.close()
            support.logsafe.set_sink(self.stack.lines.append)

    def test_01ab_the_four_name_settings_put_the_studio_under_app(self):
        from hosted.deploy import new_env
        text = new_env.render("", "Helios Lab", "hello@helioslab.example", "helios-hosted:abc123",
                              site_domain="helioslab.example")
        made = {k: v.strip('"') for k, v in (line.split("=", 1) for line in text.splitlines()
                                              if "=" in line and not line.startswith("#"))}
        self.assertEqual((made["HELIOS_DOMAIN"], made["HELIOS_BASE_URL"], made["HELIOS_SITE_DOMAIN"],
                          made["HELIOS_API_DOMAIN"], made["HELIOS_DOCS_DOMAIN"]),
                         ("app.helioslab.example", "https://app.helioslab.example", "helioslab.example",
                          "api.helioslab.example", "docs.helioslab.example"))
        env = dict(made, HELIOS_DB_TLS="internal",
                   HELIOS_DATABASE_URL=f"postgresql://helios_app:{made['HELIOS_APP_PASSWORD']}@db:5432/helios")
        settings = config.load(env)
        self.assertTrue(settings.production)
        self.assertEqual(settings.base_url, "https://app.helioslab.example")
        self.assertFalse(settings.public()["sign_in"])
        for domain, site in (("app.helioslab.example", "helioslab.example"), ("", "https://helioslab.example"),
                             ("", "helioslab.example/x"), ("", "localhost"), ("", "Helioslab.example")):
            with self.assertRaises(ValueError, msg=(domain, site)):
                new_env.render(domain, "Helios Lab", "hello@helioslab.example", "i:1", site_domain=site)
        # Every name the four-name proxy and compose overlay read is one the generator writes.
        deploy = Path(new_env.__file__).parent
        wanted = set(re.findall(r"\{\$(HELIOS_[A-Z_]+)\}", (deploy / "Caddyfile.sites").read_text()))
        self.assertEqual(wanted, {"HELIOS_SITE_DOMAIN", "HELIOS_DOCS_DOMAIN", "HELIOS_DOMAIN", "HELIOS_API_DOMAIN"})
        self.assertTrue(wanted <= set(made))
        overlay = (deploy / "compose.sites.yml").read_text()
        for name in wanted:
            self.assertIn(name, overlay)

    def test_01ac_the_notices_name_every_requirement_with_its_own_licence_text(self):
        from hosted import notices
        text = notices.render()
        wanted = [re.split(r"[\[=<>]", line.strip())[0] for line in
                  (Path(notices.__file__).parent / "requirements.txt").read_text().splitlines()
                  if line.strip() and not line.startswith("#")]
        self.assertGreaterEqual(len(wanted), 7)
        listed = {e["name"].lower().replace("_", "-"): e for e in notices.entries()}
        for name in wanted:
            entry = listed.get(name.lower().replace("_", "-"))
            self.assertIsNotNone(entry, name)
            self.assertTrue(entry["texts"], f"{name} ships no licence text")
            self.assertNotIn("not declared", entry["licence"])
        self.assertIn("GNU LESSER GENERAL PUBLIC LICENSE", text)       # psycopg's own text, not a summary
        self.assertIn("Helios itself is released under the MIT licence", text)

    def test_01aa_the_generated_production_settings_start_a_demonstration_only_instance(self):
        import tempfile
        from hosted.deploy import new_env
        text = new_env.render("helios.example.org", "Example Lab", "helios@example.org", "helios-hosted:abc123")
        made = dict(line.split("=", 1) for line in text.splitlines() if "=" in line and not line.startswith("#"))
        made = {k: v.strip('"') for k, v in made.items()}
        secret_values = [made[name] for name in new_env.SECRETS] + [made["HELIOS_BACKUP_KEY"]]
        self.assertEqual(len(set(secret_values)), len(secret_values))
        self.assertTrue(all(len(v) >= 40 for v in secret_values))
        self.assertNotEqual(text, new_env.render("helios.example.org", "Example Lab", "helios@example.org", "helios-hosted:abc123"))
        # What the compose file hands the application from these settings.
        env = dict(made, HELIOS_DB_TLS="internal",
                   HELIOS_DATABASE_URL=f"postgresql://helios_app:{made['HELIOS_APP_PASSWORD']}@db:5432/helios")
        settings = config.load(env)
        self.assertTrue(settings.production)
        self.assertEqual(settings.public()["gates"], {"public_demo": "on", "real_data": "off", "contributions": "off",
                                                      "model_promotion": "off"})
        self.assertFalse(settings.public()["sign_in"])
        self.assertEqual((settings.operator_name, settings.contact_email, settings.base_url),
                         ("Example Lab", "helios@example.org", "https://helios.example.org"))
        from hosted import migrate
        self.assertEqual(migrate.published_examples(made), [])
        for bad in (("https://helios.example.org", "Lab", "a@b.org", "i:1"), ("helios.example.org/x", "Lab", "a@b.org", "i:1"),
                    ("helios.example.org", "", "a@b.org", "i:1"), ("helios.example.org", "Lab", "not an address", "i:1"),
                    ("helios.example.org", "Lab", "a@b.org", "i:1 --privileged")):
            with self.assertRaises(ValueError, msg=bad):
                new_env.render(*bad)
        with tempfile.TemporaryDirectory() as d:
            out = str(Path(d) / "production.env")
            args = ["--domain", "helios.example.org", "--operator", "Example Lab", "--contact", "helios@example.org",
                    "--image", "helios-hosted:abc123", "--out", out]
            run = lambda: subprocess.run([sys.executable, "-I", str(Path(new_env.__file__)), *args], capture_output=True, text=True)
            first = run()
            self.assertEqual(first.returncode, 0, first.stderr)
            self.assertEqual(os.stat(out).st_mode & 0o777, 0o600)
            kept = Path(out).read_text()
            self.assertNotIn(dict(l.split("=", 1) for l in kept.splitlines() if "=" in l)["HELIOS_SECRET_KEY"], first.stdout)
            second = run()
            self.assertEqual(second.returncode, 2)
            self.assertIn("not overwritten", second.stderr)
            self.assertEqual(Path(out).read_text(), kept)

    def test_01b_the_local_download_link_exists_only_when_the_operator_published_one(self):
        base = dict(HELIOS_DATABASE_URL="postgresql://x/y", HELIOS_SECRET_KEY="k" * 40)
        self.assertEqual(config.problems(config.load(base)), [])
        ok = dict(base, HELIOS_LOCAL_DOWNLOAD_URL="https://downloads.example.org/Helios-Studio.zip",
                  HELIOS_LOCAL_DOWNLOAD_SHA256="ab" * 32)
        self.assertEqual(config.problems(config.load(ok)), [])
        for bad in (dict(base, HELIOS_LOCAL_DOWNLOAD_URL="http://downloads.example.org/Helios-Studio.zip"),
                    dict(base, HELIOS_LOCAL_DOWNLOAD_URL="javascript:alert(1)"),
                    dict(base, HELIOS_LOCAL_DOWNLOAD_URL='https://x.example/"><script>'),
                    dict(ok, HELIOS_LOCAL_DOWNLOAD_SHA256="abc"),
                    dict(base, HELIOS_LOCAL_DOWNLOAD_SHA256="ab" * 32)):
            with self.assertRaises(config.ConfigError, msg=bad):
                config.load(bad)
        page = self.stack.browser().get("/about/local").text
        self.assertNotIn("{{", page)
        self.assertNotIn('class="download"', page, "no link when nothing is published")
        self.assertIn("has not published a download", page)
        self.assertIn("Start Helios.bat", page)
        self.assertIn("Start Helios.command", page)
        other = Stack(HELIOS_LOCAL_DOWNLOAD_URL=ok["HELIOS_LOCAL_DOWNLOAD_URL"],
                      HELIOS_LOCAL_DOWNLOAD_SHA256=ok["HELIOS_LOCAL_DOWNLOAD_SHA256"])
        try:
            page = other.browser().get("/about/local").text
            self.assertIn('<a class="download" href="https://downloads.example.org/Helios-Studio.zip"', page)
            self.assertIn("ab" * 32, page)
            self.assertNotIn("has not published a download", page)
        finally:
            other.close()
            support.logsafe.set_sink(self.stack.lines.append)      # the second stack had taken the log capture

    def test_02_only_listed_routes_answer(self):
        anon = self.stack.browser()
        for path in ("/vaccine-cases", "/api/vaccine-cases", "/api/cases", "/cases", "/workspace", "/static/x",
                     "/api/labs", "/.env", "/src/workspace.py", "/api/vaccine-cases/x/freeze", "/admin"):
            self.assertEqual(anon.get(path).status_code, 404, path)
        for path in ("/healthz", "/readyz", "/", "/about/privacy", "/sample/candidates.csv", "/api/public/status"):
            self.assertEqual(anon.get(path).status_code, 200, path)
        for path in ("/demo", "/demo/sample-map"):
            page = anon.get(path)
            self.assertEqual(page.status_code, 200, path)
            csp = page.headers["content-security-policy"]
            self.assertIn("default-src 'none'", csp)
            self.assertIn("frame-ancestors 'none'", csp)
            self.assertNotIn("unsafe-eval", csp)
            self.assertNotIn("script-src 'unsafe-inline'", csp)
            self.assertEqual(page.headers["x-content-type-options"], "nosniff")
            self.assertNotIn("http://", page.text.replace("http://www.w3.org", ""))  # nothing loaded from elsewhere

    def test_02a_the_root_is_the_browser_workspace_and_receives_nothing(self):
        """The page at the root is a set of plain files. The engine runs in the visitor's browser, so the only
        thing this server can do for it is hand those files over: it has no route a record could arrive on."""
        anon = self.stack.browser()
        self.assertTrue(anon.get("/readyz").json()["workspace"],
                        "Fetch the browser runtime first: python vendor/pyodide/fetch.py")
        page = anon.get("/")
        self.assertEqual(page.status_code, 200)
        for needed in ("Open my data", "Download template", "Try a sample", "/workspace/workspace.js"):
            self.assertIn(needed, page.text)
        self.assertLess(page.text.index("Open my data"), page.text.index("Download template"))
        self.assertLess(page.text.index("Download template"), page.text.index("Try a sample"))
        self.assertNotIn("HELIOS_HOST=", page.text)                       # no inline script, no visitor state
        self.assertFalse(re.search(r"<script(?![^>]*\bsrc=)", page.text), "every script is a file")
        self.assertNotRegex(page.text.replace("http://www.w3.org", ""), r"https?://")
        self.assertNotIn("set-cookie", {k.lower() for k in page.headers})
        policy = {part.split()[0]: part.split()[1:] for part in page.headers["content-security-policy"].split("; ")}
        self.assertEqual(policy["default-src"], ["'none'"])
        self.assertEqual(policy["script-src"], ["'self'", "'wasm-unsafe-eval'"])   # compiled engine, no eval()
        self.assertEqual(policy["connect-src"], ["'self'"])
        self.assertEqual(policy["frame-ancestors"], ["'none'"])
        self.assertEqual(policy["form-action"], ["'none'"])
        self.assertEqual(policy["worker-src"], ["blob:"])
        for words in policy.values():
            self.assertNotIn("'unsafe-eval'", words)
            self.assertFalse([w for w in words if w.startswith("http") or w == "*"], words)
        # Every file in the manifest is served exactly as listed, and none of them sets a cookie.
        manifest = anon.get("/workspace/manifest.json").json()
        self.assertEqual(manifest["format"], "helios-workspace-bundle/1")
        self.assertGreater(len(manifest["files"]), 12)
        for name, entry in manifest["files"].items():
            got = anon.get("/" if name == "index.html" else "/workspace/" + name)
            self.assertEqual(got.status_code, 200, name)
            self.assertEqual(hashlib.sha256(got.content).hexdigest(), entry["sha256"], name)
            self.assertEqual(len(got.content), entry["bytes"], name)
            self.assertNotIn("set-cookie", {k.lower() for k in got.headers}, name)
            self.assertEqual(got.headers["x-content-type-options"], "nosniff", name)
        wasm = [n for n in manifest["files"] if n.endswith(".wasm")]
        self.assertTrue(wasm)
        self.assertEqual(anon.get("/workspace/" + wasm[0]).headers["content-type"], "application/wasm")
        frame = anon.get("/workspace/sample-map.html")
        self.assertIn("connect-src 'none'", frame.headers["content-security-policy"])
        self.assertIn("frame-ancestors 'self'", frame.headers["content-security-policy"])
        self.assertEqual(frame.headers["x-frame-options"], "SAMEORIGIN")
        # The engine in the bundle is the desktop engine and nothing from the server side.
        with zipfile.ZipFile(io.BytesIO(anon.get("/workspace/engine.zip").content)) as z:
            names = set(z.namelist())
        self.assertIn("src/studio_local.py", names)
        self.assertIn("src/sample_map.py", names)
        self.assertFalse([n for n in names if "hosted" in n or n.endswith((".env", ".pem", "model.json"))], names)
        # Nothing can be sent to these paths, with or without the header a write to the tour needs.
        marker = "QA-LEAK-7731"
        for path in ("/", "/workspace/engine.zip", "/workspace/manifest.json", "/workspace/upload", "/workspace"):
            for headers in (anon.headers(), {"Origin": support.BASE}):
                sent = anon.post(path, {"files": [{"name": "candidates.csv", "text": marker}]}, headers=headers)
                self.assertIn(sent.status_code, (404, 405), path)
        self.assertEqual(anon.get("/workspace/../hosted/config.py").status_code, 404)
        self.assertEqual(anon.get("/workspace/%2e%2e%2fhosted%2fconfig.py").status_code, 404)
        self.assertNotIn(marker, "\n".join(map(str, self.stack.lines)))
        # A signed-in member goes to the lab workspace as before.
        self.assertEqual(self.ada.get("/").status_code, 303)

    def test_02b_the_tour_has_a_sample_map_that_takes_no_file(self):
        """The Sample Map under /demo is the built-in fictional example and its built-in revision, one
        temporary copy per visitor. Nothing a visitor supplies but a selection of targets reaches it."""
        a, b = self.stack.browser(), self.stack.browser()
        self.assertEqual(a.get("/api/demo/sample-map").json(), {"maps": [], "linkable_cases": []})
        made = a.post("/api/demo/sample-map/example")
        self.assertEqual(made.status_code, 200, made.text)
        first = made.json()
        self.assertTrue(first["synthetic"])
        revised = a.post("/api/demo/sample-map/example-revision")
        self.assertEqual(revised.status_code, 200, revised.text)
        second = revised.json()
        self.assertNotEqual(second["map_id"], first["map_id"])
        ids = [t["id"] for t in second["targets"][:3]]
        changed = a.post(f"/api/demo/sample-map/{second['map_id']}/changes",
                         {"against": first["map_id"], "ids": ids, "modality": 1})
        self.assertEqual(changed.status_code, 200, changed.text)
        report = a.post(f"/api/demo/sample-map/{second['map_id']}/export",
                        {"format": "changes", "against": first["map_id"], "ids": ids, "modality": 1})
        self.assertEqual(report.status_code, 200, report.text)
        self.assertIn("What changed?", report.json()["text"])
        self.assertIn("Synthetic", report.json()["text"])
        self.assertEqual(a.get(f"/api/demo/sample-map/{first['map_id']}").json()["map_id"], first["map_id"],
                         "the earlier revision is still there")
        # Every way to bring records in is refused, whole, and says where a researcher's own records go.
        own = "patient_id,specimen_id,candidate_id\nQA-9,BX-1,N-1\n"
        for path, body in (("/api/demo/sample-map/import", {"name": "own.csv", "text": own}),
                           ("/api/demo/sample-map/link", {"crosswalk": own, "cases": ["x"]}),
                           (f"/api/demo/sample-map/{second['map_id']}/revise", {"name": "own.csv", "text": own})):
            refused = a.post(path, body)
            self.assertEqual(refused.status_code, 409, path)
            self.assertIn("built-in fictional example", refused.json()["error"])
        self.assertEqual(a.get("/api/demo/sample-map/crosswalk-template").status_code, 409)
        self.assertEqual(len(a.get("/api/demo/sample-map").json()["maps"]), 2)
        self.assertEqual(a.get("/api/demo/sample-map").json()["linkable_cases"], [])
        # A write needs the header a page from another site cannot send.
        self.assertEqual(a.post("/api/demo/sample-map/example", headers={"Origin": support.BASE}).status_code, 403)
        self.assertEqual(a.post("/api/demo/sample-map/example",
                                headers={"Origin": "https://elsewhere.example", "X-QHL-Workspace": "1"}).status_code, 403)
        # Another visitor has nothing of this one's, even knowing the identifier; reset removes the maps.
        self.assertEqual(b.get("/api/demo/sample-map").json()["maps"], [])
        self.assertNotEqual(b.get(f"/api/demo/sample-map/{second['map_id']}").status_code, 200)
        self.assertEqual(a.post("/api/demo/reset").status_code, 200)
        self.assertEqual(a.get("/api/demo/sample-map").json()["maps"], [])
        self.assertNotEqual(a.get(f"/api/demo/sample-map/{second['map_id']}").status_code, 200)
        # Nothing reached the database, and the maps were never under a lab.
        self.assertEqual(a.get(f"/api/labs/{self.lab_one}/sample-map").status_code, 404)

    # ------------------------------------------------------------------ public demonstration
    def test_03_public_demo_is_private_per_visitor_and_never_stored(self):
        before = self.stack.one("select count(*) as n from ws.cases")["n"]
        a, b = self.stack.browser(), self.stack.browser()
        opened = a.post("/api/demo/vaccine-cases/open-demo")
        self.assertEqual(opened.status_code, 200, opened.text)
        case_id = opened.json()["meta"]["case_id"]
        view = a.get(f"/api/demo/vaccine-cases/{case_id}/studio").json()
        self.assertTrue(view["rows"] and view["view"]["meta"]["synthetic"])
        self.assertFalse(view["ordering"]["model_used"])
        saved = a.post(f"/api/demo/vaccine-cases/{case_id}/studio-drafts",
                       {"basis": view["basis"], "ids": view["ordering"]["starting_set"][:2], "revision": 0,
                        "name": "Mine", "note": ""})
        self.assertEqual(saved.status_code, 200, saved.text)
        asked = a.post(f"/api/demo/vaccine-cases/{case_id}/studio-ask", {"kind": "support", "question":
                       "Does peptide display on HLA predict T cell recognition?"})
        self.assertEqual(asked.status_code, 200, asked.text)
        self.assertEqual(len(a.get("/api/demo/vaccine-cases").json()["cases"]), 1)
        # A second visitor sees nothing of the first, even knowing the case code.
        self.assertEqual(b.get("/api/demo/vaccine-cases").json()["cases"], [])
        self.assertNotEqual(b.get(f"/api/demo/vaccine-cases/{case_id}/studio").status_code, 200)
        b.post("/api/demo/vaccine-cases/open-demo")
        other = b.get(f"/api/demo/vaccine-cases/{case_id}/studio").json()
        self.assertEqual(other["drafts"], [])
        # Uploads: synthetic accepted, anything else refused; a forged cookie gets a new empty sandbox.
        ok = a.post("/api/demo/vaccine-cases/studio-import",
                    {"files": [{"name": "candidates.csv", "text": candidates_csv(6, patient="SYNTH-D1")}]})
        self.assertEqual(ok.status_code, 200, ok.text)
        real = a.post("/api/demo/vaccine-cases/studio-import",
                      {"files": [{"name": "candidates.csv", "text": candidates_csv(6, prefix="T")}]})
        self.assertEqual(real.status_code, 422, real.text)
        forged = self.stack.browser()
        forged.http.cookies.set("helios_demo", "A" * 43 + ".0000")
        self.assertEqual(forged.get("/api/demo/vaccine-cases").json()["cases"], [])
        # No account, no database row, no path into lab storage.
        self.assertEqual(self.stack.one("select count(*) as n from ws.cases")["n"], before)
        self.assertEqual(a.get("/api/me").status_code, 401)
        self.assertEqual(a.get(f"/api/labs/{self.lab_one}/vaccine-cases").status_code, 401)
        self.assertEqual(a.post(f"/api/labs/{self.lab_one}/vaccine-cases/open-demo").status_code, 401)
        self.assertEqual(a.post("/api/demo/reset").status_code, 200)
        self.assertEqual(a.get("/api/demo/vaccine-cases").json()["cases"], [])

    # ------------------------------------------------------------------ accounts
    def test_04_sign_in_and_accounts(self):
        me = self.ada.get("/api/me").json()
        self.assertEqual(me["user"]["email"], "ada@lab-one.example")
        self.assertEqual([l["name"] for l in me["labs"]], ["Lab one"])
        self.assertEqual(me["labs"][0]["data_class"], "synthetic_only")
        eve = self.stack.browser("eve")
        refused = eve.post("/api/labs", {"name": "Unverified lab"})
        self.assertEqual(refused.status_code, 409, refused.text)
        self.assertIn("verified account", refused.json()["error"])
        gone = self.stack.browser("ada")
        self.assertEqual(gone.post("/auth/logout").status_code, 200)
        self.assertEqual(gone.get("/api/me").status_code, 401)
        # A replayed sign-in link is refused, and the token is stored only as a hash.
        fresh = self.stack.browser()
        first = fresh.get("/auth/login")
        second = fresh.get(first.headers["location"] + "&user=ben")
        self.assertEqual(fresh.get(second.headers["location"]).status_code, 303)
        self.assertEqual(self.stack.browser().get(second.headers["location"]).status_code, 400)
        raw = self.ada.http.cookies.get("helios_session")
        self.assertIsNone(self.stack.one("select 1 as x from core.sessions where token_sha256 = %s", (raw,)))

    # ------------------------------------------------------------------ tenancy
    def test_05_two_labs_with_identical_local_identifiers(self):
        one = self.fresh_case(self.ada, CASE, seed=3)
        two = self.fresh_case(self.chen, CASE, seed=4)
        case_id = one["view"]["meta"]["case_id"]
        self.assertEqual(case_id, two["view"]["meta"]["case_id"])
        self.assertNotEqual([r["binding_nm"] for r in one["rows"]], [r["binding_nm"] for r in two["rows"]])
        s1 = self.save(self.ada, case_id, one["ordering"]["starting_set"][:1], 0, one["basis"])
        self.assertEqual(s1.status_code, 200, s1.text)
        mine = self.ada.get(self.ada.case(case_id)).json()
        theirs = self.chen.get(self.chen.case(case_id)).json()
        self.assertEqual(len(mine["drafts"]), 1)
        self.assertEqual(theirs["drafts"], [])
        self.assertEqual([r["binding_nm"] for r in theirs["rows"]], [r["binding_nm"] for r in two["rows"]])
        # Every lab route refuses the other lab's people, and the answer does not reveal that anything exists.
        other = f"/api/labs/{self.lab_one}"
        for path in ("", "/vaccine-cases", f"/vaccine-cases/{case_id}/studio", f"/vaccine-cases/{case_id}/record",
                     "/audit", "/contributions"):
            self.assertEqual(self.chen.get(other + path).status_code, 404, path)
        for path, body in ((f"/vaccine-cases/{case_id}/studio-drafts", {"basis": one["basis"], "ids": [], "revision": 1}),
                           (f"/vaccine-cases/{case_id}/studio-ask", {"kind": "gaps", "ids": []}),
                           (f"/vaccine-cases/{case_id}/freeze", {}), (f"/vaccine-cases/{case_id}/outcomes", {}),
                           (f"/vaccine-cases/{case_id}/delete", {}), ("/vaccine-cases/studio-import", {}),
                           ("/vaccine-cases/open-demo", {}), ("/invites", {"role": "member", "hours": 1}),
                           (f"/vaccine-cases/{case_id}/contribution/preview", {}), ("/close", {})):
            self.assertEqual(self.chen.post(other + path, body).status_code, 404, path)
        self.assertEqual(self.chen.get("/api/labs/not-a-lab/vaccine-cases").status_code, 404)
        self.assertEqual(len(self.ada.get(self.ada.case(case_id)).json()["drafts"]), 1)
        # A second import of the same code in one lab is refused and changes nothing.
        again = self.ada.import_case(candidates_csv(5, patient=CASE, seed=9))
        self.assertEqual(again.status_code, 409, again.text)
        self.assertEqual(len(self.ada.get(self.ada.case(case_id)).json()["rows"]), 20)

    def test_06_roles_revocation_expiry_and_stale_invitations(self):
        data = self.fresh_case(self.ada, "SYNTH-ROLES")
        case_id = data["view"]["meta"]["case_id"]
        viewer = self.stack.browser("fay")
        token = self.ada.invite(viewer, "viewer")
        self.assertEqual(viewer.get(viewer.case(case_id)).status_code, 200)
        self.assertEqual(self.save(viewer, case_id, [], 0, data["basis"]).status_code, 403)
        self.assertEqual(viewer.import_case(candidates_csv(3, patient="SYNTH-V")).status_code, 403)
        self.assertEqual(viewer.post(viewer.case(case_id, "/delete")).status_code, 403)
        self.assertEqual(viewer.post(viewer.lab_path("/invites"), {"role": "member", "hours": 1}).status_code, 403)
        self.assertEqual(self.ben.post(self.ben.case(case_id, "/delete")).status_code, 403)       # member, not reviewer
        # A used invitation cannot be used again; an expired one is refused.
        late = self.stack.browser("gus")
        self.assertEqual(late.post("/api/invites/accept", {"invite": token}).status_code, 409)
        r = self.ada.post(self.ada.lab_path("/invites"), {"role": "member", "hours": 1})
        self.stack.one("update core.invites set expires_at = now() - interval '1 minute' where used_at is null "
                       "returning 1 as x")
        self.assertEqual(late.post("/api/invites/accept", {"invite": r.json()["invite"]}).status_code, 409)
        self.assertEqual(late.get(f"/api/labs/{self.lab_one}/vaccine-cases").status_code, 404)
        # Expiry and revocation take effect on the very next request, on every kind of route.
        fay_id = self.stack.one("select id from core.users where email = 'fay@lab-one.example' or "
                                "email = 'fay@lab-three.example'")["id"]
        self.assertEqual(self.ada.post(self.ada.lab_path(f"/members/{fay_id}"),
                                       {"action": "expire", "hours": 0}).status_code, 200)
        for path in (viewer.case(case_id), viewer.lab_path("/vaccine-cases"), viewer.case(case_id, "/record")):
            self.assertEqual(viewer.get(path).status_code, 404, path)
        self.assertEqual(viewer.post(viewer.case(case_id, "/studio-ask"), {"kind": "gaps", "ids": []}).status_code, 404)
        self.assertEqual(viewer.get("/api/me").json()["labs"], [])
        self.stack.one("update core.memberships set expires_at = null where user_id = %s returning 1 as x", (fay_id,))
        self.assertEqual(viewer.get(viewer.case(case_id)).status_code, 200)
        self.assertEqual(self.ada.post(self.ada.lab_path(f"/members/{fay_id}"), {"action": "revoke"}).status_code, 200)
        self.assertEqual(viewer.get(viewer.case(case_id)).status_code, 404)
        self.assertEqual(self.ben.post(self.ben.lab_path(f"/members/{fay_id}"), {"action": "revoke"}).status_code, 403)

    def test_07_forged_requests_are_refused(self):
        data = self.fresh_case(self.ada, "SYNTH-CSRF")
        path = self.ada.case(data["view"]["meta"]["case_id"], "/studio-drafts")
        body = {"basis": data["basis"], "ids": [], "revision": 0, "name": "x", "note": ""}
        self.assertEqual(self.ada.post(path, body, headers={"Origin": support.BASE}).status_code, 403)
        self.assertEqual(self.ada.post(path, body, headers={"Origin": support.BASE, "X-Helios-CSRF": "wrong"}).status_code, 403)
        self.assertEqual(self.ada.post(path, body, headers=self.ada.headers(Origin="https://evil.example")).status_code, 403)
        self.assertEqual(self.ada.post(path, body, headers={"X-Helios-CSRF": self.ada.csrf, "Sec-Fetch-Site": "cross-site"}).status_code, 403)
        self.assertEqual(self.ada.post(path, body, headers=self.ada.headers(**{"X-Helios-CSRF": self.ben.csrf})).status_code, 403)
        self.assertEqual(self.ada.get(self.ada.case(data["view"]["meta"]["case_id"])).json()["drafts"], [])
        self.assertEqual(self.ada.post(path, body).status_code, 200)
        raw = self.ada.http.post(path, content=b"{}", headers=self.ada.headers(**{"Content-Type": "text/plain"}))
        self.assertEqual(raw.status_code, 415)
        demo = self.stack.browser()
        self.assertEqual(demo.http.post("/api/demo/vaccine-cases/open-demo", json={}).status_code, 403)

    # ------------------------------------------------------------------ intake
    def test_08_bad_uploads_are_refused_whole_with_row_and_field(self):
        count = lambda: self.stack.one("select count(*) as n from ws.cases where lab_id = %s", (self.lab_one,))["n"]
        before = count()
        head = "candidate_id,patient,specimen,predicted_binding_nm"
        cases = {
            "unknown field": (head + ",favourite_colour\nSYNTHETIC-A1,SYNTH-B,S1,100,red\n", "favourite_colour", 1),
            "duplicate column": ("candidate_id,patient,specimen,patient\nSYNTHETIC-A1,SYNTH-B,S1,SYNTH-B\n", "patient", 1),
            "duplicate id": (head + "\nSYNTHETIC-A1,SYNTH-B,S1,100\nSYNTHETIC-A1,SYNTH-B,S1,90\n", "candidate_id", 3),
            "malformed value": (head + "\nSYNTHETIC-A1,SYNTH-B,S1,strong\n", "predicted_binding_nm", 2),
            "negative value": (head + "\nSYNTHETIC-A1,SYNTH-B,S1,-4\n", "predicted_binding_nm", 2),
            "wrong patient": (head + "\nSYNTHETIC-A1,SYNTH-B,S1,100\nSYNTHETIC-A2,SYNTH-C,S1,90\n", "patient", 3),
            "wrong specimen": (head + "\nSYNTHETIC-A1,SYNTH-B,S1,100\nSYNTHETIC-A2,SYNTH-B,S2,90\n", "specimen", 3),
            "raw sequence column": (head + ",peptide_sequence\nSYNTHETIC-A1,SYNTH-B,S1,100,SIINFEKLQ\n", "peptide_sequence", 1),
            "raw sequence as id": (head + "\nACDEFGHIKLMNP,SYNTH-B,S1,100\n", "candidate_id", 2),
            "direct identifier": (head + ",email\nSYNTHETIC-A1,SYNTH-B,S1,100,a@b.org\n", "email", 1),
            "identifier in a value": (head + ",mhc_allele\nSYNTHETIC-A1,SYNTH-B,S1,100,jane.doe@hospital.org\n", "mhc_allele", 2),
            "report column": (head + ",notes\nSYNTHETIC-A1,SYNTH-B,S1,100,Tumour board said\n", "notes", 1),
            "outcome column": (head + ",responder\nSYNTHETIC-A1,SYNTH-B,S1,100,yes\n", "responder", 1),
            "invalid unit": (head + ",tumor_expression,tumor_expression_units\nSYNTHETIC-A1,SYNTH-B,S1,100,4,bananas\n",
                             "tumor_expression_units", 2),
            "ragged row": (head + "\nSYNTHETIC-A1,SYNTH-B,S1\n", None, 2),
        }
        for name, (text, field, row) in cases.items():
            r = self.ada.import_case(text)
            self.assertEqual(r.status_code, 422, f"{name}: {r.text}")
            issues = r.json()["issues"]
            self.assertTrue(any(i["field"] == field and i["row"] == row for i in issues), f"{name}: {issues}")
            self.assertIn("Nothing was saved", r.json()["error"])
            self.assertIn("cannot establish that a file is de-identified", r.json()["error"])
        for name, payload in {
            "report file": {"files": [{"name": "pathology.pdf", "text": "%PDF"}]},
            "path in name": {"files": [{"name": "../candidates.csv", "text": head + "\nSYNTHETIC-A1,P,S,1\n"}]},
            "two candidate tables": {"files": [{"name": "candidates.csv", "text": head + "\nSYNTHETIC-A1,P,S,1\n"},
                                               {"name": "candidates.json", "text": "[]"}]},
        }.items():
            self.assertEqual(self.ada.post(self.ada.lab_path("/vaccine-cases/studio-import"), payload).status_code,
                             422, name)
        self.assertEqual(self.ada.import_case(candidates_csv(1001, patient="SYNTH-BIG")).status_code, 422)
        self.assertEqual(self.ada.import_case(candidates_csv(4, patient="SYNTH-REAL", prefix="T")).status_code, 422)
        # The page says in words where the records came from. A statement that contradicts the declaration,
        # or is not one of the two answers, is refused; it never decides what is stored.
        for name, extra in {"contradiction": {"data_origin": "research"}, "not an answer": {"data_origin": "trusted"}}.items():
            r = self.ada.import_case(candidates_csv(4, patient="SYNTH-SAID"), **extra)
            self.assertEqual(r.status_code, 422, f"{name}: {r.text}")
            self.assertTrue(any(i["field"] == "data_origin" for i in r.json()["issues"]), name)
        big = self.ada.http.post(self.ada.lab_path("/vaccine-cases/studio-import"), content=b"x" * (7 * 1024 * 1024),
                                 headers=self.ada.headers(**{"Content-Type": "application/json"}))
        self.assertEqual(big.status_code, 413)
        self.assertEqual(count(), before)
        # A refused supporting table leaves the already-stored case exactly as it was.
        good = self.fresh_case(self.ada, "SYNTH-KEEP", n=4)
        bad = self.ada.post(self.ada.lab_path("/vaccine-cases/studio-import"), {"synthetic": True, "files": [
            {"name": "candidates.csv", "text": candidates_csv(4, patient="SYNTH-KEEP")},
            {"name": "rna.csv", "text": "candidate_id,gene_expressed\nSYNTHETIC-T9999,yes\n"}]})
        self.assertEqual(bad.status_code, 422, bad.text)
        again = self.ada.get(self.ada.case(good["view"]["meta"]["case_id"])).json()
        self.assertEqual(again["basis"], good["basis"])

    def test_08b_the_upload_the_page_sends_is_accepted(self):
        """The page states the origin beside the declaration. That exact request must be importable."""
        r = self.ada.import_case(candidates_csv(4, patient="SYNTH-PAGE"), data_origin="synthetic", study_mode="blinded")
        self.assertEqual(r.status_code, 200, r.text)
        self.assertEqual(r.json()["view"]["meta"]["data_origin"], "synthetic")

    def test_09_hosted_allowlist_matches_the_engine(self):
        """Every field the hosted check lets through is one the engine accepts, table by table."""
        import tempfile
        value = {"candidate_id": "SYNTHETIC-Z1", "patient": "SYNTH-Z", "specimen": "S1",
                 "gene_expressed": "yes", "displayed": "no", "peptide_ifn_gamma": "yes", "tumor_recognition": "yes",
                 "tumor_recognition_source": "Synthetic report", "mhc_allele": "HLA-A*02:01", "peptide": "PEP_1",
                 "predicted_binding_predictor": "NetMHCpan 4.1", "tumor_expression_units": "tpm",
                 "mutation_class": "missense", "hla_class": "I", "assay": "Synthetic MS",
                 "t_cell_source": "peripheral_blood", "peptide_assay": "ELISPOT", "frac_hydrophobic": "0.4",
                 "number_predicting": "2"}
        for kind in sorted(qhl_studio.KINDS):
            fields = sorted(f for f in intake.allowed_fields(kind) if f not in ("candidate", "pretreatment"))
            row = ",".join(value.get(f, "1.5") for f in fields)
            files = [{"name": f"{kind}.csv", "text": ",".join(fields) + "\n" + row + "\n"}]
            if kind != "candidates":
                files.insert(0, {"name": "candidates.csv",
                                 "text": "candidate_id,patient,specimen\nSYNTHETIC-Z1,SYNTH-Z,S1\n"})
            clean, _ = intake.check({"files": files, "synthetic": True}, self.stack.settings, synthetic_only=True)
            with tempfile.TemporaryDirectory() as tmp:
                result = qhl_studio.ingest(vc.VaccineCaseStore(Path(tmp)), clean)
            self.assertEqual(result["view"]["meta"]["patient"], "SYNTH-Z", kind)
            self.assertEqual({f["name"] for f in clean["files"]}, {f"{k}.csv" for k in ({kind, "candidates"})})
        # A value outside the engine's vocabulary is reported with its row and field, not as a general failure.
        r = self.ada.post(self.ada.lab_path("/vaccine-cases/studio-import"), {"synthetic": True, "files": [
            {"name": "candidates.csv", "text": "candidate_id,patient,specimen,t_cell_source\nSYNTHETIC-Z1,SYNTH-Z,S1,PBMC\n"}]})
        self.assertEqual(r.status_code, 422, r.text)
        self.assertTrue(any(i["field"] == "t_cell_source" and i["row"] == 2 for i in r.json()["issues"]))

    # ------------------------------------------------------------------ drafts
    def test_10_drafts_survive_a_restart_and_simultaneous_saves_cannot_corrupt(self):
        data = self.fresh_case(self.ada, "SYNTH-DRAFT")
        case_id, start = data["view"]["meta"]["case_id"], data["ordering"]["starting_set"]
        self.assertEqual(self.save(self.ada, case_id, start[:2], 0, data["basis"]).status_code, 200)
        self.assertEqual(self.save(self.ada, case_id, start[:2], 0, data["basis"]).status_code, 409)        # stale
        self.assertEqual(self.save(self.ada, case_id, start, 1, "wrong-basis").status_code, 409)
        self.assertEqual(self.save(self.ada, case_id, ["SYNTHETIC-NOPE"], 1, data["basis"]).status_code, 409)
        # Two people save the same next version at the same moment: exactly one wins.
        results = []
        go = threading.Barrier(2)

        def attempt(browser, chosen):
            go.wait()
            results.append(self.save(browser, case_id, chosen, 1, data["basis"]).status_code)
        threads = [threading.Thread(target=attempt, args=(self.ada, start[:1])),
                   threading.Thread(target=attempt, args=(self.ben, start[:3]))]
        [t.start() for t in threads]
        [t.join() for t in threads]
        self.assertEqual(sorted(results), [200, 409], results)
        now = self.ada.get(self.ada.case(case_id)).json()
        self.assertEqual([d["revision"] for d in now["drafts"]], [1, 2])
        self.assertIn(now["drafts"][1]["ids"], (start[:1], start[:3]))
        # A restart: a new application on the same database, a browser that kept its cookie.
        self.stack.start()
        after = self.stack.browser()
        after.http.cookies.update(self.ada.http.cookies)
        after.lab = self.lab_one
        reopened = after.get(after.case(case_id)).json()
        self.assertEqual(reopened["drafts"], now["drafts"])
        self.assertEqual(reopened["rows"], now["rows"])
        self.assertEqual(reopened["basis"], now["basis"])
        listed = [c["case_id"] for c in after.get(after.lab_path("/vaccine-cases")).json()["cases"]]
        self.assertIn(case_id, listed)

    # ------------------------------------------------------------------ freeze, outcomes, export, deletion
    def test_11_freeze_outcomes_export_and_deletion(self):
        patient = "SYNTH-FRZ"
        data = self.fresh_case(self.ada, patient, n=8)
        case_id, start = data["view"]["meta"]["case_id"], data["ordering"]["starting_set"]
        all_ids = [r["id"] for r in data["rows"]]
        frz = self.ada.case(case_id, "/freeze")
        out = self.ada.case(case_id, "/outcomes")
        states = ["tested_positive", "tested_negative", "untested", "failed_qc", "withheld", "pooled", "conflicting", "unknown"]
        table = lambda st=states, **kw: {"name": "my outcomes.csv", "text": outcomes_csv(all_ids, st, patient=patient, **kw)}
        self.assertEqual(self.ada.post(out, {"file": table()}).status_code, 409)                 # nothing frozen yet
        self.assertEqual(self.ada.post(frz, {"draft_revision": 1, "expect_version": 1,
                                             "endpoint_dataset": "post_vaccination_readout"}).status_code, 409)
        saved = self.save(self.ada, case_id, start, 0, data["basis"]).json()
        v = saved["case_version"]
        self.assertEqual(self.ada.post(frz, {"draft_revision": 1, "expect_version": v}).status_code, 409)   # no endpoint
        self.assertEqual(self.ada.post(frz, {"draft_revision": 1, "expect_version": v - 1,
                                             "endpoint_dataset": "post_vaccination_readout"}).status_code, 409)
        frozen = self.ada.post(frz, {"draft_revision": 1, "expect_version": v, "endpoint_dataset": "post_vaccination_readout"})
        self.assertEqual(frozen.status_code, 200, frozen.text)
        record = frozen.json()["freeze"]
        self.assertEqual(record["order"], start)
        self.assertEqual(set(record["eligibility"]), set(all_ids))
        self.assertTrue(all(e["reason"] for e in record["eligibility"].values()))
        self.assertEqual(set(record["model_inputs"]), set(all_ids))
        self.assertFalse(record["model"]["learned_model_contributed"])
        self.assertEqual(record["model"]["served_model"]["status"], "binding_only")
        for key in ("frozen_at", "tie_policy", "engine", "binder_threshold"):
            self.assertTrue(record.get(key) or record["method"].get(key), key)
        self.assertEqual(self.ada.post(frz, {"draft_revision": 1, "expect_version": frozen.json()["case_version"],
                                             "endpoint_dataset": "post_vaccination_readout"}).status_code, 409)
        # The frozen record is write-once in the database as well as in the code.
        with self.stack.sql() as conn:
            for statement in ("update ws.case_files set body = '{}' where path = 'hosted/freeze.json'",
                              "delete from ws.case_files where path = 'hosted/freeze.json'"):
                with self.assertRaises(Exception) as caught:
                    conn.execute(statement)
                self.assertIn("immutable", str(caught.exception))
        # Drafts stay editable and separate after the freeze.
        after = self.ada.get(self.ada.case(case_id)).json()
        self.assertTrue(after["hosted"]["frozen"])
        self.assertEqual(self.save(self.ada, case_id, start[:1], 1, after["basis"]).status_code, 200)
        self.assertEqual(self.ada.get(self.ada.case(case_id)).json()["hosted"]["freeze"]["order"], start)

        # Outcomes: a bad table is refused whole, with row and field.
        bad = table(["tested_positive"] * 7 + ["maybe"])
        r = self.ada.post(out, {"file": bad})
        self.assertEqual(r.status_code, 422, r.text)
        self.assertTrue(any(i["field"] == "result_state" and i["row"] == 9 for i in r.json()["issues"]))
        short = {"name": "o.csv", "text": outcomes_csv(all_ids[:5], states[:5], patient=patient)}
        self.assertEqual(self.ada.post(out, {"file": short}).status_code, 422)
        other = {"name": "o.csv", "text": outcomes_csv(all_ids, states, patient="SYNTH-OTHER")}
        r = self.ada.post(out, {"file": other})
        self.assertTrue(any(i["field"] == "patient" for i in r.json()["issues"]))
        self.assertEqual(self.ada.get(self.ada.case(case_id)).json()["hosted"]["outcomes"], {})
        first = self.ada.post(out, {"file": table()})
        self.assertEqual(first.status_code, 200, first.text)
        self.assertEqual((first.json()["version"], first.json()["scored"]), (1, True))
        self.assertEqual(first.json()["counts"]["untested"], 1)
        self.assertTrue(self.ada.post(out, {"file": table()}).json()["unchanged"])
        changed = table(["tested_negative"] + states[1:])
        self.assertEqual(self.ada.post(out, {"file": changed}).status_code, 409)                  # correction, no reason
        self.assertEqual(self.ada.post(out, {"file": changed, "reason": "Call 01-02-2026 jane@x.org"}).status_code, 409)
        self.assertEqual(self.ada.get(self.ada.case(case_id)).json()["hosted"]["outcomes"]
                         ["post_vaccination_readout"]["version"], 1)
        fixed = self.ada.post(out, {"file": changed, "reason": "Plate re-read after a gating error"})
        self.assertEqual((fixed.status_code, fixed.json()["version"]), (200, 2))
        base = self.ada.post(out, {"file": table(dataset="baseline_recognition", time_point="before first dose")})
        self.assertEqual((base.json()["version"], base.json()["scored"]), (1, False))             # kept apart
        # Untested, withheld, pooled, conflicting and failed-QC targets never become negatives in the engine.
        view = self.ada.get(self.ada.case(case_id)).json()
        self.assertEqual(set(view["hosted"]["outcomes"]), {"post_vaccination_readout", "baseline_recognition"})

        # Export: everything the lab holds, including both versions, and nothing from another lab.
        exported = self.ada.get(self.ada.case(case_id, "/record"))
        self.assertEqual(exported.status_code, 200)
        rec = exported.json()
        self.assertEqual(rec["hosted_export"]["location"], "hosted workspace")
        self.assertEqual(rec["hosted_records"]["freeze.json"]["order"], start)
        self.assertEqual(rec["hosted_records"]["outcomes-post_vaccination_readout.json"]["version"], 2)
        self.assertEqual(rec["hosted_records"]["versions/outcomes-post_vaccination_readout.v1.json"]["version"], 1)
        self.assertEqual(len(rec["hosted_records"]["outcomes-post_vaccination_readout.json"]["history"]), 2)
        self.assertEqual(len(rec["drafts"]), 2)
        states_out = {r["candidate_id"]: r["result_state"]
                      for r in rec["hosted_records"]["outcomes-post_vaccination_readout.json"]["records"]}
        self.assertEqual(states_out[all_ids[2]], "untested")
        # A restart keeps the frozen record, the outcome versions and the blind state.
        self.stack.start()
        again = self.stack.browser()
        again.http.cookies.update(self.ada.http.cookies)
        again.lab = self.lab_one
        rec2 = again.get(again.case(case_id, "/record")).json()
        for key in ("hosted_records", "drafts", "candidates", "study_mode"):
            if key in rec:
                self.assertEqual(rec2.get(key), rec.get(key), key)
        audit = [e["action"] for e in self.ada.get(self.ada.lab_path("/audit")).json()["events"]]
        for action in ("case.import", "draft.save", "case.freeze", "outcomes.attach", "case.export"):
            self.assertIn(action, audit)
        # Deletion: a reviewer or owner only; the case is gone on every route; a tombstone remains.
        self.assertEqual(self.ben.post(self.ben.case(case_id, "/delete")).status_code, 403)
        uid = self.stack.one("select uid from ws.cases where lab_id = %s and case_id = %s", (self.lab_one, case_id))["uid"]
        self.assertEqual(self.ada.post(self.ada.case(case_id, "/delete")).status_code, 200)
        for path in ("/studio", "/record"):
            self.assertEqual(self.ada.get(self.ada.case(case_id, path)).status_code, 404)
        self.assertEqual(self.ada.post(self.ada.case(case_id, "/delete")).status_code, 404)
        self.assertEqual(self.stack.one("select count(*) as n from ws.case_files where lab_id = %s and case_id = %s",
                                        (self.lab_one, case_id))["n"], 0)
        self.assertIsNotNone(self.stack.one("select 1 as x from core.tombstones where object_ref = %s", (str(uid),)))

    # ------------------------------------------------------------------ what the database roles can reach
    def test_12_database_roles_are_separated(self):
        ada_id = self.stack.one("select id from core.users where email = 'ada@lab-one.example'")["id"]
        chen_id = self.stack.one("select id from core.users where email = 'chen@lab-two.example'")["id"]
        with self.stack.sql("helios_app") as conn:
            conn.autocommit = False
            # With no acting user, or with a user who is not a member, the web role sees no case at all.
            self.assertEqual(conn.execute("select count(*) as n from ws.cases").fetchone()["n"], 0)
            conn.execute("select set_config('app.user_id', %s, true), set_config('app.lab_id', %s, true)",
                         (str(chen_id), str(self.lab_one)))
            self.assertEqual(conn.execute("select count(*) as n from ws.cases").fetchone()["n"], 0)
            self.assertEqual(conn.execute("select count(*) as n from ws.case_files").fetchone()["n"], 0)
            self.assertEqual(conn.execute("select count(*) as n from core.audit").fetchone()["n"], 0)
            conn.rollback()
            conn.execute("select set_config('app.user_id', %s, true), set_config('app.lab_id', %s, true)",
                         (str(ada_id), str(self.lab_one)))
            self.assertGreater(conn.execute("select count(*) as n from ws.cases").fetchone()["n"], 0)
            self.assertEqual(conn.execute("select count(*) as n from ws.cases where lab_id <> %s",
                                          (self.lab_one,)).fetchone()["n"], 0)
            conn.rollback()
            for statement in ("select * from restricted.contributions", "select * from restricted.model_versions",
                              "insert into restricted.contributions (lab_id) values (gen_random_uuid())",
                              "delete from ws.cases", "update core.users set is_operator = true",
                              "update core.labs set data_class = 'real_authorized'",
                              "update core.lab_authorizations set verified_at = now()",
                              "delete from core.audit", "update core.audit set action = 'x'",
                              "update ws.cases set synthetic = true", "update core.invites set role = 'owner'",
                              "create table ws.x (a int)",
                              "insert into core.public_stats (key, value) values ('ranking', '{}')"):
                with self.assertRaises(Exception, msg=statement) as caught:
                    conn.execute(statement)
                self.assertIn(type(caught.exception).__name__, ("InsufficientPrivilege", "InsufficientPrivilege_"), statement)
                conn.rollback()
            # A member cannot write into another lab even by naming it directly.
            conn.execute("select set_config('app.user_id', %s, true), set_config('app.lab_id', %s, true)",
                         (str(ada_id), str(self.lab_one)))
            with self.assertRaises(Exception):
                conn.execute("insert into ws.cases (lab_id, case_id, synthetic, listing, bytes, created_by) values "
                             "(%s, 'X', true, '{}', 0, %s)", (self.lab_two, ada_id))
            conn.rollback()
        with self.stack.sql("helios_worker") as conn:
            for statement in ("select * from ws.cases", "select * from ws.case_files", "select * from core.sessions"):
                with self.assertRaises(Exception, msg=statement):
                    conn.execute(statement)

    # ------------------------------------------------------------------ logs
    def test_12b_the_operator_can_end_every_session_and_nothing_else_about_them(self):
        import contextlib
        import io
        from hosted import cli
        fay = self.stack.browser("fay")
        self.assertEqual(fay.get("/api/me").status_code, 200)
        before = self.stack.one("select count(*) as n from core.sessions where revoked_at is null")["n"]
        self.assertGreaterEqual(before, 1)
        with self.stack.sql("helios_operator") as conn:
            for forbidden in ("select 1 from core.sessions limit 1", "select count(*) from core.sessions",
                              "select token_sha256 from core.sessions", "select user_id from core.sessions",
                              "delete from core.sessions", "update core.sessions set revoked_at = null",
                              "update core.sessions set expires_at = now() + interval '1 year'"):
                with self.assertRaises(Exception, msg=forbidden):
                    with conn.transaction():
                        conn.execute(forbidden)
        for role in ("helios_app", "helios_worker"):
            with self.stack.sql(role) as conn:
                with self.assertRaises(Exception, msg=role):
                    conn.execute("select core.end_all_sessions()")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(cli.main(["end-sessions", "--by", "Op", "--reason", "rehearsal"],
                                      settings=self.stack.settings), 0)
        self.assertEqual(json.loads(out.getvalue())["sessions_ended"], before)
        self.assertEqual(self.stack.one("select count(*) as n from core.sessions where revoked_at is null")["n"], 0)
        self.assertEqual(fay.get("/api/me").status_code, 401)
        event = self.stack.one("select detail from core.audit where action = 'sessions.end_all' order by at desc limit 1")
        self.assertEqual(event["detail"]["count"], before)
        self.assertEqual(event["detail"]["operator"], "Op")
        # Everyone signs in again; the class fixtures are used by later tests.
        for browser, user in ((self.ada, "ada"), (self.ben, "ben"), (self.chen, "chen"), (self.dana, "dana")):
            lab = browser.lab
            browser.sign_in(user)
            browser.lab = lab

    def test_13_nothing_from_a_case_reaches_the_logs(self):
        markers = ["ZQXMARKERPATIENT", "ZQXMARKERSPECIMEN", "ZQXMARKERTARGET", "ZQXMARKERFILE", "ZQXMARKERQUERY",
                   "ZQXMARKERNOTE", "ZQXMARKERTITLE", "ZQXMARKERREASON", "ZQXMARKERSOURCE", "ZQXMARKERBODY"]
        del self.stack.lines[:]
        text = ("candidate_id,patient,specimen,predicted_binding_nm,tumor_recognition,tumor_recognition_source\n"
                + "".join(f"SYNTHETIC-ZQXMARKERTARGET{i},ZQXMARKERPATIENT,ZQXMARKERSPECIMEN,{50 + i},yes,ZQXMARKERSOURCE\n"
                          for i in range(5)))
        r = self.ada.post(self.ada.lab_path("/vaccine-cases/studio-import"),
                          {"files": [{"name": "ZQXMARKERFILE.csv", "text": text}], "synthetic": True,
                           "title": "ZQXMARKERTITLE"})
        self.assertEqual(r.status_code, 200, r.text)
        data = r.json()
        case_id, chosen = data["view"]["meta"]["case_id"], [row["id"] for row in data["rows"]]
        self.assertNotIn("ZQXMARKERFILE", json.dumps(self.ada.get(self.ada.case(case_id, "/record")).json()))
        saved = self.save(self.ada, case_id, chosen[:3], 0, data["basis"], name="ZQXMARKERNOTE", note="ZQXMARKERNOTE").json()
        self.ada.post(self.ada.case(case_id, "/studio-ask"), {"kind": "support", "question": "ZQXMARKERQUERY display"})
        self.ada.post(self.ada.case(case_id, "/studio-ask"), {"kind": "gaps", "ids": chosen[:2]})
        self.ada.post(self.ada.case(case_id, "/freeze"), {"draft_revision": 1, "expect_version": saved["case_version"],
                                                           "endpoint_dataset": "baseline_recognition"})
        table = {"name": "ZQXMARKERFILE.csv", "text": outcomes_csv(chosen, ["tested_positive"] * 5,
                 patient="ZQXMARKERPATIENT", specimen="ZQXMARKERSPECIMEN", dataset="baseline_recognition",
                 source="ZQXMARKERSOURCE")}
        self.assertEqual(self.ada.post(self.ada.case(case_id, "/outcomes"), {"file": table}).status_code, 200)
        self.ada.post(self.ada.case(case_id, "/outcomes"), {"file": dict(table, text=table["text"].replace(
            "tested_positive", "tested_negative", 1)), "reason": "ZQXMARKERREASON recount"})
        # Requests that fail in every way a handler can fail.
        self.ada.post(self.ada.lab_path("/vaccine-cases/studio-import"),
                      {"files": [{"name": "ZQXMARKERFILE.csv", "text": "candidate_id,ZQXMARKERBODY\nZQXMARKERBODY,1\n"}]})
        self.ada.http.post(self.ada.lab_path("/vaccine-cases/studio-import"), content=b'{"ZQXMARKERBODY": ',
                           headers=self.ada.headers(**{"Content-Type": "application/json"}))
        self.ada.get(self.ada.case("ZQXMARKERTARGET-missing"))
        self.ada.get("/ZQXMARKERQUERY/unlisted?q=ZQXMARKERQUERY")
        self.ada.get(self.ada.lab_path("/vaccine-cases") + "?search=ZQXMARKERQUERY")
        demo = self.stack.browser()
        demo.post("/api/demo/vaccine-cases/studio-import", {"files": [{"name": "ZQXMARKERFILE.csv", "text": text}]})
        demo.post("/api/demo/vaccine-cases/open-demo")
        self.assertGreater(len(self.stack.lines), 12)
        joined = "\n".join(self.stack.lines)
        for marker in markers:
            self.assertNotIn(marker, joined, marker)
        self.assertNotIn(case_id, joined)
        allowed = set(("ts",) + tuple(__import__("hosted.logsafe", fromlist=["ALLOWED"]).ALLOWED))
        for line in self.stack.lines:
            self.assertLessEqual(set(json.loads(line)), allowed)
        self.assertTrue(any('"route":"/api/labs/{lab}/vaccine-cases/{case_id}/studio-ask"' in l for l in self.stack.lines))
        # The audit trail carries counts and versions, never content.
        audit = json.dumps(self.stack.all("select action, object_type, object_ref, detail from core.audit"), default=str)
        for marker in markers:
            self.assertNotIn(marker, audit, marker)

    def test_14_no_ordinary_use_reaches_the_contribution_store(self):
        """Everything above imported, saved, froze, attached outcomes, searched and exported. None of it
        contributed anything."""
        self.assertEqual(self.stack.one("select count(*) as n from restricted.contributions")["n"], 0)
        self.assertEqual(self.stack.one("select count(*) as n from ws.contribution_requests")["n"], 0)
        self.assertEqual(self.stack.one("select count(*) as n from restricted.snapshot_items")["n"], 0)
        self.assertEqual(self.stack.one("select count(*) as n from restricted.model_versions")["n"], 0)
        status = self.stack.browser().get("/api/public/status").json()
        self.assertEqual(status["ranking"]["status"], "binding_only")
        self.assertFalse(status["ranking"]["learned_model_contributed"])
        self.assertEqual(status["contributions"]["status"], "insufficient data")

    # ------------------------------------------------------------------ the quick save path gives the same answers
    def test_15_a_save_reusing_the_stored_description_changes_no_answer(self):
        def stored(case_id):
            return self.stack.one("select cache is not null as held, cache_key, version from ws.cases "
                                  "where lab_id = %s and case_id = %s", (self.lab_one, case_id))

        def forget(case_id):
            with self.stack.sql() as conn:
                conn.execute("update ws.cases set cache = null, cache_key = null where lab_id = %s and case_id = %s",
                             (self.lab_one, case_id))

        def opened(case_id):
            r = self.ada.get(self.ada.case(case_id))
            self.assertEqual(r.status_code, 200, r.text)
            return r.json()

        for n, patient in ((20, "SYNTH-QUICK"), (200, "SYNTH-QUICK-B")):
            data = self.fresh_case(self.ada, patient, n=n, seed=11)
            case_id, chosen = data["view"]["meta"]["case_id"], [r["id"] for r in data["rows"]]
            # Importing stores the engine's description of the new case; it equals a fresh one.
            self.assertTrue(stored(case_id)["held"])
            at_import = opened(case_id)
            forget(case_id)
            self.assertEqual(opened(case_id), at_import, "the description stored at import differs from a fresh one")
            self.assertEqual({k: v for k, v in at_import.items() if k != "hosted"},
                             {k: v for k, v in data.items() if k != "hosted"})
            # Without a stored description the engine describes the case afresh (the path used until now).
            forget(case_id)
            slow = self.save(self.ada, case_id, chosen[:2], 0, data["basis"])
            self.assertEqual(slow.status_code, 200, slow.text)
            self.assertFalse(stored(case_id)["held"])
            first = opened(case_id)                                     # opening stores the description
            self.assertTrue(stored(case_id)["held"])
            # The quick path refuses exactly what the slow path refuses.
            self.assertEqual(self.save(self.ada, case_id, chosen[:3], 0, data["basis"]).status_code, 409)
            self.assertEqual(self.save(self.ada, case_id, chosen[:3], 1, "wrong-basis").status_code, 409)
            self.assertEqual(self.save(self.ada, case_id, ["SYNTHETIC-NOPE"], 1, data["basis"]).status_code, 409)
            self.assertEqual(self.save(self.ada, case_id, chosen[:1] * 2, 1, data["basis"]).status_code, 409)
            self.assertEqual(self.save(self.ada, case_id, chosen[:3], 1, data["basis"], name="x" * 81).status_code, 409)
            self.assertEqual(opened(case_id), first, "a refused save changed the case")
            # Three quick saves in a row: each carries the description to the new version.
            for revision in (1, 2, 3):
                quick = self.save(self.ada, case_id, chosen[:revision + 2], revision, data["basis"])
                self.assertEqual(quick.status_code, 200, quick.text)
                body = quick.json()
                self.assertEqual((body["revision"], body["ids"], body["basis"]),
                                 (revision + 1, chosen[:revision + 2], data["basis"]))
                self.assertEqual(set(body), set(slow.json()))
                held = stored(case_id)
                self.assertTrue(held["held"])
                self.assertTrue(held["cache_key"].endswith(f":{held['version']}"))
            carried = opened(case_id)
            forget(case_id)                                              # describe it again from the stored files
            fresh = opened(case_id)
            self.assertEqual(carried, fresh, "the carried description differs from a fresh one")
            self.assertEqual([d["revision"] for d in fresh["drafts"]], [1, 2, 3, 4])
            self.assertEqual({k: v for k, v in fresh.items() if k not in ("drafts", "hosted")},
                             {k: v for k, v in first.items() if k not in ("drafts", "hosted")},
                             "saving a draft changed the description of the case")
            record = self.ada.get(self.ada.case(case_id, "/record")).json()
            self.assertEqual(record["drafts"], fresh["drafts"])
        # A description stored by another engine version is never reused.
        with self.stack.sql() as conn:
            conn.execute("update ws.cases set cache_key = 'another-engine:' || version where lab_id = %s "
                         "and case_id = %s", (self.lab_one, case_id))
        again = self.save(self.ada, case_id, chosen[:1], 4, data["basis"])
        self.assertEqual(again.status_code, 200, again.text)
        self.assertEqual(opened(case_id)["drafts"][-1]["ids"], chosen[:1])


if __name__ == "__main__":
    unittest.main(verbosity=2)
