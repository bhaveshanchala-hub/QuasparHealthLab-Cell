"""Shared fixtures for the hosted tests: a throwaway PostgreSQL database, the real application in process,
and browsers with separate cookie jars. Everything here is synthetic.

The tests need a PostgreSQL superuser URL in HELIOS_SUPERUSER_DATABASE_URL and the four role passwords
(see hosted/deploy/dev.env.example). They create and drop their own database and touch no other.
"""
import json
import os
import random
import re
import secrets
import sys
from pathlib import Path
from urllib.parse import urlsplit, urlunsplit

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import psycopg                                    # noqa: E402
from psycopg import sql                           # noqa: E402
from psycopg.rows import dict_row                 # noqa: E402
from starlette.testclient import TestClient       # noqa: E402

from hosted import config, db, logsafe, migrate   # noqa: E402
from hosted.app import create_app                 # noqa: E402

BASE = "http://helios.test"
ROLE_ENV = {"helios_owner": "HELIOS_OWNER_PASSWORD", "helios_app": "HELIOS_APP_PASSWORD",
            "helios_worker": "HELIOS_WORKER_PASSWORD", "helios_operator": "HELIOS_OPERATOR_PASSWORD"}


def _swap(url, user=None, password=None, database=None):
    parts = urlsplit(url)
    host = parts.hostname + (f":{parts.port}" if parts.port else "")
    auth = f"{user or parts.username}:{password or parts.password}@"
    return urlunsplit((parts.scheme, auth + host, "/" + (database or parts.path.lstrip("/")), parts.query, ""))


class Stack:
    """One throwaway database with the schema applied, and the application built on it."""

    def __init__(self, **overrides):
        self.superuser = os.environ.get("HELIOS_SUPERUSER_DATABASE_URL")
        if not self.superuser:
            raise SystemExit("Set HELIOS_SUPERUSER_DATABASE_URL and the role passwords to run the hosted tests.")
        self.passwords = {role: os.environ[key] for role, key in ROLE_ENV.items()}
        self.name = "helios_t_" + secrets.token_hex(5)
        with psycopg.connect(self.superuser, autocommit=True) as conn:
            conn.execute(sql.SQL("create database {}").format(sql.Identifier(self.name)))
        with psycopg.connect(_swap(self.superuser, database=self.name), row_factory=dict_row) as conn:
            migrate.bootstrap(conn, self.name, self.passwords)
        self.urls = {role: _swap(self.superuser, role, self.passwords[role], self.name) for role in ROLE_ENV}
        with db.connect(self.urls["helios_owner"]) as conn:
            migrate.up(conn)
        self.lines = []
        logsafe.set_sink(self.lines.append)
        self.scratch = Path(os.environ.get("HELIOS_TEST_SCRATCH", "/dev/shm")) / ("helios-test-" + self.name)
        self.scratch.mkdir(parents=True, exist_ok=True)
        self.env = {
            "HELIOS_ENV": "test", "HELIOS_BASE_URL": BASE, "HELIOS_DATABASE_URL": self.urls["helios_app"],
            "HELIOS_WORKER_DATABASE_URL": self.urls["helios_worker"],
            "HELIOS_OWNER_DATABASE_URL": self.urls["helios_owner"],
            "HELIOS_OPERATOR_DATABASE_URL": self.urls["helios_operator"],
            "HELIOS_SECRET_KEY": "test-only-secret-key-0123456789abcdef", "HELIOS_OIDC_DEV_FIXTURE": "on",
            "HELIOS_OIDC_ISSUER": BASE + "/dev-idp", "HELIOS_OIDC_CLIENT_ID": "helios-test",
            "HELIOS_OIDC_CLIENT_SECRET": "test-client-secret", "HELIOS_RATE_PER_MINUTE": "100000",
            "HELIOS_DEMO_DIR": str(self.scratch / "demo"), "HELIOS_SCRATCH_DIR": str(self.scratch / "scratch"),
            "HELIOS_MODEL_DIR": str(self.scratch / "models"), "HELIOS_POOL_SIZE": "12",
        }
        self.env.update({k: str(v) for k, v in overrides.items()})
        for key in ("demo", "scratch", "models"):
            (self.scratch / key).mkdir(exist_ok=True)
        self.apps = []
        self.start()

    def start(self):
        """Build the application again on the same database, as a restart would."""
        self.settings = config.load(self.env)
        self.app = create_app(self.settings)
        self.apps.append(self.app)
        return self.app

    def browser(self, user=None, lab=None):
        b = Browser(self)
        if user:
            b.sign_in(user)
        b.lab = lab
        return b

    def sql(self, role="helios_owner"):
        return psycopg.connect(self.urls[role], row_factory=dict_row, autocommit=True)

    def one(self, query, args=(), role="helios_owner"):
        with self.sql(role) as conn:
            return conn.execute(query, args).fetchone()

    def all(self, query, args=(), role="helios_owner"):
        with self.sql(role) as conn:
            return conn.execute(query, args).fetchall()

    def close(self):
        logsafe.set_sink(None)
        for app in self.apps:
            try:
                app.state.helios.db.close()
            except Exception:
                pass
        import shutil
        shutil.rmtree(self.scratch, ignore_errors=True)
        with psycopg.connect(self.superuser, autocommit=True) as conn:
            conn.execute(sql.SQL("drop database if exists {} with (force)").format(sql.Identifier(self.name)))


class Browser:
    """One person's browser: its own cookies, the CSRF token read from the page it was served."""

    def __init__(self, stack):
        self.stack = stack
        self.http = TestClient(stack.app, base_url=BASE, follow_redirects=False)
        self.csrf = None
        self.lab = None

    def sign_in(self, user):
        r = self.http.get("/auth/login")
        assert r.status_code == 303, r.text
        r = self.http.get(r.headers["location"] + "&user=" + user)
        assert r.status_code == 303, r.text
        r = self.http.get(r.headers["location"])
        assert r.status_code == 303, r.text
        self.refresh()
        return self

    def refresh(self, query=""):
        page = self.http.get("/app" + query)
        assert page.status_code == 200, page.status_code
        self.host = json.loads(re.search(r"window\.HELIOS_HOST=(\{.*?\});</script>", page.text, re.S).group(1))
        self.csrf = self.host["headers"].get("X-Helios-CSRF")
        return self.host

    def headers(self, **extra):
        out = {"Origin": BASE}
        if self.csrf:
            out["X-Helios-CSRF"] = self.csrf
        else:
            out["X-QHL-Workspace"] = "1"
        out.update(extra)
        return out

    def get(self, path, **kw):
        return self.http.get(path, **kw)

    def post(self, path, body=None, headers=None):
        return self.http.post(path, json={} if body is None else body, headers=headers or self.headers())

    # lab shortcuts
    def lab_path(self, tail=""):
        return f"/api/labs/{self.lab}{tail}"

    def case(self, case_id, tail="/studio"):
        return self.lab_path(f"/vaccine-cases/{case_id}{tail}")

    def make_lab(self, name="Synthetic lab"):
        r = self.post("/api/labs", {"name": name})
        assert r.status_code == 200, r.text
        self.lab = r.json()["id"]
        return self.lab

    def invite(self, other, role="member"):
        r = self.post(self.lab_path("/invites"), {"role": role, "hours": 72})
        assert r.status_code == 200, r.text
        j = other.post("/api/invites/accept", {"invite": r.json()["invite"]})
        assert j.status_code == 200, j.text
        other.lab = self.lab
        return r.json()["invite"]

    def import_case(self, text, name="candidates.csv", **extra):
        return self.post(self.lab_path("/vaccine-cases/studio-import"),
                         dict({"files": [{"name": name, "text": text}], "synthetic": True}, **extra))


FIELDS = ("candidate_id,patient,specimen,gene_expressed,displayed,peptide_ifn_gamma,predicted_binding_nm,"
          "tumor_expression,tumor_expression_units,mhc_allele,binding_stability,frac_hydrophobic,agretopicity,"
          "foreignness")


def candidates_csv(n=20, patient="SYNTH-P01", specimen="SYNTH-S1", seed=1, prefix="SYNTHETIC-T"):
    """A synthetic candidate table. Values are drawn from a seeded generator; nothing here is real."""
    rng = random.Random(seed)
    rows = [FIELDS]
    for i in range(1, n + 1):
        call = lambda: rng.choice(["yes", "no", ""])
        rows.append(",".join(str(x) for x in (
            f"{prefix}{i:04d}", patient, specimen, call(), call(), call(), round(rng.uniform(20, 3000), 1),
            round(rng.uniform(0, 80), 1), "tpm", rng.choice(["HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:01"]),
            round(rng.uniform(0.2, 4), 2), round(rng.uniform(0.2, 0.7), 2), round(rng.uniform(0.05, 3), 2),
            round(rng.uniform(0, 0.5), 2))))
    return "\r\n".join(rows) + "\r\n"


def outcomes_csv(ids, states, patient="SYNTH-P01", specimen="SYNTH-S1", dataset="post_vaccination_readout",
                 assay="IFN-gamma ELISPOT", time_point="week 12 after first dose", source="Synthetic assay run A"):
    head = ("candidate_id,patient,specimen,result_state,value,qc_status,endpoint_dataset,assay,time_point,threshold,"
            "units,selection_method,source")
    value = {"tested_positive": "180", "tested_negative": "9"}
    rows = [head]
    for cid, state in zip(ids, states):
        qc = "fail" if state == "failed_qc" else "pass" if state.startswith("tested") else "not_reported"
        rows.append(f"{cid},{patient},{specimen},{state},{value.get(state, '')},{qc},{dataset},{assay},"
                    f"{time_point},50,sfu_per_1e6_cells,all_targets_tested,{source}")
    return "\r\n".join(rows) + "\r\n"
