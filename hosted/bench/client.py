"""A small HTTP client that behaves like one person's browser against a running Helios instance: its own
cookies, the CSRF token read from the page it was served, the same headers the page sends. Used by the
smoke check and the latency harness. Signing in works only where the development sign-in fixture is on,
which production refuses, so neither tool can act on a production instance."""
import json
import re

import httpx


class Live:
    def __init__(self, base, timeout=60.0, verify=True):
        self.base = base.rstrip("/")
        self.http = httpx.Client(base_url=self.base, follow_redirects=False, timeout=timeout, trust_env=False,
                                 verify=verify)
        self.csrf = None
        self.lab = None
        self.host = None

    def close(self):
        self.http.close()

    def sign_in(self, user):
        r = self.http.get("/auth/login")
        if r.status_code != 303 or "/dev-idp/" not in r.headers.get("location", ""):
            raise SystemExit("This instance has no development sign-in fixture; refusing to continue.")
        r = self.http.get(r.headers["location"] + "&user=" + user)
        assert r.status_code == 303, r.status_code
        r = self.http.get(r.headers["location"])
        assert r.status_code == 303, r.status_code
        return self.refresh()

    def refresh(self, query=""):
        page = self.http.get("/app" + query)
        assert page.status_code == 200, page.status_code
        self.host = json.loads(re.search(r"window\.HELIOS_HOST=(\{.*?\});</script>", page.text, re.S).group(1))
        self.csrf = self.host["headers"].get("X-Helios-CSRF")
        return self

    def headers(self):
        out = {"Origin": self.base}
        if self.csrf:
            out["X-Helios-CSRF"] = self.csrf
        else:
            out["X-QHL-Workspace"] = "1"
        return out

    def get(self, path):
        return self.http.get(path)

    def post(self, path, body=None):
        return self.http.post(path, json={} if body is None else body, headers=self.headers())

    def root(self):
        return f"/api/labs/{self.lab}" if self.lab else "/api/demo"

    def case(self, case_id, tail="/studio"):
        return f"{self.root()}/vaccine-cases/{case_id}{tail}"

    def make_lab(self, name):
        r = self.post("/api/labs", {"name": name})
        assert r.status_code == 200, r.text
        self.lab = r.json()["id"]
        return self.lab

    def import_case(self, text, name="candidates.csv"):
        return self.post(self.root() + "/vaccine-cases/studio-import",
                         {"files": [{"name": name, "text": text}], "synthetic": True})
