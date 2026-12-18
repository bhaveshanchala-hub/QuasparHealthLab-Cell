"""Run the browser test against the real application on a throwaway database.

    python hosted/tests/run_browser.py [--port 8097] [--keep-running]

It creates an empty PostgreSQL database, applies the migrations, starts the ASGI server on the loopback
address with the development sign-in fixture, runs hosted/tests/browser_hosted.cjs in Chromium and drops
the database. Needs the same environment as the other hosted tests, plus Node with Playwright.
"""
import argparse
import os
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from hosted.tests import support   # noqa: E402


def serve(stack, port, workers=1):
    base = f"http://127.0.0.1:{port}"
    env = dict(os.environ, **stack.env)
    env.update({"HELIOS_ENV": "development", "HELIOS_BASE_URL": base, "HELIOS_OIDC_ISSUER": base + "/dev-idp",
                "HELIOS_GATE_CONTRIBUTIONS": "synthetic", "HELIOS_CONTACT_EMAIL": "operator@example.org",
                "HELIOS_OPERATOR_NAME": "Test instance", "NO_PROXY": "127.0.0.1,localhost"})
    env.update({"HELIOS_WEB_HOST": "127.0.0.1", "HELIOS_WEB_PORT": str(port), "HELIOS_WEB_WORKERS": str(workers),
                "HELIOS_WEB_LOG_LEVEL": "warning"})
    server = subprocess.Popen([sys.executable, "-m", "hosted.serve"], cwd=support.ROOT, env=env,
                              stdout=subprocess.DEVNULL)
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    for _ in range(120):
        if server.poll() is not None:
            raise SystemExit("The server exited while starting.")
        try:
            if opener.open(base + "/readyz", timeout=2).status == 200:
                return server, base
        except Exception:
            time.sleep(0.25)
    server.kill()
    raise SystemExit("The server did not become ready.")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--port", type=int, default=8097)
    p.add_argument("--node", default="node")
    a = p.parse_args()
    stack = support.Stack()
    server = None
    try:
        server, base = serve(stack, a.port)
        env = dict(os.environ, NO_PROXY="127.0.0.1,localhost")
        code = subprocess.call([a.node, str(Path(__file__).with_name("browser_hosted.cjs")), base], env=env)
    finally:
        if server:
            server.terminate()
            try:
                server.wait(10)
            except subprocess.TimeoutExpired:
                server.kill()
        stack.close()
    return code


if __name__ == "__main__":
    sys.exit(main())
