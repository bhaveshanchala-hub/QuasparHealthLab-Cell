"""The production launcher answers small responses without the 40 ms packet wait.

    python hosted/tests/test_serve.py

Starts the real server twice on a throwaway database: once the way uvicorn starts several workers by itself
(the fault, shown so the test proves it can see it) and once through hosted.serve (the fix).
"""
import os
import statistics
import subprocess
import sys
import time
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import httpx                       # noqa: E402
from hosted.tests import support   # noqa: E402


def start(stack, port, command):
    base = f"http://127.0.0.1:{port}"
    env = dict(os.environ, **stack.env)
    env.update({"HELIOS_ENV": "development", "HELIOS_BASE_URL": base, "HELIOS_OIDC_ISSUER": base + "/dev-idp",
                "HELIOS_WEB_HOST": "127.0.0.1", "HELIOS_WEB_PORT": str(port), "HELIOS_WEB_WORKERS": "2",
                "HELIOS_WEB_LOG_LEVEL": "warning", "NO_PROXY": "127.0.0.1,localhost"})
    server = subprocess.Popen(command, cwd=support.ROOT, env=env, stdout=subprocess.DEVNULL)
    client = httpx.Client(base_url=base, trust_env=False, timeout=5)
    for _ in range(120):
        if server.poll() is not None:
            raise AssertionError("the server exited while starting")
        try:
            if client.get("/readyz").status_code == 200:
                return server, client
        except httpx.HTTPError:
            time.sleep(0.25)
    server.kill()
    raise AssertionError("the server did not become ready")


def stop(server):
    server.terminate()
    try:
        server.wait(10)
    except subprocess.TimeoutExpired:
        server.kill()


def small_response_ms(client):
    """Median time for a 34-byte answer on one kept-alive connection."""
    times = []
    for _ in range(25):
        started = time.perf_counter()
        assert client.get("/healthz").status_code == 200
        times.append((time.perf_counter() - started) * 1000)
    return statistics.median(times)


class Launcher(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stack = support.Stack()

    @classmethod
    def tearDownClass(cls):
        cls.stack.close()

    def test_two_workers_answer_small_responses_without_the_packet_wait(self):
        plain = [sys.executable, "-m", "uvicorn", "hosted.asgi:app", "--host", "127.0.0.1", "--port", "8095",
                 "--workers", "2", "--no-access-log", "--log-level", "warning"]
        server, client = start(self.stack, 8095, plain)
        try:
            before = small_response_ms(client)
        finally:
            stop(server)
        server, client = start(self.stack, 8096, [sys.executable, "-m", "hosted.serve"])
        try:
            after = small_response_ms(client)
            self.assertNotIn("server", client.get("/healthz").headers)
        finally:
            stop(server)
        print(f"  small response, two workers: plain uvicorn {before:.1f} ms, hosted.serve {after:.1f} ms")
        # The wait being tested for is the ~40 ms delayed acknowledgement. The ceiling is well clear of it
        # rather than tight around the fast path, because a shared machine adds a few milliseconds of its
        # own: a run that waits for the acknowledgement lands near 40 ms and still fails this.
        self.assertLess(after, 25, "a small response still waits for the delayed acknowledgement")
        if before < 30:
            print("  note: plain uvicorn did not show the wait on this machine, so only the fix was checked")
        else:
            # The fault was visible in this run, so the fix has to be a clear improvement on it, not just
            # under the ceiling.
            self.assertLess(after, before / 2,
                            f"the wait showed on plain uvicorn ({before:.1f} ms) but hosted.serve did not "
                            f"halve it ({after:.1f} ms)")


if __name__ == "__main__":
    unittest.main(verbosity=2)
