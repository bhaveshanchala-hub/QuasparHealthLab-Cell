"""Build the website, serve it on this computer only, and run the browser check against it.

    python website/tests/run_browser.py [--shots DIR]

The server here answers a missing page with 404.html and status 404, as the deployed proxy does.
"""
import argparse
import functools
import http.server
import os
import subprocess
import sys
import tempfile
import threading
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


class Handler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def send_error(self, code, message=None, explain=None):
        page = Path(self.directory) / "404.html"
        if code != 404 or not page.is_file():
            return super().send_error(code, message, explain)
        body = page.read_bytes()
        self.send_response(404)
        self.send_header("Content-Type", "text/html; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--shots", help="a directory for screenshots")
    args = p.parse_args()
    out = Path(tempfile.mkdtemp(prefix="helios-site-")) / "site"
    subprocess.run([sys.executable, str(ROOT / "website" / "build.py"), "--out", str(out)], check=True,
                   stdout=subprocess.DEVNULL)
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Handler, directory=str(out)))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    command = ["node", str(ROOT / "website" / "tests" / "browser_site.cjs"), f"http://127.0.0.1:{server.server_port}"]
    if args.shots:
        Path(args.shots).mkdir(parents=True, exist_ok=True)
        command.append(args.shots)
    env = dict(os.environ, NO_PROXY="127.0.0.1,localhost", no_proxy="127.0.0.1,localhost")
    try:
        return subprocess.run(command, env=env).returncode
    finally:
        server.shutdown()


if __name__ == "__main__":
    sys.exit(main())
