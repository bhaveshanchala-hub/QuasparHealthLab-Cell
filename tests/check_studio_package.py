"""Build Helios-Studio.zip, install it into an empty folder and start it as a user would.

    python tests/check_studio_package.py [PORT_CHECK_TIMEOUT_SECONDS]

Run with the project's NumPy environment from a committed checkout. The check
  1. builds the ZIP and the standalone preview with pilot/build_studio.py,
  2. verifies every packaged file against the manifest and looks for anything private,
  3. extracts the ZIP to a new folder with its own empty home directory,
  4. starts it with the platform's own "Start Helios" script (first-run install included),
  5. confirms the application serves the Studio at /vaccine-cases, with its font and
     case API, the formal workflow under ?advanced=1, and nothing loaded from the network.
"""
import hashlib
import json
import os
import re
import signal
import socket
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PORT = 8787  # The packaged start scripts always use the default port.
BASE = f"http://127.0.0.1:{PORT}"
PRIVATE = (".data-cache", "evidence-library-2/model.json", ".npz", ".npy", ".pt", ".ckpt", ".xlsx", ".xls")
LOCAL = urllib.request.build_opener(urllib.request.ProxyHandler({}))  # never route loopback through a proxy


def get(path, headers=None):
    request = urllib.request.Request(BASE + path, headers=headers or {})
    with LOCAL.open(request, timeout=10) as response:
        return response.status, response.read(), response.headers


def check(condition, label):
    if not condition:
        raise AssertionError(label)
    print("  ok   " + label, flush=True)


def stop(process):
    if process.poll() is not None:
        return
    if os.name == "nt":
        subprocess.run(["taskkill", "/T", "/F", "/PID", str(process.pid)], capture_output=True)
    else:
        os.killpg(process.pid, signal.SIGTERM)
    try:
        process.wait(timeout=20)
    except subprocess.TimeoutExpired:
        process.kill()


def main():
    wait = int(sys.argv[1]) if len(sys.argv) > 1 else 600
    with socket.socket() as probe:
        check(probe.connect_ex(("127.0.0.1", PORT)) != 0, f"port {PORT} is free before the launch")

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as scratch:
        scratch = Path(scratch)
        out, install, home = scratch / "dist", scratch / "install", scratch / "home"
        home.mkdir()
        subprocess.run([sys.executable, "-I", str(ROOT / "pilot" / "build_studio.py"), str(out)], check=True)

        archive = out / "Helios-Studio.zip"
        with zipfile.ZipFile(archive) as z:
            names = z.namelist()
            check(all(n.startswith("Helios-Studio/") and ".." not in n for n in names), "every entry sits inside Helios-Studio/")
            check(not any(mark in n for n in names for mark in PRIVATE), "no private data, workbooks or model weights are packaged")
            z.extractall(install)
        app = install / "Helios-Studio"
        manifest = json.loads((app / "application" / "manifest.json").read_text(encoding="utf-8"))
        head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT).decode().strip()
        check(manifest["source"] == head, "manifest records the commit it was built from")
        check(manifest["python"] == "3.12" and manifest["numpy"] == "1.26.4", "manifest pins Python 3.12 and NumPy 1.26.4")
        packaged = {p.relative_to(app).as_posix() for p in app.rglob("*") if p.is_file()} - {"application/manifest.json"}
        check(packaged == set(manifest["sha256"]), "the extracted files are exactly the manifest's files")
        check(all(hashlib.sha256((app / name).read_bytes()).hexdigest() == digest
                  for name, digest in manifest["sha256"].items()), f"all {len(packaged)} files match their SHA-256")
        check(b"\r\n" in (app / "Start Helios.bat").read_bytes(), "the Windows start script uses Windows line endings")

        preview = (out / "Helios-Preview.html").read_text(encoding="utf-8")
        check('id="orb"' in preview and "Content-Security-Policy" in preview, "the standalone preview carries the Studio and a content policy")
        check(not re.search(r"""(?:src|href)=["']https?:|url\(\s*["']?https?:|fetch\(\s*["']https?:""", preview),
              "the standalone preview loads nothing from the network")

        env = dict(os.environ, HOME=str(home), USERPROFILE=str(home), HELIOS_NO_BROWSER="1")
        if os.name == "nt":
            command, extra = ["cmd", "/c", "Start Helios.bat"], {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP}
        else:
            command, extra = ["bash", "Start Helios.command"], {"start_new_session": True}
        log = (scratch / "launch.log").open("w+", encoding="utf-8", errors="replace")
        print("Starting the extracted package (the first run installs NumPy)...", flush=True)
        process = subprocess.Popen(command, cwd=app, env=env, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, **extra)
        try:
            deadline, page = time.time() + wait, None
            while time.time() < deadline and page is None:
                if process.poll() is not None:
                    break
                try:
                    status, body, headers = get("/vaccine-cases")
                    page = body.decode("utf-8") if status == 200 else None
                except (urllib.error.URLError, OSError):
                    time.sleep(1)
            if page is None:
                log.seek(0)
                raise AssertionError("The packaged application did not start:\n" + log.read())
            check("<title>Helios Studio</title>" in page, "the application opens on the Studio")
            check('id="orb"' in page and 'id="drop"' in page and 'id="cases"' in page, "sphere, upload composer and case history are on the page")
            check("__STUDIO_JS__" not in page and "__STUDIO_CSS__" not in page and "__NONCE__" not in page, "script and styles are inlined")
            policy = headers.get("Content-Security-Policy", "")
            check("default-src 'none'" in policy and "connect-src 'self'" in policy, "a strict content security policy is sent")
            check(not re.search(r"""(?:src|href)=["']https?:|url\(\s*["']?https?:|fetch\(\s*["']https?:""", page), "the page loads nothing from the network")
            status, font, headers = get("/studio/dm-sans.woff2")
            check(status == 200 and font[:4] == b"wOF2", "the bundled font is served locally")
            status, body, _ = get("/api/vaccine-cases?studio=1", {"X-QHL-Workspace": "1"})
            check(status == 200 and json.loads(body) == {"cases": []}, "the case history starts empty")
            status, body, _ = get("/vaccine-cases?advanced=1")
            check(status == 200 and b"Tumour-vaccine cases" in body and b"back-studio" in body, "Advanced tools serves the formal workflow")
            check((home / "Helios" / "Studio").is_dir() and not (home / "qhl-pilot").exists(),
                  "cases are kept in Helios/Studio under the home folder")
            check((app / "application" / ".venv").is_dir(), "the package created its own environment")
        finally:
            stop(process)
            log.close()
    print("PASS Helios Studio package: build, manifest, clean install and launch.")


if __name__ == "__main__":
    main()
