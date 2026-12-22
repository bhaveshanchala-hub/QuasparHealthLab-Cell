"""Build the static files of the browser workspace.

The workspace is a set of plain files: the Studio page, its scripts, the Python runtime (Pyodide and
NumPy, fetched and checked by ``vendor/pyodide/fetch.py``) and the Helios engine as one archive of the
same source files the desktop product runs. Nothing is compiled or rewritten, so the engine in the
browser is the engine in ``src/``. Any server that can send files with the headers in ``HEADERS`` can
host the result; it receives no research data because the page never sends any.

    python src/studio_bundle.py --runtime vendor/pyodide/runtime --out build/workspace
"""
import argparse
import gzip
import hashlib
import io
import json
import zipfile
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ENGINE = ("candidate_handoff candidate_review candidate_validation "
          "helios_biology helios_context helios_display_recognition "
          "helios_evidence helios_evidence2 "
          "helios_evidence2_integrity processed_intake qhl_studio sahin2026_retro sample_map "
          "spatial_case spatial_review spatial_volume studio_drafts "
          "studio_intake studio_local studio_research vaccine_benchmark vaccine_case "
          "vaccine_feasibility").split()
ENGINE_DATA = ("experiments/evidence-library-2/library.json",)
# The synthetic spatial example, shipped so the 3D view can be tried without opening research records.
EXAMPLE = ("SYNTH-volume.nii.gz", "SYNTH-mask.nii.gz", "locations.csv", "evidence.csv", "case.json")
RUNTIME = ("pyodide.js", "pyodide.asm.js", "pyodide.asm.wasm", "python_stdlib.zip", "pyodide-lock.json",
           "numpy-2.0.2-cp312-cp312-pyodide_2024_0_wasm32.whl")
# The licence of each part of that runtime, fetched and checked with it (vendor/pyodide/pins.json).
LICENCES = (("Pyodide", "pyodide", "LICENSE-pyodide.txt"), ("CPython", "cpython", "LICENSE-cpython.txt"),
            ("NumPy", "numpy", "LICENSE-numpy.txt"))
FORMAT = "helios-workspace-bundle/1"

# The page may load its own files and nothing else. After the engine has loaded, the page adds
# ``connect-src 'none'`` itself, and the engine worker is created under that stricter policy.
PAGE_CSP = ("default-src 'none'; script-src 'self' 'wasm-unsafe-eval'; style-src 'self'; "
            "style-src-attr 'unsafe-inline'; img-src data: blob:; font-src 'self'; connect-src 'self'; "
            "worker-src blob:; child-src blob:; frame-src 'self'; frame-ancestors 'none'; base-uri 'none'; "
            "form-action 'none'")
FRAME_CSP = ("default-src 'none'; script-src 'self'; style-src 'self'; style-src-attr 'unsafe-inline'; "
             "img-src data: blob:; font-src 'self'; connect-src 'none'; frame-ancestors 'self'; "
             "base-uri 'none'; form-action 'none'")
HEADERS = OrderedDict([("index.html", PAGE_CSP), ("sample-map.html", FRAME_CSP)])
LOCK = "<meta http-equiv=\"Content-Security-Policy\" content=\"connect-src 'none'\">"


def engine_archive(root=ROOT):
    """The engine as a zip with fixed dates, so the same commit always yields the same bytes."""
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for rel in [f"src/{name}.py" for name in sorted(ENGINE)] + list(ENGINE_DATA):
            info = zipfile.ZipInfo(rel, date_time=(2020, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            archive.writestr(info, (Path(root) / rel).read_bytes())
    return buffer.getvalue()


def example_archive(root=ROOT):
    """The synthetic spatial example as a zip with fixed dates, unpacked by the worker at /example."""
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for name in EXAMPLE:
            info = zipfile.ZipInfo(name, date_time=(2020, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            archive.writestr(info, (Path(root) / "tests" / "fixtures" / "spatial" / name).read_bytes())
    return buffer.getvalue()


def _page(root, version):
    studio = Path(root) / "src" / "studio"
    html = (studio / "index.html").read_text(encoding="utf-8")
    html = html.replace("<style>__STUDIO_CSS__</style>", '<link rel="stylesheet" href="/workspace/studio.css">')
    html = html.replace('<script nonce="__NONCE__">__STUDIO_JS__</script>',
                        '<script src="/workspace/workspace.js"></script>\n<script src="/workspace/studio.js"></script>\n'
                        '<script src="/workspace/spatial.js"></script>\n<script src="/workspace/ready.js"></script>')
    if "__" in html.replace("__proto__", ""):
        raise SystemExit("The Studio page has a placeholder the workspace build does not fill.")
    return html.replace("<title>Helios Studio</title>",
                        f'<title>Helios Studio</title>\n<meta name="helios-build" content="{version}">')


def _map_page(root):
    studio = Path(root) / "src" / "studio"
    html = (studio / "sample-map.html").read_text(encoding="utf-8")
    html = html.replace("<style>__SAMPLE_MAP_CSS__</style>", '<link rel="stylesheet" href="/workspace/sample-map.css">')
    html = html.replace('<script nonce="__NONCE__">__SAMPLE_MAP_JS__</script>',
                        '<script src="/workspace/sample-map-host.js"></script>\n<script src="/workspace/sample-map.js"></script>')
    if "__SAMPLE_MAP_" in html or "__NONCE__" in html:
        raise SystemExit("The Sample Map page has a placeholder the workspace build does not fill.")
    return html


def files(root=ROOT, runtime=None, version="development"):
    """{name: bytes} for the whole workspace. ``runtime`` is the folder ``fetch.py`` filled."""
    root, studio = Path(root), Path(root) / "src" / "studio"
    out = OrderedDict()
    out["index.html"] = _page(root, version).encode()
    out["sample-map.html"] = _map_page(root).encode()
    font = lambda css: css.replace("/studio/dm-sans.woff2", "/workspace/dm-sans.woff2")
    out["studio.css"] = font((studio / "style.css").read_text(encoding="utf-8") + "\n"
                             + (studio / "local" / "workspace.css").read_text(encoding="utf-8") + "\n"
                             + (studio / "local" / "spatial.css").read_text(encoding="utf-8")).encode()
    out["dm-sans.woff2"] = (studio / "dm-sans.woff2").read_bytes()
    out["studio.js"] = (studio / "studio.js").read_bytes()
    out["workspace.js"] = (studio / "local" / "workspace.js").read_bytes()
    out["spatial.js"] = (studio / "local" / "spatial.js").read_bytes()
    out["ready.js"] = b"'use strict';\nwindow.HELIOS_HOST.ready();\n"
    out["sample-map.css"] = font((studio / "sample-map.css").read_text(encoding="utf-8")).encode()
    out["sample-map.js"] = (studio / "sample-map.js").read_bytes()
    out["sample-map-host.js"] = (studio / "local" / "sample-map-host.js").read_bytes()
    out["kernel.worker.js"] = (studio / "local" / "kernel.worker.js").read_bytes()
    out["engine.zip"] = engine_archive(root)
    # The synthetic example for the spatial review, offered separately from a researcher's own files and
    # labelled as made up wherever it appears. These are the kit's own fixture files, shipped from the one
    # copy in the repository so the example in the product and the example the tests check are the same
    # bytes. The expected-answer files are deliberately not among them: they are test answers, and an
    # importer must never be able to read one.
    #
    # It travels as an archive the worker unpacks beside the engine, not as files the page fetches,
    # because the page has told the browser to refuse every connection by the time anyone opens this view.
    out["example.zip"] = example_archive(root)
    if runtime is not None:
        for name in RUNTIME:
            path = Path(runtime) / name
            if not path.is_file():
                raise SystemExit(f"The Python runtime file {name} is missing from {runtime}. "
                                 f"Run: python vendor/pyodide/fetch.py")
            out[name] = path.read_bytes()
        out["THIRD-PARTY-NOTICES.txt"] = notices(root, runtime).encode()
    manifest = OrderedDict([
        ("format", FORMAT), ("version", version),
        ("engine", OrderedDict([("modules", sorted(ENGINE)), ("data", list(ENGINE_DATA))])),
        ("worker", ["pyodide.js", "pyodide.asm.js", "kernel.worker.js"]),
        ("memory", ["pyodide.asm.wasm", "python_stdlib.zip", "pyodide-lock.json", RUNTIME[5], "engine.zip",
                    "example.zip"]),
        ("files", OrderedDict((name, OrderedDict([("bytes", len(body)),
                                                    ("sha256", hashlib.sha256(body).hexdigest())]))
                              for name, body in out.items())),
    ])
    out["manifest.json"] = json.dumps(manifest, indent=1).encode()
    return out


def notices(root, runtime):
    """What the workspace is built on, and the licence text of each part, in one file served with it."""
    pins = json.loads((Path(root) / "vendor" / "pyodide" / "pins.json").read_text(encoding="utf-8"))
    version = {"pyodide": pins["pyodide"], "cpython": pins["python"], "numpy": pins["numpy"]}
    lines = ["THIRD-PARTY NOTICES: HELIOS STUDIO BROWSER WORKSPACE", "",
             "The workspace runs the Helios engine in your browser on the software below. Each part is",
             "distributed unmodified, as its project published it, under its own licence.", ""]
    for title, key, _ in LICENCES:
        lines.append(f"  {title} {version[key]}  ({pins['licenses'][key]})  source: {pins['sources'][key]}")
    lines += ["  DM Sans, the interface font  (SIL Open Font License 1.1)", "",
              "Helios itself is distributed under the licence in the LICENSE file of its source.", ""]
    for title, key, name in LICENCES:
        path = Path(runtime) / name
        if not path.is_file():
            raise SystemExit(f"The licence file {name} is missing from {runtime}. Run: python vendor/pyodide/fetch.py")
        lines += ["=" * 78, f"{title} {version[key]}", "=" * 78, "", path.read_text(encoding="utf-8").rstrip(), ""]
    font = (Path(root) / "src" / "studio" / "OFL.txt").read_text(encoding="utf-8").rstrip()
    lines += ["=" * 78, "DM Sans", "=" * 78, "", font, ""]
    return "\n".join(lines) + "\n"


def build(out, runtime, root=ROOT, version="development"):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    built = files(root, runtime, version)
    for name, body in built.items():
        (out / name).write_bytes(body)
    return built


TYPES = {"html": "text/html; charset=utf-8", "js": "text/javascript; charset=utf-8", "css": "text/css; charset=utf-8",
         "json": "application/json", "wasm": "application/wasm", "zip": "application/zip", "whl": "application/zip", "woff2": "font/woff2",
         "txt": "text/plain; charset=utf-8"}


# Which kinds of file a server gains anything by compressing. A zip, a wheel and a web font carry their
# own compression, and squeezing them again costs processor time on both ends to save a fraction of a
# percent. The page's own files and the WebAssembly runtime compress to roughly a third.
COMPRESSIBLE = ("html", "js", "css", "json", "wasm", "txt")


def prepare(built):
    """What a server can work out once instead of on every request: an entity tag for each file, and a
    compressed copy of the files that gain from one.

    A tag is the checksum the manifest already publishes, so a browser that returns it is asking about
    exactly the bytes it holds. Compression is transparent: the browser undoes it before the page sees
    the body, so the checksum the page verifies is still the checksum of the file as it was built."""
    tags, squeezed = {}, {}
    for name, body in built.items():
        tags[name] = '"%s"' % hashlib.sha256(body).hexdigest()[:32]
        if name.rsplit(".", 1)[-1] in COMPRESSIBLE and len(body) > 1024:
            small = gzip.compress(body, 6, mtime=0)
            if len(small) < len(body) * 0.9:
                squeezed[name] = small
    return {"etag": tags, "gzip": squeezed}


def response(built, path, query="", accept="", match="", ready=None):
    """(status, headers, body) for one GET. The whole server side of the workspace is this function.

    ``ready`` is what ``prepare`` returned, when the caller keeps it. Without it the answer is the same
    file with the same headers, only without a tag, a compressed body or a 304."""
    name = "index.html" if path in ("/", "/index.html") else path[len("/workspace/"):] if path.startswith("/workspace/") else None
    if name not in built or (name == "index.html" and path.startswith("/workspace/")):
        return 404, {"Content-Type": "text/plain; charset=utf-8"}, b"Not found"
    fresh = "no-cache" if name.endswith((".html", ".json")) and name != "pyodide-lock.json" else "public, max-age=3600"
    tag = (ready or {}).get("etag", {}).get(name, "")
    # A request that names the checksum it wants can be cached for good: a different build is a
    # different checksum, so it is a different address and nothing stale can be served from it.
    if tag and query.startswith("v=") and len(query) > 3 and query[2:] in tag:
        fresh = "public, max-age=31536000, immutable"
    headers = {"Content-Type": TYPES.get(name.rsplit(".", 1)[-1], "application/octet-stream"),
               "X-Content-Type-Options": "nosniff", "Referrer-Policy": "no-referrer",
               "Cross-Origin-Resource-Policy": "same-origin", "Cache-Control": fresh}
    if name in HEADERS:
        headers["Content-Security-Policy"] = HEADERS[name]
        headers["Permissions-Policy"] = "camera=(), microphone=(), geolocation=(), interest-cohort=()"
    body = built[name]
    small = (ready or {}).get("gzip", {}).get(name)
    if small is not None:
        headers["Vary"] = "Accept-Encoding"
        if "gzip" in accept:
            headers["Content-Encoding"], body = "gzip", small
    if tag:
        headers["ETag"] = tag
        if any(part.strip() in (tag, "*") for part in match.split(",")):
            return 304, headers, b""         # the browser already holds these exact bytes
    return 200, headers, body


def serve(built, port, log=None):
    """A preview on this computer only. Production serves the same files through the hosted application."""
    from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

    ready = prepare(built)

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            path, _, query = self.path.partition("?")
            status, headers, body = response(built, path, query,
                                             self.headers.get("Accept-Encoding") or "",
                                             self.headers.get("If-None-Match") or "", ready)
            self.send_response(status)
            for key, value in headers.items():
                self.send_header(key, value)
            if status != 304:                      # a 304 carries no body and states no length
                self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_POST(self):
            # Nothing is accepted. A request body is counted, never read into a log.
            length = int(self.headers.get("Content-Length") or 0)
            self.rfile.read(length)
            if log is not None:
                log.append(("POST", self.path, length))
            self.send_response(405)
            self.send_header("Content-Length", "0")
            self.end_headers()

        def log_message(self, fmt, *args):
            if log is not None:
                log.append((self.command, self.path, 0))

    server = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    return server


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--runtime", default=str(ROOT / "vendor" / "pyodide" / "runtime"))
    parser.add_argument("--out")
    parser.add_argument("--serve", type=int, metavar="PORT", help="preview on 127.0.0.1 instead of writing files")
    parser.add_argument("--version", default="development")
    args = parser.parse_args()
    if args.serve:
        made = files(ROOT, args.runtime, args.version)
        server = serve(made, args.serve)       # the address is printed once the port is answering
        print(f"Helios workspace preview: http://127.0.0.1:{args.serve}/", flush=True)
        server.serve_forever()
    if not args.out:
        parser.error("give --out FOLDER or --serve PORT")
    made = build(args.out, args.runtime, version=args.version)
    print(f"{len(made)} files, {sum(len(b) for b in made.values()) / 1e6:.1f} MB in {args.out}")
