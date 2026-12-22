"""Assemble the container build context from tracked files on an explicit allowlist.

    python hosted/deploy/build_context.py OUT_DIR [--extra-ca FILE] [--runtime DIR]

Only files that git tracks and that this list names are copied, so nothing untracked (licensed model
weights, downloaded study workbooks, a local data cache) and nothing off the list (pilot answer keys,
evaluation records, tests) can reach an image. The result carries a manifest with a SHA-256 per file.

One thing is not in git: the Python runtime the browser workspace runs on (vendor/pyodide/runtime). It is
copied only after every file matches the SHA-256 pinned in vendor/pyodide/pins.json.
"""
import argparse
import ast
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INCLUDE = [
    "src", "hosted", "LICENSE",
    # The same data files the desktop application ships: a synthetic sample, and the verified claim library.
    "experiments/display-recognition-1/examples", "experiments/vaccine-case-1/demo-model.json",
    "experiments/vaccine-case-1/evidence-index.json", "experiments/vaccine-case-1/plan.json",
    "experiments/evidence-library-2/library.json",
    # The browser workspace: the pins for its runtime and the script that fetches and checks it.
    "vendor/pyodide/pins.json", "vendor/pyodide/fetch.py",
]
ENTRY = ("qhl_studio", "studio_drafts", "studio_research", "vaccine_case", "vaccine_benchmark",
         "helios_display_recognition", "sample_map", "studio_bundle",       # what hosted/engine.py imports
         "studio_local", "studio_intake")       # the engine the browser workspace runs (studio_bundle.ENGINE)
EXCLUDE_PREFIX = ("hosted/tests/", "hosted/deploy/", "hosted/bench/")
# The synthetic spatial example the workspace opens (studio_bundle.EXAMPLE). It lives beside the tests
# that check it, so it is named file by file here: nothing else under tests/ is ever copied.
EXAMPLE_FOLDER = "tests/fixtures/spatial"
NEVER = {"studio_pilot", "workspace"}           # the pilot's marked statements; the local developer server
# Reviewer-coordination tools, imported lazily by benchmark integrity commands the service never runs.
NOT_SERVED = {"helios_review", "helios_review_pilot"}
SUFFIXES = (".py", ".js", ".html", ".css", ".woff2", ".json", ".sql", ".txt", ".csv", "")
RUNTIME = "vendor/pyodide/runtime"
# Data files only (code is chosen by import closure): names that mark a research record, key or private file.
FORBIDDEN = ("model.json", ".data-cache", "result", "reveal", "answer", "pilot", "outcome", "label", ".xlsx",
             ".xls", ".env", "weights", "holdout", "sealed")
ALLOWED_DATA = {"experiments/vaccine-case-1/demo-model.json"}   # a synthetic demonstrator, labelled as such


def engine_modules():
    """The engine modules the hosted service can reach: every import, including those inside functions."""
    src = ROOT / "src"
    seen, queue = set(), list(ENTRY)
    while queue:
        name = queue.pop()
        if name in seen or name in NOT_SERVED or not (src / (name + ".py")).exists():
            continue
        if name in NEVER:
            raise SystemExit(f"The hosted service must not depend on src/{name}.py")
        seen.add(name)
        tree = ast.parse((src / (name + ".py")).read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            # A module named in a string is an import too: importlib.import_module("x"), or X_MODULE = "x".
            named = []
            if isinstance(node, ast.Call) and getattr(node.func, "attr", getattr(node.func, "id", "")) in (
                    "import_module", "__import__") and node.args:
                named.append(node.args[0])
            if isinstance(node, ast.Assign) and any(getattr(t, "id", "").endswith("_MODULE") for t in node.targets):
                named.append(node.value)
            queue += [n.value.split(".")[0] for n in named if isinstance(n, ast.Constant) and isinstance(n.value, str)]
            if isinstance(node, ast.Import):
                queue += [alias.name.split(".")[0] for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
                queue.append(node.module.split(".")[0])
    return seen


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT).decode().strip()


def selected():
    if git("status", "--porcelain", "--", *INCLUDE):
        raise SystemExit("Commit the release files before building an image: the context is taken from git.")
    modules = engine_modules()
    out = []
    for name in git("ls-files", "--", *INCLUDE).splitlines():
        path = ROOT / name
        if name.startswith(EXCLUDE_PREFIX):
            continue
        if name.startswith("src/") and name.count("/") == 1:
            if path.suffix != ".py" or path.stem not in modules:
                continue                                    # engine code the hosted service never imports
        if path.is_symlink() or path.suffix not in SUFFIXES:
            raise SystemExit(f"Unexpected file type on the allowlist: {name}")
        is_data = path.suffix in (".json", ".csv", ".txt", "") and name != "LICENSE"
        if is_data and name not in ALLOWED_DATA and not name.startswith("hosted/"):
            low = name.lower()
            if any(word in low for word in FORBIDDEN):
                raise SystemExit(f"Refusing to ship {name}: it looks like a research record, key or private file.")
        out.append(name)
    return out


def runtime_files(folder):
    """The pinned runtime files in ``folder``, each checked against vendor/pyodide/pins.json."""
    pins = json.loads((ROOT / "vendor" / "pyodide" / "pins.json").read_text(encoding="utf-8"))["files"]
    out = {}
    for name, pin in pins.items():
        path = Path(folder) / name
        if not path.is_file():
            raise SystemExit(f"The browser runtime file {name} is missing from {folder}. "
                             "Run: python vendor/pyodide/fetch.py")
        body = path.read_bytes()
        if hashlib.sha256(body).hexdigest() != pin["sha256"]:
            raise SystemExit(f"Refusing to ship {name}: it does not match the SHA-256 in vendor/pyodide/pins.json.")
        out[name] = body
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out")
    p.add_argument("--extra-ca", help="a CA bundle the build must trust (a corporate proxy); not kept at runtime")
    p.add_argument("--runtime", default=str(ROOT / RUNTIME), help="the fetched browser runtime (vendor/pyodide/fetch.py)")
    a = p.parse_args(argv)
    out = Path(a.out)
    if out.exists() and any(out.iterdir()):
        raise SystemExit("The output directory must be empty.")
    (out / "app").mkdir(parents=True)
    names = selected()
    digests = {}
    for name in names:
        target = out / "app" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, target)
        digests[name] = hashlib.sha256(target.read_bytes()).hexdigest()
    sys.path.insert(0, str(ROOT / "src"))
    import studio_bundle                                   # the engine list the workspace is built from
    missing = [m for m in studio_bundle.ENGINE if f"src/{m}.py" not in digests]
    if missing:
        raise SystemExit("The workspace engine needs modules the context left out: " + ", ".join(missing))
    for example in studio_bundle.EXAMPLE:
        name = f"{EXAMPLE_FOLDER}/{example}"
        if "/" in example or git("ls-files", "--", name) != name or git("status", "--porcelain", "--", name):
            raise SystemExit(f"The synthetic example file {name} must be committed, unchanged, before an image is built.")
        if (ROOT / name).is_symlink():
            raise SystemExit(f"Unexpected file type on the allowlist: {name}")
        target = out / "app" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, target)
        digests[name] = hashlib.sha256(target.read_bytes()).hexdigest()
    for name, body in runtime_files(a.runtime).items():
        target = out / "app" / RUNTIME / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(body)
        digests[f"{RUNTIME}/{name}"] = hashlib.sha256(body).hexdigest()
    manifest = {"format": "helios-image-manifest/1", "source": git("rev-parse", "HEAD"), "files": digests}
    (out / "app" / "manifest.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    shutil.copyfile(Path(__file__).with_name("Dockerfile"), out / "Dockerfile")
    shutil.copyfile(ROOT / "hosted" / "requirements.txt", out / "requirements.txt")
    ca = out / "extra-ca.crt"
    ca.write_bytes(Path(a.extra_ca).read_bytes() if a.extra_ca else b"")
    # Prove the context is complete before anything is built from it: the engine imports, the sample case
    # opens and the claim library loads, using only the files that were copied.
    probe = ("import sys, tempfile; sys.path.insert(0, 'src'); "
             "import qhl_studio, studio_drafts, studio_research, vaccine_case, vaccine_benchmark, "
             "helios_display_recognition; "
             "assert studio_research.warm(), 'the claim library did not load'; "
             "case = vaccine_case.VaccineCaseStore(tempfile.mkdtemp()).open_synthetic_demo(); "
             "assert studio_drafts.load(case)['rows'], 'the sample case did not open'; "
             "import pathlib, sample_map, studio_bundle; "
             "built = studio_bundle.files(pathlib.Path('.'), pathlib.Path('vendor/pyodide/runtime'), 'probe'); "
             "assert studio_bundle.response(built, '/')[0] == 200, 'the workspace page did not build'; "
             "import zipfile, io; names = zipfile.ZipFile(io.BytesIO(built['engine.zip'])).namelist(); "
             "assert 'src/studio_local.py' in names and 'src/sample_map.py' in names, 'the workspace engine is incomplete'; "
             "example = zipfile.ZipFile(io.BytesIO(built['example.zip'])).namelist(); "
             "assert sorted(example) == sorted(studio_bundle.EXAMPLE), 'the synthetic spatial example is incomplete'; "
             "maps = sample_map.SampleMapStore(tempfile.mkdtemp()); "
             "one = maps.open_example(); two = maps.open_example_revision(); "
             "ids = [t['id'] for t in two['targets'][:3]]; "
             "assert maps.changes(two['map_id'], {'against': one['map_id'], 'ids': ids, 'modality': 1}), "
             "'What changed? did not run'")
    done = subprocess.run([sys.executable, "-I", "-B", "-c", "import sys; sys.path.insert(0, ''); " + probe],
                          cwd=out / "app", capture_output=True, text=True)
    if done.returncode:
        raise SystemExit("The build context is incomplete:\n" + done.stderr[-800:])
    print(json.dumps({"context": str(out), "files": len(names), "source": manifest["source"], "verified": True}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
