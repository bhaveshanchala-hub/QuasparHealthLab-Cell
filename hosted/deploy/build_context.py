"""Assemble the container build context from tracked files on an explicit allowlist.

    python hosted/deploy/build_context.py OUT_DIR [--extra-ca FILE]

Only files that git tracks and that this list names are copied, so nothing untracked (licensed model
weights, downloaded study workbooks, a local data cache) and nothing off the list (pilot answer keys,
evaluation records, tests) can reach an image. The result carries a manifest with a SHA-256 per file.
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
]
ENTRY = ("qhl_studio", "studio_drafts", "studio_research", "vaccine_case", "vaccine_benchmark",
         "helios_display_recognition")          # what hosted/engine.py imports
EXCLUDE_PREFIX = ("hosted/tests/", "hosted/deploy/", "hosted/bench/")
NEVER = {"studio_pilot", "workspace"}           # the pilot's marked statements; the local developer server
# Reviewer-coordination tools, imported lazily by benchmark integrity commands the service never runs.
NOT_SERVED = {"helios_review", "helios_review_pilot"}
SUFFIXES = (".py", ".js", ".html", ".css", ".woff2", ".json", ".sql", ".txt", ".csv", "")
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


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("out")
    p.add_argument("--extra-ca", help="a CA bundle the build must trust (a corporate proxy); not kept at runtime")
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
             "assert studio_drafts.load(case)['rows'], 'the sample case did not open'")
    done = subprocess.run([sys.executable, "-I", "-B", "-c", "import sys; sys.path.insert(0, ''); " + probe],
                          cwd=out / "app", capture_output=True, text=True)
    if done.returncode:
        raise SystemExit("The build context is incomplete:\n" + done.stderr[-800:])
    print(json.dumps({"context": str(out), "files": len(names), "source": manifest["source"], "verified": True}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
