"""Build the standalone deployment package: everything an operator needs on a machine without this repository.

    python3 hosted/deploy/make_package.py --out /tmp/Helios-Hosted-Deploy.zip
    python3 hosted/deploy/make_package.py --out /tmp/pkg.zip --site-domain helioslab.bio --contact hello@helioslab.bio
    python3 hosted/deploy/make_package.py --app-only --out /tmp/Helios-Studio-App-Deploy.zip

The third form is the application alone, for one name such as app.example.org: no website files, no
four-name configuration, nothing that needs this repository or the website's builder. Inside it:

    README.md               the exact commands: build, settings, start, check, roll back
    OPERATIONS.md           the operator's guide (hosted/deploy/README.md)
    compose.yml, Caddyfile, new_env.py, production.env.example
    image-context/          docker build -t helios-hosted:TAG image-context (holds the browser runtime too)
    check/                  the public check (python -m hosted.deploy.smoke --public), Python 3.12 and httpx
    rehearse.sh             a rehearsal of all of it on one machine, from the unpacked files only
    THIRD-PARTY-NOTICES.txt the licences of the browser runtime shipped in the image
    VERSION, MANIFEST.json, SHA256SUMS

Built from committed files only, like the image. Inside the full package:

    README.md               where to start
    OPERATIONS.md           the operator's guide (hosted/deploy/README.md)
    compose*.yml, Caddyfile, Caddyfile.sites, new_env.py, *.env.example
    image-context/          docker build -t helios-hosted:TAG image-context
    site/                   the website, already built for the names given here
    website-source/         the website's sources and its builder, to rebuild with other names or a contact
    check/                  the public check (python -m hosted.deploy.smoke), needs Python 3.12 and httpx
    docs/                   release decision, measurements, data-use and rights records, independence plans
    MANIFEST.json           the source commit and a SHA-256 for every file

Nothing is deployed, bought or contacted by building or unpacking it. It refuses to overwrite a file.
"""
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
NAME = "Helios-Hosted-Deploy"
DEPLOY = ("compose.yml", "compose.sites.yml", "compose.dev.yml", "Caddyfile", "Caddyfile.sites", "new_env.py",
          "production.env.example", "dev.env.example")
WEBSITE_INPUTS = ("src/studio/studio.js", "src/studio/dm-sans.woff2", "src/studio/OFL.txt",
                  "hosted/web/template.csv", "hosted/web/sample-candidates.csv")
CHECK = ("hosted/__init__.py", "hosted/synthetic.py", "hosted/bench/__init__.py", "hosted/bench/client.py",
         "hosted/deploy/__init__.py", "hosted/deploy/smoke.py")
APP_NAME = "Helios-Studio-App-Deploy"
APP_DEPLOY = ("compose.yml", "Caddyfile", "new_env.py", "production.env.example")
# Names that would mean the website, the four-name layout or a private record had been swept in.
APP_NEVER = ("website", "site/", "sites", "lovable", "qa/", "pilot", "answer", "fictional-review", "docs/")

APP_README = """# Helios Studio: application-only deployment package

Version `{version}`, built from commit `{commit}`. Nothing in it has been deployed anywhere, and unpacking
it contacts nothing. It holds the Studio application alone, for one name of your own such as
`app.example.org`. There is no website in it and it changes no other name.

What it serves:

| Address | What it is |
|---|---|
| `/` | The research workspace. A researcher's coded files are read by the engine in their own browser. The server hands over the page files and has no address that accepts a record. |
| `/demo` | The sample tour: fictional data only, one temporary sandbox per visitor, cleared on request and after {idle} minutes without use. |
| `/healthz`, `/readyz` | Liveness, and readiness (database, evidence library, workspace build). |

Server-side real-data intake, research storage, contributions, model promotion and sign-in are off in the
settings this package generates, and the application refuses to start if they are switched on without
their recorded reviews.

## Before you start

One Linux machine with Docker and the compose plugin (4 vCPU, 8 GB memory, 80 GB disk is the tested
proposal), ports 80 and 443 reachable, and one DNS record for the application's name pointing at it. Set
the name, operator and contact once in this shell; they are public facts, not secrets:

```bash
export APP_HOST=app.example.org OPERATOR="Example Lab" CONTACT=studio@example.org IMAGE=helios-hosted:{commit}
```

## Deploy

Check the files, build the image from the files here, write the settings (the secrets are generated on
this machine and never leave it), check them, start, and check from another computer:

```bash
sha256sum -c SHA256SUMS
```

```bash
docker build -t "$IMAGE" image-context
```

```bash
python3 new_env.py --domain "$APP_HOST" --operator "$OPERATOR" --contact "$CONTACT" --image "$IMAGE" --out production.env && chmod 600 production.env
```

```bash
docker compose --env-file production.env -f compose.yml --profile ops run --rm ops python -m hosted.cli check-config
```

```bash
docker compose --env-file production.env -f compose.yml --profile edge up -d --wait
```

```bash
cd check && python -m hosted.deploy.smoke --public "https://$APP_HOST"
```

The last command needs Python 3.12 with `httpx`. It exits 0 only when every step held: HTTPS and the
redirect from plain HTTP, the security headers, the four gates, the workspace files against their
manifest, both new views in the build, no address that accepts a record, and the tour with its intake
restrictions, per-visitor isolation and reset. Until it has passed against the public name, the address
is not verified and should not be given out.

## Roll back

This version adds no database migration, so going back is an image change. Keep the previous image on
the machine, name it, and start the application and worker on it; the database, its volume and
`production.env` are untouched:

```bash
sed -i "s|^HELIOS_IMAGE=.*|HELIOS_IMAGE=helios-hosted:PREVIOUS|" production.env && docker compose --env-file production.env -f compose.yml --profile edge up -d --wait app worker
```

To take the application off the internet at once while keeping its data, stop the proxy:

```bash
docker compose --env-file production.env -f compose.yml --profile edge stop edge
```

`OPERATIONS.md` has the rest: monitoring, limits, backup and restore, migrations and operator commands.

## Rehearse first

`rehearse.sh` does all of the above on one machine with the name `localhost` and a private certificate,
then stops, restarts, rolls back to the same image, removes everything and reports. It proves the files
here are complete. It is not evidence that a public address works.

```bash
sh rehearse.sh
```

## What is in the image

`image-context/` is an allowlist of committed files with a SHA-256 for each, plus the browser runtime
(Pyodide {pyodide}, CPython {python}, NumPy {numpy}) checked against its pinned digests. The licences of
that runtime are in `THIRD-PARTY-NOTICES.txt` and are served at `/workspace/THIRD-PARTY-NOTICES.txt`;
the notices of the server's Python packages are written into the image when it is built
(`/app/THIRD-PARTY-NOTICES.txt`). There are no credentials, no research records, no evaluation data and
no model weights other than the labelled synthetic demonstrator.

For research use only. Not a medical device.
"""

README = """# Helios Lab: standalone deployment package

Built from commit `{commit}`. Nothing in it has been deployed anywhere, and unpacking it contacts nothing.
It opens the public synthetic demonstration only: no sign-in, no real data, no contributions.

Start with `docs/independence/DOMAIN-SETUP.md`. It gives the DNS records and every command for
`{site}` and its `app.`, `api.` and `docs.` names. With this package, step 5 of that guide
needs no Git checkout:

```bash
docker build -t helios-hosted:{commit} image-context
```

```bash
python3 new_env.py --site-domain {site} --operator "Helios Lab" --contact YOUR-CONTACT-ADDRESS --image helios-hosted:{commit} --out production.env && chmod 600 production.env
```

The website in `site/` is already built for `https://{site}`, `https://app.{site}` and
`https://docs.{site}`{contact_note}. To build it again, for other names or with a contact address:

```bash
python3 website-source/website/build.py --out site.new --site-url https://{site} --app-url https://app.{site} --docs-url https://docs.{site} --contact YOUR-CONTACT-ADDRESS --operator "Helios Lab"
```

Then start and check (the check needs Python 3.12 with `httpx`, on another computer):

```bash
docker compose --env-file production.env -f compose.yml -f compose.sites.yml --profile edge up -d --wait
```

```bash
cd check && python -m hosted.deploy.smoke --sites {site}
```

| Here | What it is |
|---|---|
| `OPERATIONS.md` | Running the service: gates, monitoring, limits, migrations, backup and restore, operator commands |
| `compose.yml`, `Caddyfile` | One name: the Studio alone |
| `compose.sites.yml`, `Caddyfile.sites` | Four names: website, Studio, status address, documentation |
| `image-context/` | The image's build context: an allowlist of files, with its own manifest |
| `site/`, `website-source/` | The website, built and as sources |
| `check/` | The check to run against the public address before announcing it |
| `docs/` | Release decision and launch blockers (`docs/beta/RELEASE.md`), measurements, rights and data-use records, and the independence plans (`docs/independence/`) |
| `MANIFEST.json` | Source commit and SHA-256 of every file here |

For research use only. Not a medical device.
"""


def git(*args):
    done = subprocess.run(("git", "-C", str(ROOT)) + args, capture_output=True, text=True)
    if done.returncode != 0:
        raise SystemExit(done.stderr.strip() or "git failed")
    return done.stdout


def committed(prefix):
    names = [name for name in git("ls-files", "-z", "--", prefix).split("\0") if name]
    dirty = git("status", "--porcelain", "--", prefix).strip()
    if dirty:
        raise SystemExit(f"Commit the changes under {prefix} before packaging:\n{dirty}")
    return names


def copy(names, target, strip=""):
    for name in names:
        out = target / (name[len(strip):] if strip and name.startswith(strip) else name)
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, out)


def run(*args, cwd=None):
    done = subprocess.run(args, cwd=cwd, capture_output=True, text=True)
    if done.returncode != 0:
        raise SystemExit(f"{' '.join(map(str, args))}\n{done.stdout}{done.stderr}")
    return done.stdout


def build(top, site, contact, operator):
    commit = git("rev-parse", "--short=12", "HEAD").strip()
    for prefix in ("hosted", "website", "src/studio", "docs/beta", "docs/independence"):
        committed(prefix)
    copy([f"hosted/deploy/{name}" for name in DEPLOY], top, "hosted/deploy/")
    shutil.copyfile(HERE / "README.md", top / "OPERATIONS.md")
    run(sys.executable, str(HERE / "build_context.py"), str(top / "image-context"))
    copy(committed("website"), top / "website-source")
    copy(WEBSITE_INPUTS, top / "website-source")
    copy(CHECK, top / "check")
    copy(committed("docs/beta") + committed("docs/independence"), top)
    # The website is built by the packaged builder from the packaged sources, so the package is known
    # to be able to rebuild what it ships.
    names = ["--site-url", f"https://{site}", "--app-url", f"https://app.{site}", "--docs-url", f"https://docs.{site}",
             "--operator", operator] + (["--contact", contact] if contact else [])
    builder = top / "website-source" / "website" / "build.py"
    run(sys.executable, "-I", str(builder), "--out", str(top / "site"), *names)
    for cached in top.rglob("__pycache__"):
        shutil.rmtree(cached)
    note = f", with the contact address `{contact}`" if contact else ", with no contact address yet (the Contact page says one will be published)"
    (top / "README.md").write_text(README.format(commit=commit, site=site, contact_note=note), encoding="utf-8")
    files = {str(path.relative_to(top)).replace("\\", "/"): hashlib.sha256(path.read_bytes()).hexdigest()
             for path in sorted(top.rglob("*")) if path.is_file()}
    manifest = {"format": "helios-deploy-package/1", "source": git("rev-parse", "HEAD").strip(),
                "site": {"website": f"https://{site}", "studio": f"https://app.{site}",
                         "status": f"https://api.{site}", "documentation": f"https://docs.{site}",
                         "contact": contact or None, "operator": operator},
                "deployed": False, "files": files}
    (top / "MANIFEST.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    return manifest


def build_app(top):
    """The application alone: the image context, the single-name configuration, the check and the notices."""
    commit = git("rev-parse", "--short=12", "HEAD").strip()
    for prefix in ("hosted", "src", "vendor"):
        committed(prefix)
    copy([f"hosted/deploy/{name}" for name in APP_DEPLOY], top, "hosted/deploy/")
    shutil.copyfile(HERE / "README.md", top / "OPERATIONS.md")
    shutil.copyfile(HERE / "rehearse-package.sh", top / "rehearse.sh")
    run(sys.executable, str(HERE / "build_context.py"), str(top / "image-context"))
    copy(CHECK, top / "check")
    for cached in top.rglob("__pycache__"):
        shutil.rmtree(cached)
    sys.path.insert(0, str(ROOT / "src"))
    import studio_bundle
    runtime = top / "image-context" / "app" / "vendor" / "pyodide" / "runtime"
    (top / "THIRD-PARTY-NOTICES.txt").write_text(studio_bundle.notices(ROOT, runtime), encoding="utf-8")
    pins = json.loads((ROOT / "vendor" / "pyodide" / "pins.json").read_text(encoding="utf-8"))
    namespace = {}
    exec((ROOT / "hosted" / "__init__.py").read_text(encoding="utf-8"), namespace)      # VERSION only
    version = namespace.get("VERSION", "unversioned")
    idle = 60                                              # HELIOS_DEMO_TTL_MINUTES as new_env.py leaves it
    (top / "VERSION").write_text(f"{version}\n{git('rev-parse', 'HEAD').strip()}\n", encoding="utf-8")
    (top / "README.md").write_text(APP_README.format(commit=commit, version=version, idle=idle, pyodide=pins["pyodide"],
                                                     python=pins["python"], numpy=pins["numpy"]), encoding="utf-8")
    files = {str(path.relative_to(top)).replace("\\", "/"): hashlib.sha256(path.read_bytes()).hexdigest()
             for path in sorted(top.rglob("*")) if path.is_file()}
    manifest = {"format": "helios-app-package/1", "source": git("rev-parse", "HEAD").strip(), "version": version,
                "layout": "application only: one name, the workspace at / and the tour at /demo",
                "runtime": {k: pins[k] for k in ("pyodide", "python", "numpy")},
                "deployed": False, "files": files}
    (top / "MANIFEST.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")
    sums = dict(files, **{"MANIFEST.json": hashlib.sha256((top / "MANIFEST.json").read_bytes()).hexdigest()})
    (top / "SHA256SUMS").write_text("".join(f"{digest}  {name}\n" for name, digest in sorted(sums.items())),
                                    encoding="utf-8")
    return manifest


def check_app(top, manifest):
    """What must be true of the unpacked application package, checked on the files themselves."""
    problems = []
    needed = ("README.md", "OPERATIONS.md", "rehearse.sh", "VERSION", "SHA256SUMS", "THIRD-PARTY-NOTICES.txt",
              "image-context/Dockerfile", "image-context/requirements.txt", "image-context/app/manifest.json",
              "image-context/app/hosted/app.py", "image-context/app/src/studio_local.py",
              "image-context/app/src/sample_map.py", "image-context/app/src/studio/local/workspace.js",
              "image-context/app/src/studio/sample-map.js", "image-context/app/vendor/pyodide/pins.json",
              "image-context/app/vendor/pyodide/runtime/pyodide.asm.wasm", "check/hosted/deploy/smoke.py") + APP_DEPLOY
    for name in needed:
        if not (top / name).is_file():
            problems.append(f"missing {name}")
    for name in manifest["files"]:
        low, base = name.lower(), name.lower().rsplit("/", 1)[-1]
        private = (".data-cache" in low or base == "model.json" or base.endswith((".xlsx", ".xls", ".pem", ".key"))
                   or (base.endswith(".env") and not base.endswith(".env.example")))
        outside = not low.startswith("image-context/") and any(word in low for word in APP_NEVER)
        if private or outside or ("experiments/" in low and not low.startswith("image-context/")):
            problems.append(f"must not be packaged: {name}")
        if low.startswith("image-context/") and any(word in low for word in ("website/", "lovable", "qa/", "fictional-review",
                                                                           "hosted/tests/", "hosted/deploy/")):
            problems.append(f"must not be in the image: {name}")
    for name in ("compose.sites.yml", "Caddyfile.sites", "site", "website-source", "docs"):
        if (top / name).exists():
            problems.append(f"the application package must not carry {name}")
    for name in ("compose.yml", "Caddyfile", "README.md"):
        text = (top / name).read_text(encoding="utf-8") if (top / name).is_file() else ""
        if "compose.sites" in text or "Caddyfile.sites" in text or "--site-domain" in text:
            problems.append(f"{name} refers to the four-name layout")
    probe = subprocess.run((sys.executable, "-I", "-c", "import ast,sys; ast.parse(open(sys.argv[1]).read())",
                            str(top / "check" / "hosted" / "deploy" / "smoke.py")), capture_output=True, text=True)
    if probe.returncode != 0:
        problems.append("the packaged check does not parse")
    # The browser workspace must build from the packaged context alone, with both new views in it.
    proof = ("import sys, pathlib, io, zipfile; sys.path.insert(0, 'src'); import studio_bundle; "
             "built = studio_bundle.files(pathlib.Path('.'), pathlib.Path('vendor/pyodide/runtime'), 'package'); "
             "names = zipfile.ZipFile(io.BytesIO(built['engine.zip'])).namelist(); "
             "assert 'src/sample_map.py' in names and 'src/studio_local.py' in names; "
             "assert b'What changed?' in built['sample-map.js'] and b'whatChanged' in built['workspace.js']; "
             "assert b'Pyodide' in built['THIRD-PARTY-NOTICES.txt']")
    done = subprocess.run((sys.executable, "-I", "-B", "-c", "import sys; sys.path.insert(0, ''); " + proof),
                          cwd=top / "image-context" / "app", capture_output=True, text=True)
    if done.returncode != 0:
        problems.append("the workspace does not build from the packaged context: " + done.stderr[-300:])
    return problems


def check(top, manifest):
    """What must be true of the unpacked package, checked on the files themselves."""
    problems = []
    for name in ("README.md", "OPERATIONS.md", "image-context/Dockerfile", "image-context/app/manifest.json",
                 "site/index.html", "site/assets/site.js", "check/hosted/deploy/smoke.py",
                 "docs/independence/DOMAIN-SETUP.md", "docs/beta/RELEASE.md") + DEPLOY:
        if not (top / name).is_file():
            problems.append(f"missing {name}")
    # The image context has its own allowlist (build_context.py), which admits the synthetic sample and
    # the claim library from experiments/ and refuses private names. Outside it, no research record at all.
    for name in manifest["files"]:
        low, base = name.lower(), name.lower().rsplit("/", 1)[-1]
        private = (".data-cache" in low or base == "model.json" or base.endswith((".xlsx", ".xls"))
                   or (base.endswith(".env") and not base.endswith(".env.example")))
        if private or ("experiments/" in low and not low.startswith("image-context/")):
            problems.append(f"must not be packaged: {name}")
    home = (top / "site" / "index.html").read_text(encoding="utf-8")
    if "Accelerating personalized cancer vaccine discovery." not in home:
        problems.append("the packaged website has no headline")
    if manifest["site"]["studio"] not in home:
        problems.append("the packaged website's Launch Studio does not lead to the Studio's name")
    probe = subprocess.run((sys.executable, "-I", "-c", "import ast,sys; ast.parse(open(sys.argv[1]).read())",
                            str(top / "check" / "hosted" / "deploy" / "smoke.py")), capture_output=True, text=True)
    if probe.returncode != 0:
        problems.append("the packaged check does not parse")
    return problems


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", required=True, help="the ZIP to write")
    p.add_argument("--site-domain", default="helioslab.bio", help="the website's name the packaged site is built for")
    p.add_argument("--contact", default="", help="a public contact address for the packaged website (optional)")
    p.add_argument("--operator", default="Helios Lab")
    p.add_argument("--app-only", action="store_true",
                   help="the Studio application alone, for one name: no website and no four-name layout")
    a = p.parse_args(argv)
    target = Path(a.out)
    if target.exists():
        raise SystemExit(f"{target} exists; choose another name or remove it yourself.")
    if a.app_only:
        with tempfile.TemporaryDirectory() as work:
            top = Path(work) / APP_NAME
            top.mkdir()
            manifest = build_app(top)
            problems = check_app(top, manifest)
            if problems:
                raise SystemExit("The package is not right:\n" + "\n".join(problems))
            with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as archive:
                for path in sorted(top.rglob("*")):
                    if path.is_file():
                        archive.write(path, f"{APP_NAME}/{path.relative_to(top)}")
        print(f"{target}: {len(manifest['files']) + 2} files from {manifest['source'][:12]}, version "
              f"{manifest['version']}, application only; not deployed")
        return 0
    with tempfile.TemporaryDirectory() as work:
        top = Path(work) / NAME
        top.mkdir()
        manifest = build(top, a.site_domain, a.contact, a.operator)
        problems = check(top, manifest)
        if problems:
            raise SystemExit("The package is not right:\n" + "\n".join(problems))
        with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as archive:
            for path in sorted(top.rglob("*")):
                if path.is_file():
                    archive.write(path, f"{NAME}/{path.relative_to(top)}")
    print(f"{target}: {len(manifest['files']) + 1} files from {manifest['source'][:12]}, "
          f"website built for {manifest['site']['website']}; not deployed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
