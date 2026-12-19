"""Build the standalone deployment package: everything an operator needs on a machine without this repository.

    python3 hosted/deploy/make_package.py --out /tmp/Helios-Hosted-Deploy.zip
    python3 hosted/deploy/make_package.py --out /tmp/pkg.zip --site-domain helioslab.bio --contact hello@helioslab.bio

Built from committed files only, like the image. Inside:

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
    a = p.parse_args(argv)
    target = Path(a.out)
    if target.exists():
        raise SystemExit(f"{target} exists; choose another name or remove it yourself.")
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
