"""Build the Helios Lab website: plain files, no dependencies beyond the Python standard library.

    python website/build.py --out DIR
    python website/build.py --out DIR --site-url https://helioslab.bio --app-url https://app.helioslab.bio \
        --docs-url https://docs.helioslab.bio --contact hello@helioslab.bio
    python website/build.py --single-file preview.html      one self-contained file, for looking at offline

Nothing here reaches the network. The font and the sphere's drawing code are taken from the Studio
(src/studio), so the website and the application cannot drift apart. A page that names an address the
build was not given says so in words instead of linking somewhere that does not exist.
"""
import argparse
import base64
import datetime
import html
import json
import re
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDIO = HERE.parent / "src" / "studio"
ORB_START = " const {sin,cos,PI,sqrt}=Math"
ORB_END = " let frame=0, elapsed=0"
HOST = re.compile(r"^https://[a-z0-9]([a-z0-9-]*[a-z0-9])?(\.[a-z0-9]([a-z0-9-]*[a-z0-9])?)+(:\d+)?$")
ADDRESS = re.compile(r"^[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(\.[A-Za-z0-9-]+)+$")
FAVICON = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="-16 -16 32 32" fill="none" stroke="#6845e8" '
           'stroke-width="2.05"><ellipse rx="6" ry="14"/><ellipse rx="6" ry="14" transform="rotate(45)"/>'
           '<ellipse rx="6" ry="14" transform="rotate(90)"/><ellipse rx="6" ry="14" transform="rotate(135)"/></svg>\n')


def orb_core():
    """The sphere's drawing code, exactly as the Studio ships it."""
    text = (STUDIO / "studio.js").read_text(encoding="utf-8")
    start, end = text.find(ORB_START), text.find(ORB_END)
    if start < 0 or end < start:
        raise SystemExit("the sphere's drawing code was not found in src/studio/studio.js; the markers moved")
    core = text[start:end]
    if "function paint(t){" not in core or "$(" in core:
        raise SystemExit("the sphere's drawing code in src/studio/studio.js no longer stands alone")
    return core


def pages():
    out = []
    for path in sorted((HERE / "pages").glob("*.html")):
        text = path.read_text(encoding="utf-8")
        head, _, body = text.partition("-->")
        if not head.startswith("<!--"):
            raise SystemExit(f"{path.name}: the first line must be a comment holding the page's settings")
        meta = json.loads(head[4:])
        for key in ("path", "title", "description", "nav"):
            if key not in meta:
                raise SystemExit(f"{path.name}: no {key}")
        out.append((meta, body.strip() + "\n"))
    return out


def settings(args):
    for name in ("site_url", "app_url", "docs_url", "repo_url"):
        value = getattr(args, name)
        if value and not HOST.match(value.rstrip("/")) and name != "repo_url":
            raise SystemExit(f"--{name.replace('_', '-')} must look like https://name.example with no path")
        if value and name == "repo_url" and not value.startswith("https://"):
            raise SystemExit("--repo-url must start with https://")
    if args.contact and not ADDRESS.match(args.contact):
        raise SystemExit("--contact must be an email address")
    site = (args.site_url or "").rstrip("/")
    docs = (args.docs_url or "").rstrip("/") or site + "/docs"
    return {
        "site": site, "docs": docs, "assets": "/assets",
        "app": (args.app_url or "").rstrip("/") + "/" if args.app_url else site + "/launch/",
        "has_app": bool(args.app_url), "has_contact": bool(args.contact), "has_repo": bool(args.repo_url),
        "contact": args.contact or "", "repo": (args.repo_url or "").rstrip("/"),
        "operator": args.operator, "year": str(args.year), "split_docs": bool(args.docs_url),
    }


def conditional(text, cfg):
    """<!--if NAME-->…<!--else-->…<!--end--> keeps one side, by a yes/no setting."""
    def pick(match):
        name, inner = match.group(1), match.group(2)
        yes, _, no = inner.partition("<!--else-->")
        return yes if cfg[name] else no
    return re.sub(r"<!--if (\w+)-->(.*?)<!--end-->", pick, text, flags=re.S)


def fill(text, cfg, extra=None):
    values = {k: (html.escape(v) if isinstance(v, str) else v) for k, v in cfg.items()}
    values.update(extra or {})
    text = conditional(text, cfg)

    def put(match):
        key = match.group(1)
        if key not in values:
            raise SystemExit(f"unknown placeholder {{{{{key}}}}}")
        return str(values[key])
    return re.sub(r"\{\{(\w+)\}\}", put, text)


def render(meta, body, cfg, shell):
    canonical = ""
    if cfg["site"]:
        where = meta["path"]
        if cfg["split_docs"] and where.startswith("/docs/"):
            address = cfg["docs"] + where[len("/docs"):]
        else:
            address = cfg["site"] + where
        canonical = f'\n<link rel="canonical" href="{html.escape(address)}">'
    inner = fill(body, cfg)
    return fill(shell, cfg, {"title": html.escape(meta["title"]), "description": html.escape(meta["description"]),
                             "nav": meta["nav"], "body": inner, "canonical": canonical})


def script():
    text = (HERE / "site.js").read_text(encoding="utf-8")
    if "/*__ORB_CORE__*/" not in text:
        raise SystemExit("site.js has lost the place where the sphere's drawing code goes")
    return text.replace("/*__ORB_CORE__*/", orb_core())


def build(out, cfg):
    out = Path(out)
    if out.exists() and any(out.iterdir()):
        raise SystemExit(f"{out} is not empty; choose a new directory")
    (out / "assets").mkdir(parents=True)
    shell = (HERE / "shell.html").read_text(encoding="utf-8")
    written = []
    for meta, body in pages():
        target = out / "404.html" if meta["path"] == "/404.html" else out / meta["path"].strip("/") / "index.html"
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(render(meta, body, cfg, shell), encoding="utf-8")
        written.append(meta["path"])
    (out / "assets" / "site.css").write_text((HERE / "site.css").read_text(encoding="utf-8"), encoding="utf-8")
    (out / "assets" / "site.js").write_text(script(), encoding="utf-8")
    (out / "assets" / "favicon.svg").write_text(FAVICON, encoding="utf-8")
    shutil.copyfile(STUDIO / "dm-sans.woff2", out / "assets" / "dm-sans.woff2")
    shutil.copyfile(STUDIO / "OFL.txt", out / "assets" / "OFL.txt")
    for name in ("template.csv", "sample-candidates.csv"):
        shutil.copyfile(HERE.parent / "hosted" / "web" / name, out / "assets" / name)
    (out / "robots.txt").write_text("User-agent: *\nAllow: /\n", encoding="utf-8")
    (out / "build.json").write_text(json.dumps({k: cfg[k] for k in sorted(cfg)}, indent=1) + "\n", encoding="utf-8")
    return written


def single_file(target, cfg):
    """Every page in one file, switched by the address fragment. For looking at, not for serving."""
    target = Path(target)
    if target.exists():
        raise SystemExit(f"{target} exists; choose a new name")
    cfg = dict(cfg, site="#", docs="#/docs", assets="#/assets", app="#/launch/", has_app=False)
    shell = (HERE / "shell.html").read_text(encoding="utf-8")
    sections, titles = [], {}
    for meta, body in pages():
        route = "/" if meta["path"] == "/" else meta["path"]
        titles[route] = meta["title"]
        sections.append(f'<div data-route="{route}" data-navkey="{meta["nav"]}" hidden>\n{fill(body, cfg)}</div>')
    font = base64.b64encode((STUDIO / "dm-sans.woff2").read_bytes()).decode("ascii")
    css = (HERE / "site.css").read_text(encoding="utf-8").replace(
        "url(dm-sans.woff2)", f"url(data:font/woff2;base64,{font})")
    router = """
(function(){
 var titles=%s;
 function show(){
  var route=(location.hash||'#/').slice(1)||'/';
  if(route.charAt(0)!=='/'){var el=document.getElementById(route);if(el){el.scrollIntoView();return}route='/'}
  if(!titles[route])route='/404.html';
  document.querySelectorAll('[data-route]').forEach(function(s){s.hidden=s.getAttribute('data-route')!==route});
  var now=document.querySelector('[data-route="'+route+'"]');
  document.body.setAttribute('data-page',now.getAttribute('data-navkey'));
  document.querySelectorAll('[data-nav]').forEach(function(a){
   if(a.getAttribute('data-nav')===now.getAttribute('data-navkey'))a.setAttribute('aria-current','page');else a.removeAttribute('aria-current');
  });
  document.title=titles[route];window.scrollTo(0,0);
 }
 window.addEventListener('hashchange',show);show();
})();
""" % json.dumps(titles)
    page = fill(shell, cfg, {"title": html.escape(titles["/"]), "description": "Helios Lab website preview",
                             "nav": "home", "body": "\n".join(sections), "canonical": ""})
    icon = base64.b64encode(FAVICON.encode("utf-8")).decode("ascii")
    page = page.replace('href="#/assets/favicon.svg"', f'href="data:image/svg+xml;base64,{icon}"')
    page = page.replace('<link rel="stylesheet" href="#/assets/site.css">', f"<style>{css}</style>")
    page = page.replace('<script src="#/assets/site.js"></script>',
                        f"<script>{router}</script>\n<script>{script()}</script>")
    for name in ("template.csv", "sample-candidates.csv"):
        data = base64.b64encode((HERE.parent / "hosted" / "web" / name).read_bytes()).decode("ascii")
        page = page.replace(f'href="#/assets/{name}"', f'href="data:text/csv;base64,{data}" download="{name}"')
    if "#/assets/" in page:
        raise SystemExit("the single-file build left a reference to a separate file")
    target.write_text(page, encoding="utf-8")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", help="a new, empty directory for the built site")
    p.add_argument("--single-file", help="write one self-contained preview file instead")
    p.add_argument("--site-url", default="", help="https://helioslab.bio (default: links relative to the host)")
    p.add_argument("--app-url", default="", help="https://app.helioslab.bio; without it Launch Studio explains how to run the Studio")
    p.add_argument("--docs-url", default="", help="https://docs.helioslab.bio; without it documentation is under /docs/")
    p.add_argument("--repo-url", default="", help="the public source repository, once there is one to link")
    p.add_argument("--contact", default="", help="a published contact address; without it the page says none is published")
    p.add_argument("--operator", default="Helios Lab", help="the name on the copyright line")
    p.add_argument("--year", type=int, default=datetime.date.today().year)
    args = p.parse_args(argv)
    if bool(args.out) == bool(args.single_file):
        raise SystemExit("give exactly one of --out and --single-file")
    if args.docs_url and not args.site_url:
        raise SystemExit("--docs-url needs --site-url, so pages on each host can link to the other")
    cfg = settings(args)
    if args.single_file:
        single_file(args.single_file, cfg)
        print(f"wrote {args.single_file}")
    else:
        for path in build(args.out, cfg):
            print(path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
