"""Third-party notices for the image, written from what is actually installed in it.

    python -m hosted.notices /app/THIRD-PARTY-NOTICES.txt

Run once while the image is built. For every installed Python distribution it records the name, version
and declared licence, and copies in the licence and notice files that the distribution itself ships, so
the text is the publisher's own and the list cannot drift from the image. Standard library only.
"""
import importlib.metadata as metadata
import pathlib
import re
import sys

LICENCE_FILE = re.compile(r"(^|/)(licen[cs]e|copying|notice|authors)[^/]*$", re.I)

HEADER = """\
THIRD-PARTY NOTICES

Helios itself is released under the MIT licence (see /app/LICENSE).

This image also contains the software listed below. Each entry gives the name, the version installed in
this image, the licence its publisher declares, and the licence and notice files that came with it. This
file is generated while the image is built from the packages actually present.

Not in this file, because they are not in this image: PostgreSQL and Caddy run from their own official
images, under the PostgreSQL Licence and the Apache Licence 2.0.

The operating-system packages of the base image (Ubuntu 24.04), including Python 3.12 and the PostgreSQL
client tools, carry their notices in /usr/share/doc/<package>/copyright inside this image.

The typeface DM Sans is used under the SIL Open Font License 1.1; its licence is at
/app/src/studio/OFL.txt.
"""


def declared(meta):
    """The licence a distribution declares: the expression if it gives one, else its classifiers, else
    the first line of its free-text field."""
    if meta.get("License-Expression"):
        return meta["License-Expression"]
    named = [c.rsplit(" :: ", 1)[-1] for c in meta.get_all("Classifier") or [] if c.startswith("License ::")]
    if named:
        return "; ".join(named)
    text = (meta.get("License") or "").strip()
    return text.splitlines()[0][:120] if text else "not declared in the package metadata"


def entries():
    out = []
    for dist in sorted(metadata.distributions(), key=lambda d: (d.metadata["Name"] or "").lower()):
        meta = dist.metadata
        texts = []
        for item in sorted(dist.files or [], key=str):
            name = str(item).replace("\\", "/")
            if ".dist-info/" in name and LICENCE_FILE.search(name):
                try:
                    texts.append((name.split(".dist-info/", 1)[1], item.locate().read_text(encoding="utf-8", errors="replace")))
                except OSError:
                    continue
        home = meta.get("Home-page") or next((u.split(",", 1)[1].strip() for u in meta.get_all("Project-URL") or []
                                               if "," in u), "")
        out.append({"name": meta["Name"], "version": dist.version, "licence": declared(meta), "home": home,
                    "texts": texts})
    return out


def render():
    parts = [HEADER]
    listed = entries()
    parts.append("PYTHON PACKAGES IN THIS IMAGE\n\n" + "\n".join(
        f"  {e['name']} {e['version']}: {e['licence']}" for e in listed) + "\n")
    for e in listed:
        rule = "=" * 100
        parts.append(f"{rule}\n{e['name']} {e['version']}\nLicence: {e['licence']}\n"
                     + (f"Home: {e['home']}\n" if e["home"] else "") + rule + "\n")
        if not e["texts"]:
            parts.append("(This package ships no separate licence file; the declaration above is from its metadata.)\n")
        for name, text in e["texts"]:
            parts.append(f"--- {name} ---\n{text.rstrip()}\n")
    return "\n".join(parts)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        print(__doc__)
        return 2
    target = pathlib.Path(argv[0])
    target.write_text(render(), encoding="utf-8")
    print(f"{target}: {len(entries())} packages")
    return 0


if __name__ == "__main__":
    sys.exit(main())
