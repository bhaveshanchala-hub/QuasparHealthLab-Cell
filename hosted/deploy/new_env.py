"""Write a production settings file for a demonstration-only instance, with freshly generated secrets.

    python3 hosted/deploy/new_env.py --domain helios.example.org --operator "Example Lab" \\
        --contact helios@example.org --image helios-hosted:abc123 --out production.env

The result offers the public synthetic demonstration and nothing else: no sign-in, no lab workspaces,
and real data, contributions and model promotion off. It refuses to overwrite a file, because the old
file holds the database passwords and the backup key. Standard library only, so it runs on a bare server.

For the four-name layout (website, Studio, status address, documentation) give the website's name instead:

    python3 hosted/deploy/new_env.py --site-domain helioslab.bio --operator "Helios Lab" \\
        --contact hello@helioslab.bio --image helios-hosted:abc123 --out production.env

which puts the Studio at app.helioslab.bio, the status address at api.helioslab.bio and the documentation
at docs.helioslab.bio, for use with compose.sites.yml.

Keep a copy of HELIOS_BACKUP_KEY somewhere other than the server: without it a backup cannot be read.
"""
import argparse
import base64
import os
import re
import secrets
import sys

SECRETS = ("HELIOS_SECRET_KEY", "POSTGRES_PASSWORD", "HELIOS_OWNER_PASSWORD", "HELIOS_APP_PASSWORD",
           "HELIOS_WORKER_PASSWORD", "HELIOS_OPERATOR_PASSWORD")


NAME = r"(?=.{1,253}$)([a-z0-9]([a-z0-9-]{0,61}[a-z0-9])?)(\.[a-z0-9]([a-z0-9-]{0,61}[a-z0-9])?)*"


def render(domain, operator, contact, image, site_domain=""):
    """`domain` is the Studio's name. With `site_domain`, the Studio, the status address and the
    documentation take the names app., api. and docs. under it, and `domain` must be empty."""
    problems = []
    if site_domain:
        if domain:
            problems.append("give --domain or --site-domain, not both")
        if not re.fullmatch(NAME, site_domain) or "." not in site_domain:
            problems.append("--site-domain must be a registered name such as helioslab.bio (no scheme, path or port)")
        domain = "app." + site_domain
    elif not re.fullmatch(NAME, domain):
        problems.append("--domain must be a host name such as helios.example.org (no scheme, path or port)")
    if not re.fullmatch(r"[^@\s]+@[^@\s]+\.[^@\s]+", contact):
        problems.append("--contact must be an email address; it is printed on the public pages")
    if not operator.strip() or "\n" in operator or '"' in operator:
        problems.append("--operator must be a one-line name without double quotes; it is printed on the public pages")
    if not re.fullmatch(r"[A-Za-z0-9._/:-]+", image):
        problems.append("--image must be an image reference such as helios-hosted:abc123")
    if problems:
        raise ValueError("\n".join(problems))
    lines = ["# Helios production settings: demonstration only. Generated; never commit or share this file.",
             "HELIOS_ENV=production", f"HELIOS_DOMAIN={domain}", f"HELIOS_BASE_URL=https://{domain}",
             f"HELIOS_IMAGE={image}", ""]
    if site_domain:
        lines += ["# The four-name layout, for compose.sites.yml. The website's files go in ./site.",
                  f"HELIOS_SITE_DOMAIN={site_domain}", f"HELIOS_API_DOMAIN=api.{site_domain}",
                  f"HELIOS_DOCS_DOMAIN=docs.{site_domain}", ""]
    lines += ["# No sign-in: the public synthetic demonstration only. See production.env.example to add one.",
             "HELIOS_OIDC_ISSUER=", "HELIOS_OIDC_CLIENT_ID=", "HELIOS_OIDC_CLIENT_SECRET=", ""]
    lines += [f"{name}={secrets.token_urlsafe(48)}" for name in SECRETS]
    lines += ["# Keep a copy of this key OFF this server: without it a backup cannot be read.",
              "HELIOS_BACKUP_KEY=" + base64.b64encode(os.urandom(32)).decode(), "",
              f"HELIOS_CONTACT_EMAIL={contact}", f'HELIOS_OPERATOR_NAME="{operator.strip()}"', "",
              "HELIOS_LOCAL_DOWNLOAD_URL=", "HELIOS_LOCAL_DOWNLOAD_SHA256=", "",
              "HELIOS_GATE_PUBLIC_DEMO=on", "HELIOS_GATE_REAL_DATA=off", "HELIOS_GATE_CONTRIBUTIONS=off",
              "HELIOS_GATE_MODEL_PROMOTION=off"]
    return "\n".join(lines) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("operator", "contact", "image", "out"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--domain", default="", help="the Studio's name, when it is the only name")
    p.add_argument("--site-domain", default="", help="the website's name; the Studio becomes app.<name>")
    a = p.parse_args(argv)
    if not a.domain and not a.site_domain:
        print("give --domain (one name) or --site-domain (the four-name layout)", file=sys.stderr)
        return 2
    try:
        text = render(a.domain, a.operator, a.contact, a.image, a.site_domain)
    except ValueError as e:
        print(e, file=sys.stderr)
        return 2
    try:
        fd = os.open(a.out, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    except FileExistsError:
        print(f"{a.out} already exists and holds this instance's passwords and backup key; not overwritten.",
              file=sys.stderr)
        return 2
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        f.write(text)
    print(f"Wrote {a.out} (mode 600). Copy HELIOS_BACKUP_KEY to a safe place off this server.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
