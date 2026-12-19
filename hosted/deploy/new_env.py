"""Write a production settings file for a demonstration-only instance, with freshly generated secrets.

    python3 hosted/deploy/new_env.py --domain helios.example.org --operator "Example Lab" \\
        --contact helios@example.org --image helios-hosted:abc123 --out production.env

The result offers the public synthetic demonstration and nothing else: no sign-in, no lab workspaces,
and real data, contributions and model promotion off. It refuses to overwrite a file, because the old
file holds the database passwords and the backup key. Standard library only, so it runs on a bare server.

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


def render(domain, operator, contact, image):
    problems = []
    if not re.fullmatch(r"(?=.{1,253}$)([a-z0-9]([a-z0-9-]{0,61}[a-z0-9])?)(\.[a-z0-9]([a-z0-9-]{0,61}[a-z0-9])?)*", domain):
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
             f"HELIOS_IMAGE={image}", "",
             "# No sign-in: the public synthetic demonstration only. See production.env.example to add one.",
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
    for name in ("domain", "operator", "contact", "image", "out"):
        p.add_argument("--" + name, required=True)
    a = p.parse_args(argv)
    try:
        text = render(a.domain, a.operator, a.contact, a.image)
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
