# Setting up helioslab.bio

Exact steps for the proposed names. Nothing here has been done: the name is not registered, no machine
exists, and whether `helioslab.bio` is available was **not** checked. The layout was rehearsed on one
machine under stand-in names (`helioslab.localhost` and its `app.`, `api.` and `docs.`); that rehearsal
proves the routing, not the public internet.

| Address | Serves |
|---|---|
| `https://helioslab.bio` | The website. `www.helioslab.bio` redirects to it. |
| `https://app.helioslab.bio` | Helios Studio: the public synthetic demonstration. |
| `https://api.helioslab.bio` | Status only: `/healthz`, `/readyz`, `/api/public/status`. Everything else is 404. There is no programmatic interface yet, and the documentation says so. |
| `https://docs.helioslab.bio` | The documentation. |

All four are one machine and one proxy. Placeholders used below: `203.0.113.10` (the machine's IPv4
address), `2001:db8::10` (its IPv6 address, if it has one), `hello@helioslab.bio` (the public contact
address). Replace them.

## 1. Register the name (owner; needs payment)

1. Check that `helioslab.bio` is free at a registrar. If it is taken, stop and choose another name;
   every command below takes the name as an argument, so nothing else changes.
2. Register it in the company's name with the company's payment method. Turn on registrar lock and
   automatic renewal. Turn on two-factor sign-in for the registrar account.
3. Note the renewal price: `.bio` renewals cost several times the first-year offer (`COSTS.md`).

## 2. DNS records

Create these at the registrar's DNS or another DNS provider the company controls. A TTL of 300 seconds
while setting up; raise it to 3600 once everything works.

| Type | Name | Value | Why |
|---|---|---|---|
| A | `@` | `203.0.113.10` | website |
| A | `www` | `203.0.113.10` | redirect to the website |
| A | `app` | `203.0.113.10` | Studio |
| A | `api` | `203.0.113.10` | status |
| A | `docs` | `203.0.113.10` | documentation |
| AAAA | `@`, `www`, `app`, `api`, `docs` | `2001:db8::10` | only if the machine has IPv6 **and** its firewall opens 80 and 443 on it; otherwise leave these out |
| CAA | `@` | `0 issue "letsencrypt.org"` | only Let's Encrypt may issue certificates for the name |

Do not use a wildcard record. Do not put a CDN or proxying service in front without re-running step 7:
the service's rate limit reads the client address from the proxy on the machine.

Mail records depend on whether the domain receives mail.

If a mailbox provider is used for `hello@helioslab.bio`, add exactly the MX, SPF (`TXT @`), DKIM and
verification records that provider shows in its setup screen, then add:

| Type | Name | Value |
|---|---|---|
| TXT | `_dmarc` | `v=DMARC1; p=quarantine; rua=mailto:hello@helioslab.bio` |

If the domain will send and receive no mail at all, say so, so nobody can send mail in its name:

| Type | Name | Value |
|---|---|---|
| MX | `@` | `0 .` |
| TXT | `@` | `v=spf1 -all` |
| TXT | `_dmarc` | `v=DMARC1; p=reject` |

The service itself sends no email in either case.

## 3. The contact address

The website's Contact page, the Studio's pages and `/api/public/status` print one contact address. Use a
role mailbox on the domain that more than one person can read, not a personal address. Create it before
step 5; the address is public from the moment the site is up.

## 4. The machine (owner; needs payment)

1. In the company's own cloud account: one virtual machine, 4 vCPU, 8 GB memory, 80 GB disk, a current
   Ubuntu LTS, a static IPv4 address. Set a billing alert.
2. Firewall: allow TCP 80 and 443 from anywhere; allow TCP 22 only from the addresses you administer
   from. Nothing else.
3. Sign in with a key, not a password. Install Docker Engine with the compose plugin from Docker's
   instructions for Ubuntu, Git and Python 3 (present on Ubuntu).
4. Check the records from step 2 point at the machine before going on. Certificates cannot be issued
   until they do.

   ```bash
   dig +short helioslab.bio app.helioslab.bio api.helioslab.bio docs.helioslab.bio www.helioslab.bio
   ```

   Five lines, each the machine's address.

## 5. Build (on the machine)

```bash
git clone https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell.git helios && cd helios
```

Use the repository's new address instead once it has moved (`REPOSITORY-MIGRATION.md`). Check out the
reviewed commit, then:

```bash
TAG=$(git rev-parse --short=12 HEAD)
```

```bash
python3 hosted/deploy/build_context.py /tmp/helios-ctx && docker build -t helios-hosted:$TAG /tmp/helios-ctx
```

```bash
mkdir -p ~/helios-run && cp hosted/deploy/compose.yml hosted/deploy/compose.sites.yml hosted/deploy/Caddyfile hosted/deploy/Caddyfile.sites hosted/deploy/new_env.py ~/helios-run/
```

The website, with the four addresses written into it:

```bash
python3 website/build.py --out ~/helios-run/site --site-url https://helioslab.bio --app-url https://app.helioslab.bio --docs-url https://docs.helioslab.bio --contact hello@helioslab.bio --operator "Helios Lab"
```

The settings, with fresh secrets (it refuses to overwrite an existing file):

```bash
cd ~/helios-run && python3 new_env.py --site-domain helioslab.bio --operator "Helios Lab" --contact hello@helioslab.bio --image helios-hosted:$TAG --out production.env && chmod 600 production.env
```

Copy the `HELIOS_BACKUP_KEY` line from `production.env` into the company password manager now. Without
it a backup cannot be read.

## 6. Start

Still in `~/helios-run`. First the configuration check; it refuses anything unsafe:

```bash
docker compose --env-file production.env -f compose.yml -f compose.sites.yml --profile ops run --rm ops python -m hosted.cli check-config
```

```bash
docker compose --env-file production.env -f compose.yml -f compose.sites.yml --profile edge up -d --wait
```

The proxy obtains five certificates in the first minute (the four names and `www`). If one fails, the
proxy's log names the record that does not resolve:

```bash
docker compose --env-file production.env -f compose.yml -f compose.sites.yml --profile edge logs edge | tail -50
```

## 7. Check from another computer

In a checkout of the repository, with Python 3.12 and `httpx` installed:

```bash
python -m hosted.deploy.smoke --sites helioslab.bio
```

It signs nobody in and stores nothing. It checks, with real certificate verification: the website's
headline and “Launch Studio” pointing at the Studio; every section and the 404 page; the security
headers; that plain HTTP and `www` redirect; that `/docs/` leads to the documentation's own address;
that the status address answers its three paths and refuses everything else; and then the whole
demonstration on the Studio as a visitor would use it. **Do not announce any address until every line
passes.** Only then may anyone call the site live.

## 8. First day

1. Encrypted backup now, then daily from cron:

   ```bash
   docker compose --env-file production.env -f compose.yml -f compose.sites.yml --profile ops run --rm ops python -m hosted.backup create --dir /var/lib/helios/backups
   ```

   Copy the backup files off the machine to storage the company owns.
2. The monitor from cron every five minutes, with its failures sent to a person (`hosted/deploy/README.md`,
   “Health, readiness and monitoring”).
3. An outside check on `https://api.helioslab.bio/readyz`.
4. Submit nothing to search engines until the Contact page shows the real address and the owner has read
   every page once on a phone.

## 9. Things to know before relying on it

- **HSTS covers every subdomain.** The proxy sends `Strict-Transport-Security` with `includeSubDomains`
  from the bare name. After a browser has seen it, every `*.helioslab.bio` address must be HTTPS for a
  year. Do not later point a subdomain at something that only speaks plain HTTP.
- **Updating the website** is a rebuild into a new directory and a swap; the proxy reads files on each
  request, so no restart is needed:

  ```bash
  python3 website/build.py --out ~/helios-run/site.new --site-url https://helioslab.bio --app-url https://app.helioslab.bio --docs-url https://docs.helioslab.bio --contact hello@helioslab.bio --operator "Helios Lab" && mv ~/helios-run/site ~/helios-run/site.old && mv ~/helios-run/site.new ~/helios-run/site
  ```

- **Updating the Studio** is a new image tag in `production.env` and the same `up -d --wait` command.
  Migrations and rollback: `hosted/deploy/README.md`.
- **Taking it down**: `docker compose … --profile edge down` stops serving and keeps the data volumes.
  Adding `-v` deletes them.
- **Real data stays off.** These steps open the synthetic demonstration only. The gates for real hosted
  data, contributions and model promotion need their recorded reviews first.

## Rehearsing these steps without a domain

```bash
sh hosted/deploy/rehearse-sites.sh
```

Builds the image and the website, generates settings for `helioslab.localhost`, starts the same compose
files with the proxy's private certificates, runs the same check as step 7 against the four stand-in
names, and removes everything. `KEEP=1` leaves it running to look at in a browser on the same machine.
