# Running the Helios hosted service

Nothing in this directory is deployed anywhere. It is the package an operator uses to run Helios on a
machine they control. Starting a public instance, or anything that costs money, is a decision for the
owner of the project and is not made by any script here.

## What the application serves

| Address | What it is | Where a researcher's records go |
|---|---|---|
| `/` | the research workspace: Open my data, Download template, Try a sample | nowhere. The page loads the engine into the browser, then locks its own network; files are read in the tab |
| `/workspace/...` | the workspace's static files: the engine modules, the pinned Python runtime, the Sample Map frame, the open-source notices | served as files; the server never receives a record |
| `/demo` | the sample tour: the built-in fictional example only | into a temporary per-visitor sandbox that expires and can be reset |
| `/demo/sample-map` | the tour's Sample Map, on the same fictional example | the same sandbox; import, link and revise are refused |
| `/app`, `/labs/...` | the signed-in lab workspace, when a lab is configured | the database, and only for the synthetic sample while the real-data gate is off |

The workspace at `/` needs the pinned browser runtime in the image. `build_context.py --runtime DIR`
copies it; without it the image still starts, `/readyz` reports `"workspace": false`, and `/` redirects
to `/demo`. Fetch the runtime once, into a checkout, before building:

```bash
python3 vendor/pyodide/fetch.py
```

It downloads the files pinned in `vendor/pyodide/pins.json`, verifies every SHA-256, and refuses
anything that does not match. The runtime is not committed.

## What runs

One machine, one `docker compose` project, isolated from every other project:

| Service | What it is | Reachable from |
|---|---|---|
| `edge` | Caddy: TLS and HTTP to HTTPS | the internet, ports 80 and 443 (production only) |
| `app` | the web application (`hosted.asgi:app`, started by `python -m hosted.serve`), read-only filesystem, non-root | `edge` only |
| `worker` | scheduled deletion, withdrawal enforcement, offline evaluation; its own database role | nothing |
| `db` | PostgreSQL 16, no published port | `app`, `worker`, `ops` |
| `migrate` | one-shot: creates the four roles, applies migrations | — |
| `ops` | operator commands, started by hand | — |

The image is built from `build_context.py`, which copies an allowlist of committed files: the hosted
package, the engine modules it imports (found by import analysis and then proven by loading them), the
synthetic sample and the verified claim library. It refuses to include the local developer server
(`src/workspace.py`), the pilot package, tests, research records, model files or anything under a
private-data name. The local desktop application is unchanged and still needs only NumPy.

## Start it on your own machine (development)

```bash
sh hosted/deploy/start-dev.sh
```

This builds the image from the current commit, starts the database, applies migrations and serves
`http://127.0.0.1:8080` with the development sign-in fixture (seven invented researchers). The fixture
refuses to start when `HELIOS_ENV=production`. Then check the whole flow, with synthetic data:

```bash
python -m hosted.deploy.smoke http://127.0.0.1:8080
```

Stop and remove everything, including the development database:

```bash
sh hosted/deploy/start-dev.sh down
```

## Tests

The tests need PostgreSQL 16 and the packages in `hosted/requirements.txt`. Set
`HELIOS_SUPERUSER_DATABASE_URL` and the four role passwords (see `dev.env.example`); each test file
creates and drops its own database.

```bash
python hosted/tests/test_hosted.py
python hosted/tests/test_pipeline.py
python hosted/tests/test_backup.py
python hosted/tests/test_records.py
python hosted/tests/test_serve.py
python hosted/tests/run_browser.py
```

`run_browser.py` starts the real server on a throwaway database and drives it in Chromium (needs Node
with Playwright). `test_records.py` is the record-correctness scorecard at small sizes: two labs, drafts,
a freeze, outcomes, a correction and a restart, with every answer compared against an expectation worked
out from the uploaded table alone. `test_serve.py` starts the production launcher and checks that small
responses are not delayed.

`run_browser.py` also drives the workspace at `/`: it loads the page, imports a file with its own coded
identifiers, and records every request the tab makes. The check is that nothing but the page and its
`/workspace/...` files is ever fetched, and that no request at all leaves the tab while a case is open.
The public check (`python -m hosted.deploy.smoke`) repeats the file-level part of this against a running
service: every file in the manifest must match its recorded SHA-256, the frame's policy must forbid
connections, and no address may accept a record.

## Measuring it

Each command writes machine-readable results to a directory you name (the timing commands replace a
result with the same label there; the record scorecard refuses to overwrite). They use synthetic cases
and the development sign-in fixture, so they run against a development or benchmark stack, never
production. Results from this repository's own runs, with the method and the misses, are in
`docs/beta/PERFORMANCE.md` and `docs/beta/ACCURACY.md`.

```bash
python -m hosted.bench.latency http://127.0.0.1:8080 --out /tmp/helios-perf --label after --containers helios-app-1,helios-db-1
```

```bash
python -m hosted.bench.coldstart http://127.0.0.1:8080 --container helios-app-1 --out /tmp/helios-perf
```

```bash
python -m hosted.bench.browser http://127.0.0.1:8080 --out /tmp/helios-perf
```

```bash
python -m hosted.bench.compare docs/beta/perf/latency-before.json /tmp/helios-perf/latency-after.json
```

```bash
python -m hosted.bench.records --out /tmp/helios-records
```

```bash
python -m hosted.bench.balance http://127.0.0.1:8080 --container helios-app-1 --out /tmp/helios-perf
```

The last one shows how evenly the two web processes share ten connections. They do not share them evenly,
and that is why ten-user timings of one image differ from run to run; `docs/beta/PERFORMANCE.md` has the
numbers and what would fix it.

`compose.bench.yml` runs the production command (two worker processes) on the loopback address for these
measurements; set `HELIOS_RATE_PER_MINUTE` high in its env file or the per-person limit refuses the load.

## Production: one dedicated virtual machine

The documented target is a single Linux VM that runs nothing else, with Docker Engine and the compose
plugin, a DNS name, and ports 80 and 443 open. The compose file caps the services at 6 CPU-shares and
5 GB of memory in total; a machine with 4 vCPU, 8 GB of memory and 80 GB of disk fits it. No managed
service, load balancer, object store or autoscaling group is used, so the running cost is the fixed
price of that one machine plus backup storage, and it cannot grow with traffic.

1. Build and tag the image from a reviewed commit, on a build machine or the server:

   ```bash
   python3 vendor/pyodide/fetch.py
   ```

   ```bash
   python3 hosted/deploy/build_context.py /tmp/helios-ctx --runtime vendor/pyodide/runtime
   ```

   ```bash
   docker build -t helios-hosted:$(git rev-parse --short=12 HEAD) /tmp/helios-ctx
   ```

2. Copy `compose.yml`, `Caddyfile`, `production.env.example` and `new_env.py` to the server. Rename the
   example to `production.env`, mode 600, and fill it in, or generate the file as shown below. Configuration is validated at start and the service
   refuses to run if anything is unsafe: a development secret, the sign-in fixture, a plain-HTTP base
   address, a gate that is on without its review reference.

   For a demonstration-only instance the file can be generated, with fresh secrets and a backup key
   (it refuses to overwrite an existing file):

   ```bash
   python3 new_env.py --domain your.domain.example --operator "Your lab" --contact you@your.domain.example --image helios-hosted:TAG --out production.env
   ```

   Sign-in has two accepted shapes. Leave the three `HELIOS_OIDC_*` settings empty for a
   **demonstration-only** instance: the public synthetic demonstration with no accounts and no lab
   workspaces; real data and contributions must then be off, and the pages say that lab workspaces are
   not open. Or fill in all three for an OpenID Connect provider your institution controls. Half a
   sign-in configuration is refused.

   ```bash
   docker compose --env-file production.env run --rm ops python -m hosted.cli check-config
   ```

3. Start:

   ```bash
   docker compose --env-file production.env --profile edge up -d
   ```

4. Check the public address from another machine (Python 3.12 with httpx, in a checkout of this
   repository). It signs nobody in and creates no account: it checks HTTPS, the redirect from plain
   HTTP, the security headers and cookie flags, that the instance is production with no development
   fixture, what the gates say, and walks the demonstration as a visitor. Do not announce the address
   until every step holds.

   ```bash
   python -m hosted.deploy.smoke --public https://your.domain.example
   ```

To rehearse steps 2 to 4 on one machine before a real one exists, with generated secrets and the proxy's
private certificate for `localhost`:

```bash
sh hosted/deploy/rehearse-public.sh
```

That rehearsal is not on the public internet. It does not exercise a public certificate, DNS, the
machine's firewall or a real identity provider.

### Four names: website, Studio, status address and documentation

The same machine can serve the public website and the Studio under separate names:

| Name | Serves |
|---|---|
| `example.org` | the static website built by `website/build.py`; `www.` redirects to it |
| `app.example.org` | the Studio (this service) |
| `api.example.org` | `/healthz`, `/readyz` and `/api/public/status` only; everything else is 404 |
| `docs.example.org` | the website's documentation section |

`compose.sites.yml` swaps the proxy's configuration for `Caddyfile.sites` and mounts the built website
from `./site`. `new_env.py --site-domain example.org` writes the three extra settings and puts the Studio
at `app.`. The application is unchanged: it still sees one origin, its own.

```bash
python3 new_env.py --site-domain example.org --operator "Your lab" --contact you@example.org --image helios-hosted:TAG --out production.env
```

```bash
docker compose --env-file production.env -f compose.yml -f compose.sites.yml --profile edge up -d --wait
```

```bash
python -m hosted.deploy.smoke --sites example.org
```

The check covers the website (headline, primary action, every section, headers, 404 page, redirects),
the documentation address, the status address (three paths answer, everything else refused) and then the
whole demonstration on the Studio. To rehearse it on one machine under `helioslab.localhost`:

```bash
sh hosted/deploy/rehearse-sites.sh
```

The exact steps for a real domain, including DNS records, are in `docs/independence/DOMAIN-SETUP.md`.

The web process is `python -m hosted.serve`: uvicorn with `HELIOS_WEB_WORKERS` processes (2 by default),
listening on `HELIOS_WEB_HOST`:`HELIOS_WEB_PORT` inside the container network. Use this launcher rather
than `uvicorn --workers`: the latter left a 40 ms wait on every small response (measured; the reason is in
`hosted/serve.py`).

To offer the desktop application from the public page, publish `Helios-Studio.zip` yourself and set
`HELIOS_LOCAL_DOWNLOAD_URL` (https only) and `HELIOS_LOCAL_DOWNLOAD_SHA256`. While they are empty the page
says that no download is published; it never shows a link that leads nowhere.

### The four gates

| Setting | Default | Turning it on needs |
|---|---|---|
| `HELIOS_GATE_PUBLIC_DEMO` | on | nothing: synthetic data in a per-visitor sandbox |
| `HELIOS_GATE_REAL_DATA` | off | four review references (institutional, privacy, security, rights), then an operator decision per lab (`hosted.cli lab-data-class`) |
| `HELIOS_GATE_CONTRIBUTIONS` | off | real data on, a contribution-programme review reference, a separate linkage key |
| `HELIOS_GATE_MODEL_PROMOTION` | off | its own review reference, then an operator `promote` of a model that met the registered bar |

`synthetic` is a third value for contributions: it opens the whole workflow for synthetic rehearsal data
on a separate channel that never reaches the public ranking.

## Health, readiness and monitoring

- `/healthz`: the process is up. `/readyz`: the database answers, the schema matches the code, the
  claim library is loaded and `"workspace"` says whether the browser runtime is in the image (`false`
  means `/` redirects to `/demo` until the image is rebuilt with `--runtime`). After a restart the
  process answers `/healthz` in about one second and `/readyz` in about four on the measured machine;
  the first literature searches wait for the library to load (about 2.4 s when ten arrive at once).
  Route traffic on `/readyz`, as the compose file does.
- The worker container reports healthy only while its last pass is recent (`python -m hosted.worker
  alive`), so a stalled worker shows in `docker compose ps` as well as in the monitor.
- Run the monitor from cron every five minutes. It exits non-zero and names each problem: service not
  ready, schema mismatch, no worker pass in the last hour, a failed job, a backup older than 26 hours,
  less than 10% free disk, or a learned model serving while the promotion gate is off. It reads counts
  and times only.

  ```bash
  docker compose --env-file production.env run --rm ops python -m hosted.monitor --backups /var/lib/helios/backups
  ```

- Logs are JSON lines with an allowlist of keys (route template, status, duration, request id, user and
  lab ids). Case data, file names, queries and request bodies are never logged; the tests plant
  recognisable markers and fail if one appears.

## Limits that bound cost and abuse

Per request: 5 MB uploads, 1,000 targets per case, 15 s statement timeout, 5 s lock timeout. Per person:
a request-rate limit per minute, five workspaces. Per workspace: a case quota. Per visitor to the demo:
a sandbox that is cleared after a period without use and lives in memory-backed storage with a fixed
size. Container CPU and memory limits are set in `compose.yml`. The worker trains only offline, never
inside a request.

## Migrations and rollback

```bash
docker compose --env-file production.env run --rm migrate python -m hosted.migrate status
```

```bash
docker compose --env-file production.env run --rm migrate python -m hosted.migrate up
```

There are three steps: 1 creates the workspace schema, 2 the restricted contribution store, 3 one
function that lets the operator role end every session without being able to read the sessions table.

Rolling back the schema one step is destructive for the tables that step created, so it asks for the
target twice:

```bash
docker compose --env-file production.env run --rm migrate python -m hosted.migrate down --to 1 --confirm 1
```

Rolling back the application is a change of image tag: set `HELIOS_IMAGE` in `production.env` to the
previous commit and run `up -d` again. Take a backup first; a schema newer than the code makes
`/readyz` fail rather than serve.

For that to be possible, the previous image has to still exist on the machine, so build it from the
previous package before replacing it and keep that archive. Two builds can be rolled back between when
`python -m hosted.migrate status` reports the same number of steps for both; if the newer one added a
step, going back needs the schema rolled back as well, with the data loss that implies. `rehearse.sh`
with `HELIOS_PREVIOUS_IMAGE` set checks a given pair on a machine of your own before you need it.

Rolling back a served model is one command and always available, including back to binding only:

```bash
docker compose --env-file production.env run --rm ops python -m hosted.cli rollback --channel production --by "your name" --reason "why"
```

## Backup, restore and deletion

Backups are a PostgreSQL dump plus the model directory, encrypted with AES-256-GCM under
`HELIOS_BACKUP_KEY`. Keep that key somewhere other than the server.

```bash
docker compose --env-file production.env run --rm ops python -m hosted.backup create --dir /var/lib/helios/backups
```

```bash
docker compose --env-file production.env run --rm ops python -m hosted.backup expire --dir /var/lib/helios/backups
```

A restore goes into an empty database only (named in `HELIOS_RESTORE_DATABASE_URL`, so it can never be
pointed at the live one by accident), and needs the deletion ledger. The ledger is a small file
the worker keeps outside the database: content-free records of every case deletion, workspace closure
and contribution withdrawal. After the dump is loaded, everything deleted or withdrawn since the backup
was taken is deleted or withdrawn again before the service starts, and all sessions are cleared.

```bash
docker compose --env-file production.env run --rm ops python -m hosted.backup restore --file /var/lib/helios/backups/NAME.backup --ledger /var/lib/helios/ledger/deletion-ledger.json
```

Backups expire after `HELIOS_BACKUP_DAYS` (35 by default); the privacy and deletion pages quote the
configured value. `hosted/tests/test_backup.py` runs the full create, tamper, restore and replay cycle
against a real PostgreSQL.

## Operator commands

```bash
docker compose --env-file production.env run --rm ops python -m hosted.cli report
```

`report` (counts by dataset, exclusions by reason, drift, models, evaluations), `authorizations`,
`verify-authorization`, `revoke-authorization`, `lab-data-class`, `receipts`, `accept`, `reject`, `pass`
(one worker pass now), `shadow`, `promote`, `rollback`, `serving`, `end-sessions` (everyone signs in
again; the incident runbook says when). Every action is written to the audit trail with the operator's
name and reason.

```bash
docker compose --env-file production.env run --rm ops python -m hosted.cli end-sessions --by "your name" --reason "why"
```

Changing `HELIOS_SECRET_KEY` does not end researcher sessions: they are stored as hashes in the database
and are not derived from that key. Use `end-sessions`.

## The standalone packages

For a machine that will not have this repository. There are two modes, and for the application alone
the first is the one to use.

### Application only (the research application, no website)

```bash
python3 hosted/deploy/make_package.py --app-only --out Helios-Studio-App-Deploy.zip
```

It unpacks to one directory and holds only what one application host needs: the image build context
including the pinned browser runtime, `compose.yml`, `Caddyfile`, `new_env.py`,
`production.env.example`, the public check, this guide as `OPERATIONS.md`, a `README.md` with the exact
deploy and rollback commands, `THIRD-PARTY-NOTICES.txt`, a `VERSION` naming the source commit, a
`MANIFEST.json` and a `SHA256SUMS` for every file. It carries no website, no four-name layout, no
Lovable asset, no credential, no QA answer, no pilot file, no evaluation record and no model bundle.
The marketing site is managed separately and nothing here touches it.

Rehearse the unpacked directory before trusting it. From inside the extraction:

```bash
sh rehearse.sh
```

That checks every file against `SHA256SUMS`, builds the image from the context, proves the service
refuses to start with no settings and with the real-data gate on without a review reference, generates
settings for `localhost`, starts `db`, `app`, `worker` and `edge`, waits for health, runs the public
check over HTTPS against the Caddy certificate, restarts the application, rolls back to the previously
tagged image and then removes every container, volume and generated file. It reports
`REHEARSAL: PASSED on this machine only`; it is not a public verification.

### Full package (website and four names)

```bash
python3 hosted/deploy/make_package.py --out Helios-Hosted-Deploy.zip
```

It is built from committed files only and holds the compose files and proxy configurations, the image's
build context, the website already built for the names given (`--site-domain`, `--contact`) with its
sources and builder, the public check, this guide as `OPERATIONS.md`, the release and independence
documents, and a manifest with the source commit and a SHA-256 for every file. It was verified by
unpacking it alone, building the image from its context, starting the four-name layout from its files
and passing its own check (44 of 44 steps) under stand-in names.

## What this package does not do

It does not provision a machine, register a domain, configure your identity provider, send email, or
arrange off-site storage for backups. It makes no compliance claim: the gates exist so that real data,
contributions and model promotion stay closed until the reviews that decide those questions are done.
