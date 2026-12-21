# Helios Studio: deployment and rollback

For the application alone, on one machine, under one name of your own such as `app.helioslab.bio`. The
four-address website layout is not used here and is untouched; this is the application-only package.

The package is built from the tracked release commit and carries its own copy of these instructions in
`README.md` and `OPERATIONS.md`. This page records the same sequence plus what was actually rehearsed, so
the two can be compared before anyone spends money.

## What was rehearsed, and what that proves

On this machine, from a clean extraction of the package into an empty directory, with no Git checkout and
no website files present:

| Step | Result |
|---|---|
| `sha256sum -c SHA256SUMS` | 115 of 115 files verified |
| Image built from `image-context` | built |
| Settings refused when they are wrong | refused, with the reason |
| Application started and reported ready | healthy |
| Restart | healthy, database untouched |
| Roll back to a previous image by name | healthy and ready, database untouched |
| Smoke check against the running package over HTTPS | 44 steps, 0 failed |
| The researcher walkthrough against the running package | 15 checks, 0 failed |
| Two visitors at once, and clearing one | 13 checks, 0 failed |
| Teardown | everything removed |

That is evidence the package is complete and the sequence below works. **It is not evidence that a public
address works.** The rehearsal ran under the name `localhost` with a private certificate it generated.

## Build the package

From a checkout of the release commit:

```bash
python3 hosted/deploy/make_package.py --app-only --out Helios-Studio-App-Deploy.zip
```

It prints the commit, the version and the file count, and writes `SHA256SUMS` beside the files inside the
archive. It contains no credentials, no research records, no evaluation data, no QA answers and no model
weights beyond the labelled synthetic demonstrator.

## Deploy

One Linux machine with Docker and the compose plugin — 4 vCPU, 8 GB memory, 80 GB disk is the tested
proposal — ports 80 and 443 reachable, and one DNS record for the application's name pointing at it.

Unpack the archive into an empty directory on the machine, then set the three public facts once. The image
name is read from the package's own `VERSION`, so it always names the commit the package was built from
and cannot fall behind the archive in your hands:

```bash
export APP_HOST=app.helioslab.bio OPERATOR="Helios Lab" CONTACT=studio@helioslab.bio IMAGE=helios-hosted:$(sed -n 2p VERSION | cut -c1-12)
```

```bash
sha256sum -c SHA256SUMS
```

```bash
docker build -t "$IMAGE" image-context
```

```bash
python3 new_env.py --domain "$APP_HOST" --operator "$OPERATOR" --contact "$CONTACT" --image "$IMAGE" --out production.env
```

```bash
docker compose --env-file production.env -f compose.yml --profile ops run --rm ops python -m hosted.cli check-config
```

```bash
docker compose --env-file production.env -f compose.yml --profile edge up -d --wait
```

Then, from another computer:

```bash
cd check && python -m hosted.deploy.smoke --public "https://$APP_HOST"
```

`new_env.py` generates the application's secrets on the machine and writes them into `production.env`
there. They never leave it, and no secret value belongs in a chat message, a commit or a ticket.

The smoke check exits 0 only when every step holds: HTTPS and the redirect from plain HTTP, the security
headers, the four closed gates, the workspace files against their manifest, both evidence revisions and the
What changed? view present in the build, no address that accepts a researcher's record, and the tour with
its intake restrictions, per-visitor isolation and reset. **Until it has passed against the public name,
the address is not verified and must not be given out** — not as a link in the marketing site, not in a
message, not anywhere.

### After it passes

Re-run the two browser checks against the public name, which is what makes the walkthrough evidence rather
than a local rehearsal:

```bash
node tests/browser_workspace.cjs python --base "https://$APP_HOST"
```

```bash
node hosted/tests/browser_visitors.cjs "https://$APP_HOST"
```

## Roll back

This version adds no database migration, so going back is an image change. Keep the previous image on the
machine under its own name — build it from the previous package before you replace it, and keep that
archive — then name it; the database, its volume and `production.env` are untouched:

```bash
sed -i "s|^HELIOS_IMAGE=.*|HELIOS_IMAGE=helios-hosted:PREVIOUS_COMMIT|" production.env && docker compose --env-file production.env -f compose.yml --profile edge up -d --wait
```

`PREVIOUS_COMMIT` is the first twelve characters of the commit in the previous package's `VERSION`. Rolling
back only works between builds whose migrations match; `OPERATIONS.md` says how to tell, and the rehearsal
below checks it for a given pair.

To take the application off the internet at once while keeping its data, stop the proxy:

```bash
docker compose --env-file production.env -f compose.yml --profile edge stop edge
```

Both were exercised in the rehearsal. `OPERATIONS.md` in the package has the rest: monitoring, resource
limits, privacy-conscious logging, backup and restore, migrations and the operator commands.

## What is deliberately not here

* No purchase, no domain registration, no DNS change and no publication. Each needs your approval for the
  specific provider and cost.
* No change to the apex domain, `www`, mail, the Lovable site or any service the company already runs.
* No server-side intake of real research records, no research storage, no contribution path, no model
  promotion and no sign-in: the settings this package generates keep them closed, and the application
  refuses to start if they are switched on without their recorded reviews.
* No local development server exposed to the internet, and no tunnel, preview or session link handed off
  as an address.
