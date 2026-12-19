# Incident runbook

For the operator of a Helios instance. Commands assume the production compose project and
`production.env`. Write down the time of every step. Never paste case data into a ticket or a chat.

## 0. Who decides

| Role | Person | Contact |
|---|---|---|
| Incident lead | not yet named | |
| Privacy contact at the operating institution | not yet named | |
| Security contact | not yet named | |

This table is empty on purpose. An instance must not hold real data until it is filled in; that is
part of the security review the real-data gate asks for.

## 1. Stop the bleeding

| Situation | First action |
|---|---|
| Suspected unauthorised access to a workspace | Close every gate except the demonstration and end all sessions (below). |
| Suspected leak through a contribution | Set `HELIOS_GATE_CONTRIBUTIONS=off`, restart, then hold the affected receipts with `hosted.cli reject`. |
| A served model is suspect | Roll back to binding only (one command, below). |
| The service is being flooded | Stop the edge proxy: `docker compose --env-file production.env stop edge`. The database and data are untouched. |
| Anything you cannot classify | Stop the edge proxy first, investigate second. |
| A rights holder asks for a quoted excerpt to be removed | Acknowledge from the contact address the same day. No switch hides a single excerpt: it is a field of that record in `experiments/evidence-library-2/library.json`, which is built into the image and the desktop download. Remove the quotation from the record, rebuild the image and the download, redeploy. Record the request and the commit. |

End every session (members must sign in again):

```bash
docker compose --env-file production.env run --rm ops python -m hosted.cli end-sessions --by "your name" --reason "incident"
```

Roll the served model back to binding only:

```bash
docker compose --env-file production.env run --rm ops python -m hosted.cli rollback --channel production --by "your name" --reason "incident"
```

Close the real-data and contribution gates: set `HELIOS_GATE_REAL_DATA=off` and
`HELIOS_GATE_CONTRIBUTIONS=off` in `production.env`, then:

```bash
docker compose --env-file production.env up -d app worker
```

## 2. Preserve evidence

Take an encrypted backup before changing anything else. It includes the audit trail.

```bash
docker compose --env-file production.env run --rm ops python -m hosted.backup create --dir /var/lib/helios/backups
```

Save the container logs. They hold route templates, status codes, timings and internal ids only:

```bash
docker compose --env-file production.env logs --no-color --since 72h app worker edge > incident-logs.txt
```

## 3. Find out what happened

The audit trail records who did what and when, with counts and versions but no case content:

```bash
docker compose --env-file production.env run --rm ops python -m hosted.cli report
```

Questions to answer, in this order: which accounts acted; which labs were touched; which cases were
read, exported or deleted; whether any contribution was submitted, accepted or used in a snapshot;
whether a model changed channel. Row-level security means one account cannot have read another lab's
rows through the application; if the database itself was reached with the owner or superuser role,
assume every workspace is affected.

## 4. Rotate

| Secret | Effect of rotating |
|---|---|
| `HELIOS_SECRET_KEY` | Public-demonstration sandboxes are abandoned (visitors start a fresh one). **It does not end researcher sessions**: those are stored hashed in the database and are not keyed by this secret. To end them, run `hosted.cli end-sessions` (section 1). With the contribution gate in its synthetic rehearsal setting the linkage key is derived from this secret, so rehearsal receipts stop matching; with the gate on, a separate `HELIOS_LINKAGE_KEY` is required and is unaffected. |
| Database role passwords | Run the migrate service again with the new values, then restart. |
| OIDC client secret | Rotate at the identity provider, update `production.env`, restart. |
| `HELIOS_BACKUP_KEY` | Old backups still need the old key. Keep it until they expire. |
| `HELIOS_LINKAGE_KEY` | Do not rotate casually: withdrawal finds a lab's records through it. Rotate only with a plan to re-key. |

## 5. Tell people

Who must be told, and how fast, depends on the data involved and the agreements in force. The
software cannot decide that. The privacy contact decides, using the answers from step 3. Labs are
reachable through the email addresses their identity provider supplied at sign-in.

## 6. Recover

Restore goes into an empty database, never over the live one, and replays every deletion and
withdrawal recorded since the backup:

```bash
docker compose --env-file production.env run --rm ops python -m hosted.backup restore --file /var/lib/helios/backups/NAME.backup --ledger /var/lib/helios/ledger/deletion-ledger.json
```

Before reopening: `/readyz` answers, the monitor exits zero, the smoke check passes against a
synthetic lab, and the gates are where the incident lead wants them.

## 7. Afterwards

Write what happened, what was affected, what was done and what changes. Add a test that would have
caught it. If a model was fitted on data that should not have been used, it cannot be promoted without
a refit; the promotion command already refuses when a withdrawn record is in the training snapshot.

## What has been rehearsed

| Step | Rehearsed? | Where |
|---|---|---|
| Model rollback | Yes, automated | `hosted/tests/test_pipeline.py` test 10 |
| Backup, tamper detection, restore, deletion replay | Yes, automated, against PostgreSQL | `hosted/tests/test_backup.py` |
| Gate off refuses the workflow | Yes, automated | `hosted/tests/test_pipeline.py` test 1 |
| End all sessions | Yes, automated | `hosted/tests/test_hosted.py` |
| A real incident with people | No | |
| Removing an excerpt at a rights holder's request | No | |
| Notification of labs | No | |
