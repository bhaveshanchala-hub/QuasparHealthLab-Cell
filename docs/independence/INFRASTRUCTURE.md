# Independent infrastructure for Helios Lab

Helios Lab runs on nothing that belongs to Quaspar. This page states what was checked, what Helios Lab
has to open in its own name, and how each part of the service maps onto it. Nothing here has been
provisioned or purchased. Costs are in `COSTS.md`; the domain steps are in `DOMAIN-SETUP.md`; the
repository move is in `REPOSITORY-MIGRATION.md`.

## What was checked, and what that can and cannot show

Checked on 2026-12-19, in this repository only:

| Question | Finding |
|---|---|
| Does any code, configuration or workflow name a Quaspar host, API, database or account? | No. `git grep -iE 'quaspar\.com|helios\.quaspar'` returns nothing. |
| Does CI use a stored credential? | No. No workflow reads a repository or organisation secret. CI builds, tests and scans with public tools only. |
| Which hosts does the running software contact? | The hosted service: its own database and, when sign-in is configured, the OpenID Connect provider the operator names. The desktop application and the website: none. The remaining addresses in the code are loopback, documentation examples (`example.org`, the proposed `helioslab.bio` names in help text), `python.org` in an installation message, this repository's address on GitHub, and two that are identifiers rather than connections (the SVG namespace and the font licence's address). |
| Does the service need a managed cloud product? | No. One virtual machine with Docker. The database, proxy, worker and backups run in containers on it. |
| Are there credentials in the repository? | No production credential. `hosted/deploy/dev.env` holds development-only values for a loopback database; production refuses to start with them. |

This is an audit of the repository. It cannot see accounts outside it. Whoever holds them must confirm
the items under “Outside the repository” below.

## What Helios Lab opens in its own name

Each line is an account or a decision for the owner. None is shared with any other organisation.

| Part | What it is here | What to open or decide |
|---|---|---|
| Cloud account and billing | One virtual machine (4 vCPU, 8 GB, 80 GB, Docker, ports 80 and 443). | A provider account in the company's name, paid by the company, with two-factor sign-in and a second administrator. |
| Database | PostgreSQL 16 in a container on that machine, on a private container network, with five separate roles (owner, application, worker, operator, and the PostgreSQL superuser). | Nothing to buy. It is created empty on first start. No data is imported from anywhere. |
| Authentication | The public demonstration has no accounts. Lab workspaces use OpenID Connect against a provider the operator controls. | For the demonstration: nothing. For lab workspaces later: an identity provider tenant in the company's name. The development sign-in fixture is refused in production. |
| Storage | Docker volumes on the machine: database, models, contribution ledger, backups, certificates. | Off-machine storage for encrypted backups, in the company's name (an object-storage bucket, or a second disk at another provider). |
| Secrets | `new_env.py` generates every secret into `production.env` on the server (mode 600). The file is never committed. | A company password manager for the copy of the backup key and the provider logins. Without the backup key a backup cannot be read. |
| Monitoring | `/healthz`, `/readyz`, `hosted.monitor` from cron every five minutes, JSON logs with an allowlist of fields. | An outside check of `https://api.<domain>/readyz` and somewhere for the monitor's failures to go (an email address or a pager) owned by the company. |
| Deployment pipeline | The image is built from a committed revision (`build_context.py`), tagged with its commit, started with `docker compose`, and checked with `hosted.deploy.smoke`. CI runs the same build and a full local rehearsal. | CI runs in whichever GitHub organisation holds the repository. After the move it runs in Helios Lab's. No deployment is automatic: a person starts each one. |
| Research-data governance | Four gates. The public demonstration is on. Real hosted data, contributions and model promotion are off and each needs a recorded review before the software will turn it on. Policies are in `docs/beta/MODEL-AND-DATA-USE.md`, `DATA-FLOW.md`, `RIGHTS-AUDIT.md` and `INCIDENT-RUNBOOK.md`. | Named people at Helios Lab for: data protection contact, security contact, the reviewer who signs each gate, and the removal-request address. The policies name roles; the company fills them. |
| GitHub organisation and repository | Today: a personal account, repository `QuasparHealthLab-Cell`. | A Helios Lab organisation, and the move in `REPOSITORY-MIGRATION.md`. |
| Domain and mail | Proposed: `helioslab.bio` with `app.`, `api.` and `docs.`. | Registration in the company's name, DNS at a provider the company controls, and a public contact mailbox on the domain. |

## How the parts are separated on the machine

- The database is reachable only on the internal container network; no port is published.
- The application role cannot read the contribution store; the worker and operator roles are separate.
- The edge proxy is the only container on the outward network. It serves the website as static files
  and passes only the application's own paths through.
- The status host (`api.`) answers three read-only paths and refuses everything else.
- Backups are encrypted before they leave the database container's volume.

## Outside the repository: for the owner to confirm

These cannot be verified from here.

1. No Quaspar cloud project, DNS zone, mailbox, analytics property, error tracker or payment method is
   attached to anything Helios will use.
2. No person keeps access to Helios through a Quaspar single sign-on or a shared password vault.
3. Data: the repository holds public datasets' derived records and synthetic examples. If any licensed
   file (for example a study workbook kept outside Git in `.data-cache/`) was obtained under an agreement
   in Quaspar's name, the agreement decides whether Helios Lab may use it. This needs a person to read
   the agreement.
4. Intellectual property: who owns the code and the name, and the wording of the licence's copyright
   line. See “Decisions for the owner” in `BRAND.md`.

## Order of work once authorised

1. Create the GitHub organisation; move the repository (`REPOSITORY-MIGRATION.md`).
2. Register the domain and create the contact mailbox (`DOMAIN-SETUP.md`, steps 1 to 3).
3. Open the cloud account; create the one machine (`DOMAIN-SETUP.md`, step 4 onward).
4. Start the demonstration-only instance and run the public check.
5. Set up the off-machine backup and the outside readiness check.
6. Only then announce the address.

Real hosted data, contributions and model promotion stay off through all six steps.
