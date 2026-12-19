# Release decision

Five things that could be released, decided separately. Nothing in this repository is deployed. There is
no public address, and "running" below means a container on the development machine.

Branch `claude/helios-research-beta`. Written 2026-12-18; quotation decision and host approval recorded 2026-12-19;
Helios Lab's independence, website and four-address layout added 2026-12-19.

## Decision table

| | What works today | Evidence | What blocks it | Owner | Decision |
|---|---|---|---|---|---|
| **Public synthetic beta** | A visitor opens a synthetic case with no account, edits and compares a draft, asks the literature, exports; a second visitor sees none of it; methods, limitations, privacy, deletion, formats and contact pages | browser test (24 checks), smoke check of the production container (29 steps), `test_02`, `test_03`, record scorecard | The owner approved one small virtual machine and a domain on 2026-12-19. Nothing is provisioned yet: 1. The machine and the domain have to be created in the owner's own provider account; no provider credentials exist in the development environment. 2. An operator name and a public contact address for the pages. 3. A first start behind a public certificate, never yet done (rehearsed locally with a private certificate: `perf/public-rehearsal.json`). (The quotation question was decided on 2026-12-19: the excerpts stay, see `RIGHTS-AUDIT.md`.) | Project owner (1–2), engineering (3) | **Approved for the synthetic demonstration only; not yet deployed.** No price was obtained |
| **Local application** | Private, offline desktop Studio: import, evidence, drafts, version comparison, literature, export. Needs Python 3.12 and NumPy only | package check (build, manifest, clean install, launch); desktop tests; local record scorecard 23,790 checks, 0 defects; three-system CI below | Nothing is code-signed, so Windows or macOS may warn on first start. A public download needs somewhere to be published | Project owner | **Release to named collaborators. Publish the download** together with the public site |
| **Hosted real-data workspace** | Private labs with roles, import with row and field errors, drafts, freeze, outcomes with versioned corrections, export, deletion, encrypted backup and restore; tenant separation | `test_hosted` (17), `test_backup` (2), hosted record scorecard 27,183 checks, 0 defects, across two labs and a restart | No institutional, privacy, security or rights review exists. No real identity provider has been connected. Privacy and security contacts are not named. No independent security test. It has never held real data | Operating institution; project owner | **Hold.** The gate is off and the service refuses to start with it on unless four review references are set |
| **Research contribution programme** | Optional "Contribute reviewed results", authorisation on file, second-person review, allowlisted fields, quarantine, operator decision, withdrawal | `test_pipeline` (13), `test_14`; rehearsed with three synthetic labs | Depends on real data being open. Needs a programme review, real authorisations from labs, and a separately held linkage key | Operating institution; project owner | **Hold.** Gate off |
| **New learned model** | Offline fitting from a frozen snapshot, shadow evaluation, a promotion bar, one-command rollback. Shown only on a synthetic rehearsal channel | `test_06` to `test_11` (pipeline). Real status: "insufficient data" | There is no eligible contributed data. The only learned ranker ever evaluated missed its registered bar (22 of 80 against 20 of 80, +2.5 points, interval −2.5 to +7.5). A new model needs new eligible outcomes and a pre-registered evaluation that clears +5 points with the whole paired 95% interval above zero | Project owner | **Hold.** Binding only stays the order |

## Helios Lab as an independent company

Since 2026-12-19 Helios Lab is an independent company, separate from the organisation the repository is
still named after, with Helios Studio as its product and `helioslab.bio` as the proposed name. What exists for that, all in this repository and none of it live:

| | State | Where |
|---|---|---|
| Names people read | Helios Lab and Helios Studio throughout; recorded identifiers, the licence and frozen records untouched | `docs/independence/BRAND.md` |
| Public website | Built and tested: eight sections, the Studio's own sphere, “Launch Studio” as the primary action | `website/` |
| Four addresses on one machine | Website, `app.` (Studio), `api.` (status only), `docs.`: rehearsed locally, 44 of 44 steps | `hosted/deploy/`, `perf/sites-rehearsal.json` |
| Own infrastructure | The repository depends on no outside production resource; what to open in the company's name is listed | `docs/independence/INFRASTRUCTURE.md` |
| Repository move | Planned, with a check that every recorded commit and file hash survives; not carried out | `docs/independence/REPOSITORY-MIGRATION.md` |
| Domain | Exact DNS records and server commands; nothing registered | `docs/independence/DOMAIN-SETUP.md` |
| Running cost | About $200 to $1,100 in the first year depending on the provider; estimates to confirm at checkout | `docs/independence/COSTS.md` |

## What remains before a public launch

In the order they block.

0. **Company matters that no code can settle** (new with the change of direction): register
   `helioslab.bio` (availability not checked); create the GitHub organisation and move the repository;
   decide the wording of the licence's copyright line and confirm who owns the code and the name;
   confirm that no account, agreement or licensed file Helios relies on is held in another
   organisation's name.

1. ~~Decide where it runs and approve the cost.~~ **Approved 2026-12-19 by the project owner: one small
   virtual machine and a domain, for the public synthetic demonstration only.** The approval does not
   cover real data, contributions or model promotion; those gates stay off. Nothing is provisioned: the
   machine and the domain have to be created in the owner's provider account, which the development
   environment cannot reach. No price was obtained here.
2. ~~Decide the quotation question.~~ **Decided 2026-12-19 by the project owner: the public
   demonstration keeps the 1,582 short excerpts from abstracts, each shown with its citation.** This is
   the owner's decision to proceed. It is not a legal review, and no publisher's terms were checked
   (`RIGHTS-AUDIT.md`). No code changed.
3. **Put real names on the pages**: operator name, contact address, and the privacy and security contacts
   in the incident runbook.
4. **First deployment behind TLS**, then `smoke --public` and the monitor against the real address. The
   Caddy configuration has never met a public certificate. It was rehearsed on one machine with the
   production settings, no sign-in, generated secrets and the proxy's private certificate for
   `localhost`: 24 of 24 steps (`perf/public-rehearsal.json`). That rehearsal does not exercise DNS, a
   public certificate, a firewall or the real machine.
5. ~~Write the third-party notices file.~~ **Done 2026-12-19**: generated into the image at build time
   (`RIGHTS-AUDIT.md`). Still open: someone with authority confirms the reading of the psycopg licence.
6. **Have someone independent test the security** before any real data. The tests here were written by
   the same hands as the code.
7. **For real data only**: the four reviews, a real identity provider, off-site backup storage and a
   restore drill on the real machine.

Not blocking the synthetic beta, but owed:

- **No human has evaluated this product.** The researcher pilot is prepared, unregistered and unrun.
- **The literature search has no measured accuracy.** No human-reviewed key exists and none was generated.
- **Ten-user latency varies run to run** because the two web processes share connections unevenly
  (`PERFORMANCE.md`). Every goal is still met.
- **1,000-target cases are slow in the page**: about 0.2 s per draft edit.

## Checks run for this decision

| Check | Result |
|---|---|
| Desktop tests: Studio, ranking, drafts, research, evaluation, scorecard, vaccine case, pilot | pass, locally |
| Desktop browser test | pass, locally |
| Desktop package: build, manifest, install into an empty environment, launch | pass, locally on Linux and in CI on Windows, macOS and Linux |
| Hosted tests: workspace 19, pipeline 13, backup 2, launcher 1, record scorecard 1 | pass, locally, on the upgraded dependencies |
| Hosted browser test, 24 checks | pass, locally |
| Production container built from the commit, started with one command, smoke check | pass, 29 steps, on the image built from `5817c9f` (`perf/smoke-release-image.json`) |
| Record-correctness scorecards | 50,973 checks, 0 defects |
| Dependency vulnerability scan, hosted requirements | 30 advisories in 3 packages found, upgraded, now clean (`audit/`) |
| Dependency licences | listed in `RIGHTS-AUDIT.md` |
| CI on this branch, commit `5817c9f` | all three workflows pass: `hosted` (service tests, hosted browser test, image build, image-contents check, end-to-end check, operator commands), `unit-tests`, and `vaccine-pilot-install` on Windows, macOS and Linux (Studio tests, desktop browser tests, package build, clean install and launch). The commit that adds these documents changes no code |
| Container image scan (trivy 0.58.1, `audit/image-scan.json`) | first scan: 2 high-severity findings with published fixes in base-image packages (`login`, `passwd`), 1 medium (`dpkg`), 6 in the bundled `pip`. Image build changed and rebuilt (scanned again at `5817c9f`). Now: 0 critical, 0 high, 0 findings with a published fix, 0 in Python packages; 58 medium and low findings remain in Ubuntu 24.04 packages for which Ubuntu has published no fix. Severities are the scanner's, not independently verified |
| Secrets inside the image | 1 match: a sample token printed in PyJWT's own documentation file. Not a credential |
| Secrets in the repository (same scanner, all 760 tracked files and these documents) | 0 matches |
| Production without an identity provider | the approved public demonstration needs no sign-in, but production refused to start without one. Fixed with a test written first: production accepts either no sign-in settings (demonstration only; real data and contributions must be off) or a complete https configuration, and refuses anything in between. The pages then say lab workspaces are not open |
| Rehearsal of the first public start (`hosted/deploy/rehearse-public.sh`) | pass, 24 of 24 steps, locally: production settings from `new_env.py`, no sign-in, behind the TLS proxy with a private certificate; TLS verified against that certificate, plain HTTP redirected, cookie flags, no development fixture, gates, demonstration as a visitor. Not a public deployment |
| Published development secrets in production | the example file claimed production refuses its secrets; only one built-in default was refused. Fixed with a test: the configuration check and the one-time database set-up now refuse each example secret by name. Confirmed in the container: `check-config` exits with the refusals |

Added on 2026-12-19, at `e947668`:

| Check | Result |
|---|---|
| Brand and provenance guard (`tests/test_brand.py`, `docs/independence/check_provenance.py`) | pass: 8 tests; 12 commits named in records all present; 92 hash-bound files unchanged, compared against a baseline built from the commit before the rename |
| All Python test files in `tests/` after the rename | 82 of 82 pass, and `tests/check_pilot.py`, locally. In the last full run the brand guard failed once on a sentence in this document, which was reworded; the guard then passed |
| Desktop browser tests and the package check (build, manifest, clean install, launch) | pass, locally |
| Hosted tests (workspace 21, pipeline, backup, launcher, record scorecard) and hosted browser test | pass, locally |
| Website: file-level tests (16) and browser test at desktop and phone widths | pass, locally |
| Four-name rehearsal (`hosted/deploy/rehearse-sites.sh`) | pass, 44 of 44 steps, locally, with the proxy's private certificates. Pages then opened in Chromium through the proxy: no console error, the policy blocks nothing the pages need, “Launch Studio” lands on the Studio |
| Older research-workspace browser walkthroughs (`tests/*.mjs`), on the commit before the rename and after it | two of four pass on both (`workspace_walkthrough`, `published_walkthrough`); **two of four fail on both** (`gene_response`, `research_beta`: a five-minute wait runs out). Same result before and after, so the rename is not the cause; the cause was not investigated further and they are not fixed |

Not run, and not reported as passed:

- Anything on `helioslab.bio`: the name is not registered. No DNS record, public certificate, mail
  record or firewall was exercised.
- The repository move.

- Any deployment, any real TLS certificate, any real identity provider.
- Any test with real data.
- An independent security review or penetration test.
- A load test beyond fifty users or longer than a few minutes.
- The older research workspace's own requirements (`requirements-workspace.txt`, not used by Studio or
  the hosted service) carry one advisory in duckdb 1.4.1, about database-file encryption, which that
  workspace does not use. It was left as it is.

## Release checklist

For the public synthetic beta, on the day.

1. Build the image from a reviewed commit and tag it with the commit.
2. Create `production.env` with `hosted/deploy/new_env.py` (fresh secrets, domain, contact and operator
   name, no sign-in; the three gates after the demo are `off`). Copy the backup key off the server.
3. `check-config` passes.
4. Start with the `edge` profile; `/readyz` answers over HTTPS.
5. Run `python -m hosted.deploy.smoke --public https://the.address` from another machine. It must pass
   every step.
6. Take a backup and restore it into an empty database once.
7. Put the monitor on a five-minute schedule and confirm an alert reaches a person.
8. Record the address, the image tag and the time. Only then call it live.

Rolling back: set `HELIOS_IMAGE` to the previous tag and start again. Schema rollback, model rollback and
restore are in `hosted/deploy/README.md`.

## The single most important remaining action

**Register `helioslab.bio` and create the approved machine in the company's own accounts, and say what
contact address the public pages should carry.** Then `docs/independence/DOMAIN-SETUP.md` is the whole
procedure. The host was approved on 2026-12-19, but the development
environment has no provider credentials, so it cannot create a machine or register a domain, and it did
not price one. Needed: one Linux machine (4 vCPU, 8 GB of memory, 80 GB of disk, Docker with the compose
plugin, ports 80 and 443 open), a domain name with a DNS record pointing at it, an operator name and a
public contact address. With those, the first start is steps 1 to 8 of the checklist above.
