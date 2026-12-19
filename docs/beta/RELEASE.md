# Release decision

Five things that could be released, decided separately. Nothing in this repository is deployed. There is
no public address, and "running" below means a container on the development machine.

Branch `claude/helios-research-beta`. Written 2026-12-18; quotation decision recorded 2026-12-19.

## Decision table

| | What works today | Evidence | What blocks it | Owner | Decision |
|---|---|---|---|---|---|
| **Public synthetic beta** | A visitor opens a synthetic case with no account, edits and compares a draft, asks the literature, exports; a second visitor sees none of it; methods, limitations, privacy, deletion, formats and contact pages | browser test (24 checks), smoke check of the production container (29 steps), `test_02`, `test_03`, record scorecard | 1. Approval of a host, a domain and the cost. 2. A real contact address and operator name on the pages. 3. A first start behind real TLS, never yet done. (The quotation question was decided on 2026-12-19: the excerpts stay, see `RIGHTS-AUDIT.md`.) | Project owner (1–2), engineering (3) | **Hold until a host is approved.** The software is ready to deploy |
| **Local application** | Private, offline desktop Studio: import, evidence, drafts, version comparison, literature, export. Needs Python 3.12 and NumPy only | package check (build, manifest, clean install, launch); desktop tests; local record scorecard 23,790 checks, 0 defects; three-system CI below | Nothing is code-signed, so Windows or macOS may warn on first start. A public download needs somewhere to be published | Project owner | **Release to named collaborators. Publish the download** together with the public site |
| **Hosted real-data workspace** | Private labs with roles, import with row and field errors, drafts, freeze, outcomes with versioned corrections, export, deletion, encrypted backup and restore; tenant separation | `test_hosted` (17), `test_backup` (2), hosted record scorecard 27,183 checks, 0 defects, across two labs and a restart | No institutional, privacy, security or rights review exists. No real identity provider has been connected. Privacy and security contacts are not named. No independent security test. It has never held real data | Operating institution; project owner | **Hold.** The gate is off and the service refuses to start with it on unless four review references are set |
| **Research contribution programme** | Optional "Contribute reviewed results", authorisation on file, second-person review, allowlisted fields, quarantine, operator decision, withdrawal | `test_pipeline` (13), `test_14`; rehearsed with three synthetic labs | Depends on real data being open. Needs a programme review, real authorisations from labs, and a separately held linkage key | Operating institution; project owner | **Hold.** Gate off |
| **New learned model** | Offline fitting from a frozen snapshot, shadow evaluation, a promotion bar, one-command rollback. Shown only on a synthetic rehearsal channel | `test_06` to `test_11` (pipeline). Real status: "insufficient data" | There is no eligible contributed data. The only learned ranker ever evaluated missed its registered bar (22 of 80 against 20 of 80, +2.5 points, interval −2.5 to +7.5). A new model needs new eligible outcomes and a pre-registered evaluation that clears +5 points with the whole paired 95% interval above zero | Project owner | **Hold.** Binding only stays the order |

## What remains before a public launch

In the order they block.

1. **Decide where it runs and approve the cost.** One small virtual machine and a domain. Nothing was
   provisioned.
2. ~~Decide the quotation question.~~ **Decided 2026-12-19 by the project owner: the public
   demonstration keeps the 1,582 short excerpts from abstracts, each shown with its citation.** This is
   the owner's decision to proceed. It is not a legal review, and no publisher's terms were checked
   (`RIGHTS-AUDIT.md`). No code changed.
3. **Put real names on the pages**: operator name, contact address, and the privacy and security contacts
   in the incident runbook.
4. **First deployment behind TLS**, then the smoke check and the monitor against the real address. The
   Caddy configuration has never met a real certificate.
5. **Write the third-party notices file** and confirm the reading of the psycopg licence
   (`RIGHTS-AUDIT.md`).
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
| Hosted tests: workspace 17, pipeline 13, backup 2, launcher 1, record scorecard 1 | pass, locally, on the upgraded dependencies |
| Hosted browser test, 24 checks | pass, locally |
| Production container built from the commit, started with one command, smoke check | pass, 29 steps, on the image built from `5817c9f` (`perf/smoke-release-image.json`) |
| Record-correctness scorecards | 50,973 checks, 0 defects |
| Dependency vulnerability scan, hosted requirements | 30 advisories in 3 packages found, upgraded, now clean (`audit/`) |
| Dependency licences | listed in `RIGHTS-AUDIT.md` |
| CI on this branch, commit `5817c9f` | all three workflows pass: `hosted` (service tests, hosted browser test, image build, image-contents check, end-to-end check, operator commands), `unit-tests`, and `vaccine-pilot-install` on Windows, macOS and Linux (Studio tests, desktop browser tests, package build, clean install and launch). The commit that adds these documents changes no code |
| Container image scan (trivy 0.58.1, `audit/image-scan.json`) | first scan: 2 high-severity findings with published fixes in base-image packages (`login`, `passwd`), 1 medium (`dpkg`), 6 in the bundled `pip`. Image build changed and rebuilt (scanned again at `5817c9f`). Now: 0 critical, 0 high, 0 findings with a published fix, 0 in Python packages; 58 medium and low findings remain in Ubuntu 24.04 packages for which Ubuntu has published no fix. Severities are the scanner's, not independently verified |
| Secrets inside the image | 1 match: a sample token printed in PyJWT's own documentation file. Not a credential |
| Secrets in the repository (same scanner, all 760 tracked files and these documents) | 0 matches |
| Published development secrets in production | the example file claimed production refuses its secrets; only one built-in default was refused. Fixed with a test: the configuration check and the one-time database set-up now refuse each example secret by name. Confirmed in the container: `check-config` exits with the refusals |

Not run, and not reported as passed:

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
2. Fill `production.env`: real secrets, domain, contact and operator name; the three gates after the
   demo stay `off`.
3. `check-config` passes.
4. Start with the `edge` profile; `/readyz` answers over HTTPS.
5. Run the smoke check against the public address. It must pass every step.
6. Take a backup and restore it into an empty database once.
7. Put the monitor on a five-minute schedule and confirm an alert reaches a person.
8. Record the address, the image tag and the time. Only then call it live.

Rolling back: set `HELIOS_IMAGE` to the previous tag and start again. Schema rollback, model rollback and
restore are in `hosted/deploy/README.md`.

## The single most important remaining action

**Approve a host, a domain and the cost for the public synthetic demonstration.** The quotation question
was decided on 2026-12-19 (the excerpts stay). Everything else on the synthetic beta is built and tested;
where it runs and what it costs is not software's decision to make.
