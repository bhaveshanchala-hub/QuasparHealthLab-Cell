# Progress checklist

Against the seven sections of the implementation brief. **Done** means built and covered by a test or a
measurement that was run. **Partly** and **Not done** say exactly what is missing. Nothing is marked done
on the strength of a plan.

Branch `claude/helios-research-beta`, started from `3495dbb`. Updated 2026-12-19 (section 8 added).

## 1. Ground rules

| | Status | Evidence |
|---|---|---|
| Kit extracted, both documents read, four patches applied first, one commit each | Done | `a8aa906`, `dc41c6c`, `8a8d60a`, `67f79f0` |
| New branch from the tested head; separate reviewable commits | Done | `git log 3495dbb..claude/helios-research-beta` |
| PR #30 kept a draft and untouched | Done | still draft, head still `3495dbb` |
| No merge, no deployment, no spending, no invitations, no published data | Done | nothing left the development machine except pushes to this branch |
| Pilot not registered; its record untouched | Done | no file under `experiments/` differs from `3495dbb` |
| Evaluation scripts write to fresh paths; no earlier result overwritten | Done | scorecards refuse an existing output file |

## 2. Three working paths

| | Status | Evidence or gap |
|---|---|---|
| **Public demonstration**: synthetic case, no account | Done | browser test, smoke check |
| A fresh visitor cannot see another visitor's work | Done | `test_03`; second browser context in the browser test |
| Sample, file template, formats, methods, limitations, privacy, deletion, contact | Done | smoke check requests every link on the page |
| No fake links or mock responses | Done | the download link appears only when an operator has published a file (`test_01b`) |
| Served on a public HTTPS address | **Not done** | never deployed; the TLS configuration has not met a real certificate |
| **Local application** stays private and offline | Done | loopback restrictions in `src/workspace.py` unchanged; package installs and starts in an empty environment |
| Ordinary local use never starts a contribution | Done | the desktop application contains no contribution code |
| Simpler Windows and macOS instructions | Done | start text in the ZIP; `/about/local` |
| Desktop package checked on Windows, macOS and Linux | Done | passes here on Linux and in CI on all three systems at `5817c9f` |
| **Hosted workspace**: sign in, private lab, import with row and field errors, evidence, save, reopen after restart, freeze, outcomes, export, delete | Done | `test_05`, `test_08`, `test_10`, `test_11`; browser test; record scorecard through a restart |
| Local or hosted location shown on the page | Done | browser test |
| Drafts separate from immutable freezes | Done | `test_11` |
| Outcomes attach whole or not at all; corrections need a reason and make a new version | Done | `test_11`; record scorecard |
| Exposure history and blind views through every endpoint, export and restart | Done | record scorecard category "blinded outcomes": 0 defects |
| Two labs with identical local identifiers stay separate | Done | `test_05`; smoke check; record scorecard |
| Four independent gates; real data and contributions off by default | Done | `test_01` (hosted and pipeline) |
| Sphere, restrained colours, centred upload, collapsible history, draft editing, version comparison, provenance, reduced motion, Advanced tools | Done | browser tests, desktop and hosted |
| Keyboard access, visible focus, labels, 360 px and desktop | Done | browser tests |

## 3. Hosted boundary

| | Status | Evidence or gap |
|---|---|---|
| Separate web entry point with an explicit route list | Done | `test_02`: only listed routes answer |
| Developer server, CLI, coordinator tools and file paths not exposed | Done | the image build refuses `src/workspace.py`, tests and research records |
| No scoring logic in the browser | Done | the page renders what the server describes |
| ASGI service, PostgreSQL, migrations with rollback, OIDC sessions, separately permissioned worker | Done | `test_04`, `test_12`; three migrations, each with a down step |
| One-command container start; development sign-in and every published example secret refuse to start in production | Done | `start-dev.sh`; `test_01` (the example secrets were not refused until `f839aaf`) |
| New dependencies kept out of the desktop package | Done | package check fails if anything but NumPy is needed |
| One documented deployment target, health and readiness, migration and rollback commands | Done | `hosted/deploy/README.md` |
| Encrypted backup and a tested restore, with later deletions replayed | Done | `test_backup` |
| Cost limits and monitoring | Done | fixed resource limits in `compose.yml`; `hosted.monitor` |
| Membership and role checked on every read, write, export, job, search and download | Done | `test_05`, `test_06`, `test_07` |
| Sessions, CSRF, content policy, secrets, audit trail, upload limits, quotas, timeouts | Done | `test_04`, `test_07`, `test_12b` |
| TLS | Partly | Caddy configuration written; not run against a real domain |
| Bad batches refused whole: unknown fields, duplicates, malformed values, wrong patient or specimen, sequences, identifiers, reports, invalid units | Done | `test_08`; record scorecard "refused inputs" |
| States that a file check cannot establish de-identification | Done | formats and limitations pages; shown beside the check |
| Case data, queries, file names, identifiers, notes and request bodies kept out of logs | Done | `test_13` plants markers and searches the logs |
| No analytics, third-party calls or crash reporting | Done | none exists in the code; the content policy blocks other origins |
| Retention, deletion, backup expiry, deletion replay on restore | Done | `test_backup`; worker pass |
| Data-flow diagram, incident runbook, privacy notice matching the implementation | Partly | written; the runbook's privacy and security contacts are not yet named |
| No blanket compliance claim | Done | pages and guide state what was and was not reviewed |
| Distribution rights audited | Partly | `RIGHTS-AUDIT.md`; the quotations were kept by the project owner's decision on 2026-12-19, without a rights review; the third-party notices file and the psycopg licence reading are still open |
| No test answers, licensed weights or unrelated datasets in public assets | Done | build allowlist; package manifest check |

## 4. Contributions

| | Status | Evidence |
|---|---|---|
| One optional action, "Contribute reviewed results", nothing preselected | Done | browser test; `test_02` (pipeline) |
| Clicks, bookmarks, order, edits, time, predictions and generated text never become labels | Done | `test_04`, `test_13` (pipeline) |
| A click alone does not establish permission: authorisation on file, verified, unexpired | Done | `test_02` (pipeline) |
| Only an allowlist of fields leaves the workspace | Done | `test_03` (pipeline) |
| Quarantine by default; second-person review; operator decision | Done | `test_06`, `test_12` (pipeline) |
| Withdrawal enforced, including before promotion | Done | `test_08` (pipeline) |
| No normal upload enters training | Done | `test_14` (hosted), `test_13` (pipeline) |
| The programme itself | **Held** | gate off; needs a programme review and real authorisations |

## 5. Accuracy

| | Status | Evidence or gap |
|---|---|---|
| Three scorecards, never combined | Done | `ACCURACY.md` |
| Record correctness: 50,973 checks, 0 defects, local and hosted | Done | `accuracy/records-local.json`, `accuracy/records-hosted.json` |
| A real defect found by the scorecard and fixed | Done | ties did not follow the uploaded table; failing tests first, then the fix (`3c6f0de`) |
| BM25 and citations kept as the comparison | Done | `method="legacy"` remains selectable |
| Direction filter: fault demonstrated before the change | Done | `accuracy/before/direction-filter.json`: 227 of 264 listed matches were below the floor; now 0 |
| Abstention when the library is inadequate | Done | off-topic questions declined 10 of 10 |
| Retrieved text never reaches the ordering | Done | ranking scorecard; the search status test reports zero ranking weight |
| Human-scored retrieval benchmark (recall@5 and the rest) | **Not done** | no human-reviewed key exists; none was generated; no accuracy figure is reported |
| A selectable challenger retriever | **Not done** | without a human key there is nothing to justify one |
| Binding-only default; clean install has no weights; demonstrator never substituted | Done | ranking scorecard |
| Earlier learned-ranker result quoted unchanged, not re-scored | Done | `MODEL-AND-DATA-USE.md` |
| Offline training, promotion bar, rollback; never on upload or in a request | Done | `test_06` to `test_11` (pipeline), on synthetic rehearsal data only |
| Real status with no eligible data is "insufficient data" | Done | `test_05` (pipeline) |
| Human pilot of the product | **Not run** | protocol prepared earlier, unregistered, zero participants |

## 6. Latency

| | Status | Evidence or gap |
|---|---|---|
| Repeatable harness, raw results, same hardware | Done | `hosted/bench/`; `perf/*-raw.json` |
| Cold start, first and repeated search, import, open, draft change, save, export, browser action to visible | Done | `PERFORMANCE.md` |
| p50, p95, p99, throughput, errors, memory, CPU | Done | in each result file |
| 1, 10 and 50 users; 20, 200 and 1,000 targets; refused sizes reported apart | Done | |
| At least 1,000 warm operations per endpoint | Done | 2,200 per endpoint per run |
| Every provisional goal at ten users and 20 targets | Met | in every run |
| Under 0.5% errors; zero wrong, stale or cross-tenant answers | Met | 0 and 0 |
| Parity rechecked after each optimisation | Done | answers compared in every timed request; record scorecard |
| A demonstrated improvement at ten users | **Not established** | three runs of the same application code disagree by three to six times; cause measured (uneven sharing between web processes); two fixes tried and not kept |
| Goals at 1,000 targets | **Missed** | draft edit about 0.2 s; import to table 2.3–3.4 s under load |
| Import | **Slower** | 17% to 44% at 1,000 targets across three runs, in exchange for an eight-times faster first open; import plus first open is faster in every run |
| Speed after the dependency upgrade | Done | old and new images alternated on the same import and export work and overlap (`perf/engine-head-to-head.json`) |
| Model scoring time | Not applicable | no learned model takes part in the order |
| Browser timings before the optimisations | **Not measured** | the browser harness did not exist yet |

## 7. Release decision

| | Status | Evidence or gap |
|---|---|---|
| All existing and new tests | Done | locally and in CI at `5817c9f` (three workflows pass); results in RELEASE.md |
| Production container against an isolated database | Done | smoke check, 29 steps |
| Dependency licences | Done | `RIGHTS-AUDIT.md` |
| Dependency vulnerabilities | Done | 30 advisories found in three packages; upgraded; scan clean (`audit/`) |
| Package manifest; no pilot keys or research records in downloads | Done | package check |
| Image contents | Done | built from an allowlist that refuses private names; scanned: no secrets, no finding with a published fix (`audit/image-scan.json`); 58 medium and low findings in Ubuntu packages have no fix yet |
| Decision table, release checklist, model and data-use record | Done | `RELEASE.md`, `MODEL-AND-DATA-USE.md` |
| Host for the public synthetic demonstration | **Approved, not provisioned** | approved by the owner 2026-12-19 (one small machine and a domain); no provider credentials exist here, no price obtained |
| Production start with no identity provider (demonstration only) | Done | `test_01a`, `test_01aa`; `hosted/deploy/new_env.py` |
| Check for a public address; rehearsal of the first public start | Done | `smoke --public`; `rehearse-public.sh`, 24 of 24 steps locally with a private certificate (`perf/public-rehearsal.json`) |
| A live address | **None** | nothing was deployed |

## 8. Helios Lab as an independent company (direction of 2026-12-19)

| | Status | Evidence or gap |
|---|---|---|
| Audit of every reference to the former names | Done | `docs/independence/BRAND.md`; no `quaspar.com` address existed anywhere |
| What a person reads says Helios Lab and Helios Studio | Done | `tests/test_brand.py` (8 tests): application surfaces, website, launchers, CI text and current guides contain no prose use of the former name |
| Identifiers, fingerprints, licence, frozen records and dated write-ups preserved | Done | nothing under `experiments/` differs from `3495dbb`; 92 files whose SHA-256 a record stores are byte-identical before and after (`docs/independence/check_provenance.py`, baseline built from the pre-rename commit) |
| Backward compatibility | Done | old setting names and an existing `~/qhl-pilot` folder still work, tested |
| Tests after the rename | Done, with two stated exceptions | 82 of 82 Python test files in `tests/` and `tests/check_pilot.py`; desktop browser tests; package build, clean install and launch; hosted tests (21) and hosted browser test. In the last full run the brand guard itself failed once, on a sentence in `RELEASE.md` that named the former company; the sentence was reworded and the guard re-run. Of the four older research-workspace walkthroughs, run on the commit before the rename and on this one with the same settings: `workspace_walkthrough.mjs` and `published_walkthrough.mjs` pass on both; `gene_response.mjs` and `research_beta.mjs` stop at a five-minute wait on both (the comparison panel and the cell-cycling view never finish drawing on this machine). The rename did not change any of the four results; the two that stop are not fixed and are in no CI workflow |
| Public website: Home, Platform, Research, Scientific validation, Documentation, About, Contact, Launch Studio | Done | `website/`; 16 file-level tests; browser test at desktop and phone widths |
| The sphere on the website is the Studio's own | Done | drawing code taken from `src/studio/studio.js` at build time |
| No testimonials, partners, publications, results or efficacy statements | Done | site test fails on such wording; every figure is from `ACCURACY.md` and `PERFORMANCE.md` |
| Four addresses on one machine (website, `app.`, `api.`, `docs.`) | Done locally | `rehearse-sites.sh`: 44 of 44 steps under stand-in names with private certificates (`perf/sites-rehearsal.json`); pages opened in Chromium through the proxy with no console error |
| A programmatic API | **Not built** | `api.` answers status only; the documentation says so |
| Infrastructure independence | Audited for the repository | `docs/independence/INFRASTRUCTURE.md`; accounts outside the repository are for the owner to confirm |
| Repository migration plan | Written, **not carried out** | `docs/independence/REPOSITORY-MIGRATION.md`; nothing transferred, renamed or deleted |
| Domain steps for `helioslab.bio` | Written, **not carried out** | `docs/independence/DOMAIN-SETUP.md`; the name is not registered and its availability was not checked |
| Operating cost estimates | Done, as estimates | `docs/independence/COSTS.md`; only GitHub's prices were read at the source, the rest are secondary list prices to confirm at checkout |
| Third-party notices | Done | generated into the image at build time; `RIGHTS-AUDIT.md` |
| A live address | **None** | nothing was purchased, provisioned or deployed |
