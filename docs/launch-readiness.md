# Helios Studio: release readiness

The build this describes is branch `claude/helios-studio-release`, version `0.2.0-beta`. Every check
below was run at commit `59f9f2fc55d9af12b614b29c9ba40580c3737b3e`, which is also the commit the
delivered packages were built from; §7 names the GitHub Actions run behind each check and the commit
it ran at. Any commit after it changes only this document, never the application.
**Nothing has been deployed.** No provider has been
chosen or paid, no domain has been bought, no DNS record has been changed, and no public address exists.

Read this with its companions, which hold the numbers it summarises:

* `docs/launch-performance.md` — what was profiled and measured, before and after, and against which targets.
* `docs/launch-privacy.md` — the two reproduced privacy defects, their fixes, and the independent verification.
* `docs/launch-quality.md` — the user-facing walkthrough and what was changed in the interface.
* `docs/launch-scientific-accuracy.md` — the five accuracy categories, kept apart, and the limits of each.
* `docs/launch-hosting.md` — the reconciled plan, region, price, cost at visitor volumes and the static-hosting comparison.
* `docs/hosting-providers.md` — the earlier per-provider comparison, now superseded in part.
* `docs/launch-deployment.md` — the exact deployment and rollback commands, and what was rehearsed.

## 1. The checklist

Each line says what was checked and how. "Verified" means a check was run in this session and passed;
where a line is weaker than that, it says so.

### Can a researcher use their own data?

| | Status | Evidence |
|---|---|---|
| Open my data is the primary action, with Download template and Try a sample beside it | Verified | `tests/browser_workspace.cjs`, served build |
| Coded CSV registries, with or without separate feature, RNA, display and T-cell tables | Verified | `tests/browser_formats.cjs` (3 shapes, same records) |
| JSON registries | Verified | same |
| Identifiers of the researcher's own, with no required prefix | Verified | every browser test uses invented routine-looking codes |
| Column recognition with a preview the researcher confirms before anything opens | Verified | `tests/browser_workspace.cjs`, `tests/test_studio_local.py` |
| Exact file, row and field in every error | Verified | `tests/test_studio_local.py`, the refusal screenshot |
| A failed import leaves earlier work untouched | Verified | served-build smoke step "the refused file left nothing behind" |
| Unsupported files explained rather than guessed at | Verified | nine unusable files, each with its own explanation |
| Nothing fabricated: a measurement never made stays unknown | Verified | `tests/browser_formats.cjs`, `tests/test_sample_map.py` |
| The desktop product reads the same bytes the same way | Verified | `tests/browser_formats.cjs`, 9/9 targets agree |

### Does private case information stay on the device?

| | Status | Evidence |
|---|---|---|
| Files are read by a worker in the tab; the page refuses connections before it starts | Verified | `src/studio/local/workspace.js`; `tests/browser_privacy_sweep.cjs` check 1 |
| The application **refuses to open research records** when that rule cannot be established | Verified | `tests/browser_privacy_sweep.cjs` check 9, with the refusal text |
| No researcher code in the address, the history entry or the window title | Verified | `tests/browser_privacy.cjs` checks 1–2 — title is `Helios Studio` |
| No request leaves the tab while opening, comparing, exporting or clearing a case | Verified | `tests/browser_workspace.cjs` (16 checks): every request a GET to this origin for a page file, no body |
| Every recorded request's destination **and content** inspected, against 8 separate markers | Verified | `tests/browser_privacy_sweep.cjs`: 73 requests, 19 distinct addresses, all this origin |
| The whole path works with the network disconnected, and after reconnection | Verified | `tests/browser_privacy_sweep.cjs` checks 2–4 |
| No cookie, and no browser storage kept by default; the project file is written only when asked | Verified | `tests/browser_workspace.cjs` |
| Clearing the workspace empties records, tables, hidden elements, selections, fields, dialogs, the Sample Map and the worker | Verified | `tests/browser_privacy.cjs` checks 4–7; the map reports its own state back |
| Reopening a different case after a clear shows only its own records | Verified | `tests/browser_privacy.cjs` check 7 |
| No identifier, filename, measurement or question in the served application's log | Verified | 49 bytes of log inspected in the sweep; `docker logs` of the rehearsal also clean |
| No analytics, error reporting, telemetry or remote script | Verified | the page carries no inline script and no third-party origin; request list is page files only |
| Server-side real-data intake, research storage, contribution, model promotion and sign-in | Closed | `hosted/config.py` defaults; the package refuses to start with them on without their recorded reviews |
| Forensic erasure of memory | **Not claimed** | an application clear cannot reach swap, crash dumps or unreused pages; see `docs/launch-privacy.md` |

### Does every visible feature do something real?

| | Status | Evidence |
|---|---|---|
| Template, import, evidence, source-of-each-value, drafts, Sample Map, What changed?, exports, project file, clear | Verified | the 16-check walkthrough `tests/browser_workspace.cjs` |
| A saved project is **reopened through the file picker** and every record, draft, revision, comparison and source is still correct | Verified | `tests/browser_workspace.cjs` — 9 records, 2 revisions, draft of 5, after a clear |
| Several specimens in one case: open, reviewed crosswalk, populated Sample Map, measurement switching, source rows, draft comparison, export, save and reopen | Verified | `tests/browser_multi_specimen.cjs`, 9 checks, with ordinary researcher-style identifiers |
| Every feature reachable through a guided form; no hand-edited JSON required | Verified | the crosswalk form, the review dialog and the draft panel are all exercised by the browser tests |
| The sample tour at `/demo`, separate from a researcher's records | Verified | `hosted/tests/browser_visitors.cjs`, smoke steps |
| Two visitors at once stay separate; clearing one keeps it cleared through refresh, Back and the address | Verified | `hosted/tests/browser_visitors.cjs`, 13 checks against the packaged application |
| A file with a researcher's own identifiers is refused by the tour | Verified | smoke step |
| Ten evidence states preserved; measurement categories kept apart | Verified | `tests/test_sample_map.py`, `tests/browser_sample_map.cjs` |
| Phone layout and keyboard reachability of the main path | Verified | screenshot `14-phone`, walkthrough's phone section |

### Is the build deployable?

| | Status | Evidence |
|---|---|---|
| Application-only package, no website files, no `.git` | Verified | 116 files, 115/115 checksums from a clean extraction |
| Reproducible build from the tracked commit | Verified | `image-context` allowlist with a SHA-256 for each file |
| Clean-extraction rehearsal: check config, build, refuse bad settings, start, check, restart, roll back | Verified | `rehearse.sh` → "REHEARSAL: PASSED on this machine only" |
| Smoke check against the running package behind HTTPS | Verified | 44 steps, 0 failed |
| Health and readiness endpoints, resource limits, restart behaviour, backup and restore | Verified locally | `OPERATIONS.md` in the package |
| **Rollback between two genuinely different builds** — the previous one starts, keeps the data written before the roll-forward, and passes its own health checks, then the candidate is verified again | Verified locally | `hosted/deploy/rehearse-package.sh` driven by `HELIOS_PREVIOUS_IMAGE`; the earlier rehearsal tagged one image twice and is superseded |
| All relevant automated checks run on this branch in GitHub Actions | Verified | the six runs in §7, all green at the tested commit |
| Dependency and licence notices | Verified | `THIRD-PARTY-NOTICES.txt`, served at `/workspace/THIRD-PARTY-NOTICES.txt` |
| Public address verified with HTTPS | **No** | nothing is deployed |

## 2. Unresolved issues, most serious first

1. **No public deployment exists.** No provider, machine, DNS record, operator name or contact address has
   been decided, so `https://app.helioslab.bio/` is a proposal and is **inactive**. Everything in §1 marked
   "served build" was checked against the package running on this machine at `https://localhost` with a
   private certificate. *Needs: your decisions (§5).*
2. **The engine still takes about 2.7 s to be ready, against a 1.5 s objective.** The stage timings say
   why: `loadPyodide` alone — starting CPython in WebAssembly, before any Helios code runs — takes
   1,859–2,086 ms of it. Moving NumPy and the literature library off the critical path took the
   remainder to roughly 350 ms, which is why the figure moved at all. The rest cannot be reached without
   replacing the runtime, which would mean giving up the browser-local architecture. The first download
   is now **10.1 MB on the wire** (18.3 MB on disk, gzip-compressed and cached by checksum), down from
   about 17 MB. *Objective not met; the cause is identified and recorded.*
3. **Importing 1,000 targets is still over its 2 s objective** — 2,964 ms p50 on three repetitions, with
   a p95 above 7 s. The engine-side profile of the same work improved from 1,075 ms to 609 ms, so what
   remains is dominated by building and parsing a 1,000-row file in the page, not by the engine. Three
   repetitions is too few for a stable p95 and the report says so. Reopening a case meets the objective at
   the median (897 ms) and misses it at p95 (1,136 ms). Draft interaction, "What changed?", literature
   retrieval and scrolling all meet their objectives at every size. Correctness was not traded for any of
   it. Full figures, repetitions and hardware are in `docs/launch-performance.md`.
4. **No human being has used this software.** The usability protocol is written and pre-registered; no
   participant has been contacted and no participant data exists. Any statement about usability is
   unsupported.
5. **Scientific predictive accuracy is unproven.** The held-out evaluation stands as recorded: 22 of 80
   eligible patients for the learned model against 20 of 80 for the binding baseline, +2.5 percentage
   points, a confidence interval that includes zero, the registered improvement threshold not met, and
   the binding rule kept as the default. Nothing in this release changes that, and no weights were fitted.
6. **Six checks are skipped for want of data that is not in the repository** (eleven on a machine without
   the kit's pilot and revision folders). They are named in `docs/launch-scientific-accuracy.md`. They
   report as skipped, never as passed. The final full run was 84 test files, 0 failures.
7. **Desktop parity is partial.** The desktop Sample Map's What changed? view is now driven in a browser
   and agrees with the engine's own answer for the same revision pair
   (`tests/browser_sample_map_changes.cjs`, 8 checks). What the desktop product still lacks is a
   case-level What changed? in the Studio's own case view; in the browser workspace that exists. The
   engine beneath both is the same code.
8. **One hosted browser test cannot run against the package.** `hosted/tests/browser_hosted.cjs` needs the
   development sign-in fixture, which production settings refuse, so the lab-workspace paths are covered
   by the Python tests and not by a browser check against the packaged build.
9. **Four of the nine provider prices could not be confirmed from a primary source.** They are marked as
   such in `docs/hosting-providers.md`; the recommended option's price was confirmed from Hetzner's own
   pricing pages on 21 December 2026.
10. **The served policy is one step looser than the page's.** The server sends `connect-src 'self'` so the
    tab can fetch the engine; the page then adds `connect-src 'none'` for itself and the worker before any
    file is read. Both are tested. A reviewer who wants the stricter policy served from the start would
    need a second origin for the runtime files.
11. **Hetzner CX/CAX plan availability could not be confirmed in a browser.** Hetzner's price and
    availability feed (`cdn.hetzner.com`) is unreachable from this container, so the live badge never
    loaded. What the pages do show statically is a "not available" badge under every CX and CAX plan name
    and under no CPX name, and **no CX42 exists in the current catalogue at all** — the line is
    CX23/CX33/CX43/CX53. The recommendation therefore uses a CPX plan. *Confirm availability at order
    time.*
12. **Forensic memory erasure is not claimed and not tested.** Clearing the workspace is an
    application-level clear; see `docs/launch-privacy.md` for exactly what it covers and what it cannot.

## 3. What is demonstration-only

* `/demo` — the sample tour. Built-in fictional records, one sandbox per visitor, cleared on request and
  after 60 minutes. It refuses to import, link or revise anything.
* The synthetic demonstration model used in the tour, which is labelled as such everywhere it appears.
* The screen recording and every screenshot: invented QA records, no researcher's data.

## 4. The six decisions, separately

Each of these is a separate call. Nothing here depends on any other line being answered the same way.

| | Decision | Why |
|---|---|---|
| **Researcher-owned file processing** | **Ready to be used**, with the limits above | the whole path is verified in a browser against the packaged build — import, validation, evidence, drafts, revisions, Sample Map, "What changed?", export, save, clear, and a genuine reopen through the file picker — including offline and with several specimens |
| **Public sample demonstration** | **Ready to be published** once an address exists | tour, isolation, expiry and refusals verified on the packaged build; it stays optional and never the primary action |
| **Application privacy** | **Ready**, with one claim explicitly withheld | both reproduced defects are fixed and covered by regression tests; 8 + 9 + 16 browser checks pass; every request's destination and content is inspected; the application refuses to open records when the boundary cannot be established. Forensic memory erasure is **not** claimed |
| **Application performance** | **Usable, two objectives missed** | engine start 2.7 s against 1.5 s, and 1,000-target import 2.96 s against 2 s; everything else meets its objective. Both misses are profiled, explained and recorded rather than worked around |
| **Hosting readiness** | **Not deployed. One configuration recommended, nothing bought** | the deployment and a genuine two-build rollback are rehearsed locally; the recommendation and its full cost are in `docs/launch-hosting.md`; no provider, machine, DNS, operator or contact exists |
| **Predictive scientific capabilities** | **Not ready, and not claimed** | the recorded held-out result stands unchanged: 22/80 learned against 20/80 binding, +2.5 points, interval −2.5 to +7.5, registered threshold not met, binding rule kept as the default |

**Software correctness and predictive accuracy are not combined anywhere.** The first five rows are
statements about the program. The sixth is a statement about a measured scientific result, and a green
test suite says nothing about it.

## 5. What is needed from you

One decision each, and then deployment can be rehearsed on the real name:

1. **Provider and size.** The recommendation is a **Hetzner CPX22 in Helsinki (HEL1) at €16.99 a month**
   including its IPv4, or **€20.39 with backups**, 20 TB of outgoing traffic included. That is 2 vCPU /
   4 GB / 80 GB, sized from the measured idle load (≈418 MB of memory, ≈0.24 cores) and the measured cost
   per visitor (≈0.06 CPU-seconds and 10.1 MB for a cold visit, ≈0.40 CPU-seconds for a full demonstration
   tour). The earlier recommendation of a CPX32 at €30.49 was based on the proposed 4 vCPU / 8 GB shape,
   not on measured consumption; it is superseded. **There is no CX42** in Hetzner's current catalogue, so
   the report that named one was wrong. Full reasoning, the price table, cost at several visitor volumes,
   and the static-hosting comparison are in `docs/launch-hosting.md`.
2. **The name.** Confirmation that `app.helioslab.bio` is yours to point at a machine, and the go-ahead to
   create that one record. Nothing else — no apex, no `www`, no mail.
3. **Operator name and contact address**, which the application prints publicly. They are not secrets.
4. **Who holds the machine.** Secrets are generated on the host and stay there; they must never be typed
   into this conversation.
5. **Whether to spend the money.** No charge has been incurred and none will be without this.

## 6. The address for Lovable's Try Platform button

`https://app.helioslab.bio/` — **a proposal, inactive today.** Point the button at it only after the
address answers over HTTPS and the packaged application passes its smoke check there. It takes a plain
same-tab link with no query parameters, identifiers or tokens, and it lands directly in the workspace with
no intermediate page.

One line for the Lovable site, when that day comes:

> Try Platform → `https://app.helioslab.bio/` (plain link, same tab, no parameters).

## 7. The automated checks that ran on this branch

All six workflows ran and all six succeeded. Five of them ran at the final commit; the sixth is
`hosted`, which is triggered only by changes under `hosted/`, `src/` or `website/`, and the final
commits since its run touched only `docs/` and one browser test. `git diff --stat f634934 HEAD -- hosted
src website` is empty, so the hosted service is byte-for-byte the code that run tested.

| Workflow | What it covers | Run | Commit |
|---|---|---|---|
| `unit-tests` | the full Python regression suite, file-format tests, Sample Map, "What changed?" | [50758743806](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/actions/runs/50758743806) | `59f9f2f` |
| `workspace` | the browser-local researcher workflow, privacy regressions, the privacy sweep, multi-specimen comparisons, project save and reopen, formats, quality, Sample Map | [50758743712](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/actions/runs/50758743712) | `59f9f2f` |
| `install-check` | installation from a clean checkout on Windows, macOS and Linux | [50758743853](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/actions/runs/50758743853) | `59f9f2f` |
| `lab-quickstart` | the documented lab and coordinator quickstarts on Windows, macOS and Linux | [50758743972](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/actions/runs/50758743972) | `59f9f2f` |
| `vaccine-pilot-install` | the desktop package install and the coded pilot workflow on Windows, macOS and Linux | [50758743800](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/actions/runs/50758743800) | `59f9f2f` |
| `hosted` | the hosted service, its database tests and the application-only deployment package | [50754056745](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/actions/runs/50754056745) | `f634934` |

The same six were also all green at `f634934`: workspace
[50754056744](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/actions/runs/50754056744),
unit-tests [50754056861](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/actions/runs/50754056861),
install-check [50754056976](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/actions/runs/50754056976),
lab-quickstart [50754056858](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/actions/runs/50754056858),
vaccine-pilot-install [50754056792](https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell/actions/runs/50754056792).

Three of them failed at the previous commit and were fixed in `f634934`, which is why that commit
exists: a pilot test that reopened a case through the URL fragment the privacy fix removed, a race in
the multi-specimen test that read a refusal message before the page had written it and lost a target
tick to a matrix redraw, and an absolute 15 ms ceiling in a hosted timing test that a shared runner
could not meet. The third was replaced with a ceiling well clear of the ~40 ms fault it tests for,
plus a relative check that the fix halves the fault whenever the fault is actually visible on that
machine. None of the three was a product defect, and none was fixed by weakening what it checks for.

For research use only. Not a medical device. This software reviews supplied evidence; it does not
establish vaccine response or clinical benefit.
