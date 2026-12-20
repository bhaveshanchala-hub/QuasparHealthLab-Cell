# Helios Studio: release readiness

The build this describes is branch `claude/helios-studio-release`, version `0.2.0-beta`. Every check
below was run at commit `6843a3e0092ddf287b74930384b396ed197ac5c4`, which is also the commit the
delivered packages were built from; the only commits after it are this document and its companions.
**Nothing has been deployed.** No provider has been
chosen or paid, no domain has been bought, no DNS record has been changed, and no public address exists.

Read this with its two companions, which hold the numbers it summarises:

* `docs/launch-performance.md` — what was measured, before and after, and against which targets.
* `docs/launch-scientific-accuracy.md` — the five accuracy categories, kept apart, and the limits of each.
* `docs/hosting-providers.md` — the provider comparison and the recommendation.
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
| Files are read by a worker in the tab; the page refuses connections before it starts | Verified | `src/studio/local/workspace.js`, served-build CSP step |
| No request leaves the tab while opening, comparing, exporting or clearing a case | Verified | recorded request list in `tests/browser_workspace.cjs` (15 checks against the packaged app) |
| The whole path works with the network disconnected | Verified | same test, offline section |
| No browser storage kept by default; the project file is written only when asked | Verified | same test |
| Clearing the workspace leaves nothing recoverable | Verified | same test |
| No identifier or value in the served application's log | Verified | `docker logs` of the rehearsal: 0 occurrences of the run's markers |
| No analytics, error reporting, telemetry or remote script | Verified | the page carries no inline script and no third-party origin; request list is page files only |
| Server-side real-data intake, research storage, contribution, model promotion and sign-in | Closed | the package refuses to start with them on without their recorded reviews |

### Does every visible feature do something real?

| | Status | Evidence |
|---|---|---|
| Template, import, evidence, source-of-each-value, drafts, Sample Map, What changed?, exports, project file, clear | Verified | the 16-step walkthrough, run against the packaged application |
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
| Health and readiness endpoints, resource limits, restart behaviour, backup and restore, rollback | Verified locally | `OPERATIONS.md` in the package; rollback exercised in the rehearsal |
| Dependency and licence notices | Verified | `THIRD-PARTY-NOTICES.txt`, served at `/workspace/THIRD-PARTY-NOTICES.txt` |
| Public address verified with HTTPS | **No** | nothing is deployed |

## 2. Unresolved issues, most serious first

1. **No public deployment exists.** No provider, machine, DNS record, operator name or contact address has
   been decided, so `https://app.helioslab.bio/` is a proposal and is **inactive**. Everything in §1 marked
   "served build" was checked against the package running on this machine at `https://localhost` with a
   private certificate. *Needs: your decisions (§5).*
2. **The first visit downloads about 17 MB of runtime and the engine takes ~2.5 s to be ready.** The page
   itself is ready in ~270 ms, and the wait is visible and labelled, but a researcher opening the address
   for the first time waits about two and a half seconds before they can open a file. Later visits reuse
   the browser cache. *No fix attempted in this release.*
3. **Two provisional latency targets are not met at 1,000 targets**: importing 1,000 targets takes ~2.7 s
   against a 2 s target, and a draft edit takes 191 ms against 100 ms. Both were improved and measured
   (the draft edit was 307 ms before the fix). Correctness was not traded for either. At 20 and 100
   targets every interaction target is met.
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
   such in `docs/hosting-providers.md`; the recommended option's price was confirmed.
10. **The served policy is one step looser than the page's.** The server sends `connect-src 'self'` so the
    tab can fetch the engine; the page then adds `connect-src 'none'` for itself and the worker before any
    file is read. Both are tested. A reviewer who wants the stricter policy served from the start would
    need a second origin for the runtime files.

## 3. What is demonstration-only

* `/demo` — the sample tour. Built-in fictional records, one sandbox per visitor, cleared on request and
  after 60 minutes. It refuses to import, link or revise anything.
* The synthetic demonstration model used in the tour, which is labelled as such everywhere it appears.
* The screen recording and every screenshot: invented QA records, no researcher's data.

## 4. The five decisions, separately

| | Decision | Why |
|---|---|---|
| **Researcher-owned file processing** | **Ready to be used**, with the limits above | the whole path is verified in a browser against the packaged build, including offline and clearing |
| **Public synthetic demonstration** | **Ready to be published** once an address exists | tour, isolation, expiry and refusals verified on the packaged build |
| **Hosted application infrastructure** | **Not deployed.** Rehearsed and smoke-checked locally only | no provider, machine, DNS, operator or contact |
| **Scientific predictive claims** | **Not ready, and not claimed** | the recorded held-out result did not meet its threshold |
| **Future cloud research workspaces** | **Not ready, and deliberately closed** | server-side intake, storage, contribution and promotion stay off until their reviews exist |

## 5. What is needed from you

One decision each, and then deployment can be rehearsed on the real name:

1. **Provider and size.** The recommendation is a Hetzner CPX32 in Helsinki at about €30.49 a month plus
   about €6 for backups; Vultr's `vc2-4c-8gb` at $40 is the equivalent if the machine must sit in the
   United States. Both are within the tested 4 vCPU / 8 GB / 80 GB proposal.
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

For research use only. Not a medical device. This software reviews supplied evidence; it does not
establish vaccine response or clinical benefit.
