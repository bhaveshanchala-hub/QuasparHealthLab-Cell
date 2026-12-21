# Privacy verification of the browser workspace

What this report covers: the two privacy defects an independent review reproduced, the fixes, and
the verification that was run afterwards. Everything below was measured on this machine against the
tested commit. Fictional records only — every identifier, filename, measurement, project name,
reviewer and search question in these runs carries a marker string invented when the run starts, so
one search answers the question the verification asks.

**Tested commit:** `f634934f5f7d2759c87c0d13c9173249686a8459` on branch `claude/helios-studio-release`.

**What this report does not claim.** It does not claim forensic erasure. Clearing the workspace is an
application-level clear: it empties the application's own records, tables, hidden elements, selections,
fields, dialogs, caches and worker, and it terminates and respawns the engine worker. What a browser,
an operating system or a disk keeps in swap, in a crash dump, in a memory page it has not yet reused or
in a GPU buffer is outside the application's reach, and nothing here measures it. A researcher who
needs that guarantee needs a machine-level control, not an application control.

## 1. The two defects, reproduced before they were fixed

Both were reproduced by `tests/browser_privacy.cjs`, which was written to fail against the previous
commit and now passes. Its header names each defect in the test file itself, so the regression cannot
be quietly dropped.

### Defect A — researcher codes appeared outside the application

The open case put its **patient code in the document title** and its **case key in the URL fragment**.
That put a researcher-derived identifier into three places the application does not control: the window
and tab title (visible in screen shares, window switchers and recordings), the browser's **history**,
and whatever restores a session — bookmarks, session restore, synced tabs.

**Fix** (commit `870c687`, "Keep researcher codes inside the application, and clear everything"):

- The document title is now the fixed string **`Helios Studio`**, with the route appended for the
  workspace page only (`Helios Studio · /`). No case, patient or specimen code reaches it.
- Case opening no longer reads or writes the URL fragment. `clearAddress()` strips it. A page load,
  a reload and a Back or Forward therefore return to the map or the case list, never to a named case.
- The case list opens a case by clicking its entry (`#caselist [data-case=…]`), which keeps the
  identifier in the DOM of the page rather than in the address.

One consequence had to be fixed in a test, not in the product: `tests/browser_pilot_tasks.cjs`
reopened a saved case by navigating to `…/vaccine-cases?advanced=1#<caseId>`, which is exactly the
behaviour that was removed. It now clicks the case in the list. That is recorded here because a
privacy fix that breaks a test is a real signal, and the test was the thing that was wrong.

### Defect B — a reset hid the Sample Map but kept its contents

Clearing the workspace **hid the Sample Map matrix but kept its rendered rows, its selected targets,
its baseline and its search text**. The next case was then opened over the previous case's values, and
a researcher could see, in a second case, values that belonged to the first.

**Fix** (same commit): clearing is now a complete application-level clear, covering

| What is cleared | How it is cleared |
|---|---|
| research records held by the engine | the worker is terminated and a new one is spawned from the blob; nothing survives in its heap |
| pending operations | every outstanding call is dropped with the worker that was serving it |
| rendered tables and lists | the containers are emptied, not hidden |
| hidden DOM elements holding case data | emptied by the same pass; the regression test searches hidden elements and attributes, not just visible text |
| selected targets, baselines and draft selections | reset to empty in the page and in the Sample Map frame |
| search fields and form fields | cleared |
| comparison results and "What changed?" output | cleared |
| dialog contents | cleared and the dialog closed |
| temporary application state | the in-memory description cache and the per-case index are dropped |
| Sample Map state | the frame is told to reset; it reports its own state back so the clear can be checked rather than assumed |
| browser storage | the application's own keys are removed |
| address and title | the fragment is stripped; the title returns to the fixed string |

The Sample Map reporting its own state is what makes this checkable. After a clear the frame reports
`{"doc":null,"base":[],"draft":[],"search":"","view":"drafts","mode":1,"against":null,"comparing":""}`
— and the test fails if the frame does not report state at all, because then the clear could not be
verified.

## 2. The privacy regression test

`node tests/browser_privacy.cjs <python> 8961` — **8 checks, all passing** at the tested commit:

```
ok  an open case puts no researcher code in the address, the history entry or the window title  — Helios Studio · /
ok  a reload carries no researcher code in the address or the window title  — Helios Studio
ok  two specimens of the case link into one map through a reviewed crosswalk  — 2 specimens, 4 targets
ok  the Sample Map holds the researcher values, a draft, a baseline and search text
ok  clearing the workspace empties the records, the tables, the hidden elements, the search field, the dialogs and the Sample Map
ok  no selected target, baseline or document is left in the Sample Map  — {"doc":null,"base":[],"draft":[],"search":"","view":"drafts","mode":1,"against":null,"comparing":""}
ok  a different case opened after the clear shows only its own records, in the case and in the map
ok  no page error during the whole run
```

Check 4 exists so that check 5 means something: the map must be **shown holding the marker** before
the clear, or an empty map would pass the clear trivially. Check 7 is the one the review asked for —
reopening a different case after a clear cannot display values from the previous case.

## 3. Independent verification of the whole workflow

`node tests/browser_privacy_sweep.cjs <python> 8963` — **9 checks, all passing**. This is the sweep
that watches **every request the browser makes**, not only the paths the preview server was asked for,
and inspects each one's method, destination, headers and body.

```
ok  the tab applies the rule that keeps files inside it, and proves it before opening anything  — the browser refused the page its own file (TypeError)
ok  the complete workflow runs with the network connected  — 29 requests recorded
ok  the same workflow runs with the network disconnected  — 2 requests recorded
ok  work continues after the network is reconnected  — 21 requests recorded
ok  no address, header or request body of any recorded request carries a researcher value  — 73 requests inspected, 8 markers searched
ok  every request went to this application's own public files and nowhere else  — 19 distinct addresses, all on http://127.0.0.1:8963
ok  the server log holds no identifier, filename, measurement or question from the run  — 49 bytes of log inspected
ok  no page error during the connected run, the disconnected run or the reconnection
ok  a browser that does not apply the rule is refused, with the reason, and cannot open data  — This browser did not apply the rule that keeps your files inside this tab, so Helios will not open research records here. Update the browser, or use the desktop application.
```

The workflow each of those runs covers, online and with networking disconnected: import, validation,
evidence viewing, draft editing, Sample Map, "What changed?", literature search, export, project
saving, project reopening, clearing, navigation, Back and Forward, reload, and reconnection after
offline use.

**Request content, not only destinations.** `tests/browser_workspace.cjs` was strengthened for this
release to record the whole request rather than its path: method, origin, full URL and post body. Its
final check now asserts that every request the tab made during case work was a **GET**, to **this
application's own origin**, for a **page file**, **with no body**, and that no request's URL or body
contains the run's marker or a case code. At the tested commit that check reports **19 addresses,
100 requests**.

**Searched markers.** The sweep searches 8 independent markers — patient code, specimen code,
reviewer code, target identifiers, the two source filenames, the project name and the literature
question — across every recorded method, address, header and body. A single shared marker would not
distinguish "nothing leaked" from "one field leaked".

**Offline.** Two requests are recorded during the disconnected run, both the browser's own attempts
against the already-cached page; the workflow completes. Nothing in import, review, comparison, the
Sample Map, drafting, export or project save requires the network.

## 4. How the boundary is actually established, and what happens when it cannot be

This is the mechanism the checks above exercise. It is worth stating plainly because it is the one
place where the privacy property is a *property of the application*, not a promise in a document.

1. The page fetches `manifest.json` and then every runtime and engine file, **verifying each against
   the SHA-256 in the manifest**. A file that does not match is not used.
2. The Sample Map iframe is loaded **while loading is still allowed**. From then on it talks only to
   the page that frames it.
3. `lock()` appends `<meta http-equiv="Content-Security-Policy" content="connect-src 'none'">`. From
   that point the **browser itself** refuses every connection from the page. Navigation — for example
   to the sample tour — is not a connection, so navigating still works.
4. `proveLock()` does not take the rule on trust. The page asks the browser once for **one of its own
   public, data-free files** (`manifest.json`, `cache: 'no-store'`) and **requires the request to
   fail**. The rejection is the proof. At the tested commit the recorded proof is
   `the browser refused the page its own file (TypeError)`.
5. Only then is the engine worker created, from a Blob, **under that stricter policy**, and the worker
   makes the same check for itself and reports `locked` in its ready message.
6. **If either check fails, the application refuses to open research records at all**, with the reason
   shown to the researcher:

   > This browser did not apply the rule that keeps your files inside this tab, so Helios will not open
   > research records here. Update the browser, or use the desktop application.

   The sweep's last check is a browser in which the rule is not applied; the application refuses, and
   "Open my data" stays disabled.

**Two different policies, on purpose.** The policy the server *serves* for the workspace page allows
`connect-src 'self'`, because the page has to fetch its own runtime before it can lock itself. The
policy the page *adds to itself*, once that fetch is finished, is `connect-src 'none'`. The served
policy for the Sample Map frame is already `connect-src 'none'`, because the frame never fetches
anything. A reader comparing the response headers with the in-page meta tag will see both, and they
are not in conflict: the second is strictly tighter and applies from the moment any researcher file
could exist in the tab.

## 5. What the server sees, and what it keeps

The entire server side of the workspace is `src/studio_bundle.py:response()`: it picks a file from a
dictionary of 20 public files, sets its headers and returns it. There is **no route that accepts a
researcher file**, no parser, no database, no queue. The application-only deployment is a static file
server with the right headers.

- **Log.** During the whole sweep the server log held **49 bytes** and no identifier, filename,
  measurement or question from the run. Sensitive testing values are not written to operational logs;
  the tests search the log explicitly rather than assume this.
- **Cookies and storage.** The workspace page sets no cookie. The application's own storage keys are
  removed by a clear, and `tests/browser_workspace.cjs` checks that no stored value survives a clear,
  a reload or a Back.
- **Caching.** Engine files are asked for by the checksum the page will verify, so a kept copy is
  correct by construction. `.html` and `.json` are served `no-cache`.

## 6. Server-side permissions that stay closed

Unchanged by this release and verified in `hosted/config.py`. These are the defaults; a deployment
that turns one on needs the corresponding review recorded, and the configuration check refuses
otherwise.

| Gate | Default | Why it stays closed |
|---|---|---|
| `gate_public_demo` | `on` | synthetic demonstration records only |
| `gate_real_data` | **`off`** | no server-side intake of real research records |
| `gate_contributions` | **`off`** | no contribution of researcher records to any store |
| `gate_model_promotion` | **`off`** | no promotion of a model trained on anything contributed |
| lab sign-in (`oidc_issuer`) | empty | no hosted workspace identity |
| `oidc_dev_fixture` | `false` | the development identity fixture cannot be enabled in production |

**No automatic training from researcher uploads exists anywhere in the application.** Importing a
file in the browser does not reach a server at all, and the hosted service has no route that would
accept one while `gate_real_data` is `off`.

## 7. Reproducing this report

```bash
node tests/browser_privacy.cjs /path/to/python 8961
```

```bash
node tests/browser_privacy_sweep.cjs /path/to/python 8963
```

```bash
node tests/browser_workspace.cjs /path/to/python 8947
```

All three run on the release branch in the `workspace` GitHub Actions workflow.
