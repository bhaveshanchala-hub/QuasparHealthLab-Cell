# What was run, and what it said

The verification record for the candidate-review work, on the branch as it stands. Automated checks,
human testing and scientific measurement are kept apart below, because they are not the same kind of
evidence. Every case used is synthetic or the shipped example; no researcher record was involved.

## Automated checks

| what | command | result |
|---|---|---|
| every Python suite | `python -I tests/test_<name>.py`, all 95 files | **95 of 95 pass** |
| the kit's integrity script | `python -I "$KIT/check_candidate_integrity.py" "$PWD"` | **18 passed, 0 failed, 18 checks**, exit 0 |
| three-target comparison in a browser | `node tests/browser_candidate_review.cjs PY 8931` | 15 checks pass |
| the second entry path and the lab handoff | `node tests/browser_candidate_handoff.cjs PY 8941` | 8 checks pass |
| the processed import | `node tests/browser_processed.cjs PY 8932` | 13 checks pass |
| the processed import, offline | `node tests/browser_processed_offline.cjs PY 8945` | 7 checks pass |
| the workspace | `node tests/browser_workspace.cjs PY 8933` | 16 checks pass |
| Studio intake, evidence, edits, restart, layout | `node tests/browser_studio.cjs PY 8934` | pass |
| the privacy regressions | `node tests/browser_privacy.cjs PY 8943` | 8 checks pass |
| the request sweep, online and offline | `node tests/browser_privacy_sweep.cjs PY 8944` | 9 checks pass |
| several specimens, mapping, project reopen | `node tests/browser_multi_specimen.cjs PY 8946` | 9 checks pass |
| one CSV, several CSVs, the JSON equivalent | `node tests/browser_formats.cjs PY 8947` | 6 checks pass |
| the application quality walkthrough | `node tests/browser_quality.cjs PY 8948` | 7 checks pass |
| the Sample Map at 1,000 targets | `node tests/browser_sample_map.cjs PY 8949` | pass, no request left the machine |
| **the packaged build, installed clean** | `node tests/clean_install_studio.cjs PY 8942` | **6 checks pass** |

At the pinned base commit the kit's script exits 1 with 6 passed and 12 failed; those twelve are the
integrity defects this milestone reproduced and fixed, and the script is run unchanged.

### The clean install, in detail

`tests/clean_install_studio.cjs` is new. It writes Studio out as a package, lays it out the way the
build file documents (`index.html` at the site root, the rest under `/workspace/`), serves it with
`python -m http.server` — a file server that knows nothing about Helios and has no repository behind
it — and then does the whole import in Chromium against that copy:

```
ok  the package builds into an empty folder  — 20 files, 18.4 MB
ok  every file the manifest names is in the package and matches its digest  — 19 files
ok  the engine starts from the packaged bytes, served by a file server that knows nothing about it
ok  the shipped synthetic example opens into a reviewed case  — 6 candidate rows
ok  the shortlist comparison opens from the packaged build  — 3 slots
ok  no request left the packaged origin  — 20 requests, all local
```

It is in CI on the workspace workflow. It found one real thing on its first run: the package is not
servable from a bare directory root, because its pages reference `/workspace/…`. That is the
documented layout (`python src/studio_bundle.py --out build/workspace`), not a defect, and the check
now encodes it so the layout cannot drift without a test noticing.

## Human testing

Done by hand in a browser against `python -I src/studio_bundle.py --serve PORT`, and recorded as
screenshots rather than assertions:

| screenshot | what it shows |
|---|---|
| `review/01-first-screen` | the case header, the one primary action, the table and the draft |
| `review/02-no-targets-chosen` | an empty shortlist explained rather than silently empty |
| `review/03-three-targets` | **the required demonstration**: 41 nM and 72 nM side by side, with the third slot explained |
| `review/04-why-this-target` | the ordering rule, the sources and what is missing |
| `review/05-what-a-swap-changes` | what a swap gains and loses, by specimen and assay |
| `review/06-mobile-first-screen`, `review/07-mobile-three-targets` | the same on a phone, stacked, no sideways scroll |
| `review/08-plan-laboratory-testing`, `review/09-laboratory-result` | the coded testing manifest and the scored outcomes |
| `handoff/02-review-waiting` | **generation unavailable**, with every unverified requirement named |
| `handoff/03-run-refused` | **a refusal**: an incomplete run record, refused by the fields it does not declare |
| `processed/01-guide` … `06-variants-only` | the import, the confirmation, the case, the profile, a candidate, the variants-and-RNA path |

## Scientific measurement

Separate from both of the above, and unchanged by this verification:

* The historical Helios comparison on Zhao stays as it was: **20/80 binding against 22/80 learned**,
  +2.5 percentage points, paired 95% interval −2.5 to +7.5, its registered bar not met.
* The challenger fitted in this milestone **lost**: 48 patients, 4,435 targets, binding 24/48 against
  challenger 20/48, difference −0.0833 [−0.1875, 0.0]. Binding order stays the default. The full
  record is in `docs/candidate-ranking-result.md`.
* Latency is in `docs/candidate-latency.md`: edits meet the 100 ms p95 aim at 1,000 targets;
  confirmation to a usable table is 2.95 s against an aim of 2 s, and the report says why with the
  measurement rather than a guess.

## What failed, and what it was

**`tests/research_beta.mjs` fails two checks on this machine, and this branch did not cause them.**
Both are in the cell-response workspace — the older track, not Studio: the cycling panel shows
`CVCL_0179` and `CVCL_0546` where the test expects the display names BT-474 and SW480, and the
plate-disagreement sentence for SW480 is absent. What makes them appear is data, not code: those
checks only reach that branch of the page when the frozen research cycle-response model is present
(`cycle: "research"`), and on the base-tree copy used for the before/after work it is absent
(`cycle: "absent"`), so there they pass without exercising it.

That this branch is not the cause is checkable rather than assumed: `git diff --name-only 33360d5
HEAD` touches none of `src/workspace.py`, `src/workspace.html`, `src/cell_state_view.py`,
`src/cycle_response.py`, `src/compare_view.py` or `src/cell_pick*.py`, and none of the modules this
branch does change (`vaccine_benchmark`, `qhl_studio`, `studio_local`, `candidate_*`,
`processed_intake`) is imported by any file on that path. It is left unfixed here: the build file
scopes this milestone to Studio and its scientific backend, and a fix would need the complete local
Tahoe dataset to verify rather than the partial cache on this machine.

The same run also stops later, at "published, before import", on **both** trees: a 300-second timeout
loading the published GDSC2 pair, which is this container's data, not a code change.

## Not run here, and why

* **The pilot cases** need a folder that is not in this repository; `browser_studio.cjs` reports them
  as skipped, which is the intended result and is not counted as a pass.
* **Windows and macOS.** Everything above ran on Linux in one container. The cross-platform jobs are
  in CI (`install-check.yml`, `lab-quickstart.yml`, `vaccine-pilot-install.yml`); they have not been
  run from here.
* **No real researcher data, anywhere.** Nothing in this record was measured on a patient's files.
