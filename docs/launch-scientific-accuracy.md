# What has been established, and what has not

Five different things get called "accuracy". They are reported here separately and they are not
combined into one number, because they measure different claims and are supported by very different
amounts of evidence. A passing software test says nothing about predictive accuracy.

**This release changed none of it.** The commit this describes is
`59f9f2fc55d9af12b614b29c9ba40580c3737b3e` on `claude/helios-studio-release`. No benchmark, weight,
threshold or historical result was altered; no weights were fitted; no training from researcher
uploads exists anywhere in the application. The work in this release was privacy, performance,
workflow coverage, interface quality, CI and deployment. The numbers below are the same numbers,
re-stated against the new commit.

## 1. Software and record correctness — tested

| Check | Result |
|---|---|
| Python test files in `tests/` | **84 files, every one passed**, 0 failures (6 individual tests skipped when the kit's folders are supplied, 11 without them; see below) |
| `tests/browser_workspace.cjs` (the real page in a browser) | **16 checks passed** |
| `tests/browser_sample_map.cjs --pilot …` | **5 groups passed**, including both pilot cases against the coordinator's answer key |
| `tests/browser_studio.cjs` (desktop Studio) | passed |
| `hosted/tests/test_hosted.py` · `test_serve.py` · `test_backup.py` · `test_pipeline.py` · `test_records.py` | 23 · 1 · 2 · 13 · 1 tests, all passed |
| `hosted/tests/run_browser.py` | passed |
| `tests/test_sample_map.py --revisions …` (the launch kit's own scenarios) | **both scenarios reproduce exactly**, including every row citation |

**Skipped tests, named rather than counted as passes.** In the final run, with the kit's `--pilot` and
`--revisions` folders supplied, 6 tests were skipped: 4 in `test_workspace.py`, 1 in
`test_external_test.py`, 1 in `test_zhao_eval.py`. They need data or model files that are not part of
the repository. Without those folders, 5 more are skipped in `test_sample_map.py` — the kit-gated
scenarios — which is why the suite is run with them: all 48 of its tests then run and pass.

Four more browser checks were added in the final pre-launch round and all pass at this commit:
`tests/browser_privacy.cjs` (the two reproduced privacy defects — 8 checks),
`tests/browser_privacy_sweep.cjs` (every request's destination, headers and body, online and offline,
plus the refusal when the boundary cannot be established — 9 checks),
`tests/browser_multi_specimen.cjs` (several specimens, crosswalk, map, export, save and reopen —
9 checks) and the project reopen through the file picker inside `tests/browser_workspace.cjs`.
`docs/launch-privacy.md` reports them in full.

Three browser checks were added earlier in this release and are included above:
`tests/browser_formats.cjs` (the same case as one CSV, as split assay tables and as JSON, plus the
desktop engine on the same bytes — 6 checks), `hosted/tests/browser_visitors.cjs` (two visitors at once
and clearing one — 13 checks, run against the packaged application) and
`tests/browser_sample_map_changes.cjs` (the desktop Sample Map's What changed? view against the
engine's own answer for the same pair — 8 checks).

What this establishes: the application reads a researcher's file, shows the rows that are in it,
names the file and row behind each value, refuses files it cannot read with an exact reason, and
reports changes between two revisions correctly. **It establishes nothing about biology.**

## 2. Literature retrieval — evaluated earlier, not re-measured here

The retrieval evaluation and the blinded extraction audit belong to earlier milestones and are
recorded in `docs/evidence-library.md`, `docs/literature-evidence.md` and
`docs/scientific-capability-report.md`. **No new retrieval measurement was made in this release**, so
no new number is claimed. What was checked here is a boundary, not a score: the browser workspace
makes no literature request at all, and no filename, identifier or value from a researcher's file
leaves the tab.

## 3. The predictive model — a negative result, unchanged

The pre-registered held-out evaluation of candidate ranking (Zhao ELISPOT endpoint, 30% held out,
budget 3, primary endpoint coverage@3):

| | Binding-affinity baseline | Learned model |
|---|---|---|
| Patients with more than 3 eligible targets | 80 | 80 |
| coverage@3 | **0.250 — 20 of 80** | **0.275 — 22 of 80** |

- Difference **+2.5 percentage points**, from 3 patients gained, 1 lost, 76 unchanged.
- Paired **95% interval [−2.5, +7.5] points — it includes zero**.
- The registered rule was: show the learned ranking by default only if the gain is at least
  +5 points **and** the interval excludes zero. **Neither condition is met.**
- **Decision: ranking by binding affinity remains the default. The result stands as negative.**

**No weights were fitted, adjusted or promoted in this release**, and nothing in the browser
workspace trains on a researcher's file. A two-and-a-half point difference resting on a net of two
patients, with an interval spanning zero, is not evidence that the learned method is better.

## 4. Application performance — measured, with targets partly unmet

Reported in full in `docs/launch-performance.md`. In short: at 20 and 100 targets every interaction
target is met (50–69 ms to edit a draft, 87–145 ms to reopen a case). At 1,000 targets the
application is slower than the provisional targets allow (191 ms to edit a draft, 1.35 s to reopen a
case, 2.7 s to open a file against a 2 s target). The engine takes about 2.5 seconds to start in the
tab on every visit. These are local measurements, not public-site measurements.

## 5. Researcher usability — not measured

**No human participant has used this software.** No usability figure, satisfaction score or
time-on-task is claimed. The pre-registered pilot protocol exists (`docs/studio-pilot.md`) and has
not been run. Nothing in the automated checks is a substitute for it, and none of the synthetic
walkthroughs in `tests/` should be described as human testing.

## Limitations that apply to all of the above

- **The application reviews supplied evidence. It does not establish vaccine response, immune
  response or clinical benefit**, and it must not be presented as doing so.
- A measurement that is missing stays missing. Unknown, conflicting, withheld and unsourced results
  are preserved as those states and are never resolved into a positive or negative call.
- **Coded identifiers are not proof of anonymity.** That a file contains codes rather than names
  establishes nothing about consent, approval or re-identification risk.
- The privacy properties stated in `docs/launch-privacy.md` and the test output are **what the
  tests show** — no outbound request during a case, nothing written to server logs, nothing left in
  the application after clearing. They are not an independent security or compliance audit, none has
  been done, and **forensic erasure of memory is not claimed**.
- The measurements, the benchmark and the tests were all produced by the same project. Nothing here
  has been independently replicated.
