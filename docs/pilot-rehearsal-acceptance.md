# QHL pilot rehearsal — independent-review acceptance report

**Scope.** An independent review of commit `f8a1950` found two reproducible
defects that the then-current tests did not catch. This report records the fix
for each, the verification, the participant- and coordinator-ready pilot
packages, a plain-English capability statement, and the remaining blockers to a
four-person usability pilot. Branch `claude/qhl-vaccine-case`, draft PR #30 (kept
in draft; not merged, not deployed; no researcher has been contacted).

**Commit under test:** `c0f5dba`
(parent fixes: `04bdb9c` the two defects; `c0f5dba` the corrected pilot package).

**Research use only.** Everything here ranks *existing* recognition or response
propensity among already-selected candidates, or retrieves *sourced literature*.
Nothing here is a probability of patient benefit, a clinical recommendation, or
independent external validation. Negative results are stated as negative results.

---

## 1. The two defects — before / after

The strongest evidence is that this round's new regression tests **fail on the
pre-fix source** (`f8a1950`) and **pass at the fixed commit**. The tests were run
against a checkout of `f8a1950` (its `src/` untouched) and against `HEAD`, both on
a clean NumPy-only install.

### Defect 1 — an invalid outcome upload could overwrite or corrupt the accepted result

**Before (`f8a1950`).** An outcome file with a bad row (an unregistered candidate,
or a row for the wrong patient) was partially accepted: valid rows were stored and
the bad row dropped, silently replacing the previously accepted result. On the
pre-fix source the new tests raise:

- `test_invalid_replacement_preserves_saved_hit` → *"an upload with an
  unregistered candidate must be refused in full"*
- `test_vaccine_case::test_outcome_provenance_enforced` → *"an upload containing a
  wrong-patient row must be refused in full"*
- `test_legitimate_correction_requires_explicit_reason` → *"a correction to the
  accepted record must require an explicit reason"*
- `test_invalid_replacement_preserved_across_restart` → *"after restart an invalid
  replacement must still be refused"*

**After (`c0f5dba`).** `import_outcomes()` validates every row **before** storing
anything. If any row fails, the whole upload is refused with a message that names
the failing rows and says it was *refused … failed validation*; the previously
accepted result, its version, content fingerprint and audit history are untouched.
A legitimate change to an already-accepted result now requires an explicit written
reason, which is recorded in the version audit. Verified over saved hit, miss and
indeterminate results, across a server restart, and in the downloaded record.

### Defect 2 — prior outcome exposure was not tracked, so blinding could be claimed after the fact

**Before (`f8a1950`).** The `VaccineCase` object had **no**
`outcome_exposed_before_freeze` concept at all — the three Part-2 tests fail on the
pre-fix source with `AttributeError: 'VaccineCase' object has no attribute
'outcome_exposed_before_freeze'`. A case that had already seen outcomes (e.g. a
paired pre/post import before the ranking was frozen) could still be switched to
"blinded" and would present as a clean blinded study.

**After (`c0f5dba`).** The first time outcomes are seen before the ranking is
frozen, the case records a permanent `outcome_exposed_before_freeze` fact (with
detail), written atomically to `meta.json`. It is irreversible within that case:
it survives a restart, cannot be cleared, and travels in the downloaded record.
`blinding_verifiable` is false whenever exposure happened before freeze;
declaring "blinded" after exposure returns a warning and does **not** flip the
case back to verifiable. A case declared blinded **from creation** keeps protecting
its outcomes until release and stays verifiable. Import time is distinguished from
visibility. Enforced in the Python API, the HTTP API, the stored history and the
downloaded record.

---

## 2. Test results and screenshots

**Full regression run at `c0f5dba`** (full venv; `python -I <file>`, no pytest):

| Suite | Result |
|---|---|
| `test_vaccine_audit.py` | **28 passed** (incl. 7 new defect tests) |
| `test_vaccine_case.py` | **35 passed** |
| `test_vaccine_part3 / _benchmark / _feasibility / _induced / _weights_proof` | OK |
| `test_zhao_eval / _zhao2026 / _zhao_diag / _zhao_record` | OK (zhao_eval: workbook-gated real run skipped, as designed) |
| `test_sahin2026 / _sahin2026_retro / _tg4050` | OK |
| `test_literature_evidence / _literature_view / _published_cases (13) / _helios_case / _screen_case` | OK |

19 suites, **0 failures**. The two affected suites (`test_vaccine_audit` 28,
`test_vaccine_case` 35) also pass on the **clean NumPy-only install**
(`numpy==1.26.4`, no duckdb/rdkit).

**Browser workflow on the clean NumPy-only install** (real Chromium):

- `tests/browser_pilot_tasks.cjs` — both counterbalanced pilot tasks, created as
  blinded-from-creation practice cases, record+freeze the assigned order, import
  observations, read the app's verdict, then restart the server and reopen:
  - Task A = **HIT** (first measured positive at rank 2), frozen-before-outcomes =
    yes, SHA-256 `b93b6cd8…`, reproduces after restart, 0 page errors.
  - Task B = **INDETERMINATE** (first measured positive at rank 4),
    frozen-before-outcomes = yes, SHA-256 `6de635b5…`, reproduces after restart,
    0 page errors.
- `tests/browser_vaccine_pilot.cjs` — authentic four-candidate pack: indeterminate,
  hit and miss scenarios pass; an unknown-candidate outcome upload is **refused in
  full** with the saved MISS preserved; a self-contradictory upload is refused with
  the saved result preserved; 0 page errors.

Both harnesses run in the cross-OS (Ubuntu / macOS / Windows) `vaccine-pilot-install`
CI job. Screenshots captured by `browser_pilot_tasks.cjs`:
`pilot-task-A.png`, `pilot-task-A-restart.png`, `pilot-task-B.png`,
`pilot-task-B-restart.png` (plus a `pilot-tasks-receipt.json` with the SHAs).

---

## 3. Exact tested commit and install commands

Commit: `c0f5dba` on `claude/qhl-vaccine-case`. Minimal install (the pilot does
**not** need duckdb/rdkit); from a clean checkout:

**macOS / Linux**
```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install numpy==1.26.4
python src/workspace.py serve --port 8787
```

**Windows (PowerShell)**
```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install numpy==1.26.4
python src\workspace.py serve --port 8787
```

Then open `http://127.0.0.1:8787/vaccine-cases` in a browser on the same machine
(loopback only). The full guide is `docs/pilot/participant/installation-guide.md`.

---

## 4. Participant-ready package

`docs/pilot/participant/` — hand only this folder to a researcher. It contains **no
expected answers**.

- `researcher-intro-onepager.md` — what QHL is and what the session asks.
- `installation-guide.md` — the minimal install above, all three OSes.
- `task-A.md`, `task-B.md` — one card per task: the assigned recording order, the
  explicit **Blinded** mode selection, the four immune questions, and the
  hit/miss/indeterminate *definition* (methodology, not the result). The verdict
  the task produces is not disclosed.
- `feedback-questionnaire.md` — post-session questionnaire.

Task input files: `examples/vaccine-cases/pilot-tasks/task-A|task-B/candidates.csv`
(participant-facing). All synthetic; no real patient data.

---

## 5. Coordinator-ready package

`docs/pilot/coordinator/` — **coordinator only; never on a participant screen.**

- `README.md` — the counterbalanced four-participant design (QHL vs each
  researcher's usual workflow), handoff rules, and the rule that outcome files are
  released **only after** the recording order is written down.
- `answer-key.md` — expected results (Task A = HIT, Task B = INDETERMINATE), to
  verify privately; never shown to participants.
- `scoring-guide.md` — independent completion/accuracy measurement, paired
  recording+interpretation times, the yes/no fields, and the analysis rules.
- `acceptance-checks.md` — the checks to run on the pinned build before any session.
- `coordinator-checklist.md` — per-participant step-by-step.
- `observations-template.csv` — the eight counterbalanced rows to fill in.
- `qhl_pilot_summary.py` — dependency-free (`python -I qhl_pilot_summary.py
  observations.csv`) counts and paired-time summary. On a blank template it reports
  everything pending — it manufactures no results.
- `invitation-email-draft.md` — honest invitation with placeholders.

Outcome files `examples/vaccine-cases/pilot-tasks/task-A|task-B/observations.csv`
are coordinator-released after the order is recorded.

---

## 6. Plain-English capability statement

QHL, as it stands, is a **local, reproducible bookkeeping and ranking tool** for
neoantigen vaccine candidates. For a case a researcher builds, it will:

- rank already-selected candidates by the inputs provided, record the ranking, and
  **freeze it with a fingerprint before any outcome is seen**;
- after outcomes are imported, show a plain recorded-vs-measured comparison at a
  budget of three (hit / miss / indeterminate), preserving missing responses;
- refuse an invalid or self-contradictory outcome upload **in full**, keeping the
  last accepted result, and require a written reason for a legitimate correction;
- permanently record if outcomes were seen before the ranking was frozen, so a
  blinded claim cannot be made after the fact;
- retrieve **sourced** published literature claims, shown separately from the
  researcher's own measurements and from any model prediction.

What it is **not**: it does not estimate a probability that a patient will benefit,
it makes no efficacy or clinical claim, and it has not been validated against an
independent external cohort. Its one head-to-head predictive test to date (Zhao et
al. 2026, held-out) was a **negative result** — the learned ranking did not beat
the binding-affinity baseline, so binding stays the default and the result is
published as negative.

---

## 7. Remaining blockers to a four-person usability pilot

1. **No human-subjects/coordinator sign-off recorded.** The materials are ready;
   the pilot still needs a coordinator to own scheduling, consent for recording
   times/feedback, and the counterbalance assignment. (Process, not code.)
2. **Single-machine, loopback only.** Each participant runs the server on their own
   machine at `127.0.0.1`; there is no shared or hosted instance, by design. The
   coordinator must confirm each participant can install Python 3.12 locally.
3. **"Usual workflow" arm is self-reported.** Accuracy/time for the comparison arm
   depends on each researcher's own tools; the coordinator must define how that arm
   is timed and scored consistently (the scoring guide gives the fields, not the
   tools).
4. **Tasks are synthetic by design.** They exercise the workflow, not real
   immunogenicity; results speak to usability and correctness of the tool, not to
   biological performance.
5. **No external validation.** Stronger claims (see §6) would need an independent,
   pre-registered, blinded cohort with outcomes held by a third party — out of
   scope for a usability pilot.

### What additional independent evidence would support stronger claims

- A **pre-registered, blinded held-out cohort** whose outcomes are held by an
  independent party and released only after the frozen ranking is submitted —
  enough patients for a pre-specified effect size, with the analysis plan fixed in
  advance.
- **Independent reproduction** of the install-to-score workflow by a party outside
  this project, on their own hardware.
- A **calibration study** before any probability-of-benefit language could be used
  at all — none is made today, and none should be until such a study exists.
