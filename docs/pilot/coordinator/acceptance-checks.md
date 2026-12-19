# Helios pilot — acceptance checks (COORDINATOR ONLY)

Run these against the **exact build** you will use for sessions, in a directory separate from
any participant work directory. Two data-integrity defects were found on commit `f8a1950` and
corrected afterwards; checks 1 and 2 confirm the correction. All checks are automated in the
repository so you can reproduce them on your build.

Use Python 3.12 with NumPy 1.26.4 in a virtual environment, from the project directory. Record
the full commit, date, OS and browser you tested.

## Check 1 — an invalid outcome upload never overwrites the saved result

A measured-outcomes upload that contains **any** invalid row (an unregistered candidate, the
wrong patient, an undeclared specimen, or a self-contradiction) must be **refused in full**,
leaving the previously accepted result, its version, its fingerprint and its history unchanged.
A fully-valid upload that **changes** the accepted record is a correction and must require an
**explicit reason**. Identical re-imports stay idempotent (no version bump).

```bash
python -I tests/test_vaccine_audit.py        # includes atomic-replacement and correction-reason tests
```

Expected: `All … vaccine_audit tests passed.` In the browser, uploading an outcomes file with an
unknown candidate must show a **refusal** and leave the saved verdict unchanged
(`tests/browser_vaccine_pilot.cjs`).

## Check 2 — prior outcome exposure permanently voids a blinding claim

If an outcome is shown **before** the ranking is frozen, the case must record a persistent,
irreversible exposure fact. Declaring **Blinded evaluation** afterwards must **not** report
verified blinding, and the exported record must carry the exposure fact. A case declared
blinded **from creation** never exposes an outcome and keeps verifiable blinding through the
freeze. This is covered by the exposure tests in:

```bash
python -I tests/test_vaccine_audit.py
```

## Check 3 — existing controls still hold

```bash
python -I tests/test_vaccine_case.py
```

Confirms: all four candidates appear even with no evidence; the top-3 is taken **before**
outcomes; a responder outside the top-3 is reported at its true rank; the three verdicts
(hit / miss / indeterminate) are computed correctly; and outcomes are refused before the freeze.

## Check 4 — the two pilot tasks on the corrected build, in a real browser

```bash
node tests/browser_pilot_tasks.cjs  <python>  <repo>  <out-dir>
```

Drives both counterbalanced tasks through a clean NumPy-only install exactly as the participant
cards instruct (blinded practice case, assigned order, freeze, release-after-order), then checks
the recorded-ranking verdict against the private [answer key](answer-key.md): **Task A = HIT**,
**Task B = INDETERMINATE**. It then restarts the server on the same work directory, reopens each
case, and confirms the order, SHA-256 and verdict reproduce. Screenshots and a JSON receipt are
written to the output directory.

If any check fails on your build, **do not run sessions** — report the failure and the exact
commit, and wait for a corrected build.
