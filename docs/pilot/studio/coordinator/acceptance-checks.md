# Acceptance checks

Every check passes before the first session. Run them from the repository root on the commit the
participants will use. If one fails, the pilot does not start.

## 1. The instrument's own tests

```bash
python -I tests/test_studio_pilot.py
```

Covers: the committed answer key matches what the code derives today, participant materials carry
no answers, the counterbalance is right, `score` refuses an empty or unregistered file, rehearsal
output is stamped and cannot be written to `result.json`, and `decide` returns `incomplete` at
zero participants.

## 2. The product's own tests

```bash
python -I tests/test_qhl_studio.py
python -I tests/test_studio_ranking.py
python -I tests/test_studio_research.py
python -I tests/test_vaccine_case.py
python -I tests/test_vaccine_benchmark.py
```

The pilot measures what these protect. A failure here means the thing being evaluated is not the
thing that was tested.

## 3. The materials build, and Studio accepts them

```bash
python -I src/studio_pilot.py materials --out /tmp/studio-pilot-check
python -I src/studio_pilot.py key > /tmp/studio-pilot-check/key.json
diff /tmp/studio-pilot-check/key.json experiments/studio-pilot-1/answer-key.json
```

The `diff` must be empty. If it is not, the code has changed since the key was committed and the
key must be regenerated **before** registration, never after.

## 4. The planted file problem still fires

Import `case-A/` into Studio. It must refuse the import and name `A3`. Then import `case-A/`
again with `coordinator-release/case-A/tcell.csv` in place of `tcell.csv`: it must be accepted.
Repeat for case B, where the duplicated target is `B3`.

If Studio ever stops refusing the duplicate, the conflicting-evidence probe has nothing to
measure and the plan needs changing before the pilot runs, not after.

## 5. The install the participant will use

```bash
python -I tests/check_studio_package.py
```

Builds `Helios-Studio.zip`, installs it in a clean environment and launches it. Also confirm by
hand, on the zip itself, that `src/studio_pilot.py` is **not** in it — the instrument holds the
marked-statement answers and must not reach a participant:

```bash
unzip -l Helios-Studio.zip | grep studio_pilot || echo "absent, as required"
```

## 6. The three registered files

```bash
python -I src/studio_pilot.py register --by "Your Name"
```

Run it once, after checks 1–5 pass. Re-running on unchanged files is harmless and reports the
existing registration; after a change to `plan.md`, `plan.json` or `answer-key.json` it refuses,
and that refusal is correct — a changed plan is a new pilot.

## 7. What must still be true afterwards

- `experiments/studio-pilot-1/result.json` still says `run: false, participants: 0`.
- No researcher has been contacted.
- The invitation text has been approved by the lab director.
- Nothing in the repository describes this pilot as having produced a result.
