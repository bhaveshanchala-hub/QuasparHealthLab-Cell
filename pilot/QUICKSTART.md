# Helios researcher pilot — quickstart

This is the versioned package for the four-person Helios usability pilot. It runs
entirely on one local machine (loopback `127.0.0.1`); nothing is sent anywhere.
The exact commit this package was built from is recorded in `MANIFEST.json`.

**Research use only.** Helios records and freezes a candidate ranking, then compares
it to measured immune outcomes and surfaces sourced literature. It makes **no**
probability of patient benefit and **no** efficacy claim.

---

## 1. Prerequisites

- **Python 3.12** — <https://www.python.org/downloads/>.
  Check: `python3.12 --version` (macOS/Linux) or `py -3.12 --version` (Windows).

Nothing else. The launcher installs the one dependency (NumPy) into a local
virtual environment the first time it runs.

## 2. Launch (coordinator, on the prepared machine)

Use a fresh participant id for each person so their cases never mix. Always pass
the id for a pilot session: it opens the formal pilot workflow the task cards use.

- **macOS / Linux** — in Terminal:
  ```bash
  ./pilot/launch.sh P1 8787
  ```
- **Windows** — in PowerShell or Command Prompt:
  ```powershell
  pilot\launch-windows.bat P1 8787
  ```

The arguments are the participant id (`P1`…`P4`) and the port (default `8787`).
On first run the launcher creates the environment, installs NumPy, then opens
`http://127.0.0.1:8787/vaccine-cases?advanced=1`. Stop the server with **Ctrl-C**. To reset a
participant, delete their work folder under `~/Helios/<id>` (`%USERPROFILE%\Helios\<id>` on Windows).

Double-clicking a launcher, or running it with no id, opens **Helios Studio**
instead (`/vaccine-cases`, work folder `Helios/Studio`). Studio is the everyday
interface for exploring one case; it is not the pilot task workflow. The formal
workflow stays one click away under **Advanced tools**. See `docs/helios-studio.md`.

## 3. What each person receives (participant materials only)

Hand the participant **only** these, from `docs/pilot/participant/`:

- `researcher-intro-onepager.md` — what Helios is and what the session asks.
- **one** task card — `task-A.md` **or** `task-B.md` (assigned order; **no answers**).
- the matching candidate file — `examples/vaccine-cases/pilot-tasks/task-A/candidates.csv`
  or `task-B/candidates.csv`.
- `feedback-questionnaire.md` — after both tasks.

The coordinator keeps everything in `docs/pilot/coordinator/` (design, answer key,
scoring guide, observations template) **off the participant's screen**, and releases
the matching `observations.csv` **only after** the participant has saved and frozen
their order. See `docs/pilot/README.md` and `docs/pilot/coordinator/README.md`.

## 4. Reading the result — missing data and uncertainty

The comparison panel is explicit about what is and is not known:

- **Measured vs unmeasured** are reported as separate denominators. A **blank**
  response cell means **unknown**, never "no".
- **Hit / miss / indeterminate**: a hit needs a measured positive in the top three;
  a miss needs three measured negatives; otherwise the result is **indeterminate**
  (an unknown in the top three prevents a definite miss).
- **Blinding** is reported separately from the scoring-table import. A case only
  shows verifiable blinding when it was created with exposure tracking and no
  outcome was visible before the freeze; otherwise it is labelled "treat as
  retrospective." Software cannot prove what a person read outside the app.
- Helios does not output a probability of benefit.

## 5. The downloadable research record

On the case page, **"Download the case record (JSON)"** saves the frozen ranking,
its SHA-256, the recorded-vs-measured verdict, the denominators and the study-mode
labels. This is the record the participant shows the coordinator (the same thing
they would show from their usual tool for the comparison task).

## 6. Rebuild this package

From a checkout, `python -I pilot/make_pilot_package.py --out <dir>` rebuilds the
versioned package from the current commit and writes `MANIFEST.json` + `SHA256SUMS.txt`.
