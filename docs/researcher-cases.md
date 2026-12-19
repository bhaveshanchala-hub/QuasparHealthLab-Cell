# Researcher cases: can Helios evaluate your planned screen?

A case is one planned tumour-model screen. You describe it, Helios checks whether it can be used for partner
validation 1, and, if it qualifies, a blinded comparison runs. The comparison is between two ways of picking 3 of
each model's 10 planned compounds at about 0.625 µM:

- **compound and dose alone**: the comparator;
- **compound and dose plus the model's untreated tumour RNA**: the frozen model `qhl-cell-pick-model/1`.

RNA-guided picking is a **research hypothesis under evaluation**. Three independent evaluations did not beat their
baselines. The page describes compound response in tumour models. It does not select treatments, and it says
nothing about patients, vaccines or costs.

Everything runs on your machine. Cases are kept in `.data-cache/workspace/cases/`, which Git ignores. Nothing is
sent anywhere, and nothing you enter is written to the terminal.

## Launch

A laboratory rehearsing with the Helios coordinator should follow [the laboratory quickstart](lab-rehearsal-quickstart.md)
instead: it needs no Git and pins the tested version.

You need Git and Python 3.12. The install is the minimal workspace install (numpy, rdkit, duckdb).

```bash
git clone --branch claude/wizardly-newton-uzwkdv https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell.git
cd QuasparHealthLab-Cell
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-workspace.txt
.venv/bin/python src/workspace.py serve
```

On Windows PowerShell, use `py -3.12 -m venv .venv`, then `.\.venv\Scripts\python.exe` in place of
`.venv/bin/python`.

Open <http://127.0.0.1:8765/cases>. The server prints this address first. Stop it with Ctrl+C. Your cases are still
there the next time you start it.

## Shortest path: the synthetic example (about two minutes)

1. Click **Try an example**. The yellow SYNTHETIC banner stays on every screen.
2. Click **Check feasibility**. The result is **Could not verify**: the example's compound codes are invented, so no
   real model can support them. A real case stops here until coverage is verified. The example continues as a
   replay.
3. Click **Switch to Helios coordinator**, then **Make the picks (replayed) and lock them**.
4. Click **Switch to Laboratory lead**. The picks are now hidden. Click **Acknowledge the lock**, then **Release the
   example's invented outcomes**.
5. Click **Switch to Helios coordinator**, then **Score once**. Read the result: *Inconclusive*, with what that
   means under the plan.
6. Click **Download my record**. Every file in the zip is named `SYNTHETIC-…`.

Close the browser, stop the server and start it again. Then open `/cases`: the example is in the **Cases** sidebar at
*Scored*, with its result.

### What in the example is real, synthetic or replayed

| Step | How | Detail |
|---|---|---|
| Describe the screen | synthetic inputs | 24 invented organoid models from `partner_feasibility.synthetic_example` (fixed seed), with invented compound codes |
| Feasibility check | real code, synthetic inputs | `partner_feasibility.check`, run without the bundle, so the result is *could not verify* |
| Picks and lock | **replayed** | The frozen model is **not** run. The picks are drawn from each model's panel with a fixed seed and written in the real lock format, marked `synthetic` and `replayed` |
| Receipt | real code, synthetic inputs | `partner_study.make_receipt` |
| Outcome release | synthetic inputs | Invented log2 fold changes (fixed seed), with no benefit built in for any method |
| Scoring | real code, synthetic inputs | `partner_study.score`, using the registered decision rules in `sap.json` unchanged |

The example can never become a study record. Its inputs are fixed, and its record says `"synthetic": true` and
`"replayed": …`. Its scoring result says the same.

## A real case

1. **Create a case.** Give it a title and, optionally, a description of the planned screen.
2. **Describe the screen** with three coded files (column definitions:
   `experiments/partner-validation-1/data-dictionary.md`):
   - `models.csv`: one row per model. Use random codes, never names.
   - `panel.csv`: one row per model and planned compound.
   - `profile_header.txt`: the header line of the planned RNA profile only.

   **Download practice files** gives all three in the accepted format, with invented values, plus an invented
   `profiles.csv`. You can paste `models.csv` and `panel.csv` into the page, or upload them. Your work is saved as you type, and it survives a restart.
3. **Check feasibility.** The result is one of three:
   - **Eligible**: no blocking issue, the frozen bundle verified compound and gene coverage, and at least 5 donor
     groups qualify. The page also states the power: 20 donor groups is the minimum for a useful study, and 38 is
     confirmatory.
   - **Not eligible**: each blocking issue names the file and field, explains why it matters, and says what to do
     next.
   - **Could not verify**: the metadata looks valid, but the frozen bundle is not on this machine. Compound and gene
     coverage are therefore unverified. This is never reported as a pass.
4. **Picks and lock.** This step is done by the Helios coordinator, on the machine that holds the frozen bundle. The
   coordinator adds the untreated profiles (`profiles.csv`), then runs **Make and lock the picks**. That calls
   `partner_study.predict` with the frozen model, once, for every eligible model. The profiles never leave this
   machine and are never exported. A lock can never be overwritten.
5. **Receipt.** The laboratory acknowledges the lock before any outcome exists. It records an independent timestamp
   reference, for example an e-mail to the research office.
6. **Experiment and release.** The laboratory runs the panel, decides QC, then releases `tumour_response.csv`. A
   release is final.
7. **Score once.** The coordinator runs `partner_study.score`. It refuses if the record, predictions or plan changed,
   or if the outcomes were released before the receipt. Scoring runs once; a second attempt is refused, even after a
   restart.

To practise the real path on invented inputs, tick **Practice with invented inputs** when you create the case. The
real checker and model run, and the lock record and every export are labelled SYNTHETIC.

## Who sees what

This follows `experiments/partner-validation-1/blinded-workflow.md`. Choose your role under **Viewing as**.

| Role | Before the result | After the result |
|---|---|---|
| Laboratory lead | The panel to run, the lock fingerprint and the receipt. **Not** the picks | The picks for both methods, and the result |
| Plate reader | The plate map only: 10 compounds per model, no picks | The same as the laboratory lead |
| Helios coordinator | The picks, and which method made each. No outcome before the receipt | The result |

**Download my record** gives each role a zip containing only what that role may hold. Before the result, the
laboratory's zip has no `predictions.csv`. The plate reader's zip holds only the plate map and the feasibility
report.

On one shared computer, the role switch is a display rule, not access control. The blinding itself is procedural, as
in the study plan. In a real study, the laboratory and the coordinator use separate installs, described next. There,
the blinding is structural: the laboratory's install never receives the picks before the result.

## Two installs: the laboratory and the Helios coordinator

Each side runs its own copy of the app on its own computer, with its own case folder. They share no folder and no
database. Each page shows **one next action**. That is either a button that downloads exactly one file to send, an
**Import** button for the file the other side sends, or the step to do. Files move by your usual secure route, such
as e-mail or a shared folder. Do not unpack or edit them.

| # | Who | The page says | File (SYNTHETIC- prefix on a practice case) | What it holds |
|---|---|---|---|---|
| 1 | Laboratory | **Send handoff to coordinator** | `<case>-step1-metadata-for-coordinator.zip` | The three coded metadata files and the laboratory's own check |
| 2 | Coordinator | **Send verification report to lab** | `<case>-step2-verification-for-lab.zip` | The eligibility check against the frozen model |
| – | Laboratory | **Send profiles.csv to coordinator** | your own `profiles.csv`, sent outside the app | Untreated RNA profiles; the laboratory's install never stores them |
| 3 | Coordinator | **Send lock record to lab** | `<case>-step3-lock-for-lab.zip` | `record.json` (fingerprints only) and the plate map. **No picks** |
| 4 | Laboratory | **Send acknowledgement to coordinator** | `<case>-step4-acknowledgement-for-coordinator.zip` | `receipt.json` |
| 5 | Laboratory | **Send released outcomes to coordinator** | `<case>-step5-release-for-coordinator.zip` | `tumour_response.csv`, its release time, the receipt |
| 6 | Coordinator | **Send result to lab** | `<case>-step6-result-for-lab.zip` | `result.json`, and now `predictions.csv` |

The case keeps the laboratory's case id on both installs. The lock is identified by the SHA-256 of `record.json`.
Every file in a transfer is checked against its SHA-256 on import. A file for another case, another lock or the other
install is refused with a message naming both. Nothing is changed, and the case stays usable. Importing the same file
again changes nothing and says so. A lock, receipt, release and result are each written once, and a restart of either
app keeps the state.

**Eligibility and study size are separate.** The check reports three milestones: 5 eligible donor groups make the
screen technically eligible (a pilot), 20 make a useful study, and 38 are the planned confirmatory study. Without the
frozen bundle the laboratory's own check reads *could not verify*. Its page lists what it did check, and what the
coordinator still has to verify: compound coverage, and gene coverage of at least 90%. The count can only go down
after that verification.

### Rehearse it with invented data

**On two computers**, which is what an outside laboratory does: the laboratory follows
[the laboratory quickstart](lab-rehearsal-quickstart.md) (Windows PowerShell or macOS Terminal) and the coordinator
follows [the coordinator steps](coordinator-rehearsal.md). Every practice input comes from the laboratory's own page:
**Download practice files** gives the metadata and an invented `profiles.csv`. After the laboratory acknowledges the
lock, the release panel offers **Download invented outcomes for this practice case**. No outcomes exist on either
side before that point.

**On one computer**, use two terminals, two work folders and two browser windows (a private window for one side is
enough). Do not copy anything between the work folders.

```bash
.venv/bin/python src/workspace.py --work-dir rehearsal/lab serve --site lab --port 8801 --bundle rehearsal/no-bundle
```

```bash
.venv/bin/python src/workspace.py --work-dir rehearsal/coordinator serve --site coordinator --port 8802
```

The laboratory opens `http://127.0.0.1:8801/cases` and the coordinator opens `http://127.0.0.1:8802/cases`. Then
follow the two quickstarts. Each page's **Next** box names the one thing to do.

`tests/browser_two_site_rehearsal.cjs` runs both sides in two real browsers against two server processes, taking
every laboratory input from the laboratory's page. It restarts both servers after the lock and again after the
result. It inspects every file the laboratory holds before scoring, and tries a wrong-case import, a wrong-install
import, and repeated imports, release and scoring. `QHL_LAB_ROOT` and `QHL_LAB_PYTHON` run the laboratory from a
separate install. The coordinator needs the frozen bundle.

```bash
node tests/browser_two_site_rehearsal.cjs .venv/bin/python OUTDIR
```

`tests/browser_lab_quickstart.cjs` runs the laboratory's side exactly as the quickstart describes, on a clean
install. Its coordinator is `tests/replay_coordinator.py`, whose lock is a labelled replay, not the model. CI runs it
on Windows, macOS and Linux (`.github/workflows/lab-quickstart.yml`).

## How to read the result

The page shows the registered verdict word for word, a plain-language meaning, and the primary contrast with its 95%
interval. It also shows the two falsification controls: one shared profile for every model, and another donor's
profile. It gives no per-compound explanation and no confidence score, because the model has no validated one.

**Inconclusive** means the 95% interval includes zero, so neither a benefit nor a harm is shown. It also means the
90% interval is too wide to rule out a 0.05 log2 fold-change difference, so the two methods are not shown to be
equivalent either. It is neither evidence for nor evidence against RNA-guided picking. The thresholds cannot be
changed after the fact. A new, separately locked study with more donor groups would be needed.

## Tests

- `tests/test_screen_case.py` covers:
  - stages and recovery after a restart;
  - one-time lock, receipt, release and scoring, including concurrent clicks and an unlocked race;
  - order and role rules, and blinding in views and exports;
  - *could not verify* never counting as a pass;
  - blockers named by file and field, and every registered verdict in plain words;
  - the HTTP routes.

  With the frozen bundle present, it also checks that a case's picks are byte-identical to
  `partner_study.py predict`.
- `tests/test_two_site.py` covers the two-install handoff without private data. The coordinator side uses a replayed
  lock unless the frozen bundle is present, and the test says so. It checks that the laboratory's install holds no
  picks, method names or `predictions.csv` before the result, in any role or download. It checks that wrong case,
  wrong lock, wrong install, damaged files and mismatched outcomes are refused and change nothing, that repeated
  imports are harmless, and that state survives a restart. It runs both installs as HTTP servers. With the bundle, it
  checks that the coordinator's picks are byte-identical to `partner_study.predict`. It also checks the practice
  files. They carry every input the laboratory needs before the lock, and no outcomes. Their identifiers equal the
  frozen bundle's, and the bundle finds them eligible. Invented outcomes are offered only to the laboratory, only for
  a practice case, and only after the lock is acknowledged.
- The browser walkthrough was run with Playwright against the actual page: the example, a restart, an incomplete
  case, and the real bundle path on practice inputs. See the pull request for what ran and where.
