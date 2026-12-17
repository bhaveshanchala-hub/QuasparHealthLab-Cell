# Helios Studio

Helios Studio is the default interface of the local application: a single page for
opening one coded case, reading its reported evidence, and editing a vaccine
target draft. It sits in front of the existing case engine and changes none of it.

## Start it

Double-click `Start Helios.bat` (Windows) or run `bash "Start Helios.command"`
(macOS, Linux) from the extracted `Helios-Studio.zip`. From a checkout, run
`pilot/launch-windows.bat` or `./pilot/launch.sh`. Python 3.12 is the only
prerequisite. The first launch creates `.venv` and installs `numpy==1.26.4`;
after that the application runs with no network connection.

The browser opens `http://127.0.0.1:8787/vaccine-cases`. Cases are kept in
`qhl-pilot/Studio` under your home folder.

## What it does

| Area | Behaviour |
|---|---|
| Home | Upload composer for coded CSV or JSON, a synthetic sample case, a CSV template |
| Sidebar | Saved case history, search, file guide; collapses on desktop, becomes a drawer on phones |
| Case | Candidate targets with reported binding, RNA, display and T-cell evidence, each with its source |
| Draft | Add, remove and reorder targets; compare against the last save; save numbered versions; export JSON |
| Advanced tools | The formal workflow (`/vaccine-cases?advanced=1`): frozen rankings, outcomes, published examples, evaluation records |

## What it does not do

Studio adds no model and no prediction. The starting draft is the three lowest
supplied binding estimates, an ordering the page states. Editing a draft changes
only the selection and the evidence counts shown beside it.

- Uploads go through `src/qhl_studio.py`, which validates and then imports through
  `VaccineCase`, so every existing validation rule applies. A rejected upload
  leaves no case behind.
- Drafts live in `studio-drafts.json` beside the case (`src/studio_drafts.py`).
  They never touch the frozen ranking, the lock, the outcomes or the blinding
  record. A blinded case stays blinded in Studio.
- Scientific benchmarks, learned weights and evaluation records are untouched.

## The sphere

The animated sphere on the home screen is decoration. Its points, colours and
timing come from a fixed seed and the clock; it reads no case data, and the test
suite checks that its still frame is identical with no cases, with saved cases
and with a case open.

It is drawn with the native Canvas API (no library, no network): about 5,200
points on a slowly turning, breathing surface whose swells drift over time, two
expanding halos and a few fading specks. It runs at 30 frames per second and stops
whenever it cannot be seen: on the case screen, behind a dialog, scrolled out of
view, or in a background tab. Clicking it pauses it. With the operating system's
reduced-motion setting on, it shows one still frame and never animates.

## Files

| Path | Role |
|---|---|
| `src/studio/index.html`, `style.css`, `studio.js` | The page (inlined by the server under a strict content security policy) |
| `src/studio/dm-sans.woff2` | Bundled interface font (SIL Open Font License, `OFL.txt`) |
| `src/qhl_studio.py` | Coded-file intake and the case projection Studio displays |
| `src/studio_drafts.py` | Versioned drafts, anchored to the evidence they were made from |
| `pilot/launch_studio.py` | Launcher used by the `.bat`, `.command` and `.sh` wrappers |
| `pilot/build_studio.py` | Builds `Helios-Studio.zip` and the standalone `Helios-Preview.html` |

## Build and test

```bash
python pilot/build_studio.py dist
```

```bash
python -I tests/test_qhl_studio.py
```

```bash
python -I tests/test_studio_drafts.py
```

```bash
node tests/browser_studio.cjs .venv/bin/python 8914
```

```bash
python tests/check_studio_package.py
```

The last command builds the ZIP, verifies every file against its manifest,
extracts it to an empty folder, starts it with the platform's `Start Helios`
script and confirms the Studio is what the application serves. Continuous
integration runs all of these on Windows, macOS and Linux.
