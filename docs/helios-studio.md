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
`Helios/Studio` under your home folder. (A `qhl-pilot/Studio` folder made by an earlier version keeps being used where it is.)

## What it does

| Area | Behaviour |
|---|---|
| Home | Upload composer for coded CSV or JSON, a synthetic sample case, a CSV template |
| Sidebar | Saved case history, search, file guide; collapses on desktop, becomes a drawer on phones |
| Case | Candidate targets with reported binding, RNA, display and T-cell evidence, each with its source |
| Draft | Add, remove and reorder targets; compare against the last save; save numbered versions; export JSON |
| Advanced tools | The formal workflow (`/vaccine-cases?advanced=1`): frozen rankings, outcomes, published examples, evaluation records |

Processed sequencing exports — a paired somatic VCF, a tumor RNA table and a pVACseq
`all_epitopes.tsv` — are read by a separate bounded input profile, documented in
[Opening processed tumor sequencing results](processed-intake.md). Dropping those three
files on "Open my data" starts that path: the page proposes what each file is, asks for
the case details no file states, shows what was read and what was refused, and opens one
case. Nobody types JSON or a digest — Helios computes every file's SHA-256 itself and
stores the full reconciliation record with the revision.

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

## Where a case's records come from

Every case records one of three origins, and that answer comes from the person
opening the files, never from the codes inside them.

| Origin | What it means |
|---|---|
| `research` | The researcher said these are their own coded records. The only origin the Sample Map links, and the only one a contribution can be offered from. |
| `synthetic` | The researcher said these are one of the invented examples. Labelled as synthetic on the case, in the case list, in the Sample Map, in exports and in the project file; never accepted as a contribution. |
| `unknown` | Restored from a project saved before Helios recorded the origin. Kept apart from both, and no revision can be matched to it. |

- The answer is asked for in the review step before anything opens — two radio
  buttons in the browser workspace, the checkbox on the desktop page — and stored
  with the case together with a plain sentence saying what it rests on
  (`data_origin` and `origin_basis`, written by `src/qhl_studio.py`).
- A **code is not evidence of origin.** Files carrying the example codes Helios
  ships its examples under are refused on the ordinary path, naming the codes and
  pointing at the example mode. Renaming an example does not turn it into research:
  the declaration is still what gets recorded, and the stored basis says so.
- An evidence **revision has to be the same kind as its case.** A research revision
  of an example, or the reverse, is refused with the reason; so is a revision of a
  case whose origin was never recorded.
- The origin travels in the project file itself, so reopening a saved project
  cannot turn an example into research. It is checked again after save, after
  reopening in a fresh workspace, and in the removal receipt.
- The hosted workspace refuses an example as a contribution of research data
  outright (`hosted/intake.py`), whether it says so itself or carries the codes.

`tests/test_studio_origin.py` covers both paths, including a renamed example, in
the browser-local kernel, the desktop importer and the hosted intake.
`tests/kit_parity.py --kit FOLDER` compares the Studio importer field by field
against the intake prototype's own reading of its files, in the explicit synthetic
mode, and checks that the recorded origin survives save, reopening and removal. The
kit's own `parity.py` drives the ordinary path with no origin declared, so it now
stops at that refusal; that is the intended behaviour, not a regression.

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

## How targets are ordered

Studio does not sort the binding column itself. `qhl_studio.ordering()` calls the scientific engine —
`vaccine_benchmark.binding_scores`, `_is_binder` and `ranked_pick` — so the table a researcher reads and
the order the engine computes cannot drift apart. The rules, all of them pre-existing engine rules:

- **One scale at a time.** A target's binding is either an affinity in nM or a percentile (%Rank). A
  target counts as a confident binder at or below **500 nM**, or at or below **2 %Rank** when only a
  percentile is supplied. The two are different quantities with different thresholds.
- **Mixed scales are refused.** If some targets in a case give nM and others give %Rank, Studio shows
  the file order, starts no draft, and says why. It does not convert between them and does not pick one.
- **Only confident binders start a draft.** Up to three, strongest first. A target above the threshold
  stays in the table, greyed, and never starts a draft.
- **Ties keep the order of the uploaded file.**
- **No binding value, no order.** A case with no binding input at all is listed in file order and
  Studio says there is nothing to rank on.
- **Abstention is an answer.** If nothing clears the threshold, Studio starts an empty draft and states
  that no target binds at or below the threshold, rather than offering the least-bad three.
- **No learned model contributes to the order.** Where a verified model artifact exists, Studio shows a
  side-by-side comparison of binding-only versus model top-3, labelled as information, together with
  the held-out result in which that model did not rank observed responses better than binding alone.
  Where the artifact is absent or rejected, Studio says which.

Every one of these is pinned by `tests/test_studio_ranking.py` and re-checked over eight input shapes
by `python src/studio_eval.py run`.

## Asking the literature

"Ask the literature" searches the committed claim library (`experiments/evidence-library-2/library.json`,
1,582 verified claims) with BM25 lexical search. No model is involved and nothing leaves the machine.

Four questions are offered. Three search the library (supporting passages, opposing findings,
replication across study families); one reads the case record only and consults no literature (what is
not measured). Each passage is shown with its own statement, quote, citation, DOI or PMID or database
release, study population, limitations, recorded contradictions, assay context and finding direction.

Helios does not judge whether a passage supports the observation. On the committed held-out benchmark
of the earlier library, retrieval put a correct passage first for 95.2% of answerable questions while
the automatic verdict on top of it was right only 63.5% of the time and never abstained — so the
passages are shown and the researcher judges. That figure belongs to the earlier library. The library
searched now (version 2) has no benchmark scored by people, and no accuracy figure is claimed for it.
A passage is listed as a match only when it matches the wording closely on its own; see
[docs/beta/ACCURACY.md](beta/ACCURACY.md). Questions with no close match are declined rather than answered with weak matches.

**Literature has no weight in the ordering of targets.** It is evidence to read, not a score.
