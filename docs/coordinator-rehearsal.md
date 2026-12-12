# Practice rehearsal: coordinator steps

The other half of [the laboratory quickstart](lab-rehearsal-quickstart.md). You act as the Helios coordinator on a
**separate install** from the laboratory's. You only exchange the files the pages name. The rehearsal uses invented
data only.

Pinned version: commit `0e0a85b3b48ce134b71e734dcfa4e39cce4f0df8`, the same as the laboratory's.

## 1. Prerequisites

- The same download and install as the laboratory's quickstart (section 2), in its own folder. Do not reuse a folder
  that holds other cases.
- **The frozen bundle `qhl-cell-pick-model/1`.** It is not in the repository. Copy the folder from where you keep it
  to `.data-cache/cell-pick-1/bundle` inside your install, or pass `--bundle PATH` when you start the app. It holds
  `manifest.json`, `arrays.npz`, `compounds.json`, `gene_ids.txt` and `profiles.npz`, with `arrays_sha256`
  `35f95bdb65d6f9dcf2d641042e7adbc82f9fedf60b965241f2dbd2ca78fba182`.

## 2. Start

- Windows: `.\.venv\Scripts\python.exe src\workspace.py serve --site coordinator`
- macOS: `.venv/bin/python src/workspace.py serve --site coordinator`

The terminal must print `Frozen model: verified (qhl-cell-pick-model/1).` If it prints `NOT FOUND`, fix the bundle
path before the laboratory sends anything. Then open <http://127.0.0.1:8765/cases>. The header says
**Helios coordinator install**. To come back after closing, start it again from the same folder; each case reopens
at its step.

## 3. Steps

The box at the top of the case says what to do next.

| You receive | Then the page says | Do this |
|---|---|---|
| `…-step1-metadata-for-coordinator.zip` | (start page) | **Import a file** and choose it. The case opens under the laboratory's case id. |
| | **Verify eligibility with the frozen bundle** | Click **Verify eligibility**. For the practice files, the result is *Eligible: 21 donor groups*. |
| | **Send verification report to lab** | Click it and send the downloaded file. |
| `profiles.csv` | **Add profiles.csv from the lab, then lock the picks** | Click **Add profiles.csv**, then **Upload profiles.csv** and choose it. |
| | **Make and lock the picks** | Click it. The frozen model runs once (a few seconds). |
| | **Send lock record to lab** | Click it and send the downloaded file. It holds the lock record and the plate map, never the picks. |
| `…-step4-acknowledgement-for-coordinator.zip` | **Import the lab's acknowledgement when it arrives** | Click **Import the lab's acknowledgement** and choose it. |
| `…-step5-release-for-coordinator.zip` | **Import released outcomes when the laboratory sends them** | Click **Import released outcomes** and choose it. |
| | **Score once** | Click it. Scoring uses the registered plan, once. |
| | **Send result to lab** | Click it and send the downloaded file. |
| | **Result sent to the laboratory. Nothing else to do on this case.** | Done. |

A file for the wrong case or install is refused with a message saying so, and nothing changes. Importing the same
file again changes nothing.

## 4. Telling whether the laboratory finished without coaching

Do not explain anything beyond the quickstart unless the laboratory asks. For each question, note the time, the
step on their page and what they asked. The rehearsal is complete without coaching when all of these hold:

1. the three laboratory files arrived in order (handoff, acknowledgement, released outcomes), plus `profiles.csv`
   after your verification report;
2. each imported on the first try, or a refusal message alone let them fix it;
3. they report the page showing **Read the result**, with the verdict shown on your page and the SYNTHETIC PRACTICE
   label;
4. they asked no question that the quickstart answers.

Their own report says the first step where they needed help. Treat the run as an operator test of the instructions.
It is not a laboratory result, and it is not evidence about the model.
