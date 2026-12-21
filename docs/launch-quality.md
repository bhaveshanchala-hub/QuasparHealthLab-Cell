# Application quality walkthrough

A pass through the browser workspace as a researcher meets it, on a 1440 × 900 desktop and a 390 × 844
phone, with researcher-style coded files generated for the walk rather than the synthetic sample. Every
defect listed below was reproduced in a browser before it was changed, and each is now held by
`tests/browser_quality.cjs`, which fails on the old behaviour.

Nothing here measures research accuracy. The evaluation, its weights and its thresholds were not
touched: binding baseline 20/80, learned model 22/80, +2.5 points, 95% interval −2.5 to +7.5 points,
registered threshold not met.

## What was wrong, and what it is now

### 1. The engine start said one thing and then stopped

**Before.** The strip under the composer read `Starting the research engine…` and its bar filled to
100%, then sat there for roughly two seconds while Pyodide started. A researcher on a first visit had
no way to tell a slow start from a stuck page, and nothing explained why a research application was
downloading 18 MB before it would open a file.

**Now.** The start is reported in four named steps, and the bar is deliberately held short of its end
until the engine is actually ready:

| Step | Bar | When |
| --- | --- | --- |
| `Preparing the research engine…` | 0% | the page has loaded |
| `Loading the research engine… 14.7 of 18.0 MB` | 0–60% | while the engine files arrive, with real byte counts |
| `Starting the research engine…` | 65% | the browser's own no-connection rule is in force and proved |
| `Preparing the research tools…` | 90% | the Python runtime is up; the engine code is being unpacked |
| `Ready to open files.` | bar removed | `Open my data` becomes available |

Under the strip, shown only until the engine is ready:

> Helios runs its engine inside this tab, so the engine is downloaded once and then kept by your
> browser. The wait is for the engine, not for your files: no file is opened until it is ready, and
> none of them is uploaded.

Measured on this machine, warm: 115 ms to the first line, 335 ms for the download, 2,408 ms to
`Preparing the research tools…`, 3,012 ms to ready. The download step is near-instant against a local
server; on a real connection it is the longest step, which is why it carries the byte counts.

### 2. Every row of the table read the same

**Before.** With researcher-style identifiers — a long shared case prefix and a short number — the
Target column showed `PT-WSMXWVFHW7-0…` on every row, because the column clipped from the right and
the right-hand characters are the only ones that differ. The draft panel did the same. Two targets
could not be told apart anywhere in the interface.

**Now.** The shared prefix is worked out once when a case opens (`stemOf` in `src/studio/studio.js`)
and only the prefix is allowed to shrink; the characters that distinguish two targets always stay on
screen: `PT-WSMXWVRKE… 006`. The identifier is still one run of text in the document, so it reads,
selects and copies whole, and the full code remains in the row's title and accessible name.

The prefix is only separated when it is at least four characters, ends on a separator (`-`, `_`, `.`),
and every target has at least two characters after it. A set of unrelated identifiers is left alone.

### 3. Controls that went nowhere, and a page this build does not serve

**Before.** The browser workspace does not serve the installed application's advanced pages, but:

* `Case inputs` rendered an **Advanced tools** button whose link was `#`;
* the **File guide** told researchers to "Use Advanced tools for post-vaccination outcomes";
* **Using Helios** said "Advanced tools has the separate formal ranking and freeze workflow";
* the empty table said "Add a candidate table in Advanced tools".

**Now.** `hasAdv()` reports whether the advanced pages are reachable in the build that is running. Where
they are not, the button is not rendered and each sentence is replaced with one that is true of the
browser workspace — for example "Measurements taken after vaccination are not read here; the installed
application has a separate workflow for them." The installed desktop application is unchanged: there
the link and all four sentences still appear.

The test now asserts that no visible link points at `#` or an empty address, and that neither the File
guide, Using Helios nor Case inputs names a page this build does not serve.

### 4. The case view pushed a phone sideways

**Before.** At 390 px the header held the sidebar button, the words "Vaccine Studio", the case code and
four case actions. The row was 145 px wider than the screen, so the whole page scrolled sideways and
the Export button sat off the edge.

**Now.** At 800 px and below the product name leaves the header (it is already in the sidebar), the two
long action labels fall away — each button keeps its accessible name and its wording on hover — and the
action strip scrolls within itself rather than pushing the page. Measured sideways overflow at 390 px is
now 0 px, with all four actions on screen.

The breadcrumb also now reads **Helios Studio** rather than "Vaccine Studio", the only place in the
repository that still carried the old wording.

## What was checked and found already right

These were walked and left alone, so that the diff stays the size of the defects:

* **`Open my data` is the primary action.** It is the filled button in the composer; `Download template`
  and `Try a sample` are secondary chips beside it. The sample is optional and is never loaded on its
  own. The three are disabled together until the engine is ready, so nothing can be chosen too early.
* **Column mapping.** The import panel shows, per file, every column of the researcher's file, what
  Helios would read it as, and a status; suggested and unrecognised columns must be confirmed or
  changed before the case will open. No case opens until the authorisation line is ticked.
* **Error explanations.** Nine unusable files are each explained by file, row, field and problem, and
  none of them changes the open case (`tests/browser_workspace.cjs`).
* **Empty states.** "No targets match this view." for a filter or search that matches nothing; the
  no-candidates message now names the column to supply instead of a page this build lacks.
* **Missing measurements.** A measurement that was never made stays unknown, is shown as unresolved
  rather than negative, and the draft panel's dashed segments say so under the bars.
* **Sample Map.** Reached from the sidebar, opened over the researcher's own records, with the guided
  crosswalk form rather than hand-written JSON; the review, provenance and blinding fields are required
  by the form and validated by the engine.
* **Project saving and reopening.** Both are sidebar actions; the project file is written by the browser
  and reopened through the ordinary file picker, with every record, draft, revision, comparison and
  source intact (`tests/browser_workspace.cjs` step 17, `tests/browser_multi_specimen.cjs`).
* **Keyboard.** Every visible control has a name a screen reader can read (62 of them in an open case).
  A target can be opened with Enter, the panel closed with Escape, focus returns to the row it came
  from, and the draft bookmark toggles from the keyboard alone.

## Guided forms rather than hand-written JSON

The request asks that no feature require editing JSON by hand where a guided form can safely do the
same. The remaining places a researcher types structured text are:

| Place | Form? | Why |
| --- | --- | --- |
| Importing targets and measurements | yes — file picker, column mapping, case details | — |
| Sample Map crosswalk | yes — `#cw-form`, one row per specimen, reviewer and review date fields | — |
| Draft name and research notes | yes — plain fields | — |
| Project file | never edited by hand; written and read by the application | — |
| Advanced ranking, freeze and outcome workflows | not in the browser workspace | these belong to the installed application and are reached there |

No workflow in the browser workspace requires a researcher to write or edit JSON.

## Tests

```bash
node tests/browser_quality.cjs /path/to/python 8967
```

Seven checks: the four defects above, plus that every reachable control is named, that an empty view
explains itself, and that no script error occurs during the walk. Pass `--shots DIR` to write the
desktop and phone screenshots.
