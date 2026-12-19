# Brand separation: what was renamed, what was kept, and why

Helios Lab is independent of Quaspar. This record lists every place the former names
(Quaspar, QuasparHealthLab, QHL) appeared in the repository on 2026-12-19, what was done with each, and
how to check it. No reference to `quaspar.com` or `helios.quaspar.com` existed anywhere in the repository.

## The rule

- **Words a person reads are Helios.** Company: Helios Lab. Product: Helios Studio. Pages, titles,
  headings, messages, launchers, installation packages, current guides, CI job text.
- **Identifiers that something depends on keep their recorded form.** A scientific record, a fingerprint,
  a file format, a saved workspace, a script someone already runs, or a licence must still mean what it
  meant. Where a new name was wanted for something people type, it was added beside the old one, and the
  old one still works.

Nothing under `experiments/` was touched. `git diff --stat 3495dbb HEAD -- experiments` is empty.

## Renamed

| Where | What changed |
|---|---|
| Helios Studio (`src/studio/`) and the hosted service (`hosted/`) | Already Helios throughout; nothing to rename in what a person reads. |
| Website (`website/`) | New. The former name appears nowhere in it; a test fails if it ever does. |
| Research workspace pages: `src/workspace.html`, `cases.html`, `vaccine_cases.html`, `review.html`, `viewer.html`, root `index.html` | Titles, headers, footers and text. The header reads “Helios Lab”. |
| Messages produced by `src/workspace.py`, `compare_view.py`, `screen_case.py`, `vaccine_case.py`, `literature_view.py`, `workspace_intake.py` | “QHL” as a name for the tool or its model became “Helios”, except the sentences listed under Kept. The server identifies itself as `HeliosWorkspace/1`. |
| Launchers and package: `pilot/launch_studio.py`, `launch.sh`, `launch-windows.bat`, `make_pilot_package.py`, `build_studio.py`, `pilot/QUICKSTART.md` | Text and window titles. Cases are kept in `~/Helios`. |
| Current guides: `README.md`, `docs/helios-*.md`, `docs/workspace.md`, `docs/vaccine-case.md`, `docs/researcher-cases.md`, `docs/research-beta.md`, `docs/lab-rehearsal-quickstart.md`, `docs/published-walkthrough*.md`, `docs/partner-scaled-e2-test.md`, `docs/capability-matrix.md`, `docs/gpu-benchmark.md`, everything under `docs/pilot/` | Prose. The README now opens with Helios Lab and Helios Studio. |
| Pilot coordinator sheet (`docs/pilot/coordinator/`) | The method label in the template and in the script that reads it changed together, from “QHL” to “Helios”. The pilot has not run, so no completed sheet exists. |
| Example notes: two `README.txt` files under `examples/vaccine-cases/` | Prose. |
| CI: `.github/workflows/lab-quickstart.yml` | The checkout folder is taken from the repository's own name at run time, so the workflow keeps working when the repository is renamed. |
| Tests | Expectations for the renamed text, plus new tests for the folder and setting aliases below. |

## Kept, with the reason

| What | Where | Why it stays |
|---|---|---|
| Everything under `experiments/` (216 files mention the former name) | plans, locks, results, receipts | Frozen scientific records. Many are covered by recorded SHA-256 values. |
| Model and format identifiers: `qhl-prism-hts002-0.1.0a1`, `qhl-evidence-library/2`, `qhl-vaccine-…/N`, `qhl-pilot-<version>`, and others | `src/`, `catalog/`, records | They are written inside records and checked on reading. Renaming one would make existing records unreadable or unverifiable. |
| `catalog/QHL_Cell_Model_Coverage.csv` | file name | Named in records and in the model's checkpoint description. |
| `src/published_example.py`, whole file | 15 lines say “QHL” | The published example's record stores this file's SHA-256 (`examples/published/gdsc2-talazoparib-sclc-1/experiment.json`, `code_sha256`). Changing one character would break that check. In these sentences “QHL” names the frozen research models. |
| Two sentences in `src/workspace.py` (near lines 1424 and 1468) | identical text is stored in `examples/workspace/dna-only.vcf` and `unfamiliar-compound.sdf` | The stored examples and the code that explains them must agree. |
| `QHL-DEMO-0001`, `QHL-DEMO-0002` | `src/workspace.py` | Sample identifiers that appear in saved demonstration workspaces. |
| Module and file names: `qhl_studio.py`, `qhl_pilot_summary.py`, `tests/test_qhl_*.py` | `src/`, `docs/pilot/`, `tests/` | Imported by name from the application, the hosted service, the container build and the tests. Not visible to a researcher. |
| Request header `X-QHL-Workspace`, response headers `X-QHL-*`, placeholder `__QHL_RECORD__` | `src/`, `hosted/` | Wire-level names between a page and its own server. Not visible to a researcher; page and server must change together. |
| Research pipeline scripts and their tests (`blind_compare.py`, `blind_report.py`, `blind_reveal.py`, `reporter_check.py`, `chembl_index.py`, `coverage_report.py`, `helios_shortlist*.py`, `study_import.py`, `e2_scale_experiment.py`, `sahin2026_retro.py`, `tg4050.py`, and others) | `src/`, `tests/` | They write and re-verify records in which “QHL” is the recorded name of a model. Their output must reproduce those records byte for byte. |
| Dated experiment write-ups (17 files: `docs/blind-comparison.md`, `blind-reveal.md`, `chembl-index.md`, `ctrpv2-feasibility.md`, `cycle-response.md`, `dataset-coverage.md`, `e2-scale-experiment.md`, `external-test-1.md`, `helios-decision.md`, `helios-shortlist.md`, `interaction-network.md`, `literature-evidence.md`, `mechanism-check.md`, `milestone-final-acceptance.md`, `pilot-rehearsal-acceptance.md`, `reporter-check.md`, `within-tissue-rna.md`) | `docs/` | Reports of work as it was done and named at the time. They quote record contents. |
| `LICENSE`: “Copyright (c) 2026 QuasparHealthLab contributors” | repository root | A copyright notice is changed by the rights holders, not by a rename. See “Decisions for the owner”. |
| The repository address `…/QuasparHealthLab-Cell` in nine guides | `README.md`, `docs/`, `examples/`, `src/prism_loader.py` | It is the real address today. A guide that named another address would not work. It changes when the repository moves (`REPOSITORY-MIGRATION.md`). |

## New names that work beside the old ones

| For | New | Old, still honoured |
|---|---|---|
| Folder where the desktop application keeps cases | `~/Helios/<code>` | `~/qhl-pilot/<code>`: if it exists and the new folder does not, it keeps being used where it is. Nobody's cases move or disappear on update. |
| Path to a licensed model file | `HELIOS_REAL_MODEL_PATH` | `QHL_REAL_MODEL_PATH` (wins if both are set) |
| Requiring human answer keys | `HELIOS_REQUIRE_HUMAN_KEYS=1` | `QHL_REQUIRE_HUMAN_KEYS=1` |
| Starting without opening a browser | `HELIOS_NO_BROWSER=1` | `QHL_NO_BROWSER=1` |

## How it was checked

```bash
git grep -nIiE 'quaspar\.com|helios\.quaspar'
```

```bash
git diff --stat 3495dbb HEAD -- experiments
```

```bash
python website/tests/test_site.py
```

- The first two print nothing.
- Every Python test file in `tests/` was run after the rename: 82 of 82 pass. One expectation was
  missed on the first run (a lower-case “no qhl model” in `tests/test_compare_view.py`), found by that
  run and corrected.
- The recorded SHA-256 of every renamed file was searched for in the repository before committing. One
  record depended on a renamed file (`src/published_example.py`); that file was restored unchanged.
- Counts of files still mentioning the former name, after the rename: `experiments` 216, `src` 83,
  `docs` 57, `tests` 47, `hosted` 11, `pilot` 4, `examples` 5, `.github` 3, `catalog` 1, `website` 1, plus
  `LICENSE` and `README.md` (text files matching `qhl` or `quaspar` in any letter case, counted with
  `git grep -lIiE`). In `hosted`, `pilot` and `.github` every one is an identifier from the table above or
  the repository's present address. The one in `website` is the site's own test, which names the former
  names in order to forbid them. The `docs` count includes this folder, which has to name what it kept.

## Decisions for the owner

1. **The licence's copyright line.** It names “QuasparHealthLab contributors”. Whether Helios Lab holds
   those rights, and what the line should say, is a legal question about who wrote the code and under
   what agreement. It was not changed.
2. **The repository's name and owner.** Still `QuasparHealthLab-Cell` under a personal account. The move
   is planned in `REPOSITORY-MIGRATION.md` and has not been carried out.
3. **The name “Helios Lab” itself.** No trademark or company-name search was done here.
