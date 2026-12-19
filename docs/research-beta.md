# Helios research beta: compare two cell models at one dose

> **Planning a tumour-model screen?** Start at <http://127.0.0.1:8765/cases> (same `serve` command): see
> [researcher-cases.md](researcher-cases.md).

The research beta follows one path through the local workspace:

1. Choose a drug.
2. Choose two cell models at the same dose.
3. Read the measured response next to each eligible model prediction.
4. Open the source.
5. See what the literature measured.

All five steps are on the first tab, **Compare**. A sixth step on the same tab
predicts the change in cycling fraction for a drug structure and an untreated
expression file of your own, with the frozen `cycle-response-1` model
([cycle-response.md](cycle-response.md)); it needs that model's checkpoint,
which is built locally and is not part of a fresh clone. Everything runs on your
machine, binds to loopback and makes no request elsewhere. It is a research
prototype. It describes assay response in laboratory samples and gives no
treatment recommendation for any patient.

## Two endpoints, kept apart

| Endpoint | Measured unit | Source in the beta | Models shown |
| --- | --- | --- | --- |
| **Viability** | log2(viability / vehicle) on the same plate; also % of same-plate DMSO | Your upload, the synthetic example, or the published GDSC2 experiment after you import Sanger's archive | E0 drug and dose, E1 tissue, E2 expression and scaled E2. All four predict a log2 fold change in the PRISM five-day pooled assay. |
| **RNA-defined cycling fraction** | Percentage points (pp): share of cells whose RNA scores as S or G2/M, treated minus same-plate DMSO | Tahoe-100M (24 h) | The held-out cell-state models (drug and dose; plus baseline state; plus slope), and "no change" as the reference |

The two endpoints are never shown on one axis. A viability model is never
placed beside a cycling measurement, and a cell-state model is never placed
beside a viability measurement. The cycling fraction is an RNA-derived state
estimate, not a direct cell-cycle measurement and not viability.

## Install and launch

You need Git and Python 3.12. The workspace and Compare need only three
packages, listed in `requirements-workspace.txt`: numpy, rdkit and duckdb.
That is about 80 MB to download and 280 MB installed. The full
`requirements.txt` is for model training and data imports. On Linux it pulls
the CUDA build of PyTorch: about 3.2 GB to download and 5.7 GB installed, none
of which the workspace imports.

The commands call the environment's own Python, so there is no activation
step, and PowerShell needs no change to its script policy.

**macOS and Linux (Terminal):**

```bash
git clone --branch claude/qhl-research-beta https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell.git
cd QuasparHealthLab-Cell
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements-workspace.txt
.venv/bin/python src/workspace.py serve
```

**Windows (PowerShell):**

```powershell
git clone --branch claude/qhl-research-beta https://github.com/bhaveshanchala-hub/QuasparHealthLab-Cell.git
cd QuasparHealthLab-Cell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-workspace.txt
.\.venv\Scripts\python.exe src\workspace.py serve
```

Then open <http://127.0.0.1:8765/>. Compare opens on the real Topotecan
comparison. Stop the server with Ctrl+C. Next time, run only the last command
from the `QuasparHealthLab-Cell` folder. Uploads and imports stay in
`.data-cache/workspace/` on this machine. Drop `--branch …` once the beta is
merged.

- **No `python3.12` (macOS) or `py` (Windows)?** Install Python 3.12 from
  <https://www.python.org/downloads/>. The Windows installer includes `py`.
- **Check an install:** `.venv/bin/python tests/install_check.py --fresh`
  (Windows: `.\.venv\Scripts\python.exe tests\install_check.py --fresh`). It
  starts the server, opens the comparison, and checks the cell models, dose,
  unit, values, predictions and source link.

**Which platforms were tested:**

- **Linux (x86-64, Python 3.12.3):** by hand, from a clean clone and an empty
  virtual environment, with the page checked in Chromium
  (`tests/research_beta.mjs`).
- **macOS (Apple silicon) and Windows:** the commands above run unchanged in
  CI on GitHub's `macos-latest` and `windows-latest` runners
  (`.github/workflows/install-check.yml`), followed by
  `tests/install_check.py --fresh`, which checks the comparison over HTTP.

No person has yet run them on a Mac or a Windows laptop, and no browser was
opened on those two platforms.

## What you see, by setup

| Setup | Compare shows |
| --- | --- |
| **As cloned** (no weights, no private cache) | **Cycling:** the committed Tahoe-100M pair (Topotecan, BT-474 vs SW480; see `examples/compare/`), with its held-out predictions, per-well rows, source and literature records. **Viability:** the published pair is shown with its study, links, attribution, exposure note and import step, but no reading. Its predictions read *unavailable*. **Synthetic example:** works, on the SYNTHETIC demonstration checkpoint. |
| **After importing the GDSC2 archive** | The published pair's measurements, per-plate rows and the literature comparison. Download `GDSC2_public_raw_data_27Oct23.csv.zip` (122,676,850 bytes) from [Sanger](https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_public_raw_data_27Oct23.csv.zip) and choose it on the Compare tab. It is checked by size and SHA-256
(`7bc484eb0e859d58bfca30f72121cd353b26d35b28d18549464d496f3fc1bfc6`) and read on this machine only. Helios stores no reading. Credit: Genome Research Limited, under [Sanger's data usage policy](https://depmap.sanger.ac.uk/documentation/data-usage-policy/). |
| **With research weights** | The four frozen viability predictions for the published pair and the synthetic example, next to the measurements. |

### Research weights

The frozen viability models need three things in `.data-cache/`. None of
them is in Git.

- `checkpoints/qhl-hts002-equation-candidate-0.3.0-*`: the frozen
  checkpoints, local, from the maintainers.
- `prism-19q4/`: PRISM Repurposing 19Q4, which matches the checkpoints'
  compounds to structures. Public.
  `python src/prism_loader.py load` downloads it
  ([DOI 10.6084/m9.figshare.9393293.v4](https://doi.org/10.6084/m9.figshare.9393293.v4)).
- `depmap-24q4/`: DepMap 24Q4 expression, the pretreatment RNA of the
  published lines. Public:
  `python -c "import sys; sys.path.insert(0, 'src'); import response_model; response_model.load_expression()"`
  ([DOI 10.25452/figshare.plus.27993248.v1](https://doi.org/10.25452/figshare.plus.27993248.v1)).

If one is missing, the page names it and withholds only the predictions that
need it:

- **Checkpoints present, no PRISM table:** "the PRISM 19Q4 treatment table …
  is not on this machine".
- **No DepMap expression:** E2 and scaled E2 are withheld, and E0 and E1 still
  show.

An upload never fits, refits or tunes a model.

## Five-minute walkthrough

Start the page (`python src/workspace.py serve`) and open it. Have the GDSC2
archive downloaded if you want the published pair's measurements. Times are a guide.

**0:00 · The page.** Compare is the first tab. Five numbered steps run down
the page: drug, two cell models at one dose, measured and predicted, source,
literature. The page opens on a committed pair from Tahoe-100M, so a fresh
clone has something to compare.

**0:30 · A drug, two cell models, one dose (RNA-defined cycling fraction).**
Topotecan (hydrochloride) at 0.5 µM for 24 h, BT-474 against SW480. Read the
endpoint box first: the unit is percentage points of cells scored S or G2/M,
treated minus the same plate's DMSO wells. It estimates a state from RNA. It
does not measure viability.

- **Measured:** BT-474 −0.9 pp (2 plates, 2,735 cells); SW480 +11.7 pp
  (2 plates, 14,110 cells); A − B −12.6 pp.
- **Held-out predictions:** drug and dose +2.1 / +1.8; with baseline state
  +2.3 / +3.0; with slope +2.1 / +3.3.
- **No-change reference:** 0 for every condition.

None of the models separates the two lines the way the measurement does. Then
read the two notes under the table:

- **SW480's plates disagree.** Plate13 gives −1.0 pp and plate8 gives
  +24.4 pp, a 25.5 pp gap. That is more than three times the 2.2 pp by which two
  DMSO wells of one plate differ. The mean hides the disagreement, so the
  per-plate rows matter more than the mean.
- **One well per plate.** Both lines were profiled from the same treated well
  on each plate, because Tahoe-100M pools cell lines in a well.

**1:45 · Open the source.** Step 4 links the pinned Tahoe-100M release
(349e2a5) and lists every well behind each number: plate, sample, cells
treated and DMSO. *Open the cell-state detail* shows one line's wells and
histograms on the Cell state tab.

**2:15 · What the literature measured.** Step 5 lists the frozen corpus's 55
records for topotecan. Nine are previously published measurements of the
share of cells in S or G2/M. In direction, 47 report more cells in S or G2/M,
6 fewer and 2 no change. That is the direction SW480 showed; BT-474 barely
moved. Potency values
(320, median 0.4 µM) are kept separate from the cycling records.

The mechanism note matters too. The literature model's mechanism term used
ChEMBL 37, "DNA topoisomerase I inhibitor". ChEMBL 35, before the corpus
cut-off, read "DNA topoisomerase I, mitochondrial inhibitor". The registered
result is unchanged; the change is recorded as development evidence.

**2:45 · Same path, viability.** Press **Load published experiment**:
talazoparib at 10 nM, NCI-H1105 against NCI-H146, two small cell lung cancer
lines from GDSC2 release 8.5. The endpoint box switches to log2(viability /
vehicle) on the same plate, with the exposure note: these plates record four
days from treatment to readout. Sanger's general GDSC2 protocol specifies 72
hours after dosing. The exact exposure for these plates is unresolved.

Choose the archive in the import box. After the checksum:

- **Measured:** NCI-H1105 −0.107 log2 (92.8% of DMSO); NCI-H146 −0.433
  (74.1%); A − B +0.326 log2 (18.8 points).
- **Per plate:** NCI-H1105 75.9, 92.8 and 97.8% of DMSO; NCI-H146 80.0 and
  68.6%. The plates overlap.
- **With research weights:**
  - E0 gives both lines −0.614. E0 has no cell term, so the tie means nothing.
  - E1 gives both lines −0.642: the same tissue.
  - E2 gives −1.043 and −0.981, which puts the pair in the opposite order.

  Without weights these rows read *unavailable* and the measurements stay.

The literature step states that the published SLFN11 association expects
NCI-H1105 to be the more sensitive line. The source's own values for this pair
agree with that (IC50 6.54 nM against 12.07 nM; Murai et al. 2016). In this
GDSC2 measurement, NCI-H146 gave the lower signal.

**3:45 · When Helios withholds a prediction.** Press **Load synthetic
example**. Striped SYNTHETIC banners, a dashed outline and a SYNTHETIC tag on
every measured cell mark that nothing here comes from an experiment.

- **An unfamiliar structure.** Choose CMPD-X. Its structure and both
  measurements are shown. Every prediction reads *withheld*: there is no
  Helios model for this structure, because each drug has its own coefficients.
- **A tumor-derived sample.** Choose CMPD-A, then PT-01 as cell model A. Its
  measurement is shown. Its predictions are withheld because the models were
  fitted on cancer cell lines only. The cell line beside it keeps its
  predictions, and a note warns that the two samples are of different types.

**4:30 · Reproduce.** Open *Reproduce these numbers from the command line*.
Each view prints its commands, for example
`python src/workspace.py compare --endpoint cycling --drug 'Topotecan (hydrochloride)' --dose 0.5 --a CVCL_0179 --b CVCL_0546`.
It prints the same JSON the page shows.

**4:45 · One question.** Which comparison would you want to run on your own
data that Helios still makes difficult?

## How the beta was tested

`node tests/research_beta.mjs` runs from a clone. It starts the launch
command's server with an empty work directory, checks that step 6 reports its
model as absent on a fresh clone, and walks the five steps for:

- the cycling pair;
- the published pair, before and after import (`--archive FILE`);
- the synthetic example, including CMPD-X and PT-01.

Every number on screen is compared with `python src/workspace.py compare` and
with an independent source:

- `src/cell_state_view.py`;
- `src/compare_example.py check`, which recomputes every measured change from
  the stored phase counts;
- `src/published_example.py check`, which re-imports the archive in a
  temporary directory;
- the registered values in `examples/published/`.

The test also fails on any page error or any request to another host. With
the research weights present, it checks the frozen predictions as well. At
1280 px it checks that every literature record shows its assay, exposure,
finding and source in labelled fields, at a readable size and without
sideways scrolling. The unit tests are `python tests/test_compare_view.py`.

`tests/install_check.py --fresh` needs only the standard library and the
minimal install. CI runs it on Linux, macOS and Windows after the documented
install commands (`.github/workflows/install-check.yml`), and on Linux with
the unit tests.

The committed pair `examples/compare/tahoe-topotecan-bt474-sw480.json` holds
aggregates only: cells per RNA-derived phase and score histograms per well. A
count-based rule chose it before any value of the pair was read (see the
module docstring of `src/compare_example.py`).

## What the beta does not change

The registered experiments, frozen checkpoints, frozen predictions and the
partner bundle are unchanged. sci-Plex 3 and CTRPv2 stay sealed: neither is
downloaded, read or used here.
