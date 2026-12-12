# Helios Lab — your own case

_Research use only. Nothing here is a treatment recommendation. The workflow runs on this machine; the
researcher's uploads stay in the session folder and the page makes no outside request._

**My case** is the primary view. It carries one real, coded case from upload through ranking, planning,
locking, export and scoring — the HX-014 synthetic walkthrough now lives behind **Demo candidates** / **Demo
study plan** (reach it with *Load synthetic demo (HX-014)*).

## What a case is

A case is the researcher's own coded sample and its candidate panel. Every field travels end to end — into
the ranking, the plan, the lock, the exports and the later score:

- **case id**, and whether it is synthetic (real cases are never labelled synthetic).
- **sample source** — explicitly required: *established cell line*, *patient-derived tumor*, *blood cancer
  population*, or *unknown*. Unknown is allowed; it is not guessed.
- **cancer type** — any human cancer label, kept verbatim (unfamiliar labels are preserved, not remapped).
- **gene**, **direction** (decrease/increase), **dose (µM)**, **exposure (h)**.
- **candidates** — 2–10, each with a coded `candidate_id`, a `token` (Tahoe name or SMILES), bench `units`
  and `cost`. Load from a file or paste; a **downloadable template** shows the columns, and import errors are
  reported **per row** rather than failing the whole file. An optional coded pretreatment **profile** (JSON
  `{gene: log2(TPM+1)}` or TSV) stands in for a sample with no benchmark cell line.

## Two decisions, side by side

The view always shows both, and never collapses them into one number:

- **Strongest predicted effect** — the model's order on the endpoint, ignoring cost. The served order is the
  cell-blind `candidate_only` model; the cell-aware `cell_interaction` effect rides along as a labelled
  comparison column and does **not** change the served order. The three strongest are highlighted. Each row
  shows the signed predicted effect with its unit (a *prediction*), the cell-aware comparison, an in-training
  flag, and the checked reliability against the leader; a zero-change **reference control** is named as the
  bar a candidate must beat. The endpoint is stated as an RNA-change prediction — kept distinct from
  viability, tumor-cell killing and T-cell recognition.
- **What the lab can test** — the best-effect set of three that fits the test slots, material and money,
  counting the one shared control. When a stronger predicted pick will not fit, it is named as the
  *documented alternative* with the swap arithmetic shown.

When the sample is **not supported** for a predictive rank (the endpoint, cancer-type scope or sample source
falls outside what the frozen model validates), the rank is **withheld** — the measured genes are preserved,
a manual plan is offered, and the **missing evidence is named**. No number is invented.

## Look up evidence for a candidate

After ranking or creating a manual plan, select a candidate and choose **Find published evidence**.
The evidence brief opens with the candidate and gene as editable required phrases. Each returned
source passage must contain both phrases. For a structure string or a compound known by several
names, enter the name used in the publication. A missing match is a gap in this local library.
A matching passage can mention both terms without establishing a direction, dose or effect in
your sample. Literature searches leave the model’s order and the study lock unchanged.

Open **Evidence brief** from **Cases** to ask a standalone question. **Download evidence brief**
saves the question, filters, finding or refusal, source passages, citations, study populations
and limitations in a text file. The search works on the minimal install without a private model
bundle. Expand the accuracy section to compare the unfiltered search with BM25 on the previously
published questions. The labels for that comparison were automated.

## Lock, override, export, score

- **Lock** stamps the selection with a SHA-256 so outcomes read later cannot change it.
- An **override** (swap a documented alternative in, with a required reason and initials) creates a **new lock
  version** that **preserves the previous lock** (`previous_sha256`), rather than overwriting it.
- **Export** writes three case-stamped files, each row carrying the case id, model version, endpoint and unit
  (and the synthetic label for a demo case): the study plan (JSON), a coded sample sheet (CSV), and a **blank
  results** table (CSV).
- **Score** imports measured outcomes against the lock. It accepts the exported blank-results file directly
  (columns read by name, including its `case_id`) or a bare `candidate_id,measured_effect` paste.
  Measurements are accepted **only** when the case id, endpoint direction and unit match the lock; a results
  file **from the wrong case is refused** on the case-id mismatch. Candidates not measured **stay unknown** —
  never scored as negatives.

## Reproduction and usability (§5 proof)

**Fresh checkout, clean install.** From a clone with no model cache, the workspace serves the committed
synthetic example and HX-014 demo; `tests/install_check.py --fresh` confirms there are no research weights,
no private cache and no ChEMBL index, and that `python src/workspace.py compare` prints the same numbers as
the page (11/11 checks; page in ~0.6 s, first comparison ~0.7 s on a fresh clone here).

```bash
git clone <this repo> && cd QuasparHealthLab-Cell
python -m venv .venv && . .venv/bin/activate
pip install duckdb==1.4.1 numpy==1.26.4 rdkit==2024.9.6 pyarrow==17.0.0 scipy==1.13.1 scikit-learn==1.5.2
pip install torch==2.15.0 --index-url https://download.pytorch.org/whl/cpu
python tests/install_check.py --fresh
```

**Weight reproduction.** The served `helios-shortlist-2` model is rebuilt on the opened Tahoe-100M
development cache (git-ignored), with the plan, model and label-free predictions committed under
`experiments/helios-shortlist-2/`:

```bash
python src/helios_shortlist2.py plan      # registers the frozen plan (already committed)
python src/helios_shortlist2.py train     # fits inside the training block
python src/helios_shortlist2.py predict    # label-free predictions
python src/helios_shortlist2.py lock       # freezes + hashes
```

**Browser vs CLI, and the fixtures.** With the model built, `tests/helios_mycase_verify.mjs` drives the
browser against a supported **non-lung** case (CVCL_0320, Bowel/colorectal; gene FOS) and checks the
browser's top-three equals the CLI `helios_shortlist2.py rank` top-three exactly, a correct results file
matches the lock, a **wrong-case** results file is refused on the case id, two cases run **in succession**
without state bleed, and there is no horizontal scroll at 1024 px (laptop) or 380 px (phone). It needs the
built model, so it runs locally rather than in CI:

```bash
QHL_PYTHON=/path/to/python node tests/helios_mycase_verify.mjs        # 10/10 checks
QHL_PYTHON=/path/to/python node tests/helios_walkthrough.mjs          # synthetic, CI-safe, 23/23
```

The CI suite (`.github/workflows/unit-tests.yml`) runs `tests/test_helios_case.py` (the case spine: required
sample source, preserved unfamiliar labels, blood-cancer fixture, withheld unsupported rank, versioned lock,
wrong-case refusal, untested-stay-unknown, case-stamped exports) and `tests/test_helios_personalization.py`
alongside the rest.

## What stays local, what is committed

The researcher's uploads, coded profiles and any measured outcomes stay under the session work directory /
`.data-cache/` (git-ignored). Only code, tests, synthetic/public fixtures, committed experiment aggregates
and these docs are in Git.
