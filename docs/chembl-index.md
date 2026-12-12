# ChEMBL compound index: what is known about a compound, and what QHL can predict

**What it is.** A local, searchable index of ChEMBL 37: 2,921,148 molecules,
2,897,819 distinct standard InChIKeys and 2,642,607 distinct parent
structures (first InChIKey block of the parent compound). Searching a name,
synonym, ChEMBL ID, InChIKey, a QHL source identifier (a PRISM Broad ID, a
GDSC drug ID or a Tahoe drug name) or a SMILES returns three kinds of
support, kept apart:

1. **Published target or assay evidence (ChEMBL).** Activities, assays and
   documents deposited in ChEMBL; potency on protein targets (pChEMBL), with
   the share from published papers; curated mechanisms. This is what others
   measured and published about the compound.
2. **Matching human-cell measurements.** (a) ChEMBL activities from assays in
   human cell lines, any endpoint. (b) Whether a release QHL has imported
   measured the same parent structure in human cells: PRISM Repurposing 19Q4,
   GDSC2 8.5 or Tahoe-100M, with that release's own identifiers.
3. **QHL prediction support.** Present only when a frozen QHL model was
   trained on measurements of that structure, with the model and the doses:
   the viability checkpoints 0.3.0 (PRISM) or the cell-state checkpoint 1
   (Tahoe-100M; treatments with at least five conditions, as in the plan's
   coverage rule).

**A catalog entry alone never earns a cell-response prediction.** Without QHL
training measurements of the structure, `prediction` is `null` and the
reason says so. The coverage step refuses to run if any prediction support
lacks a QHL human-cell measurement.

Lookups run on this machine. A query is never sent to an outside service.

## Coverage

Counted by parent structure (connectivity block), from
[`experiments/chembl-index-1/coverage.json`](../experiments/chembl-index-1/coverage.json):

### Searchable

| | Count |
|---|---:|
| molecules (ChEMBL records) | 2,921,148 |
| distinct standard InChIKeys | 2,897,819 |
| distinct parent structures (connectivity blocks) | 2,642,607 |
| names and synonyms | 130,053 |

### Evidence in ChEMBL, by parent structure

| Evidence | Parent structures |
|---|---:|
| any activity | 2,615,834 |
| published target potency (pChEMBL) or curated mechanism | 640,187 |
| activities in human cell lines | 757,270 |

### Measured in QHL's releases, and prediction support

| Release | Measured | In ChEMBL 37 | With published target or mechanism evidence | With QHL prediction support |
|---|---:|---:|---:|---:|
| GDSC2 8.5 | 221 | 220 | 211 | 71 |
| PRISM Repurposing 19Q4 secondary (HTS002, MTS005, MTS006, MTS010) | 1,408 | 1,389 | 1,197 | 704 |
| Tahoe-100M | 352 | 345 | 326 | 167 |
| **any release (distinct)** | **1,719** | 1,692 | | **784** |

- Prediction support by model:
  - viability checkpoints 0.3.0 (PRISM-trained): 688 compounds;
  - cell-state checkpoint 1 (Tahoe-100M-trained): 131 compounds;
  - 784 distinct structures in total, 5 of them not in ChEMBL 37.
- The cell-state checkpoint's support is not accuracy. Its held-out benchmark did not beat predicting no change (4.34 pp against 4.01 pp; [cell-state.md](cell-state.md)), and every lookup says so.
- The PRISM row counts every screen in the 19Q4 secondary treatment file (1,502 Broad IDs). The dataset coverage report counts HTS002 alone (1,396 IDs, 1,356 structures), the screen QHL trains on.

### The intersection, explicitly

Every combination of the five properties that occurs, counted by parent structure. The rows add up to 2,642,634: all ChEMBL parent structures plus the QHL compounds that ChEMBL lacks.

| In ChEMBL 37 | Published target or mechanism | Human-cell activities in ChEMBL | Measured in a QHL release | QHL prediction support | Parent structures |
|---|---|---|---|---|---:|
| yes | yes | yes | yes | yes | 685 |
| yes | yes | yes | yes | — | 769 |
| yes | yes | yes | — | — | 182,622 |
| yes | yes | — | yes | yes | 7 |
| yes | yes | — | yes | — | 14 |
| yes | yes | — | — | — | 456,090 |
| yes | — | yes | yes | yes | 80 |
| yes | — | yes | yes | — | 124 |
| yes | — | yes | — | — | 572,990 |
| yes | — | — | yes | yes | 7 |
| yes | — | — | yes | — | 6 |
| yes | — | — | — | — | 1,429,213 |
| — | — | — | yes | yes | 5 |
| — | — | — | yes | — | 22 |

No row has prediction support without a QHL measurement. A catalog entry alone never earns a cell-response prediction: prediction support requires measured QHL training data for the compound.

## Example

```bash
python src/chembl_index.py lookup abemaciclib
```

Abemaciclib resolves to one ChEMBL parent, `CHEMBL3301610`
(`UZWDCWONPYILKI`, max phase 4).

1. **Published target or assay evidence.**
   - 4,701 activities in 2,525 assays from 59 documents.
   - 245 target-potency values (196 from published papers) on 81 targets, 80
     of them human.
   - Curated mechanisms: CDK4 and CDK6 inhibitor.
2. **Human-cell measurements.**
   - In ChEMBL: 3,490 activities in 68 human cell lines.
   - In QHL releases: PRISM 19Q4 secondary (`BRD-K33622447-066-01-9`,
     screens HTS002 and MTS010) and Tahoe-100M (`Tahoe:Abemaciclib`).
3. **QHL prediction support: yes, from the cell-state checkpoint only, at
   0.05 µM.** The PRISM viability checkpoints do not include it.
   - The lookup prints the held-out benchmark next to the support: the models
     do not beat the no-change baseline.
   - For A549 at this dose, no held-out prediction exists. The checkpoint's 47
     conditions of this treatment all come from plate 13, so a checkpoint
     value for an A549 well on plate 13 would be in-sample. See the example in
     [cell-state.md](cell-state.md).

## Reproduce

```bash
python src/chembl_index.py fetch
```

```bash
python src/chembl_index.py build
```

```bash
python src/chembl_index.py refresh-qhl
```

```bash
python src/chembl_index.py coverage
```

```bash
python tests/test_chembl_index.py
```

`fetch` streams `chembl_37_sqlite.tar.gz` from EMBL-EBI
(`https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/`),
keeps only `chembl_37.db` (about 30 GB) and accepts it only when the
archive's sha256 matches
`33c203740555f96067710cdfc1c3c55d890660e5908ec5cbf5817492c290d281`.
`build` writes the index (about 0.8 GB) to `.data-cache/chembl-37/`.
`refresh-qhl` rewrites only the QHL tables (measured and support) after a QHL
checkpoint is frozen; it was run after the cell-state checkpoint. Neither file is committed; only the aggregate
coverage is.

## How structures are matched

- Every ChEMBL molecule is rolled up to its parent (`molecule_hierarchy`), so
  a salt and its free base share evidence.
- Release compounds are matched by the first block of the standard InChIKey
  of the largest organic fragment, computed locally with RDKit (salts and
  solvents removed). A source entry with several SMILES that disagree has no
  structure and is not matched.
- Activities flagged in `data_validity_comment` are not counted.
- The first InChIKey block ignores stereochemistry and protonation, so
  stereoisomers and charge states count once. A lookup lists every ChEMBL
  record behind a block.

## Limits

- ChEMBL evidence is what was deposited. Absence in ChEMBL is not evidence of
  inactivity.
- QHL measurements are matched by structure, not by supplier or batch.
- Prediction support means a model exists for that compound at those doses.
  It says nothing about accuracy; that is in each model's held-out result.

## Licence and citation

ChEMBL is CC BY-SA 3.0 (EMBL-EBI). Cite Mendez D, et al. ChEMBL: towards
direct deposition of bioassay data. Nucleic Acids Res. 2019;47(D1):D930-D940,
doi:10.1093/nar/gky1075, keep ChEMBL IDs and name the release (ChEMBL 37).
