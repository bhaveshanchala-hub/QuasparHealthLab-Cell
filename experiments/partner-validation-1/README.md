# Partner validation 1: a blinded, independent test of RNA-guided compound picking

> In the app: `python src/workspace.py serve`, then <http://127.0.0.1:8765/cases> runs this package's check,
> lock, receipt, release and one-time scoring as one case workflow ([docs/researcher-cases.md](../../docs/researcher-cases.md)).

**Status: prepared, not started.** No laboratory has been contacted and no partner data exists. Everything
run so far used **synthetic** files.

## The package

| Need | File |
|---|---|
| One page for an oncology research laboratory | [`lab-one-pager.md`](lab-one-pager.md) |
| Coded data dictionary | [`data-dictionary.json`](data-dictionary.json) (authoritative) and [`data-dictionary.md`](data-dictionary.md) |
| Metadata-only feasibility checker | `src/partner_feasibility.py check --dir DIR [--bundle BUNDLE]` |
| Blinded evaluation workflow | [`blinded-workflow.md`](blinded-workflow.md) |
| Prediction lock and outcome release | [`prediction-lock-and-release.md`](prediction-lock-and-release.md) and `src/partner_study.py` |
| Statistical analysis plan | [`sap.json`](sap.json) (binding once locked) and [`statistical-analysis-plan.md`](statistical-analysis-plan.md) |
| Sample size with sensitivity analysis | [`sample-size.json`](sample-size.json) and [`sample-size.md`](sample-size.md) |
| Tests | `tests/test_partner_feasibility.py`: 26 tests; 3 need the frozen bundle and are skipped without it |

## The question, and why this one

Helios has scored three independent tests, and none beat its baseline (`docs/capability-matrix.md` §5). The
best remaining lead is development-only: RNA-guided picking of 3 of 10 compounds at about 0.625 µM beat
compound-and-dose picking by 0.007 log2FC (95% interval 0.001 to 0.013) on 66 held-out PRISM donor groups (cell-pick-1).
This study tests that frozen model, unchanged, on donors it has never seen. It is powered for a difference a
laboratory would act on (0.05 log2FC), not for the tiny retrospective one.

## Try it

The first command writes **synthetic** metadata. The bundle is optional; without it, compound support cannot
be verified.

```bash
python src/partner_feasibility.py synthetic-example --out /tmp/pv-demo
```

```bash
python src/partner_feasibility.py check --dir /tmp/pv-demo
```

This one reproduces `sample-size.json`:

```bash
python src/partner_feasibility.py sample-size
```

The full rehearsal needs the frozen bundle, which is kept outside Git. It is **synthetic**: invented profiles
and outcomes.

```bash
python src/partner_study.py rehearse --bundle .data-cache/cell-pick-1/bundle --out /tmp/pv-rehearsal
```

The rehearsal on 24 invented donors (21 eligible) locked the picks and refused an outcome released before the
acknowledgement. It scored "inconclusive", which is expected because no benefit was built into the invented
outcomes. That checks the machinery only. It is not evidence about Helios.

## Data sources the frozen model was built on

Source verification was done with PubMed:

- **PRISM Repurposing**: Corsello SM et al., *Nat Cancer* 2020;
  [doi:10.1038/s43018-019-0018-6](https://doi.org/10.1038/s43018-019-0018-6), PMID 32613204. These are the
  viability log2 fold changes the model was fit on (19Q4, HTS002).
- **DepMap**: Tsherniak A et al., *Cell* 2017;
  [doi:10.1016/j.cell.2017.06.010](https://doi.org/10.1016/j.cell.2017.06.010), PMID 28753430. DepMap is the
  resource whose 24Q4 RNA (log2 TPM+1) defines the model's input.

Why partner models matter:

- **Patient-derived organoids**: Vlachogiannis G et al., *Science* 2018;
  [doi:10.1126/science.aao2774](https://doi.org/10.1126/science.aao2774), PMID 29472484. This study showed that
  organoid drug response can be measured and compared with what was seen in the donor. Its organoids are the
  kind of model this study needs, but those particular models are not a partner cohort.
- **Beat AML**: Tyner JW et al., *Nature* 2018;
  [doi:10.1038/s41586-018-0623-z](https://doi.org/10.1038/s41586-018-0623-z), PMID 30333627. This public
  ex vivo cohort was reviewed in cell-pick-3. Its blood-cancer specimens and different assay make it a
  domain-shifted test, not a like-for-like confirmation, so it is not used here.

## What stays outside Git

The following are never committed:

- the frozen bundle (`.data-cache/cell-pick-1/bundle`);
- any partner file;
- `predictions.csv`.

Only `record.json`, which holds digests and counts, is committed at the lock.
