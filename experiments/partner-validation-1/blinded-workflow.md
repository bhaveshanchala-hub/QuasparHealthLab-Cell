# Blinded evaluation workflow

**Who sees what, and when.** Helios never sees an outcome before its picks are locked. The laboratory never
sees the picks before its experiment is done, or before already-measured results are frozen. If the
laboratory prefers to see the picks to plan its plates, it must keep the experimenters who read the plates
blind to them.

| Step | Laboratory | Helios coordinator | Shared |
|---|---|---|---|
| 1 Feasibility | Runs `partner_feasibility.py check` locally on coded metadata | Runs the same check with the frozen bundle, if sent the metadata | `models.csv`, `panel.csv`, `profile_header.txt` (codes and counts only) |
| 2 Profiles | Sends untreated RNA profiles | Runs `partner_study.py predict` | `profiles.csv` (coded) → `predictions.csv`, `record.json` |
| 3 Lock | Runs `partner_study.py receipt`, keeps it, and sends the record's SHA-256 to a third party | Commits `record.json` (not the picks) to Git, which timestamps it | `receipt.json` (digest only) |
| 4 Experiment | Runs the 10-compound panel, decides QC, freezes `tumour_response.csv` | — | nothing |
| 5 Release | Sends `tumour_response.csv` and the release time | Runs `partner_study.py score` once | `result.json` |
| 6 Report | Co-reviews the report | Publishes the pre-specified result first, then any deviation | report |

## Rules that keep it blind

- **No outcome before the lock.** `predict` refuses to run if an outcome file is in the partner directory.
  `check` refuses outcome files and outcome columns at feasibility.
- **One shot.** The picks for every eligible model are made in a single locked run. Nobody re-runs `predict`
  after seeing any outcome. A re-run gives a new record, and only the first acknowledged record counts.
- **No tuning.** The model is frozen (§2 of the analysis plan). The four methods and the panel rule are fixed
  in `sap.json`.
- **QC before release.** The laboratory decides which wells fail QC from its own criteria, before it sends
  results. The rule is written down beforehand, for example Z′ and vehicle CV thresholds.
- **Coded only.** Model and donor codes are random partner codes. The checker refuses names, dates, RRIDs,
  Cellosaurus ids, STR profiles and clinical outcomes.
- **Separate domains.** Immune-recognition results, retrospective results and tumour-cell response are
  different files with different analyses. They are never pooled.

## If the laboratory already has results

Results measured before step 2 are **retrospective observations**. They can be scored with the same code, but
the report labels them a "retrospective replay", and they do not count toward the primary question. A
laboratory that has, say, 15 donor groups already measured and 25 to come should send only the 25 for the
blinded analysis. The 15 can be a labelled replay.

## Rehearse it first

`python src/partner_study.py rehearse --bundle BUNDLE --out DIR` runs all six steps on **SYNTHETIC** profiles
and outcomes. It includes an attempted early release, which must be refused. The result is a test of the
machinery, not of Helios.
