# Prediction lock and outcome release

The lock is the evidence that Helios's picks existed before any outcome was known. It follows the same
record → receipt → verify pattern as the known-drug bundle (`docs/partner-data-specification.md`), adapted to
this study.

## 1. Lock: Helios coordinator

```bash
python src/partner_study.py predict --dir PARTNER_DIR --bundle .data-cache/cell-pick-1/bundle --out LOCK_DIR
```

`predict` refuses to run if:

- the bundle is not the frozen one named in `sap.json` (SHA-256 of `arrays.npz` and of the gene list);
- an outcome file is in `PARTNER_DIR`;
- profiles cover less than 90% of the model's genes.

It writes two files:

- **`predictions.csv`**: for each eligible model, the 10-compound panel and the 3 picks of each of the four
  methods. Codes only.
- **`record.json`**, which holds:
  - the creation time;
  - the SHA-256 of `sap.json`, the data dictionary, the three code files, the bundle, the three input files
    and `predictions.csv`;
  - the number of models and donor groups;
  - `"no_outcome_read": true`.

**The SHA-256 of `record.json` is the lock.** The coordinator:

1. Sends `record.json` and `predictions.csv` to the laboratory's study contact. That contact is not someone who
   reads the plates.
2. Commits `record.json` to the project repository. The commit time is a second, independent timestamp.
   `predictions.csv` is not committed, so the codes stay with the partner.

## 2. Receipt: laboratory

```bash
python src/partner_study.py receipt --record LOCK_DIR/record.json --timestamp-ref "e-mail to research office, 2027-01-04" --out receipt.json
```

The receipt holds:

- the record's SHA-256;
- the predictions' SHA-256;
- the analysis plan's SHA-256;
- the acknowledgement time.

It cannot be dated before the record. The laboratory keeps `receipt.json` in its own system and sends the
record SHA-256 to a third party it trusts before any outcome is released. That third party could be its
research office or a public timestamping service. The reference goes in `--timestamp-ref`.

## 3. Release: laboratory

After the experiment and the laboratory's own QC, the laboratory sends three things:

- `tumour_response.csv`;
- the release time (UTC);
- `receipt.json`.

## 4. Score: once, by either party

```bash
python src/partner_study.py score --lock LOCK_DIR --receipt receipt.json --response tumour_response.csv --released-utc 2027-02-03T10:00:00Z --out result.json
```

`score` **refuses** if any of these is true:

- the receipt does not match `record.json` (the record changed after acknowledgement);
- `predictions.csv` differs from the hash in the record;
- `sap.json` differs from the hash in the record (the plan changed after the lock);
- the release time is earlier than the acknowledgement;
- the acknowledgement is earlier than the record.

If code files changed after the lock, `score` still runs, but lists them under `code_deviations_since_lock` so
the report must explain them. Each refusal is covered by a test in `tests/test_partner_feasibility.py`.

## What the lock does not prove

The lock proves the picks were fixed before the laboratory *released* outcomes. It cannot prove the laboratory
had not *measured* them earlier. That is why results measured before the lock are labelled retrospective.
Blinding is procedural: it depends on the people at step 4 not seeing `predictions.csv`.
