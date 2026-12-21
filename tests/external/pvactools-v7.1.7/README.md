# An independent reference export

This folder holds one unmodified public file, kept so that the processed-intake tests can check
Helios against a candidate report that Helios did not write.

| | |
|---|---|
| File | `Test.all_epitopes.tsv` |
| Fetched from | `https://raw.githubusercontent.com/griffithlab/pVACtools/v7.1.7/tests/test_data/aggregate_all_epitopes/Test.all_epitopes.tsv` |
| Fetched on | 2026-12-21 |
| Size | 573,649 bytes |
| SHA-256 | `10496ad9bf0edc43ce3cd9a25c5ef36a59c5c2c3e4bc457124a5e1dadd6d8882` |
| Licence | The Clear BSD License, Copyright (c) 2018-2026 Washington University in St. Louis — full text in `LICENSE.pVACtools.txt` |

The copy at the `v7.1.7` tag is byte-identical to the copy on `master` at the time it was fetched.

## Why it is here

`tests/test_processed_intake.py` reads this file to check Helios against real header conventions
rather than against conventions Helios invented. Three things it establishes, each of which the
module's own docstring records:

1. **The report's own column spellings are not the documented ones.** The 7.1.7 documentation lists
   `Tumor DNA Depth` and `Median MT IC50 Percentile`. This file, shipped with 7.1.7, writes
   `Tumor Depth` and `Median MT Percentile` (as well as `Median MT IC50 Percentile`). Helios reads
   the spelling the file uses and records which spelling that was; it never renames a column.
2. **`Start` and `Stop` are zero-based and half-open**, as the documentation states. Every one of
   the 688 `missense` rows has `Stop == Start + 1`; the 68 `inframe_ins` rows have `Stop == Start`;
   the one `inframe_del` spans 21. Helios reads only the single-base case and refuses the rest with
   the reason named.
3. **Chromosomes are written without a `chr` prefix** (`2`, `4`, `6`, `22`). Helios refuses a
   mismatch between files rather than adding or stripping a prefix.

The file's `Tumor RNA Depth`, `Tumor RNA VAF` and `Gene Expression` columns are `NA` in all 842
rows, so it also exercises the path where a report carries no RNA evidence at all.

## What it does not establish

Neither the 7.1.7 output-file documentation nor its filter documentation states the **unit** of the
IC50 columns. Helios therefore takes the unit from the researcher's confirmed manifest, records it
beside every value, and never converts one. A percentile is kept as a separate measurement with its
own unit; it is never read as a concentration.

This file carries no manifest, no somatic VCF and no RNA table, so it cannot be reconciled on its
own. The test that uses it builds a manifest from the alleles the file itself declares and a VCF
from the file's own coordinates: that checks Helios's reading of real header conventions,
coordinates and row classes, and it is **not** an independent check of the join itself.

Nothing in this folder is research material. It is public test data redistributed under the licence
above.
