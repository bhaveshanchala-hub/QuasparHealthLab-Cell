# Workspace example files (synthetic)

Every value here is made up and every identifier is a code. The files match
the SYNTHETIC demonstration model that `python src/workspace.py serve` builds
on a fresh clone. They are written by
`python src/workspace.py --models synthetic-demo example --out examples/workspace`.

| File | Tab | What it is |
| --- | --- | --- |
| `supported-drug.smi` | Drug | a compound the demonstration model knows, with the lab's code `CMPD-A` |
| `unfamiliar-compound.sdf` | Drug | a structure no model knows, `CMPD-X` |
| `samples.csv` | Samples | 12 cell lines and one tumor-derived sample |
| `expression.csv` | Samples | pretreatment expression, log2(TPM+1), genes in columns |
| `plate-map.csv` | Plate | two 96-well plates |
| `outcomes.csv` | Plate | raw luminescence per well, loaded after the seal |
| `expression-missing-genes.csv` | Samples | the same expression without three genes the drug's model needs |
| `dna-only.vcf` | Samples | a DNA variant file |

Format details: [docs/workspace.md](../../docs/workspace.md).
