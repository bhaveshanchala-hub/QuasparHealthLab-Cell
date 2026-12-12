# Practice identifiers (public identifiers only)

The practice files that `/cases` offers (**Download practice files**) use these identifiers, so a laboratory
without the frozen bundle can practise with inputs the coordinator's frozen model `qhl-cell-pick-model/1` can
verify and use. Every value in the practice files is invented. These files hold identifiers only, no values.

| File | What it holds | Source |
|---|---|---|
| `compounds.txt` | 14 compound ids (Broad id prefix) the frozen bundle supports at the primary concentration (0.625 µM). The first 14 in sorted order | PRISM Repurposing, public |
| `genes.txt.gz` | The bundle's 19,193 gene columns, `SYMBOL (Entrez id)`, in the bundle's order. Uncompressed SHA-256 `30129d7871360fde5121e2e665537dfa6b546ac9d871e36822f632d584df3ca0`, equal to `gene_ids_sha256` in the bundle manifest | DepMap 24Q4 gene labels, public |

They were written from the frozen bundle (`arrays_sha256` 35f95bdb…) and do not change it.
`tests/test_two_site.py` checks them against the bundle when it is present.
