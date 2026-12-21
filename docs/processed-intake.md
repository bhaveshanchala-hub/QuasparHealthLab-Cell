# Opening processed tumor sequencing results

Helios Studio reads **processed** results. It does not sequence, align, call variants or predict
binding: those have already happened, in a researcher's own pipeline, before a file reaches Studio.
What Studio does is reconcile the exports from that pipeline into one reviewable case, keeping every
value attached to the file, row, column and unit it came from.

This page describes **profile 1**, the first bounded input profile. It is implemented in
`src/processed_intake.py` and tested by `tests/test_processed_intake.py`.

## The four files

| Role | What it is | Required |
|---|---|---|
| Case manifest | the roles, codes, build, allele list and units the researcher confirmed | yes |
| Paired somatic VCF | tumor and matched-normal DNA in one file, with per-sample `AD` | yes |
| Tumor RNA expression | gene-level expression with the unit written in the file | yes |
| Candidate predictions | a pVACseq class I `all_epitopes.tsv` the researcher already ran | for a case |

The predictor report is the one input a researcher may legitimately not have yet. Without it there
are no candidates, so no case is opened and none are invented — see "Variants and RNA, without a
predictor report" below.

The manifest is built in the workspace from the questions Studio asks. Nobody types JSON, and nobody
types a hash: Studio computes the SHA-256 of each file itself and records it with the case.

## The path through the page

Drop the three data files on **Open my data**. Studio proposes what each one is from its contents and
says why, shows the digest it computed for each, and asks every case detail no file states. A value a
file declares — the build in the VCF's `##reference`, the sample columns in its `#CHROM` line, the
codes and units in the RNA table, the alleles the report used — is offered as a proposal and still
confirmed. Which sample is the tumour is never proposed. Nothing opens until every role is chosen,
every detail is answered and the authorization line is ticked; a detail left blank refuses the import
and names itself rather than being filled in. What was refused, and why, is shown before the case
opens, and the whole reconciliation record is stored with the revision.

The browser walkthrough of exactly that path, including the refusals, is
`tests/browser_processed.cjs`.

## Reading the case

The case opens on a short tumor profile — patient, primary cancer, diagnosis, biopsy site, time point,
the four sample codes, the genome build, the confirmed allele set, the processing versions and the
source records — above the review table Studio already had. Every field the researcher left unknown
reads *unknown*; none is guessed. Under the profile, **What was not read** opens the refusal side of
the same record: every file's refused rows with their physical row numbers and reasons, the columns
Studio did not map, the alleles in the manifest that no accepted row used, report rows that matched no
variant, and the issues raised during reconciliation.

Clicking a candidate adds a **sources** block under the existing evidence: a row per fact with the
file it came from, the physical row in that file, the field and the unit, and the method version the
manifest declared. Below it, the measurements that disagree, the measurements that are missing — named
as missing, never as negative — and the specimens that were sampled. In the synthetic example the
first two candidates carry the same gene expression and different variant-specific RNA evidence, and
the block says so in those words, because the gene-level reading and the variant-level reading come
from different rows of different files.

Two exports sit beside the existing ones. **Printable evidence summary** writes a self-contained HTML
page — profile, review table, per-candidate sources, refusals — with no user markup in it. **Evidence
record (JSON)** writes the coded machine-readable record: the ledger digest, every source reference
and the refusals, with no sequence text and no free-text identifiers. The Studio CSV cannot hold any
of this; where a format cannot carry a field, the export names what it left out rather than dropping
it silently.

The record is read back from storage, not from the page: `GET /api/vaccine-cases/<key>/ledger?rev=N`
re-reads it and verifies its digest, so what the profile shows after a save, a reopen or a restart is
what was written at import.

## Format support matrix

What was tested, what it costs in milliseconds and what is still missing are in
`docs/processed-acceptance.md`.

| Input | Read | Not read | What Helios does with the rest |
|---|---|---|---|
| VCF | 4.1, 4.2, 4.3; `PASS` rows; one reference base replaced by one different base; autosomes, X, Y, MT; per-sample `AD` | multi-allelic rows, insertions, deletions, MNPs, non-`PASS` rows, rows without `AD`, contigs and scaffolds, gVCF blocks | refuses the row, names the reason, counts it |
| Tumor RNA | one gene per row, one unit per table, a unit column, an optional expressed/not-expressed call | transcript-level tables, several units in one table, rows for another specimen, a value with no unit | refuses the row, or stops the import where two readings cannot both be true |
| `all_epitopes.tsv` | class I two-field `HLA-A/B/C` alleles that the manifest confirms; single-base rows where `Stop == Start + 1` | class II, alleles the manifest does not confirm, frameshifts, in-frame insertions and deletions, rows with no matching VCF variant | refuses the row, names the variant class and the coordinates |
| Anything else | — | FASTQ, BAM, CRAM, FASTA, archives, spreadsheets, PDFs, a VCF body with no `##fileformat` | explains what the file is and which processed export is needed instead |

**Raw sequencing is not supported in Studio.** See "What comes next" below.

## Variants and RNA, without a predictor report

A drop of the somatic VCF and the tumor RNA table alone is read. The review step says the candidate
predictions report is missing, names the export that would supply it, and offers *Review variants and
RNA* in place of *Open case*. Confirm the roles and the case details as usual — with no report to read
them from, the class I alleles are one of the answers the researcher supplies — and Helios shows:

* each variant it read, with the tumor and matched-normal read counts quoted from the VCF's `AD`
  field for the samples confirmed as the tumor and the normal. No variant allele fraction is computed
  and no threshold calls a variant real;
* each gene-level RNA row, with its value, its unit as written and its expressed call, or "no call in
  the file" where the table does not carry one;
* what was not read in each file, under the reason it was refused;
* the exact export needed to review candidates.

**No case is opened and nothing is stored in the tab.** A case in Helios is a reviewed candidate
shortlist, and there is nothing here to shortlist; inventing an empty one would make a record of a
review that did not happen. The same is true of a report whose rows cannot be read into a single
candidate: the review appears, the earlier revisions of that case stay exactly as they were, and no
revision is added. The *Evidence record* button writes the same coded record the review shows, marked
`"stored": false`, so the reconciliation can still be filed.

## The rules this profile will not bend

- **No silent renaming.** Chromosome names, transcript versions and allele labels are stored exactly
  as the file writes them. A `chr7` in one file and a `7` in the other is a refusal, not a rewrite.
- **No coordinate shifting.** `Start`/`Stop` in `all_epitopes.tsv` are zero-based and half-open, so a
  single-base substitution satisfies `Stop == Start + 1` and joins the VCF at `Start + 1`. A row with
  any other span is a different variant class and is refused with its type named.
- **A percentile is not a concentration.** The predicted affinity and the predicted percentile are
  separate fields with separate units. Neither is ever derived from the other.
- **Units come from the researcher, and nothing is converted.** The pVACtools 7.1.7 documentation
  does not state the unit of its IC50 columns, so Helios asks, records the answer beside every value,
  and leaves the value's digits alone. Where the existing Studio CSV has only a column named for
  nanomolar and the case reports another unit, that column is left empty and the omission is listed.
- **Missing is not negative.** An absent RNA depth, an absent expression value and an unreadable call
  all stay unknown. There is no expression threshold anywhere in this profile, and no immune assay is
  inferred from a binding prediction.
- **Nothing is inferred from a sequence.** The primary site, the biopsy site, the diagnosis and the
  time point are only ever the labels the researcher reported, and `unknown` is a valid answer. There
  is no field that could hold a normal-organ expression baseline, because blood RNA is not one.
- **Helios stops on an ambiguous join.** One gene under two names, one transcript under two genes, two
  different RNA readings for one variant, a build the manifest does not confirm, a specimen that is
  not this case's: each stops the whole import, and no partial case is written.
- **Everything is counted.** The result carries sixteen measured totals — rows read, accepted and
  refused per input, variants with no candidate, genes with no candidate, and how many candidates
  carry an affinity, a percentile, variant-specific RNA evidence, gene expression or a conflict.

## What was verified independently, and what was not

The column names and the coordinate convention were checked against pVACtools itself, not against the
example kit.

- The 7.1.7 "Output Files" page documents `Start`/`Stop` as "the start/stop position of this variant
  in the zero-based, half-open coordinate system".
- The report pVACtools ships at tag `v7.1.7`
  (`tests/external/pvactools-v7.1.7/Test.all_epitopes.tsv`, 842 rows, sha256 `10496ad9…`) confirms
  that: every one of its 688 `missense` rows has `Stop == Start + 1`, its 68 `inframe_ins` rows have
  `Stop == Start`, and its one `inframe_del` spans 21.
- **That real report does not match its own documentation.** It writes `Tumor Depth` where the docs say
  `Tumor DNA Depth`, and it carries both `Median MT Percentile` and `Median MT IC50 Percentile` —
  where the documented spelling is empty in all 842 rows and the undocumented one holds every value.
  Preferring a spelling by name would have silently discarded 842 real measurements. Helios therefore
  declares every accepted spelling with the source it was seen in, reads all of them, records which
  column each value came from, and refuses a row on which two of them disagree.

**Not verified:** that report ships with no manifest, no VCF and no RNA table, so it cannot be
reconciled on its own. The test builds a manifest from the alleles the file declares and a VCF from
the file's own coordinates. That checks Helios's reading of real headers, coordinates and variant
classes; it is **not** an independent check of the join itself. The README beside the file says the
same, and the profile keeps a provisional label until a complete public case is available.

## The labelled synthetic example

`tests/fixtures/processed/` holds four invented files for one invented patient, `SYNTHETIC-017`. They
are declared as synthetic when they are opened, exactly like any other case — the `SYNTHETIC-` codes
are not what makes them synthetic, and opening them as research records is refused. See
[Where a case's records come from](helios-studio.md#where-a-cases-records-come-from).

The example exists to answer one question out loud: **the first two candidates share a gene and
therefore share one gene-level expression value (42 TPM for `GENE-01`), yet only the first carries
variant-specific RNA evidence** (depth 40, fraction 0.25); the second has none. A gene-level number
says the gene is transcribed somewhere in the specimen. It does not say the mutated allele is. Those
are two different measurements from two different files, and Studio keeps them apart.

## What comes next, and what this is not

Loading a file, processing reads, identifying variants, generating candidate hypotheses and
validating an immune response are five separate capabilities. Studio does the first and reconciles the
outputs of the others. It has not performed any upstream step, and an existing candidate report
opened in Studio is not a new discovery.

Raw sequencing stays unsupported in Studio until a pipeline has passed its own validation, privacy
review and realistic resource tests on a researcher's own workstation or institution-managed compute.

## Running the checks

```bash
python tests/test_processed_intake.py
```

```bash
python tests/test_processed_path.py
```

```bash
NODE_PATH=/path/to/playwright node tests/browser_processed.cjs python
```
