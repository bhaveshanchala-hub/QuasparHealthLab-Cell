# Sample Map

An optional view in the local Helios Studio. A researcher compares two drafts of up to three targets and
sees exactly which sampled specimens gain or lose a positive record for one kind of measurement, and
which targets cause it.

It answers one question a count cannot. In the built-in example, replacing target C19 with C08 leaves
"three of four specimens positive" unchanged, while Node goes from positive to unresolved and Liver goes
from negative to positive.

**Synthetic records only.** Nothing in this view predicts, scores, ranks or trains. A map is a table of
reported calls for the specimens that were sampled. It says nothing about the shape of a tumor, the
fraction of a tumor that carries a target, whether a vaccine would work, or whether any method is better
than another.

## Run it

From a checkout, with Python 3.12 and NumPy 1.26.4 installed (the same minimal install as Studio):

```bash
python -I src/workspace.py --work-dir ~/Helios/Studio serve --port 8787
```

Then open `http://127.0.0.1:8787/sample-map`, or open Studio at `http://127.0.0.1:8787/vaccine-cases`
and choose **Sample map** in the sidebar. From the packaged application, start Helios as usual and use
the same sidebar link.

The view opens on the built-in example. Choose **Surface display**, then **Swap C19 for C08**.

The link appears only in the local application. The hosted service and the single-file preview reuse the
Studio page without it, and neither serves this view.

## What a researcher can do

1. Open the built-in example, import synthetic CSV files, or link existing synthetic Studio cases.
2. Choose one measurement: Tumor RNA, Surface display or T-cell recognition. They are never combined.
3. Tick up to three targets. This is the draft.
4. **Use current draft as baseline**, then change the draft.
5. Read, per specimen, the status before and after, the targets that are positive, and what is still
   unknown, which is listed for positive specimens too.
6. Open any cell to see the record it came from: source, row, record revision, time point.
7. **Save this comparison**. Saving appends a revision; it never changes the map or a case.
8. **Export review**: a figure (SVG) and an audit table (CSV).

With a single specimen the page changes its wording. It shows that specimen's status and a table of all
three measurements for the selected targets, each with its source and a "missing" mark where no
admissible result exists. It does not count specimens and states that nothing compares sites.

## The rule

Rule `helios-sample-map-rule/1`, applied identically by the page and by the exports:

> A specimen is Positive when at least one selected target has an admissible positive record for the
> chosen measurement, Negative only when every selected target has an explicit negative record,
> Unresolved otherwise, and Empty when no target is selected. A record is admissible only when it was
> reported for that specimen itself as yes or no. Pooled or patient-level records, records whose specimen
> source is not stated, and conflicting, withheld, not tested, failed quality control, unreported and
> missing records never count as positive or negative.

## States

Ten states, each with its own label and look. Only the first two are admissible.

| State | Label | In a CSV | Counts as |
| --- | --- | --- | --- |
| `yes` | Positive | `yes` | positive |
| `no` | Negative | `no` | negative |
| `conflict` | Conflicting | `conflict` | unresolved |
| `pooled` | Pooled or patient-level | `pooled` | unresolved |
| `unsourced` | Source not stated | (linked cases only) | unresolved |
| `withheld` | Withheld | `withheld` | unresolved |
| `not_tested` | Not tested | `not_tested` | unresolved |
| `failed_qc` | Failed quality control | `failed_qc` | unresolved |
| `blank` | Unreported | empty cell | unresolved |
| `absent` | No row | the row is missing | unresolved |

A measurement made for the patient or for a pool is never copied onto specimens. It is shown as pooled in
each of them and counts for none.

`unsourced` exists because of what a Studio case records today. A case stores a pre-vaccination T-cell
call for its specimen, but its view does not state where the T cells came from. A result obtained with
blood cells describes the patient, not one tumor specimen, and the two cannot be told apart from the
record. Such a result is therefore shown as "Source not stated" and counts for no specimen. Only a result
whose record says the T cells were tumor-infiltrating cells of that specimen is admissible. In practice
this means that T-cell recognition in maps made from linked Studio cases is unresolved until cases carry
that source. RNA and surface display link normally.

## Three sources of records

### 1. The built-in example

Eight fictional targets in four fictional specimens of case `SYNTH-101`. Map `SM-EXAMPLE`.

### 2. Synthetic CSV files

One combined file, or up to eight files for the same fictional case. Six required columns:

```
candidate_id,patient,specimen,gene_expressed,displayed,peptide_ifn_gamma
```

Target labels start with `SYNTHETIC-`; case and specimen labels start with `SYNTH-`. Limits: 8 specimens,
1,000 targets, 8 files, 5 MB together. An optional `mhc_allele` column is checked for consistency per
target. Numeric columns of the Studio template are accepted and ignored.

The importer has to confirm that the data are synthetic, that a shared label is the same target in every
specimen, and that the specimens carry comparable measurements from one time point. That declaration is
recorded in the map. It is acceptable for synthetic records only.

The whole batch is validated before anything is stored. One bad row refuses every file. Each import makes
a new map with a new identifier. It never replaces a map and never creates or changes a Studio case, even
when the patient code matches an existing case.

### 3. Existing synthetic Studio cases, through a reviewed crosswalk

Studio keeps one specimen per case, and its importer is unchanged. To compare specimens, a reviewer
supplies a crosswalk. **Import > Download a crosswalk to complete** produces one with every synthetic case
listed and every target identity left empty:

```json
{
 "format": "helios-sample-map-crosswalk/2",
 "synthetic": true,
 "case": {"label": "SYNTH-101", "same_case_reviewed": true},
 "records": [
  {"case_id": "SYNTHETIC-SYNTH-101-Core", "patient": "SYNTH-101-Core", "specimen": "SYNTH-Core",
   "time_point": "pre-treatment biopsy", "revision": "<Core revision from the downloaded template>"},
  {"case_id": "SYNTHETIC-SYNTH-101-Node", "patient": "SYNTH-101-Node", "specimen": "SYNTH-Node",
   "time_point": "pre-treatment biopsy", "revision": "<Node revision from the downloaded template>"}
 ],
 "targets": [
  {"target": "SYNTHETIC-C01", "identity": "fictional target one", "presentation": "HLA-A01",
   "members": {"SYNTHETIC-SYNTH-101-Core": "SYNTHETIC-C01", "SYNTHETIC-SYNTH-101-Node": "SYNTHETIC-C01"}}
 ],
 "review": {"reviewer": "REVIEWER-02", "reviewed_on": "2026-06-01",
            "confirms_identity_time_point_and_assays": true}
}
```

The template groups candidates by label text only, and says so. Matching labels are not evidence that two
records describe the same target, so the template is refused until a reviewer has written each identity
and signed. A reviewer may equally link two candidates whose labels differ.

Each downloaded record includes its visible Studio revision. The example above uses placeholders.
Keep the downloaded revisions intact. When a case changes, download a new template and repeat the
review. Earlier templates (version 1) cannot create new maps. Existing maps remain readable, and
Studio flags reviews made before the template recorded revisions. This check helps catch an outdated
file. A person can edit the file, and Helios cannot authenticate the reviewer or verify the review.

Linked targets require a nonempty HLA label on every member and in the crosswalk. The separate
synthetic CSV example still accepts a missing HLA column. When two targets or two specimens would
share a display label, the page and SVG show full IDs throughout the map, including filtered views.

Linking is refused, with nothing stored, when:

- the review is missing, unsigned or dated in the future, or the crosswalk does not say `synthetic: true`;
- a record names a case that is not in the workspace, is not synthetic, is listed twice, or whose patient
  or specimen code differs from the one stored in the case;
- the cases carry different patient codes and the crosswalk does not state that a reviewer confirmed they
  are the same case;
- two records share a specimen code;
- a record has no time point, or the time points differ;
- a target has no identity, repeats another target's label, or repeats another target's identity and
  presentation;
- a member points to a case outside the records, to a candidate the case does not hold, or to a candidate
  already linked to another target;
- the presentation (HLA) of a target differs between the crosswalk and a linked record, or is missing in
  one of them;
- the linked records name the assay for a measurement differently, or report expression in different
  units.

Cases are read through their own view, the same one Studio shows. Nothing is written to a case. The map
stores the revision of each case it read. If a case changes later, the map keeps the revision it was made
from and the page says that the case has changed since.

## Where a map lives

```
<work folder>/sample-maps/<map id>/map.json      written once, with a checksum of its own content
<work folder>/sample-maps/<map id>/drafts.json   saved comparisons; revisions are only ever appended
```

A map whose file was edited outside Helios fails its checksum and is not shown. Nothing is stored in the
browser. The page makes no request to any other computer and sends no usage data.

## Hidden and withheld records

- A withheld record is stored and shown as "Withheld". Its value never enters the map.
- A blinded Studio case withholds post-vaccination outcomes. The map reads cases only through their view
  and never reads that measurement. Two workspaces that differ only in a hidden outcome produce the same
  map, the same export, the same list of linkable cases and the same "changed since" flags.
- Refusals name the file and row, never the value found there. Requests the server cannot parse get one
  fixed message.
- Counts and filters use admissible records only, so a hidden value cannot move them.

## Exports

**Audit table (CSV).** One row per target per specimen for the chosen measurement, missing rows included.
Columns: `data`, `patient`, `candidate_id`, `specimen`, `measurement`, `baseline`, `draft`, `call`,
`baseline_sample_status`, `draft_sample_status`, `source`, `source_row`, `source_field`, `admissible`,
`baseline_unresolved`, `draft_unresolved`, `map_id`, `map_revision`, `record_id`, `record_revision`,
`source_name`, `source_sha256`, `source_candidate_id`, `time_point`, `rule_id`, `rule`. Any cell that
starts with `=`, `+`, `-`, `@`, a tab or a carriage return is prefixed with an apostrophe so that a
spreadsheet does not run it. Search filters never change the export.

**Figure (SVG).** Baseline, draft, status per specimen, positive targets, what is still unknown, each
selected target's call per specimen with its source and row, the map identifier and revision, the rule
identifier and the start of each source's checksum. It contains only rectangles and escaped text.

Both are written by the server from the stored map, not from what is on screen.

## Checking reviewed links

The current Sample Map tests also check absent HLA labels, visible corrections, obsolete templates
and ambiguous display labels. The commands below still apply. A run with the pilot folder now
includes 43 Python tests and 10 browser groups. The pilot folder contains fictional cases.

## Original checks before the crosswalk update

On 2026-12-19, on one 4-CPU Linux machine, from the commit that added the view. These are correctness
checks on fictional records. **They do not measure research accuracy, predictive performance, demand,
clinical value or time saved, and no human study has taken place.**

| Check | Command | Result |
| --- | --- | --- |
| Engine | `python -I tests/test_sample_map.py` | 39 tests: 38 pass, 1 skipped (pilot cases need `--pilot`) |
| Engine with the kit's pilot cases | `python -I tests/test_sample_map.py --pilot <kit>/pilot` | 39 of 39 pass |
| Browser | `node tests/browser_sample_map.cjs <python> 8926 --pilot <kit>/pilot` | 9 of 9 groups pass; without `--pilot`, 8 pass and 1 is reported as skipped |
| Deliberate faults | six one-line faults in a throwaway copy | each made the engine tests fail |

What those cover:

- all 93 selections of zero to three of the eight example targets, in three measurements and four
  specimens: 1,116 statuses, compared between the engine, the page, the exported table and a separate
  reading of the CSV text;
- the swap: three of four before and after, Node positive to unresolved, Liver negative to positive;
- the kit's two pilot cases against its coordinator answer key (the key and the cases are not stored in
  this repository);
- wrong-case joins, inconsistent identifiers and HLA labels, duplicates within and across files;
- twelve invalid files refused with the workspace byte-identical afterwards, nine of them also through
  the page;
- every state kept distinct, and only yes and no counted;
- hidden outcomes: two workspaces differing only in a blinded outcome compared field by field;
- export round trips: statuses recomputed from the exported calls, cited rows compared to the source
  file, formula and markup defence;
- restart: maps and saved comparisons re-read by a new store and by a restarted server; an edited map
  refused;
- layout at eight widths from 320 to 1,440 pixels in all three measurements, and all four dialogs at 320;
- 1,000 targets in four specimens (page) and in eight specimens (engine);
- cases byte-identical before and after import, link, view, save and export.

The six deliberate faults were: an unreported result counted as negative; any negative making a specimen
negative; the formula guard removed; a T-cell result without a stated source counted; the review not
required; the map checksum not checked.

The regular Studio checks were rerun with the view in place; see `docs/sample-map/CHECKS.md` for the list
and for what did not run.

## Response times

`node tests/perf_sample_map.cjs <python> 8927 --out docs/sample-map/perf/latency-2026-12-19.json`

Import and draft editing are measured separately, in one headless Chromium against one local server, with
four specimens. Percentiles are nearest rank over every sample; nothing was discarded and nothing was
skipped. The full report, with hardware, versions and sample counts, is in
[`perf/latency-2026-12-19.json`](perf/latency-2026-12-19.json), and the table in
[`CHECKS.md`](CHECKS.md) is copied from it.

"Painted" waits two animation frames after the action, so it carries a floor of about 33 ms on a 60 Hz
display. "Handler and layout" is the work the page itself does. These numbers describe one machine. They
are not a production latency figure.

## Known limits and remaining risks

1. **Synthetic only.** The crosswalk checks are written for real records, but no real record has passed
   through them, and this view refuses non-synthetic cases. Before any real use the declaration path for
   CSV files would have to be removed in favour of reviewed crosswalks.
2. **T-cell recognition from linked cases is always unresolved today**, for the reason given under
   States. Making it usable needs the Studio case view to state the T-cell source of a pre-vaccination
   result. That is a change to the case engine and was left alone.
3. **Time point and identity rest on the reviewer.** Helios checks that the crosswalk is complete,
   consistent and signed. It cannot check that the reviewer is right, and it does not check who the
   reviewer is: the local application has no sign-in.
4. **Assay comparability is checked by label.** Two records that use the same assay name with different
   protocols or thresholds would be linked.
5. **A local file can be replaced wholesale.** The checksum catches an edited map. Someone with access to
   the folder can still delete a map or write a new, self-consistent one.
6. **Windows and macOS were checked once, by hand.** The Studio workflow passed on Linux, macOS and
   Windows for commit `1f66b33`. It does not start by itself on this branch, only for pull requests and
   the beta branch.
7. **No researcher has used the view.** Whether it helps anyone is unknown. The kit's pilot plan is the
   way to find out, and it has not been carried out.
8. **Withheld cells in a linked case are untested end to end.** The translation is tested directly, but
   no Studio case in these tests produced a withheld cell in the three measurements the map reads.

## Files

| File | Purpose |
| --- | --- |
| `src/sample_map.py` | rule, import, crosswalk linking, store, exports (standard library only) |
| `src/studio/sample-map.html`, `.css`, `.js` | the page |
| `src/workspace.py` | `/sample-map` and `/api/sample-map/...` on the local server |
| `tests/test_sample_map.py` | engine and HTTP tests |
| `tests/browser_sample_map.cjs` | browser test |
| `tests/perf_sample_map.cjs` | response-time harness |
| `docs/sample-map/CONTRIBUTION-PATH.md` | what would have to be true before records like these inform a model |
