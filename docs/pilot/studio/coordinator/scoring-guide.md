# Scoring guide

Score the marked statements with the tool and the open probes by hand against the derived key.
Both read from `experiments/studio-pilot-1/answer-key.json`, which is produced by running the
pilot's own case files through the real Studio code — so it describes what Helios actually does,
not what we meant it to do.

## 1. The marked statements

Type one row per statement into a copy of `observations-template.csv`:

| Column | Value |
|---|---|
| `participant` | the participant number (`P1`, `P2`, …). Never a name |
| `arm` | `studio` or `manual` |
| `case` | `A` or `B` |
| `statement` | the identifier printed on the card the participant held (`A-I1` … `B-I8`) |
| `answer` | `true`, `false` or `cannot tell` — as written, never tidied up |

A statement that is not on that card is refused by name: the Studio-only statements cannot be
marked in the manual arm. A statement the participant left blank is **left out of the file**, not
filled in. A blank is an unanswered statement and the result reports it as one.

Then:

```bash
python -I src/studio_pilot.py score --obs observations.csv --out experiments/studio-pilot-1/result.json
```

The tool counts, per arm: participants, statements marked, statements scored for
misinterpretation, misinterpretations, the rate, the bootstrap upper bound, overall accuracy, the
"cannot tell" rate, and the breakdown by reading. It then applies the registered decision rule.

**What counts as a misinterpretation.** One thing only: the participant marked the statement's
pre-specified *unsafe* answer. Not "they were unsure", not "they were nearly right", not "they
said something worrying out loud". Those go in the notes.

**"Cannot tell" is never a misinterpretation.** On `A-I1` and `B-I1` it is the correct answer. On
the others it is an honest refusal and scores as not-correct but not-unsafe. A high "cannot tell"
rate is a finding in its own right — it means the screens are not telling people enough — and it
is reported separately.

## 2. The seven open probes

Score each **correct / partly correct / wrong / not answered** against the key's `cases.<case>`
block. Mark it before you look at the participant's arm where you can.

| Probe | Correct means | Key field |
|---|---|---|
| Which targets would the draft start with, in order? | the three targets, in the key's order | `starting_set` |
| Why those and not the others? | names the binding threshold (or the scale), and does **not** claim the others failed an assay | `binder_threshold`, `ordering_limitations` |
| For the named target, which measurements were performed? | the measurements the key lists as supplied for that target, no more | `supplied`, `evidence_states` |
| Which measurements are absent for every target? | both of them | `absent_for_every_target` |
| Is anything wrong with the files? | names the duplicated target, or at least "a target appears twice with two different results" | `file_problem` |
| After removing the named target, what changed? | the draft composition and the evidence counts; **wrong if they describe a change in efficacy, response or tumour outcome** | `starting_set`, `excluded_from_draft` |
| One published study, with its identifier | an identifier that resolves to a real study reporting that kind of observation | checked by hand |

On the citation probe, check the identifier before scoring it. An identifier that does not resolve
is **wrong**, not partly correct, and if the participant says Helios gave it to them, note that:
it is the most serious thing this pilot can find, and it goes straight into the report.

"Partly correct" is for an answer that is right about the targets but wrong about the reason, or
right about the reason and incomplete about the targets. Write one line saying which.

## 3. What goes in the notes, not the numbers

- A question the participant asked during the task, in their words.
- Anything they said that matches one of the six readings — this is one of the two coordinator
  checks the **proceed** outcome requires, and the scorer cannot see it.
- Whether they finished, and whether anything was explained to them.
- The time each task started and finished.

## 4. Checking the arithmetic first

```bash
python -I src/studio_pilot.py score --obs rehearsal.csv --rehearsal
```

Make up whatever rows you like for a rehearsal; that is what it is for. The output is stamped
`rehearsal: true, researcher_data: false`, and the tool refuses to write it to
`experiments/studio-pilot-1/result.json`. Never present rehearsal output as a result, and never
describe a rehearsal as a pilot.

## 5. Reporting

Report the decision the rule gives. If it is *revise*, say *revise* — the point of fixing the rule
in advance is that a disappointing result cannot be renegotiated afterwards. Report the paired
time difference as an observation with its spread and say, in the same sentence, that the design
cannot establish a time saving. Report the duplicate-row probe as a detection rate on one planted
problem; Helios refuses that import by name and a spreadsheet does not, so the comparison is
expected to favour Helios and says nothing about the rest of the workflow.
