# studio-usability-1 — what Helios Studio measurably does

Written before the measurements were run, and committed with them.
Runner: `python src/studio_eval.py run`. Record: `result.json` in this directory.

## Why this exists

The milestone asks for "a reproducible usability evaluation" covering time to review a coded case,
accuracy of evidence extraction, citation correctness, missing-evidence detection,
conflicting-evidence detection, draft comparison accuracy, researcher task completion and improvement
over the manual workflow.

Four of those eight need a person: time a researcher takes, accuracy a researcher achieves, task
completion and improvement over their current workflow. **No researcher has used this build.** Those
four are therefore reported as not measured, with the unrun protocols named, and nothing in this
directory estimates them. Inventing them would be the single most damaging thing this project could
do, so the runner has no code path that could produce them.

The other four are properties of the software and are measured here, by machine, on committed example
cases and the committed evidence library.

## What is measured, and what would count as a failure

| Measure | Ground truth | Fails if |
|---|---|---|
| `ordering_consistency` | `vaccine_benchmark`, called independently of the UI, over 8 generated cases (nM, %Rank, ties, partially missing, none eligible, all missing, mixed scales, single target) | the table order or the starting set differs from the engine, or a mixed-scale case produces any order at all |
| `evidence_fidelity` | the case record itself, over every committed example case | any state, call, result, assay, specimen or time point Studio shows differs from the record, or a measurement is dropped or added |
| `missing_detection` | a case built with a measurement deliberately present for some targets and absent for others | an absent measurement is not reported, is reported for the wrong target, or is worded as a negative result |
| `conflict_detection` | a case carrying two contradicting measurements of one thing | the contradiction is silently resolved to one value instead of being refused or shown as a conflict |
| `comparison_accuracy` | an independent recount of positives and resolved measurements after each edit | the reported gained/lost/coverage figures differ from the recount |
| `citation_integrity` | the library's own `source` and `verification` blocks | a passage reaches the researcher without an identifier (DOI, PMID or database release) or without the library's verification |
| `retrieval_discrimination` | 10 on-topic and 10 off-topic questions | an off-topic question is answered with passages, or an on-topic question is declined |
| `system_latency` | wall-clock time on this container | nothing: it is descriptive. It is **machine** time and is never to be reported as researcher time |

## Rules the runner follows

- No participant is simulated. There is no synthetic "researcher", no modelled reading time, no
  assumed baseline for a manual workflow.
- Retrieval quality itself is not re-measured here. It was measured once, on the committed held-out
  set `experiments/evidence-library-1/benchmark.json`, and that number is quoted, not improved on.
- Nothing is tuned against sealed evaluation data. This runner reads no sealed outcome file.
- Latency is reported as the machine time it is.

## What a pass means

A pass means Studio shows what the case record and the library contain, in the order the scientific
engine computes, and declines when it has nothing. It does not mean Helios helps a researcher. That
question is open and needs the pilot.
