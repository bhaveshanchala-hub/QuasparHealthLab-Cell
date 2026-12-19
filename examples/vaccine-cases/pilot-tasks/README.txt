Helios four-person usability pilot — synthetic task fixtures
=========================================================

Every file here is INVENTED (synthetic). Nothing is a real patient result and
nothing says anything about vaccine response or patient benefit. These are the
two counterbalanced practice tasks used by the researcher pilot
(docs/pilot/). They exist so the pilot is reproducible and so the browser
check tests/browser_pilot_tasks.cjs can run on a clean install.

  task-A/  patient PILOTA, specimen S1, candidates Q9 K7 V4 M2
  task-B/  patient PILOTB, specimen S1, candidates N8 T6 R5 F3

Each task has two files:

  candidates.csv    PARTICIPANT-facing. The candidate table the participant
                    loads. The assigned recording order the participant is told
                    to enter is DIFFERENT from a sort by the invented
                    predicted_binding_nm column — the task checks that the tool
                    preserves the order the researcher records.

  observations.csv  COORDINATOR-released. The measured outcomes the coordinator
                    hands over ONLY AFTER the participant has saved and frozen
                    the order. One response in each task is left blank (unknown).

The expected verdicts are intentionally NOT written here; they live only in the
coordinator answer key (docs/pilot/coordinator/answer-key.md), which is never
shown to a participant. The assigned orders are:

  Task A   K7 -> M2 -> Q9 -> V4
  Task B   T6 -> F3 -> N8 -> R5
