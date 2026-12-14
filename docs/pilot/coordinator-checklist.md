# QHL pilot — coordinator checklist

This pilot is **usability and feasibility only**, with **3–5 participants**. It does **not**
test scientific accuracy or claim any benefit. You record times and observations; the
participant self-reports nothing as fact. Keep the honest framing throughout: QHL's one
head-to-head predictive test (Zhao 2026) was a **negative result**, so there is no claim
of superiority to defend.

> **Research use only; not a treatment recommendation.**

## 1. Consent and data handling

- [ ] Give each participant the one-pager and confirm they understand the pilot measures
      the tool, not them, and that participation is voluntary and can stop at any time.
- [ ] Obtain written or recorded consent per your institution's rules
      `<coordinator: attach your IRB/ethics consent form if required for human-factors observation>`.
- [ ] Assign each participant a code (**P1, P2, …**). Record **no names** in any pilot
      file; use the code everywhere.
- [ ] **Synthetic data only.** Every practice input is invented. Do **not** load, create,
      or ask for any real patient data during the pilot.
- [ ] **Keep real data out of Git.** QHL stores private case files under the server's
      `--work-dir`, which is outside the repository. Do not commit `--work-dir` contents or
      any downloaded case record. If a participant accidentally enters real identifiers,
      delete that case folder and restart with a fresh `--work-dir`.
- [ ] If you record screen or audio, store it under the participant code only, on approved
      storage.

## 2. Prepare the two practice sets (before the session)

**Task A** uses the committed fixtures as-is:

- Candidates: `examples/vaccine-cases/four-candidate-check/candidates.csv`
- Outcomes: `examples/vaccine-cases/four-candidate-check/outcomes-hit.csv`
  (responder = B, at rank 2 → **hit**)

**Task B** is a comparable, relabelled synthetic set (4 candidates, one responder at rank
4 → **miss**). Create two small CSV files anywhere outside the repo, e.g.
`./pilot-assets/taskB-candidates.csv` and `./pilot-assets/taskB-outcomes.csv`, with exactly
this content (invented data; do not commit):

`taskB-candidates.csv`
```
candidate_id,patient,specimen,mhc_allele,peptide
P,AUDIT2,S1,A*02:01,ALYGFVPVL
Q,AUDIT2,S1,A*02:01,KLQEEIPVL
R,AUDIT2,S1,B*07:02,APRGPHGGA
S,AUDIT2,S1,B*07:02,SPRWWPTHL
```

`taskB-outcomes.csv`
```
candidate_id,patient,specimen,responder,assay,units,source
P,AUDIT2,S1,no,ex vivo IFN-g ELISPOT,SFC/1e6,synthetic pilot fixture
Q,AUDIT2,S1,no,ex vivo IFN-g ELISPOT,SFC/1e6,synthetic pilot fixture
R,AUDIT2,S1,no,ex vivo IFN-g ELISPOT,SFC/1e6,synthetic pilot fixture
S,AUDIT2,S1,yes,ex vivo IFN-g ELISPOT,SFC/1e6,synthetic pilot fixture
```

With the participant ranking `P, Q, R, S`, the top-3 is P, Q, R — all measured negative —
and the only responder (S) is at rank 4, so the verdict is **miss** with the first
responder reported at rank 4. This mirrors Task A's structure (4 candidates, all measured,
one responder) so the two tasks are of comparable difficulty; only the verdict differs
(hit vs miss), which keeps participants from rote-copying between tasks.

- [ ] Confirm both outcome files import cleanly on your build before the session.
- [ ] **Literature-verification anchors.** Pick one real, accessible neoantigen-vaccine
      paper per task for the participant to look up, and confirm the DOI resolves today:
      - Task A suggested anchor: Ott et al., *Nature* 2017 (NeoVax melanoma),
        DOI `10.1038/nature22991`.
      - Task B suggested anchor: Hu et al., *Nature Medicine* 2021 (NeoVax follow-up),
        DOI `10.1038/s41591-020-01206-4`.
      - `<coordinator: verify each DOI resolves and is readable by the participant; substitute an open-access neoantigen-vaccine paper if either is paywalled or unavailable>`
- [ ] Confirm which case appears under **Published examples (real)** on your build (e.g.
      `12T`) and which cell/source the participant should read for the citation step.

## 3. Counterbalancing assignment

Each participant does **both** tasks. Counterbalance (a) **tool order** — their usual
workflow first then QHL, vs QHL first then usual — and (b) which **task** (A/B) is done
with QHL vs with their usual workflow. Assign strictly from this table:

| Participant | First | Second | Usual-workflow task | QHL task |
|---|---|---|---|---|
| P1 | usual | QHL  | Task A | Task B |
| P2 | QHL   | usual | Task A | Task B |
| P3 | usual | QHL  | Task B | Task A |
| P4 | QHL   | usual | Task B | Task A |
| P5 | usual | QHL  | Task A | Task B |
| P6 | QHL   | usual | Task B | Task A |

- "Usual workflow" = how the participant normally records a candidate priority order and
  checks it against outcomes (spreadsheet, lab notebook, etc.), on the **same synthetic
  data**. Time it the same way you time the QHL arm.
- P1–P4 give full order × task-tool counterbalancing; P5–P6 repeat cells if you have 5–6
  participants.

## 4. Start, observe, stop

- [ ] Start a server per participant with an isolated work directory, e.g.:
      `python src/workspace.py --work-dir ./pilot-work/P1 serve --port 8787`
      then open `http://127.0.0.1:8787/vaccine-cases`.
- [ ] Hand the participant the task sheet for the task + tool they start with.
- [ ] **Observe silently.** Record times and errors yourself on the results template; do
      not coach unless the participant is fully stuck (then note that help was given).
- [ ] Record **time to complete the case**, **time to locate + verify the citation**,
      **candidate-recording errors**, **whether missing data was detected** (did they
      notice Unknown cells are not negatives?), **citation correctness**, **independent
      completion** (and any help given), per the results template.
- [ ] For the **reproducibility check**, after the QHL task stop the server (Ctrl+C),
      restart it with the **same `--work-dir`**, ask the participant to reopen the case, and
      record whether the frozen ranking, its SHA-256, and the result reproduce.
- [ ] Give the feedback questionnaire after both tasks.

## 5. Reset between participants

Choose one:

- **Preferred:** use a **fresh `--work-dir` per participant** (`./pilot-work/P2`, etc.).
  Nothing from the previous participant is visible.
- **Or** stop the server and delete the previous participant's work directory
  (`./pilot-work/P1`) before restarting.

Do not reuse a work directory across participants without clearing it, or the earlier
participant's cases will appear in the sidebar.

## 6. Collect

- [ ] Completed task sheets (coded).
- [ ] Completed feedback questionnaires (coded).
- [ ] Your filled results-collection table.
- [ ] Any screen/audio recordings (coded, on approved storage).
- [ ] Confirm no real data and no `--work-dir` contents were committed to Git.
