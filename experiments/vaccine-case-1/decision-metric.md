# Decision metric for the tumour-vaccine case

_Research use only; not a treatment recommendation. All numbers below are reproducible on a clean install
with the committed artifacts; none is a claim of patient benefit._

## The decision the lab cares about

> I have ten candidates for this tumour and enough material to test three. Which three are best supported?

So the primary metric is **coverage@3**: for how many evaluable patients did the three selected candidates
include **at least one individually confirmed responder**? It is reported as a numerator / denominator with
its comparator and the patients gained and lost, never as a single rate in isolation.

Two endpoints are reported **separately** and never merged:

- **Existing recognition** — a candidate recognized by the patient's own T cells (pre-vaccination or
  autologous). This is what the fitted ranker predicts.
- **Vaccine-induced response** — a candidate-specific response newly detected or increased *after*
  vaccination vs a paired pre-vaccination baseline. QHL does **not** predict this endpoint; see the gap below.

---

## 1. Measured recognition result (real data) — the one that counts

Source: TESLA development cohort (Wells et al., *Cell* 2020, Table S4), 6 patients, budget 3. Picks were
frozen by hash before any outcome was read (lock → verify → reveal). Reproduced from the committed
`experiments/vaccine-benchmark-1/reveal.json` and `reveal-rag.json`.

Endpoint: **existing per-candidate T-cell recognition** (≥1 confirmed recognized candidate in up to three picks).

| Method | coverage@3 | = |
|---|---|---|
| Binding ranking (standard comparator) | 0.667 | **4 / 6** |
| QHL shared-input model (pretreatment evidence) | 0.833 | **5 / 6** |
| QHL + retrieved published evidence | 0.833 | **5 / 6** |
| Wrong-patient control | 0.533 | — |
| Random pick | 0.175 | — |

`retrieval_changed_pick_vs_shared_model = 0` — adding retrieval changed **none** of the six shortlists.

**What this establishes and what it does not.** On this small development cohort the recognition-aware model
found a recognized candidate for one more patient than binding alone (5/6 vs 4/6), and retrieval changed no
shortlist. This is a **development result** on 6 patients. It establishes **neither vaccine-induced response
nor patient benefit**, and 6 patients cannot carry a method adoption. It is the honest measured signal behind
the product, not a validation of it.

---

## 2. Clean-install software demonstration (synthetic) — reproducibility only

To exercise the whole path (ranker → shortlist → lock → export → score) on a clean checkout with **no licensed
data**, a clearly-synthetic cohort and a committed demo model (`demo-model.json`,
`qhl-vaccine-case-demo-model/1`) are used. Reproduce with:

```bash
/home/user/.venvs/qhl/bin/python -I src/vaccine_case.py benchmark
```

Endpoint: existing recognition; 16 evaluation patients, 20 candidates each, budget 3.

| Method | coverage@3 | = |
|---|---|---|
| A — binding ranking | 0.688 | 11 / 16 |
| B — QHL (pretreatment evidence) | 0.812 | 13 / 16 |
| C — QHL + retrieved evidence | 0.812 | 13 / 16 |

Patients **gained** by B vs A: EVAL04, EVAL05, EVAL16. Patients **lost**: EVAL03. Retrieval (C) changed no
shortlist vs B. **Every value here is invented**; it proves the code runs and the comparison is wired
correctly, and says nothing about any real tumour.

---

## 3. The vaccine-induced gap — what a partner lab must provide

QHL cannot today answer the *vaccine-induced* question (newly detected or increased response after
vaccination) from the public record. The pre-registered feasibility gate **fails**
(`experiments/vaccine-induced-1/feasibility.md`): no public cohort offers a machine-readable table of
per-candidate pretreatment **inputs** paired with the per-candidate vaccine-induced **outcome**, and the
candidate cohorts (Ott 6, Sahin 13, Carreno 3) are far below the ~80–120 patients a powered held-out test
needs.

The exact, minimal missing-data request — one row per individually tested candidate per patient, including
tested-negative candidates, with pretreatment inputs and the paired pre/post outcome — is specified in
**`experiments/vaccine-induced-1/partner-request.md`**. That document is the deliverable for this endpoint
until a partner lab can fill it.

In the app, every published case shows the induced-after column as **unknown** ("Not individually assayed
after vaccination"), and the numerical shortlist predicts recognition only, labelled as a ranking and not a
calibrated probability of benefit.
