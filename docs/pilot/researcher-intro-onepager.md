# QHL tumour-vaccine cases — a one-page introduction for pilot participants

## What QHL is

Quaspar Health Lab (QHL) is a **research tool** for personalized cancer-vaccine
researchers. For one patient's tumour, it lays out each candidate neoantigen against
**four immune questions** and shows the evidence behind every answer:

1. **Expressed?** — is the antigen expressed in the tumour (tumour RNA)?
2. **Displayed?** — is it displayed on the cell surface (immunopeptidomics)?
3. **Recognized before?** — was it recognized by T cells **before** vaccination?
4. **Induced after?** — was a response **newly detected or increased after** vaccination,
   against a paired pre-vaccination baseline?

Each answer carries its patient, specimen, time point, assay and source. Where an antigen
was never individually assayed, the cell reads **Unknown** — never a silent negative and
never a silent hit.

QHL also lets you **record your own priority ranking** of the candidates, **freeze** it
(write-once, before any outcome exists), then import your **measured outcomes** and see a
plain **recorded-vs-measured comparison** at a budget of three (hit / miss /
indeterminate). A separate **literature-evidence** view shows sourced published claims
(cancer type, study population, number of patients, endpoint/assay, limitations, DOI/PMID)
— kept **out** of any numerical ranking.

Everything runs **on your own machine**. No data is sent anywhere.

## What this pilot asks of you (about 60–90 minutes)

- A short install (NumPy only; Python 3.12) — see the installation guide.
- **Two short practice tasks** on **synthetic (invented) data**. In each you create a
  case, import a candidate table, read the evidence matrix, verify one literature
  citation, record and **freeze** a ranking, import the provided outcomes, and read the
  result.
- A short **feedback questionnaire** (clarity, trust, errors you noticed, missing
  features).

A coordinator will sit with you to observe and time the tasks. You do not need to prepare
anything, and you do not need any real patient data.

## What this pilot does **not** claim

- It does **not** test whether QHL is scientifically accurate or clinically useful.
- It does **not** claim QHL predicts vaccine response, patient benefit, or that its
  ranking is better than standard binding-affinity ranking.
- In fact, QHL's **one head-to-head predictive test** to date (Zhao et al. 2026, a
  held-out evaluation within one published cohort) was a **negative result**: the learned
  ranking recovered a responsive target in the top three for **27.5%** of held-out
  patients versus **25.0%** for binding-affinity ranking — **+2.5 points**, 95% CI
  **[−2.5, +7.5]**, which **includes 0** and is below QHL's own pre-registered bar. So
  **binding-affinity ranking stays the default**, and the negative result is reported, not
  hidden.

This pilot measures only whether QHL is **usable** and whether running it is **feasible**
in a real lab.

> **Research use only; not a treatment recommendation.**
