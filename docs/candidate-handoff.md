# Candidate review: the handoff

One page with everything needed to run what was built, check it, and see what it is worth.

## The commit

| | |
|---|---|
| branch | `claude/helios-candidate-review` |
| tested commit | `3e03731` |
| base | `33360d50690b4798aaabbe05fe3d60a885c7ff8b` (`claude/helios-intake-kit`) |
| pushed? | **no.** Thirteen commits, local only, as the build file requires |
| portable copy | `helios-candidate-review.bundle` (applies onto the base commit) and `helios-candidate-review.patch` |

```bash
git fetch /path/to/helios-candidate-review.bundle claude/helios-candidate-review:claude/helios-candidate-review
```

## Launch it

```bash
python -I src/studio_bundle.py --serve 8080
```

Then: **open `http://localhost:8080`, drop the three files in `tests/fixtures/processed`, answer the case
questions, press Confirm, press "Compare the shortlist".** That is the whole click path.

The packaged form, if you want the folder rather than the server:

```bash
python -I src/studio_bundle.py --out build/workspace --version candidate-review-1
```

`index.html` goes at the site root, everything else under `/workspace/`. The ZIP
`helios-studio-candidate-review-1.zip` is that folder, built from the tested commit and checked in a
browser by `tests/clean_install_studio.cjs`.

## What is in the box

| deliverable | where |
|---|---|
| tested Studio package | `helios-studio-candidate-review-1.zip` — 20 files, 18.4 MB, manifest version `candidate-review-1` |
| portable work | `helios-candidate-review.bundle`, `helios-candidate-review.patch` |
| screenshots | `helios-candidate-review-screenshots.zip` — 20 PNGs: the three-target comparison, a refusal, an unavailable model, the phone layout |
| what was run | `candidate-review/candidate-verification.md` |
| latency | `candidate-review/candidate-latency.md`, raw samples in `candidate-review/latency-measurements.zip` |
| the scientific result | `candidate-review/candidate-ranking-result.md`, its plan `candidate-ranking-plan.md` |
| the datasets | `candidate-review/improve-dataset.md` |
| future validation | `candidate-review/candidate-validation.md` |

## Reproduce the measurements

```bash
python -I tests/perf_ranking.py --sizes 20,100,1000 --reps 9 --out /tmp/engine.json
```

```bash
NODE_PATH=/opt/node-tools/node_modules node tests/perf_candidate_review.cjs /path/to/python 8951 --reps 7 --out /tmp/browser.json
```

```bash
python -I src/candidate_ranking.py develop .data-cache/vaccine-benchmark-1/improve
```

```bash
python -I src/candidate_ranking.py prove .data-cache/vaccine-benchmark-1/improve
```

```bash
NODE_PATH=/opt/node-tools/node_modules node tests/clean_install_studio.cjs /path/to/python 8942
```

## The three answers

### 1. Can a researcher generate new candidates here, or which external report must they supply?

**They must supply one, or run their own generator locally.** Helios does not predict peptide–MHC
binding and does not call any predictor. Two entry paths exist:

* **With a candidate report** (pVACseq, MHCflurry or an equivalent table), Helios reconciles it against
  the other processed records and reviews it.
* **With only paired somatic VCF and expression**, Helios gives the variants-and-RNA review, and names
  the report as the missing input.

From the second path a researcher can export a **coded job manifest** for a laboratory's own installed,
approved offline generator, and import its versioned output back into the same reviewed case without
repeating the case setup. **Generation inside Helios is marked unavailable**, and the screen names
every requirement that could not be verified here — the approved tool, the annotations, the references,
the versions, the authorization, the offline execution. A run record that does not declare them is
refused, visibly (`handoff/03-run-refused`). The browser never executes anything from an input file and
never contacts a predictor.

### 2. For which defined assay, if any, did the model outperform the comparator, by how much, and on how many unseen patients?

**For none.** Both evaluations are negative, and both are preserved:

* **Historical (Zhao, post-vaccination ELISPOT recognition, held-out split within one published
  cohort):** binding **20/80**, learned **22/80** — **+2.5 percentage points**, paired 95% interval
  **−2.5 to +7.5**. Its registered bar was not met. Unchanged, not re-tuned, not reused as fresh
  evidence.
* **This milestone (IMPROVE, recognition in at least one sample from a patient, 48 patients, 4,435
  targets, whole patients held together):** binding **24/48**, challenger **20/48** — **−8.3
  percentage points**, patient-bootstrap 95% interval **−18.8 to 0.0**. The challenger **lost**.
  Dropping the RNA evidence and rerunning on the same development folds did not rescue it.

So the honest number of unseen patients on which a learned model beat binding is **zero**. Binding
order stays the default, as it was. Promotion still requires a fresh compatible evaluation, at least
+5 points with a paired lower bound above zero, adequate coverage and separate review; nothing here
earns that, and nothing was promoted.

### 3. What useful work can a researcher complete today if the model cannot score their case?

Everything the product is actually for. The ranking model is development-only and is not what the
screen uses; the default order is binding, exactly as before. Without any model a researcher can:

* import processed tumour files and have **contradictions refused with both line numbers** rather than
  silently resolved by row order;
* read a shortlist with each candidate's **origin, active method, and what is missing**;
* **compare up to three distinct assay targets** side by side from the verified revision ledger, with
  predicted values kept apart from measured ones, blood kept apart from tumour, and each disagreement
  shown with both source rows;
* ask **"Why this target?"** and **"What changes if I swap it?"** and get the real ordering rule, the
  sources, and the specimen-and-assay consequences of the swap;
* keep the original recommendation beside any manual edit;
* **lock a shortlist and export a coded local testing manifest** with a separate blinded outcome
  template, then import the outcomes and have both methods scored only where the outcomes support it;
* save, clear and reopen the project, offline, with nothing leaving the machine.

## The closing question

> *If a cancer researcher gives Helios their supported tumour research files today, can we help them
> identify better candidates for experimental testing than conventional methods, and what measured
> evidence supports that answer?*

**No — not "better" in the sense of a better ordering.** Two evaluations asked exactly that question
and both answered no: +2.5 points with an interval crossing zero on Zhao, and −8.3 points on IMPROVE.
No measured evidence supports a claim that Helios orders candidates better than binding. Anyone
claiming otherwise from this repository is reading something that is not there.

**What the measured evidence does support is narrower and still worth something.** The integrity work
is measured: at the base commit the kit's script exits 1 with 6 passes and 12 failures; on this branch
it exits 0 with 18 passes, and the twelve failures were real — a conflicting duplicate row could hand a
target 72 nM or 4,200 nM, 42 TPM or 0 TPM, 16 or 0 tumour alternate reads, decided by the order the
rows happened to arrive in. A researcher's shortlist was being changed by row order. It is not any
more: conflicts are refused with both line numbers, and zero, unknown, withheld, conflicting and
negative are now five separate states rather than one.

So the defensible claim is: **Helios does not pick better targets than binding, but it makes the
evidence behind a binding-ordered shortlist correct, traceable and comparable — and it says plainly
what it does not know.** For a researcher about to spend a testing budget, that is a different kind of
help from a better score, and it is the kind this repository can actually demonstrate.

## What is missing, exactly

* **A compatible fresh holdout.** IMPROVE was used for development; Zhao is spent and must not be
  reused as fresh evidence. There is no third compatible cohort with individually measured
  per-candidate outcomes, assayed negatives and prediction-time features. Until one exists, no model
  can earn promotion, however well it fits.
* **Assayed negatives at scale.** Untested is never counted as negative, which is correct and which
  also limits what any of this can show.
* **A single commensurable binding quantity.** A pVACseq median IC50, an MHCflurry binding value and a
  presentation percentile are different quantities and are never substituted for one another; cases
  that mix them are shown the explanation and keep the evidence review with the model unavailable.
* **The 2-second aim.** Confirmation to a usable table at 1,000 targets is 2.95 s, measured, against a
  2 s aim. The reason is measured too: 2,254 ms of it is the worker, where CPython does the same work
  in ~950 ms, so Pyodide is about 2.4× slower. No validation was skipped and nothing was hidden behind
  a placeholder to make the number look better.
* **Anything from a researcher's own machine.** Every measurement here is from one Linux container,
  4 CPUs, 15 GB RAM. No real researcher data was used anywhere.

## Recommended next scientific experiment

Not another model. **The missing counterfactual.**

Every evaluation so far scores an ordering against outcomes that were collected for other reasons. The
one experiment that would actually settle whether Helios helps is a prospective, pre-registered study
in which a laboratory assays a **fixed budget of targets chosen by both methods at once** — the top
three by binding and the top three by the challenger, pooled and assayed blind, so that the union is
tested and neither method's misses are invisible. Twelve to twenty patients with four to six assayed
targets each would give a paired comparison with a usable interval. The infrastructure for it already
exists on this branch and is disabled pending exactly the permissions it should be pending on: the
coded manifest, the blinded outcome template, the lock, and the scoring that runs only where the
outcomes support the comparison.

Until that study exists, the right engineering investment is not a new score. It is the Pyodide gap in
§7 and the breadth of the integrity rules in §2 — the two places where the measurements say there is
real work left.
