# Does retrieving prior human cancer research help? — development result (rag-1)

**Research use only. Not a treatment recommendation.** Pre-registered in `plan-rag-1.md`; sources finalized in
`dev-set-and-index.md`. Development cohort: **TESLA** (Wells et al., *Cell* 2020, PMID 33038342), 6 patients,
licensed, local. The sealed IMPROVE 70 were **not** opened. Numbers below are from
`reveal-rag.json` (coded patient ids).

## The question

At a budget of **three** confirmatory T-cell assays per patient, does adding **retrieved prior recognition
observations** to a simple shared-input model help find **≥1 candidate the patient's own T cells recognize**
for more patients than (a) binding ranking and (b) the same model without retrieval?

## Methods (same 6 patients, same pools, budget 3, whole-patient hold-out)

| Method | ≥1-hit rate | n |
|---|---|---|
| `binding_baseline` (established, −nM) | **0.667** (4/6) | 6 |
| `shared_model` (model/2, LOPO) | **0.833** (5/6) | 6 |
| `shared_model_plus_retrieval` (RAG challenger) | **0.833** (5/6) | 6 |
| `retrieval_shuffled_control` | **0.833** (5/6) | 6 |
| random pick (expected) | 0.175 | 6 |

## What retrieval added: nothing measurable, by construction of the available corpus

- **Retrieval changed 0 of 6 picks** relative to `shared_model`. The challenger's picks are **identical** to
  the no-retrieval model's.
- **Paired contrast, challenger vs `shared_model`:** rate difference **0.0**, 95% CI **[0.0, 0.0]**; 0 patients
  gained a hit, 0 lost, 0 indeterminate; MCID (+10 pp) not met. No case where retrieval helped or hurt exists.
- **vs the shuffled control:** also 0.0 difference — there was no genuine-retrieval signal for the shuffle to
  break.
- **The model zeroed the retrieval weights.** The non-negative logistic assigned weight **0.0** to all three
  retrieved features (`ret_exact_pos`, `ret_kmer_pos`, `ret_allele_pos_rate`); the surviving weight sat on
  `binding_strength` (0.78) and `tumor_abundance` (0.61). Retrieved evidence carried no signal beyond the
  pretreatment inputs.

**Why — the load-bearing fact (tested):** TESLA neoepitopes are **private point mutations**: across the 6
patients there are **0 shared peptides**, so the index (608 observations, all from TESLA/PMID 33038342) yields
**0 cross-patient exact-peptide and 0 k-mer matches** under whole-patient hold-out. The only populated retrieved
signal is the coarse **same-allele prior-recognition rate** (5 of 13 alleles shared; rates 0.03–0.07), which is
non-informative here. A single-study, private-mutation corpus cannot exercise retrieval — this is a property of
the *available corpus*, not evidence that retrieval is useless in principle.

## The model vs binding (separate, incidental finding)

`shared_model` (= the challenger's ranking, since retrieval is inert) changed the pick set for **all 6**
patients relative to `binding_baseline` and lifted the hit rate **0.667 → 0.833** (+0.167 point estimate), but
the paired 95% CI **[−0.333, +0.667]** spans zero on 6 patients. This is the earlier development signal, not a
RAG effect, and is not a claim of benefit at this n.

## Director's answer

**At budget 3, retrieving prior human cancer research did not help on the development data we can legitimately
use — and the experiment shows exactly why.** On TESLA, the only license-clean, leakage-safe, in-hand
recognition cohort, neoepitopes are private: there are no cross-patient peptide matches to retrieve, the model
zeroes the retrieval weights, and the challenger's picks are identical to the no-retrieval model's (0/6 picks
changed; paired difference 0.0, CI [0,0]). The shuffled control confirms there was no genuine-retrieval signal
to break.

This is a result about the corpus, not a verdict on retrieval. A powered test needs a corpus with
**recurrent/shared** recognized epitopes across **many studies** — CEDAR (negatives included) and the Müller
harmonized set — which `dev-set-and-index.md` audits and specifies, and which this environment's network policy
currently blocks (`cedar.iedb.org`, `www.cell.com` not allowlisted). The engine already accepts such a corpus
as a drop-in index TSV; per-row source PMIDs enforce the sealed-test and held-study exclusions.

**Decision (Part 5):** retrieval did **not** improve the ranking, so it does **not** earn an external IMPROVE
test — the sealed outcomes stay sealed. Per the pre-registered rule, retrieval ships as a **display-only
evidence feature** (`retrieval_evidence_card`: the matched prior recognition observations with PMID citations,
excluding the candidate's own patient) and the **stronger ranking method is retained** (`shared_model`, which
beat binding ranking 0.833 vs 0.667 in development). No prompts in Git; paid compute remains on hold; the
CEDAR/Müller scale-up is a one-line network allowlist change away when the lab wants the powered test.
