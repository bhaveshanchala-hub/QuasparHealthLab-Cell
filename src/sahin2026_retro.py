"""One honest retrospective test of the vaccine question on the Sahin et al., Nature 2026 breast-cancer study.

The question a retrospective test would answer: using ONLY pretreatment inputs (what a lab could know before
vaccination), would QHL's recognition ranker have put a responding target in the top three per patient more
often than the standard binding-only ranker, scored against the study's HELD post-vaccination outcomes?

This module does the audit HONESTLY and does not fake it:

  1. It pre-registers the test BEFORE any outcome is joined (eligible pool, endpoint, mapping rule, budget,
     baseline, missing-data policy, retrieval exclusion, and the single locked scoring pass). `write_plan`
     commits that pre-registration to experiments/vaccine-case-1/sahin2026-retro-plan.json.
  2. It audits whether pretreatment inputs can be INDEPENDENTLY joined to the vaccinated targets, by running
     the real product path (vaccine_case.candidate_feature_rows) on the imported case. The published response
     / post-vaccination measurements / responder-only annotations are OUTCOME-side and must never leak into
     the prediction inputs.
  3. The Sahin 2026 study and its follow-ups are kept OUT of any retrieval/evidence index used to score it
     (a coded case already loads no evidence index; this module records the exclusion list explicitly).

Result on the data reachable here: the published "n=251 targets" table carries per-target OUTCOMES (the
response category) but none of the per-target PRETREATMENT prediction inputs QHL needs (predicted MHC binding
for the patient's HLA, tumour RNA abundance, binding stability, agretopicity, foreignness), and those cannot
be reconstructed without per-patient peptide/HLA/RNA that are not in the sheet and must not be fabricated. So
the retrospective comparison is INFEASIBLE from available inputs: the module names the exact missing columns,
drafts the smallest data request, and the app reports "ranking comparison unavailable" (the four-question
evidence matrix is still shown). Clinical benefit is a separate question this test never claims to answer.

CPU-only, stdlib + the vaccine_case product path. Run:
    python src/sahin2026_retro.py plan                       # print the pre-registration
    python src/sahin2026_retro.py write-plan                 # commit it under experiments/
    python src/sahin2026_retro.py audit --work-dir <wd> --case <case_id>
    python src/sahin2026_retro.py data-request               # smallest request for the prediction inputs
"""
import argparse
import json
import sys
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import vaccine_case as vc            # noqa: E402  (real product path)

PLAN_PATH = ROOT / "experiments" / "vaccine-case-1" / "sahin2026-retro-plan.json"

# The study under test and the follow-ups that must stay OUT of any retrieval/evidence index used to score it,
# so the ranker is never scored on literature that describes its own answers.
RETRIEVAL_EXCLUSIONS = OrderedDict([
    ("study", OrderedDict([("citation", "Sahin et al., Nature 2026"),
                           ("doi", "10.1038/s41586-025-10004-2")])),
    ("rule", "The scored study and any paper that reports its targets, responders or post-vaccination "
             "outcomes are excluded from the retrieval index for this test. A coded case already loads no "
             "evidence index (retrieval carries zero ranking weight); this list makes the exclusion explicit "
             "for any future index build."),
])

# The prediction-side inputs QHL needs per candidate (what a lab could know BEFORE vaccination). Mirrors
# vaccine_case.PRETREATMENT_INPUTS / vaccine_benchmark.SHARED_FEATURES — the real model's documented features.
PREDICTION_INPUTS = OrderedDict([
    ("predicted_binding_nm_or_rank", "predicted MHC binding of the target peptide to the PATIENT'S HLA "
                                     "(affinity in nM or %rank) — REQUIRED; the comparison is withheld if any "
                                     "eligible candidate lacks it"),
    ("tumor_expression", "pretreatment tumour RNA abundance of the source gene in this patient's tumour"),
    ("binding_stability", "predicted pMHC complex stability"),
    ("frac_hydrophobic", "fraction of hydrophobic residues of the peptide"),
    ("agretopicity", "mutant-vs-wildtype binding ratio"),
    ("foreignness", "foreignness / dissimilarity-to-self score"),
])

# OUTCOME-side fields: present in the published table, used ONLY to score, never as a prediction input.
OUTCOME_FIELDS = OrderedDict([
    ("response_category", "the authors' ex vivo category per target: newly detected / amplified / no "
                          "response (a responding target = newly detected OR amplified)."),
])


def pre_registration():
    """The pre-registered test, fixed BEFORE any outcome is joined to any prediction."""
    return OrderedDict([
        ("format", "qhl-vaccine-retro-plan/1"),
        ("title", "Retrospective recognition-ranking test on Sahin et al., Nature 2026 (breast-cancer "
                  "vaccine), among vaccinated targets"),
        ("registered_before_any_outcome_join", True),
        ("study", RETRIEVAL_EXCLUSIONS["study"]),
        ("eligible_pool", "Ex vivo vaccinated targets with an author-assigned response category, grouped by "
                          "patient. post-IVS targets are excluded (a separate assay). A candidate missing any "
                          "required prediction input is INELIGIBLE and the patient's comparison is withheld "
                          "rather than imputed."),
        ("endpoint", OrderedDict([
            ("name", "responding vaccinated target in the top three"),
            ("definition", "a target whose ex vivo category is newly detected OR amplified (no response = "
                           "non-responder). This is the vaccine-induced endpoint, NOT clinical benefit."),
        ])),
        ("prediction_side", OrderedDict([
            ("methods", ["QHL recognition ranker (qhl-vaccine-benchmark-model/2, trained on the TESLA "
                         "development cohort, frozen)", "binding-only baseline (standard %rank/affinity)"]),
            ("inputs_allowed", list(PREDICTION_INPUTS)),
            ("inputs_forbidden", "any post-vaccination measurement, response category, or responder-only "
                                 "annotation (these are outcome-side)."),
        ])),
        ("mapping_rule", "candidate id in the prediction inputs == vaccinated target id in the outcome table, "
                         "within the same patient and specimen (patient/specimen provenance enforced before "
                         "the join; a candidate-id match alone is insufficient)."),
        ("budget", vc.BUDGET),
        ("baseline", "binding-only ranker at the same budget, same eligible pool, same patients."),
        ("missing_data_policy", "No imputation. If any eligible candidate for a patient lacks the required "
                                "binding input, that patient's numerical comparison is withheld and reported "
                                "as unavailable; the four-question evidence is still shown."),
        ("retrieval_exclusion", RETRIEVAL_EXCLUSIONS["rule"]),
        ("scoring", OrderedDict([
            ("passes", 1),
            ("locked", "both methods' top-three picks per patient are locked (content-hash) BEFORE outcomes "
                       "are read; outcomes are then read ONCE and scored once."),
            ("metrics", ["patients with >=1 responding target in the top three (per method)",
                         "disagreements: patients where the methods' top-three differ",
                         "paired-difference uncertainty across patients (sign test / bootstrap over patients)"]),
        ])),
        ("label", "Retrospective test AMONG VACCINATED TARGETS. It measures ranking of recognition among "
                  "targets that were already selected for the vaccine; it is not a prospective trial and not "
                  "a test of which patients benefit."),
        ("clinical_benefit", "OUT OF SCOPE and UNANSWERED: this test says nothing about patient survival or "
                             "clinical benefit."),
        ("outcome_fields", OUTCOME_FIELDS),
    ])


def write_plan(path=PLAN_PATH):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(pre_registration(), indent=1))
    return path


def audit_join_feasibility(case):
    """Run the REAL product path on an imported case and report whether the retrospective join is feasible.

    Feasible only when every eligible candidate carries the required prediction inputs (so both rankers can
    score) AND the outcome side (response categories) is present to score against. Otherwise INFEASIBLE, with
    the exact missing prediction-input columns named."""
    matrix = case.evidence_matrix()
    # Use the SAME provenance-enforced patient/specimen feature join the case page uses, so separately
    # uploaded pretreatment features are joined the same way and a wrong-patient / wrong-specimen feature
    # upload is rejected here exactly as it is on the page (a candidate-id match alone is never enough).
    candidates, provenance_rejected = case.candidates_with_pretreatment_checked()
    rows, missing_binding = vc.candidate_feature_rows(candidates, case.meta.get("patient"))

    # which prediction inputs are present on at least one / all eligible candidates
    present_any = OrderedDict((k, False) for k in PREDICTION_INPUTS)
    key_map = {"predicted_binding_nm_or_rank": ("net_affinity", "net_affinity_rank"),
               "tumor_expression": ("tumor_abundance",), "binding_stability": ("binding_stability",),
               "frac_hydrophobic": ("frac_hydrophobic",), "agretopicity": ("agretopicity",),
               "foreignness": ("foreignness",)}
    for r in rows:
        for logical, cols in key_map.items():
            if any(r.get(c) is not None for c in cols):
                present_any[logical] = True
    missing_cols = [k for k, v in present_any.items() if not v]

    # outcome side: do the candidates carry an author response category (newly detected / amplified / no resp)?
    n_responding = sum(1 for row in matrix["candidates"]
                       if row["induced_after"].get("subtype") in ("newly_detected", "amplified"))
    n_outcome = sum(1 for row in matrix["candidates"]
                    if row["induced_after"].get("subtype") in ("newly_detected", "amplified", "no_response"))

    feasible = (not missing_binding) and (not missing_cols) and n_outcome > 0
    verdict = OrderedDict([
        ("case_id", case.meta.get("case_id")),
        ("patient", case.meta.get("patient")),
        ("n_candidates", len(candidates)),
        ("outcome_side", OrderedDict([
            ("response_categories_present", n_outcome > 0),
            ("n_targets_with_category", n_outcome),
            ("n_responding_targets", n_responding),
        ])),
        ("prediction_side", OrderedDict([
            ("required_inputs_present", OrderedDict(present_any)),
            ("candidates_missing_required_binding", len(missing_binding)),
            ("missing_prediction_input_columns", missing_cols),
            ("feature_records_rejected_on_provenance", provenance_rejected),
        ])),
        ("feasible", feasible),
    ])
    if feasible:
        verdict["next"] = ("Inputs support a fair comparison: lock both methods' top-three picks per patient, "
                           "then read outcomes once and score (coverage@3, disagreements, paired-difference "
                           "uncertainty).")
    else:
        verdict["on_screen"] = "ranking comparison unavailable"
        verdict["reason"] = ("The published table provides per-target OUTCOMES (response category) but not the "
                             "per-target PRETREATMENT prediction inputs QHL and the binding baseline need; "
                             "those cannot be reconstructed without per-patient peptide/HLA/RNA that are not "
                             "in the sheet and must not be fabricated.")
        verdict["data_request"] = retro_data_request()
    return verdict


def retro_data_request():
    lines = ["ranking comparison unavailable — a fair retrospective test needs the PRETREATMENT prediction "
             "inputs for each vaccinated target, independent of the outcome. Smallest data request:",
             "  Per vaccinated target (joined by patient id + target id to the published 'n=251 targets' "
             "outcome rows), the pretreatment values:"]
    for k, desc in PREDICTION_INPUTS.items():
        lines.append(f"    - {k}: {desc}")
    lines += [
        "  OR the raw inputs to compute them locally: the target peptide sequence, the patient's HLA "
        "genotype, and the pretreatment tumour RNA abundance of the source gene.",
        "  The response category stays OUTCOME-side (newly detected / amplified / no response) and is read "
        "only to score, never as a prediction input.",
        "Place prediction inputs under .data-cache/ (git-ignored). Until then the app shows the verified "
        "four-question evidence and reports 'ranking comparison unavailable'."]
    return "\n".join(lines)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    sub.add_parser("plan")
    sub.add_parser("write-plan")
    au = sub.add_parser("audit")
    au.add_argument("--work-dir", dest="work_dir", required=True)
    au.add_argument("--case", dest="case", required=True)
    sub.add_parser("data-request")
    args = p.parse_args(argv)
    if args.command == "plan":
        print(json.dumps(pre_registration(), indent=1))
        return 0
    if args.command == "write-plan":
        print(f"wrote {write_plan()}")
        return 0
    if args.command == "audit":
        store = vc.VaccineCaseStore(Path(args.work_dir) / "vaccine-cases")
        case = store.open(args.case)
        print(json.dumps(audit_join_feasibility(case), indent=1, default=str))
        return 0
    if args.command == "data-request":
        print(retro_data_request())
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
