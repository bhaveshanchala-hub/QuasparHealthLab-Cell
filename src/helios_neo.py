"""helios_neo: the in-app explanation for a neoantigen shortlist (research view).

This powers the workspace "Neoantigen shortlist" section. For one coded patient with an EXISTING list of
candidate neoantigens and a three-test budget, it explains, per candidate:
  - which inputs came from THIS tumor (the source gene's expression, the patient's HLA) vs peptide-intrinsic
    features that do not depend on the patient;
  - which evidence came from OTHER patients (the development-cohort weights, and each feature's contribution);
  - why each candidate was or was not shortlisted (rank, redundancy with an earlier pick, thin evidence);
  - what was missing (features with no value);
  - what the assay later confirmed (recognized / not recognized / untested = unknown);
  - the candidate's SOURCE GENE, kept explicitly distinct from any gene measured to CHANGE (the drug-response
    workflow's endpoint) — a neoantigen's source gene is where the peptide comes from, not a readout.

It is self-contained: the cross-patient weights are the development fit frozen in
experiments/vaccine-benchmark-1/evidence-weights.json (mean across the leave-one-patient-out folds), embedded
here so the view needs no licensed TESLA data at runtime. Any cancer type is accepted; the view always reports
the actual population the evidence covers, so a result on an out-of-coverage cancer type is labelled as such.

Research use only. Nothing here is a treatment recommendation.
"""
import json
import math
from collections import OrderedDict

import sys as _sys
from pathlib import Path
_sys.path.insert(0, str(Path(__file__).resolve().parent))
import vaccine_benchmark as vb  # orientation, redundancy, shortlist + ranked picking (one source of truth)

# Development-fitted evidence weights (mean over the 6 leave-one-patient-out folds; non-negative on
# sign-oriented features). Signal loaded on binding + tumor abundance + binding stability; hydrophobicity,
# agretopicity and foreignness fit to zero in the development cohort. Provenance:
#   experiments/vaccine-benchmark-1/evidence-weights.json  (TESLA, 6 patients, existing-recognition endpoint)
DEV_WEIGHTS = OrderedDict([
    ("net_affinity", 0.632), ("measured_affinity", 0.363), ("tumor_abundance", 0.467),
    ("binding_stability", 0.222), ("frac_hydrophobic", 0.0), ("agretopicity", 0.0), ("foreignness", 0.0),
])
# Which oriented features are patient/tumor-specific (depend on THIS tumor) vs peptide-intrinsic.
TUMOR_SPECIFIC = {"tumor_abundance"}            # expression of the source gene in this tumor
PATIENT_SPECIFIC_INPUT = "hla_allele"           # the patient's own HLA the peptide is restricted to
PEPTIDE_INTRINSIC = {"net_affinity", "measured_affinity", "binding_stability", "frac_hydrophobic",
                     "agretopicity", "foreignness"}

COVERAGE = OrderedDict([
    ("development_patients", 6),
    ("development_cancer_types", ["melanoma", "non-small-cell lung cancer"]),
    ("endpoint", "existing T-cell recognition (pre-existing reactivity by pMHC multimer), NOT vaccine-induced"),
    ("note", "The cross-patient weights were learned from 6 TESLA development patients (3 melanoma, 3 NSCLC). "
             "Any cancer type can be loaded, but a candidate from a cancer type outside that development "
             "coverage is extrapolation and is labelled as such — the evidence does not yet cover it."),
])

PICKS = vb.PICKS
FLOOR = vb.BINDER_FLOOR_NM


def _num(x):
    try:
        return None if x is None or str(x).strip() == "" else float(x)
    except (TypeError, ValueError):
        return None


def _to_vb_cand(c):
    """Map a neo-case candidate (display schema) to the vaccine_benchmark feature schema (for scoring reuse)."""
    return OrderedDict([
        ("patient", c.get("case_id", "case")), ("candidate", c["candidate_id"]),
        ("mhc_allele", c.get("hla_allele", "")), ("peptide", (c.get("peptide") or "").upper()),
        ("pep_len", _num(c.get("pep_len")) or (len(c.get("peptide") or "") or None)),
        ("net_affinity", _num(c.get("net_affinity"))), ("measured_affinity", _num(c.get("measured_affinity"))),
        ("tumor_abundance", _num(c.get("tumor_abundance"))), ("binding_stability", _num(c.get("binding_stability"))),
        ("frac_hydrophobic", _num(c.get("frac_hydrophobic"))), ("agretopicity", _num(c.get("agretopicity"))),
        ("foreignness", _num(c.get("foreignness"))), ("number_predicting", _num(c.get("number_predicting"))),
        ("recognized", c.get("assay_outcome") == "recognized"),
        ("tested", c.get("assay_outcome") in ("recognized", "not_recognized")),
    ])


def _standardize(values):
    """nan-aware mean/sd over a list (None = missing)."""
    xs = [v for v in values if v is not None]
    if not xs:
        return 0.0, 1.0
    mu = sum(xs) / len(xs)
    var = sum((v - mu) ** 2 for v in xs) / len(xs)
    sd = math.sqrt(var) if var > 1e-12 else 1.0
    return mu, sd


def explain(case):
    """Return the full per-candidate explanation object for one coded neoantigen case."""
    case_id = case.get("case_id", "case")
    cands = case.get("candidates", [])
    vbc = [_to_vb_cand(c) for c in cands]
    # oriented features per candidate (higher := more immunogenic in the published direction)
    oriented = [vb._oriented(v) for v in vbc]
    feats = list(vb.EVIDENCE_FEATURES)
    # standardize each oriented feature across THIS patient's candidates (contributions are relative to the
    # other candidates for this patient — stated plainly in the UI)
    stats = [_standardize([row[j] for row in oriented]) for j in range(len(feats))]

    def contribs(row):
        out = OrderedDict()
        total = 0.0
        for j, f in enumerate(feats):
            mu, sd = stats[j]
            z = 0.0 if row[j] is None else (row[j] - mu) / sd
            w = DEV_WEIGHTS[f]
            c = w * z
            out[f] = round(c, 4)
            total += c
        return out, round(total, 4)

    ev_score = {}
    per = []
    for c, v, row in zip(cands, vbc, oriented):
        cc, total = contribs(row)
        ev_score[v["candidate"]] = total
    # picks: binding (affinity asc), evidence (score desc), shortlist (uncertainty-shrunk + redundancy greedy)
    bind_p = {v["candidate"]: (-v["net_affinity"] if v["net_affinity"] is not None else -1e18) for v in vbc}
    npred = [v["number_predicting"] for v in vbc if v["number_predicting"] is not None]
    k_med = (sorted(npred)[len(npred) // 2] if npred else 1.0)
    shrunk = vb._shrink(ev_score, vbc, k_med)
    bind_pick, bind_abst = vb.ranked_pick(vbc, bind_p, budget=PICKS, floor=FLOOR, lower_is_better=False)
    ev_pick, ev_abst = vb.ranked_pick(vbc, ev_score, budget=PICKS, floor=FLOOR, lower_is_better=False)
    sl_pick, sl_abst = vb.shortlist_pick(vbc, shrunk, budget=PICKS, floor=FLOOR)
    bind_ids = [m["candidate"] for m in bind_pick]
    ev_ids = [m["candidate"] for m in ev_pick]
    sl_ids = [m["candidate"] for m in sl_pick]

    # per-candidate explanation
    by_id = {v["candidate"]: v for v in vbc}
    for c, v, row in zip(cands, vbc, oriented):
        cid = v["candidate"]
        cc, total = contribs(row)
        missing = [feats[j] for j in range(len(feats)) if row[j] is None]
        confident = v["net_affinity"] is not None and v["net_affinity"] <= FLOOR
        # shortlist reasoning
        reason = _shortlist_reason(cid, v, sl_ids, by_id, shrunk, k_med, confident)
        tumor_inputs = OrderedDict([
            ("source_gene_expression_tumor_abundance", v["tumor_abundance"]),
            ("patient_hla_allele", v["mhc_allele"]),
        ])
        peptide_inputs = OrderedDict([
            ("predicted_binding_affinity_nM", v["net_affinity"]),
            ("measured_binding_affinity_nM", v["measured_affinity"]),
            ("binding_stability", v["binding_stability"]),
            ("frac_hydrophobic", v["frac_hydrophobic"]),
            ("agretopicity", v["agretopicity"]),
            ("foreignness", v["foreignness"]),
        ])
        per.append(OrderedDict([
            ("candidate_id", cid),
            ("source_gene", c.get("source_gene", "")),
            ("peptide", v["peptide"]),
            ("hla_allele", v["mhc_allele"]),
            ("from_this_tumor", tumor_inputs),
            ("peptide_intrinsic", peptide_inputs),
            ("cross_patient_evidence", OrderedDict([
                ("feature_contributions", cc),
                ("evidence_score_relative_to_this_patient", total),
                ("weights_source", "development cohort (N=6, melanoma/NSCLC), existing-recognition endpoint")])),
            ("confident_binder", confident),
            ("picked_by", OrderedDict([("binding_baseline", cid in bind_ids),
                                       ("evidence_model", cid in ev_ids),
                                       ("shortlist", cid in sl_ids)])),
            ("shortlisted", cid in sl_ids),
            ("shortlist_reason", reason),
            ("missing_inputs", missing),
            ("assay_outcome", c.get("assay_outcome", "untested")),
            ("source_gene_vs_measured_change",
             "SOURCE GENE: where this neoantigen peptide comes from. It is NOT a gene measured to change in "
             "expression (that is the separate drug-response workflow). Do not read tumor_abundance as a "
             "response; it is the source gene's baseline expression, an input."),
        ]))

    # confirmed summary if any assay outcomes are present
    tested_any = any(c.get("assay_outcome") in ("recognized", "not_recognized") for c in cands)
    confirmed = None
    if tested_any:
        def hits(ids):
            got = sum(1 for i in ids if by_id[i]["recognized"])
            unk = sum(1 for i in ids if not by_id[i]["tested"])
            return OrderedDict([("picks", ids), ("recognized", got), ("unknown_picks", unk),
                                ("got_at_least_one", got > 0)])
        confirmed = OrderedDict([
            ("binding_baseline", hits(bind_ids)), ("evidence_model", hits(ev_ids)),
            ("shortlist", hits(sl_ids))])

    return OrderedDict([
        ("format", "qhl-helios-neo-explain/1"),
        ("case_id", case_id),
        ("cancer_type", case.get("cancer_type", "")),
        ("sample_source", case.get("sample_source", "")),
        ("endpoint", "existing T-cell recognition (per the development benchmark)"),
        ("budget", PICKS),
        ("picks", OrderedDict([("binding_baseline", bind_ids), ("evidence_model", ev_ids), ("shortlist", sl_ids),
                               ("abstained", OrderedDict([("binding_baseline", bind_abst),
                                                          ("evidence_model", ev_abst), ("shortlist", sl_abst)]))])),
        ("candidates", per),
        ("confirmed_by_assay", confirmed),
        ("population_coverage", _coverage_for(case)),
        ("note", "Methods learned from other patients' recognition outcomes; which candidate wins can change "
                 "with the patient. On the 6 development patients the shortlist did not beat ranking by "
                 "predicted binding — see experiments/vaccine-benchmark-1/report.md."),
    ])


def _shortlist_reason(cid, v, sl_ids, by_id, shrunk, k_med, confident):
    if not confident:
        return "not a confident binder (predicted affinity above the 500 nM floor) — not picked."
    if cid in sl_ids:
        rank = sl_ids.index(cid) + 1
        thin = _thin(v, k_med)
        base = f"shortlisted (#{rank}): a confident binder with strong cross-patient evidence."
        return base + (" Evidence is thin, so it was shrunk toward the pool before ranking." if thin else "")
    # deferred: redundant with an earlier pick?
    for pid in sl_ids:
        if vb._redundant(v, by_id[pid]):
            why = "shares the HLA allele" if v["mhc_allele"] == by_id[pid]["mhc_allele"] else "overlaps the peptide of"
            return f"deferred: {why} an already-picked candidate ({pid}) — a redundant bet; the budget went to a distinct candidate."
    if _thin(v, k_med):
        return "deferred: thin supporting evidence (few predictors agree or a feature is missing), shrunk toward the pool."
    return "not in the top three by evidence after redundancy and uncertainty adjustment."


def _thin(v, k_med):
    npred = v["number_predicting"] or 0.0
    comp = sum(1 for x in vb._oriented(v) if x is not None) / len(vb.EVIDENCE_FEATURES)
    return (npred < k_med) or (comp < 1.0)


def _coverage_for(case):
    ct = (case.get("cancer_type") or "").lower()
    in_cov = any(k.split()[0] in ct or ct in k for k in
                 ["melanoma", "non-small-cell lung cancer", "nsclc", "lung"])
    out = OrderedDict(COVERAGE)
    out["this_case_cancer_type"] = case.get("cancer_type", "")
    out["within_development_coverage"] = bool(in_cov)
    if not in_cov:
        out["caution"] = ("This cancer type is outside the development coverage (melanoma / NSCLC). The ranking "
                          "is an extrapolation; treat the picks as hypotheses, not a validated recommendation.")
    return out


# ---------------------------------------------------------------- synthetic coded case (clearly synthetic)

def synthetic_case():
    """A clearly-synthetic coded neoantigen case to demonstrate the view. No real patient, peptide or outcome:
    every value is invented. It exercises redundancy (two candidates share an HLA / overlap a peptide), an
    uncertainty case (thin predictors + a missing feature), a non-binder (abstention path), and a mix of
    recognized / not-recognized / untested assay outcomes so the 'what the assay confirmed' column is shown."""
    C = lambda **k: OrderedDict(k)
    cands = [
        C(candidate_id="NEOX-01", source_gene="CTNNB1", hla_allele="A*02:01", peptide="SLDDYQHKV",
          pep_len=9, net_affinity=42.0, measured_affinity=55.0, tumor_abundance=120.0, binding_stability=0.81,
          frac_hydrophobic=0.44, agretopicity=0.03, foreignness=0.6, number_predicting=11,
          assay_outcome="recognized"),
        C(candidate_id="NEOX-02", source_gene="TP53", hla_allele="A*02:01", peptide="SLDDYQHKVL",
          pep_len=10, net_affinity=70.0, measured_affinity=88.0, tumor_abundance=40.0, binding_stability=0.62,
          frac_hydrophobic=0.4, agretopicity=0.2, foreignness=0.2, number_predicting=9,
          assay_outcome="not_recognized"),   # overlaps NEOX-01 peptide + same allele -> redundant bet
        C(candidate_id="NEOX-03", source_gene="KRAS", hla_allele="A*11:01", peptide="VVVGAVGVGK",
          pep_len=10, net_affinity=61.0, measured_affinity=None, tumor_abundance=200.0, binding_stability=0.74,
          frac_hydrophobic=0.5, agretopicity=0.05, foreignness=0.9, number_predicting=12,
          assay_outcome="recognized"),
        C(candidate_id="NEOX-04", source_gene="RNF43", hla_allele="B*07:02", peptide="APRTLVLLL",
          pep_len=9, net_affinity=130.0, measured_affinity=150.0, tumor_abundance=22.0, binding_stability=0.5,
          frac_hydrophobic=0.55, agretopicity=0.6, foreignness=0.1, number_predicting=3,
          assay_outcome="not_recognized"),  # thin evidence
        C(candidate_id="NEOX-05", source_gene="SMAD4", hla_allele="A*24:02", peptide="VYLKTNVFL",
          pep_len=9, net_affinity=95.0, measured_affinity=110.0, tumor_abundance=70.0, binding_stability=0.66,
          frac_hydrophobic=0.47, agretopicity=0.12, foreignness=0.4, number_predicting=8,
          assay_outcome="untested"),
        C(candidate_id="NEOX-06", source_gene="PIK3CA", hla_allele="A*02:01", peptide="FMDEALHAV",
          pep_len=9, net_affinity=210.0, measured_affinity=240.0, tumor_abundance=35.0, binding_stability=0.41,
          frac_hydrophobic=0.38, agretopicity=0.3, foreignness=0.25, number_predicting=6,
          assay_outcome="untested"),
        C(candidate_id="NEOX-07", source_gene="ARID1A", hla_allele="B*07:02", peptide="SPRLLLLLL",
          pep_len=9, net_affinity=320.0, measured_affinity=None, tumor_abundance=18.0, binding_stability=0.33,
          frac_hydrophobic=0.6, agretopicity=0.5, foreignness=0.15, number_predicting=4,
          assay_outcome="not_recognized"),
        C(candidate_id="NEOX-08", source_gene="EGFR", hla_allele="A*11:01", peptide="ATSRTLVLK",
          pep_len=9, net_affinity=140.0, measured_affinity=170.0, tumor_abundance=90.0, binding_stability=0.58,
          frac_hydrophobic=0.42, agretopicity=0.18, foreignness=0.35, number_predicting=7,
          assay_outcome="untested"),
        C(candidate_id="NEOX-09", source_gene="BRAF", hla_allele="A*24:02", peptide="EYLNKVHEL",
          pep_len=9, net_affinity=260.0, measured_affinity=300.0, tumor_abundance=50.0, binding_stability=0.46,
          frac_hydrophobic=0.4, agretopicity=0.22, foreignness=0.3, number_predicting=5,
          assay_outcome="untested"),
        C(candidate_id="NEOX-10", source_gene="GNAS", hla_allele="C*07:02", peptide="RRFSEKLLL",
          pep_len=9, net_affinity=780.0, measured_affinity=None, tumor_abundance=12.0, binding_stability=0.2,
          frac_hydrophobic=0.5, agretopicity=0.8, foreignness=0.05, number_predicting=2,
          assay_outcome="untested"),   # above the 500 nM floor -> not a confident binder
    ]
    return OrderedDict([
        ("case_id", "NEO-SYN-7"),
        ("cancer_type", "colorectal (synthetic)"),
        ("sample_source", "resected primary tumor (synthetic)"),
        ("synthetic", True),
        ("candidates", cands),
    ])


def demo_payload():
    case = synthetic_case()
    return OrderedDict([("synthetic", True), ("case", case), ("explain", explain(case)),
                        ("coverage", COVERAGE)])


def parse_case_json(text):
    """Parse a user-pasted coded case (same schema as synthetic_case). Returns (case, errors). Coded data stays
    client-side / in-request; nothing is persisted server-side by this view."""
    errors = []
    try:
        data = json.loads(text)
    except json.JSONDecodeError as e:
        return None, [f"not valid JSON: {e}"]
    if not isinstance(data, dict) or not isinstance(data.get("candidates"), list):
        return None, ["expected an object with a 'candidates' list"]
    if not data["candidates"]:
        errors.append("no candidates provided")
    for i, c in enumerate(data["candidates"]):
        if not c.get("candidate_id"):
            errors.append(f"candidate {i}: missing candidate_id")
    return data, errors
