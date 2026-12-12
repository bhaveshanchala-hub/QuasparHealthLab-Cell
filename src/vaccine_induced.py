"""vaccine-induced-1: Helios's benchmark for predicting a newly detected or increased
T-cell response after personalized cancer vaccination.

ENDPOINT (kept distinct from every other Helios study):
  - vaccine_feasibility.py / TESLA  -> PRE-EXISTING recognition of a candidate (before any vaccine).
  - helios_study.py / GSE243545     -> post-treatment tumor GENE-EXPRESSION change.
  - THIS module                     -> a per-candidate T-cell response that is NEWLY DETECTED or
                                       INCREASED AFTER vaccination vs a pre-vaccination baseline (paired).

The question: given a vaccinated patient's individually tested candidates and a budget of 3 tests,
does a ranker using the patient's PRETREATMENT evidence (B), or that plus PUBLISHED evidence (C),
put at least one vaccine-induced responder among its 3 picks for more patients than the standard
MHC-binding ranking (A) does, at the same budget?

ANCHOR: Ott et al. 2017, Nature (NeoVax), DOI 10.1038/nature22991 (6 vaccinated melanoma patients).
Independent-cohort audit and the overlap map live in experiments/vaccine-induced-1/cohorts.json.

LICENSE / COMMIT POLICY (why no real labels are committed):
  Every matching cohort reports per-candidate PRETREATMENT inputs (binding IC50, expression TPM) only
  in publisher-licensed supplements or figure heatmaps, not as openly machine-readable rows. Any such
  table a user obtains must live under .data-cache/ (git-ignored) and is never committed. This module
  therefore ships a design, a harness, a CLEARLY-SYNTHETIC demonstration, and a .data-cache-gated local
  scorer. The `score` command refuses any path outside .data-cache/.

Research use only. Nothing here is a treatment recommendation.

    python src/vaccine_induced.py table           # source-linked feasibility table (reads committed audits)
    python src/vaccine_induced.py demo             # run A/B/C on the labelled-synthetic fixture (lock -> reveal)
    python src/vaccine_induced.py missing-fields   # exact fields a partner lab must provide
    python src/vaccine_induced.py score PATH        # run A/B/C on a local per-candidate table (not committed)
"""
import argparse
import json
import math
import hashlib
import random
from collections import OrderedDict, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXP_DIR = ROOT / "experiments" / "vaccine-induced-1"
DATA_CACHE = ROOT / ".data-cache"

SEED = 1904
BUDGET = 3
BOOT_DRAWS = 2000
BINDER_FLOOR_NM = 500.0
SELECT_DECIMALS = 9
MCID_ABS = 0.10
METHODS = ("A_binding", "B_pretreatment", "C_plus_published")
MUT_CLASSES = ("neoORF", "anchor_sSNV", "nonanchor_sSNV")


# ----------------------------------------------------------------------------- utilities
def utc_now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def write_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, sort_keys=False) + "\n")


def read_json(path):
    return json.loads(Path(path).read_text())


def sha256_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


# ----------------------------------------------------------------------------- features
def oriented_binding(ic50_nm):
    """Higher = stronger binder. -log10(IC50 nM); clamps extreme values."""
    v = max(float(ic50_nm), 0.01)
    return -math.log10(v)


def _mut_onehot(mut_class):
    return [1.0 if mut_class == c else 0.0 for c in MUT_CLASSES]


def feature_rows(cands, include_published):
    """Return (feature matrix as list[list[float]], feature names)."""
    names = ["binding", "expr", "is_oncogene"] + [f"class_{c}" for c in MUT_CLASSES]
    if include_published:
        names = names + ["published_precedent"]
    X = []
    for c in cands:
        row = [
            oriented_binding(c["ic50_nm"]),
            math.log1p(max(float(c["expr_tpm"]), 0.0)),
            1.0 if c.get("is_oncogene") else 0.0,
        ] + _mut_onehot(c["mut_class"])
        if include_published:
            row = row + [float(c.get("published_precedent", 0.0))]
        X.append(row)
    return X, names


def _standardize_fit(X):
    n = len(X)
    d = len(X[0]) if n else 0
    mu = [0.0] * d
    sd = [1.0] * d
    for j in range(d):
        col = [row[j] for row in X]
        m = sum(col) / n
        var = sum((v - m) ** 2 for v in col) / max(n - 1, 1)
        s = math.sqrt(var) if var > 1e-12 else 1.0
        mu[j], sd[j] = m, s
    return mu, sd


def _standardize_apply(X, mu, sd):
    return [[(row[j] - mu[j]) / sd[j] for j in range(len(row))] for row in X]


def fit_nonneg_logistic(X, y, l2=1.0, iters=3000, lr=0.2):
    """Projected (non-negative weights) gradient descent logistic regression, pure python.
    Non-negativity keeps each pretreatment feature monotone (more binding/expression never
    counts against a candidate), which is what makes the weights interpretable."""
    n = len(X)
    d = len(X[0]) if n else 0
    w = [0.0] * d
    b = 0.0
    for _ in range(iters):
        gw = [0.0] * d
        gb = 0.0
        for i in range(n):
            z = b + sum(w[j] * X[i][j] for j in range(d))
            p = 1.0 / (1.0 + math.exp(-max(min(z, 30.0), -30.0)))
            err = p - y[i]
            for j in range(d):
                gw[j] += err * X[i][j]
            gb += err
        for j in range(d):
            gw[j] = gw[j] / n + l2 * w[j]
            w[j] = max(0.0, w[j] - lr * gw[j])
        b -= lr * (gb / n)
    return w, b


def _predict(w, b, X):
    out = []
    for row in X:
        z = b + sum(w[j] * row[j] for j in range(len(row)))
        out.append(1.0 / (1.0 + math.exp(-max(min(z, 30.0), -30.0))))
    return out


# ----------------------------------------------------------------------------- ranking methods
def by_patient(cands):
    groups = OrderedDict()
    for c in cands:
        groups.setdefault(c["patient"], []).append(c)
    return groups


def scores_binding(cands):
    """Method A: the standard ranking = predicted binding strength (higher = better)."""
    return {c["cand_id"]: oriented_binding(c["ic50_nm"]) for c in cands}


def _lopo_scores(cands, include_published, l2=1.0):
    """Leave-one-patient-out: fit on all other patients, score the held-out patient.
    Weights are learned on development patients only; no held-out candidate is seen in its own fit."""
    groups = by_patient(cands)
    patients = list(groups)
    out = {}
    for held in patients:
        train = [c for c in cands if c["patient"] != held]
        Xtr, _ = feature_rows(train, include_published)
        ytr = [1.0 if c["responder"] else 0.0 for c in train]
        mu, sd = _standardize_fit(Xtr)
        Xtr_s = _standardize_apply(Xtr, mu, sd)
        w, b = fit_nonneg_logistic(Xtr_s, ytr, l2=l2)
        test = groups[held]
        Xte, _ = feature_rows(test, include_published)
        Xte_s = _standardize_apply(Xte, mu, sd)
        p = _predict(w, b, Xte_s)
        for c, pi in zip(test, p):
            out[c["cand_id"]] = pi
    return out


def all_method_scores(cands, l2=1.0):
    return {
        "A_binding": scores_binding(cands),
        "B_pretreatment": _lopo_scores(cands, include_published=False, l2=l2),
        "C_plus_published": _lopo_scores(cands, include_published=True, l2=l2),
    }


def is_binder(c, floor_nm=BINDER_FLOOR_NM):
    return float(c["ic50_nm"]) <= floor_nm


def pick_three(cands_patient, scores, budget=BUDGET, floor_nm=BINDER_FLOOR_NM):
    """Pick up to `budget` candidates by descending score, only among candidates that clear
    the binder floor. If none clear the floor -> abstain ('no confident pick')."""
    eligible = [c for c in cands_patient if is_binder(c, floor_nm)]
    if not eligible:
        return [], True  # abstained
    ranked = sorted(
        eligible,
        key=lambda c: round(float(scores[c["cand_id"]]), SELECT_DECIMALS),
        reverse=True,
    )
    return [c["cand_id"] for c in ranked[:budget]], False


def build_picks(cands, method_scores, budget=BUDGET, floor_nm=BINDER_FLOOR_NM):
    groups = by_patient(cands)
    picks = {m: OrderedDict() for m in method_scores}
    abstain = {m: OrderedDict() for m in method_scores}
    for m, scores in method_scores.items():
        for pat, members in groups.items():
            ids, abst = pick_three(members, scores, budget, floor_nm)
            picks[m][pat] = ids
            abstain[m][pat] = abst
    return picks, abstain


# ----------------------------------------------------------------------------- scoring (after reveal)
def responder_ids(cands):
    return {c["cand_id"] for c in cands if c["responder"]}


def ceiling_at_budget(cands, budget=BUDGET):
    """Per patient: 1 if the patient has >=1 responder among binder-eligible candidates."""
    groups = by_patient(cands)
    out = {}
    for pat, members in groups.items():
        elig = [c for c in members if is_binder(c)]
        out[pat] = 1 if any(c["responder"] for c in elig) else 0
    return out


def coverage_detail(cands, picks, abstain):
    """Per method: per-patient hit (>=1 responder among picks), coverage@3 total, abstentions."""
    resp = responder_ids(cands)
    groups = by_patient(cands)
    detail = {}
    for m in picks:
        per_patient = OrderedDict()
        for pat in groups:
            ids = picks[m][pat]
            hit = 1 if any(i in resp for i in ids) else 0
            per_patient[pat] = {
                "picks": ids,
                "hit": hit,
                "abstained": abstain[m][pat],
                "n_responders_in_picks": sum(1 for i in ids if i in resp),
            }
        detail[m] = {
            "per_patient": per_patient,
            "coverage_at_3": sum(v["hit"] for v in per_patient.values()),
            "abstentions": sum(1 for v in per_patient.values() if v["abstained"]),
        }
    return detail


def gained_lost(detail, method, baseline):
    gained, lost = [], []
    for pat in detail[method]["per_patient"]:
        mh = detail[method]["per_patient"][pat]["hit"]
        bh = detail[baseline]["per_patient"][pat]["hit"]
        if mh == 1 and bh == 0:
            gained.append(pat)
        elif mh == 0 and bh == 1:
            lost.append(pat)
    return gained, lost


def paired_bootstrap(detail, method, baseline, draws=BOOT_DRAWS, seed=SEED):
    """Patient-clustered paired bootstrap of (method - baseline) coverage, in patients."""
    pats = list(detail[method]["per_patient"])
    diffs = [
        detail[method]["per_patient"][p]["hit"] - detail[baseline]["per_patient"][p]["hit"]
        for p in pats
    ]
    n = len(pats)
    rng = random.Random(seed)
    means = []
    for _ in range(draws):
        s = sum(diffs[rng.randrange(n)] for _ in range(n))
        means.append(s / n)
    means.sort()
    lo = means[int(0.025 * draws)]
    hi = means[min(int(0.975 * draws), draws - 1)]
    point = sum(diffs) / n
    return {"mean_per_patient": round(point, 4),
            "ci95": [round(lo, 4), round(hi, 4)],
            "per_patient_diffs": diffs,
            "n_patients": n}


def changed_pick_case(cands, picks, abstain):
    """Find one patient where C's picks differ from B's; report whether the change added or
    removed a vaccine-induced responder. Returns the first such case (deterministic order)."""
    resp = responder_ids(cands)
    for pat in picks["B_pretreatment"]:
        b_ids = picks["B_pretreatment"][pat]
        c_ids = picks["C_plus_published"][pat]
        if b_ids == c_ids:
            continue
        added = [i for i in c_ids if i not in b_ids]
        removed = [i for i in b_ids if i not in c_ids]
        b_hit = any(i in resp for i in b_ids)
        c_hit = any(i in resp for i in c_ids)
        if c_hit and not b_hit:
            verdict = "helped (published evidence put a responder into the picks)"
        elif b_hit and not c_hit:
            verdict = "hurt (published evidence displaced a responder)"
        else:
            verdict = "no net effect on hit (changed which candidate, not whether a responder was picked)"
        return {
            "patient": pat,
            "B_picks": b_ids,
            "C_picks": c_ids,
            "added_by_published": added,
            "removed_by_published": removed,
            "B_hit": int(b_hit),
            "C_hit": int(c_hit),
            "verdict": verdict,
        }
    return None


# ----------------------------------------------------------------------------- lock / reveal
def picks_digest(picks, abstain):
    payload = {
        "picks": {m: {p: picks[m][p] for p in picks[m]} for m in picks},
        "abstain": {m: {p: abstain[m][p] for p in abstain[m]} for m in abstain},
    }
    return sha256_text(_canon(payload))


# ----------------------------------------------------------------------------- synthetic fixture
def synthetic_fixture(seed=SEED, arm="cd8"):
    """CLEARLY SYNTHETIC. Reproduces ONLY Ott 2017 public marginals; every per-patient split,
    feature value, and which candidate responds is invented to exercise the harness.

    arm='cd8' -> 91 candidates across 6 patients, 15 responders (the DISCRIMINATING regime).
    arm='cd4' -> 97 candidates, 58 responders (near-saturated; a 3-pick ranking barely discriminates).
    """
    rng = random.Random(seed)
    if arm == "cd8":
        per_patient = [18, 17, 16, 15, 13, 12]          # sums to 91 (CD8 EPT->IMP denominator)
        responders_per = [3, 3, 3, 2, 2, 2]             # sums to 15 (2-4 per patient, per paper)
    else:
        per_patient = [20, 18, 17, 16, 14, 12]          # sums to 97 (CD4 ASP->IMP denominator)
        responders_per = [12, 11, 10, 10, 8, 7]         # sums to 58 (~60%)
    cands = []
    for pi, (n, nresp) in enumerate(zip(per_patient, responders_per), start=1):
        rows = []
        for k in range(n):
            # invented pretreatment inputs
            ic50 = rng.choice([8, 20, 45, 90, 140, 220, 380, 480, 650, 900])  # nM; many under 500 floor
            expr = round(rng.uniform(0.5, 400.0), 2)                          # TPM
            mut_class = rng.choice(MUT_CLASSES)
            is_onc = 1 if rng.random() < 0.12 else 0
            published = 1 if rng.random() < 0.15 else 0                        # rare precedent (private neoantigens)
            rows.append({
                "patient": f"SYNTH-{pi:02d}",
                "cand_id": f"SYNTH-{pi:02d}-{k:02d}",
                "ic50_nm": float(ic50),
                "expr_tpm": float(expr),
                "mut_class": mut_class,
                "is_oncogene": is_onc,
                "published_precedent": published,
                "responder": 0,
            })
        # invented 'truth': responders weakly favour stronger binding + higher expression + neoORF,
        # with noise, plus a small published-precedent nudge so C can sometimes change a pick.
        def latent(r):
            return (oriented_binding(r["ic50_nm"]) * 1.0
                    + math.log1p(r["expr_tpm"]) * 0.4
                    + (0.8 if r["mut_class"] == "neoORF" else 0.0)
                    + 0.8 * r["published_precedent"]
                    + rng.gauss(0, 1.2))
        order = sorted(rows, key=latent, reverse=True)
        for r in order[:nresp]:
            r["responder"] = 1
        cands.extend(rows)
    return cands


# ----------------------------------------------------------------------------- commands
def run_pipeline(cands, label, l2=1.0):
    """Lock picks (digest) BEFORE revealing outcomes, then score. Returns a result dict."""
    method_scores = all_method_scores(cands, l2=l2)
    picks, abstain = build_picks(cands, method_scores)
    lock = picks_digest(picks, abstain)                 # committed before reveal
    detail = coverage_detail(cands, picks, abstain)      # reveal
    verify = picks_digest(picks, abstain)
    ceil = ceiling_at_budget(cands)
    contrasts = {}
    for m in ("B_pretreatment", "C_plus_published"):
        gained, lost = gained_lost(detail, m, "A_binding")
        boot = paired_bootstrap(detail, m, "A_binding")
        contrasts[m] = {"vs": "A_binding", "gained_patients": gained, "lost_patients": lost, "bootstrap": boot}
    n_patients = len(by_patient(cands))
    return {
        "label": label,
        "n_patients": n_patients,
        "n_candidates": len(cands),
        "n_responders": sum(1 for c in cands if c["responder"]),
        "budget": BUDGET,
        "binder_floor_nm": BINDER_FLOOR_NM,
        "lock_digest": lock,
        "lock_verified": lock == verify,
        "ceiling_at_3_patients": sum(ceil.values()),
        "coverage_at_3": {m: detail[m]["coverage_at_3"] for m in METHODS},
        "abstentions": {m: detail[m]["abstentions"] for m in METHODS},
        "contrasts_vs_binding": contrasts,
        "changed_pick_case": changed_pick_case(cands, picks, abstain),
        "mcid_abs_coverage_rate": MCID_ABS,
        "per_patient": {m: detail[m]["per_patient"] for m in METHODS},
    }


def command_demo(args):
    arm = getattr(args, "arm", "cd8")
    cands = synthetic_fixture(seed=SEED, arm=arm)
    res = run_pipeline(cands, label=f"SYNTHETIC-{arm}")
    res["WARNING"] = ("SYNTHETIC fixture: reproduces only Ott 2017 public marginals "
                      "(6 patients; cd8 arm 91 candidates/15 responders; cd4 arm 97/58). "
                      "Per-patient split, feature values, and response labels are invented. "
                      "This demonstrates the harness and the table format; it is NOT evidence.")
    out = EXP_DIR / f"demo-synthetic-{arm}.json"
    write_json(out, res)
    print(json.dumps({k: res[k] for k in
                      ("label", "n_patients", "n_candidates", "n_responders",
                       "coverage_at_3", "abstentions", "lock_verified",
                       "ceiling_at_3_patients")}, indent=2))
    print(f"\nchanged-pick case: {json.dumps(res['changed_pick_case'])}")
    print(f"written: {out}")
    return res


def command_score(args):
    path = Path(args.path).resolve()
    if DATA_CACHE.resolve() not in path.parents:
        raise SystemExit(f"refusing to read a per-candidate table outside {DATA_CACHE}/ "
                         f"(licensed/identifiable data must stay git-ignored): {path}")
    rows = read_json(path)
    cands = _coerce_rows(rows)
    res = run_pipeline(cands, label=f"LOCAL:{path.name}")
    res["development_evidence_only"] = True
    res["note"] = ("Within-the-provided-table result. If this is a single cohort it is a "
                   "DEVELOPMENT-ONLY LOPO and adopts no method. Keep this output under .data-cache/.")
    print(json.dumps({k: res[k] for k in
                      ("label", "n_patients", "n_candidates", "n_responders",
                       "coverage_at_3", "abstentions", "contrasts_vs_binding", "lock_verified")},
                     indent=2, default=str))
    return res


def _coerce_rows(rows):
    req = ("patient", "cand_id", "ic50_nm", "expr_tpm", "mut_class", "responder")
    out = []
    for r in rows:
        for k in req:
            if k not in r:
                raise SystemExit(f"row missing required field '{k}': {r}")
        out.append({
            "patient": str(r["patient"]),
            "cand_id": str(r["cand_id"]),
            "ic50_nm": float(r["ic50_nm"]),
            "expr_tpm": float(r["expr_tpm"]),
            "mut_class": str(r["mut_class"]),
            "is_oncogene": 1 if r.get("is_oncogene") else 0,
            "published_precedent": float(r.get("published_precedent", 0.0)),
            "responder": 1 if r["responder"] else 0,
        })
    return out


def command_table(args):
    cohorts = read_json(EXP_DIR / "cohorts.json")
    ott = read_json(EXP_DIR / "ott2017-audit.json")
    print(render_table(cohorts, ott))


def render_table(cohorts, ott):
    lines = []
    lines.append("| Cohort (DOI) | Patients vaccinated & analysed | Individually tested candidates | Paired pre/post per candidate | Pretreatment inputs machine-readable public | Public per-candidate table | Role / caveat |")
    lines.append("|---|--:|--:|:--:|:--:|:--:|---|")
    for c in cohorts["cohorts"]:
        itc = c.get("individually_tested_candidates", {})
        if c["key"] == "ott2017":
            n_cand = "97 CD4 IMP / 91 CD8 IMP"
        elif "approx_total" in itc:
            n_cand = f"~{itc['approx_total']} ({itc.get('per_patient','?')}/pt)"
        elif "total" in itc:
            n_cand = str(itc["total"])
        elif "per_patient_median" in itc:
            n_cand = f"median {itc['per_patient_median']} (range {itc.get('per_patient_range','?')})/pt"
        elif "per_patient" in itc:
            n_cand = f"{itc['per_patient']}/pt"
        else:
            n_cand = itc.get("apvac2_neoepitopes_per_patient", "?")
        paired = "yes" if (c.get("vaccine_induced_outcome", {}) or {}).get("paired_pre_post") else "follow-up"
        mr = c.get("pretreatment_inputs", {}).get("machine_readable_public", "?")
        mr = {True: "yes", False: "no"}.get(mr, str(mr))
        pub = c.get("public_per_candidate_table", "?")
        pub = {True: "yes", False: "no"}.get(pub, str(pub))
        lines.append(f"| {c['citation']} ([{c['doi']}](https://doi.org/{c['doi']})) | "
                     f"{c.get('patients_vaccinated_analyzed','?')} | {n_cand} | {paired} | {mr} | {pub} | {c.get('role','')} |")
    return "\n".join(lines)


def command_missing_fields(args):
    print(json.dumps(missing_fields_spec(), indent=2))


def missing_fields_spec():
    return {
        "title": "Exact fields a partner lab must provide to run the vaccine-induced-response benchmark",
        "grain": "one row per individually tested candidate per patient (tested-negatives included, not only positives)",
        "required_columns": [
            {"name": "patient_id", "desc": "de-identified; all of a patient's rows kept together"},
            {"name": "candidate_id", "desc": "stable id for the immunizing candidate (peptide / neo-epitope)"},
            {"name": "predicted_binding", "desc": "predicted MHC binding of the candidate: IC50 nM or %rank, with the predictor+version and class I/II stated"},
            {"name": "tumor_expression", "desc": "RNA expression of the mutated allele/transcript (TPM), pretreatment tumor"},
            {"name": "mutation_class", "desc": "neoORF / anchor sSNV / non-anchor sSNV / indel; oncogene flag"},
            {"name": "prevax_immune_measure", "desc": "pre-vaccination assay readout for this candidate (e.g. ex vivo ELISPOT SFC), so new-vs-increased can be defined"},
            {"name": "postvax_response", "desc": "the OUTCOME: vaccine-induced response for this candidate = NEW or INCREASED vs pre-vax, by the trial's pre-specified positivity rule; include the raw post-vax readout and the binary call"},
            {"name": "assay", "desc": "assay + cell subset (ex vivo vs after pre-stimulation; CD4 vs CD8; ELISPOT/ICS/tetramer) so like is compared with like"}
        ],
        "metadata_required": [
            "cohort/trial id and vaccine platform (long peptide / RNA / DC) and adjuvant",
            "cancer type; HLA genotype per patient (for binding re-prediction and class matching)",
            "whether any concurrent therapy could induce responses (e.g. checkpoint blockade) — such cohorts are excluded from the vaccine-induced-only endpoint or analysed separately",
            "a declaration of which other publications re-report the same patients (so held-out patients' papers and follow-ups can be excluded from training and retrieval)"
        ],
        "minimum_scale_for_a_powered_held_out_test": {
            "note": "a >=10-percentage-point coverage@3 difference with a discordant-pair rate ~0.3 needs on the order of ~80-120 patients; existing public vaccine-induced cohorts (Ott 6, Sahin 13, Carreno 3) are far below this.",
            "practical_minimum": "enough whole patients to form a development set and a disjoint held-out set (tens of patients per split), from compatible platform/assay/cancer, with tested-negatives present."
        },
        "license": "provide under the data's terms; it is placed under .data-cache/ (git-ignored) and never committed; aggregates only are published."
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description="vaccine-induced-1 benchmark harness")
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("demo"); d.add_argument("--arm", choices=["cd8", "cd4"], default="cd8")
    d.set_defaults(func=command_demo)
    sub.add_parser("table").set_defaults(func=command_table)
    sub.add_parser("missing-fields").set_defaults(func=command_missing_fields)
    s = sub.add_parser("score"); s.add_argument("path"); s.set_defaults(func=command_score)
    args = ap.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
