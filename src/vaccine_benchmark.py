"""vaccine-benchmark-1: does a Helios method find a recognized neoantigen within a small test budget?

The question (registered in experiments/vaccine-benchmark-1/plan.md): a researcher has an existing list of
candidate neoantigens for one coded patient and can afford THREE confirmatory T-cell assays. At that budget,
does a Helios method put at least one candidate the patient's own T cells recognize into the picks more often
than the strongest established method (predicted MHC-I binding)? Several candidates can be useful; there is no
requirement to recover a unique winner. The endpoint is ">=1 confirmed hit in up to three picks", per patient.

This is the RECOGNITION endpoint (existing T-cell recognition), kept distinct from vaccine-INDUCED responses and
from the gene-expression response study in helios_study.py. The development benchmark is TESLA (Wells et al.,
Cell 2020); its Table S4 is licensed and used only locally under .data-cache/ (git-ignored). Only cohort-level
aggregates, the registered plan, the frozen pick-hash and the write-ups are ever committed.

Four methods are compared on the same per-patient pool at the same budget (plan.md §"methods"):
  binding_baseline      - established: rank by predicted MHC-I binding (NetMHCpan nM), strongest first.
  evidence_model        - transparent: sign-oriented documented features, magnitudes fit by LOPO logistic.
  shortlist_selection   - the challenger: evidence score, shrunk for uncertainty, picked as a diversified
                          shortlist that penalizes redundant (same-HLA / overlapping-peptide) picks.
  wrong_patient_control - evidence_model with the patient's tumor abundance swapped for another patient's;
                          isolates whether correctly matching the patient's tumor information adds value.

All fitting is leave-one-patient-out; patients are kept whole. A candidate not individually tested is UNKNOWN
(never a negative, never a hit). A pooled response is never attributed to an individual candidate.

    python src/vaccine_benchmark.py lock   PATH   # fit, pick, freeze+hash the per-method picks (before reveal)
    python src/vaccine_benchmark.py reveal PATH   # score the frozen picks against VALIDATED (separate step)
    python src/vaccine_benchmark.py demo          # run end-to-end on a clearly-synthetic fixture
    python src/vaccine_benchmark.py power         # patients needed to resolve the MCID (no data needed)

External prediction (an independent cohort; development labels NEVER read on this path). The model-builder
touches only a FEATURE-ONLY file and an already-fitted shared (model/2) model; a SEPARATE evaluator holds the
outcomes file, which is opened only after the committed lock verifies:
    python src/vaccine_benchmark.py predict-external --features F.tsv --model model2.json [--colmap improve]
    python src/vaccine_benchmark.py reveal-external  --features F.tsv --outcomes O.tsv --lock-dir DIR
Binding is %Rank on the external path and nM on the development path -- the two are never interchanged.

Research-use only. Nothing here is a treatment recommendation.
"""
import argparse
import bisect
import inspect
import json
import math
from collections import OrderedDict, defaultdict
from pathlib import Path

import numpy as np

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
import vaccine_feasibility as vf  # reuse _read_xlsx, sha256_text, utc_now, write_json, read_json

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "vaccine-benchmark-1"
LOCAL = ROOT / ".data-cache" / "vaccine-benchmark-1"
# The feasibility milestone already placed a local copy of TESLA S4; reuse it if the user has not re-placed one.
DEFAULT_S4 = ROOT / ".data-cache" / "vaccine-feasibility-1" / "tesla-s4.xlsx"

# ---- registered constants (mirror plan.md) --------------------------------------------------------------
PICKS = 3
BINDER_FLOOR_NM = 500.0
# Percentile ranks and affinity in nM are DIFFERENT quantities and are never compared or interchanged.
# TESLA ships predicted affinity in nM (lower nM = stronger binder; binder floor 500 nM). IMPROVE ships
# NetMHCpan %Rank (eluted-ligand / binding-affinity percentile; lower %Rank = stronger binder; the field's
# conventional binder threshold is %Rank <= 2). A candidate whose binding is given only as %Rank has
# net_affinity = None and net_affinity_rank set; a candidate given only in nM has the reverse. _is_binder()
# below routes on which one is present and uses the matching floor, so a value of 450 is a binder as nM
# (<=500) but NOT as %Rank (>2) -- the two scales can never be confused.
BINDER_FLOOR_RANK = 2.0
# Documented features, each ORIENTED so that higher := more immunogenic per the published literature
# (Wells 2020; Luksza 2017; Richman 2019). The orientation is fixed here; only non-negative magnitudes are fit.
#   net/measured affinity: lower nM is a stronger binder  -> use -log10(affinity)
#   tumor_abundance:        higher expression is better    -> log1p(abundance)
#   binding_stability:      higher is better               -> as-is
#   frac_hydrophobic:       more hydrophobic TCR contact    -> as-is
#   agretopicity:           mutant binds better than WT (ratio < 1 is better) -> -log10(agretopicity)
#   foreignness:            more dissimilar to self is better -> as-is
# pep_len has no agreed immunogenicity direction and is deliberately excluded from the sign-constrained model.
EVIDENCE_FEATURES = ("net_affinity", "measured_affinity", "tumor_abundance", "binding_stability",
                     "frac_hydrophobic", "agretopicity", "foreignness")
UNCERTAINTY_INPUT = "number_predicting"
CONTROL_SHIFTS = (1, 2, 3, 4, 5)
MCID_ABS_RATE_GAIN = 0.10
PEPTIDE_OVERLAP_K = 7            # two peptides sharing a contiguous >= k-mer are treated as one source region
REDUNDANCY_LABEL = "same HLA allele or overlapping peptide (>=7-mer) = same source bet"
L2 = 1.0                          # ridge penalty for the small logistic fit (stabilises weights at low N)
BOOTSTRAP = 2000
SEED = 20261207

CHALLENGER = "shortlist_selection"
COMPARATOR = "binding_baseline"
METHOD_ORDER = ("binding_baseline", "evidence_model", "shortlist_selection", "wrong_patient_control")


# ---- local TESLA S4 loader (never committed) ------------------------------------------------------------

def _f(x):
    """Parse a float; TESLA uses 'NA'/'' for missing and E-notation for small numbers."""
    s = str(x).strip()
    if s == "" or s.upper() == "NA":
        return None
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def load_tesla_full(path):
    """Build the full candidate list from a local TESLA Table S4 xlsx: patient, candidate id, HLA allele,
    peptide, every documented feature, the uncertainty input, and the VALIDATED recognition outcome. The file
    is licensed and stays under .data-cache/; only aggregates and the pick-hash leave this process."""
    rows = vf._read_xlsx(path)
    cands = []
    for r in rows:
        pep = str(r.get("ALT_EPI_SEQ", "")).strip().upper()
        cands.append(OrderedDict([
            ("patient", str(r.get("PATIENT_ID", "")).strip()),
            ("candidate", str(r.get("PMHC", "")).strip()),
            ("mhc_allele", str(r.get("MHC", "")).strip()),
            ("peptide", pep),
            ("pep_len", _f(r.get("PEP_LEN"))),
            ("net_affinity", _f(r.get("NETMHC_PAN_BINDING_AFFINITY"))),       # nM (TESLA)
            ("net_affinity_rank", None),                                      # %Rank (external only; nM here)
            ("measured_affinity", _f(r.get("MEASURED_BINDING_AFFINITY"))),
            ("tumor_abundance", _f(r.get("TUMOR_ABUNDANCE"))),
            ("binding_stability", _f(r.get("BINDING_STABILITY"))),
            ("frac_hydrophobic", _f(r.get("FRAC_HYDROPHOBIC"))),
            ("agretopicity", _f(r.get("AGRETOPICITY"))),
            ("foreignness", _f(r.get("FOREIGNNESS"))),
            ("number_predicting", _f(r.get("NUMBER_PREDICTING"))),
            ("recognized", str(r.get("VALIDATED", "")).strip() in ("1", "1.0", "TRUE", "True", "Yes", "YES")),
            ("tested", str(r.get("VALIDATED", "")).strip() not in ("", "NA")),   # has an individual outcome
        ]))
    return cands


def load_features_only(path):
    """Development FEATURE-ONLY loader: read exactly the id + feature columns, and NEVER read the recognition
    outcome column (`VALIDATED`). Returns candidates with recognized/tested = None, structurally identical to
    blind_view(load_tesla_full(path)). The dev reveal verifies the lock on THIS view, so the outcome column is
    not consulted until after the verification gate passes."""
    rows = vf._read_xlsx(path)
    cands = []
    for r in rows:
        pep = str(r.get("ALT_EPI_SEQ", "")).strip().upper()
        cands.append(OrderedDict([
            ("patient", str(r.get("PATIENT_ID", "")).strip()),
            ("candidate", str(r.get("PMHC", "")).strip()),
            ("mhc_allele", str(r.get("MHC", "")).strip()),
            ("peptide", pep),
            ("pep_len", _f(r.get("PEP_LEN"))),
            ("net_affinity", _f(r.get("NETMHC_PAN_BINDING_AFFINITY"))),
            ("net_affinity_rank", None),
            ("measured_affinity", _f(r.get("MEASURED_BINDING_AFFINITY"))),
            ("tumor_abundance", _f(r.get("TUMOR_ABUNDANCE"))),
            ("binding_stability", _f(r.get("BINDING_STABILITY"))),
            ("frac_hydrophobic", _f(r.get("FRAC_HYDROPHOBIC"))),
            ("agretopicity", _f(r.get("AGRETOPICITY"))),
            ("foreignness", _f(r.get("FOREIGNNESS"))),
            ("number_predicting", _f(r.get("NUMBER_PREDICTING"))),
            ("recognized", None), ("tested", None),     # outcome column deliberately not read
        ]))
    return cands


def blind_view(cands):
    """Return the candidates with recognition OUTCOMES stripped (recognized/tested set to None). Pick
    generation runs on this view, so the generator structurally cannot read a scored patient's own outcome."""
    out = []
    for c in cands:
        c2 = OrderedDict(c)
        c2["recognized"] = None
        c2["tested"] = None
        out.append(c2)
    return out


def load_outcomes(cands):
    """The held outcomes, read only at reveal, keyed by (patient id, candidate id):
    'positive' (individually confirmed recognized), 'negative' (individually tested, not recognized),
    or 'untested' (no individual outcome -> UNKNOWN, never a negative and never a hit)."""
    out = OrderedDict()
    for c in cands:
        if not c["tested"]:
            st = "untested"
        else:
            st = "positive" if c["recognized"] else "negative"
        out[(c["patient"], c["candidate"])] = st
    return out


def attach_outcomes(blind, outcomes):
    """Rehydrate a label-free candidate list with held outcomes, matched by (patient id, candidate id)."""
    out = []
    for c in blind:
        st = outcomes.get((c["patient"], c["candidate"]), "untested")
        c2 = OrderedDict(c)
        c2["tested"] = (st != "untested")
        c2["recognized"] = (st == "positive")
        out.append(c2)
    return out


# ---- feature engineering (oriented so higher := more immunogenic) --------------------------------------

def _oriented(c):
    """Return the oriented feature vector (list, in EVIDENCE_FEATURES order) with None for a missing input.
    Orientation only; z-scoring and imputation happen per training fold so no held-out stats leak."""
    def nlog10(v, lo=0.01):
        if v is None:
            return None
        return -math.log10(max(v, lo))
    net = nlog10(c["net_affinity"], 0.1)
    meas = nlog10(c["measured_affinity"], 0.1)
    ab = None if c["tumor_abundance"] is None else math.log1p(max(c["tumor_abundance"], 0.0))
    stab = c["binding_stability"]
    hyd = c["frac_hydrophobic"]
    agr = None if c["agretopicity"] is None else -math.log10(max(c["agretopicity"], 1e-6))
    frn = c["foreignness"]
    return [net, meas, ab, stab, hyd, agr, frn]


def _feature_matrix(cands):
    X = np.array([[np.nan if v is None else v for v in _oriented(c)] for c in cands], float)
    return X


# ---- a tiny non-negative ridge logistic (projected gradient; no sklearn dependency) --------------------

def _fit_nonneg_logistic(X, y, l2=L2, iters=4000, lr=0.2, seed=SEED):
    """Fit logistic weights constrained to be >= 0 on sign-oriented features (so a non-negative weight means
    'the published direction holds'), plus a free bias. A weight that would go negative is projected to 0 and
    reported as 'data did not support the published direction here'. Convex; projected gradient converges."""
    n, d = X.shape
    w = np.zeros(d)
    b = 0.0
    y = y.astype(float)
    for _ in range(iters):
        z = X @ w + b
        p = 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))
        g = p - y
        gw = X.T @ g / n + l2 * w / n
        gb = g.mean()
        w = np.maximum(0.0, w - lr * gw)          # projection onto w >= 0
        b = b - lr * gb
    return w, b


def _standardize_fit(Xtr):
    mu = np.nanmean(Xtr, axis=0)
    sd = np.nanstd(Xtr, axis=0)
    sd = np.where(sd < 1e-9, 1.0, sd)
    return mu, sd


def _apply_standardize(X, mu, sd):
    Xz = (X - mu) / sd
    return np.where(np.isnan(Xz), 0.0, Xz)         # impute missing to the training mean (z = 0)


# ---- method scores (all leave-one-patient-out where fitting is involved) --------------------------------

def _by_patient(cands):
    d = OrderedDict()
    for c in cands:
        d.setdefault(c["patient"], []).append(c)
    return d


def _is_binder(c, floor_nm=BINDER_FLOOR_NM, floor_rank=BINDER_FLOOR_RANK):
    """Binder eligibility, routed by which binding quantity is present. nM (TESLA) uses the nM floor; %Rank
    (external) uses the %Rank floor. The two are never compared: a candidate with nM uses ONLY the nM branch."""
    a = c.get("net_affinity")
    if a is not None:
        return a <= floor_nm
    r = c.get("net_affinity_rank")
    if r is not None:
        return r <= floor_rank
    return False


def binding_scores(cands):
    """Established comparator: higher score = stronger predicted binder. Uses nM when present (score = -nM),
    else %Rank (score = -%Rank; lower %Rank = stronger). Non-binders with neither quantity get -inf. nM and
    %Rank are never mixed within one ranking because a given dataset supplies one or the other per candidate."""
    out = {}
    for c in cands:
        a = c["net_affinity"]
        if a is not None:
            out[(c["patient"], c["candidate"])] = -a
        elif c.get("net_affinity_rank") is not None:
            out[(c["patient"], c["candidate"])] = -c["net_affinity_rank"]
        else:
            out[(c["patient"], c["candidate"])] = -1e18
    return out


def fit_model(cands, l2=L2):
    """FIT on development data: one non-negative ridge logistic per leave-one-patient-out fold, plus the
    k-median uncertainty constant and a per-patient raw tumor-abundance pool (for the patient-match control).
    Returns a serializable model dict. This is the ONLY step that reads recognition labels; the saved model is
    then applied to a label-free candidate list to generate picks, so pick generation never peeks at a scored
    patient's own outcome (the fold that scores patient P is trained on the OTHER patients)."""
    byp = _by_patient(cands)
    patients = list(byp)
    folds = OrderedDict()
    for held in patients:
        train = [c for c in cands if c["patient"] != held and c["tested"]]
        Xtr = _feature_matrix(train)
        ytr = np.array([1.0 if c["recognized"] else 0.0 for c in train])
        mu, sd = _standardize_fit(Xtr)
        w, b = _fit_nonneg_logistic(_apply_standardize(Xtr, mu, sd), ytr, l2=l2)
        folds[held] = OrderedDict([
            ("bias", float(b)),
            ("weights", OrderedDict((f, float(w[i])) for i, f in enumerate(EVIDENCE_FEATURES))),
            ("mu", [float(x) for x in mu]), ("sd", [float(x) for x in sd])])
    npred_all = [c["number_predicting"] for c in cands if c["number_predicting"] is not None]
    k_med = float(np.median(npred_all)) if npred_all else 1.0
    abundance_pool = OrderedDict(
        (p, [c["tumor_abundance"] for c in byp[p] if c["tumor_abundance"] is not None]) for p in patients)
    return OrderedDict([
        ("format", "qhl-vaccine-benchmark-model/1"), ("seed", SEED), ("l2", float(l2)),
        ("features", list(EVIDENCE_FEATURES)), ("patients", patients),
        ("k_median_number_predicting", k_med),
        ("folds", folds), ("abundance_pool", abundance_pool),
        ("note", "LOPO non-negative ridge logistic on sign-oriented features. Fit on development labels; "
                 "applied to label-free candidates to generate picks. Stays local (fold keys are cohort ids)."),
    ])


def _apply_fold(fold, cands_patient):
    """Apply one saved fold (bias, weights, standardization) to a patient's candidates -> recognition prob."""
    mu = np.array(fold["mu"], float)
    sd = np.array(fold["sd"], float)
    w = np.array([fold["weights"][f] for f in EVIDENCE_FEATURES], float)
    b = fold["bias"]
    X = _apply_standardize(_feature_matrix(cands_patient), mu, sd)
    z = X @ w + b
    return 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))


def apply_evidence(model, cands):
    """APPLY the saved model to (label-free) candidates: each patient scored by its own LOPO fold."""
    byp = _by_patient(cands)
    scores = {}
    for held, cs in byp.items():
        p = _apply_fold(model["folds"][held], cs)
        for c, pi in zip(cs, p):
            scores[(c["patient"], c["candidate"])] = float(pi)
    return scores


def apply_control(model, cands, shift):
    """Patient-match control: apply each patient's own fold, but overwrite tumor_abundance with a seeded draw
    from a DIFFERENT patient's abundance pool (list cyclically shifted by `shift`). Peptide-intrinsic features
    are untouched. If correctly matching the patient's tumor carries signal, this scores worse."""
    byp = _by_patient(cands)
    patients = list(byp)
    pos = {p: i for i, p in enumerate(patients)}
    rng = np.random.default_rng(model["seed"] + shift)
    raw_ab = model["abundance_pool"]
    scores = {}
    for held in patients:
        donor = patients[(pos[held] + shift) % len(patients)]
        donor_ab = raw_ab[donor] if raw_ab[donor] else [0.0]
        held_rows = []
        for c in byp[held]:
            c2 = dict(c)
            c2["tumor_abundance"] = float(rng.choice(donor_ab))   # mismatched tumor context
            held_rows.append(c2)
        p = _apply_fold(model["folds"][held], held_rows)
        for c, pi in zip(byp[held], p):
            scores[(c["patient"], c["candidate"])] = float(pi)
    return scores


def _fold_weights_report(model):
    """Rounded, reportable view of the fitted fold weights (no peptide text)."""
    return OrderedDict(
        (held, OrderedDict([("bias", round(f["bias"], 4))] +
                           [(k, round(v, 4)) for k, v in f["weights"].items()]))
        for held, f in model["folds"].items())


def evidence_scores_lopo(cands, l2=L2):
    """Transparent evidence model, leave-one-patient-out: fit then apply. Returns (scores, fold_weights)."""
    model = fit_model(cands, l2=l2)
    return apply_evidence(model, cands), _fold_weights_report(model)


def wrong_patient_scores(cands, shift, l2=L2):
    """Convenience: fit on `cands` then apply the patient-match control at `shift`."""
    return apply_control(fit_model(cands, l2=l2), cands, shift)


# ---- uncertainty shrinkage + redundancy-aware shortlist selection ---------------------------------------

def _completeness(c):
    vals = _oriented(c)
    return sum(1 for v in vals if v is not None) / len(vals)


def _shrink(scores_patient, cands_patient, k_med):
    """Shrink each candidate's score toward the patient pool mean by a weight that falls when evidence is thin
    (few predictors agreeing or missing features). Deterministic. Returns a dict cand->shrunk score."""
    pool = np.array([scores_patient[c["candidate"]] for c in cands_patient], float)
    pool_mean = float(pool.mean()) if len(pool) else 0.0
    out = {}
    for c in cands_patient:
        npred = c["number_predicting"] or 0.0
        w = (npred / (npred + k_med)) * _completeness(c)      # 0..1
        s = scores_patient[c["candidate"]]
        out[c["candidate"]] = pool_mean + w * (s - pool_mean)
    return out


def _overlap(p1, p2, k=PEPTIDE_OVERLAP_K):
    """True if two peptides share a contiguous k-mer (same source region) or one contains the other."""
    if not p1 or not p2:
        return False
    if p1 in p2 or p2 in p1:
        return True
    kmers = {p1[i:i + k] for i in range(0, max(0, len(p1) - k + 1))}
    return any(p2[i:i + k] in kmers for i in range(0, max(0, len(p2) - k + 1)))


def _redundant(a, b):
    return a["mhc_allele"] == b["mhc_allele"] or _overlap(a["peptide"], b["peptide"])


def shortlist_pick(cands_patient, shrunk, budget=PICKS, floor=BINDER_FLOOR_NM):
    """Greedy, deterministic, redundancy-penalized selection over confident binders. Picks the top candidate,
    then at each step prefers a candidate NOT redundant with anything already picked; only falls back to a
    redundant one if no distinct confident binder remains. Abstains if the confident-binder set is empty."""
    eligible = [c for c in cands_patient if _is_binder(c, floor_nm=floor)]
    if not eligible:
        return [], True
    rng_tie = {c["candidate"]: i for i, c in enumerate(cands_patient)}   # stable tie-break by input order
    picked = []
    remaining = list(eligible)
    span = (max(shrunk[c["candidate"]] for c in eligible) -
            min(shrunk[c["candidate"]] for c in eligible)) or 1.0
    while remaining and len(picked) < budget:
        def priority(c):
            pen = span if any(_redundant(c, q) for q in picked) else 0.0
            return (shrunk[c["candidate"]] - pen, -rng_tie[c["candidate"]])
        best = max(remaining, key=priority)
        picked.append(best)
        remaining.remove(best)
    return picked, False


def ranked_pick(cands_patient, scores_patient, budget=PICKS, floor=BINDER_FLOOR_NM, lower_is_better=False):
    """Plain top-`budget` ranking over confident binders (for binding_baseline, evidence_model, control).
    Abstains if no candidate binds at or below the floor."""
    eligible = [c for c in cands_patient if _is_binder(c, floor_nm=floor)]
    if not eligible:
        return [], True
    order = {c["candidate"]: i for i, c in enumerate(cands_patient)}
    key = (lambda c: (scores_patient[c["candidate"]], -order[c["candidate"]]))
    ranked = sorted(eligible, key=key, reverse=not lower_is_better)
    if lower_is_better:
        ranked = sorted(eligible, key=lambda c: (scores_patient[c["candidate"]], order[c["candidate"]]))
    return ranked[:budget], False


# ---- build every method's picks (the frozen object; candidate ids only, no labels) ----------------------

def build_picks(cands, model=None):
    """Produce each method's per-patient picks by APPLYING the saved model to a (label-free) candidate list.
    NO recognition label is read here — this is the pre-reveal object that gets hashed. If `model` is None a
    model is fit inline from `cands` (used by the synthetic demo and the unit tests); in the real lock flow the
    model is fit once on the development labels, saved, and passed in, and `cands` is the label-free view.
    Returns (picks, abstain, extras) where picks[method][patient] = [candidate ids]."""
    byp = _by_patient(cands)
    if model is None:
        model = fit_model(cands)
    ev_scores = apply_evidence(model, cands)
    ev_weights = _fold_weights_report(model)
    bind = binding_scores(cands)
    k_med = float(model["k_median_number_predicting"])

    picks = OrderedDict((m, OrderedDict()) for m in METHOD_ORDER)
    abstain = OrderedDict((m, OrderedDict()) for m in METHOD_ORDER)

    # control: average picks are not well-defined; instead we keep per-shift picks and aggregate at scoring.
    control_shift_scores = {s: apply_control(model, cands, s) for s in CONTROL_SHIFTS}

    for patient, cs in byp.items():
        bind_p = {c["candidate"]: bind[(patient, c["candidate"])] for c in cs}
        ev_p = {c["candidate"]: ev_scores[(patient, c["candidate"])] for c in cs}
        # binding baseline: lower affinity is better == higher (-affinity) score is better
        bp, ba = ranked_pick(cs, bind_p, lower_is_better=False)
        picks["binding_baseline"][patient] = [c["candidate"] for c in bp]; abstain["binding_baseline"][patient] = ba
        # evidence model: higher probability better
        ep, ea = ranked_pick(cs, ev_p, lower_is_better=False)
        picks["evidence_model"][patient] = [c["candidate"] for c in ep]; abstain["evidence_model"][patient] = ea
        # shortlist: shrink then diversified greedy
        shrunk = _shrink(ev_p, cs, k_med)
        sp, sa = shortlist_pick(cs, shrunk)
        picks["shortlist_selection"][patient] = [c["candidate"] for c in sp]; abstain["shortlist_selection"][patient] = sa
    # control picks per shift (aggregated later), stored under a nested key
    ctrl = OrderedDict()
    for s in CONTROL_SHIFTS:
        ss = control_shift_scores[s]
        for patient, cs in byp.items():
            sp_p = {c["candidate"]: ss[(patient, c["candidate"])] for c in cs}
            pp, aa = ranked_pick(cs, sp_p, lower_is_better=False)
            ctrl.setdefault(str(s), OrderedDict())[patient] = {"picks": [c["candidate"] for c in pp], "abstained": aa}
    extras = OrderedDict([("evidence_weights_lopo", ev_weights),
                          ("k_median_number_predicting", round(k_med, 3)),
                          ("control_per_shift", ctrl)])
    return picks, abstain, extras


# ---- coded patient ids (decouple committed output from TESLA ids) ---------------------------------------

def coded_ids(cands):
    """Assign arbitrary coded ids P1..Pn in a fixed, label-blind order (by pool size then raw id) so committed
    output never carries the TESLA patient id. Mapping stays local."""
    byp = _by_patient(cands)
    order = sorted(byp, key=lambda p: (-len(byp[p]), p))
    return OrderedDict((p, f"P{i+1}") for i, p in enumerate(order))


# ---- scoring the frozen picks against the recognition label (the reveal) --------------------------------

def _hit_row(cands_by_id, picked_ids):
    """Given a method's picks for one patient, return (got_hit, n_hits, n_tested_picks, n_unknown_picks)."""
    n_hits = n_tested = n_unknown = 0
    for cid in picked_ids:
        c = cands_by_id[cid]
        if not c["tested"]:
            n_unknown += 1
            continue
        n_tested += 1
        if c["recognized"]:
            n_hits += 1
    return (n_hits > 0), n_hits, n_tested, n_unknown


def _status_from_counts(got_hit, n_tested, n_unknown, has_picks):
    """The three registered outcomes (plus abstained for an empty pick list):
      hit           - the shortlist contains at least one individually CONFIRMED positive;
      miss          - every pick is individually CONFIRMED negative (none untested, none positive);
      indeterminate - no confirmed positive and at least one pick is UNTESTED (cannot be called either way);
      abstained     - no confident binder was available to pick.
    An untested pick is never silently counted as a negative; a pooled response is never pinned on a pick."""
    if not has_picks:
        return "abstained"
    if got_hit:
        return "hit"
    if n_unknown > 0:
        return "indeterminate"
    return "miss"


def score_reveal(cands, picks, abstain, extras):
    """Score each method's frozen picks: the >=1-hit endpoint, hits/patient, complete misses, abstentions,
    outcome-unknown, and the paired challenger-vs-comparator contrast with a patient-clustered bootstrap.
    Untested picks are UNKNOWN (never a negative, never a hit)."""
    byp = _by_patient(cands)
    code = coded_ids(cands)
    # match outcomes strictly within each patient, i.e. by (patient id, candidate id)
    by_id = {p: {c["candidate"]: c for c in byp[p]} for p in byp}
    patients = list(byp)
    # eligibility: a patient with >=1 recognized, individually-tested candidate in its pool
    eligible = {p: any(c["recognized"] for c in byp[p]) for p in patients}
    pool_pos = {p: sum(1 for c in byp[p] if c["recognized"]) for p in patients}

    # control: a patient "gets a hit" under the control if the MAJORITY of its CONTROL_SHIFTS picks got a hit;
    # we report the mean >=1-hit rate across shifts for the control (seed-averaged, as registered).
    def control_hit(patient):
        hits = []
        for s in CONTROL_SHIFTS:
            rec = extras["control_per_shift"][str(s)][patient]
            if rec["abstained"] or not rec["picks"]:
                hits.append(None)
            else:
                gh, *_ = _hit_row(by_id[patient], rec["picks"])
                hits.append(1 if gh else 0)
        vals = [h for h in hits if h is not None]
        return (float(np.mean(vals)) if vals else None)

    per_patient = []
    method_rows = {m: [] for m in METHOD_ORDER}
    for p in patients:
        row = OrderedDict([("coded_id", code[p]), ("pool_candidates", len(byp[p])),
                           ("eligible", eligible[p])])
        for m in ("binding_baseline", "evidence_model", "shortlist_selection"):
            picked = picks[m][p]
            has_picks = (not abstain[m][p]) and bool(picked)
            if not has_picks:
                got = None; nh = ntp = nu = 0
                status = "abstained"
            else:
                got, nh, ntp, nu = _hit_row(by_id[p], picked)
                status = _status_from_counts(got, ntp, nu, has_picks)
            row[m] = OrderedDict([("status", status), ("hits", nh), ("tested_picks", ntp),
                                  ("unknown_picks", nu)])
            # hit -> 1, miss -> 0, indeterminate/abstained -> None (excluded from the paired endpoint)
            method_rows[m].append(1 if status == "hit" else (0 if status == "miss" else None))
        ch = control_hit(p)
        row["wrong_patient_control"] = OrderedDict([("mean_hit_rate_over_shifts",
                                                     None if ch is None else round(ch, 3))])
        method_rows["wrong_patient_control"].append(ch)
        row["gain_vs_baseline"] = _gain_label(row["binding_baseline"]["status"],
                                              row[CHALLENGER]["status"])
        per_patient.append(row)

    # aggregate >=1-hit rate over ELIGIBLE patients (primary endpoint), treating unknown_outcome as excluded.
    elig_patients = [i for i, p in enumerate(patients) if eligible[p]]
    def rate(method):
        vals = [method_rows[method][i] for i in elig_patients if method_rows[method][i] is not None]
        return (round(float(np.mean(vals)), 4) if vals else None), len(vals)

    summary = OrderedDict()
    for m in METHOD_ORDER:
        r, n = rate(m)
        summary[m] = OrderedDict([("ge1_hit_rate", r), ("n_scored", n)])

    # references over eligible patients
    ceil_n = sum(1 for i in elig_patients)         # every eligible patient could in principle get a hit
    rand = []
    for i in elig_patients:
        p = patients[i]
        n = len(byp[p]); k = pool_pos[p]; b = min(PICKS, n)
        # P(>=1 of 3 picks positive) under random pick w/o replacement = 1 - C(n-k,b)/C(n,b)
        rand.append(1.0 - (math.comb(n - k, b) / math.comb(n, b) if n - k >= b else 0.0))
    summary["random_pick"] = OrderedDict([("ge1_hit_rate", round(float(np.mean(rand)), 4)),
                                          ("n_scored", len(elig_patients))])
    summary["ceiling"] = OrderedDict([("ge1_hit_rate", 1.0), ("n_scored", ceil_n)])

    paired = paired_contrast(method_rows[CHALLENGER], method_rows[COMPARATOR],
                             [code[patients[i]] for i in range(len(patients))], elig_patients)
    gained = [per_patient[i]["coded_id"] for i in elig_patients
              if method_rows[CHALLENGER][i] == 1 and method_rows[COMPARATOR][i] == 0]
    lost = [per_patient[i]["coded_id"] for i in elig_patients
            if method_rows[CHALLENGER][i] == 0 and method_rows[COMPARATOR][i] == 1]

    return OrderedDict([
        ("format", "qhl-vaccine-benchmark-reveal/1"),
        ("made_utc", vf.utc_now()),
        ("endpoint", ">=1 confirmed hit in up to three picks, per eligible patient"),
        ("budget", PICKS),
        ("binder_floor_nm", BINDER_FLOOR_NM),
        ("provenance", "computed locally from TESLA Table S4 (licensed, not redistributed); only these "
                       "aggregates, coded per-patient rows, and the frozen pick-hash are committed."),
        ("development_only", "TESLA was opened in vaccine-feasibility-1; this is development evidence, not an "
                             "independent confirmation."),
        ("n_patients", len(patients)),
        ("n_eligible", len(elig_patients)),
        ("summary_ge1_hit_rate", summary),
        ("challenger", CHALLENGER), ("comparator", COMPARATOR),
        ("paired_contrast", paired),
        ("patients_gained_a_hit_vs_baseline", gained),
        ("patients_lost_a_hit_vs_baseline", lost),
        ("per_patient", per_patient),
        ("evidence_weights_lopo", extras["evidence_weights_lopo"]),
        ("overlap_note", "NETMHC_PAN_BINDING_AFFINITY is NetMHCpan output (trained on external IEDB binding "
                         "data); its training may overlap TESLA HLA alleles but not the recognition labels. "
                         "evidence_model and shortlist_selection are fit only on TESLA features, LOPO."),
    ])


def _gain_label(baseline_status, challenger_status):
    b = baseline_status == "hit"
    c = challenger_status == "hit"
    if c and not b:
        return "gained"
    if b and not c:
        return "lost"
    if b and c:
        return "both_hit"
    return "neither_hit"


def paired_contrast(chal, comp, coded, elig_idx, draws=BOOTSTRAP, seed=SEED):
    """Patient-level paired contrast of the >=1-hit endpoint (challenger - comparator). Resampling unit = the
    whole patient. Reports discordant pairs (McNemar-style), the observed rate difference, and a patient-
    clustered bootstrap 95% interval. Unknown-outcome patients (None) are dropped pairwise."""
    pairs = [(chal[i], comp[i]) for i in elig_idx if chal[i] is not None and comp[i] is not None]
    a = np.array([x for x, _ in pairs], float)
    b = np.array([y for _, y in pairs], float)
    n = len(pairs)
    chal_only = int(((a == 1) & (b == 0)).sum())
    comp_only = int(((a == 0) & (b == 1)).sum())
    both = int(((a == 1) & (b == 1)).sum())
    neither = int(((a == 0) & (b == 0)).sum())
    diff = float(a.mean() - b.mean()) if n else 0.0
    rng = np.random.default_rng(seed + 7)
    if n:
        boots = np.array([(lambda idx: a[idx].mean() - b[idx].mean())(rng.integers(0, n, n))
                          for _ in range(draws)])
        ci = [round(float(np.percentile(boots, 2.5)), 4), round(float(np.percentile(boots, 97.5)), 4)]
    else:
        ci = [None, None]
    return OrderedDict([
        ("resampling_unit", "patient"), ("n_paired_patients", n),
        ("challenger_hit_rate", round(float(a.mean()), 4) if n else None),
        ("comparator_hit_rate", round(float(b.mean()), 4) if n else None),
        ("observed_rate_difference", round(diff, 4)),
        ("discordant_challenger_only", chal_only),
        ("discordant_comparator_only", comp_only),
        ("concordant_both_hit", both), ("concordant_neither_hit", neither),
        ("ci95_rate_difference", ci),
        ("mcid_abs_rate_gain", MCID_ABS_RATE_GAIN),
        ("meets_mcid_point_estimate", diff >= MCID_ABS_RATE_GAIN),
    ])


# ---- power: patients needed to resolve the MCID (McNemar, paired binary) --------------------------------

def power_needed(mcid=MCID_ABS_RATE_GAIN, discordant_rate=0.3, alpha=0.05, power=0.8):
    """Number of independent, adequately-labeled patients needed to detect the MCID on the paired >=1-hit
    endpoint, via the Connor (1987) normal-approximation McNemar pair sample size:
        N_pairs = [ z_{a/2}*sqrt(psi) + z_beta*sqrt(psi - delta^2) ]^2 / delta^2
    psi = discordant-pair rate (patients where exactly one method hits), delta = net rate difference = MCID."""
    za = 1.959963985
    zb = _z_from_power(power)
    delta = float(mcid)
    psi = max(float(discordant_rate), delta)          # a net of delta needs at least delta discordant mass
    inner = psi - delta ** 2
    n_pairs = ((za * math.sqrt(psi) + zb * math.sqrt(max(inner, 0.0))) ** 2) / (delta ** 2)
    p10 = (psi + delta) / 2.0                          # discordant favouring the challenger
    p01 = (psi - delta) / 2.0                          # discordant favouring the comparator
    return OrderedDict([
        ("mcid_abs_rate_gain", mcid),
        ("assumed_discordant_pair_rate", round(psi, 4)),
        ("implied_p10_challenger_only", round(p10, 4)),
        ("implied_p01_comparator_only", round(p01, 4)),
        ("alpha", alpha), ("power", power),
        ("n_discordant_pairs_needed", int(math.ceil(n_pairs * psi))),
        ("n_patients_needed", int(math.ceil(n_pairs))),
        ("method", "Connor (1987) McNemar paired-binary normal approximation"),
        ("note", "Holding the net MCID fixed, a higher discordant-pair rate dilutes the per-pair effect and "
                 "needs MORE patients; psi<delta is infeasible (clamped to psi=delta)."),
    ])


def _z_from_power(power):
    # inverse normal for a couple of common target powers; default to 0.8416 (power 0.8)
    table = {0.8: 0.8416212336, 0.9: 1.2815515655, 0.95: 1.6448536270}
    return table.get(round(power, 2), 0.8416212336)


# ---- freeze (hash) the picks before the reveal ----------------------------------------------------------

def _canonical(obj):
    """Deterministic JSON for hashing (sorted keys, OrderedDicts flattened)."""
    return json.dumps(obj, sort_keys=True, default=list)


def _picks_hashable(picks, abstain, control_per_shift, code):
    """The pick CONTENT that gets hashed — no timestamp, so the digest is stable across runs."""
    return OrderedDict([
        ("format", "qhl-vaccine-benchmark-picks/1"),
        ("budget", PICKS), ("binder_floor_nm", BINDER_FLOOR_NM),
        ("methods", list(METHOD_ORDER)),
        ("picks", picks), ("abstain", abstain),
        ("control_per_shift", control_per_shift),
        ("coded_ids", code),
    ])


def _model_sha256(model):
    """Hash the FITTED model (weights, standardization, k-median, abundance pools). Stable across runs because
    the fit is deterministic (seeded) and float repr round-trips exactly."""
    return vf.sha256_text(_canonical(model))


# The functions whose source defines how a frozen pick is turned into a score. Freezing their source means an
# edit to the scoring rule after the lock is written is detected at reveal and refuses to score.
SCORING_FUNCS = ("_hit_row", "_status_from_counts", "score_reveal", "paired_contrast", "_gain_label")


def scoring_code_sha256():
    """Hash the source text of the scoring functions, so the scoring code is frozen along with the picks."""
    g = globals()
    src = "\n".join(inspect.getsource(g[name]) for name in SCORING_FUNCS)
    return vf.sha256_text(src)


class FrozenArtifactError(RuntimeError):
    """Raised when something other than the lock command tries to rewrite a committed freeze."""


def save_model(model, out_dir=None):
    """Persist the fitted model (fold keys are cohort patient ids) and return its hash."""
    out = Path(out_dir) if out_dir is not None else LOCAL
    out.mkdir(parents=True, exist_ok=True)
    vf.write_json(out / "model.json", model)
    return _model_sha256(model)


def freeze_picks(cands, picks, abstain, extras, model=None, out_dir=None, allow_overwrite=False):
    """Freeze everything the reveal must verify BEFORE it reads any outcome: the per-method picks (local
    manifest, candidate ids embed licensed peptides), the fitted model (local), the scoring code, the coded
    patient list and the comparator/challenger. The committed lock carries only hashes + the coded patient
    list, so none of picks, model or scoring code can be edited after the labels are read. Returns the lock."""
    code = coded_ids(cands)
    if model is None:
        model = fit_model(cands)
    hashable = _picks_hashable(picks, abstain, extras["control_per_shift"], code)
    picks_digest = vf.sha256_text(_canonical(hashable))
    manifest = OrderedDict([("made_utc", vf.utc_now()), ("picks_sha256", picks_digest)] + list(hashable.items()))
    out = Path(out_dir) if out_dir is not None else LOCAL
    if not allow_overwrite and out == LOCAL:
        # Only the lock command may rewrite a freeze whose hashes are already committed. Without this the
        # synthetic demo, or any test that forgot to redirect LOCAL, silently replaced the genuine frozen
        # manifest and model with fixture content.
        committed = EXP / "picks-lock.json"
        if committed.exists():
            frozen = vf.read_json(committed).get("picks_manifest_sha256")
            if frozen and frozen != picks_digest:
                raise FrozenArtifactError(
                    f"refusing to overwrite the frozen pick manifest in {out}: the committed lock records "
                    f"{frozen[:12]}… and these picks hash to {picks_digest[:12]}…. Pass out_dir= to freeze "
                    f"elsewhere, or allow_overwrite=True to re-freeze deliberately.")
    out.mkdir(parents=True, exist_ok=True)
    vf.write_json(out / "picks-manifest.json", manifest)           # stays local (embeds peptide ids)
    model_digest = save_model(model, out_dir=out)
    patient_list = list(code.values())
    lock = OrderedDict([
        ("format", "qhl-vaccine-benchmark-lock/2"),
        ("made_utc", vf.utc_now()),
        ("budget", PICKS), ("binder_floor_nm", BINDER_FLOOR_NM),
        ("methods", list(METHOD_ORDER)),
        ("evidence_features_oriented", list(EVIDENCE_FEATURES)),
        ("challenger", CHALLENGER), ("comparator", COMPARATOR),
        ("redundancy_rule", REDUNDANCY_LABEL),
        ("control_shifts", list(CONTROL_SHIFTS)),
        ("n_patients", len(patient_list)),
        ("patient_list", patient_list),
        ("picks_manifest_sha256", picks_digest),
        ("model_sha256", model_digest),
        ("scoring_code_sha256", scoring_code_sha256()),
        ("note", "The pick manifest (candidate ids) and the fitted model stay under .data-cache/; this "
                 "committed lock carries only their hashes, the scoring-code hash and the coded patient list, "
                 "so picks, model and scoring rule are all frozen before the outcomes are read."),
    ])
    return lock


def verify_lock(committed, model, manifest, blind):
    """Recompute every frozen hash from the saved artifacts and compare to the committed lock — BEFORE any
    outcome is read. Returns a dict of per-item booleans plus `ok` (all passed). A False in any item, or a
    missing committed field, means the reveal must refuse to score."""
    code = coded_ids(blind)
    recomputed_picks = vf.sha256_text(_canonical(_picks_hashable(
        manifest.get("picks"), manifest.get("abstain"), manifest.get("control_per_shift"), code)))
    checks = OrderedDict([
        ("patient_list", committed.get("patient_list") == list(code.values())),
        ("comparator", committed.get("comparator") == COMPARATOR),
        ("challenger", committed.get("challenger") == CHALLENGER),
        ("budget", committed.get("budget") == PICKS),
        ("picks_manifest_sha256", committed.get("picks_manifest_sha256") == recomputed_picks
            and committed.get("picks_manifest_sha256") == manifest.get("picks_sha256")),
        ("model_sha256", committed.get("model_sha256") == _model_sha256(model)),
        ("scoring_code_sha256", committed.get("scoring_code_sha256") == scoring_code_sha256()),
    ])
    checks["ok"] = all(bool(v) for v in checks.values())
    return checks


# ---- external prediction: a shared-input GLOBAL model applied to a feature-only cohort ------------------
# The development reveal above uses model/1 (per-patient LOPO folds over 7 TESLA features incl. measured nM
# affinity + a methods-agreement count). An EXTERNAL cohort (e.g. IMPROVE) has NEITHER measured nM affinity
# NOR a methods-agreement count, its patients are not in training, and its binding is %Rank not nM. So the
# external path uses a SEPARATE, already-fitted GLOBAL model over only the inputs shared by both datasets,
# applied to a FEATURE-ONLY candidate list whose outcomes live in a different file opened only after the
# lock is verified.

SHARED_FEATURES = ("binding_strength", "tumor_abundance", "binding_stability",
                   "frac_hydrophobic", "agretopicity", "foreignness")
SHARED_MODEL_FORMAT = "qhl-vaccine-benchmark-model/2"
EXT_LOCK_FORMAT = "qhl-vaccine-benchmark-ext-lock/1"
# column names we refuse to read in a feature-only load (recognition outcomes, by any dataset's spelling)
EXT_SEALED_COLUMNS = ("identity", "response", "validation", "recognized", "tested", "VALIDATED", "immunogenic")


def _binding_strength_pct(cands):
    """Within-patient binding-strength percentile in [0,1] (1 = strongest binder in that patient's pool),
    from nM (strength = -nM) or %Rank (strength = -%Rank). Unit-free: it is the per-patient RANK of binding,
    never the raw quantity, so a model trained on an nM dataset applies to a %Rank dataset without comparing
    nM to %Rank. Candidates with no binding quantity get None (imputed to the training mean at fit/apply)."""
    out = {}
    for _, cs in _by_patient(cands).items():
        strengths = []
        for c in cs:
            if c.get("net_affinity") is not None:
                strengths.append(-c["net_affinity"])
            elif c.get("net_affinity_rank") is not None:
                strengths.append(-c["net_affinity_rank"])
            else:
                strengths.append(None)
        known = sorted(s for s in strengths if s is not None)
        n = len(known)
        # How many of the pool are weaker, and how many tie, read off the sorted list by bisection rather
        # than by counting it once per candidate. On a sorted list bisect_left is exactly the number of
        # entries strictly below s and bisect_right the number at or below it, so the percentile is the
        # same number as the count; counting every candidate against every other is quadratic, which a
        # case of a thousand targets feels. A non-comparable value (a NaN) would make the sort itself
        # meaningless, so those pools keep the plain counting.
        usable = not any(k != k for k in known)
        for c, s in zip(cs, strengths):
            if s is None:
                out[(c["patient"], c["candidate"])] = None
            elif n <= 1:
                out[(c["patient"], c["candidate"])] = 0.5
            elif usable and s == s:
                lo = bisect.bisect_left(known, s)
                eq = bisect.bisect_right(known, s) - lo
                out[(c["patient"], c["candidate"])] = (lo + 0.5 * eq) / n
            else:
                lo = sum(1 for k in known if k < s)
                eq = sum(1 for k in known if k == s)
                out[(c["patient"], c["candidate"])] = (lo + 0.5 * eq) / n
    return out


def _oriented_shared(c, bpct):
    """Shared-feature vector (SHARED_FEATURES order), each oriented so higher := more immunogenic."""
    ab = None if c.get("tumor_abundance") is None else math.log1p(max(c["tumor_abundance"], 0.0))
    agr = None if c.get("agretopicity") is None else -math.log10(max(c["agretopicity"], 1e-6))
    return [bpct, ab, c.get("binding_stability"), c.get("frac_hydrophobic"), agr, c.get("foreignness")]


def _shared_matrix(cands, bpct_map):
    return np.array([[np.nan if v is None else v
                      for v in _oriented_shared(c, bpct_map.get((c["patient"], c["candidate"])))]
                     for c in cands], float)


def fit_shared_model(dev_cands, l2=L2, source="TESLA"):
    """Fit ONE GLOBAL non-negative ridge logistic over the SHARED inputs on all individually-tested
    development candidates (no LOPO folds: an external cohort's patients are not in training, so one global
    model is applied to them). Binding enters as the unit-free within-patient percentile. This is the 'simple
    model on shared pretreatment inputs' used for external prediction and the Part-4 comparison. The ONLY
    label-reading step on the development side; the saved model is then applied to label-free external rows."""
    tested = [c for c in dev_cands if c.get("tested")]
    bpct = _binding_strength_pct(tested)
    X = _shared_matrix(tested, bpct)
    y = np.array([1.0 if c["recognized"] else 0.0 for c in tested])
    mu, sd = _standardize_fit(X)
    w, b = _fit_nonneg_logistic(_apply_standardize(X, mu, sd), y, l2=l2)
    return OrderedDict([
        ("format", SHARED_MODEL_FORMAT), ("seed", SEED), ("l2", float(l2)),
        ("features", list(SHARED_FEATURES)),
        ("binding_feature", "within_patient_binding_strength_percentile (unit-free; from nM or %Rank)"),
        ("trained_on", source), ("n_train_candidates", len(tested)),
        ("bias", float(b)),
        ("weights", OrderedDict((f, float(w[i])) for i, f in enumerate(SHARED_FEATURES))),
        ("mu", [float(x) for x in mu]), ("sd", [float(x) for x in sd]),
        ("note", "Global (not LOPO) non-negative logistic on sign-oriented shared features, for applying a "
                 "development-fit model to an independent cohort. measured_affinity and number_predicting are "
                 "deliberately excluded (absent from the external cohort); binding is a within-patient rank."),
    ])


def apply_shared_model(model, cands):
    """Apply a saved shared GLOBAL model (format /2) to a label-free candidate list -> recognition prob."""
    assert model.get("format") == SHARED_MODEL_FORMAT, "apply_shared_model needs a model/2"
    bpct = _binding_strength_pct(cands)
    mu = np.array(model["mu"], float)
    sd = np.array(model["sd"], float)
    w = np.array([model["weights"][f] for f in SHARED_FEATURES], float)
    b = model["bias"]
    X = _apply_standardize(_shared_matrix(cands, bpct), mu, sd)
    z = X @ w + b
    p = 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))
    return {(c["patient"], c["candidate"]): float(pi) for c, pi in zip(cands, p)}


# IMPROVE column map (binding taken as NetMHCpan 4.0 %Rank; NO nM affinity exists in IMPROVE)
IMPROVE_COLMAP = OrderedDict([
    ("patient", "Patient"), ("mhc_allele", "HLA_allele"), ("peptide", "Mut_peptide"),
    ("net_affinity_rank", "RankEL"), ("tumor_abundance", "Expression"),
    ("binding_stability", "Stability"), ("frac_hydrophobic", "HydroCore"),
    ("agretopicity", "DAI_4.1"), ("foreignness", "Foreigness"),
])


def _ext_cid(r, id_cols, pat, hla, pep):
    for ic in id_cols:
        if r.get(ic):
            return str(r[ic]).strip()
    return f"{pat}|{hla}|{pep}"


def load_external_features(path, colmap=IMPROVE_COLMAP, id_cols=("Sample",)):
    """Read a FEATURE-ONLY external candidate table (TSV). Reads ONLY the mapped feature columns + ids and
    NEVER a recognition-outcome column (a colmap that maps a column named in EXT_SEALED_COLUMNS raises).
    Binding is taken as %Rank (net_affinity_rank); net_affinity (nM), measured_affinity and number_predicting
    stay None (absent from external cohorts). recognized/tested stay None."""
    import csv as _csv
    for v in colmap.values():
        if v in EXT_SEALED_COLUMNS:
            raise ValueError(f"refusing: feature colmap maps an outcome column {v!r}")
    cands = []
    with open(path, newline="") as fh:
        rdr = _csv.DictReader(fh, delimiter="\t")
        for r in rdr:
            pat = str(r.get(colmap["patient"], "")).strip()
            pep = str(r.get(colmap["peptide"], "")).strip().upper()
            hla = str(r.get(colmap["mhc_allele"], "")).strip()
            cands.append(OrderedDict([
                ("patient", pat), ("candidate", _ext_cid(r, id_cols, pat, hla, pep)),
                ("mhc_allele", hla), ("peptide", pep),
                ("pep_len", float(len(pep)) if pep else None),
                ("net_affinity", None),
                ("net_affinity_rank", _f(r.get(colmap["net_affinity_rank"]))),
                ("measured_affinity", None),
                ("tumor_abundance", _f(r.get(colmap.get("tumor_abundance")))),
                ("binding_stability", _f(r.get(colmap.get("binding_stability")))),
                ("frac_hydrophobic", _f(r.get(colmap.get("frac_hydrophobic")))),
                ("agretopicity", _f(r.get(colmap.get("agretopicity")))),
                ("foreignness", _f(r.get(colmap.get("foreignness")))),
                ("number_predicting", None),
                ("recognized", None), ("tested", None),
            ]))
    return cands


def load_external_outcomes(path, colmap=None, id_cols=("Sample",)):
    """Read the SEPARATE held-outcomes file (EVALUATOR only), keyed by (patient, candidate). Opened only AFTER
    the lock verifies in reveal_external. 'positive'/'negative'/'untested' map to the three registered calls;
    a candidate absent here is treated as untested (UNKNOWN) by attach_outcomes."""
    import csv as _csv
    colmap = colmap or OrderedDict([("patient", "Patient"), ("peptide", "Mut_peptide"),
                                    ("mhc_allele", "HLA_allele"), ("response", "response")])
    out = OrderedDict()
    with open(path, newline="") as fh:
        rdr = _csv.DictReader(fh, delimiter="\t")
        for r in rdr:
            pat = str(r.get(colmap["patient"], "")).strip()
            pep = str(r.get(colmap["peptide"], "")).strip().upper()
            hla = str(r.get(colmap["mhc_allele"], "")).strip()
            cid = _ext_cid(r, id_cols, pat, hla, pep)
            raw = str(r.get(colmap["response"], "")).strip()
            if raw in ("", "NA", "untested", "unknown"):
                st = "untested"
            elif raw in ("1", "1.0", "True", "TRUE", "yes", "YES", "positive", "immunogenic"):
                st = "positive"
            else:
                st = "negative"
            out[(pat, cid)] = st
    return out


def build_external_picks(cands, score_fns):
    """Rank each method's top-PICKS confident binders (budget 3; binder eligibility via _is_binder, which uses
    the %Rank floor for external data). score_fns: {method: callable(cands)->{(pat,cand):score}}, higher
    score = better. Returns (picks, abstain) over a label-free candidate list."""
    byp = _by_patient(cands)
    picks = OrderedDict((m, OrderedDict()) for m in score_fns)
    abstain = OrderedDict((m, OrderedDict()) for m in score_fns)
    for m, fn in score_fns.items():
        sc = fn(cands)
        for patient, cs in byp.items():
            sp = {c["candidate"]: sc[(patient, c["candidate"])] for c in cs}
            pp, aa = ranked_pick(cs, sp, lower_is_better=False)
            picks[m][patient] = [c["candidate"] for c in pp]
            abstain[m][patient] = aa
    return picks, abstain


def _external_picks_hashable(picks, abstain, code, methods):
    return OrderedDict([
        ("format", "qhl-vaccine-benchmark-ext-picks/1"),
        ("budget", PICKS), ("binder_floor_rank", BINDER_FLOOR_RANK),
        ("methods", list(methods)), ("picks", picks), ("abstain", abstain), ("coded_ids", code),
    ])


def freeze_external(cands, picks, abstain, model, challenger, comparator, out_dir):
    """Freeze the external picks + shared model + scoring code + coded patient list BEFORE any outcome is read.
    The committed lock carries only hashes and the coded patient list. Returns the lock."""
    code = coded_ids(cands)
    methods = list(picks.keys())
    hashable = _external_picks_hashable(picks, abstain, code, methods)
    picks_digest = vf.sha256_text(_canonical(hashable))
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = OrderedDict([("made_utc", vf.utc_now()), ("picks_sha256", picks_digest)] + list(hashable.items()))
    vf.write_json(out_dir / "picks-manifest.json", manifest)
    vf.write_json(out_dir / "model.json", model)
    model_digest = _model_sha256(model)
    lock = OrderedDict([
        ("format", EXT_LOCK_FORMAT), ("made_utc", vf.utc_now()),
        ("budget", PICKS), ("binder_floor_rank", BINDER_FLOOR_RANK),
        ("methods", methods), ("challenger", challenger), ("comparator", comparator),
        ("shared_features", list(SHARED_FEATURES)),
        ("n_patients", len(code)), ("patient_list", list(code.values())),
        ("picks_manifest_sha256", picks_digest),
        ("model_sha256", model_digest),
        ("scoring_code_sha256", scoring_code_sha256()),
        ("note", "External lock: picks + shared model + scoring code + coded patient list frozen before any "
                 "outcome is read. Outcomes live in a SEPARATE file opened only after this lock verifies."),
    ])
    vf.write_json(out_dir / "picks-lock.json", lock)
    return lock


def verify_external(committed, model, manifest, features, challenger, comparator):
    """Recompute every frozen external hash BEFORE any outcome is read. Returns per-item booleans plus `ok`."""
    code = coded_ids(features)
    methods = committed.get("methods", list((manifest.get("picks") or {}).keys()))
    recomputed = vf.sha256_text(_canonical(_external_picks_hashable(
        manifest.get("picks"), manifest.get("abstain"), code, methods)))
    checks = OrderedDict([
        ("patient_list", committed.get("patient_list") == list(code.values())),
        ("comparator", committed.get("comparator") == comparator),
        ("challenger", committed.get("challenger") == challenger),
        ("budget", committed.get("budget") == PICKS),
        ("picks_manifest_sha256", committed.get("picks_manifest_sha256") == recomputed
            and committed.get("picks_manifest_sha256") == manifest.get("picks_sha256")),
        ("model_sha256", committed.get("model_sha256") == _model_sha256(model)),
        ("scoring_code_sha256", committed.get("scoring_code_sha256") == scoring_code_sha256()),
    ])
    checks["ok"] = all(bool(v) for v in checks.values())
    return checks


def score_external_reveal(labeled, picks, abstain, challenger, comparator):
    """Score frozen EXTERNAL picks, reusing the frozen scoring primitives (_hit_row, _status_from_counts,
    _gain_label, paired_contrast) so the scoring rule is identical to the development reveal. Per patient:
    hit / miss / indeterminate / abstained; then the paired challenger-vs-comparator contrast."""
    byp = _by_patient(labeled)
    code = coded_ids(labeled)
    by_id = {p: {c["candidate"]: c for c in byp[p]} for p in byp}
    patients = list(byp)
    methods = list(picks.keys())
    eligible = {p: any(c["recognized"] for c in byp[p]) for p in patients}
    pool_pos = {p: sum(1 for c in byp[p] if c["recognized"]) for p in patients}

    per_patient = []
    method_rows = {m: [] for m in methods}
    for p in patients:
        row = OrderedDict([("coded_id", code[p]), ("pool_candidates", len(byp[p])), ("eligible", eligible[p])])
        for m in methods:
            picked = picks[m][p]
            has_picks = (not abstain[m][p]) and bool(picked)
            if not has_picks:
                status, nh, ntp, nu = "abstained", 0, 0, 0
            else:
                got, nh, ntp, nu = _hit_row(by_id[p], picked)
                status = _status_from_counts(got, ntp, nu, has_picks)
            row[m] = OrderedDict([("status", status), ("hits", nh), ("tested_picks", ntp),
                                  ("unknown_picks", nu)])
            method_rows[m].append(1 if status == "hit" else (0 if status == "miss" else None))
        if challenger in method_rows and comparator in method_rows:
            row["gain_vs_comparator"] = _gain_label(row[comparator]["status"], row[challenger]["status"])
        per_patient.append(row)

    elig_patients = [i for i, p in enumerate(patients) if eligible[p]]

    def rate(method):
        vals = [method_rows[method][i] for i in elig_patients if method_rows[method][i] is not None]
        return (round(float(np.mean(vals)), 4) if vals else None), len(vals)

    summary = OrderedDict()
    for m in methods:
        r, n = rate(m)
        summary[m] = OrderedDict([("ge1_hit_rate", r), ("n_scored", n)])
    rand = []
    for i in elig_patients:
        p = patients[i]
        n = len(byp[p]); k = pool_pos[p]; b = min(PICKS, n)
        rand.append(1.0 - (math.comb(n - k, b) / math.comb(n, b) if n - k >= b else 0.0))
    if elig_patients:
        summary["random_pick"] = OrderedDict([("ge1_hit_rate", round(float(np.mean(rand)), 4)),
                                              ("n_scored", len(elig_patients))])
        summary["ceiling"] = OrderedDict([("ge1_hit_rate", 1.0), ("n_scored", len(elig_patients))])

    paired = paired_contrast(method_rows[challenger], method_rows[comparator],
                             [code[patients[i]] for i in range(len(patients))], elig_patients)
    gained = [per_patient[i]["coded_id"] for i in elig_patients
              if method_rows[challenger][i] == 1 and method_rows[comparator][i] == 0]
    lost = [per_patient[i]["coded_id"] for i in elig_patients
            if method_rows[challenger][i] == 0 and method_rows[comparator][i] == 1]
    missed_by_both = [per_patient[i]["coded_id"] for i in elig_patients
                      if method_rows[challenger][i] == 0 and method_rows[comparator][i] == 0]
    indeterminate = [per_patient[i]["coded_id"] for i in elig_patients
                     if method_rows[challenger][i] is None or method_rows[comparator][i] is None]
    return OrderedDict([
        ("format", "qhl-vaccine-benchmark-ext-reveal/1"), ("made_utc", vf.utc_now()),
        ("endpoint", ">=1 confirmed hit in up to three picks, per eligible patient"),
        ("budget", PICKS), ("binder_floor_rank", BINDER_FLOOR_RANK),
        ("n_patients", len(patients)), ("n_eligible", len(elig_patients)),
        ("summary_ge1_hit_rate", summary),
        ("challenger", challenger), ("comparator", comparator),
        ("paired_contrast", paired),
        ("patients_gained_a_hit_vs_comparator", gained),
        ("patients_lost_a_hit_vs_comparator", lost),
        ("patients_missed_by_both", missed_by_both),
        ("patients_indeterminate", indeterminate),
        ("per_patient", per_patient),
    ])


# ---- development RAG comparison (Part 4): does retrieving prior recognition help at budget 3? -----------
#
# Four methods over the SAME candidate pool and budget-3, driven through the frozen scoring harness
# (build_external_picks / score_external_reveal) so the scoring rule is byte-identical to every other reveal:
#   binding_baseline               -- rank by predicted binding (-nM for TESLA); the established comparator.
#   shared_model                   -- global shared-input logistic (model/2), fit leave-one-PATIENT-out.
#   shared_model_plus_retrieval    -- shared inputs + retrieved-evidence features (the RAG challenger), LOPO.
#   retrieval_shuffled_control     -- the challenger model, but the retrieved features are permuted across a
#                                     patient's candidates, breaking the case<->evidence correspondence.
#
# Leakage control is whole-PATIENT hold-out, nested: scoring patient P uses an index with no P observation;
# FITTING uses, for each training patient Q, an index with BOTH P and Q removed, so no row retrieves itself.

RETRIEVAL_FEATURES = ("ret_exact_pos", "ret_kmer_pos", "ret_allele_pos_rate")
RAG_FEATURES = SHARED_FEATURES + RETRIEVAL_FEATURES
RAG_MODEL_FORMAT = "qhl-vaccine-benchmark-rag-model/1"
EVIDENCE_INDEX_FORMAT = "qhl-vaccine-benchmark-evidence-index/1"
RAG_KMER = 7
# Source PMIDs whose rows are dropped from an EXTERNAL index (the sealed IMPROVE test's two published source
# cohorts). The dev cohort's own PMID (TESLA 33038342) is NOT here: a single-study dev index is held out by
# DONOR (whole-patient), never by its own source PMID, which would empty it.
SEALED_TEST_PMIDS = ("34813506", "35410325")
DEV_SOURCE = OrderedDict([("source_study", "TESLA"), ("source_pmid", "33038342")])


def evidence_rows(tested_cands, source=DEV_SOURCE):
    """Build evidence-index rows from individually-tested candidates. One row per observation, each carrying a
    citation (source_study + source_pmid) and its donor id. Reads the recognition label of OTHER-patient
    observations only (used as retrieved evidence under whole-patient hold-out), never a scored patient's own."""
    rows = []
    for c in tested_cands:
        if not c.get("tested"):
            continue
        rows.append(OrderedDict([
            ("peptide", (c.get("peptide") or "").upper()), ("mhc_allele", c.get("mhc_allele") or ""),
            ("recognized", bool(c.get("recognized"))), ("donor", c["patient"]),
            ("source_study", source["source_study"]), ("source_pmid", source["source_pmid"]),
        ]))
    return rows


def load_evidence_index_tsv(path):
    """Load an external evidence index (e.g. a CEDAR/Muller export) with columns:
    peptide, mhc_allele, recognized, donor, source_study, source_pmid. Lets a reachable external corpus drop in
    without code changes; per-row source_pmid then drives the sealed-test exclusion."""
    import csv as _csv
    rows = []
    with open(path, newline="") as fh:
        for r in _csv.DictReader(fh, delimiter="\t"):
            rec = str(r.get("recognized", "")).strip().lower() in ("1", "1.0", "true", "yes", "positive")
            rows.append(OrderedDict([
                ("peptide", str(r.get("peptide", "")).strip().upper()),
                ("mhc_allele", str(r.get("mhc_allele", "")).strip()),
                ("recognized", rec), ("donor", str(r.get("donor", "")).strip()),
                ("source_study", str(r.get("source_study", "")).strip()),
                ("source_pmid", str(r.get("source_pmid", "")).strip()),
            ]))
    return rows


def _kmers(pep, k=RAG_KMER):
    pep = pep or ""
    return {pep[i:i + k] for i in range(0, len(pep) - k + 1)} if len(pep) >= k else set()


def filter_index(rows, exclude_donors=(), exclude_pmids=SEALED_TEST_PMIDS):
    """Drop index rows from held-out donors (whole-patient hold-out) and from sealed-test source PMIDs."""
    ex_d = set(exclude_donors)
    ex_p = set(str(x) for x in exclude_pmids)
    return [r for r in rows if r["donor"] not in ex_d and str(r.get("source_pmid")) not in ex_p]


def retrieval_features(cand, index_rows):
    """Retrieved-evidence features for one candidate against a (pre-filtered) index. All oriented so higher :=
    more prior recognition. ret_exact_pos: # prior recognized observations with the exact peptide;
    ret_kmer_pos: # prior recognized with a shared >=7-mer (exact matches excluded from this bucket);
    ret_allele_pos_rate: recognized fraction among prior observations sharing the HLA allele (None if none)."""
    pep = (cand.get("peptide") or "").upper()
    hla = cand.get("mhc_allele") or ""
    qk = _kmers(pep)
    exact_pos = kmer_pos = allele_pos = allele_tested = 0
    for r in index_rows:
        if hla and r["mhc_allele"] == hla:
            allele_tested += 1
            allele_pos += 1 if r["recognized"] else 0
        if not r["recognized"]:
            continue
        if pep and r["peptide"] == pep:
            exact_pos += 1
        elif qk and (qk & _kmers(r["peptide"])):
            kmer_pos += 1
    rate = (allele_pos / allele_tested) if allele_tested > 0 else None
    return OrderedDict([("ret_exact_pos", float(exact_pos)), ("ret_kmer_pos", float(kmer_pos)),
                        ("ret_allele_pos_rate", rate)])


def _feats_for(cands, index_rows, exclude_donors):
    idx = filter_index(index_rows, exclude_donors=exclude_donors)
    return {(c["patient"], c["candidate"]): retrieval_features(c, idx) for c in cands}


def _rag_matrix(cands, bpct_map, feats_by_cid):
    out = []
    for c in cands:
        shared = _oriented_shared(c, bpct_map.get((c["patient"], c["candidate"])))
        rf = feats_by_cid[(c["patient"], c["candidate"])]
        out.append(shared + [rf["ret_exact_pos"], rf["ret_kmer_pos"],
                             (None if rf["ret_allele_pos_rate"] is None else rf["ret_allele_pos_rate"])])
    return np.array([[np.nan if v is None else v for v in r] for r in out], float)


def fit_rag_model(train, feats_by_cid, l2=L2, source="TESLA"):
    """Non-negative ridge logistic over RAG_FEATURES (shared inputs + retrieved-evidence features)."""
    bpct = _binding_strength_pct(train)
    X = _rag_matrix(train, bpct, feats_by_cid)
    y = np.array([1.0 if c["recognized"] else 0.0 for c in train])
    mu, sd = _standardize_fit(X)
    w, b = _fit_nonneg_logistic(_apply_standardize(X, mu, sd), y, l2=l2)
    return OrderedDict([
        ("format", RAG_MODEL_FORMAT), ("seed", SEED), ("l2", float(l2)),
        ("features", list(RAG_FEATURES)), ("trained_on", source), ("n_train_candidates", len(train)),
        ("bias", float(b)),
        ("weights", OrderedDict((f, float(w[i])) for i, f in enumerate(RAG_FEATURES))),
        ("mu", [float(x) for x in mu]), ("sd", [float(x) for x in sd]),
        ("note", "Non-negative logistic on sign-oriented shared features + retrieved-evidence features; "
                 "retrieval uses whole-patient hold-out (nested at fit time)."),
    ])


def apply_rag_model(model, cands, feats_by_cid):
    assert model.get("format") == RAG_MODEL_FORMAT, "apply_rag_model needs a rag-model/1"
    bpct = _binding_strength_pct(cands)
    mu = np.array(model["mu"], float)
    sd = np.array(model["sd"], float)
    w = np.array([model["weights"][f] for f in RAG_FEATURES], float)
    b = model["bias"]
    X = _apply_standardize(_rag_matrix(cands, bpct, feats_by_cid), mu, sd)
    z = X @ w + b
    p = 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))
    return {(c["patient"], c["candidate"]): float(pi) for c, pi in zip(cands, p)}


def _train_feats(train, index_rows, held_out_p):
    """Per training patient Q, retrieved features against the index with BOTH held-out P and Q removed."""
    feats = {}
    for q in sorted({c["patient"] for c in train}):
        qc = [c for c in train if c["patient"] == q]
        feats.update(_feats_for(qc, index_rows, exclude_donors={held_out_p, q}))
    return feats


def _shuffle_feats(cands_p, feats, rng):
    keys = [(c["patient"], c["candidate"]) for c in cands_p]
    vals = [feats[k] for k in keys]
    perm = rng.permutation(len(vals)) if len(vals) > 1 else np.arange(len(vals))
    return {k: vals[perm[i]] for i, k in enumerate(keys)}


def rag_score_maps(dev, index_rows, seed=SEED):
    """Leave-one-PATIENT-out score maps for the four methods. Returns {method: {(patient,candidate): score}}
    with higher score = better. binding_baseline is the same for all; the three model methods are LOPO."""
    byp = _by_patient(dev)
    sm, rag, rag_shuf = {}, {}, {}
    for pi, p in enumerate(sorted(byp)):
        train = [c for c in dev if c["patient"] != p and c.get("tested")]
        sm.update(apply_shared_model(fit_shared_model(train), byp[p]))
        model = fit_rag_model(train, _train_feats(train, index_rows, p))
        p_feats = _feats_for(byp[p], index_rows, exclude_donors={p})
        rag.update(apply_rag_model(model, byp[p], p_feats))
        rng = np.random.default_rng(seed + 1000 + pi)
        rag_shuf.update(apply_rag_model(model, byp[p], _shuffle_feats(byp[p], p_feats, rng)))
    return OrderedDict([
        ("binding_baseline", binding_scores(dev)),
        ("shared_model", sm),
        ("shared_model_plus_retrieval", rag),
        ("retrieval_shuffled_control", rag_shuf),
    ])


def _picks_change_count(picks, a, b, patients):
    """How many patients have a different pick SET between methods a and b (order-independent)."""
    return sum(1 for p in patients if set(picks[a].get(p, [])) != set(picks[b].get(p, [])))


def retrieval_evidence_card(cand, index_rows, max_rows=8):
    """The SHIPPABLE evidence/display feature (Part 5 decision): for one candidate, the retrieved prior
    recognition observations, each with its source citation (PMID). This is a DISPLAY annotation only -- it
    does not change the ranking (the development comparison found retrieval adds no ranking signal). Returns
    the match summary + a short, citation-bearing list of the matched prior observations."""
    idx = filter_index(index_rows, exclude_donors={cand.get("patient")})   # never show the candidate's own patient
    pep = (cand.get("peptide") or "").upper()
    hla = cand.get("mhc_allele") or ""
    qk = _kmers(pep)
    matches = []
    for r in idx:
        kind = None
        if pep and r["peptide"] == pep:
            kind = "exact_peptide"
        elif qk and (qk & _kmers(r["peptide"])):
            kind = "shared_7mer"
        elif hla and r["mhc_allele"] == hla:
            kind = "same_allele"
        if kind:
            matches.append(OrderedDict([
                ("match", kind), ("recognized", bool(r["recognized"])),
                ("mhc_allele", r["mhc_allele"]), ("donor", r["donor"]),
                ("source", f"{r['source_study']} (PMID {r['source_pmid']})")]))
    order = {"exact_peptide": 0, "shared_7mer": 1, "same_allele": 2}
    matches.sort(key=lambda m: (order[m["match"]], not m["recognized"]))
    feats = retrieval_features(cand, idx)
    return OrderedDict([
        ("candidate", cand.get("candidate")),
        ("retrieved_prior_recognized_exact", int(feats["ret_exact_pos"])),
        ("retrieved_prior_recognized_7mer", int(feats["ret_kmer_pos"])),
        ("same_allele_prior_recognized_rate", feats["ret_allele_pos_rate"]),
        ("n_matches_shown", min(len(matches), max_rows)),
        ("matches", matches[:max_rows]),
        ("display_only", True),
        ("note", "Prior human-cancer recognition evidence for context; does not change the ranking."),
    ])


# ---- synthetic fixture (clearly synthetic; only the public marginals are real) --------------------------

def synthetic_fixture(seed=SEED):
    """A fixture whose only real quantities are the public marginals (6 patients, 608 candidates, 37 positive).
    All per-patient splits, feature values and recognition labels are invented to exercise the pipeline. Not
    TESLA data."""
    rng = np.random.default_rng(seed)
    n_per = [128, 121, 110, 98, 84, 67]
    pos_per = [12, 9, 7, 5, 3, 1]
    alleles = ["A*02:01", "A*01:01", "A*03:01", "B*07:02", "A*24:02", "B*08:01"]
    aa = "ACDEFGHIKLMNPQRSTVWY"
    cands = []
    for pi in range(6):
        n, k = n_per[pi], pos_per[pi]
        rec_idx = set(rng.choice(n, k, replace=False).tolist())
        for j in range(n):
            recognized = j in rec_idx
            base = 1.0 if recognized else 0.0
            length = int(rng.integers(8, 12))
            pep = "".join(rng.choice(list(aa), length))
            cands.append(OrderedDict([
                ("patient", f"S{pi+1}"), ("candidate", f"S{pi+1}_{alleles[pi%6]}_{pep}"),
                ("mhc_allele", alleles[pi % 6]), ("peptide", pep), ("pep_len", float(length)),
                ("net_affinity", float(max(1.0, rng.normal(300 - 120 * base, 120)))),
                ("measured_affinity", float(max(1.0, rng.normal(300 - 100 * base, 150)))),
                ("tumor_abundance", float(max(0.0, rng.normal(30 + 25 * base, 20)))),
                ("binding_stability", float(max(0.0, rng.normal(0.5 + 0.3 * base, 0.3)))),
                ("frac_hydrophobic", float(np.clip(rng.normal(0.35 + 0.1 * base, 0.15), 0, 1))),
                ("agretopicity", float(max(1e-4, rng.lognormal(-2 - base, 1.0)))),
                ("foreignness", float(np.clip(rng.normal(0.2 + 0.4 * base, 0.3), 0, 1))),
                ("number_predicting", float(rng.integers(1, 15))),
                ("recognized", recognized), ("tested", True),
            ]))
    return cands


# ---- commands -------------------------------------------------------------------------------------------

def _resolve_path(path_arg):
    p = Path(path_arg) if path_arg else DEFAULT_S4
    return p


def _guard_local(path):
    rp = str(Path(path).resolve())
    return rp.startswith(str((ROOT / ".data-cache").resolve())) or ".data-cache" in str(path)


def command_lock(args):
    """FIT on development labels, SAVE the fitted model, GENERATE picks from a label-free candidate view, and
    FREEZE picks + model + scoring code + coded patient list. Writes the committed lock before any reveal."""
    path = _resolve_path(args.path)
    if not _guard_local(path):
        print("refusing: the licensed TESLA table must live under .data-cache/ (git-ignored).")
        return 2
    if not Path(path).exists():
        print(f"not found: {path} (place a local TESLA Table S4 under .data-cache/).")
        return 2
    cands = load_tesla_full(path)
    model = fit_model(cands)                              # the ONLY label-reading step
    blind = blind_view(cands)                             # outcomes stripped; picks generated from this
    picks, abstain, extras = build_picks(blind, model=model)
    lock = freeze_picks(blind, picks, abstain, extras, model=model, allow_overwrite=True)
    vf.write_json(EXP / "picks-lock.json", lock)                 # committed: hashes + coded patient list
    # evidence weights carry no peptide text; commit them for inspection (fold keys are cohort ids)
    vf.write_json(EXP / "evidence-weights.json", OrderedDict([
        ("format", "qhl-vaccine-benchmark-weights/1"), ("made_utc", vf.utc_now()),
        ("k_median_number_predicting", extras["k_median_number_predicting"]),
        ("fold_weights_lopo", extras["evidence_weights_lopo"]),
        ("note", "Non-negative weights on sign-oriented features; a 0 means the data did not support the "
                 "published direction in that fold. Fit leave-one-patient-out.")]))
    print(json.dumps(lock, indent=1))
    return 0


def command_reveal(args):
    """VERIFY the frozen patient list, model, comparator, picks and scoring code against the committed lock
    BEFORE reading any outcome. A missing or mismatched lock stops the command WITHOUT writing a score. Only
    after every check passes are the outcomes read and the SAVED picks scored directly."""
    path = _resolve_path(args.path)
    if not _guard_local(path):
        print("refusing: the licensed TESLA table must live under .data-cache/ (git-ignored).")
        return 2
    if not Path(path).exists():
        print(f"not found: {path}")
        return 2
    lock_path = EXP / "picks-lock.json"
    model_path = LOCAL / "model.json"
    manifest_path = LOCAL / "picks-manifest.json"
    if not lock_path.exists():
        print("refusing: no committed lock at experiments/vaccine-benchmark-1/picks-lock.json "
              "(run `lock` first). Not writing a score.")
        return 2
    if not model_path.exists() or not manifest_path.exists():
        print("refusing: the frozen model and/or pick manifest is missing under .data-cache/ "
              "(run `lock` first). Not writing a score.")
        return 2
    committed = vf.read_json(lock_path)
    model = vf.read_json(model_path)
    manifest = vf.read_json(manifest_path)

    # Load the FEATURE-ONLY view (the outcome column is NOT read here) and verify the lock on it. Everything
    # up to and including the gate runs without the recognition outcome being consulted.
    blind = load_features_only(path)
    checks = verify_lock(committed, model, manifest, blind)
    if not checks["ok"]:
        failed = [k for k, v in checks.items() if k != "ok" and not v]
        print("refusing: lock verification failed (" + ", ".join(failed) + "). Not writing a score.")
        print(json.dumps(checks, indent=1))
        return 3

    # Verified. ONLY NOW read the held outcomes and score the SAVED picks directly (not regenerated), matched
    # by (patient id, candidate id).
    outcomes = load_outcomes(load_tesla_full(path))
    labeled = attach_outcomes(blind, outcomes)
    frozen_picks = manifest["picks"]
    frozen_abstain = manifest["abstain"]
    frozen_extras = OrderedDict([
        ("control_per_shift", manifest["control_per_shift"]),
        ("evidence_weights_lopo", _fold_weights_report(model))])
    reveal = score_reveal(labeled, frozen_picks, frozen_abstain, frozen_extras)
    reveal["lock_verification"] = checks
    reveal["picks_hash_matches_committed_lock"] = checks["picks_manifest_sha256"]
    reveal["picks_manifest_sha256"] = committed["picks_manifest_sha256"]
    reveal["model_sha256"] = committed["model_sha256"]
    reveal["scoring_code_sha256"] = committed["scoring_code_sha256"]
    reveal["power"] = power_needed(discordant_rate=_observed_discordant_rate(reveal))
    vf.write_json(EXP / "reveal.json", reveal)                   # cohort aggregates + coded rows: safe to commit
    vf.write_json(LOCAL / "reveal-full.json", reveal)            # local copy
    print(json.dumps(OrderedDict([
        ("lock_verification", reveal["lock_verification"]),
        ("summary_ge1_hit_rate", reveal["summary_ge1_hit_rate"]),
        ("paired_contrast", reveal["paired_contrast"]),
        ("gained", reveal["patients_gained_a_hit_vs_baseline"]),
        ("lost", reveal["patients_lost_a_hit_vs_baseline"]),
        ("power", reveal["power"])]), indent=1))
    return 0


def _observed_discordant_rate(reveal):
    pc = reveal["paired_contrast"]
    n = pc["n_paired_patients"] or 1
    disc = pc["discordant_challenger_only"] + pc["discordant_comparator_only"]
    return max(0.01, disc / n)


# canonical feature-only colmap (each field maps to itself) for generic/test TSVs
CANONICAL_COLMAP = OrderedDict([(k, k) for k in (
    "patient", "mhc_allele", "peptide", "net_affinity_rank", "tumor_abundance",
    "binding_stability", "frac_hydrophobic", "agretopicity", "foreignness")])
_COLMAPS = {"improve": IMPROVE_COLMAP, "canonical": CANONICAL_COLMAP}
# outcomes-file colmap per feature colmap (the EVALUATOR's held file; read only after the lock verifies)
_OUTCOME_COLMAPS = {
    "improve": OrderedDict([("patient", "Patient"), ("peptide", "Mut_peptide"),
                            ("mhc_allele", "HLA_allele"), ("response", "response")]),
    "canonical": OrderedDict([("patient", "patient"), ("peptide", "peptide"),
                              ("mhc_allele", "mhc_allele"), ("response", "response")]),
}


def command_predict_external(args):
    """EXTERNAL prediction: load a FEATURE-ONLY cohort and an ALREADY-FITTED shared (model/2) model, generate
    each method's picks from the label-free features, and FREEZE them. No outcome is read anywhere here."""
    colmap = _COLMAPS[args.colmap]
    id_cols = ("candidate", "Sample") if args.colmap == "canonical" else ("Sample",)
    features = load_external_features(args.features, colmap=colmap, id_cols=id_cols)
    model = vf.read_json(args.model)
    if model.get("format") != SHARED_MODEL_FORMAT:
        print(f"refusing: {args.model} is not a shared model ({SHARED_MODEL_FORMAT}).")
        return 2
    comparator, challenger = args.comparator, args.challenger
    score_fns = OrderedDict([
        (comparator, binding_scores),
        (challenger, lambda c: apply_shared_model(model, c)),
    ])
    picks, abstain = build_external_picks(features, score_fns)
    out_dir = Path(args.out_dir) if args.out_dir else (LOCAL / "external")
    lock = freeze_external(features, picks, abstain, model, challenger, comparator, out_dir)
    print(json.dumps(lock, indent=1))
    return 0


def command_reveal_external(args):
    """EXTERNAL reveal (EVALUATOR step): verify the committed external lock on the FEATURE-ONLY cohort BEFORE
    the outcomes file is opened. A missing/mismatched lock stops the command WITHOUT opening the outcomes file
    and WITHOUT writing a score. Only after every check passes is the SEPARATE outcomes file opened and the
    frozen picks scored, matched by (patient id, candidate id)."""
    colmap = _COLMAPS[args.colmap]
    id_cols = ("candidate", "Sample") if args.colmap == "canonical" else ("Sample",)
    lock_dir = Path(args.lock_dir) if args.lock_dir else (LOCAL / "external")
    lock_path = lock_dir / "picks-lock.json"
    model_path = lock_dir / "model.json"
    manifest_path = lock_dir / "picks-manifest.json"
    for p in (lock_path, model_path, manifest_path):
        if not p.exists():
            print(f"refusing: missing {p} (run predict-external first). Not opening outcomes, not scoring.")
            return 2
    committed = vf.read_json(lock_path)
    model = vf.read_json(model_path)
    manifest = vf.read_json(manifest_path)
    challenger = committed.get("challenger")
    comparator = committed.get("comparator")

    # FEATURE-ONLY load + verify. The outcomes file (args.outcomes) is NOT opened above this gate.
    features = load_external_features(args.features, colmap=colmap, id_cols=id_cols)
    checks = verify_external(committed, model, manifest, features, challenger, comparator)
    if not checks["ok"]:
        failed = [k for k, v in checks.items() if k != "ok" and not v]
        print("refusing: external lock verification failed (" + ", ".join(failed) +
              "). Outcomes file NOT opened, no score written.")
        print(json.dumps(checks, indent=1))
        return 3

    # Verified. ONLY NOW open the SEPARATE held-outcomes file and score the frozen picks.
    outcomes = load_external_outcomes(args.outcomes, colmap=_OUTCOME_COLMAPS[args.colmap], id_cols=id_cols)
    labeled = attach_outcomes(features, outcomes)
    reveal = score_external_reveal(labeled, manifest["picks"], manifest["abstain"], challenger, comparator)
    reveal["lock_verification"] = checks
    reveal["picks_manifest_sha256"] = committed["picks_manifest_sha256"]
    reveal["model_sha256"] = committed["model_sha256"]
    reveal["scoring_code_sha256"] = committed["scoring_code_sha256"]
    vf.write_json(lock_dir / "reveal.json", reveal)
    print(json.dumps(OrderedDict([
        ("lock_verification", reveal["lock_verification"]),
        ("summary_ge1_hit_rate", reveal["summary_ge1_hit_rate"]),
        ("paired_contrast", reveal["paired_contrast"]),
        ("gained", reveal["patients_gained_a_hit_vs_comparator"]),
        ("lost", reveal["patients_lost_a_hit_vs_comparator"]),
        ("missed_by_both", reveal["patients_missed_by_both"]),
        ("indeterminate", reveal["patients_indeterminate"])]), indent=1))
    return 0


def command_rag(args):
    """DEVELOPMENT RAG comparison (Part 4). Four methods, same pool/budget, whole-patient hold-out. Picks are
    generated on a label-free view and FROZEN (dev-rag lock) before the reveal scores them with the frozen
    scoring primitives. TESLA is development; this is not the sealed external test. Writes only a CODED
    aggregate to the experiment dir; the pick manifest + model stay under .data-cache/."""
    path = _resolve_path(args.path)
    if args.synthetic:
        full = synthetic_fixture()
        src = OrderedDict([("source_study", "SYNTHETIC"), ("source_pmid", "0")])
    else:
        if not _guard_local(path):
            print("refusing: the licensed TESLA table must live under .data-cache/ (git-ignored).")
            return 2
        if not Path(path).exists():
            print(f"not found: {path} (place a local TESLA Table S4 under .data-cache/).")
            return 2
        full = load_tesla_full(path)
        src = DEV_SOURCE

    tested = [c for c in full if c.get("tested")]
    index_rows = load_evidence_index_tsv(args.index) if args.index else evidence_rows(tested, source=src)
    maps = rag_score_maps(full, index_rows)
    challenger, comparator = "shared_model_plus_retrieval", "shared_model"

    # picks on the label-free view, then freeze (picks + deployable model + scoring code + coded ids)
    blind = blind_view(full)
    score_fns = OrderedDict((m, (lambda c, mm=mp: mm)) for m, mp in maps.items())
    picks, abstain = build_external_picks(blind, score_fns)

    byp = _by_patient(full)
    deploy_feats = {}
    for q in sorted(byp):
        deploy_feats.update(_feats_for(byp[q], index_rows, exclude_donors={q}))
    deploy_model = fit_rag_model(tested, deploy_feats, source=src["source_study"])

    out_dir = Path(args.out_dir) if args.out_dir else (LOCAL / "rag")
    lock = freeze_external(blind, picks, abstain, deploy_model, challenger, comparator, out_dir)
    manifest = vf.read_json(out_dir / "picks-manifest.json")
    checks = verify_external(lock, deploy_model, manifest, blind, challenger, comparator)
    if not checks["ok"]:
        failed = [k for k, v in checks.items() if k != "ok" and not v]
        print("refusing: dev-rag lock verification failed (" + ", ".join(failed) + "); no score written.")
        return 3

    # verified -> score (TESLA development outcomes; not the sealed external test)
    rv = score_external_reveal(full, manifest["picks"], manifest["abstain"], challenger, comparator)
    rv_vs_binding = score_external_reveal(full, manifest["picks"], manifest["abstain"],
                                          challenger, "binding_baseline")
    rv_vs_shuffle = score_external_reveal(full, manifest["picks"], manifest["abstain"],
                                          challenger, "retrieval_shuffled_control")
    patients = list(byp)
    coded = coded_ids(full)
    helped = rv["patients_gained_a_hit_vs_comparator"]
    hurt = rv["patients_lost_a_hit_vs_comparator"]

    # Task-4 reporting: each patient's result (shared model vs binding baseline), the per-fold learned weights
    # (weights do learn, and differ by fold), and the GLOBAL product-model weights (the exact weights a coded
    # case loads via vaccine_case.load_real_model). A learned weight of zero is acceptable and expected here.
    per_patient_coded = [OrderedDict([
        ("coded_id", r["coded_id"]), ("eligible", r["eligible"]),
        ("binding_baseline", r["binding_baseline"]["status"]),
        ("shared_model", r["shared_model"]["status"]),
        ("shared_model_plus_retrieval", r["shared_model_plus_retrieval"]["status"]),
    ]) for r in rv["per_patient"]]
    lopo_weights = OrderedDict()
    for p in sorted(byp):
        train = [c for c in full if c["patient"] != p and c.get("tested")]
        lopo_weights[coded[p]] = fit_shared_model(train)["weights"]
    product_model = fit_shared_model(tested)
    product_model_weights = product_model["weights"]

    agg = OrderedDict([
        ("format", "qhl-vaccine-benchmark-rag-reveal/1"), ("made_utc", vf.utc_now()),
        ("research_use_only", True),
        ("data", "SYNTHETIC fixture" if args.synthetic else "TESLA Table S4 (licensed, development only)"),
        ("question", "At budget 3, does retrieving prior recognition observations help find >=1 recognized "
                     "candidate for more patients than binding ranking and the no-retrieval model?"),
        ("endpoint", ">=1 confirmed recognized candidate in up to three picks, per eligible patient"),
        ("budget", PICKS), ("n_patients", rv["n_patients"]), ("n_eligible", rv["n_eligible"]),
        ("evidence_index", OrderedDict([
            ("format", EVIDENCE_INDEX_FORMAT), ("n_rows", len(index_rows)),
            ("sources", sorted({f"{r['source_study']} (PMID {r['source_pmid']})" for r in index_rows})),
            ("match_keys", list(RETRIEVAL_FEATURES)), ("kmer", RAG_KMER),
            ("holdout", "whole-patient (nested at fit time); sealed-test PMIDs excluded"),
            ("digest_sha256", vf.sha256_text(_canonical(index_rows)))])),
        ("summary_ge1_hit_rate", rv["summary_ge1_hit_rate"]),
        ("per_patient", per_patient_coded),
        ("shared_model_lopo_weights", lopo_weights),
        ("product_model", OrderedDict([
            ("format", product_model["format"]),
            ("trained_on", product_model["trained_on"]),
            ("n_train_candidates", product_model["n_train_candidates"]),
            ("weights", product_model_weights),
            ("note", "Global shared-model/2 fit on ALL tested TESLA candidates — the exact weights a coded "
                     "case loads at vaccine_case.load_real_model. A learned weight of zero is acceptable."),
        ])),
        ("retrieval_changed_pick_vs_shared_model",
            _picks_change_count(manifest["picks"], challenger, comparator, patients)),
        ("retrieval_changed_pick_vs_binding_baseline",
            _picks_change_count(manifest["picks"], challenger, "binding_baseline", patients)),
        ("paired_contrast_vs_shared_model", rv["paired_contrast"]),
        ("paired_contrast_vs_binding_baseline", rv_vs_binding["paired_contrast"]),
        ("paired_contrast_vs_shuffled_control", rv_vs_shuffle["paired_contrast"]),
        ("patients_gained_a_hit_vs_shared_model", helped),
        ("patients_lost_a_hit_vs_shared_model", hurt),
        ("patients_missed_by_both_vs_shared_model", rv["patients_missed_by_both"]),
        ("patients_indeterminate", rv["patients_indeterminate"]),
        ("one_case_retrieval_helped", helped[0] if helped else None),
        ("one_case_retrieval_hurt", hurt[0] if hurt else None),
        ("picks_manifest_sha256", lock["picks_manifest_sha256"]),
        ("model_sha256", lock["model_sha256"]),
        ("scoring_code_sha256", lock["scoring_code_sha256"]),
        ("lock_verification", checks),
        ("note", "Development-only. Picks frozen before scoring; whole-patient hold-out. The evidence index is "
                 "the in-hand corpus (see dev-set-and-index.md); CEDAR/Muller scale-up is host-gated."),
    ])
    exp_dir = ROOT / "experiments" / "vaccine-benchmark-1"
    out_name = "reveal-rag-synth.json" if args.synthetic else "reveal-rag.json"
    vf.write_json(exp_dir / out_name, agg)
    print(json.dumps(OrderedDict([
        ("data", agg["data"]),
        ("summary_ge1_hit_rate", agg["summary_ge1_hit_rate"]),
        ("retrieval_changed_pick_vs_shared_model", agg["retrieval_changed_pick_vs_shared_model"]),
        ("paired_contrast_vs_shared_model", agg["paired_contrast_vs_shared_model"]),
        ("paired_contrast_vs_shuffled_control", agg["paired_contrast_vs_shuffled_control"]),
        ("gained", helped), ("lost", hurt),
        ("missed_by_both", agg["patients_missed_by_both_vs_shared_model"]),
        ("indeterminate", agg["patients_indeterminate"]),
        ("wrote", str(exp_dir / out_name))]), indent=1))
    return 0


def command_demo(args):
    cands = synthetic_fixture()
    picks, abstain, extras = build_picks(cands)
    freeze_picks(cands, picks, abstain, extras, out_dir=LOCAL / "demo")   # never the frozen directory
    reveal = score_reveal(cands, picks, abstain, extras)
    reveal["power"] = power_needed(discordant_rate=_observed_discordant_rate(reveal))
    reveal["data"] = "SYNTHETIC fixture — public marginals only; splits/features/labels invented"
    print(json.dumps(OrderedDict([
        ("data", reveal["data"]),
        ("summary_ge1_hit_rate", reveal["summary_ge1_hit_rate"]),
        ("paired_contrast", reveal["paired_contrast"]),
        ("gained", reveal["patients_gained_a_hit_vs_baseline"]),
        ("lost", reveal["patients_lost_a_hit_vs_baseline"])]), indent=1))
    return 0


def command_power(args):
    out = OrderedDict([
        ("note", "patients needed to resolve the registered MCID on the paired >=1-hit endpoint, across a "
                 "range of plausible discordant-pair rates"),
        ("mcid_abs_rate_gain", MCID_ABS_RATE_GAIN),
        ("scenarios", [power_needed(discordant_rate=d) for d in (0.2, 0.3, 0.4, 0.5)]),
    ])
    print(json.dumps(out, indent=1))
    return 0


def command_shared_model(args):
    """Fit the GLOBAL shared-model/2 on the TESLA development cohort and SAVE it under .data-cache/ as the
    versioned recognition model a coded vaccine case loads (vaccine_case.load_real_model). This is the ONLY
    step that reads TESLA recognition labels; the saved model is label-free and applyable. The licensed table
    stays local and only coded aggregates (weights, n, hashes) are printed."""
    path = _resolve_path(args.tesla)
    if not _guard_local(path):
        print("refusing: the licensed TESLA table must live under .data-cache/ (git-ignored).")
        return 2
    if not Path(path).exists():
        print(f"not found: {path} (place a local TESLA Table S4 under .data-cache/).")
        return 2
    full = load_tesla_full(path)
    tested = [c for c in full if c.get("tested")]
    model = fit_shared_model(tested, source="TESLA Table S4 (Wells et al., Cell 2020; PMID 33038342)")
    n_patients = len({c["patient"] for c in tested})
    model["training_cohort"] = ("TESLA development cohort (Wells et al., Cell 2020): individually tested "
                                f"neoantigen candidates, {n_patients} patients")
    model["source_pmid"] = "33038342"
    model["synthetic"] = False
    model["n_patients"] = n_patients
    # Stamp a GENUINE-provenance block (training manifest + self-recorded fingerprint). This is what lets a
    # coded case load the model as real; a placeholder/fixture never carries this stamp and is rejected. The
    # training-data fingerprint ties the model to the exact licensed TESLA workbook it was fitted on.
    import hashlib as _hashlib
    import vaccine_case as _vc
    training_data_sha256 = _hashlib.sha256(Path(path).read_bytes()).hexdigest()
    manifest = OrderedDict([
        ("source", "TESLA Table S4 (Wells et al., Cell 2020; PMID 33038342)"),
        ("source_pmid", "33038342"),
        ("endpoint", "existing per-candidate T-cell recognition (pMHC); NOT a vaccine-induced endpoint and "
                     "NOT a probability of patient benefit"),
        ("training_data_file", Path(path).name),
        ("training_data_sha256", training_data_sha256),
        ("n_train_candidates", model["n_train_candidates"]),
        ("n_patients", n_patients),
        ("features", list(model.get("features") or SHARED_FEATURES)),
        ("fit", OrderedDict([("regularizer_l2", model.get("l2")), ("seed", model.get("seed"))])),
    ])
    model = _vc.stamp_genuine_model(model, manifest)
    out_path = args.out if args.out else (LOCAL / "shared-model.json")
    if not _guard_local(out_path):
        print("refusing: the fitted real model must be written under .data-cache/ (git-ignored).")
        return 2
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    vf.write_json(Path(out_path), model)
    print(json.dumps(OrderedDict([
        ("wrote", str(out_path)),
        ("format", model["format"]),
        ("trained_on", model["trained_on"]),
        ("training_cohort", model["training_cohort"]),
        ("n_patients", model["n_patients"]),
        ("n_train_candidates", model["n_train_candidates"]),
        ("weights", model["weights"]),
        ("model_sha256", _model_sha256(model)),
    ]), indent=1))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sm = sub.add_parser("shared-model")
    sm.add_argument("--tesla", default=None, help="local TESLA Table S4 xlsx under .data-cache/")
    sm.add_argument("--out", default=None, help="output path (default .data-cache/vaccine-benchmark-1/shared-model.json)")
    for name in ("lock", "reveal"):
        pr = sub.add_parser(name)
        pr.add_argument("path", nargs="?", default=None)
    sub.add_parser("demo")
    sub.add_parser("power")
    pe = sub.add_parser("predict-external")
    pe.add_argument("--features", required=True)
    pe.add_argument("--model", required=True)
    pe.add_argument("--out-dir", dest="out_dir", default=None)
    pe.add_argument("--colmap", choices=list(_COLMAPS), default="improve")
    pe.add_argument("--comparator", default="binding_baseline")
    pe.add_argument("--challenger", default="shared_model")
    re_ = sub.add_parser("reveal-external")
    re_.add_argument("--features", required=True)
    re_.add_argument("--outcomes", required=True)
    re_.add_argument("--lock-dir", dest="lock_dir", default=None)
    re_.add_argument("--colmap", choices=list(_COLMAPS), default="improve")
    rg = sub.add_parser("rag")
    rg.add_argument("path", nargs="?", default=None)
    rg.add_argument("--index", default=None, help="optional external evidence-index TSV (else TESLA in-hand)")
    rg.add_argument("--out-dir", dest="out_dir", default=None)
    rg.add_argument("--synthetic", action="store_true", help="run on the synthetic fixture (no licensed data)")
    args = parser.parse_args(argv)
    return {"lock": command_lock, "reveal": command_reveal,
            "demo": command_demo, "power": command_power,
            "predict-external": command_predict_external,
            "reveal-external": command_reveal_external,
            "shared-model": command_shared_model,
            "rag": command_rag}[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
