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

Research-use only. Nothing here is a treatment recommendation.
"""
import argparse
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
            ("net_affinity", _f(r.get("NETMHC_PAN_BINDING_AFFINITY"))),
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


def binding_scores(cands):
    """Established comparator: higher score = stronger predicted binder. Non-binders (no affinity) get -inf."""
    out = {}
    for c in cands:
        a = c["net_affinity"]
        out[(c["patient"], c["candidate"])] = (-a if a is not None else -1e18)
    return out


def evidence_scores_lopo(cands, l2=L2):
    """Transparent evidence model, leave-one-patient-out. For each held-out patient, standardize + fit a
    non-negative ridge logistic on the OTHER patients' individually-tested candidates, then score the held-out
    patient's candidates. Returns (scores dict, fold_weights dict) — weights are reported in full."""
    byp = _by_patient(cands)
    patients = list(byp)
    scores = {}
    fold_weights = OrderedDict()
    for held in patients:
        train = [c for c in cands if c["patient"] != held and c["tested"]]
        Xtr = _feature_matrix(train)
        ytr = np.array([1.0 if c["recognized"] else 0.0 for c in train])
        mu, sd = _standardize_fit(Xtr)
        Xtr_z = _apply_standardize(Xtr, mu, sd)
        w, b = _fit_nonneg_logistic(Xtr_z, ytr, l2=l2)
        fold_weights[held] = OrderedDict(
            [("bias", round(float(b), 4))] +
            [(f, round(float(w[i]), 4)) for i, f in enumerate(EVIDENCE_FEATURES)])
        Xhe = _apply_standardize(_feature_matrix(byp[held]), mu, sd)
        z = Xhe @ w + b
        p = 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))
        for c, pi in zip(byp[held], p):
            scores[(c["patient"], c["candidate"])] = float(pi)
    return scores, fold_weights


def wrong_patient_scores(cands, shift, l2=L2):
    """The patient-match control: fit the evidence model exactly as usual (correctly matched training), but
    when scoring the held-out patient, overwrite each candidate's tumor_abundance with a value drawn (seeded)
    from a DIFFERENT patient's abundance distribution (patient list cyclically shifted by `shift`). Peptide-
    intrinsic features are untouched. If correct tumor-matching carries signal, this scores worse."""
    byp = _by_patient(cands)
    patients = list(byp)
    pos = {p: i for i, p in enumerate(patients)}
    rng = np.random.default_rng(SEED + shift)
    # abundance pool per patient (oriented log1p already applied in _oriented; here swap the RAW field then re-orient)
    raw_ab = {p: [c["tumor_abundance"] for c in byp[p] if c["tumor_abundance"] is not None] for p in patients}
    scores = {}
    for held in patients:
        train = [c for c in cands if c["patient"] != held and c["tested"]]
        Xtr = _feature_matrix(train)
        ytr = np.array([1.0 if c["recognized"] else 0.0 for c in train])
        mu, sd = _standardize_fit(Xtr)
        w, b = _fit_nonneg_logistic(_apply_standardize(Xtr, mu, sd), ytr, l2=l2)
        donor = patients[(pos[held] + shift) % len(patients)]
        donor_ab = raw_ab[donor] if raw_ab[donor] else [0.0]
        held_rows = []
        for c in byp[held]:
            c2 = dict(c)
            c2["tumor_abundance"] = float(rng.choice(donor_ab))   # mismatched tumor context
            held_rows.append(c2)
        Xhe = _apply_standardize(_feature_matrix(held_rows), mu, sd)
        z = Xhe @ w + b
        p = 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))
        for c, pi in zip(byp[held], p):
            scores[(c["patient"], c["candidate"])] = float(pi)
    return scores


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
    eligible = [c for c in cands_patient if c["net_affinity"] is not None and c["net_affinity"] <= floor]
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
    eligible = [c for c in cands_patient if c["net_affinity"] is not None and c["net_affinity"] <= floor]
    if not eligible:
        return [], True
    order = {c["candidate"]: i for i, c in enumerate(cands_patient)}
    key = (lambda c: (scores_patient[c["candidate"]], -order[c["candidate"]]))
    ranked = sorted(eligible, key=key, reverse=not lower_is_better)
    if lower_is_better:
        ranked = sorted(eligible, key=lambda c: (scores_patient[c["candidate"]], order[c["candidate"]]))
    return ranked[:budget], False


# ---- build every method's picks (the frozen object; candidate ids only, no labels) ----------------------

def build_picks(cands):
    """Produce each method's per-patient picks. NO recognition label is read here — this is the pre-reveal
    object that gets hashed. Returns (picks, extras) where picks[method][patient] = [candidate ids]."""
    byp = _by_patient(cands)
    ev_scores, ev_weights = evidence_scores_lopo(cands)
    bind = binding_scores(cands)
    npred_all = [c["number_predicting"] for c in cands if c["number_predicting"] is not None]
    k_med = float(np.median(npred_all)) if npred_all else 1.0

    picks = OrderedDict((m, OrderedDict()) for m in METHOD_ORDER)
    abstain = OrderedDict((m, OrderedDict()) for m in METHOD_ORDER)

    # control: average picks are not well-defined; instead we keep per-shift picks and aggregate at scoring.
    control_shift_scores = {s: wrong_patient_scores(cands, s) for s in CONTROL_SHIFTS}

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


def score_reveal(cands, picks, abstain, extras):
    """Score each method's frozen picks: the >=1-hit endpoint, hits/patient, complete misses, abstentions,
    outcome-unknown, and the paired challenger-vs-comparator contrast with a patient-clustered bootstrap.
    Untested picks are UNKNOWN (never a negative, never a hit)."""
    byp = _by_patient(cands)
    code = coded_ids(cands)
    cands_by_id = {c["candidate"]: c for c in cands}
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
            if rec["abstained"]:
                hits.append(None)
            else:
                gh, *_ = _hit_row(cands_by_id, rec["picks"])
                hits.append(1 if gh else 0)
        vals = [h for h in hits if h is not None]
        return (float(np.mean(vals)) if vals else None)

    per_patient = []
    method_rows = {m: [] for m in METHOD_ORDER}
    for p in patients:
        row = OrderedDict([("coded_id", code[p]), ("pool_candidates", len(byp[p])),
                           ("eligible", eligible[p])])
        for m in ("binding_baseline", "evidence_model", "shortlist_selection"):
            if abstain[m][p]:
                status = "abstained"; got = None; nh = ntp = nu = 0
            else:
                got, nh, ntp, nu = _hit_row(cands_by_id, picks[m][p])
                status = "unknown_outcome" if (ntp == 0 and nu > 0) else ("hit" if got else "miss")
            row[m] = OrderedDict([("status", status), ("hits", nh), ("tested_picks", ntp),
                                  ("unknown_picks", nu)])
            method_rows[m].append(1 if status == "hit" else (0 if status in ("miss",) else None))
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

def freeze_picks(cands, picks, abstain, extras):
    """Write the per-method picks (candidate ids only, no labels) to a local manifest and hash its canonical
    JSON. The manifest stays under .data-cache/ (candidate ids embed licensed peptide sequences); only the hash
    and the method/constant spec are committed. Returns the committed lock object."""
    code = coded_ids(cands)
    # The hashed object is the PICK CONTENT only — no timestamp — so the digest is stable across runs and the
    # reveal can verify the committed hash. The written manifest additionally carries made_utc for provenance.
    hashable = OrderedDict([
        ("format", "qhl-vaccine-benchmark-picks/1"),
        ("budget", PICKS), ("binder_floor_nm", BINDER_FLOOR_NM),
        ("methods", list(METHOD_ORDER)),
        ("picks", picks), ("abstain", abstain),
        ("control_per_shift", extras["control_per_shift"]),
        ("coded_ids", code),
    ])
    canon = json.dumps(hashable, sort_keys=True, default=list)
    digest = vf.sha256_text(canon)
    manifest = OrderedDict([("made_utc", vf.utc_now()), ("picks_sha256", digest)] + list(hashable.items()))
    LOCAL.mkdir(parents=True, exist_ok=True)
    vf.write_json(LOCAL / "picks-manifest.json", manifest)         # stays local (embeds peptide ids)
    lock = OrderedDict([
        ("format", "qhl-vaccine-benchmark-lock/1"),
        ("made_utc", vf.utc_now()),
        ("budget", PICKS), ("binder_floor_nm", BINDER_FLOOR_NM),
        ("methods", list(METHOD_ORDER)),
        ("evidence_features_oriented", list(EVIDENCE_FEATURES)),
        ("challenger", CHALLENGER), ("comparator", COMPARATOR),
        ("redundancy_rule", REDUNDANCY_LABEL),
        ("control_shifts", list(CONTROL_SHIFTS)),
        ("picks_manifest_sha256", digest),
        ("note", "The per-method pick manifest (candidate ids) stays under .data-cache/; this committed lock "
                 "carries only its hash so the picks cannot be edited after the labels are read."),
    ])
    return lock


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
    path = _resolve_path(args.path)
    if not _guard_local(path):
        print("refusing: the licensed TESLA table must live under .data-cache/ (git-ignored).")
        return 2
    if not Path(path).exists():
        print(f"not found: {path} (place a local TESLA Table S4 under .data-cache/).")
        return 2
    cands = load_tesla_full(path)
    picks, abstain, extras = build_picks(cands)
    lock = freeze_picks(cands, picks, abstain, extras)
    vf.write_json(EXP / "picks-lock.json", lock)                 # committed: hash + spec, before the reveal
    # evidence weights are not label-free (fit on labels) but carry no peptide text; commit them for inspection
    vf.write_json(EXP / "evidence-weights.json", OrderedDict([
        ("format", "qhl-vaccine-benchmark-weights/1"), ("made_utc", vf.utc_now()),
        ("k_median_number_predicting", extras["k_median_number_predicting"]),
        ("fold_weights_lopo", extras["evidence_weights_lopo"]),
        ("note", "Non-negative weights on sign-oriented features; a 0 means the data did not support the "
                 "published direction in that fold. Fit leave-one-patient-out.")]))
    print(json.dumps(lock, indent=1))
    return 0


def command_reveal(args):
    path = _resolve_path(args.path)
    if not _guard_local(path):
        print("refusing: the licensed TESLA table must live under .data-cache/ (git-ignored).")
        return 2
    if not Path(path).exists():
        print(f"not found: {path}")
        return 2
    cands = load_tesla_full(path)
    picks, abstain, extras = build_picks(cands)
    # verify the picks match the committed hash before scoring
    lock = freeze_picks(cands, picks, abstain, extras)
    committed = None
    if (EXP / "picks-lock.json").exists():
        committed = vf.read_json(EXP / "picks-lock.json").get("picks_manifest_sha256")
    reveal = score_reveal(cands, picks, abstain, extras)
    reveal["picks_hash_matches_committed_lock"] = (committed == lock["picks_manifest_sha256"])
    reveal["picks_manifest_sha256"] = lock["picks_manifest_sha256"]
    reveal["power"] = power_needed(discordant_rate=_observed_discordant_rate(reveal))
    vf.write_json(EXP / "reveal.json", reveal)                   # cohort aggregates + coded rows: safe to commit
    vf.write_json(LOCAL / "reveal-full.json", reveal)            # local copy
    print(json.dumps(OrderedDict([
        ("summary_ge1_hit_rate", reveal["summary_ge1_hit_rate"]),
        ("paired_contrast", reveal["paired_contrast"]),
        ("gained", reveal["patients_gained_a_hit_vs_baseline"]),
        ("lost", reveal["patients_lost_a_hit_vs_baseline"]),
        ("power", reveal["power"]),
        ("picks_hash_matches_committed_lock", reveal["picks_hash_matches_committed_lock"])]), indent=1))
    return 0


def _observed_discordant_rate(reveal):
    pc = reveal["paired_contrast"]
    n = pc["n_paired_patients"] or 1
    disc = pc["discordant_challenger_only"] + pc["discordant_comparator_only"]
    return max(0.01, disc / n)


def command_demo(args):
    cands = synthetic_fixture()
    picks, abstain, extras = build_picks(cands)
    freeze_picks(cands, picks, abstain, extras)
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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("lock", "reveal"):
        pr = sub.add_parser(name)
        pr.add_argument("path", nargs="?", default=None)
    sub.add_parser("demo")
    sub.add_parser("power")
    args = parser.parse_args(argv)
    return {"lock": command_lock, "reveal": command_reveal,
            "demo": command_demo, "power": command_power}[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
