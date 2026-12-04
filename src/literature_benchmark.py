#!/usr/bin/env python3
"""Do published experiments improve held-out prediction of the 24-hour change in cycling-cell fraction?

    python src/literature_benchmark.py run          # features, training-fold weights, benchmark, examples
    python src/literature_benchmark.py example      # print the worked example from the local predictions

Rules: experiments/literature-evidence-1/plan.json (models, benchmark, controls, example). Every number is a
development result: no claim of improvement holds until the frozen model meets data it has never seen.

Held-out conditions, metric and bootstrap are cell-state task 1's (leave one plate out with the target's cell
line also excluded; treatment-macro mean absolute error; two-way cluster bootstrap, 2,000 draws, seed
20261204). Literature features come only from the frozen corpus (on or before 2025-02-19) and never from a
Tahoe outcome. Weights are fitted separately for every held-out (plate, cell line) on training conditions
only, with each training condition's drug-and-dose value computed out of fold.

Committed: result.json, result.md and example.json (aggregates and the two examples). Local only:
.data-cache/literature-evidence-1/predictions.json.gz and evidence-index.json.gz (row level).
"""

from __future__ import annotations

import argparse
import gzip
import itertools
import json
import math
import sys
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import cell_state as cs  # noqa: E402
import literature_corpus as lc  # noqa: E402

RESULT_PATH = lc.EXP_DIR / "result.json"
RESULT_MD = lc.EXP_DIR / "result.md"
EXAMPLE_PATH = lc.EXP_DIR / "example.json"
PRED_LOCAL = lc.LOCAL / "predictions.json.gz"
INDEX_LOCAL = lc.LOCAL / "evidence-index.json.gz"
REPEATABILITY = ROOT / "experiments" / "tahoe-cell-state-1" / "plate-repeatability.json"
SEED = 20261204
N_BOOT = 2000                     # plan.json benchmark.uncertainty
MIN_INNER = 5
DOSE_WINDOW = 10.0
A_FALLBACK = 0.5
WORKED = {"drug": "Abemaciclib", "dose_uM": 0.05, "cell_line": "CVCL_0023", "plate": "plate13"}
MODEL_FEATURES = OrderedDict([
    ("L0", ("m",)),
    ("L1", ("m", "EA", "EB", "EC")),
    ("L1_swap", ("m", "EA_swap", "EB_swap", "EC_swap")),
    ("L1_A_only", ("m", "EA")),
    ("L1_B_only", ("m", "EB")),
    ("L1_C_only", ("m", "EC")),
    ("planted", ("m", "planted")),
    ("noise", ("m", "noise")),
])
STATUS = ("Development result. Literature features come from a corpus frozen at 2025-02-19 and never from a "
          "Tahoe outcome; weights are fitted on training folds only. Not an independent test.")


# --------------------------------------------------------------------------- evidence -> features

class Evidence:
    """Per compound: type A records, directional records (B), mechanism records (C) and potency."""

    def __init__(self, records, compound_keys):
        self.A, self.B, self.C, self.pot = defaultdict(list), defaultdict(list), defaultdict(list), defaultdict(list)
        for r in records:
            if not r["accepted"] or r.get("duplicate_of"):
                continue
            k = r["compound_key"]
            if r["channel"] == "chembl_potency" and r.get("potency_uM"):
                self.pot[k].append(r)
            elif r["evidence_type"] == "A":
                self.A[k].append(r)
            elif r["evidence_type"] == "B":
                self.B[k].append(r)
            elif r["evidence_type"] == "C":
                self.C[k].append(r)
        self.keys = list(compound_keys)
        self._cache = {}

    def swapped(self, partner):
        """Evidence in which compound k carries the records of partner[k]."""
        out = Evidence([], self.keys)
        for k in self.keys:
            p = partner.get(k, k)
            out.A[k], out.B[k], out.C[k], out.pot[k] = self.A[p], self.B[p], self.C[p], self.pot[p]
        return out

    def potency(self, k):
        vals = [r["potency_uM"] for r in self.pot[k]]
        return float(np.median(vals)) if vals else None

    def activity(self, k, dose):
        P = self.potency(k)
        if P is None:
            return A_FALLBACK, "no IC50/GI50 in human cell lines: a(dose) = 0.5 (prespecified fallback)"
        return dose / (dose + P), f"a(dose) = {dose:g} / ({dose:g} + {P:.3g}) from the median IC50/GI50 of " \
                                  f"{len(self.pot[k])} records"

    def features(self, k, dose, cvcl):
        key = (k, dose, cvcl)
        if key in self._cache:
            return self._cache[key]
        a, a_reason = self.activity(k, dose)
        inwin = [r for r in self.A[k] if r["dose_uM"] and abs(math.log10(r["dose_uM"] / dose)) <= math.log10(DOSE_WINDOW)]
        same = [r for r in inwin if r.get("cellosaurus_id") and r["cellosaurus_id"] == cvcl]
        used_A = same or inwin
        EA = float(np.median([r["effect_pp"] for r in used_A])) if used_A else None
        if used_A:
            ea_reason = (f"median of {len(used_A)} directly compatible measurement(s) "
                         f"{'in this cell line' if same else 'in other cell lines'} within 10-fold of the dose")
        elif self.A[k]:
            closest = min(self.A[k], key=lambda r: abs(math.log10(r["dose_uM"] / dose)))
            ea_reason = (f"no directly compatible measurement within 10-fold of {dose:g} uM; closest: "
                         f"{closest['dose_uM']:g} uM in {closest['cell_model']} (counts as other-context evidence)")
        else:
            ea_reason = "no directly compatible measurement of this compound"
        b_recs = list(self.B[k]) + [r for r in self.A[k] if r not in inwin]
        papers = defaultdict(list)
        for r in b_recs:
            papers[r.get("source_record_key") or r.get("chembl_doc_id") or r["record_id"]].append(r["direction"])
        if papers:
            dir_b = float(np.mean([np.mean(v) for v in papers.values()]))
            EB = a * dir_b
            eb_reason = f"{len(papers)} source(s) with a direction; mean direction {dir_b:+.2f} x a(dose) {a:.2f}"
        else:
            EB, eb_reason = None, "no other-context cell-cycle record with a direction"
        c_dirs = [r["direction"] for r in self.C[k] if r["direction"]]
        if c_dirs:
            EC = a * float(np.mean(c_dirs))
            ec_reason = f"mechanism direction {np.mean(c_dirs):+.2f} x a(dose) {a:.2f}"
        else:
            EC, ec_reason = None, "no mechanism in the prespecified map"
        out = OrderedDict(
            EA=EA, EB=EB, EC=EC, a=a, a_reason=a_reason, EA_reason=ea_reason, EB_reason=eb_reason, EC_reason=ec_reason,
            A_ids=[r["record_id"] for r in used_A], A_same_line=bool(same),
            B_ids=[r["record_id"] for r in b_recs], C_ids=[r["record_id"] for r in self.C[k] if r["direction"]],
            studied=bool(self.A[k]))
        self._cache[key] = out
        return out


def swap_partners(counts):
    """counts: compound -> eligible corpus records. Adjacent ranks swap; with an odd count the last three rotate."""
    order = sorted(counts, key=lambda k: (counts[k], k))
    partner = {}
    n = len(order)
    pairs_end = n - 3 if n % 2 else n
    for i in range(0, pairs_end, 2):
        a, b = order[i], order[i + 1]
        partner[a], partner[b] = b, a
    if n % 2 and n >= 3:
        a, b, c = order[-3:]
        partner[a], partner[b], partner[c] = b, c, a
    return partner


# --------------------------------------------------------------------------- fitting

def irls_lad(Z, y, w, iters=150, tol=1e-9):
    sw = np.sqrt(w)
    beta = np.linalg.lstsq(Z * sw[:, None], y * sw, rcond=None)[0]
    prev = np.inf
    for _ in range(iters):
        r = y - Z @ beta
        obj = float(np.sum(w * np.abs(r)))
        if prev - obj < tol * max(1.0, obj):
            break
        prev = obj
        ww = w / np.maximum(np.abs(r), 1e-6)
        A = (Z * ww[:, None]).T @ Z
        beta = np.linalg.solve(A + 1e-10 * np.eye(len(A)), (Z * ww[:, None]).T @ y)
    return beta, float(np.sum(w * np.abs(y - Z @ beta)))


def nonneg_lad(X, y, w):
    """Weighted least absolute deviations, free intercept, non-negative slopes: the best sign-feasible support."""
    k = X.shape[1]
    live = [i for i in range(k) if np.any(X[:, i] != 0)]
    best = None
    for r in range(len(live) + 1):
        for S in itertools.combinations(live, r):
            Z = np.column_stack([np.ones(len(y))] + [X[:, i] for i in S])
            beta, obj = irls_lad(Z, y, w)
            if np.any(beta[1:] < -1e-9):
                continue
            if best is None or obj < best[2] - 1e-9:
                coef = np.zeros(k)
                coef[list(S)] = np.maximum(beta[1:], 0)
                best = (float(beta[0]), coef, obj)
    return best[0], best[1]


class Folds:
    """Inner (out-of-fold) drug-and-dose values for every training condition of a (plate, line) fold."""

    def __init__(self, C):
        T, P, L = len(C.treatments), len(C.plates), len(C.lines)
        self.C = C
        self.S = np.zeros((T, P, L))
        self.N = np.zeros((T, P, L))
        np.add.at(self.S, (C.t, C.p, C.l), C.delta)
        np.add.at(self.N, (C.t, C.p, C.l), 1)
        self.St, self.Nt = self.S.sum((1, 2)), self.N.sum((1, 2))
        self.Sp, self.Np = self.S.sum(2), self.N.sum(2)
        self.Sl, self.Nl = self.S.sum(1), self.N.sum(1)

    def inner(self, p, l, idx):
        C = self.C
        t, q, lj = C.t[idx], C.p[idx], C.l[idx]

        def tot(A, Ap, Al, At):
            return (At[t] - Ap[t, p] - Ap[t, q] - Al[t, l] - Al[t, lj]
                    + A[t, p, l] + A[t, p, lj] + A[t, q, l] + A[t, q, lj])
        s, n = tot(self.S, self.Sp, self.Sl, self.St), tot(self.N, self.Np, self.Nl, self.Nt)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(n >= MIN_INNER, s / np.maximum(n, 1), np.nan), n


def fit_fold(args):
    p, l, targets = args
    C, F, folds = _G["C"], _G["F"], _G["folds"]
    train = np.where((C.p != p) & (C.l != l))[0]
    m_in, _ = folds.inner(p, l, train)
    ok = ~np.isnan(m_in)
    tr = train[ok]
    m_tr = m_in[ok]
    cnt = Counter(C.t[tr].tolist())
    w = np.array([1.0 / cnt[t] for t in C.t[tr]])
    y = C.delta[tr]
    out = {}
    for model, feats in MODEL_FEATURES.items():
        cols = [m_tr if f == "m" else F[f][tr] for f in feats]
        X = np.column_stack(cols)
        b, coef = nonneg_lad(X, y, w)
        out[model] = (b, coef.tolist())
    return p, l, targets, out, int(len(tr))


_G = {}


def run_folds(C, F, workers=6, log=print):
    import multiprocessing as mp
    folds = Folds(C)
    _G.update(C=C, F=F, folds=folds)
    groups = defaultdict(list)
    for i in range(len(C.delta)):
        groups[(int(C.p[i]), int(C.l[i]))].append(i)
    jobs = [(p, l, idx) for (p, l), idx in sorted(groups.items())]
    log(f"{len(jobs)} (plate, line) folds; {len(MODEL_FEATURES)} models")
    results = []
    if workers > 1:
        ctx = mp.get_context("fork")
        with ctx.Pool(workers) as pool:
            for i, r in enumerate(pool.imap_unordered(fit_fold, jobs, chunksize=4)):
                results.append(r)
                if i % 100 == 0:
                    log(f"  {i}/{len(jobs)} folds")
    else:
        results = [fit_fold(j) for j in jobs]
    return results


# --------------------------------------------------------------------------- run

def tahoe_inputs():
    data = cs.read_local_conditions()
    rows = data["rows"]
    C = cs.Conditions(rows)
    base, _ = C.baselines()
    preds, ntrain = cs.predict(C, C.delta, base)
    covered = ~np.isnan(preds[cs.COMPARATOR]) & ~np.isnan(preds[cs.PRIMARY])
    return C, preds, covered, ntrain


def compound_of(ids):
    out = {}
    for e in ids["entries"]:
        for n in e["tahoe_names"]:
            out[n] = e["compound_key"]
    return out


def build_features(C, ev, ev_swap, comp, rng):
    N = len(C.delta)
    F = {k: np.zeros(N) for k in ("EA", "EB", "EC", "EA_swap", "EB_swap", "EC_swap")}
    has = {k: np.zeros(N, bool) for k in ("EA", "EB", "EC")}
    feats, studied, same_line = [], np.zeros(N, bool), np.zeros(N, bool)
    for i in range(N):
        drug, dose = C.treatments[C.t[i]]
        k = comp[drug]
        cvcl = C.lines[C.l[i]]
        f = ev.features(k, dose, cvcl)
        g = ev_swap.features(k, dose, cvcl)
        for name in ("EA", "EB", "EC"):
            if f[name] is not None:
                F[name][i] = f[name]
                has[name][i] = True
            if g[name] is not None:
                F[name + "_swap"][i] = g[name]
        studied[i] = f["studied"]
        same_line[i] = f["A_same_line"]
        feats.append(f)
    F["planted"] = C.delta + rng.normal(0, 2.0, N)
    F["noise"] = rng.normal(0, 1.0, N)
    return F, has, feats, studied, same_line


def summarize_weights(fold_results):
    out = OrderedDict()
    for model, feats in MODEL_FEATURES.items():
        bs = np.array([r[3][model][0] for r in fold_results])
        ws = np.array([r[3][model][1] for r in fold_results])
        out[model] = OrderedDict(
            intercept={"median": float(np.median(bs)), "min": float(bs.min()), "max": float(bs.max())},
            **{f"w_{f}": {"median": float(np.median(ws[:, j])), "min": float(ws[:, j].min()),
                          "max": float(ws[:, j].max()), "folds_nonzero": int((ws[:, j] > 1e-9).sum())}
               for j, f in enumerate(feats)},
            folds=len(fold_results))
    return out


def command_run(args, log=print):
    plan = lc.load_plan()
    ids = lc.load_identifiers()
    corpus_json = json.loads(lc.CORPUS_PATH.read_text())
    import literature_extract as le
    records = le.read_records()
    comp = compound_of(ids)
    keys = [e["compound_key"] for e in ids["entries"]]
    ev = Evidence(records, keys)
    counts = {k: corpus_json["per_compound"][k]["eligible"] for k in keys}
    partner = swap_partners(counts)
    ev_swap = ev.swapped(partner)
    C, preds, covered, ntrain = tahoe_inputs()
    log(f"{len(C.delta):,} eligible conditions; {int(covered.sum()):,} covered")
    rng = np.random.default_rng(SEED)
    F, has, feats, studied, same_line = build_features(C, ev, ev_swap, comp, rng)
    log("features: " + ", ".join(f"{k} present in {int(v.sum()):,}" for k, v in has.items()))
    fold_results = run_folds(C, F, workers=args.workers, log=log)
    N = len(C.delta)
    m_out = np.where(covered, preds[cs.COMPARATOR], 0.0)
    P = {"M0": np.zeros(N), "M1": m_out.copy()}
    contrib = [None] * N
    fold_of = {}
    for p, l, targets, fits, ntr in fold_results:
        idx = np.array(targets)
        fold_of[(p, l)] = (fits, ntr)
        for model, feats_ in MODEL_FEATURES.items():
            b, coef = fits[model]
            X = np.column_stack([m_out[idx] if f == "m" else F[f][idx] for f in feats_])
            P.setdefault(model, np.full(N, np.nan))[idx] = b + X @ np.array(coef)
        b, coef = fits["L1"]
        for i in targets:
            contrib[i] = OrderedDict(b=b, w0=coef[0], wA=coef[1], wB=coef[2], wC=coef[3], m=float(m_out[i]),
                                     EA=float(F["EA"][i]), EB=float(F["EB"][i]), EC=float(F["EC"][i]))
    err = {m: np.abs(P[m] - C.delta) for m in P}
    boot = cs.Boot(C.t, C.l, len(C.treatments), len(C.lines), N_BOOT, SEED)
    anyA = has["EA"]
    pops = OrderedDict([
        ("covered (primary)", covered),
        ("all eligible", np.ones(N, bool)),
        ("covered, directly relevant evidence (E_A present)", covered & anyA),
        ("covered, published measurement in the same cell line", covered & same_line),
        ("covered, studied drug (any type A record)", covered & studied),
        ("covered, drug with no direct studies", covered & ~studied),
        ("uncovered (no Tahoe training data for the drug and dose)", ~covered),
        ("all eligible, directly relevant evidence", anyA),
    ])
    comps = [("L1", "L0"), ("L1", "M0"), ("L1", "M1"), ("L1", "L1_swap"), ("L0", "M0"), ("L0", "M1"),
             ("L1_A_only", "L0"), ("L1_B_only", "L0"), ("L1_C_only", "L0")]
    res_pops = OrderedDict()
    for name, mask in pops.items():
        if not mask.any():
            res_pops[name] = {"conditions": 0}
            continue
        full = name in ("covered (primary)", "all eligible")
        entry = OrderedDict(conditions=int(mask.sum()), treatments=int(len(set(C.t[mask].tolist()))),
                            compounds=int(len({comp[C.treatments[t][0]] for t in set(C.t[mask].tolist())})),
                            cell_lines=int(len(set(C.l[mask].tolist()))))
        for m in ("M0", "M1", "L0", "L1", "L1_swap") + (("L1_A_only", "L1_B_only", "L1_C_only") if full else ()):
            entry[m] = cs.summary(boot, err[m], mask, draws=full or m in ("L1", "L0", "M0"))
        for a, b in comps if full else comps[:4]:
            entry[f"{a} minus {b}"] = cs.summary(boot, err[a] - err[b], mask)
        res_pops[name] = entry
    prim = res_pops["covered (primary)"]["L1 minus L0"]
    lo, hi = prim["interval_95"]
    decision = "literature helps" if hi < 0 else "literature hurts" if lo > 0 else "not demonstrated"
    if decision == "literature helps":
        sw = res_pops["covered (primary)"]["L1 minus L1_swap"]["interval_95"]
        decision += " (compound-specific)" if sw[1] < 0 else " (not compound-specific: the swap control does as well)"
    planted = OrderedDict(
        planted_minus_L0=cs.summary(boot, err["planted"] - err["L0"], covered),
        noise_minus_L0=cs.summary(boot, err["noise"] - err["L0"], covered))
    weights = summarize_weights(fold_results)
    rep = json.loads(REPEATABILITY.read_text())["replicate_agreement"]["every condition measured twice (first two plates)"]
    reference = json.loads((ROOT / "experiments" / "tahoe-cell-state-1" / "result.json").read_text())["primary"]
    check = {"M0": reference["M0_no_change"]["value"], "M1": reference["M1_drug_dose"]["value"]}
    got = {"M0": res_pops["covered (primary)"]["M0"]["value"], "M1": res_pops["covered (primary)"]["M1"]["value"]}
    assert all(abs(check[k] - got[k]) < 1e-9 for k in check), (check, got)
    examples = make_examples(C, P, err, covered, has, feats, contrib, fold_of, comp, ev, records, ids)
    result = OrderedDict(
        format="qhl-literature-evidence-result/1", status=STATUS, created_utc=lc.utc_now(),
        plan_sha256=lc.sha256_text(lc.PLAN_PATH.read_text()), corpus_eligible_sha256=corpus_json["eligible_sha256"],
        question=plan["question"],
        reproduces_cell_state_task_1={"M0_covered_mae": got["M0"], "M1_covered_mae": got["M1"], "matches": True},
        decision=OrderedDict(primary="L1 minus L0 on the covered conditions", value=prim["value"],
                             interval_95=prim["interval_95"], verdict=decision,
                             rule=plan["benchmark"]["decision"]),
        repeatability_ceiling=OrderedDict(
            source="experiments/tahoe-cell-state-1/plate-repeatability.json (post hoc, descriptive)",
            conditions_measured_twice=rep["conditions"], no_change_mae_pp=rep["no_change_mae_pp"],
            ceiling_mae_pp=rep["ceiling_mae_pp"], room_pp=rep["room_pp"],
            reading="the most any predictor could gain over no change on twice-measured conditions"),
        feature_coverage=OrderedDict(
            conditions=N, E_A=int(has["EA"].sum()), E_B=int(has["EB"].sum()), E_C=int(has["EC"].sum()),
            any=int((has["EA"] | has["EB"] | has["EC"]).sum()), same_line_published=int(same_line.sum()),
            compounds_with_type_A=sum(1 for k in keys if ev.A[k]), compounds_with_B=sum(1 for k in keys if ev.B[k]),
            compounds_with_C=sum(1 for k in keys if any(r["direction"] for r in ev.C[k])),
            compounds_with_potency=sum(1 for k in keys if ev.pot[k])),
        populations=res_pops, learned_weights=weights,
        weights_reading="Weights are fitted separately for each held-out (plate, cell line) fold; the median and range "
                        "over folds are shown. w_m multiplies the drug-and-dose value; w_EA converts a published "
                        "DNA-content shift (pp) into the RNA-defined target (pp); w_EB and w_EC are pp per unit of "
                        "dose-scaled direction.",
        swap_control=OrderedDict(rule=plan["controls"]["evidence_swap"], pairs=len(partner) // 2,
                                 partner_examples={k: partner[k] for k in list(partner)[:6]}),
        planted_control=planted,
        examples=OrderedDict((k, v["summary"]) for k, v in examples.items()))
    RESULT_PATH.write_text(json.dumps(result, indent=1, default=float) + "\n")
    RESULT_MD.write_text(markdown(result))
    EXAMPLE_PATH.write_text(json.dumps(OrderedDict((k, v["full"]) for k, v in examples.items()), indent=1,
                                       default=float) + "\n")
    write_local(C, P, covered, feats, contrib, comp, ev, records, ids)
    log(f"decision: {decision}  L1-L0 {prim['value']:+.3f} ({lo:+.3f} to {hi:+.3f})")
    return result


# --------------------------------------------------------------------------- examples and local outputs

def record_view(r):
    keep = ("record_id", "channel", "evidence_type", "compound_name_in_source", "source_pmid", "source_pmcid",
            "source_doi", "chembl_doc_id", "chembl_activity_ids", "locator", "quote", "cell_model", "cellosaurus_id",
            "tissue", "cell_context", "species", "dose_uM", "dose_text", "exposure_h", "exposure_text", "assay",
            "endpoint_class", "control", "phase_deltas_pp", "treated_value", "control_value", "units", "effect_pp",
            "effect_rule", "direction", "direction_reason", "replicates", "uncertainty", "potency_uM", "potency_type",
            "links", "duplicate_of")
    return OrderedDict((k, r.get(k)) for k in keep)


def explain(i, C, P, contrib, feats, fold_of, comp, ev, by_id):
    drug, dose = C.treatments[C.t[i]]
    k = comp[drug]
    f = feats[i]
    c = contrib[i]
    pred = P["L1"][i]
    terms = OrderedDict(
        intercept=c["b"], drug_and_dose=c["w0"] * c["m"], comparable_measurements=c["wA"] * c["EA"],
        other_context=c["wB"] * c["EB"], mechanism=c["wC"] * c["EC"])
    used = f["A_ids"] + f["B_ids"] + f["C_ids"]
    sign = np.sign(pred) if abs(pred) > 1e-9 else 0
    for_, against, neutral = [], [], []
    for rid_ in used:
        r = by_id[rid_]
        d = r.get("direction")
        if r["evidence_type"] == "A" and r.get("effect_pp") is not None:
            d = np.sign(r["effect_pp"])
        (for_ if (d and sign and np.sign(d) == sign) else against if (d and sign and np.sign(d) != sign)
         else neutral).append(rid_)
    return OrderedDict(
        drug=drug, dose_uM=dose, cell_line=C.lines[C.l[i]], plate=C.plates[C.p[i]], sample=C.sample[i],
        compound_key=k, measured_delta_pp=float(C.delta[i]),
        predictions=OrderedDict((m, float(P[m][i])) for m in ("M0", "M1", "L0", "L1", "L1_swap")),
        errors=OrderedDict((m, float(abs(P[m][i] - C.delta[i]))) for m in ("M0", "M1", "L0", "L1", "L1_swap")),
        fold_weights=OrderedDict(b=c["b"], w_m=c["w0"], w_EA=c["wA"], w_EB=c["wB"], w_EC=c["wC"]),
        features=OrderedDict(m=c["m"], E_A=f["EA"], E_B=f["EB"], E_C=f["EC"], a_dose=f["a"]),
        reasons=OrderedDict(m="drug-and-dose value from training plates" if c["m"] != 0 else
                            "no drug-and-dose value (fewer than 5 training conditions): 0, the no-change fallback",
                            E_A=f["EA_reason"], E_B=f["EB_reason"], E_C=f["EC_reason"], a_dose=f["a_reason"]),
        contributions=terms,
        arithmetic=" + ".join(f"{v:+.3f}" for v in terms.values()) + f" = {sum(terms.values()):+.3f} pp",
        evidence_for=for_, evidence_against=against, evidence_neutral=neutral,
        A_ids=f["A_ids"], B_ids=f["B_ids"], C_ids=f["C_ids"])


def make_examples(C, P, err, covered, has, feats, contrib, fold_of, comp, ev, records, ids):
    by_id = {r["record_id"]: r for r in records}
    out = OrderedDict()
    wi = [i for i in range(len(C.delta)) if C.treatments[C.t[i]] == (WORKED["drug"], WORKED["dose_uM"])
          and C.lines[C.l[i]] == WORKED["cell_line"] and C.plates[C.p[i]] == WORKED["plate"]]
    if wi:
        i = wi[0]
        e = explain(i, C, P, contrib, feats, fold_of, comp, ev, by_id)
        e["covered"] = bool(covered[i])
        recs = [record_view(by_id[r]) for r in e["evidence_for"] + e["evidence_against"] + e["evidence_neutral"]]
        allrec = [record_view(r) for r in records if r["compound_key"] == e["compound_key"] and r["accepted"]
                  and r["channel"] != "chembl_potency" and not r.get("duplicate_of")]
        out["worked"] = {"summary": OrderedDict((k, e[k]) for k in ("drug", "dose_uM", "cell_line", "plate",
                                                                       "measured_delta_pp", "predictions", "errors",
                                                                       "fold_weights", "features", "contributions",
                                                                       "arithmetic", "reasons")) |
                         {"evidence_for": len(e["evidence_for"]), "evidence_against": len(e["evidence_against"]),
                          "why_chosen": "the cell-state task 1 example, chosen before any literature result"},
                         "full": e | {"records_used": recs, "all_records_of_compound": allrec,
                                      "potency_records": len(ev.pot[e["compound_key"]]),
                                      "potency_median_uM": ev.potency(e["compound_key"])}}
    cand = np.where(covered & has["EA"])[0]
    if len(cand):
        diff = np.abs(err["L1"][cand] - err["L0"][cand])
        top = cand[np.lexsort((C.sample[cand].astype(str), -diff))][0]
        e = explain(int(top), C, P, contrib, feats, fold_of, comp, ev, by_id)
        helped = err["L1"][top] < err["L0"][top]
        recs = [record_view(by_id[r]) for r in e["evidence_for"] + e["evidence_against"] + e["evidence_neutral"]
                if by_id[r]["evidence_type"] == "A"]
        out["helped_or_misled"] = {
            "summary": OrderedDict((k, e[k]) for k in ("drug", "dose_uM", "cell_line", "plate", "measured_delta_pp",
                                                       "predictions", "errors", "fold_weights", "features",
                                                       "contributions", "arithmetic", "reasons")) |
            {"verdict": "literature helped" if helped else "literature misled",
             "error_change_pp": float(err["L1"][top] - err["L0"][top]),
             "why_chosen": "largest |L1 error - L0 error| among covered conditions with E_A present (plan rule)"},
            "full": e | {"verdict": "literature helped" if helped else "literature misled", "type_A_records": recs}}
    return out


def write_local(C, P, covered, feats, contrib, comp, ev, records, ids):
    out = []
    for i in range(len(C.delta)):
        drug, dose = C.treatments[C.t[i]]
        f = feats[i]
        out.append(OrderedDict(
            sample=C.sample[i], plate=C.plates[C.p[i]], drug=drug, dose_uM=dose, cell_line=C.lines[C.l[i]],
            compound_key=comp[drug], measured_delta_pp=float(C.delta[i]), covered=bool(covered[i]),
            **{m: float(P[m][i]) for m in ("M0", "M1", "L0", "L1", "L1_swap")}, contributions=contrib[i],
            features={k: f[k] for k in ("EA", "EB", "EC", "a", "A_same_line", "studied")},
            reasons={k: f[k] for k in ("EA_reason", "EB_reason", "EC_reason", "a_reason")},
            A_ids=f["A_ids"], B_ids=f["B_ids"], C_ids=f["C_ids"]))
    with gzip.open(PRED_LOCAL, "wt") as fh:
        json.dump(out, fh)
    index = OrderedDict()
    rej = Counter((r["compound_key"], r["rejection_code"]) for r in records if not r["accepted"])
    for e in ids["entries"]:
        k = e["compound_key"]
        recs = [record_view(r) for r in records if r["compound_key"] == k and r["accepted"]
                and r["channel"] != "chembl_potency" and not r.get("duplicate_of")]
        pot = ev.pot[k]
        index[k] = OrderedDict(
            names=e["tahoe_names"], chembl=(e.get("chembl_primary") or {}).get("chembl_id"), records=recs,
            potency=OrderedDict(n=len(pot), median_uM=ev.potency(k),
                                examples=[record_view(r) for r in sorted(pot, key=lambda r: r["potency_uM"])[:8]]),
            rejected={code: n for (kk, code), n in rej.items() if kk == k})
    with gzip.open(INDEX_LOCAL, "wt") as fh:
        json.dump(index, fh)


# --------------------------------------------------------------------------- report

def _f(x, d=2):
    return "—" if x is None else f"{x:.{d}f}"


def _iv(s, d=3):
    if not s or not s.get("interval_95"):
        return _f(s.get("value") if s else None, d)
    lo, hi = s["interval_95"]
    return f"{s['value']:+.{d}f} ({lo:+.{d}f} to {hi:+.{d}f})"


def markdown(r):
    L = [f"# Literature evidence for cell-state changes (development result)", "", r["status"], "",
         f"**Decision ({r['decision']['primary']}): {r['decision']['verdict']}**, "
         f"{_iv({'value': r['decision']['value'], 'interval_95': r['decision']['interval_95']})} pp.", "",
         "## Held-out comparison (treatment-macro MAE, pp; 95% two-way cluster bootstrap)", ""]
    L.append("| Population | Conditions | M0 no change | M1 drug and dose | L0 no literature | L1 literature | "
             "L1 swapped evidence | L1 − L0 | L1 − M0 |")
    L.append("|---|---:|---|---|---|---|---|---|---|")
    for name, p in r["populations"].items():
        if not p.get("conditions"):
            L.append(f"| {name} | 0 | | | | | | | |")
            continue
        L.append(f"| {name} | {p['conditions']:,} | {_f(p['M0']['value'])} | {_f(p['M1']['value'])} | "
                 f"{_f(p['L0']['value'])} | {_f(p['L1']['value'])} | {_f(p['L1_swap']['value'])} | "
                 f"{_iv(p['L1 minus L0'])} | {_iv(p['L1 minus M0'])} |")
    c = r["repeatability_ceiling"]
    L += ["", f"Repeatability ceiling (post hoc): on {c['conditions_measured_twice']:,} conditions measured twice, "
          f"no change scores {c['no_change_mae_pp']:.2f} pp and perfect knowledge of the reproducible effect "
          f"{c['ceiling_mae_pp']:.2f} pp, so at most {c['room_pp']:.2f} pp can be gained.", "",
          "## Learned weights (median over folds, range)", "", "| Model | intercept | weights |", "|---|---|---|"]
    for m, w in r["learned_weights"].items():
        ws = "; ".join(f"{k} {v['median']:.3f} ({v['min']:.3f}–{v['max']:.3f}, non-zero in {v['folds_nonzero']})"
                       for k, v in w.items() if k.startswith("w_"))
        L.append(f"| {m} | {w['intercept']['median']:+.3f} | {ws} |")
    fc = r["feature_coverage"]
    L += ["", "## Evidence coverage", "",
          f"- Conditions with a directly compatible published measurement (E_A): {fc['E_A']:,} of {fc['conditions']:,} "
          f"({fc['same_line_published']:,} in the same cell line).",
          f"- With other-context direction (E_B): {fc['E_B']:,}; with a mapped mechanism (E_C): {fc['E_C']:,}.",
          f"- Compounds with type A records: {fc['compounds_with_type_A']}; with B: {fc['compounds_with_B']}; "
          f"with mapped mechanism: {fc['compounds_with_C']}; with potency: {fc['compounds_with_potency']}.", "",
          "## Controls", "",
          f"- Planted feature (measured change + noise) minus L0: {_iv(r['planted_control']['planted_minus_L0'])} pp.",
          f"- Pure-noise feature minus L0: {_iv(r['planted_control']['noise_minus_L0'])} pp.", ""]
    for name, ex in r["examples"].items():
        L += [f"## Example: {name.replace('_', ' ')}", "",
              f"{ex['drug']} {ex['dose_uM']:g} µM in {ex['cell_line']} ({ex['plate']}): measured "
              f"{ex['measured_delta_pp']:+.2f} pp. L1 {ex['predictions']['L1']:+.2f} (error {ex['errors']['L1']:.2f}), "
              f"L0 {ex['predictions']['L0']:+.2f} (error {ex['errors']['L0']:.2f}), no change error "
              f"{ex['errors']['M0']:.2f}.", "", f"Arithmetic: {ex['arithmetic']}.", ""]
        if "verdict" in ex:
            L += [f"Verdict: {ex['verdict']} ({ex['error_change_pp']:+.2f} pp).", ""]
        for k, v in ex["reasons"].items():
            L.append(f"- {k}: {v}")
        L.append("")
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("run")
    s.add_argument("--workers", type=int, default=6)
    sub.add_parser("example")
    args = ap.parse_args(argv)
    if args.cmd == "run":
        command_run(args)
    elif args.cmd == "example":
        print(json.dumps(json.loads(EXAMPLE_PATH.read_text()), indent=1))


if __name__ == "__main__":
    main()
