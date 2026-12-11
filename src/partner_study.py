#!/usr/bin/env python3
"""Partner validation 1: blinded prediction lock, partner receipt, outcome release and one-time scoring.

    python src/partner_study.py predict  --dir PARTNER_DIR --bundle BUNDLE --out LOCK_DIR
    python src/partner_study.py receipt  --record LOCK_DIR/record.json [--timestamp-ref TEXT] --out receipt.json
    python src/partner_study.py score    --lock LOCK_DIR --receipt receipt.json --response tumour_response.csv \
                                         --released-utc 2027-..Z --out result.json
    python src/partner_study.py rehearse --bundle BUNDLE --out DIR      # SYNTHETIC end-to-end rehearsal

`predict` needs models.csv, panel.csv and profiles.csv (step 2). It never reads an outcome. It writes
predictions.csv (coded picks for four methods) and record.json, whose SHA-256 is the lock. `receipt` is run by the
partner on the record it received, before any outcome is released. `score` refuses unless the receipt matches the
record, the predictions are unchanged, the analysis plan is the one locked, and the outcomes were released after the
acknowledgement. Everything follows experiments/partner-validation-1/sap.json; nothing is chosen at scoring time."""
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import cell_pick_predict as cpp  # noqa: E402
import partner_feasibility as pf  # noqa: E402

SAP_PATH = pf.STUDY_DIR / "sap.json"
RECORD_FORMAT = "qhl-partner-lock/1"
RECEIPT_FORMAT = "qhl-partner-receipt/1"
METHODS = ("rna", "drug_and_dose", "constant_profile", "wrong_donor")
PICKS = 3


class StudyError(ValueError):
    pass


def sha256_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _h(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sap():
    return json.loads(SAP_PATH.read_text())


def _utc(s):
    t = dt.datetime.fromisoformat(s.replace("Z", "+00:00"))
    if t.tzinfo is None:
        raise StudyError(f"time without a time zone: {s}")
    return t.astimezone(dt.timezone.utc)


def _now():
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0)


def _read_profiles(path):
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    if len(rows) < 2 or rows[0][0].strip() != "model_code":
        raise StudyError("profiles.csv must start with a model_code column and hold one row per model")
    headers = [h.strip() for h in rows[0][1:]]
    out = {}
    for r in rows[1:]:
        if not r or not r[0].strip():
            continue
        vals = []
        for c in r[1:]:
            c = c.strip()
            try:
                vals.append(float(c) if c else float("nan"))
            except ValueError:
                raise StudyError(f"profiles.csv: non-numeric value for model {r[0].strip()}")
        out[r[0].strip()] = vals
    return headers, out


# --------------------------------------------------------------------------------------------- predict

def _eligible_panels(directory, bundle, plan):
    """Models that meet the plan's eligibility, each with its fixed 10-compound panel (full bundle ids)."""
    report = pf.check(directory, bundle)
    _, models = pf._read_csv(Path(directory) / "models.csv")
    _, panel = pf._read_csv(Path(directory) / "panel.csv")
    b = pf._bundle(bundle)
    full = {}
    for c in json.loads((Path(bundle) / "compounds.json").read_text()):
        full.setdefault(c["broad_id"][:13], c["broad_id"])
    el = plan["eligibility"]
    by_model = defaultdict(set)
    for r in panel:
        um, reps = pf._float(r.get("concentration_um")), pf._float(r.get("replicate_wells"))
        cid = r.get("compound_id", "")[:13]
        if um is None or reps is None or reps < el["min_replicate_wells"]:
            continue
        if abs(um - el["primary_concentration_um"]) > el["concentration_tolerance"] * el["primary_concentration_um"]:
            continue
        if cid in b["at_dose"]["primary"]:
            by_model[r["model_code"]].add(cid)
    out = {}
    for m in models:
        if m.get("overlaps_training_donors") != el["overlaps_training_donors"] or m.get("profile_planned") != "yes":
            continue
        comps = sorted(by_model.get(m["model_code"], ()), key=lambda c: _h(f"panel:{m['model_code']}:{c}"))
        if len(comps) >= el["panel_size"]:
            out[m["model_code"]] = {"donor": m["donor_group_code"], "panel": comps[: el["panel_size"]],
                                    "full_ids": [full[c] for c in comps[: el["panel_size"]]]}
    return out, report


def predict(directory, bundle_dir, out_dir, now=None):
    plan = sap()
    directory, out_dir = Path(directory), Path(out_dir)
    bundle = cpp.load_bundle(bundle_dir)
    man = bundle["manifest"]
    fm = plan["frozen_model"]
    if man.get("arrays_sha256") != fm["arrays_sha256"] or man.get("gene_ids_sha256") != fm["gene_ids_sha256"]:
        raise StudyError("this bundle is not the frozen model named in the analysis plan")
    for n in ("tumour_response.csv", "immune_recognition.csv"):
        if (directory / n).exists():
            raise StudyError(f"{n} is present: outcomes must not be in the directory when predictions are made")
    eligible, report = _eligible_panels(directory, bundle_dir, plan)
    headers, profiles = _read_profiles(directory / "profiles.csv")
    gene_cols = set(g for g in pf._gene_ids(["model_code"] + headers) if g)
    share = sum(g in gene_cols for g in pf._bundle(bundle_dir)["gene_entrez"] if g) / man["n_model_genes"]
    if share < plan["eligibility"]["min_gene_share"]:
        raise StudyError(f"profiles cover {share:.1%} of the model's genes; the plan requires "
                         f"{plan['eligibility']['min_gene_share']:.0%}")
    eligible = {m: v for m, v in eligible.items() if m in profiles}
    if not eligible:
        raise StudyError("no eligible model with a profile and a 10-compound panel at the primary concentration")
    codes = sorted(eligible)
    # constant profile: gene-wise mean over eligible models (blank where no model measured the gene)
    const = []
    for j in range(len(headers)):
        vals = [profiles[m][j] for m in codes if j < len(profiles[m]) and math.isfinite(profiles[m][j])]
        const.append(sum(vals) / len(vals) if vals else float("nan"))
    # wrong donor: donor groups ordered by hash; each takes the next group's first model
    donors = sorted({eligible[m]["donor"] for m in codes}, key=lambda d: _h(f"donor:{d}"))
    first_model = {d: min(m for m in codes if eligible[m]["donor"] == d) for d in donors}
    wrong = {d: first_model[donors[(i + 1) % len(donors)]] for i, d in enumerate(donors)}
    dose_code = 2
    rows = []
    for m in codes:
        e = eligible[m]
        prof = {"rna": profiles[m], "constant_profile": const}
        if len(donors) > 1:
            prof["wrong_donor"] = profiles[wrong[e["donor"]]]
        picks = {}
        for meth, vec in prof.items():
            res = cpp.predict_profile(bundle, headers, vec, e["full_ids"], dose_code)
            picks[meth] = res["three_picks_using_this_cell_profile"]
            if meth == "rna":
                picks["drug_and_dose"] = res["three_picks_from_drug_and_dose"]
        for meth in METHODS:
            for rank, cid in enumerate(picks.get(meth, []), 1):
                rows.append([m, e["donor"], meth, rank, cid[:13]])
        for cid in e["panel"]:
            rows.append([m, e["donor"], "panel", 0, cid])
    out_dir.mkdir(parents=True, exist_ok=True)
    pred = out_dir / "predictions.csv"
    with open(pred, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["model_code", "donor_group_code", "method", "pick_rank", "compound_id"])
        w.writerows(rows)
    created = (now or _now()).isoformat()
    record = {
        "format": RECORD_FORMAT, "study": plan["study"], "created_utc": created,
        "sap_sha256": sha256_file(SAP_PATH), "data_dictionary_sha256": sha256_file(pf.DICT_PATH),
        "code_sha256": {n: sha256_file(ROOT / "src" / n) for n in
                        ("partner_study.py", "partner_feasibility.py", "cell_pick_predict.py")},
        "bundle": {k: man.get(k) for k in ("bundle_format", "arrays_sha256", "gene_ids_sha256", "encoder_version")},
        "inputs_sha256": {n: sha256_file(directory / n) for n in ("models.csv", "panel.csv", "profiles.csv")},
        "predictions": {"file": "predictions.csv", "sha256": sha256_file(pred)},
        "dose_code": dose_code, "concentration_um": plan["eligibility"]["primary_concentration_um"],
        "n_models": len(codes), "n_donor_groups": len(donors), "gene_share": round(share, 4),
        "synthetic": bool(report.get("synthetic")),
        "no_outcome_read": True,
    }
    (out_dir / "record.json").write_text(json.dumps(record, indent=1) + "\n")
    return {"record": str(out_dir / "record.json"), "record_sha256": sha256_file(out_dir / "record.json"),
            "n_models": len(codes), "n_donor_groups": len(donors), "synthetic": record["synthetic"]}


# --------------------------------------------------------------------------------------------- receipt

def make_receipt(record_path, timestamp_ref=None, now=None):
    record = json.loads(Path(record_path).read_text())
    if record.get("format") != RECORD_FORMAT:
        raise StudyError("not a partner-validation lock record")
    ack = now or _now()
    if ack < _utc(record["created_utc"]):
        raise StudyError("an acknowledgement cannot precede the record")
    return {"format": RECEIPT_FORMAT, "record_sha256": sha256_file(record_path),
            "predictions_sha256": record["predictions"]["sha256"], "sap_sha256": record["sap_sha256"],
            "acknowledged_utc": ack.isoformat(), "kept_by": "partner",
            "independent_timestamp_reference": timestamp_ref,
            "instruction": "Keep this file in the laboratory's own system and send its record_sha256 to a third party "
                           "(e.g. an e-mail to the institution's research office, or a public timestamping service) "
                           "BEFORE releasing any outcome."}


# --------------------------------------------------------------------------------------------- score

def _betainc(a, b, x):
    """Regularized incomplete beta I_x(a, b) (continued fraction, Numerical Recipes betacf); standard library only."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    if x > (a + 1) / (a + b + 2):
        return 1.0 - _betainc(b, a, 1.0 - x)
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)
    tiny = 1e-300
    c, d = 1.0, 1.0 - (a + b) * x / (a + 1)
    d = 1.0 / (d if abs(d) > tiny else tiny)
    f = d
    for m in range(1, 500):
        for num in (m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m)),
                    -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))):
            d = 1.0 + num * d
            d = 1.0 / (d if abs(d) > tiny else tiny)
            c = 1.0 + num / c
            c = c if abs(c) > tiny else tiny
            f *= c * d
        if abs(c * d - 1.0) < 1e-15:
            break
    return math.exp(lbeta) * f / a


def t_cdf(t, df):
    p = 0.5 * _betainc(df / 2.0, 0.5, df / (df + t * t))
    return 1.0 - p if t > 0 else p


def t_ppf(q, df):
    """Student t quantile by bisection on t_cdf (no scipy, so a partner's minimal install can score)."""
    lo, hi = -1e3, 1e3
    for _ in range(200):
        mid = (lo + hi) / 2
        if t_cdf(mid, df) < q:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def _t_interval(xs, level=0.95):
    n = len(xs)
    mean = sum(xs) / n
    if n < 2:
        return mean, float("nan"), float("nan")
    sd = math.sqrt(sum((x - mean) ** 2 for x in xs) / (n - 1))
    h = t_ppf(0.5 + level / 2, n - 1) * sd / math.sqrt(n)
    return mean, mean - h, mean + h


def verify_lock(lock_dir, receipt_path, released_utc):
    lock_dir = Path(lock_dir)
    record = json.loads((lock_dir / "record.json").read_text())
    receipt = json.loads(Path(receipt_path).read_text())
    problems = []
    if receipt.get("format") != RECEIPT_FORMAT:
        problems.append("unknown receipt format")
    if receipt.get("record_sha256") != sha256_file(lock_dir / "record.json"):
        problems.append("the record changed after the partner acknowledged it")
    if sha256_file(lock_dir / "predictions.csv") != record["predictions"]["sha256"]:
        problems.append("predictions.csv changed after the lock")
    if record["sap_sha256"] != sha256_file(SAP_PATH):
        problems.append("the analysis plan changed after the lock")
    ack, rel = _utc(receipt["acknowledged_utc"]), _utc(released_utc)
    if ack < _utc(record["created_utc"]):
        problems.append("receipt predates the record")
    if rel < ack:
        problems.append("outcomes were released before the partner acknowledged the lock")
    deviations = [n for n, h in record["code_sha256"].items() if sha256_file(ROOT / "src" / n) != h]
    return record, problems, deviations


def score(lock_dir, receipt_path, response_path, released_utc):
    record, problems, deviations = verify_lock(lock_dir, receipt_path, released_utc)
    if problems:
        raise StudyError("refused: " + "; ".join(problems))
    plan = sap()
    picks = defaultdict(lambda: defaultdict(list))
    donor_of = {}
    with open(Path(lock_dir) / "predictions.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            picks[r["model_code"]][r["method"]].append(r["compound_id"])
            donor_of[r["model_code"]] = r["donor_group_code"]
    header, resp = pf._read_csv(response_path)
    el = plan["eligibility"]
    y = defaultdict(dict)
    n_qc_fail = 0
    for r in resp:
        um = pf._float(r.get("concentration_um"))
        if um is None or abs(um - el["primary_concentration_um"]) > el["concentration_tolerance"] * el["primary_concentration_um"]:
            continue
        if r.get("qc_pass") != "yes":
            n_qc_fail += 1
            continue
        v = pf._float(r.get("log2_fold_change"))
        if v is not None and math.isfinite(v):
            y[r["model_code"]][r.get("compound_id", "")[:13]] = v
    per_model, excluded = {}, []
    for m, mp in picks.items():
        panel = mp["panel"]
        if not all(c in y[m] for c in panel):
            excluded.append(m)
            continue
        vals = {c: y[m][c] for c in panel}
        best = sorted(vals.values())[:PICKS]
        row = {"oracle": sum(best) / PICKS}
        for meth in METHODS:
            if len(mp.get(meth, [])) == PICKS:
                row[meth] = sum(vals[c] for c in mp[meth]) / PICKS
                row[meth + "_active"] = any(vals[c] <= -1 for c in mp[meth])
        per_model[m] = row
    by_donor = defaultdict(list)
    for m, row in per_model.items():
        by_donor[donor_of[m]].append(row)

    def donor_mean(key):
        out = {}
        for d, rows in by_donor.items():
            vs = [r[key] for r in rows if key in r]
            if vs and len(vs) == len(rows):
                out[d] = sum(vs) / len(vs)
        return out

    means = {k: donor_mean(k) for k in METHODS + ("oracle",)}

    def contrast(a, b, level=0.95):
        ds = [means[a][d] - means[b][d] for d in means[a] if d in means[b]]
        if not ds:
            return {"n_donor_groups": 0}
        est, lo, hi = _t_interval(ds, level)
        sd = math.sqrt(sum((x - est) ** 2 for x in ds) / (len(ds) - 1)) if len(ds) > 1 else float("nan")
        return {"n_donor_groups": len(ds), "estimate": round(est, 5), "lower": round(lo, 5), "upper": round(hi, 5),
                "level": level, "sd": round(sd, 5), "n_negative": sum(x < 0 for x in ds),
                "n_positive": sum(x > 0 for x in ds), "n_identical_picks_or_tie": sum(x == 0 for x in ds)}

    prim = contrast("rna", "drug_and_dose")
    prim90 = contrast("rna", "drug_and_dose", 0.90)
    c_const = contrast("rna", "constant_profile")
    c_wrong = contrast("rna", "wrong_donor")
    mcid = plan["primary"]["mcid"]
    n = prim.get("n_donor_groups", 0)
    if n < 20:
        verdict = "pilot only: report estimates, no conclusion"
    elif prim["upper"] < 0 and c_const.get("upper", 1) < 0 and c_wrong.get("upper", 1) < 0:
        verdict = "RNA-guided picking is better"
    elif prim["upper"] < 0:
        verdict = "picks differ but the benefit is not shown to come from the donor's own profile"
    elif -mcid < prim90["lower"] and prim90["upper"] < mcid:
        verdict = "no practically meaningful benefit (equivalence)"
    elif prim["lower"] > 0:
        verdict = "RNA-guided picking is worse"
    else:
        verdict = "inconclusive"
    if verdict == "RNA-guided picking is better" and prim["estimate"] > -mcid:
        verdict += " (statistically), but smaller than the minimum difference a laboratory would act on"

    def share_active(meth):
        acts = {}
        for d, rows in by_donor.items():
            vs = [r[meth + "_active"] for r in rows if meth + "_active" in r]
            if vs:
                acts[d] = any(vs)
        return round(sum(acts.values()) / len(acts), 3) if acts else None

    try:
        detectable = (round(pf._detectable(n, prim["sd"]), 4)
                      if n >= 3 and math.isfinite(prim.get("sd", float("nan"))) and prim["sd"] > 0 else None)
    except ImportError:
        detectable = "not computed: needs scipy (pip install scipy), which the minimal install omits"
    return {
        "format": "qhl-partner-result/1",
        "detectable_benefit_at_observed_sd_80pct_power": detectable,
        "planning_sd_pessimistic": 0.1057, "study": plan["study"], "synthetic": record.get("synthetic", False),
        "record_sha256": sha256_file(Path(lock_dir) / "record.json"), "released_utc": released_utc,
        "code_deviations_since_lock": deviations,
        "models_scored": len(per_model), "models_excluded_incomplete_panel": len(excluded),
        "rows_excluded_qc": n_qc_fail,
        "primary": {"endpoint": plan["primary"]["endpoint"], "rna_minus_drug_and_dose_95": prim,
                    "rna_minus_drug_and_dose_90": prim90, "mcid": mcid, "verdict": verdict},
        "falsification": {"rna_minus_constant_profile": c_const, "rna_minus_wrong_donor": c_wrong},
        "secondary": {
            "share_donor_groups_with_active_pick": {m: share_active(m) for m in METHODS},
            "regret_vs_best_3": {m: round(sum(means[m][d] - means["oracle"][d] for d in means[m]) / len(means[m]), 4)
                                 for m in METHODS if means[m]},
        },
        "note": "Tumour-cell response only. Immune recognition, retrospective observations and clinical outcomes are "
                "not part of this analysis.",
    }


# --------------------------------------------------------------------------------------------- rehearsal

def rehearse(bundle_dir, out, n_donors=24, seed=11):
    """SYNTHETIC end-to-end rehearsal: invented profiles and invented outcomes with no RNA benefit built in.
    It checks the machinery (lock, receipt, refusal on tampering, scoring); it says nothing about Helios."""
    import random
    rng = random.Random(seed)
    out = Path(out)
    d = out / "partner"
    pf.synthetic_example(d, n_donors=n_donors, seed=seed, bundle=bundle_dir)
    bundle = cpp.load_bundle(bundle_dir)
    genes = bundle["gene_ids"]
    with open(d / "models.csv", newline="") as fh:
        models = [r["model_code"] for r in csv.DictReader(fh)]
    with open(d / "profiles.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["model_code"] + genes)
        for m in models:
            w.writerow([m] + [f"{max(0.0, rng.gauss(3, 2)):.3f}" for _ in genes])
    t0 = dt.datetime(2027, 1, 4, 9, 0, tzinfo=dt.timezone.utc)
    lock = predict(d, bundle_dir, out / "lock", now=t0)
    receipt = make_receipt(out / "lock" / "record.json", "SYNTHETIC: no real timestamp",
                           now=t0 + dt.timedelta(hours=2))
    (out / "receipt.json").write_text(json.dumps(receipt, indent=1) + "\n")
    # invented outcomes: drug-and-dose prediction plus noise, so the expected verdict is "no benefit"
    with open(out / "lock" / "predictions.csv", newline="") as fh:
        panel = [(r["model_code"], r["compound_id"]) for r in csv.DictReader(fh) if r["method"] == "panel"]
    full = {k[:13]: k for k in bundle["compounds"]}
    with open(out / "tumour_response.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["model_code", "compound_id", "concentration_um", "exposure_h", "log2_fold_change",
                    "n_replicates", "qc_pass"])
        for m, c in panel:
            base = float(bundle["compounds"][full[c]]["dose_median"][2])
            w.writerow([m, c, "0.625", "120", f"{base + rng.gauss(0, 0.6):.4f}", "3", "yes"])
    released = (t0 + dt.timedelta(days=30)).isoformat()
    result = score(out / "lock", out / "receipt.json", out / "tumour_response.csv", released)
    (out / "result.json").write_text(json.dumps(result, indent=1) + "\n")
    # tamper check: an outcome released before the acknowledgement must be refused
    try:
        score(out / "lock", out / "receipt.json", out / "tumour_response.csv", (t0 + dt.timedelta(hours=1)).isoformat())
        early = "NOT refused"
    except StudyError as e:
        early = f"refused ({e})"
    return {"synthetic": True, "lock": lock, "verdict": result["primary"]["verdict"],
            "primary": result["primary"]["rna_minus_drug_and_dose_95"], "early_release": early,
            "note": "SYNTHETIC rehearsal of the workflow. Invented profiles and outcomes; not evidence."}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("predict")
    p.add_argument("--dir", required=True)
    p.add_argument("--bundle", required=True)
    p.add_argument("--out", required=True)
    r = sub.add_parser("receipt")
    r.add_argument("--record", required=True)
    r.add_argument("--timestamp-ref")
    r.add_argument("--out", required=True)
    s = sub.add_parser("score")
    s.add_argument("--lock", required=True)
    s.add_argument("--receipt", required=True)
    s.add_argument("--response", required=True)
    s.add_argument("--released-utc", required=True)
    s.add_argument("--out", required=True)
    h = sub.add_parser("rehearse")
    h.add_argument("--bundle", required=True)
    h.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "predict":
        out = predict(a.dir, a.bundle, a.out)
    elif a.cmd == "receipt":
        out = make_receipt(a.record, a.timestamp_ref)
        Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
    elif a.cmd == "score":
        out = score(a.lock, a.receipt, a.response, a.released_utc)
        Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
    else:
        out = rehearse(a.bundle, a.out)
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except StudyError as error:
        sys.exit(str(error))
