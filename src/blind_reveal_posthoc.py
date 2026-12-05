"""blind-reveal-1, post hoc and descriptive only: the cycling fractions behind the revealed changes.

Not registered and not a score. It runs only after the registered result exists, reads the same cached MIX-Seq
arms through the same lock-checked opener and the same frozen cycling rule, and writes aggregates:
how large the vehicle and treated cycling fractions are in MIX-Seq, next to the vehicle fractions of the
Tahoe-100M lines the rule was built on. It changes no registered file.

    python src/blind_reveal_posthoc.py
"""
import json
import os
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blind_compare as bc  # noqa: E402
import blind_mixseq as mx  # noqa: E402
import blind_reveal as br  # noqa: E402

OUT = os.path.join(br.EXP, "posthoc-1.json")
TAHOE = os.path.join("experiments", "tahoe-cell-state-1", "frozen-checkpoint.json")


def quantiles(x):
    return [round(float(q), 3) for q in np.percentile(x, [5, 25, 50, 75, 95])]


def describe(rows, tahoe):
    """Aggregates from per case-experiment rows {experiment, line, pt, pv} and the Tahoe vehicle fractions."""
    pv = np.array([r["pv"] for r in rows])
    pt = np.array([r["pt"] for r in rows])
    change = 100 * (pt - pv)
    arms = {(r["experiment"], r["line"]): r["pv"] for r in rows}
    u = np.array(list(arms.values()))
    return {
        "case_experiments": len(rows),
        "mixseq_vehicle_arms": {
            "arms": len(u), "p5_p25_p50_p75_p95": quantiles(u), "mean": round(float(u.mean()), 3),
            "share_at_or_above_0.95": round(float((u >= 0.95).mean()), 3), "exactly_1": int((u == 1).sum())},
        "mixseq_treated": {"p5_p25_p50_p75_p95": quantiles(pt), "mean": round(float(pt.mean()), 3)},
        "tahoe_vehicle_lines": {
            "lines": len(tahoe), "p5_p25_p50_p75_p95": quantiles(tahoe), "mean": round(float(tahoe.mean()), 3),
            "max": round(float(tahoe.max()), 3)},
        "share_of_case_experiments_with_an_increase": round(float((change > 0).mean()), 3),
    }


def main():
    if not os.path.exists(br.RESULT["cycling"]):
        raise SystemExit("post hoc only: the registered cycling result does not exist yet")
    if os.path.exists(OUT):
        raise SystemExit(f"{OUT} exists")
    lock, panel, _ = br.verify_lock()
    arms = {}

    def arm(experiment, archive, treated):
        key = (experiment, archive, treated)
        if key not in arms:
            barcodes, gene_rows, data = mx.open_matrix(bc.MIXSEQ, archive, br.LOCK)
            cells = [(b, a) for b, _, a in mx.arm_cells(bc.MIXSEQ, experiment, archive, treated)]
            arms[key], _ = br.arm_measure(barcodes, [r[1] for r in gene_rows], data, cells, None)
        return arms[key]

    archive_of = {(e, d): (t, v) for e, d, t, v in mx.ARMS}
    rows = []
    for c in panel["cases"]:
        for e in c["experiments"]:
            t_arch, v_arch = archive_of[(e, c["drug"])]
            t, v = arm(e, t_arch, True)[c["depmap_model"]], arm(e, v_arch, False)[c["depmap_model"]]
            rows.append({"experiment": e, "line": c["depmap_model"],
                         "pt": t["cycling"] / t["cells"], "pv": v["cycling"] / v["cells"]})
    with open(TAHOE) as f:
        tahoe = np.array([float(x) for x in re.findall(r'"baseline_cycling_fraction": ([0-9.eE+-]+)', f.read())])
    out = {
        "format": "qhl-blind-reveal-posthoc/1", "study": br.STUDY,
        "made_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "status": "post hoc, descriptive, not registered; computed after the reveal; changes no registered result",
        "question": "what cycling fractions does the frozen tahoe-cell-state-1 rule give in MIX-Seq, compared "
                    "with the Tahoe-100M lines it was built on?",
        "lock_sha256": br.sha256_file(br.LOCK),
        "result_sha256": br.sha256_file(br.RESULT["cycling"]),
        **describe(rows, tahoe),
        "reading": "The rule calls far more vehicle cells cycling in MIX-Seq than in Tahoe-100M. The two "
                   "platforms and protocols differ, and the rule's thresholds were set on Tahoe-100M. A vehicle "
                   "arm near 100% cycling can only go down, so MIX-Seq changes measured this way are mostly "
                   "decreases and are not on the scale the model was trained on. This does not change the "
                   "registered comparison; it limits what the size of the measured changes can be taken to mean.",
    }
    with open(OUT, "w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
