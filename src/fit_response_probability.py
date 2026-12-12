"""Fit and evaluate per-compound PRISM response rates on disjoint development donors.

    python src/fit_response_probability.py --source-dir .data-cache/prism-19q4

The event is a donor's median replicate-collapsed log2 fold change <= -1. All
selection of screened compounds, dose columns, and donor partitions uses
metadata only. Outputs contain aggregate measurements. No tumour profile is
used and no likelihood is inferred for an individual patient.
"""
import argparse
import csv
import hashlib
import json
import warnings
from pathlib import Path

import numpy as np

import response_model as rm


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "experiments" / "response-probability-1"
MANIFEST = ROOT / "experiments" / "data-manifests" / "PRISM_Repurposing_secondary-19Q4_HTS002-v2.json"
CATALOG = ROOT / "catalog" / "QHL_Cell_Model_Coverage.csv"
LOCKED_SPLIT = "5cbb860268f4be2e6b301b663d1271761e64da0cc5ecbb2244c0b554ffbcdd78"
MATRIX = "secondary-screen-replicate-collapsed-logfold-change.csv"
TREATMENTS = "secondary-screen-replicate-collapsed-treatment-info.csv"
DOSES = (0.625, 10.0)
DOSE_MATCH = 1.10
MIN_SUPPORT = 20
PRIOR_STRENGTH = 10
EVENT = -1.0


def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify_sources(source_dir):
    source = json.loads(MANIFEST.read_text(encoding="utf-8"))
    digests = {}
    for file in source["files"]:
        name = Path(file["path"]).name
        if name in (MATRIX, TREATMENTS):
            actual = sha256(source_dir / name)
            if actual != file["sha256"]:
                raise ValueError(f"Published PRISM checksum mismatch for {name}")
            digests[name] = actual
    if set(digests) != {MATRIX, TREATMENTS}:
        raise ValueError("Published PRISM manifest is missing required files")
    return {"study": source["study"], "release": source["release"], "doi": source["doi"],
            "release_manifest": str(MANIFEST.relative_to(ROOT)), "files_sha256": digests,
            "catalog": str(CATALOG.relative_to(ROOT)), "catalog_sha256": sha256(CATALOG),
            "attribution": "Broad DepMap, Corsello, Kocak and Golub, PRISM Repurposing 19Q4; "
                           "Broad DepMap 24Q4 model metadata. CC BY 4.0."}


def select_study(treatments, catalog):
    """Reconstruct the locked donor/scaffold split using identifiers and structures only."""
    rows = [r for r in treatments if r["screen_id"] == "HTS002"]
    paired = {r["prism_matrix_row_id"]: r["same_donor_split_group"] for r in catalog
              if r["paired_data_status"] == "paired"}
    lib, _ = rm.build_structure_library(((r["broad_id"], r["smiles"]) for r in rows), 512, 2)
    dev_s, frozen_s = rm.holdout_ids([m["scaffold"] for m in lib.values()], 1904, 0.30)
    dev_d, frozen_d = rm.holdout_ids(paired.values(), 1905, 0.30)
    train_s, val_s = rm.holdout_ids(dev_s, 1907, 0.20)
    train_d, val_d = rm.holdout_ids(dev_d, 1908, 0.20)
    # Match the schema and serialization of donor_signal_diagnostic.split_manifest_sha256.
    split = dict(train_scaffolds=sorted(train_s), val_scaffolds=sorted(val_s),
                 frozen_test_scaffolds=sorted(frozen_s), train_donors=sorted(train_d),
                 val_donors=sorted(val_d), frozen_test_donors=sorted(frozen_d))
    if hashlib.sha256(json.dumps(split).encode()).hexdigest() != LOCKED_SPLIT:
        raise ValueError("Metadata do not reproduce the registered study split")
    selected = {}
    for r in rows:
        identity = r["broad_id"]
        if identity not in lib or lib[identity]["scaffold"] not in train_s:
            continue
        dose = float(r["dose"])
        for nominal in DOSES:
            if nominal / DOSE_MATCH <= dose <= nominal * DOSE_MATCH:
                key = (identity, nominal)
                if key in selected:
                    raise ValueError(f"Ambiguous treatment column for {key}")
                selected[key] = (r["column_name"], dict(compound_id=identity, name=r["name"],
                                                       nominal_dose_um=nominal, dose_um=dose))
    ordered = [selected[k] for k in sorted(selected)]
    return (paired, train_d, val_d, [c for c, _ in ordered], [m for _, m in ordered])


def donor_matrix(path, paired, donors, columns):
    """Never parse outcomes for held-out scaffolds or donors outside the development masks."""
    groups = {donor: [] for donor in donors}
    seen = set()
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        pos = {name: i for i, name in enumerate(header)}
        if len(pos) != len(header) or any(c not in pos for c in columns):
            raise ValueError("Required matrix column missing or duplicated")
        take = [pos[c] for c in columns]
        for row in reader:
            donor = paired.get(row[0])
            if donor not in groups:
                continue
            if row[0] in seen:
                raise ValueError("Matrix cell identifier is duplicated")
            seen.add(row[0])
            values = np.array([np.nan if row[i] in ("NA", "") else float(row[i]) for i in take])
            if np.isinf(values).any():
                raise ValueError("Nonfinite PRISM measurements")
            groups[donor].append(values)
    if any(not groups[d] for d in donors):
        raise ValueError("Development donor is missing from matrix")
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered", category=RuntimeWarning)
        return np.stack([np.nanmedian(groups[d], axis=0) for d in donors])


def fit_conditions(conditions, outcomes, train_mask):
    """Give each donor one observation per condition; use training donors to define support and priors."""
    train = outcomes[train_mask]
    n = np.isfinite(train).sum(axis=0)
    hits = (train <= EVENT).sum(axis=0)
    supported = n >= MIN_SUPPORT
    levels = np.array([c["nominal_dose_um"] for c in conditions])
    priors = {}
    for dose in np.unique(levels[supported]):
        indices = supported & (levels == dose)
        priors[dose] = float(hits[indices].sum() / n[indices].sum())
    rows = []
    for i in np.flatnonzero(supported):
        prior = priors[levels[i]]
        rows.append({**conditions[i], "train_hits": int(hits[i]), "train_donors": int(n[i]),
                     "dose_prior": prior, "probability": float((hits[i] + PRIOR_STRENGTH * prior) /
                                                               (n[i] + PRIOR_STRENGTH)),
                     "median_log2fc": float(np.nanmedian(train[:, i]))})
    return rows


def score(rows, heldout):
    """Micro-average over observed donor-condition pairs; cluster the paired error differences by donor."""
    obs = np.isfinite(heldout)
    yy = heldout <= EVENT
    donor, col = np.where(obs)
    y = yy[donor, col]
    predictions = {"model": [r["probability"] for r in rows],
                   "drug_dose_raw": [r["train_hits"] / r["train_donors"] for r in rows],
                   "dose_only": [r["dose_prior"] for r in rows]}
    ps = {name: np.asarray(probs)[col] for name, probs in predictions.items()}
    losses = {name: (p - y) ** 2 for name, p in ps.items()}
    # Bootstrap donors as blocks, retaining each selected donor's entire panel and missingness.
    rng = np.random.default_rng(19041)
    counts = obs.sum(axis=1)
    used = np.flatnonzero(counts)
    if not len(used):
        raise ValueError("No observed held-out donor conditions")
    draws = rng.choice(used, size=(2000, len(used)), replace=True)
    paired = {}
    for name in ("dose_only", "drug_dose_raw"):
        delta = losses["model"] - losses[name]
        sums = np.bincount(donor, weights=delta, minlength=len(obs))
        boot = sums[draws].sum(axis=1) / counts[draws].sum(axis=1)
        paired[name] = {"estimate": float(delta.mean()),
                        "donor_bootstrap_95": np.quantile(boot, [0.025, 0.975]).tolist()}
    calibration = []
    for i in range(10):
        lo, hi = i / 10, (i + 1) / 10
        mask = (ps["model"] >= lo) & ((ps["model"] < hi) if i < 9 else (ps["model"] <= hi))
        calibration.append({"lower": lo, "upper": hi, "n": int(mask.sum()),
                            "predicted_mean": float(ps["model"][mask].mean()) if mask.any() else None,
                            "observed_rate": float(y[mask].mean()) if mask.any() else None})
    return {"n_observations": len(y), "n_donors": len(used), "n_conditions": int(obs.any(axis=0).sum()),
            "prevalence": float(y.mean()), "brier": {name: float(v.mean()) for name, v in losses.items()},
            "model_minus_comparator_brier": paired, "calibration": calibration}


def top_three_check(rows, heldout):
    """Fixed metadata-only panels. Evaluate identical complete panels for all three selection methods."""
    full_ids = [r["compound_id"] for r in rows]
    if len(set(full_ids)) != len(full_ids):
        raise ValueError("Panel evaluation needs unique compound IDs at a single nominal dose")
    order = sorted(range(len(rows)), key=lambda i: (
        hashlib.sha256(("qhl-panel-check-v1|" + full_ids[i]).encode("utf-8")).digest(), full_ids[i]))
    panels = len(order) // 10
    measurements = {"model": [], "drug_dose_raw": [], "random_expected": []}
    memberships = []
    for k in range(panels):
        panel = order[k * 10:(k + 1) * 10]
        complete = np.flatnonzero(np.isfinite(heldout[:, panel]).all(axis=1))
        memberships.extend(complete)
        model_picks = sorted(panel, key=lambda i: (-rows[i]["probability"], full_ids[i]))[:3]
        raw_picks = sorted(panel, key=lambda i: (-rows[i]["train_hits"] / rows[i]["train_donors"], full_ids[i]))[:3]
        for name, picks in (("model", model_picks), ("drug_dose_raw", raw_picks), ("random_expected", panel)):
            count = (heldout[np.ix_(complete, picks)] <= EVENT).sum(axis=1)
            # A uniformly chosen three-subset includes every compound with probability 3/10.
            measurements[name].extend((count * (3 / len(picks))).tolist())
    n = len(memberships)
    return {
        "compound_panels": panels, "compounds_dropped_remainder": len(rows) % 10,
        "possible_donor_panels": len(heldout) * panels, "complete_donor_panels": n,
        "incomplete_donor_panels_excluded": len(heldout) * panels - n,
        "donors_with_complete_panels": len(set(memberships)),
        "mean_measured_hits_in_three": {name: float(np.mean(values)) if n else None
                                        for name, values in measurements.items()},
    }


def build(source_dir):
    provenance = verify_sources(source_dir)
    with (source_dir / TREATMENTS).open(encoding="utf-8-sig", newline="") as treatments:
        with CATALOG.open(encoding="utf-8-sig", newline="") as catalog:
            paired, train_d, val_d, columns, conditions = select_study(csv.DictReader(treatments), csv.DictReader(catalog))
    donors = sorted(train_d | val_d)
    matrix = donor_matrix(source_dir / MATRIX, paired, donors, columns)
    train = np.array([d in train_d for d in donors])
    rows = fit_conditions(conditions, matrix, train)
    index = {(c["compound_id"], c["dose_um"]): i for i, c in enumerate(conditions)}
    test_columns = [index[(r["compound_id"], r["dose_um"])] for r in rows]
    test = matrix[~train][:, test_columns]
    model = {"format": "qhl-response-probability/1", "threshold_log2fc": EVENT,
             "prior_strength": PRIOR_STRENGTH, "min_train_donors": MIN_SUPPORT, "dose_match_factor": DOSE_MATCH,
             "split_sha256": LOCKED_SPLIT, "provenance": provenance, "conditions": rows}
    doses = np.array([r["nominal_dose_um"] for r in rows])
    by_dose = []
    for dose in DOSES:
        keep = np.flatnonzero(doses == dose)
        dose_rows = [rows[i] for i in keep]
        dose_test = test[:, keep]
        by_dose.append({"nominal_dose_um": dose, **score(dose_rows, dose_test),
                        "top_three_of_ten": top_three_check(dose_rows, dose_test)})
    validation = {"format": "qhl-response-probability-validation/1",
                  "endpoint": "Donor-median replicate-collapsed PRISM log2 fold change relative to DMSO <= -1.",
                  "design": "Preselected known compounds/doses, internal development donor split. Validation donors "
                            "were previously inspected in other QHL studies. No external or patient validation.",
                  "weighting": "One event per donor per full Broad ID and tested concentration after pooling cell lines "
                               "by their median. Missing outcomes excluded. Metrics weight observed donor-condition "
                               "pairs equally. Brier score is the mean squared probability error; lower is better.",
                  "panel_protocol": "Retrospective three-of-ten selection in the same held-out development donors. "
                                    "Within each nominal dose, sort eligible full Broad IDs by SHA256 of "
                                    "'qhl-panel-check-v1|' + ID, then form disjoint tens, dropping the remainder. "
                                    "Each donor-panel with all ten measurements contributes equally. Pick the three "
                                    "highest training predictions or observed training rates, breaking ties by full "
                                    "Broad ID. Random selection is the exact mean hits of three uniform picks. "
                                    "Stored actual doses can vary within the matched dose window. Panel composition "
                                    "is constructed and does not establish savings or prospective laboratory utility.",
                  "uncertainty": "Paired Brier differences use a 2,000-draw donor bootstrap (seed 19041), conditional "
                                 "on these compounds and the training fit. These are not individual prediction intervals.",
                  "split": {"manifest_sha256": LOCKED_SPLIT, "train_donors": sorted(train_d),
                            "validation_donors": sorted(val_d), "train_scaffolds_only": True,
                            "validation_role": "val_donor", "n_candidate_conditions": len(conditions),
                            "n_supported_conditions": len(rows), "n_compounds": len({r["compound_id"] for r in rows})},
                  "overall": score(rows, test), "by_dose": by_dose,
                  "conditions": [{"compound_id": row["compound_id"], "dose_um": row["dose_um"],
                                  "validation_hits": int((test[:, i] <= EVENT).sum()),
                                  "validation_donors": int(np.isfinite(test[:, i]).sum())} for i, row in enumerate(rows)]}
    return model, validation


def write_artifact(path, record):
    """Write inspectable JSON with one line per compound-dose summary."""
    metadata = {k: v for k, v in record.items() if k != "conditions"}
    head = json.dumps(metadata, ensure_ascii=False, allow_nan=False, indent=2)
    rows = [json.dumps(row, ensure_ascii=False, allow_nan=False) for row in record["conditions"]]
    text = head[:-2] + ',\n  "conditions": [\n    ' + ",\n    ".join(rows) + "\n  ]\n}\n"
    path.write_bytes(text.encode("utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, default=ROOT / ".data-cache" / "prism-19q4")
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    model, validation = build(args.source_dir)
    args.out.mkdir(parents=True, exist_ok=True)
    path = args.out / "model.json"
    write_artifact(path, model)
    validation["model_sha256"] = sha256(path)
    write_artifact(args.out / "validation.json", validation)
    print(json.dumps({k: validation["overall"][k] for k in ("n_observations", "n_donors", "n_conditions", "brier")}, indent=2))


if __name__ == "__main__":
    main()
